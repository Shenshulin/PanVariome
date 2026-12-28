"""外部可执行文件的调用封装：解析路径 → 运行 → 记录 → 校验返回码。

为什么单独一层
--------------
任务书第九节第 4 条要求「外部工具一律 `subprocess` 独立调用，不重写算法」。
散在各个模块里直接 `subprocess.run` 会出三类问题，这一层专门解决：

1. **写日志写丢了**：BLAST 的警告、HMMER 的统计全在 stderr，`capture_output`
   之后只留在内存里，进程一结束就没了。这里把**完整** stdout/stderr 落盘到
   `log_path`，内存里只留尾部若干行做报错摘要。
2. **超时没有出口**：`subprocess.run(timeout=)` 抛 `TimeoutExpired` 时子进程
   仍在跑。这里显式 `kill()` + `wait()`，把「超时」变成一个确定的、可断言的
   异常类型，而不是一个挂着不放的进程。
3. **返回码没人看**：`check=False` 然后忘了判 `returncode`，下游读到半截输出
   当成完整结果 —— 这正是任务书第 10 条禁止的「静默匹配」。默认 `check=True`。

与 `integrations.probe` 的分工
------------------------------
`probe` 只管「找得到 + 报版本」，是给 `doctor` 做体检用的，永远不抛异常。
本模块管「真跑起来」，失败必须抛。两者的候选路径规则保持一致。

路径解析的两种语义（容易搞混，写在最前面）
------------------------------------------
* **目录语义**：环境变量指向一个目录，里面按名字找（`OG_APP_DIR` → `$OG_APP_DIR/bin/diamond`）。
  这是 R 版 `probe.locate` 的口径。
* **文件语义**：环境变量直接指向可执行文件本身（`PANVAR_BLASTP=C:/.../blastp.exe`）。
  装 BLAST+ 时经常整套放在非 PATH 目录，用户给完整路径最省事。

`resolve_tool()` 两种都认：变量值若是一个存在的**文件**就用它，若是**目录**就在里面找。
"""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from .exceptions import ExternalToolError, ToolNotFoundError, ToolTimeoutError

#: 内存里保留的尾部行数（完整内容在 `log_path` 里）
TAIL_LINES = 40

#: 默认超时（秒）。比对类任务动辄几十分钟，这里只是兜底上限，
#: 真正要调的地方由调用方传更小的值。
DEFAULT_TIMEOUT = 6 * 3600


def _exe_variants(name: str) -> list[str]:
    """Windows 上补 `.exe`（同时保留原名，有些工具本身就叫 `x.exe`）。"""
    if os.name != "nt":
        return [name]
    if name.lower().endswith(".exe"):
        return [name]
    return [name, f"{name}.exe"]


def _is_executable_file(p: Path) -> bool:
    if not p.is_file():
        return False
    return os.name == "nt" or os.access(p, os.X_OK)


def resolve_tool(
    name: str,
    *,
    env_vars: Sequence[str] = (),
    extra: Sequence[Path | str] = (),
    required: bool = True,
    prefer_bundled: bool = True,
) -> Path | None:
    """按「用户配置 → 环境变量 → 随包工具 → PATH → 补充候选 → ./bin」找可执行文件。

    Parameters
    ----------
    name
        工具名（不含 `.exe`；Windows 上会自动补）。
    env_vars
        按顺序尝试的环境变量。值可以是**文件**（直接用），也可以是**目录**
        （在里面按名字找，同时试 `目录/bin/名字`）。
    extra
        额外的候选路径：给文件就是文件，给目录就在里面找。
    required
        找不到时是抛 `ToolNotFoundError` 还是返回 `None`。
    prefer_bundled
        是否优先使用随包分发的工具。`False` 表示跳过内置副本、改找外部安装
        （内置副本在本机起不来时的退路，见 `diamond.make_db`）。

    Raises
    ------
    ToolNotFoundError
        `required=True` 且没找到。
    """
    searched: list[str] = []

    # 0. 用户显式配置（%APPDATA%/PanVariome/tools.json，GUI 与 CLI 共用）
    #    优先级最高：用户明确指定的路径必须压过环境变量/PATH/兼容目录。
    from .toolconfig import configured_tool_path

    configured = configured_tool_path(name)
    if configured is not None:
        searched.append(f"tools.json: {configured}")
        return configured

    # 1. 环境变量（文件语义优先，其次目录语义）
    for var in env_vars:
        raw = (os.environ.get(var) or "").strip()
        if not raw:
            continue
        p = Path(raw).expanduser()
        searched.append(f"${var}={p}")
        if _is_executable_file(p):
            return p
        if p.is_dir():
            for variant in _exe_variants(name):
                for sub in (p / variant, p / "bin" / variant):
                    if _is_executable_file(sub):
                        return sub

    # 1.5 软件随包分发的工具（当前仅 DIAMOND）：无用户配置/env 时优先用内置
    from .toolconfig import bundled_tool_path

    if prefer_bundled:
        bundled = bundled_tool_path(name)
        if bundled is not None:
            searched.append(f"bundled: {bundled}")
            return bundled

    # 2. PATH
    for variant in _exe_variants(name):
        found = shutil.which(variant)
        if found:
            return Path(found)
    searched.append(f"PATH 上的 {name}")

    # 3. 调用方补充的候选
    for raw in extra:
        p = Path(raw).expanduser()
        searched.append(str(p))
        if _is_executable_file(p):
            return p
        if p.is_dir():
            for variant in _exe_variants(name):
                for sub in (p / variant, p / "bin" / variant):
                    if _is_executable_file(sub):
                        return sub

    # 4. 当前目录下的 bin/（随包分发自带工具）
    for variant in _exe_variants(name):
        sub = Path.cwd() / "bin" / variant
        searched.append(str(sub))
        if _is_executable_file(sub):
            return sub

    if required:
        raise ToolNotFoundError(name, searched=searched, env_vars=tuple(env_vars))
    return None


def capture_version(path: Path | str, *, flags: Sequence[str] = ("--version",),
                    timeout: float = 30.0) -> str | None:
    """跑一次版本探测，取输出的**第一行非空文本**；失败返回 `None`（不抛）。

    不同工具的版本开关不一样，BLAST+ 认 `-version`（单横线），HMMER 认 `-h`
    把版本写在 banner 头两行，DIAMOND 认 `version`（子命令）。所以 `flags`
    必须可配，不能写死。
    """
    exe = str(path)
    for flag in flags:
        try:
            proc = subprocess.run(
                [exe, flag],
                capture_output=True, text=True, timeout=timeout, check=False,
                encoding="utf-8", errors="replace",
            )
        except (OSError, subprocess.SubprocessError):
            continue
        text = (proc.stdout or "") + (proc.stderr or "")
        for line in text.splitlines():
            line = line.strip()
            if line:
                return line[:200]
    return None


@dataclass(slots=True)
class ToolSpec:
    """一个已解析的外部工具：路径 + 版本行。

    `version` 惰性求值 —— `doctor` 会主动调 `probe_version()`，
    而正式流程只在写报告时才需要它（每次都跑一遍 `--version` 是白花时间）。
    """

    name: str
    path: Path
    _version: str | None = field(default=None, repr=False)
    _version_done: bool = field(default=False, repr=False)
    version_flags: tuple[str, ...] = ("--version",)

    def probe_version(self) -> str | None:
        if not self._version_done:
            self._version = capture_version(self.path, flags=self.version_flags)
            self._version_done = True
        return self._version

    @property
    def version(self) -> str | None:
        return self.probe_version()

    def as_dict(self) -> dict[str, str | None]:
        return {"name": self.name, "path": str(self.path), "version": self.probe_version()}


@dataclass(slots=True)
class RunResult:
    """一次外部调用的结果。

    `stdout` / `stderr` 只保留尾部 `TAIL_LINES` 行，完整内容在 `log_path`。
    这么设计是因为 BLAST 的 `-outfmt 6` 输出可能几 GB —— 绝不能读进内存。
    """

    cmd: list[str]
    returncode: int
    seconds: float
    log_path: Path | None = None
    stdout_tail: str = ""
    stderr_tail: str = ""

    @property
    def ok(self) -> bool:
        return self.returncode == 0

    def as_dict(self) -> dict[str, object]:
        """写进报告用（不含完整输出，只留路径与命令）。"""
        return {
            "cmd": " ".join(self.cmd),
            "returncode": self.returncode,
            "seconds": round(self.seconds, 3),
            "log": str(self.log_path) if self.log_path else "",
        }


def _tail(text: str, n: int = TAIL_LINES) -> str:
    if not text:
        return ""
    lines = text.rstrip("\n").splitlines()
    return "\n".join(lines[-n:])


def _write_log(log_path: Path, cmd: Sequence[str], stdout: str, stderr: str,
               *, returncode: int | None = None, seconds: float | None = None) -> None:
    """把完整输出落盘。命令放第一行，便于事后判断这份日志是哪次调用的。

    返回码单独成段：进程在 main() 之前就死掉（加载器错误、被安全软件打断）时
    stdout/stderr 都是空的，只有返回码能区分「参数错」和「根本没跑起来」。
    """
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# 命令\n")
        fh.write(" ".join(str(c) for c in cmd) + "\n\n")
        if returncode is not None:
            fh.write("# 返回码\n")
            fh.write(f"{returncode}"
                     + (f" (0x{returncode & 0xFFFFFFFF:08X})" if returncode < 0 else "")
                     + "\n\n")
        if seconds is not None:
            fh.write("# 耗时\n")
            fh.write(f"{seconds:.3f}s\n\n")
        fh.write("# stdout\n")
        fh.write(stdout if stdout else "(空)")
        fh.write("\n\n# stderr\n")
        fh.write(stderr if stderr else "(空)")
        fh.write("\n")


def run(
    cmd: Sequence[str | Path],
    *,
    timeout: float = DEFAULT_TIMEOUT,
    log_path: Path | None = None,
    cwd: Path | str | None = None,
    env: Mapping[str, str] | None = None,
    stdin_text: str | None = None,
    check: bool = True,
    stdout_path: Path | None = None,
) -> RunResult:
    """运行一条外部命令。

    Parameters
    ----------
    cmd
        完整命令行（第一个元素是可执行文件）。**不做 shell 解析** —— 传列表，
        避免路径里的空格和通配符被 shell 吃掉。
    timeout
        超时秒数；超时后 `kill()` 整个进程并抛 `ToolTimeoutError`。
    log_path
        完整 stdout/stderr 的落盘位置。`None` 表示不落盘（只用于版本探测这类短命令）。
    cwd
        工作目录。BLAST 的库前缀是相对路径时依赖它。
    env
        追加/覆盖的环境变量（与当前进程环境合并，不是替换）。
    check
        非零返回码是否抛 `ExternalToolError`。默认 `True`。
    stdout_path
        把完整 stdout 直接写到该文件（MAFFT 只往 stdout 出比对结果，
        不能靠 `stdout_tail` 截断的内容）。默认 `None`，不影响既有调用。

    Raises
    ------
    ExternalToolError
        `check=True` 且返回码非零。
    ToolTimeoutError
        超时。
    """
    argv = [str(c) for c in cmd]
    full_env = None
    if env is not None:
        full_env = dict(os.environ)
        full_env.update({k: str(v) for k, v in env.items()})

    creationflags = 0
    if os.name == "nt":
        # 不弹黑框；CREATE_NO_WINDOW 对 GUI 启动的进程尤其重要
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)

    stdin_data = stdin_text.encode("utf-8") if stdin_text is not None else None
    started = time.perf_counter()
    try:
        proc = subprocess.Popen(
            argv,
            cwd=str(cwd) if cwd is not None else None,
            env=full_env,
            stdin=subprocess.PIPE if stdin_data is not None else subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            creationflags=creationflags,
        )
    except OSError as exc:
        raise ExternalToolError(
            f"无法启动 {argv[0]}：{exc}", cmd=argv,
        ) from exc

    timed_out = False
    try:
        out_b, err_b = proc.communicate(input=stdin_data, timeout=timeout)
    except subprocess.TimeoutExpired:
        timed_out = True
        proc.kill()
        try:
            out_b, err_b = proc.communicate(timeout=30)
        except subprocess.TimeoutExpired:  # pragma: no cover - 极端情况
            out_b, err_b = b"", b""
    seconds = time.perf_counter() - started

    stdout = (out_b or b"").decode("utf-8", errors="replace")
    stderr = (err_b or b"").decode("utf-8", errors="replace")

    if log_path is not None:
        _write_log(Path(log_path), argv, stdout, stderr,
                   returncode=proc.returncode if proc.returncode is not None else -1,
                   seconds=seconds)
    if stdout_path is not None:
        out_file = Path(stdout_path)
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_bytes(out_b or b"")

    res = RunResult(
        cmd=argv,
        returncode=proc.returncode if proc.returncode is not None else -1,
        seconds=seconds,
        log_path=Path(log_path) if log_path is not None else None,
        stdout_tail=_tail(stdout),
        stderr_tail=_tail(stderr),
    )

    if timed_out:
        raise ToolTimeoutError(
            f"{Path(argv[0]).name} 超时（{timeout:g} 秒）已终止",
            cmd=argv, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    if check and not res.ok:
        raise ExternalToolError(
            f"{Path(argv[0]).name} 运行失败",
            cmd=argv, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    return res


def find_tool(
    name: str,
    *,
    env_vars: Sequence[str] = (),
    extra: Sequence[Path | str] = (),
    required: bool = True,
    version_flags: Sequence[str] = ("--version",),
) -> ToolSpec | None:
    """`resolve_tool` + `ToolSpec` 的组合（调用方通常只想要这个）。"""
    p = resolve_tool(name, env_vars=env_vars, extra=extra, required=required)
    if p is None:
        return None
    return ToolSpec(name=name, path=p, version_flags=tuple(version_flags))


def probe_all(specs: Iterable[tuple[str, Sequence[str], Sequence[str]]]
              ) -> list[dict[str, object]]:
    """批量体检：`[(name, env_vars, version_flags), ...]` → 每个工具的可用性。

    给 `homology doctor` 用。找不到不抛异常，`found=False` 带一列 searched。
    """
    rows: list[dict[str, object]] = []
    for name, env_vars, flags in specs:
        try:
            p = resolve_tool(name, env_vars=env_vars, required=True)
        except ToolNotFoundError as exc:
            rows.append({"name": name, "found": False, "path": "",
                         "version": "", "env_vars": list(env_vars),
                         "searched": exc.searched})
            continue
        rows.append({
            "name": name, "found": True, "path": str(p),
            "version": capture_version(p, flags=flags) or "",
            "env_vars": list(env_vars), "searched": [],
        })
    return rows


__all__ = [
    "DEFAULT_TIMEOUT", "TAIL_LINES",
    "ToolSpec", "RunResult",
    "resolve_tool", "capture_version", "run", "find_tool", "probe_all",
]

"""HMMER（`hmmsearch`）的调用。

为什么不是 `hmmscan`
--------------------
`hmmsearch` 是「一个模型 × 一个蛋白库」，`hmmscan` 是「一个蛋白 × 一个模型库」。
B2 的输入形态是「Pfam 模型（可能多个）+ 每个物种一个蛋白组」，用 `hmmsearch`
一次扫完一个库，比逐蛋白 `hmmscan` 少几次进程启动、也更容易并行。

调用参数为什么长这样
--------------------
- `--tblout` + `--domtblout`：机器可读的两张表。stdout 只当日志留档。
- `-E` / `--domE` **故意放宽到 10**（R 版同口径）：报告阈值不是筛选阈值。
  真正的判定在我们自己的 `domain_filter`，收紧报告阈值会让 `low_confidence`
  这一类直接消失，用户看不到「差一点」的命中。
- `--notextw`：不限制 description 列宽。不加的话长描述会被截到 120 字符，
  下游想按描述做二次筛选时就少了信息。
- `--noali`：不输出比对段落。一个几万条命中的库，比对段落能让 stdout 涨到
  上百 MB，而 `process.run` 是把 stdout 读进内存的。比对内容对结果表没用。
- `--cut_ga`：用模型自带的 GA 阈值。**与 `-E/--domE` 互斥**（HMMER 会报
  incompatible options），所以两条分支只能走一条。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, PanVariomeError

#: 环境变量（前者为本项目命名，后者为通用命名）
HMMSEARCH_ENV = ("PANVAR_HMMSEARCH", "HMMSEARCH_BIN")
HMMPRESS_ENV = ("PANVAR_HMMPRESS", "HMMPRESS_BIN")
HMMBUILD_ENV = ("PANVAR_HMMBUILD", "HMMBUILD_BIN")
HMMSTAT_ENV = ("PANVAR_HMMSTAT", "HMMSTAT_BIN")

#: HMMER 没有 `--version`；`-h` 的 banner 里才有版本
HMMER_VERSION_FLAGS: tuple[str, ...] = ("-h",)

#: 兜底搜索目录。**3.4 优先于 TBtools 自带的 3.2.1** —— 版本差异会改变
#: E-value 的数值（3.3 起换了默认的 null2 修正），黄金值必须绑定版本。
DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"D:/syri/tools/windows/hmmer/bin",
    r"C:/Program Files/TBtools/bin",
    r"C:/Program Files/HMMER/bin",
)

_VERSION_RE = re.compile(r"HMMER\s+(\d+\.\d+(?:\.\d+)?)\s*(\([^)]*\))?")


def _packaged_dirs() -> list[Path]:
    """随包 HMMER/tools 目录（打包后由 apppaths 解析）。"""
    try:
        from panvariome.core import apppaths

        out: list[Path] = []
        for d in apppaths.tools_dirs():
            out.extend([d, d / "blast" / "bin"] if "blast" in d.name else [d])
        # Flet ONEDIR 发布包把 HMMER 放在 exe 旁的 external_tools/hmmer/bin。
        bundled = apppaths.app_dir() / "external_tools" / "hmmer" / "bin"
        if bundled.is_dir():
            out.insert(0, bundled)
        return out
    except Exception:  # noqa: BLE001
        return []


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    """搜索目录：调用方指定 → 随包 tools/ → 本机常见安装目录。

    随包目录排在本机目录**之前**：打包版应该优先用自己带的工具，
    而不是碰巧装了别的版本的系统路径（版本差异会改变数值结果）。
    """
    dirs: list[Path | str] = list(extra or ())
    dirs.extend(_packaged_dirs())
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


def capture_version(path: Path | str, *, timeout: float = 30.0) -> str | None:
    """取 HMMER 的版本号（如 `3.4 (Aug 2023)`）。

    不能用 `process.capture_version()` 的「第一行非空」：`hmmsearch -h` 的第一行是
    `# hmmsearch :: search profile(s) against a sequence database`，只有描述没有
    版本。之前 `homology doctor` 把这一行当版本号显示，正是这个原因。
    """
    import subprocess

    exe = str(path)
    try:
        proc = subprocess.run(
            [exe, "-h"], capture_output=True, text=True, timeout=timeout,
            check=False, encoding="utf-8", errors="replace",
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = (proc.stdout or "") + (proc.stderr or "")
    m = _VERSION_RE.search(text)
    if not m:
        return None
    ver, date = m.group(1), (m.group(2) or "").strip()
    return f"{ver} {date}".strip()


def locate_hmmsearch(*, required: bool = True,
                     extra: Sequence[Path | str] | None = None) -> Path | None:
    """找 `hmmsearch`。用户配置由 `process.resolve_tool()` 统一处理。"""
    return process.resolve_tool(
        "hmmsearch", env_vars=HMMSEARCH_ENV, extra=_extra_dirs(extra),
        required=required)


def tools(*, required: bool = True,
          extra: Sequence[Path | str] | None = None) -> dict[str, process.ToolSpec]:
    """`hmmsearch` + `hmmstat`（后者的模型长度是零命中时的兜底来源）。"""
    out: dict[str, process.ToolSpec] = {}
    hs = process.find_tool("hmmsearch", env_vars=HMMSEARCH_ENV,
                           extra=_extra_dirs(extra), required=required,
                           version_flags=HMMER_VERSION_FLAGS)
    if hs is not None:
        out["hmmsearch"] = hs
    st = process.find_tool("hmmstat", env_vars=HMMSTAT_ENV,
                           extra=_extra_dirs(extra), required=False,
                           version_flags=HMMER_VERSION_FLAGS)
    if st is not None:
        out["hmmstat"] = st
    if required and "hmmsearch" not in out:
        raise PanVariomeError(
            "找不到 hmmsearch。安装 HMMER 后用 PANVAR_HMMSEARCH 指向可执行文件，"
            "或把它的目录加入 PATH。")
    return out


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    """`doctor` 用：探测 hmmsearch / hmmpress / hmmbuild / hmmstat，永不抛异常。"""
    specs = [
        ("hmmsearch", HMMSEARCH_ENV),
        ("hmmpress", HMMPRESS_ENV),
        ("hmmbuild", HMMBUILD_ENV),
        ("hmmstat", HMMSTAT_ENV),
    ]
    rows = process.probe_all([(n, env, HMMER_VERSION_FLAGS) for n, env in specs])
    for row in rows:
        name = str(row["name"])
        if not row["found"]:
            try:
                p = process.resolve_tool(name, env_vars=(), extra=_extra_dirs(extra),
                                         required=True)
            except PanVariomeError:
                continue
            row.update({"found": True, "path": str(p),
                        "version": capture_version(p) or ""})
        else:
            # probe_all 的版本取的是首行描述，这里换成真正的版本号
            row["version"] = capture_version(str(row["path"])) or ""
    return {str(r["name"]): r for r in rows}


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    """`{工具名: 版本号}`，写进报告用（任务书第九节第 9 条）。"""
    p = locate_hmmsearch(required=False, extra=extra)
    return {"hmmsearch": capture_version(p) if p else None}


@dataclass(slots=True)
class HmmsearchRun:
    """一次 `hmmsearch` 调用的结果（含两张输出表与原始日志）。"""

    model: Path
    target: Path
    tbl_path: Path
    dom_path: Path
    stdout_path: Path | None = None
    params: dict[str, object] = field(default_factory=dict)
    seconds: float = 0.0
    returncode: int = 0
    log_path: Path | None = None
    n_seq_hits: int = 0
    n_dom_hits: int = 0
    ga_applied: bool = False
    cmd: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return {
            "model": str(self.model),
            "target": str(self.target),
            "tblout": str(self.tbl_path),
            "domtblout": str(self.dom_path),
            "n_seq_hits": int(self.n_seq_hits),
            "n_dom_hits": int(self.n_dom_hits),
            "ga_applied": bool(self.ga_applied),
            "seconds": round(self.seconds, 3),
            "returncode": self.returncode,
            "log": str(self.log_path) if self.log_path else "",
            "params": dict(self.params),
        }


def count_data_lines(path: Path | str) -> int:
    """数非注释、非空行（tblout/domtblout 的数据行）。"""
    n = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                n += 1
    return n


def run_hmmsearch(
    model: Path | str,
    target: Path | str,
    out_dir: Path | str,
    *,
    name: str = "run",
    cut_ga: bool = False,
    evalue: float = 10.0,
    dom_evalue: float = 10.0,
    threads: int = 2,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
    noali: bool = True,
) -> HmmsearchRun:
    """跑一次 `hmmsearch`，输出 `{name}.tblout` / `{name}.domtblout`。

    `cut_ga=True` 时**不传** `-E/--domE`：HMMER 认为它们互斥，同时给会直接
    报错退出。调用方负责判断模型是否带 GA（见 `hmm_model.validate_hmm`）。
    """
    model = Path(model)
    target = Path(target)
    out_dir = Path(out_dir)
    if not model.is_file():
        raise PanVariomeError(f"HMM 模型文件不存在：{model}")
    if not target.is_file() or target.stat().st_size == 0:
        raise PanVariomeError(f"目标蛋白组不存在或为空：{target}")

    exe = locate_hmmsearch(extra=extra)
    assert exe is not None
    out_dir.mkdir(parents=True, exist_ok=True)

    # 输出名用**纯文件名**并配合 cwd：HMMER 的 Windows 原生构建对含盘符的
    # 绝对输出路径会报 "Failed to open ... for writing"（实测 3.4，目录存在、
    # 有写权限也一样）。R 版 `.hf_run_tool()` 同样是把任务 stage 到工作目录再
    # 传纯文件名，原因一致。
    tbl_name = f"{name}.tblout"
    dom_name = f"{name}.domtblout"
    tbl_path = out_dir / tbl_name
    dom_path = out_dir / dom_name
    stdout_path = out_dir / f"{name}.stdout"
    log_path = out_dir.parent / "logs" / f"hmmsearch_{name}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

    params: dict[str, object] = {
        "program": "hmmsearch",
        "cut_ga": cut_ga,
        "evalue": None if cut_ga else evalue,
        "dom_evalue": None if cut_ga else dom_evalue,
        "cpu": int(threads),
        "notextw": True,
        "noali": noali,
    }
    cmd: list[str] = [
        str(exe),
        "--tblout", tbl_name,
        "--domtblout", dom_name,
        "--notextw",
    ]
    if noali:
        cmd.append("--noali")
    if cut_ga:
        cmd.append("--cut_ga")
    else:
        cmd += ["-E", f"{evalue:g}", "--domE", f"{dom_evalue:g}"]
    # 输入用绝对路径（盘符路径读取没问题，只有输出侧有此限制）
    cmd += ["--cpu", str(max(1, int(threads))),
            str(model.resolve()), str(target.resolve())]

    res = process.run(
        cmd, timeout=timeout if timeout is not None else process.DEFAULT_TIMEOUT,
        log_path=log_path, cwd=out_dir, check=False,
    )
    run = HmmsearchRun(
        model=model, target=target, tbl_path=tbl_path, dom_path=dom_path,
        stdout_path=stdout_path, params=params, seconds=res.seconds,
        returncode=res.returncode, log_path=res.log_path, ga_applied=cut_ga, cmd=cmd,
    )

    if not res.ok:
        hint = ""
        if "Failed to open" in (res.stderr_tail or ""):
            # 实测 HMMER 3.4 的 Windows 构建在部分目录下打不开输出文件：
            # 同一目录 Python 能写、目录存在、权限正常，它仍然报这个错
            # （本机现象：C: 盘任意目录失败，D: 盘成功）。这不是参数问题，
            # 而是二进制本身的行为，所以给可操作的建议而不是让用户猜。
            hint = (
                f"\n  提示：HMMER 能在该目录读取输入，但打不开输出文件。"
                f"常见原因是该目录所在位置受限（实测 HMMER 3.4 的 Windows 构建"
                f"无法在部分 C: 盘目录写入，而 D: 盘正常）。"
                f"请把 --output 换到另一个磁盘，或把 hmmsearch.exe 加入"
                f"Windows 安全中心的「受控文件夹访问」白名单。")
        raise ExternalToolError(
            f"hmmsearch 失败（模型 {model.name} × {target.name}）" + hint,
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    for p in (tbl_path, dom_path):
        # 零命中时 HMMER 也会写出只有注释头的文件；文件不存在说明它根本没跑到
        # 写输出这一步，属于异常，不能当「零命中」处理。
        if not p.exists():
            raise ExternalToolError(
                f"hmmsearch 返回 0 但没有写出 {p.name}：{p}",
                cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
            )

    run.n_seq_hits = count_data_lines(tbl_path)
    run.n_dom_hits = count_data_lines(dom_path)
    return run


__all__ = [
    "HMMSEARCH_ENV", "HMMPRESS_ENV", "HMMBUILD_ENV", "HMMSTAT_ENV",
    "HMMER_VERSION_FLAGS", "DEFAULT_SEARCH_DIRS",
    "capture_version", "locate_hmmsearch", "tools", "status", "version_info",
    "HmmsearchRun", "run_hmmsearch", "count_data_lines",
]

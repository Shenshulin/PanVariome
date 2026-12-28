"""OrthoFinder 工具管理与 WSL2 运行接口（OG Analysis，Phase OG-2）。

设计边界：
* 不修改 B1/B2 的 DIAMOND / HMMER 调用与缓存。
* 不把 Linux ELF 当作 Windows 程序执行；统一通过 WSL2 调用。
* 只做环境检测、命令构造、任务执行与状态解析；OG 领域算法在 `panvariome.pangenome`。
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

from panvariome.core import apppaths

__all__ = [
    "ToolStatus", "OrthoFinderError", "wsl_status", "linux_distro",
    "detect_environment", "status", "locate", "version",
    "win_to_wsl_path", "wsl_to_win_path", "RunResult", "run_orthofinder",
    "parse_progress", "TERMINAL_STATES",
]

#: 任务终态
TERMINAL_STATES = frozenset({"completed", "failed", "cancelled"})

_ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")
_VERSION_RE = re.compile(r"OrthoFinder\s*:?\s*v?([\d.]+[a-z0-9]*)", re.I)
_STAGE_HINTS = (
    ("Command", "start"),
    ("Sequence search", "sequence_search"),
    ("MCL clustering", "clustering"),
    ("Gene trees", "gene_trees"),
    ("Species tree", "species_tree"),
    ("Orthogroups", "orthogroups"),
    ("Writing", "writing"),
)


class OrthoFinderError(RuntimeError):
    """OrthoFinder 环境或执行错误。"""

    def __init__(self, message: str, *, code: str = "ORTHOFINDER_ERROR",
                 detail: str = "") -> None:
        self.code = code
        self.detail = detail
        super().__init__(message + (f"\n{detail}" if detail else ""))


@dataclass(frozen=True)
class ToolStatus:
    name: str
    found: bool
    path: str = ""
    version: str = ""
    note: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "found": self.found, "path": self.path,
                "version": self.version, "note": self.note}


@dataclass
class RunResult:
    """一次 OrthoFinder 执行的可追踪结果。"""
    status: str = "queued"  # queued/running/completed/failed/cancelled
    returncode: int | None = None
    log_path: str = ""
    result_dir: str = ""
    error: str = ""
    stages: list[str] = field(default_factory=list)
    started_at: str = ""
    finished_at: str = ""


# ---------------------------------------------------------------------------
# WSL2 检测
# ---------------------------------------------------------------------------
def _run_wsl(args: Sequence[str], *, timeout: float = 30.0) -> subprocess.CompletedProcess[str]:
    if not shutil.which("wsl.exe") and not shutil.which("wsl"):
        raise OrthoFinderError("未检测到 WSL2（wsl.exe 不在 PATH）", code="WSL_NOT_INSTALLED")
    cmd = ["wsl.exe", *args] if os.name == "nt" else ["wsl", *args]
    try:
        return subprocess.run(cmd, capture_output=True, text=True,
                              encoding="utf-8", errors="replace",
                              timeout=timeout, check=False)
    except subprocess.TimeoutExpired as exc:
        raise OrthoFinderError("WSL2 命令超时", code="WSL_TIMEOUT") from exc
    except OSError as exc:
        raise OrthoFinderError(f"WSL2 命令启动失败：{exc}", code="WSL_LAUNCH_FAILED") from exc


def wsl_status() -> dict[str, Any]:
    out: dict[str, Any] = {"available": False, "default_distro": "", "version": "",
                           "distros": [], "error": ""}
    try:
        r = _run_wsl(["--status"], timeout=20)
        text = (r.stdout or "") + (r.stderr or "")
        out["available"] = r.returncode == 0
        m = re.search(r"默认分发[:：]\s*(\S+)", text) or re.search(r"Default distribution:\s*(\S+)", text)
        if m:
            out["default_distro"] = m.group(1)
        m2 = re.search(r"默认版本[:：]\s*(\S+)", text) or re.search(r"Default version:\s*(\S+)", text)
        if m2:
            out["version"] = m2.group(1)
        lr = _run_wsl(["-l", "-v"], timeout=20)
        lines = (lr.stdout or "").replace("\ufeff", "").splitlines()
        for line in lines:
            parts = line.split()
            if len(parts) < 3:
                continue
            if parts[0] == "*" and len(parts) >= 4:
                parts = parts[1:]
            if parts[1] not in ("Running", "Stopped"):
                continue
            out["distros"].append({"name": parts[0].rstrip("*"),
                                   "state": parts[1], "version": parts[2]})
        if not out["error"] and r.returncode != 0:
            out["error"] = text.strip()[:500]
        return out
    except OrthoFinderError as exc:
        out["error"] = str(exc)
        return out


def linux_distro(distro: str | None = None) -> str:
    d = distro or wsl_status().get("default_distro") or ""
    if not d:
        return ""
    r = _run_wsl(["-d", d, "--", "bash", "-lc", "cat /etc/os-release | grep PRETTY_NAME"])
    return (r.stdout or "").strip().strip('"') if r.returncode == 0 else ""


def _find_orthofinder_bin(distro: str | None = None) -> str:
    """在 WS L 中查找 OrthoFinder 可执行文件所在 bin 目录。

    优先 conda/mamba `envs/*/bin`，排除 `pkgs/` 缓存；不硬编码任何用户目录。
    """
    d = distro or wsl_status().get("default_distro") or ""
    if not d:
        return ""
    script = (
        'find "$HOME" /opt /usr/local -maxdepth 7 -type f -name orthofinder '
        "-path '*/envs/*/bin/*' 2>/dev/null | head -n 1\n"
        'find "$HOME" /opt /usr/local -maxdepth 7 -type f -name orthofinder '
        "-path '*/bin/*' ! -path '*/pkgs/*' 2>/dev/null | head -n 1\n"
    )
    try:
        r = _run_wsl(["-d", d, "--", "bash", "-lc", script], timeout=60)
        for line in (r.stdout or "").splitlines():
            p = line.strip()
            if p and p.endswith("/orthofinder"):
                return p.rsplit("/", 1)[0]
    except OrthoFinderError:
        pass
    return ""


def _env_prefix(distro: str | None = None) -> str:
    """返回 export PATH 前缀（若找到 conda 环境）；否则空串。"""
    bindir = _find_orthofinder_bin(distro)
    if not bindir:
        return ""
    return f'export PATH="{bindir}:$PATH"; '


def _wsl_sh(cmd: str, *, distro: str | None = None, timeout: float = 30.0) -> subprocess.CompletedProcess[str]:
    d = distro or wsl_status().get("default_distro") or ""
    if not d:
        raise OrthoFinderError("未找到可用的 WSL Linux 发行版", code="WSL_NO_DISTRO")
    return _run_wsl(["-d", d, "--", "bash", "-lc", _env_prefix(d) + cmd], timeout=timeout)


def _which_in_wsl(program: str, *, distro: str | None = None) -> str:
    try:
        r = _wsl_sh(f"command -v {program} 2>/dev/null || true", distro=distro, timeout=30)
        return (r.stdout or "").strip().splitlines()[0] if (r.stdout or "").strip() else ""
    except OrthoFinderError:
        return ""


def _version_in_wsl(program: str, argv: Sequence[str], *, distro: str | None = None) -> str:
    path = _which_in_wsl(program, distro=distro)
    if not path:
        return ""
    quoted = " ".join([path, *argv])
    try:
        r = _wsl_sh(f"{quoted} 2>&1 | head -n 5", distro=distro, timeout=40)
        text = _ANSI_RE.sub("", r.stdout or "")
        return " ".join(text.split())[:200]
    except OrthoFinderError:
        return ""


def detect_environment(*, distro: str | None = None) -> dict[str, Any]:
    """汇总 WSL2 + OrthoFinder 依赖状态（不写任何文件）。"""
    wsl = wsl_status()
    selected = distro or wsl.get("default_distro") or ""
    result: dict[str, Any] = {
        "wsl": wsl, "distro": selected,
        "distro_info": linux_distro(selected) if selected else "",
        "tools": {}, "ready": False, "errors": [],
    }
    if not wsl.get("available") or not selected:
        result["errors"].append("WSL2 或默认发行版不可用")
        return result
    tools = {
        "orthofinder": ("orthofinder", ["--version"]),
        "diamond": ("diamond", ["--version"]),
        "mcl": ("mcl", ["-h"]),
        "mafft": ("mafft", ["--version"]),
        "famsa": ("famsa", ["-h"]),
        "fasttree": ("FastTree", ["-help"]),
    }
    for key, (prog, vargs) in tools.items():
        path = _which_in_wsl(prog, distro=selected)
        ver = _version_in_wsl(prog, vargs, distro=selected) if path else ""
        result["tools"][key] = {"found": bool(path), "path": path, "version": ver}
        if not path:
            result["errors"].append(f"缺少 {key}")
    result["ready"] = all(result["tools"][k]["found"]
                          for k in ("orthofinder", "diamond", "mcl"))
    return result


def status() -> dict[str, dict[str, Any]]:
    env = detect_environment()
    rows: dict[str, dict[str, Any]] = {}
    for name, info in env.get("tools", {}).items():
        rows[name] = {
            "name": "OrthoFinder" if name == "orthofinder" else name,
            "found": bool(info.get("found")),
            "path": info.get("path", ""),
            "version": info.get("version", ""),
            "detail": f"WSL: {env.get('distro') or '未检测'}",
        }
    return rows


def locate(required: bool = False) -> str | None:
    path = _which_in_wsl("orthofinder")
    if required and not path:
        raise OrthoFinderError("WSL 中未找到 orthofinder", code="TOOL_NOT_FOUND")
    return path or None


def version() -> str:
    return _version_in_wsl("orthofinder", ["--version"])


# ---------------------------------------------------------------------------
# 路径转换
# ---------------------------------------------------------------------------
def win_to_wsl_path(path: Path | str) -> str:
    text = str(path).replace("\\", "/")
    m = re.match(r"^([A-Za-z]):/(.*)$", text)
    if not m:
        return text
    return f"/mnt/{m.group(1).lower()}/{m.group(2)}"


def wsl_to_win_path(path: Path | str) -> Path:
    text = str(path)
    m = re.match(r"^/mnt/([A-Za-z])/(.*)$", text)
    if not m:
        return Path(text)
    return Path(f"{m.group(1).upper()}:\\{m.group(2).replace('/', chr(92))}")


def _q(value: str) -> str:
    return "'" + value.replace("'", "'\\''") + "'"


# ---------------------------------------------------------------------------
# 执行
# ---------------------------------------------------------------------------
def parse_progress(line: str) -> str | None:
    for needle, stage in _STAGE_HINTS:
        if needle.lower() in line.lower():
            return stage
    return None


def run_orthofinder(
    fasta_dir: Path | str,
    out_dir: Path | str,
    *,
    threads: int = 2,
    distro: str | None = None,
    extra_args: Sequence[str] = (),
    log_path: Path | str | None = None,
    on_line: Callable[[str, str | None], None] | None = None,
    cancel: Callable[[], bool] | None = None,
    timeout: float = 3600.0,
) -> RunResult:
    """在 WSL 中执行 OrthoFinder（阻塞调用；调用方必须在后台线程执行）。"""
    started = time.strftime("%Y-%m-%dT%H:%M:%S")
    result = RunResult(status="queued", started_at=started)
    out_dir = Path(out_dir)
    # OrthoFinder 3.x 拒绝已存在的非默认输出目录；不要在调用前创建 out_dir。
    log_path = Path(log_path) if log_path else out_dir.parent / "orthofinder.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    result.log_path = str(log_path)
    result.result_dir = str(out_dir)

    env = detect_environment(distro=distro)
    if not env.get("ready"):
        raise OrthoFinderError(
            "OrthoFinder 运行环境未就绪：" + "；".join(env.get("errors", [])[:5]),
            code="ENV_NOT_READY")

    selected = distro or env.get("distro") or ""
    w_fasta = win_to_wsl_path(Path(fasta_dir).resolve())
    w_out = win_to_wsl_path(out_dir.resolve())
    parts = ["orthofinder", "-f", _q(w_fasta), "-o", _q(w_out), "-t", str(int(threads)),
             *extra_args]
    cmd = _env_prefix(selected) + " ".join(parts)

    result.status = "running"
    error_lines: list[str] = []
    with log_path.open("w", encoding="utf-8") as log_fh:
        log_fh.write(f"CMD {cmd}\n")
        log_fh.flush()
        try:
            proc = subprocess.Popen(
                (["wsl.exe"] if os.name == "nt" else ["wsl"]) +
                ["-d", selected, "--", "bash", "-lc", cmd],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace", bufsize=1)
        except OSError as exc:
            result.status = "failed"
            result.error = f"启动 WSL 失败：{exc}"
            result.finished_at = time.strftime("%Y-%m-%dT%H:%M:%S")
            raise OrthoFinderError(result.error, code="WSL_LAUNCH_FAILED") from exc

        assert proc.stdout is not None
        for line in proc.stdout:
            text_line = line.rstrip("\n")
            log_fh.write(text_line + "\n")
            log_fh.flush()
            # OrthoFinder 3.x 在部分错误（如输出目录已存在）时仍返回 0，
            # 必须按日志内容识别失败，不能只看退出码。
            upper = text_line.upper()
            if "ERROR:" in upper or "ERROR -" in upper:
                error_lines.append(text_line.strip())
            stage = parse_progress(text_line)
            if stage and stage not in result.stages:
                result.stages.append(stage)
            if on_line is not None:
                on_line(text_line, stage)
            if cancel is not None and cancel():
                proc.terminate()
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    proc.kill()
                result.status = "cancelled"
                result.error = "用户取消"
                break
        rc = proc.wait()
        result.returncode = rc

    if result.status == "cancelled":
        result.finished_at = time.strftime("%Y-%m-%dT%H:%M:%S")
        return result
    if rc != 0:
        result.status = "failed"
        result.error = f"OrthoFinder 退出码 {rc}（详见 {log_path}）"
        result.finished_at = time.strftime("%Y-%m-%dT%H:%M:%S")
        raise OrthoFinderError(result.error, code="RUN_FAILED", detail=str(log_path))
    if error_lines:
        result.status = "failed"
        result.error = "OrthoFinder 报告错误：" + error_lines[0][:300]
        result.finished_at = time.strftime("%Y-%m-%dT%H:%M:%S")
        raise OrthoFinderError(result.error, code="RUN_FAILED", detail=str(log_path))
    result.status = "completed"
    result.finished_at = time.strftime("%Y-%m-%dT%H:%M:%S")
    return result

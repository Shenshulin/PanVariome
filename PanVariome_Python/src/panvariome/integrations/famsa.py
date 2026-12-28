"""FAMSA 可执行文件探测与多序列比对 runner。

命令口径（FAMSA 官方 usage）：``famsa [options] <input> <output>``；
输入单个 FASTA 时做多序列比对，`-t` 指定线程。FAMSA 没有专门的 `--version`，
版本兜底从 `-help` 的首行读取；拿不到就返回 `None`，不猜版本号。

比对本身**不是独立证据类型**：它只作为基因树证据的 provenance 记录。
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError

FAMSA_ENV = ("PANVAR_FAMSA", "FAMSA_BIN")
VERSION_FLAGS = ("-version", "--version", "-help")
_VERSION_RE = re.compile(r"\d+(?:\.\d+)+")

DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/famsa/bin",
)


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    dirs: list[Path | str] = list(extra or ())
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            dirs.extend([d, d / "famsa" / "bin"] if "famsa" in d.name else [d])
    except Exception:  # noqa: BLE001
        pass
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


def locate_famsa(*, required: bool = False,
                 extra: Sequence[Path | str] | None = None) -> Path | None:
    return process.resolve_tool(
        "famsa", env_vars=FAMSA_ENV, extra=_extra_dirs(extra), required=required)


def locate() -> Path | None:
    return locate_famsa(required=False)


def version() -> str | None:
    p = locate()
    if p is None:
        return None
    candidate = process.capture_version(p, flags=VERSION_FLAGS)
    return candidate if candidate and _VERSION_RE.search(candidate) else None


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    p = locate_famsa(required=False, extra=extra)
    if p is None:
        return {"famsa": None}
    candidate = process.capture_version(p, flags=VERSION_FLAGS)
    return {"famsa": candidate if candidate and _VERSION_RE.search(candidate) else None}


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    p = locate_famsa(required=False, extra=extra)
    ver = None
    if p is not None:
        candidate = process.capture_version(p, flags=VERSION_FLAGS)
        ver = candidate if candidate and _VERSION_RE.search(candidate) else None
    return {
        "name": "famsa",
        "found": p is not None,
        "path": None if p is None else str(p),
        "version": ver,
    }


@dataclass
class AlignmentRun:
    out_path: Path
    n_sequences: int
    seconds: float
    returncode: int
    log_path: Path | None
    params: dict[str, object]


def count_fasta(path: Path | str) -> int:
    n = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def run_alignment(
    fasta: Path | str,
    output: Path | str,
    *,
    threads: int = 0,
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> AlignmentRun:
    """`famsa [-t n] <fasta> <output>` → 比对 FASTA。"""
    src = Path(fasta)
    if not src.is_file() or not src.stat().st_size:
        raise ExternalToolError(f"输入 FASTA 不存在或为空：{src}")
    exe = locate_famsa(required=True, extra=extra)
    assert exe is not None
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [exe]
    if threads > 0:
        cmd += ["-t", str(int(threads))]
    cmd += [src, out]
    params: dict[str, object] = {
        "program": "famsa", "threads": threads, "input": str(src),
    }
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False)
    run = AlignmentRun(out_path=out, n_sequences=0, seconds=res.seconds,
                       returncode=res.returncode, log_path=res.log_path,
                       params=params)
    if not res.ok:
        raise ExternalToolError("famsa 比对失败", cmd=res.cmd,
                                returncode=res.returncode, stderr_tail=res.stderr_tail)
    if not out.is_file():
        raise ExternalToolError("famsa 返回 0 但没有写出结果文件",
                                cmd=res.cmd, returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    run.n_sequences = count_fasta(out)
    if run.n_sequences < 2:
        raise ExternalToolError(
            "famsa 输出不是有效比对（少于 2 条序列）",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail)
    return run


__all__ = [
    "FAMSA_ENV", "VERSION_FLAGS", "DEFAULT_SEARCH_DIRS",
    "locate_famsa", "locate", "version", "version_info", "status",
    "AlignmentRun", "count_fasta", "run_alignment",
]

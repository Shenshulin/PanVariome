"""MAFFT 可执行文件探测与多序列比对 runner。

R 源：`R/external_tools.R::.pv_stage_mafft_args / pv_run_external`。
MAFFT 没有通用的 ``-o`` 参数，比对结果只写到 stdout；这里通过
``core.process.run(stdout_path=...)`` 完整落盘，不依赖会被截断的 stdout tail。

比对本身**不是独立证据类型**：它只作为基因树证据的 provenance 记录。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError

MAFFT_ENV = ("PANVAR_MAFFT", "MAFFT_BIN")
VERSION_FLAGS = ("--version",)

#: FAST 策略之外只用最保守的 `--auto`，避免用户没指定策略时改变比对口径。
STRATEGIES = ("auto", "fft", "linsi", "einsi", "ginsi")

DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/mafft/bin",
)


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    dirs: list[Path | str] = list(extra or ())
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            dirs.extend([d, d / "mafft" / "bin"] if "mafft" in d.name else [d])
    except Exception:  # noqa: BLE001
        pass
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


def locate_mafft(*, required: bool = False,
                 extra: Sequence[Path | str] | None = None) -> Path | None:
    return process.resolve_tool(
        "mafft", env_vars=MAFFT_ENV, extra=_extra_dirs(extra), required=required)


def locate() -> Path | None:
    return locate_mafft(required=False)


def version() -> str | None:
    p = locate()
    return None if p is None else process.capture_version(p, flags=VERSION_FLAGS)


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    p = locate_mafft(required=False, extra=extra)
    return {"mafft": None if p is None else process.capture_version(p, flags=VERSION_FLAGS)}


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    p = locate_mafft(required=False, extra=extra)
    return {
        "name": "mafft",
        "found": p is not None,
        "path": None if p is None else str(p),
        "version": None if p is None else process.capture_version(p, flags=VERSION_FLAGS),
    }


@dataclass
class AlignmentRun:
    """一次成功比对的可核对摘要（完整输出在 `out_path`）。"""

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
    strategy: str = "auto",
    threads: int = 0,
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> AlignmentRun:
    """`mafft [--thread n] --<strategy> --quiet <fasta>` → 比对 FASTA。"""
    src = Path(fasta)
    if not src.is_file() or not src.stat().st_size:
        raise ExternalToolError(f"输入 FASTA 不存在或为空：{src}")
    if strategy not in STRATEGIES:
        raise ExternalToolError(f"未知 MAFFT 策略：{strategy}（可选 {', '.join(STRATEGIES)}）")
    exe = locate_mafft(required=True, extra=extra)
    assert exe is not None
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [exe]
    if threads > 0:
        cmd += ["--thread", str(int(threads))]
    cmd += [f"--{strategy}", "--quiet", src]
    params: dict[str, object] = {
        "program": "mafft", "strategy": strategy, "threads": threads,
        "input": str(src),
    }
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False, stdout_path=out)
    run = AlignmentRun(out_path=out, n_sequences=0, seconds=res.seconds,
                       returncode=res.returncode, log_path=res.log_path,
                       params=params)
    if not res.ok:
        raise ExternalToolError("mafft 比对失败", cmd=res.cmd,
                                returncode=res.returncode, stderr_tail=res.stderr_tail)
    run.n_sequences = count_fasta(out)
    if run.n_sequences < 2:
        raise ExternalToolError(
            "mafft 返回 0 但输出不是有效比对（少于 2 条序列）",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail)
    return run


__all__ = [
    "MAFFT_ENV", "VERSION_FLAGS", "STRATEGIES", "DEFAULT_SEARCH_DIRS",
    "locate_mafft", "locate", "version", "version_info", "status",
    "AlignmentRun", "count_fasta", "run_alignment",
]

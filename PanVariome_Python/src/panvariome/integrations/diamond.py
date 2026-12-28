"""DIAMOND 可执行文件探测、建库、比对与结果解析。

原模块只有 locate/version/status；Phase 4 补上真正的 runner，供证据层复用。
命令口径照 DIAMOND 官方命令行：

* `diamond makedb --in <fasta> --db <prefix>`
* `diamond blastp --db <prefix> --query <fasta> --out <tsv> --outfmt 6 <字段...>`

`--outfmt 6` 的自定义字段必须作为 `6` 之后的**独立参数**传，不能整体加引号。
DIAMOND 不支持 BLAST 的 `qcovs`，这里只取两边都支持的字段；
`to_blast_table()` 明确地把 `qcovs` 记为 `qcovhsp`（best-HSP-only 口径），
才能复用 Module B 现有的 `rbh.classify()`，而不是重写一套判定。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import pandas as pd

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, ParseError

DIAMOND_ENV = ("PANVAR_DIAMOND", "DIAMOND_BIN")
VERSION_FLAGS = ("version",)

#: DIAMOND 支持、且证据层需要的 outfmt 6 字段（顺序即列序）。
DIAMOND_COLS: tuple[str, ...] = (
    "qseqid", "sseqid", "pident", "length", "qlen", "slen",
    "qcovhsp", "evalue", "bitscore",
)
NUMERIC_COLS: tuple[str, ...] = (
    "pident", "length", "qlen", "slen", "qcovhsp", "evalue", "bitscore",
)
OUTFMT6 = "6 " + " ".join(DIAMOND_COLS)

#: MCScanX 只认 BLAST m8 的 12 列；DIAMOND 可用同一 outfmt 直出。
MCSCANX_COLS: tuple[str, ...] = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
)
MCSCANX_OUTFMT = "6 " + " ".join(MCSCANX_COLS)

DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/diamond/bin",
)


def _extra_dirs(extra: Sequence[Path | str] | None) -> list[Path | str]:
    dirs: list[Path | str] = list(extra or ())
    try:
        from panvariome.core import apppaths

        for d in apppaths.tools_dirs():
            dirs.extend([d, d / "diamond" / "bin"] if "diamond" in d.name else [d])
    except Exception:  # noqa: BLE001
        pass
    dirs.extend(d for d in DEFAULT_SEARCH_DIRS if Path(d).is_dir())
    return dirs


# =============================================================================
# 探测（保留旧接口）
# =============================================================================

def locate_diamond(*, required: bool = False,
                   extra: Sequence[Path | str] | None = None,
                   prefer_bundled: bool = True) -> Path | None:
    """找 `diamond` 可执行文件；找不到返回 `None`（`required=False`）。

    用户配置由 `process.resolve_tool()` 统一处理（优先级最高）。
    `prefer_bundled=False` 跳过随包副本，用于内置副本在本机起不来时找退路。
    """
    return process.resolve_tool(
        "diamond", env_vars=DIAMOND_ENV, extra=_extra_dirs(extra),
        required=required, prefer_bundled=prefer_bundled)


def locate() -> Path | None:
    """兼容旧调用：等价于 `locate_diamond(required=False)`。"""
    return locate_diamond(required=False)


def version() -> str | None:
    """DIAMOND 版本行（找不到可执行文件时为 `None`）。"""
    p = locate()
    return None if p is None else process.capture_version(p, flags=VERSION_FLAGS)


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    """报告用版本信息（永不抛异常）。"""
    p = locate_diamond(required=False, extra=extra)
    return {"diamond": None if p is None else process.capture_version(p, flags=VERSION_FLAGS)}


def diamond_version() -> str:
    """DIAMOND 版本字符串（找不到可执行文件时为空串）。供 B1 指纹使用。"""
    return str(version() or "")


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    """doctor / GUI 工具状态用的单行记录，带 `name` 键。"""
    p = locate_diamond(required=False, extra=extra)
    return {
        "name": "diamond",
        "found": p is not None,
        "path": None if p is None else str(p),
        "version": None if p is None else process.capture_version(p, flags=VERSION_FLAGS),
    }


# =============================================================================
# 建库与比对
# =============================================================================

def db_file(prefix: Path | str) -> Path:
    """DIAMOND 的库文件路径：`--db` 给前缀时自动加 `.dmnd`。"""
    p = Path(prefix)
    return p if p.suffix.lower() == ".dmnd" else Path(str(p) + ".dmnd")


def clean_fasta_comments(path: Path | str, dest: Path | str) -> Path:
    """去掉 FASTA 中的 '#' 注释行，写出去重后的临时副本。

    BLAST 忽略注释行，DIAMOND 会直接报错；这里统一适配，不修改原始 FASTA。
    返回实际可用于 DIAMOND 的路径（无注释时原样返回入参）。
    """
    src = Path(path)
    target = Path(dest)
    with open(src, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    if not any(line.lstrip().startswith("#") for line in lines):
        return src
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8") as fh:
        fh.writelines(line for line in lines if not line.lstrip().startswith("#"))
    return target


@dataclass
class DbBuild:
    prefix: Path
    file: Path
    seconds: float = 0.0
    returncode: int = 0
    log_path: Path | None = None
    n_seq: int = 0
    reused: bool = False
    dbtype: str = "prot"

    def files(self) -> list[Path]:
        return [self.file] if self.file.is_file() else []

    def exists(self) -> bool:
        return self.file.is_file()

    def as_dict(self) -> dict[str, object]:
        return {
            "prefix": str(self.prefix), "file": str(self.file),
            "dbtype": self.dbtype, "n_seq": self.n_seq,
            "seconds": round(self.seconds, 3), "reused": self.reused,
            "log": str(self.log_path) if self.log_path else "",
        }


def _startup_failure(res: process.RunResult) -> bool:
    """这次失败是不是「进程根本没跑起来」，而不是 DIAMOND 报的参数/数据错误。

    加载器级失败（找不到 DLL、DllMain 失败、映像损坏）在 Windows 上返回
    NTSTATUS 码（0xC0000135 / 0xC0000142 / 0xC000007B），表现为瞬间退出且
    stdout / stderr 全空——DIAMOND 连 banner 都没写出来。
    """
    code = int(res.returncode or 0)
    if code == 0:
        return False
    if (code & 0xFFFFFFFF) < 0xC0000000:
        return False
    return not (res.stdout_tail or "").strip() and not (res.stderr_tail or "").strip()


def _retry_with_external(
    exe: Path,
    prefix: Path,
    build_input: Path | str,
    res: process.RunResult,
    log_path: Path | None,
    *,
    timeout: float | None,
    extra: Sequence[Path | str] | None,
) -> process.RunResult:
    """内置 DIAMOND 起不来时，换外部安装的 DIAMOND 重做一次 `makedb`。

    两次输入完全相同；同版本 DIAMOND 产出的 `.dmnd` 哈希一致，因此换用外部
    副本不改变结果，只是不让整批任务被一颗在本机无法加载的工具拖垮。
    换用过程写进原日志，回退明细单独落盘，事后可追溯。
    """
    alt = locate_diamond(required=False, extra=extra, prefer_bundled=False)
    if alt is None:
        return res
    try:
        if alt.resolve() == exe.resolve():
            return res
    except OSError:  # pragma: no cover - 路径刚好被删
        return res
    fallback_log = None if log_path is None else Path(log_path).with_name(
        Path(log_path).stem + ".fallback.log")
    if log_path is not None:
        with open(log_path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write("\n\n# 回退\n")
            fh.write(f"内置 DIAMOND（{exe}）异常退出：返回码 {res.returncode}，无任何输出。\n")
            fh.write(f"改用外部 DIAMOND（{alt}）重做 makedb；本次明细见 "
                     f"{fallback_log.name if fallback_log else '（未落盘）'}。\n")
    return process.run([alt, "makedb", "--in", build_input, "--db", prefix],
                       timeout=timeout or process.DEFAULT_TIMEOUT,
                       log_path=fallback_log, check=False)


def make_db(
    reference: Path | str,
    prefix: Path | str,
    *,
    dbtype: str = "prot",
    title: str = "",
    log_path: Path | None = None,
    timeout: float | None = None,
    reuse: bool = True,
    extra: Sequence[Path | str] | None = None,
) -> DbBuild:
    """`diamond makedb`：FASTA → `.dmnd` 库。

    `reuse=True` 且 `.dmnd` 已存在时直接复用（与 blast.make_db 同口径）。
    `dbtype` / `title` 仅为兼容 blast.make_db 调用签名；DIAMOND 库基于蛋白
    FASTA，`title` 不参与命令。
    """
    ref = Path(reference)
    if not ref.is_file() or not ref.stat().st_size:
        raise ExternalToolError(f"参考 FASTA 不存在或为空：{ref}")
    pre = Path(prefix)
    pre.parent.mkdir(parents=True, exist_ok=True)
    target = db_file(pre)
    from panvariome.integrations.blast import count_fasta_records

    n_seq = count_fasta_records(ref)
    if reuse and target.is_file():
        return DbBuild(prefix=pre, file=target, n_seq=n_seq,
                       reused=True, dbtype=dbtype)
    exe = locate_diamond(required=True, extra=extra)
    assert exe is not None
    # DIAMOND 不接受 FASTA 中的 '#' 注释行（BLAST 会忽略）；写临时副本。
    build_input = clean_fasta_comments(ref, pre.parent / f"{pre.name}.clean.fa")
    cmd = [exe, "makedb", "--in", build_input, "--db", pre]
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False)
    if not res.ok and _startup_failure(res):
        # 随包副本在本机没跑起来（加载器错误 / 被安全软件打断）：换外部 DIAMOND 再来一次。
        res = _retry_with_external(exe, pre, build_input, res, log_path,
                                   timeout=timeout, extra=extra)
    build = DbBuild(prefix=pre, file=target, seconds=res.seconds,
                    returncode=res.returncode, log_path=res.log_path,
                    n_seq=n_seq, dbtype=dbtype)
    if not res.ok:
        raise ExternalToolError(
            f"diamond makedb 失败（返回码 {res.returncode}）", cmd=res.cmd,
            returncode=res.returncode, stderr_tail=res.stderr_tail)
    if not build.file.is_file():
        raise ExternalToolError("diamond makedb 返回 0 但没有写出 .dmnd 库",
                                cmd=res.cmd, returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    return build


@dataclass
class DiamondRun:
    out_path: Path
    n_hits: int
    seconds: float
    returncode: int
    log_path: Path | None
    params: dict[str, object]

    def as_dict(self) -> dict[str, object]:
        return {
            "out": str(self.out_path), "n_hits": self.n_hits,
            "seconds": round(self.seconds, 3), "returncode": self.returncode,
            "log": str(self.log_path) if self.log_path else "",
            "params": dict(self.params),
        }


def run_blastp(
    query: Path | str,
    db_prefix: Path | str,
    out_path: Path | str,
    *,
    evalue: float = 1e-5,
    max_target_seqs: int = 0,
    max_hsps: int = 1,
    threads: int = 2,
    seg: str = "yes",
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
    outfmt: str | None = None,
) -> DiamondRun:
    """`diamond blastp`：`--outfmt 6`（默认 9 列）写到 `out_path`。

    `outfmt` 传入时按给定字段输出（例如 MCScanX 的 12 列），默认不变。

    `max_target_seqs=0` 表示报告全部命中（DIAMOND `-k0`），与本项目
    「不做 top-hit 截断」的口径一致。

    `max_hsps` / `seg` 为兼容 blast.run_blastp 调用签名而接受：
    DIAMOND 每个 (query, subject) 对天然只输出最佳 HSP，等价于 max_hsps=1；
    其余值由下游 `dedup_pairs` 兜底。二者写入 params 以便报告可追溯。
    """
    q = Path(query)
    if not q.is_file() or not q.stat().st_size:
        raise ExternalToolError(f"query FASTA 不存在或为空：{q}")
    exe = locate_diamond(required=True, extra=extra)
    assert exe is not None
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    # DIAMOND 要求 query 首行必须是 '>'/'@'；'#' 注释行写临时副本去掉。
    q = clean_fasta_comments(q, out.parent / f"{out.stem}.query.clean.fa")
    outfmt_text = outfmt or OUTFMT6
    params: dict[str, object] = {
        "program": "diamond blastp",
        "outfmt": outfmt_text,
        "evalue": evalue,
        "max_target_seqs": max_target_seqs,
        "max_hsps": max_hsps,
        "seg": seg,
        "threads": threads,
        "max_hsps_note": "DIAMOND 每个 query-subject 对仅输出最佳 HSP，等价 max_hsps=1",
    }
    cmd = [
        exe, "blastp", "--db", db_file(db_prefix), "--query", q,
        "--out", out, "--outfmt", *outfmt_text.split(),
        "--evalue", f"{evalue:g}",
        "--max-target-seqs", str(max(0, max_target_seqs)),
        "--threads", str(max(1, threads)),
    ]
    res = process.run(cmd, timeout=timeout or process.DEFAULT_TIMEOUT,
                      log_path=log_path, check=False)
    run = DiamondRun(out_path=out, n_hits=0, seconds=res.seconds,
                     returncode=res.returncode, log_path=res.log_path, params=params)
    if not res.ok:
        raise ExternalToolError("diamond blastp 失败", cmd=res.cmd,
                                returncode=res.returncode, stderr_tail=res.stderr_tail)
    if not out.exists():
        raise ExternalToolError("diamond blastp 返回 0 但没有写出结果文件",
                                cmd=res.cmd, returncode=res.returncode,
                                stderr_tail=res.stderr_tail)
    run.n_hits = count_lines(out)
    return run


def count_lines(path: Path | str) -> int:
    n = 0
    with open(path, "rb") as fh:
        for line in fh:
            if line.strip():
                n += 1
    return n


# =============================================================================
# 解析与 BLAST 列适配
# =============================================================================

def read_mcscanx_table(path: Path | str) -> pd.DataFrame:
    """读取 MCScanX 所需的 12 列 m8；列数不对抛 `ParseError`。"""
    p = Path(path)
    if not p.is_file():
        raise ParseError(f"DIAMOND 结果文件不存在：{p}")
    rows: list[list[str]] = []
    bad: tuple[int, str] | None = None
    with open(p, "r", encoding="utf-8", errors="replace", newline="") as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != len(MCSCANX_COLS) and bad is None:
                bad = (lineno, line[:160])
            rows.append(parts)
    if bad is not None:
        raise ParseError(
            f"{p.name} 第 {bad[0]} 行的列数不是 {len(MCSCANX_COLS)}；"
            f"应为 MCScanX 12 列 m8。内容：{bad[1]}")
    df = pd.DataFrame(rows, columns=list(MCSCANX_COLS))
    for col in ("pident", "length", "mismatch", "gapopen", "qstart", "qend",
                "sstart", "send", "evalue", "bitscore"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def run_mcscanx_blastp(
    query: Path | str,
    db_prefix: Path | str,
    out_path: Path | str,
    *,
    evalue: float = 1e-5,
    max_target_seqs: int = 5,
    threads: int = 2,
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> DiamondRun:
    """为 MCScanX 生成 12 列 m8（默认每 query 保留 top 5）。"""
    return run_blastp(
        query, db_prefix, out_path,
        evalue=evalue, max_target_seqs=max_target_seqs, threads=threads,
        log_path=log_path, timeout=timeout, extra=extra,
        outfmt=MCSCANX_OUTFMT)


def empty_table() -> pd.DataFrame:
    dtypes: dict[str, object] = {c: "float64" for c in NUMERIC_COLS}
    dtypes["qseqid"] = object
    dtypes["sseqid"] = object
    return pd.DataFrame({k: pd.Series(dtype=v) for k, v in dtypes.items()},
                        columns=list(DIAMOND_COLS))


def read_table(path: Path | str) -> pd.DataFrame:
    """读 DIAMOND 的 `--outfmt 6` 结果；空文件 = 正常零命中。"""
    p = Path(path)
    if not p.is_file():
        raise ParseError(f"DIAMOND 结果文件不存在：{p}")
    rows: list[list[str]] = []
    bad: tuple[int, str] | None = None
    with open(p, "r", encoding="utf-8", errors="replace", newline="") as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != len(DIAMOND_COLS) and bad is None:
                bad = (lineno, line[:160])
            rows.append(parts)
    if bad is not None:
        raise ParseError(
            f"{p.name} 第 {bad[0]} 行的列数不是 {len(DIAMOND_COLS)}；"
            f"请确认 --outfmt 字段与 DIAMOND_COLS 一致。该行内容：{bad[1]}")
    if not rows:
        return empty_table()
    df = pd.DataFrame(rows, columns=list(DIAMOND_COLS))
    for c in NUMERIC_COLS:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def to_blast_table(df: pd.DataFrame) -> pd.DataFrame:
    """适配成 Module B 的 BLAST 10 列契约，供 `rbh.classify()` 直接复用。

    DIAMOND 没有 `qcovs`；runner 只取每个 query-subject 对的最佳 HSP，
    因此这里把 `qcovs` 记为 `qcovhsp` 并在 provenance 里注明口径。
    """
    from panvariome.integrations.blast import BLAST_COLS

    out = df.copy()
    out["qcovs"] = out.get("qcovhsp")
    return out.reindex(columns=list(BLAST_COLS))


__all__ = [
    "DIAMOND_ENV", "DIAMOND_COLS", "NUMERIC_COLS", "OUTFMT6",
    "MCSCANX_COLS", "MCSCANX_OUTFMT", "read_mcscanx_table", "run_mcscanx_blastp",
    "DEFAULT_SEARCH_DIRS",
    "locate_diamond", "locate", "version", "version_info", "diamond_version", "status",
    "db_file", "clean_fasta_comments", "DbBuild", "make_db", "DiamondRun", "run_blastp", "count_lines",
    "empty_table", "read_table", "to_blast_table",
]

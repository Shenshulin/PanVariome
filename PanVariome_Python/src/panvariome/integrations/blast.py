"""BLAST+（`blastp` / `makeblastdb`）的调用与输出解析。

职责边界（这个模块**只做两件事**）
----------------------------------
1. 建库、跑 `blastp`、把输出读成 `DataFrame`；
2. 报告工具路径与版本。

**不做同源分类、不做阈值过滤后的语义解释**。判定逻辑在各自的 homology 模块里，
是纯函数、可单测、不碰外部工具。把两者混在一起会重演 R 版的老问题：
算法逻辑埋在一个 300 行的 `system2()` 调用旁边，换个阈值就要翻整段代码。

与 `integrations.diamond` 的关系
--------------------------------
两者都是「比对器」，但**不能互相替代**：
* DIAMOND 是 `pangenome`（OG 构建）的主引擎，速度快、灵敏度换速度；
* BLASTP 是 Module B 的主引擎，任务书要求「BLASTP 正反向比对」，
  且明确「BLAST/HMMER 路径可配置」。

所以这里独立一套，输出列也独立定义（`BLAST_COLS`），不复用 DIAMOND 的列名，
避免「以为是同一个表」而误接。

输出格式（写死，改它要先改下游）
--------------------------------
`-outfmt 6` 的字段顺序即 `BLAST_COLS` 的顺序。选这 10 列的理由：

| 列 | 谁用 |
|---|---|
| `qseqid` / `sseqid` | RBH 判定（谁对谁） |
| `bitscore` | 排序与 tie-break 的第一关键字 |
| `evalue` | 显著性阈值 + tie-break 第二关键字 |
| `pident` | 附加阈值 `min_identity` |
| `qcovhsp` | 附加阈值 `min_qcov`（比对区间覆盖 query 的比例） |
| `qcovs` | 诊断用（跨 HSP 汇总覆盖度），不参与筛选 |
| `length` / `qlen` / `slen` | 报告里的长度合理性检查 |
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import pandas as pd

from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, PanVariomeError, ParseError

#: `blastp` 可执行文件的环境变量（前者为本项目命名，后者为通用命名）
BLASTP_ENV = ("PANVAR_BLASTP", "BLASTP_BIN")
#: `makeblastdb`
MAKEBLASTDB_ENV = ("PANVAR_MAKEBLASTDB", "MAKEBLASTDB_BIN")

#: 版本开关。BLAST+ 认**单横线** `-version`（`--version` 会报 unrecognized option）
BLASTP_VERSION_FLAGS = ("-version",)
MAKEBLASTDB_VERSION_FLAGS = ("-version",)

#: `-outfmt 6` 的字段顺序。**改动这里必须同步改 `read_table()` 的断言**
BLAST_COLS: tuple[str, ...] = (
    "qseqid", "sseqid", "pident", "length", "qlen", "slen",
    "qcovs", "qcovhsp", "evalue", "bitscore",
)

#: 数值列（读进来就转 float，避免下游到处 `astype`）
NUMERIC_COLS: tuple[str, ...] = (
    "pident", "length", "qlen", "slen", "qcovs", "qcovhsp", "evalue", "bitscore",
)

#: outfmt 参数字符串（`-outfmt "6 qseqid sseqid ..."`）
OUTFMT6 = "6 " + " ".join(BLAST_COLS)

#: 找不到随包工具时的兜底搜索目录（TBtools 常见安装位置）
DEFAULT_SEARCH_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/blast/bin",
)

#: 建库产物扩展名（`-out` 给前缀，BLAST 自己加这三个）
DB_SUFFIXES = (".pin", ".psq", ".phr")


# =============================================================================
# 探测
# =============================================================================


def _packaged_dirs() -> list[Path]:
    """随包 tools/ 目录（打包后由 apppaths 解析；开发形态下通常为空）。"""
    try:
        from panvariome.core import apppaths

        out: list[Path] = []
        for d in apppaths.tools_dirs():
            out.extend([d, d / "blast" / "bin"] if "blast" in d.name else [d])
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


def locate_blastp(*, required: bool = True,
                  extra: Sequence[Path | str] | None = None) -> Path | None:
    """找 `blastp`。用户配置由 `process.resolve_tool()` 统一处理。"""
    return process.resolve_tool(
        "blastp", env_vars=BLASTP_ENV, extra=_extra_dirs(extra), required=required)


def locate_makeblastdb(*, required: bool = True,
                       extra: Sequence[Path | str] | None = None) -> Path | None:
    """找 `makeblastdb`。用户配置由 `process.resolve_tool()` 统一处理。"""
    return process.resolve_tool(
        "makeblastdb", env_vars=MAKEBLASTDB_ENV, extra=_extra_dirs(extra),
        required=required)


def tools(*, required: bool = True,
          extra: Sequence[Path | str] | None = None) -> dict[str, process.ToolSpec]:
    """一次拿到两个工具（`{"blastp": ..., "makeblastdb": ...}`）。

    两个都必需：只跑比对不建库时理论上可以只要 `blastp`，但本项目一律走建库
    路线（多物种复用同一个库），缺一个就是配置错误，早报比晚报好。
    """
    bp = process.find_tool("blastp", env_vars=BLASTP_ENV, extra=_extra_dirs(extra),
                           required=required, version_flags=BLASTP_VERSION_FLAGS)
    md = process.find_tool("makeblastdb", env_vars=MAKEBLASTDB_ENV,
                           extra=_extra_dirs(extra), required=required,
                           version_flags=MAKEBLASTDB_VERSION_FLAGS)
    out: dict[str, process.ToolSpec] = {}
    if bp is not None:
        out["blastp"] = bp
    if md is not None:
        out["makeblastdb"] = md
    return out


def version_info(*, extra: Sequence[Path | str] | None = None) -> dict[str, str | None]:
    """两个工具的版本行（找不到时值为 `None`，不抛异常）—— 写报告用。"""
    info: dict[str, str | None] = {}
    for name, envs, flags in (
        ("blastp", BLASTP_ENV, BLASTP_VERSION_FLAGS),
        ("makeblastdb", MAKEBLASTDB_ENV, MAKEBLASTDB_VERSION_FLAGS),
    ):
        try:
            spec = process.find_tool(name, env_vars=envs, extra=_extra_dirs(extra),
                                     required=True, version_flags=flags)
        except PanVariomeError:
            info[name] = None
            continue
        info[name] = spec.probe_version() if spec else None
    return info


def status(*, extra: Sequence[Path | str] | None = None) -> dict[str, object]:
    """`doctor` 用的体检结果（永不抛异常）。"""
    rows = process.probe_all([
        ("blastp", BLASTP_ENV, BLASTP_VERSION_FLAGS),
        ("makeblastdb", MAKEBLASTDB_ENV, MAKEBLASTDB_VERSION_FLAGS),
    ])
    # 常见目录不在 PATH 上时补一轮（probe_all 只查 PATH 与普通路径）
    for row in rows:
        if not row["found"]:
            name = str(row["name"])
            try:
                p = process.resolve_tool(name, env_vars=(), extra=_extra_dirs(extra),
                                         required=True)
            except PanVariomeError:
                continue
            flags = BLASTP_VERSION_FLAGS if name == "blastp" else MAKEBLASTDB_VERSION_FLAGS
            row.update({"found": True, "path": str(p),
                        "version": process.capture_version(p, flags=flags) or ""})
    return {str(r["name"]): r for r in rows}


# =============================================================================
# 建库
# =============================================================================


@dataclass(slots=True)
class DbBuild:
    """一次建库的结果。`prefix` 是 `-out` 给的前缀，不是文件路径。"""

    prefix: Path
    n_seq: int = 0
    seconds: float = 0.0
    log_path: Path | None = None
    reused: bool = False
    dbtype: str = "prot"
    title: str = ""

    def files(self) -> list[Path]:
        """实际存在的库文件（v5 是 `.pdb/.pot/.ptf/.pto/.phr`，v4 是 `.pin/.psq/.phr`）。"""
        out: list[Path] = []
        parent = self.prefix.parent
        stem = self.prefix.name
        for suf in (".pdb", ".pot", ".ptf", ".pto", ".phr", ".pin", ".psq"):
            p = parent / f"{stem}{suf}"
            if p.exists():
                out.append(p)
        return out

    def exists(self) -> bool:
        return bool(self.files())

    def as_dict(self) -> dict[str, object]:
        return {
            "prefix": str(self.prefix), "dbtype": self.dbtype, "title": self.title,
            "n_seq": self.n_seq, "seconds": round(self.seconds, 3),
            "reused": self.reused,
            "log": str(self.log_path) if self.log_path else "",
        }


def count_fasta_records(path: Path | str) -> int:
    """数 FASTA 的 `>` 行（`makeblastdb` 的 `-parse_seqids` 会因重复 ID 直接失败，
    所以这里不依赖它，自己数一遍用于报告）。"""
    n = 0
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                n += 1
    return n


def find_non_ascii_defline(path: Path, *, max_lines: int = 20000) -> str | None:
    """找第一条含非 ASCII 字符的 defline，返回样例；没有则返回 None。

    单独抽出来是为了把「BLAST 建库失败」变成一句人话：
    TBtools 的 makeblastdb（2.12.0 Windows）遇到 header 带 UTF-8 中文会报
    `does not match input format type, default input type is FASTA`，
    用户完全猜不到是自己 FASTA 的描述里有中文。
    """
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for _ in range(max_lines):
                line = fh.readline()
                if not line:
                    break
                if line.startswith(">") and not line.isascii():
                    return line.strip()[:120]
    except OSError:
        return None
    return None


def make_db(
    fasta: Path,
    prefix: Path,
    *,
    dbtype: str = "prot",
    title: str = "",
    log_path: Path | None = None,
    timeout: float | None = None,
    reuse: bool = True,
    extra: Sequence[Path | str] | None = None,
) -> DbBuild:
    """建库。`prefix` 是输出前缀（BLAST 会自己加扩展名）。

    `reuse=True` 且库文件已存在时直接复用 —— 同一份蛋白组在同一轮里会被正反向
    各用一次，建两次库是纯浪费。

    Raises
    ------
    ExternalToolError
        建库失败（常见：FASTA 里有重复 ID 且开了 `-parse_seqids`、序列非法字符）。
    """
    fasta = Path(fasta)
    prefix = Path(prefix)
    if not fasta.is_file():
        raise PanVariomeError(f"建库输入不存在：{fasta}")

    # 先给可操作的报错，别让用户对着 BLAST 的含糊提示猜
    bad = find_non_ascii_defline(fasta)
    if bad is not None:
        raise PanVariomeError(
            f"FASTA 的 header 含非 ASCII 字符，BLAST+ 无法建库：{bad}\n"
            f"处理办法：用 `panvariome homology clean` 生成纯净蛋白组"
            f"（它会把描述转成 ASCII），或先把 header 改成英文/数字。")

    build = DbBuild(prefix=prefix, dbtype=dbtype, title=title or fasta.stem)
    if reuse and build.exists():
        build.reused = True
        build.n_seq = count_fasta_records(fasta)
        return build

    exe = locate_makeblastdb(extra=extra)
    assert exe is not None  # required=True 时不会走到这里

    prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "-in", fasta, "-dbtype", dbtype, "-out", prefix,
           "-title", build.title]
    res = process.run(
        cmd, timeout=timeout if timeout is not None else process.DEFAULT_TIMEOUT,
        log_path=log_path, check=False,
    )
    build.seconds = res.seconds
    build.log_path = res.log_path

    if not res.ok:
        raise ExternalToolError(
            f"makeblastdb 建库失败（输入 {fasta.name}）",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    if not build.exists():
        raise ExternalToolError(
            f"makeblastdb 返回 0 但没有生成库文件（前缀 {prefix}）",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    build.n_seq = count_fasta_records(fasta)
    return build


# =============================================================================
# 比对
# =============================================================================


@dataclass(slots=True)
class BlastRun:
    """一次 `blastp` 调用的结果。"""

    out_path: Path
    params: dict[str, object] = field(default_factory=dict)
    seconds: float = 0.0
    returncode: int = 0
    log_path: Path | None = None
    n_hits: int = 0
    cmd: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return {
            "out": str(self.out_path), "n_hits": self.n_hits,
            "seconds": round(self.seconds, 3), "returncode": self.returncode,
            "log": str(self.log_path) if self.log_path else "",
            "params": dict(self.params),
        }


def run_blastp(
    query: Path,
    db_prefix: Path,
    out_path: Path,
    *,
    evalue: float = 1e-5,
    max_target_seqs: int = 5000,
    max_hsps: int = 1,
    threads: int = 2,
    seg: str = "yes",
    log_path: Path | None = None,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
    compress: bool = False,
) -> BlastRun:
    """跑一次 `blastp`，输出 `-outfmt 6` 到 `out_path`。

    `max_target_seqs` 的语义要清楚：**它是「保留多少条命中」，不是「取最佳」**。
    这里给到 5000，是为了让 RBH 判定能看到全部候选（任务书 B1 明确「保留全部
    候选，不能只留 RBH」）。真正的筛选在判定层，不在这里。

    `max_hsps` **必须显式给**：BLAST+ 的默认值是 0，含义是「不限制」而不是
    「只留最佳」（实测 mini 样本 192 个 query-subject 对输出 959 行，最多的一对
    有 13 个 HSP）。一个基因被拆成十几个 HSP 后，下游既要面对 5 倍的文件，
    又要在同一对上重复做 tie-break。取 1 时 BLAST 保留评分最高的那个 HSP ——
    正是判定需要的。

    `seg=yes` 是 BLAST 默认值，显式写出来是为了让参数记录完整、可复现 ——
    关掉 SEG 会显著增加低复杂度区带来的假阳性同源。
    """
    query = Path(query)
    out_path = Path(out_path)
    if not query.is_file():
        raise PanVariomeError(f"query 文件不存在：{query}")
    if not query.stat().st_size:
        raise PanVariomeError(f"query 文件为空：{query}")

    exe = locate_blastp(extra=extra)
    assert exe is not None

    out_path.parent.mkdir(parents=True, exist_ok=True)
    params: dict[str, object] = {
        "program": "blastp",
        "outfmt": OUTFMT6,
        "evalue": evalue,
        "max_target_seqs": max_target_seqs,
        "max_hsps": max_hsps,
        "num_threads": threads,
        "seg": seg,
        "compress_based_on_query": compress,
    }
    cmd = [
        exe, "-query", query, "-db", db_prefix, "-out", out_path,
        "-outfmt", OUTFMT6,
        "-evalue", f"{evalue:g}",
        "-max_target_seqs", str(max_target_seqs),
        "-max_hsps", str(max(1, max_hsps)),
        "-num_threads", str(max(1, threads)),
        "-seg", seg,
    ]
    res = process.run(
        cmd, timeout=timeout if timeout is not None else process.DEFAULT_TIMEOUT,
        log_path=log_path, check=False,
    )
    run = BlastRun(out_path=out_path, params=params, seconds=res.seconds,
                   returncode=res.returncode, log_path=res.log_path, cmd=cmd)

    if not res.ok:
        raise ExternalToolError(
            f"blastp 失败（query {query.name}）",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    if not out_path.exists():
        # BLAST 在「没有任何命中」时**仍会创建空的 -out 文件**；文件不存在说明
        # 它根本没跑到写输出这一步，属于异常，不能当「零命中」处理。
        raise ExternalToolError(
            f"blastp 返回 0 但没有写出结果文件：{out_path}",
            cmd=res.cmd, returncode=res.returncode, stderr_tail=res.stderr_tail,
        )
    run.n_hits = count_lines(out_path)
    return run


def count_lines(path: Path | str) -> int:
    """数非空行（`-outfmt 6` 一行一条命中）。"""
    n = 0
    with open(path, "rb") as fh:
        for line in fh:
            if line.strip():
                n += 1
    return n


# =============================================================================
# 解析
# =============================================================================


def empty_table() -> pd.DataFrame:
    """空命中表（列齐全、类型正确），下游不必为「零命中」写特例。"""
    dtypes = {c: "float64" for c in NUMERIC_COLS}
    dtypes["qseqid"] = object
    dtypes["sseqid"] = object
    return pd.DataFrame({k: pd.Series(dtype=v) for k, v in dtypes.items()},
                        columns=list(BLAST_COLS))


def read_table(path: Path | str) -> pd.DataFrame:
    """读 `-outfmt 6` 输出。

    三种「空」要分开：
    * 文件不存在 → 调用方的问题，抛 `ParseError`；
    * 文件存在但零字节 / 全空行 → **正常的「无命中」**，返回空表；
    * 列数对不上 → 输出被截断或 outfmt 配错，抛 `ParseError` 并给出首个坏行号。

    Raises
    ------
    ParseError
        文件不存在、或某行列数不等于 `len(BLAST_COLS)`。
    """
    p = Path(path)
    if not p.is_file():
        raise ParseError(f"BLAST 结果文件不存在：{p}")

    rows: list[list[str]] = []
    bad: tuple[int, str] | None = None
    with open(p, "r", encoding="utf-8", errors="replace", newline="") as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != len(BLAST_COLS) and bad is None:
                bad = (lineno, line[:160])
            rows.append(parts)

    if bad is not None:
        raise ParseError(
            f"{p.name} 第 {bad[0]} 行的列数不是 {len(BLAST_COLS)}"
            f"（实际 {len(bad[1].split(chr(9)))}）；"
            f"请确认 -outfmt 与本模块的 BLAST_COLS 一致。该行内容：{bad[1]}"
        )
    if not rows:
        return empty_table()

    df = pd.DataFrame(rows, columns=list(BLAST_COLS))
    for c in NUMERIC_COLS:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


__all__ = [
    "BLASTP_ENV", "MAKEBLASTDB_ENV", "BLAST_COLS", "NUMERIC_COLS", "OUTFMT6",
    "DB_SUFFIXES", "DEFAULT_SEARCH_DIRS",
    "locate_blastp", "locate_makeblastdb", "tools", "version_info", "status",
    "DbBuild", "make_db", "count_fasta_records",
    "BlastRun", "run_blastp", "count_lines",
    "empty_table", "read_table",
]

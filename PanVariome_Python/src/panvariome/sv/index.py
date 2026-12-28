"""索引构建：把 `.out` + GFF 写成一个 SQLite 星型库。

R 源：`R/upload_index.R::gb_build_index`（DDL 见 `.GB_INDEX_DDL`）。

为什么 DDL 要逐字照抄
--------------------
所有页面查询（`R/query.R`）都是对着这些表写的。列名、列序、类型只要有一处不同，
`SELECT` 就会在运行时才炸，而且「看起来能跑」的偏差最难查。所以：

* 表结构与 R 版**逐字一致**（包括 `sharing_hist` 无主键、`sv_shared` 由 CTAS 生成）；
* 索引名一致（`idx_sv_chr` 等 6 个 + 共享表 2 个），既有运维脚本可以直接复用；
* 聚合口径一致（分位数用线性插值，与 R `quantile()` 默认的 type 7 一致）。

与 R 版的**有意差异**（都只影响安全性与可观测性，不影响任何数字）
--------------------------------------------------------------
1. `overwrite=False` 时拒绝覆盖已有库；R 版是直接 `unlink()` 再建。
2. 建库过程分块读入（`chunk_rows`），峰值内存与样本数无关。
3. `meta` 多写 3 个键（`edition` / `detail_types` / `syri_version`），R 版写 11 个键；
   逐值比对时只比 R 版那 11 个。
4. 失败时删除半成品库（R 版也删），并把异常信息放进 `message`。
"""

from __future__ import annotations

import gzip
import sqlite3
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Sequence

import numpy as np
import pandas as pd

from panvariome.logging import get_logger
from panvariome.sv.filter import DROP_SNP
from panvariome.sv.gff import GffAnnotation, read_gff
from panvariome.sv.parser import gb_sample_name, iter_detail, iter_sv_table

log = get_logger(__name__)

ProgressFn = Callable[[float, str], None]

#: 11 张表的 DDL —— 与 `R/upload_index.R::.GB_INDEX_DDL` 逐字一致，改这里等于改库格式
DDL: tuple[str, ...] = (
    """CREATE TABLE sv (
     sample TEXT NOT NULL,
     chr    TEXT,
     start  INTEGER,
     end    INTEGER,
     type   TEXT NOT NULL,
     class  TEXT NOT NULL,
     len    REAL,
     id     TEXT)""",
    """CREATE TABLE gene (
     gene   TEXT NOT NULL,
     chr    TEXT NOT NULL,
     start  INTEGER NOT NULL,
     end    INTEGER NOT NULL,
     strand TEXT)""",
    "CREATE TABLE cds  (chr TEXT, start INTEGER, end INTEGER)",
    "CREATE TABLE utr5 (chr TEXT, start INTEGER, end INTEGER)",
    "CREATE TABLE utr3 (chr TEXT, start INTEGER, end INTEGER)",
    """CREATE TABLE agg_sample (
     sample TEXT NOT NULL, n_total INTEGER, n_SR INTEGER, n_AL INTEGER,
     n_ShV INTEGER, n_NOTAL INTEGER, n_SNP INTEGER)""",
    """CREATE TABLE agg_sample_type_chr (
     sample TEXT, class TEXT, type TEXT, chr TEXT, n INTEGER)""",
    """CREATE TABLE agg_sample_type_len (
     sample TEXT, type TEXT, n INTEGER, min REAL, q1 REAL, median REAL,
     q3 REAL, max REAL, total_bp REAL)""",
    """CREATE TABLE agg_sample_len (
     sample TEXT, n INTEGER, p0 REAL, p10 REAL, p25 REAL, p50 REAL,
     p75 REAL, p90 REAL, p100 REAL)""",
    """CREATE TABLE sv_detail (
     sample TEXT, ChrA TEXT, StartA INTEGER, EndA INTEGER,
     ChrB TEXT, StartB INTEGER, EndB INTEGER,
     ID TEXT, Parent TEXT, Type TEXT, DupType TEXT)""",
    # R 版没有这条 DDL：它的 `sharing_hist` 是 `dbWriteTable()` 隐式建的。
    # 显式写出来，表结构才可读（列与既有库一致，无主键）。
    "CREATE TABLE sharing_hist (n_samples INTEGER, n_distinct INTEGER)",
    "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)",
)

#: 6 个普通索引（名字与 R 版一致）
INDEX_DDL: tuple[str, ...] = (
    "CREATE INDEX idx_sv_chr    ON sv(chr, start, end)",
    "CREATE INDEX idx_sv_sample ON sv(sample)",
    "CREATE INDEX idx_sv_len    ON sv(len)",
    "CREATE INDEX idx_gene_id   ON gene(gene)",
    "CREATE INDEX idx_gene_chr  ON gene(chr, start, end)",
    "CREATE INDEX idx_detail_sm ON sv_detail(sample)",
)

#: 共享 SV：位置 + 长度 + 类型严格相等即同一条，只物化 n>=2
SHARED_DDL: tuple[str, ...] = (
    """CREATE TABLE sv_shared AS
         SELECT chr, start, end, type, len, COUNT(DISTINCT sample) AS n_samples
         FROM sv
         WHERE chr IS NOT NULL AND start IS NOT NULL AND end IS NOT NULL AND len IS NOT NULL
         GROUP BY chr, start, end, type, len
         HAVING COUNT(DISTINCT sample) >= 2""",
    "CREATE INDEX idx_shared_n   ON sv_shared(n_samples)",
    "CREATE INDEX idx_shared_chr ON sv_shared(chr, start, end)",
)

#: 版本口径（`edition` 决定明细里放哪些大类）
EDITIONS: dict[str, tuple[str, ...]] = {
    "local": ("SR", "AL", "NOTAL"),
    "online": ("SR", "NOTAL"),
}

#: 一次 executemany 的行数（太小慢、太大占内存；50k 实测最平衡）
INSERT_BATCH = 50_000

#: 分摊到磁盘的提交间隔（行数），避免单个 3,000 万行事务把页缓存拖死
COMMIT_EVERY = 2_000_000


@dataclass(frozen=True, slots=True)
class IndexBuildResult:
    """建库结果（对应 R 版 `gb_build_index()` 的 list）。"""

    ok: bool
    message: str = ""
    db_path: Path | None = None
    n_samples: int = 0
    n_total: int = 0
    n_genes: int = 0
    n_shared: int = 0
    n_distinct: int = 0
    n_coord: int = 0
    n_snp: int = 0
    n_detail: int = 0
    gff_ok: bool = False
    elapsed: float = 0.0
    samples: tuple[str, ...] = field(default=())

    def as_dict(self) -> dict[str, object]:
        return {
            "ok": self.ok, "message": self.message, "db_path": self.db_path,
            "n_samples": self.n_samples, "n_total": self.n_total,
            "n_genes": self.n_genes, "n_shared": self.n_shared,
            "n_distinct": self.n_distinct, "n_coord": self.n_coord,
            "n_snp": self.n_snp, "n_detail": self.n_detail,
            "gff_ok": self.gff_ok, "elapsed": round(self.elapsed, 2),
            "samples": list(self.samples),
        }


@dataclass(frozen=True, slots=True)
class GffValidation:
    """GFF 与 SV 库/输出染色体的匹配校验结果。"""

    ok: bool
    message: str = ""
    n_genes: int = 0
    n_cds: int = 0
    n_utr5: int = 0
    n_utr3: int = 0
    gff_chrs: tuple[str, ...] = ()
    sv_chrs: tuple[str, ...] = ()
    matched_chrs: tuple[str, ...] = ()
    gff_only_chrs: tuple[str, ...] = ()
    sv_only_chrs: tuple[str, ...] = ()
    gff: GffAnnotation | None = field(default=None, repr=False, compare=False)


# =============================================================================
# 写入
# =============================================================================

def _insert(conn: sqlite3.Connection, table: str, df: pd.DataFrame) -> int:
    """按表列序写入（NaN / pd.NA 一律落成 NULL）。"""
    if df is None or len(df) == 0:
        return 0
    cols = list(df.columns)
    sql = f"INSERT INTO {table} ({', '.join(cols)}) VALUES ({', '.join(['?'] * len(cols))})"
    total = len(df)
    for start in range(0, total, INSERT_BATCH):
        block = df.iloc[start:start + INSERT_BATCH].astype(object)
        block = block.where(pd.notna(block), None)
        conn.executemany(sql, block.itertuples(index=False, name=None))
    return total


def _insert_annotation(conn: sqlite3.Connection, gff: GffAnnotation | None) -> int:
    """把已解析的 GFF 注释写入 gene/cds/utr5/utr3 四表，返回基因数。"""
    n_genes = 0
    if gff is None or not gff.ok:
        return n_genes
    g = gff.genes
    if g is not None and len(g):
        _insert(conn, "gene", pd.DataFrame({
            "gene": g["gene"].astype("object"),
            "chr": g["chr"].astype("object"),
            "start": g["start"].astype("int64"),
            "end": g["end"].astype("int64"),
            "strand": g["strand"].astype("object"),
        }))
        n_genes = len(g)
    for name, feat in (("cds", gff.cds), ("utr5", gff.utr5), ("utr3", gff.utr3)):
        if feat is not None and len(feat):
            _insert(conn, name, pd.DataFrame({
                "chr": feat["chr"].astype("object"),
                "start": feat["start"].astype("int64"),
                "end": feat["end"].astype("int64"),
            }))
    return n_genes


def sv_output_chromosomes(paths: Sequence[str | Path]) -> set[str]:
    """从 `.out` 的 ChrA 列收集非空染色体名（仅用于 GFF 预校验）。"""
    chrs: set[str] = set()
    for raw in paths:
        p = Path(raw)
        opener = gzip.open if p.suffix.lower() == ".gz" else open
        with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                first = line.split("\t", 1)[0].strip()
                if first and first not in (".", "-", "NA"):
                    chrs.add(first)
    return chrs


def db_sv_chromosomes(db_path: str | Path) -> list[str]:
    """读取索引库 `sv.chr` 的去重染色体列表。"""
    conn = sqlite3.connect(Path(db_path))
    try:
        rows = conn.execute(
            "SELECT DISTINCT chr FROM sv WHERE chr IS NOT NULL AND TRIM(chr) <> '' "
            "ORDER BY chr"
        ).fetchall()
    finally:
        conn.close()
    return [str(r[0]) for r in rows]


def validate_gff(
    gff_path: str | Path,
    *,
    sv_chromosomes: Iterable[str] | None = None,
    db_path: str | Path | None = None,
    use_cache: bool = True,
) -> GffValidation:
    """解析 GFF 并检查染色体是否与 SV 染色体匹配（只读）。"""
    p = Path(gff_path)
    ann = read_gff(p, use_cache=use_cache)
    if not ann.ok or ann.genes is None or len(ann.genes) == 0:
        return GffValidation(ok=False, message=f"GFF parse failed or no genes: {ann.msg or p.name}",
                             gff=ann)
    sv_set = set(str(x) for x in (sv_chromosomes or []))
    if db_path is not None and not sv_set:
        sv_set = set(db_sv_chromosomes(db_path))
    gff_chrs = sorted({str(x) for x in ann.genes["chr"].dropna().tolist() if str(x).strip()})
    matched = sorted(set(gff_chrs) & sv_set) if sv_set else []
    gff_only = sorted(set(gff_chrs) - sv_set) if sv_set else list(gff_chrs)
    sv_only = sorted(sv_set - set(gff_chrs)) if sv_set else []
    n_cds = 0 if ann.cds is None else len(ann.cds)
    n_utr5 = 0 if ann.utr5 is None else len(ann.utr5)
    n_utr3 = 0 if ann.utr3 is None else len(ann.utr3)
    if not sv_set:
        return GffValidation(
            ok=True, message=f"GFF parsed: {len(ann.genes):,} genes (not yet compared with SV chromosomes)",
            n_genes=len(ann.genes), n_cds=n_cds, n_utr5=n_utr5, n_utr3=n_utr3,
            gff_chrs=tuple(gff_chrs), gff_only_chrs=tuple(gff_only), gff=ann)
    if matched:
        return GffValidation(
            ok=True,
            message=(f"GFF validation passed: {len(ann.genes):,} genes, "
                     f"{len(matched)}/{len(sv_set)} SV chromosomes matched"),
            n_genes=len(ann.genes), n_cds=n_cds, n_utr5=n_utr5, n_utr3=n_utr3,
            gff_chrs=tuple(gff_chrs), sv_chrs=tuple(sorted(sv_set)),
            matched_chrs=tuple(matched), gff_only_chrs=tuple(gff_only),
            sv_only_chrs=tuple(sv_only), gff=ann)
    return GffValidation(
        ok=False,
        message=(f"GFF chromosomes do not match SV: GFF examples {gff_chrs[:3]}, "
                 f"SV examples {sorted(sv_set)[:3]}; choose a GFF3 matching the Reference"),
        n_genes=len(ann.genes), n_cds=n_cds, n_utr5=n_utr5, n_utr3=n_utr3,
        gff_chrs=tuple(gff_chrs), sv_chrs=tuple(sorted(sv_set)),
        matched_chrs=(), gff_only_chrs=tuple(gff_only),
        sv_only_chrs=tuple(sv_only), gff=ann)


def update_gff_annotation(
    db_path: str | Path,
    gff_path: str | Path,
) -> IndexBuildResult:
    """只替换已有索引库的基因注释四表，不重建/不改动 SV 数据表。"""
    t0 = time.time()
    db = Path(db_path)
    if not db.is_file():
        return IndexBuildResult(ok=False, message=f"Index database not found: {db}",
                                db_path=db, elapsed=time.time() - t0)
    try:
        sv_chrs = db_sv_chromosomes(db)
    except sqlite3.Error as exc:
        return IndexBuildResult(ok=False, message=f"Failed to read index database: {exc}",
                                db_path=db, elapsed=time.time() - t0)
    val = validate_gff(gff_path, sv_chromosomes=sv_chrs, use_cache=False)
    if not val.ok:
        return IndexBuildResult(
            ok=False, message=val.message, db_path=db, n_genes=val.n_genes,
            gff_ok=val.ok, elapsed=time.time() - t0)
    conn = None
    try:
        conn = sqlite3.connect(db)
        conn.isolation_level = None
        conn.execute("BEGIN")
        for table in ("gene", "cds", "utr5", "utr3"):
            try:
                conn.execute(f"DELETE FROM {table}")
            except sqlite3.Error:
                pass
        n_genes = _insert_annotation(conn, val.gff)
        chr_list = ",".join(val.gff_chrs)
        gff_name = Path(gff_path).name
        for key, value in (("n_genes", str(n_genes)), ("gff_path", f"uploaded:{gff_name}"),
                           ("chr_list", chr_list)):
            conn.execute(
                "INSERT INTO meta(key, value) VALUES (?, ?) "
                "ON CONFLICT(key) DO UPDATE SET value = excluded.value",
                (key, value))
        conn.execute("COMMIT")
    except Exception as exc:  # noqa: BLE001
        try:
            if conn is not None:
                conn.execute("ROLLBACK")
        except sqlite3.Error:
            pass
        return IndexBuildResult(ok=False, message=f"Failed to update GFF annotation: {exc}",
                                db_path=db, elapsed=time.time() - t0)
    finally:
        if conn is not None:
            conn.close()
    return IndexBuildResult(
        ok=True, message=f"GFF annotation updated: {val.n_genes:,} genes, "
                         f"{len(val.matched_chrs)}/{len(val.sv_chrs)} SV chromosomes matched",
        db_path=db, n_genes=n_genes, gff_ok=True, elapsed=time.time() - t0)


# =============================================================================
# 单文件聚合（分块累加，结果与 R 的 data.table 表达式逐列一致）
# =============================================================================

class _FileAgg:
    """一个 `.out` 的聚合累加器。

    分位数不能在分块上合并，所以长度向量要**留到最后**再算；
    本类只保留 `len>0` 的那些值（每样本百万级 float64，约 10 MB）。
    """

    def __init__(self, sample: str) -> None:
        self.sample = sample
        self.n_total = 0
        self.n_snp = 0
        self.class_counts: dict[str, int] = {}
        self.type_chr_parts: list[pd.DataFrame] = []
        self.len_parts: dict[str, list[np.ndarray]] = {}
        self.slen_parts: list[np.ndarray] = []

    def add(self, chunk: pd.DataFrame) -> None:
        self.n_total += len(chunk)

        cls = chunk["class"].astype("object")
        for name, n in cls.value_counts(dropna=False).items():
            key = "NA" if pd.isna(name) else str(name)
            self.class_counts[key] = self.class_counts.get(key, 0) + int(n)

        # 样本 × 类型 × 染色体（无坐标的记录不参与任何区间查询）
        sub = chunk.loc[chunk["chr"].notna()]
        if len(sub):
            g = (
                sub.groupby(["class", "type", "chr"], dropna=False, sort=False)
                .size()
                .rename("n")
                .reset_index()
            )
            self.type_chr_parts.append(g)

        length = chunk["len"].to_numpy(dtype="float64", copy=False)
        typ = chunk["type"].astype("object").to_numpy()
        ok = ~np.isnan(length) & (length > 0)
        if not ok.any():
            return
        length = length[ok]
        typ = typ[ok]
        for t in pd.unique(typ):
            key = "NA" if pd.isna(t) else str(t)
            self.len_parts.setdefault(key, []).append(length[typ == t])

        # 样本级分位：跨类型合并，排除 SNP（SNP 恒 1 bp 会把分布压平）
        keep = np.array([not (pd.isna(t) or t == "SNP") for t in typ], dtype=bool)
        if keep.any():
            self.slen_parts.append(length[keep])

    # ---- 汇总成四张 agg 表 ---------------------------------------------------
    def agg_sample_row(self) -> pd.DataFrame:
        c = self.class_counts
        return pd.DataFrame([{
            "sample": self.sample,
            "n_total": self.n_total,
            "n_SR": c.get("SR", 0),
            "n_AL": c.get("AL", 0),
            "n_ShV": c.get("ShV", 0),
            "n_NOTAL": c.get("NOTAL", 0),
            "n_SNP": self.n_snp,
        }])

    def agg_type_chr(self) -> pd.DataFrame | None:
        if not self.type_chr_parts:
            return None
        g = (
            pd.concat(self.type_chr_parts, ignore_index=True)
            .groupby(["class", "type", "chr"], dropna=False, sort=True)["n"]
            .sum()
            .reset_index()
        )
        g.insert(0, "sample", self.sample)
        return g.loc[:, ["sample", "class", "type", "chr", "n"]]

    def agg_type_len(self) -> pd.DataFrame | None:
        rows = []
        for typ in sorted(self.len_parts):
            # R 版用字符串列排序（sort(unique(type))），这里保持一致
            vals = np.concatenate(self.len_parts[typ])
            rows.append({
                "sample": self.sample,
                "type": typ,
                "n": int(vals.size),
                "min": float(vals.min()),
                "q1": float(np.quantile(vals, 0.25)),
                "median": float(np.median(vals)),
                "q3": float(np.quantile(vals, 0.75)),
                "max": float(vals.max()),
                "total_bp": float(vals.sum()),
            })
        return pd.DataFrame(rows) if rows else None

    def agg_len(self) -> pd.DataFrame | None:
        if not self.slen_parts:
            return None
        v = np.concatenate(self.slen_parts)
        return pd.DataFrame([{
            "sample": self.sample,
            "n": int(v.size),
            "p0": float(v.min()),
            "p10": float(np.quantile(v, 0.10)),
            "p25": float(np.quantile(v, 0.25)),
            "p50": float(np.median(v)),
            "p75": float(np.quantile(v, 0.75)),
            "p90": float(np.quantile(v, 0.90)),
            "p100": float(v.max()),
        }])


# =============================================================================
# 建库
# =============================================================================

def build_index(
    paths: Sequence[str | Path],
    db_path: str | Path,
    *,
    samples: Sequence[str] | None = None,
    gff: GffAnnotation | None = None,
    gff_path: str | Path | None = None,
    progress: ProgressFn | None = None,
    drop_snp: bool | None = None,
    edition: str = "local",
    detail_classes: Sequence[str] | None = None,
    overwrite: bool = False,
    chunk_rows: int = 400_000,
) -> IndexBuildResult:
    """建索引。

    参数
    ----
    paths : `.out` 文件路径（顺序即样本顺序）
    db_path : 输出库。`overwrite=False` 时若已存在则**拒绝**（R 版会直接删掉重建）
    samples : 与 `paths` 等长同序的样本名；缺省用 `gb_sample_name()` 从文件名推导
    gff : 已解析的注释；为空时退化成「无注释库」（基因查询不可用，其余功能照常）
    drop_snp : 是否丢弃 SNP 行（默认取 `GB_DROP_SNP`，即丢弃）；条数仍记进 `agg_sample`/`meta`
    edition : `local`（含 AL，默认）或 `online`（无 AL）
    detail_classes : 显式指定写进 `sv_detail` 的大类；给定时覆盖 `edition`
    """
    t0 = time.time()

    def report(frac: float, detail: str = "") -> None:
        if progress is not None:
            try:
                progress(max(0.0, min(1.0, frac)), detail)
            except Exception:  # noqa: BLE001 —— 进度回调不能影响建库
                pass

    paths = [Path(p) for p in paths]
    if not paths:
        return IndexBuildResult(ok=False, message="No .out files available for indexing",
                                db_path=Path(db_path), elapsed=time.time() - t0)
    if samples is None:
        samples = [gb_sample_name(p) for p in paths]
    samples = [str(s) for s in samples]
    if len(samples) != len(paths):
        return IndexBuildResult(ok=False, message="Number of files and sample names does not match",
                                db_path=Path(db_path), elapsed=time.time() - t0)
    missing = [p for p in paths if not p.exists()]
    if missing:
        return IndexBuildResult(ok=False, message=f"File not found: {missing[0].name}",
                                db_path=Path(db_path), elapsed=time.time() - t0)

    # 重名时 R 版用 make.unique 加后缀；这里同样处理
    if len(set(samples)) != len(samples):
        seen: dict[str, int] = {}
        uniq: list[str] = []
        for s in samples:
            seen[s] = seen.get(s, 0) + 1
            uniq.append(s if seen[s] == 1 else f"{s}.{seen[s] - 1}")
        samples = uniq

    if edition not in EDITIONS:
        return IndexBuildResult(ok=False, message=f"Unknown edition: {edition} (local / online)",
                                db_path=Path(db_path), elapsed=time.time() - t0)
    classes = tuple(detail_classes) if detail_classes is not None else EDITIONS[edition]

    db = Path(db_path)
    try:
        db.parent.mkdir(parents=True, exist_ok=True)
        if db.exists():
            if not overwrite:
                return IndexBuildResult(
                    ok=False, db_path=db, elapsed=time.time() - t0,
                    message=f"Target database already exists: {db}. Pass overwrite / --force to overwrite",
                )
            db.unlink()
    except OSError as exc:
        return IndexBuildResult(
            ok=False, db_path=db, elapsed=time.time() - t0,
            message=f"Could not prepare index database path: {db} ({type(exc).__name__}: {exc})",
        )

    drop = DROP_SNP if drop_snp is None else bool(drop_snp)
    gff_ok = gff is not None and gff.ok and gff.genes is not None and len(gff.genes) > 0

    conn = None
    ok = False
    try:
        try:
            conn = sqlite3.connect(db)
        except sqlite3.Error as exc:
            return IndexBuildResult(
                ok=False, db_path=db, elapsed=time.time() - t0,
                message=f"Could not open index database: {db} ({exc})",
            )
        conn.isolation_level = None          # 手动管理事务：批量写要自己 BEGIN/COMMIT
        conn.execute("PRAGMA journal_mode = MEMORY")
        conn.execute("PRAGMA synchronous = OFF")
        # 冻结 EXE 在 Windows 上常把 SQLite 临时目录解析到不可写位置，
        # CREATE INDEX 的大排序会因此报 "unable to open database file"。
        # 索引/聚合排序改走内存（配合 256 MB page cache），避免依赖临时目录。
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("PRAGMA cache_size = -262144")
        conn.execute("BEGIN")
        for sql in DDL:
            conn.execute(sql)

        # ---- 注释表 ---------------------------------------------------------
        n_genes = _insert_annotation(conn, gff if gff_ok else None)
        conn.execute("COMMIT")

        # ---- 逐样本：sv + 明细 + 聚合 ---------------------------------------
        agg_rows: list[pd.DataFrame] = []
        stc_rows: list[pd.DataFrame] = []
        stl_rows: list[pd.DataFrame] = []
        slen_rows: list[pd.DataFrame] = []
        n_total = 0
        n_snp_total = 0
        n_detail_total = 0
        pending = 0

        for i, (path, sample) in enumerate(zip(paths, samples), start=1):
            report((i - 1) / len(paths), f"({i}/{len(paths)}) {sample}")
            agg = _FileAgg(sample)

            conn.execute("BEGIN")
            for chunk in iter_sv_table(path, sample, chunksize=chunk_rows):
                types = chunk["type"].astype("object")
                agg.n_snp += int((types == "SNP").sum())
                if drop:
                    # R: dt[type != "SNP"] —— NA 与 "SNP" 比较结果是 NA，同样被丢弃
                    keep = types.notna() & (types != "SNP")
                    chunk = chunk.loc[keep.to_numpy()]
                    if len(chunk) == 0:
                        continue
                agg.add(chunk)
                _insert(conn, "sv", chunk)
                pending += len(chunk)
                if pending >= COMMIT_EVERY:
                    conn.execute("COMMIT")
                    conn.execute("BEGIN")
                    pending = 0
            conn.execute("COMMIT")

            n_total += agg.n_total
            n_snp_total += agg.n_snp
            agg_rows.append(agg.agg_sample_row())
            stc = agg.agg_type_chr()
            if stc is not None:
                stc_rows.append(stc)
            stl = agg.agg_type_len()
            if stl is not None:
                stl_rows.append(stl)
            slen = agg.agg_len()
            if slen is not None:
                slen_rows.append(slen)

            # 明细：结构重排 / 比对块 / 未比对区（基因结构投影与明细页要它）
            conn.execute("BEGIN")
            for chunk in iter_detail(path, chunksize=chunk_rows, classes=classes):
                detail = pd.DataFrame({
                    "sample": sample,
                    "ChrA": chunk["ChrA"].astype("object"),
                    "StartA": chunk["StartA"],
                    "EndA": chunk["EndA"],
                    "ChrB": chunk["ChrB"].astype("object"),
                    "StartB": chunk["StartB"],
                    "EndB": chunk["EndB"],
                    "ID": chunk["ID"].astype("object"),
                    "Parent": chunk["Parent"].astype("object"),
                    "Type": chunk["Type"].astype("object"),
                    "DupType": chunk["DupType"].astype("object"),
                })
                n_detail_total += _insert(conn, "sv_detail", detail)
            conn.execute("COMMIT")
            report(i / len(paths), sample)

        # ---- 聚合表 ---------------------------------------------------------
        conn.execute("BEGIN")
        _insert(conn, "agg_sample", pd.concat(agg_rows, ignore_index=True))
        for table, rows in (
            ("agg_sample_type_chr", stc_rows),
            ("agg_sample_type_len", stl_rows),
            ("agg_sample_len", slen_rows),
        ):
            if rows:
                _insert(conn, table, pd.concat(rows, ignore_index=True))
        conn.execute("COMMIT")

        # ---- 索引 -----------------------------------------------------------
        conn.execute("BEGIN")
        for sql in INDEX_DDL:
            conn.execute(sql)
        conn.execute("COMMIT")

        # ---- 共享 SV --------------------------------------------------------
        conn.execute("BEGIN")
        for sql in SHARED_DDL:
            conn.execute(sql)

        n_shared = int(conn.execute("SELECT COUNT(*) FROM sv_shared").fetchone()[0])
        shared_records = conn.execute("SELECT SUM(n_samples) FROM sv_shared").fetchone()[0]
        n_coord = int(conn.execute(
            "SELECT COUNT(*) FROM sv "
            "WHERE chr IS NOT NULL AND start IS NOT NULL AND end IS NOT NULL AND len IS NOT NULL"
        ).fetchone()[0])
        private = n_coord - (0 if shared_records is None else int(shared_records))
        if private < 0:
            private = 0

        hist = conn.execute(
            "SELECT n_samples, COUNT(*) FROM sv_shared GROUP BY n_samples ORDER BY n_samples"
        ).fetchall()
        _insert(conn, "sharing_hist", pd.DataFrame({
            "n_samples": [1] + [int(r[0]) for r in hist],
            "n_distinct": [private] + [int(r[1]) for r in hist],
        }))
        n_distinct = private + n_shared

        # PRAGMA synchronous 不能在事务里改：先提交，再切回 NORMAL（R 版同样在收尾时改）
        conn.execute("COMMIT")
        conn.execute("PRAGMA synchronous = NORMAL")

        # ---- meta -----------------------------------------------------------
        conn.execute("BEGIN")
        meta = {
            "n_samples": str(len(paths)),
            "n_total_sv": str(n_total),
            "n_genes": str(n_genes),
            "n_shared_sv": str(n_shared),
            "n_distinct_sv": str(n_distinct),
            "data_dir": str(paths[0].parent),
            "gff_path": (f"uploaded:{Path(gff_path).name}" if (gff_ok and gff_path)
                         else (f"uploaded:{gff.path.name}" if (gff_ok and gff.path) else "")),
            "build_time": time.strftime("%Y-%m-%d %H:%M:%S"),
            "chr_list": (",".join(sorted(set(gff.genes["chr"].astype(str)))) if gff_ok else ""),
            "n_snp": str(n_snp_total),
            "drop_snp": "1" if drop else "0",
            # 下面三个是 Python 版新增，R 版没有；不影响既有查询
            "edition": edition,
            "detail_types": ",".join(classes),
            "syri_version": "unknown",
        }
        _insert(conn, "meta", pd.DataFrame({"key": list(meta), "value": list(meta.values())}))
        conn.execute("COMMIT")
        ok = True
    except Exception as exc:  # noqa: BLE001 —— 失败要清理半成品并回报，不往上抛
        log.error("Index build failed: %s", exc)
        try:
            conn.execute("ROLLBACK")
        except sqlite3.Error:
            pass
        return IndexBuildResult(
            ok=False, message=str(exc), db_path=db, elapsed=time.time() - t0,
            samples=tuple(samples),
        )
    finally:
        if conn is not None:
            conn.close()
        if not ok and db.exists():
            try:
                db.unlink()
            except OSError:
                pass

    return IndexBuildResult(
        ok=True, db_path=db, n_samples=len(paths), n_total=n_total,
        n_genes=n_genes, n_shared=n_shared, n_distinct=n_distinct, n_coord=n_coord,
        n_snp=n_snp_total, n_detail=n_detail_total, gff_ok=gff_ok,
        elapsed=time.time() - t0, samples=tuple(samples),
    )


__all__ = [
    "DDL", "INDEX_DDL", "SHARED_DDL", "EDITIONS", "IndexBuildResult",
    "GffValidation", "validate_gff", "update_gff_annotation",
    "sv_output_chromosomes", "db_sv_chromosomes", "build_index",
]

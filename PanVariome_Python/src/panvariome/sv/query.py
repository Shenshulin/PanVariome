"""基因 / 区域查询、共享 SV、看板数据。

R 源：`R/query.R`（本地版）。函数名与 `docs/R_TO_PYTHON_MAPPING.md` 第 5 节一致。

有几处看起来可以简化、但会直接改数字的地方，**照 R 版原样保留**：

1. `gene_info()` 的特征计数用 `start >= gene.start AND end <= gene.end`（特征**完全落在
   基因内**），而窗口取 SV 用 `start <= win_end AND end >= win_start`（**相交**）。
2. `n_samples` 是「**在这批 hits 里**有多少个样本携带」，按 `(chr,start,end,type,len)`
   精确相等分组，不是 `sv_shared` 表的严格共享度。
3. 区域判定由低到高依次覆盖：Flank → Intron → 3'UTR → 5'UTR → CDS。
4. `gene_insdel()` 固定只看 INS+DEL，且用自己卡片的最小长度，不受左侧类型/长度勾选影响。
"""

from __future__ import annotations

import sqlite3
from dataclasses import dataclass, field
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from panvariome.core.database import read_meta
from panvariome.core.models import REGION_LEVELS
from panvariome.sv.filter import FilterSpec

#: 默认侧翼窗口（bp），与 `GB_DEFAULT_FLANK` 一致
DEFAULT_FLANK: int = 2000

#: `shared_sv()` 默认返回上限
DEFAULT_SHARED_LIMIT: int = 1000

#: 命中表列顺序（单基因 `gb_gene_query`；多基因时 `Gene` 在最前）
HIT_COLUMNS: tuple[str, ...] = (
    "sample", "chr", "start", "end", "type", "class", "len", "id", "n_samples", "region",
)


# =============================================================================
# 结果对象
# =============================================================================

@dataclass(slots=True)
class GeneInfo:
    """`gb_gene_info()` 的一行：基因坐标 + 长度 + 三类特征段数。"""

    gene: str
    chr: str
    start: int
    end: int
    strand: str | None
    length: int
    n_cds: int = 0
    n_utr5: int = 0
    n_utr3: int = 0

    def to_row(self) -> dict[str, object]:
        return {
            "gene": self.gene, "chr": self.chr, "start": self.start, "end": self.end,
            "strand": self.strand, "length": self.length,
            "n_cds": self.n_cds, "n_utr5": self.n_utr5, "n_utr3": self.n_utr3,
        }


@dataclass(slots=True)
class GeneQuery:
    """`gb_gene_query()` 的返回结构。

    `ok=False` 表示基因找不到；`hits is None` 表示基因存在但窗口内没有命中。
    """

    ok: bool
    gene: GeneInfo | None = None
    hits: pd.DataFrame | None = None
    summary: pd.DataFrame | None = None
    region_summary: pd.DataFrame | None = None
    message: str = ""


@dataclass(slots=True)
class MultiGeneQuery:
    """`gb_gene_query_multi()` 的返回结构（hits/summary 带 Gene 列）。"""

    ok: bool
    genes: pd.DataFrame | None = None
    hits: pd.DataFrame | None = None
    summary: pd.DataFrame | None = None
    region_summary: pd.DataFrame | None = None
    not_found: list[str] = field(default_factory=list)
    n_genes: int = 0
    n_found: int = 0
    message: str = ""


@dataclass(slots=True)
class Dashboard:
    """`gb_dashboard()` 的返回结构；`filtered=True` 时 `type_len` 恒为 None。"""

    meta: dict[str, str]
    sample: pd.DataFrame | None = None
    type_chr: pd.DataFrame | None = None
    type_len: pd.DataFrame | None = None
    slen: pd.DataFrame | None = None
    filtered: bool = False


# =============================================================================
# 基础取数
# =============================================================================

def collate(values: Iterable[str]) -> list[str]:
    """R 的 `sort()` 在 `en_US.UTF-8` 下的等价实现：**大小写不敏感**，同键再按原样定序。

    这个函数**不能**和 `sorted()` 混用。实测 R 4.6 在 `en_US.UTF-8` 下：

    ```
    sort()             darmor, EXpress617, HTR001, NY, zs_HTR001     # locale，大小写不敏感
    data.table::setorder()  EXpress617, HTR001, NY, darmor, zs_HTR001  # C locale，区分大小写
    ```

    所以同一个函数里 `sort(unique(x))` 与 `setorder(d, x)` 会给出**不同顺序**，
    逐处照搬才不会错位（`gene_structure()` 的 `samples` 用前者、`stats` 行序用后者）。
    """
    return sorted((str(v) for v in values), key=lambda s: (s.lower(), s))


def sort_sample_names(names: Iterable[str]) -> list[str]:
    """样本名排序：**大小写不敏感**，同名前缀再按原样定序。

    为什么不用 SQL 的 `ORDER BY sample` / Python 默认 `sorted()`：那两都是按字节序，
    会把 `EXpress617`、`HTR001`、`NY` 全排到 `darmor` 前面，矩阵列顺序既不像 R 版
    界面（R 的 `sort()` 在 UTF-8 locale 下是大小写不敏感的），也不符合人的预期。
    实测 R 版对 15 个真实样本名的排序与 `(小写, 原名)` 完全一致。
    """
    return collate({str(x) for x in names})


def sample_names(conn: sqlite3.Connection) -> list[str]:
    """库里的样本全集（`agg_sample` 按名排序）。

    矩阵的列顺序、CSV 的列顺序都依赖它，所以**不能用 hits 里出现过的样本**代替：
    窗口里一次都没命中的样本也要留一列 0。UI 的 `samples_r()` 就是这一列。
    """
    rows = conn.execute("SELECT sample FROM agg_sample").fetchall()
    if not rows:
        rows = conn.execute("SELECT DISTINCT sample FROM sv").fetchall()
    return sort_sample_names(r[0] for r in rows)


def lookup_gene(conn: sqlite3.Connection, gene_id: str) -> GeneInfo | None:
    """`gb_gene_lookup()`：按 ID 精确定位；找不到返回 None。"""
    row = conn.execute(
        "SELECT gene, chr, start, end, strand FROM gene WHERE gene = ?",
        (str(gene_id),),
    ).fetchone()
    if row is None:
        return None
    return GeneInfo(
        gene=str(row[0]), chr=str(row[1]), start=int(row[2]), end=int(row[3]),
        strand=None if row[4] is None else str(row[4]),
        length=int(row[3]) - int(row[2]) + 1,
    )


def gene_info(conn: sqlite3.Connection, gene_id: str) -> GeneInfo | None:
    """`gb_gene_info()`：基因坐标 + CDS / 5'UTR / 3'UTR 段数（完全落在基因内口径）。"""
    g = lookup_gene(conn, gene_id)
    if g is None:
        return None

    def count_in(table: str) -> int:
        return int(
            conn.execute(
                f'SELECT COUNT(*) FROM "{table}" WHERE chr = ? AND start >= ? AND end <= ?',
                (g.chr, g.start, g.end),
            ).fetchone()[0]
        )

    g.n_cds = count_in("cds")
    g.n_utr5 = count_in("utr5")
    g.n_utr3 = count_in("utr3")
    return g


def search_gene(conn: sqlite3.Connection, prefix: str, n: int = 20) -> list[str]:
    """`gb_gene_search()`：按前缀模糊搜（自动补全用）。"""
    rows = conn.execute(
        "SELECT gene FROM gene WHERE gene LIKE ? ORDER BY gene LIMIT ?",
        (f"{prefix}%", int(n)),
    ).fetchall()
    return [str(r[0]) for r in rows]


# =============================================================================
# 区间相交
# =============================================================================

def overlap_indices(hits: pd.DataFrame, feat: pd.DataFrame | None) -> np.ndarray:
    """`hits` 里与 `feat` 任一区间相交的行位置（等价 `.gb_overlap_idx`，`type="any"`）。

    返回按行号升序、去重的 `int64` 数组；无重叠时返回空数组。
    """
    if feat is None or len(feat) == 0 or hits is None or len(hits) == 0:
        return np.empty(0, dtype="int64")
    hc = hits["chr"].astype(str).to_numpy()
    hs = hits["start"].to_numpy(dtype="int64")
    he = hits["end"].to_numpy(dtype="int64")
    mask = np.zeros(len(hits), dtype=bool)
    f_chr = (
        feat["chr"].astype(str).to_numpy()
        if "chr" in feat.columns
        else np.full(len(feat), hc[0] if len(hc) else "", dtype=object)
    )
    for c, s, e in zip(f_chr, feat["start"].to_numpy(dtype="int64"),
                       feat["end"].to_numpy(dtype="int64")):
        mask |= (hc == str(c)) & (s <= he) & (e >= hs)
    return np.flatnonzero(mask).astype("int64")


def _overlap_mask(
    chroms: np.ndarray, starts: np.ndarray, ends: np.ndarray, feat: pd.DataFrame | None
) -> np.ndarray:
    """与 `feat` 任一区间相交的掩码（同一染色体 + 区间相交）。"""
    mask = np.zeros(len(starts), dtype=bool)
    if feat is None or len(feat) == 0:
        return mask
    f_chr = (
        feat["chr"].astype(str).to_numpy()
        if "chr" in feat.columns
        else np.full(len(feat), "", dtype=object)
    )
    fs = feat["start"].to_numpy(dtype="int64")
    fe = feat["end"].to_numpy(dtype="int64")
    for c, a, b in zip(f_chr, fs, fe):
        same = (chroms == c) if c != "" else True
        mask |= same & (a <= ends) & (b >= starts)
    return mask


# =============================================================================
# 单基因 / 多基因查询
# =============================================================================

def _gene_features(conn: sqlite3.Connection, gene: GeneInfo) -> dict[str, pd.DataFrame]:
    """基因范围内（完全落在基因内）的 CDS/UTR 片段，键为显示标签。"""
    out: dict[str, pd.DataFrame] = {}
    for table, label in (("cds", "CDS"), ("utr5", "5' UTR"), ("utr3", "3' UTR")):
        out[label] = pd.read_sql_query(
            f'SELECT chr, start, end FROM "{table}" WHERE chr = ? AND start >= ? AND end <= ?',
            conn, params=[gene.chr, gene.start, gene.end],
        )
    return out


def _assign_region(
    hits: pd.DataFrame, gene: GeneInfo, features: dict[str, pd.DataFrame]
) -> np.ndarray:
    """区域判定：Flank → Intron → 3'UTR → 5'UTR → CDS（后覆盖前，优先级递增）。"""
    n = len(hits)
    region = np.full(n, "Flank", dtype=object)
    if n == 0:
        return region

    hs = hits["start"].to_numpy(dtype="int64")
    he = hits["end"].to_numpy(dtype="int64")
    hc = hits["chr"].astype(str).to_numpy()

    in_body = (hc == gene.chr) & (hs <= gene.end) & (he >= gene.start)
    region[in_body] = "Intron"

    for label in ("3' UTR", "5' UTR", "CDS"):
        m = _overlap_mask(hc, hs, he, features.get(label))
        if m.any():
            region[m] = label
    return region


def query_gene(
    conn: sqlite3.Connection,
    gene_id: str,
    flank: int = DEFAULT_FLANK,
    types: Sequence[str] | str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
    source=None,
) -> GeneQuery:
    """单基因窗口查询（`gb_gene_query`）。

    窗口 = `[gene.start - flank, gene.end + flank]`；SV 相交条件是
    `start <= end_win AND end >= start_win`。`types=None` / 长度两端为 None 表示不限。

    `source` 指定注释来源（`sv.gene_source.GeneSource`）：
    默认用库里的注释表；传入 GFF 来源时，**基因坐标与 CDS/UTR 全部取自该 GFF**，
    库只负责提供 SV 记录（用户换一套注释不必重建库）。
    """
    if source is None:
        from .gene_source import DbGeneSource

        source = DbGeneSource(conn)

    g = source.info(gene_id)
    if g is None:
        tips = [x for x in source.search(str(gene_id)[:8], 3) if x != gene_id]
        hint = f"；相近的基因：{'、'.join(tips)}" if tips else ""
        return GeneQuery(ok=False, message=f"找不到基因：{gene_id}（注释来源：{source.label}）{hint}")

    try:
        flank_i = int(flank)
    except (TypeError, ValueError):
        flank_i = 0
    if flank_i < 0:
        flank_i = 0
    win_start = g.start - flank_i
    win_end = g.end + flank_i

    spec = FilterSpec.from_values(types=types, len_min=len_min, len_max=len_max)
    sql = (
        "SELECT sample, chr, start, end, type, class, len, id FROM sv "
        "WHERE chr = ? AND start <= ? AND end >= ?"
    )
    params: list[object] = [g.chr, win_end, win_start]
    if spec.types:
        sql += " AND type IN (" + ", ".join("?" for _ in spec.types) + ")"
        params.extend(spec.types)
    if spec.len_min is not None:
        sql += " AND len >= ?"
        params.append(float(spec.len_min))
    if spec.len_max is not None:
        sql += " AND len <= ?"
        params.append(float(spec.len_max))

    hits = pd.read_sql_query(sql, conn, params=params)
    if hits.empty:
        return GeneQuery(ok=True, gene=g, message="该窗口内没有命中任何 SV")

    hits["chr"] = hits["chr"].astype(str)
    hits["sample"] = hits["sample"].astype(str)
    hits["type"] = hits["type"].astype(str)
    # 共享标注：位置 + 长度 + 类型完全相同的记录里有多少个不同样本
    hits["n_samples"] = (
        hits.groupby(["chr", "start", "end", "type", "len"], dropna=False, sort=False)["sample"]
        .transform("nunique")
        .astype(int)
    )

    features = source.features(g)
    hits["region"] = _assign_region(hits, g, features)
    hits = hits.loc[:, list(HIT_COLUMNS)]

    summary = (
        hits.groupby(["sample", "type"], sort=False)
        .size()
        .reset_index(name="n")
        .sort_values(["sample", "n", "type"], ascending=[True, False, True], kind="mergesort")
        .reset_index(drop=True)
    )

    return GeneQuery(
        ok=True, gene=g, hits=hits, summary=summary,
        region_summary=_region_summary(hits, []), message="",
    )


def _region_summary(hits: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """按 region 计数：数量降序，同数按 `REGION_LEVELS` 优先级。"""
    order = {name: i for i, name in enumerate(REGION_LEVELS)}
    g = hits.groupby(keys + ["region"], sort=False).size().reset_index(name="n")
    g["_ord"] = g["region"].map(order).fillna(len(order)).astype(int)
    g = g.sort_values(
        keys + ["n", "_ord"], ascending=[True] * len(keys) + [False, True], kind="mergesort"
    )
    return g.drop(columns="_ord").reset_index(drop=True)


def query_genes(
    conn: sqlite3.Connection,
    gene_ids: Iterable[str],
    flank: int = DEFAULT_FLANK,
    types: Sequence[str] | str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
    source=None,
) -> MultiGeneQuery:
    """多基因查询（`gb_gene_query_multi`）：逐个查、按输入顺序拼接，hits 带 Gene 列。"""
    ids: list[str] = []
    for raw in gene_ids:
        s = str(raw).strip()
        if s and s not in ids:
            ids.append(s)
    if not ids:
        return MultiGeneQuery(ok=False, message="请输入至少一个基因 ID。")

    genes_l: list[dict[str, object]] = []
    hits_l: list[pd.DataFrame] = []
    not_found: list[str] = []

    for gid in ids:
        r = query_gene(conn, gid, flank, types, len_min, len_max, source=source)
        if not r.ok or r.gene is None:
            not_found.append(gid)
            continue
        genes_l.append(r.gene.to_row())
        if r.hits is not None and len(r.hits):
            h = r.hits.copy()
            h.insert(0, "Gene", gid)
            hits_l.append(h)

    genes = pd.DataFrame(genes_l) if genes_l else None
    if not hits_l:
        msg = "这些基因都找不到。" if not genes_l else "找到的基因窗口内没有命中任何 SV。"
        return MultiGeneQuery(
            ok=bool(genes_l), genes=genes, not_found=not_found,
            n_genes=len(ids), n_found=len(genes_l), message=msg,
        )

    hits = pd.concat(hits_l, ignore_index=True)
    summary = (
        hits.groupby(["Gene", "sample", "type"], sort=False)
        .size()
        .reset_index(name="n")
        .sort_values(
            ["Gene", "sample", "n", "type"],
            ascending=[True, True, False, True], kind="mergesort",
        )
        .reset_index(drop=True)
    )

    return MultiGeneQuery(
        ok=True, genes=genes, hits=hits, summary=summary,
        region_summary=_region_summary(hits, ["Gene"]),
        not_found=not_found, n_genes=len(ids), n_found=len(genes_l), message="",
    )


# =============================================================================
# 基因结构片段与 INS/DEL 轨道
# =============================================================================

def gene_segments(conn: sqlite3.Connection, gene: GeneInfo | str) -> pd.DataFrame | None:
    """基因特征段（`gb_gene_segments`）：CDS / 5'UTR / 3'UTR，各层按 start 升序。"""
    g = gene_info(conn, gene) if isinstance(gene, str) else gene
    if g is None:
        return None
    parts: list[pd.DataFrame] = []
    for table, kind in (("cds", "CDS"), ("utr5", "5' UTR"), ("utr3", "3' UTR")):
        df = pd.read_sql_query(
            f'SELECT start, end FROM "{table}" WHERE chr = ? AND start >= ? AND end <= ? '
            "ORDER BY start",
            conn, params=[g.chr, g.start, g.end],
        )
        if df.empty:
            continue
        df["kind"] = kind
        parts.append(df)
    if not parts:
        return None
    out = pd.concat(parts, ignore_index=True)
    out["Gene"] = g.gene
    return out.loc[:, ["start", "end", "kind", "Gene"]]


def gene_insdel(
    conn: sqlite3.Connection,
    genes: Sequence[GeneInfo],
    flank: int = DEFAULT_FLANK,
    len_min: float = 0,
    all_samples: Sequence[str] | None = None,
) -> dict[str, object] | None:
    """窗口内 INS/DEL 事件 + 基因模型数据（`gb_gene_insdel`）。

    与 `query_gene()` 的三点区别（R 版注释原文）：
    1. 固定只看 `INS` + `DEL`，只吃这张卡片自己的最小长度，不受左侧类型/长度勾选影响；
    2. 额外返回基因特征段（画基因模型用）；
    3. 样本维度补全：窗口里没有任何事件的样本也保留在 `all_samples` 里（空泳道）。

    返回 `dict(events, window, segments, all_samples, n_all)`；`events` 里同一
    (Gene,sample,type,start,end,len,region) 的重复记录已合并，`n_rec` 记原始条数。
    """
    if not genes:
        return None
    try:
        flank_i = int(flank)
    except (TypeError, ValueError):
        flank_i = 0
    if flank_i < 0:
        flank_i = 0
    len_min_f = float(len_min) if len_min is not None else 0.0
    if not np.isfinite(len_min_f) or len_min_f < 0:
        len_min_f = 0.0

    win = pd.DataFrame([
        {
            "Gene": g.gene, "chr": g.chr, "gene_start": g.start, "gene_end": g.end,
            "strand": g.strand, "win_start": g.start - flank_i, "win_end": g.end + flank_i,
        }
        for g in genes
    ])

    ev_l: list[pd.DataFrame] = []
    seg_l: list[pd.DataFrame] = []
    n_all = 0

    for i, w in enumerate(win.to_dict("records")):
        d = pd.read_sql_query(
            "SELECT sample, type, start, end, len FROM sv "
            "WHERE chr = ? AND start <= ? AND end >= ? "
            "AND type IN ('INS','DEL') AND len >= ?",
            conn, params=[w["chr"], w["win_end"], w["win_start"], len_min_f],
        )
        seg = gene_segments(conn, genes[i])
        if seg is None:
            seg = pd.DataFrame(
                {"start": pd.Series(dtype="int64"), "end": pd.Series(dtype="int64"),
                 "kind": pd.Series(dtype="object"), "Gene": pd.Series(dtype="object")}
            )
        seg_l.append(seg)

        if d.empty:
            # 阈值把窗口清空了：再数一次「不限长度」的条数，让空状态能解释
            # 「这里有小 indel，只是没到阈值」，而不是让人以为查询坏了
            if len_min_f > 0:
                n_all += int(
                    conn.execute(
                        "SELECT COUNT(*) FROM sv WHERE chr = ? AND start <= ? AND end >= ? "
                        "AND type IN ('INS','DEL')",
                        (w["chr"], w["win_end"], w["win_start"]),
                    ).fetchone()[0]
                )
            continue

        d["Gene"] = w["Gene"]
        d["chr"] = w["chr"]
        d["region"] = "Flank"
        body = (d["start"] <= w["gene_end"]) & (d["end"] >= w["gene_start"])
        d.loc[body, "region"] = "Intron"
        if len(seg):
            for label in ("3' UTR", "5' UTR", "CDS"):     # 由低到高覆盖
                f = seg.loc[seg["kind"] == label, ["start", "end"]]
                if f.empty:
                    continue
                idx = overlap_indices(d, f)
                if len(idx):
                    d.loc[idx, "region"] = label
        d = (
            d.groupby(
                ["Gene", "chr", "sample", "type", "start", "end", "len", "region"],
                sort=False, dropna=False,
            )
            .size().reset_index(name="n_rec")
        )
        ev_l.append(d)

    events = pd.concat(ev_l, ignore_index=True) if ev_l else None
    segments = pd.concat(seg_l, ignore_index=True) if seg_l else None
    if segments is not None and len(segments) == 0:
        segments = None

    smp = list(all_samples) if all_samples else (
        [] if events is None else sorted(events["sample"].astype(str).unique().tolist())
    )

    return {
        "events": events, "window": win, "segments": segments,
        "all_samples": [str(s) for s in smp], "n_all": n_all,
    }


# =============================================================================
# 基因结构跨基因组对比（方案 A：外显子经 AL 块仿射投影到各材料坐标）
# =============================================================================
#
# 为什么需要投影：`syri_out/` 里只有 `Bna_ZS11.gff3` 一份注释，另外 15 个材料
# 没有基因模型。但 `sv_detail` 的每个比对块（SYNAL / INVAL / TRANSAL / INVTRAL /
# DUPAL / INVDPAL）都同时带着 ref 侧 (ChrA,StartA,EndA) 与 query 侧
# (ChrB,StartB,EndB) 两套坐标，且 100% 完整。于是把 ZS11 的外显子边界按块内线性
# 关系映射到每个材料的坐标系：
#
#     q(p) = StartB + (p - StartA) * (EndB - StartB) / (EndA - StartA)
#
# 方向自带：INV 类的块 StartB > EndB，斜率因此为负，映射结果是「反向」的，梯形会
# 自然交叉 —— 这正是倒位该有的画法，不需要额外判方向。
#
# 已知代价（方案 A 的固有近似，图注里必须写明）：
#   · 一个块内部如果还套着小 indel，外显子边界会有几十 bp 的偏差；
#   · NOTAL 区间没有 query 侧坐标，只能表达为「该段在对方基因组里不共线」。

#: 判定「同一个外显子」的片段间隙上限（bp）；UTR 紧贴 CDS 时间隙为 0
EXON_JOIN_GAP: int = 5

#: 带 query 侧坐标的比对块类型；NOTAL 与 SR 类都没有对应关系
AL_TYPES: tuple[str, ...] = (
    "SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL",
)

#: 结构投影要取的块类型：比对块 + NOTAL + 结构重排（INS/DEL/SNP 这些小变异不要）
STRUCT_BLOCK_TYPES: tuple[str, ...] = AL_TYPES + (
    "NOTAL", "SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP", "HDR",
)

#: 共线覆盖率达到这个百分比才算 `ok`，否则 `partial`
STRUCT_OK_COV: float = 98.0


@dataclass(slots=True)
class GeneStructure:
    """`gb_gene_structure()` 的返回结构（R 版是一个 6 元素 list）。

    `exons is None` 表示这个基因没有 CDS/UTR 注释；`pieces/absent/stats is None`
    表示窗口里一个比对块都没有（不是「没有差异」，是「没有数据」）。
    """

    window: pd.DataFrame
    gene: str
    exons: pd.DataFrame | None = None
    pieces: pd.DataFrame | None = None
    absent: pd.DataFrame | None = None
    stats: pd.DataFrame | None = None


def gene_exons(conn: sqlite3.Connection, gene: GeneInfo | str) -> pd.DataFrame | None:
    """基因的外显子（`gb_gene_exons`）：CDS / UTR 片段按 **≤5 bp 间隙**合并。

    合并用「累计最大值」而不是逐对比较：`gap = start[i] - max(end[:i])`，
    所以一个长片段能同时吞掉后面几个短片段，链式传递（R 版 `cummax` 口径）。

    返回 `Gene, exon_id, start, end, len, kind`（按 start 升序，`exon_id` 从 1 起）。
    `kind` 的判定：有 CDS 片段 → `CDS`；否则 5'UTR 段数 ≥ 3'UTR 段数 → `5' UTR`。
    """
    g = gene_info(conn, gene) if isinstance(gene, str) else gene
    if g is None:
        return None
    seg = gene_segments(conn, g)
    if seg is None or len(seg) == 0:
        return None

    seg = seg.sort_values(["start", "end"], kind="mergesort").reset_index(drop=True)
    starts = seg["start"].to_numpy(dtype="int64")
    ends = seg["end"].to_numpy(dtype="int64")
    kinds = seg["kind"].astype(str).to_numpy()

    # gap[i] = start[i] - cummax(end)[i-1]，首行无前驱
    cummax = np.maximum.accumulate(ends)
    prev = np.empty_like(cummax)
    prev[0] = 0
    prev[1:] = cummax[:-1]
    gap = starts - prev
    starts_new = (np.arange(len(seg)) > 0) & (gap > EXON_JOIN_GAP)
    grp = np.cumsum(starts_new) + 1

    order = np.argsort(grp, kind="mergesort")
    grp_sorted = grp[order]
    bounds = np.flatnonzero(np.r_[True, grp_sorted[1:] != grp_sorted[:-1]])
    rows: list[dict[str, object]] = []
    for lo, hi in zip(bounds, np.r_[bounds[1:], len(grp_sorted)]):
        idx = order[lo:hi]
        e_lo = int(starts[idx].min())
        e_hi = int(ends[idx].max())
        k = kinds[idx]
        cds_bp = int(np.sum(ends[idx][k == "CDS"] - starts[idx][k == "CDS"] + 1))
        n5 = int(np.sum(k == "5' UTR"))
        n3 = int(np.sum(k == "3' UTR"))
        kind = "CDS" if cds_bp > 0 else ("5' UTR" if n5 >= n3 else "3' UTR")
        rows.append({"start": e_lo, "end": e_hi, "cds_bp": cds_bp, "n5": n5, "n3": n3,
                     "kind": kind})

    ex = pd.DataFrame(rows).sort_values("start", kind="mergesort").reset_index(drop=True)
    ex["exon_id"] = np.arange(1, len(ex) + 1, dtype="int64")
    ex["len"] = (ex["end"] - ex["start"] + 1).astype("int64")
    ex["Gene"] = g.gene
    return ex.loc[:, ["Gene", "exon_id", "start", "end", "len", "kind"]]


def union_len(
    starts: Sequence[float] | np.ndarray,
    ends: Sequence[float] | np.ndarray,
    lo: float,
    hi: float,
) -> float:
    """区间并集与 `[lo, hi]` 的交集长度（`.gb_union_len`）：统计「有多少 bp 是共线的」。

    是**并集**不是求和 —— 多块之间存在重叠（尤其 DUPAL），求和会把同一段 bp 数两次。
    区间用半开语义（`e - s`），零长度区间被 `e > s` 剔除，与 R 版逐字一致。
    """
    s = np.atleast_1d(np.asarray(starts, dtype="float64"))
    e = np.atleast_1d(np.asarray(ends, dtype="float64"))
    if s.size == 0:
        return 0.0
    s = np.maximum(s, float(lo))
    e = np.minimum(e, float(hi))
    ok = np.isfinite(s) & np.isfinite(e) & (e > s)
    if not ok.any():
        return 0.0
    s, e = s[ok], e[ok]
    o = np.argsort(s, kind="mergesort")
    s, e = s[o], e[o]

    cur_s, cur_e = s[0], e[0]
    tot = 0.0
    for i in range(1, len(s)):
        if s[i] <= cur_e:
            if e[i] > cur_e:
                cur_e = e[i]
        else:
            tot += cur_e - cur_s
            cur_s, cur_e = s[i], e[i]
    return float(tot + (cur_e - cur_s))


def map_query(points: Sequence[float] | np.ndarray, al: pd.DataFrame | None) -> np.ndarray:
    """把 ref 坐标映射到 query 坐标（`.gb_map_q`）；落在比对块外返回 NaN。

    **先到先得**：一个 ref 位置可能同时落在多个块里（DUPAL 的重叠区），
    R 版循环里用 `which(is.na(q) & ...)` 只填空位，所以第一个块胜出。
    块的先后顺序沿用 SQL 返回顺序（不排序），照搬即可。
    """
    p = np.atleast_1d(np.asarray(points, dtype="float64"))
    q = np.full(p.size, np.nan, dtype="float64")
    if p.size == 0 or al is None or len(al) == 0:
        return q

    sa = al["StartA"].to_numpy(dtype="float64")
    ea = al["EndA"].to_numpy(dtype="float64")
    sb = al["StartB"].to_numpy(dtype="float64")
    slope = al["slope"].to_numpy(dtype="float64")
    for i in range(len(al)):
        hit = np.isnan(q) & (p >= sa[i]) & (p <= ea[i])
        if hit.any():
            q[hit] = sb[i] + (p[hit] - sa[i]) * slope[i]
    return q


def absent_reason(
    blocks: pd.DataFrame | None,
    gene_start: int,
    gene_end: int,
    al_types: Sequence[str] = AL_TYPES,
) -> str:
    """材料在基因体上「对不上」时，说清楚是哪一种对不上（`.gb_absent_reason`）。

    * `NOTAL` —— 该段在对方基因组里没有比对上的位置
    * `INVDP` / `INV…` —— 该段落在结构重排区里，没有可用的比对块
    * `no record` —— SYRI 在该区间根本没有记录（通常是两头都缺数据）

    注意区间筛选是 `EndA > gs & StartA < ge`（**严格**不等），与 R 版一致；
    这与取窗口时的 `StartA <= win_end & EndA >= win_start`（含等号）不是同一口径。
    """
    if blocks is None or len(blocks) == 0:
        return "no record"
    keep = (blocks["EndA"].to_numpy(dtype="float64") > gene_start) & (
        blocks["StartA"].to_numpy(dtype="float64") < gene_end
    )
    b = blocks.loc[keep]
    if len(b) == 0:
        return "no record"

    types = b["Type"].astype(str).to_numpy()
    is_nt = types == "NOTAL"
    nt = union_len(
        b.loc[is_nt, "StartA"].to_numpy(dtype="float64"),
        b.loc[is_nt, "EndA"].to_numpy(dtype="float64"),
        gene_start, gene_end,
    )
    rest = collate({t for t in types if t != "NOTAL" and t not in set(al_types)})

    if nt > 0 and rest:
        return "NOTAL + " + "/".join(rest)
    if nt > 0:
        return "NOTAL"
    if rest:
        return "/".join(rest)
    return "no aligned block"


def gene_structure(
    conn: sqlite3.Connection,
    gene: GeneInfo | str | None,
    flank: int = DEFAULT_FLANK,
    samples: Sequence[str] | None = None,
) -> GeneStructure | None:
    """单个基因的结构对比数据（`gb_gene_structure`）。

    `flank` 只影响画布左右留白与块检索范围；`samples=None` 表示库里出现过的全部
    （供 `pick_divergent()` 自动选样）。

    **主坐标染色体**：易位块（TRANSAL 等）落到的 `ChrB` 与主染色体不同，坐标不可比，
    绝不能拿去当 x 轴位置，否则整张图的横轴会被撑到几百万 bp。所以每个样本先按
    「基因体内覆盖 bp 最多」选一条主染色体（同分时优先「起点落在基因内」的块）。

    注意 SQL 参数必须传 **Python 原生 int**：`pandas` 把 `numpy.int64` 绑进 SQLite
    时不报错，但匹配到 0 行 —— 一个静默的空结果，很难和「这个基因真的没有块」区分。
    """
    if gene is None:
        return None
    g = gene_info(conn, gene) if isinstance(gene, str) else gene
    if g is None:
        return None

    try:
        flank_i = int(flank)
    except (TypeError, ValueError):
        flank_i = 0
    if flank_i < 0:
        flank_i = 0

    win_row: dict[str, object] = {
        "Gene": str(g.gene), "chr": str(g.chr), "gene_start": int(g.start),
        "gene_end": int(g.end), "strand": g.strand,
        "win_start": max(0, int(g.start) - flank_i),
        "win_end": int(g.end) + flank_i,
    }
    win = pd.DataFrame([win_row])
    gs, ge = float(win_row["gene_start"]), float(win_row["gene_end"])
    glen = ge - gs + 1.0

    exons = gene_exons(conn, g)
    if exons is None:
        return GeneStructure(window=win, gene=g.gene)

    # 一次取回窗口内全部比对块 / NOTAL / 结构重排块；不按样本拆查询，省掉 15 次往返
    ph = ", ".join("?" for _ in STRUCT_BLOCK_TYPES)
    blk = pd.read_sql_query(
        "SELECT sample, Type, ChrB, StartA, EndA, StartB, EndB FROM sv_detail "
        f"WHERE ChrA = ? AND StartA <= ? AND EndA >= ? AND Type IN ({ph})",
        conn,
        params=[win_row["chr"], win_row["win_end"], win_row["win_start"],
                *STRUCT_BLOCK_TYPES],
    ).drop_duplicates(ignore_index=True)
    if len(blk) == 0:
        return GeneStructure(window=win, gene=g.gene, exons=exons)

    chr_b = blk["ChrB"]
    has_b = (
        chr_b.notna().to_numpy()
        & (chr_b.fillna("").astype(str).str.len() > 0).to_numpy()
        & blk["StartB"].notna().to_numpy()
        & blk["EndB"].notna().to_numpy()
    )
    is_al = blk["Type"].astype(str).isin(AL_TYPES).to_numpy()
    al = blk.loc[has_b & is_al].copy()
    if len(al):
        al["slope"] = (
            (al["EndB"].to_numpy(dtype="float64") - al["StartB"].to_numpy(dtype="float64"))
            / np.maximum(al["EndA"].to_numpy(dtype="float64")
                         - al["StartA"].to_numpy(dtype="float64"), 1.0)
        )

    avail = sort_sample_names(blk["sample"].astype(str).unique().tolist())
    if samples:
        wanted = [str(s) for s in samples]
        smp = [s for s in dict.fromkeys(wanted) if s in set(avail)]
    else:
        smp = avail
    if not smp:
        return GeneStructure(window=win, gene=g.gene, exons=exons)

    exon_ids = exons["exon_id"].to_numpy(dtype="int64")
    exon_starts = exons["start"].to_numpy(dtype="float64")
    exon_ends = exons["end"].to_numpy(dtype="float64")

    pc_rows: list[dict[str, object]] = []
    ab_rows: list[dict[str, object]] = []
    st_rows: list[dict[str, object]] = []

    for s in smp:
        a = al.loc[al["sample"].astype(str) == s] if len(al) else al
        b = blk.loc[blk["sample"].astype(str) == s]

        # ---- 主坐标染色体：基因体上覆盖最多的那条 ----
        if len(a):
            sa = a["StartA"].to_numpy(dtype="float64")
            ea = a["EndA"].to_numpy(dtype="float64")
            ov = np.maximum(0.0, np.minimum(ea, ge) - np.maximum(sa, gs))
            has_start = ((sa <= gs) & (ea >= gs)).astype("int8")
            o = np.lexsort((-has_start, -ov))
            prim = str(a["ChrB"].to_numpy()[o[0]])
            a_prim = a.loc[a["ChrB"].astype(str) == prim]
        else:
            prim = None
            a_prim = a.iloc[:0]

        # ---- 该材料在基因体上有多少 bp 是共线的（并集，避免多块重复计算） ----
        cov = (
            union_len(a["StartA"].to_numpy(dtype="float64"),
                      a["EndA"].to_numpy(dtype="float64"), gs, ge)
            if len(a) else 0.0
        )
        cov_pct = 100.0 * cov / glen

        # ---- 锚点：ref 基因起点在 query 里的位置（对不齐时退化为最小 q） ----
        anc = (
            map_query([gs, ge], a_prim) if len(a_prim)
            else np.array([np.nan, np.nan], dtype="float64")
        )

        # ---- 外显子 × 块 -> 投影片段（可能被切成多段） ----
        n_before = len(pc_rows)
        for k in range(len(exons)):
            if not len(a):
                break
            as_, ae_ = a["StartA"].to_numpy(dtype="float64"), a["EndA"].to_numpy(
                dtype="float64")
            hit_idx = np.flatnonzero((as_ <= exon_ends[k]) & (ae_ >= exon_starts[k]))
            if hit_idx.size == 0:
                continue
            hs = a["StartA"].to_numpy(dtype="float64")
            he = a["EndA"].to_numpy(dtype="float64")
            hb = a["StartB"].to_numpy(dtype="float64")
            hsl = a["slope"].to_numpy(dtype="float64")
            htype = a["Type"].astype(str).to_numpy()
            hchr = a["ChrB"].astype(str).to_numpy()
            for j in hit_idx:
                ps = max(float(exon_starts[k]), hs[j])
                pe = min(float(exon_ends[k]), he[j])
                if pe < ps:
                    continue
                qa = hb[j] + (ps - hs[j]) * hsl[j]
                qb = hb[j] + (pe - hs[j]) * hsl[j]
                pc_rows.append({
                    "sample": s, "exon_id": int(exon_ids[k]),
                    "ref_start": int(ps), "ref_end": int(pe),
                    "q_start": int(round(min(qa, qb))), "q_end": int(round(max(qa, qb))),
                    "block": htype[j], "chrB": hchr[j],
                    "reversed": bool(qa > qb),
                    "on_primary": bool(hchr[j] == prim),
                })

        new_pc = pd.DataFrame(pc_rows[n_before:]) if len(pc_rows) > n_before else None

        # ---- 一个片段都没有的外显子：在对方基因组里不共线 ----
        got = (
            set(new_pc["exon_id"].astype(int).tolist())
            if new_pc is not None else set()
        )
        for eid in exon_ids:
            if int(eid) not in got:
                ab_rows.append({"sample": s, "exon_id": int(eid)})

        # ---- 锚点兜底 + query 侧跨度（只用主染色体上的片段） ----
        pc_p = new_pc.loc[new_pc["on_primary"]] if new_pc is not None else None
        if np.isnan(anc).any() and pc_p is not None and len(pc_p):
            anc[0] = float(pc_p["q_start"].min())
            anc[1] = float(pc_p["q_end"].max())
        span_q = (
            float(pc_p["q_end"].max() - pc_p["q_start"].min())
            if pc_p is not None and len(pc_p) else np.nan
        )

        b_chr = collate(b["ChrB"].dropna().astype(str).unique().tolist())
        b_types = collate(b["Type"].astype(str).unique().tolist())
        status = (
            "absent" if (not len(a) or cov_pct <= 0)
            else ("partial" if cov_pct < STRUCT_OK_COV else "ok")
        )
        st_rows.append({
            "sample": s,
            "primary_chr": prim,
            "anchor": float(anc[0]),
            "span_ref": glen,
            "span_qry": span_q,
            "cov_pct": cov_pct,
            "chrB": ",".join(b_chr),
            "blocks": "/".join(b_types),
            "n_block": len(b),
            "reason": absent_reason(b, int(gs), int(ge)),
            "status": status,
        })

    pieces = pd.DataFrame(pc_rows) if pc_rows else None
    absent = pd.DataFrame(ab_rows, columns=["sample", "exon_id"]) if ab_rows else None
    stats = pd.DataFrame(st_rows) if st_rows else None
    if stats is not None:
        # R 版这里是 data.table::setorder(stats, sample) —— C locale、区分大小写，
        # 与上面选样用的 sort()（locale）**不是同一个顺序**，别统一。
        stats = stats.sort_values("sample", kind="mergesort").reset_index(drop=True)

    return GeneStructure(
        window=win, gene=g.gene, exons=exons, pieces=pieces, absent=absent, stats=stats,
    )


# =============================================================================
# 共享 SV / 看板
# =============================================================================

def sharing_hist(conn: sqlite3.Connection) -> pd.DataFrame:
    """共享分布直方图（`gb_sharing_hist`）：每个携带样本数有多少条不同 SV。"""
    return pd.read_sql_query("SELECT n_samples, n_distinct FROM sharing_hist", conn)


def _shared_sv_where(
    min_samples: int,
    types: Sequence[str] | str | None,
    len_min: float | None,
    len_max: float | None,
) -> tuple[str, list[object]]:
    spec = FilterSpec.from_values(types=types, len_min=len_min, len_max=len_max)
    conds = [f"n_samples >= {int(min_samples)}"]
    params: list[object] = []
    if spec.types:
        conds.append("type IN (" + ", ".join("?" for _ in spec.types) + ")")
        params.extend(spec.types)
    if spec.len_min is not None and np.isfinite(spec.len_min):
        conds.append("len >= ?")
        params.append(float(spec.len_min))
    if spec.len_max is not None and np.isfinite(spec.len_max):
        conds.append("len <= ?")
        params.append(float(spec.len_max))
    return " AND ".join(conds), params


def shared_sv_count(
    conn: sqlite3.Connection,
    min_samples: int = 2,
    types: Sequence[str] | str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
) -> int:
    """当前共享筛选条件下匹配的共享 SV 总数。"""
    where, params = _shared_sv_where(min_samples, types, len_min, len_max)
    return int(conn.execute(
        f"SELECT COUNT(*) FROM sv_shared WHERE {where}", params).fetchone()[0])


def shared_sv(
    conn: sqlite3.Connection,
    min_samples: int = 2,
    types: Sequence[str] | str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
    limit: int | None = DEFAULT_SHARED_LIMIT,
) -> pd.DataFrame:
    """共享 SV 列表（`gb_shared_sv`）：`n_samples >= min_samples`，按共享度降序。

    `limit=None` 返回全部匹配行（用于完整 CSV 导出）。
    """
    where, params = _shared_sv_where(min_samples, types, len_min, len_max)
    sql = (
        "SELECT chr, start, end, type, len, n_samples FROM sv_shared WHERE "
        + where
        + " ORDER BY n_samples DESC, chr, start"
    )
    if limit is not None:
        sql += f" LIMIT {int(limit)}"
    return pd.read_sql_query(sql, conn, params=params)


def dashboard(
    conn: sqlite3.Connection,
    types: Sequence[str] | str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
) -> Dashboard:
    """看板数据（`gb_dashboard`）。

    未过滤时直接读 4 张预聚合表；一旦真的在过滤，就从 `sv` 现算，并且**必须带上与
    建库一致的 SNP 排除条件**（`meta.drop_snp = "1"`），否则勾一下过滤器会凭空多出
    几千万条 SNP。
    """
    meta = read_meta(conn)
    spec = FilterSpec.from_values(types=types, len_min=len_min, len_max=len_max)

    if not spec.is_active():
        return Dashboard(
            meta=meta,
            sample=pd.read_sql_query("SELECT * FROM agg_sample", conn),
            type_chr=pd.read_sql_query("SELECT * FROM agg_sample_type_chr", conn),
            type_len=pd.read_sql_query("SELECT * FROM agg_sample_type_len", conn),
            slen=pd.read_sql_query("SELECT * FROM agg_sample_len", conn),
            filtered=False,
        )

    where, params = spec.where_clause()
    if str(meta.get("drop_snp", "0")) == "1":
        where += " AND type <> 'SNP'"

    dt = pd.read_sql_query(
        f"SELECT sample, class, type, chr, len FROM sv WHERE {where}", conn, params=params
    )
    if dt.empty:
        return Dashboard(meta=meta, filtered=True)

    sample = (
        dt.groupby("sample", sort=True)
        .agg(
            n_total=("type", "size"),
            n_SR=("class", lambda s: int((s == "SR").sum())),
            n_AL=("class", lambda s: int((s == "AL").sum())),
            n_ShV=("class", lambda s: int((s == "ShV").sum())),
            n_NOTAL=("class", lambda s: int((s == "NOTAL").sum())),
        )
        .reset_index()
    )
    type_chr = (
        dt.groupby(["sample", "class", "type", "chr"], sort=True).size().reset_index(name="n")
    )

    ld = dt[(dt["type"] != "SNP") & dt["len"].notna() & (dt["len"] > 0)]
    slen = None
    if len(ld):
        g = ld.groupby("sample", sort=True)["len"]
        slen = pd.DataFrame({
            "sample": list(g.groups.keys()),
            "n": g.size().to_numpy(),
            "p0": g.min().to_numpy(),
            "p10": g.quantile(0.10).to_numpy(),
            "p25": g.quantile(0.25).to_numpy(),
            "p50": g.median().to_numpy(),
            "p75": g.quantile(0.75).to_numpy(),
            "p90": g.quantile(0.90).to_numpy(),
            "p100": g.max().to_numpy(),
        })

    return Dashboard(
        meta=meta, sample=sample, type_chr=type_chr, type_len=None, slen=slen, filtered=True,
    )


__all__ = [
    "DEFAULT_FLANK", "DEFAULT_SHARED_LIMIT", "HIT_COLUMNS",
    "EXON_JOIN_GAP", "AL_TYPES", "STRUCT_BLOCK_TYPES", "STRUCT_OK_COV",
    "GeneInfo", "GeneQuery", "MultiGeneQuery", "Dashboard", "GeneStructure",
    "sample_names", "collate", "sort_sample_names", "lookup_gene", "gene_info",
    "search_gene", "query_gene", "query_genes", "overlap_indices",
    "gene_segments", "gene_insdel",
    "gene_exons", "union_len", "map_query", "absent_reason", "gene_structure",
    "sharing_hist", "shared_sv", "shared_sv_count", "dashboard",
]

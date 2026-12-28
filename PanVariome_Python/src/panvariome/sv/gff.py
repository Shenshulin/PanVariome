"""GFF3 / GTF 注释解析与 SV 区域归属。

R 源：`R/syri_gff.R`（逐函数对照，见 `docs/R_TO_PYTHON_MAPPING.md` §2）。

区域优先级（从高到低，**后写覆盖先写**）
--------------------------------------
```
CDS  >  5'UTR  >  3'UTR  >  内含子  >  启动子  >  基因间
```
即一条 SV 若同时压到 A 基因的 CDS 和 B 基因的启动子，最终判为 CDS。

三条「看起来可以简化、实际会让数字对不上」的规则
--------------------------------------------
1. **属性键是列级选取，不是行级**：R 的 `.syri_gff_attr()` 先找「第一个在本列中
   至少命中一行」的键，然后用这个键去解析**所有**行；不是每行各自挑第一个命中的键。
2. **泛化 UTR 按链拆分**：只有注释里既没有 `five_prime_UTR` 也没有
   `three_prime_UTR`、只给了通用 `UTR` 时才启动；+ 链靠近基因 start 的那段算 5'UTR，
   - 链靠近基因 end 的那段算 5'UTR；落在所有基因之外的 UTR 无法判断方向，归 3'UTR。
3. **启动子带链方向**：+ 链 `[start-upstream, start-1]`、- 链 `[end+1, end+upstream]`，
   链未知（`.` / `?`）的基因不产出启动子；`start` 夹到 1 后若 `start > end` 则丢弃
   （即基因起点为 1 的 + 链基因没有启动子区间）。

转录本层级（Q1）
----------------
本模块保持 R 版的**扁平**结构：`gene` / `cds` / `utr5` / `utr3` 只存 `chr/start/end`，
不区分转录本。多转录本若参与区域判定，同一条 SV 可能被判成多个区域、CDS 计数也会翻倍，
直接推翻既有库的 526,075 断言。转录本关系留给可选的附加表，不参与任何统计。
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from panvariome.logging import get_logger
from panvariome.sv.parser import cache_get, cache_key, cache_set

log = get_logger(__name__)

#: 区域等级（顺序即优先级，作图配色与因子水平都依赖它）
REGION_LEVELS: tuple[str, ...] = ("CDS", "5'UTR", "3'UTR", "内含子", "启动子", "基因间")

#: 区域配色（与 R 版 `SYRI_REGION_COLORS` 一致）
REGION_COLORS: dict[str, str] = {
    "CDS": "#1F618D",
    "5'UTR": "#5499C7",
    "3'UTR": "#85C1E9",
    "内含子": "#A9CCE3",
    "启动子": "#C0392B",
    "基因间": "#BDC3C7",
}

#: 启动子上游长度默认值（R: `SYRI_PROMOTER_DEFAULT`）
PROMOTER_DEFAULT = 2000

#: GFF 取列：1/3/4/5/7/9（0-based: 0/2/3/4/6/8）
_GFF_COLS = (0, 2, 3, 4, 6, 8)
_GFF_NAMES = ("chr", "type", "start", "end", "strand", "attr")

#: 五类 / 三类 UTR 的归一化名（归一化会去掉所有非字母数字字符）
_UTR5_FEATS = ("fiveprimeutr", "5utr", "utr5")
_UTR3_FEATS = ("threeprimeutr", "3utr", "utr3")

#: 解析基因 ID 时依次尝试的键（列级首个命中，见模块文档第 1 条）
GENE_ID_KEYS: tuple[str, ...] = ("ID", "gene_id", "Name", "Parent")


# =============================================================================
# 结果对象
# =============================================================================

@dataclass(frozen=True, slots=True)
class GffAnnotation:
    """`read_gff()` 的返回值（对应 R 版 `syri_read_gff()` 的 list）。

    R 版把失败也表达成 `ok = FALSE` 的 list 而不是抛异常，这里保持一致：
    调用方先看 `ok`，再看 `msg`。`genes/cds/utr5/utr3` 为空时是 `None`（不是空表），
    因为下游大量代码用 `is.null()` 语义判断「有没有这一层」。
    """

    ok: bool
    msg: str = ""
    path: Path | None = None
    chr_levels: tuple[str, ...] = ()
    genes: pd.DataFrame | None = None
    cds: pd.DataFrame | None = None
    utr5: pd.DataFrame | None = None
    utr3: pd.DataFrame | None = None
    counts: pd.DataFrame | None = None
    n_rows: int = 0
    has_generic_utr: bool = False

    @property
    def n_genes(self) -> int:
        return 0 if self.genes is None else len(self.genes)

    def summary(self) -> dict[str, int]:
        """各层行数（日志与 `gff-info` 共用）。"""
        return {
            "n_rows": self.n_rows,
            "n_genes": self.n_genes,
            "n_cds": 0 if self.cds is None else len(self.cds),
            "n_utr5": 0 if self.utr5 is None else len(self.utr5),
            "n_utr3": 0 if self.utr3 is None else len(self.utr3),
            "n_chr": len(self.chr_levels),
        }


# =============================================================================
# 基础工具
# =============================================================================

def normalize_feature(values: Iterable[object]) -> pd.Series:
    """特征名归一化：小写 + 去掉所有非字母数字字符。

    `five_prime_UTR` / `5'UTR` / `five prime UTR` 都归到 `fiveprimeutr`；
    `mRNA` → `mrna`，`CDS` → `cds`。
    """
    s = pd.Series(values, dtype="object")
    return s.astype("string").str.lower().str.replace(r"[^a-z0-9]", "", regex=True)


def _attr_pattern(key: str) -> str:
    """单个键的取值正则（与 R 版 `paste0("(?:^|;)\\s*", k, "[= ]\\s*\"?([^;\"]*)\"?")` 等价）。"""
    return r"(?:^|;)\s*" + re.escape(key) + r"[= ]\s*\"?([^;\"]*)\"?"


def _attr_one(attr: pd.Series, key: str) -> pd.Series:
    return attr.astype("string").str.extract(_attr_pattern(key), expand=False).str.strip()


def parse_attributes(
    attr: pd.Series | Sequence[object] | str,
    keys: Sequence[str] = GENE_ID_KEYS,
) -> pd.Series:
    """从 attributes 里取「第一个命中的键」的值（GFF3 的 `k=v` 与 GTF 的 `k "v"` 同时支持）。

    关键点：**先挑键、再取值**。只要某个键在本列至少命中一行，就用它解析所有行，
    其余键完全不参与。这与「逐行挑第一个命中的键」会得到不同结果（当同一文件里
    基因行的 ID 写法不完全一致时），而 R 版是前者。

    标量输入返回 `str | None`，序列输入返回 `pd.Series`。
    """
    scalar = isinstance(attr, str)
    s = pd.Series([attr], dtype="object") if scalar else pd.Series(attr, dtype="object")

    out: pd.Series | None = None
    for key in keys:
        got = _attr_one(s, key)
        if got.notna().any():
            out = got
            break
    if out is None:
        out = pd.Series([pd.NA] * len(s), dtype="string")

    if scalar:
        value = out.iloc[0]
        return None if pd.isna(value) else str(value)
    return out


def parse_gene_ids(txt: str | Sequence[str] | None) -> list[str]:
    """解析用户粘贴的基因 ID：换行、逗号、分号、制表符、空格都当分隔符，去重保序。"""
    if txt is None:
        return []
    raw = txt if isinstance(txt, str) else "\n".join(str(x) for x in txt)
    parts = [p.strip() for p in re.split(r"[\s,;]+", raw)]
    seen: dict[str, None] = {}
    for p in parts:
        if p:
            seen.setdefault(p, None)
    return list(seen)


# =============================================================================
# 读取注释
# =============================================================================

def _read_feature_table(path: Path) -> pd.DataFrame:
    """读 6 列并丢掉空行/坏行（对应 R 版 `fread(..., fill = TRUE)` + 过滤）。"""
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        comment="#",
        usecols=list(_GFF_COLS),
        names=list(_GFF_NAMES),
        dtype=str,
        na_filter=False,        # 空字段留空串，稍后与 NA 一起过滤
        skip_blank_lines=True,
        on_bad_lines="skip",    # 少列/多列行在 R 版里靠 fill=TRUE 撑开再被过滤掉
        engine="c",
    )
    if df.empty:
        raise ValueError("文件里没有可用的特征行")

    start = pd.to_numeric(df["start"], errors="coerce")
    end = pd.to_numeric(df["end"], errors="coerce")
    keep = (
        df["chr"].str.strip().ne("")
        & df["type"].str.strip().ne("")
        & start.notna()
        & end.notna()
        & (start <= end)
    )
    df = df.loc[keep].copy()
    if df.empty:
        raise ValueError("文件里没有可用的特征行")
    df["start"] = start[keep].astype("int64")
    df["end"] = end[keep].astype("int64")
    df["feat"] = normalize_feature(df["type"]).astype("object")
    return df


def _mk(df: pd.DataFrame) -> pd.DataFrame:
    """区间三列（`chr/start/end`），供 CDS/UTR 使用。"""
    return df.loc[:, ["chr", "start", "end"]].reset_index(drop=True)


def _split_generic_utr(
    gu: pd.DataFrame, genes: pd.DataFrame | None
) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    """把通用 `UTR` 按链拆成 5'/3'（R 版 `foverlaps(type = "within")` 那一段）。"""
    if genes is None or genes.empty:
        # 没有基因就无从判断方向：全部归 3'，避免瞎猜（R 版同）
        return None, gu

    pairs = _within_pairs(gu, genes)
    if not pairs:
        return None, gu

    gu_idx, g_idx = pairs
    utr_s = gu["start"].to_numpy()[gu_idx]
    utr_e = gu["end"].to_numpy()[gu_idx]
    g_s = genes["start"].to_numpy()[g_idx]
    g_e = genes["end"].to_numpy()[g_idx]
    strand = genes["strand"].to_numpy()[g_idx]

    d_start = utr_s - g_s          # UTR 距基因起点的距离
    d_end = g_e - utr_e            # UTR 距基因终点的距离
    known = np.array([s in ("+", "-") for s in strand], dtype=bool)
    plus = strand == "+"
    is5 = known & ((plus & (d_start <= d_end)) | (~plus & (d_end <= d_start)))

    sel5 = pd.DataFrame({"chr": gu["chr"].to_numpy()[gu_idx], "start": utr_s, "end": utr_e})[is5]
    sel3 = pd.DataFrame({"chr": gu["chr"].to_numpy()[gu_idx], "start": utr_s, "end": utr_e})[~is5]
    return (sel5.reset_index(drop=True) if len(sel5) else None,
            sel3.reset_index(drop=True) if len(sel3) else None)


def _within_pairs(inner: pd.DataFrame, outer: pd.DataFrame) -> tuple[np.ndarray, np.ndarray] | None:
    """`outer` 完全包含 `inner` 的配对（按 chr 分组；等价 `foverlaps(type = "within")`）。

    同一段 UTR 若被多个基因包含，会产生多行 —— R 版 `foverlaps` 也是如此，
    后续按链拆分时每个基因各判一次，这里不预先去重。
    """
    idx_in: list[int] = []
    idx_out: list[int] = []
    inner_start = inner["start"].to_numpy()
    inner_end = inner["end"].to_numpy()

    for chrom, g in outer.groupby("chr", sort=False):
        m = inner["chr"].to_numpy() == chrom
        if not m.any():
            continue
        ii = np.flatnonzero(m)
        gs_all = g["start"].to_numpy()
        ge_all = g["end"].to_numpy()
        gpos = g.index.to_numpy()                   # 组内位置 -> outer 的行号
        order = np.argsort(gs_all, kind="mergesort")
        gs, ge = gs_all[order], ge_all[order]
        pref = np.maximum.accumulate(ge)

        s = inner_start[ii]
        e = inner_end[ii]
        # hi：最后一个 start <= inner.start；lo：第一个「前缀最大 end >= inner.end」的位置
        hi = np.searchsorted(gs, s, side="right") - 1
        lo = np.searchsorted(pref, e, side="left")
        for pos in np.flatnonzero((hi >= 0) & (lo <= hi)):
            for t in range(int(lo[pos]), int(hi[pos]) + 1):
                if ge[t] >= e[pos]:
                    idx_in.append(int(ii[pos]))
                    idx_out.append(int(gpos[order[t]]))

    if not idx_in:
        return None
    return np.asarray(idx_in, dtype=np.int64), np.asarray(idx_out, dtype=np.int64)


def read_gff(path: str | Path, use_cache: bool = True) -> GffAnnotation:
    """读取 GFF3/GTF，返回基因与 CDS/UTR 区间。

    与 R 版一样**不抛异常**：解析失败返回 `GffAnnotation(ok=False, msg=...)`，
    让建库流程能给出「注释读不了但 SV 照常统计」的降级路径。
    """
    p = Path(path)
    key = cache_key(p, "gff") if p.exists() else ""
    if use_cache and key:
        hit = cache_get(key)
        if isinstance(hit, GffAnnotation):
            return hit

    try:
        if not p.exists():
            raise FileNotFoundError(f"文件不存在：{p}")
        if p.is_dir():
            raise IsADirectoryError(f"期望注释文件，但给的是目录：{p}")

        dt = _read_feature_table(p)

        counts = (
            dt.groupby("type", dropna=False, sort=False)
            .size()
            .rename("N")
            .reset_index()
        )
        # R: keyby(type)[order(-N)] —— N 降序，同 N 时按 type 升序（稳定排序）
        counts = counts.sort_values(["N", "type"], ascending=[False, True],
                                    kind="mergesort").reset_index(drop=True)

        # --- 基因：优先 gene，没有就退回 mRNA/transcript ---
        gsel = dt[dt["feat"] == "gene"]
        if gsel.empty:
            gsel = dt[dt["feat"].isin(["mrna", "transcript"])]

        genes: pd.DataFrame | None = None
        if not gsel.empty:
            gid = parse_attributes(gsel["attr"], GENE_ID_KEYS).astype("object")
            blank = gid.isna() | (gid.astype("string").fillna("").str.len() == 0)
            if blank.any():
                gid = gid.copy()
                gid.loc[blank] = [f"gene_{i + 1}" for i in np.flatnonzero(blank)]
            strand = gsel["strand"].astype("object")
            # 只认 "+"/"-"，其余（"."、"?"、空）一律 NA —— R 版是 fifelse(...) 赋 NA，
            # 这里显式建 object 数组，避免 pandas 把 None 又转成 NaN（写库都是 NULL，
            # 但读回来比较时 nan != None，测试与人工核对都会被绊一下）
            strand_arr = np.array(
                [s if s in ("+", "-") else None for s in strand.tolist()], dtype=object
            )
            genes = pd.DataFrame({
                "chr": gsel["chr"].to_numpy(),
                "start": gsel["start"].to_numpy(),
                "end": gsel["end"].to_numpy(),
                "strand": strand_arr,
                "gene": gid.to_numpy(),
            })

        cds = _mk(dt[dt["feat"] == "cds"]) if (dt["feat"] == "cds").any() else None
        utr5 = _mk(dt[dt["feat"].isin(_UTR5_FEATS)]) if dt["feat"].isin(_UTR5_FEATS).any() else None
        utr3 = _mk(dt[dt["feat"].isin(_UTR3_FEATS)]) if dt["feat"].isin(_UTR3_FEATS).any() else None

        gen_utr = dt[dt["feat"] == "utr"]
        has_generic = len(gen_utr) > 0
        if has_generic and utr5 is None and utr3 is None:
            gu = _mk(gen_utr)
            utr5, utr3 = _split_generic_utr(gu, genes)

        res = GffAnnotation(
            ok=True,
            path=p,
            chr_levels=tuple(sorted(dt["chr"].unique().tolist())),
            genes=genes,
            cds=cds,
            utr5=utr5,
            utr3=utr3,
            counts=counts,
            n_rows=len(dt),
            has_generic_utr=has_generic,
        )
    except Exception as exc:  # noqa: BLE001 —— R 版同样把所有错误收进 ok=FALSE
        msg = str(exc)
        if isinstance(exc, pd.errors.EmptyDataError):
            msg = ("文件里没有可用的特征行：可能只有注释行（# 开头）、空行，"
                   "或者不是制表符分隔的 9 列 GFF/GTF。")
        res = GffAnnotation(ok=False, msg=msg, path=p)

    if res.ok and key:
        cache_set(key, res)
    return res


# =============================================================================
# 启动子
# =============================================================================

def promoter_intervals(
    genes: pd.DataFrame | None,
    upstream: int = PROMOTER_DEFAULT,
) -> pd.DataFrame | None:
    """启动子区间（考虑链方向）。

    + 链：TSS = start，区间 `[start-upstream, start-1]`
    - 链：TSS = end，  区间 `[end+1, end+upstream]`

    `start` 夹到 1 之后若 `start > end` 则丢弃 —— 即起点为 1 的 + 链基因没有启动子，
    这是 R 版 `res[start <= end]` 的实际效果，不要「贴心地」补成 1 bp。
    """
    if genes is None or genes.empty:
        return None
    try:
        up = int(upstream)
    except (TypeError, ValueError):
        up = PROMOTER_DEFAULT
    if up < 1:
        up = PROMOTER_DEFAULT

    g = genes[genes["strand"].isin(["+", "-"])]
    if g.empty:
        return None

    parts: list[pd.DataFrame] = []
    plus = g[g["strand"] == "+"]
    if not plus.empty:
        start = np.maximum(1, plus["start"].to_numpy() - up)
        parts.append(pd.DataFrame({
            "chr": plus["chr"].to_numpy(),
            "start": start,
            "end": plus["start"].to_numpy() - 1,
            "gene": plus["gene"].to_numpy(),
            "strand": "+",
            "tss": plus["start"].to_numpy(),
        }))
    minus = g[g["strand"] == "-"]
    if not minus.empty:
        parts.append(pd.DataFrame({
            "chr": minus["chr"].to_numpy(),
            "start": minus["end"].to_numpy() + 1,
            "end": minus["end"].to_numpy() + up,
            "gene": minus["gene"].to_numpy(),
            "strand": "-",
            "tss": minus["end"].to_numpy(),
        }))

    res = pd.concat(parts, ignore_index=True)
    res = res[res["start"] <= res["end"]].reset_index(drop=True)
    return res if len(res) else None


# =============================================================================
# 区间重叠（向量化）
# =============================================================================

def _overlap_pairs(
    sv_chr: np.ndarray,
    sv_start: np.ndarray,
    sv_end: np.ndarray,
    feat: pd.DataFrame,
) -> tuple[np.ndarray, np.ndarray] | None:
    """SV 与特征区间的全部重叠配对（chr 相同且 `sv.start <= f.end` 且 `f.start <= sv.end`）。

    返回 `(sv_index, feat_index)`，其中 `sv_index` 是 0..n-1 的位置下标。
    同一条 SV 的配对按 `feat_index` 升序排列（特征按 `(start, end)` 排序后的自然顺序），
    这样「取第一条」就等于 R 版 `foverlaps` 输出里的第一行。
    """
    out_sv: list[np.ndarray] = []
    out_ft: list[np.ndarray] = []
    fchr = feat["chr"].to_numpy()

    for chrom, g in feat.groupby("chr", sort=False):
        m = sv_chr == chrom
        if not m.any():
            continue
        ii = np.flatnonzero(m)
        fs = g["start"].to_numpy()
        fe = g["end"].to_numpy()
        gpos = g.index.to_numpy()                   # 组内位置 -> feat 的行号
        order = np.argsort(fs, kind="mergesort")    # 稳定：同 start 保持原顺序
        fs, fe = fs[order], fe[order]
        pref = np.maximum.accumulate(fe)

        s = sv_start[ii]
        e = sv_end[ii]
        hi = np.searchsorted(fs, e, side="right") - 1        # 最后一个 start <= e
        lo = np.searchsorted(pref, s, side="left")           # 第一个前缀最大值 >= s
        counts = np.maximum(hi - lo + 1, 0)

        total = int(counts.sum())
        if total == 0:
            continue
        starts = np.repeat(lo, counts)
        # 展开成 [lo, lo+1, ..., hi]
        offsets = np.arange(total) - np.repeat(np.cumsum(counts) - counts, counts)
        fidx = starts + offsets
        keep = fe[fidx] >= np.repeat(s, counts)
        if not keep.any():
            continue
        out_sv.append(ii[np.repeat(np.arange(len(ii)), counts)][keep])
        out_ft.append(gpos[order[fidx[keep]]])

    if not out_sv:
        return None
    return np.concatenate(out_sv), np.concatenate(out_ft)


def _scan_overlaps(
    sv_chr: np.ndarray,
    sv_start: np.ndarray,
    sv_end: np.ndarray,
    feat: pd.DataFrame,
) -> list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """逐染色体扫一遍，返回 `[(sv_pos, first_feat_pos, feat_start, feat_end), ...]`。

    * `sv_pos`：该染色体上**至少命中一个特征**的 SV 位置；
    * `first_feat_pos`：按特征 `start` 升序的第一条命中（等价 R `foverlaps` 输出的第一行）。

    做法：特征按 start 排序并取 end 的前缀最大值，于是
    「存在特征满足 start <= SV.end 且 end >= SV.start」
    == 「第一个前缀最大值 >= SV.start 的位置 j 不晚于最后一个 start <= SV.end 的位置 hi」。
    这一步是 O(n log m)，不需要把重叠对全部展开。
    """
    out: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
    for chrom, g in feat.groupby("chr", sort=False):
        m = sv_chr == chrom
        if not m.any():
            continue
        ii = np.flatnonzero(m)
        fs = g["start"].to_numpy()
        fe = g["end"].to_numpy()
        gpos = g.index.to_numpy()                  # 组内位置 -> feat 的行号
        order = np.argsort(fs, kind="mergesort")
        fs_sorted, fe_sorted = fs[order], fe[order]
        pref = np.maximum.accumulate(fe_sorted)

        s = sv_start[ii]
        e = sv_end[ii]
        hi = np.searchsorted(fs_sorted, e, side="right") - 1   # 最后一个 start <= e
        j = np.searchsorted(pref, s, side="left")              # 第一个前缀最大值 >= s
        ok = (hi >= 0) & (j <= hi)
        if not ok.any():
            continue
        out.append((ii[ok], gpos[order[j[ok]]], fs_sorted[j[ok]], fe_sorted[j[ok]]))
    return out


def _any_overlap(
    sv_chr: np.ndarray,
    sv_start: np.ndarray,
    sv_end: np.ndarray,
    feat: pd.DataFrame | None,
) -> np.ndarray:
    """每条 SV 是否与任一特征重叠（长度 = SV 数，bool）。"""
    n = len(sv_chr)
    mask = np.zeros(n, dtype=bool)
    if feat is None or feat.empty or n == 0:
        return mask
    for sv_pos, _f, _s, _e in _scan_overlaps(sv_chr, sv_start, sv_end, feat):
        mask[sv_pos] = True
    return mask


def _first_hit(
    sv_chr: np.ndarray,
    sv_start: np.ndarray,
    sv_end: np.ndarray,
    feat: pd.DataFrame | None,
    value_col: str | None = None,
) -> pd.Series | None:
    """每条 SV 命中的「第一条」特征（按特征 start 升序）。

    返回 Series（index = SV 位置），值为 `True`（`value_col` 为空）或该特征的取值。
    无命中的 SV 不在 Series 里 —— 与 R 版 `h_gene[i, on = ".i"]` 只覆盖命中行的行为一致。
    """
    if feat is None or feat.empty:
        return None
    scans = _scan_overlaps(sv_chr, sv_start, sv_end, feat)
    if not scans:
        return None
    sv_pos = np.concatenate([x[0] for x in scans])
    ft_pos = np.concatenate([x[1] for x in scans])
    if value_col is None:
        return pd.Series(True, index=sv_pos, dtype=bool)
    return pd.Series(feat[value_col].to_numpy()[ft_pos], index=sv_pos)


# =============================================================================
# SV 区域注释
# =============================================================================

def annotate_sv(
    sv: pd.DataFrame | None,
    gff: GffAnnotation | None,
    upstream: int = PROMOTER_DEFAULT,
) -> pd.DataFrame | None:
    """给 SV 加上 `Region` / `Gene` / `TSS距离` 三列（R: `syri_annotate_sv`）。

    * 无坐标（`ChrA/StartA/EndA` 任一为空）的记录会被**丢弃**，
      丢弃条数挂在返回表的 `attrs["n_dropped_no_coord"]` 上；
    * `Region` 是 `REGION_LEVELS` 有序分类，作图与汇总都依赖这个顺序；
    * `Gene` 取「最贴近的那一层」：落在基因体内取基因体所属基因，
      只在启动子里则取启动子所属基因；`TSS距离` 只对启动子命中赋值。
    """
    if sv is None or len(sv) == 0:
        return None
    if gff is None or not gff.ok:
        return None

    need = {"ChrA", "StartA", "EndA"}
    missing = need - set(sv.columns)
    if missing:
        raise ValueError(f"annotate_sv 缺少列：{sorted(missing)}")

    d = sv.copy()
    n0 = len(d)
    coord_ok = d["ChrA"].notna() & d["StartA"].notna() & d["EndA"].notna()
    d = d.loc[coord_ok].reset_index(drop=True)
    n_drop = n0 - len(d)
    if d.empty:
        return None

    sv_chr = d["ChrA"].astype("object").to_numpy()
    sv_s = pd.to_numeric(d["StartA"], errors="coerce").to_numpy().astype("int64")
    sv_e = pd.to_numeric(d["EndA"], errors="coerce").to_numpy().astype("int64")

    # CDS / UTR 只关心「有没有压到」，不需要具体是哪一条 → O(n) 布尔掩码
    m_cds = _any_overlap(sv_chr, sv_s, sv_e, gff.cds)
    m_u5 = _any_overlap(sv_chr, sv_s, sv_e, gff.utr5)
    m_u3 = _any_overlap(sv_chr, sv_s, sv_e, gff.utr3)
    # 基因体要带出基因名（第一条命中）
    h_gene = _first_hit(sv_chr, sv_s, sv_e, gff.genes, value_col="gene")

    prom = promoter_intervals(gff.genes, upstream)
    h_prom: pd.DataFrame | None = None
    if prom is not None and not prom.empty:
        pairs = _overlap_pairs(sv_chr, sv_s, sv_e, prom)
        if pairs is not None:
            sv_idx, ft_idx = pairs
            strand = prom["strand"].to_numpy()[ft_idx]
            tss = prom["tss"].to_numpy()[ft_idx]
            dist = np.where(strand == "+", tss - sv_e[sv_idx], sv_s[sv_idx] - tss)
            cand = pd.DataFrame({
                "sv": sv_idx,
                "gene": prom["gene"].to_numpy()[ft_idx],
                "dist": dist,
                "fstart": prom["start"].to_numpy()[ft_idx],
            })
            # 同一条 SV 命中多个启动子时取距离最近的那个；并列按特征 start 升序（R 的 y 顺序）
            cand = cand.sort_values(["sv", "dist", "fstart"], kind="mergesort")
            h_prom = cand.drop_duplicates("sv", keep="first").set_index("sv")

    # 由低到高依次覆盖：基因间 < 启动子 < 内含子 < 3'UTR < 5'UTR < CDS
    region = np.full(len(d), "基因间", dtype=object)
    if h_prom is not None:
        region[h_prom.index.to_numpy()] = "启动子"
    if h_gene is not None:
        region[h_gene.index.to_numpy()] = "内含子"
    region[m_u3] = "3'UTR"
    region[m_u5] = "5'UTR"
    region[m_cds] = "CDS"

    gene = np.full(len(d), None, dtype=object)
    if h_prom is not None:
        gene[h_prom.index.to_numpy()] = h_prom["gene"].to_numpy()
    if h_gene is not None:
        gene[h_gene.index.to_numpy()] = h_gene.to_numpy()

    tss_dist = pd.Series([pd.NA] * len(d), dtype="Int64")
    if h_prom is not None:
        tss_dist.iloc[h_prom.index.to_numpy()] = pd.array(
            h_prom["dist"].to_numpy(), dtype="Int64"
        )

    d["Region"] = pd.Categorical(region, categories=list(REGION_LEVELS), ordered=True)
    d["Gene"] = gene
    d["TSS距离"] = tss_dist
    d.attrs["n_dropped_no_coord"] = n_drop
    return d


def region_summary(annot: pd.DataFrame | None, sample: str | None = None) -> pd.DataFrame | None:
    """区域 × 类型计数（R: `syri_region_summary`）。

    没有 `Sample` 列时用 `sample` 参数（默认「全部」）补一列，避免汇总表缺一维。
    """
    if annot is None or len(annot) == 0:
        return None
    d = annot
    if "Sample" not in d.columns:
        d = d.copy()
        d["Sample"] = "全部" if sample is None else sample

    out = (
        d.groupby(["Sample", "Region", "Type"], observed=True, dropna=False)
        .size()
        .rename("N")
        .reset_index()
    )
    out["N"] = out["N"].astype("int64")
    # Sample 升序、Region 按优先级、N 降序
    out = out.sort_values(
        ["Sample", "Region", "N"], ascending=[True, True, False], kind="mergesort"
    ).reset_index(drop=True)
    return out


def gene_sv_overlap(
    sv: pd.DataFrame | None,
    genes: pd.DataFrame | None,
    gene_ids: str | Sequence[str] | None,
    upstream: int = PROMOTER_DEFAULT,
) -> dict[str, object] | None:
    """基因集 × SV 重叠（`R/syri_gff.R::syri_gene_sv_overlap`）。

    输入
    ----
    * `sv`      —— SV 明细表，至少含 `ChrA/StartA/EndA`；可带
                   `Sample/ID/Type/Len`（这些列原样带进 `detail`）。
    * `genes`   —— `read_gff()` 的 `.genes`（列 `chr/start/end/gene/strand`）。
    * `gene_ids`—— 目标基因 ID，字符串或序列；分隔符走 `parse_gene_ids()`。
    * `upstream`—— 启动子上游长度（默认 2000，链方向见 `promoter_intervals`）。

    返回 `dict(summary, detail, n_found, n_missing, missing)`；`genes` 为空、
    或 `gene_ids` 解析后为空时返回 `None`（与 R 的 `NULL` 一致）。

    `summary`：每个目标基因一行，含 `Gene/Chr/Start/End/Strand` 与
    `n_SV`（唯一重叠 SV 数）、`n_gene_body`、`n_promoter`，按
    `n_SV 降序 → Gene 码位序` 排序。
    `detail`：每个 `(基因, SV)` 一行，`Kind` 为 `Gene body` / `Promoter` /
    `Gene body + Promoter`（同一 SV 同时压到基因体与启动子时合并成一条），
    并带上 SV 原有列，按 `Gene, ChrA, StartA` 排序。

    口径
    ----
    * 重叠是**闭区间任意重叠**：`sv.start <= feat.end AND sv.end >= feat.start`，
      且 `ChrA` 与 `chr` 相等 —— 直接复用 `annotate_sv` 的 `_overlap_pairs()`，
      避免两套重叠实现分叉。
    * `Kind` 合并用 `sort(unique(...))` 的码位序 → 恒为
      `"Gene body + Promoter"`（R 在 C locale 下同样）。
    * 坐标任一为 NA 的 SV 记录直接丢弃；`StartA > EndA` 不做「贴心」修正
      （R 的 `foverlaps` 也不修正，这类记录不会命中）。
    * `n_*` 统计的是**唯一 SV 条数**，不是命中行数：同一个 (基因, SV) 在
      基因体和启动子各记一次时，`n_SV` 仍只算 1。
    * 没找到的基因仍出现在 `summary` 里（计数全 0），并进 `missing`。
    """
    if genes is None or genes.empty:
        return None
    ids = parse_gene_ids(gene_ids)
    if not ids:
        return None

    g = genes[genes["gene"].astype(str).isin(ids)].copy()
    found = [str(x) for x in pd.unique(g["gene"].astype(str))]
    found_set = set(found)
    missing = [x for x in ids if x not in found_set]

    base = pd.DataFrame({
        "Gene": g["gene"].astype(str).to_numpy(),
        "Chr": g["chr"].astype(str).to_numpy(),
        "Start": pd.to_numeric(g["start"], errors="coerce").to_numpy(),
        "End": pd.to_numeric(g["end"], errors="coerce").to_numpy(),
        "Strand": g["strand"].astype(str).to_numpy(),
    })

    def finish(agg: pd.DataFrame | None,
               detail: pd.DataFrame | None) -> dict[str, object]:
        out = base.copy()
        if agg is None or agg.empty:
            for c in ("n_SV", "n_gene_body", "n_promoter"):
                out[c] = 0
        else:
            out = out.merge(agg, on="Gene", how="left")
            for c in ("n_SV", "n_gene_body", "n_promoter"):
                out[c] = pd.to_numeric(out[c], errors="coerce").fillna(0).astype("int64")
        out = out.sort_values(["n_SV", "Gene"], ascending=[False, True],
                              kind="mergesort").reset_index(drop=True)
        return {
            "summary": out,
            "detail": detail,
            "n_found": len(found),
            "n_missing": len(missing),
            "missing": missing,
        }

    if g.empty or sv is None or sv.empty:
        return finish(None, None)

    need = {"ChrA", "StartA", "EndA"}
    absent = need - set(sv.columns)
    if absent:
        raise ValueError(f"gene_sv_overlap 缺少列：{sorted(absent)}")

    d = sv.copy()
    coord_ok = d["ChrA"].notna() & d["StartA"].notna() & d["EndA"].notna()
    d = d.loc[coord_ok].reset_index(drop=True)
    if d.empty:
        return finish(None, None)

    sv_chr = d["ChrA"].astype(object).to_numpy()
    sv_s = pd.to_numeric(d["StartA"], errors="coerce").to_numpy().astype("int64")
    sv_e = pd.to_numeric(d["EndA"], errors="coerce").to_numpy().astype("int64")

    def hit_kind(feat: pd.DataFrame | None, kind: str) -> pd.DataFrame | None:
        """返回唯一 `(.sv, gene, Kind)` 三元组；无命中返回 None。"""
        if feat is None or feat.empty:
            return None
        f = feat[["chr", "start", "end", "gene"]].reset_index(drop=True)
        pairs = _overlap_pairs(sv_chr, sv_s, sv_e, f)
        if pairs is None:
            return None
        si, fi = pairs
        res = pd.DataFrame({
            "sv_i": si,
            "gene": f.loc[fi, "gene"].astype(str).to_numpy(),
            "Kind": kind,
        })
        return res.drop_duplicates(subset=["sv_i", "gene", "Kind"],
                                   ignore_index=True)

    body = g[["chr", "start", "end", "gene"]]
    prom = promoter_intervals(g, upstream)
    parts = [hit_kind(body, "Gene body"), hit_kind(prom, "Promoter")]
    parts = [p for p in parts if p is not None and len(p)]
    if not parts:
        return finish(None, None)
    hit = pd.concat(parts, ignore_index=True)
    hit = hit[hit["gene"].astype(bool) & (hit["gene"].astype(str) != "")]
    if hit.empty:
        return finish(None, None)

    # --- detail：同一个 (基因, SV) 合并 Kind（码位序，与 R 的 sort(unique) 一致）
    one = (hit.groupby(["sv_i", "gene"], as_index=False, sort=False)
           .agg(Kind=("Kind", lambda s: " + ".join(sorted(set(s))))))
    keep = [c for c in ("Sample", "ID", "Type", "ChrA", "StartA", "EndA", "Len")
            if c in d.columns]
    detail = one.merge(d[keep], left_on="sv_i", right_index=True,
                       how="left", sort=False)
    detail = detail.rename(columns={"gene": "Gene"}).drop(columns=["sv_i"])
    detail = detail[["Gene", "Kind"] + keep]
    detail = detail.sort_values(["Gene", "ChrA", "StartA"],
                                kind="mergesort").reset_index(drop=True)

    # --- agg：三个计数都按「唯一 SV 条数」
    agg = (hit.groupby("gene", as_index=False, sort=False)
           .agg(n_SV=("sv_i", "nunique"))
           .rename(columns={"gene": "Gene"}))
    n_body = (hit.loc[hit["Kind"] == "Gene body"]
              .groupby("gene")["sv_i"].nunique())
    n_prom = (hit.loc[hit["Kind"] == "Promoter"]
              .groupby("gene")["sv_i"].nunique())
    agg["n_gene_body"] = agg["Gene"].map(n_body).fillna(0).astype("int64")
    agg["n_promoter"] = agg["Gene"].map(n_prom).fillna(0).astype("int64")
    return finish(agg, detail)


__all__ = [
    "REGION_LEVELS", "REGION_COLORS", "PROMOTER_DEFAULT", "GENE_ID_KEYS",
    "GffAnnotation", "normalize_feature", "parse_attributes", "parse_gene_ids",
    "read_gff", "promoter_intervals", "annotate_sv", "region_summary",
    "gene_sv_overlap",
]

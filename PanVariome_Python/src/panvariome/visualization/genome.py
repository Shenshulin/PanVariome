"""基因组尺度图：看板五图、基因窗口三图、INS/DEL 真实比例轨道。

R 源（逐一对应）
----------------
* `R/gb_plot.R::gb_plot_sharing`            -> `plot_sharing()`
* `R/gb_plot.R::gb_plot_sample_class`       -> `plot_sample_class()`
* `R/gb_plot.R::gb_plot_sample_type`        -> `plot_sample_type()`
* `R/gb_plot.R::gb_plot_chr_heatmap`        -> `plot_chr_heatmap()`
* `R/gb_plot.R::gb_plot_len_box`            -> `plot_length_box()`
* `R/gb_plot.R::gb_plot_gene_sample`        -> `plot_gene_counts()`
* `R/gb_plot.R::gb_plot_gene_region`        -> `plot_region()`
* `R/gb_plot.R::gb_plot_gene_insdel`        -> `plot_insdel_track()`（几何在 `insdel_geometry()`）
* `R/gb_plot.R::gb_insdel_n_lanes`          -> `insdel_lanes()`
* `R/gb_plot.R::gb_pick_divergent`          -> `pick_divergent()`
* `R/gb_plot.R::gb_plot_gene_structure`     -> `plot_gene_structure()`（几何在 `structure_geometry()`）
* `R/gb_plot.R::gb_structure_n_rows`        -> `structure_n_rows()`

分工：能在图上「看得见的数字」（泳道顺序、事件条的真实宽度、标签取舍、梯形带的
上下沿坐标）先算成 DataFrame 再画，算的部分全部可单测、可与 R 版逐值比对；
画的部分只管把算好的结果落到画布上。
"""

from __future__ import annotations

import math
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from panvariome.sv.filter import TYPE_DISPLAY_ORDER
from panvariome.visualization.layout import (
    CLASS_COLORS,
    COLOR_EMPTY_TEXT,
    GB_REGION_COLORS,
    TYPE_PALETTE,
    apply_theme,
    chr_levels,
    empty_figure,
    facet_pick,
    fig_title,
    fmt_num,
    nice_len,
    pick_labels,
    require_pyplot,
    sample_key,
    sample_order,
    type_colors,
)
from panvariome.visualization.layout import MATRIX_MAX_ROWS  # noqa: F401  (供 CLI 引用)

#: INS/DEL 轨道每行占的像素（`GB_INSDEL_LANE_PX`）——真实比例下条很细，行高要留够
INSDEL_LANE_PX: int = 30

#: 每字符宽度估算（7.4pt 字号下约 7.2 px），只用于判断标注会不会压字
LAB_CHAR_PX: float = 7.2
#: 标注两侧的呼吸位（px）
LAB_PAD_PX: float = 14.0
#: 只有「每行最长的 4 条」或「宽到 60 px 以上」的事件才参与标注
LAB_TOP_N: int = 4
LAB_WIDE_PX: float = 60.0


# =============================================================================
# 看板：共享分布 / 类型构成 / 染色体热图 / 长度箱线
# =============================================================================

def plot_sharing(hist: pd.DataFrame | None, *, width: float = 10.0, height: float = 6.0):
    """SV 跨样本共享分布：横轴 = 出现样本数，纵轴 = 不同 SV 数（log10）。"""
    if hist is None or len(hist) == 0:
        return empty_figure("No data", width, height)
    plt = require_pyplot()
    d = pd.DataFrame(hist).copy()
    d["n_samples"] = pd.to_numeric(d["n_samples"], errors="coerce").astype("Int64")
    d["n_distinct"] = pd.to_numeric(d["n_distinct"], errors="coerce")
    d = d.dropna(subset=["n_samples", "n_distinct"])
    if d.empty:
        return empty_figure("No data", width, height)

    fig, ax = plt.subplots(figsize=(width, height))
    ax.bar(d["n_samples"].astype(int), d["n_distinct"], width=0.7, color="#2471A3")
    ax.set_yscale("log")
    ax.set_xticks(sorted(d["n_samples"].astype(int).unique().tolist()))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    ax.set_xlabel("Samples sharing an SV")
    ax.set_ylabel("Distinct SVs (log10)")
    apply_theme(ax, rotate_x=0)
    fig_title(fig, "SV sharing across samples",
              "Shared = identical position + length + type across samples")
    fig.subplots_adjust(left=0.10, right=0.98, top=0.86, bottom=0.16)
    return fig


def plot_sample_class(sample_df: pd.DataFrame | None, *, width: float = 10.0, height: float = 6.0):
    """每个样本的 SV 总数，按大类堆叠（`n_SR` / `n_AL` / `n_ShV` / `n_NOTAL`）。"""
    cols = ["n_SR", "n_AL", "n_ShV", "n_NOTAL"]
    if sample_df is None or len(sample_df) == 0:
        return empty_figure("No data", width, height)
    d = pd.DataFrame(sample_df).copy()
    if "sample" not in d.columns:
        return empty_figure("No data", width, height)
    for c in cols:
        if c not in d.columns:
            d[c] = 0
        d[c] = pd.to_numeric(d[c], errors="coerce").fillna(0.0)

    order = d.sort_values("n_total", ascending=False, kind="mergesort")["sample"].astype(str).tolist() \
        if "n_total" in d.columns else sample_order(d.set_index("sample")[cols].sum(axis=1).to_dict())
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    bottom = np.zeros(len(order))
    pos = {s: i for i, s in enumerate(order)}
    d["_x"] = d["sample"].astype(str).map(pos)
    d = d.dropna(subset=["_x"]).sort_values("_x")
    for cls, col in zip(("SR", "AL", "ShV", "NOTAL"), cols):
        vals = d[col].to_numpy(dtype=float)
        keep = vals > 0
        if not keep.any():
            continue
        ax.bar(d.loc[keep, "_x"], vals[keep], bottom=bottom[keep], width=0.7,
               color=CLASS_COLORS.get(cls, "#BDC3C7"), label=cls)
        bottom[keep] += vals[keep]
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    ax.set_xlabel("Sample")
    ax.set_ylabel("SV records")
    ax.margins(y=0.05)
    apply_theme(ax)
    ax.legend(title="Class", frameon=False, fontsize=11, title_fontsize=11)
    fig_title(fig, "Total SV records per sample")
    fig.subplots_adjust(left=0.09, right=0.88, top=0.86, bottom=0.22)
    return fig


def _ordered_types(values: Iterable[str]) -> list[str]:
    """出现过的类型，按 `SYRI_TYPE_DISPLAY_ORDER` 排；顺序表里没有的排后面。"""
    present = set(str(v) for v in values)
    known = [t for t in TYPE_DISPLAY_ORDER if t in present]
    return known + sorted(present - set(known))


def plot_sample_type(type_chr: pd.DataFrame | None, *, width: float = 10.0, height: float = 6.0):
    """每样本的类型构成（堆叠），样本按各自 SV 总数降序。"""
    if type_chr is None or len(type_chr) == 0:
        return empty_figure("No data", width, height)
    d = pd.DataFrame(type_chr).copy()
    d["type"] = d["type"].astype(str)
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    agg = d.groupby(["sample", "type"], as_index=False)["n"].sum()
    if agg.empty:
        return empty_figure("No data", width, height)
    order = sample_order(agg.groupby("sample")["n"].sum().to_dict())
    types = _ordered_types(agg["type"].unique())
    colors = type_colors(types)

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    pos = {s: i for i, s in enumerate(order)}
    bottom = {s: 0.0 for s in order}
    for t in types:
        sub = agg[agg["type"] == t]
        xs = [pos[s] for s in sub["sample"].astype(str) if s in pos]
        ys = [float(v) for s, v in zip(sub["sample"].astype(str), sub["n"]) if s in pos]
        if not xs:
            continue
        ax.bar(xs, ys, bottom=[bottom[order[x]] for x in xs], width=0.7,
               color=colors.get(t, "#BDC3C7"), label=t)
        for x, y in zip(xs, ys):
            bottom[order[x]] += y
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    ax.set_xlabel("Sample")
    ax.set_ylabel("SV records")
    ax.margins(y=0.05)
    apply_theme(ax)
    ax.legend(title="SV type", frameon=False, fontsize=9, title_fontsize=10, ncol=1)
    fig_title(fig, "SV type composition per sample")
    fig.subplots_adjust(left=0.09, right=0.86, top=0.86, bottom=0.22)
    return fig


def plot_chr_heatmap(type_chr: pd.DataFrame | None, *, width: float = 10.0, height: float = 6.5):
    """染色体 × 样本 的 SV 密度热图（色阶 log10(N+1)）。"""
    if type_chr is None or len(type_chr) == 0:
        return empty_figure("No data", width, height)
    d = pd.DataFrame(type_chr).copy()
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    agg = d.groupby(["sample", "chr"], as_index=False)["n"].sum()
    if agg.empty:
        return empty_figure("No data", width, height)
    chrs = chr_levels(agg["chr"].tolist())
    samples = sample_order(agg.groupby("sample")["n"].sum().to_dict())

    grid = np.zeros((len(chrs), len(samples)))
    ci = {c: i for i, c in enumerate(chrs)}
    si = {s: i for i, s in enumerate(samples)}
    for _, row in agg.iterrows():
        c = str(row["chr"])
        s = str(row["sample"])
        if c in ci and s in si:
            grid[ci[c], si[s]] += float(row["n"])

    from matplotlib.colors import LinearSegmentedColormap

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    cmap = LinearSegmentedColormap.from_list("pv_blue", ["#EAF2F8", "#1A5276"])
    im = ax.imshow(np.log10(grid + 1.0), aspect="auto", cmap=cmap, origin="upper")
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples)
    ax.set_yticks(range(len(chrs)))
    ax.set_yticklabels(chrs)
    ax.set_xlabel("Sample")
    ax.set_ylabel("Chromosome")
    apply_theme(ax, rotate_x=45)
    ax.grid(False)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.015)
    cbar.set_label("log10(N+1)", color="#475569")
    cbar.outline.set_visible(False)
    fig_title(fig, "SV density: sample \u00d7 chromosome")
    fig.subplots_adjust(left=0.13, right=0.94, top=0.86, bottom=0.28)
    return fig


def plot_length_box(agg_slen: pd.DataFrame | None, *, width: float = 10.0, height: float = 6.0):
    """每样本长度分布：由分位数重建箱线图（箱 Q1–Q3、须 P10–P90、× 为 min/max）。"""
    if agg_slen is None or len(agg_slen) == 0:
        return empty_figure("No data", width, height)
    d = pd.DataFrame(agg_slen).copy()
    need = ["p0", "p10", "p25", "p50", "p75", "p90", "p100"]
    for c in need + ["n"]:
        if c in d.columns:
            d[c] = pd.to_numeric(d[c], errors="coerce")
    if not set(need).issubset(d.columns):
        return empty_figure("No data", width, height)
    d = d.dropna(subset=["p50"])
    if d.empty:
        return empty_figure("No data", width, height)
    d = d.sort_values("n", ascending=False, kind="mergesort")

    stats = []
    for _, row in d.iterrows():
        stats.append({
            "label": str(row["sample"]),
            "whislo": max(float(row["p10"]), 1e-9),
            "q1": max(float(row["p25"]), 1e-9),
            "med": max(float(row["p50"]), 1e-9),
            "q3": max(float(row["p75"]), 1e-9),
            "whishi": max(float(row["p90"]), 1e-9),
            "fliers": [],
        })

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    ax.bxp(stats, showfliers=False, widths=0.6,
           boxprops={"color": "#5D6D7E"},
           medianprops={"color": "#1A5276", "linewidth": 1.6},
           whiskerprops={"color": "#5D6D7E"},
           capprops={"color": "#5D6D7E"})
    xs = np.arange(1, len(d) + 1)
    ax.scatter(xs, np.maximum(d["p0"].to_numpy(float), 1e-9), marker="x", s=18,
               color="#666666", zorder=3, label="min")
    ax.scatter(xs, np.maximum(d["p100"].to_numpy(float), 1e-9), marker="x", s=18,
               color="#666666", zorder=3, label="max")
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    ax.set_xlabel("Sample")
    ax.set_ylabel("SV length (bp, log10)")
    apply_theme(ax)
    fig_title(fig, "SV length distribution per sample (non-SNP)",
              "Box: Q1\u2013Q3, whiskers: P10\u2013P90, \u00d7: min / max")
    fig.subplots_adjust(left=0.10, right=0.98, top=0.86, bottom=0.22)
    return fig


# =============================================================================
# 基因窗口：每样本计数（可多基因分面）
# =============================================================================

def gene_count_layout(summary: pd.DataFrame | None, pooled_genes: int | None = None) -> dict[str, object]:
    """`gb_plot_gene_sample` 的分面与排序决策，单独算出来便于比对与复用。

    返回 `dict(has_gene, genes, dropped, n_show, pooled, samples, types, title, subtitle)`。
    `pooled_genes > 1` 表示这张图是「所有查询基因窗口合并」后的计数，标题要换掉，
    免得读者把跨基因求和当成单基因的数字。
    """
    out: dict[str, object] = {
        "has_gene": False, "genes": [], "dropped": 0, "n_show": 0, "pooled": False,
        "samples": [], "types": [], "title": "SVs overlapping the gene window, per sample",
        "subtitle": None,
    }
    if summary is None or len(summary) == 0:
        return out
    d = pd.DataFrame(summary).copy()
    has_gene = "Gene" in d.columns and d["Gene"].nunique() > 1
    dropped = 0
    n_show = 0
    genes: list[str] = []
    if has_gene:
        gord = [str(g) for g in pd.unique(d["Gene"].astype(str))]
        pk = facet_pick(gord)
        genes = list(pk["genes"])  # type: ignore[arg-type]
        dropped = int(pk["dropped"])  # type: ignore[arg-type]
        n_show = int(pk["n_show"])  # type: ignore[arg-type]
        if dropped > 0:
            d = d[d["Gene"].astype(str).isin(genes)]

    pooled = False
    try:
        n_pool = int(pooled_genes) if pooled_genes is not None else 0
    except (TypeError, ValueError):
        n_pool = 0
    pooled = n_pool > 1

    counts: dict[str, float] = {}
    if {"sample", "n"}.issubset(d.columns):
        counts = d.groupby("sample")["n"].sum().to_dict()
    samples = sample_order({str(k): float(v) for k, v in counts.items()})

    types: list[str] = []
    if "type" in d.columns:
        types = _ordered_types(d["type"].astype(str).unique())

    sub_txt: str | None = None
    if pooled:
        sub_txt = (f"{n_pool} gene windows pooled \u2014 one bar = that sample's SVs across "
                   "every queried gene")
    if dropped > 0:
        note = (f"showing the first {n_show} of {n_show + dropped} genes "
                f"({dropped} omitted \u2014 narrow the query to see them)")
        sub_txt = note if sub_txt is None else sub_txt + "\n" + note

    out.update({
        "has_gene": has_gene, "genes": genes, "dropped": dropped, "n_show": n_show,
        "pooled": pooled, "samples": samples, "types": types,
        "title": ("SVs overlapping all query gene windows, per sample" if pooled
                  else "SVs overlapping the gene window, per sample"),
        "subtitle": sub_txt,
    })
    return out


def plot_gene_counts(
    summary: pd.DataFrame | None,
    pooled_genes: int | None = None,
    *,
    width: float = 10.0,
    lane_height: float = 3.0,
):
    """窗口内每样本 SV 数（按类型堆叠），多基因时按基因分面。"""
    if summary is None or len(summary) == 0:
        return empty_figure("No SV in this window", width, lane_height)
    lay = gene_count_layout(summary, pooled_genes)
    d = pd.DataFrame(summary).copy()
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    if lay["has_gene"] and lay["dropped"]:
        d = d[d["Gene"].astype(str).isin(lay["genes"])]

    genes = list(lay["genes"]) if lay["has_gene"] else [None]
    n_panel = len(genes)
    height = max(lane_height, 1.9 * n_panel + 1.4)

    plt = require_pyplot()
    fig, axes = plt.subplots(n_panel, 1, figsize=(width, height), sharex=True, squeeze=False)
    types = list(lay["types"])
    colors = type_colors(types)
    samples = list(lay["samples"])
    pos = {s: i for i, s in enumerate(samples)}

    for k, g in enumerate(genes):
        ax = axes[k][0]
        sub = d if g is None else d[d["Gene"].astype(str) == str(g)]
        bottom = np.zeros(len(samples))
        for t in types:
            s2 = sub[sub["type"].astype(str) == t]
            if s2.empty:
                continue
            vals = np.zeros(len(samples))
            for s, v in zip(s2["sample"].astype(str), s2["n"]):
                if s in pos:
                    vals[pos[s]] += float(v)
            ax.bar(range(len(samples)), vals, bottom=bottom, width=0.7,
                   color=colors.get(t, "#BDC3C7"), label=t)
            bottom += vals
        ax.set_ylabel("SV count")
        # 分面共用同一组样本位置：不钉死 xlim 的话，某一基因没命中的样本会被
        # 自动缩放掉，两个面板的柱子宽度和位置就对不上了
        ax.set_xlim(-0.6, len(samples) - 0.4)
        ax.margins(y=0.05)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        apply_theme(ax, rotate_x=45 if k == n_panel - 1 else 0)
        if g is not None:
            ax.set_title(str(g), loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)

    axes[-1][0].set_xticks(range(len(samples)))
    axes[-1][0].set_xticklabels(samples)
    axes[-1][0].set_xlabel("Sample")
    handles, labels = axes[0][0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, title="SV type", loc="upper right",
                   bbox_to_anchor=(0.985, 0.93), frameon=False, fontsize=9, title_fontsize=10)
    fig_title(fig, str(lay["title"]), lay["subtitle"] if isinstance(lay["subtitle"], str) else None)
    fig.subplots_adjust(left=0.09, right=0.86, top=0.86, bottom=0.20, hspace=0.28)
    return fig


def plot_region(
    region_summary: pd.DataFrame | None,
    *,
    width: float = 10.0,
    lane_height: float = 3.0,
):
    """窗口内 SV 的区域分布（区域 = CDS / 5' UTR / 3' UTR / Intron / Flank）。"""
    if region_summary is None or len(region_summary) == 0:
        return empty_figure("No SV in this window", width, lane_height)
    d = pd.DataFrame(region_summary).copy()
    d["region"] = d["region"].astype(str)
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    has_gene = "Gene" in d.columns and d["Gene"].nunique() > 1
    dropped = 0
    n_show = 0
    genes: list[str] = []
    if has_gene:
        gord = [str(g) for g in pd.unique(d["Gene"].astype(str))]
        pk = facet_pick(gord)
        genes = list(pk["genes"])  # type: ignore[arg-type]
        dropped = int(pk["dropped"])  # type: ignore[arg-type]
        n_show = int(pk["n_show"])  # type: ignore[arg-type]
        if dropped:
            d = d[d["Gene"].astype(str).isin(genes)]

    present = set(d["region"])
    levels = [r for r in GB_REGION_COLORS if r in present] + \
             sorted(present - set(GB_REGION_COLORS))
    panels = genes if has_gene else [None]
    height = max(lane_height, 1.7 * len(panels) + 1.2)

    plt = require_pyplot()
    fig, axes = plt.subplots(len(panels), 1, figsize=(width, height), squeeze=False)
    for k, g in enumerate(panels):
        ax = axes[k][0]
        sub = d if g is None else d[d["Gene"].astype(str) == str(g)]
        vals = [float(sub.loc[sub["region"] == r, "n"].sum()) for r in levels]
        ax.bar(range(len(levels)), vals, width=0.6,
               color=[GB_REGION_COLORS.get(r, "#BDC3C7") for r in levels])
        ax.set_xticks(range(len(levels)))
        ax.set_xticklabels(levels)
        ax.set_ylabel("SV count")
        ax.margins(y=0.05)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        apply_theme(ax, rotate_x=0)
        if g is not None:
            ax.set_title(str(g), loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)

    axes[-1][0].set_xlabel("Region")
    sub_txt = (f"showing the first {n_show} of {n_show + dropped} genes "
               f"({dropped} omitted \u2014 narrow the query to see them)") if dropped else None
    fig_title(fig, "SVs by region within the gene window", sub_txt)
    fig.subplots_adjust(left=0.10, right=0.98, top=0.86, bottom=0.18, hspace=0.30)
    return fig


# =============================================================================
# INS / DEL 真实比例轨道
# =============================================================================

def insdel_lanes(data: Mapping[str, object] | None, only_event: bool = False) -> int:
    """实际参与绘图的泳道数（`gb_insdel_n_lanes`）。"""
    if data is None or data.get("all_samples") is None:
        return 0
    samples = [str(s) for s in data["all_samples"]]  # type: ignore[index]
    if only_event:
        ev = data.get("events")
        if ev is None or len(ev) == 0:  # type: ignore[arg-type]
            return 0
        present = set(pd.DataFrame(ev)["sample"].astype(str))  # type: ignore[arg-type]
        samples = [s for s in samples if s in present]
    return len(samples)


def _num_txt(x: object) -> str:
    """数值 -> 文本，口径同 R 的 `paste()`：整数不带小数点，其余按最短往返表示。

    `did` 里串了 `len`，而 `len` 是浮点（`variant_length()` 返回 numeric）。
    R 的 `paste(1)` 是 `"1"`，Python 的 `f"{1.0}"` 是 `"1.0"`，直接拼会全部对不上。
    """
    v = float(x)  # type: ignore[arg-type]
    if v == int(v):
        return str(int(v))
    return repr(v)


def _fmt_lab(del_type: str, length: float) -> str:
    """DEL 记 `-N bp`、INS 记 `+N bp`（IGV 惯例：缺失负号、插入正号）。"""
    sign = "-" if del_type == "DEL" else "+"
    return f"{sign}{fmt_num(length)} bp"


def insdel_geometry(
    data: Mapping[str, object] | None,
    *,
    order_by: str = "n",
    only_event: bool = False,
    len_min: float = 0,
    plot_px: float = 880.0,
    ref_name: str = "ZS11",
) -> dict[str, object] | None:
    """`gb_plot_gene_insdel()` 里所有「看得见的数字」，先算成表再画。

    返回 `dict(events, window, segments, lanes, n_lane, y_lab, multi_gene, win_w,
    ref_name, len_min, plot_px)`；没有事件时返回 `None`（图上给空状态）。

    坐标语义（`syri_io.R` 的原始定义）：
    * `INS` 是点插入，`start == end`、`len` = 插入长度 -> 画成竖刻度；
    * `DEL` 有 `start..end` 真实跨度、`len` = 缺失长度 -> 画成真实宽度的横条。
    任何特征至少占 1 px（IGV 同款），这是渲染下限而非视觉放大：
    `x2 = max(x2, x1 + bp_per_px)`。
    """
    if data is None or data.get("window") is None:
        return None
    win = pd.DataFrame(data["window"])  # type: ignore[arg-type]
    if win.empty:
        return None
    ev = data.get("events")
    ev = pd.DataFrame(ev) if ev is not None else pd.DataFrame()  # type: ignore[arg-type]
    seg = data.get("segments")
    seg = pd.DataFrame(seg) if seg is not None else pd.DataFrame()  # type: ignore[arg-type]

    order_by = "name" if str(order_by) == "name" else "n"
    try:
        len_min_f = float(len_min)
    except (TypeError, ValueError):
        len_min_f = 0.0
    if not math.isfinite(len_min_f) or len_min_f < 0:
        len_min_f = 0.0
    try:
        px = float(plot_px)
    except (TypeError, ValueError):
        px = 880.0
    if not math.isfinite(px) or px < 200:
        px = 880.0
    ref = str(ref_name) if ref_name not in (None, "") else "ZS11"

    # ---- 泳道排序：事件数降序（稳定）或按样本名 ----
    counts: dict[str, int] = {}
    if not ev.empty and "sample" in ev.columns:
        counts = {str(k): int(v) for k, v in ev["sample"].astype(str).value_counts().items()}
    avail: list[str] = []
    for s in list(data.get("all_samples") or []):  # type: ignore[arg-type]
        s = str(s)
        if s not in avail:
            avail.append(s)
    for s in counts:
        if s not in avail:
            avail.append(s)
    if only_event:
        avail = [s for s in avail if s in counts]
    if not avail:
        return None
    if order_by == "name":
        lanes = sorted(avail, key=sample_key)
    else:
        # R 版：avail[order(-v, avail)] —— 事件数降序，同数按样本名
        lanes = sorted(avail, key=lambda s: (-counts.get(s, 0), sample_key(s)))
    # y = 0 是参考轨道，样本泳道从 1 开始（R 的 `lane <- setNames(seq_along(ord), ord)`）
    lane_of = {s: i + 1 for i, s in enumerate(lanes)}

    multi_gene = win["Gene"].astype(str).nunique() > 1
    win_first = win.iloc[0]
    win_start = float(win_first["win_start"])
    win_end = float(win_first["win_end"])
    win_w = win_end - win_start
    bp_per_px = max(win_w / px, 1e-9)

    out_ev = pd.DataFrame()
    if not ev.empty:
        d = ev.copy()
        d["sample"] = d["sample"].astype(str)
        d["y"] = d["sample"].map(lane_of)
        d = d[d["y"].notna()].reset_index(drop=True)
        if not d.empty:
            wmap = (win.assign(_g=win["Gene"].astype(str))
                       .set_index("_g")[["win_start", "win_end"]])
            d["_g"] = d["Gene"].astype(str)
            d["win_start"] = d["_g"].map(wmap["win_start"]).astype(float)
            d["win_end"] = d["_g"].map(wmap["win_end"]).astype(float)
            d["bp_per_px"] = np.maximum((d["win_end"] - d["win_start"]) / px, 1e-9)
            d["x1"] = np.maximum(d["start"].astype(float), d["win_start"])
            d["x2"] = np.minimum(np.maximum(d["end"].astype(float), d["start"].astype(float)),
                                 d["win_end"])
            # IGV 同款下限：至少 1 px，否则 1 bp 特征宽度为 0，既看不见也悬停不到
            d["x2"] = np.maximum(d["x2"], d["x1"] + d["bp_per_px"])
            d["w_px"] = (d["x2"] - d["x1"]) / d["bp_per_px"]
            d["centre_px"] = ((d["x1"] + d["x2"]) / 2 - d["win_start"]) / d["bp_per_px"]
            d["lab"] = [_fmt_lab(str(t), float(v))
                        for t, v in zip(d["type"].astype(str), d["len"].astype(float))]
            d["lab_px"] = [len(x) * LAB_CHAR_PX + LAB_PAD_PX for x in d["lab"]]
            d["len_f"] = d["len"].astype(float)

            # frank(-len, ties.method="first")：按长度降序、同长按原顺序
            d["lab_rank"] = 0
            for _, idx in d.groupby(d["Gene"].astype(str) + "|" + d["sample"], sort=False).indices.items():
                idx = np.asarray(idx)
                order = idx[np.lexsort((idx, -d["len_f"].to_numpy()[idx]))]
                d.loc[order, "lab_rank"] = np.arange(1, len(order) + 1)

            d["show_lab"] = False
            cand = d[(d["lab_rank"] <= LAB_TOP_N) | (d["w_px"] >= LAB_WIDE_PX)]
            # groupby.indices 给的是「在 cand 里的位置」，要映射回 d 的行号
            cand_pos = cand.index.to_numpy()
            for _, pos in cand.groupby(cand["Gene"].astype(str) + "|" + cand["sample"],
                                       sort=False).indices.items():
                idx = cand_pos[np.asarray(pos)]
                keep = pick_labels(d["centre_px"].to_numpy()[idx],
                                   d["lab_px"].to_numpy()[idx],
                                   d["len_f"].to_numpy()[idx])
                d.loc[idx[keep], "show_lab"] = True

            d["tip"] = [_tip_for(row) for row in d.itertuples(index=False)]
            d["did"] = [f"{g}|{s}|{t}|{_num_txt(a)}|{_num_txt(b)}|{_num_txt(ln)}|{r}"
                        for g, s, t, a, b, ln, r in zip(
                d["Gene"].astype(str), d["sample"], d["type"].astype(str),
                d["start"], d["end"], d["len"], d["region"].astype(str))]
            out_ev = d

    out_seg = pd.DataFrame()
    if not seg.empty:
        out_seg = seg.copy()
        out_seg["y"] = 0
        out_seg["h"] = np.where(out_seg["kind"].astype(str) == "CDS", 0.28, 0.18)

    n_lane = len(lanes)
    y_lab = [f"{ref} (ref)"]
    if multi_gene:
        y_lab += lanes
    else:
        y_lab += [f"{s} ({counts.get(s, 0)})" for s in lanes]

    return {
        "events": out_ev,
        "window": win,
        "segments": out_seg,
        "lanes": lanes,
        "n_lane": n_lane,
        "y_lab": y_lab,
        "multi_gene": multi_gene,
        "win_w": win_w,
        "win_start": win_start,
        "win_end": win_end,
        "ref_name": ref,
        "len_min": len_min_f,
        "plot_px": px,
    }


def _tip_for(row) -> str:  # noqa: ANN001 - itertuples 的行对象
    """悬停文本：DEL 带起止坐标，INS 只给插入位点（与 R 版逐字一致）。"""
    try:
        sample = str(row.sample)
        typ = str(row.type)
        length = fmt_num(float(row.len))
        region = str(row.region)
        if typ == "DEL":
            text = (f"{sample} \u00b7 DEL \u00b7 {length} bp \u00b7 "
                    f"{fmt_num(float(row.start))}\u2013{fmt_num(float(row.end))} \u00b7 {region}")
        else:
            text = (f"{sample} \u00b7 INS \u00b7 {length} bp \u00b7 "
                    f"at {fmt_num(float(row.start))} \u00b7 {region}")
        n_rec = getattr(row, "n_rec", None)
        if n_rec is not None and not (isinstance(n_rec, float) and math.isnan(n_rec)) \
                and int(n_rec) > 1:
            text += f"  \u00d7{int(n_rec)}"
        return text
    except (AttributeError, TypeError, ValueError):
        return ""


def plot_insdel_track(
    data: Mapping[str, object] | None,
    *,
    order_by: str = "n",
    only_event: bool = False,
    empty_msg: str = "No INS / DEL event in this window",
    len_min: float = 0,
    plot_px: float = 880.0,
    ref_name: str = "ZS11",
    width: float = 10.0,
    lane_px: int = INSDEL_LANE_PX,
):
    """IGV 风格「真实比例」INS/DEL 轨道：宽度 = 真实 bp，长度直接标在图上。

    与 R 版的取舍完全相同：不做任何宽度放大，唯一例外是任何特征至少占 1 px
    （渲染下限）；DEL 真宽红条、INS 竖刻度；每行只放一条标注带，重叠的放弃标注
    但事件本身仍在（R 版靠悬停，CLI 版把坐标写进 CSV）。
    """
    geo = insdel_geometry(data, order_by=order_by, only_event=only_event, len_min=len_min,
                          plot_px=plot_px, ref_name=ref_name)
    if geo is None:
        return empty_figure("No gene selected" if data is None else empty_msg, width, 3.0)
    d = geo["events"]
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(empty_msg, width, 3.0)

    n_lane = int(geo["n_lane"])  # type: ignore[arg-type]
    multi_gene = bool(geo["multi_gene"])
    y_lab = list(geo["y_lab"])  # type: ignore[arg-type]
    win = geo["window"]  # type: ignore[assignment]
    seg = geo["segments"]  # type: ignore[assignment]
    win_start = float(geo["win_start"])  # type: ignore[arg-type]
    win_end = float(geo["win_end"])  # type: ignore[arg-type]
    win_w = float(geo["win_w"])  # type: ignore[arg-type]
    ref = str(geo["ref_name"])
    len_min_f = float(geo["len_min"])  # type: ignore[arg-type]

    genes = [str(g) for g in pd.unique(win["Gene"].astype(str))] if multi_gene else [None]
    height = max(2.6, (n_lane * lane_px + 170) / 100.0)

    plt = require_pyplot()
    fig, axes = plt.subplots(len(genes), 1, figsize=(width, height), squeeze=False)

    y_lo, y_hi = -0.85, n_lane + 0.95
    for k, g in enumerate(genes):
        ax = axes[k][0]
        w_row = win.iloc[0] if g is None else win[win["Gene"].astype(str) == g].iloc[0]
        gs, ge = float(w_row["gene_start"]), float(w_row["gene_end"])
        ws, we = float(w_row["win_start"]), float(w_row["win_end"])
        sub = d if g is None else d[d["Gene"].astype(str) == g]

        # 窗口底色 + 基因体区间淡色衬托（一眼看出事件落在基因内还是侧翼）
        ax.add_patch(plt.Rectangle((ws, y_lo), we - ws, y_hi - y_lo,
                                   facecolor="#FCFDFE", edgecolor="none", zorder=0))
        ax.add_patch(plt.Rectangle((gs, y_lo), ge - gs, y_hi - y_lo,
                                   facecolor="#EDF4FA", edgecolor="none", zorder=1))
        ax.axhspan(-0.42, 0.42, color="#E3EEF6", alpha=0.9, zorder=2)
        for yv in np.arange(0.5, n_lane + 0.5, 1.0):
            ax.axhline(yv, color="#ECEFF1", linewidth=0.6, zorder=2)

        # 基因体基线 + CDS / UTR 方块（同样真实比例）
        ax.plot([gs, ge], [0, 0], color="#5D6D7E", linewidth=0.9, zorder=4)
        if seg is not None and len(seg):  # type: ignore[arg-type]
            s2 = seg[seg["Gene"].astype(str) == g] if g is not None else seg
            for _, row in s2.iterrows():
                x0 = float(row["start"])
                x1 = max(float(row["end"]), x0 + 1.0)
                h = float(row["h"])
                ax.add_patch(plt.Rectangle((x0, -h), x1 - x0, 2 * h,
                                           facecolor={"CDS": "#1A5276", "5' UTR": "#5499C7",
                                                      "3' UTR": "#85C1E9"}.get(str(row["kind"]), "#85C1E9"),
                                           edgecolor="none", zorder=5))

        dels = sub[sub["type"].astype(str) == "DEL"]
        if len(dels):
            for _, row in dels.iterrows():
                ax.add_patch(plt.Rectangle((float(row["x1"]), float(row["y"]) - 0.20),
                                           float(row["x2"]) - float(row["x1"]), 0.40,
                                           facecolor="#C0392B", edgecolor="#922B21",
                                           linewidth=0.2, alpha=0.9, zorder=6))
        ins = sub[sub["type"].astype(str) == "INS"]
        if len(ins):
            ax.vlines(ins["x1"].to_numpy(float), ins["y"].to_numpy(float) - 0.20,
                      ins["y"].to_numpy(float) + 0.20, color="#1F618D",
                      linewidth=1.6, zorder=6)

        labs = sub[sub["show_lab"].astype(bool)]
        for _, row in labs.iterrows():
            ax.text((float(row["x1"]) + float(row["x2"])) / 2, float(row["y"]) - 0.40,
                    str(row["lab"]), ha="center", va="center", fontsize=7.4,
                    color="#922B21" if str(row["type"]) == "DEL" else "#1A5276", zorder=7)

        # IGV 式比例尺：1/2/5 × 10^k 的整数长度
        bar_len = nice_len(win_w * 0.10)
        bar_x0 = ws + win_w * 0.015
        bar_y = n_lane + 0.62
        ax.plot([bar_x0, bar_x0 + bar_len], [bar_y, bar_y], color="#404040", linewidth=0.9, zorder=7)
        ax.text(bar_x0 + bar_len * 1.12, bar_y, f"{fmt_num(bar_len)} bp",
                ha="left", va="center", fontsize=7.6, color="#4D4D4D", zorder=7)

        ax.set_ylim(y_hi, y_lo)
        ax.set_xlim(ws, we)
        ax.set_yticks(range(0, n_lane + 1))
        ax.set_yticklabels(y_lab if g is None else y_lab)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        apply_theme(ax, rotate_x=0)
        ax.grid(False)
        ax.grid(True, axis="x", color="#EBEBEB", linewidth=0.4)
        ax.tick_params(axis="y", labelsize=9)
        ax.tick_params(axis="x", labelsize=9)
        if g is not None:
            ax.set_title(str(g), loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)

    axes[-1][0].set_xlabel("Position on chromosome (bp)")
    len_txt = (f"INS / DEL \u2265 {fmt_num(len_min_f)} bp" if len_min_f > 0
               else "all INS / DEL (incl. 1\u20132 bp small indels)")
    if multi_gene:
        sub_txt = f"True genomic scale  \u00b7  {len_txt}"
    else:
        w0 = win.iloc[0]
        sub_txt = (f"{w0['Gene']}  \u00b7  {w0['chr']}:{fmt_num(float(w0['win_start']))}"
                   f"\u2013{fmt_num(float(w0['win_end']))}  \u00b7  {fmt_num(round(win_w))} bp window"
                   f"  \u00b7  {len_txt}")
    cap = (f"Width = true bp span \u00b7 1 px \u2248 {win_w / float(geo['plot_px']):.1f} bp \u00b7 "
           "Labels: DEL \u2212length, INS +length (longest events per track)")
    fig_title(fig, "INS / DEL across genomes \u2014 true genomic scale", sub_txt)
    fig.text(0.012, 0.012, cap, ha="left", va="bottom", fontsize=8, color="#737373")
    fig.subplots_adjust(left=0.13, right=0.985, top=0.88, bottom=0.16, hspace=0.32)
    return fig


# =============================================================================
# 基因结构跨基因组对比（gb_pick_divergent / gb_plot_gene_structure）
# =============================================================================
#
# 画法（R 版注释原文的要点，照搬）：
#   · 参考行（ZS11）在上，每个对比材料一行，行号 0..n_row-1，y 轴反向（0 在最上）；
#   · 相邻两行之间用梯形带把「同源外显子」连起来 —— 只连相邻行，中间行没有这个
#     外显子就断带，由虚线框表达「没有对应序列」。早先是「按已有的 y 分带连相邻
#     带」，某一行整个材料缺失时带子会一跃跨过好几行连成一条长斜带，看起来像它和
#     中间那些行也同源，属于误读；
#   · 长度差 ≥ diff_min 的外显子在梯形带上标 "+1,806 bp" / "−288 bp"；
#   · 三种「同源但画不出来」的状态都显式表达，不能悄悄留白：
#       absent       该外显子在对方材料里没有比对块 —— 灰虚线空心框钉在对应位置
#       translocated 落在别的染色体上（易位）—— 琥珀色虚线框 + chr 标签
#       inverted     块方向反转（INV 类）—— 琥珀色描边 + 交叉的连线

#: 每行占的像素高度（`GB_STRUCT_ROW_PX`，含梯形带）
GB_STRUCT_ROW_PX: int = 84

#: 外显子方块半高（R 版 `h_ex`）
EXON_HALF_H: float = 0.115

#: 自动选样时「覆盖率太低就没有信息量」的下限（%）
DIVERGENT_MIN_COV: float = 60.0

#: 梯形带透明度：行数一多相邻两带会连成一片，减淡 + 白色发丝描边把带子分开
_STRUCT_BAND_ALPHA_MANY: float = 0.13
_STRUCT_BAND_ALPHA_FEW: float = 0.20


def pick_divergent(stats: pd.DataFrame | None, n: int = 3) -> list[str]:
    """自动挑「差异最大」的材料（`gb_pick_divergent`）。

    `score = |log(span_qry / span_ref)| + 0.5 × (100 − cov_pct)/100`

    跨度比例变化与未共线比例各占一半权重。覆盖率 < 60% 的行只是「大部分没比上」，
    拿它做结构对比没有信息量，降级处理；真的一行都没有时退化为「有记录的前 n 个」，
    让图还能显示 absent 行。

    排序键 `order(-score, sample)` 里 `sample` 的次序有个坑：R 的 `order()` 作用在
    **裸向量**上是 locale 序（大小写不敏感），但 `DT[order(...)]` 会被 data.table
    优化成 `forder`，即 **C 序**（区分大小写）。实测真实数据上两者结论不同 ——
    `NY` 与 `ganganF73` 同为 0.0001354 分时 C 序把 `NY` 排前面，locale 序正好相反。
    这里照 R 的真实行为用 C 序（纯码位比较）。
    """
    try:
        n_i = int(n)
    except (TypeError, ValueError):
        n_i = 3
    if n_i <= 0:
        return []
    if stats is None or len(stats) == 0:
        return []

    d = stats
    ok = d["status"].astype(str).isin(["ok", "partial"]) & np.isfinite(
        d["anchor"].to_numpy(dtype="float64"))
    d = d.loc[ok]
    if len(d) and bool((d["cov_pct"].to_numpy(dtype="float64")
                        >= DIVERGENT_MIN_COV).any()):
        d = d.loc[d["cov_pct"].to_numpy(dtype="float64") >= DIVERGENT_MIN_COV]

    if len(d) == 0:
        # 全部缺失时退化为「有记录的前 n 个」，让图还能显示 absent 行
        alt = stats.sort_values("cov_pct", ascending=False, kind="mergesort")
        return [str(s) for s in alt["sample"].tolist()[:n_i]]

    span_q = d["span_qry"].to_numpy(dtype="float64")
    span_r = d["span_ref"].to_numpy(dtype="float64")
    ratio = np.where(np.isfinite(span_q) & (span_q > 0), span_q / span_r, 1.0)
    score = np.abs(np.log(np.maximum(ratio, 1e-6))) + 0.5 * (
        100.0 - d["cov_pct"].to_numpy(dtype="float64")) / 100.0

    samples = [str(s) for s in d["sample"].tolist()]
    # C 序 = 纯码位比较（R 的 forder / setorder 口径）
    order = sorted(range(len(d)), key=lambda i: (-score[i], samples[i]))
    return [samples[i] for i in order[:n_i]]


def structure_n_rows(
    data: Mapping[str, object] | None,
    samples: Sequence[str] | None = None,
    max_rows: int = 16,
) -> int:
    """这张结构图会有几行（`gb_structure_n_rows`）：参考行 + 选中材料数。

    `data` 里的 `stats` 为空（窗口一个比对块都没有）时 R 版直接返回 1 ——
    只有参考行，因为那时也只剩参考行可画。
    """
    if data is None:
        return 1
    stats = data.get("stats")
    if not isinstance(stats, pd.DataFrame) or len(stats) == 0:
        return 1
    try:
        cap = max(0, int(max_rows) - 1)
    except (TypeError, ValueError):
        cap = 15
    if samples:
        avail = set(stats["sample"].astype(str).tolist())
        sel = [s for s in dict.fromkeys(str(x) for x in samples) if s in avail]
    else:
        sel = pick_divergent(stats, 3)
    return len(sel[:cap]) + 1


def _struct_pick_rows(
    stats: pd.DataFrame | None,
    samples: Sequence[str] | None,
    ref_name: str,
    max_rows: int,
) -> list[str]:
    """选定要画的材料（不含参考行）：`samples` 优先，否则自动挑差异最大的 3 个。"""
    avail = [] if stats is None or len(stats) == 0 else stats["sample"].astype(str).tolist()
    if samples:
        have = set(avail)
        sel = [s for s in dict.fromkeys(str(x) for x in samples) if s in have]
    else:
        sel = pick_divergent(stats, 3)
    # 万一某个材料与参考同名，那一行只能是参考行，不能既当参考又当对比
    sel = [s for s in sel if s != ref_name]
    try:
        cap = max(0, int(max_rows) - 1)
    except (TypeError, ValueError):
        cap = 15
    return sel[:cap]


def structure_geometry(
    data: Mapping[str, object] | None,
    *,
    samples: Sequence[str] | None = None,
    diff_min: float = 50.0,
    plot_px: float = 880.0,
    max_rows: int = 16,
    ref_name: str = "ZS11",
) -> dict[str, object] | None:
    """把结构图的所有坐标先算出来（算的部分可单测、可与 R 版逐值比对）。

    返回的键：`rows/n_row/sel/glen/gs/ge/gene/chr/min_bp/diff_min/xr/xlim/ref/row/
    mark/lab/lnk/poly/rail/ylab/sub_txt/cap_txt`。
    `data is None` 或 `window` 为空时返回 None。
    """
    if data is None:
        return None
    win = data.get("window")
    if not isinstance(win, pd.DataFrame) or len(win) == 0:
        return None
    exons = data.get("exons")
    stats = data.get("stats")

    ref_name = str(ref_name).strip() if ref_name else ""
    if not ref_name:
        ref_name = "ZS11"

    w = win.iloc[0]
    gs = float(w["gene_start"])
    ge = float(w["gene_end"])
    glen = ge - gs + 1.0

    try:
        diff_f = float(diff_min)
    except (TypeError, ValueError):
        diff_f = 50.0
    if not math.isfinite(diff_f) or diff_f < 0:
        diff_f = 50.0
    try:
        px = float(plot_px)
    except (TypeError, ValueError):
        px = 880.0
    if not math.isfinite(px) or px < 200:
        px = 880.0
    min_bp = glen / px * 2.0        # 2 px 的渲染下限（小外显子也要看得见）

    stats_df = stats if isinstance(stats, pd.DataFrame) and len(stats) else None
    sel = _struct_pick_rows(stats_df, samples, ref_name, max_rows)
    rows = [ref_name, *sel]
    n_row = len(rows)
    row_y = {s: float(i) for i, s in enumerate(rows)}

    # ---- 参考行：参考基因组的外显子 --------------------------------------------
    ex = exons if isinstance(exons, pd.DataFrame) else pd.DataFrame()
    if len(ex):
        ref = pd.DataFrame({
            "exon_id": ex["exon_id"].to_numpy(dtype="int64"),
            "start": ex["start"].to_numpy(dtype="int64"),
            "end": ex["end"].to_numpy(dtype="int64"),
            "len": ex["len"].to_numpy(dtype="int64"),
            "kind": ex["kind"].astype(str).to_numpy(),
        })
        ref["x1"] = ref["start"].astype(float) - gs
        ref["x2"] = ref["end"].astype(float) - gs
        ref["y"] = 0.0
        ref["w"] = np.maximum(ref["x2"] - ref["x1"], min_bp)
        ref["rev"] = False
        ref["tip"] = [
            f"{ref_name} (ref) \u00b7 exon {int(r.exon_id)} \u00b7 {fmt_num(r.start)}"
            f"\u2013{fmt_num(r.end)} \u00b7 {fmt_num(r.len)} bp \u00b7 {r.kind}"
            for r in ref.itertuples(index=False)
        ]
        ref["did"] = [f"ref|{int(e)}" for e in ref["exon_id"]]
    else:
        ref = pd.DataFrame(columns=["exon_id", "start", "end", "len", "kind",
                                    "x1", "x2", "y", "w", "rev", "tip", "did"])

    pieces = data.get("pieces")
    absent = data.get("absent")
    pieces = pieces if isinstance(pieces, pd.DataFrame) and len(pieces) else None
    absent = absent if isinstance(absent, pd.DataFrame) and len(absent) else None

    row_l: list[pd.DataFrame] = []
    link_l: list[pd.DataFrame] = []
    lab_l: list[pd.DataFrame] = []
    mark_l: list[pd.DataFrame] = []

    for s in sel:
        st = (stats_df.loc[stats_df["sample"].astype(str) == s]
              if stats_df is not None else None)
        y = row_y[s]
        anc = (float(st["anchor"].iloc[0])
               if st is not None and len(st) and np.isfinite(
                   float(st["anchor"].iloc[0])) else float("nan"))

        p = pieces.loc[pieces["sample"].astype(str) == s] if pieces is not None else None
        ok_p = p.loc[p["on_primary"].astype(bool)] if p is not None and len(p) else None
        if not math.isfinite(anc) and ok_p is not None and len(ok_p):
            anc = float(ok_p["q_start"].min())

        # ---- 主染色体上的片段 -> 行内坐标 ----
        if ok_p is not None and len(ok_p):
            q = ok_p.copy()
            q["x1"] = q["q_start"].astype(float) - anc
            q["x2"] = q["q_end"].astype(float) - anc
            q["y"] = y
            q["w"] = np.maximum(np.abs(q["x2"] - q["x1"]), min_bp)
            # 每个外显子的 query 侧总长（多段时相加），用于算长度差
            qlen = (
                q.assign(_plen=(q["q_end"].astype(float)
                                - q["q_start"].astype(float)).abs() + 1.0)
                .groupby("exon_id", sort=True)
                .agg(exon_q_len=("_plen", "sum"), x1e=("x1", "min"),
                     x2e=("x2", "max"), rev=("reversed", "any"))
                .reset_index()
            )
            q = q.merge(qlen.loc[:, ["exon_id", "exon_q_len"]], on="exon_id", how="left")
            q = q.merge(
                ref.loc[:, ["exon_id", "len", "kind", "x1", "x2"]].rename(
                    columns={"len": "ref_len", "x1": "ref_x1", "x2": "ref_x2"}),
                on="exon_id", how="left",
            )
            q["dlen"] = q["exon_q_len"].to_numpy(dtype="float64") - q["ref_len"].to_numpy(
                dtype="float64")
            q["q_len"] = q["exon_q_len"].astype(float)
            q["d_txt"] = [
                "new" if not np.isfinite(d)
                else (f"+{fmt_num(d)} bp" if d >= 0 else f"\u2212{fmt_num(-d)} bp")
                for d in q["dlen"].to_numpy(dtype="float64")
            ]
            q["tip"] = [
                f"{s} \u00b7 exon {int(r.exon_id)} \u00b7 {r.chrB}:{fmt_num(r.q_start)}"
                f"\u2013{fmt_num(r.q_end)} \u00b7 {fmt_num(r.q_len)} bp \u00b7 {r.d_txt}"
                f" vs {ref_name}"
                f"{' \u00b7 inverted block' if bool(r.reversed) else ' \u00b7 collinear'}"
                for r in q.itertuples(index=False)
            ]
            q["did"] = [f"{s}|{int(e)}|{int(qs)}"
                        for e, qs in zip(q["exon_id"], q["q_start"])]
            q["sample"] = s
            row_l.append(q.loc[:, ["sample", "exon_id", "x1", "x2", "w", "y", "kind",
                                   "tip", "did", "reversed", "chrB", "q_start",
                                   "q_end", "q_len", "dlen", "block"]])
            # 梯形：连到上一行（链式），用每个外显子合并后的区间
            link_l.append(pd.DataFrame({
                "sample": s, "exon_id": qlen["exon_id"].to_numpy(),
                "x1": qlen["x1e"].to_numpy(dtype="float64"),
                "x2": qlen["x2e"].to_numpy(dtype="float64"),
                "y": y, "rev": qlen["rev"].to_numpy(dtype=bool),
            }))
            lab = q.loc[q["dlen"].notna()]
            if len(lab):
                l2 = (lab.groupby("exon_id", sort=True)
                      .agg(dlen=("dlen", "first"), a=("x1", "min"), b=("x2", "max"),
                           yy=("y", "first"))
                      .reset_index())
                lab_l.append(pd.DataFrame({
                    "sample": s,
                    "exon_id": l2["exon_id"].to_numpy(dtype="int64"),
                    "dlen": l2["dlen"].to_numpy(dtype="float64"),
                    "xm": (l2["a"].to_numpy(dtype="float64")
                           + l2["b"].to_numpy(dtype="float64")) / 2.0,
                    "y": l2["yy"].to_numpy(dtype="float64"),
                }))

        # ---- 外显子在该材料里完全没有对应片段（灰虚线空心框） ----
        a = absent.loc[absent["sample"].astype(str) == s] if absent is not None else None
        if a is not None and len(a) and len(ref):
            m = a.merge(
                ref.loc[:, ["exon_id", "x1", "x2", "len"]].rename(
                    columns={"len": "ref_len"}),
                on="exon_id", how="inner",
            )
            if len(m):
                reason = (str(st["reason"].iloc[0])
                          if st is not None and len(st) else "absent")
                m["y"] = y
                m["w"] = np.maximum(m["x2"].to_numpy(dtype="float64")
                                    - m["x1"].to_numpy(dtype="float64"), min_bp)
                m["tip"] = [
                    f"{s} \u00b7 exon {int(e)} \u00b7 no aligned counterpart ({reason})"
                    for e in m["exon_id"]
                ]
                m["did"] = [f"{s}|absent|{int(e)}" for e in m["exon_id"]]
                m["mark_kind"] = "absent"
                m["chrB"] = None
                mark_l.append(m.loc[:, ["sample", "exon_id", "x1", "x2", "w", "y",
                                        "tip", "did", "mark_kind", "chrB"]])

        # ---- 易位片段（落在别的染色体上）：钉在参考位置，标 chr（琥珀虚线框） ----
        tp = p.loc[~p["on_primary"].astype(bool)] if p is not None and len(p) else None
        if tp is not None and len(tp):
            tt = tp.merge(
                ref.loc[:, ["exon_id", "x1", "x2", "len"]].rename(
                    columns={"len": "ref_len"}),
                on="exon_id", how="left",
            )
            if len(tt):
                tt["x1"] = tt["x1"].fillna(0.0)
                tt["x2"] = tt["x2"].fillna(min_bp)
                tt["y"] = y
                tt["w"] = np.maximum(tt["x2"].to_numpy(dtype="float64")
                                     - tt["x1"].to_numpy(dtype="float64"), min_bp)
                tt["tip"] = [
                    f"{s} \u00b7 exon {int(r.exon_id)} \u00b7 translocated to "
                    f"{r.chrB}:{fmt_num(r.q_start)}\u2013{fmt_num(r.q_end)} ({r.block})"
                    for r in tt.itertuples(index=False)
                ]
                tt["did"] = [f"{s}|trans|{int(e)}" for e in tt["exon_id"]]
                tt["mark_kind"] = "trans"
                mark_l.append(tt.loc[:, ["sample", "exon_id", "x1", "x2", "w", "y",
                                         "tip", "did", "mark_kind", "chrB"]])

    d_row = pd.concat(row_l, ignore_index=True) if row_l else None
    d_mark = pd.concat(mark_l, ignore_index=True) if mark_l else None
    d_lab = pd.concat(lab_l, ignore_index=True) if lab_l else None
    chain = [ref.loc[:, ["exon_id", "x1", "x2"]].assign(sample=ref_name, y=0.0, rev=False)]
    chain.extend(link_l)
    d_lnk = pd.concat(chain, ignore_index=True) if chain else None

    # ---- 梯形多边形：上一行外显子 -> 本行同源外显子 ----------------------------
    poly_l: list[pd.DataFrame] = []
    rail_l: list[dict[str, object]] = []
    if d_lnk is not None and len(d_lnk):
        for i in range(1, n_row):
            hi = d_lnk.loc[d_lnk["y"] == float(i)]
            lo = d_lnk.loc[d_lnk["y"] == float(i - 1)]
            if len(hi) == 0 or len(lo) == 0:
                continue
            mm = hi.merge(
                lo.loc[:, ["exon_id", "x1", "x2", "y"]].rename(
                    columns={"x1": "px1", "x2": "px2", "y": "py"}),
                on="exon_id", how="inner",
            )
            if len(mm) == 0:
                continue
            sid = str(hi["sample"].iloc[0])
            pid = [f"{sid}|{int(e)}" for e in mm["exon_id"]]
            m4 = len(mm)
            y0 = float(mm["py"].iloc[0])
            y1 = float(mm["y"].iloc[0])
            is_rev = bool(mm["rev"].any())
            poly_l.append(pd.DataFrame({
                "id": pid * 4,
                "x": np.concatenate([mm["px1"].to_numpy(dtype="float64"),
                                     mm["px2"].to_numpy(dtype="float64"),
                                     mm["x2"].to_numpy(dtype="float64"),
                                     mm["x1"].to_numpy(dtype="float64")]),
                "y": [y0] * (2 * m4) + [y1] * (2 * m4),
                "o": [1] * m4 + [2] * m4 + [3] * m4 + [4] * m4,
                "rev": is_rev,
            }))
            # 倒位不做逐外显子交叉连线（10 个外显子会开成扇形），整条带换琥珀色 + 标一次
            if is_rev:
                four = np.concatenate([mm["px1"].to_numpy(dtype="float64"),
                                       mm["px2"].to_numpy(dtype="float64"),
                                       mm["x1"].to_numpy(dtype="float64"),
                                       mm["x2"].to_numpy(dtype="float64")])
                rail_l.append({"x": float(np.median(four)), "y": y0 + 0.5,
                               "lab": "inverted block"})

    d_poly = pd.concat(poly_l, ignore_index=True) if poly_l else None
    d_rail = pd.DataFrame(rail_l) if rail_l else None

    # ---- x 范围与留白 ----------------------------------------------------------
    x_parts: list[np.ndarray] = [ref["x1"].to_numpy(dtype="float64"),
                                 ref["x2"].to_numpy(dtype="float64")]
    for d in (d_row, d_mark, d_poly):
        if d is not None and len(d):
            if "x" in d.columns:
                x_parts.append(d["x"].to_numpy(dtype="float64"))
            else:
                x_parts.append(d["x1"].to_numpy(dtype="float64"))
                x_parts.append(d["x2"].to_numpy(dtype="float64"))
    x_all = np.concatenate([np.ravel(v) for v in x_parts])
    x_all = x_all[np.isfinite(x_all)]
    xr = np.array([float(x_all.min()), float(x_all.max())]) if x_all.size \
        else np.array([0.0, 1.0])
    pad = max(60.0, float(xr[1] - xr[0]) * 0.03)
    xlim = (float(xr[0] - pad), float(xr[1] + pad * 1.1))

    # ---- 行标签：材料名 + 该行基因跨度（或缺失原因） --------------------------
    ylab: list[str] = []
    for s in rows:
        if s == ref_name:
            ylab.append(f"{ref_name} (ref)\n{fmt_num(glen)} bp")
            continue
        st = (stats_df.loc[stats_df["sample"].astype(str) == s]
              if stats_df is not None else None)
        if st is None or len(st) == 0:
            ylab.append(f"{s}\nno data")
            continue
        if str(st["status"].iloc[0]) == "absent":
            ylab.append(f"{s}\nabsent \u00b7 {st['reason'].iloc[0]}")
            continue
        sp_v = float(st["span_qry"].iloc[0])
        sp = fmt_num(sp_v) if math.isfinite(sp_v) else "?"
        tail = (f" \u00b7 {int(round(float(st['cov_pct'].iloc[0])))}% aligned"
                if str(st["status"].iloc[0]) == "partial" else "")
        ylab.append(f"{s}\n{sp} bp{tail}")

    sub_txt = (f"{w['Gene']}  \u00b7  {w['chr']}:{fmt_num(gs)}\u2013{fmt_num(ge)}"
               f"  \u00b7  {fmt_num(glen)} bp  \u00b7  offsets from gene start")
    cap_txt = (
        f"Exons of {ref_name} projected through each assembly\u2019s alignment blocks "
        "(linear within a block) \u00b7 bands link homologous exons to the row above.\n"
        "Grey dashed = no aligned counterpart \u00b7 amber dashed = translocated "
        "\u00b7 amber band = inverted block "
        f"\u00b7 exon length \u0394 \u2265 {fmt_num(diff_f)} bp labelled."
    )

    return {
        "rows": rows, "n_row": n_row, "sel": sel, "glen": glen, "gs": gs, "ge": ge,
        "gene": str(w["Gene"]), "chr": str(w["chr"]), "strand": w.get("strand"),
        "min_bp": min_bp, "diff_min": diff_f, "plot_px": px, "ref_name": ref_name,
        "xr": xr, "xlim": xlim, "ref": ref, "row": d_row, "mark": d_mark,
        "lab": d_lab, "lnk": d_lnk, "poly": d_poly, "rail": d_rail,
        "ylab": ylab, "sub_txt": sub_txt, "cap_txt": cap_txt,
    }


def _comma_formatter():
    """x 轴千分位格式（R 的 `scales::comma`）。"""
    from matplotlib.ticker import FuncFormatter

    return FuncFormatter(lambda v, _pos: f"{int(round(v)):,}")


def plot_gene_structure(
    data: Mapping[str, object] | None,
    *,
    samples: Sequence[str] | None = None,
    diff_min: float = 50.0,
    empty_msg: str = "No gene structure to draw",
    plot_px: float = 880.0,
    max_rows: int = 16,
    ref_name: str = "ZS11",
    width: float = 10.0,
):
    """参考外显子跨材料投影的梯形图（`gb_plot_gene_structure`）。

    `data` 是 `sv.query.gene_structure()` 的返回结构（dataclass 或等价映射）。
    """
    if data is None:
        return empty_figure("No gene selected", width, 4.0)
    exons = data.get("exons")
    if not isinstance(exons, pd.DataFrame) or len(exons) == 0:
        return empty_figure("No CDS / UTR annotation for this gene", width, 4.0)

    geo = structure_geometry(data, samples=samples, diff_min=diff_min, plot_px=plot_px,
                             max_rows=max_rows, ref_name=ref_name)
    if geo is None:
        return empty_figure(empty_msg, width, 4.0)

    n_row = int(geo["n_row"])  # type: ignore[arg-type]
    ref: pd.DataFrame = geo["ref"]  # type: ignore[assignment]
    d_row: pd.DataFrame | None = geo["row"]  # type: ignore[assignment]
    d_mark: pd.DataFrame | None = geo["mark"]  # type: ignore[assignment]
    d_lab: pd.DataFrame | None = geo["lab"]  # type: ignore[assignment]
    d_poly: pd.DataFrame | None = geo["poly"]  # type: ignore[assignment]
    d_rail: pd.DataFrame | None = geo["rail"]  # type: ignore[assignment]
    xr: np.ndarray = geo["xr"]  # type: ignore[assignment]
    xlim = geo["xlim"]
    ylab: list[str] = geo["ylab"]  # type: ignore[assignment]
    diff_f = float(geo["diff_min"])  # type: ignore[arg-type]

    height = max(3.4, (n_row * GB_STRUCT_ROW_PX + 190) / 100.0)
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    apply_theme(ax, rotate_x=None)
    ax.set_facecolor("#FCFDFE")
    ax.grid(False)

    y_top, y_bot = -0.62, n_row - 0.38
    ax.set_xlim(*xlim)
    ax.set_ylim(y_bot + 0.30, y_top - 0.16)     # y 反向：行 0 在最上

    # ---- 梯形带 ----------------------------------------------------------------
    if d_poly is not None and len(d_poly):
        many = n_row > 8
        band_a = _STRUCT_BAND_ALPHA_MANY if many else _STRUCT_BAND_ALPHA_FEW
        for is_rev, sub in d_poly.groupby("rev", sort=False):
            for _pid, g in sub.groupby("id", sort=False):
                g = g.sort_values("o", kind="mergesort")
                ax.add_patch(plt.Polygon(
                    g.loc[:, ["x", "y"]].to_numpy(dtype="float64"), closed=True,
                    facecolor="#D68910" if bool(is_rev) else "#8FA3B0",
                    alpha=0.18 if bool(is_rev) else band_a,
                    edgecolor="#FFFFFF" if (many or bool(is_rev)) else "none",
                    linewidth=0.22 if (many or bool(is_rev)) else 0.0, zorder=2,
                ))

    if d_rail is not None and len(d_rail):
        for r in d_rail.itertuples(index=False):
            ax.text(float(r.x), float(r.y), str(r.lab), fontsize=5.3, color="#9C640C",
                    style="italic", ha="center", va="center", zorder=6)

    # ---- 每行基因体基线（内含子） ----------------------------------------------
    if len(ref):
        ax.plot([float(ref["x1"].min()), float(ref["x2"].max())], [0.0, 0.0],
                color="#5D6D7E", linewidth=0.55, zorder=4, solid_capstyle="butt")
    if d_row is not None and len(d_row):
        for yv, g in d_row.groupby("y", sort=True):
            ax.plot([float(g["x1"].min()), float(g["x2"].max())], [float(yv), float(yv)],
                    color="#5D6D7E", linewidth=0.55, zorder=4, solid_capstyle="butt")

    ex_pal = {"CDS": "#1A5276", "5' UTR": "#5499C7", "3' UTR": "#85C1E9"}

    def _box(x1: float, w: float, y: float, *, face: str, edge: str, lw: float,
             dashed: bool = False, z: float = 5) -> None:
        ax.add_patch(plt.Rectangle(
            (x1, y - EXON_HALF_H), w, 2 * EXON_HALF_H, facecolor=face,
            edgecolor=edge, linewidth=lw, zorder=z,
            linestyle=(0, (3, 2)) if dashed else "solid",
        ))

    # ---- 外显子方块（真实比例 + 2 px 渲染下限） --------------------------------
    for r in ref.itertuples(index=False):
        _box(float(r.x1), float(r.w), 0.0, face=ex_pal.get(str(r.kind), "#1A5276"),
             edge="#123B54", lw=0.25)
    if d_row is not None and len(d_row):
        for r in d_row.itertuples(index=False):
            rev = bool(r.reversed)
            _box(float(r.x1), float(r.w), float(r.y),
                 face=ex_pal.get(str(r.kind), "#1A5276"),
                 edge="#B9770E" if rev else "#123B54", lw=0.75 if rev else 0.25)

    # ---- 缺失 / 易位：虚线空心框（不填色，避免和真实外显子混淆） ----------------
    if d_mark is not None and len(d_mark):
        for mk, g in d_mark.groupby("mark_kind", sort=False):
            for r in g.itertuples(index=False):
                _box(float(r.x1), float(r.w), float(r.y), face="none",
                     edge="#B9770E" if str(mk) == "trans" else "#7F8C8D",
                     lw=0.5, dashed=True)

    # ---- 易位只在标记右侧标一次染色体名（缺失有虚线框，不必再挤文字） ----------
    if d_mark is not None and len(d_mark):
        tr = d_mark.loc[d_mark["mark_kind"] == "trans"]
        for _s, g in tr.groupby("sample", sort=False):
            chrs = [str(c) for c in g["chrB"].dropna().tolist() if str(c)]
            if not chrs:
                continue
            ax.text(float(g["x2"].max()) - float(xr[1] - xr[0]) * 0.002,
                    float(g["y"].iloc[0]) - 0.22,
                    "\u2192 " + ",".join(dict.fromkeys(chrs)),
                    fontsize=5.0, color="#9C640C", ha="left", va="top",
                    bbox={"boxstyle": "square,pad=0.06", "facecolor": "#FFFFFF",
                          "edgecolor": "none", "alpha": 0.85}, zorder=8)

    # ---- 长度差标注：放在该行与上一行之间的梯形带上 ----------------------------
    if d_lab is not None and len(d_lab):
        dlen = d_lab["dlen"].to_numpy(dtype="float64")
        lab = d_lab.loc[d_lab["dlen"].notna() & (np.abs(dlen) >= max(diff_f, 1.0))]
        if len(lab):
            txt = [f"+{fmt_num(d)} bp" if d > 0 else f"\u2212{fmt_num(abs(d))} bp"
                   for d in lab["dlen"].to_numpy(dtype="float64")]
            lab = lab.assign(txt=txt, lab_px=[len(t) * 5.6 + 8.0 for t in txt])
            keep = np.zeros(len(lab), dtype=bool)
            pos = {ix: k for k, ix in enumerate(lab.index)}
            for _s, g in lab.groupby("sample", sort=False):
                flags = pick_labels(g["xm"].to_numpy(dtype="float64"),
                                    g["lab_px"].to_numpy(dtype="float64"),
                                    np.abs(g["dlen"].to_numpy(dtype="float64")))
                for k, ix in enumerate(g.index):
                    keep[pos[ix]] = bool(flags[k])
            for r in lab.loc[keep].itertuples(index=False):
                ax.text(float(r.xm), float(r.y) - 0.50, str(r.txt), fontsize=5.6,
                        color="#7E5109", ha="center", va="center",
                        bbox={"boxstyle": "square,pad=0.07", "facecolor": "#FFFFFF",
                              "edgecolor": "none", "alpha": 0.9}, zorder=9)

    # ---- 比例尺（横轴单位就是 bp） ---------------------------------------------
    bar = nice_len(float(xr[1] - xr[0]) * 0.12)
    bx = float(xr[1]) - bar
    by = n_row - 0.26
    ax.plot([bx, bx + bar], [by, by], color="#404040", linewidth=0.7, zorder=7)
    ax.text(bx + bar / 2.0, by - 0.17, f"{fmt_num(bar)} bp", fontsize=6.3,
            color="#4D4D4D", ha="center", va="center", zorder=7)

    # ---- 轴与标题 --------------------------------------------------------------
    ax.set_yticks(list(range(n_row)))
    ax.set_yticklabels(ylab, fontsize=7.6, color="#475569")
    for lab_t in ax.get_yticklabels():
        lab_t.set_linespacing(0.95)
    ax.set_xlabel("Distance from gene start (bp)")
    ax.set_ylabel("")
    ax.xaxis.set_major_formatter(_comma_formatter())

    fig_title(fig, "Gene structure across genomes", str(geo["sub_txt"]))
    fig.text(0.012, 0.012, str(geo["cap_txt"]), ha="left", va="bottom", fontsize=7.2,
             color="#737373")
    fig.subplots_adjust(left=0.14, right=0.985, top=0.88, bottom=0.20)
    return fig


# =============================================================================
# 导出
# =============================================================================

__all__ = [
    "INSDEL_LANE_PX", "LAB_TOP_N", "LAB_WIDE_PX",
    "GB_STRUCT_ROW_PX", "EXON_HALF_H",
    "plot_sharing", "plot_sample_class", "plot_sample_type", "plot_chr_heatmap",
    "plot_length_box", "plot_gene_counts", "gene_count_layout", "plot_region",
    "insdel_lanes", "insdel_geometry", "plot_insdel_track",
    "pick_divergent", "structure_n_rows", "structure_geometry", "plot_gene_structure",
]

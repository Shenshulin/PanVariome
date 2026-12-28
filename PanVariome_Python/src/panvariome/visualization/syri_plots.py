"""`R/syri_plot.R`（扫描页）的 Python 实现。

与 `visualization/genome.py` 的区别（**两套页面，不复用**）
---------------------------------------------------------
| | 本模块 | `genome.py` / `heatmap.py` |
|---|---|---|
| R 源 | `R/syri_plot.R` | `R/gb_plot.R` |
| 页面 | 扫描页（按文件、类型、长度、区域） | 看板页 / 基因窗口 |
| 输入 | `Sample/Class/Type/N` 长表 | `sample/type/n` 聚合表 |
| 分支 | mode / percent / facet / level / normalize / drop_* | 各不相同 |

本模块补齐 P6 遗留的**三个未挂界面的图**
（`syri_plot_class_composition` / `syri_plot_chr` / `syri_plot_heatmap`，
R 文件第 468 行注释明确说明）与**三处只做一半的分支**
（`type_stack` 的 `percent` / `dodge_log`、`region_by_type` 的 `percent`、
`density_from_data` 的 `facet`）。

口径一律按 R 版逐条对齐，遵循项目「算与画分离」惯例：
`xxx_data()` 是纯函数（返回 DataFrame + meta，可直接单测），
`plot_xxx()` 只负责用 matplotlib 画出来。
"""

from __future__ import annotations

import math
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from panvariome.sv.gff import REGION_LEVELS as SYRI_REGION_LEVELS
from panvariome.visualization.layout import (
    CLASS_COLORS, GB_REGION_COLORS, TYPE_PALETTE,
    apply_theme, chr_levels, empty_figure, fig_title, fmt_num,
    require_pyplot, type_colors,
)

#: `type_stack` 的三种模式（R: `match.arg`）
TYPE_STACK_MODES = ("stack", "percent", "dodge_log")
#: `region_by_type` 的两种模式
REGION_MODES = ("stack", "percent")
#: `chr` 的两种堆叠层级
CHR_LEVELS = ("Class", "Type")

#: 大类顺序（R: `SYRI_CLASS_LEVELS`）
CLASS_LEVELS: tuple[str, ...] = tuple(CLASS_COLORS)


def _comma(n: object) -> str:
    """R 的 `format(N, big.mark = ",")`。"""
    return f"{int(n):,}"


def _empty(msg: str = "No data") -> dict[str, object]:
    return {"data": None, "meta": {"msg": msg}}


def _validate_choice(value: str, choices: Sequence[str], label: str) -> str:
    if value not in choices:
        raise ValueError(f"{label} 必须是 {list(choices)} 之一，收到 {value!r}")
    return value


def _type_order(d: pd.DataFrame) -> list[str]:
    """类型按总计数降序；并列保持首次出现顺序（R `order(-T)` 的稳定口径）。"""
    tot = (d.groupby("Type", sort=False, as_index=False)["N"]
           .sum().rename(columns={"N": "T"}))
    tot = tot.sort_values("T", ascending=False, kind="mergesort")
    return [str(x) for x in tot["Type"]]


def _labels(d: pd.DataFrame, y_col: str, mode: str, show_labels: bool) -> pd.Series:
    """只标注占比 >= 2% 的段，否则字会糊成一团（R 第 186-194 / 386-394 行）。"""
    if not show_labels:
        return pd.Series([""] * len(d), index=d.index)
    out: list[str] = []
    for share, y, n in zip(d["Share"], d[y_col], d["N"]):
        if pd.isna(share) or float(share) < 0.02:
            out.append("")
        elif mode == "percent":
            out.append(f"{float(y):.1f}%")
        else:
            out.append(_comma(n))
    return pd.Series(out, index=d.index)


# =============================================================================
# 1. 类型堆叠柱状图（三个 mode）
# =============================================================================

def type_stack_data(
    long: pd.DataFrame | None,
    types: Iterable[str] | None,
    mode: str = "stack",
    show_labels: bool = True,
    extra_sub: str | None = None,
) -> dict[str, object]:
    """`syri_plot_type_stack` 的数据层（stack / percent / dodge_log 三种 mode）。

    堆叠与对数 y 轴互斥，所以 `dodge_log` 自动改为分组柱 —— 这是 R 版
    第 147-148 行注释明确写下的口径，不是实现偷懒。
    """
    mode = _validate_choice(mode, TYPE_STACK_MODES, "mode")
    if long is None or len(long) == 0:
        return _empty()
    types = [str(t) for t in (types or [])]
    if not types:
        return _empty("Select at least one SV type")

    need = {"Sample", "Class", "Type", "N"}
    if not need <= set(long.columns):
        raise ValueError(f"type_stack_data 缺少列：{sorted(need - set(long.columns))}")
    d = long[long["Type"].astype(str).isin(types)].copy()
    if d.empty:
        return _empty("No records for the selected SV types")
    d["N"] = pd.to_numeric(d["N"], errors="coerce").fillna(0.0)
    d = d.groupby(["Sample", "Class", "Type"], as_index=False, sort=False)["N"].sum()
    d = d[d["N"] > 0].reset_index(drop=True)
    if d.empty:
        return _empty("No records for the selected SV types")

    d["Total"] = d.groupby("Sample")["N"].transform("sum")
    d["Share"] = d["N"] / d["Total"]
    if mode == "percent":
        d["Y"] = 100.0 * d["N"] / d["Total"]
        ylab, subtitle = "Percentage (%)", "Percent stacked; one bar per file"
    elif mode == "dodge_log":
        d["Y"] = d["N"]
        ylab = "Count (log10)"
        subtitle = "Grouped bars on a log10 axis; stacking is not meaningful on a log scale"
    else:
        d["Y"] = d["N"]
        ylab, subtitle = "Count", "Stacked counts; one bar per file"
    if extra_sub:
        subtitle += f"; {extra_sub}"
    d["Lab"] = _labels(d, "Y", mode, show_labels)
    return {
        "data": d,
        "meta": {
            "mode": mode, "ylab": ylab, "subtitle": subtitle,
            "title": "SV type composition per file",
            "type_order": _type_order(d),
            "show_labels": bool(show_labels),
        },
    }


def plot_type_stack(prepared: Mapping[str, object], *, width: float = 10.0,
                    height: float = 6.0):
    """画类型堆叠柱；`dodge_log` 用分组柱 + 对数 y 轴。"""
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    mode = str(meta["mode"])
    d: pd.DataFrame = d  # type: ignore[assignment]
    colors = type_colors([str(x) for x in meta["type_order"]])
    samples = [str(x) for x in pd.unique(d["Sample"].astype(str))]
    pos = {s: i for i, s in enumerate(samples)}
    types = [str(x) for x in meta["type_order"]]

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    width_bar = 0.72 if mode == "dodge_log" else 0.66
    n_t = max(1, len(types))
    if mode == "dodge_log":
        for k, t in enumerate(types):
            sub = d[d["Type"].astype(str) == t]
            xs = [pos[str(s)] + (k - (n_t - 1) / 2) * width_bar / n_t
                  for s in sub["Sample"].astype(str)]
            ax.bar(xs, sub["Y"], width=width_bar / n_t,
                   color=colors.get(t, "#7F8C8D"), label=t)
        ax.set_yscale("log")
    else:
        bottom = {s: 0.0 for s in samples}
        for t in types:
            sub = d[d["Type"].astype(str) == t]
            xs = [pos[str(s)] for s in sub["Sample"].astype(str)]
            ys = [float(y) for y in sub["Y"]]
            ax.bar(xs, ys, bottom=[bottom[str(s)] for s in sub["Sample"].astype(str)],
                   width=width_bar, color=colors.get(t, "#7F8C8D"), label=t)
            for s, y in zip(sub["Sample"].astype(str), ys):
                bottom[s] += y
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples)
    ax.set_ylabel(str(meta["ylab"]))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    if mode != "dodge_log":
        ax.margins(y=0.05)
    apply_theme(ax)
    ax.legend(title="SV type", frameon=False, fontsize=9, title_fontsize=10)
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.10, right=0.86, top=0.86, bottom=0.22)
    return fig


# =============================================================================
# 2. 区域 × 类型堆叠（percent / 分面 / 排除基因间）
# =============================================================================

def region_by_type_data(
    region_long: pd.DataFrame | None,
    mode: str = "stack",
    drop_intergenic: bool = False,
    facet_by_sample: bool = False,
    show_labels: bool = True,
) -> dict[str, object]:
    """`syri_plot_region_by_type` 的数据层。"""
    mode = _validate_choice(mode, REGION_MODES, "mode")
    if region_long is None or len(region_long) == 0:
        return _empty("No annotation result yet")
    need = {"Sample", "Region", "Type", "N"}
    if not need <= set(region_long.columns):
        raise ValueError(
            f"region_by_type_data 缺少列：{sorted(need - set(region_long.columns))}")
    d = region_long.copy()
    d["Region"] = d["Region"].astype(str)
    d["N"] = pd.to_numeric(d["N"], errors="coerce").fillna(0.0)
    if drop_intergenic:
        d = d[d["Region"] != "基因间"]
    if d.empty:
        return _empty("No data left after excluding intergenic regions")

    multi = d["Sample"].nunique() > 1
    faceted = bool(facet_by_sample and multi)
    keys = ["Sample", "Region", "Type"] if faceted else ["Region", "Type"]
    total_keys = ["Sample", "Type"] if faceted else ["Type"]
    d = d.groupby(keys, as_index=False, sort=False)["N"].sum()
    d["Total"] = d.groupby(total_keys)["N"].transform("sum")
    d["Share"] = d["N"] / d["Total"]
    if mode == "percent":
        d["Y"] = 100.0 * d["N"] / d["Total"]
        ylab, lead = "Percentage (%)", "Percent stacked"
    else:
        d["Y"] = d["N"]
        ylab, lead = "Count", "Stacked counts"
    d["Lab"] = _labels(d, "Y", mode, show_labels)
    subtitle = lead + ("; intergenic excluded" if drop_intergenic else "")
    if multi:
        subtitle += "; faceted by file" if faceted else "; all files pooled"
    present = [str(x) for x in pd.unique(d["Region"].astype(str))]
    region_order = [r for r in SYRI_REGION_LEVELS if r in present]
    return {
        "data": d,
        "meta": {
            "mode": mode, "ylab": ylab, "subtitle": subtitle,
            "title": "Distribution of SVs across genomic regions",
            "type_order": _type_order(d), "region_order": region_order,
            "faceted": faceted, "multi": multi, "show_labels": bool(show_labels),
        },
    }


def plot_region_by_type(prepared: Mapping[str, object], *, width: float = 10.0,
                        height: float = 6.0):
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    d: pd.DataFrame = d  # type: ignore[assignment]
    samples = ([str(x) for x in pd.unique(d["Sample"].astype(str))]
               if meta["faceted"] else [None])
    plt = require_pyplot()
    fig, axes = plt.subplots(len(samples), 1,
                             figsize=(width, max(height, 2.6 * len(samples))),
                             squeeze=False)
    types = [str(x) for x in meta["type_order"]]
    regions = [str(x) for x in meta["region_order"]]
    for k, s in enumerate(samples):
        ax = axes[k][0]
        sub = d if s is None else d[d["Sample"].astype(str) == s]
        bottom = {t: 0.0 for t in types}
        for r in regions:
            rs = sub[sub["Region"].astype(str) == r]
            xs = [types.index(str(t)) for t in rs["Type"].astype(str)
                  if str(t) in types]
            ys = [float(y) for t, y in zip(rs["Type"].astype(str), rs["Y"])
                  if str(t) in types]
            ax.bar(xs, ys, bottom=[bottom[str(t)] for t in rs["Type"].astype(str)
                                   if str(t) in types], width=0.66,
                   color=GB_REGION_COLORS.get(r, "#BDC3C7"), label=r)
            for t, y in zip(rs["Type"].astype(str), rs["Y"]):
                if str(t) in types:
                    bottom[str(t)] += float(y)
        ax.set_xticks(range(len(types)))
        ax.set_xticklabels(types)
        ax.set_ylabel(str(meta["ylab"]))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        if meta["mode"] != "percent":
            ax.margins(y=0.05)
        apply_theme(ax, rotate_x=0)
        if s is not None:
            ax.set_title(s, loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)
    axes[-1][0].set_xlabel("SV type")
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.10, right=0.90, top=0.86, bottom=0.20, hspace=0.35)
    return fig


# =============================================================================
# 3. 指定基因集的重叠 SV（截断前 N）
# =============================================================================

def gene_overlap_data(detail: pd.DataFrame | None,
                      max_genes: int = 30) -> dict[str, object]:
    """`syri_plot_gene_overlap` 的数据层；与 `sv.gff.gene_sv_overlap` 的 detail 对接。"""
    if detail is None or len(detail) == 0:
        return _empty("No SVs overlap the selected genes")
    need = {"Gene", "Type"}
    if not need <= set(detail.columns):
        raise ValueError(f"gene_overlap_data 缺少列：{sorted(need - set(detail.columns))}")
    d = detail.copy()
    d["Gene"] = d["Gene"].astype(str)
    d["Type"] = d["Type"].astype(str)
    n_gene = int(d["Gene"].nunique())
    truncated = bool(math.isfinite(float(max_genes)) and n_gene > int(max_genes))
    if truncated:
        cnt = (d.groupby("Gene", sort=False).size()
               .sort_values(ascending=False, kind="mergesort"))
        top = [str(x) for x in cnt.head(int(max_genes)).index]
        d = d[d["Gene"].isin(top)]
    agg = d.groupby(["Gene", "Type"], as_index=False, sort=False).size()
    agg = agg.rename(columns={"size": "N"})
    order = (agg.groupby("Gene", sort=False)["N"].sum()
             .sort_values(ascending=False, kind="mergesort"))
    subtitle = (f"Top {int(max_genes)} of {n_gene} genes by overlapping SV count"
                if truncated else f"{n_gene} gene(s); stacked by SV type")
    return {
        "data": agg,
        "meta": {"title": "SVs overlapping the selected genes",
                 "subtitle": subtitle, "gene_order": [str(x) for x in order.index],
                 "n_gene": n_gene, "truncated": truncated},
    }


def plot_gene_overlap(prepared: Mapping[str, object], *, width: float = 10.0,
                      height: float = 6.0):
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    d: pd.DataFrame = d  # type: ignore[assignment]
    genes = [str(x) for x in meta["gene_order"]]
    pos = {g: i for i, g in enumerate(genes)}
    types = [str(x) for x in pd.unique(d["Type"].astype(str))]
    colors = type_colors(types)
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    bottom = {g: 0.0 for g in genes}
    for t in types:
        sub = d[d["Type"].astype(str) == t]
        xs = [pos[str(g)] for g in sub["Gene"].astype(str) if str(g) in pos]
        ys = [float(n) for g, n in zip(sub["Gene"].astype(str), sub["N"])
              if str(g) in pos]
        ax.bar(xs, ys, bottom=[bottom[str(g)] for g in sub["Gene"].astype(str)
                               if str(g) in pos], width=0.7,
               color=colors.get(t, "#7F8C8D"), label=t)
        for g, n in zip(sub["Gene"].astype(str), sub["N"]):
            if str(g) in pos:
                bottom[str(g)] += float(n)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="right")
    ax.set_ylabel("Overlapping SVs")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    ax.margins(y=0.05)
    apply_theme(ax, rotate_x=None)
    ax.legend(title="SV type", frameon=False, fontsize=9, title_fontsize=10)
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.10, right=0.90, top=0.86, bottom=0.30)
    return fig


# =============================================================================
# 4. 大类构成（percent 分支）—— R 里三个「未挂界面」的图之一
# =============================================================================

def class_composition_data(class_long: pd.DataFrame | None,
                           percent: bool = False) -> dict[str, object]:
    """`syri_plot_class_composition` 的数据层（`percent` 分支）。"""
    if class_long is None or len(class_long) == 0:
        return _empty()
    need = {"Sample", "Class", "N"}
    if not need <= set(class_long.columns):
        raise ValueError(
            f"class_composition_data 缺少列：{sorted(need - set(class_long.columns))}")
    d = class_long.copy()
    d["N"] = pd.to_numeric(d["N"], errors="coerce").fillna(0.0)
    d = d.groupby(["Sample", "Class"], as_index=False, sort=False)["N"].sum()
    present = [str(x) for x in pd.unique(d["Class"].astype(str))]
    class_order = [c for c in CLASS_LEVELS if c in present]
    if percent:
        d["Pct"] = 100.0 * d["N"] / d.groupby("Sample")["N"].transform("sum")
    return {
        "data": d,
        "meta": {"percent": bool(percent),
                 "y_col": "Pct" if percent else "N",
                 "ylab": "Percentage (%)" if percent else "Count",
                 "subtitle": "Percent stacked" if percent else "Stacked counts",
                 "title": "Class composition per sample",
                 "class_order": class_order},
    }


def plot_class_composition(prepared: Mapping[str, object], *, width: float = 10.0,
                           height: float = 6.0):
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    d: pd.DataFrame = d  # type: ignore[assignment]
    samples = [str(x) for x in pd.unique(d["Sample"].astype(str))]
    pos = {s: i for i, s in enumerate(samples)}
    ycol = str(meta["y_col"])
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    bottom = {s: 0.0 for s in samples}
    for c in [str(x) for x in meta["class_order"]]:
        sub = d[d["Class"].astype(str) == c]
        xs = [pos[str(s)] for s in sub["Sample"].astype(str)]
        ys = [float(v) for v in sub[ycol]]
        ax.bar(xs, ys, bottom=[bottom[str(s)] for s in sub["Sample"].astype(str)],
               width=0.7, color=CLASS_COLORS.get(c, "#BDC3C7"), label=c)
        for s, v in zip(sub["Sample"].astype(str), ys):
            bottom[str(s)] += v
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples)
    ax.set_ylabel(str(meta["ylab"]))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
    if not meta["percent"]:
        ax.margins(y=0.05)
    apply_theme(ax, rotate_x=0)
    ax.legend(title="Class", frameon=False, fontsize=9, title_fontsize=10)
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.10, right=0.90, top=0.86, bottom=0.20)
    return fig


# =============================================================================
# 5. 染色体分布（level / normalize / filters）—— R 三个未挂界面的图之一
# =============================================================================

def chr_distribution_data(
    chr_long: pd.DataFrame | None,
    samples: Sequence[str] | None = None,
    level: str = "Class",
    classes: Sequence[str] | None = None,
    normalize: bool = False,
) -> dict[str, object]:
    """`syri_plot_chr` 的数据层。"""
    level = _validate_choice(level, CHR_LEVELS, "level")
    if chr_long is None or len(chr_long) == 0:
        return _empty()
    need = {"Sample", "ChrA", "Class", "Type", "N"}
    if not need <= set(chr_long.columns):
        raise ValueError(
            f"chr_distribution_data 缺少列：{sorted(need - set(chr_long.columns))}")
    d = chr_long.copy()
    if samples:
        d = d[d["Sample"].astype(str).isin([str(s) for s in samples])]
    if classes:
        d = d[d["Class"].astype(str).isin([str(c) for c in classes])]
    if d.empty:
        return _empty("No data under the current filters")
    d["N"] = pd.to_numeric(d["N"], errors="coerce").fillna(0.0)
    d = d.groupby(["Sample", "ChrA", level], as_index=False, sort=False)["N"].sum()
    if normalize:
        d["Pct"] = 100.0 * d["N"] / d.groupby(["Sample", "ChrA"])["N"].transform("sum")
    chroms = [str(x) for x in chr_levels(d["ChrA"].astype(str))]
    return {
        "data": d,
        "meta": {"level": level, "normalize": bool(normalize),
                 "y_col": "Pct" if normalize else "N",
                 "ylab": "Percentage (%)" if normalize else "Count",
                 "title": "Variant distribution across chromosomes",
                 "subtitle": f"Stacked by {level}"
                             + ("; normalised per chromosome" if normalize else ""),
                 "chr_order": chroms,
                 "faceted": bool(d["Sample"].nunique() > 1)},
    }


def plot_chr_distribution(prepared: Mapping[str, object], *, width: float = 10.0,
                          height: float = 6.5):
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    d: pd.DataFrame = d  # type: ignore[assignment]
    level, ycol = str(meta["level"]), str(meta["y_col"])
    chroms = [str(x) for x in meta["chr_order"]]
    samples = ([str(x) for x in pd.unique(d["Sample"].astype(str))]
               if meta["faceted"] else [None])
    palette = CLASS_COLORS if level == "Class" else TYPE_PALETTE
    plt = require_pyplot()
    fig, axes = plt.subplots(1, len(samples),
                             figsize=(width * len(samples), height), squeeze=False)
    for k, s in enumerate(samples):
        ax = axes[0][k]
        sub = d if s is None else d[d["Sample"].astype(str) == s]
        bottom = {c: 0.0 for c in chroms}
        keys = [str(x) for x in pd.unique(sub[level].astype(str))]
        for key in keys:
            rs = sub[sub[level].astype(str) == key]
            xs = [chroms.index(str(c)) for c in rs["ChrA"].astype(str)
                  if str(c) in chroms]
            ys = [float(v) for c, v in zip(rs["ChrA"].astype(str), rs[ycol])
                  if str(c) in chroms]
            ax.barh(xs, ys, left=[bottom[str(c)] for c in rs["ChrA"].astype(str)
                                  if str(c) in chroms], height=0.78,
                    color=palette.get(key, "#BDC3C7"), label=key)
            for c, v in zip(rs["ChrA"].astype(str), rs[ycol]):
                if str(c) in chroms:
                    bottom[str(c)] += float(v)
        ax.set_yticks(range(len(chroms)))
        ax.set_yticklabels(chroms)
        ax.set_xlabel(str(meta["ylab"]))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        if not meta["normalize"]:
            ax.margins(x=0.05)
        apply_theme(ax, rotate_x=0)
        if s is not None:
            ax.set_title(s, loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.10, right=0.94, top=0.86, bottom=0.16, wspace=0.28)
    return fig


# =============================================================================
# 6. 样本 × 类型 热图（drop_shv）—— R 三个未挂界面的图之一
# =============================================================================

def type_heatmap_data(long: pd.DataFrame | None,
                      drop_shv: bool = False) -> dict[str, object]:
    """`syri_plot_heatmap` 的数据层。"""
    if long is None or len(long) == 0:
        return _empty()
    need = {"Sample", "Class", "Type", "N"}
    if not need <= set(long.columns):
        raise ValueError(
            f"type_heatmap_data 缺少列：{sorted(need - set(long.columns))}")
    d = long.copy()
    if drop_shv:
        d = d[d["Class"].astype(str) != "ShV"]
    d["N"] = pd.to_numeric(d["N"], errors="coerce").fillna(0.0)
    d = d.groupby(["Sample", "Class", "Type"], as_index=False, sort=False)["N"].sum()
    if d.empty:
        return _empty("No data under the current filters")
    tot = (d.groupby("Type", sort=False, as_index=False)["N"].sum()
           .rename(columns={"N": "Total"})
           .sort_values("Total", ascending=False, kind="mergesort"))
    order = [str(x) for x in tot["Type"]]
    d["Label"] = [_comma(n) if float(n) > 0 else "" for n in d["N"]]
    d["Fill"] = np.log10(d["N"] + 1.0)
    return {
        "data": d,
        "meta": {"title": "SV type counts by sample",
                 "subtitle": "Cell values are raw counts",
                 "type_order": order, "drop_shv": bool(drop_shv)},
    }


def plot_type_heatmap(prepared: Mapping[str, object], *, width: float = 10.0,
                      height: float = 6.0):
    d = prepared.get("data")
    if d is None or len(d) == 0:  # type: ignore[arg-type]
        return empty_figure(str((prepared.get("meta") or {}).get("msg", "No data")),
                            width, height)
    meta: dict = prepared.get("meta") or {}  # type: ignore[assignment]
    d: pd.DataFrame = d  # type: ignore[assignment]
    samples = [str(x) for x in pd.unique(d["Sample"].astype(str))]
    types = [str(x) for x in meta["type_order"]]
    grid = np.full((len(types), len(samples)), np.nan)
    labels = [["" for _ in samples] for _ in types]
    for row in d.itertuples(index=False, name=None):
        rec = dict(zip(d.columns, row))
        s, t = str(rec["Sample"]), str(rec["Type"])
        if s in samples and t in types:
            i, j = types.index(t), samples.index(s)
            grid[i, j] = float(rec["Fill"])
            labels[i][j] = str(rec["Label"])
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    masked = np.ma.masked_invalid(grid)
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#EEF2F6")
    im = ax.imshow(masked, aspect="auto", cmap=cmap, vmin=0,
                   vmax=float(np.nanmax(grid)) if np.isfinite(grid).any() else 1)
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples, rotation=45, ha="right")
    ax.set_yticks(range(len(types)))
    ax.set_yticklabels(types)
    for i in range(len(types)):
        for j in range(len(samples)):
            if labels[i][j]:
                ax.text(j, i, labels[i][j], ha="center", va="center", fontsize=8,
                        color="#1B2430" if (not np.isfinite(grid[i, j])
                                            or grid[i, j] < 1.0) else "white")
    fig.colorbar(im, ax=ax, label="log10(N+1)", shrink=0.8)
    apply_theme(ax, rotate_x=None)
    fig_title(fig, str(meta["title"]), str(meta["subtitle"]))
    fig.subplots_adjust(left=0.16, right=0.94, top=0.86, bottom=0.24)
    return fig


__all__ = [
    "TYPE_STACK_MODES", "REGION_MODES", "CHR_LEVELS", "CLASS_LEVELS",
    "type_stack_data", "plot_type_stack",
    "region_by_type_data", "plot_region_by_type",
    "gene_overlap_data", "plot_gene_overlap",
    "class_composition_data", "plot_class_composition",
    "chr_distribution_data", "plot_chr_distribution",
    "type_heatmap_data", "plot_type_heatmap",
]

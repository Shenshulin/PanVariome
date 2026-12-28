"""OG Analysis 图表：逐张对齐在线版 `R/pg_plots.R`。

对照表（R 函数 → 本模块函数）：

============================  ==========================================
R                             Python
============================  ==========================================
`empty_plot`                  `empty_figure`
`plot_class_donut`            `class_donut`
`plot_occupancy`              `occupancy_bars`
`plot_class_stacked`          `class_stacked`
`plot_accumulation`           `accumulation_curve`
`plot_heatmap`                `copy_number_heatmap`
`plot_volcano`                `volcano`
`plot_two_state_box`          `two_state_box`
`plot_single_og`              `single_og_box`
============================  ==========================================

口径与配色都以 R 为准：五类色号取 `CLASS_COLORS`，Core/Pan 曲线取
`#E64B35` / `#4DBBD5`，热图配色 `white → #9ECAE1 → #08519C`。
渲染器不同（ggplot vs matplotlib），只保证**图元、分组、配色、坐标含义**一致，
不追求逐像素相同。
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import matplotlib
matplotlib.use("Agg", force=False)
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch, Wedge

from panvariome.pangenome.og import CLASS_COLORS, CLASS_LEVELS, heatmap_order

from . import theme

__all__ = [
    "empty_figure", "class_donut", "occupancy_table", "occupancy_bars",
    "class_stacked", "accumulation_curve", "copy_number_heatmap", "volcano",
    "two_state_box", "single_og_box",
]

#: Core / Pan 曲线配色（R `plot_accumulation` 的 scale_*_manual）
CURVE_COLORS: dict[str, str] = {"Core genome": "#E64B35", "Pan genome": "#4DBBD5"}

#: 火山图三态配色（R `COL_POS` / `COL_NEG` / `COL_NS`）
SIG_COLORS: dict[str, str] = {
    "Positive": "#E64B35",
    "Negative": "#4DBBD5",
    "Not significant": "#C7C7C7",
}

_FONT = {"color": theme.TEXT}


# =============================================================================
# 基础
# =============================================================================

def empty_figure(msg: str = "No data", *, figsize: tuple[float, float] = (7.2, 4.4)):
    """空图占位（R `empty_plot`）。"""
    fig, ax = plt.subplots(figsize=figsize)
    fig.patch.set_facecolor("white")
    ax.axis("off")
    ax.text(0.5, 0.5, msg, ha="center", va="center", fontsize=11,
            color=theme.TEXT_MUTED, transform=ax.transAxes)
    fig.tight_layout()
    return fig


def _tidy(ax, *, grid: bool = True) -> None:
    ax.tick_params(labelsize=8, colors=theme.TEXT)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9ca3af")
    if grid:
        ax.grid(axis="y", color="#e5e7eb", linewidth=0.6)
        ax.set_axisbelow(True)


def _class_legend(ax, *, loc: str = "upper left", **kw) -> None:
    handles = [Patch(facecolor=CLASS_COLORS[k], edgecolor="white", label=k)
               for k in CLASS_LEVELS]
    ax.legend(handles=handles, loc=loc, fontsize=8, frameon=False,
              title=kw.pop("title", None), title_fontsize=8, **kw)


def _count_col(df: pd.DataFrame) -> str:
    for name in ("n", "OG_number", "Count", "N_OG", "OG_Count"):
        if name in df.columns:
            return name
    return df.columns[-1]


# =============================================================================
# 1. 五类组成环形图
# =============================================================================

def class_donut(summary: pd.DataFrame | None, *, show_label: bool = True,
                title: str = "Pangenome composition") -> Any:
    """环形图（R `plot_class_donut`）。

    只画计数 > 0 的类；`show_label=True` 时在外侧写
    `Class n (xx.x%)`（与 R 的 ggrepel 标签同一文案），否则用图例。
    """
    if summary is None or summary.empty or "Class" not in summary.columns:
        return empty_figure("No classes to display")
    n_col = _count_col(summary)
    df = summary.loc[summary[n_col] > 0, ["Class", n_col]].copy()
    if df.empty:
        return empty_figure("No classes to display")

    df["Class"] = pd.Categorical(df["Class"].astype(object), categories=list(CLASS_LEVELS))
    df = df.sort_values("Class").reset_index(drop=True)
    counts = df[n_col].to_numpy(dtype="float64")
    total = counts.sum()
    colors = [CLASS_COLORS[str(c)] for c in df["Class"]]
    percentages = counts / total * 100.0

    fig, ax = plt.subplots(figsize=(7.0, 4.9))
    fig.patch.set_facecolor("white")
    ax.set_aspect("equal")

    angles = np.cumsum(np.r_[0.0, counts]) / total * 360.0
    radii = 0.72
    for i, (label, value) in enumerate(zip(df["Class"], counts)):
        a0, a1 = angles[i], angles[i + 1]
        if value <= 0:
            continue
        ax.add_patch(Wedge((0, 0), radii, 90 - a1, 90 - a0, width=0.28,
                           facecolor=colors[i], edgecolor="white", linewidth=1.2))

    if show_label:
        # R 用 ggrepel 自动避让；这里手工做纵向去重叠：小扇区（Core/Cloud/Private 往往
        # 只有几度）的标签若按原始角度放会叠在一起，先把同侧标签按 y 排序再按最小行距推开。
        mids = [math.radians(90 - (angles[i] + angles[i + 1]) / 2.0)
                for i in range(len(counts))]
        items = []
        for i, mid in enumerate(mids):
            side = 1.0 if math.cos(mid) >= 0 else -1.0
            items.append({"i": i, "side": side,
                          "y": (radii + 0.16) * math.sin(mid),
                          "x": side * (radii + 0.30),
                          "ax": radii * math.cos(mid), "ay": radii * math.sin(mid)})

        gap = 0.155
        for side in (1.0, -1.0):
            group = sorted((it for it in items if it["side"] == side),
                           key=lambda it: it["y"])
            for prev, cur in zip(group, group[1:]):
                if cur["y"] - prev["y"] < gap:
                    cur["y"] = prev["y"] + gap
            # 若被推出对称范围，整体上移回中间
            if group:
                overflow = group[-1]["y"] - 1.28
                if overflow > 0:
                    for it in group:
                        it["y"] -= overflow

        for it in items:
            i = int(it["i"])
            ax.annotate(f"{df['Class'].iloc[i]}  {int(counts[i])} ({percentages[i]:.1f}%)",
                        xy=(it["ax"], it["ay"]), xytext=(it["x"], it["y"]),
                        fontsize=8.5, color=theme.TEXT,
                        ha="left" if it["side"] > 0 else "right", va="center",
                        arrowprops={"arrowstyle": "-", "color": "#A6A6A6",
                                    "linewidth": 0.6,
                                    "connectionstyle": "angle,angleA=0,angleB=90,rad=4"})
    else:
        _class_legend(ax, loc="center left", bbox_to_anchor=(1.0, 0.5))

    ax.set_xlim(-1.75, 1.75)
    ax.set_ylim(-1.35, 1.35)
    ax.axis("off")
    ax.set_title(title, fontsize=11, fontweight="bold", **_FONT, pad=8)
    fig.tight_layout()
    return fig


# =============================================================================
# 2. Occupancy 分布
# =============================================================================

def occupancy_table(pan_df: pd.DataFrame | None, n_genomes: int,
                    *, metric: str = "og") -> pd.DataFrame:
    """按 `Occupancy` 聚合的绘图数据（`occupancy_bars` 与 CSV 导出共用）。

    列为 `Occupancy`（1..n_genomes）/ `Value`（OG 数或基因拷贝数）/
    `Class`（同一 occupancy 取第一个类，与 R 一致）。
    """
    if (pan_df is None or pan_df.empty or "Occupancy" not in pan_df.columns
            or n_genomes < 1):
        return pd.DataFrame(columns=["Occupancy", "Value", "Class"])

    occ = pd.to_numeric(pan_df["Occupancy"], errors="coerce")
    idx = list(range(1, int(n_genomes) + 1))
    if metric == "gene":
        values = pd.to_numeric(pan_df["TotalCN"], errors="coerce").fillna(0.0)
        occ_arr = occ.to_numpy(dtype="float64", na_value=np.nan)
        val_arr = values.to_numpy(dtype="float64")
        counts = np.array([
            float(np.nansum(val_arr[occ_arr == float(o)])) for o in idx
        ], dtype="float64")
        table = pd.Series(counts, index=pd.Index(idx, dtype="int64"))
    else:
        table = occ.value_counts().reindex(idx, fill_value=0)

    # R：沿用用户当前的分类规则；同一 occupancy 只取第一个类
    mapping: dict[int, str] = {}
    for occ_v, cls_v in zip(occ, pan_df["Class"].astype(object)):
        if pd.isna(occ_v) or pd.isna(cls_v):
            continue
        mapping.setdefault(int(occ_v), str(cls_v))
    classes = [mapping.get(int(o), "Shell") for o in table.index]
    return pd.DataFrame({
        "Occupancy": [int(o) for o in table.index],
        "Value": table.to_numpy(dtype="float64"),
        "Class": classes,
    })


def occupancy_bars(pan_df: pd.DataFrame | None, n_genomes: int,
                   *, metric: str = "og", title: str | None = None) -> Any:
    """按 occupancy 统计 OG 数或基因拷贝数，柱色 = 该 occupancy 所属类别。"""
    table_df = occupancy_table(pan_df, n_genomes, metric=metric)
    if table_df.empty:
        return empty_figure("No data")

    counts = table_df["Value"].to_numpy(dtype="float64")
    classes = table_df["Class"].tolist()
    occ_labels = table_df["Occupancy"].tolist()
    if metric == "gene":
        ylabel = "Number of gene copies"
        default_title = "Distribution of gene copies by occupancy"
    else:
        ylabel = "Number of orthogroups"
        default_title = "Distribution of orthogroup occupancy"

    title = title or default_title

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    fig.patch.set_facecolor("white")
    xs = np.arange(len(counts))
    ax.bar(xs, counts, width=0.8,
           color=[CLASS_COLORS.get(c, CLASS_COLORS["Shell"]) for c in classes],
           edgecolor="#4D4D4D", linewidth=0.4)
    for x, v in zip(xs, counts):
        if v > 0:
            ax.text(x, v, str(int(v)), ha="center", va="bottom", fontsize=7.5,
                    color=theme.TEXT)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(i) for i in occ_labels], fontsize=8)
    ax.set_xlabel("Number of genomes containing the orthogroup", fontsize=9, **_FONT)
    ax.set_ylabel(ylabel, fontsize=9, **_FONT)
    ax.set_title(title, fontsize=11, fontweight="bold", **_FONT)
    ax.set_ylim(0, max(1.0, float(np.max(counts)) * 1.14))
    _tidy(ax)
    _class_legend(ax, loc="upper right")
    fig.tight_layout()
    return fig


# =============================================================================
# 3. 每基因组五类堆叠条
# =============================================================================

def class_stacked(count_df: pd.DataFrame | None, *,
                  value_col: str = "OG_number",
                  value_label: str = "orthogroups",
                  title: str | None = None) -> Any:
    """水平堆叠条（x = OG 数或基因拷贝数，y = Genome 反序）。"""
    if count_df is None or count_df.empty:
        return empty_figure("No data")

    df = count_df.copy()
    df["Class"] = pd.Categorical(df["Class"].astype(object), categories=list(CLASS_LEVELS))
    if value_col not in df.columns:
        return empty_figure(f"Missing column: {value_col}")
    genomes = list(dict.fromkeys(df["Genome"].astype(str)))
    pivot = (df.pivot_table(index="Genome", columns="Class", values=value_col,
                            aggfunc="sum", observed=False)
             .reindex(genomes)
             .reindex(columns=list(CLASS_LEVELS))
             .fillna(0.0))

    fig, ax = plt.subplots(figsize=(8.0, max(3.2, 0.34 * len(genomes) + 1.6)))
    fig.patch.set_facecolor("white")
    ys = np.arange(len(genomes))[::-1]
    left = np.zeros(len(genomes))
    for cls in CLASS_LEVELS:
        vals = pivot[cls].to_numpy(dtype="float64")
        ax.barh(ys, vals, left=left, height=0.72,
                color=CLASS_COLORS[cls], edgecolor="white", linewidth=0.5, label=cls)
        left += vals

    ax.set_yticks(ys)
    ax.set_yticklabels(genomes, fontsize=8)
    ax.set_xlabel(f"Number of {value_label}", fontsize=9, **_FONT)
    ax.set_ylabel(None)
    ax.set_title(title or f"{value_label.capitalize()} per genome by category",
                 fontsize=11, fontweight="bold", **_FONT, pad=24)
    _tidy(ax, grid=False)
    ax.grid(axis="x", color="#e5e7eb", linewidth=0.6)
    ax.legend(fontsize=8, frameon=False, ncol=5, loc="lower center",
              bbox_to_anchor=(0.5, 1.005))
    fig.tight_layout()
    return fig


# =============================================================================
# 4. Core / Pan 累积曲线
# =============================================================================

def accumulation_curve(curve_long: pd.DataFrame | None, n_genomes: int,
                       *, ribbon: bool = True,
                       title: str = "Core and pan genome accumulation") -> Any:
    """Core / Pan 累积曲线（R `plot_accumulation`）。

    `curve_long` 是 `og.curve_to_long(summary)` 的长表，列
    `n_genomes / Type / Mean / Lower / Upper`。`ribbon=True` 画 95% 带，
    否则画误差棒。
    """
    need = {"n_genomes", "Type", "Mean", "Lower", "Upper"}
    if curve_long is None or curve_long.empty or not need.issubset(curve_long.columns):
        return empty_figure("No curve data")

    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    fig.patch.set_facecolor("white")
    for typ in ("Core genome", "Pan genome"):
        sub = curve_long.loc[curve_long["Type"].astype(str) == typ]
        if sub.empty:
            continue
        x = sub["n_genomes"].to_numpy(dtype="float64")
        mean = sub["Mean"].to_numpy(dtype="float64")
        lo = sub["Lower"].to_numpy(dtype="float64")
        hi = sub["Upper"].to_numpy(dtype="float64")
        color = CURVE_COLORS[typ]
        if ribbon:
            ax.fill_between(x, lo, hi, color=color, alpha=0.18, linewidth=0)
        else:
            ax.errorbar(x, mean, yerr=[mean - lo, hi - mean], fmt="none",
                        ecolor=color, elinewidth=0.8, capsize=2.5, alpha=0.75)
        ax.plot(x, mean, color=color, linewidth=1.6, marker="o", markersize=4.2,
                label=typ)

    ax.set_xticks(np.arange(1, int(n_genomes) + 1))
    ax.set_xlim(1, max(1, int(n_genomes)))
    ax.set_xlabel("Number of genomes", fontsize=10, **_FONT)
    ax.set_ylabel("Number of orthogroups", fontsize=10, **_FONT)
    ax.set_title(title, fontsize=11, fontweight="bold", **_FONT)
    ax.legend(fontsize=9, frameon=False, loc="upper center", ncol=2,
              bbox_to_anchor=(0.5, 1.02))
    _tidy(ax, grid=False)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(True)
    fig.tight_layout()
    return fig


# =============================================================================
# 5. 拷贝数热图（行 = 基因组，列 = OG，顶部类别条 + 右侧堆叠柱）
# =============================================================================

def copy_number_heatmap(mat: pd.DataFrame | None, pan_df: pd.DataFrame | None,
                        *, max_og: int = 400, show_bar: bool = True,
                        legend_position: str = "right", title: str | None = None,
                        bar_metric: str = "gene") -> Any:
    """OG 拷贝数热图（对标 R `plot_heatmap`）。

    * 列顺序与抽样走 `og.heatmap_order()`（Class → -Occupancy → OG ID，
      超限时等间距抽样）；
    * 顶部一条 OG 类别色带，右侧（可选）每个基因组的五类堆叠柱；
    * 行 = 基因组（自上而下与 R 的 `levels = rev(colnames(m))` 一致）。

    右侧堆叠柱的统计口径由 `bar_metric` 决定：

    * `"gene"`（默认）—— **基因数**：该类 OG 的拷贝数之和，即「该基因组在这个
      类别里有多少个基因」；轴标题 `Number of genes`；
    * `"og"` —— **OG 数**：该类里有拷贝的 OG 个数（`R::per_genome_class_counts`
      的口径，轴标题 `Number of orthogroups`），即在线版 ⑤ 页显示的版本。
    """
    if mat is None or mat.empty or pan_df is None or pan_df.empty:
        return empty_figure("No data")

    cls_map = (pan_df.assign(Orthogroup=pan_df["Orthogroup"].astype(str))
               .drop_duplicates("Orthogroup")
               .set_index("Orthogroup")["Class"])
    # 列顺序与抽样都用 R 的规则（Class → -Occupancy → OG ID，超限等间距抽样）
    og_keep = heatmap_order(mat, pan_df, max_og=int(max_og))
    if not og_keep:
        return empty_figure("No data")

    sub = mat.loc[og_keep]
    classes = [str(cls_map.get(og, "Shell")) for og in og_keep]
    genomes = [str(c) for c in sub.columns]
    values = sub.to_numpy(dtype="float64")
    max_cn = float(np.nanmax(values)) if values.size and np.isfinite(values).any() else 1.0
    max_cn = max(max_cn, 1.0)

    # 行高按基因组数给足（16 个基因组 / 6 英寸时标签会糊成一片）
    height = max(5.0, 0.34 * len(genomes) + 2.6)
    fig = plt.figure(figsize=(9.2 + (2.2 if show_bar else 0.0), height),
                     layout="constrained")
    fig.patch.set_facecolor("white")

    if show_bar:
        gs = GridSpec(2, 2, figure=fig, height_ratios=[1, 20],
                      width_ratios=[4.6, 1.9], hspace=0.02, wspace=0.03)
        ax_cat = fig.add_subplot(gs[0, 0])
        ax_main = fig.add_subplot(gs[1, 0])
        ax_bar = fig.add_subplot(gs[1, 1], sharey=ax_main)
    else:
        gs = GridSpec(2, 1, figure=fig, height_ratios=[1, 20], hspace=0.02)
        ax_cat = fig.add_subplot(gs[0, 0])
        ax_main = fig.add_subplot(gs[1, 0])
        ax_bar = None

    # --- 主热图：行 = 基因组、列 = OG（`.T` 不能省：`values` 是 OG × genome）---
    im = ax_main.imshow(values.T, aspect="auto", cmap="Blues", vmin=0.0, vmax=max_cn,
                        interpolation="nearest", origin="upper")
    ax_main.set_xticks([])
    ax_main.set_yticks(np.arange(len(genomes)))
    ax_main.set_yticklabels(genomes, fontsize=9)
    ax_main.set_ylabel("Genome", fontsize=9, **_FONT)
    for side in ax_main.spines.values():
        side.set_color("#6b7280")
        side.set_linewidth(0.6)
    ax_main.tick_params(length=0)

    # --- 顶部类别色带 ---
    cat_codes = np.array([[CLASS_LEVELS.index(c) if c in CLASS_LEVELS else len(CLASS_LEVELS)
                           for c in classes]])
    cmap_cat = mcolors.ListedColormap(
        [CLASS_COLORS[k] for k in CLASS_LEVELS] + ["#e5e7eb"])
    ax_cat.imshow(cat_codes, aspect="auto", cmap=cmap_cat, vmin=-0.5,
                  vmax=len(CLASS_LEVELS) + 0.5, interpolation="nearest")
    ax_cat.set_xticks([])
    ax_cat.set_yticks([])
    ax_cat.set_ylabel("OG category", fontsize=7, **_FONT, rotation=0, ha="right",
                      va="center", labelpad=8)
    for side in ax_cat.spines.values():
        side.set_visible(False)

    # --- 右侧五类堆叠柱 ---
    if ax_bar is not None:
        by_gene = str(bar_metric) != "og"
        present = np.nan_to_num(values, nan=0.0) > 0
        left = np.zeros(len(genomes))
        for cls in CLASS_LEVELS:
            sel = np.array([c == cls for c in classes])
            if by_gene:
                # 拷贝数之和 = 该类别在该基因组里的基因个数
                counts = np.nansum(np.where(sel[:, None],
                                            np.nan_to_num(values, nan=0.0), 0.0),
                                   axis=0)
            else:
                counts = (present & sel[:, None]).sum(axis=0).astype(float)
            ax_bar.barh(np.arange(len(genomes)), counts, left=left, height=0.72,
                        color=CLASS_COLORS[cls], edgecolor="none")
            left += counts
        ax_bar.set_xlim(0, max(1.0, float(left.max()) * 1.02))
        ax_bar.set_xlabel("Number of genes" if by_gene else "Number of orthogroups",
                          fontsize=8, **_FONT)
        ax_bar.tick_params(axis="y", length=0, labelleft=False)
        ax_bar.tick_params(axis="x", labelsize=7)
        for side in ("top", "right"):
            ax_bar.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax_bar.spines[side].set_color("#6b7280")
            ax_bar.spines[side].set_linewidth(0.6)

    # --- 图例 + 色标 ---
    handles = [Patch(facecolor=CLASS_COLORS[k], edgecolor="none", label=k)
               for k in CLASS_LEVELS]
    if str(legend_position) == "bottom":
        fig.legend(handles=handles, title="OG category", fontsize=8,
                   title_fontsize=8, frameon=False, ncol=len(CLASS_LEVELS),
                   loc="outside lower center")
    else:
        fig.legend(handles=handles, title="OG category", fontsize=8,
                   title_fontsize=8, frameon=False, loc="outside upper right")

    cbar = fig.colorbar(im, ax=ax_main, location="right", shrink=0.55,
                        aspect=26, pad=0.01)
    cbar.set_label("Copy number", fontsize=8, **_FONT)
    cbar.ax.tick_params(labelsize=7)

    if title:
        ax_cat.set_title(title, fontsize=11, fontweight="bold", **_FONT, pad=8)
    return fig


# =============================================================================
# 6. 火山图（多状态 Spearman）
# =============================================================================

def volcano(res: pd.DataFrame | None, *, p_cut: float = 0.05, labels: int = 3,
            ncol: int = 3, free_y: bool = False,
            title: str | None = None) -> Any:
    """按 Trait 分面的火山图（R `plot_volcano`）。

    x = EffectSize（Spearman ρ），y = -log10(P_used)；点色分
    Positive / Negative / Not significant，虚线是 `p_cut` 与 ρ=0。
    """
    if res is None or res.empty or "EffectSize" not in res.columns:
        return empty_figure("No results yet")

    df = res.copy()
    p_col = "P_adj" if "P_adj" in df.columns else "P"
    p = pd.to_numeric(df[p_col], errors="coerce")
    df["negLog10P"] = -np.log10(np.maximum(p.to_numpy(dtype="float64"),
                                           2.2250738585072014e-308))
    eff = pd.to_numeric(df["EffectSize"], errors="coerce")
    sig = p < float(p_cut)
    df["Sig"] = np.where(sig & (eff > 0), "Positive",
                         np.where(sig & (eff < 0), "Negative", "Not significant"))

    traits = list(dict.fromkeys(df["Trait"].astype(str))) if "Trait" in df.columns else []
    ncol = max(1, int(ncol))
    if len(traits) <= 1:
        panels: Sequence[tuple[str | None, pd.DataFrame]] = [(traits[0] if traits else None, df)]
    else:
        panels = [(t, df.loc[df["Trait"].astype(str) == t]) for t in traits]

    nrow = max(1, math.ceil(len(panels) / ncol))
    fig = plt.figure(figsize=(max(6.0, 3.6 * min(ncol, len(panels))),
                              max(4.2, 3.2 * nrow)))
    fig.patch.set_facecolor("white")

    y_max = float(np.nanmax(df["negLog10P"].to_numpy(dtype="float64"))) \
        if len(df) else 1.0
    y_max = max(y_max * 1.16, -math.log10(max(p_cut, 1e-300)) * 1.2, 1.0)

    for k, (trait, part) in enumerate(panels, 1):
        ax = fig.add_subplot(nrow, ncol, k)
        ax.axhline(-math.log10(max(p_cut, 1e-300)), linestyle="--",
                   color="#737373", linewidth=0.7)
        ax.axvline(0, linestyle="--", color="#737373", linewidth=0.7)
        for sig_name in ("Not significant", "Negative", "Positive"):
            sel = part.loc[part["Sig"] == sig_name]
            if sel.empty:
                continue
            ax.scatter(pd.to_numeric(sel["EffectSize"], errors="coerce"),
                       sel["negLog10P"], s=13, alpha=0.75,
                       color=SIG_COLORS[sig_name],
                       label=sig_name if k == 1 else None,
                       edgecolors="none")
        if labels and labels > 0:
            lab = part.loc[part["Sig"] != "Not significant"]
            if not lab.empty:
                lab = lab.sort_values("P_adj" if "P_adj" in lab.columns else "P")
                lab = lab.head(int(labels))
                for r in lab.itertuples():
                    ax.annotate(str(r.Orthogroup),
                                (float(r.EffectSize), float(r.negLog10P)),
                                fontsize=6.5, color=theme.TEXT,
                                xytext=(3, 3), textcoords="offset points")
        ax.set_title(str(trait) if trait is not None else "", fontsize=9,
                     fontweight="bold", **_FONT)
        ax.set_xlabel("Effect size (Spearman ρ)", fontsize=8, **_FONT)
        ax.set_ylabel("-log10(P)", fontsize=8, **_FONT)
        ax.tick_params(labelsize=7, colors=theme.TEXT)
        if not free_y:
            ax.set_ylim(0, y_max)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    for k in range(len(panels) + 1, nrow * ncol + 1):
        fig.add_subplot(nrow, ncol, k).axis("off")

    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=6,
                          color=SIG_COLORS[s], label=s)
               for s in ("Positive", "Negative", "Not significant")]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=8,
               frameon=False, bbox_to_anchor=(0.5, 0.99))
    if title:
        fig.suptitle(title, fontsize=11, fontweight="bold", **_FONT, y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


# =============================================================================
# 7. 双状态 OG 箱线图矩阵
# =============================================================================

def two_state_box(plot_data: Mapping[str, pd.DataFrame] | None, *, ncol: int = 8,
                  title: str = "Significant two-state orthogroups") -> Any:
    """显著双状态 OG 的箱线图矩阵（R `plot_two_state_box`）。

    `plot_data` 是 `association.two_state_plot_data()` 的返回：
    `data`（含 Facet / State / Value）+ `labels`（含 Facet / y_position / Label）。
    """
    if not plot_data:
        return empty_figure("No results above the threshold")
    data = plot_data.get("data")
    labels = plot_data.get("labels")
    if data is None or len(data) == 0:
        return empty_figure("No results above the threshold")

    facets = [str(f) for f in data["Facet"].cat.categories] if hasattr(
        data["Facet"], "cat") else list(dict.fromkeys(data["Facet"].astype(str)))
    ncol = max(1, min(int(ncol), max(1, len(facets))))
    nrow = max(1, math.ceil(len(facets) / ncol))

    fig = plt.figure(figsize=(max(6.0, 1.9 * ncol), max(3.0, 2.2 * nrow)))
    fig.patch.set_facecolor("white")

    lab_map: dict[str, tuple[float, str]] = {}
    if labels is not None and len(labels):
        for r in labels.itertuples():
            lab_map[str(r.Facet)] = (float(r.y_position), str(r.Label))

    for k, facet in enumerate(facets, 1):
        ax = fig.add_subplot(nrow, ncol, k)
        part = data.loc[data["Facet"].astype(str) == facet]
        states = list(part["State"].astype(str).drop_duplicates())
        states.sort(key=lambda s: float(s) if _is_num(s) else 0.0)
        groups = [part.loc[part["State"].astype(str) == s, "Value"].to_numpy(dtype="float64")
                  for s in states]
        if groups:
            bp = ax.boxplot(groups, widths=0.55, patch_artist=True, showfliers=False)
            cmap = plt.get_cmap("Blues")
            for i, box in enumerate(bp["boxes"]):
                box.set(facecolor=cmap(0.35 + 0.5 * i / max(1, len(groups) - 1)),
                        edgecolor="#4b5563", linewidth=0.5, alpha=0.9)
            for med in bp["medians"]:
                med.set(color="#111827", linewidth=0.8)
            rng = np.random.default_rng(7)
            for i, vals in enumerate(groups, 1):
                jitter = rng.uniform(-0.09, 0.09, size=vals.size)
                ax.scatter(np.full(vals.size, i) + jitter, vals, s=8,
                           color="#374151", alpha=0.85, zorder=3)
        ax.set_xticks(np.arange(1, len(states) + 1))
        ax.set_xticklabels(states, fontsize=7)
        ax.tick_params(labelsize=7, colors=theme.TEXT)
        ax.set_title(facet, fontsize=7.5, fontweight="bold", **_FONT)
        if (k - 1) % ncol == 0:
            ax.set_ylabel("Trait value", fontsize=8, **_FONT)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        # P 值标在数据坐标的 `y_position`（R 的 geom_text 位置），并给上方留白
        if facet in lab_map and groups:
            y_lab, text = lab_map[facet]
            lo = float(np.nanmin([np.nanmin(g) for g in groups if g.size]))
            hi = float(np.nanmax([np.nanmax(g) for g in groups if g.size]))
            span = max(hi - lo, abs(hi) * 0.1, 1e-9)
            ax.set_ylim(lo - span * 0.12, max(y_lab, hi) + span * 0.08)
            ax.text(1.5, y_lab, text, ha="center", va="bottom", fontsize=7,
                    fontweight="bold", color=theme.TEXT)

    for k in range(len(facets) + 1, nrow * ncol + 1):
        fig.add_subplot(nrow, ncol, k).axis("off")

    fig.suptitle(title, fontsize=11, fontweight="bold", **_FONT, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


def _is_num(text: str) -> bool:
    try:
        float(text)
    except (TypeError, ValueError):
        return False
    return True


# =============================================================================
# 8. 单个 OG 详情
# =============================================================================

def single_og_box(df: pd.DataFrame | None, og: str, trait_name: str,
                  *, p_value: float = float("nan"), method: str = "") -> Any:
    """单 OG 箱线图（R `plot_single_og`）：x = 拷贝数状态，y = 性状值，
    散点带基因组标签，副标题给 P 值。
    """
    if df is None or df.empty or not {"CopyNumber", "Value"}.issubset(df.columns):
        return empty_figure("No valid values")
    d = df.loc[df["Value"].notna() & df["CopyNumber"].notna()].copy()
    if d.empty:
        return empty_figure("No valid values")

    d["State"] = d["CopyNumber"].astype(float).map(
        lambda v: str(int(v)) if float(v).is_integer() else f"{float(v):.15g}")
    states = sorted(d["State"].unique(), key=lambda s: float(s))
    groups = [d.loc[d["State"] == s, "Value"].to_numpy(dtype="float64") for s in states]

    fig, ax = plt.subplots(figsize=(6.2, 4.8))
    fig.patch.set_facecolor("white")
    bp = ax.boxplot(groups, widths=0.5, patch_artist=True, showfliers=False)
    cmap = plt.get_cmap("Blues")
    for i, box in enumerate(bp["boxes"]):
        box.set(facecolor=cmap(0.40 + 0.45 * i / max(1, len(groups) - 1)),
                edgecolor="#4b5563", linewidth=0.6, alpha=0.6)
    for med in bp["medians"]:
        med.set(color="#111827", linewidth=0.9)

    rng = np.random.default_rng(1)
    for i, state in enumerate(states, 1):
        part = d.loc[d["State"] == state]
        jitter = rng.uniform(-0.1, 0.1, size=len(part))
        ax.scatter(np.full(len(part), i) + jitter, part["Value"].to_numpy(dtype="float64"),
                   s=18, color="#374151", alpha=0.85, zorder=3)
        if "Genome" in part.columns:
            for x, y, g in zip(np.full(len(part), i) + jitter,
                               part["Value"].to_numpy(dtype="float64"),
                               part["Genome"].astype(str)):
                ax.annotate(g, (x, y), fontsize=5.8, color="#595959",
                            xytext=(2, 2), textcoords="offset points")

    subtitle = ""
    if p_value is not None and not (isinstance(p_value, float) and math.isnan(p_value)):
        subtitle = f"  ({method})  P = {p_value:.3g}" if method else f"  P = {p_value:.3g}"
    ax.set_title(f"{og}  vs  {trait_name}{subtitle}", fontsize=10.5,
                 fontweight="bold", **_FONT)
    ax.set_xticks(np.arange(1, len(states) + 1))
    ax.set_xticklabels(states, fontsize=9)
    ax.set_xlabel("Copy number state", fontsize=9, **_FONT)
    ax.set_ylabel(trait_name, fontsize=9, **_FONT)
    _tidy(ax)
    fig.tight_layout()
    return fig

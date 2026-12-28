"""热图：SV 存在/缺失矩阵（基因窗口）、样本 × 类型计数。

R 源
----
* `R/gb_plot.R::gb_plot_sv_matrix`   -> `plot_presence_matrix()`
* `R/syri_plot.R::syri_plot_heatmap` -> `plot_type_heatmap()`
* `R/gb_plot.R::gb_plot_chr_heatmap` -> 见 `visualization.genome.plot_chr_heatmap()`

矩阵图的「一份数据两处用」
--------------------------
`matrix_grid()` 算出的长表既是热图的输入，也是 CLI `--csv` 导出的内容，两者同源，
不会出现「图上有 30 行、表里 40 行」。

行数预算与 R 版一致：一行 = 一条 SV 簇，行数随「基因数 × 每基因簇数」一起涨，
所以按**总行数**做预算（`MATRIX_MAX_ROWS`），依次累加每个基因的簇数，装不下就
停在前面几个基因，并在副标题写明省略了多少。
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from panvariome.sv.filter import MATRIX_MAX_ROWS, MATRIX_ROW_PX
from panvariome.sv.matrix import MatrixResult
from panvariome.visualization.layout import (
    TYPE_PALETTE,
    apply_theme,
    empty_figure,
    facet_pick,
    fig_title,
    fmt_num,
    require_pyplot,
)

#: 矩阵图「有」与「无」的两色（`Present` / `Absent`）
PRESENT_COLOR: str = "#1A5276"
ABSENT_COLOR: str = "#EEF1F5"


def matrix_grid(
    m: MatrixResult | None,
    *,
    all_samples: Sequence[str] | None = None,
    max_rows: int = MATRIX_MAX_ROWS,
) -> dict[str, object] | None:
    """`gb_plot_sv_matrix()` 画图用的完整网格（含缺失 → 0）。

    返回 `dict(grid, svs, samples, genes, n_gene, omitted, n_show, n_all, max_rows,
    subtitle)`；`grid` 是长表（Gene / sv_ord / label / sample / present）。
    """
    if m is None or m.mat is None or m.svs is None or len(m.mat) == 0:
        return None
    mat = m.mat.copy()
    svs = m.svs.copy()
    mat["Gene"] = mat["Gene"].astype(str)
    svs["Gene"] = svs["Gene"].astype(str)

    if all_samples is not None:
        samples = [str(s) for s in all_samples]
    elif m.all_samples is not None:
        samples = [str(s) for s in m.all_samples]
    else:
        samples = sorted({str(s) for s in mat["sample"]})

    genes = [str(g) for g in pd.unique(svs["Gene"])]
    omitted = 0
    n_show = len(genes)
    n_all = len(genes)
    max_rows = max(1, int(max_rows))

    if len(genes) > 1:
        counts = svs["Gene"].value_counts()
        sizes = [float(counts.get(g, 0)) for g in genes]
        pk = facet_pick(genes, sizes=sizes, max_total=max_rows)
        genes_keep = list(pk["genes"])  # type: ignore[arg-type]
        omitted = int(pk["dropped"])  # type: ignore[arg-type]
        n_show = int(pk["n_show"])  # type: ignore[arg-type]
        n_all = int(pk["n_all"])  # type: ignore[arg-type]
        if omitted > 0:
            svs = svs[svs["Gene"].isin(genes_keep)].reset_index(drop=True)
            mat = mat[mat["Gene"].isin(genes_keep)].reset_index(drop=True)

    # 完整网格：每条 SV 簇 × 每个样本，缺的补 0
    left = svs.loc[:, ["Gene", "sv_ord", "label"]].drop_duplicates()
    grid = left.merge(pd.DataFrame({"sample": samples}), how="cross")
    right = mat.loc[:, ["Gene", "sv_ord", "sample"]].copy()
    right["sample"] = right["sample"].astype(str)
    right["present"] = 1
    grid = grid.merge(right, on=["Gene", "sv_ord", "sample"], how="left")
    grid["present"] = grid["present"].fillna(0).astype(int)

    # 行序固定为 svs 的顺序（与 R 的 factor(levels = unique(svs$label)) 一致）
    label_order = [str(x) for x in pd.unique(svs["label"])]
    grid["_lab"] = pd.Categorical(grid["label"].astype(str), categories=label_order, ordered=True)
    grid["_gene"] = pd.Categorical(grid["Gene"].astype(str), categories=genes, ordered=True)
    grid = grid.sort_values(["_gene", "_lab"], kind="mergesort").reset_index(drop=True)

    subtitle = None
    if omitted > 0:
        subtitle = (f"showing the first {n_show} of {n_all} genes "
                    f"({omitted} omitted, {max_rows} SV rows max \u2014 "
                    "narrow the query to see them)")

    return {
        "grid": grid,
        "svs": svs,
        "samples": samples,
        "genes": [g for g in genes if g in set(svs["Gene"])],
        "n_gene": len(genes),
        "omitted": omitted,
        "n_show": n_show,
        "n_all": n_all,
        "max_rows": max_rows,
        "subtitle": subtitle,
    }


def plot_presence_matrix(
    m: MatrixResult | None,
    *,
    all_samples: Sequence[str] | None = None,
    max_rows: int = MATRIX_MAX_ROWS,
    width: float = 9.0,
    row_px: int = MATRIX_ROW_PX,
):
    """SV 存在/缺失矩阵热图：一行 = 一条 SV 簇，一列 = 一个样本。"""
    if m is None or m.mat is None or len(m.mat) == 0:
        return empty_figure("No SV to show", width, 4.0)
    info = matrix_grid(m, all_samples=all_samples, max_rows=max_rows)
    if info is None:
        return empty_figure("No SV to show", width, 4.0)
    grid: pd.DataFrame = info["grid"]  # type: ignore[assignment]
    samples: list[str] = info["samples"]  # type: ignore[assignment]
    genes: list[str] = info["genes"]  # type: ignore[assignment]
    multi = len(genes) > 1

    panels = genes if multi else [None]
    # 每个面板的**行数**（= 该基因的 SV 簇数），不是格子数：grid 是 行×样本 的长表
    rows_per_panel = [
        int(grid.loc[grid["Gene"] == g, "label"].astype(str).nunique()) if g is not None
        else int(grid["label"].astype(str).nunique())
        for g in panels
    ]
    # 每个面板都要留自己的轴/标题开销，否则行数一多标签就挤成一团
    height = max(3.2, (sum(rows_per_panel) * row_px + 110.0 * len(panels)) / 100.0)

    plt = require_pyplot()
    fig, axes = plt.subplots(len(panels), 1, figsize=(width, height), squeeze=False,
                             sharex=True)

    for k, g in enumerate(panels):
        ax = axes[k][0]
        sub = grid if g is None else grid[grid["Gene"] == g]
        labels = [str(x) for x in pd.unique(sub["label"].astype(str))]
        yi = {lab: i for i, lab in enumerate(labels)}
        xi = {s: i for i, s in enumerate(samples)}
        arr = np.zeros((len(labels), len(samples)))
        for _, row in sub.iterrows():
            lab = str(row["label"])
            s = str(row["sample"])
            if lab in yi and s in xi:
                arr[yi[lab], xi[s]] = float(row["present"])
        ax.imshow(arr, aspect="auto", origin="upper", interpolation="nearest",
                  cmap=_presence_cmap(), vmin=0, vmax=1)
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples)
        if k != len(panels) - 1:
            # 共享 x 轴：只有最下面一个面板显示样本名，否则上一面板的 45° 标签
            # 会压到下一面板的标题上
            plt.setp(ax.get_xticklabels(), visible=False)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=7)
        # 细白网格，让每一格边界清楚（R 版 geom_tile(linewidth = 0.3)）
        ax.set_xticks(np.arange(-0.5, len(samples), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(labels), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.6)
        ax.tick_params(which="minor", length=0)
        apply_theme(ax, rotate_x=45)
        ax.grid(False)
        ax.grid(which="minor", color="white", linewidth=0.6)
        if k == len(panels) - 1:
            ax.set_xlabel("Sample")
        if g is not None:
            ax.set_title(str(g), loc="left", fontsize=11, color="#334155",
                         fontweight="bold", pad=4)
        elif not multi:
            ax.set_ylabel("SV (type, position)")

    fig_title(fig, "SV presence / absence across samples",
              info["subtitle"] if isinstance(info["subtitle"], str) else None)
    fig.subplots_adjust(left=0.32, right=0.99, top=0.88, bottom=0.22, hspace=0.34)
    return fig


def _presence_cmap():
    """两色阶：Present = 深蓝，Absent = 浅灰（`scale_fill_manual` 的两个取值）。"""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("pv_presence", [ABSENT_COLOR, PRESENT_COLOR])


def plot_type_heatmap(
    long: pd.DataFrame | None,
    *,
    drop_shv: bool = False,
    width: float = 9.0,
    height: float = 7.5,
):
    """样本 × 类型 的计数热图，格内写原始计数（`syri_plot_heatmap`）。"""
    if long is None or len(long) == 0:
        return empty_figure("No data", width, height)
    d = pd.DataFrame(long).copy()
    if "Class" in d.columns and drop_shv:
        d = d[d["Class"].astype(str) != "ShV"]
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    if d.empty:
        return empty_figure("No data under the current filters", width, height)
    agg = d.groupby(["sample", "type"], as_index=False)["n"].sum()
    totals = agg.groupby("type")["n"].sum().sort_values(ascending=False, kind="mergesort")
    types = [str(t) for t in totals.index]
    samples = [str(s) for s in pd.unique(agg["sample"].astype(str))]

    from matplotlib.colors import LinearSegmentedColormap

    arr = np.zeros((len(types), len(samples)))
    for _, row in agg.iterrows():
        if str(row["type"]) in types and str(row["sample"]) in samples:
            arr[types.index(str(row["type"])), samples.index(str(row["sample"]))] += float(row["n"])

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    cmap = LinearSegmentedColormap.from_list("pv_blue", ["#EAF2F8", "#1A5276"])
    im = ax.imshow(np.log10(arr + 1.0), aspect="auto", cmap=cmap, origin="upper")
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples)
    ax.set_yticks(range(len(types)))
    ax.set_yticklabels(types)
    for i in range(len(types)):
        for j in range(len(samples)):
            if arr[i, j] > 0:
                ax.text(j, i, fmt_num(arr[i, j]), ha="center", va="center",
                        fontsize=7.6, color="white" if np.log10(arr[i, j] + 1) > 0.6 * np.log10(arr.max() + 1) else "#16202E")
    apply_theme(ax, rotate_x=45)
    ax.grid(False)
    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.015)
    cbar.set_label("log10(N+1)", color="#475569")
    cbar.outline.set_visible(False)
    fig_title(fig, "SV type counts by sample", "Cell values are raw counts")
    fig.subplots_adjust(left=0.14, right=0.93, top=0.88, bottom=0.24)
    return fig


__all__ = [
    "PRESENT_COLOR", "ABSENT_COLOR",
    "matrix_grid", "plot_presence_matrix", "plot_type_heatmap",
]

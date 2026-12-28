"""B1 批次报告图表：Presence、RBH、Copy Number 分布。"""
from __future__ import annotations

from typing import Any

import matplotlib
matplotlib.use("Agg", force=False)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from panvariome.visualization.layout import empty_figure

RBH_COLORS = {
    "Strict_RBH": "#E64B35",
    "Non_RBH_Family": "#F39B7F",
    "Non_RBH_NonFamily": "#4DBBD5",
    "Reverse_Unresolved": "#00A087",
    "Reverse_Low_Quality": "#8491B4",
    "Forward_Only": "#91D1C2",
}
RBH_ORDER = tuple(RBH_COLORS)
_OK = "#2563eb"


def _numeric(matrix: pd.DataFrame) -> np.ndarray:
    return matrix.replace("", np.nan).apply(pd.to_numeric, errors="coerce").to_numpy(
        dtype="float64")


def _labels(ax: Any, matrix: pd.DataFrame) -> None:
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels([str(c) for c in matrix.columns], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels([str(i) for i in matrix.index], fontsize=8)


def presence_heatmap(matrix: pd.DataFrame, *, title: str) -> Any:
    if matrix is None or matrix.empty:
        return empty_figure("No presence data")
    values = _numeric(matrix)
    if not np.isfinite(values).any():
        return empty_figure("No available presence data")
    masked = np.ma.masked_invalid(values)
    fig, ax = plt.subplots(figsize=(max(5.5, 0.45 * matrix.shape[1] + 2.5),
                                    max(3.2, 0.38 * matrix.shape[0] + 1.8)))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#ffffff")
    cmap = matplotlib.colors.ListedColormap(["#e5e7eb", _OK])
    cmap.set_bad("#ffffff")
    ax.imshow(masked, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    _labels(ax, matrix)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            v = values[i, j]
            text = "–" if not np.isfinite(v) else ("1" if v >= 1 else "0")
            ax.text(j, i, text, ha="center", va="center", fontsize=7,
                    color="#374151")
    ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
    ax.set_xlabel("Genome", fontsize=9)
    ax.set_ylabel("Family", fontsize=9)
    fig.tight_layout()
    return fig


def copy_number_heatmap(matrix: pd.DataFrame, *, title: str) -> Any:
    if matrix is None or matrix.empty:
        return empty_figure("No copy-number data")
    values = _numeric(matrix)
    if not np.isfinite(values).any():
        return empty_figure("No available copy-number data")
    masked = np.ma.masked_invalid(values)
    finite = values[np.isfinite(values)]
    vmax = max(1.0, float(finite.max()) if finite.size else 0.0)
    fig, ax = plt.subplots(figsize=(max(5.5, 0.45 * matrix.shape[1] + 2.5),
                                    max(3.2, 0.38 * matrix.shape[0] + 1.8)))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#ffffff")
    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad("#ffffff")
    im = ax.imshow(masked, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("Candidate genes", fontsize=8)
    _labels(ax, matrix)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            v = values[i, j]
            text = "–" if not np.isfinite(v) else str(int(v))
            ax.text(j, i, text, ha="center", va="center", fontsize=7,
                    color="#111827")
    ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
    ax.set_xlabel("Genome", fontsize=9)
    ax.set_ylabel("Family", fontsize=9)
    fig.tight_layout()
    return fig


def rbh_stacked_bars(family_rbh: pd.DataFrame, *, title: str = "RBH classification by Family") -> Any:
    if family_rbh is None or family_rbh.empty:
        return empty_figure("No RBH data")
    df = family_rbh.reindex(columns=list(RBH_ORDER), fill_value=0).fillna(0)
    fig, ax = plt.subplots(figsize=(max(7.0, 0.55 * len(df) + 2.8), 4.6))
    fig.patch.set_facecolor("white")
    xs = np.arange(len(df))
    bottom = np.zeros(len(df), dtype="float64")
    for status in RBH_ORDER:
        vals = df[status].to_numpy(dtype="float64")
        ax.bar(xs, vals, bottom=bottom, label=status, color=RBH_COLORS[status],
               edgecolor="white", linewidth=0.4)
        bottom += vals
    ax.set_xticks(xs)
    ax.set_xticklabels([str(i) for i in df.index], rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Records", fontsize=9)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.legend(fontsize=7, frameon=False, ncol=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.6)
    fig.tight_layout()
    return fig


def genome_family_distribution(genome_stats: pd.DataFrame, *,
                               title: str = "Detected Families by Genome") -> Any:
    if genome_stats is None or genome_stats.empty:
        return empty_figure("No genome statistics")
    fig, ax = plt.subplots(figsize=(max(5.5, 0.55 * len(genome_stats) + 2.5), 3.8))
    fig.patch.set_facecolor("white")
    xs = np.arange(len(genome_stats))
    vals = genome_stats["Detected_Family_Count"].to_numpy(dtype="float64")
    ax.bar(xs, vals, color=_OK, edgecolor="white")
    ax.set_xticks(xs)
    ax.set_xticklabels([str(x) for x in genome_stats["Genome_ID"]],
                       rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Families with candidates", fontsize=9)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


def family_candidate_distribution(copy_matrix: pd.DataFrame, *,
                                  title: str = "Candidate Genes by Family and Genome") -> Any:
    if copy_matrix is None or copy_matrix.empty:
        return empty_figure("No candidate copy-number data")
    values = _numeric(copy_matrix)
    fig, ax = plt.subplots(figsize=(max(6.5, 0.55 * copy_matrix.shape[0] + 2.5), 4.4))
    fig.patch.set_facecolor("white")
    xs = np.arange(copy_matrix.shape[0])
    width = 0.8 / max(1, copy_matrix.shape[1])
    for j, genome in enumerate(copy_matrix.columns):
        vals = values[:, j]
        ax.bar(xs + (j - (copy_matrix.shape[1] - 1) / 2) * width, vals,
               width=width, label=str(genome))
    ax.set_xticks(xs)
    ax.set_xticklabels([str(i) for i in copy_matrix.index],
                       rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Candidate genes", fontsize=9)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.legend(fontsize=7, frameon=False, ncol=min(4, max(1, copy_matrix.shape[1])))
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


__all__ = [
    "presence_heatmap", "copy_number_heatmap", "rbh_stacked_bars",
    "genome_family_distribution", "family_candidate_distribution",
]

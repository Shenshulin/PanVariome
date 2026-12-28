"""图表层：把「已有结果」变成 matplotlib Figure。

**这里不 import Qt**，所以既能在 GUI 里用，也能在测试里直接断言。

两类函数：
1. `*_figure` 包装 Core 已有的绘图函数（Module A），只做「列名对齐 + 尺寸」；
2. `module_b_*_figure` 是 P9.3 新增的（Core 原本没有 Module B 可视化）。

约定：所有函数都允许输入为空/缺列，**不抛异常**，返回一张写着原因的占位图 ——
界面里突然弹异常比显示「暂无数据」糟糕得多。
"""

from __future__ import annotations

import io
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from panvariome.visualization import genome as viz_genome
from panvariome.visualization import heatmap as viz_heatmap
from panvariome.visualization import syri_plots as viz_syri
from panvariome.visualization.layout import empty_figure, require_pyplot

#: 图内统一配色（与 P9.1 主色一致，避免每张图一个色系）
ACCENT = "#2563eb"
MUTED = "#94a3b8"
WARN = "#d97706"
BAD = "#dc2626"
OK = "#16a34a"


# =============================================================================
# 通用
# =============================================================================
def figure_png_bytes(fig: Any, dpi: int = 110) -> bytes:
    """把 Figure 渲染成 PNG 字节。

    不用 `bbox_inches="tight"`：窗口里显示的是**整张 figure**（含
    `subplots_adjust()` 留出的边距），裁边会让导出的图片宽高比和窗口里
    看到的不一样。这里按 figure 原生画布出图，报告 / 交互 HTML 兜底 /
    预览三处看到的构图完全一致。
    """
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    buf.seek(0)
    return buf.read()


def figure_bytes(fig: Any, fmt: str, dpi: int = 150) -> bytes:
    """把 Figure 导出为指定格式字节（png / svg / pdf）。

    与 OG 页图卡导出同一套 rc：SVG 保留可编辑文本（svg.fonttype=none）、
    PDF 内嵌 TrueType 字体（pdf.fonttype=42）、白底。
    """
    import matplotlib

    buf = io.BytesIO()
    with matplotlib.rc_context({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.facecolor": "white",
    }):
        fig.savefig(buf, format=fmt.lower(), dpi=dpi, bbox_inches="tight")
    return buf.getvalue()


#: 画布上用的 ASCII 替身。图里没有 CJK 字体，中文会渲染成豆腐块（Glyph missing）；
#: 表格里照旧显示中文，只有进 matplotlib 的标签走这张替换表。
#: 右边与在线版 `SYRI_UNPLACED <- "(B unaligned)"` 一致。
_PLOT_LABEL = {
    "(B侧未比对)": "(B unaligned)",
    "NOTAL 未比对区": "NOTAL unaligned",
}


def _ascii_labels(series: pd.Series) -> pd.Series:
    """把一列标签里的中文占位换成 ASCII（不改其它值）。"""
    return series.map(lambda v: _PLOT_LABEL.get(str(v), v))


def _style(ax: Any, title: str, xlabel: str = "", ylabel: str = "") -> None:
    ax.set_title(title, fontsize=12, color="#1f2937", pad=10)
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=10, color="#4b5563")
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=10, color="#4b5563")
    ax.tick_params(labelsize=9, colors="#6b7280")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#e5e7eb")
    ax.grid(axis="y", color="#f0f1f3", linewidth=0.8)
    ax.set_axisbelow(True)


def _bars(ax: Any, labels: Sequence[str], values: Sequence[float],
          colors: Sequence[str] | None = None) -> None:
    ax.bar(range(len(labels)), list(values),
           color=list(colors or [ACCENT] * len(labels)), width=0.62)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(list(labels), rotation=0)


# =============================================================================
# Module A：复用 Core
# =============================================================================
def type_distribution_figure(type_long: pd.DataFrame | None, *,
                             width: float = 9.0, height: float = 4.6,
                             normalize: bool = False):
    """每样本 SV 类型构成（B1）。输入长表：sample / type / n。

    `normalize=True` 时把每个样本归一化成占比：单个样本上百万条记录时，
    绝对数堆叠会把 DEL/INS 等小类压成看不见的一条边，看不出「构成」。
    """
    if type_long is None or len(type_long) == 0:
        return empty_figure("No scan results", width, height)
    if not normalize:
        return viz_genome.plot_sample_type(type_long, width=width, height=height)

    df = pd.DataFrame(type_long).copy()
    df["n"] = pd.to_numeric(df["n"], errors="coerce").fillna(0.0)
    total = df.groupby("sample")["n"].transform("sum")
    df = df[total > 0].copy()
    df["n"] = df["n"] / total[total > 0]
    fig = viz_genome.plot_sample_type(df, width=width, height=height)
    if fig.axes:
        fig.axes[0].set_ylabel("Fraction of SV per sample", fontsize=10, color="#4b5563")
    return fig



def duplicate_class_figure(counts: Mapping[str, int] | None, *,
                           width: float = 8.0, height: float = 4.2):
    """MCScanX 重复类型计数（Singleton…WGD/Segmental）。"""
    if not counts:
        return empty_figure("No MCScanX classification", width, height)
    plt = require_pyplot()
    labels = list(counts.keys())
    values = [int(counts[label]) for label in labels]
    fig, ax = plt.subplots(figsize=(width, height))
    _bars(ax, labels, values,
          colors=["#94a3b8", "#60a5fa", "#34d399", "#f59e0b", "#ef4444"][:len(labels)])
    _style(ax, "MCScanX duplicate class", "", "Genes")
    fig.tight_layout()
    return fig


def duplicate_class_by_genome_figure(genomes: Sequence[str],
                                     per_genome: Sequence[Mapping[str, int]], *,
                                     width: float = 9.0, height: float = 4.4):
    """MCScanX 重复类型：每个基因组一组柱子（5 类），而不是合并成一根。"""
    plt = require_pyplot()
    if not genomes or not per_genome:
        return empty_figure("No MCScanX classification", width, height)
    labels = ["Singleton", "Dispersed", "Proximal", "Tandem", "WGD/Segmental"]
    fig, ax = plt.subplots(figsize=(width, height))
    x = list(range(len(genomes)))
    width_bar = 0.8 / max(1, len(labels))
    colors = ["#94a3b8", "#60a5fa", "#34d399", "#f59e0b", "#ef4444"]
    for i, label in enumerate(labels):
        values = [int(row.get(label, 0)) for row in per_genome]
        positions = [pos - 0.4 + width_bar * (i + 0.5) for pos in x]
        ax.bar(positions, values, width=width_bar, label=label, color=colors[i])
    ax.set_xticks(x)
    ax.set_xticklabels([str(g) for g in genomes], rotation=25, ha="right", fontsize=9)
    ax.set_ylabel("Genes")
    ax.set_title("MCScanX duplicate classes by genome")
    ax.legend(fontsize=8, ncol=5)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    return fig


def duplicate_class_by_genome_figure(genomes: Sequence[str],
                                     per_genome: Sequence[Mapping[str, int]], *,
                                     width: float = 9.0, height: float = 4.4):
    """MCScanX 重复类型：每个基因组一组柱子（5 类），而不是合并成一根。"""
    plt = require_pyplot()
    if not genomes or not per_genome:
        return empty_figure("No MCScanX classification", width, height)
    labels = ["Singleton", "Dispersed", "Proximal", "Tandem", "WGD/Segmental"]
    fig, ax = plt.subplots(figsize=(width, height))
    x = list(range(len(genomes)))
    width_bar = 0.8 / max(1, len(labels))
    colors = ["#94a3b8", "#60a5fa", "#34d399", "#f59e0b", "#ef4444"]
    for i, label in enumerate(labels):
        values = [int(row.get(label, 0)) for row in per_genome]
        positions = [pos - 0.4 + width_bar * (i + 0.5) for pos in x]
        ax.bar(positions, values, width=width_bar, label=label, color=colors[i])
    ax.set_xticks(x)
    ax.set_xticklabels([str(g) for g in genomes], rotation=25, ha="right", fontsize=9)
    ax.set_ylabel("Genes")
    ax.set_title("MCScanX duplicate classes by genome")
    ax.legend(fontsize=8, ncol=5)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    return fig

def chr_heatmap_figure(type_long: pd.DataFrame | None, *,
                       width: float = 9.0, height: float = 5.0):
    """染色体 × 样本 密度热图（B2 之一）。输入长表：sample / chr / n。"""
    if type_long is None or len(type_long) == 0:
        return empty_figure("No scan results", width, height)
    df = pd.DataFrame(type_long)
    # 行标签会上到 y 轴，(B侧未比对) 这类中文占位必须换成 ASCII 再画
    if "chr" in df.columns:
        df = df.assign(chr=_ascii_labels(df["chr"]))
    return viz_genome.plot_chr_heatmap(df, width=width, height=height)


def gene_window_figure(summary: pd.DataFrame | None, *,
                       width: float = 9.0, height: float = 4.2):
    """窗口内每样本 SV 数（B4）。输入 = 查询返回的 summary。"""
    if summary is None or len(summary) == 0:
        return empty_figure("No SV in this window", width, height)
    return viz_genome.plot_gene_counts(summary, width=width)


def region_figure(region_summary: pd.DataFrame | None, *,
                  width: float = 9.0, height: float = 4.2):
    """窗口内 SV 的区域构成（B4）。输入 = 查询返回的 region_summary。"""
    if region_summary is None or len(region_summary) == 0:
        return empty_figure("No SV in this window", width, height)
    return viz_genome.plot_region(region_summary, width=width)


def presence_matrix_figure(m: Any, *, all_samples: Sequence[str] | None = None,
                           max_rows: int = 200, width: float = 9.0):
    """SV 存在/缺失矩阵（B3）。输入 = `sv_matrix.MatrixResult`。"""
    if m is None:
        return empty_figure("No mergeable SV cluster in this window", width, 4.0)
    return viz_heatmap.plot_presence_matrix(m, all_samples=all_samples,
                                            max_rows=max_rows, width=width)


def gene_sv_matrix_figure(hits: pd.DataFrame | None, *, gene: str | None = None,
                          max_rows: int = 400, width: float = 9.0):
    """基因 × 样本 的存在矩阵（B2）。

    与 `presence_matrix_figure` 的区别：这里把「同一基因的多个 SV 簇」压成
    **基因级**的一个格子（该基因在该样本是否有任何 SV），用来回答
    「哪些基因在哪些材料里发生了变化」。聚合只做 `max`，不重算任何 SV。
    """
    if hits is None or len(hits) == 0:
        return empty_figure("No SV in this window", width, 4.0)

    df = pd.DataFrame(hits).copy()
    gcol = "Gene" if "Gene" in df.columns else ("gene" if "gene" in df.columns else None)
    scol = "Sample" if "Sample" in df.columns else "sample"
    if gcol is None or scol not in df.columns:
        return empty_figure("Missing Gene/Sample columns", width, 4.0)

    grid = (df.assign(_v=1)
              .pivot_table(index=gcol, columns=scol, values="_v",
                           aggfunc="max", fill_value=0))
    grid = grid.head(max_rows)

    plt = require_pyplot()
    h = max(2.4, 0.34 * len(grid) + 1.6)
    fig, ax = plt.subplots(figsize=(width, h))
    im = ax.imshow(grid.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(grid.shape[1]))
    ax.set_xticklabels([str(c) for c in grid.columns], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(grid.shape[0]))
    ax.set_yticklabels([str(i) for i in grid.index], fontsize=8)
    ax.set_title(f"Gene x sample presence ({grid.shape[0]} genes x {grid.shape[1]} samples)",
                 fontsize=12, color="#1f2937", pad=10)
    ax.tick_params(colors="#6b7280")
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, ticks=[0, 1])
    cb.ax.set_yticklabels(["absent", "present"], fontsize=8)
    cb.outline.set_visible(False)
    fig.tight_layout()
    return fig


def sv_type_counts_figure(counts: dict[str, int] | None, *,
                          width: float = 8.0, height: float = 4.2):
    """单组数据的 SV 类型计数（B1 的紧凑版：只画 DEL/INS/DUP/INV/TRANS 等）。

    `counts` 形如 `{"DEL": 120, "INS": 88, ...}`；为空时给占位图。
    """
    if not counts:
        return empty_figure("No type counts", width, height)
    # 固定顺序：结构重排在前，短变异在后（与界面的类型勾选顺序一致）
    order = ["DEL", "INS", "DUP", "INV", "TRANS", "INVTR", "INVDP", "CPG", "CPL", "TDM"]
    items = [(k, counts.get(k, 0)) for k in order if counts.get(k, 0)]
    if not items:
        items = sorted(counts.items(), key=lambda kv: -kv[1])[:10]
    labels = [k for k, _ in items]
    values = [v for _, v in items]

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    _bars(ax, labels, values)
    for i, v in enumerate(values):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=8, color="#4b5563")
    _style(ax, "SV type counts", "Type", "Count")
    fig.tight_layout()
    return fig


# =============================================================================
# Module B：新增
# =============================================================================
def module_b_clean_figure(stats: dict[str, int] | None,
                          lengths: Iterable[int] | None = None, *,
                          width: float = 9.0, height: float = 3.8):
    """清洗统计（C1）：左「选出/落选/未映射/异常」，右「转录本长度分布」。"""
    stats = stats or {}
    pairs = [
        ("Selected", int(stats.get("n_selected", 0)), OK),
        ("Removed", int(stats.get("n_removed", 0)), MUTED),
        ("Unmapped", int(stats.get("n_unmapped", 0)), WARN),
        ("Abnormal", int(stats.get("n_abnormal", 0)), BAD),
    ]
    if not any(v for _, v, _ in pairs) and not lengths:
        return empty_figure("No cleaning statistics", width, height)

    plt = require_pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(width, height),
                             gridspec_kw={"width_ratios": [1, 1.35]})

    ax = axes[0]
    _bars(ax, [p[0] for p in pairs], [p[1] for p in pairs], [p[2] for p in pairs])
    for i, (_, v, _c) in enumerate(pairs):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=8, color="#4b5563")
    _style(ax, "Cleaning outcome (per gene)", "", "Count")

    ax2 = axes[1]
    vals = [int(x) for x in (lengths or []) if x]
    if vals:
        ax2.hist(vals, bins=min(20, max(5, len(vals) // 2 or 5)),
                 color=ACCENT, edgecolor="white")
        _style(ax2, "Transcript protein length", "Length (aa)", "Count")
    else:
        ax2.text(0.5, 0.5, "No length data", ha="center", va="center",
                 transform=ax2.transAxes, color="#9ca3af")
        ax2.set_axis_off()

    fig.suptitle("", fontsize=1)
    fig.tight_layout()
    return fig


def module_b_family_figure(members: pd.DataFrame | None, *,
                           width: float = 9.0, height: float = 3.8):
    """序列家族（C3）：左「每条参考的命中数」，右「identity 分布」。"""
    if members is None or len(members) == 0:
        return empty_figure("No family members", width, height)

    df = pd.DataFrame(members)
    plt = require_pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(width, height),
                             gridspec_kw={"width_ratios": [1, 1.1]})

    ax = axes[0]
    if "Reference_ID" in df.columns:
        cnt = df["Reference_ID"].astype(str).value_counts()
        labels = [str(x)[:18] for x in cnt.index]
        _bars(ax, labels, list(cnt.to_numpy()))
        for i, v in enumerate(cnt.to_numpy()):
            ax.text(i, v, f"{int(v):,}", ha="center", va="bottom", fontsize=8,
                    color="#4b5563")
        ax.tick_params(axis="x", labelrotation=20)
    _style(ax, "Hits per reference", "", "Hits")

    ax2 = axes[1]
    idcol = "Identity" if "Identity" in df.columns else None
    if idcol:
        vals = pd.to_numeric(df[idcol], errors="coerce").dropna()
        if len(vals):
            ax2.hist(vals, bins=min(15, max(5, len(vals))), color=ACCENT,
                     edgecolor="white")
            _style(ax2, "Identity distribution", "Identity (%)", "Hits")
        else:
            ax2.set_axis_off()
    else:
        ax2.set_axis_off()
    fig.tight_layout()
    return fig


def module_b_pfam_figure(members: pd.DataFrame | None, *,
                         width: float = 9.0, height: float = 3.8):
    """Pfam/HMM（C4）：左「每蛋白 domain 数」，右「序列级 E-value（-log10）」。"""
    if members is None or len(members) == 0:
        return empty_figure("No domain hits", width, height)

    df = pd.DataFrame(members)
    plt = require_pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(width, height))

    ax = axes[0]
    if "Protein_ID" in df.columns and "Pfam_ID" in df.columns:
        per = df.groupby("Protein_ID")["Pfam_ID"].nunique().sort_values(ascending=False)
        per = per.head(15)
        labels = [str(x)[:14] for x in per.index]
        _bars(ax, labels, list(per.to_numpy()))
        ax.tick_params(axis="x", labelrotation=45)
        _style(ax, "Domains per protein (top 15)", "", "Domains")
    else:
        ax.set_axis_off()

    ax2 = axes[1]
    ecol = "E_value" if "E_value" in df.columns else None
    if ecol:
        vals = pd.to_numeric(df[ecol], errors="coerce").dropna()
        vals = vals[vals > 0]
        if len(vals):
            ax2.hist(-vals.apply(lambda x: __import__("math").log10(x)),
                     bins=min(15, max(5, len(vals))), color=ACCENT, edgecolor="white")
            _style(ax2, "Sequence E-value distribution", "-log10(E-value)", "Hits")
        else:
            ax2.set_axis_off()
    else:
        ax2.set_axis_off()
    fig.tight_layout()
    return fig


def module_b_summary_figure(by_mode: dict[str, int] | None,
                            totals: dict[str, Any] | None = None, *,
                            width: float = 8.4, height: float = 3.8):
    """统一汇总（C5）：按识别路径分别计数。

    **不做合并柱**：三条路口径不同（RBH / 单向 BLAST / HMM），
    合成一根柱子会暗示它们可以直接相加。
    """
    modes = by_mode or {}
    if not modes:
        return empty_figure("No summary results", width, height)

    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    labels = list(modes.keys())
    values = [int(v) for v in modes.values()]
    colors = [ACCENT, OK, WARN, MUTED][: len(labels)]
    _bars(ax, labels, values, colors)
    for i, v in enumerate(values):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9, color="#4b5563")
    ax.tick_params(axis="x", labelrotation=12)

    n_prot = int((totals or {}).get("n_unique_proteins", 0) or 0)
    _style(ax, f"Records per identification route ({n_prot:,} unique proteins)", "Route", "Records")
    fig.tight_layout()
    return fig


# =============================================================================
# 基因模型（来自用户 GFF，不依赖库）
# =============================================================================
def gene_model_figure(model: dict | None, *, width: float = 9.0):
    """按 GFF 画基因模型：一条转录本一行，方块为外显子，粗块为 CDS。

    刻意**不画跨材料比对块**：那是「结构投影」的事，需要比对结果；
    这里只回答「这个基因长什么样」，所以坐标轴就是基因组坐标。
    """
    if not model:
        return empty_figure("No gene model to display", width, 3.0)

    txs = model.get("transcripts") or []
    if not txs:
        return empty_figure("No transcript record for this gene in the GFF", width, 3.0)

    plt = require_pyplot()
    n = len(txs)
    height = max(1.6, 0.55 * n + 1.2)
    fig, ax = plt.subplots(figsize=(width, height))

    g_start, g_end = int(model["start"]), int(model["end"])
    pad = max(60, int((g_end - g_start) * 0.03))
    rows = list(range(n))[::-1]  # 第一条转录本画在最上面

    for row, tx in zip(rows, txs):
        ax.plot([tx["start"], tx["end"]], [row, row], color="#9ca3af",
                linewidth=1.2, zorder=1)
        # 转录本少时把方块画厚一些，否则单转录本基因看起来只有一条细线
        h_ex = 0.16 if n <= 2 else 0.11
        h_cds = 0.26 if n <= 2 else 0.16
        if tx["exons"]:
            for s0, e0 in tx["exons"]:
                ax.add_patch(plt.Rectangle((s0, row - h_ex), max(e0 - s0, 1), h_ex * 2,
                                           facecolor="#c7d2fe", edgecolor="#4f46e5",
                                           linewidth=0.8, zorder=2))
        if tx["cds"]:
            for s0, e0 in tx["cds"]:
                ax.add_patch(plt.Rectangle((s0, row - h_cds), max(e0 - s0, 1), h_cds * 2,
                                           facecolor="#4f46e5", edgecolor="#3730a3",
                                           linewidth=0.6, zorder=3))
        ax.text(tx["start"] - pad * 0.04, row, str(tx["tx"]), ha="right", va="center",
                fontsize=7.5, color="#4b5563", transform=ax.transData)

    strand = str(model.get("strand") or "+")
    ax.set_yticks([])
    ax.set_xlim(g_start - pad, g_end + pad)
    ax.set_ylim(-0.55, max(n - 0.45, 0.55))
    ax.set_title(f"{model['gene']}  {model['chr']}:{g_start:,}-{g_end:,}  "
                 f"({strand} strand)", fontsize=11, color="#1f2937", pad=10)
    # 短基因（几百 bp）会自动启用 offset 记法，刻度变成 50/100/400 + 「+7.6955e7」，
    # 读不出真实坐标；这里强制显示绝对坐标并加千分位。
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{int(round(v)):,}"))
    # 图例写进轴标签：浮动的说明文字会压到刻度标签上
    ax.set_xlabel("Genomic position (bp)      light = exon, dark = CDS",
                  fontsize=9, color="#4b5563")
    ax.tick_params(labelsize=8, colors="#6b7280")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#e5e7eb")
    ax.grid(axis="x", color="#f3f4f6", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


def sv_type_totals_figure(type_long: pd.DataFrame | None, *,
                          width: float = 9.0, height: float = 4.6):
    """各类型的总量（横向条形 + log10 x 轴）。

    为什么需要它：堆叠图在「单样本、上百万条、少数类型占绝对多数」时只剩一块颜色，
    看不出构成；这里按类型汇总并取对数，1e6 和 1e0 能同屏比较。
    """
    if type_long is None or len(type_long) == 0:
        return empty_figure("No scan results", width, height)

    df = pd.DataFrame(type_long).copy()
    df["n"] = pd.to_numeric(df["n"], errors="coerce").fillna(0.0)
    agg = (df.groupby("type", as_index=False)["n"].sum()
             .sort_values("n", ascending=True))
    agg = agg[agg["n"] > 0]
    if agg.empty:
        return empty_figure("No SV to show", width, height)

    plt = require_pyplot()
    h = max(3.4, 0.24 * len(agg) + 1.4)
    fig, ax = plt.subplots(figsize=(width, h))
    ax.barh(agg["type"], agg["n"], color=ACCENT, height=0.62)
    ax.set_xscale("log")
    for i, v in enumerate(agg["n"]):
        ax.text(v, i, f"  {int(v):,}", va="center", fontsize=7.5, color="#4b5563")
    ax.set_xlabel("SV records (log10)", fontsize=9, color="#4b5563")
    ax.set_title("SV type totals (log scale)", fontsize=11, color="#1f2937", pad=10)
    ax.tick_params(labelsize=8, colors="#6b7280")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#e5e7eb")
    ax.grid(axis="x", color="#f3f4f6", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


# =============================================================================
# 在线版对齐：看板 / 类型统计 / 逐基因视图
# =============================================================================
def sample_class_figure(sample_class: pd.DataFrame | None, *,
                        width: float = 10.0, height: float = 4.6):
    """每样本 SV 总数（按大类堆叠）—— 看板第一张图。"""
    if sample_class is None or len(sample_class) == 0:
        return empty_figure("No scan results", width, height)
    return viz_genome.plot_sample_class(sample_class, width=width, height=height)


def length_box_figure(sample_len: pd.DataFrame | None, *,
                      width: float = 10.0, height: float = 4.6):
    """每样本 SV 长度分布（分位数重建箱线图）—— 看板第四张图。"""
    if sample_len is None or len(sample_len) == 0:
        return empty_figure("No length statistics", width, height)
    return viz_genome.plot_length_box(sample_len, width=width, height=height)


def sharing_figure(hist: pd.DataFrame | None, *,
                   width: float = 10.0, height: float = 4.4):
    """跨样本共享分布（横轴 = 共享样本数，纵轴 = 不同 SV 数 log10）。"""
    if hist is None or len(hist) == 0:
        return empty_figure("Shared SV statistics not available "
                            "(build the index first)", width, height)
    return viz_genome.plot_sharing(hist, width=width, height=height)


def type_stack_figure(type_long: pd.DataFrame | None, *,
                      mode: str = "stack", show_labels: bool = True,
                      types: Sequence[str] | None = None,
                      width: float = 10.0, height: float = 4.8):
    """每样本类型构成（三个 mode：堆叠 / 百分比 / 分组 log10）。

    直接复用 Core 的 `type_stack_data` + `plot_type_stack`（R 版
    `syri_plot_type_stack` 的移植），所以「堆叠与对数轴互斥、dodge_log 自动改分组」
    这些口径与在线版逐字一致，不在这里重新决定。
    """
    if type_long is None or len(type_long) == 0:
        return empty_figure("No scan results", width, height)

    from panvariome.sv.filter import class_of
    from panvariome.visualization import syri_plots as viz_stack

    df = pd.DataFrame(type_long).copy()
    df["n"] = pd.to_numeric(df["n"], errors="coerce").fillna(0.0)
    df = df.rename(columns={"sample": "Sample", "type": "Type", "n": "N"})
    if "Class" not in df.columns:
        df["Class"] = [class_of(t) for t in df["Type"].astype(str)]
    keep = list(types) if types else list(pd.unique(df["Type"].astype(str)))
    df = df[df["Type"].astype(str).isin(keep)]
    if df.empty:
        return empty_figure("No records for the selected SV types", width, height)
    # 样本按各自总量降序（在线版同款），否则柱子会按文件扫描顺序排列
    order = (df.groupby("Sample")["N"].sum()
               .sort_values(ascending=False, kind="mergesort").index.tolist())
    df["Sample"] = pd.Categorical(df["Sample"].astype(str), categories=order, ordered=True)
    df = df.sort_values("Sample", kind="mergesort")

    prepared = viz_stack.type_stack_data(df, keep, mode=mode, show_labels=show_labels)
    fig = viz_stack.plot_type_stack(prepared, width=width, height=height)
    return fig


def length_density_figure(len_samples: dict | None, types: Sequence[str] | None, *,
                          adjust: float = 1.0, fill_area: bool = False,
                          facet: bool = True, width: float = 10.0,
                          height: float = 5.0):
    """选中类型的长度密度曲线，复用 Core 的 KDE。

    `len_samples` 形如 `{sample: {type: ndarray}}`，扫描时已抽样到常数规模，
    所以这里不再读文件。

    `facet=True`（在线版的默认，`server.R` 里写死 `facet = TRUE`）时一个样本
    一个子图、网格排布、图例统一放右侧；`facet=False` 时所有样本的同类曲线
    叠在一张轴上，只在类型不多时看好（19 类会挤成一团）。
    """
    from panvariome.visualization import stats as viz_stats

    if not len_samples:
        return empty_figure("No length data (scan again to collect it)", width, height)
    res = viz_stats.length_density_data(len_samples, list(types or []),
                                        adjust=adjust or 1.0)
    return viz_stats.plot_density(res, facet=facet, fill_area=fill_area,
                                  width=width, height=height)


# =============================================================================
# B1 最终蛋白统计（来自导出的 <Genome_ID>.b1_proteins.fasta）
# =============================================================================
def b1_protein_count_figure(rows: Sequence[Mapping[str, Any]] | None, *,
                            width: float = 14.0, height: float = 4.6,
                            title: str = "Final B1 Protein Count"):
    """各 Genome 最终 B1 蛋白数柱状图，按 Protein_Count 降序，柱顶显示数量。

    `title` 可用于 All Proteins / Filtered Proteins 两种视图。
    """
    data = [r for r in (rows or ()) if str(r.get("Status", "")) == "OK"
            and str(r.get("Protein_Count", "")) != ""]
    if not data:
        return empty_figure("No final B1 protein FASTA statistics", width, height)
    data = sorted(data, key=lambda r: int(r["Protein_Count"]), reverse=True)
    labels = [str(r["Genome_ID"]) for r in data]
    values = [int(r["Protein_Count"]) for r in data]
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    _bars(ax, labels, values)
    for i, v in enumerate(values):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=8, color="#4b5563")
    _style(ax, title, "Genome_ID", "Protein Count")
    fig.subplots_adjust(left=0.09, right=0.98, top=0.90, bottom=0.30)
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right", fontsize=9)
    return fig


def b1_protein_length_box_figure(lengths_by_genome: Mapping[str, Sequence[int]] | None, *,
                                 width: float = 14.0, height: float = 4.8,
                                 title: str = "Final B1 Protein Length Distribution"):
    """各 Genome 最终 B1 蛋白长度箱线图（含中位数/Q1/Q3/须/离群值，统一 Y 轴）。

    `title` 可用于 All Proteins / Filtered Proteins 两种视图。
    """
    valid = {str(g): [int(v) for v in seqs if int(v) > 0]
             for g, seqs in (lengths_by_genome or {}).items()
             if seqs and any(int(v) > 0 for v in seqs)}
    if not valid:
        return empty_figure("No final B1 protein length data", width, height)
    labels = sorted(valid)
    series = [valid[g] for g in labels]
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    def stats(v: Sequence[int]) -> dict[str, Any]:
        arr = np.array(v, dtype=float)
        q1, q3 = float(np.percentile(arr, 25)), float(np.percentile(arr, 75))
        iqr = q3 - q1
        low, high = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        inliers = arr[(arr >= low) & (arr <= high)]
        return {
            "whislo": float(inliers.min()) if len(inliers) else float(arr.min()),
            "q1": q1, "med": float(np.median(arr)), "q3": q3,
            "whishi": float(inliers.max()) if len(inliers) else float(arr.max()),
            "fliers": [int(x) for x in arr[(arr < low) | (arr > high)]],
        }

    ax.bxp([{"label": g, **stats(v)} for g, v in zip(labels, series)],
           showfliers=True, patch_artist=True,
        boxprops={"facecolor": ACCENT, "edgecolor": "#1d4ed8"},
        medianprops={"color": "#dc2626"},
        whiskerprops={"color": "#6b7280"}, capprops={"color": "#6b7280"},
        flierprops={"marker": "o", "markersize": 3, "markerfacecolor": WARN,
                    "markeredgecolor": WARN, "linestyle": "none"})
    _style(ax, title, "Genome_ID", "Protein Length (aa)")
    # 长 Genome_ID 标签需要更多底部空间
    fig.subplots_adjust(left=0.09, right=0.98, top=0.90, bottom=0.30)
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right", fontsize=9)
    return fig


def family_qc_count_figure(counts_by_genome: Mapping[str, int] | None, *,
                           width: float = 14.0, height: float = 4.4,
                           title: str = "Family QC Gene Count"):
    """Family QC 各 Genome 鉴定基因数柱状图（柱顶标数量，按 Genome 名排序）。"""
    valid: dict[str, int] = {}
    for genome, count in (counts_by_genome or {}).items():
        try:
            n = int(count)
        except (TypeError, ValueError):
            continue
        if n > 0:
            valid[str(genome)] = n
    if not valid:
        return empty_figure("No candidate gene count data", width, height)
    labels = sorted(valid)
    values = [valid[g] for g in labels]
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    _bars(ax, labels, values)
    for i, v in enumerate(values):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=8, color="#4b5563")
    _style(ax, title, "Genome_ID", "Gene Count")
    fig.subplots_adjust(left=0.09, right=0.98, top=0.90, bottom=0.30)
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right", fontsize=9)
    return fig


def family_qc_heatmap_figure(
    counts_by_family: Any = None, *,
    reference: Mapping[str, int] | None = None,
    show_reference: bool = False,
    title: str = "Family QC identified genes",
    width: float | None = None,
    height: float | None = None,
):
    """Family QC 多基因模式：Family × Genome 鉴定基因数热图。

    `counts_by_family` 可为 `{Family: {Genome: count}}` 或
    `DataFrame(index=Family, columns=Genome)`；缺失格显示 `–`。
    开启 `show_reference` 并提供 `reference` 时，在最右追加一列
    `Reference`（每个 family 的参考序列数，不随长度过滤变化）。
    """
    if isinstance(counts_by_family, pd.DataFrame):
        matrix = counts_by_family.copy()
        families = [str(i) for i in matrix.index]
        genomes = [str(c) for c in matrix.columns]
        try:
            grid = np.array(matrix.to_numpy(dtype="float64"), dtype="float64")
        except (TypeError, ValueError):
            grid = np.full((len(families), len(genomes)), np.nan, dtype="float64")
    else:
        raw = counts_by_family or {}
        families = [str(f) for f in raw.keys()]
        genome_set: set[str] = set()
        for row in raw.values():
            if isinstance(row, Mapping):
                genome_set.update(str(g) for g in row.keys())
        genomes = sorted(genome_set)
        grid = np.full((len(families), len(genomes)), np.nan, dtype="float64")
        for i, fam in enumerate(families):
            row = raw.get(fam) or {}
            if not isinstance(row, Mapping):
                continue
            for j, genome in enumerate(genomes):
                val = row.get(genome)
                if val is None:
                    continue
                try:
                    grid[i, j] = float(val)
                except (TypeError, ValueError):
                    continue

    ref_col: int | None = None
    if show_reference and reference:
        ref_values = np.full((len(families), 1), np.nan, dtype="float64")
        for i, fam in enumerate(families):
            val = reference.get(fam)
            if val is None:
                continue
            try:
                ref_values[i, 0] = float(val)
            except (TypeError, ValueError):
                continue
        grid = np.concatenate([grid, ref_values], axis=1)
        genomes = genomes + ["Reference"]
        ref_col = len(genomes) - 1

    if not families or not np.isfinite(grid).any():
        return empty_figure("No family QC count data", width or 8.0, height or 3.6)

    finite = grid[np.isfinite(grid)]
    vmax = max(1.0, float(finite.max()) if finite.size else 0.0)
    masked = np.ma.masked_invalid(grid)

    plt = require_pyplot()
    w = width if width is not None else max(5.5, 0.45 * len(genomes) + 2.5)
    h = height if height is not None else max(3.2, 0.38 * len(families) + 1.8)
    fig, ax = plt.subplots(figsize=(w, h))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#ffffff")
    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad("#ffffff")
    im = ax.imshow(masked, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("Identified genes", fontsize=8)
    ax.set_xticks(np.arange(len(genomes)))
    ax.set_xticklabels(genomes, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(families)))
    ax.set_yticklabels(families, fontsize=8)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            val = grid[i, j]
            text = "–" if not np.isfinite(val) else str(int(val))
            bold = ref_col is not None and j == ref_col
            ax.text(j, i, text, ha="center", va="center", fontsize=7,
                    fontweight="bold" if bold else "normal", color="#111827")
    if ref_col is not None:
        ax.axvline(ref_col - 0.5, color="#111827", linewidth=1.2)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
    ax.set_xlabel("Genome", fontsize=9)
    ax.set_ylabel("Family", fontsize=9)
    fig.tight_layout()
    return fig


def gene_counts_figure(summary: pd.DataFrame | None, *,
                       pooled_genes: int | None = None,
                       focus_gene: str | None = None, width: float = 10.0):
    """窗口内每样本 SV 数。三种用法共用同一张函数：

      · 全部基因汇总：`summary` 不带 Gene 列、`pooled_genes` = 基因数
      · 按基因分面  ：`summary` 带 Gene 列（多基因）
      · 单基因      ：`summary` 只剩该基因
    """
    if summary is None or len(summary) == 0:
        return empty_figure("No SV in this window", width, 3.0)
    fig = viz_genome.plot_gene_counts(summary, pooled_genes, width=width)
    if focus_gene and fig.axes:
        fig.axes[0].set_title(str(focus_gene), loc="left", fontsize=10,
                              color="#334155", pad=4)
    return fig


def gene_heatmap_figure(summary: pd.DataFrame | None, *,
                        types: Sequence[str] | None = None,
                        max_genes: int = 60, max_samples: int = 40,
                        width: float = 10.0):
    """基因 × 基因组 计数热图（在线版「Gene × genome heatmap」）。

    格子里的数字就是计数，颜色按 log10(N+1) —— 一屏能看很多基因，
    比十几个分面图更省地方；行/列都有上限，超出在副标题里写明省略了多少。
    """
    if summary is None or len(summary) == 0:
        return empty_figure("No SV in this window", width, 3.2)
    d = pd.DataFrame(summary).copy()
    if "Gene" not in d.columns or "sample" not in d.columns:
        return empty_figure("Missing Gene/Sample columns", width, 3.2)
    d["n"] = pd.to_numeric(d["n"], errors="coerce").fillna(0.0)
    if types:
        keep = {str(t) for t in types}
        d = d[d["type"].astype(str).isin(keep)]
    if d.empty:
        return empty_figure("No SV of the selected types", width, 3.2)

    genes_all = [str(g) for g in pd.unique(d["Gene"].astype(str))]
    genes = genes_all[:max_genes]
    d = d[d["Gene"].astype(str).isin(genes)]
    grid = (d.pivot_table(index="Gene", columns="sample", values="n",
                          aggfunc="sum", fill_value=0)
            .reindex(index=genes))
    samples = [str(s) for s in grid.columns][:max_samples]
    grid = grid[samples]

    plt = require_pyplot()
    from matplotlib.colors import LinearSegmentedColormap

    h = max(2.6, 0.32 * len(grid) + 1.5)
    fig, ax = plt.subplots(figsize=(width, h))
    cmap = LinearSegmentedColormap.from_list("pv_heat", ["#F4F8FC", "#1A5276"])
    vals = np.log10(grid.to_numpy(dtype=float) + 1.0)
    im = ax.imshow(vals, aspect="auto", cmap=cmap)
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(grid)))
    ax.set_yticklabels([str(g) for g in grid.index], fontsize=8)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            v = float(grid.iat[i, j])
            if v:
                ax.text(j, i, f"{int(v)}", ha="center", va="center", fontsize=6.5,
                        color="#FFFFFF" if vals[i, j] > 0.62 * (vals.max() or 1) else "#1f2937")
    ax.set_xlabel("Sample", fontsize=9, color="#4b5563")
    ax.set_ylabel("Gene", fontsize=9, color="#4b5563")
    ax.tick_params(colors="#6b7280", length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
    cb.set_label("log10(N+1)", color="#475569", fontsize=8)
    cb.ax.tick_params(labelsize=7, colors="#6b7280")
    cb.outline.set_visible(False)
    sub = None
    if len(genes_all) > len(genes) or grid.shape[1] < d["sample"].nunique():
        sub = (f"showing {len(genes)} of {len(genes_all)} genes "
               f"and {grid.shape[1]} of {d['sample'].nunique()} samples")
    ax.set_title("SV counts per gene and sample", fontsize=11, color="#1f2937",
                 pad=16 if sub else 8)
    if sub:
        # 副标题单独画：set_title 调两次会互相覆盖（第一次的标题直接消失）
        ax.text(0.0, 1.01, sub, transform=ax.transAxes, fontsize=8,
                color="#6b7280", ha="left", va="bottom")
    fig.tight_layout()
    return fig


def gene_insdel_figure(data: dict | None, *, len_min: float = 50.0,
                       order_by: str = "n", only_event: bool = False,
                       width: float = 10.0):
    """INS/DEL 真实比例轨道（逐基因视图第三个页签）。"""
    if not data:
        return empty_figure("No INS / DEL event", width, 3.0)
    return viz_genome.plot_insdel_track(data, order_by=order_by,
                                        only_event=only_event, len_min=len_min,
                                        width=width)


# =============================================================================
# 空图（供界面在「还没跑」时用）
# =============================================================================
def placeholder_figure(message: str = "No data", *, width: float = 8.0,
                       height: float = 3.6):
    return empty_figure(message, width, height)

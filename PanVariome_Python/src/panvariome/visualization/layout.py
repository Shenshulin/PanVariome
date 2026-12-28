"""绘图版式与配色：主题、刻度、分面预算、标签防重叠。

R 源
----
* `R/syri_plot.R`：`SYRI_FONT` / `SYRI_CLASS_COLORS` / `.syri_type_palette` /
  `.syri_theme()` / `syri_chr_levels()` / `.syri_empty()`
* `R/gb_plot.R`：`.gb_sample_order()` / `.gb_fmt_num()` / `.gb_nice_len()` /
  `.gb_pick_labels()`
* `R/gb_util.R`：`GB_FACET_*` / `GB_MATRIX_*` / `gb_facet_height()` / `gb_facet_pick()`

本模块只做「版式与标量计算」，不读数据库、不画图，因此全部可单测、可与 R 版
逐值比对（`tests/golden/plot_*.json`）。真正的图形在 `genome.py` / `heatmap.py`。

关于排序口径（与 R 版逐值对齐的关键）
------------------------------------
R 的 `sort()` / `order()` 走 locale 排序规则，在中文/英文 locale 下**大小写不敏感**；
Python 的 `sorted()` 是码位序（`"ZY821" < "ganganF73"`），两者不同。P4 已在
`sv.query.sort_sample_names()` 里用 `(s.lower(), s)` 复刻了前者，这里沿用同一把
键，保证「矩阵图的横轴」与「其它图的横轴」用的是同一套样本顺序。
`chr_levels()` 另当别论：染色体名大小写形态一致，两种规则结果相同，直接用码位序。
"""

from __future__ import annotations

import math
from typing import Iterable, Sequence

import numpy as np

from panvariome.sv.filter import (
    FACET_MAX_GENES,
    FACET_MAX_PX,
    FACET_MIN_PX,
    MATRIX_MAX_ROWS,
    MATRIX_ROW_PX,
    UNPLACED,
)

# =============================================================================
# 字体与配色（R/syri_plot.R）
# =============================================================================

#: 图内所有文字：R 版统一 Arial（`SYRI_FONT`），缺失时由 matplotlib 回落
FONT_FAMILY: str = "Arial"

#: 主题色板：标题 / 副标题 / 轴标题 / 轴文字 / 网格 / 分面条
COLOR_TITLE: str = "#16202E"
COLOR_SUBTITLE: str = "#64748B"
COLOR_AXIS_TITLE: str = "#475569"
COLOR_AXIS_TEXT: str = "#475569"
COLOR_GRID: str = "#E7EDF4"
COLOR_STRIP_BG: str = "#F1F5FA"
COLOR_STRIP_TEXT: str = "#334155"
COLOR_EMPTY_TEXT: str = "#94A3B8"

#: 四大类配色（`SYRI_CLASS_COLORS`）
CLASS_COLORS: dict[str, str] = {
    "SR": "#C0392B",
    "AL": "#E67E22",
    "ShV": "#2471A3",
    "NOTAL": "#7F8C8D",
    "其他": "#BDC3C7",
}

#: 大类 -> 图上英文标签（`SYRI_CLASS_LABELS_EN`）
CLASS_LABELS_EN: dict[str, str] = {
    "SR": "SR", "AL": "AL", "ShV": "ShV", "NOTAL": "NOTAL", "其他": "Other",
}

#: 六类基因区域 -> 图上英文标签（`SYRI_REGION_LABELS_EN`）
REGION_LABELS_EN: dict[str, str] = {
    "CDS": "CDS",
    "5'UTR": "5' UTR",
    "3'UTR": "3' UTR",
    "内含子": "Intron",
    "启动子": "Promoter",
    "基因间": "Intergenic",
}

#: 基因窗口查询的五类区域配色（`GB_REGION_COLORS`，query.R）
GB_REGION_COLORS: dict[str, str] = {
    "CDS": "#1F618D",
    "5' UTR": "#5499C7",
    "3' UTR": "#85C1E9",
    "Intron": "#A9CCE3",
    "Flank": "#BDC3C7",
}

#: 注释区域六类配色（`SYRI_REGION_COLORS`，syri_gff.R）
SYRI_REGION_COLORS: dict[str, str] = {
    "CDS": "#1F618D",
    "5'UTR": "#5499C7",
    "3'UTR": "#85C1E9",
    "内含子": "#A9CCE3",
    "启动子": "#C0392B",
    "基因间": "#BDC3C7",
}

#: 类型配色的分色系顺序（`.syri_type_palette` 的构造输入）
_CLASS_COLOR_RAMPS: dict[str, tuple[str, ...]] = {
    "SR": ("#7B241C", "#A93226", "#C0392B", "#E74C3C", "#EC7063", "#F1948A", "#F5B7B1"),
    "AL": ("#7E5109", "#B9770E", "#D68910", "#F39C12", "#F5B041", "#F8C471"),
    "ShV": ("#154360", "#1A5276", "#1F618D", "#2471A3", "#2E86C1", "#5499C7"),
    "NOTAL": ("#5D6D7E",),
}


def _build_type_palette() -> dict[str, str]:
    """按「大类分色系、组内按明度」铺满 20 类（R 的 `rep(..., length.out=n)`）。"""
    from panvariome.sv.filter import SYRI_AL, SYRI_SHV, SYRI_SR

    out: dict[str, str] = {}
    for name, types in (("SR", SYRI_SR), ("AL", SYRI_AL), ("ShV", SYRI_SHV)):
        ramp = _CLASS_COLOR_RAMPS[name]
        for i, t in enumerate(types):
            out[t] = ramp[i % len(ramp)]
    out["NOTAL"] = _CLASS_COLOR_RAMPS["NOTAL"][0]
    out["其他"] = "#BDC3C7"
    return out


#: 20 类 SV 的固定配色
TYPE_PALETTE: dict[str, str] = _build_type_palette()


def type_colors(types: Iterable[str]) -> dict[str, str]:
    """只保留调色板里有的类型（R 的 `.syri_type_scale()` 语义）。"""
    wanted = [str(t) for t in types]
    return {t: TYPE_PALETTE[t] for t in wanted if t in TYPE_PALETTE}


# =============================================================================
# 标量格式化（.gb_fmt_num / .gb_nice_len）
# =============================================================================

def fmt_num(x: object) -> str:
    """千分位整数文本，对应 R 的 `format(x, big.mark=",", trim=TRUE)`。

    R 的 `format()` 默认取 **7 位有效数字**，所以 `1234.5` → `"1,234.5"`、
    `1234567.891` → `"1,234,568"`。整数值不带小数点（`trim=TRUE` 去掉补零）。
    """
    try:
        v = float(x)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return str(x)
    if not math.isfinite(v):
        return str(x)
    if v == int(v):
        return f"{int(v):,}"
    # R 的 format() 默认 7 位有效数字，round() 同为「四舍六入五成双」
    try:
        exp = math.floor(math.log10(abs(v)))
    except ValueError:  # v == 0
        return "0"
    nd = max(0, 6 - exp)
    rounded = round(v, nd)
    if rounded == int(rounded):
        return f"{int(rounded):,}"
    return f"{rounded:,}"


def nice_len(target: float) -> float:
    """1/2/5 × 10^k 中不超过 target 的最大值（比例尺长度取好看的整数）。"""
    if not math.isfinite(target) or target <= 0:
        return 1.0
    e = 10.0 ** math.floor(math.log10(target))
    for m in (5, 2, 1):
        if m * e <= target:
            return float(m * e)
    return float(e)


# =============================================================================
# 单行标签防重叠（.gb_pick_labels）
# =============================================================================

def pick_labels(cx: Sequence[float], w: Sequence[float], prio: Sequence[float]) -> np.ndarray:
    """一行内只保留互不重叠的标签：prio 大的先占位，与已占区间相交的放弃。

    R 版用 `order(-prio)`（稳定排序），所以同优先级按传入顺序先到先得。
    返回与输入等长的布尔数组。
    """
    cx_a = np.asarray(cx, dtype=float)
    w_a = np.asarray(w, dtype=float)
    p_a = np.asarray(prio, dtype=float)
    n = cx_a.size
    keep = np.zeros(n, dtype=bool)
    if n == 0:
        return keep
    lo = cx_a - w_a / 2.0
    hi = cx_a + w_a / 2.0
    # 稳定降序：同 prio 时保持原下标顺序（等价 R 的 order(-prio)）
    order = sorted(range(n), key=lambda i: (-p_a[i], i))
    k_lo: list[float] = []
    k_hi: list[float] = []
    for i in order:
        if k_lo:
            lo_a = np.asarray(k_lo)
            hi_a = np.asarray(k_hi)
            if np.any((lo[i] <= hi_a) & (hi[i] >= lo_a)):
                continue
        k_lo.append(float(lo[i]))
        k_hi.append(float(hi[i]))
        keep[i] = True
    return keep


# =============================================================================
# 分面预算（GB_FACET_* / gb_facet_height / gb_facet_pick）
# =============================================================================

def facet_height(
    n: object,
    per: int = FACET_MIN_PX,
    pad: int = 90,
    min_px: int = 320,
) -> int:
    """n 个分面各 per 像素 + 轴/标题开销 pad，夹在 [min_px, FACET_MAX_PX] 之间。

    旧版算法是「总高度封顶再均分」，分面一多每个分面只剩几十像素、柱子看不见；
    这里反过来先定每面最少多少像素，超上限就不画（`facet_pick` 负责截断）。
    """
    try:
        n_i = int(n)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        n_i = 1
    if n_i < 1:
        n_i = 1
    return int(min(FACET_MAX_PX, max(int(min_px), n_i * int(per) + int(pad))))


def facet_pick(
    genes: Iterable[str],
    max_genes: int = FACET_MAX_GENES,
    sizes: Sequence[float] | None = None,
    max_total: float | None = None,
) -> dict[str, object]:
    """挑要分面的基因：保持传入顺序（= 用户输入顺序），不重排。

    返回 `dict(genes, n_all, n_show, dropped, budget_hit)`。
    `sizes` 是每个基因的规模（矩阵图传 SV 簇数），`max_total` 是总规模预算；
    累加超过预算就停在前一个基因（至少保留 1 个，否则图上什么都没有）。
    """
    g = [str(x) for x in genes]
    seen: set[str] = set()
    uniq: list[str] = []
    for x in g:
        if x and x not in seen:
            seen.add(x)
            uniq.append(x)
    n_all = len(uniq)
    if n_all == 0:
        return {"genes": [], "n_all": 0, "n_show": 0, "dropped": 0, "budget_hit": False}

    keep = min(n_all, max(1, int(max_genes)))
    budget_hit = False
    if max_total is not None and sizes is not None and len(sizes) == n_all:
        cum = np.cumsum(np.asarray(sizes, dtype=float))[:keep]
        over = np.nonzero(cum > float(max_total))[0]
        if over.size:
            keep = max(1, min(keep, int(over[0])))  # over[0]-1 (0-based) + 1
            budget_hit = True
    return {
        "genes": uniq[:keep],
        "n_all": n_all,
        "n_show": keep,
        "dropped": n_all - keep,
        "budget_hit": budget_hit,
    }


# =============================================================================
# 排序（syri_chr_levels / .gb_sample_order）
# =============================================================================

def chr_levels(values: Iterable[object]) -> list[str]:
    """染色体的自然顺序：常规染色体按码位序，未比对区（`UNPLACED`）放最后。"""
    uniq: list[str] = []
    seen: set[str] = set()
    for v in values:
        if v is None:
            continue
        s = str(v)
        if s == "" or s == "nan":
            continue
        if s not in seen:
            seen.add(s)
            uniq.append(s)
    normal = sorted(x for x in uniq if x != UNPLACED)
    return normal + [x for x in uniq if x == UNPLACED]


def sample_key(name: str) -> tuple[str, str]:
    """样本排序键：大小写不敏感，再按原串兜底（= R 在 en_US/CJK locale 下的 sort）。"""
    return (name.lower(), name)


def sample_order(counts: dict[str, float] | Sequence[tuple[str, float]], by: str = "n") -> list[str]:
    """按「各自 SV 总数降序」排样本，让图从多到少排列（`.gb_sample_order`）。

    `counts` 接受 `{sample: 总数}` 或 `[(sample, 总数), ...]`。R 版是
    `d[, .(t = sum(get(by_col))), by = sample][order(-t)]` —— **只按总数排**，
    同数时保持表里首次出现的顺序（data.table 的 order 是稳定的）。这里同样是
    稳定排序，所以同数顺序取决于传入顺序，与 R 一致；需要一个确定的次键时用
    `sorted(..., key=lambda s: (-n[s], sample_key(s)))`。
    """
    items = list(counts.items()) if isinstance(counts, dict) else list(counts)
    pairs = [(str(s), float(v)) for s, v in items]
    pairs.sort(key=lambda p: -p[1])  # 稳定：同数保持传入顺序
    return [s for s, _ in pairs]


# =============================================================================
# matplotlib 主题与空状态
# =============================================================================

#: R 版 `.syri_theme(base_size = 13)` 的默认字号
BASE_SIZE: int = 13


def require_pyplot():
    """惰性导入 pyplot：没装 matplotlib 时给一句能看懂的话，而不是 ImportError。"""
    try:
        import matplotlib
        matplotlib.use("Agg", force=False)
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:  # pragma: no cover - 取决于环境
        raise RuntimeError(
            "绘图需要 matplotlib（pip install \"panvariome[plot]\"）"
        ) from exc
    return plt


def apply_theme(ax, base_size: int = BASE_SIZE, rotate_x: float | None = 45.0) -> None:
    """复刻 `.syri_theme()`：极浅网格、左对齐粗标题、45° 轴标签。"""
    from matplotlib.ticker import NullLocator

    ax.set_facecolor("white")
    ax.grid(True, axis="both", which="major", color=COLOR_GRID, linewidth=0.3)
    ax.set_axisbelow(True)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(COLOR_GRID)
    ax.tick_params(colors=COLOR_AXIS_TEXT, labelsize=base_size - 2, length=3, width=0.6)
    if rotate_x is not None:
        for lab in ax.get_xticklabels():
            lab.set_rotation(rotate_x)
            lab.set_horizontalalignment("right")
            # anchor 模式：绕锚点（右上角）旋转，标签才不会越出画布被裁掉
            lab.set_rotation_mode("anchor")
            lab.set_verticalalignment("top")
    ax.title.set_color(COLOR_TITLE)
    ax.title.set_fontsize(base_size + 1)
    ax.title.set_fontweight("bold")
    ax.xaxis.label.set_color(COLOR_AXIS_TITLE)
    ax.yaxis.label.set_color(COLOR_AXIS_TITLE)
    ax.xaxis.label.set_size(base_size - 2)
    ax.yaxis.label.set_size(base_size - 2)


def fig_title(fig, title: str, subtitle: str | None = None, base_size: int = BASE_SIZE) -> None:
    """标题 + 副标题：左对齐，副标题压到标题下方（`plot.title.position = "plot"`）。"""
    fig.text(0.012, 0.975, title, ha="left", va="top", fontsize=base_size + 1,
             fontweight="bold", color=COLOR_TITLE)
    if subtitle:
        fig.text(0.012, 0.975 - (base_size + 3) / 300.0, subtitle, ha="left", va="top",
                 fontsize=base_size - 2, color=COLOR_SUBTITLE)


def empty_figure(msg: str = "No data", width: float = 10.0, height: float = 6.0):
    """没有数据时的占位图：对称坐标系 + 居中灰字（`.syri_empty`）。"""
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.text(0, 0, msg, ha="center", va="center", fontsize=15, color=COLOR_EMPTY_TEXT)
    ax.axis("off")
    return fig


def new_figure(
    width: float = 10.0,
    height: float = 6.0,
    *,
    title: str | None = None,
    subtitle: str | None = None,
    base_size: int = BASE_SIZE,
):
    """建一个套好主题的画布与坐标轴，返回 `(fig, ax)`。"""
    plt = require_pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    apply_theme(ax, base_size=base_size)
    if title:
        fig_title(fig, title, subtitle, base_size=base_size)
    # 给标题留白，同时避免 45° 轴标签被裁掉
    fig.subplots_adjust(left=0.085, right=0.985, top=0.86 if title else 0.96, bottom=0.20)
    return fig, ax


__all__ = [
    "FONT_FAMILY", "BASE_SIZE",
    "COLOR_TITLE", "COLOR_SUBTITLE", "COLOR_AXIS_TITLE", "COLOR_AXIS_TEXT",
    "COLOR_GRID", "COLOR_STRIP_BG", "COLOR_STRIP_TEXT", "COLOR_EMPTY_TEXT",
    "CLASS_COLORS", "CLASS_LABELS_EN", "REGION_LABELS_EN",
    "GB_REGION_COLORS", "SYRI_REGION_COLORS", "TYPE_PALETTE", "type_colors",
    "FACET_MIN_PX", "FACET_MAX_GENES", "FACET_MAX_PX", "MATRIX_ROW_PX", "MATRIX_MAX_ROWS",
    "fmt_num", "nice_len", "pick_labels", "facet_height", "facet_pick",
    "chr_levels", "sample_key", "sample_order",
    "require_pyplot", "apply_theme", "fig_title", "empty_figure", "new_figure",
]

"""长度核密度：数据与图分开算。

R 源：`R/syri_plot.R::syri_length_density_data()` / `syri_plot_density_from_data()` /
`syri_plot_length_density()`。

为什么把「数据」和「图」拆开
----------------------------
R 版把同一份 `res` 既喂给密度曲线、也喂给「可视化数据表」页，保证表里的数字和
图上画出来的完全一致。这里沿用：`length_density_data()` 只算数据，
`plot_density()` 只画图，CLI 的 `--csv` 导的就是同一份 `data`。

与 R 版的一处已知差异（已记入 `docs/DECISIONS.md`）
----------------------------------------------------
`stats::density()` 默认 `binned = TRUE`，用 FFT 在等距网格上做近似卷积；这里用
**直接核对求和**（高斯核、同样的 `bw.nrd0` 带宽、同样的 ±3 bw 网格、512 点）。
两者在尾部相差 <1e-3 相对误差，黄金测试按相对容差比，不按 md5 比。
"""

from __future__ import annotations

import math
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from panvariome.visualization.layout import (
    TYPE_PALETTE,
    apply_theme,
    empty_figure,
    fig_title,
    fmt_num,
    require_pyplot,
)

#: R 的 `density(n = 512)`
DENSITY_N: int = 512

#: R 的 `density(cut = 3)`：网格两端各外扩 3 个带宽
DENSITY_CUT: float = 3.0

#: `bw.nrd0` 里 IQR 转标准差的常数。R 源码写的是 **1.34**（近似 2*qnorm(0.75)=1.349，
#: 但确实用的 1.34）；这里必须跟着用 1.34，否则 IQR 起作用时带宽差 0.7%，
#: 曲线整体高度会跟着偏 0.7%（实测过的真实差异）。
IQR_TO_SD: float = 1.34


def bw_nrd0(x: np.ndarray) -> float:
    """R 的 `stats::bw.nrd0()`：`0.9 * min(sd, IQR/1.349) * n^(-1/5)`。"""
    x = np.asarray(x, dtype=float)
    n = x.size
    if n < 2:
        return 0.0
    sd = float(np.std(x, ddof=1))
    q = np.quantile(x, [0.25, 0.75])
    iqr = float(q[1] - q[0])
    lo = min(sd, iqr / IQR_TO_SD)
    if lo <= 0:
        lo = sd if sd > 0 else abs(float(x[0])) or 1.0
    return 0.9 * lo * n ** (-0.2)


def kde_gaussian(
    x: Sequence[float],
    *,
    n: int = DENSITY_N,
    adjust: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """高斯核密度估计，网格与带宽口径对齐 R 的 `density()`。"""
    x = np.asarray(x, dtype=float)
    bw = bw_nrd0(x) * float(adjust)
    if x.size < 2 or bw <= 0:
        return np.array([]), np.array([])
    lo = float(x.min()) - DENSITY_CUT * bw
    hi = float(x.max()) + DENSITY_CUT * bw
    grid = np.linspace(lo, hi, int(n))
    # 直接核对求和；分块避免 (512 × n) 的大矩阵
    dens = np.zeros_like(grid)
    norm = 1.0 / (x.size * bw * math.sqrt(2.0 * math.pi))
    for i in range(0, x.size, 4096):
        chunk = x[i:i + 4096]
        z = (grid[:, None] - chunk[None, :]) / bw
        dens += np.exp(-0.5 * z * z).sum(axis=1)
    return grid, dens * norm


def length_density_data(
    len_by_file: Mapping[str, Mapping[str, Sequence[float]]] | None,
    types: Sequence[str],
    *,
    adjust: float = 1.0,
    lo: float = 1.0,
    hi: float = math.inf,
    n: int = DENSITY_N,
) -> dict[str, object]:
    """按「样本 × 类型」逐个估密度，返回 `dict(data, n_by_type, skipped, msg)`。

    `data` 四列：`Sample` / `Type` / `Len`(bp) / `Dens`；没有可用数据时为 `None`。
    长度跨 1 bp ~ 上百 Mb（8 个数量级），所以密度在 log10(长度) 域上估计，
    x 轴仍以 bp 显示，y 轴量纲是「每 log10(bp)」，曲线下面积为 1。
    """
    empty = {"data": None, "n_by_type": {}, "skipped": [], "msg": ""}
    if not len_by_file:
        return {**empty, "msg": "No data scanned yet"}
    if not types:
        return {**empty, "msg": "Select at least one SV type"}

    lo_f = float(lo) if lo is not None else 1.0
    hi_f = float(hi) if hi is not None else math.inf
    rows: list[pd.DataFrame] = []
    skipped: list[str] = []

    for sample, per in len_by_file.items():
        if not per:
            continue
        for t in types:
            v = per.get(t)
            if v is None or len(v) == 0:
                skipped.append(f"{sample}/{t}")
                continue
            arr = np.asarray(v, dtype=float)
            arr = arr[arr >= lo_f]
            arr = arr[arr <= hi_f]
            if arr.size < 2:
                skipped.append(f"{sample}/{t}")
                continue
            lv = np.log10(arr)
            lv = lv[np.isfinite(lv)]
            if lv.size < 2 or float(np.std(lv, ddof=1)) == 0.0:
                skipped.append(f"{sample}/{t}")
                continue
            grid, dens = kde_gaussian(lv, n=n, adjust=adjust)
            if grid.size == 0:
                skipped.append(f"{sample}/{t}")
                continue
            rows.append(pd.DataFrame({
                "Sample": str(sample),
                "Type": str(t),
                "Len": np.power(10.0, grid),
                "Dens": dens,
            }))

    if not rows:
        return {**empty, "skipped": skipped,
                "msg": "Not enough variants in the selected length range to estimate a density"}

    n_by_type: dict[str, int] = {}
    for t in types:
        total = 0
        for per in len_by_file.values():
            v = per.get(t) if per else None
            if v is None or len(v) == 0:
                continue
            arr = np.asarray(v, dtype=float)
            total += int(((arr >= lo_f) & (arr <= hi_f)).sum())
        n_by_type[str(t)] = total

    return {
        "data": pd.concat(rows, ignore_index=True),
        "n_by_type": n_by_type,
        "skipped": skipped,
        "msg": "",
    }


def plot_density(
    res: Mapping[str, object] | None,
    *,
    facet: bool = False,
    fill_area: bool = False,
    extra_sub: str | None = None,
    width: float = 10.0,
    height: float = 6.0,
):
    """从算好的密度数据画曲线（`syri_plot_density_from_data`）。"""
    if res is None or res.get("data") is None:
        msg = "No data" if res is None else str(res.get("msg") or "No data")
        return empty_figure(msg, width, height)
    d: pd.DataFrame = res["data"]  # type: ignore[assignment]
    n_by_type: dict[str, int] = dict(res.get("n_by_type") or {})  # type: ignore[arg-type]
    skipped = list(res.get("skipped") or [])  # type: ignore[arg-type]

    keep_types = [str(t) for t in pd.unique(d["Type"].astype(str))]
    plt = require_pyplot()

    # R 的 `facet_wrap(~Sample, scales="free_y")`：多文件时每个 Sample 一个子图，
    # y 轴各自独立。早期版本 facet=True 只改了图例文字、没真正分面 —— 这是
    # P6 遗留的「三处只做一半的分支」之一，这里补齐。facet=False 的路径逐字不变。
    #
    # 排法是 facet_wrap 的 `ncol = ceil(sqrt(n))`（最多 4 列）：以前按一列往下排，
    # 15 个样本就是 39 英寸高，在窗口里根本没法看 —— 而在线版是网格排的。
    facet_samples = ([str(s) for s in pd.unique(d["Sample"].astype(str))]
                     if facet else [])
    n_panel = len(facet_samples) if len(facet_samples) > 1 else 1
    ncol = 1 if n_panel <= 1 else max(1, min(4, math.ceil(math.sqrt(n_panel))))
    nrow = max(1, math.ceil(n_panel / ncol))
    per_row = 2.6 if n_panel <= 1 else 2.3
    fig, axes = plt.subplots(
        nrow, ncol, figsize=(width, max(height, per_row * nrow)), squeeze=False)
    ax_list = [axes[r][c] for r in range(nrow) for c in range(ncol)]
    groups = ([(s, ax_list[k]) for k, s in enumerate(facet_samples)]
              if n_panel > 1 else [(None, ax_list[0])])

    # 分面时把 x 范围收在数据本身的范围上（见下方 set_xlim 的说明）
    _lens = pd.to_numeric(d["Len"], errors="coerce").dropna()
    _lens = _lens[_lens > 0]
    lo_x = float(_lens.min()) * 0.8 if len(_lens) else 1.0
    hi_x = float(_lens.max()) * 1.25 if len(_lens) else 1e9

    for sample, ax in groups:
        for t in keep_types:
            sub_t = d[d["Type"].astype(str) == t]
            if sample is not None:
                sub_t = sub_t[sub_t["Sample"].astype(str) == sample]
            color = TYPE_PALETTE.get(t, "#7F8C8D")
            label = t if facet else f"{t} (n={fmt_num(n_by_type.get(t, 0))})"
            # 一条曲线 = 一个 样本×类型。按 Type 直接连会把 15 个样本的点顺序串起来，
            # 画面上表现为在 10 bp 附近来回抖动的锯齿（R 版多文件时同样如此）。
            first = True
            for _sample, sub in sub_t.groupby("Sample", sort=False):
                sub = sub.sort_values("Len", kind="mergesort")
                if fill_area:
                    ax.fill_between(sub["Len"], sub["Dens"], color=color,
                                    alpha=0.10, linewidth=0)
                ax.plot(sub["Len"], sub["Dens"], color=color, linewidth=1.1,
                        label=label if first else None)
                first = False
        ax.set_xscale("log")
        # 先套主题再改刻度：`apply_theme()` 会把 labelsize 统一设成 base_size-2，
        # 放在后面才设置的分面小字号会被它盖掉。
        apply_theme(ax, rotate_x=0)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: fmt_num(v)))
        if n_panel <= 1:
            ax.set_xlabel("Variant length on the reference (bp, log10 scale)")
            ax.set_ylabel("Density (integrates to 1 over log10 length)")
        else:
            # 子图只有两三英寸宽，8 个数量级的刻度逐位标会糊成一片：
            # 固定按「每两个数量级一个」标，并把范围收在数据本身的范围上
            # （matplotlib 默认会往两边各多留一个数量级，标签就白占了地方）。
            ax.set_xticks([10.0 ** e for e in range(0, 10, 3)])
            ax.set_xlim(lo_x, hi_x)
            ax.tick_params(labelsize=7)
        if sample is not None:
            ax.set_title(sample, loc="left", fontsize=10, color="#334155",
                         fontweight="bold", pad=3)

    for ax in ax_list[n_panel:]:  # 16 格放 15 个样本，多出来的那一格藏掉
        ax.set_visible(False)

    sub_txt = "Kernel density on log10(length); area under each curve normalised to 1"
    if extra_sub:
        sub_txt += f"; {extra_sub}"
    if skipped:
        sub_txt += f"; {len(skipped)} type/sample combination(s) skipped"
    fig_title(fig, "Length density of selected SV types", sub_txt)
    handles, labels = ax_list[0].get_legend_handles_labels()
    if handles and n_panel > 1:
        # 分面时图例统一放到图的右侧（在线版相同）：子图里塞图例会压住曲线
        if ax_list[0].get_legend() is not None:
            ax_list[0].get_legend().remove()
        fig.legend(handles, labels, title="SV type", loc="center left",
                   bbox_to_anchor=(0.85, 0.5), frameon=False, fontsize=9,
                   title_fontsize=10)
        fig.supxlabel("Variant length on the reference (bp, log10 scale)",
                      fontsize=9, color="#4b5563", y=0.012)
        fig.supylabel("Density (integrates to 1 over log10 length)",
                      fontsize=9, color="#4b5563", x=0.012)
        fig.subplots_adjust(left=0.065, right=0.85, top=0.855, bottom=0.075,
                            hspace=0.62, wspace=0.26)
    else:
        ax_list[0].legend(title="SV type", frameon=False, fontsize=9, title_fontsize=10)
        fig.subplots_adjust(left=0.10, right=0.98, top=0.86, bottom=0.16, hspace=0.35)
    return fig


__all__ = [
    "DENSITY_N", "DENSITY_CUT", "IQR_TO_SD",
    "bw_nrd0", "kde_gaussian", "length_density_data", "plot_density",
]

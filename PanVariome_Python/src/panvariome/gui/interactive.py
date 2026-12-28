"""交互式图（Plotly）：把 GUI 已算好的聚合结果变成可 hover / 缩放的图。

设计约定（与 `charts.py` 对称，但**不 import Qt**）：

* **不重新实现算法**。每个 builder 只把页面已经持有的 DataFrame / dict 换成
  plotly trace；KDE、泳道排序、矩阵裁剪仍走 `visualization/` 里的同一套函数，
  所以「图背后每个看得见的数字」与静态图、与 R 版完全一致。
* **不把原始 SV 行塞进 HTML**。输入都是扫描/查询已聚合好的表，最大的一张
  （长度密度）也只是每样本每类型 6000 个抽样点。
* **plotly.js 内联**，`to_html()` 出来的是单文件，断网也能打开。
* 画布文字一律英文（沿用项目里 matplotlib 侧的老约定，浏览器字体虽支持中文，
  但与静态图和在线版保持一致）。

建不出的图（例如结构投影）会退回「把 matplotlib 静态图嵌进 plotly 画布」，
至少仍能在浏览器里缩放平移，不会让按钮点了没反应。
"""

from __future__ import annotations

import base64
import html as _html
import tempfile
import time
import webbrowser
from pathlib import Path
from typing import Any, Callable, Mapping

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio

from panvariome.visualization.layout import TYPE_PALETTE

ACCENT = "#2563eb"
CLASS_COLORS = {
    "SR": "#1f77b4", "AL": "#2ca02c", "ShV": "#d97706", "NOTAL": "#94a3b8",
    "n_SR": "#1f77b4", "n_AL": "#2ca02c", "n_ShV": "#d97706", "n_NOTAL": "#94a3b8",
}

# 与 charts.py / 在线版一致的图题（英文，进画布）
T_SAMPLE_CLASS = "Total SV records per sample"
T_CHR_HEAT = "SV density: sample x chromosome"
T_LEN_BOX = "SV length distribution per sample (non-SNP)"
T_SHARING = "SV sharing across samples"
T_TYPE_STACK = "SV type composition"
T_DENSITY = "Length density of selected SV types"
T_GENE_COUNTS = "SVs overlapping the gene window, per sample"
T_GENE_HEAT = "SV counts per gene and sample"
T_INSDEL = "INS / DEL track"


# ---------------------------------------------------------------------------
# 小工具
# ---------------------------------------------------------------------------
def _df(data: Any, *keys: str) -> pd.DataFrame | None:
    """从调用方给的数据里取出 DataFrame：裸表或 ``{"df": ...}`` 都接受。"""
    if data is None:
        return None
    if isinstance(data, pd.DataFrame):
        return data if len(data) else None
    if isinstance(data, Mapping):
        for k in (keys or ("df", "data", "rows", "summary", "hist", "frame")):
            v = data.get(k)
            if isinstance(v, pd.DataFrame) and len(v):
                return v
    return None


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce").fillna(0.0)


def _col(df: pd.DataFrame, *names: str) -> str | None:
    for n in names:
        if n in df.columns:
            return n
    return None


def _layout(fig: go.Figure, title: str, subtitle: str = "", *,
            x: str = "", y: str = "", barmode: str = "stack",
            height: int | None = None) -> go.Figure:
    text = title + (f"<br><sup>{subtitle}</sup>" if subtitle else "")
    fig.update_layout(
        title=dict(text=text, x=0.02, xanchor="left", font=dict(size=16)),
        template="plotly_white",
        paper_bgcolor="#ffffff", plot_bgcolor="#ffffff",
        font=dict(family="Arial, sans-serif", size=12, color="#1f2937"),
        margin=dict(l=70, r=28, t=82, b=58),
        hovermode="closest", dragmode="zoom", barmode=barmode,
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0, xanchor="left"),
        height=height,
    )
    if x:
        fig.update_xaxes(title=x, gridcolor="#f0f1f3", zerolinecolor="#e5e7eb")
    if y:
        fig.update_yaxes(title=y, gridcolor="#f0f1f3", zerolinecolor="#e5e7eb")
    return fig


def _fmt(v: Any) -> str:
    try:
        return f"{float(v):,.0f}"
    except (TypeError, ValueError):
        return str(v)


# ---------------------------------------------------------------------------
# Builders：看板
# ---------------------------------------------------------------------------
def build_sample_class(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    scol = _col(df, "sample", "Sample")
    if scol is None:
        return None
    fig = go.Figure()
    for key in ("n_SR", "n_AL", "n_ShV", "n_NOTAL"):
        if key not in df.columns:
            continue
        vals = _num(df[key])
        label = key[2:] if key.startswith("n_") else key
        fig.add_bar(
            x=df[scol].astype(str), y=vals, name=label,
            marker_color=CLASS_COLORS.get(key, ACCENT),
            hovertemplate=f"<b>%{{x}}</b><br>{label}: %{{y:,.0f}}<extra></extra>",
        )
    if not fig.data:
        return None
    return _layout(fig, T_SAMPLE_CLASS, "stacked by variant class", y="SV records")


def build_type_stack(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    mode = data.get("mode", "stack") if isinstance(data, Mapping) else "stack"
    scol = _col(df, "Sample", "sample")
    tcol = _col(df, "Type", "type")
    ncol = _col(df, "N", "n")
    if None in (scol, tcol, ncol):
        return None
    d = pd.DataFrame({
        "Sample": df[scol].astype(str), "Type": df[tcol].astype(str),
        "N": _num(df[ncol]),
    })
    keep = data.get("types") if isinstance(data, Mapping) else None
    if keep:
        d = d[d["Type"].isin([str(t) for t in keep])]
    if d.empty:
        return None
    # 与 charts.type_stack_figure 同款：样本按总量降序，类型按首次出现顺序
    order = (d.groupby("Sample")["N"].sum()
               .sort_values(ascending=False, kind="mergesort").index.tolist())
    total = d.groupby("Sample")["N"].transform("sum")
    percent = str(mode) == "percent"
    fig = go.Figure()
    for t in list(pd.unique(d["Type"])):
        sub = d[d["Type"] == t].set_index("Sample").reindex(order).reset_index()
        vals = sub["N"] / total.reindex(order).to_numpy() * 100.0 if percent else sub["N"]
        raw = sub["N"].to_numpy()
        fig.add_bar(
            x=order, y=vals, name=t,
            marker_color=TYPE_PALETTE.get(t, ACCENT),
            customdata=raw,
            hovertemplate=("<b>%{x}</b><br>" + t + ": %{customdata:,.0f}"
                           + (" (%{y:.1f}%)" if percent else "") + "<extra></extra>"),
        )
    mode_s = str(mode)
    barmode = "group" if mode_s == "dodge_log" else "relative"
    sub_txt = ("stacked counts" if mode_s == "stack"
               else "percent of each sample" if percent else "grouped, log scale")
    fig = _layout(fig, T_TYPE_STACK, sub_txt, y="Percent" if percent else "SV records",
                  barmode=barmode)
    if mode_s == "dodge_log":
        fig.update_yaxes(type="log")
    return fig


def build_chr_heatmap(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    ccol = _col(df, "chr", "Chr")
    scol = _col(df, "sample", "Sample")
    ncol = _col(df, "n", "N")
    if None in (ccol, scol, ncol):
        return None
    grid = df.pivot_table(index=ccol, columns=scol, values=ncol,
                          aggfunc="sum", fill_value=0)
    fig = go.Figure(go.Heatmap(
        z=grid.to_numpy(dtype=float), x=[str(s) for s in grid.columns],
        y=[str(c) for c in grid.index], colorscale="Blues",
        colorbar=dict(title="SVs"),
        hovertemplate="<b>%{y}</b> x %{x}<br>SVs: %{z:,.0f}<extra></extra>",
    ))
    return _layout(fig, T_CHR_HEAT, x="Sample", y="Chromosome")


def build_len_box(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    scol = _col(df, "sample", "Sample")
    need = ("p10", "p25", "p50", "p75", "p90")
    if scol is None or any(c not in df.columns for c in need):
        return None
    fig = go.Figure()
    for _, r in df.iterrows():
        name = str(r[scol])
        fig.add_trace(go.Box(
            name=name, x=[name],
            q1=[float(r["p25"])], median=[float(r["p50"])], q3=[float(r["p75"])],
            lowerfence=[float(r["p10"])], upperfence=[float(r["p90"])],
            boxpoints=False, showlegend=False, marker_color=ACCENT,
            hovertemplate=(
                f"<b>{name}</b><br>P10: {_fmt(r['p10'])} bp<br>"
                f"P25: {_fmt(r['p25'])} bp<br>P50: {_fmt(r['p50'])} bp<br>"
                f"P75: {_fmt(r['p75'])} bp<br>P90: {_fmt(r['p90'])} bp"
                "<extra></extra>"),
        ))
    return _layout(fig, T_LEN_BOX, "whiskers = P10 / P90, box = P25 / P50 / P75",
                   y="Length (bp)")


def build_sharing(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None or "n_samples" not in df.columns or "n_distinct" not in df.columns:
        return None
    d = df.dropna(subset=["n_samples", "n_distinct"]).copy()
    if d.empty:
        return None
    fig = go.Figure(go.Bar(
        x=d["n_samples"].astype(int), y=_num(d["n_distinct"]),
        marker_color="#2471A3",
        hovertemplate=("<b>%{x}</b> samples<br>Distinct SVs: %{y:,.0f}"
                       "<extra></extra>"),
    ))
    fig = _layout(fig, T_SHARING,
                  "shared = identical position + length + type across samples",
                  x="Samples sharing an SV", y="Distinct SVs (log10)")
    fig.update_yaxes(type="log")
    return fig


# ---------------------------------------------------------------------------
# Builders：类型统计
# ---------------------------------------------------------------------------
def build_density(data: Any) -> go.Figure | None:
    if not isinstance(data, Mapping):
        return None
    from panvariome.visualization import stats as viz_stats

    samples = data.get("len_samples") or {}
    types = list(data.get("types") or [])
    if not samples or not types:
        return None
    try:
        res = viz_stats.length_density_data(samples, types,
                                            adjust=float(data.get("adjust") or 1.0))
    except Exception:  # noqa: BLE001 - 画不出来就退回静态图
        return None
    d = res.get("data")
    if d is None or len(d) == 0:
        return None
    fig = go.Figure()
    first = set()
    for (sample, t), sub in d.groupby(["Sample", "Type"], sort=False):
        cd = np.stack([
            np.repeat(str(sample), len(sub)), np.repeat(str(t), len(sub)),
        ], axis=-1)
        fig.add_scatter(
            x=sub["Len"].to_numpy(), y=sub["Dens"].to_numpy(),
            mode="lines", name=str(t), legendgroup=str(t),
            showlegend=str(t) not in first,
            line=dict(color=TYPE_PALETTE.get(str(t), ACCENT), width=1.4),
            customdata=cd,
            hovertemplate=("<b>%{customdata[0]}</b> / %{customdata[1]}"
                           "<br>Length: %{x:,.0f} bp<br>Density: %{y:.3f}"
                           "<extra></extra>"),
        )
        first.add(str(t))
    fig = _layout(fig, T_DENSITY,
                  "kernel density on log10(length); area normalised to 1",
                  x="Variant length (bp, log10)", y="Density")
    fig.update_xaxes(type="log")
    return fig


# ---------------------------------------------------------------------------
# Builders：基因查询
# ---------------------------------------------------------------------------
def build_gene_counts(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    scol = _col(df, "sample", "Sample")
    gcol = _col(df, "Gene", "gene")
    ncol = _col(df, "n", "N")
    if None in (scol, ncol):
        return None
    fig = go.Figure()
    if gcol and df[gcol].nunique() > 1:
        top = list(df[gcol].astype(str).value_counts().head(20).index)
        d = df[df[gcol].astype(str).isin(top)]
        for g in top:
            sub = d[d[gcol].astype(str) == g]
            by_s = sub.groupby(sub[scol].astype(str))[ncol].apply(
                lambda s: _num(s).sum())
            fig.add_bar(x=[str(x) for x in by_s.index], y=by_s.to_numpy(),
                        name=g, hovertemplate=(
                            f"<b>%{{x}}</b><br>{g}: %{{y:,.0f}}<extra></extra>"))
        barmode = "stack"
    else:
        by_s = df.groupby(df[scol].astype(str))[ncol].apply(lambda s: _num(s).sum())
        fig.add_bar(x=[str(x) for x in by_s.index], y=by_s.to_numpy(),
                    marker_color=ACCENT, showlegend=False,
                    hovertemplate="<b>%{x}</b><br>SVs: %{y:,.0f}<extra></extra>")
        barmode = "relative"
    return _layout(fig, T_GENE_COUNTS, x="Sample", y="SV records", barmode=barmode)


def build_gene_heatmap(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None or not {"Gene", "sample"}.issubset(df.columns) or "n" not in df.columns:
        return None
    types = data.get("types") if isinstance(data, Mapping) else None
    d = df.copy()
    if types and "type" in d.columns:
        d = d[d["type"].astype(str).isin({str(t) for t in types})]
    if d.empty:
        return None
    grid = (d.pivot_table(index="Gene", columns="sample", values="n",
                          aggfunc="sum", fill_value=0).head(60))
    if grid.empty:
        return None
    vals = grid.to_numpy(dtype=float)
    fig = go.Figure(go.Heatmap(
        z=np.log10(vals + 1.0), x=[str(s) for s in grid.columns],
        y=[str(g) for g in grid.index], colorscale="Blues",
        text=[[_fmt(v) for v in row] for row in vals], texttemplate="%{text}",
        textfont=dict(size=9), colorbar=dict(title="log10(N+1)"),
        hovertemplate=("<b>%{y}</b> x %{x}<br>SVs: %{text}<extra></extra>"),
    ))
    return _layout(fig, T_GENE_HEAT, x="Sample", y="Gene")


def build_gene_region(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    rcol = _col(df, "region", "Region")
    ncol = _col(df, "n", "N")
    if None in (rcol, ncol):
        return None
    d = df.copy()
    d[rcol] = d[rcol].astype(str).map(lambda s: {"5' UTR": "5UTR", "3' UTR": "3UTR"}.get(s, s))
    d = d.sort_values(ncol, ascending=False)
    fig = go.Figure(go.Bar(
        x=d[rcol], y=_num(d[ncol]), marker_color=ACCENT, showlegend=False,
        hovertemplate="<b>%{x}</b><br>SVs: %{y:,.0f}<extra></extra>",
    ))
    return _layout(fig, "SVs by genomic region", x="Region", y="SV records")


def build_insdel(data: Any) -> go.Figure | None:
    if not isinstance(data, Mapping) or not data.get("window"):
        return None
    from panvariome.visualization import genome as viz_genome

    geo = viz_genome.insdel_geometry(
        data, order_by=str(data.get("order_by") or "n"),
        len_min=float(data.get("len_min") or 0.0),
        only_event=bool(data.get("only_event") or False))
    if not geo or geo.get("events") is None or len(geo["events"]) == 0:  # type: ignore[arg-type]
        return None
    ev = geo["events"]  # type: ignore[assignment]
    y_lab = list(geo["y_lab"])  # type: ignore[arg-type]
    fig = go.Figure()
    for _, r in ev.iterrows():
        t = str(r["type"])
        colour = "#dc2626" if t == "DEL" else "#2563eb"
        cd = np.stack([
            np.repeat(str(r["sample"]), 2),
            np.repeat(str(r.get("region", "")), 2),
            np.repeat(float(r["len"]), 2),
        ], axis=-1)
        fig.add_scatter(
            x=[float(r["x1"]), float(r["x2"])], y=[float(r["y"]), float(r["y"])],
            mode="lines" if t == "DEL" else "markers",
            line=dict(color=colour, width=9),
            marker=dict(color=colour, size=9, symbol="line-ew"),
            showlegend=False, customdata=cd,
            hovertemplate=(
                "<b>%{customdata[0]}</b> / " + t
                + "<br>Length: %{customdata[2]:,.0f} bp"
                + "<br>Region: %{customdata[1]}<extra></extra>"),
        )
    ticks = list(range(1, len(y_lab)))
    fig = _layout(fig, T_INSDEL, "true scale; minimum rendered width 1 px",
                  x="Reference position (bp)", y="Sample")
    fig.update_yaxes(tickmode="array", tickvals=ticks,
                     ticktext=[str(x) for x in y_lab[1:]], autorange="reversed")
    return fig


def build_gene_matrix(data: Any) -> go.Figure | None:
    from panvariome.visualization import heatmap as viz_heatmap

    grid_info = viz_heatmap.matrix_grid(data)
    if not grid_info:
        return None
    g = grid_info["grid"]
    if g is None or len(g) == 0:
        return None
    pivot = g.pivot_table(index="label", columns="sample", values="present",
                          aggfunc="max", fill_value=0)
    fig = go.Figure(go.Heatmap(
        z=pivot.to_numpy(dtype=float), x=[str(s) for s in pivot.columns],
        y=[str(i) for i in pivot.index],
        colorscale=[[0, "#F4F8FC"], [1, "#1A5276"]], zmin=0, zmax=1,
        colorbar=dict(title="present", tickvals=[0, 1],
                      ticktext=["absent", "present"]),
        hovertemplate=("<b>%{y}</b> x %{x}<br>%{z:.0f}<extra></extra>"),
    ))
    return _layout(fig, "SV presence / absence matrix", x="Sample", y="SV cluster")


def build_type_totals(data: Any) -> go.Figure | None:
    df = _df(data)
    if df is None:
        return None
    tcol = _col(df, "type", "Type")
    ncol = _col(df, "n", "N")
    if None in (tcol, ncol):
        return None
    agg = (df.groupby(df[tcol].astype(str))[ncol]
             .apply(lambda s: _num(s).sum()).sort_values())
    agg = agg[agg > 0]
    if agg.empty:
        return None
    fig = go.Figure(go.Bar(
        x=agg.to_numpy(), y=[str(i) for i in agg.index], orientation="h",
        marker_color=ACCENT, showlegend=False,
        hovertemplate="<b>%{y}</b><br>SVs: %{x:,.0f}<extra></extra>",
    ))
    fig = _layout(fig, "SV type totals (log scale)", x="SV records (log10)", y="Type")
    fig.update_xaxes(type="log")
    return fig


# ---------------------------------------------------------------------------
# 注册表 / 对外 API
# ---------------------------------------------------------------------------
BUILDERS: dict[str, Callable[[Any], go.Figure | None]] = {
    "sample_class": build_sample_class,
    "sv_composition": build_sample_class,
    "type_comp": build_type_stack,
    "type_stack": build_type_stack,
    "chr_heatmap": build_chr_heatmap,
    "len_box": build_len_box,
    "sharing": build_sharing,
    "len_density": build_density,
    "gene_counts_all": build_gene_counts,
    "gene_counts_focus": build_gene_counts,
    "gene_window": build_gene_counts,
    "gene_heatmap": build_gene_heatmap,
    "gene_region": build_gene_region,
    "insdel_track": build_insdel,
    "gene_matrix": build_gene_matrix,
    "sv_type_totals": build_type_totals,
    "sv_type": build_type_totals,
    # 看板图卡用中文标题当 FigureView 名字（_fig_card），这里给出对应的构造器
    "每个样本的 SV 总数（按大类）": build_sample_class,
    "每个样本的类型构成": build_type_stack,
    "染色体 × 样本 SV 密度": build_chr_heatmap,
    "每个样本的 SV 长度分布（非 SNP）": build_len_box,
    "SV 跨样本共享分布": build_sharing,
}


def static_image_figure(mpl_fig: Any, dpi: int = 110) -> go.Figure | None:
    """兜底：把静态 matplotlib 图嵌进 plotly 画布，至少能缩放/平移。"""
    if mpl_fig is None:
        return None
    from .charts import figure_png_bytes

    png = figure_png_bytes(mpl_fig, dpi=dpi)
    if not png:
        return None
    w = max(int(mpl_fig.get_figwidth() * dpi), 1)
    h = max(int(mpl_fig.get_figheight() * dpi), 1)
    src = "data:image/png;base64," + base64.b64encode(png).decode("ascii")
    fig = go.Figure()
    fig.add_layout_image(dict(
        source=src, xref="x", yref="y", x=0, y=h,
        sizex=w, sizey=h, sizing="contain", layer="below"))
    fig.update_xaxes(range=[0, w], visible=False)
    fig.update_yaxes(range=[0, h], visible=False)
    fig.update_layout(
        dragmode="zoom", template="plotly_white", paper_bgcolor="#ffffff",
        margin=dict(l=10, r=10, t=40, b=10),
        title=dict(text="Static chart (zoom / pan enabled)", x=0.02),
    )
    return fig


def build(name: str, data: Any = None, mpl_fig: Any = None) -> go.Figure | None:
    """按图卡名构造交互图；能构造带数值 hover 的就用数据，否则退回静态图。"""
    fn = BUILDERS.get(str(name or ""))
    if fn is not None and data is not None:
        try:
            out = fn(data)
            if out is not None:
                return out
        except Exception:  # noqa: BLE001 - 交互图失败不能让界面崩
            pass
    return static_image_figure(mpl_fig)


def _config() -> dict[str, Any]:
    return {
        "displaylogo": False,
        "scrollZoom": True,
        "responsive": True,
        "modeBarButtonsToRemove": ["lasso2d", "select2d"],
    }


def to_div(pfig: go.Figure, *, div_id: str | None = None) -> str:
    """只要 plotly 的 div（给 HTML 报告复用，plotly.js 整份只放一次）。"""
    return pio.to_html(pfig, include_plotlyjs=False, full_html=False,
                       config=_config(), div_id=div_id)


def plotly_js() -> str:
    """内联 plotly.js（带 <script> 标签）；同一份报告里只插一次。"""
    from plotly.offline import get_plotlyjs

    return "<script>" + get_plotlyjs() + "</script>"


def to_html(pfig: go.Figure, *, title: str = "PanVariome") -> str:
    """单文件 HTML：plotly.js 内联，断网可开。"""
    safe = _html.escape(title)
    body = pio.to_html(pfig, include_plotlyjs=True, full_html=False,
                       config=_config(), div_id="pv-interactive")
    return (
        "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">"
        f"<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
        f"<title>{safe}</title>"
        "<style>body{margin:0;padding:12px;font-family:Arial,sans-serif;"
        "background:#fff;color:#1f2937}h1{font-size:15px;font-weight:600;"
        "margin:0 0 8px}</style></head><body>"
        f"<h1>{safe}</h1>{body}</body></html>"
    )


def open_interactive(name: str, data: Any = None, mpl_fig: Any = None,
                     *, title: str = "PanVariome") -> Path | None:
    """写出临时 HTML 并用系统默认浏览器打开；返回文件路径。"""
    pfig = build(name, data, mpl_fig)
    if pfig is None:
        return None
    folder = Path(tempfile.gettempdir()) / "panvariome_interactive"
    folder.mkdir(parents=True, exist_ok=True)
    safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in str(name))
    path = folder / f"{safe}_{int(time.time() * 1000)}.html"
    path.write_text(to_html(pfig, title=title), encoding="utf-8")
    webbrowser.open(path.as_uri())
    return path

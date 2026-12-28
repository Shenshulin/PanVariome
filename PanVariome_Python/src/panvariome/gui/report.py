"""轻量 HTML 分析报告（不含 Qt）。

原则：
1. **图内嵌 base64**，报告是单文件，可以直接邮件发出去；
2. **大表不内嵌**：只放前 N 行 + 「完整数据见 <文件名>」的链接；
3. **方法描述只写实际做的事**，不写推断性结论；
4. 示例数据集必须带 `synthetic` 标记 —— 报告抬头与图注都要能一眼看到。
"""

from __future__ import annotations

import base64
import html as _html
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Sequence

import pandas as pd

#: 内嵌表格最多多少行（超出只给链接）
TABLE_PREVIEW_ROWS = 30


@dataclass(slots=True)
class Figure:
    caption: str
    png_bytes: bytes
    note: str = ""
    interactive_html: str = ""   # plotly div（报告整份只插一次 plotly.js）


@dataclass(slots=True)
class Table:
    caption: str
    df: pd.DataFrame
    full_name: str = ""     # 完整表文件名（用于链接）
    note: str = ""


@dataclass(slots=True)
class Report:
    title: str
    analysis: str                                   # 分析类型（SV / 清洗 / 通路…）
    inputs: list[tuple[str, str]] = field(default_factory=list)
    params: list[tuple[str, str]] = field(default_factory=list)
    summary: list[tuple[str, str]] = field(default_factory=list)
    figures: list[Figure] = field(default_factory=list)
    tables: list[Table] = field(default_factory=list)
    methods: list[tuple[str, str]] = field(default_factory=list)
    links: list[tuple[str, str]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    synthetic: bool = False                          # 示例数据标记
    version: str = ""
    generated_at: str = ""


_CSS = """
:root{--ink:#1f2937;--muted:#6b7280;--line:#e5e7eb;--accent:#2563eb;
--warn:#d97706;--bg:#ffffff;--soft:#f8fafc}
*{box-sizing:border-box}
body{margin:0;padding:32px 28px;font-family:"Segoe UI","Microsoft YaHei UI",
"Microsoft YaHei",Arial,sans-serif;color:var(--ink);background:var(--bg);line-height:1.6}
.wrap{max-width:1000px;margin:0 auto}
h1{font-size:24px;margin:0 0 4px}
h2{font-size:17px;margin:32px 0 10px;padding-bottom:6px;border-bottom:1px solid var(--line)}
.sub{color:var(--muted);font-size:13px}
.banner{background:#fff7ed;border:1px solid #fed7aa;color:#9a3412;padding:10px 14px;
border-radius:8px;margin:14px 0;font-size:13px}
table{border-collapse:collapse;width:100%;font-size:13px;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;
vertical-align:top}
th{color:var(--muted);font-weight:600;background:var(--soft)}
td.num{text-align:right;font-variant-numeric:tabular-nums}
.kv td:first-child{width:220px;color:var(--muted)}
figure{margin:16px 0 24px;padding:0}
figure img{max-width:100%;border:1px solid var(--line);border-radius:8px}
figcaption{font-size:12px;color:var(--muted);margin-top:6px}
code{background:var(--soft);padding:1px 5px;border-radius:4px;font-size:12px}
.note{font-size:12px;color:var(--muted)}
ul{margin:6px 0 6px 20px;padding:0}
a{color:var(--accent);text-decoration:none}
footer{margin-top:36px;padding-top:12px;border-top:1px solid var(--line);
font-size:12px;color:var(--muted)}
@media print{body{padding:0}h2{page-break-after:avoid}figure{page-break-inside:avoid}}
"""


def _e(text: Any) -> str:
    return _html.escape(str(text), quote=True)


def _kv(rows: Sequence[tuple[str, str]]) -> str:
    if not rows:
        return ""
    body = "".join(f"<tr><td>{_e(k)}</td><td>{_e(v)}</td></tr>" for k, v in rows)
    return f'<table class="kv">{body}</table>'


def _img(fig: Figure) -> str:
    note = f"<div class='note'>{_e(fig.note)}</div>" if fig.note else ""
    if fig.interactive_html:
        # 交互图：plotly div 直接进报告；plotly.js 由 render() 在整份里插一次
        return (f"<figure>{fig.interactive_html}"
                f"<figcaption>{_e(fig.caption)}"
                f"{(' · ' + _e(fig.note)) if note else ''}"
                f"</figcaption>{note}</figure>")
    b64 = base64.b64encode(fig.png_bytes).decode("ascii")
    return (f"<figure><img alt='{_e(fig.caption)}' "
            f"src='data:image/png;base64,{b64}'>"
            f"<figcaption>{_e(fig.caption)}{note and ' · ' + _e(fig.note)}"
            f"</figcaption></figure>")


def _table(t: Table) -> str:
    df = t.df
    total = len(df)
    head = df.head(TABLE_PREVIEW_ROWS)
    cols = "".join(f"<th>{_e(c)}</th>" for c in head.columns)
    rows = []
    for _, row in head.iterrows():
        cells = []
        for val in row:
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                cells.append(f"<td class='num'>{_e(val)}</td>")
            else:
                cells.append(f"<td>{_e('' if pd.isna(val) else val)}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")

    more = ""
    if total > len(head):
        link = (f"（完整数据：<code>{_e(t.full_name)}</code>）" if t.full_name
                else "（完整数据见导出文件）")
        more = f"<div class='note'>仅显示前 {len(head)} / {total:,} 行{link}</div>"
    note = f"<div class='note'>{_e(t.note)}</div>" if t.note else ""
    return (f"<h3 style='font-size:14px;margin:18px 0 6px'>{_e(t.caption)}</h3>"
            f"<table><thead><tr>{cols}</tr></thead><tbody>{''.join(rows)}</tbody></table>"
            f"{more}{note}")


def render(rep: Report) -> str:
    """生成完整 HTML 字符串。"""
    stamp = rep.generated_at or datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    banner = ""
    if rep.synthetic:
        banner = (
            "<div class='banner'><b>示例数据集（synthetic demo data）</b>："
            "本报告使用的基因结构为构造值（仅用于软件演示），蛋白序列取自真实 UniProt 记录。"
            "坐标与基因编号<strong>不代表任何真实基因位点</strong>，"
            "结论不可用于生物学解释。</div>")

    figs = "".join(_img(f) for f in rep.figures) or "<div class='note'>无图</div>"
    # plotly.js 内联一次（3.5 MB），多张交互图共用；图仍带 PNG 兜底字节
    if any(f.interactive_html for f in rep.figures):
        from .interactive import plotly_js

        figs = plotly_js() + figs
    tabs = "".join(_table(t) for t in rep.tables) or "<div class='note'>无表</div>"
    methods = "".join(f"<li><b>{_e(k)}</b>：{_e(v)}</li>" for k, v in rep.methods)
    links = "".join(f"<li><a href='{_e(h)}'>{_e(lbl)}</a></li>" for lbl, h in rep.links)
    notes = "".join(f"<li>{_e(n)}</li>" for n in rep.notes)

    return f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{_e(rep.title)}</title><style>{_CSS}</style></head>
<body><div class="wrap">
<h1>{_e(rep.title)}</h1>
<div class="sub">{_e(rep.analysis)} · 生成于 {_e(stamp)}
{('· PanVariome ' + _e(rep.version)) if rep.version else ''}</div>
{banner}

<h2>输入与参数</h2>
{_kv(rep.inputs)}
{_kv(rep.params) if rep.params else ''}

<h2>结果摘要</h2>
{_kv(rep.summary)}

<h2>图</h2>
{figs}

<h2>表</h2>
{tabs}

<h2>方法说明</h2>
<ul>{methods}</ul>
{('<h2>产物链接</h2><ul>' + links + '</ul>') if links else ''}
{('<h2>注意事项</h2><ul>' + notes + '</ul>') if notes else ''}

<footer>本报告由 PanVariome 自动生成；数值均来自本次运行的实际产物，
未经二次加工。图中不含推断性结论。</footer>
</div></body></html>"""


def write(rep: Report, path: str | Path) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render(rep), encoding="utf-8")
    return p


def figure_from_fig(fig: Any, caption: str, note: str = "",
                    dpi: int = 110, *, name: str = "",
                    data: Any = None) -> Figure:
    """把 matplotlib Figure 转成可内嵌的 Figure。

    传了 `name` / `data` 就顺带生成 plotly 交互 div；没传则保留原来的
    base64 PNG 报告，行为与以前逐字一致。
    """
    from .charts import figure_png_bytes

    div = ""
    if name:
        from .interactive import build, to_div

        pfig = build(name, data, fig)
        if pfig is not None:
            try:
                div = to_div(pfig, div_id=f"pv-{abs(hash(caption))}")
            except Exception:  # noqa: BLE001 - 交互失败就退回静态图
                div = ""
    return Figure(caption=caption, png_bytes=figure_png_bytes(fig, dpi=dpi),
                  note=note, interactive_html=div)

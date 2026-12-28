"""汇总报告：`homology_summary.json` + 自包含 `homology_summary.html`。

任务书第九节第 8、9 条：所有阈值与工具版本都要写进报告；
第 6 条：不允许把 BLAST 家族结果与 Pfam HMM 混为同一算法 —— 报告里逐条列出
每次运行的 `Method` / `tools` / `thresholds`，并显式声明「未做跨算法合并」。
"""

from __future__ import annotations

import html
import json
from datetime import datetime
from pathlib import Path

import pandas as pd

from panvariome import __version__
from .aggregate import Bundle, Deliverables
from .og_bridge import OG_INPUT_CONTRACT, OgInput, SCHEMA_VERSION, validate_og_input

JSON_NAME = "homology_summary.json"
HTML_NAME = "homology_summary.html"

#: 5 类交付物的说明（写进报告，避免下游靠猜文件名）
DELIVERABLE_DESC: dict[str, str] = {
    "unified": "全部来源的统一字段长表（含溯源列）",
    "count_summary": "各物种家族成员数量统计",
    "gene_id_map": "Gene ID 对照表（Protein ↔ Gene / Transcript）",
    "matrix_long": "标准化基因家族矩阵（长表）",
    "matrix": "标准化基因家族矩阵（宽表，行=家族，列=物种）",
}


def _esc(v: object) -> str:
    return html.escape("" if v is None else str(v), quote=True)


def build_report(bundle: Bundle, d: Deliverables, og: OgInput,
                 out_dir: Path) -> dict[str, object]:
    t = bundle.table
    by_mode = (t["Source_Mode"].value_counts().to_dict() if len(t) else {})
    warnings = list(bundle.warnings) + list(d.warnings) + list(og.warnings)

    notes = [
        "两种来源的 Method 互不共用：blastp_family（B1 序列家族）、"
        "pfam_hmm（B2 Pfam HMM）。"
        "汇总层只做字段对齐与拼接，不改写 Homology_Class、不筛阈值、不去重。",
        "统一长表里缺失的字段一律留空：B2 没有 Identity（profile HMM "
        "没有序列一致度）—— 不拿别的数值顶替。",
        "家族矩阵的行键含 Source_Mode：B1 的 Reference_ID 与 B2 的 Pfam_ID "
        "语义不同，不跨模式合并，避免把 BLAST 与 HMM 混算。",
    ]

    runs = [r.as_report_row() for r in bundle.runs]
    deliverables: list[dict[str, str]] = []
    for key in ("unified", "count_summary", "gene_id_map", "matrix_long", "matrix"):
        if key in d.files:
            deliverables.append({
                "name": key, "file": d.files[key].name,
                "description": DELIVERABLE_DESC.get(key, ""),
            })
    for k, p in sorted(d.files.items()):
        if k.startswith("mode:") or k.startswith("species:") or k.startswith("fasta:"):
            deliverables.append({
                "name": k, "file": str(p.relative_to(out_dir)),
                "description": ("按模式拆分" if k.startswith("mode:") else
                                "按物种的候选同源基因列表" if k.startswith("species:")
                                else "按物种的同源蛋白 FASTA"),
            })

    return {
        "module": "homology.summary",
        "version": __version__,
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "family_name": bundle.family_name,
        "runs": runs,
        "totals": {
            "n_runs": len(bundle.runs),
            "n_rows": int(len(t)),
            "n_by_mode": {str(k): int(v) for k, v in by_mode.items()},
            "n_species": len({s for s in t["Species"].astype(str) if s.strip()})
            if len(t) else 0,
            "n_unique_proteins": int(t["Protein_ID"].replace("", pd.NA).nunique())
            if len(t) else 0,
            "n_families": int(len(d.matrix_long)),
        },
        "deliverables": deliverables,
        "og_bridge": {
            "schema_version": SCHEMA_VERSION,
            "contract": OG_INPUT_CONTRACT,
            "n_members": int(len(og.members)),
            "excluded_modes": list(og.excluded_modes),
            "members_excluded_modes": list(og.members_excluded_modes),
            "validation": validate_og_input(og),
            "directory": "og_input/",
        },
        "warnings": warnings,
        "notes": notes,
    }


def write_report(rep: dict[str, object], out_dir: Path) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    jp = out_dir / JSON_NAME
    jp.write_text(json.dumps(rep, ensure_ascii=False, indent=2),
                  encoding="utf-8", newline="\n")
    hp = out_dir / HTML_NAME
    hp.write_text(_render_html(rep), encoding="utf-8", newline="\n")
    return jp, hp


def _render_html(rep: dict[str, object]) -> str:
    """自包含 HTML：不引外部 CSS/JS/字体，双击即可看。"""
    totals = rep.get("totals") or {}
    runs = rep.get("runs") or []
    warns = rep.get("warnings") or []
    notes = rep.get("notes") or []
    dl = rep.get("deliverables") or []
    ogb = rep.get("og_bridge") or {}

    def rows(items, cells):
        return "\n".join(
            "<tr>" + "".join(f"<td>{c}</td>" for c in cells(x)) + "</tr>"
            for x in items)

    run_rows = rows(runs, lambda r: [
        _esc(r.get("name")), _esc(r.get("mode")), _esc(r.get("method")),
        _esc(r.get("module")), _esc(r.get("n_rows")),
        _esc((r.get("tools") or {}).get("blastp")
             or (r.get("tools") or {}).get("hmmsearch") or "—"),
        _esc(r.get("elapsed_seconds")),
        _esc("；".join(str(w) for w in (r.get("warnings") or [])[:2]) or "—"),
    ])
    warn_html = ("".join(f"<li>{_esc(w)}</li>" for w in warns)
                 if warns else "<li class='ok'>无告警</li>")
    note_html = "".join(f"<li>{_esc(n)}</li>" for n in notes)
    dl_html = "".join(
        f"<tr><td><code>{_esc(x.get('file'))}</code></td>"
        f"<td>{_esc(x.get('description'))}</td></tr>" for x in dl)
    val = ogb.get("validation") or []
    val_html = ("<li class='ok'>契约自检通过</li>" if not val else
                "".join(f"<li>{_esc(v)}</li>" for v in val))

    return f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Module B · 同源鉴定汇总</title>
<style>
:root{{--ink:#1b2430;--muted:#5b6875;--line:#e2e8ef;--tint:#f5f8fb;
--accent:#2563a8;--warn:#a8641c;--ok:#1f7a4d}}
*{{box-sizing:border-box}}
body{{margin:0;padding:32px;background:#fff;color:var(--ink);
font:14px/1.65 -apple-system,"Segoe UI","Microsoft YaHei",sans-serif}}
.wrap{{max-width:1080px;margin:0 auto}}
h1{{font-size:22px;margin:0 0 4px}}h2{{font-size:16px;margin:28px 0 10px;
padding-bottom:6px;border-bottom:1px solid var(--line)}}
.sub{{color:var(--muted);margin:0 0 18px}}
.kpis{{display:flex;gap:12px;flex-wrap:wrap;margin:16px 0}}
.kpi{{flex:1;min-width:150px;background:var(--tint);border:1px solid var(--line);
border-radius:8px;padding:12px 14px}}
.kpi b{{display:block;font-size:22px;color:var(--accent)}}
.kpi span{{color:var(--muted);font-size:12px}}
table{{width:100%;border-collapse:collapse;font-size:13px}}
th,td{{border:1px solid var(--line);padding:7px 9px;text-align:left;
vertical-align:top;word-break:break-word}}
th{{background:var(--tint);font-weight:600;white-space:nowrap}}
code{{background:var(--tint);padding:1px 4px;border-radius:3px;font-size:12px}}
ul{{margin:8px 0;padding-left:22px}}li{{margin:4px 0}}
li.ok{{color:var(--ok)}} .warn{{color:var(--warn)}}
.box{{background:var(--tint);border-left:3px solid var(--accent);
padding:10px 14px;border-radius:0 6px 6px 0;margin:10px 0}}
footer{{margin-top:30px;color:var(--muted);font-size:12px;
border-top:1px solid var(--line);padding-top:10px}}
</style></head><body><div class="wrap">
<h1>Module B · 同源基因鉴定汇总</h1>
<p class="sub">家族名 <b>{_esc(rep.get('family_name'))}</b> ·
PanVariome {_esc(rep.get('version'))} ·
生成于 {_esc(rep.get('generated_at'))}</p>

<div class="kpis">
<div class="kpi"><b>{_esc(totals.get('n_runs', 0))}</b><span>运行次数</span></div>
<div class="kpi"><b>{_esc(totals.get('n_rows', 0))}</b><span>统一表行数</span></div>
<div class="kpi"><b>{_esc(totals.get('n_species', 0))}</b><span>物种数</span></div>
<div class="kpi"><b>{_esc(totals.get('n_unique_proteins', 0))}</b><span>唯一蛋白</span></div>
<div class="kpi"><b>{_esc(totals.get('n_families', 0))}</b><span>矩阵行数</span></div>
</div>

<h2>1. 每次运行（算法 / 工具版本 / 阈值）</h2>
<table><thead><tr><th>运行</th><th>模式</th><th>Method</th><th>module</th>
<th>行数</th><th>工具版本</th><th>耗时(s)</th><th>告警</th></tr></thead>
<tbody>{run_rows}</tbody></table>
<p class="sub">每次运行完整的 <code>params</code> / <code>thresholds</code> /
<code>tools</code> 见同名 JSON 的 <code>runs[]</code>。</p>

<h2>2. 交付物</h2>
<table><thead><tr><th>文件</th><th>说明</th></tr></thead><tbody>{dl_html}</tbody></table>

<h2>3. OG 衔接统一接口</h2>
<div class="box">
契约 <code>{_esc(ogb.get('schema_version'))}</code> ·
产物目录 <code>og_input/</code> ·
members 行数 <b>{_esc(ogb.get('n_members', 0))}</b> ·
排除的模式 <b>{_esc('、'.join(ogb.get('excluded_modes') or []) or '无')}</b>
</div>
<ul>{val_html}</ul>

<h2>4. 告警（{len(warns)}）</h2>
<ul class="warn">{warn_html}</ul>

<h2>5. 口径说明</h2>
<ul>{note_html}</ul>

<footer>自包含报告，无外部依赖。字段与来源以
<code>{JSON_NAME}</code> 为准。</footer>
</div></body></html>
"""


__all__ = ["JSON_NAME", "HTML_NAME", "build_report", "write_report"]

"""Stage 1 清洗报告（JSON + 自包含 HTML）。

为什么两种都要
--------------
`cleaning_report.json` 给程序和测试用（字段稳定、可断言）；`cleaning_report.html`
给人看（就地打开、不依赖任何外部资源）。两者从**同一份 dict** 渲染出来，
不存在「HTML 上的数字和 JSON 对不上」的可能。

报告必须回答的问题（任务书要求「记录在结果报告中」的项）
--------------------------------------------------------
1. 这批数据里 PEP 的 ID 是基因 ID 还是转录本 ID（匹配模式 + 各模式命中数）
2. 同长度并列时选了谁、按什么规则选的
3. `*` 有多少、末端和内部各多少、哪些序列带内部终止符
4. 有多少记录对不上、分别是什么原因
5. 所有可配置项的实际取值

HTML 不引外部 CSS/JS，也不写 emoji —— 报告要能离线归档、邮件附件直接看。
"""

from __future__ import annotations

import html
import json
from datetime import datetime
from pathlib import Path

from ..models import GffIndex, PepFile

#: 报告文件名
JSON_NAME = "cleaning_report.json"
HTML_NAME = "cleaning_report.html"

#: 告警 code → 中文标题（报告分组展示；未收录的 code 原样显示）
ISSUE_TITLE: dict[str, str] = {
    "file_missing": "文件缺失",
    "bad_column_count": "列数不足",
    "bad_coordinate": "坐标异常",
    "missing_id": "缺少 ID",
    "duplicate_gene_id": "基因 ID 重复",
    "duplicate_transcript_id": "转录本 ID 重复",
    "orphan_transcript": "孤儿转录本（Parent 不存在）",
    "orphan_feature": "孤儿 CDS/exon（Parent 不存在）",
    "multi_parent": "多 Parent",
    "transcript_no_cds": "转录本无 CDS",
    "transcript_missing": "基因无转录本",
    "transcript_count_mismatch": "蛋白数与转录本数不一致",
    "internal_stop": "内部终止符",
    "empty_seq": "空序列",
    "bad_chars": "非法字符",
    "duplicate_id": "蛋白 ID 重复",
    "no_header": "首行不是 header",
    "no_header_id": "header 无 ID",
    "no_records": "文件无记录",
    "read_error": "读取失败",
    "tie_broken": "长度并列（已按 ID 定序）",
    "unmapped_protein": "蛋白未映射到注释",
    "gene_without_protein": "基因无对应蛋白",
    "id_mismatch": "PEP 与 GFF3 完全不匹配",
}


def build(species: str, gff_path: str, pep_path: str, idx: GffIndex,
          pep: PepFile, pep_stats, sel, params: dict[str, object] | None = None,
          outputs: list[str] | None = None) -> dict[str, object]:
    """汇总成一份可直接 `json.dumps` 的报告 dict。"""
    from .id_mapper import mapping_stats
    from .transcript_selector import MATCH_MODE_LABEL, tie_break_report

    n_sel = len(sel)
    n_genes_with_tx = sum(1 for g in idx.genes.values() if g.transcripts)
    return {
        "schema": "panvariome.homology.cleaning/v1",
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "species": species,
        "inputs": {
            "gff3": gff_path,
            "pep": pep_path,
        },
        "annotation": {
            "format": idx.fmt,
            "n_rows": idx.n_rows,
            "n_comment_lines": idx.n_comment,
            "n_genes": idx.n_genes,
            "n_genes_with_transcript": n_genes_with_tx,
            "n_transcripts": idx.n_transcripts,
            "n_chromosomes": len(idx.chroms()),
            "feature_counts": dict(idx.feature_counts),
        },
        "proteins": {
            "n_records": pep_stats.n_records,
            "total_residues": pep_stats.total_residues,
            "n_empty": pep_stats.n_empty,
            "n_dup_ids": pep_stats.n_dup_ids,
            "n_bad_chars": pep_stats.n_bad_chars,
            "bad_char_counts": pep_stats.bad_char_counts,
            "n_terminal_stop": pep_stats.n_terminal_stop,
            "n_internal_stop": pep_stats.n_internal_stop,
            "internal_stop_ids": pep_stats.internal_stop_ids,
        },
        "matching": {
            "mode": sel.plan.mode,
            "mode_note": MATCH_MODE_LABEL.get(sel.plan.mode, sel.plan.mode),
            "votes": dict(sel.plan.votes),
            "n_matched": sel.plan.n_matched,
            "multi_protein_genes": sel.plan.multi_protein_genes,
        },
        "selection": {
            "n_selected": n_sel,
            "n_removed": len(sel.removed),
            "n_genes_without_protein": len(sel.genes_without_protein),
            "n_unmapped_proteins": len(sel.unmapped_proteins),
            "total_selected_aa": sum(s.length for s in sel),
            **tie_break_report(sel),
        },
        "issues": {
            "n_codes": len(sel.issues) + len(idx.issues) + len(pep.issues),
            "n_events": sel.issues.total + idx.issues.total + pep.issues.total,
            "by_code": _merge_issue_maps(idx, pep, sel),
            "samples": _merge_issue_samples(idx, pep, sel),
        },
        "params": dict(params or {}),
        "outputs": list(outputs or []),
    }


def _merge_issue_maps(idx: GffIndex, pep: PepFile, sel) -> dict[str, int]:
    """把三个来源的告警按 code 合并计数（报告只关心「这类问题一共多少条」）。"""
    out: dict[str, int] = {}
    for log in (idx.issues, pep.issues, sel.issues):
        for k, v in log.summary().items():
            out[k] = out.get(k, 0) + v
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def _merge_issue_samples(idx: GffIndex, pep: PepFile, sel) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for log in (idx.issues, pep.issues, sel.issues):
        for code in log.codes():
            bucket = out.setdefault(code, [])
            for s in log.samples(code):
                if len(bucket) < 8 and s not in bucket:
                    bucket.append(s)
    return out


def render_html(rep: dict[str, object]) -> str:
    """渲染成自包含 HTML（无外部依赖，可直接双击打开或作为邮件附件）。"""
    e = html.escape
    ann = rep["annotation"]  # type: ignore[index]
    pro = rep["proteins"]  # type: ignore[index]
    mat = rep["matching"]  # type: ignore[index]
    sel = rep["selection"]  # type: ignore[index]
    iss = rep["issues"]  # type: ignore[index]
    inp = rep["inputs"]  # type: ignore[index]
    par = rep["params"]  # type: ignore[index]

    def kv_rows(d: dict) -> str:
        return "".join(
            f"<tr><th>{e(str(k))}</th><td>{e(_fmt(v))}</td></tr>" for k, v in d.items())

    def table(headers: list[str], rows: list[list[object]]) -> str:
        head = "".join(f"<th>{e(h)}</th>" for h in headers)
        body = "".join(
            "<tr>" + "".join(f"<td>{e(_fmt(c))}</td>" for c in r) + "</tr>" for r in rows)
        return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"

    issue_rows = [[ISSUE_TITLE.get(k, k), k, v,
                   "; ".join((iss["samples"] or {}).get(k, []))]
                  for k, v in (iss["by_code"] or {}).items()]  # type: ignore[union-attr]
    n_warn = len(issue_rows)

    warn_block = ""
    if n_warn:
        warn_block = (
            '<div class="warn"><b>需要人工确认的项</b>'
            f'<p>共 {e(str(iss["n_events"]))} 条事件、{n_warn} 类。'
            "这些记录**没有被静默丢弃**，逐条见下方表格与 `abnormal_sequences.tsv` / "
            "`unmapped_proteins.tsv`。</p></div>")
    else:
        # 没有告警也要明说 —— 让用户一眼确认「检查过且没发现问题」，
        # 而不是以为报告漏了一节。
        warn_block = ('<div class="ok"><b>检查通过</b>'
                      "<p>注释与蛋白序列未发现需要人工确认的问题。</p></div>")

    tie_block = ""
    if sel.get("n_tie_broken"):
        n_tie = e(str(sel.get("n_tie_broken")))
        rule = e(str(sel.get("tie_break")))
        tie_block = (f"<p>长度并列的基因：<b>{n_tie}</b> 个，"
                     f"按 <code>{rule}</code> 规则定序（不使用文件顺序）。</p>")

    return f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>数据清洗报告 · {e(str(rep['species']))}</title>
<style>
:root{{--fg:#1f2328;--muted:#656d76;--line:#d0d7de;--bg:#fff;--warn-bg:#fff8c5;--warn-line:#d4a72c}}
*{{box-sizing:border-box}}
body{{margin:0;padding:32px 28px;font:14px/1.65 -apple-system,"Segoe UI","Microsoft YaHei",sans-serif;color:var(--fg);background:var(--bg);max-width:1080px}}
h1{{font-size:20px;margin:0 0 4px;font-weight:600}}
h2{{font-size:15px;margin:28px 0 10px;padding-bottom:6px;border-bottom:1px solid var(--line);font-weight:600}}
.sub{{color:var(--muted);font-size:12px;margin-bottom:18px}}
table{{border-collapse:collapse;width:100%;margin:10px 0;font-size:13px}}
th,td{{border:1px solid var(--line);padding:5px 9px;text-align:left;vertical-align:top}}
thead th{{background:#f6f8fa;font-weight:600}}
tbody th{{width:200px;background:#fafbfc;font-weight:500;color:var(--muted)}}
td.num{{text-align:right;font-variant-numeric:tabular-nums}}
.warn{{background:var(--warn-bg);border:1px solid var(--warn-line);border-radius:8px;padding:12px 14px;margin:14px 0}}
.warn p{{margin:6px 0 0}}
.ok{{background:#e8f5e9;border:1px solid #8bc34a;border-radius:8px;padding:12px 14px;margin:14px 0}}
.ok p{{margin:6px 0 0;color:#33691e}}
code{{background:#f6f8fa;padding:1px 5px;border-radius:4px;font-size:12px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:10px;margin:12px 0}}
.card{{border:1px solid var(--line);border-radius:8px;padding:10px 12px}}
.card b{{display:block;font-size:19px;font-weight:600;font-variant-numeric:tabular-nums}}
.card span{{color:var(--muted);font-size:12px}}
footer{{margin-top:32px;padding-top:12px;border-top:1px solid var(--line);color:var(--muted);font-size:12px}}
</style></head><body>
<h1>数据清洗报告（Stage 1）</h1>
<div class="sub">物种 <b>{e(str(rep['species']))}</b> · 生成时间 {e(str(rep['generated_at']))} · schema {e(str(rep['schema']))}</div>

<div class="grid">
  <div class="card"><b>{e(str(ann['n_genes']))}</b><span>基因</span></div>
  <div class="card"><b>{e(str(ann['n_transcripts']))}</b><span>转录本</span></div>
  <div class="card"><b>{e(str(pro['n_records']))}</b><span>蛋白序列</span></div>
  <div class="card"><b>{e(str(sel['n_selected']))}</b><span>选出（每基因一条）</span></div>
  <div class="card"><b>{e(str(sel['total_selected_aa']))}</b><span>选出序列总氨基酸</span></div>
</div>

{warn_block}

<h2>输入文件</h2>
<table><tbody>{kv_rows(inp)}</tbody></table>

<h2>注释结构</h2>
<table><tbody>{kv_rows(ann)}</tbody></table>

<h2>蛋白序列</h2>
<table><tbody>{kv_rows(pro)}</tbody></table>

<h2>ID 匹配</h2>
<table><tbody>{kv_rows(mat)}</tbody></table>

<h2>最长转录本筛选</h2>
<table><tbody>{kv_rows(sel)}</tbody></table>
{tie_block}

<h2>告警明细</h2>
{('<p>共 ' + e(str(iss['n_events'])) + ' 条事件。样例位置只列前若干条，'
  '完整清单见同名 TSV。</p>' + table(['类别', 'code', '条数', '样例位置'], issue_rows))
 if issue_rows else '<p>无。</p>'}

<h2>参数记录</h2>
<table><tbody>{kv_rows(par)}</tbody></table>

<h2>输出文件</h2>
<ul>{''.join(f'<li><code>{e(str(x))}</code></li>' for x in (rep['outputs'] or []))}</ul>

<footer>由 panvariome.homology 生成 · 本报告不含任何未经统计的数值</footer>
</body></html>"""


def _fmt(v: object) -> str:
    """展示用格式化：dict/list 转紧凑 JSON，其余 `str`。"""
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, ensure_ascii=False)
    if v is None:
        return ""
    return str(v)


def write(rep: dict[str, object], out_dir: str | Path) -> tuple[Path, Path]:
    """把报告写到 `out_dir`，返回 `(json_path, html_path)`。"""
    d = Path(str(out_dir))
    d.mkdir(parents=True, exist_ok=True)
    jp = d / JSON_NAME
    hp = d / HTML_NAME
    jp.write_text(json.dumps(rep, ensure_ascii=False, indent=2) + "\n",
                  encoding="utf-8", newline="\n")
    hp.write_text(render_html(rep), encoding="utf-8", newline="\n")
    return jp, hp


__all__ = ["JSON_NAME", "HTML_NAME", "ISSUE_TITLE", "build", "render_html", "write"]

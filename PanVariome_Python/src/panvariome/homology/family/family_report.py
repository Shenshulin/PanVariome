"""B1 家族检索的结构化报告与自包含 HTML。

两条硬规则（沿用 `cleaning/cleaning_report.py` 的口径）：

1. **JSON 字段稳定**，测试直接断言；加字段可以，改名字要同步改测试。
2. **HTML 无任何外部资源** —— 不带 CDN、不带 `<script src>`，双击就能打开，
   也能直接当附件发出。

报告里必须能回答的三个问题
--------------------------
* 用了什么参数（阈值是否启用，而不是「阈值是 0 所以全过」这种巧合）；
* 用了什么工具（BLAST 版本写进报告，任务书第九节第 9 条）；
* 结果是怎么来的（每个物种多少原始命中、筛掉多少、留下多少）。
"""

from __future__ import annotations

import html
import json
from pathlib import Path

from panvariome.integrations import blast, diamond

from .sequence_search import (
    HOMOLOGY_CLASS, METHOD, OUT_FILES, FamilySearchConfig, SpeciesSearch,
)


def _threshold(value: float, *, kind: str) -> dict[str, object]:
    """阈值的「值 + 是否启用」。0 与「显式关闭」在报告里必须能区分。"""
    return {"value": value, "enabled": bool(value > 0), "kind": kind}


def build_report(
    *,
    version: str,
    cfg: FamilySearchConfig,
    n_ref: int,
    ref_ids: list[str],
    per_species: list[SpeciesSearch],
    members,
    summary,
    elapsed: float,
    warnings: list[str],
) -> dict[str, object]:
    p = cfg.params
    n_members = int(len(members))
    notes: list[str] = []

    if p.min_identity <= 0 and p.min_qcov <= 0 and p.min_scov <= 0:
        notes.append(
            "未启用任何附加阈值（min_identity / min_qcov / min_scov 均为 0），"
            "结果只受 BLAST 的 E-value 限制，可能包含远缘或片段命中。"
            "家族成员较多时建议显式设定 Identity / Coverage。")
    notes.append(
        "第一轮过滤口径：先按 E-value、Identity、Query Coverage、Subject Coverage "
        "四个条件过滤（0 表示关闭对应条件），再在每个参考序列（每个目标基因组内）"
        "按 Bit_Score 降序保留前 max_target_seqs 条；不足该条目数时全部保留，"
        "max_target_seqs <= 0 表示不限制。")
    if n_ref < 2:
        notes.append(
            f"参考集只有 {n_ref} 条序列。单条序列无法体现「家族」的多样性，"
            "查出来的成员更接近「同源蛋白」而不是「家族成员」。")
    notes.append(
        "本模式使用 Reference Proteome 全蛋白组作为唯一反向数据库，进行家族级"
        "反向验证：每个候选基因先从原始反向结果确定 Reverse_Best_Hit，再做质量"
        "判定；只有 Reverse_Best_Hit 精确等于 Forward_Reference_ID 且反向质量合格的"
        "关系才记为 Strict_RBH（允许一个参考对应多个候选）。其余关系按 RBH_Status "
        "保留为 Non-RBH / Reverse_Unresolved / Reverse_Low_Quality / Forward_Only，"
        "不删除正向关系。")

    targets_without_mapping = [tp.species for tp in cfg.targets if not tp.mapping]
    if targets_without_mapping:
        notes.append(
            f"物种 {'、'.join(targets_without_mapping)} 未提供 Gene/Transcript 映射表，"
            "因此 Gene_ID / Transcript_ID 两列为空（不编造）。"
            "需要基因层级结果时请加 `--mapping`，"
            "文件由 `panvariome homology clean` 生成（gene_transcript_mapping.tsv）。")

    return {
        "module": "homology.family.sequence",
        "version": version,
        "mode": "family-sequence",
        "method": METHOD,
        "family_name": p.family_name,
        "elapsed_seconds": round(elapsed, 3),
        "inputs": {
            "reference": {"path": str(cfg.reference), "n_sequences": int(n_ref),
                          "ids": list(ref_ids)},
            "reference_proteome": {
                "path": str(cfg.reference_proteome) if cfg.reference_proteome else "",
                "database_type": "full_reference_proteome",
                "db_prefix": str(cfg.reverse_db_prefix) if cfg.reverse_db_prefix else "",
                "metadata": dict(cfg.reverse_db_metadata or {}),
            },
            "targets": [tp.as_dict() for tp in cfg.targets],
        },
        "params": {**p.as_dict(), **cfg.reverse_params.as_dict()},
        "thresholds": {
            "evalue": _threshold(p.evalue, kind="blast -evalue"),
            "max_target_seqs": _threshold(
                p.max_target_seqs,
                kind="per-query retained top N by Bit_Score after 4 conditions"),
            "min_identity": _threshold(p.min_identity, kind="pident >= x (%)"),
            "min_qcov": _threshold(p.min_qcov, kind="qcovs >= x (%)"),
            "min_scov": _threshold(p.min_scov, kind="length/slen*100 >= x (%)"),
            "reverse_evalue": _threshold(cfg.reverse_params.evalue, kind="reverse blast -evalue"),
            "reverse_min_identity": _threshold(
                cfg.reverse_params.min_identity, kind="reverse pident >= x (%)"),
            "reverse_min_qcov": _threshold(
                cfg.reverse_params.min_qcov, kind="reverse qcovs >= x (%)"),
            "reverse_min_scov": _threshold(
                cfg.reverse_params.min_scov, kind="reverse length/slen*100 >= x (%)"),
        },
        "tools": {
            **blast.version_info(extra=cfg.extra_tools),
            **diamond.version_info(extra=cfg.extra_tools),
            "search_tool": "diamond blastp",
            "blast_columns": list(blast.BLAST_COLS),
            "diamond_columns": list(diamond.DIAMOND_COLS),
        },
        "per_species": [s.as_dict() for s in per_species],
        "totals": {
            "n_species": len(cfg.targets),
            "n_reference": int(n_ref),
            "n_raw_hits": sum(s.n_raw for s in per_species),
            "n_deduped": sum(s.n_dedup for s in per_species),
            "n_filtered_by_threshold": sum(s.n_filtered for s in per_species),
            "n_removed_by_retained_limit": sum(
                s.n_removed_by_limit for s in per_species),
            "n_forward_hits": sum(s.n_forward_hits for s in per_species),
            "n_reverse_candidates": sum(s.n_reverse_candidates for s in per_species),
            "n_reverse_raw": sum(s.n_reverse_raw for s in per_species),
            "n_reverse_filtered": sum(s.n_reverse_filtered for s in per_species),
            "n_reverse_valid": sum(s.n_reverse_valid for s in per_species),
            "n_removed_by_reverse": sum(s.n_removed_by_reverse for s in per_species),
            "n_reverse_best": sum(s.n_reverse_best for s in per_species),
            "n_strict_rbh": sum(s.n_strict_rbh for s in per_species),
            "n_non_rbh_family": sum(s.n_non_rbh_family for s in per_species),
            "n_non_rbh_nonfamily": sum(s.n_non_rbh_nonfamily for s in per_species),
            "n_reverse_unresolved": sum(s.n_reverse_unresolved for s in per_species),
            "n_reverse_low_quality": sum(s.n_reverse_low_quality for s in per_species),
            "n_forward_only": sum(s.n_forward_only for s in per_species),
            "n_members": n_members,
            "n_unique_proteins": int(members["Protein_ID"].nunique()) if n_members else 0,
        },
        "summary": summary.to_dict(orient="records") if len(summary) else [],
        "warnings": list(warnings),
        "notes": notes,
    }


# =============================================================================
# HTML
# =============================================================================


def _fmt(v: object) -> str:
    if v is None or v == "":
        return "—"
    if isinstance(v, bool):
        return "是" if v else "否"
    if isinstance(v, float):
        if v != 0 and (abs(v) < 1e-3 or abs(v) >= 1e6):
            return f"{v:.2e}"
        return f"{v:.4g}"
    return str(v)


def render_html(rep: dict[str, object]) -> str:
    """渲染成自包含 HTML。"""
    e = html.escape

    def kv_rows(d: dict) -> str:
        return "".join(
            f"<tr><th>{e(str(k))}</th><td>{e(_fmt(v))}</td></tr>" for k, v in d.items())

    def table(headers: list[str], rows: list[list[object]]) -> str:
        head = "".join(f"<th>{e(h)}</th>" for h in headers)
        body = "".join(
            "<tr>" + "".join(f"<td>{e(_fmt(c))}</td>" for c in r) + "</tr>" for r in rows)
        return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"

    tot = rep["totals"]  # type: ignore[index]
    inp = rep["inputs"]  # type: ignore[index]
    par = rep["params"]  # type: ignore[index]
    thr = rep["thresholds"]  # type: ignore[index]
    tools = rep["tools"]  # type: ignore[index]
    sum_rows = rep.get("summary") or []  # type: ignore[union-attr]
    per = rep["per_species"]  # type: ignore[index]
    warns = rep.get("warnings") or []  # type: ignore[union-attr]
    notes = rep.get("notes") or []  # type: ignore[union-attr]

    summary_tbl = table(
        ["物种", "家族", "成员关系数", "唯一蛋白", "命中的参考", "参考总数",
         "平均 Identity", "平均 Query Coverage"],
        [[r.get("Species"), r.get("Family"), r.get("N_Members"),
          r.get("N_Unique_Proteins"), r.get("N_Reference_Hit"),
          r.get("N_Reference_Total"), r.get("Mean_Identity"),
          r.get("Mean_Query_Coverage")] for r in sum_rows],
    ) if sum_rows else "<p class='muted'>没有任何成员通过筛选。</p>"

    per_tbl = table(
        ["物种", "目标蛋白数", "原始命中", "去重", "阈值筛掉", "保留条目截断",
         "第一轮命中", "第一轮基因", "反向后剩余基因", "反向剔除基因", "最终保留",
         "唯一蛋白", "命中参考", "耗时(s)"],
        [[s["species"], s["n_target_records"], s["n_raw_hits"], s["n_deduped"],
          s["n_filtered_by_threshold"], s["n_removed_by_retained_limit"],
          s["n_forward_hits"], s["n_reverse_candidates"],
          s["n_reverse_valid"], s["n_removed_by_reverse"], s["n_kept_hits"],
          s["n_unique_proteins"], s["n_reference_hit"], s["seconds"]]
         for s in per],  # type: ignore[union-attr]
    )

    thr_tbl = table(
        ["阈值", "取值", "是否启用", "口径"],
        [[k, v["value"], v["enabled"], v["kind"]] for k, v in thr.items()],  # type: ignore[union-attr]
    )

    warn_block = ""
    if warns:
        items = "".join(f"<li>{e(str(w))}</li>" for w in warns)
        warn_block = f'<div class="warn"><b>需要人工确认的项</b><ul>{items}</ul></div>'
    else:
        warn_block = ('<div class="ok"><b>检查通过</b>'
                      "<p>所有参考蛋白在全部目标物种中都有满足阈值的命中。</p></div>")

    note_block = ""
    if notes:
        items = "".join(f"<li>{e(str(n))}</li>" for n in notes)
        note_block = f"<ul class='notes'>{items}</ul>"

    ref = inp["reference"]  # type: ignore[index]
    targets = inp["targets"]  # type: ignore[index]

    return f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>基因家族鉴定报告 · {e(str(rep['family_name']))}</title>
<style>
:root{{--fg:#1f2328;--muted:#656d76;--line:#d0d7de;--bg:#fff;--warn-bg:#fff8c5;--warn-line:#d4a72c;--ok-bg:#dafbe1;--ok-line:#4ac26b}}
*{{box-sizing:border-box}}
body{{margin:0;padding:32px 28px;font:14px/1.65 -apple-system,"Segoe UI","Microsoft YaHei",sans-serif;color:var(--fg);background:var(--bg);max-width:1080px}}
h1{{font-size:20px;margin:0 0 4px;font-weight:600}}
h2{{font-size:15px;margin:28px 0 10px;padding-bottom:6px;border-bottom:1px solid var(--line);font-weight:600}}
.sub{{color:var(--muted);font-size:12px;margin-bottom:18px}}
table{{border-collapse:collapse;width:100%;margin:10px 0;font-size:13px}}
th,td{{border:1px solid var(--line);padding:5px 9px;text-align:left;vertical-align:top}}
thead th{{background:#f6f8fa;font-weight:600}}
tbody th{{width:220px;background:#fafbfc;font-weight:500;color:var(--muted)}}
.warn{{border-left:3px solid var(--warn-line);background:var(--warn-bg);padding:10px 14px;margin:12px 0;border-radius:0 4px 4px 0}}
.ok{{border-left:3px solid var(--ok-line);background:var(--ok-bg);padding:10px 14px;margin:12px 0;border-radius:0 4px 4px 0}}
.warn ul,.ok ul{{margin:6px 0 0;padding-left:20px}}
.notes{{color:var(--muted);font-size:13px;padding-left:20px}}
.notes li{{margin:4px 0}}
.muted{{color:var(--muted)}}
code{{background:#f6f8fa;padding:1px 5px;border-radius:3px;font-size:12px}}
</style></head><body>

<h1>基因家族鉴定报告</h1>
<div class="sub">家族 <b>{e(str(rep['family_name']))}</b> ·
方法 <code>{e(str(rep['method']))}</code> ·
{len(targets)} 个物种 ·
耗时 {e(str(rep['elapsed_seconds']))} s ·
PanVariome {e(str(rep['version']))}</div>

<table><tbody>
<tr><th>参考家族</th><td>{e(str(ref['path']))}（{ref['n_sequences']} 条序列）</td></tr>
<tr><th>目标物种</th><td>{e("、".join(str(t['species']) for t in targets))}</td></tr>
<tr><th>判定口径</th><td>Reference Proteome 全蛋白组反向搜索；先取原始 Reverse_Best_Hit 再判质量；Strict_RBH 要求反向最佳精确等于 Forward_Reference_ID 且反向质量合格（允许一个参考对应多个候选），其余 Non-RBH 关系全部保留</td></tr>
</tbody></table>

{warn_block}

<h2>汇总</h2>
<table><tbody>
<tr><th>物种数</th><td>{tot['n_species']}</td></tr>
<tr><th>参考文件基因数</th><td>{tot['n_reference']}</td></tr>
<tr><th>原始命中</th><td>{tot['n_raw_hits']}</td></tr>
<tr><th>同对去重</th><td>{tot['n_deduped']}</td></tr>
<tr><th>被阈值筛掉</th><td>{tot['n_filtered_by_threshold']}</td></tr>
<tr><th>保留条目截断</th><td>{tot['n_removed_by_retained_limit']}</td></tr>
<tr><th>第一轮命中</th><td>{tot['n_forward_hits']}</td></tr>
<tr><th>第一轮候选基因</th><td>{tot['n_reverse_candidates']}</td></tr>
<tr><th>反向后剩余基因</th><td>{tot['n_reverse_valid']}</td></tr>
<tr><th>反向剔除基因</th><td>{tot['n_removed_by_reverse']}</td></tr>
<tr><th>家族成员关系</th><td>{tot['n_members']}</td></tr>
<tr><th>唯一成员蛋白</th><td>{tot['n_unique_proteins']}</td></tr>
</tbody></table>

<h2>各物种成员统计</h2>
{summary_tbl}

<h2>各物种检索过程</h2>
{per_tbl}

<h2>参数</h2>
<table><tbody>{kv_rows(par)}</tbody></table>

<h2>阈值</h2>
{thr_tbl}

<h2>外部工具</h2>
<table><tbody>{kv_rows({k: v for k, v in tools.items() if k != 'blast_columns'})}</tbody></table>

<h2>说明</h2>
{note_block}

</body></html>
"""


def write(rep: dict[str, object], out_dir: str | Path) -> tuple[Path, Path]:
    """写 JSON + HTML，返回两个路径。"""
    d = Path(out_dir)
    d.mkdir(parents=True, exist_ok=True)
    jp = d / OUT_FILES["report_json"]
    hp = d / OUT_FILES["report_html"]
    jp.write_text(json.dumps(rep, ensure_ascii=False, indent=2) + "\n",
                  encoding="utf-8", newline="\n")
    hp.write_text(render_html(rep), encoding="utf-8", newline="\n")
    return jp, hp


__all__ = ["build_report", "render_html", "write"]

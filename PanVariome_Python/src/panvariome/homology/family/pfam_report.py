"""B2（Pfam HMM）的结构化报告与自包含 HTML。

沿用 B1 报告的两条硬规则：JSON 字段稳定（测试直接断言）、HTML 无外部资源。

B2 报告必须能回答 B1 不需要回答的问题
--------------------------------------
* **用的是哪个模型、带不带 GA** —— 同样的蛋白组，Pkinase 与 Pkinase_Tyr 的
  结果完全不同；不带 GA 的自建模型和带 GA 的 Pfam 模型，筛选口径也不同。
* **GA 到底生效了没有** —— `ga_policy=auto` 时可能因为混合模型退回 E-value。
  这个决定必须出现在报告里，否则读者无法复现。
* **partial_domain 有多少** —— 这是 B2 独有的、最容易被误读的一类：结构域在，
  但只覆盖一部分模型。数字上它们是「成员」，证据上它们不是。
"""

from __future__ import annotations

import html
import json
from pathlib import Path

from panvariome.integrations import hmmer

from .domain_filter import LEVEL_HIGH, LEVEL_LOW, LEVEL_PARTIAL
from .hmm_model import HmmModel
from .pfam_search import METHOD, OUT_FILES, PfamSearchConfig, SearchRecord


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


def build_report(
    *,
    version: str,
    cfg: PfamSearchConfig,
    model_sets: list[tuple[Path, list[HmmModel], bool]],
    model_accessions: dict[str, str],
    records: list[SearchRecord],
    members,
    domains,
    summary,
    elapsed: float,
    warnings: list[str],
) -> dict[str, object]:
    p = cfg.params
    notes: list[str] = []

    n_models = sum(len(models) for _, models, _ in model_sets)
    n_ga = sum(1 for _, models, _ in model_sets for m in models if m.has_ga)
    applied = [str(mf) for mf, _, cut in model_sets if cut]

    if n_ga == 0:
        notes.append(
            "所有模型都没有 GA 阈值（自建模型常见），本次筛选完全依赖 "
            "-E/--domE 与 E-value 判据。Pfam 官方模型一般带 GA；"
            "若能拿到带 GA 的模型，建议优先使用（任务书第七节）。")
    elif applied:
        notes.append(
            f"{len(applied)} 个模型文件按 GA 阈值筛选（hmmsearch --cut_ga），"
            f"显著性由模型自带的 gathering threshold 裁决，"
            f"本程序的 E-value 阈值不参与显著性判定，只记录在参数里供复现。")
    if n_ga and len(applied) < len(model_sets):
        notes.append(
            "部分模型文件未使用 GA（模型不全带 GA 或 ga_policy=ignore），"
            "这些文件走 E-value 判据 —— 同一份报告里两种判据并存时，"
            "跨文件的 `Bit_Score` 不可直接比较。")

    if p.min_hmm_coverage <= 0:
        notes.append(
            "min_hmm_coverage = 0：不区分 high_confidence 与 partial_domain，"
            "所有显著命中都会被标成 high_confidence。片段命中会混进成员表。")

    lv = members["Evidence_Level"].value_counts() if len(members) else {}
    n_partial = int(lv.get(LEVEL_PARTIAL, 0))
    if n_partial:
        notes.append(
            f"有 {n_partial} 条 partial_domain：结构域显著，但只覆盖了模型的一部分。"
            f"它们保留了（可能是真实的截短/融合蛋白），但不应与 high_confidence "
            f"同等对待。")

    notes.append(
        "`Identity` 列为空是刻意的：profile HMM 没有序列 identity，"
        "拿 coverage 顶替会让下游误以为两者可比。"
        "`Method` 恒为 pfam_hmm，与 B1 的 blastp_family 不可混算。")
    notes.append(
        "证据等级（Evidence_Level）描述的是**结构域证据强度**，"
        "不等于家族成员资格，更不等于功能已验证。")

    totals = {
        "n_models": int(n_models),
        "n_models_with_ga": int(n_ga),
        "n_model_files": len(model_sets),
        "n_species": len(cfg.targets),
        "n_seq_hits": int(sum(r.n_seq_hits for r in records)),
        "n_dom_hits": int(sum(r.n_dom_hits for r in records)),
        "n_members": int(len(members)),
        "n_unique_proteins": int(members["Protein_ID"].nunique()) if len(members) else 0,
        "n_high_confidence": int(lv.get(LEVEL_HIGH, 0)),
        "n_partial_domain": n_partial,
        "n_low_confidence": int(lv.get(LEVEL_LOW, 0)),
    }

    tools = {"hmmsearch": hmmer.version_info(
        extra=cfg.extra_tools).get("hmmsearch") or "未探测到"}

    return {
        "module": "homology.family_pfam",
        "version": version,
        "mode": "pfam",
        "method": METHOD,
        "family_name": p.family_name,
        "elapsed_seconds": round(elapsed, 2),
        "inputs": {
            "models": [
                {
                    "file": str(mf),
                    "models": [
                        {"name": m.name, "accession": m.accession,
                         "length": m.length, "has_ga": m.has_ga,
                         "ga": list(m.ga) if m.ga else None}
                        for m in models
                    ],
                    "cut_ga": cut,
                }
                for mf, models, cut in model_sets
            ],
            "targets": [
                {"species": tp.species, "path": str(tp.path),
                 "mapping": str(tp.mapping) if tp.mapping else ""}
                for tp in cfg.targets
            ],
        },
        "ga": {
            "policy": p.ga_policy,
            "applied_files": applied,
            "n_models_with_ga": int(n_ga),
            "n_models": int(n_models),
        },
        "params": {
            "report_evalue": p.report_evalue,
            "report_dom_evalue": p.report_dom_evalue,
            "threads": p.threads,
            "timeout": p.timeout,
            "ga_policy": p.ga_policy,
        },
        "thresholds": p.as_dict(),
        "totals": totals,
        "per_search": [r.as_dict() for r in records],
        "summary": summary.to_dict("records") if len(summary) else [],
        "tools": tools,
        "warnings": warnings,
        "notes": notes,
        "outputs": dict(OUT_FILES),
        "model_accessions": dict(model_accessions),
    }


def render_html(rep: dict[str, object]) -> str:
    """渲染成自包含 HTML（无 CDN、无 <script src>）。"""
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
    ga = rep["ga"]  # type: ignore[index]
    par = rep["params"]  # type: ignore[index]
    thr = rep["thresholds"]  # type: ignore[index]
    tools = rep["tools"]  # type: ignore[index]
    per = rep["per_search"]  # type: ignore[index]
    sum_rows = rep.get("summary") or []  # type: ignore[union-attr]
    warns = rep.get("warnings") or []  # type: ignore[union-attr]
    notes = rep.get("notes") or []  # type: ignore[union-attr]
    targets = inp["targets"]  # type: ignore[index]

    model_rows: list[list[object]] = []
    for f in inp["models"]:  # type: ignore[union-attr]
        for m in f["models"]:
            model_rows.append([
                Path(f["file"]).name, m["name"], m["accession"], m["length"],
                m["has_ga"], "、".join(str(x) for x in m["ga"]) if m["ga"] else "—",
                f["cut_ga"],
            ])
    model_tbl = table(
        ["文件", "模型", "Accession", "模型长度", "有 GA", "GA 阈值", "本次用 GA"],
        model_rows) if model_rows else "<p class='muted'>没有模型。</p>"

    summary_tbl = table(
        ["物种", "模型", "Pfam", "成员关系", "唯一蛋白", "high", "partial", "low",
         "平均 HMM 覆盖%", "平均蛋白覆盖%", "平均 BitScore"],
        [[r.get("Species"), r.get("Model"), r.get("Pfam_ID"), r.get("N_Members"),
          r.get("N_Unique_Proteins"), r.get("N_High_Confidence"),
          r.get("N_Partial_Domain"), r.get("N_Low_Confidence"),
          r.get("Mean_HMM_Coverage"), r.get("Mean_Protein_Coverage"),
          r.get("Mean_Bit_Score")] for r in sum_rows],
    ) if sum_rows else "<p class='muted'>没有任何命中通过报告阈值。</p>"

    per_tbl = table(
        ["模型文件", "模型", "物种", "序列级命中", "domain 行", "high", "partial",
         "low", "用 GA", "耗时(s)"],
        [[Path(str(s["model_file"])).name, s["models"], s["species"],
          s["n_seq_hits"], s["n_domain_hits"], s["n_high_confidence"],
          s["n_partial_domain"], s["n_low_confidence"], s["ga_applied"],
          s["seconds"]] for s in per],  # type: ignore[union-attr]
    ) if per else ""

    gate = thr["gate"]  # type: ignore[index]
    cov = thr["coverage"]  # type: ignore[index]
    thr_rows: list[list[object]] = []
    for k, v in gate.items():  # type: ignore[union-attr]
        thr_rows.append([k, v.get("value"), v.get("enabled", True), v.get("kind")])
    for k, v in cov.items():  # type: ignore[union-attr]
        thr_rows.append([k, v.get("value"), v.get("enabled", True), v.get("kind")])
    thr_tbl = table(["阈值", "取值", "是否启用", "口径"], thr_rows)

    if warns:
        items = "".join(f"<li>{e(str(w))}</li>" for w in warns)
        warn_block = f'<div class="warn"><b>需要人工确认的项</b><ul>{items}</ul></div>'
    else:
        warn_block = ('<div class="ok"><b>检查通过</b>'
                      "<p>所有模型在全部目标物种中都有命中，无异常。</p></div>")

    note_block = ""
    if notes:
        note_block = "<ul class='notes'>" + "".join(
            f"<li>{e(str(n))}</li>" for n in notes) + "</ul>"

    ga_tbl = kv_rows({
        "GA 策略": ga["policy"],
        "带 GA 的模型": f"{ga['n_models_with_ga']} / {ga['n_models']}",
        "实际使用 GA 的文件": ("、".join(Path(x).name for x in ga["applied_files"])
                        if ga["applied_files"] else "无（全部走 E-value）"),
    })

    return f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>Pfam 家族鉴定报告 · {e(str(rep['family_name']))}</title>
<style>
:root{{--fg:#1f2328;--muted:#656d76;--line:#d0d7de;--bg:#fff;--warn-bg:#fff8c5;--warn-line:#d4a72c;--ok-bg:#dafbe1;--ok-line:#4ac26b}}
*{{box-sizing:border-box}}
body{{margin:0;padding:32px 28px;font:14px/1.65 -apple-system,"Segoe UI","Microsoft YaHei",sans-serif;color:var(--fg);background:var(--bg);max-width:1120px}}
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
.notes li{{margin:5px 0}}
.muted{{color:var(--muted)}}
code{{background:#f6f8fa;padding:1px 5px;border-radius:3px;font-size:12px}}
</style></head><body>

<h1>Pfam HMM 家族鉴定报告</h1>
<div class="sub">家族 <b>{e(str(rep['family_name']))}</b> ·
方法 <code>{e(str(rep['method']))}</code> ·
{len(targets)} 个物种 · {tot['n_models']} 个模型 ·
耗时 {e(str(rep['elapsed_seconds']))} s ·
PanVariome {e(str(rep['version']))}</div>

{warn_block}

<table><tbody>
<tr><th>目标物种</th><td>{e("、".join(str(t['species']) for t in targets))}</td></tr>
<tr><th>判定口径</th><td>结构域显著性 + 模型覆盖度；保留全部命中（含 partial_domain）</td></tr>
<tr><th>与 B1 的区别</th><td>本报告是 <code>pfam_hmm</code>，不与 <code>blastp_family</code> 合并统计</td></tr>
</tbody></table>

<h2>模型与 GA 阈值</h2>
{model_tbl}
<table><tbody>{ga_tbl}</tbody></table>

<h2>汇总</h2>
<table><tbody>
<tr><th>序列级命中</th><td>{tot['n_seq_hits']}</td></tr>
<tr><th>domain 行</th><td>{tot['n_dom_hits']}</td></tr>
<tr><th>家族成员关系</th><td>{tot['n_members']}</td></tr>
<tr><th>唯一成员蛋白</th><td>{tot['n_unique_proteins']}</td></tr>
<tr><th>high_confidence</th><td>{tot['n_high_confidence']}</td></tr>
<tr><th>partial_domain</th><td>{tot['n_partial_domain']}</td></tr>
<tr><th>low_confidence</th><td>{tot['n_low_confidence']}</td></tr>
</tbody></table>

<h2>各物种 × 模型</h2>
{summary_tbl}

<h2>检索过程</h2>
{per_tbl}

<h2>参数</h2>
<table><tbody>{kv_rows(par)}</tbody></table>

<h2>阈值</h2>
{thr_tbl}

<h2>外部工具</h2>
<table><tbody>{kv_rows(tools)}</tbody></table>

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

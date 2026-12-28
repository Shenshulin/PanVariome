"""Phase 4：B1 / B2 项目级矩阵与报告（方案 A）。

设计边界
--------
* B1 与 B2 的矩阵和报告**完全分开**，不共用一个会丢字段的统一结果表；
* 只消费各基因组已落盘的 B1/B2 结果，不重跑、不改任何原始分类字段；
* B2 的 High/Partial/Low 原始证据等级逐格保留，不折算成统一置信度；
* 原始判定原因 `interpretation` 是 B2 内部列、底层未落盘 —— 按方案 A
  不在结果表里虚构列，只在 `run_metadata.json` 里记录参数与证据摘要。
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any, Mapping, Sequence

import pandas as pd

from ... import __version__
from ..core.models import (
    STATUS_PARTIAL, STATUS_SUCCEEDED, AnalysisRun, MultiGenomeProject,
)
from ..family.sequence_search import (
    FAMILY_SUMMARY_COLUMNS,
    deduplicate_relationships,
    summarize_family_genes,
    summarize_family_proteins,
    summarize_family_relationships,
)
from ..modes.common import write_mode_df

B1_HITS = "sequence_hits.tsv"
B1_MATRIX_PRESENCE = "family_presence_matrix.tsv"
B1_MATRIX_GENE = "family_gene_matrix.tsv"
B1_MATRIX_STRICT = "strict_rbh_presence_matrix.tsv"
B1_MATRIX_CANDIDATE = "candidate_presence_matrix.tsv"

RBH_STRICT = "Strict_RBH"
RBH_NON_FAMILY_MEMBER = "Non_RBH_Family"
RBH_NON_FAMILY = "Non_RBH_NonFamily"
RBH_UNRESOLVED = "Reverse_Unresolved"
RBH_LOW_QUALITY = "Reverse_Low_Quality"
RBH_FORWARD_ONLY = "Forward_Only"
B1_CANDIDATE_STATUSES = frozenset({RBH_STRICT, RBH_NON_FAMILY_MEMBER})
B1_OK_STATUSES = frozenset({STATUS_SUCCEEDED, STATUS_PARTIAL})
B2_HITS = "pfam_hits.tsv"
B2_DOMAINS = "domain_evidence.tsv"
B2_MATRIX_PRESENCE = "pfam_presence_matrix.tsv"
B2_MATRIX_DOMAIN = "pfam_domain_matrix.tsv"
B2_MATRIX_EVIDENCE = "pfam_evidence_matrix.tsv"
STATS = "genome_statistics.tsv"


def _read(path: Path, columns: Sequence[str]) -> pd.DataFrame:
    if not path.is_file():
        return pd.DataFrame(columns=list(columns))
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    for col in columns:
        if col not in df.columns:
            df[col] = ""
    return df.loc[:, list(columns)]


def _presence(per_genome: Mapping[str, pd.DataFrame],
              keys: Sequence[str], key_col: str,
              genome_ids: Sequence[str]) -> pd.DataFrame:
    out = pd.DataFrame(0, index=list(dict.fromkeys(keys)), columns=list(genome_ids), dtype=int)
    out.index.name = key_col
    for gid, df in per_genome.items():
        if gid not in out.columns or df.empty or key_col not in df:
            continue
        for value in set(df[key_col].astype(str)):
            if value and value in out.index:
                out.at[value, gid] = 1
    return out.reset_index()


def _gene_matrix(per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str]) -> pd.DataFrame:
    """B1: Reference_ID × Genome，格 = 该参考在该基因组的最佳 Reference_Rank 与家族名。"""
    rows: list[dict[str, Any]] = []
    for gid in genome_ids:
        df = per_genome.get(gid, pd.DataFrame())
        if df.empty:
            continue
        for ref, grp in df.groupby("Reference_ID", sort=False):
            rank = (pd.to_numeric(grp["Reference_Rank"], errors="coerce").min()
                    if "Reference_Rank" in grp else float("nan"))
            rows.append({
                "Reference_ID": str(ref), "Genome_ID": gid,
                "Family": str(grp["Family"].iloc[0]) if "Family" in grp else "",
                "Best_Reference_Rank": ("" if pd.isna(rank) else int(rank)),
                "N_Members": int(len(grp)),
            })
    if not rows:
        return pd.DataFrame(columns=["Reference_ID", "Genome_ID", "Family",
                                     "Best_Reference_Rank", "N_Members"])
    return pd.DataFrame(rows)


def _gene_id_values(df: pd.DataFrame) -> pd.Series:
    if "Gene_ID" not in df:
        return pd.Series([""] * len(df), dtype=object, index=df.index)
    return df["Gene_ID"].astype(str).str.strip()


def _target_id_values(df: pd.DataFrame) -> pd.Series:
    if "Target_ID" in df:
        return df["Target_ID"].astype(str).str.strip()
    if "Protein_ID" in df:
        return df["Protein_ID"].astype(str).str.strip()
    return pd.Series([""] * len(df), dtype=object, index=df.index)


def _genome_status(run: AnalysisRun, gid: str) -> str:
    gr = run.genome_runs.get(gid)
    return str(getattr(gr, "status", "") or "") if gr is not None else "not_run"


def _gene_presence_pairs(
    df: pd.DataFrame, statuses: frozenset[str],
) -> set[tuple[str, str]]:
    if df.empty or "RBH_Status" not in df or "Family" not in df:
        return set()
    status = df["RBH_Status"].astype(str)
    gene = _gene_id_values(df)
    family = df["Family"].astype(str).str.strip()
    mask = status.isin(statuses) & (gene != "") & (family != "")
    return set(zip(family[mask], gene[mask]))


def _gene_presence_matrix(
    per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str],
    statuses: frozenset[str], run: AnalysisRun,
) -> pd.DataFrame:
    """Family + Gene_ID × Genome 的 0/1 矩阵。

    失败/未运行 Genome 的格子留空，不用 0 冒充“分析后不存在”。
    """
    ok = {gid: _genome_status(run, gid) in B1_OK_STATUSES for gid in genome_ids}
    pairs = sorted({
        pair
        for gid in genome_ids if ok[gid]
        for pair in _gene_presence_pairs(per_genome.get(gid, pd.DataFrame()), statuses)
    })
    index = pd.MultiIndex.from_tuples(pairs, names=["Family", "Gene_ID"])
    out = pd.DataFrame(index=index, columns=list(genome_ids), dtype=object)
    for gid in genome_ids:
        out[gid] = "" if not ok[gid] else 0
    for gid in genome_ids:
        if not ok[gid]:
            continue
        for family, gene in _gene_presence_pairs(
                per_genome.get(gid, pd.DataFrame()), statuses):
            out.loc[(family, gene), gid] = 1
    return out.reset_index()


def _b1_gene_matrix_counts(
    per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str],
    run: AnalysisRun,
    candidate_statuses: frozenset[str] = B1_CANDIDATE_STATUSES,
) -> dict[str, dict[str, object]]:
    out: dict[str, dict[str, object]] = {}
    for gid in genome_ids:
        df = per_genome.get(gid, pd.DataFrame())
        status = (df["RBH_Status"].astype(str) if "RBH_Status" in df
                  else pd.Series([""] * len(df), dtype=object, index=df.index))
        gene = _gene_id_values(df)
        target = _target_id_values(df)
        strict = status == RBH_STRICT
        candidate = status.isin(candidate_statuses)
        status_text = _genome_status(run, gid)
        out[gid] = {
            "matrix_status": status_text if status_text in B1_OK_STATUSES else "not_analyzed",
            "n_strict_rbh_genes": int(gene[strict & (gene != "")].nunique()),
            "n_candidate_genes": int(gene[candidate & (gene != "")].nunique()),
            "n_strict_rbh_missing_gene_proteins": int(target[strict & (gene == "")].nunique()),
            "n_candidate_missing_gene_proteins": int(target[candidate & (gene == "")].nunique()),
        }
    return out


def _check_gene_matrix_subset(
    per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str],
    run: AnalysisRun,
    candidate_statuses: frozenset[str] = B1_CANDIDATE_STATUSES,
) -> list[str]:
    warnings: list[str] = []
    for gid in genome_ids:
        if _genome_status(run, gid) not in B1_OK_STATUSES:
            continue
        df = per_genome.get(gid, pd.DataFrame())
        strict = _gene_presence_pairs(df, frozenset({RBH_STRICT}))
        candidate = _gene_presence_pairs(df, candidate_statuses)
        extra = strict - candidate
        if extra:
            preview = "、".join(f"{f}:{g}" for f, g in sorted(extra)[:5])
            warnings.append(f"[{gid}] Strict RBH 不在 Candidate 集合内：{preview}")
    return warnings


def _domain_matrix(per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str]) -> pd.DataFrame:
    """B2: Pfam_ID × Genome，格 = 唯一域数（domain 级，不去重证据等级）。"""
    if not any(not df.empty for df in per_genome.values()):
        return pd.DataFrame(columns=["Pfam_ID", *genome_ids])
    ids = sorted({str(v) for df in per_genome.values() if not df.empty and "Pfam_ID" in df
                  for v in df["Pfam_ID"].astype(str) if v})
    out = pd.DataFrame(0, index=ids, columns=list(genome_ids), dtype=int)
    out.index.name = "Pfam_ID"
    for gid, df in per_genome.items():
        if gid not in out.columns or df.empty or "Pfam_ID" not in df:
            continue
        for pfam, grp in df.groupby("Pfam_ID", sort=False):
            if str(pfam) in out.index:
                out.at[str(pfam), gid] = int(len(grp))
    return out.reset_index()


def _evidence_matrix(per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str]) -> pd.DataFrame:
    """B2: Protein_ID × Genome，格 = 原始 High/Partial/Low（不加权、不合并）。"""
    rows: list[dict[str, Any]] = []
    for gid in genome_ids:
        df = per_genome.get(gid, pd.DataFrame())
        if df.empty or "Evidence_Level" not in df:
            continue
        for protein, grp in df.groupby("Protein_ID", sort=False):
            levels = sorted({str(x) for x in grp["Evidence_Level"].astype(str) if x})
            rows.append({"Protein_ID": str(protein), "Genome_ID": gid,
                         "Evidence_Level": "|".join(levels),
                         "Pfam_ID": "|".join(sorted({str(x) for x in grp.get("Pfam_ID", [])
                                                     if str(x)}))})
    if not rows:
        return pd.DataFrame(columns=["Protein_ID", "Genome_ID", "Evidence_Level", "Pfam_ID"])
    return pd.DataFrame(rows)


def _stats(per_genome: Mapping[str, pd.DataFrame], run: AnalysisRun,
           genome_meta: Mapping[str, Mapping[str, str]]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for gid, gr in run.genome_runs.items():
        df = per_genome.get(gid, pd.DataFrame())
        counts = df["Evidence_Level"].value_counts().to_dict() if "Evidence_Level" in df else {}
        rows.append({
            "Genome_ID": gid,
            "n_proteins": genome_meta.get(gid, {}).get("n_proteins", ""),
            "n_results": int(len(df)),
            "n_high": int(counts.get("high_confidence", 0)),
            "n_partial": int(counts.get("partial_domain", 0)),
            "n_low": int(counts.get("low_confidence", 0)),
            "status": gr.status,
            "error_message": gr.error_message,
        })
    return pd.DataFrame(rows)


def _reference_gene_count(reference_manifest: Mapping[str, Any]) -> int:
    """参考 FASTA 的基因/序列数；B1 manifest 写 `n_records`。"""
    total = 0
    for item in reference_manifest.get("references") or ():
        if not isinstance(item, Mapping):
            continue
        value = item.get("n_records", item.get("n_sequences", 0))
        try:
            total += int(value or 0)
        except (TypeError, ValueError):
            continue
    return total


def _b1_round_counts(
    per_result: Mapping[str, Any],
    per_genome: Mapping[str, pd.DataFrame],
    genome_ids: Sequence[str],
) -> dict[str, dict[str, int]]:
    """按 Genome 汇总第一轮与反向验证后的计数。

    来自每个参考 FASTA 的 `family_report.json`；同一基因命中多个参考文件时会
    按参考累计，所以字段明确命名为「命中/关系」而不是唯一基因数。
    """
    zeros = {
        "n_first_round_hits": 0,
        "n_first_round_genes": 0,
        "n_reverse_kept_genes": 0,
        "n_unique_remaining_genes": 0,
        "n_reverse_removed_genes": 0,
        "n_final_members": 0,
    }
    out = {gid: dict(zeros) for gid in genome_ids}
    for gid, rows in per_result.items():
        if gid not in out:
            continue
        for item in rows or ():
            if not isinstance(item, Mapping):
                continue
            report = item.get("report") or {}
            if not isinstance(report, Mapping):
                continue
            for spc in report.get("per_species") or ():
                if not isinstance(spc, Mapping) or str(spc.get("species")) != gid:
                    continue
                out[gid]["n_first_round_hits"] += int(spc.get("n_forward_hits") or 0)
                out[gid]["n_first_round_genes"] += int(spc.get("n_reverse_candidates") or 0)
                out[gid]["n_reverse_kept_genes"] += int(spc.get("n_reverse_valid") or 0)
                out[gid]["n_reverse_removed_genes"] += int(spc.get("n_removed_by_reverse") or 0)
        df = per_genome.get(gid, pd.DataFrame())
        out[gid]["n_final_members"] = int(len(df))
        out[gid]["n_unique_remaining_genes"] = (
            int(df["Protein_ID"].nunique()) if len(df) and "Protein_ID" in df else 0)
    return out


def _b1_statistics(
    per_genome: Mapping[str, pd.DataFrame], run: AnalysisRun,
    genome_meta: Mapping[str, Mapping[str, str]], rounds: Mapping[str, Mapping[str, int]],
) -> pd.DataFrame:
    base = _stats(per_genome, run, genome_meta)
    if base.empty:
        return base
    for column in ("n_first_round_hits", "n_first_round_genes",
                   "n_reverse_kept_genes", "n_unique_remaining_genes",
                   "n_reverse_removed_genes"):
        base[column] = base["Genome_ID"].map(
            lambda gid, c=column: rounds.get(str(gid), {}).get(c, 0)).astype(int)
    return base


#: HTML 展示的 Genome 级统计项。统计单位在标签中显式区分：
#: Relationship = 逐条 Reference—Target 关系；Protein = Target_ID 唯一值；
#: Gene = Gene_ID 唯一值（缺失 Gene_ID 不计入）。
B1_GENOME_STAT_FIELDS: tuple[tuple[str, str, str], ...] = (
    ("Reference_Protein_Count", "参考蛋白数", " Protein"),
    ("Forward_Relationship_Count", "正向关系数", "Relationship"),
    ("Strict_RBH_Relationship_Count", "Strict RBH 关系数", "Relationship"),
    ("Non_RBH_Family_Relationship_Count", "Non-RBH Family 关系数", "Relationship"),
    ("Non_RBH_NonFamily_Relationship_Count", "Non-RBH NonFamily 关系数", "Relationship"),
    ("Reverse_Unresolved_Relationship_Count", "Reverse Unresolved 关系数", "Relationship"),
    ("Reverse_Low_Quality_Relationship_Count", "Reverse Low Quality 关系数", "Relationship"),
    ("Forward_Only_Relationship_Count", "Forward Only 关系数", "Relationship"),
    ("Forward_Unique_Protein_Count", "正向唯一蛋白数", "Protein"),
    ("Strict_RBH_Unique_Protein_Count", "Strict RBH 唯一蛋白数", "Protein"),
    ("Family_Candidate_Unique_Protein_Count", "Family Candidate 唯一蛋白数", "Protein"),
    ("Forward_Unique_Gene_Count", "正向唯一基因数", "Gene"),
    ("Strict_RBH_Unique_Gene_Count", "Strict RBH 唯一基因数", "Gene"),
    ("Family_Candidate_Unique_Gene_Count", "Family Candidate 唯一基因数", "Gene"),
    ("Strict_RBH_Missing_Gene_Protein_Count", "Strict RBH 缺 Gene_ID 蛋白数", "Protein"),
    ("Candidate_Missing_Gene_Protein_Count", "Candidate 缺 Gene_ID 蛋白数", "Protein"),
)

#: RBH 分类统计类别。Family Candidate 固定为 Strict_RBH + Non_RBH_Family。
B1_RBH_CATEGORY_STATUSES: tuple[tuple[str, frozenset[str]], ...] = (
    ("Strict RBH", frozenset({RBH_STRICT})),
    ("Non-RBH Family", frozenset({RBH_NON_FAMILY_MEMBER})),
    ("Non-RBH NonFamily", frozenset({RBH_NON_FAMILY})),
    ("Reverse Unresolved", frozenset({RBH_UNRESOLVED})),
    ("Reverse Low Quality", frozenset({RBH_LOW_QUALITY})),
    ("Forward Only", frozenset({RBH_FORWARD_ONLY})),
    ("Family Candidate", B1_CANDIDATE_STATUSES),
)


def _int_or_none(value: Any) -> int | None:
    """缺失值保留为 None（HTML 显示 Not available），绝不伪装成 0。"""
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def b1_rbh_statistics(
    per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str],
    run: AnalysisRun, genome_meta: Mapping[str, Mapping[str, str]],
    rounds: Mapping[str, Mapping[str, int]],
    candidate_statuses: frozenset[str] = B1_CANDIDATE_STATUSES,
) -> dict[str, Any]:
    """按 Genome 与 RBH 分类组织已有结果统计。

    所有数值来自 `per_genome` 中已落盘的结果，统计口径直接复用 Phase 4.1/4.2
    的 `deduplicate_relationships` / `summarize_family_*` 纯函数，不重新判定 RBH、
    不新建统计体系。失败/未运行 Genome 标记为不可用，不写入伪装为 0 的统计。
    """
    genomes: dict[str, Any] = {}
    analyzable_frames: list[pd.DataFrame] = []
    for gid in genome_ids:
        gr = run.genome_runs.get(gid)
        status = str(getattr(gr, "status", "") or "") or "not_run"
        ok = status in B1_OK_STATUSES
        if not ok:
            genomes[gid] = {
                "analysis_status": status,
                "available": False,
                "counts": {},
            }
            continue
        df = per_genome.get(gid, pd.DataFrame())
        clean = deduplicate_relationships(df, family_name=str(gid))
        counts: dict[str, int | None] = {}
        counts.update(summarize_family_relationships(clean))
        counts.update(summarize_family_proteins(clean))
        counts.update(summarize_family_genes(clean))
        round_row = rounds.get(gid, {})
        counts["Reference_Protein_Count"] = _int_or_none(
            genome_meta.get(gid, {}).get("n_proteins"))
        counts["Strict_RBH_Missing_Gene_Protein_Count"] = round_row.get(
            "n_strict_rbh_missing_gene_proteins")
        counts["Candidate_Missing_Gene_Protein_Count"] = round_row.get(
            "n_candidate_missing_gene_proteins")
        genomes[gid] = {
            "analysis_status": status,
            "available": True,
            "counts": {k: _int_or_none(v) for k, v in counts.items()},
        }
        if len(df):
            analyzable_frames.append(df.copy())

    combined = (pd.concat(analyzable_frames, ignore_index=True)
                if analyzable_frames else pd.DataFrame())
    clean_all = deduplicate_relationships(combined, family_name="family")
    categories: dict[str, Any] = {}
    for label, statuses in B1_RBH_CATEGORY_STATUSES:
        if label == "Family Candidate":
            statuses = candidate_statuses
        if len(clean_all):
            status_values = clean_all["RBH_Status"].astype(str) if "RBH_Status" in clean_all else pd.Series(dtype=str)
            subset = clean_all[status_values.isin(statuses)]
        else:
            subset = clean_all
        categories[label] = {
            "rbh_statuses": sorted(statuses),
            "relationship_count": summarize_family_relationships(subset)["Forward_Relationship_Count"],
            "unique_protein_count": summarize_family_proteins(subset)["Forward_Unique_Protein_Count"],
            "unique_gene_count": summarize_family_genes(subset)["Forward_Unique_Gene_Count"],
        }
    return {"genomes": genomes, "categories": categories}


def _na(value: Any) -> str:
    return "Not available" if value is None or value == "" else str(value)


def _b1_html_document(
    payload: Mapping[str, Any], stats: Mapping[str, Any],
    matrix_files: Mapping[str, Path],
) -> str:
    """在现有项目报告基础上扩展 B1 视图；只读已有 payload/统计，不重算。"""
    run = payload.get("run") or {}
    project = payload.get("project") or {}
    config = payload.get("config") or {}
    reference_dataset = payload.get("reference_dataset") or {}
    manifest = payload.get("reference_manifest") or {}
    genomes = payload.get("genomes") or {}
    genome_stats = stats.get("genomes") or {}
    categories = stats.get("categories") or {}
    checks = payload.get("matrix_checks") or []
    definitions = payload.get("gene_presence_definitions") or {}
    refs = manifest.get("references") or []

    ok_ids = [gid for gid in genomes if genomes[gid].get("status") in B1_OK_STATUSES]
    unusable = len(genomes) - len(ok_ids)

    def esc(value: Any) -> str:
        return html.escape(str(value))

    overview_rows = [
        ("Run ID", _na(run.get("run_id"))),
        ("分析时间", _na(run.get("created_at") or run.get("completed_at"))),
        ("运行状态", _na(run.get("status"))),
        ("Reference Species", _na(
            (reference_dataset.get("labels") or [""])[0]
            if isinstance(reference_dataset.get("labels"), list)
            else config.get("reference_proteome_label"))),
        ("Reference Proteome", _na(config.get("reference_proteome"))),
        ("Family Reference", _na(
            ", ".join(str(r.get("family", "")) for r in refs if isinstance(r, Mapping))
            or (reference_dataset.get("files") or [""])[0])),
        ("Genome 总数", str(len(genomes))),
        ("成功分析 Genome 数", str(len(ok_ids))),
        ("失败/未运行/无结果 Genome 数", str(unusable)),
        ("Family 数量", str(len(refs))),
    ]
    overview_html = "".join(
        f"<tr><th>{esc(k)}</th><td>{esc(v)}</td></tr>" for k, v in overview_rows)

    stat_header = ("<tr><th>Genome_ID</th><th>Analysis Status</th>"
                   "<th>统计项</th><th>统计单位</th><th>数值</th></tr>")
    stat_rows: list[str] = []
    for gid, detail in genome_stats.items():
        if not detail.get("available"):
            stat_rows.append(
                f"<tr><td>{esc(gid)}</td><td>{esc(detail.get('analysis_status'))}</td>"
                f"<td colspan='3'>Not available（失败/未运行/无可用结果，不按 0 展示）</td></tr>")
            continue
        counts = detail.get("counts") or {}
        for key, label, unit in B1_GENOME_STAT_FIELDS:
            stat_rows.append(
                f"<tr><td>{esc(gid)}</td><td>{esc(detail.get('analysis_status'))}</td>"
                f"<td>{esc(label)}</td><td>{esc(unit)}</td>"
                f"<td>{esc(_na(counts.get(key)))}</td></tr>")
    stat_table = f"<table><thead>{stat_header}</thead><tbody>{''.join(stat_rows)}</tbody></table>"

    cat_header = ("<tr><th>分类</th><th>RBH_Status</th><th>Relationship Count</th>"
                  "<th>Unique Protein Count</th><th>Unique Gene Count</th></tr>")
    cat_rows = "".join(
        f"<tr><td>{esc(label)}</td><td>{esc(', '.join(item.get('rbh_statuses') or []))}</td>"
        f"<td>{esc(item.get('relationship_count'))}</td>"
        f"<td>{esc(item.get('unique_protein_count'))}</td>"
        f"<td>{esc(item.get('unique_gene_count'))}</td></tr>"
        for label, item in categories.items())
    cat_table = f"<table><thead>{cat_header}</thead><tbody>{cat_rows}</tbody></table>"

    matrix_links = "".join(
        f"<li><a href='{esc(path.name)}'>{esc(label)}</a></li>"
        for label, path in matrix_files.items() if path is not None)
    matrix_semantics = esc(str(definitions.get(
        "empty_cell", "genome not analyzed or failed")))
    candidate_definition = esc(str(definitions.get(
        "candidate", "RBH_Status in {Strict_RBH, Non_RBH_Family}")))
    checks_html = ("".join(f"<li>{esc(str(w))}</li>" for w in checks)
                   if checks else "<li>通过：Strict RBH Gene Set 是 Candidate Gene Set 的子集</li>")
    matrix_html = f"""<h2>Gene-level Presence Matrix</h2>
<ul>{matrix_links}</ul>
<p>行 = Family + Gene_ID；列 = Genome_ID。Strict RBH = 反向最佳精确等于正向参考基因
且质量合格（允许一个参考对应多个候选）；仅含 Strict_RBH。
Family Candidate = {candidate_definition}。</p>
<p>单元格语义：1 = 该 Genome 存在至少一个满足条件的 Gene_ID；
0 = 该 Genome 已成功分析但未检出；空字符串 = {matrix_semantics}。</p>
<h2>Matrix Checks</h2><ul>{checks_html}</ul>"""

    hits_html = ""
    hit_details = payload.get("hit_details") or []
    if hit_details:
        hit_columns = [
            "Forward_Reference_ID", "Target_ID", "Gene_ID", "Family",
            "Identity", "Query_Coverage", "E_value", "Reverse_Best_Hit",
            "Reverse_Identity", "Reverse_Query_Coverage", "Reverse_E_value",
            "Reverse_Quality_Passed", "RBH_Status", "Homology_Class",
        ]
        present = [c for c in hit_columns if any(c in row for row in hit_details)]
        head = "".join(f"<th>{esc(c)}</th>" for c in present)
        body = "".join(
            "<tr>" + "".join(f"<td>{esc(_na(row.get(c)))}</td>" for c in present) + "</tr>"
            for row in hit_details[:200])
        hits_html = (f"<h2>原始结果详情（前 {min(len(hit_details), 200)} 行）</h2>"
                     f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>")

    return f"""<!doctype html><html lang="zh"><head><meta charset="utf-8">
<title>PanHomo B1 项目报告</title>
<style>body{{font-family:system-ui,sans-serif;margin:2rem;color:#222}}
table{{border-collapse:collapse;width:100%;margin-bottom:1.5rem}}
th,td{{border:1px solid #ccc;padding:.35rem .6rem;text-align:left}}
h2{{margin-top:2rem}}</style></head><body>
<h1>PanHomo B1（Sequence-based Family Homology）项目报告</h1>
<p>版本 {esc(payload.get('software_version'))} · 数据口径：只读已落盘结果，不重新计算 BLAST / RBH</p>
<h2>项目分析概览</h2><table><tbody>{overview_html}</tbody></table>
<h2>Genome 级分析统计</h2>{stat_table}
<h2>RBH 分类统计</h2>{cat_table}
{matrix_html}
{hits_html}</body></html>"""


def _write_report(
    project: MultiGenomeProject, run: AnalysisRun, *, method: str,
    out_dir: Path, paths: dict[str, Path], per_genome: Mapping[str, pd.DataFrame],
    genome_meta: Mapping[str, Mapping[str, str]],
    reference_manifest: dict[str, Any], input_checks: Mapping[str, Any],
    extra: Mapping[str, Any],
    genome_rounds: Mapping[str, Mapping[str, int]] | None = None,
    b1_stats: Mapping[str, Any] | None = None,
    b1_hits: Sequence[Mapping[str, Any]] | None = None,
) -> dict[str, Path]:
    refs = reference_manifest.get("references") or []
    genomes: dict[str, dict[str, Any]] = {}
    for gid, gr in run.genome_runs.items():
        info: dict[str, Any] = {
            "status": gr.status, "current_stage": gr.current_stage,
            "error_message": gr.error_message,
            "n_results": int(len(per_genome.get(gid, pd.DataFrame()))),
        }
        if genome_rounds is not None:
            info.update(genome_rounds.get(gid, {}))
        genomes[gid] = info
    payload: dict[str, Any] = {
        "schema": f"panhomo-family-report/1-{method}",
        "software_version": __version__,
        "method": method,
        "project": {"project_id": project.project_id,
                    "project_name": project.project_name,
                    "n_genomes": project.n_genomes},
        "run": {"run_id": run.run_id, "status": run.status,
                "analysis_mode": run.analysis_mode,
                "created_at": run.created_at, "completed_at": run.completed_at},
        "config": run.config_snapshot,
        "reference_dataset": run.reference_dataset.to_dict(),
        "n_reference_files": len(refs),
        "n_reference_genes": _reference_gene_count(reference_manifest),
        "reference_manifest": reference_manifest,
        "input_checks": dict(input_checks),
        "genomes": genomes,
        "outputs": {k: str(v.name) for k, v in paths.items()},
        **({"b1_statistics": dict(b1_stats)} if b1_stats is not None else {}),
        **dict(extra),
    }
    name = "project_family_report" if method == "sequence" else "project_pfam_report"
    paths = dict(paths)
    paths["report_json"] = out_dir / f"{name}.json"
    paths["report_json"].write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if genome_rounds is not None:
        rows = "".join(
            f"<tr><td>{html.escape(gid)}</td><td>{html.escape(str(info['status']))}</td>"
            f"<td>{info.get('n_first_round_hits', 0)}</td>"
            f"<td>{info.get('n_first_round_genes', 0)}</td>"
            f"<td>{info.get('n_reverse_kept_genes', 0)}</td>"
            f"<td>{info.get('n_unique_remaining_genes', 0)}</td>"
            f"<td>{info.get('n_reverse_removed_genes', 0)}</td>"
            f"<td>{info['n_results']}</td>"
            f"<td>{html.escape(str(info['error_message']))}</td></tr>"
            for gid, info in payload["genomes"].items())
        header = ("<tr><th>Genome_ID</th><th>状态</th><th>第一轮命中</th>"
                  "<th>第一轮候选基因(按参考累计)</th><th>反向后剩余基因(按参考累计)</th>"
                  "<th>反向后唯一基因</th><th>反向剔除基因</th>"
                  "<th>最终成员关系</th><th>错误</th></tr>")
    else:
        rows = "".join(
            f"<tr><td>{html.escape(gid)}</td><td>{html.escape(info['status'])}</td>"
            f"<td>{info['n_results']}</td><td>{html.escape(info['error_message'])}</td></tr>"
            for gid, info in payload["genomes"].items())
        header = "<tr><th>Genome_ID</th><th>状态</th><th>结果数</th><th>错误</th></tr>"
    doc = f"""<!doctype html><html lang="zh"><head><meta charset="utf-8">
<title>PanHomo {method} 项目报告</title>
<style>body{{font-family:system-ui,sans-serif;margin:2rem;color:#222}}
table{{border-collapse:collapse;width:100%}}th,td{{border:1px solid #ccc;padding:.35rem .6rem}}</style>
</head><body><h1>PanHomo {html.escape(method)} 项目报告</h1>
<p>版本 {html.escape(str(__version__))} · 运行 {html.escape(run.run_id)} · 状态 {html.escape(run.status)}</p>
<p>参考文件数：{len(refs)} · 参考文件基因数：{payload['n_reference_genes']}</p>
<table><thead>{header}</thead>
<tbody>{rows}</tbody></table></body></html>"""
    if method == "sequence" and b1_stats is not None:
        payload["hit_details"] = [dict(row) for row in (b1_hits or [])]
        doc = _b1_html_document(payload, b1_stats, {
            "Strict RBH Gene Presence Matrix": paths.get("strict_presence"),
            "Family Candidate Gene Presence Matrix": paths.get("candidate_presence"),
        })
    paths["report_html"] = out_dir / f"{name}.html"
    paths["report_html"].write_text(doc, encoding="utf-8", newline="\n")
    return paths


def write_sequence_report(
    project: MultiGenomeProject, run: AnalysisRun, *, out_dir: Path,
    per_genome: Mapping[str, pd.DataFrame], genome_ids: Sequence[str],
    genome_meta: Mapping[str, Mapping[str, str]],
    reference_manifest: dict[str, Any], input_checks: Mapping[str, Any],
    per_result: Mapping[str, Any],
    candidate_statuses: frozenset[str] | None = None,
) -> dict[str, Path]:
    candidate_statuses = (B1_CANDIDATE_STATUSES if candidate_statuses is None
                          else frozenset(candidate_statuses))
    refs = [str(r.get("family", "")) for rows in per_result.values() for r in rows]
    presence = _presence(per_genome, refs, "Family", genome_ids)
    gene = _gene_matrix(per_genome, genome_ids)
    strict_matrix = _gene_presence_matrix(
        per_genome, genome_ids, frozenset({RBH_STRICT}), run)
    candidate_matrix = _gene_presence_matrix(
        per_genome, genome_ids, candidate_statuses, run)
    rounds = _b1_round_counts(per_result, per_genome, genome_ids)
    for gid, values in _b1_gene_matrix_counts(
            per_genome, genome_ids, run, candidate_statuses).items():
        rounds.setdefault(gid, {}).update(values)
    stats = _b1_statistics(per_genome, run, genome_meta, rounds)
    b1_stats = b1_rbh_statistics(
        per_genome, genome_ids, run, genome_meta, rounds, candidate_statuses)
    hit_columns = (
        "Forward_Reference_ID", "Target_ID", "Gene_ID", "Family",
        "Identity", "Query_Coverage", "E_value", "Reverse_Best_Hit",
        "Reverse_Identity", "Reverse_Query_Coverage", "Reverse_E_value",
        "Reverse_Quality_Passed", "RBH_Status", "Homology_Class",
    )
    b1_hits: list[dict[str, Any]] = []
    for gid in genome_ids:
        df = per_genome.get(gid, pd.DataFrame())
        if df.empty:
            continue
        subset = df[[c for c in hit_columns if c in df]].copy()
        subset.insert(0, "Genome_ID", gid)
        b1_hits.extend(subset.to_dict("records"))
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "presence": write_mode_df(presence, out_dir / B1_MATRIX_PRESENCE),
        "gene": write_mode_df(gene, out_dir / B1_MATRIX_GENE),
        "strict_presence": write_mode_df(strict_matrix, out_dir / B1_MATRIX_STRICT),
        "candidate_presence": write_mode_df(candidate_matrix, out_dir / B1_MATRIX_CANDIDATE),
        "statistics": write_mode_df(stats, out_dir / STATS),
    }
    return _write_report(project, run, method="sequence", out_dir=out_dir,
                         paths=paths, per_genome=per_genome, genome_meta=genome_meta,
                         reference_manifest=reference_manifest, input_checks=input_checks,
                         b1_stats=b1_stats, b1_hits=b1_hits,
                         extra={
                             "per_reference": dict(per_result),
                             "matrix_checks": _check_gene_matrix_subset(
                                 per_genome, genome_ids, run, candidate_statuses),
                             "gene_presence_definitions": {
                                 "strict": (
                                     "RBH_Status == Strict_RBH "
                                     "(Reverse_Best_Hit == Forward_Reference_ID and quality passed)"),
                                 "candidate": (
                                     "RBH_Status == Strict_RBH"
                                     if candidate_statuses == frozenset({RBH_STRICT})
                                     else "RBH_Status in {Strict_RBH, Non_RBH_Family}"),
                                 "empty_cell": "genome not analyzed or failed",
                             },
                         }, genome_rounds=rounds)


def write_pfam_report(
    project: MultiGenomeProject, run: AnalysisRun, *, out_dir: Path,
    members: Mapping[str, pd.DataFrame], domains: Mapping[str, pd.DataFrame],
    genome_ids: Sequence[str], genome_meta: Mapping[str, Mapping[str, str]],
    reference_manifest: dict[str, Any], input_checks: Mapping[str, Any],
    per_result: Mapping[str, Any],
) -> dict[str, Path]:
    pfams = sorted({str(v) for df in domains.values() if not df.empty and "Pfam_ID" in df
                    for v in df["Pfam_ID"].astype(str) if v})
    presence = _presence(members, pfams, "Pfam_ID", genome_ids)
    domain = _domain_matrix(domains, genome_ids)
    evidence = _evidence_matrix(members, genome_ids)
    stats = _stats(members, run, genome_meta)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "presence": write_mode_df(presence, out_dir / B2_MATRIX_PRESENCE),
        "domain": write_mode_df(domain, out_dir / B2_MATRIX_DOMAIN),
        "evidence": write_mode_df(evidence, out_dir / B2_MATRIX_EVIDENCE),
        "statistics": write_mode_df(stats, out_dir / STATS),
    }
    return _write_report(project, run, method="pfam", out_dir=out_dir,
                         paths=paths, per_genome=members, genome_meta=genome_meta,
                         reference_manifest=reference_manifest, input_checks=input_checks,
                         extra={"per_model": dict(per_result)})


__all__ = [
    "write_sequence_report", "write_pfam_report",
    "b1_rbh_statistics", "B1_GENOME_STAT_FIELDS", "B1_RBH_CATEGORY_STATUSES",
    "B1_HITS", "B1_MATRIX_PRESENCE", "B1_MATRIX_GENE",
    "B1_MATRIX_STRICT", "B1_MATRIX_CANDIDATE",
    "B2_HITS", "B2_DOMAINS",
]

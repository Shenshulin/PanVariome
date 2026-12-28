"""Phase 5：跨分析模式的统一项目级结果视图与报告。

只读取 Phase 2–4 已落盘的文件和证据整合结果；不重跑算法，不覆盖
`project_family_report.*` / `project_pfam_report.*`。
"""

from __future__ import annotations

import html
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path
from typing import Any

import pandas as pd

from ... import __version__
from ..core.models import MultiGenomeProject
from ..core.store import ProjectPaths
from ..evidence.models import EVIDENCE_KINDS
from ..evidence.project import (
    ExternalEvidenceInputs,
    ProjectEvidenceOutput,
    collect_project_evidence,
)
from ..genome.gene_protein_map import EXTENDED_MAPPING_NAME, read_mapping
from ..modes.common import write_mode_df

GENE_CATALOG = "project_gene_catalog.tsv"
EVIDENCE_MATRIX = "project_evidence_matrix.tsv"
EVIDENCE_DETAILS = "project_evidence_details.tsv"
GENOME_STATISTICS = "project_genome_statistics.tsv"
CROSS_GENOME_COMPARISON = "project_cross_genome_comparison.tsv"
REPORT_JSON = "project_report.json"
REPORT_HTML = "project_report.html"

CATALOG_COLUMNS: tuple[str, ...] = (
    "Project_ID", "Genome_ID", "Species", "Gene_ID", "Transcript_ID",
    "Protein_ID", "Original_Protein_ID", "Protein_Length", "Assembly",
    "Subgenome", "Annotation_Source", "Chromosome", "Source_File",
)
MATRIX_COLUMNS: tuple[str, ...] = (
    "Project_ID", "Genome_ID", "Gene_ID", "Protein_ID", "Run_IDs",
    "Evidence_Pair_Count", "Relation_Labels", *EVIDENCE_KINDS,
    "B2_Domain_Detail_Count", "Analysis_Status", "Note",
)
DETAILS_COLUMNS: tuple[str, ...] = (
    "Project_ID", "Run_ID", "Genome_ID", "Gene_ID", "Protein_ID", "Pair_ID",
    "Ref_ID", "Candidate_ID", "Evidence_Type", "Record_Type", "Source",
    "Source_Mode", "Method", "Status", "Result_JSON", "Details_JSON",
    "Source_File", "Created_At",
)
STATISTICS_COLUMNS: tuple[str, ...] = (
    "Project_ID", "Genome_ID", "n_genes", "n_proteins", "n_with_evidence",
    "n_b1_pairs", "n_b2_domain_details",
    *(f"n_{kind}_present" for kind in EVIDENCE_KINDS),
    *(f"n_{kind}_missing" for kind in EVIDENCE_KINDS),
    *(f"n_{kind}_not_run" for kind in EVIDENCE_KINDS),
    "analysis_status", "error_message", "result_files",
)
COMPARISON_COLUMNS: tuple[str, ...] = (
    "Project_ID", "Relation_Basis", "Relation_Key", "Genome_A", "Gene_A",
    "Protein_A", "Genome_B", "Gene_B", "Protein_B", "Evidence_Sources",
    "Source_File", "Note",
)

_STATUS_RANK = {"not_run": 0, "missing": 1, "present": 2}


@dataclass(slots=True)
class ProjectReportOutput:
    ok: bool = False
    project_id: str = ""
    out_dir: Path | None = None
    report_paths: dict[str, Path] = field(default_factory=dict)
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    evidence: ProjectEvidenceOutput | None = None
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "project_id": self.project_id,
            "out_dir": str(self.out_dir) if self.out_dir else "",
            "reports": {k: str(v) for k, v in self.report_paths.items()},
            "warnings": list(self.warnings),
            "evidence": self.evidence.to_dict() if self.evidence else {},
        }


def _empty_frame(columns: Sequence[str]) -> pd.DataFrame:
    return pd.DataFrame({c: pd.Series(dtype=object) for c in columns},
                        columns=list(columns))


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def _safe(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, pd.DataFrame):
        return {"columns": list(value.columns), "n_rows": int(len(value))}
    if isinstance(value, dict):
        return {str(k): _safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_safe(v) for v in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _detail_records(evidence: ProjectEvidenceOutput) -> list[dict[str, Any]]:
    return [row for row in evidence.details
            if str(row.get("Record_Type") or "evidence") == "evidence"]


def _analysis_status(evidence: ProjectEvidenceOutput, genome_id: str) -> str:
    states = [str(s.get("status") or "") for key, s in evidence.sources.items()
              if str(s.get("genome_id") or "") == genome_id]
    if any(state == "failed" for state in states):
        return "failed"
    if any(state == "partial" for state in states):
        return "partial"
    if any(state == "succeeded" for state in states):
        return "succeeded"
    return "not_run"


def _error_message(evidence: ProjectEvidenceOutput, genome_id: str) -> str:
    messages = [str(s.get("error_message") or "") for s in evidence.sources.values()
                if str(s.get("genome_id") or "") == genome_id
                and str(s.get("error_message") or "")]
    return "; ".join(dict.fromkeys(messages))


def build_gene_catalog(
    project: MultiGenomeProject,
    paths: ProjectPaths,
    *,
    genome_ids: Sequence[str] | None = None,
) -> pd.DataFrame:
    """从每个基因组唯一标准化映射表生成全基因目录。"""
    scope = list(genome_ids) if genome_ids is not None else project.genome_collection.genome_ids()
    rows: list[dict[str, Any]] = []
    for gid in scope:
        source = paths.genome_prepared(gid) / EXTENDED_MAPPING_NAME
        if source.is_file():
            df = read_mapping(source)
        else:
            df = _empty_frame(("Species", "Gene_ID", "Transcript_ID", "Protein_ID",
                               "Original_Protein_ID", "Protein_Length", "Assembly",
                               "Subgenome", "Annotation_Source", "Chromosome"))
        for row in df.to_dict(orient="records"):
            rows.append({
                "Project_ID": project.project_id,
                "Genome_ID": str(row.get("Genome_ID") or gid),
                "Species": str(row.get("Species") or ""),
                "Gene_ID": str(row.get("Gene_ID") or ""),
                "Transcript_ID": str(row.get("Transcript_ID") or ""),
                "Protein_ID": str(row.get("Protein_ID") or ""),
                "Original_Protein_ID": str(row.get("Original_Protein_ID") or ""),
                "Protein_Length": str(row.get("Protein_Length") or ""),
                "Assembly": str(row.get("Assembly") or ""),
                "Subgenome": str(row.get("Subgenome") or ""),
                "Annotation_Source": str(row.get("Annotation_Source") or ""),
                "Chromosome": str(row.get("Chromosome") or ""),
                "Source_File": str(source),
            })
    return pd.DataFrame(rows, columns=list(CATALOG_COLUMNS))


def build_evidence_details(evidence: ProjectEvidenceOutput) -> pd.DataFrame:
    rows = [{col: row.get(col, "") for col in DETAILS_COLUMNS}
            for row in evidence.details]
    return pd.DataFrame(rows, columns=list(DETAILS_COLUMNS))


def build_evidence_matrix(
    catalog: pd.DataFrame,
    evidence: ProjectEvidenceOutput,
) -> pd.DataFrame:
    """每个基因 × 七类证据状态；Gene_ID 只在 Genome_ID 内解释。"""
    records = _detail_records(evidence)
    keys: list[tuple[str, str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for row in catalog.to_dict(orient="records"):
        key = (str(row.get("Genome_ID") or ""), str(row.get("Gene_ID") or ""),
               str(row.get("Protein_ID") or ""))
        if key not in seen:
            seen.add(key)
            keys.append(key)
    for row in records:
        key = (str(row.get("Genome_ID") or ""), str(row.get("Gene_ID") or ""),
               str(row.get("Protein_ID") or ""))
        if key not in seen:
            seen.add(key)
            keys.append(key)

    by_key: dict[tuple[str, str, str], list[dict[str, Any]]] = {key: [] for key in keys}
    for row in records:
        key = (str(row.get("Genome_ID") or ""), str(row.get("Gene_ID") or ""),
               str(row.get("Protein_ID") or ""))
        by_key.setdefault(key, []).append(row)

    b2_counts: dict[tuple[str, str], int] = {}
    for row in evidence.details:
        if str(row.get("Record_Type") or "") == "pfam_domain":
            key = (str(row.get("Genome_ID") or ""), str(row.get("Protein_ID") or ""))
            b2_counts[key] = b2_counts.get(key, 0) + 1

    rows: list[dict[str, Any]] = []
    for gid, gene_id, protein_id in keys:
        subset = by_key.get((gid, gene_id, protein_id), [])
        statuses: dict[str, str] = {}
        for kind in EVIDENCE_KINDS:
            values = [str(r.get("Status") or "not_run") for r in subset
                      if str(r.get("Evidence_Type") or "") == kind]
            values = [v if v in _STATUS_RANK else "not_run" for v in values]
            statuses[kind] = (max(values, key=lambda s: _STATUS_RANK[s])
                              if values else "not_run")
        run_ids = sorted({str(r.get("Run_ID") or "") for r in subset if r.get("Run_ID")})
        relations: list[str] = []
        pair_count = len({str(r.get("Pair_ID") or "") for r in subset if r.get("Pair_ID")})
        for row in subset:
            try:
                extra = json.loads(str(row.get("Details_JSON") or "{}"))
            except json.JSONDecodeError:
                extra = {}
            label = str(extra.get("relation_label") or "")
            if label and label not in relations:
                relations.append(label)
        rows.append({
            "Project_ID": str(subset[0].get("Project_ID") or "") if subset else "",
            "Genome_ID": gid,
            "Gene_ID": gene_id,
            "Protein_ID": protein_id,
            "Run_IDs": ";".join(run_ids),
            "Evidence_Pair_Count": pair_count,
            "Relation_Labels": ";".join(relations),
            **statuses,
            "B2_Domain_Detail_Count": b2_counts.get((gid, protein_id), 0),
            "Analysis_Status": _analysis_status(evidence, gid),
            "Note": ("未检测到：分析已执行但无命中；不代表阴性"
                     if any(v == "missing" for v in statuses.values()) else ""),
        })
    return pd.DataFrame(rows, columns=list(MATRIX_COLUMNS))


def build_genome_statistics(
    project: MultiGenomeProject,
    catalog: pd.DataFrame,
    matrix: pd.DataFrame,
    evidence: ProjectEvidenceOutput,
) -> pd.DataFrame:
    records: list[dict[str, Any]] = []
    for gid in project.genome_collection.genome_ids():
        cat = catalog[catalog["Genome_ID"] == gid]
        mat = matrix[matrix["Genome_ID"] == gid]
        details = [r for r in _detail_records(evidence)
                   if str(r.get("Genome_ID") or "") == gid]
        b2 = [r for r in evidence.details
              if str(r.get("Record_Type") or "") == "pfam_domain"
              and str(r.get("Genome_ID") or "") == gid]
        b1_pairs = len({str(r.get("Pair_ID")) for r in details
                        if "family-sequence" in str(r.get("Source_Mode") or "").lower()})
        files = sorted({str(s.get("result_dir") or "") for s in evidence.sources.values()
                        if str(s.get("genome_id") or "") == gid and s.get("result_dir")})
        row: dict[str, Any] = {
            "Project_ID": project.project_id,
            "Genome_ID": gid,
            "n_genes": int(cat["Gene_ID"].replace("", pd.NA).nunique(dropna=True)),
            "n_proteins": int(cat["Protein_ID"].replace("", pd.NA).nunique(dropna=True)),
            "n_with_evidence": int(sum(any(str(mat_row.get(k)) == "present"
                                           for k in EVIDENCE_KINDS)
                                       for mat_row in mat.to_dict(orient="records"))),
            "n_b1_pairs": b1_pairs,
            "n_b2_domain_details": len(b2),
            "analysis_status": _analysis_status(evidence, gid),
            "error_message": _error_message(evidence, gid),
            "result_files": ";".join(files),
        }
        for kind in EVIDENCE_KINDS:
            for status in ("present", "missing", "not_run"):
                row[f"n_{kind}_{status}"] = int(
                    sum(str(mat_row.get(kind)) == status
                        for mat_row in mat.to_dict(orient="records")))
        records.append(row)
    return pd.DataFrame(records, columns=list(STATISTICS_COLUMNS))


def _relation_row(
    project_id: str,
    basis: str,
    key: str,
    left: Mapping[str, Any],
    right: Mapping[str, Any],
    source_file: str,
    note: str = "",
) -> dict[str, Any]:
    return {
        "Project_ID": project_id,
        "Relation_Basis": basis,
        "Relation_Key": key,
        "Genome_A": str(left.get("Genome_ID") or ""),
        "Gene_A": str(left.get("Gene_ID") or ""),
        "Protein_A": str(left.get("Protein_ID") or ""),
        "Genome_B": str(right.get("Genome_ID") or ""),
        "Gene_B": str(right.get("Gene_ID") or ""),
        "Protein_B": str(right.get("Protein_ID") or ""),
        "Evidence_Sources": ";".join(sorted({
            str(left.get("Source_Mode") or ""), str(right.get("Source_Mode") or "")
        } - {""})),
        "Source_File": source_file,
        "Note": note,
    }


def _pairs_for_basis(evidence: ProjectEvidenceOutput, basis: str) -> dict[str, list[dict[str, Any]]]:
    out: dict[str, list[dict[str, Any]]] = {}
    for row in _detail_records(evidence):
        mode = str(row.get("Source_Mode") or "").lower()
        kind = str(row.get("Evidence_Type") or "")
        match = (
            basis == "b1_family" and "family-sequence" in mode and kind == "sequence"
        ) or (
            basis == "gene_tree_pair" and kind == "gene_tree"
            and str(row.get("Status")) == "present"
        ) or (
            basis == "synteny_pair" and kind == "synteny"
            and str(row.get("Status")) == "present"
        )
        if not match:
            continue
        out.setdefault(str(row.get("Ref_ID") or ""), []).append(row)
    return out


def _og_rows(project_id: str, paths: Sequence[Path | str]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for raw in paths:
        path = Path(raw)
        if not path.is_file():
            continue
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                         encoding="utf-8-sig")
        og_col = next((c for c in ("OG_ID", "OG", "Orthogroup", "Family_ID") if c in df), "")
        protein_col = next((c for c in ("Protein_ID", "Gene_ID") if c in df), "")
        genome_col = next((c for c in ("Genome_ID", "Species") if c in df), "")
        if not og_col or not protein_col or not genome_col:
            continue
        for key, grp in df.groupby(og_col, sort=False):
            members = [{"Genome_ID": str(r.get(genome_col) or ""),
                        "Protein_ID": str(r.get(protein_col) or ""),
                        "Gene_ID": str(r.get("Gene_ID") or ""),
                        "Source_Mode": "og"} for r in grp.to_dict(orient="records")]
            rows.extend(_combine_members(project_id, "og_id", str(key), members, str(path)))
    return rows


def _combine_members(project_id: str, basis: str, key: str,
                     members: Sequence[Mapping[str, Any]], source_file: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    unique: dict[tuple[str, str, str], dict[str, Any]] = {}
    for member in members:
        genome = str(member.get("Genome_ID") or "")
        protein = str(member.get("Protein_ID") or member.get("Gene_ID") or "")
        gene = str(member.get("Gene_ID") or "")
        if not genome or not protein:
            continue
        row = {**member, "Protein_ID": protein, "Gene_ID": gene}
        unique.setdefault((genome, gene, protein), row)
    usable = list(unique.values())
    for left, right in combinations(usable, 2):
        if str(left.get("Genome_ID")) == str(right.get("Genome_ID")):
            continue
        rows.append(_relation_row(project_id, basis, key, left, right, source_file))
    return rows


def build_cross_genome_comparison(
    project: MultiGenomeProject,
    evidence: ProjectEvidenceOutput,
    *,
    og_maps: Sequence[Path | str] = (),
) -> pd.DataFrame:
    """只输出有明确参考/家族/OG/树/共线性依据的跨基因组关系。"""
    rows: list[dict[str, Any]] = []
    for basis, source_file in (
        ("b1_family", "sequence_hits.tsv"),
        ("gene_tree_pair", "gene_tree evidence"),
        ("synteny_pair", "synteny evidence"),
    ):
        for key, members in _pairs_for_basis(evidence, basis).items():
            if not key or len({str(m.get("Genome_ID") or "") for m in members}) < 2:
                continue
            rows.extend(_combine_members(project.project_id, basis, key, members, source_file))
    rows.extend(_og_rows(project.project_id, og_maps))
    return pd.DataFrame(rows, columns=list(COMPARISON_COLUMNS))


def _fingerprint_summary(project: MultiGenomeProject, paths: ProjectPaths,
                         evidence: ProjectEvidenceOutput) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for run in project.project_runs:
        ref_manifest = _read_json(paths.run_root(run.run_id) / "reference_manifest.json")
        for gid in run.genome_runs:
            key = f"{run.run_id}|{gid}"
            results_dir = paths.run_genome_results(run.run_id, gid)
            out[key] = {
                "run_id": run.run_id,
                "genome_id": gid,
                "input_fingerprint": _read_json(paths.genome_prepared(gid) / "input_fingerprint.json"),
                "workflow_fingerprint": _read_json(results_dir / "workflow_fingerprint.json"),
                "run_metadata": _read_json(results_dir / "run_metadata.json"),
                "reference_manifest": ref_manifest,
            }
    for key, source in evidence.sources.items():
        if key.startswith("external|"):
            out.setdefault(key, _safe(source))
    return out


def _html_report(payload: Mapping[str, Any]) -> str:
    def rows_html(items: Sequence[Mapping[str, Any]], columns: Sequence[str]) -> str:
        if not items:
            return "<tr><td colspan='99'>（无）</td></tr>"
        out = []
        for item in items:
            cells = "".join(f"<td>{html.escape(str(item.get(c, '')))}</td>" for c in columns)
            out.append(f"<tr>{cells}</tr>")
        return "".join(out)

    genome_rows = rows_html(
        payload["genomes"],
        ("Genome_ID", "input_kind", "analysis_status", "n_genes", "n_proteins",
         "n_with_evidence", "error_message"),
    )
    evidence_rows = rows_html(
        payload["evidence"]["status_counts_rows"], ("kind", "present", "missing", "not_run"))
    failure_rows = rows_html(
        payload["failures"], ("run_id", "genome_id", "status", "current_stage", "error_message"))
    notes = "".join(f"<li>{html.escape(str(n))}</li>" for n in payload["notes"])
    return f"""<!doctype html>
<html lang="zh"><head><meta charset="utf-8">
<title>PanHomo 项目统一报告</title>
<style>body{{font-family:system-ui,sans-serif;margin:2rem;color:#222}}
table{{border-collapse:collapse;width:100%;margin-bottom:1.5rem}}
th,td{{border:1px solid #ccc;padding:.35rem .6rem;text-align:left}}
.small{{color:#666;font-size:.9em}}</style></head><body>
<h1>PanHomo 项目统一报告</h1>
<p class="small">schema {html.escape(str(payload['schema']))} ·
项目 {html.escape(str(payload['project']['project_name'] or payload['project']['project_id']))} ·
生成来源 {html.escape(str(payload['generated_from']))}</p>
<h2>各基因组状态</h2>
<table><thead><tr><th>Genome_ID</th><th>输入类型</th><th>分析状态</th><th>基因数</th>
<th>蛋白数</th><th>有证据基因数</th><th>错误</th></tr></thead><tbody>{genome_rows}</tbody></table>
<h2>七类证据状态</h2>
<table><thead><tr><th>类型</th><th>present</th><th>missing</th><th>not_run</th>
</tr></thead><tbody>{evidence_rows}</tbody></table>
<h2>失败基因组</h2>
<table><thead><tr><th>run_id</th><th>Genome_ID</th><th>状态</th><th>阶段</th><th>原因</th>
</tr></thead><tbody>{failure_rows}</tbody></table>
<h2>说明</h2><ul>{notes}</ul>
</body></html>"""


def write_project_report(
    project: MultiGenomeProject,
    paths: ProjectPaths | None = None,
    *,
    out_dir: Path | str | None = None,
    run_ids: Sequence[str] | None = None,
    genome_ids: Sequence[str] | None = None,
    external: ExternalEvidenceInputs | None = None,
    generated_at: str | None = None,
) -> ProjectReportOutput:
    """生成统一项目报告；不修改任何算法原始结果。"""
    if paths is None:
        if project.root is None:
            raise ValueError("project.root 为空时需要显式传入 paths")
        paths = ProjectPaths(project.root)
    target = Path(out_dir) if out_dir is not None else paths.root / "project_reports"
    target.mkdir(parents=True, exist_ok=True)

    evidence = collect_project_evidence(
        project, paths, run_ids=run_ids, genome_ids=genome_ids, external=external)
    catalog = build_gene_catalog(project, paths, genome_ids=genome_ids)
    details = build_evidence_details(evidence)
    matrix = build_evidence_matrix(catalog, evidence)
    stats = build_genome_statistics(project, catalog, matrix, evidence)
    og_maps = tuple(external.og_maps) if external is not None else ()
    comparison = build_cross_genome_comparison(project, evidence, og_maps=og_maps)

    tables = {
        "gene_catalog": catalog,
        "evidence_matrix": matrix,
        "evidence_details": details,
        "genome_statistics": stats,
        "cross_genome_comparison": comparison,
    }
    report_paths = {
        "gene_catalog": write_mode_df(catalog, target / GENE_CATALOG),
        "evidence_matrix": write_mode_df(matrix, target / EVIDENCE_MATRIX),
        "evidence_details": write_mode_df(details, target / EVIDENCE_DETAILS),
        "genome_statistics": write_mode_df(stats, target / GENOME_STATISTICS),
        "cross_genome_comparison": write_mode_df(comparison, target / CROSS_GENOME_COMPARISON),
    }

    selected = ([project.get_run(run_id) for run_id in run_ids]
                if run_ids is not None else list(project.project_runs))
    genome_payload: list[dict[str, Any]] = []
    for row in stats.to_dict(orient="records"):
        gid = str(row.get("Genome_ID") or "")
        gin = project.genome_collection.inputs.get(gid)
        genome_payload.append({
            **row,
            "input_kind": gin.input_kind if gin else "",
            "input_files": gin.to_dict() if gin else {},
        })
    failures = [
        {"run_id": run.run_id, "genome_id": gid,
         "status": genome_run.status, "current_stage": genome_run.current_stage,
         "error_message": genome_run.error_message}
        for run in selected for gid, genome_run in run.genome_runs.items()
        if genome_run.status == "failed"
    ]
    status_counts = evidence.bundle.status_counts()
    status_rows = [
        {"kind": kind, **{s: int(status_counts[kind][s])
                          for s in ("present", "missing", "not_run")}}
        for kind in EVIDENCE_KINDS
    ]
    notes = [
        "证据独立存放，不做加权求和，不生成统一置信度分数。",
        "missing 表示分析已执行但未获得该证据，不代表阴性结论。",
        "not_run 表示未执行或未接入，不代表阴性结论。",
        "analysis_status=failed 与证据状态分开表达；失败基因组不伪造结果。",
        "B2 domain 明细使用 not_applicable 记录类型，不进入七类证据统计。",
        "B2 逐行判定原因未落盘，无法无损重建；仅保留通用判定口径与参数。",
    ]
    payload: dict[str, Any] = {
        "schema": "panhomo-project-report/1",
        "software_version": __version__,
        "generated_from": generated_at or next(
            (r.completed_at for r in reversed(selected) if r.completed_at),
            project.created_at),
        "project": {
            "project_id": project.project_id,
            "project_name": project.project_name,
            "n_genomes": project.n_genomes,
        },
        "run_history": [{
            "run_id": r.run_id,
            "analysis_mode": r.analysis_mode,
            "status": r.status,
            "created_at": r.created_at,
            "completed_at": r.completed_at,
            "reference_dataset": r.reference_dataset.to_dict(),
            "n_genomes": len(r.genome_runs),
        } for r in selected],
        "reference_datasets": [r.reference_dataset.to_dict() for r in selected],
        "genomes": genome_payload,
        "analyses": {},
        "family_sequence": {row["Genome_ID"]: {"n_pairs": row["n_b1_pairs"]}
                            for row in stats.to_dict(orient="records")},
        "family_pfam": {row["Genome_ID"]: {"n_domain_details": row["n_b2_domain_details"]}
                        for row in stats.to_dict(orient="records")},
        "evidence": {
            "status_counts": status_counts,
            "status_counts_rows": status_rows,
            "sources": evidence.sources,
            "warnings": evidence.warnings,
            "n_pairs": len(evidence.bundle.pairs),
            "n_details": len(evidence.details),
        },
        "failures": failures,
        "outputs": {key: str(value.name) for key, value in report_paths.items()},
        "provenance": {
            "software_version": __version__,
            "workflow_versions": sorted({str(s.get("workflow_version") or "")
                                         for s in evidence.sources.values()
                                         if s.get("workflow_version")} - {""}),
            "algorithm_versions": sorted({str(s.get("algorithm_version") or "")
                                          for s in evidence.sources.values()
                                          if s.get("algorithm_version")} - {""}),
            "fingerprints": _fingerprint_summary(project, paths, evidence),
        },
        "notes": notes,
    }
    report_paths["report_json"] = target / REPORT_JSON
    report_paths["report_json"].write_text(
        json.dumps(_safe(payload), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    report_paths["report_html"] = target / REPORT_HTML
    report_paths["report_html"].write_text(_html_report(payload), encoding="utf-8",
                                            newline="\n")
    out = ProjectReportOutput(
        ok=True, project_id=project.project_id, out_dir=target,
        report_paths=report_paths, tables=tables, evidence=evidence,
        warnings=list(evidence.warnings))
    return out


__all__ = [
    "ProjectReportOutput", "build_gene_catalog", "build_evidence_details",
    "build_evidence_matrix", "build_genome_statistics",
    "build_cross_genome_comparison", "write_project_report",
    "GENE_CATALOG", "EVIDENCE_MATRIX", "EVIDENCE_DETAILS",
    "GENOME_STATISTICS", "CROSS_GENOME_COMPARISON", "REPORT_JSON", "REPORT_HTML",
]

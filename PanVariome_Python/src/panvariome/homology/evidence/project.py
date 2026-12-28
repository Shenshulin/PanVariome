"""MultiGenomeProject 级证据整合（Phase 5，只读）。

只读取 Phase 2–4 已落盘的结果与既有适配器的产物；不执行 BLAST/HMMER/OG，
也不修改任何算法结果。B2 Pfam 作为独立 domain 明细保留，不进入七类证据模型。
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from ..core.models import MultiGenomeProject
from ..core.store import ProjectPaths
from ..family.domain_filter import INTERPRETATION as PFAM_INTERPRETATION
from .adapters import (
    from_family_sequence_run,
)
from .diamond_adapter import from_diamond_run
from .gene_tree_adapter import from_iqtree_run, merge_tree_pairs
from .models import EVIDENCE_KINDS, EvidenceBundle, HomologyEvidence
from .orthofinder_adapter import from_orthofinder_run
from .synteny_adapter import from_mcscanx_run, merge_synteny_pairs

PFAM_RECORD_TYPE = "pfam_domain"
PFAM_UNMAPPED_EVIDENCE_TYPE = "not_applicable"
PFAM_REASON_STATUS = "unavailable_from_persisted_outputs"


@dataclass(slots=True)
class ExternalEvidenceInputs:
    """可选外部证据目录；Phase 5 只读，不执行这些工具。"""

    orthofinder_runs: tuple[Path | str, ...] = ()
    diamond_runs: tuple[Path | str, ...] = ()
    gene_tree_runs: tuple[Path | str, ...] = ()
    mcscanx_runs: tuple[Path | str, ...] = ()
    og_maps: tuple[Path | str, ...] = ()


@dataclass(slots=True)
class ProjectEvidenceOutput:
    """项目级证据汇总结果。"""

    bundle: EvidenceBundle = field(default_factory=EvidenceBundle)
    details: list[dict[str, Any]] = field(default_factory=list)
    sources: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_pairs": len(self.bundle.pairs),
            "status_counts": self.bundle.status_counts(),
            "n_details": len(self.details),
            "sources": self.sources,
            "warnings": list(self.warnings),
        }


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def _read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                       encoding="utf-8-sig")


def _json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)


def _source_name(project_id: str, run_id: str, genome_id: str,
                 mode: str, label: str) -> str:
    bits = [project_id, run_id, genome_id, mode]
    if label:
        bits.append(label)
    return "|".join(str(x) for x in bits if str(x))


def _source_context(pair: HomologyEvidence) -> dict[str, Any]:
    prov = pair.provenance
    return {
        "project_id": str(prov.get("Project_ID") or ""),
        "run_id": str(prov.get("Run_ID") or ""),
        "genome_id": str(prov.get("Genome_ID") or pair.genome_id or ""),
        "created_at": str(prov.get("Created_At") or ""),
    }


def _prefix_pair(pair: HomologyEvidence, prefix: str, *, context: Mapping[str, Any]) -> None:
    pair.pair_id = f"{prefix}|{pair.pair_id}"
    pair.provenance["Project_ID"] = str(context.get("project_id") or "")
    pair.provenance["Run_ID"] = str(context.get("run_id") or "")
    pair.provenance["Genome_ID"] = str(context.get("genome_id") or pair.genome_id or "")
    pair.provenance["Created_At"] = str(context.get("created_at") or "")
    pair.validate()


def _fill_pair(pair: HomologyEvidence, *, genome_id: str,
               row: Mapping[str, Any] | None = None,
               result_file: Path | None = None) -> None:
    pair.genome_id = genome_id
    if row:
        pair.gene_id = pair.gene_id or str(row.get("Gene_ID") or row.get("gene_id") or "") or None
        pair.subgenome = pair.subgenome or str(row.get("Subgenome") or "") or None
        for key in ("Chromosome", "Transcript_ID", "Species", "Gene_ID"):
            value = row.get(key, "")
            if value not in (None, ""):
                pair.provenance[key] = str(value)
    if result_file is not None:
        pair.provenance["Workflow_Result_File"] = str(result_file)
    pair.validate()


def _index(df: pd.DataFrame, columns: Sequence[str]) -> dict[tuple[str, ...], dict[str, Any]]:
    out: dict[tuple[str, ...], dict[str, Any]] = {}
    if df.empty:
        return out
    for row in df.to_dict(orient="records"):
        key = tuple(str(row.get(c) or "") for c in columns)
        if any(key):
            out[key] = row
    return out


def _reference_dirs(results_dir: Path, *, names: Sequence[str]) -> list[tuple[str, Path]]:
    root = results_dir / "references"
    if not root.is_dir():
        return []
    found: list[tuple[str, Path]] = []
    for child in sorted(p for p in root.iterdir() if p.is_dir()):
        if any((child / name).is_file() for name in names):
            found.append((child.name, child))
    return found


def _source_file(pair: HomologyEvidence, item: Any) -> str:
    for key in ("Hits_TSV", "Members_TSV", "Workflow_Result_File", "Report"):
        value = pair.provenance.get(key)
        if value:
            return str(value)
    if item is not None and item.source_run:
        return str(item.source_run)
    return ""


def _details_from_bundle(output: ProjectEvidenceOutput,
                         contexts: dict[str, dict[str, Any]]) -> None:
    rows: list[dict[str, Any]] = []
    for pair in output.bundle.pairs:
        ctx = contexts.get(pair.pair_id) or _source_context(pair)
        for kind in EVIDENCE_KINDS:
            item = pair.item(kind)
            rows.append({
                "Project_ID": ctx.get("project_id", ""),
                "Run_ID": ctx.get("run_id", ""),
                "Genome_ID": ctx.get("genome_id", "") or pair.genome_id or "",
                "Gene_ID": pair.gene_id or "",
                "Protein_ID": pair.candidate_id if pair.candidate_id else "",
                "Pair_ID": pair.pair_id,
                "Ref_ID": pair.ref_id,
                "Candidate_ID": pair.candidate_id,
                "Evidence_Type": kind,
                "Record_Type": "evidence",
                "Source": pair.provenance.get("Source_Run") or item.source_run or "",
                "Source_Mode": pair.provenance.get("Source_Mode") or "",
                "Method": item.method,
                "Status": item.status,
                "Result_JSON": _json(item.value),
                "Details_JSON": _json({
                    "note": item.note,
                    "relation_label": pair.relation_label,
                    "family_id": pair.family_id,
                    "provenance": pair.provenance,
                }),
                "Source_File": _source_file(pair, item),
                "Created_At": ctx.get("created_at", ""),
            })
    output.details.extend(rows)


def _b2_detail_rows(
    *,
    project_id: str,
    run_id: str,
    genome_id: str,
    results_dir: Path,
    annotation: Mapping[tuple[str, ...], Mapping[str, Any]],
    context: Mapping[str, Any],
    sources: dict[str, Any],
    warnings: list[str],
) -> list[dict[str, Any]]:
    hits_path = results_dir / "pfam_hits.tsv"
    domains_path = results_dir / "domain_evidence.tsv"
    meta = _read_json(results_dir / "run_metadata.json")
    if not hits_path.is_file() and not domains_path.is_file():
        sources[f"{run_id}|{genome_id}|family-pfam"] = {
            "project_id": project_id, "run_id": run_id, "genome_id": genome_id,
            "analysis_mode": "family-pfam", "status": "not_run",
            "result_dir": str(results_dir), "files": [],
            "note": "未找到 pfam_hits.tsv / domain_evidence.tsv",
        }
        return []

    hits = _read_tsv(hits_path)
    domains = _read_tsv(domains_path)
    files = [str(p) for p in (hits_path, domains_path) if p.is_file()]
    sources[f"{run_id}|{genome_id}|family-pfam"] = {
        "project_id": project_id, "run_id": run_id, "genome_id": genome_id,
        "analysis_mode": "family-pfam", "status": "used",
        "result_dir": str(results_dir), "files": files,
        "params": dict(meta.get("params") or {}),
        "note": "B2 domain 明细；逐行判定原因未落盘",
    }

    hit_index = _index(hits, ("Protein_ID", "Pfam_ID", "Domain_Start", "Domain_End"))
    hit_positions: dict[tuple[str, ...], int] = {}
    if not hits.empty:
        for pos, hrow in enumerate(hits.to_dict(orient="records")):
            key = tuple(str(hrow.get(c) or "") for c in
                        ("Protein_ID", "Pfam_ID", "Domain_Start", "Domain_End"))
            hit_positions.setdefault(key, pos)
    used_hits: set[int] = set()
    raw_rows: list[dict[str, Any]] = []

    if not domains.empty:
        for drow in domains.to_dict(orient="records"):
            key = tuple(str(drow.get(c) or "") for c in
                        ("Protein_ID", "Pfam_ID", "Domain_Start", "Domain_End"))
            hrow = dict(hit_index.get(key) or {})
            merged = {**hrow, **{k: v for k, v in drow.items() if v != ""}}
            raw_rows.append((merged, hit_positions.get(key, -1)))
            if key in hit_positions:
                used_hits.add(hit_positions[key])

    for pos, hrow in enumerate(hits.to_dict(orient="records")):
        if pos in used_hits:
            continue
        raw_rows.append((dict(hrow), pos))

    created_at = str(context.get("created_at") or "")
    source_run = _source_name(project_id, run_id, genome_id, "family-pfam", "pfam")
    rows: list[dict[str, Any]] = []
    for merged, _pos in raw_rows:
        protein = str(merged.get("Protein_ID") or "")
        gene_row = annotation.get((protein,), {})
        result = dict(merged)
        result.update({
            "Judgement_Criteria": PFAM_INTERPRETATION,
            "Judgement_Reason_Status": PFAM_REASON_STATUS,
        })
        rows.append({
            "Project_ID": project_id,
            "Run_ID": run_id,
            "Genome_ID": str(merged.get("Genome_ID") or genome_id),
            "Gene_ID": str(merged.get("Gene_ID") or gene_row.get("Gene_ID") or ""),
            "Protein_ID": protein,
            "Pair_ID": f"pfam|{run_id}|{genome_id}|{protein}|{merged.get('Pfam_ID', '')}",
            "Ref_ID": str(merged.get("Pfam_ID") or ""),
            "Candidate_ID": protein,
            "Evidence_Type": PFAM_UNMAPPED_EVIDENCE_TYPE,
            "Record_Type": PFAM_RECORD_TYPE,
            "Source": source_run,
            "Source_Mode": "family-pfam",
            "Method": str(merged.get("Method") or "hmmer_pfam"),
            "Status": "present",
            "Result_JSON": _json(result),
            "Details_JSON": _json({
                "evidence_level": str(merged.get("Evidence_Level") or ""),
                "significant": str(merged.get("Significant") or ""),
                "judgement_criteria": PFAM_INTERPRETATION,
                "judgement_reason_status": PFAM_REASON_STATUS,
                "source_metadata": str(results_dir / "run_metadata.json"),
            }),
            "Source_File": ";".join(files),
            "Created_At": created_at,
        })
    if not rows:
        warnings.append(f"{run_id}/{genome_id}: B2 文件存在但无可解析 domain 记录")
    return rows


def _collect_external(
    output: ProjectEvidenceOutput,
    contexts: dict[str, dict[str, Any]],
    external: ExternalEvidenceInputs,
) -> None:
    def add_many(pairs: Iterable[HomologyEvidence], label: str) -> None:
        for pair in pairs:
            if pair.pair_id in contexts:
                output.bundle.add(pair, merge=True)
                continue
            pair.pair_id = f"external|{label}|{pair.pair_id}"
            pair.provenance.setdefault("Source_Mode", label)
            pair.validate()
            output.bundle.add(pair, merge=True)
            contexts[pair.pair_id] = _source_context(pair)

    for raw in external.orthofinder_runs:
        run = Path(raw)
        name = run.name or str(run)
        add_many(from_orthofinder_run(run, source_run=name), f"orthofinder:{name}")
        output.sources[f"external|orthofinder|{name}"] = {
            "project_id": "", "run_id": "", "genome_id": "",
            "analysis_mode": "orthofinder", "status": "used",
            "result_dir": str(run), "files": [str(run)],
            "note": "只读导入已有 OrthoFinder 结果",
        }
    for raw in external.diamond_runs:
        run = Path(raw)
        name = run.name or str(run)
        add_many(from_diamond_run(run, source_run=name), f"diamond:{name}")
        output.sources[f"external|diamond|{name}"] = {
            "project_id": "", "run_id": "", "genome_id": "",
            "analysis_mode": "diamond-rbh", "status": "used",
            "result_dir": str(run), "files": [str(run)],
            "note": "只读已有 DIAMOND hits",
        }
    for raw in external.gene_tree_runs:
        run = Path(raw)
        name = run.name or str(run)
        found = from_iqtree_run(run, source_run=name, pairs=(), bundle=output.bundle)
        merge_tree_pairs(output.bundle, found)
        for pair in found:
            if pair.pair_id not in contexts:
                contexts[pair.pair_id] = _source_context(pair)
        output.sources[f"external|gene-tree|{name}"] = {
            "project_id": "", "run_id": "", "genome_id": "",
            "analysis_mode": "gene-tree", "status": "used",
            "result_dir": str(run), "files": [str(run)],
            "note": "只读 IQ-TREE 树；不自动升级关系标签",
        }
    for raw in external.mcscanx_runs:
        run = Path(raw)
        name = run.name or str(run)
        found = from_mcscanx_run(run, source_run=name, pairs=(), bundle=output.bundle)
        merge_synteny_pairs(output.bundle, found)
        for pair in found:
            if pair.pair_id not in contexts:
                contexts[pair.pair_id] = _source_context(pair)
        output.sources[f"external|synteny|{name}"] = {
            "project_id": "", "run_id": "", "genome_id": "",
            "analysis_mode": "synteny", "status": "used",
            "result_dir": str(run), "files": [str(run)],
            "note": "只读 MCScanX collinearity",
        }


def collect_project_evidence(
    project: MultiGenomeProject,
    paths: ProjectPaths | None = None,
    *,
    run_ids: Sequence[str] | None = None,
    genome_ids: Sequence[str] | None = None,
    external: ExternalEvidenceInputs | None = None,
) -> ProjectEvidenceOutput:
    """从项目已落盘结果汇总证据；不执行任何算法。"""
    if paths is None:
        if project.root is None:
            raise ValueError("project.root 为空时需要显式传入 paths")
        paths = ProjectPaths(project.root)

    selected_runs = ([project.get_run(run_id) for run_id in run_ids]
                     if run_ids is not None else list(project.project_runs))
    scope = set(genome_ids) if genome_ids is not None else None
    output = ProjectEvidenceOutput()
    contexts: dict[str, dict[str, Any]] = {}

    for run in selected_runs:
        reference_dirs = 0
        for gid, genome_run in run.genome_runs.items():
            if scope is not None and gid not in scope:
                continue
            results_dir = paths.run_genome_results(run.run_id, gid)
            meta = _read_json(results_dir / "run_metadata.json")
            fingerprint = _read_json(results_dir / "workflow_fingerprint.json")
            created_at = (run.completed_at or project.created_at)
            context = {
                "project_id": project.project_id,
                "run_id": run.run_id,
                "genome_id": gid,
                "created_at": created_at,
            }

            mode = str(meta.get("analysis_mode") or run.analysis_mode or "").lower()
            method = str(meta.get("method") or "").lower()
            if method in ("sequence", "pfam"):
                mode = "family"
            analysis = (f"family-{method}" if mode == "family" and method else mode)
            source_key = f"{run.run_id}|{gid}|{analysis or 'unknown'}"
            output.sources[source_key] = {
                "project_id": project.project_id,
                "run_id": run.run_id,
                "genome_id": gid,
                "analysis_mode": analysis or "unknown",
                "status": genome_run.status,
                "current_stage": genome_run.current_stage,
                "error_message": genome_run.error_message,
                "result_dir": str(results_dir),
                "run_metadata": str(results_dir / "run_metadata.json"),
                "workflow_fingerprint": str(results_dir / "workflow_fingerprint.json"),
                "workflow_version": fingerprint.get("workflow_version", ""),
                "algorithm_version": fingerprint.get("algorithm_version", ""),
                "files": [],
                "note": "",
            }

            annotated = _read_tsv(results_dir / "annotated_results.tsv")
            family_hits = _read_tsv(results_dir / "sequence_hits.tsv")
            pfam_hits = _read_tsv(results_dir / "pfam_hits.tsv")
            annotation = _index(annotated, ("gene_id",))
            if not family_hits.empty:
                for key, row in _index(family_hits, ("Protein_ID",)).items():
                    annotation.setdefault(key, row)
            if not pfam_hits.empty:
                for key, row in _index(pfam_hits, ("Protein_ID",)).items():
                    annotation.setdefault(key, row)

            if analysis == "family-sequence" or results_dir.joinpath("sequence_hits.tsv").is_file():
                refs = _reference_dirs(
                    results_dir, names=("family_mode_members.tsv", "family_members.tsv"))
                output.sources[source_key]["files"] = [
                    str(path) for _label, ref_dir in refs
                    for path in (ref_dir / "family_members.tsv", ref_dir / "family_report.json")
                    if path.is_file()
                ]
                for label, ref_dir in refs:
                    source_run = _source_name(
                        project.project_id, run.run_id, gid, "family-sequence", label)
                    try:
                        pairs = from_family_sequence_run(ref_dir, source_run=source_run)
                    except Exception as exc:  # noqa: BLE001 - 单目录失败隔离
                        output.warnings.append(f"{source_run}: {type(exc).__name__}: {exc}")
                        continue
                    reference_dirs += 1
                    for pair in pairs:
                        key = str(pair.candidate_id or "")
                        _fill_pair(pair, genome_id=gid, row=annotation.get((key,)),
                                   result_file=results_dir / "sequence_hits.tsv")
                        pair.family_id = pair.family_id or label
                        _prefix_pair(pair, f"{run.run_id}|{gid}", context=context)
                        contexts[pair.pair_id] = dict(context)
                        output.bundle.add(pair, merge=True)

            elif analysis == "family-pfam" or not pfam_hits.empty:
                output.sources[source_key]["files"] = [
                    str(path) for path in
                    (results_dir / "pfam_hits.tsv", results_dir / "domain_evidence.tsv",
                     results_dir / "run_metadata.json")
                    if path.is_file()
                ]
                output.details.extend(_b2_detail_rows(
                    project_id=project.project_id, run_id=run.run_id, genome_id=gid,
                    results_dir=results_dir, annotation=annotation, context=context,
                    sources=output.sources, warnings=output.warnings,
                ))

            if not output.sources[source_key]["files"]:
                output.sources[source_key]["note"] = "未找到可读取的结果文件"
            if reference_dirs:
                output.sources[source_key]["n_reference_dirs"] = reference_dirs

    if external is not None:
        try:
            _collect_external(output, contexts, external)
        except Exception as exc:  # noqa: BLE001 - 外部证据失败不影响项目证据
            output.warnings.append(f"外部证据导入失败：{type(exc).__name__}: {exc}")

    for pair in output.bundle.pairs:
        contexts.setdefault(pair.pair_id, _source_context(pair))
    output.bundle.validate()
    _details_from_bundle(output, contexts)
    return output


__all__ = [
    "ExternalEvidenceInputs", "ProjectEvidenceOutput", "collect_project_evidence",
    "PFAM_RECORD_TYPE", "PFAM_UNMAPPED_EVIDENCE_TYPE", "PFAM_REASON_STATUS",
]

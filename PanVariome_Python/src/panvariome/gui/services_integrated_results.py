"""B1 + B2 整合结果：Genome 一致性核对、交集/并集、自包含派生 Run 与 Family QC 导出。"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.homology.core.models import (
    AnalysisRun, GenomeRun, ReferenceDataset, STATUS_SUCCEEDED, new_run_id,
)
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.fasta import safe_tag
from panvariome.pangenome.fasta import read_fasta

from . import services_project_b1 as b1_services
from . import services_project_b1_outputs as b1_outputs
from . import services_project_b2 as b2_services

INTEGRATED_METHOD = "integrated"
INTEGRATED_SCHEMA = "panhomo-integrated-result/1"
INTEGRATED_RUN_PREFIX = "IntegratedRun"
INTEGRATED_FAMILY_KEY = "integrated"
INTEGRATED_QC_DIRNAME = "family_qc_integrated"
INTEGRATED_OPERATIONS = ("intersection", "union")
INTEGRATED_CANDIDATE_COLUMNS = [
    "Family", "Genome_ID", "Gene_ID", "Protein_ID", "Length",
    "Length_B1", "Length_B2", "Length_Conflict", "In_B1", "In_B2",
    "B1_Families", "B2_Models", "B2_Evidence_Levels",
    "Source_B1_Run", "Source_B2_Run", "Status", "Warnings",
]
INTEGRATED_QC_SUMMARY_COLUMNS = [
    "Genome", "Original_Count", "Retained_Count", "Removed_Count",
    "Retained_Percentage", "Min_Length", "Max_Length",
]


def _root(root: str | Path) -> Path:
    return Path(root).expanduser().resolve()


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _load_project(root_path: Path) -> tuple[Any, ProjectPaths]:
    paths = ProjectPaths(root_path)
    if not paths.project_json.is_file():
        raise PanVariomeError(f"Project not found: {root_path}")
    try:
        project = paths.load_project()
    except Exception as exc:  # noqa: BLE001
        raise PanVariomeError(f"Failed to read project: {exc}") from exc
    return project, paths


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _seq_len(seq: Any) -> int:
    return len("".join(str(seq or "").split()))


def _load_gene_map(paths: ProjectPaths, gid: str) -> dict[str, str]:
    path = paths.genome_prepared(gid) / "gene_protein_map.tsv"
    if not path.is_file():
        return {}
    try:
        frame = pd.read_csv(
            path, sep="\t", dtype=str, keep_default_na=False,
            usecols=["Protein_ID", "Gene_ID"],
        )
    except Exception:  # noqa: BLE001
        return {}
    out: dict[str, str] = {}
    for pid, gene in zip(
        frame["Protein_ID"].astype(str).str.strip(),
        frame["Gene_ID"].astype(str).str.strip(),
    ):
        if pid and pid not in out:
            out[pid] = gene
    return out


def _read_summary(paths: ProjectPaths, run_id: str) -> tuple[Path, dict[str, Any]]:
    run_dir = paths.run_root(str(run_id))
    summary_path = run_dir / "summary.json"
    if not summary_path.is_file():
        raise PanVariomeError(f"Integrated result summary not found: {summary_path}")
    try:
        summary = json.loads(summary_path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError) as exc:
        raise PanVariomeError(
            f"Integrated result summary cannot be read: {summary_path} ({exc})") from exc
    return run_dir, dict(summary)


def _is_integrated_run(run: Any) -> bool:
    snapshot = dict(getattr(run, "config_snapshot", {}) or {})
    method = str(snapshot.get("method") or "")
    kind = str(snapshot.get("kind") or "")
    return method == INTEGRATED_METHOD or kind == "derived_integrated"


def _int_value(value: Any) -> int:
    try:
        return int(float(str(value)))
    except (TypeError, ValueError):
        return 0


def list_integrated_runs(root: str | Path) -> list[dict[str, Any]]:
    """列出项目中的 B1+B2 整合派生 Run（最新在前，含列表/详情所需派生字段）。"""
    root_path = _root(root)
    project, paths = _load_project(root_path)
    rows: list[dict[str, Any]] = []
    for run in project.project_runs:
        if not _is_integrated_run(run):
            continue
        rid = str(run.run_id)
        run_dir = paths.run_root(rid)
        summary_path = run_dir / "summary.json"
        candidates_path = run_dir / "candidates.tsv"
        summary: dict[str, Any] = {}
        summary_ok = False
        try:
            _p, summary = _read_summary(paths, rid)
            summary_ok = True
        except PanVariomeError:
            summary = {}
        has_candidates = candidates_path.is_file()
        has_output = bool(summary_ok and has_candidates)
        family_label = str(summary.get("family_label") or "Integrated")
        created_at = str(summary.get("created_at") or run.created_at or "")
        genomes = [str(g) for g in (summary.get("common_genomes") or sorted(run.genome_runs))]
        evidence_levels = list(summary.get("evidence_levels") or [])
        family_key = str(summary.get("family_key") or INTEGRATED_FAMILY_KEY)
        export_dir = run_dir / INTEGRATED_QC_DIRNAME / safe_tag(family_key)
        has_export = bool(
            export_dir.is_dir()
            and ((export_dir / "filter_summary.tsv").is_file()
                 or (export_dir / "filter_metadata.json").is_file())
        )
        raw_warnings = list(summary.get("warnings") or [])
        warnings = [str(w) for w in raw_warnings]
        if not summary_ok:
            warnings.append("Summary unavailable or unreadable")
        if not has_candidates:
            warnings.append("Candidates TSV missing")
        if not run_dir.is_dir():
            warnings.append("Run folder missing")
        rows.append({
            "method": INTEGRATED_METHOD,
            "run_id": rid,
            "status": str(run.status or ""),
            "display_status": "completed" if run.status == STATUS_SUCCEEDED else str(run.status or ""),
            "created_at": created_at,
            "completed_at": str(run.completed_at or ""),
            "has_output": has_output,
            "has_summary": summary_ok,
            "families": [family_label],
            "family_label": family_label,
            "genomes": genomes,
            "n_genomes": len(genomes),
            "operation": str(summary.get("operation") or ""),
            "b1_run_id": str(summary.get("b1_run_id") or ""),
            "b2_run_id": str(summary.get("b2_run_id") or ""),
            "b1_family": str(summary.get("b1_family") or ""),
            "b2_model": str(summary.get("b2_model") or ""),
            "evidence_levels": evidence_levels,
            "n_candidates": _int_value(summary.get("candidate_count")),
            "n_usable_candidates": _int_value(summary.get("usable_candidate_count")),
            "n_in_b1": _int_value(summary.get("in_b1_count")),
            "n_in_b2": _int_value(summary.get("in_b2_count")),
            "n_in_both": _int_value(summary.get("in_both_count")),
            "n_only_b1": _int_value(summary.get("only_b1_count")),
            "n_only_b2": _int_value(summary.get("only_b2_count")),
            "genomes_b1": list(summary.get("genomes_b1") or []),
            "genomes_b2": list(summary.get("genomes_b2") or []),
            "only_b1_genomes": list(summary.get("only_b1_genomes") or []),
            "only_b2_genomes": list(summary.get("only_b2_genomes") or []),
            "run_dir": str(run_dir),
            "summary_path": str(summary_path),
            "candidates_path": str(candidates_path),
            "export_dir": str(export_dir),
            "has_export": has_export,
            "warnings": warnings,
        })
    rows.sort(key=lambda r: (r.get("created_at") or "", r.get("run_id") or ""),
              reverse=True)
    return rows


def integrated_run_output_dir(root: str | Path, run_id: str) -> Path:
    """返回 integrated Run 的运行目录；不存在或不是 integrated 时抛错。"""
    project, paths = _load_project(_root(root))
    rid = str(run_id or "")
    run = next((r for r in project.project_runs if r.run_id == rid), None)
    if run is None:
        raise PanVariomeError(f"Integrated run not found: {run_id}")
    if not _is_integrated_run(run):
        raise PanVariomeError(f"Not an integrated run: {run_id}")
    return paths.run_root(rid)


def delete_integrated_run(
    root: str | Path,
    run_id: str,
    *,
    force: bool = False,
) -> dict[str, Any]:
    """删除一个 integrated Run：同步移除 project_runs 记录与 runs/<id>/ 目录。"""
    root_path = _root(root)
    project, paths = _load_project(root_path)
    rid = str(run_id or "")
    run = next((r for r in project.project_runs if r.run_id == rid), None)
    if run is None:
        raise PanVariomeError(f"Integrated run not found: {run_id}")
    if not _is_integrated_run(run):
        raise PanVariomeError(f"Not an integrated run: {run_id}")
    running_states = {"running", "preparing"}
    is_running = (str(run.status or "") in running_states
                  or any(str(gr.status or "") in running_states
                         for gr in run.genome_runs.values()))
    if is_running and not force:
        raise PanVariomeError(
            "Run is still running; use force delete only for stale runs")
    run_dir = paths.run_root(rid)
    runs_base = root_path / "runs"
    runs_base.mkdir(parents=True, exist_ok=True)
    warnings: list[str] = []
    quarantine: Path | None = None
    if run_dir.exists():
        if not run_dir.is_dir():
            raise PanVariomeError(f"Run path is not a directory: {run_dir}")
        try:
            run_dir.resolve().relative_to(runs_base.resolve())
        except ValueError as exc:
            raise PanVariomeError(f"Run path is outside runs directory: {run_dir}") from exc
        quarantine = runs_base / f".deleting-{safe_tag(rid)}-{uuid.uuid4().hex[:8]}"
        os.replace(run_dir, quarantine)
    original_runs = list(project.project_runs)
    project.project_runs = [r for r in project.project_runs if r.run_id != rid]
    try:
        paths.save_project(project)
    except Exception:
        project.project_runs = original_runs
        if quarantine is not None and quarantine.exists() and not run_dir.exists():
            try:
                os.replace(quarantine, run_dir)
            except OSError:
                pass
        raise
    deleted_dir = False
    quarantine_left = ""
    if quarantine is not None:
        try:
            shutil.rmtree(quarantine)
            deleted_dir = True
        except OSError as exc:
            quarantine_left = str(quarantine)
            warnings.append(f"Could not remove run folder {quarantine}: {exc}")
    else:
        warnings.append("Run folder was missing; removed project record only")
    return {
        "ok": True,
        "run_id": rid,
        "deleted_record": True,
        "deleted_dir": deleted_dir,
        "run_dir": str(run_dir),
        "quarantine_dir": quarantine_left,
        "warnings": warnings,
    }


def integrated_families(root: str | Path, run_id: str) -> list[dict[str, str]]:
    paths = ProjectPaths(_root(root))
    _run_dir, summary = _read_summary(paths, str(run_id))
    label = str(summary.get("family_label") or "Integrated")
    return [{"key": INTEGRATED_FAMILY_KEY, "label": label, "pfam_id": ""}]


def integrated_family_lengths(
    root: str | Path, run_id: str, family: str,
) -> dict[str, dict[str, int]]:
    """返回整合结果某虚拟 Family 的候选长度 `{Genome: {Protein_ID: length}}`。"""
    paths = ProjectPaths(_root(root))
    run_dir, summary = _read_summary(paths, str(run_id))
    allowed = {INTEGRATED_FAMILY_KEY, str(summary.get("family_label") or "")}
    if str(family) not in allowed:
        raise PanVariomeError(f"Integrated family not found: {family}")
    path = run_dir / "candidates.tsv"
    if not path.is_file():
        raise PanVariomeError(f"Integrated candidates table not found: {path}")
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
    except Exception as exc:  # noqa: BLE001
        raise PanVariomeError(f"Failed to read integrated candidates: {exc}") from exc
    out: dict[str, dict[str, int]] = {}
    for _, row in frame.iterrows():
        if str(row.get("Status") or "") != "ok":
            continue
        gid = str(row.get("Genome_ID") or "").strip()
        pid = str(row.get("Protein_ID") or "").strip()
        if not gid or not pid:
            continue
        try:
            length = int(float(str(row.get("Length") or "").strip()))
        except ValueError:
            continue
        if length > 0:
            out.setdefault(gid, {})[pid] = length
    return {g: {k: v[k] for k in sorted(v)} for g, v in sorted(out.items())}


def check_integration_genomes(
    root: str | Path, b1_run_id: str, b2_run_id: str,
) -> dict[str, Any]:
    """核对 B1 与 B2 结果的 Genome 集合；不一致时不抛错而是返回差异。"""
    root_path = _root(root)
    b1_id = str(b1_run_id or "")
    b2_id = str(b2_run_id or "")
    b1_runs = {str(r.get("run_id") or ""): r
               for r in b1_outputs.list_b1_output_runs(root_path)}
    if not b1_id or b1_id not in b1_runs:
        raise PanVariomeError(f"B1 output run not found: {b1_run_id}")
    genomes_b1 = b1_outputs.b1_run_genomes(root_path, b1_id)
    genomes_b2 = b2_services.b2_run_genomes(root_path, b2_id)
    set_b1, set_b2 = set(genomes_b1), set(genomes_b2)
    common = sorted(set_b1 & set_b2)
    only_b1 = sorted(set_b1 - set_b2)
    only_b2 = sorted(set_b2 - set_b1)
    warnings: list[str] = []
    if only_b1:
        warnings.append("Genomes only in B1 result (ignored): " + ", ".join(only_b1))
    if only_b2:
        warnings.append("Genomes only in B2 result (ignored): " + ", ".join(only_b2))
    return {
        "ok": True,
        "b1_run_id": b1_id,
        "b2_run_id": b2_id,
        "genomes_b1": sorted(genomes_b1),
        "genomes_b2": sorted(genomes_b2),
        "common_genomes": common,
        "only_b1_genomes": only_b1,
        "only_b2_genomes": only_b2,
        "consistent": set_b1 == set_b2,
        "warnings": warnings,
    }


def _normalise_evidence_levels(
    evidence_levels: Sequence[str] | None,
) -> tuple[list[str] | None, list[str]]:
    if evidence_levels is None:
        return None, list(b2_services.B2_EVIDENCE_LEVELS)
    vals = [str(x).strip() for x in evidence_levels if str(x).strip()]
    if not vals:
        raise PanVariomeError("Select at least one evidence level")
    unknown = sorted(set(vals) - set(b2_services.B2_EVIDENCE_LEVELS))
    if unknown:
        raise PanVariomeError("Unknown B2 evidence level(s): " + ", ".join(unknown))
    ordered = [lvl for lvl in b2_services.B2_EVIDENCE_LEVELS if lvl in set(vals)]
    return ordered, ordered


def _b1_candidates(
    root_path: Path, run_id: str, family: str | None,
) -> dict[str, Any]:
    families = b1_outputs.list_b1_run_families(root_path, run_id)
    if family:
        fam = str(family).strip()
        if fam not in families:
            raise PanVariomeError(f"B1 family not found in run {run_id}: {fam}")
        seq_map = b1_outputs.b1_family_candidate_sequences(root_path, run_id, fam)
        sources = {
            g: {pid: [fam] for pid in seqs}
            for g, seqs in seq_map.items()
        }
        lengths = {
            g: {pid: _seq_len(seq) for pid, seq in seqs.items()}
            for g, seqs in seq_map.items()
        }
        return {"sequences": seq_map, "lengths": lengths,
                "sources": sources, "families": [fam]}
    bundle = b1_outputs.b1_run_candidate_sequences(root_path, run_id)
    if not bundle.get("families"):
        raise PanVariomeError(f"B1 run has no candidate families: {run_id}")
    return bundle


def _b2_candidates(
    root_path: Path, run_id: str, model: str | None,
    levels: list[str] | None,
) -> dict[str, Any]:
    models = [str(m.get("key") or "") for m in
              b2_services.list_b2_family_qc_models(root_path, run_id)
              if m.get("key")]
    if model:
        chosen = str(model).strip()
        if chosen not in models:
            raise PanVariomeError(f"B2 model not found in run {run_id}: {chosen}")
    else:
        chosen = None
    bundle = b2_services.b2_run_candidate_sequences(
        root_path, run_id, chosen, evidence_levels=levels)
    if not bundle.get("lengths"):
        target = f"model {model}" if model else "any model"
        raise PanVariomeError(f"No B2 candidate proteins found for {target} in {run_id}")
    return bundle


def _family_label(
    b1_family: str | None, b2_model: str | None, operation: str,
    b2_bundle: Mapping[str, Any], root_path: Path, b2_run_id: str,
) -> str:
    b1_label = str(b1_family) if b1_family else "All families"
    if b2_model:
        info = next((m for m in b2_services.list_b2_family_qc_models(
            root_path, str(b2_run_id)) if str(m.get("key") or "") == str(b2_model)), {})
        b2_label = str(info.get("label") or b2_model)
    else:
        used = list(b2_bundle.get("models") or [])
        b2_label = "All models" if not used else "All models (all hits)"
    op_label = "Intersection" if operation == "intersection" else "Union"
    return f"B1: {b1_label} × B2: {b2_label} ({op_label})"


def integrate_b1_b2_results(
    root: str | Path,
    b1_run_id: str,
    b2_run_id: str,
    *,
    b1_family: str | None = None,
    b2_model: str | None = None,
    operation: str = "intersection",
    evidence_levels: Sequence[str] | None = None,
) -> dict[str, Any]:
    """对 B1/B2 候选基因做集合交集/并集，生成自包含派生 Run。"""
    op = str(operation or "").strip().lower()
    if op not in INTEGRATED_OPERATIONS:
        raise PanVariomeError(
            f"Unknown integration operation: {operation} (expected intersection/union)")
    root_path = _root(root)
    project, paths = _load_project(root_path)
    levels_arg, levels_meta = _normalise_evidence_levels(evidence_levels)
    check = check_integration_genomes(root_path, b1_run_id, b2_run_id)
    common = list(check.get("common_genomes") or [])
    if not common:
        raise PanVariomeError("No common genomes between B1 and B2 results")
    common_set = set(common)
    b1 = _b1_candidates(root_path, str(b1_run_id), b1_family)
    b2 = _b2_candidates(root_path, str(b2_run_id), b2_model, levels_arg)
    b1_seqs = b1.get("sequences") or {}
    b1_lengths = b1.get("lengths") or {}
    b1_sources = b1.get("sources") or {}
    b2_seqs = b2.get("sequences") or {}
    b2_lengths = b2.get("lengths") or {}
    b2_sources = b2.get("sources") or {}

    b1_keys = {(str(g), str(pid)) for g, seqs in b1_seqs.items()
               if str(g) in common_set for pid in seqs}
    b2_keys = {(str(g), str(pid)) for g, lens in b2_lengths.items()
               if str(g) in common_set for pid in lens}
    if op == "intersection":
        keys = b1_keys & b2_keys
    else:
        keys = b1_keys | b2_keys
    if not keys:
        raise PanVariomeError("Integrated result has no candidate proteins")
    gene_maps: dict[str, dict[str, str]] = {}
    warnings: list[str] = list(check.get("warnings") or [])
    rows: list[dict[str, Any]] = []
    fasta_by_genome: dict[str, list[tuple[str, str, str]]] = {}
    evidence_join = ",".join(levels_meta)
    for gid, pid in sorted(keys):
        in_b1 = (gid, pid) in b1_keys
        in_b2 = (gid, pid) in b2_keys
        seq_b1 = str(b1_seqs.get(gid, {}).get(pid) or "") if in_b1 else ""
        seq_b2 = str(b2_seqs.get(gid, {}).get(pid) or "") if in_b2 else ""
        length_b1 = (b1_lengths.get(gid, {}).get(pid)
                     if in_b1 and pid in (b1_lengths.get(gid) or {}) else None)
        length_b2 = (b2_lengths.get(gid, {}).get(pid)
                     if in_b2 and pid in (b2_lengths.get(gid) or {}) else None)
        if length_b1 is None and seq_b1:
            length_b1 = _seq_len(seq_b1)
        row_warnings: list[str] = []
        conflict = 0
        if length_b1 is not None and length_b2 is not None and int(length_b1) != int(length_b2):
            conflict = 1
            row_warnings.append(
                f"B1/B2 length mismatch ({length_b1} vs {length_b2})")
        seq = seq_b1 or seq_b2
        status = "ok"
        length: int | None
        if not seq:
            status = "missing_sequence"
            length = None
            row_warnings.append("candidate sequence missing")
            warnings.append(f"{gid}:{pid} missing candidate sequence")
        else:
            actual_len = _seq_len(seq)
            length = int(length_b1) if length_b1 is not None else (
                int(length_b2) if length_b2 is not None else actual_len)
            if actual_len != length:
                row_warnings.append(
                    f"sequence length {actual_len} differs from resolved length {length}")
        if gid not in gene_maps:
            gene_maps[gid] = _load_gene_map(paths, gid)
        gene_id = gene_maps[gid].get(pid, "")
        if conflict:
            warnings.append(f"{gid}:{pid} length mismatch B1={length_b1} B2={length_b2}")
        row = {
            "Family": INTEGRATED_FAMILY_KEY,
            "Genome_ID": gid,
            "Gene_ID": gene_id,
            "Protein_ID": pid,
            "Length": "" if length is None else int(length),
            "Length_B1": "" if length_b1 is None else int(length_b1),
            "Length_B2": "" if length_b2 is None else int(length_b2),
            "Length_Conflict": int(conflict),
            "In_B1": 1 if in_b1 else 0,
            "In_B2": 1 if in_b2 else 0,
            "B1_Families": ",".join(b1_sources.get(gid, {}).get(pid, []) if in_b1 else []),
            "B2_Models": ",".join(b2_sources.get(gid, {}).get(pid, []) if in_b2 else []),
            "B2_Evidence_Levels": evidence_join if in_b2 else "",
            "Source_B1_Run": str(b1_run_id) if in_b1 else "",
            "Source_B2_Run": str(b2_run_id) if in_b2 else "",
            "Status": status,
            "Warnings": "; ".join(row_warnings),
        }
        rows.append(row)
        if status == "ok" and seq:
            fasta_by_genome.setdefault(gid, []).append((pid, "", seq))
    if not any(r["Status"] == "ok" for r in rows):
        raise PanVariomeError("Integrated result has no candidate proteins with sequence")

    created_at = _utc_now()
    existing_ids = {str(r.run_id) for r in project.project_runs}
    runs_base = paths.root / "runs"
    runs_base.mkdir(parents=True, exist_ok=True)
    while True:
        run_id = new_run_id(INTEGRATED_RUN_PREFIX)
        if run_id not in existing_ids and not paths.run_root(run_id).exists():
            break
    final_dir = paths.run_root(run_id)
    staging = runs_base / f".{safe_tag(run_id)}.{uuid.uuid4().hex[:8]}.tmp"
    family_key = INTEGRATED_FAMILY_KEY
    family_label = _family_label(
        b1_family, b2_model, op, b2, root_path, str(b2_run_id))
    try:
        staging.mkdir(parents=True, exist_ok=False)
        candidates_dir = staging / "candidate_genes" / family_key
        candidates_dir.mkdir(parents=True, exist_ok=True)
        table = pd.DataFrame(rows, columns=INTEGRATED_CANDIDATE_COLUMNS)
        candidates_path = staging / "candidates.tsv"
        table.to_csv(candidates_path, sep="\t", index=False, encoding="utf-8",
                     lineterminator="\n")
        artifact_files: dict[str, str] = {}
        checksums: dict[str, str] = {"candidates.tsv": _sha256_file(candidates_path)}
        for gid, records in sorted(fasta_by_genome.items()):
            rel = f"candidate_genes/{family_key}/{family_key}_{safe_tag(gid)}.fa"
            dest = staging / rel
            write_fasta(records, dest, width=60)
            artifact_files[gid] = rel
            checksums[rel] = _sha256_file(dest)
        in_b1_count = sum(1 for r in rows if int(r["In_B1"]) == 1)
        in_b2_count = sum(1 for r in rows if int(r["In_B2"]) == 1)
        in_both_count = sum(1 for r in rows if int(r["In_B1"]) == 1 and int(r["In_B2"]) == 1)
        only_b1_count = sum(1 for r in rows if int(r["In_B1"]) == 1 and int(r["In_B2"]) == 0)
        only_b2_count = sum(1 for r in rows if int(r["In_B1"]) == 0 and int(r["In_B2"]) == 1)
        summary = {
            "schema": INTEGRATED_SCHEMA,
            "run_id": run_id,
            "project_id": project.project_id,
            "method": INTEGRATED_METHOD,
            "operation": op,
            "created_at": created_at,
            "b1_run_id": str(b1_run_id),
            "b2_run_id": str(b2_run_id),
            "b1_family": str(b1_family) if b1_family else "",
            "b2_model": str(b2_model) if b2_model else "",
            "evidence_levels": levels_meta,
            "genomes_b1": list(check.get("genomes_b1") or []),
            "genomes_b2": list(check.get("genomes_b2") or []),
            "common_genomes": common,
            "only_b1_genomes": list(check.get("only_b1_genomes") or []),
            "only_b2_genomes": list(check.get("only_b2_genomes") or []),
            "warnings": sorted(set(warnings)),
            "family_key": family_key,
            "family_label": family_label,
            "candidate_count": int(len(rows)),
            "usable_candidate_count": int(sum(1 for r in rows if r["Status"] == "ok")),
            "in_b1_count": int(in_b1_count),
            "in_b2_count": int(in_b2_count),
            "in_both_count": int(in_both_count),
            "only_b1_count": int(only_b1_count),
            "only_b2_count": int(only_b2_count),
            "artifacts": {
                "candidates_tsv": "candidates.tsv",
                "files": artifact_files,
            },
            "checksums": checksums,
        }
        (staging / "summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        os.replace(staging, final_dir)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise

    run = AnalysisRun(
        run_id=run_id,
        project_id=project.project_id,
        analysis_mode="family",
        reference_dataset=ReferenceDataset(
            kind="derived_integrated", files=[], labels=[]),
        status=STATUS_SUCCEEDED,
        created_at=created_at,
        completed_at=created_at,
        config_snapshot={
            "method": INTEGRATED_METHOD,
            "kind": "derived_integrated",
            "schema": INTEGRATED_SCHEMA,
            "operation": op,
            "b1_run_id": str(b1_run_id),
            "b2_run_id": str(b2_run_id),
            "b1_family": str(b1_family) if b1_family else "",
            "b2_model": str(b2_model) if b2_model else "",
            "evidence_levels": levels_meta,
            "family_key": family_key,
            "family_label": family_label,
            "summary_path": "summary.json",
        },
    )
    for gid in common:
        gr = GenomeRun(
            genome_id=gid, run_id=new_run_id(f"Genome-{gid}"),
            status=STATUS_SUCCEEDED, output_directory=str(final_dir),
            created_at=created_at, completed_at=created_at)
        run.add_genome_run(gr)
    run.sync_status()
    project.project_runs.append(run)
    try:
        paths.save_project(project)
    except Exception:
        try:
            project.project_runs.remove(run)
        except ValueError:
            pass
        shutil.rmtree(final_dir, ignore_errors=True)
        raise
    return {
        "ok": True,
        "run_id": run_id,
        "method": INTEGRATED_METHOD,
        "family_key": family_key,
        "family_label": family_label,
        "operation": op,
        "genome_check": check,
        "n_candidates": int(len(rows)),
        "n_usable_candidates": int(sum(1 for r in rows if r["Status"] == "ok")),
        "n_in_b1": int(in_b1_count),
        "n_in_b2": int(in_b2_count),
        "n_both": int(in_both_count),
        "n_only_b1": int(only_b1_count),
        "n_only_b2": int(only_b2_count),
        "warnings": sorted(set(warnings)),
        "summary_path": str(final_dir / "summary.json"),
        "candidates_path": str(final_dir / "candidates.tsv"),
        "files": {gid: str(final_dir / rel) for gid, rel in artifact_files.items()},
    }


def filter_integrated_candidates(
    root: str | Path,
    run_id: str,
    family: str,
    min_length: int,
    max_length: int,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """按闭区间过滤整合结果候选并写出 FASTA + summary + metadata。"""
    from .services_project_b1 import validate_protein_length_filter

    error = validate_protein_length_filter(min_length, max_length)
    if error:
        raise PanVariomeError(error)
    root_path = _root(root)
    paths = ProjectPaths(root_path)
    run_dir, summary = _read_summary(paths, str(run_id))
    if not _is_integrated_run_meta(summary):
        raise PanVariomeError(f"Not an integrated result: {run_id}")
    lengths = integrated_family_lengths(root_path, str(run_id), str(family))
    if not lengths:
        raise PanVariomeError(f"No candidate proteins found in integrated result: {run_id}")
    target = (Path(out_dir).expanduser().resolve() if out_dir is not None
              else run_dir / INTEGRATED_QC_DIRNAME / safe_tag(str(family)))
    target.mkdir(parents=True, exist_ok=True)
    safe_family = safe_tag(str(family))
    family_key = str(summary.get("family_key") or INTEGRATED_FAMILY_KEY)
    seq_dir = run_dir / "candidate_genes" / family_key
    files: dict[str, str] = {}
    rows: list[dict[str, Any]] = []
    warnings: list[str] = []
    total_retained = total_removed = 0
    for gid in sorted(lengths):
        genome_lengths = lengths[gid]
        original = len(genome_lengths)
        retained_ids = [pid for pid, length in genome_lengths.items()
                        if min_length <= length <= max_length]
        source_fasta = seq_dir / f"{family_key}_{safe_tag(gid)}.fa"
        seqs = {str(k): str(v) for k, v in read_fasta(source_fasta).items()} if source_fasta.is_file() else {}
        records: list[tuple[str, str, str]] = []
        for pid in retained_ids:
            seq = seqs.get(pid)
            if not seq:
                warnings.append(f"{gid}: missing sequence for {pid}")
                continue
            actual = _seq_len(seq)
            if actual != genome_lengths[pid]:
                warnings.append(
                    f"{gid}: sequence length mismatch for {pid} "
                    f"(expected {genome_lengths[pid]}, got {actual})")
                continue
            records.append((pid, "", seq))
        dest = target / f"{safe_family}_{safe_tag(gid)}.fa"
        write_fasta(records, dest, width=60)
        files[gid] = str(dest)
        retained_n = len(records)
        removed_n = original - retained_n
        total_retained += retained_n
        total_removed += removed_n
        pct = round(retained_n / original * 100.0, 2) if original else 0.0
        rows.append({
            "Genome": gid,
            "Original_Count": original,
            "Retained_Count": retained_n,
            "Removed_Count": removed_n,
            "Retained_Percentage": pct,
            "Min_Length": int(min_length),
            "Max_Length": int(max_length),
        })
    summary_path = target / "filter_summary.tsv"
    pd.DataFrame(rows, columns=INTEGRATED_QC_SUMMARY_COLUMNS).to_csv(
        summary_path, sep="\t", index=False, encoding="utf-8", lineterminator="\n")
    metadata = {
        "method": INTEGRATED_METHOD,
        "run_id": str(run_id),
        "family": str(family),
        "family_key": family_key,
        "family_label": str(summary.get("family_label") or ""),
        "operation": str(summary.get("operation") or ""),
        "b1_run_id": str(summary.get("b1_run_id") or ""),
        "b2_run_id": str(summary.get("b2_run_id") or ""),
        "evidence_levels": list(summary.get("evidence_levels") or []),
        "min_length": int(min_length),
        "max_length": int(max_length),
        "retained": int(total_retained),
        "removed": int(total_removed),
        "warnings": warnings,
    }
    metadata_path = target / "filter_metadata.json"
    metadata_path.write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return {
        "ok": True,
        "method": INTEGRATED_METHOD,
        "family": str(family),
        "family_key": family_key,
        "family_label": str(summary.get("family_label") or ""),
        "min_length": int(min_length),
        "max_length": int(max_length),
        "evidence_levels": [],
        "out_dir": str(target),
        "files": files,
        "summary_path": str(summary_path),
        "metadata_path": str(metadata_path),
        "retained": int(total_retained),
        "removed": int(total_removed),
        "warnings": warnings,
    }


def _is_integrated_run_meta(summary: Mapping[str, Any]) -> bool:
    return (str(summary.get("method") or "") == INTEGRATED_METHOD
            or str(summary.get("schema") or "") == INTEGRATED_SCHEMA)


__all__ = [
    "INTEGRATED_METHOD", "INTEGRATED_SCHEMA", "INTEGRATED_RUN_PREFIX",
    "INTEGRATED_FAMILY_KEY", "INTEGRATED_QC_DIRNAME",
    "INTEGRATED_OPERATIONS", "INTEGRATED_CANDIDATE_COLUMNS",
    "INTEGRATED_QC_SUMMARY_COLUMNS",
    "check_integration_genomes", "integrate_b1_b2_results",
    "list_integrated_runs", "integrated_run_output_dir",
    "delete_integrated_run", "integrated_families",
    "integrated_family_lengths", "filter_integrated_candidates",
]

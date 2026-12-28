"""B2 family QC: model enumeration, candidate lengths, evidence filter and export."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b2 as b2
from panvariome.gui.controllers import ProjectController
from panvariome.homology.core.models import (
    STATUS_SUCCEEDED, AnalysisConfig, ReferenceDataset,
)
from panvariome.homology.core.store import ProjectPaths

from test_project_b2 import HMM, _project, _write


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _protein_sequence(length: int, seed: str = "A") -> str:
    return (seed * ((length // len(seed)) + 1))[:length]


def _b2_qc_project(tmp_path: Path):
    controller, root = _project(tmp_path, gids=("G1", "G2"))
    seqs = {
        "G1": {"p1": _protein_sequence(10, "MKAVLGGHHI"),
               "p2": _protein_sequence(12, "MKAVLGGHHIII"),
               "p3": _protein_sequence(15, "MKAVLGGHHIIIIII")},
        "G2": {"p1": _protein_sequence(18, "MKAVLGGHHIIIIIIII"),
               "p2": _protein_sequence(20, "MKAVLGGHHIIIIIIIIII")},
    }
    for gid, mapping in seqs.items():
        _write(root / "genomes" / gid / "prepared" / "proteins.fasta",
               "".join(f">{pid}\n{seq}\n" for pid, seq in mapping.items()))

    project, paths = b2._project(root)
    reference = ReferenceDataset(kind="family_pfam", files=[str(HMM)],
                                 labels=["TestFam"])
    run = project.new_run(run_id="RUN_B2_QC", analysis_mode="family",
                          reference=reference)
    run.config_snapshot["method"] = "pfam"
    paths.create_run_skeleton(project, run.run_id)

    hits_cols = [
        "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
        "Method", "Identity", "Alignment_Length", "Query_Coverage",
        "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
        "Pfam_ID", "Domain_Start", "Domain_End", "Domain_Evalue",
        "Domain_Coverage", "Evidence_Level", "Significant", "Genome_ID",
    ]
    hit_rows = [
        # G1: Transferase has p1 (high), p2 (low, no domain row), p3 (partial)
        ("G1", "p1", "Transferase", "PF02458.21", "high_confidence", 5),
        ("G1", "p2", "Transferase", "PF02458.21", "low_confidence", 2),
        ("G1", "p3", "Transferase", "PF02458.21", "partial_domain", 7),
        ("G1", "p1", "OtherModel", "", "partial_domain", 4),
        # G2: same model / same Protein_ID namespace, larger protein length
        ("G2", "p1", "Transferase", "PF02458.21", "high_confidence", 9),
        ("G2", "p2", "Transferase", "PF02458.21", "partial_domain", 11),
    ]
    domain_rows = [
        ("G1", "p1", "Transferase", "PF02458.21", 10, "high_confidence", 1),
        ("G1", "p1", "Transferase", "PF02458.21", 10, "high_confidence", 2),
        ("G1", "p3", "Transferase", "PF02458.21", 15, "partial_domain", 1),
        ("G1", "p1", "OtherModel", "", 10, "partial_domain", 1),
        ("G2", "p1", "Transferase", "PF02458.21", 18, "high_confidence", 1),
        ("G2", "p2", "Transferase", "PF02458.21", 20, "partial_domain", 1),
    ]

    frames_by_gid = {"G1": [], "G2": []}
    dom_by_gid = {"G1": [], "G2": []}
    for gid, pid, model, pfam, evidence, aln in hit_rows:
        frames_by_gid[gid].append({
            "Species": gid, "Gene_ID": f"g_{pid}",
            "Transcript_ID": f"t_{pid}", "Protein_ID": pid,
            "Reference_ID": model, "Method": "pfam_hmm", "Identity": "",
            "Alignment_Length": str(aln), "Query_Coverage": "80",
            "Subject_Coverage": "80", "E_value": "1e-20", "Bit_Score": "50",
            "Homology_Class": "candidate", "Pfam_ID": pfam,
            "Domain_Start": "1", "Domain_End": str(aln),
            "Domain_Evalue": "1e-20", "Domain_Coverage": "80",
            "Evidence_Level": evidence, "Significant": "True", "Genome_ID": gid,
        })
    for gid, pid, model, pfam, length, evidence, idx in domain_rows:
        dom_by_gid[gid].append({
            "Species": gid, "Protein_ID": pid, "Gene_ID": f"g_{pid}",
            "Transcript_ID": f"t_{pid}", "Pfam_ID": pfam, "Model_Name": model,
            "Model_Length": "100", "Protein_Length": str(length),
            "Domain_Index": str(idx), "Domain_Of": "2",
            "Domain_Start": "1", "Domain_End": "5", "HMM_Start": "1",
            "HMM_End": "5", "Domain_Evalue": "1e-10",
            "Domain_CEvalue": "1e-12", "Domain_Bit_Score": "30",
            "Domain_Coverage": "0.8", "Protein_Coverage": "0.5",
            "HMM_Coverage": "0.8", "HMM_Span": "5", "Protein_Span": "5",
            "Accuracy": "0.9", "Evidence_Level": evidence, "Method": "pfam_hmm",
        })

    for gid in ("G1", "G2"):
        results = paths.run_genome_results(run.run_id, gid)
        pd.DataFrame(frames_by_gid[gid], columns=hits_cols).to_csv(
            results / "pfam_hits.tsv", sep="\t", index=False)
        pd.DataFrame(dom_by_gid[gid]).to_csv(
            results / "domain_evidence.tsv", sep="\t", index=False)
        _write(results / "annotated_results.tsv",
               (results / "pfam_hits.tsv").read_text(encoding="utf-8"))
        _write(results / "run_metadata.json", '{"ok": true}\n')
        gr = run.genome_runs[gid]
        gr.mark(STATUS_SUCCEEDED, stage="stage5")

    # by_species FASTA for G2 only (G1 falls back to prepared proteins)
    g2_by = (paths.run_genome_results(run.run_id, "G2").parent
             / "references" / "pfam" / "by_species" / "G2.family.fasta")
    _write(g2_by, "".join(f">p1 description\n{seqs['G2']['p1']}\n"
                          f">p2 description\n{seqs['G2']['p2']}\n".splitlines(True)))
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, run.run_id)
    return controller, root, run.run_id, seqs, results_dir(root, run.run_id, "G1")


def results_dir(root: Path, run_id: str, gid: str) -> Path:
    return ProjectPaths(root).run_genome_results(run_id, gid)


def test_b2_family_qc_runs_and_models(tmp_path):
    _controller, root, run_id, _seqs, _res = _b2_qc_project(tmp_path)
    runs = b2.list_b2_family_qc_runs(root)
    assert [r["run_id"] for r in runs] == [run_id]
    assert runs[0]["method"] == "b2" and runs[0]["has_output"] is True

    models = b2.list_b2_family_qc_models(root, run_id)
    assert [m["key"] for m in models] == ["OtherModel", "Transferase"]
    by_key = {m["key"]: m for m in models}
    assert by_key["OtherModel"]["label"] == "OtherModel"
    assert by_key["OtherModel"]["pfam_id"] == ""
    assert by_key["Transferase"]["label"] == "Transferase [PF02458.21]"
    assert by_key["Transferase"]["pfam_id"] == "PF02458.21"


def test_b2_family_candidate_lengths_dedup_fallback_and_evidence(tmp_path):
    _controller, root, run_id, _seqs, _res = _b2_qc_project(tmp_path)
    lengths = b2.b2_family_candidate_lengths(root, run_id, "Transferase")
    assert lengths == {
        "G1": {"p1": 10, "p2": 12, "p3": 15},
        "G2": {"p1": 18, "p2": 20},
    }
    # p2 in G1 has no domain row: length comes from prepared FASTA fallback,
    # never from Alignment_Length (2 aa) or Model_Length.
    high = b2.b2_family_candidate_lengths(
        root, run_id, "Transferase", evidence_levels=["high_confidence"])
    assert high == {"G1": {"p1": 10}, "G2": {"p1": 18}}
    high_partial = b2.b2_family_candidate_lengths(
        root, run_id, "Transferase",
        evidence_levels=["high_confidence", "partial_domain"])
    assert high_partial == {
        "G1": {"p1": 10, "p3": 15},
        "G2": {"p1": 18, "p2": 20},
    }
    with pytest.raises(PanVariomeError, match="at least one evidence"):
        b2.b2_family_candidate_lengths(root, run_id, "Transferase", evidence_levels=[])
    with pytest.raises(PanVariomeError, match="Unknown B2 evidence"):
        b2.b2_family_candidate_lengths(
            root, run_id, "Transferase", evidence_levels=["bogus"])


def test_filter_b2_family_candidates_export_and_boundaries(tmp_path):
    _controller, root, run_id, seqs, res_dir = _b2_qc_project(tmp_path)
    hit_path = res_dir / "pfam_hits.tsv"
    dom_path = res_dir / "domain_evidence.tsv"
    before = (_sha(hit_path), _sha(dom_path))

    out = b2.filter_b2_family_candidates(
        root, run_id, "Transferase", 10, 15)
    target = root / "runs" / run_id / "family_qc_b2" / "Transferase"
    assert Path(out["out_dir"]) == target
    assert out["method"] == "b2" and out["family"] == "Transferase"
    assert out["retained"] == 3 and out["removed"] == 2
    fasta = target / "Transferase_G1.fa"
    assert fasta.is_file() and out["files"]["G1"] == str(fasta)
    # G1 keeps p1=10 (boundary), p2=12, p3=15 (boundary); p2 from fallback
    written = fasta.read_text(encoding="utf-8")
    assert ">p1" in written and ">p2" in written and ">p3" in written
    summary = pd.read_csv(target / "filter_summary.tsv", sep="\t")
    assert list(summary.columns) == [
        "Genome", "Original_Count", "Retained_Count", "Removed_Count",
        "Retained_Percentage", "Min_Length", "Max_Length",
    ]
    g1 = summary.loc[summary["Genome"] == "G1"].iloc[0]
    assert int(g1["Original_Count"]) == 3
    assert int(g1["Retained_Count"]) == 3 and int(g1["Removed_Count"]) == 0
    g2 = summary.loc[summary["Genome"] == "G2"].iloc[0]
    assert int(g2["Retained_Count"]) == 0 and int(g2["Removed_Count"]) == 2
    import json
    meta = json.loads((target / "filter_metadata.json").read_text(encoding="utf-8"))
    assert meta["method"] == "b2" and meta["model_name"] == "Transferase"
    assert sorted(meta["evidence_levels"]) == [
        "high_confidence", "low_confidence", "partial_domain"]
    assert (_sha(hit_path), _sha(dom_path)) == before

    # evidence filter combined with length range
    out2 = b2.filter_b2_family_candidates(
        root, run_id, "Transferase", 10, 15,
        evidence_levels=["high_confidence", "partial_domain"], out_dir=tmp_path / "qc2")
    assert out2["retained"] == 2
    assert ">p1" in (tmp_path / "qc2" / "Transferase_G1.fa").read_text(encoding="utf-8")
    assert ">p2" not in (tmp_path / "qc2" / "Transferase_G1.fa").read_text(encoding="utf-8")

    with pytest.raises(PanVariomeError):
        b2.filter_b2_family_candidates(root, run_id, "Transferase", 100, 100)
    with pytest.raises(PanVariomeError, match="No candidate proteins"):
        b2.filter_b2_family_candidates(root, run_id, "NOPE", 10, 100)


def test_controller_family_qc_dispatch_for_b2(tmp_path):
    controller, root, run_id, _seqs, _res = _b2_qc_project(tmp_path)
    runs = controller.family_qc_runs("all")
    b2_runs = [r for r in runs if r["method"] == "b2"]
    assert [r["run_id"] for r in b2_runs] == [run_id]
    models = controller.family_qc_families("b2", run_id)
    assert models[1]["key"] == "Transferase"
    lengths = controller.family_qc_lengths(
        "b2", run_id, "Transferase", evidence_levels=["high_confidence"])
    assert lengths == {"G1": {"p1": 10}, "G2": {"p1": 18}}
    exported = controller.family_qc_export_filtered(
        "b2", run_id, "Transferase", 1, 20,
        evidence_levels=["high_confidence"], out_dir=tmp_path / "ctrl_out")
    assert exported["retained"] == 2
    with pytest.raises(PanVariomeError, match="Unknown Family QC method"):
        controller.family_qc_families("bad", run_id)

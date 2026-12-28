"""Phase 5：B1/B2 项目级证据整合回归测试（无需外部工具）。"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.homology.core.models import (
    STATUS_SUCCEEDED,
    GenomeCollection,
    GenomeInput,
    MultiGenomeProject,
    ReferenceDataset,
)
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.evidence.models import (
    EVIDENCE_KINDS,
    EvidenceBundle,
    EvidenceError,
    EvidenceItem,
    HomologyEvidence,
)
from panvariome.homology.evidence.project import collect_project_evidence

GFF = "##gff-version 3\n"
PEP = ">tA\nMKMKMKMKMK\n"
MAPPING_COLUMNS = (
    "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Original_Protein_ID",
    "Protein_Length", "N_Candidates", "Selected", "Tie_Broken", "N_CDS",
    "CDS_Length", "Notes", "Genome_ID", "Assembly", "Subgenome",
    "Annotation_Source", "Chromosome",
)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _write_json(path: Path, payload: dict) -> Path:
    return _write(path, json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def _write_tsv(path: Path, rows: list[dict], columns: list[str]) -> Path:
    df = pd.DataFrame(rows, columns=columns)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")
    return path


def _hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _project(tmp_path: Path, gids: tuple[str, ...] = ("G1", "G2")):
    root = tmp_path / "project"
    paths = ProjectPaths(root)
    collection = GenomeCollection()
    for gid in gids:
        gff = _write(root / "inputs" / f"{gid}.gff3", GFF)
        pep = _write(root / "inputs" / f"{gid}.fasta", PEP)
        collection.add(GenomeInput(genome_id=gid, gff3=gff, protein_fasta=pep,
                                   species=gid, assembly=f"A-{gid}", subgenome="A"))
    project = MultiGenomeProject(project_id="P1", project_name="Evidence",
                                 genome_collection=collection, root=root)
    paths.create_skeleton(project)
    for gid in gids:
        rows = [{
            "Species": gid, "Gene_ID": "geneA", "Transcript_ID": f"t{gid}",
            "Protein_ID": f"p{gid}", "Original_Protein_ID": f"p{gid}",
            "Protein_Length": "10", "N_Candidates": "1", "Selected": "yes",
            "Tie_Broken": "no", "N_CDS": "1", "CDS_Length": "30", "Notes": "",
            "Genome_ID": gid, "Assembly": f"A-{gid}", "Subgenome": "A",
            "Annotation_Source": "test", "Chromosome": "chr1",
        }]
        _write_tsv(paths.genome_prepared(gid) / "gene_protein_map.tsv",
                   rows, list(MAPPING_COLUMNS))
    return project, paths


def _run(project: MultiGenomeProject, paths: ProjectPaths, run_id: str, mode: str):
    run = project.new_run(run_id=run_id, analysis_mode=mode,
                          reference=ReferenceDataset(kind=mode))
    paths.create_run_skeleton(project, run_id)
    for genome_run in run.genome_runs.values():
        genome_run.mark(STATUS_SUCCEEDED, stage="stage5")
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, run_id)
    return run


def _meta(results_dir: Path, *, analysis_mode: str, method: str = "") -> None:
    payload = {"genome_id": results_dir.parent.name, "analysis_mode": analysis_mode,
               "status": "ok", "params": {"identity": "30"}}
    if method:
        payload["method"] = method
    _write_json(results_dir / "run_metadata.json", payload)
    _write_json(results_dir / "workflow_fingerprint.json", {
        "workflow_version": "4.0",
        "algorithm_version": "family-sequence/5",
        "prepared_protein_sha256": "abc123",
    })


def _add_b1(project: MultiGenomeProject, paths: ProjectPaths, run_id: str) -> list[Path]:
    _run(project, paths, run_id, "family")
    files: list[Path] = []
    cols = ["Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
            "Method", "Identity", "Alignment_Length", "Query_Coverage",
            "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
            "Reference_Rank", "Genome_ID", "Family", "Assembly", "Subgenome"]
    for gid in project.genome_collection.genome_ids():
        results = paths.run_genome_results(run_id, gid)
        row = {"Species": gid, "Gene_ID": "geneA", "Transcript_ID": f"t{gid}",
               "Protein_ID": f"p{gid}", "Reference_ID": "fam1",
               "Method": "blastp_family", "Identity": "80", "Alignment_Length": "30",
               "Query_Coverage": "90", "Subject_Coverage": "90", "E_value": "1e-10",
               "Bit_Score": "80", "Homology_Class": "putative_homolog",
               "Reference_Rank": "1", "Genome_ID": gid, "Family": "fam1",
               "Assembly": f"A-{gid}", "Subgenome": "A"}
        _write_tsv(results / "sequence_hits.tsv", [row], cols)
        members = _write_tsv(results / "references" / "fam1" / "family_members.tsv",
                             [row], cols)
        _write_json(results / "references" / "fam1" / "family_report.json",
                    {"module": "homology.family.sequence"})
        _meta(results, analysis_mode="family", method="sequence")
        files.extend([results / "sequence_hits.tsv", members])
    return files


def _add_b2(project: MultiGenomeProject, paths: ProjectPaths, run_id: str,
            *, gid: str = "G1") -> list[Path]:
    if not any(r.run_id == run_id for r in project.project_runs):
        _run(project, paths, run_id, "family")
    results = paths.run_genome_results(run_id, gid)
    hit_cols = ["Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
                "Method", "Identity", "Alignment_Length", "Query_Coverage",
                "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
                "Pfam_ID", "Domain_Start", "Domain_End", "Domain_Evalue",
                "Domain_Coverage", "Evidence_Level", "Significant", "Genome_ID"]
    hit = {"Species": gid, "Gene_ID": "geneA", "Transcript_ID": f"t{gid}",
           "Protein_ID": "pG1", "Reference_ID": "", "Method": "hmmer_pfam",
           "Identity": "", "Alignment_Length": "50", "Query_Coverage": "90",
           "Subject_Coverage": "80", "E_value": "1e-20", "Bit_Score": "90",
           "Homology_Class": "domain_hit", "Pfam_ID": "PF00001",
           "Domain_Start": "10", "Domain_End": "50", "Domain_Evalue": "1e-25",
           "Domain_Coverage": "80", "Evidence_Level": "high_confidence",
           "Significant": "yes", "Genome_ID": gid}
    hits = _write_tsv(results / "pfam_hits.tsv", [hit], hit_cols)
    domain_cols = ["Species", "Protein_ID", "Gene_ID", "Transcript_ID", "Pfam_ID",
                   "Model_Name", "Model_Length", "Protein_Length", "Domain_Index",
                   "Domain_Of", "Domain_Start", "Domain_End", "HMM_Start", "HMM_End",
                   "Domain_Evalue", "Domain_CEvalue", "Domain_Bit_Score",
                   "Domain_Coverage", "Protein_Coverage", "HMM_Coverage", "HMM_Span",
                   "Protein_Span", "Accuracy", "Evidence_Level", "Method"]
    domain = {"Species": gid, "Protein_ID": "pG1", "Gene_ID": "geneA",
              "Transcript_ID": f"t{gid}", "Pfam_ID": "PF00001",
              "Model_Name": "PF00001.1", "Model_Length": "50",
              "Protein_Length": "100", "Domain_Index": "1", "Domain_Of": "1",
              "Domain_Start": "10", "Domain_End": "50", "HMM_Start": "1",
              "HMM_End": "40", "Domain_Evalue": "1e-25", "Domain_CEvalue": "1e-28",
              "Domain_Bit_Score": "90", "Domain_Coverage": "80",
              "Protein_Coverage": "40", "HMM_Coverage": "80", "HMM_Span": "40",
              "Protein_Span": "40", "Accuracy": "0.98",
              "Evidence_Level": "high_confidence", "Method": "hmmer_pfam"}
    domains = _write_tsv(results / "domain_evidence.tsv", [domain], domain_cols)
    _meta(results, analysis_mode="family", method="pfam")
    return [hits, domains]


def test_collects_all_evidence_kinds_with_explicit_status(tmp_path):
    project, paths = _project(tmp_path)
    _add_b1(project, paths, "RUN_B1")
    _add_b2(project, paths, "RUN_B2")
    out = collect_project_evidence(project, paths)
    kinds = {row["Evidence_Type"] for row in out.details
             if row["Record_Type"] == "evidence"}
    assert set(EVIDENCE_KINDS) <= kinds
    assert out.bundle.status_counts()["rbh"]["not_run"] == 2


def test_genome_id_and_gene_id_do_not_cross_merge(tmp_path):
    project, paths = _project(tmp_path)
    _add_b1(project, paths, "RUN_B1")
    out = collect_project_evidence(project, paths)
    pairs = [row for row in out.details if row["Evidence_Type"] == "sequence"]
    assert len({row["Pair_ID"] for row in pairs}) == 2
    assert {row["Genome_ID"] for row in pairs} == {"G1", "G2"}
    assert all(row["Gene_ID"] == "geneA" for row in pairs)
    assert {row["Protein_ID"] for row in pairs} == {"pG1", "pG2"}


def test_relation_label_rules_are_enforced():
    strict = HomologyEvidence(pair_id="x", ref_id="r", candidate_id="c",
                              relation_label="strict_rbh")
    with pytest.raises(EvidenceError):
        strict.validate()

    for label in ("putative_ortholog", "paralog", "putative_homeolog"):
        pair = HomologyEvidence(pair_id=label, ref_id="r", candidate_id="c",
                                relation_label=label)
        pair.add(EvidenceItem(kind="subgenome", value={"subgenome": "A"},
                              status="present"))
        with pytest.raises(EvidenceError):
            pair.validate()


def test_b2_keeps_domain_details_without_inventing_reason(tmp_path):
    project, paths = _project(tmp_path, gids=("G1",))
    files = _add_b2(project, paths, "RUN_B2")
    before = {path: _hash(path) for path in files}
    out = collect_project_evidence(project, paths)
    rows = [row for row in out.details if row["Record_Type"] == "pfam_domain"]
    assert len(rows) == 1
    detail = rows[0]
    assert detail["Evidence_Type"] == "not_applicable"
    assert detail["Status"] == "present"
    result = json.loads(detail["Result_JSON"])
    assert result["Evidence_Level"] == "high_confidence"
    assert result["Domain_Start"] == "10"
    assert "unavailable_from_persisted_outputs" in detail["Details_JSON"]
    assert all(_hash(path) == digest for path, digest in before.items())


def test_b1_b2_raw_files_are_unchanged(tmp_path):
    project, paths = _project(tmp_path)
    raw: list[Path] = []
    raw.extend(_add_b1(project, paths, "RUN_B1"))
    raw.extend(_add_b2(project, paths, "RUN_B2"))
    before = {path: _hash(path) for path in raw}
    collect_project_evidence(project, paths)
    assert all(_hash(path) == digest for path, digest in before.items())


def test_b1_does_not_claim_rbh_evidence(tmp_path):
    project, paths = _project(tmp_path, gids=("G1",))
    _add_b1(project, paths, "RUN_B1")
    out = collect_project_evidence(project, paths)
    rbh = [row for row in out.details if row["Evidence_Type"] == "rbh"]
    assert rbh and all(row["Status"] == "not_run" for row in rbh)


def test_empty_project_has_no_evidence_and_no_crash(tmp_path):
    project, paths = _project(tmp_path)
    out = collect_project_evidence(project, paths)
    assert out.bundle.status_counts()["sequence"]["not_run"] == 0
    assert out.details == []
    assert out.warnings == []


def test_roundtrip_bundle_shape_is_still_valid(tmp_path):
    project, paths = _project(tmp_path, gids=("G1",))
    _add_b1(project, paths, "RUN_B1")
    out = collect_project_evidence(project, paths)
    assert isinstance(out.bundle, EvidenceBundle)
    assert len(out.bundle.pairs) == 1
    assert out.bundle.pairs[0].validate() is None

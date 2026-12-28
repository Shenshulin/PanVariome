"""Phase 5：统一项目报告回归测试（无需外部工具）。"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from panvariome.homology.core.models import (
    STATUS_FAILED,
    STATUS_SUCCEEDED,
    GenomeCollection,
    GenomeInput,
    MultiGenomeProject,
    ReferenceDataset,
)
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.reporting import family_report as fr
from panvariome.homology.reporting.project_report import write_project_report

GFF = "##gff-version 3\n"
PEP = ">pG1\nMKMKMKMKMK\n"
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
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False,
                                               lineterminator="\n")
    return path


def _project(tmp_path: Path):
    root = tmp_path / "project"
    paths = ProjectPaths(root)
    collection = GenomeCollection()
    for gid in ("G1", "G2"):
        gff = _write(root / "inputs" / f"{gid}.gff3", GFF)
        pep = _write(root / "inputs" / f"{gid}.fasta", PEP)
        collection.add(GenomeInput(genome_id=gid, gff3=gff, protein_fasta=pep,
                                   species=gid, subgenome="A"))
    project = MultiGenomeProject(project_id="P1", project_name="Report",
                                 genome_collection=collection, root=root)
    paths.create_skeleton(project)
    for gid in ("G1", "G2"):
        _write_tsv(paths.genome_prepared(gid) / "gene_protein_map.tsv", [{
            "Species": gid, "Gene_ID": f"gene-{gid}", "Transcript_ID": f"t{gid}",
            "Protein_ID": f"p{gid}", "Original_Protein_ID": f"p{gid}",
            "Protein_Length": "10", "N_Candidates": "1", "Selected": "yes",
            "Tie_Broken": "no", "N_CDS": "1", "CDS_Length": "30", "Notes": "",
            "Genome_ID": gid, "Assembly": f"A-{gid}", "Subgenome": "A",
            "Annotation_Source": "test", "Chromosome": "chr1",
        }], list(MAPPING_COLUMNS))
        _write_json(paths.genome_prepared(gid) / "input_fingerprint.json", {
            "genome_id": gid, "dna_fasta_sha256": "dna-sha", "gff3_sha256": "gff-sha",
        })
    return project, paths


def _run(project: MultiGenomeProject, paths: ProjectPaths, run_id: str, mode: str):
    run = project.new_run(run_id=run_id, analysis_mode=mode,
                          reference=ReferenceDataset(kind=mode))
    paths.create_run_skeleton(project, run_id)
    paths.save_run(project, run_id)
    return run


def _meta(paths: ProjectPaths, run_id: str, gid: str, *, mode: str,
          method: str = "") -> None:
    results = paths.run_genome_results(run_id, gid)
    payload = {"genome_id": gid, "analysis_mode": mode, "status": "ok",
               "params": {"evalue": "1e-5"}}
    if method:
        payload["method"] = method
    _write_json(results / "run_metadata.json", payload)
    _write_json(results / "workflow_fingerprint.json", {
        "workflow_version": "4.0",
        "algorithm_version": "family-pfam/1",
        "prepared_protein_sha256": "protein-sha",
    })
    _write_json(paths.run_root(run_id) / "reference_manifest.json", {
        "kind": mode, "references": [{"label": "ref1", "sha256": "ref-sha"}],
    })


def _add_b1(project, paths, run_id: str) -> None:
    _run(project, paths, run_id, "family")
    cols = ["Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
            "Method", "Identity", "Alignment_Length", "Query_Coverage",
            "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
            "Reference_Rank", "Genome_ID", "Family", "Assembly", "Subgenome"]
    for gid in ("G1", "G2"):
        results = paths.run_genome_results(run_id, gid)
        row = {"Species": gid, "Gene_ID": f"gene-{gid}", "Transcript_ID": f"t{gid}",
               "Protein_ID": f"p{gid}", "Reference_ID": "fam1",
               "Method": "blastp_family", "Identity": "80", "Alignment_Length": "30",
               "Query_Coverage": "90", "Subject_Coverage": "90", "E_value": "1e-10",
               "Bit_Score": "80", "Homology_Class": "candidate",
               "Reference_Rank": "1", "Genome_ID": gid, "Family": "fam1",
               "Assembly": f"A-{gid}", "Subgenome": "A"}
        _write_tsv(results / "sequence_hits.tsv", [row], cols)
        _write_tsv(results / "references" / "fam1" / "family_members.tsv", [row], cols)
        _meta(paths, run_id, gid, mode="family", method="sequence")
        project.get_run(run_id).genome_runs[gid].mark(STATUS_SUCCEEDED, stage="stage5")
    project.get_run(run_id).sync_status()
    paths.save_project(project)
    paths.save_run(project, run_id)


def _add_b2(project, paths, run_id: str) -> None:
    _run(project, paths, run_id, "family")
    cols = ["Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
            "Method", "Identity", "Alignment_Length", "Query_Coverage",
            "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
            "Pfam_ID", "Domain_Start", "Domain_End", "Domain_Evalue",
            "Domain_Coverage", "Evidence_Level", "Significant", "Genome_ID"]
    results = paths.run_genome_results(run_id, "G1")
    row = {"Species": "G1", "Gene_ID": "gene-G1", "Transcript_ID": "tG1",
           "Protein_ID": "pG1", "Reference_ID": "", "Method": "hmmer_pfam",
           "Identity": "", "Alignment_Length": "50", "Query_Coverage": "90",
           "Subject_Coverage": "80", "E_value": "1e-20", "Bit_Score": "90",
           "Homology_Class": "domain_hit", "Pfam_ID": "PF00001",
           "Domain_Start": "10", "Domain_End": "50", "Domain_Evalue": "1e-25",
           "Domain_Coverage": "80", "Evidence_Level": "high_confidence",
           "Significant": "yes", "Genome_ID": "G1"}
    _write_tsv(results / "pfam_hits.tsv", [row], cols)
    _write_tsv(results / "domain_evidence.tsv", [{
        "Species": "G1", "Protein_ID": "pG1", "Gene_ID": "gene-G1",
        "Transcript_ID": "tG1", "Pfam_ID": "PF00001", "Model_Name": "PF00001.1",
        "Model_Length": "50", "Protein_Length": "100", "Domain_Index": "1",
        "Domain_Of": "1", "Domain_Start": "10", "Domain_End": "50",
        "HMM_Start": "1", "HMM_End": "40", "Domain_Evalue": "1e-25",
        "Domain_CEvalue": "1e-28", "Domain_Bit_Score": "90",
        "Domain_Coverage": "80", "Protein_Coverage": "40", "HMM_Coverage": "80",
        "HMM_Span": "40", "Protein_Span": "40", "Accuracy": "0.98",
        "Evidence_Level": "high_confidence", "Method": "hmmer_pfam",
    }], ["Species", "Protein_ID", "Gene_ID", "Transcript_ID", "Pfam_ID",
         "Model_Name", "Model_Length", "Protein_Length", "Domain_Index",
         "Domain_Of", "Domain_Start", "Domain_End", "HMM_Start", "HMM_End",
         "Domain_Evalue", "Domain_CEvalue", "Domain_Bit_Score", "Domain_Coverage",
         "Protein_Coverage", "HMM_Coverage", "HMM_Span", "Protein_Span",
         "Accuracy", "Evidence_Level", "Method"])
    _meta(paths, run_id, "G1", mode="family", method="pfam")
    project.get_run(run_id).genome_runs["G1"].mark(STATUS_SUCCEEDED, stage="stage5")
    gr = project.get_run(run_id).genome_runs["G2"]
    gr.mark(STATUS_FAILED, error="B2 测试失败", stage="stage4")
    project.get_run(run_id).sync_status()
    paths.save_project(project)
    paths.save_run(project, run_id)


def _build_project(tmp_path: Path):
    project, paths = _project(tmp_path)
    _add_b1(project, paths, "RUN_B1")
    _add_b2(project, paths, "RUN_B2")
    return project, paths


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_writes_all_project_outputs(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    assert out.ok
    for key in ("gene_catalog", "evidence_matrix", "evidence_details",
                "genome_statistics", "cross_genome_comparison",
                "report_json", "report_html"):
        assert out.report_paths[key].is_file()
    assert "<html" in out.report_paths["report_html"].read_text(encoding="utf-8")


def test_report_statistics_match_raw_results(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    payload = read_json(out.report_paths["report_json"])
    assert payload["analyses"] == {}
    assert payload["family_sequence"] == {"G1": {"n_pairs": 1}, "G2": {"n_pairs": 1}}
    assert payload["family_pfam"] == {
        "G1": {"n_domain_details": 1}, "G2": {"n_domain_details": 0}}
    stats = pd.read_csv(out.report_paths["genome_statistics"], sep="\t", dtype=str)
    assert set(stats["Genome_ID"]) == {"G1", "G2"}
    assert int(stats.loc[stats["Genome_ID"] == "G1", "n_genes"].iloc[0]) == 1


def test_partial_failure_is_reported_explicitly(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    payload = read_json(out.report_paths["report_json"])
    failures = [(f["run_id"], f["genome_id"]) for f in payload["failures"]]
    assert ("RUN_B2", "G2") in failures
    assert any("B2 测试失败" in f["error_message"] for f in payload["failures"])


def test_reload_project_produces_identical_report(tmp_path):
    project, paths = _build_project(tmp_path)
    paths.save_project(project)
    first = write_project_report(project, paths, out_dir=tmp_path / "r1")
    reloaded = paths.load_project()
    second = write_project_report(reloaded, paths, out_dir=tmp_path / "r2")
    a = read_json(first.report_paths["report_json"])
    b = read_json(second.report_paths["report_json"])
    assert a == b


def test_fingerprint_and_input_sha_are_referenced(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    payload = read_json(out.report_paths["report_json"])
    fingerprints = payload["provenance"]["fingerprints"]
    assert fingerprints["RUN_B1|G1"]["input_fingerprint"]["gff3_sha256"] == "gff-sha"
    assert fingerprints["RUN_B1|G1"]["workflow_fingerprint"]["workflow_version"] == "4.0"
    assert payload["provenance"]["workflow_versions"]
    assert payload["provenance"]["algorithm_versions"]


def test_evidence_status_counts_are_present_in_report(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    payload = read_json(out.report_paths["report_json"])
    counts = payload["evidence"]["status_counts"]
    assert set(counts) == {"sequence", "rbh", "gene_tree", "synteny",
                           "subgenome", "ks", "gene_structure"}
    assert counts["rbh"]["not_run"] >= 2
    assert counts["gene_tree"]["not_run"] >= 2
    assert payload["evidence"]["n_details"] > payload["evidence"]["n_pairs"]


def test_cross_genome_comparison_uses_explicit_relation_only(tmp_path):
    project, paths = _build_project(tmp_path)
    out = write_project_report(project, paths, out_dir=tmp_path / "report")
    df = pd.read_csv(out.report_paths["cross_genome_comparison"], sep="\t", dtype=str)
    assert not df.empty
    assert set(df["Relation_Basis"]) <= {
        "b1_family", "og_id", "gene_tree_pair", "synteny_pair"}
    assert all(row["Genome_A"] != row["Genome_B"] for row in df.to_dict(orient="records"))


# =============================================================================
# Phase 4.2：基因级 Strict / Candidate 矩阵
# =============================================================================


def _matrix_run(statuses: dict[str, str]):
    return SimpleNamespace(genome_runs={
        gid: SimpleNamespace(status=status) for gid, status in statuses.items()
    })


def _matrix_df(rows: list[dict]) -> pd.DataFrame:
    cols = ["Family", "Gene_ID", "Protein_ID", "Target_ID", "RBH_Status"]
    return pd.DataFrame(rows, columns=cols)


def _matrix(rows, *, statuses=None, kind="strict"):
    run = _matrix_run(statuses or {"G1": "succeeded", "G2": "succeeded"})
    per = {"G1": _matrix_df(rows), "G2": pd.DataFrame(columns=["Family", "Gene_ID"])}
    wanted = frozenset({fr.RBH_STRICT}) if kind == "strict" else fr.B1_CANDIDATE_STATUSES
    return fr._gene_presence_matrix(per, ["G1", "G2"], wanted, run)


def test_strict_matrix_two_genomes_one_family():
    out = _matrix([{"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1",
                    "Target_ID": "p1", "RBH_Status": fr.RBH_STRICT}])
    assert list(out.columns) == ["Family", "Gene_ID", "G1", "G2"]
    assert out.iloc[0].tolist() == ["F1", "g1", 1, 0]


def test_matrix_multiple_families_and_genomes():
    rows = [
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F2", "Gene_ID": "g2", "Protein_ID": "p2", "Target_ID": "p2",
         "RBH_Status": fr.RBH_STRICT},
    ]
    out = _matrix(rows)
    assert list(map(tuple, out[["Family", "Gene_ID"]].values)) == [("F1", "g1"), ("F2", "g2")]


def test_one_gene_multiple_strict_relations_is_one():
    rows = [
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p2", "Target_ID": "p2",
         "RBH_Status": fr.RBH_STRICT},
    ]
    out = _matrix(rows)
    assert len(out) == 1
    assert out.iloc[0]["G1"] == 1


def test_strict_and_nonfamily_are_separate():
    rows = [
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_NON_FAMILY},
    ]
    strict = _matrix(rows, kind="strict")
    candidate = _matrix(rows, kind="candidate")
    assert len(strict) == 1
    assert len(candidate) == 1
    assert candidate.iloc[0]["G1"] == 1


def test_multiple_proteins_one_gene_are_deduplicated():
    rows = [
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p2",
         "RBH_Status": fr.RBH_STRICT},
    ]
    assert len(_matrix(rows)) == 1


def test_duplicate_relations_do_not_change_matrix():
    row = {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
           "RBH_Status": fr.RBH_STRICT}
    assert len(_matrix([dict(row), dict(row)])) == 1


def test_family_without_strict_is_absent_from_strict_matrix():
    out = _matrix([{"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1",
                    "Target_ID": "p1", "RBH_Status": fr.RBH_NON_FAMILY_MEMBER}])
    assert out.empty or "F1" not in set(out["Family"])


def test_family_without_candidate_is_absent_from_candidate_matrix():
    out = _matrix([{"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1",
                    "Target_ID": "p1", "RBH_Status": fr.RBH_UNRESOLVED}], kind="candidate")
    assert out.empty or "F1" not in set(out["Family"])


def test_unrun_genome_cell_is_empty_not_zero():
    rows = [{"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1",
             "Target_ID": "p1", "RBH_Status": fr.RBH_STRICT}]
    out = _matrix(rows, statuses={"G1": "succeeded", "G2": "not_run"})
    assert out.iloc[0]["G1"] == 1
    assert out.iloc[0]["G2"] == ""


def test_failed_genome_cell_is_empty_not_zero():
    rows = [{"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1",
             "Target_ID": "p1", "RBH_Status": fr.RBH_STRICT}]
    out = _matrix(rows, statuses={"G1": "succeeded", "G2": "failed"})
    assert out.iloc[0]["G2"] == ""


def test_matrix_column_and_row_order_are_stable():
    rows = [
        {"Family": "F2", "Gene_ID": "g2", "Protein_ID": "p2", "Target_ID": "p2",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
    ]
    out = _matrix(rows)
    assert list(out.columns) == ["Family", "Gene_ID", "G1", "G2"]
    assert list(out["Family"]) == ["F1", "F2"]


def test_strict_matrix_is_subset_of_candidate_matrix():
    rows = [
        {"Family": "F1", "Gene_ID": "g1", "Protein_ID": "p1", "Target_ID": "p1",
         "RBH_Status": fr.RBH_STRICT},
        {"Family": "F1", "Gene_ID": "g2", "Protein_ID": "p2", "Target_ID": "p2",
         "RBH_Status": fr.RBH_NON_FAMILY_MEMBER},
    ]
    strict = set(_matrix(rows, kind="strict")[["Family", "Gene_ID"]].itertuples(index=False, name=None))
    candidate = set(_matrix(rows, kind="candidate")[["Family", "Gene_ID"]].itertuples(index=False, name=None))
    assert strict <= candidate
    assert fr._check_gene_matrix_subset(
        {"G1": _matrix_df(rows)}, ["G1"], _matrix_run({"G1": "succeeded"})) == []

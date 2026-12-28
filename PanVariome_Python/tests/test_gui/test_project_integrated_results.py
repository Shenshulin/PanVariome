"""B1 + B2 integrated results: genome check, intersection/union, derived Run QC."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_integrated_results as integ
from panvariome.gui import services_project_b1_outputs as b1_out
from panvariome.gui.controllers import ProjectController

from test_project_b1 import _reference, _proteome
from test_project_b1_family_qc import _build_run
from test_project_b2_family_qc import _b2_qc_project


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _integration_fixture(tmp_path: Path, *, mismatch: bool = False):
    _controller, root, b2_run_id, _seqs, _res = _b2_qc_project(tmp_path)
    ref = _reference(tmp_path)
    second = tmp_path / "inputs" / "UGT.pep"
    second.parent.mkdir(parents=True, exist_ok=True)
    second.write_text(">ref1\nMKAVLGGHHI\n", encoding="utf-8")
    proteome = _proteome(tmp_path)
    b1_controller = ProjectController()
    b1_controller.open_project(root)
    b1_controller.save_b1_config(
        ref,
        families=[
            {"family_name": "F3H", "reference_fasta": str(ref)},
            {"family_name": "UGT", "reference_fasta": str(second)},
        ],
        reference_proteome=proteome,
        reference_proteome_label="Demo",
    )
    b1_run_id = _build_run(root, "B1Batch_INT",
                           families=("F3H", "UGT"), genomes=("G1", "G2"))
    info = b1_out.export_b1_run_outputs(root, b1_run_id, tmp_path / "b1_deliver")
    if mismatch:
        fam_dir = Path(info["output_dir"]) / "candidate_genes" / "F3H"
        (fam_dir / "F3H_G3.fa").write_text(
            ">pX\n" + "M" * 50 + "\n", encoding="utf-8")
    return root, b1_run_id, b2_run_id, Path(info["output_dir"])


def test_integration_genome_consistency_mismatch(tmp_path):
    root, b1_run, b2_run, _out = _integration_fixture(tmp_path, mismatch=True)
    check = integ.check_integration_genomes(root, b1_run, b2_run)
    assert check["consistent"] is False
    assert check["common_genomes"] == ["G1", "G2"]
    assert check["only_b1_genomes"] == ["G3"]
    assert check["only_b2_genomes"] == []
    assert any("Only B1" in w or "only in B1" in w for w in check["warnings"])


def test_integrate_intersection_union_common_only_and_persistence(tmp_path):
    root, b1_run, b2_run, b1_out_dir = _integration_fixture(tmp_path, mismatch=True)
    b2_results = root / "runs" / b2_run / "genomes" / "G1" / "results" / "pfam_hits.tsv"
    before = {str(p): _sha(p) for p in (
        b1_out_dir / "candidate_genes" / "F3H" / "F3H_G1.fa",
        b2_results,
    )}

    inter = integ.integrate_b1_b2_results(
        root, b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection")
    run_id = inter["run_id"]
    assert inter["method"] == "integrated" and inter["operation"] == "intersection"
    assert inter["n_candidates"] == 3
    assert inter["n_both"] == 3 and inter["n_only_b1"] == 0 and inter["n_only_b2"] == 0
    assert "G3" not in inter["genome_check"]["common_genomes"]
    run_dir = root / "runs" / run_id
    table = pd.read_csv(run_dir / "candidates.tsv", sep="\t", dtype=str,
                        keep_default_na=False)
    assert set(zip(table["Genome_ID"], table["Protein_ID"])) == {
        ("G1", "p1"), ("G1", "p3"), ("G2", "p1")}
    assert list(table.columns) == list(integ.INTEGRATED_CANDIDATE_COLUMNS)
    assert set(table["In_B1"]) == {"1"} and set(table["In_B2"]) == {"1"}
    assert set(table["B1_Families"]) == {"F3H"}
    assert set(table["B2_Models"]) == {"Transferase"}
    assert set(table["Length_B1"]) == {"50", "300"}
    assert set(table["Length_B2"]) == {"10", "15", "18"}
    assert set(table["Length_Conflict"]) == {"1"}
    assert {r["Protein_ID"]: r["Length"] for _, r in table.iterrows()
            if r["Genome_ID"] == "G1"} == {"p1": "50", "p3": "300"}
    assert "B1/B2 length mismatch" in table.iloc[0]["Warnings"]
    assert "G3" not in {p.name for p in (
        run_dir / "candidate_genes" / "integrated").glob("*.fa")}
    g1_fa = run_dir / "candidate_genes" / "integrated" / "integrated_G1.fa"
    assert g1_fa.is_file()
    written = g1_fa.read_text(encoding="utf-8")
    assert ">p1" in written and ">p3" in written
    summary = __import__("json").loads(
        (run_dir / "summary.json").read_text(encoding="utf-8"))
    assert summary["schema"] == integ.INTEGRATED_SCHEMA
    assert summary["common_genomes"] == ["G1", "G2"]
    assert summary["only_b1_genomes"] == ["G3"]
    assert summary["checksums"]["candidates.tsv"] == _sha(run_dir / "candidates.tsv")

    # Reopen project: derived Run survives; B1/B2 histories do not list it.
    reopened = ProjectController()
    reopened.open_project(root)
    all_runs = reopened.family_qc_runs("all")
    assert any(r["method"] == "integrated" and r["run_id"] == run_id
               for r in all_runs)
    assert all(r["run_id"] != run_id for r in reopened.b1_history())
    assert all(r["run_id"] != run_id for r in reopened.b2_history())
    families = reopened.family_qc_families("integrated", run_id)
    assert families[0]["key"] == "integrated"
    assert "Intersection" in families[0]["label"]
    lengths = reopened.family_qc_lengths("integrated", run_id, "integrated")
    assert lengths == {"G1": {"p1": 50, "p3": 300}, "G2": {"p1": 50}}

    # Union includes B2-only p2 on both common genomes.
    union = integ.integrate_b1_b2_results(
        root, b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    union_dir = root / "runs" / union["run_id"]
    union_table = pd.read_csv(union_dir / "candidates.tsv", sep="\t", dtype=str,
                              keep_default_na=False)
    assert set(zip(union_table["Genome_ID"], union_table["Protein_ID"])) == {
        ("G1", "p1"), ("G1", "p2"), ("G1", "p3"),
        ("G2", "p1"), ("G2", "p2"), ("G2", "p3")}
    p2_rows = union_table.loc[union_table["Protein_ID"] == "p2"]
    assert set(p2_rows["In_B1"]) == {"0"} and set(p2_rows["In_B2"]) == {"1"}
    assert set(p2_rows["Length"]) == {"12", "20"}

    # Source files remain untouched.
    for path, digest in before.items():
        assert _sha(Path(path)) == digest


def test_integrate_all_families_models_and_evidence_filter(tmp_path):
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    union = integ.integrate_b1_b2_results(
        root, b1_run, b2_run, b1_family=None, b2_model=None, operation="union")
    table = pd.read_csv(root / "runs" / union["run_id"] / "candidates.tsv",
                        sep="\t", dtype=str, keep_default_na=False)
    g1_p1 = table.loc[(table["Genome_ID"] == "G1") & (table["Protein_ID"] == "p1")].iloc[0]
    assert set(g1_p1["B1_Families"].split(",")) == {"F3H", "UGT"}
    assert set(g1_p1["B2_Models"].split(",")) == {"Transferase", "OtherModel"}
    assert "All families" in union["family_label"] and "All models" in union["family_label"]

    high = integ.integrate_b1_b2_results(
        root, b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection", evidence_levels=["high_confidence"])
    high_table = pd.read_csv(root / "runs" / high["run_id"] / "candidates.tsv",
                             sep="\t", dtype=str, keep_default_na=False)
    assert set(zip(high_table["Genome_ID"], high_table["Protein_ID"])) == {
        ("G1", "p1"), ("G2", "p1")}
    with pytest.raises(PanVariomeError, match="at least one evidence"):
        integ.integrate_b1_b2_results(
            root, b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
            operation="union", evidence_levels=[])
    with pytest.raises(PanVariomeError, match="Unknown B2 evidence"):
        integ.integrate_b1_b2_results(
            root, b1_run, b2_run, b1_family=None, b2_model=None,
            operation="union", evidence_levels=["bogus"])


def test_integrate_no_common_genomes_raises(tmp_path, monkeypatch):
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    monkeypatch.setattr(integ, "check_integration_genomes", lambda *a, **k: {
        "ok": True, "genomes_b1": ["G3"], "genomes_b2": ["G4"],
        "common_genomes": [], "only_b1_genomes": ["G3"],
        "only_b2_genomes": ["G4"], "consistent": False, "warnings": [],
    })
    with pytest.raises(PanVariomeError, match="No common genomes"):
        integ.integrate_b1_b2_results(root, b1_run, b2_run, operation="union")


def test_integrated_family_qc_export_isolated_and_reopen(tmp_path):
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    controller = ProjectController(root=root)
    info = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection")
    run_id = info["run_id"]
    run_dir = root / "runs" / run_id
    before = _sha(run_dir / "candidates.tsv")

    exported = controller.family_qc_export_filtered(
        "integrated", run_id, "integrated", 40, 60)
    out_dir = Path(exported["out_dir"])
    assert out_dir == run_dir / "family_qc_integrated" / "integrated"
    assert exported["retained"] == 2 and exported["removed"] == 1
    summary = pd.read_csv(out_dir / "filter_summary.tsv", sep="\t")
    assert list(summary.columns) == list(integ.INTEGRATED_QC_SUMMARY_COLUMNS)
    g1_row = summary.loc[summary["Genome"] == "G1"].iloc[0]
    assert int(g1_row["Retained_Count"]) == 1 and int(g1_row["Removed_Count"]) == 1
    g1_fa = out_dir / "integrated_G1.fa"
    assert g1_fa.is_file()
    text = g1_fa.read_text(encoding="utf-8")
    assert ">p1" in text and ">p3" not in text
    assert _sha(run_dir / "candidates.tsv") == before
    assert (out_dir / "filter_metadata.json").is_file()
    with pytest.raises(PanVariomeError):
        controller.family_qc_export_filtered(
            "integrated", run_id, "integrated", 100, 100)

    # Derived Run remains usable after source B1/B2 result files are removed.
    import shutil
    shutil.rmtree(root / "runs" / b2_run, ignore_errors=True)
    shutil.rmtree(Path(controller.b1_output_runs()[0]["output_dir"]), ignore_errors=True)
    reopened = ProjectController()
    reopened.open_project(root)
    lengths = reopened.family_qc_lengths("integrated", run_id, "integrated")
    assert lengths == {"G1": {"p1": 50, "p3": 300}, "G2": {"p1": 50}}
    exported2 = reopened.family_qc_export_filtered(
        "integrated", run_id, "integrated", 1, 1000,
        out_dir=tmp_path / "still_usable")
    assert exported2["retained"] == 3
    assert (tmp_path / "still_usable" / "integrated_G2.fa").is_file()


def test_integrate_loads_gene_map_once_per_genome(tmp_path, monkeypatch):
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    for gid in ("G1", "G2"):
        (root / "genomes" / gid / "prepared" / "gene_protein_map.tsv").write_text(
            "Gene_ID\tProtein_ID\n"
            "g1\tp1\n"
            "g2\tp2\n"
            "g3\tp3\n",
            encoding="utf-8",
        )
    calls: list[str] = []
    real_load = integ._load_gene_map

    def counting(paths, gid):
        calls.append(str(gid))
        return real_load(paths, gid)

    monkeypatch.setattr(integ, "_load_gene_map", counting)
    info = integ.integrate_b1_b2_results(
        root, b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    # 6 candidates across 2 genomes, but each genome's map must be loaded once.
    assert info["n_candidates"] == 6
    assert calls == ["G1", "G2"]
    table = pd.read_csv(root / "runs" / info["run_id"] / "candidates.tsv",
                        sep="\t", dtype=str, keep_default_na=False)
    assert dict(zip(table["Protein_ID"], table["Gene_ID"])) == {
        "p1": "g1", "p2": "g2", "p3": "g3"}


def test_list_integrated_runs_fields_export_detection_and_missing_summary(tmp_path):
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    controller = ProjectController(root=root)
    inter = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection")
    union = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    rows = integ.list_integrated_runs(root)
    assert {r["run_id"] for r in rows} == {inter["run_id"], union["run_id"]}
    row = next(r for r in rows if r["run_id"] == union["run_id"])
    assert row["operation"] == "union"
    assert row["b1_run_id"] == b1_run and row["b2_run_id"] == b2_run
    assert row["b1_family"] == "F3H" and row["b2_model"] == "Transferase"
    assert row["n_genomes"] == 2
    assert row["n_candidates"] == 6 and row["n_usable_candidates"] == 6
    assert row["n_in_b1"] == 4 and row["n_in_b2"] == 5
    assert row["n_in_both"] == 3 and row["n_only_b1"] == 1 and row["n_only_b2"] == 2
    assert row["run_dir"] == str(root / "runs" / union["run_id"])
    assert row["summary_path"].endswith("summary.json")
    assert row["candidates_path"].endswith("candidates.tsv")
    assert Path(row["export_dir"]) == root / "runs" / union["run_id"] / "family_qc_integrated" / "integrated"
    assert row["has_export"] is False and row["has_summary"] is True

    # Family QC default export becomes visible in list
    controller.family_qc_export_filtered(
        "integrated", inter["run_id"], "integrated", 1, 10000)
    rows2 = integ.list_integrated_runs(root)
    inter_row = next(r for r in rows2 if r["run_id"] == inter["run_id"])
    assert inter_row["has_export"] is True

    # Corrupt summary: row stays, fields degrade safely, warning added
    summary_path = Path(inter_row["summary_path"])
    summary_path.write_text("{not json", encoding="utf-8")
    rows3 = integ.list_integrated_runs(root)
    damaged = next(r for r in rows3 if r["run_id"] == inter["run_id"])
    assert damaged["has_summary"] is False and damaged["has_output"] is False
    assert any("Summary unavailable" in w for w in damaged["warnings"])
    assert damaged["operation"] == "" and damaged["n_candidates"] == 0


def test_delete_integrated_run_removes_record_and_folder_preserves_sources(tmp_path):
    import shutil
    root, b1_run, b2_run, b1_out = _integration_fixture(tmp_path)
    controller = ProjectController(root=root)
    keep = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection")
    delete = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    # Default export and external custom export for the deleted run
    controller.family_qc_export_filtered(
        "integrated", delete["run_id"], "integrated", 1, 10000)
    external = tmp_path / "external_integrated_export"
    controller.family_qc_export_filtered(
        "integrated", delete["run_id"], "integrated", 1, 10000,
        out_dir=external)
    source_file = b1_out / "candidate_genes" / "F3H" / "F3H_G1.fa"
    b2_file = root / "runs" / b2_run / "genomes" / "G1" / "results" / "pfam_hits.tsv"
    before = {str(p): _sha(p) for p in (source_file, b2_file)}
    b1_hist_before = [r["run_id"] for r in controller.b1_history()]
    b2_hist_before = [r["run_id"] for r in controller.b2_history()]
    delete_dir = root / "runs" / delete["run_id"]
    default_export = delete_dir / "family_qc_integrated" / "integrated"
    assert default_export.is_dir()

    info = controller.delete_integrated_run(delete["run_id"])
    assert info["deleted_record"] is True and info["deleted_dir"] is True
    assert not delete_dir.exists()
    assert not default_export.exists()
    assert external.is_dir() and (external / "integrated_G1.fa").is_file()
    assert (root / "runs" / keep["run_id"] / "candidates.tsv").is_file()
    assert {str(p): _sha(Path(p)) for p in before} == before
    assert [r["run_id"] for r in controller.b1_history()] == b1_hist_before
    assert [r["run_id"] for r in controller.b2_history()] == b2_hist_before
    all_ids = {r["run_id"] for r in controller.family_qc_runs("all")}
    assert delete["run_id"] not in all_ids and keep["run_id"] in all_ids
    with pytest.raises(PanVariomeError):
        integ.integrated_family_lengths(root, delete["run_id"], "integrated")
    with pytest.raises(PanVariomeError):
        controller.family_qc_export_filtered(
            "integrated", delete["run_id"], "integrated", 1, 1000)


def test_delete_integrated_run_rejects_and_rolls_back(tmp_path, monkeypatch):
    import shutil
    root, b1_run, b2_run, _b1_out = _integration_fixture(tmp_path)
    controller = ProjectController(root=root)
    made = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="intersection")
    rid = made["run_id"]
    # output dir helper
    assert controller.integrated_run_output_dir(rid) == root / "runs" / rid
    with pytest.raises(PanVariomeError, match="Not an integrated run"):
        controller.integrated_run_output_dir(b2_run)
    with pytest.raises(PanVariomeError, match="Integrated run not found"):
        controller.integrated_run_output_dir("NOPE")

    with pytest.raises(PanVariomeError, match="Not an integrated run"):
        controller.delete_integrated_run(b2_run)
    with pytest.raises(PanVariomeError, match="Integrated run not found"):
        controller.delete_integrated_run("NOPE")
    assert (root / "runs" / rid).is_dir()

    # Missing directory: remove record only + warning
    missing = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    shutil.rmtree(root / "runs" / missing["run_id"])
    info = controller.delete_integrated_run(missing["run_id"])
    assert info["deleted_record"] is True and info["deleted_dir"] is False
    assert any("missing" in w.lower() for w in info["warnings"])

    # Save failure rolls back project record and quarantine directory
    run_dir = root / "runs" / rid
    from panvariome.homology.core.store import ProjectPaths

    def boom(self, project):
        raise OSError("disk full")

    monkeypatch.setattr(ProjectPaths, "save_project", boom)
    with pytest.raises(OSError, match="disk full"):
        integ.delete_integrated_run(root, rid)
    assert run_dir.is_dir()
    project, _paths = integ._load_project(integ._root(root))
    assert any(r.run_id == rid for r in project.project_runs)


def test_delete_integrated_run_works_after_source_runs_removed(tmp_path):
    import shutil
    root, b1_run, b2_run, b1_out = _integration_fixture(tmp_path)
    controller = ProjectController(root=root)
    made = controller.integrate_b1_b2_results(
        b1_run, b2_run, b1_family="F3H", b2_model="Transferase",
        operation="union")
    shutil.rmtree(root / "runs" / b2_run, ignore_errors=True)
    shutil.rmtree(b1_out, ignore_errors=True)
    info = controller.delete_integrated_run(made["run_id"])
    assert info["deleted_dir"] is True
    assert not (root / "runs" / made["run_id"]).exists()

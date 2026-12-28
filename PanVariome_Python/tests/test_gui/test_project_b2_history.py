"""B2 History: overview fields, delete record+run folder, export validation."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b2 as b2
from panvariome.gui.controllers import ProjectController
from panvariome.homology.core.models import (
    STATUS_FAILED, STATUS_RUNNING, STATUS_SUCCEEDED, ReferenceDataset,
)
from panvariome.homology.core.store import ProjectPaths

from test_project_b2 import HMM, _patch_tool, _project, _write


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _make_b2_run(root: Path, run_id: str, *, gids=("G1", "G2"),
                 created_at="2026-12-19T09:00:00+00:00",
                 genome_status=STATUS_SUCCEEDED, with_results=True,
                 with_reports=True, with_export=False, with_family_qc=False,
                 n_hits=2, running_genome=False):
    project, paths = b2._project(root)
    reference = ReferenceDataset(kind="family_pfam", files=[str(HMM)],
                                 labels=["TestFam"])
    run = project.new_run(run_id=run_id, analysis_mode="family",
                          reference=reference)
    run.config_snapshot["method"] = "pfam"
    run.created_at = created_at
    run.completed_at = created_at if genome_status == STATUS_SUCCEEDED else ""
    paths.create_run_skeleton(project, run.run_id)
    for gid in gids:
        results = paths.run_genome_results(run_id, gid)
        gr = run.genome_runs[gid]
        if with_results:
            _write(results / "pfam_hits.tsv",
                   "Protein_ID\tReference_ID\tPfam_ID\tEvidence_Level\tGenome_ID\n"
                   + "".join(f"p{i}\tTransferase\tPF02458.21\thigh_confidence\t{gid}\n"
                             for i in range(n_hits)))
            _write(results / "annotated_results.tsv",
                   (results / "pfam_hits.tsv").read_text(encoding="utf-8"))
            _write(results / "domain_evidence.tsv",
                   "Protein_ID\tModel_Name\tPfam_ID\tProtein_Length\tGenome_ID\n")
            _write(results / "run_metadata.json", '{"ok": true}\n')
        if running_genome and gid == gids[0]:
            gr.mark(STATUS_RUNNING, stage="stage4")
        elif genome_status == STATUS_FAILED:
            gr.mark(STATUS_FAILED, error="boom", stage="stage4")
        else:
            gr.mark(STATUS_SUCCEEDED, stage="stage5")
    if with_reports:
        summary = paths.project_summary(run_id)
        _write(summary / "project_pfam_report.html", "<html>B2</html>\n")
        _write(summary / "project_pfam_report.json", '{"method": "pfam"}\n')
        _write(summary / "pfam_presence_matrix.tsv", "Pfam_ID\tG1\n")
    if with_export:
        _write(paths.run_root(run_id) / "export" / "b2_hit_details.tsv", "x\n")
    if with_family_qc:
        _write(paths.run_root(run_id) / "family_qc_b2" / "Transferase" / "x.fa", ">p\nM\n")
    run.sync_status()
    if running_genome:
        run.status = STATUS_RUNNING
    paths.save_project(project)
    paths.save_run(project, run.run_id)
    return project, paths, run


def test_b2_history_overview_fields_and_sorting(tmp_path):
    controller, root = _project(tmp_path, gids=("G1", "G2"))
    _project_obj, _paths, _run1 = _make_b2_run(
        root, "RUN_B2_OLD", created_at="2026-12-19T09:00:00+00:00",
        with_reports=True, with_export=True, n_hits=2)
    _make_b2_run(
        root, "RUN_B2_NEW", created_at="2026-12-20T09:00:00+00:00",
        genome_status=STATUS_FAILED, with_results=False, with_reports=False)

    raw = b2.b2_history(root)
    assert [r["run_id"] for r in raw] == ["RUN_B2_OLD", "RUN_B2_NEW"]
    rows = b2.b2_history_overview(root)
    assert [r["run_id"] for r in rows] == ["RUN_B2_NEW", "RUN_B2_OLD"]
    old = rows[1]
    assert old["method"] == "b2"
    assert old["display_status"] == "completed"
    assert old["n_genomes"] == 2
    assert old["n_completed"] == 2 and old["n_failed"] == 0
    assert old["n_hits"] == 4 and old["n_hits_known"] == 2
    assert old["results_available_count"] == 2 and old["has_results"] is True
    assert old["n_reports"] == 3 and old["has_html_report"] is True
    assert old["run_dir"] == str(ProjectPaths(root).run_root("RUN_B2_OLD"))
    assert old["export_dir"] == str(ProjectPaths(root).run_root("RUN_B2_OLD") / "export")
    assert old["has_export"] is True
    assert old["warnings"] == []
    new = rows[0]
    assert new["display_status"] == "failed"
    assert new["n_failed"] == 2 and new["n_completed"] == 0
    assert new["n_hits"] is None and new["n_hits_known"] == 0
    assert new["has_results"] is False and new["has_html_report"] is False
    assert any("No project summary reports" in w for w in new["warnings"])
    # Existing b2_history contract remains available to Qt/tests.
    assert set(raw[0]) >= {"run_id", "status", "genomes", "reports"}


def test_b2_history_overview_warnings_for_running_missing_folder_and_row_count(tmp_path):
    controller, root = _project(tmp_path, gids=("G1",))
    _make_b2_run(root, "RUN_B2_RUNNING", gids=("G1",), running_genome=True,
                 with_reports=False)
    rows = b2.b2_history_overview(root)
    row = rows[0]
    assert row["display_status"] == "running"
    assert any("Run status" in w for w in row["warnings"])
    assert b2._row_count(Path(row["run_dir"]) / "genomes" / "G1" / "results" / "pfam_hits.tsv") == 2
    header_only = tmp_path / "header_only.tsv"
    header_only.write_text("A\tB\n", encoding="utf-8")
    assert b2._row_count(header_only) == 0
    empty = tmp_path / "empty.tsv"
    empty.write_text("", encoding="utf-8")
    assert b2._row_count(empty) is None
    assert b2._row_count(tmp_path / "missing.tsv") is None


def test_delete_b2_run_removes_record_and_folder_preserves_others(tmp_path):
    controller, root = _project(tmp_path, gids=("G1", "G2"))
    _make_b2_run(root, "RUN_KEEP", created_at="2026-12-18T09:00:00+00:00")
    _make_b2_run(root, "RUN_DELETE", created_at="2026-12-19T09:00:00+00:00",
                 with_export=True, with_family_qc=True)
    config_path = _write(root / b2.B2_CONFIG_NAME, '{"schema": "x"}\n')
    prepared = root / "genomes" / "G1" / "prepared" / "proteins.fasta"
    prepared_sha = _sha(prepared)
    external = tmp_path / "external_export"
    external.mkdir()
    (external / "keep.txt").write_text("keep\n", encoding="utf-8")

    # An integrated result references RUN_DELETE; deletion must not remove it.
    project, paths = b2._project(root)
    integ = project.new_run(run_id="IntegratedRun_ref", analysis_mode="family",
                            reference=ReferenceDataset(kind="derived_integrated"))
    integ.config_snapshot = {"method": "integrated", "kind": "derived_integrated",
                             "b2_run_id": "RUN_DELETE"}
    integ.sync_status()
    paths.save_project(project)

    result = controller.delete_b2_run("RUN_DELETE")
    assert result["ok"] is True and result["deleted_record"] is True
    assert result["deleted_dir"] is True
    assert result["referenced_by_integrated"] == ["IntegratedRun_ref"]
    assert any("integrated" in w.lower() for w in result["warnings"])
    run_dir = ProjectPaths(root).run_root("RUN_DELETE")
    assert not run_dir.exists()
    reopened = ProjectController()
    reopened.open_project(root)
    ids = [r["run_id"] for r in reopened.b2_history()]
    assert "RUN_DELETE" not in ids and "RUN_KEEP" in ids
    assert "IntegratedRun_ref" in [r.run_id for r in b2._project(root)[0].project_runs]
    assert config_path.is_file()
    assert _sha(prepared) == prepared_sha
    assert ProjectPaths(root).run_root("RUN_KEEP").is_dir()
    assert (external / "keep.txt").is_file()
    with pytest.raises(PanVariomeError, match="B2 run not found"):
        b2.export_b2_results(root, "RUN_DELETE")
    assert not run_dir.exists()


def test_delete_b2_run_rejects_non_b2_and_running_until_force(tmp_path):
    controller, root = _project(tmp_path, gids=("G1",))
    _make_b2_run(root, "RUN_B2_RUN", gids=("G1",), running_genome=True,
                 with_reports=False)
    with pytest.raises(PanVariomeError, match="still running"):
        controller.delete_b2_run("RUN_B2_RUN")
    assert ProjectPaths(root).run_root("RUN_B2_RUN").is_dir()

    project, paths = b2._project(root)
    b1_like = project.new_run(run_id="B1Batch_like", analysis_mode="family",
                              reference=ReferenceDataset(kind="family_sequence"))
    b1_like.config_snapshot = {"method": "sequence"}
    b1_like.sync_status()
    paths.save_project(project)
    with pytest.raises(PanVariomeError, match="Not a B2 run"):
        controller.delete_b2_run("B1Batch_like")
    with pytest.raises(PanVariomeError, match="B2 run not found"):
        controller.delete_b2_run("NOPE")

    forced = controller.delete_b2_run("RUN_B2_RUN", force=True)
    assert forced["deleted_dir"] is True
    assert not ProjectPaths(root).run_root("RUN_B2_RUN").exists()


def test_delete_b2_run_missing_folder_and_rollback(tmp_path, monkeypatch):
    controller, root = _project(tmp_path, gids=("G1",))
    _make_b2_run(root, "RUN_GONE", gids=("G1",), with_reports=False)
    import shutil
    shutil.rmtree(ProjectPaths(root).run_root("RUN_GONE"))
    info = controller.delete_b2_run("RUN_GONE")
    assert info["deleted_record"] is True and info["deleted_dir"] is False
    assert any("missing" in w.lower() for w in info["warnings"])
    assert controller.b2_history() == []

    _make_b2_run(root, "RUN_ROLLBACK", gids=("G1",), with_reports=False)
    run_dir = ProjectPaths(root).run_root("RUN_ROLLBACK")

    def boom(self, project):
        raise OSError("disk full")

    monkeypatch.setattr(ProjectPaths, "save_project", boom)
    with pytest.raises(OSError, match="disk full"):
        b2.delete_b2_run(root, "RUN_ROLLBACK")
    assert run_dir.is_dir()
    project, _paths = b2._project(root)
    assert any(r.run_id == "RUN_ROLLBACK" for r in project.project_runs)


def test_b2_run_output_dir_and_export_validation(tmp_path):
    controller, root = _project(tmp_path, gids=("G1",))
    _make_b2_run(root, "RUN_EXPORT", gids=("G1",), with_results=True)
    out_dir = controller.b2_run_output_dir("RUN_EXPORT")
    assert out_dir == ProjectPaths(root).run_root("RUN_EXPORT")
    info = controller.export_b2_results("RUN_EXPORT")
    assert Path(info["export_dir"]) == out_dir / "export"
    assert (out_dir / "export" / "b2_hit_details.tsv").is_file()
    with pytest.raises(PanVariomeError, match="B2 run not found"):
        controller.b2_run_output_dir("NOPE")

    _make_b2_run(root, "RUN_EMPTY", gids=("G1",), with_results=False,
                 with_reports=False, genome_status=STATUS_FAILED)
    with pytest.raises(PanVariomeError, match="No B2 result files"):
        b2.export_b2_results(root, "RUN_EMPTY")
    assert not (ProjectPaths(root).run_root("RUN_EMPTY") / "export").exists()

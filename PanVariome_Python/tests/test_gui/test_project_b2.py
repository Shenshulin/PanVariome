"""Phase A：项目级 B2 Pfam/HMM Service 与 Controller 测试。

用 monkeypatch 替代真实 hmmsearch，但所有配置、结果文件、历史与导出都走真实代码。
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b2 as b2
from panvariome.gui.controllers import ProjectController
from panvariome.homology.core.models import STATUS_FAILED, STATUS_SUCCEEDED
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.reporting.family_report import (
    B2_MATRIX_DOMAIN, B2_MATRIX_EVIDENCE, B2_MATRIX_PRESENCE, STATS,
)
from panvariome.homology.modes.common import write_mode_df
from panvariome.homology.workflows.family_workflow import (
    B2_RESULT_FILES,
)

FIXTURES = Path(__file__).resolve().parents[1] / "golden" / "hmmer_fixtures"
HMM = FIXTURES / "TestFam.hmm"
PROTEIN = "MKAVLGGHHI"
GFF = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)


class DummyCtx:
    def __init__(self) -> None:
        self.checks = 0
        self.steps: list[tuple[int, int, str]] = []
        self.notes: list[str] = []

    def step(self, done, total, text):
        self.steps.append((done, total, text))

    def note(self, text):
        self.notes.append(text)

    def check(self):
        self.checks += 1


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _genome_inputs(tmp_path: Path, gid: str) -> dict[str, Path]:
    d = tmp_path / "inputs" / gid
    return {
        "gff3": _write(d / f"{gid}.gff3", GFF),
        "protein_fasta": _write(d / f"{gid}.pep.fa", f">t1\n{PROTEIN}\n"),
    }


def _project(tmp_path: Path, gids=("G1",)) -> tuple[ProjectController, Path]:
    root = tmp_path / "project"
    controller = ProjectController()
    controller.create_project("P1", root, "B2 Demo")
    for gid in gids:
        files = _genome_inputs(tmp_path, gid)
        controller.add_genome(genome_id=gid, gff3=files["gff3"],
                              protein_fasta=files["protein_fasta"])
    controller.prepare(list(gids), force=True)
    return controller, root


def _patch_tool(monkeypatch, *, found: bool = True) -> None:
    monkeypatch.setattr(b2, "hmmsearch_status", lambda path="": {
        "found": found, "path": str(path or "hmmsearch"), "version": "3.4 (Aug 2023)",
        "error": "" if found else "找不到 hmmsearch", "tools": {},
    })


def _hits_frame(gid: str) -> pd.DataFrame:
    row = {
        "Species": gid, "Gene_ID": "g1", "Transcript_ID": "t1",
        "Protein_ID": "t1", "Reference_ID": "TestFam", "Method": "pfam_hmm",
        "Identity": "", "Alignment_Length": "30", "Query_Coverage": "100",
        "Subject_Coverage": "100", "E_value": "1e-20", "Bit_Score": "50",
        "Homology_Class": "candidate", "Pfam_ID": "PF00001",
        "Domain_Start": "1", "Domain_End": "30", "Domain_Evalue": "1e-25",
        "Domain_Coverage": "100", "Evidence_Level": "high_confidence",
        "Significant": "True", "Genome_ID": gid,
    }
    return pd.DataFrame([row])


def _fake_run(monkeypatch, *, failed: tuple[str, ...] = ()) -> list[dict]:
    calls: list[dict] = []

    def fake(project, **kwargs):
        calls.append({"project": project, **kwargs})
        paths = ProjectPaths(Path(project.root))
        run = project.new_run(run_id="RUN_B2", analysis_mode="family",
                              reference=kwargs["reference_dataset"])
        run.config_snapshot["method"] = "pfam"
        if kwargs.get("progress_callback"):
            kwargs["progress_callback"]("G1", "stage4", "fake progress")
        paths.create_run_skeleton(project, run.run_id)
        gids = list(run.genome_runs)
        for gid, gr in run.genome_runs.items():
            results = paths.run_genome_results(run.run_id, gid)
            if gid in failed:
                gr.mark(STATUS_FAILED, error=f"{gid} 模拟失败", stage="stage4")
                continue
            frame = _hits_frame(gid)
            for name in ("pfam_hits.tsv", "annotated_results.tsv"):
                write_mode_df(frame, results / name)
            write_mode_df(frame, results / "domain_evidence.tsv")
            _write(results / "run_metadata.json", '{"ok": true}\n')
            gr.mark(STATUS_SUCCEEDED, stage="stage5")

        summary_dir = paths.project_summary(run.run_id)
        write_mode_df(pd.DataFrame([{"Pfam_ID": "PF00001", **{gid: 1 for gid in gids}}]),
                      summary_dir / B2_MATRIX_PRESENCE)
        write_mode_df(pd.DataFrame([{"Pfam_ID": "PF00001", **{gid: 1 for gid in gids}}]),
                      summary_dir / B2_MATRIX_DOMAIN)
        write_mode_df(pd.DataFrame([{"Pfam_ID": "PF00001",
                                     **{gid: "high_confidence" for gid in gids}}]),
                      summary_dir / B2_MATRIX_EVIDENCE)
        write_mode_df(pd.DataFrame([{"Genome_ID": gid, "n_hits": 1, "n_domains": 1}
                                    for gid in gids]), summary_dir / STATS)
        _write(summary_dir / "project_pfam_report.json", '{"method": "pfam"}\n')
        _write(summary_dir / "project_pfam_report.html", "<html></html>\n")
        run.sync_status()
        paths.save_project(project)
        paths.save_run(project, run.run_id)
        return SimpleNamespace(
            ok=not failed, run_id=run.run_id, run=run,
            per_genome={}, reference_ids=["TestFam"], report_paths={},
            errors={gid: f"{gid} 模拟失败" for gid in failed}, method="pfam",
        )

    monkeypatch.setattr(b2, "run_family_project", fake)
    return calls


def test_validate_hmm_fixture(tmp_path):
    controller, _root = _project(tmp_path)
    result = controller.validate_b2_hmm(HMM)
    assert result["ok"]
    assert result["n_files"] == 1
    assert result["n_models"] >= 1
    assert result["files"][0]["ok"]


def test_validate_hmm_rejects_non_hmm(tmp_path):
    controller, _root = _project(tmp_path)
    bad = _write(tmp_path / "bad.hmm", "not an hmm\n")
    result = controller.validate_b2_hmm(bad)
    assert not result["ok"]
    assert any("HMMER3/f" in error for error in result["errors"])


def test_config_uses_sidecar_and_keeps_b1_config(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    controller, root = _project(tmp_path)
    protein_ref = _write(tmp_path / "ref.fa", f">ref1\n{PROTEIN}\n")
    controller.save_b1_config(protein_ref, family_label="kinase")
    controller.save_b2_config(HMM, family_label="PF00001")
    assert (root / b2.B2_CONFIG_NAME).is_file()
    reopened = ProjectController()
    reopened.open_project(root)
    assert reopened.b1_config()["kind"] == "family_sequence"
    assert reopened.b1_config()["family_label"] == "kinase"
    assert reopened.b2_config()["hmm_files"] == [str(HMM.resolve())]


def test_params_are_typed_and_validated(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    controller, _root = _project(tmp_path)
    controller.save_b2_config(HMM, params={
        "full_evalue": "1e-9", "threads": "4", "ga_policy": "ignore",
        "min_hmm_coverage": "0.8"})
    params = controller.b2_config()["params"]
    assert params["full_evalue"] == pytest.approx(1e-9)
    assert params["threads"] == 4
    assert params["ga_policy"] == "ignore"
    assert params["min_hmm_coverage"] == pytest.approx(0.8)


def test_invalid_ga_policy_rejected(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    controller, _root = _project(tmp_path)
    with pytest.raises(PanVariomeError, match="ga_policy"):
        controller.save_b2_config(HMM, params={"ga_policy": "maybe"})


def test_only_prepared_genomes_available(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    controller, _root = _project(tmp_path)
    files = _genome_inputs(tmp_path, "G2")
    controller.add_genome(genome_id="G2", gff3=files["gff3"],
                          protein_fasta=files["protein_fasta"])
    assert [r["genome_id"] for r in controller.b2_prepared_genomes()] == ["G1"]


def test_calls_phase4_pfam_and_restores_config(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    calls = _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM, family_label="PF00001")
    original = controller.b2_config()["params"]
    ctx = DummyCtx()
    result = b2.run_b2_task(ctx, root, genome_ids=["G1"])
    assert calls
    call = calls[0]
    assert call["method"] == "pfam"
    assert call["reference_dataset"].kind == "family_pfam"
    assert call["config"].method == "pfam"
    assert call["config"].params["threads"] == 2
    assert call["project_paths"].root == root.resolve()
    assert call["genome_ids"] == ["G1"]
    assert call["project"].analysis_config.method == "sequence" or (
        call["project"].analysis_config.method == "")
    assert ProjectController().open_project(root)["ok"]
    assert ctx.checks >= 1
    assert result["run_id"] == "RUN_B2"


def test_force_passed_to_workflow(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    calls = _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM)
    b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"], force=True)
    assert calls[0]["force"] is True


def test_missing_hmmsearch_blocks_run(tmp_path, monkeypatch):
    _patch_tool(monkeypatch, found=False)
    calls = _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM)
    with pytest.raises(PanVariomeError, match="hmmsearch"):
        b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"])
    assert not calls


def test_single_genome_failure_is_isolated(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    _fake_run(monkeypatch, failed=("G2",))
    controller, root = _project(tmp_path, ("G1", "G2"))
    controller.save_b2_config(HMM)
    result = b2.run_b2_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    rows = {row["genome_id"]: row for row in result["history"][0]["genomes"]}
    assert rows["G1"]["display_status"] == "completed"
    assert rows["G2"]["display_status"] == "failed"
    assert rows["G1"]["results_available"]


def test_history_restored_after_reopen(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM, family_label="PF00001")
    b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"])
    reopened = ProjectController()
    reopened.open_project(root)
    history = reopened.b2_history()
    assert [r["run_id"] for r in history] == ["RUN_B2"]
    assert reopened.b2_config()["configured"]


def test_b2_not_mistaken_for_b1_history(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM)
    b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"])
    assert controller.b1_history() == []
    assert len(controller.b2_history()) == 1


def test_result_tables_and_export(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM)
    b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"])
    tables = controller.b2_result_tables("RUN_B2")
    assert tables["hit_details"][0]["Pfam_ID"] == "PF00001"
    assert tables["domain_evidence"][0]["Genome_ID"] == "G1"
    assert tables["presence_matrix"][0]["G1"] == "1"
    export_dir = tmp_path / "export_b2"
    payload = controller.export_b2_results("RUN_B2", export_dir)
    assert payload["ok"]
    assert (export_dir / "b2_hit_details.tsv").is_file()
    assert (export_dir / "G1.b2_proteins.fasta").is_file()
    assert "t1" in (export_dir / "G1.b2_proteins.fasta").read_text(encoding="utf-8")


def test_unified_results_include_b2(tmp_path, monkeypatch):
    _patch_tool(monkeypatch)
    _fake_run(monkeypatch)
    controller, root = _project(tmp_path)
    controller.save_b2_config(HMM)
    b2.run_b2_task(DummyCtx(), root, genome_ids=["G1"])
    rows = controller.unified_runs()
    assert [r["method"] for r in rows] == ["b2"]
    assert rows[0]["n_hits"] == 1

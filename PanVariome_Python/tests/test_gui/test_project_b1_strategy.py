"""B1 candidate strategy tests: default Family Candidate vs Strict RBH only."""

from __future__ import annotations

from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project as sp
from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_outputs as out
from panvariome.gui import services_project_b1_report as rep
from panvariome.gui import services_project_b1_results as res
from panvariome.gui.controllers import ProjectController

from test_project_b1 import DummyCtx, _fake_family_run, _multi_project
from test_project_b1_report import _fixture as _report_fixture
from test_project_b1_results import _batch, _save, _task, _write_task
from test_project_b1_run_outputs import _counts, _make_artifacts
from test_project_b1_unified_results import _make_run


def _families(ref: Path, second: Path) -> list[dict[str, str]]:
    return [
        {"family_name": "F3H", "reference_fasta": str(ref)},
        {"family_name": "UGT", "reference_fasta": str(second)},
    ]


def _save_strategy(root: Path, batch: str, strategy: str) -> None:
    payload = b1.load_b1_batch(root, batch)
    payload.setdefault("params_snapshot", {})["candidate_strategy"] = strategy
    b1._save_batch(root, batch, payload)


def test_candidate_strategy_config_round_trip_and_legacy_fallback(tmp_path):
    controller, root, ref, second, proteome = _multi_project(tmp_path)
    families = _families(ref, second)
    assert controller.b1_config()["candidate_strategy"] == b1.B1_CANDIDATE_STRATEGY_FAMILY

    controller.save_b1_config(
        ref, families=families, reference_proteome=proteome,
        candidate_strategy=b1.B1_CANDIDATE_STRATEGY_STRICT)
    cfg = controller.b1_config()
    assert cfg["candidate_strategy"] == b1.B1_CANDIDATE_STRATEGY_STRICT
    assert cfg["candidate_strategy_label"] == "Strict RBH only"

    reopened = ProjectController()
    reopened.open_project(root)
    assert reopened.b1_config()["candidate_strategy"] == b1.B1_CANDIDATE_STRATEGY_STRICT

    # Old callers that do not pass candidate_strategy must not reset it.
    controller.save_b1_config(
        ref, families=families, reference_proteome=proteome,
        params={"evalue": 1e-7})
    assert controller.b1_config()["candidate_strategy"] == b1.B1_CANDIDATE_STRATEGY_STRICT

    with pytest.raises(PanVariomeError, match="B1 候选策略"):
        controller.save_b1_config(
            ref, families=families, reference_proteome=proteome,
            candidate_strategy="not-a-strategy")

    project, _paths = b1._project(root)
    project.analysis_config.params["candidate_strategy"] = "strict_rbh_only"
    sp.save_project(root, project)
    assert controller.b1_config()["candidate_strategy"] == "one_to_one_rbh_only"

    project, _paths = b1._project(root)
    project.analysis_config.params.pop("candidate_strategy", None)
    sp.save_project(root, project)
    assert controller.b1_config()["candidate_strategy"] == b1.B1_CANDIDATE_STRATEGY_FAMILY


def test_legacy_strategy_alias_in_payload_maps_to_one_to_one():
    assert b1.b1_candidate_strategy_from_payload({
        "params_snapshot": {"candidate_strategy": "strict_rbh_only"},
    }) == "one_to_one_rbh_only"
    assert b1.candidate_statuses_for_strategy("one_to_one_rbh_only") == {
        "Strict_RBH"}


def test_strategy_snapshot_does_not_enter_task_params_or_fingerprint(tmp_path):
    controller, root, ref, second, proteome = _multi_project(tmp_path)
    payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    assert payload["params_snapshot"]["candidate_strategy"] == "family_candidate"
    assert "candidate_strategy" not in payload["tasks"][0]["params"]

    project, paths = b1._project(root)
    task = b1.B1Task.from_dict(payload["tasks"][0])
    fp_a, payload_a = b1.b1_task_fingerprint(paths, task, b1.b1_config(root))

    controller.save_b1_config(
        ref, families=_families(ref, second), reference_proteome=proteome,
        candidate_strategy="one_to_one_rbh_only")
    fp_b, payload_b = b1.b1_task_fingerprint(paths, task, b1.b1_config(root))
    assert fp_a == fp_b
    assert payload_a == payload_b


def test_strategy_switch_reuses_search_cache(tmp_path, monkeypatch):
    controller, root, ref, second, proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    project, paths = b1._project(root)

    first_payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    first_task = b1.B1Task.from_dict(first_payload["tasks"][0])
    first = b1.run_single_b1_task(
        first_task, project=project, ctx=DummyCtx(), paths=paths,
        config=b1.b1_config(root), force=False)
    assert first["cached"] is False
    assert len(calls) == 1

    controller.save_b1_config(
        ref, families=_families(ref, second), reference_proteome=proteome,
        candidate_strategy="one_to_one_rbh_only")
    second_payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    second_task = b1.B1Task.from_dict(second_payload["tasks"][0])
    second = b1.run_single_b1_task(
        second_task, project=project, ctx=DummyCtx(), paths=paths,
        config=b1.b1_config(root), force=False)
    assert second["cached"] is True
    assert len(calls) == 1


def test_strict_only_report_statistics_and_batch_report(tmp_path):
    batch = _report_fixture(tmp_path)
    _save_strategy(tmp_path, batch, "one_to_one_rbh_only")
    stats = rep.build_b1_statistics(tmp_path, batch)
    overview = stats.batch_overview
    assert overview["Candidate_Gene_Count"] == 1
    assert overview["Strict_RBH_Gene_Count"] == 1
    assert overview["Non_RBH_Family_Gene_Count"] == 1

    family = stats.family_statistics.set_index("Family_Name")
    assert family.loc["F3H", "Candidate_Gene_Count"] == 1
    assert family.loc["F3H", "Per_Genome_Candidate_Counts"] == "G1=1; G2=0"
    assert stats.copy_number_matrix.loc["F3H", "G1"] == 1
    assert stats.rbh_global.set_index("RBH_Status").loc[
        "Non_RBH_Family", "Count"] == 1

    info = rep.generate_b1_batch_report(tmp_path, batch)
    html = Path(info["report_html"]).read_text(encoding="utf-8")
    assert "Strict RBH only" in html


def test_strict_only_candidate_report_counts_only_strict(tmp_path):
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20261205-120000-aaaa",
                    ["F3H", "UGT"], ["G1"])
    _save_strategy(root, run, "one_to_one_rbh_only")

    results = res.aggregate_b1_batch(root, run)
    counts = rep.build_b1_candidate_counts(results)
    assert (counts["Candidate_Gene_Count"] == 1).all()

    info = rep.generate_b1_candidate_report(root, run)
    assert info["candidate_gene_count"] == 2
    assert info["candidate_strategy"] == "one_to_one_rbh_only"
    html = Path(info["report_html"]).read_text(encoding="utf-8")
    assert "Strict RBH only" in html


def test_strict_only_candidate_matrix_and_raw_details(tmp_path):
    _batch(tmp_path)
    task_g1 = _task("B1Batch_test", "F3H", "G1", "success")
    _write_task(tmp_path, task_g1, [{
        "Gene_ID": "g1", "Reference_ID": "r1",
        "RBH_Status": "Non_RBH_Family", "Homology_Class": "candidate"}])
    task_g2 = _task("B1Batch_test", "F3H", "G2", "success")
    _write_task(tmp_path, task_g2, [{
        "Gene_ID": "g2", "Reference_ID": "r1",
        "RBH_Status": "Strict_RBH", "Homology_Class": "candidate"}])
    _save(tmp_path, [task_g1, task_g2])
    _save_strategy(tmp_path, "B1Batch_test", "one_to_one_rbh_only")

    result = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    assert result.candidate_strategy == "one_to_one_rbh_only"
    assert result.strict_matrix.loc["F3H", "G1"] == "0"
    assert result.strict_matrix.loc["F3H", "G2"] == "1"
    assert result.candidate_matrix.loc["F3H", "G1"] == "0"
    assert result.candidate_matrix.loc["F3H", "G2"] == "1"
    # Raw RBH details stay intact for diagnostics/classification.
    assert len(result.candidate_details) == 2


def test_strict_only_export_and_candidate_sequences(tmp_path):
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-210000-aaaa")
    _save_strategy(root, run, "one_to_one_rbh_only")

    info, rows = _counts(root, run, tmp_path / "deliver")
    assert info["candidate_strategy"] == "one_to_one_rbh_only"
    assert int(rows["G1"]["Final_Candidate_Entries"]) == 1
    base = Path(info["output_dir"])
    fasta = (base / "candidate_genes" / "F3H" / "F3H_G1.fa").read_text(
        encoding="utf-8")
    assert fasta.count(">") == 1 and ">p1" in fasta and ">p3" not in fasta

    sequences = out.b1_run_candidate_sequences(root, run)
    assert set(sequences["sequences"]["G1"]) == {"p1"}
    assert out.family_candidate_lengths(root, run, "F3H") == {
        "G1": {"p1": 50}}


def test_old_run_without_strategy_uses_family_candidate_default(tmp_path):
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-210100-bbbb")
    payload = b1.load_b1_batch(root, run)
    payload["params_snapshot"].pop("candidate_strategy", None)
    b1._save_batch(root, run, payload)

    _info, rows = _counts(root, run, tmp_path / "deliver_old")
    assert int(rows["G1"]["Final_Candidate_Entries"]) == 2

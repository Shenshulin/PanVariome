"""Phase 6.3.2：项目级 B1 Controller / Service 测试。

用 monkeypatch 替代真实 BLASTP，验证 GUI 接线、参数、状态与历史恢复；
Phase 4 算法本身由 tests/test_homology/test_family_workflow.py 覆盖。
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui.controllers import ProjectController
from panvariome.gui import services_project as sp
from panvariome.gui import services_project_b1 as b1
from panvariome.homology.core.models import STATUS_FAILED, STATUS_SUCCEEDED
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.workflows.family_workflow import B1_RESULT_FILES

PROTEIN = "MKAVLGGHHI"
GFF = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)


class DummyCtx:
    def step(self, done, total, text):
        pass

    def note(self, text):
        pass

    def check(self):
        pass


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _genome_files(tmp_path: Path, tag: str) -> dict[str, Path]:
    d = tmp_path / "inputs" / tag
    return {
        "gff3": _write(d / f"{tag}.gff3", GFF),
        "protein_fasta": _write(d / f"{tag}.pep.fa", f">t1\n{PROTEIN}\n"),
    }


def _reference(tmp_path: Path, *, ids=("ref1", "ref2"), duplicate=False) -> Path:
    if duplicate:
        ids = ("same", "same")
    body = "".join(f">{rid}\nMKAVLGGHHI\n" for rid in ids)
    return _write(tmp_path / "inputs" / "family.fa", body)


def _proteome(tmp_path: Path, *, ids=("ref1", "ref2", "other1")) -> Path:
    body = "".join(f">{rid}\nMKAVLGGHHI\n" for rid in ids)
    return _write(tmp_path / "inputs" / "proteome.fa", body)


def _project(tmp_path: Path, gids=("G1",)) -> tuple[ProjectController, Path, Path]:
    root = tmp_path / "project"
    controller = ProjectController()
    controller.create_project("P1", root, "B1 Demo")
    for gid in gids:
        files = _genome_files(tmp_path, gid)
        controller.add_genome(genome_id=gid, gff3=files["gff3"],
                              protein_fasta=files["protein_fasta"])
    controller.prepare(list(gids), force=True)
    ref = _reference(tmp_path)
    return controller, root, ref


def _fake_run(monkeypatch, *, failed: tuple[str, ...] = ()) -> dict:
    """替身：单任务执行器会按 Genome 逐个调用 run_family_project。"""
    calls: list[dict] = []

    def fake_run_family_project(project, **kwargs):
        calls.append({"project": project, **kwargs})
        gid = kwargs["genome_ids"][0]
        run_id = kwargs["run_id"]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        if gid in failed:
            raise PanVariomeError(f"{gid} 模拟失败")
        for name in b1.B1_TASK_CACHE_FILES:
            if name.endswith(".json"):
                text = "{}"
            elif name.endswith((".fa", ".fasta")):
                text = ">g1\nMKAVLGGHHI\n"
            elif name.endswith(".html"):
                text = "<html><body>ok</body></html>"
            else:
                text = "Family\tValue\nfam1\t1\n"
            _write(results / name, text)
        return SimpleNamespace(
            ok=True, run_id=run_id, errors={},
            per_genome={gid: [{"Family": "ref1"}]},
            reference_ids=["ref1"], report_paths={}, to_dict=lambda: {})

    monkeypatch.setattr(b1, "run_family_project", fake_run_family_project)
    return calls


def test_validate_reference_success(tmp_path):
    controller, _root, ref = _project(tmp_path)
    result = controller.validate_b1_reference(ref)
    assert result["ok"] and result["n_records"] == 2


def test_missing_reference_rejected(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    result = controller.validate_b1_reference(tmp_path / "missing.fa")
    assert not result["ok"]


def test_invalid_fasta_rejected(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    bad = _write(tmp_path / "bad.fa", "not a fasta\n")
    result = controller.validate_b1_reference(bad)
    assert not result["ok"]


def test_duplicate_sequence_ids_detected(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    dup = _reference(tmp_path, duplicate=True)
    result = controller.validate_b1_reference(dup)
    assert not result["ok"]
    assert any("重复" in message for message in result["errors"])


def test_new_b1_config_round_trip(tmp_path):
    controller, root, ref = _project(tmp_path)
    proteome = _proteome(tmp_path)
    controller.save_b1_config(
        ref, family_label="UMAMIT",
        reference_proteome=proteome,
        reference_proteome_label="Arabidopsis thaliana",
        params={"evalue": 1e-9, "min_identity": 40.0},
        reverse_params={"reverse_evalue": 1e-6, "reverse_min_qcov": 60.0})
    cfg = controller.b1_config()
    assert cfg["reference_path"] == str(ref.resolve())
    assert cfg["reference_proteome"] == str(proteome.resolve())
    assert cfg["reference_proteome_label"] == "Arabidopsis thaliana"
    assert cfg["has_reference_proteome"] is True
    assert cfg["params"]["evalue"] == 1e-9
    assert cfg["params"]["min_identity"] == 40.0
    assert cfg["params"]["min_qcov"] == 50.0
    assert cfg["params"]["min_scov"] == 50.0
    assert cfg["params"]["max_target_seqs"] == 10
    assert "reverse_min_qcov" not in cfg["params"]
    assert "reverse_min_qcov" not in cfg["reverse_params"]
    assert cfg["params"]["reverse_evalue"] == 1e-6
    reopened = ProjectController()
    reopened.open_project(root)
    again = reopened.b1_config()
    assert again["reference_proteome"] == str(proteome.resolve())
    assert again["reverse_params"]["reverse_evalue"] == 1e-6
    assert again["params"]["min_identity"] == 40.0


def test_forward_thresholds_are_kept_and_reverse_thresholds_cleaned(tmp_path):
    controller, root, ref = _project(tmp_path)
    proteome = _proteome(tmp_path)
    controller.save_b1_config(
        ref, reference_proteome=proteome, params={"evalue": 1e-9})
    project, _paths = b1._project(root)
    old = {
        "min_identity": 40.0, "min_qcov": 50.0, "min_scov": 60.0,
        "reverse_min_identity": 70.0, "reverse_min_qcov": 80.0,
        "reverse_min_scov": 90.0,
    }
    project.analysis_config.params.update(old)
    sp.save_project(root, project)

    cfg = controller.b1_config()
    for key in ("min_identity", "min_qcov", "min_scov"):
        assert cfg["params"][key] == old[key]
    for key in b1.B1_REMOVED_THRESHOLD_FIELDS:
        assert key not in cfg["params"]
        assert key not in cfg["reverse_params"]

    controller.save_b1_config(ref, reference_proteome=proteome)
    project, _paths = b1._project(root)
    for key in b1.B1_REMOVED_THRESHOLD_FIELDS:
        assert key not in project.analysis_config.params
    assert project.analysis_config.params["min_identity"] == 50.0
    assert project.analysis_config.params["min_qcov"] == 50.0
    assert project.analysis_config.params["min_scov"] == 50.0


def test_new_b1_project_uses_five_new_defaults(tmp_path):
    controller, _root, ref = _project(tmp_path)
    payload = controller.b1_config()
    params = payload["params"]
    assert params["evalue"] == 1e-10
    assert params["max_target_seqs"] == 10
    assert params["min_identity"] == 50.0
    assert params["min_qcov"] == 50.0
    assert params["min_scov"] == 50.0
    assert params["reverse_evalue"] == 1e-10
    assert params["reverse_max_target_seqs"] == 1


@pytest.mark.parametrize("bad_params, message", [
    ({"evalue": 0.0}, "E-value"),
    ({"max_target_seqs": 0}, "保留的结果条目数"),
    ({"min_identity": 101.0}, "Identity"),
    ({"min_qcov": -1.0}, "Query Coverage"),
    ({"min_scov": 120.0}, "Subject Coverage"),
])
def test_b1_forward_params_are_validated(tmp_path, bad_params, message):
    controller, _root, ref = _project(tmp_path)
    with pytest.raises(PanVariomeError, match=message):
        controller.save_b1_config(ref, params=bad_params)


def test_old_project_without_reference_proteome_loads_but_cannot_submit(tmp_path):
    controller, _root, ref = _project(tmp_path)
    controller.save_b1_config(ref, family_label="old")
    cfg = controller.b1_config()
    assert cfg["has_reference_proteome"] is False
    assert cfg["reference_path"] == str(ref.resolve())

    class Runner:
        def submit(self, *_args, **_kwargs):
            raise AssertionError("缺少 Reference Proteome 时不应提交任务")

    with pytest.raises(PanVariomeError, match="Reference Proteome"):
        controller.submit_b1(Runner(), ["G1"])


def test_family_ids_must_map_to_reference_proteome(tmp_path):
    controller, _root, ref = _project(tmp_path)
    proteome = _proteome(tmp_path, ids=("ref1", "other1"))
    result = controller.validate_b1_inputs(
        proteome, ref, reference_species_name="Demo", family_label="UMAMIT")
    assert not result["ok"]
    assert "ref2" in " ".join(result["errors"])
    assert result["n_matched"] == 1
    assert result["n_unmatched"] == 1
    assert result["mapping_status"] == "failed"


def test_reference_validation_reports_counts_and_sha(tmp_path):
    controller, _root, ref = _project(tmp_path)
    proteome = _proteome(tmp_path)
    result = controller.validate_b1_inputs(
        proteome, ref, reference_species_name="Demo", family_label="UMAMIT")
    assert result["ok"]
    assert result["n_reference_proteins"] == 3
    assert result["n_family_proteins"] == 2
    assert result["n_matched"] == 2
    assert result["n_unmatched"] == 0
    assert result["mapping_status"] == "ok"
    assert len(result["reference_proteome"]["sha256"]) == 64
    assert len(result["mapping_sha256"]) == 64

    changed = _proteome(tmp_path, ids=("ref1", "ref2", "other1", "other2"))
    result2 = controller.validate_b1_inputs(changed, ref)
    assert result2["reference_proteome"]["sha256"] != result["reference_proteome"]["sha256"]


def test_empty_and_duplicate_proteins_rejected_by_pair_validation(tmp_path):
    controller, _root, ref = _project(tmp_path)
    bad = _write(tmp_path / "bad_proteome.fa", ">dup\nAAAA\n>dup\nCCCC\n>empty\n\n")
    result = controller.validate_b1_inputs(bad, ref)
    assert not result["ok"]
    text = " ".join(result["errors"])
    assert "重复" in text
    assert "序列为空" in text


def test_single_prepared_genome(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    assert [r["genome_id"] for r in controller.b1_prepared_genomes()] == ["G1"]


def test_multiple_prepared_genomes(tmp_path):
    controller, _root, _ref = _project(tmp_path, ("G1", "G2"))
    assert {r["genome_id"] for r in controller.b1_prepared_genomes()} == {"G1", "G2"}


def test_unprepared_genome_rejected(tmp_path, monkeypatch):
    _fake_run(monkeypatch)
    root = tmp_path / "project"
    controller = ProjectController()
    controller.create_project("P1", root)
    files = _genome_files(tmp_path, "G1")
    controller.add_genome(genome_id="G1", gff3=files["gff3"],
                          protein_fasta=files["protein_fasta"])
    ref = _reference(tmp_path)
    controller.save_b1_config(ref)
    with pytest.raises(PanVariomeError, match="未完成 preparation"):
        b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])


def test_b1_params_are_saved(tmp_path):
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref, family_label="kinase",
                              params={"evalue": "1e-9", "min_identity": "40"})
    config = controller.b1_config()
    assert config["family_label"] == "kinase"
    assert float(config["params"]["evalue"]) == 1e-9
    assert str(Path(config["reference_path"])) == str(ref.resolve())


def test_calls_unified_executor(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    assert calls
    assert calls[0]["project"].root == root.resolve()
    assert result["run_id"].startswith("B1Run_")
    assert result["ok"] is True
    assert result["status"] == "succeeded"


def test_each_genome_uses_own_prepared_database(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path, ("G1", "G2"))
    controller.save_b1_config(ref)
    b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    # 一个 Task 一个 Genome：两次独立调用，各自的项目副本只含自己的 Genome
    assert len(calls) == 2
    assert sorted(call["genome_ids"][0] for call in calls) == ["G1", "G2"]
    for call in calls:
        assert call["project"].genome_collection.genome_ids() == call["genome_ids"]
    paths = ProjectPaths(root)
    assert paths.genome_prepared("G1") != paths.genome_prepared("G2")
    assert (paths.genome_prepared("G1") / "proteins.fasta").is_file()
    assert (paths.genome_prepared("G2") / "proteins.fasta").is_file()


def test_one_genome_failure_does_not_erase_other(tmp_path, monkeypatch):
    _fake_run(monkeypatch, failed=("G2",))
    controller, root, ref = _project(tmp_path, ("G1", "G2"))
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    rows = {row["genome_id"]: row for row in result["runs"][0]["tasks"]}
    assert rows["G1"]["status"] == "success"
    assert rows["G2"]["status"] == "failed"
    assert "模拟失败" in result["reported_errors"]["G2"]
    assert result["ok"] is True            # partial 仍算「有结果」，与旧语义一致
    assert result["status"] == "partial"


def test_run_id_is_saved(tmp_path, monkeypatch):
    _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    assert [r["run_id"] for r in controller.b1_batch_history()] == [result["run_id"]]
    assert controller.b1_history() == []    # 不再写 project.project_runs


def test_history_restorable_after_reload(tmp_path, monkeypatch):
    _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    reopened = ProjectController()
    reopened.open_project(root)
    assert [r["run_id"] for r in reopened.b1_batch_history()] == [result["run_id"]]
    assert reopened.b1_config()["reference_path"] == str(ref.resolve())


def test_force_false_reuses_task_cache(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    first = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    second = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    assert first["runs"][0]["summary"]["success"] == 1
    assert second["runs"][0]["summary"]["cached"] == 1
    assert len(calls) == 1


def test_force_true_reruns(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    forced = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"], force=True)
    # 任务级执行器固定以 force=True 调引擎，缓存语义由任务缓存层负责
    assert all(call["force"] is True for call in calls)
    assert forced["runs"][0]["summary"]["success"] == 1
    assert len(calls) == 2


def test_genome_ids_scope_passes_to_workflow(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path, ("G1", "G2"))
    controller.save_b1_config(ref)
    b1.run_b1_task(DummyCtx(), root, genome_ids=["G2"])
    assert [call["genome_ids"] for call in calls] == [["G2"]]


def test_failure_error_is_persisted(tmp_path, monkeypatch):
    _fake_run(monkeypatch, failed=("G1",))
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    payload = json.loads(
        (ProjectPaths(root).run_root(result["run_id"]) / "b1_tasks.json")
        .read_text(encoding="utf-8"))
    assert payload["tasks"][0]["status"] == "failed"
    assert "模拟失败" in payload["tasks"][0]["error"]


def test_output_dir_is_not_used_for_results(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch)
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    task_root = calls[0]["output_dir"]
    assert task_root.parent.parent.name == "families"
    assert task_root.parent.parent.parent.name.startswith("B1Run_")
    assert calls[0]["project_paths"].root != root.resolve()
    assert Path(result["runs"][0]["tasks"][0]["result_dir"]).is_dir()


# ---- Phase B1 multi-family input -----------------------------------------
def _family_file(tmp_path: Path, name: str, *, ids=("ref1",), suffix=".fa") -> Path:
    body = "".join(f">{rid}\nMKAVLGGHHI\n" for rid in ids)
    return _write(tmp_path / "inputs" / f"{name}{suffix}", body)


def test_pep_family_reference_is_accepted(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    pep = _family_file(tmp_path, "UGT", suffix=".pep")
    result = controller.validate_b1_reference(pep, family_label="UGT")
    assert result["ok"]
    assert result["n_records"] == 1


def test_pep_content_is_still_validated(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    bad = _write(tmp_path / "inputs" / "bad.pep", "not a fasta\n")
    result = controller.validate_b1_reference(bad, family_label="BAD")
    assert not result["ok"]
    assert "没有任何" in " ".join(result["errors"])


def test_validate_multiple_families_with_independent_coverage_errors(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    proteome = _proteome(tmp_path, ids=("ref1",))
    good = _family_file(tmp_path, "F3H", ids=("ref1",))
    bad = _family_file(tmp_path, "UGT", ids=("ref1", "missing"), suffix=".pep")
    result = controller.validate_b1_families(
        [{"family_name": "F3H", "reference_fasta": str(good)},
         {"family_name": "UGT", "reference_fasta": str(bad)}],
        proteome, reference_species_name="Demo")
    assert not result["ok"]
    assert result["families"][0]["validation_status"] == "valid"
    assert result["families"][1]["validation_status"] == "invalid"
    text = " ".join(result["errors"])
    assert "UGT" in text and "missing" in text
    assert "1" == str(result["families"][0]["n_matched"])


def test_multi_family_config_round_trip(tmp_path):
    controller, root, ref = _project(tmp_path)
    proteome = _proteome(tmp_path)
    second = _family_file(tmp_path, "UGT", suffix=".pep")
    controller.save_b1_config(
        ref,
        families=[
            {"family_name": "F3H", "reference_fasta": str(ref)},
            {"family_name": "UGT", "reference_fasta": str(second)},
        ],
        reference_proteome=proteome,
        reference_proteome_label="Demo",
        params={"evalue": 1e-8},
        reverse_params={"reverse_evalue": 1e-7})
    cfg = controller.b1_config()
    assert cfg["config_version"] == b1.B1_CONFIG_VERSION
    assert cfg["n_families"] == 2
    assert [row["family_name"] for row in cfg["families"]] == ["F3H", "UGT"]
    assert cfg["families"][1]["reference_fasta"] == str(second.resolve())
    assert cfg["params"]["evalue"] == 1e-8
    assert cfg["params"]["reverse_evalue"] == 1e-7

    reopened = ProjectController()
    reopened.open_project(root)
    again = reopened.b1_config()
    assert [row["family_name"] for row in again["families"]] == ["F3H", "UGT"]
    assert len(again["families"]) == 2


def test_old_single_family_config_is_migrated_on_read(tmp_path):
    controller, root, ref = _project(tmp_path)
    controller.save_b1_config(ref, family_label="old")
    project, _paths = b1._project(root)
    project.analysis_config.params.pop("families", None)
    project.analysis_config.params.pop("b1_config_version", None)
    sp.save_project(root, project)

    cfg = controller.b1_config()
    assert cfg["config_version"] == 1
    assert cfg["n_families"] == 1
    assert cfg["families"][0]["family_name"] == "old"
    assert cfg["families"][0]["reference_fasta"] == str(ref.resolve())


def test_duplicate_family_names_rejected(tmp_path):
    controller, _root, ref = _project(tmp_path)
    second = _family_file(tmp_path, "same", ids=("ref1",), suffix=".pep")
    result = controller.validate_b1_families(
        [{"family_name": "SAME", "reference_fasta": str(ref)},
         {"family_name": "same", "reference_fasta": str(second)}],
        _proteome(tmp_path))
    assert not result["ok"]
    assert any("Family Name 重复" in e for e in result["errors"])


def test_repeated_config_load_does_not_duplicate_families(tmp_path):
    controller, _root, ref = _project(tmp_path)
    controller.save_b1_config(
        ref, families=[{"family_name": "F3H", "reference_fasta": str(ref)}],
        reference_proteome=_proteome(tmp_path))
    first = controller.b1_config()
    second = controller.b1_config()
    assert len(first["families"]) == 1
    assert len(second["families"]) == 1


@pytest.mark.parametrize("suffix", [".fa", ".fasta", ".faa", ".pep", ".PEP"])
def test_supported_family_fasta_suffixes(tmp_path, suffix):
    controller, _root, _ref = _project(tmp_path)
    path = _family_file(tmp_path, f"FAM{suffix.replace('.', '_')}", suffix=suffix)
    result = controller.validate_b1_reference(path, family_label="FAM")
    assert result["ok"]
    assert result["n_records"] == 1


def test_unsupported_family_suffix_rejected(tmp_path):
    controller, _root, _ref = _project(tmp_path)
    path = _write(tmp_path / "inputs" / "FAM.txt", ">ref1\nMKAVLGGHHI\n")
    result = controller.validate_b1_reference(path, family_label="FAM")
    assert not result["ok"]
    assert any("扩展名" in e for e in result["errors"])


# ---- Phase 2: Family × Genome batch scheduling ---------------------------
def _multi_project(tmp_path: Path):
    controller, root, _ref = _project(tmp_path, gids=("G1", "G2"))
    proteome = _proteome(tmp_path)
    second = _write(tmp_path / "inputs" / "UGT.pep", ">ref1\nMKAVLGGHHI\n")
    ref = _reference(tmp_path)
    controller.save_b1_config(
        ref,
        families=[
            {"family_name": "F3H", "reference_fasta": str(ref)},
            {"family_name": "UGT", "reference_fasta": str(second)},
        ],
        reference_proteome=proteome,
        reference_proteome_label="Demo")
    return controller, root, ref, second, proteome


def _fake_family_run(monkeypatch, *, fail: tuple[str, str] | None = None):
    calls: list[dict] = []

    def fake(ctx: Any, **kwargs):
        calls.append(kwargs)
        dataset = kwargs["reference_dataset"]
        assert len(dataset.files) == 1
        assert kwargs["genome_ids"] and len(kwargs["genome_ids"]) == 1
        assert kwargs["force"] is True
        family = dataset.labels[0]
        gid = kwargs["genome_ids"][0]
        assert ctx.genome_collection.genome_ids() == [gid]
        if fail == (family, gid):
            raise PanVariomeError("模拟单任务失败")
        run_id = kwargs["run_id"]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        for name in b1.B1_TASK_CACHE_FILES:
            if name.endswith(".json"):
                text = "{}"
            elif name.endswith((".fa", ".fasta")):
                text = ">gene1\nMKAVLGGHHI\n"
            elif name.endswith(".html"):
                text = "<html><body>ok</body></html>"
            else:
                text = "Family\tValue\nfam\t1\n"
            (results / name).write_text(text, encoding="utf-8")
        return SimpleNamespace(
            ok=True, run_id=run_id, errors={},
            per_genome={gid: [{"Family": family}]},
            reference_ids=[family], report_paths={}, to_dict=lambda: {})

    monkeypatch.setattr(b1, "run_family_project", fake)
    return calls


def test_task_model_round_trip():
    task = b1.B1FamilyGenomeTask(
        task_id="abc", run_id="RUN", family_id="F3H", family_name="F3H",
        reference_fasta="/tmp/f3h.fa", genome_id="G1", target_proteome="/tmp/g1.fa")
    restored = b1.B1FamilyGenomeTask.from_dict(task.to_dict())
    assert restored == task
    assert restored.status == "pending"


def test_task_id_is_unique_per_combination():
    a = b1.b1_task_id("RUN", "F3H", "G1")
    b = b1.b1_task_id("RUN", "F3H", "G2")
    c = b1.b1_task_id("RUN", "UGT", "G1")
    assert len({a, b, c}) == 3
    assert a == b1.b1_task_id("RUN", "F3H", "G1")


def test_build_tasks_2x2_and_persistence(tmp_path):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    payload = b1.build_b1_family_genome_tasks(root)
    tasks = payload["tasks"]
    assert payload["schema_version"] == b1.B1_TASK_SCHEMA_VERSION
    assert len(tasks) == 4
    assert len({row["task_id"] for row in tasks}) == 4
    assert b1.load_b1_batch(root, payload["run_id"])["run_id"] == payload["run_id"]


def test_build_tasks_selected_family_and_genome(tmp_path):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    assert len(payload["tasks"]) == 1
    assert payload["tasks"][0]["family_name"] == "F3H"
    assert payload["tasks"][0]["genome_id"] == "G1"


def test_unprepared_genome_does_not_create_task(tmp_path):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    with pytest.raises(PanVariomeError, match="preparation"):
        b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1", "G3"])


def test_batch_runs_all_tasks_with_isolated_dirs(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert len(calls) == 4
    assert result["summary"]["success"] == 4
    dirs = {row["result_dir"] for row in result["tasks"]}
    assert len(dirs) == 4
    assert all("families" in path for path in dirs)


def test_batch_failure_is_isolated(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch, fail=("UGT", "G2"))
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert len(calls) == 4
    assert result["summary"]["failed"] == 1
    assert result["summary"]["success"] == 3
    failed = [row for row in result["tasks"] if row["status"] == "failed"][0]
    assert failed["family_name"] == "UGT" and failed["genome_id"] == "G2"
    assert "模拟单任务失败" in failed["error"]


def test_batch_cancel_stops_remaining(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)

    class CancelCtx(DummyCtx):
        def __init__(self) -> None:
            self.count = 0

        def check(self) -> None:
            self.count += 1
            if self.count >= 2:
                raise b1.Cancelled("用户取消")

    result = b1.run_b1_family_genome_batch(CancelCtx(), root)
    assert len(calls) == 0
    assert result["cancelled"] is True
    assert result["summary"]["cancelled"] == 4


# ---- Phase 3: Family × Genome cache --------------------------------------
def test_cache_hit_skips_run_and_marks_cached(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    first = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert first["summary"]["success"] == 4
    assert len(calls) == 4

    calls.clear()
    second = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert second["summary"]["cached"] == 4
    assert second["summary"]["success"] == 0
    assert len(calls) == 0


def test_family_change_invalidates_only_that_family(tmp_path, monkeypatch):
    controller, root, ref, second, proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    b1.run_b1_family_genome_batch(DummyCtx(), root)
    calls.clear()

    ref.write_text(">ref1\nMKAVLGGHHII\n>ref2\nMKAVLGGHHII\n", encoding="utf-8")
    config = controller.b1_config()
    families = [{"family_name": row["family_name"],
                 "reference_fasta": row["reference_fasta"]}
                for row in config["families"]]
    controller.save_b1_config(ref, families=families, reference_proteome=proteome)
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)

    assert result["summary"]["cached"] == 2
    assert result["summary"]["success"] == 2
    assert len(calls) == 2
    assert {row["family_name"] for row in result["tasks"]
            if row["status"] == "success"} == {"F3H"}


def test_genome_change_invalidates_only_that_genome(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    b1.run_b1_family_genome_batch(DummyCtx(), root)
    calls.clear()

    proteins = b1.ProjectPaths(root).genome_prepared("G1") / "proteins.fasta"
    proteins.write_text(proteins.read_text(encoding="utf-8").replace(
        "MKAVLGGHHI", "MKAVLGGHHIA"), encoding="utf-8")
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)

    assert result["summary"]["cached"] == 2
    assert result["summary"]["success"] == 2
    assert len(calls) == 2
    assert {row["genome_id"] for row in result["tasks"]
            if row["status"] == "success"} == {"G1"}


def test_reference_proteome_change_invalidates_all(tmp_path, monkeypatch):
    controller, root, _ref, _second, proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    b1.run_b1_family_genome_batch(DummyCtx(), root)
    calls.clear()

    proteome.write_text(proteome.read_text(encoding="utf-8")
                        + ">other2\nMKAVLGGHHI\n", encoding="utf-8")
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert result["summary"]["cached"] == 0
    assert result["summary"]["success"] == 4
    assert len(calls) == 4


def test_forward_and_reverse_params_invalidate_cache(tmp_path, monkeypatch):
    controller, root, ref, _second, proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    b1.run_b1_family_genome_batch(DummyCtx(), root)
    calls.clear()

    config = controller.b1_config()
    families = [{"family_name": row["family_name"],
                 "reference_fasta": row["reference_fasta"]}
                for row in config["families"]]
    controller.save_b1_config(
        ref, families=families, reference_proteome=proteome,
        params={"evalue": 1e-8}, reverse_params={"reverse_evalue": 1e-6})
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert result["summary"]["cached"] == 0
    assert len(calls) == 4


def test_tool_version_change_invalidates_cache(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    b1.run_b1_family_genome_batch(DummyCtx(), root)
    calls.clear()
    monkeypatch.setattr(b1._fcache, "diamond_version", lambda: "99.0")
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert result["summary"]["cached"] == 0
    assert len(calls) == 4


def test_missing_result_file_invalidates_cache(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    first = b1.run_b1_family_genome_batch(DummyCtx(), root)
    fp = first["tasks"][0]["cache_fingerprint"]
    (b1.b1_cache_dir(root, fp) / b1.B1_CACHE_RESULTS
     / "sequence_hits.tsv").unlink()
    calls.clear()
    second = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert len(calls) == 1
    assert second["summary"]["cached"] == 3
    assert second["summary"]["success"] == 1


def test_completion_missing_invalidates_cache(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    first = b1.run_b1_family_genome_batch(DummyCtx(), root)
    fp = first["tasks"][0]["cache_fingerprint"]
    (b1.b1_cache_dir(root, fp) / b1.B1_CACHE_COMPLETION).unlink()
    calls.clear()
    second = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert len(calls) == 1
    assert second["summary"]["cached"] == 3


def test_force_rerun_skips_cache_and_preserves_old_cache(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    first = b1.run_b1_family_genome_batch(DummyCtx(), root)
    fps = {row["family_id"] + "|" + row["genome_id"]: row["cache_fingerprint"]
           for row in first["tasks"]}
    calls.clear()
    second = b1.run_b1_family_genome_batch(DummyCtx(), root, force=True)
    assert len(calls) == 4
    assert second["summary"]["cached"] == 0
    assert second["summary"]["success"] == 4
    task = b1.B1FamilyGenomeTask.from_dict(first["tasks"][0])
    config = controller.b1_config()
    valid, _reason, _files = b1.validate_b1_cache(
        root, fps["F3H|G1"], b1.b1_task_fingerprint(
            b1.ProjectPaths(root), task, config)[1], task)
    assert valid


def test_failed_task_does_not_publish_cache(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch, fail=("UGT", "G1"))
    result = b1.run_b1_family_genome_batch(DummyCtx(), root)
    failed = [row for row in result["tasks"]
              if row["status"] == "failed"][0]
    cache_dir = b1.b1_cache_dir(root, failed["cache_fingerprint"])
    assert not (cache_dir / b1.B1_CACHE_COMPLETION).is_file()


def test_zero_hit_result_can_be_cached(tmp_path, monkeypatch):
    controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls: list[dict] = []

    def fake_zero(ctx: Any, **kwargs):
        calls.append(kwargs)
        gid = kwargs["genome_ids"][0]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(kwargs["run_id"], gid)
        results.mkdir(parents=True, exist_ok=True)
        for name in b1.B1_TASK_CACHE_FILES:
            if name.endswith(".json"):
                text = "{}"
            elif name.endswith((".fa", ".fasta")):
                text = ""  # 合法零命中 FASTA
            elif name.endswith(".html"):
                text = "<html><body>empty</body></html>"
            else:
                text = "Family\tValue\n"  # header-only TSV 合法
            (results / name).write_text(text, encoding="utf-8")
        return SimpleNamespace(
            ok=True, run_id=kwargs["run_id"], errors={},
            per_genome={gid: []}, reference_ids=["F3H"], report_paths={},
            to_dict=lambda: {})

    monkeypatch.setattr(b1, "run_family_project", fake_zero)
    first = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert first["summary"]["success"] == 4
    calls.clear()
    second = b1.run_b1_family_genome_batch(DummyCtx(), root)
    assert second["summary"]["cached"] == 4
    assert len(calls) == 0

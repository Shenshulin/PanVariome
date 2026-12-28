"""Phase 2：统一单任务执行入口 `run_single_b1_task` 的行为测试。

复用 `test_project_b1` 的临时项目与 `run_family_project` mock，不启动真实 DIAMOND；
覆盖任务接受、旧入口兼容、返回值一致、参数快照、fingerprint 不变、
缓存命中 / Force Rerun、失败记录与 Genome prune。
"""

from __future__ import annotations

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1
from panvariome.homology.core.store import ProjectPaths

from test_project_b1 import DummyCtx, _fake_family_run, _multi_project

REQUIRED_PARAM_KEYS = {
    "evalue", "max_target_seqs", "max_hsps", "threads", "seg", "timeout",
    "min_ref_seqs", "min_identity", "min_qcov", "min_scov",
    "reverse_evalue", "reverse_max_target_seqs",
}


def _one_task(root, family="F3H", genome="G1") -> b1.B1Task:
    """用生产代码真实生成一个任务，避免手搓字段与实现脱节。"""
    payload = b1.build_b1_family_genome_tasks(root, [family], [genome])
    return b1.B1Task.from_dict(payload["tasks"][0])


def _context(root):
    project, paths = b1._project(root)
    return project, paths, b1.b1_config(root)


def test_run_single_task_keeps_forward_and_cleans_reverse_thresholds(
        tmp_path, monkeypatch):
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    project, paths, config = _context(root)
    project.analysis_config.params.update({
        "min_identity": 40.0, "min_qcov": 50.0, "min_scov": 60.0,
        "reverse_min_identity": 70.0, "reverse_min_qcov": 80.0,
        "reverse_min_scov": 90.0,
    })
    seen: dict = {}

    def fake(task_project, **kwargs):
        seen["params"] = dict(task_project.analysis_config.params)
        raise PanVariomeError("stop-after-capture")

    monkeypatch.setattr(b1, "run_family_project", fake)
    task = _one_task(root)
    with pytest.raises(PanVariomeError, match="stop-after-capture"):
        b1.run_single_b1_task(
            task, project=project, ctx=DummyCtx(), paths=paths,
            config=config, force=True)
    for key in b1.B1_REMOVED_THRESHOLD_FIELDS:
        assert key not in seen["params"]
    assert seen["params"]["min_identity"] == 40.0
    assert seen["params"]["min_qcov"] == 50.0
    assert seen["params"]["min_scov"] == 60.0


def test_run_single_accepts_b1_task(tmp_path, monkeypatch):
    """A：新入口接收标准 B1Task 并跑完一个 Family × Genome。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    project, paths, config = _context(root)
    task = _one_task(root)

    assert isinstance(task, b1.B1Task)
    result = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    assert result["ok"] is True
    assert result["cached"] is False
    assert len(calls) == 1
    assert calls[0]["genome_ids"] == ["G1"]


def test_legacy_entry_delegates_to_new_one(tmp_path, monkeypatch):
    """B：旧入口变成薄包装，参数与返回值原样透传。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    project, paths, config = _context(root)
    task = _one_task(root)
    ctx = DummyCtx()
    seen: dict = {}

    def fake(task_arg, *, project, ctx, paths, config, force=False):
        seen.update(task=task_arg, project=project, ctx=ctx, paths=paths,
                    config=config, force=force)
        return {"ok": True, "delegated": True}

    monkeypatch.setattr(b1, "run_single_b1_task", fake)
    out = b1.run_b1_family_genome_task(project, task, ctx, paths, config, force=True)

    assert out == {"ok": True, "delegated": True}
    assert seen["task"] is task
    assert seen["ctx"] is ctx
    assert seen["force"] is True


def test_new_and_legacy_entries_return_same_payload(tmp_path, monkeypatch):
    """C：同一任务分别走新旧入口，返回字典完全一致。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    _fake_family_run(monkeypatch)
    project, paths, config = _context(root)
    task = _one_task(root)

    legacy = b1.run_b1_family_genome_task(
        project, task, DummyCtx(), paths, config, force=True)
    direct = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    assert legacy == direct
    assert legacy["cache_fingerprint"] == direct["cache_fingerprint"]
    assert legacy["files"] == direct["files"]


def test_task_records_project_id_and_params_snapshot(tmp_path):
    """D：任务记录带上 project_id 与 12 项参数快照，值取自项目真实配置。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    project, _paths, config = _context(root)
    payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    row = payload["tasks"][0]

    assert row["project_id"] == project.project_id
    assert row["project_id"]
    assert set(row["params"]) == REQUIRED_PARAM_KEYS

    raw = dict(config.get("params") or {})
    for key, value in row["params"].items():
        assert value == raw.get(key, value), key
    # 与引擎实际使用的默认值一致
    assert row["params"]["evalue"] == 1e-10
    assert row["params"]["max_target_seqs"] == 10
    assert row["params"]["min_identity"] == 50.0
    assert row["params"]["min_qcov"] == 50.0
    assert row["params"]["min_scov"] == 50.0
    assert row["params"]["max_hsps"] == 1
    assert row["params"]["reverse_evalue"] == 1e-10
    assert row["params"]["reverse_max_target_seqs"] == 1


def test_new_fields_do_not_change_fingerprint(tmp_path):
    """E：project_id / params 不进 fingerprint，指纹逐字节不变。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    _project_obj, paths, config = _context(root)
    payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    row = payload["tasks"][0]

    task = b1.B1Task.from_dict(row)
    fp_a, fp_payload_a = b1.b1_task_fingerprint(paths, task, config)

    mutated = b1.B1Task.from_dict(
        {**row, "project_id": "another", "params": {"evalue": 999, "threads": 64}})
    fp_b, fp_payload_b = b1.b1_task_fingerprint(paths, mutated, config)

    assert fp_a == fp_b
    assert fp_payload_a == fp_payload_b
    assert "params" not in fp_payload_a
    assert "project_id" not in fp_payload_a
    # 指纹里记录的是 config 的真实参数，而不是任务上的快照
    assert fp_payload_a["forward_parameters"]["evalue"] == 1e-10
    assert fp_payload_a["forward_parameters"]["min_identity"] == 50.0


def test_cache_hit_skips_reanalysis(tmp_path, monkeypatch):
    """F：首次真跑并发布缓存，第二次直接命中、不再调 run_family_project。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    project, paths, config = _context(root)
    task = _one_task(root)

    first = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=False)
    second = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=False)

    assert first["cached"] is False
    assert second["cached"] is True
    assert second["cache_reason"] == "cache hit"
    assert len(calls) == 1
    assert b1.validate_b1_cache(
        root, task.cache_fingerprint,
        b1.b1_task_fingerprint(paths, task, config)[1], task)[0] is True


def test_force_rerun_bypasses_cache(tmp_path, monkeypatch):
    """G：force=True 一律重跑并重新发布缓存。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    calls = _fake_family_run(monkeypatch)
    project, paths, config = _context(root)
    task = _one_task(root)

    b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=False)
    forced = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    assert forced["cached"] is False
    assert forced["cache_reason"].startswith("force rerun")
    assert len(calls) == 2


def test_failure_propagates_and_batch_records_error(tmp_path, monkeypatch):
    """H：失败仍抛 PanVariomeError，经批次时写进任务 error。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    _fake_family_run(monkeypatch, fail=("F3H", "G1"))
    project, paths, config = _context(root)
    task = _one_task(root)

    with pytest.raises(PanVariomeError, match="模拟单任务失败"):
        b1.run_single_b1_task(
            task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    result = b1.run_b1_family_genome_batch(
        DummyCtx(), root, ["F3H"], ["G1"], force=True)
    row = result["tasks"][0]
    assert row["status"] == "failed"
    assert "模拟单任务失败" in (row["error"] or "")


def test_prunes_other_genomes_before_run(tmp_path, monkeypatch):
    """I：任务副本只保留自己的 Genome，不让其他 Genome 留下 pending 状态。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    assert len(_controller.b1_prepared_genomes()) == 2
    seen: list[list[str]] = []

    def fake(project, **kwargs):
        seen.append(list(project.genome_collection.genome_ids()))
        gid = kwargs["genome_ids"][0]
        run_id = kwargs["run_id"]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        for name in b1.B1_TASK_CACHE_FILES:
            text = "{}" if name.endswith(".json") else "Family\tValue\nfam\t1\n"
            (results / name).write_text(text, encoding="utf-8")
        from types import SimpleNamespace
        return SimpleNamespace(ok=True, run_id=run_id, errors={},
                               per_genome={gid: []}, reference_ids=[],
                               report_paths={}, to_dict=lambda: {})

    monkeypatch.setattr(b1, "run_family_project", fake)
    project, paths, config = _context(root)
    task = _one_task(root, genome="G1")
    b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    assert seen == [["G1"]]
    # 原项目对象未被就地修改
    assert len(project.genome_collection.genome_ids()) == 2


def test_paths_are_explicit_not_global(tmp_path, monkeypatch):
    """附加：同一任务用不同 ProjectPaths 调用，输出落在各自目录，互不串扰。"""
    _controller, root, _ref, _second, _proteome = _multi_project(tmp_path)
    _fake_family_run(monkeypatch)
    project, paths, config = _context(root)
    task = _one_task(root)

    result = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths, config=config, force=True)

    expected = (ProjectPaths(root).run_root(task.run_id)
                / "families" / b1.safe_tag(task.family_id) / b1.safe_tag(task.genome_id))
    assert result["result_dir"] == str(expected / "results")

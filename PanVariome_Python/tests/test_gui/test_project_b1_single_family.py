"""Phase 5.2A：单家族运行（1 Family × M Genome）任务构建入口测试。

只验证 `run_b1_single_family()` 的构建与调度接线，不涉及运行级报告。
"""

from __future__ import annotations

import hashlib
import json

from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project
from test_project_b1_scheduler import _install_fake


def _project_json_hash(root) -> str:
    return hashlib.sha256((b1.Path(root) / "project.json").read_bytes()).hexdigest()


def _capture(monkeypatch) -> dict:
    """把调度器换成捕获桩，只看构建结果，不真正执行任务。"""
    seen: dict = {}

    def fake(ctx, root, tasks, *, max_concurrency=1, force=False, payload=None):
        seen.update(ctx=ctx, root=root, tasks=list(tasks),
                    max_concurrency=max_concurrency, force=force, payload=payload)
        return {"ok": True, "run_id": payload["run_id"], "cancelled": False,
                "summary": dict(payload.get("summary") or {}),
                "tasks": [t.to_dict() for t in tasks]}

    monkeypatch.setattr(b1, "run_b1_tasks", fake)
    return seen


def test_single_family_one_genome_creates_one_task(tmp_path, monkeypatch):
    """A：1 Family × 1 Genome → 1 个 Task，run_id 为 B1Run_*。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen = _capture(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"], force=True)

    assert len(seen["tasks"]) == 1
    task = seen["tasks"][0]
    assert isinstance(task, b1.B1Task)
    assert task.family_id == "F3H" and task.genome_id == "G1"
    assert seen["payload"]["run_id"].startswith("B1Run_")
    assert result["run_id"] == task.run_id


def test_single_family_multi_genome_creates_task_per_genome(tmp_path, monkeypatch):
    """B/C：M 个 Genome → M 个 Task，Family 相同、Genome 不同、task_id 唯一。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen = _capture(monkeypatch)

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=True)

    tasks = seen["tasks"]
    assert len(tasks) == 2
    assert {t.family_id for t in tasks} == {"F3H"}
    assert {t.genome_id for t in tasks} == {"G1", "G2"}
    assert len({t.task_id for t in tasks}) == 2


def test_all_tasks_share_one_run_root(tmp_path, monkeypatch):
    """D：所有 Task 同一个 B1Run 根目录，b1_tasks.json 落在根目录。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen = _capture(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=True)
    run_id = result["run_id"]
    run_root = b1.ProjectPaths(root).run_root(run_id)

    assert {t.run_id for t in seen["tasks"]} == {run_id}
    assert (run_root / b1.B1_TASK_FILE).is_file()
    payload = json.loads((run_root / b1.B1_TASK_FILE).read_text(encoding="utf-8"))
    assert payload["run_id"] == run_id
    assert payload["schema_version"] == 1
    assert len(payload["tasks"]) == 2
    assert all(row["run_id"] == run_id for row in payload["tasks"])


def test_task_working_dirs_are_independent(tmp_path, monkeypatch):
    """E：每个 Task 的工作目录互不相同。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen = _capture(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=True)
    run_root = b1.ProjectPaths(root).run_root(result["run_id"])

    dirs = {run_root / "families" / b1.safe_tag("F3H") / b1.safe_tag(t.genome_id)
            for t in seen["tasks"]}
    assert len(dirs) == 2
    assert all("G1" in str(p) or "G2" in str(p) for p in dirs)


def test_project_json_is_not_written(tmp_path, monkeypatch):
    """F：单家族入口不写 project.json、不登记 project_runs。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    before = _project_json_hash(root)
    before_runs = len(b1.b1_history(root))

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=True)

    assert _project_json_hash(root) == before
    assert len(b1.b1_history(root)) == before_runs


def test_params_snapshot_matches_batch_builder(tmp_path, monkeypatch):
    """G：参数快照与批次路径逐字段一致（同一构建逻辑）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen = _capture(monkeypatch)

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"])
    singleton = seen["tasks"][0]

    batch_payload = b1.build_b1_family_genome_tasks(root, ["F3H"], ["G1"])
    batch_row = batch_payload["tasks"][0]

    assert singleton.params == batch_row["params"]
    assert singleton.project_id == batch_row["project_id"]
    assert set(singleton.params) == {
        "evalue", "max_target_seqs", "max_hsps", "threads", "seg", "timeout",
        "min_ref_seqs", "min_identity", "min_qcov", "min_scov",
        "reverse_evalue", "reverse_max_target_seqs"}


def test_scheduler_accepts_and_executes_tasks(tmp_path, monkeypatch):
    """H：任务列表能被 run_b1_tasks 正常接收并落盘终态。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=True)

    assert result["ok"] is True
    assert result["summary"]["success"] == 2
    assert {t for t in state["calls"]} == {("F3H", "G1"), ("F3H", "G2")}
    for row in result["tasks"]:
        assert row["status"] == "success"
        assert b1.Path(row["result_dir"]).is_dir()
        assert len(list(b1.Path(row["result_dir"]).iterdir())) == 8


def test_single_family_marks_cached_second_time(tmp_path, monkeypatch):
    """补充：同输入第二次运行命中缓存，状态记为 cached。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=False)
    second = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"], force=False)

    assert len(state["calls"]) == 2
    assert second["summary"]["cached"] == 2
    assert second["summary"]["success"] == 0

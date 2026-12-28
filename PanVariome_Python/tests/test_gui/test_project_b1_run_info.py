"""Phase 5.2B：B1Run 运行级元数据（run_info.json）测试。

覆盖初始化、终态映射、取消、缓存计数、原子写入与中断识别。
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project
from test_project_b1_scheduler import _install_fake


def _run_root(root, run_id):
    return b1.ProjectPaths(root).run_root(run_id)


def _info(root, run_id):
    path = _run_root(root, run_id) / b1.B1_RUN_INFO_FILE
    return json.loads(path.read_text(encoding="utf-8"))


def _latest_b1run(root):
    dirs = sorted(Path(root, "runs").glob("B1Run_*"))
    assert dirs, "没有找到 B1Run_* 目录"
    return dirs[-1].name


def test_run_info_created(tmp_path, monkeypatch):
    """A：创建 B1Run 时生成 run_info.json。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    path = _run_root(root, result["run_id"]) / b1.B1_RUN_INFO_FILE
    assert path.is_file()
    info = _info(root, result["run_id"])
    assert info["schema_version"] == 1
    assert info["kind"] == "B1Run"
    assert info["status"] == b1.B1_RUN_STATUS_COMPLETED
    assert result["run_info_path"] == str(path)
    assert result["run_info_error"] is None
    assert result["run_status"] == b1.B1_RUN_STATUS_COMPLETED


def test_initial_state_is_running(tmp_path, monkeypatch):
    """B：调度开始前，run_info 是 running + 全 pending，且字段与任务一致。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    captured: dict = {}

    def fake(ctx, root_arg, tasks, *, max_concurrency=1, force=False, payload=None):
        captured["info"] = _info(root_arg, payload["run_id"])
        captured["tasks_payload"] = json.loads(
            (b1.b1_batch_path(root_arg, payload["run_id"]))
            .read_text(encoding="utf-8"))
        return {"ok": True, "run_id": payload["run_id"], "cancelled": False,
                "summary": {}, "tasks": [t.to_dict() for t in tasks]}

    monkeypatch.setattr(b1, "run_b1_tasks", fake)
    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    info = captured["info"]
    assert info["status"] == "running"
    assert info["completed_at"] is None
    assert info["error"] is None
    assert info["genome_ids"] == ["G1", "G2"]
    assert info["family_id"] == "F3H"
    assert info["family_label"] == "F3H"
    assert info["summary"]["total"] == 2
    assert info["summary"]["pending"] == 2
    assert info["created_at"] == captured["tasks_payload"]["created_at"]
    assert info["params_snapshot"] == captured["tasks_payload"]["params_snapshot"]


def test_completed_summary(tmp_path, monkeypatch):
    """C：两个 Genome 正常完成 → completed + success=2。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])

    assert info["status"] == "completed"
    assert info["summary"] == {"total": 2, "success": 2, "cached": 0,
                              "failed": 0, "cancelled": 0,
                              "pending": 0, "running": 0}
    assert info["completed_at"]
    assert info["cache_published_count"] == 2
    assert info["cache_warning_count"] == 0


def test_partial_failure_status(tmp_path, monkeypatch):
    """D：部分任务失败 → completed_with_errors，失败数如实记录。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch, fail=("F3H", "G2"))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])

    assert info["status"] == "completed_with_errors"
    assert info["summary"]["failed"] == 1
    assert info["summary"]["success"] == 1
    assert info["error"] is None          # 任务级成因留在 b1_tasks.json
    assert result["run_status"] == "completed_with_errors"


def test_cancelled_status(tmp_path, monkeypatch):
    """E：用户取消 → cancelled。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    class CancelCtx(DummyCtx):
        def __init__(self) -> None:
            self.count = 0

        def check(self) -> None:
            self.count += 1
            if self.count >= 2:
                raise b1.Cancelled("用户取消")

    result = b1.run_b1_single_family(CancelCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])

    assert result["cancelled"] is True
    assert info["status"] == "cancelled"
    assert info["summary"]["cancelled"] == 2


def test_cache_hit_counted_separately(tmp_path, monkeypatch):
    """F：缓存命中计入 cached，不计入 success。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    second = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, second["run_id"])

    assert info["status"] == "completed"
    assert info["summary"]["cached"] == 2
    assert info["summary"]["success"] == 0
    assert info["cache_published_count"] == 2


def test_publish_warning_counted_without_changing_status(tmp_path, monkeypatch):
    """G：cache_published=False 计 warning，但任务仍是 success、运行仍 completed。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    def boom(*args, **kwargs):
        raise OSError("模拟缓存写失败")

    monkeypatch.setattr(b1, "_publish_b1_cache", boom)
    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])

    assert info["status"] == "completed"
    assert info["summary"]["success"] == 2
    assert info["cache_published_count"] == 0
    assert info["cache_warning_count"] == 2


def test_atomic_write_failure_keeps_existing_file(tmp_path, monkeypatch):
    """H：原子替换失败时旧 run_info.json 逐字节不变，且不留临时文件。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"])
    path = _run_root(root, result["run_id"]) / b1.B1_RUN_INFO_FILE
    before = path.read_text(encoding="utf-8")
    before_tmp = list(path.parent.glob(".run_info.json.*.tmp"))

    real_replace = os.replace

    def guarded(src, dst, *args, **kwargs):
        if str(dst).endswith(b1.B1_RUN_INFO_FILE):
            raise OSError("模拟替换失败")
        return real_replace(src, dst, *args, **kwargs)

    monkeypatch.setattr(b1.os, "replace", guarded)
    with pytest.raises(PanVariomeError, match="写入"):
        b1.write_b1_run_info(root, {**json.loads(before), "status": "completed"})
    monkeypatch.undo()

    assert path.read_text(encoding="utf-8") == before
    assert list(path.parent.glob(".run_info.json.*.tmp")) == before_tmp


def test_final_write_failure_does_not_change_task_results(tmp_path, monkeypatch):
    """H2：收尾写失败只记 run_info_error，任务结果与状态不变。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    real = b1.write_b1_run_info
    calls = {"n": 0}

    def flaky(root_arg, info):
        calls["n"] += 1
        if calls["n"] >= 2:
            raise OSError("模拟收尾写失败")
        return real(root_arg, info)

    monkeypatch.setattr(b1, "write_b1_run_info", flaky)
    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"])

    assert result["ok"] is True
    assert result["summary"]["success"] == 1
    assert result["run_info_error"] and "模拟收尾写失败" in result["run_info_error"]
    info = _info(root, result["run_id"])
    assert info["status"] == "running"      # 保留初始化那份，不写坏


def test_interrupted_run_is_identifiable(tmp_path, monkeypatch):
    """I：调度器异常 → run_info=incomplete，b1_tasks.json 仍全 pending。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)

    def boom(ctx, root_arg, tasks, **kwargs):
        raise RuntimeError("模拟进程中断")

    monkeypatch.setattr(b1, "run_b1_tasks", boom)
    with pytest.raises(RuntimeError, match="模拟进程中断"):
        b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    run_id = _latest_b1run(root)
    info = _info(root, run_id)
    payload = json.loads(
        (b1.b1_batch_path(root, run_id)).read_text(encoding="utf-8"))

    assert info["status"] == "incomplete"
    assert "模拟进程中断" in (info["error"] or "")
    assert all(row["status"] == "pending" for row in payload["tasks"])
    assert info["summary"]["pending"] == 2


def test_summary_matches_b1_tasks_json(tmp_path, monkeypatch):
    """J：run_info 的统计与 b1_tasks.json 完全一致。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch, fail=("F3H", "G2"))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])
    payload = json.loads(
        (b1.b1_batch_path(root, result["run_id"])).read_text(encoding="utf-8"))

    assert info["summary"] == payload["summary"]
    assert info["genome_ids"] == [row["genome_id"] for row in payload["tasks"]]
    assert info["cache_published_count"] == sum(
        1 for row in payload["tasks"] if row.get("cache_published") is True)
    assert info["cache_warning_count"] == sum(
        1 for row in payload["tasks"] if row.get("cache_warning"))
    assert info["status"] == b1._b1_run_status(payload["tasks"])

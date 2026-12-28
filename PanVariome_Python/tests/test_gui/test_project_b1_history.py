"""Phase 6.1：B1 统一历史适配层测试（只读）。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_history as hist

from test_project_b1 import _multi_project


def _make_legacy(root, statuses: dict[str, str], *,
                 run_id: str = "Run_20260101-000000-aaaa",
                 created_at: str = "2026-01-01T00:00:00+00:00") -> str:
    project, paths = b1._project(root)
    run = project.new_run(run_id=run_id, analysis_mode="family",
                          reference=project.reference_dataset)
    run.config_snapshot["method"] = "sequence"
    run.created_at = created_at
    for gid, state in statuses.items():
        gr = run.genome_runs[gid]
        gr.mark(state, stage="stage5")
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        for name in b1.B1_RESULT_FILES:
            (results / name).write_text("Family\tValue\nfam\t1\n", encoding="utf-8")
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, run_id)
    return run_id


def _make_task_run(root, run_id: str, *, family="F3H",
                   genomes=("G1", "G2"),
                   statuses: dict[str, str] | None = None,
                   created_at: str = "2026-02-01T00:00:00+00:00",
                   with_info: bool = True,
                   info_kind: str | None = None,
                   cache: dict[str, bool] | None = None) -> str:
    payload = b1.build_b1_family_genome_tasks(
        root, [family], list(genomes), run_id=run_id)
    payload["created_at"] = created_at
    statuses = statuses or {gid: "success" for gid in genomes}
    for row in payload["tasks"]:
        gid = row["genome_id"]
        row["status"] = statuses.get(gid, "success")
        if row["status"] == "failed":
            row["error"] = "模拟单任务失败"
        row["finished_at"] = created_at
        row["result_dir"] = str(
            b1.ProjectPaths(root).run_root(run_id) / "families" / family / gid / "results")
        if cache and gid in cache:
            row["cache_published"] = cache[gid]
    b1._save_batch(root, run_id, payload)
    if with_info:
        kind = info_kind or ("B1Run" if run_id.startswith("B1Run_") else "B1Batch")
        b1.write_b1_run_info(root, {"schema_version": 1, "kind": kind,
                                    "run_id": run_id, "status": "completed",
                                    "created_at": created_at,
                                    "completed_at": created_at,
                                    "genome_ids": list(genomes),
                                    "error": None})
    return run_id


def _snapshot(root) -> dict[str, tuple[int, int]]:
    base = Path(root, "runs")
    out: dict[str, tuple[int, int]] = {}
    for path in sorted(base.rglob("*")):
        if path.is_file():
            st = path.stat()
            out[str(path)] = (st.st_size, st.st_mtime_ns)
    return out


def test_reads_legacy_run(tmp_path):
    """A：旧 Run_* 通过 b1_history 读取并归一。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = _make_legacy(root, {"G1": "succeeded", "G2": "failed"})

    rows = hist.list_b1_runs(root)

    assert len(rows) == 1
    row = rows[0]
    assert row["run_id"] == run_id
    assert row["kind"] == hist.KIND_LEGACY
    assert row["source"] == "project.json"
    assert row["status"] == hist.STATUS_COMPLETED_WITH_ERRORS
    assert row["summary"]["success"] == 1
    assert row["summary"]["failed"] == 1
    assert row["genome_ids"] == ["G1", "G2"]
    assert row["n_tasks"] is None


def test_reads_batch_run(tmp_path):
    """B：B1Batch_* 走 b1_tasks.json。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = _make_task_run(root, "B1Batch_20260201-000000-bbbb", family="F3H")

    row = hist.list_b1_runs(root)[0]

    assert row["run_id"] == run_id
    assert row["kind"] == hist.KIND_BATCH
    assert row["source"] == "b1_tasks.json"
    assert row["status"] == hist.STATUS_COMPLETED
    assert row["n_tasks"] == 2 and row["n_genomes"] == 2
    assert row["summary"]["success"] == 2


def test_reads_b1run_via_run_info_kind(tmp_path):
    """C：B1Run_* 由 run_info.json 的 kind 判定，且缓存计数正确。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = _make_task_run(root, "B1Run_20260201-000000-cccc",
                            statuses={"G1": "success", "G2": "cached"},
                            cache={"G1": True, "G2": True})

    row = hist.list_b1_runs(root)[0]

    assert row["kind"] == hist.KIND_SINGLE
    assert row["summary"]["cached"] == 1
    assert row["summary"]["success"] == 1
    assert row["cache_published_count"] == 2
    assert row["info_path"].endswith("run_info.json")


def test_merges_and_sorts_three_kinds(tmp_path):
    """D/L：三种运行合并，按真实 created_at 排序（新→旧）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_legacy(root, {"G1": "succeeded"}, created_at="2026-01-01T00:00:00+00:00")
    _make_task_run(root, "B1Batch_20260201-000000-bbbb", family="F3H",
                   created_at="2026-02-01T00:00:00+00:00")
    _make_task_run(root, "B1Run_20260301-000000-dddd", family="F3H",
                   created_at="2026-03-01T00:00:00+00:00")

    rows = hist.list_b1_runs(root)

    assert [row["kind"] for row in rows] == [
        hist.KIND_SINGLE, hist.KIND_BATCH, hist.KIND_LEGACY]
    assert [row["created_at"] for row in rows] == sorted(
        (row["created_at"] for row in rows), reverse=True)
    assert len(hist.list_b1_runs(root, newest_first=False)) == 3


def test_multi_family_runs_are_distinct(tmp_path):
    """E：多 Family 的多个 B1Run 各自独立，不混淆。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    first = _make_task_run(root, "B1Run_20260201-000000-eeee", family="F3H",
                           genomes=("G1",), created_at="2026-02-01T00:00:00+00:00")
    second = _make_task_run(root, "B1Run_20260202-000000-ffff", family="UGT",
                            genomes=("G2",), created_at="2026-02-02T00:00:00+00:00")

    rows = {row["run_id"]: row for row in hist.list_b1_runs(root)}

    assert set(rows) == {first, second}
    assert rows[first]["family_labels"] == ["F3H"]
    assert rows[second]["family_labels"] == ["UGT"]
    assert rows[first]["genome_ids"] == ["G1"]
    assert rows[second]["genome_ids"] == ["G2"]
    assert {t["genome_id"] for t in hist.get_b1_run_detail(root, first)["tasks"]} == {"G1"}


def test_status_variants(tmp_path):
    """F：成功 / 失败 / 取消 / 缓存命中的运行级状态。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_task_run(root, "B1Batch_20260301-000000-1111", family="F3H",
                   statuses={"G1": "success", "G2": "cached"},
                   created_at="2026-03-01T00:00:00+00:00")
    _make_task_run(root, "B1Batch_20260302-000000-2222", family="F3H",
                   statuses={"G1": "failed", "G2": "success"},
                   created_at="2026-03-02T00:00:00+00:00")
    _make_task_run(root, "B1Batch_20260303-000000-3333", family="F3H",
                   statuses={"G1": "failed", "G2": "failed"},
                   created_at="2026-03-03T00:00:00+00:00")
    _make_task_run(root, "B1Batch_20260304-000000-4444", family="F3H",
                   statuses={"G1": "cancelled", "G2": "cancelled"},
                   created_at="2026-03-04T00:00:00+00:00")

    rows = {row["run_id"]: row for row in hist.list_b1_runs(root)}

    assert rows["B1Batch_20260301-000000-1111"]["status"] == hist.STATUS_COMPLETED
    assert rows["B1Batch_20260302-000000-2222"]["status"] == hist.STATUS_COMPLETED_WITH_ERRORS
    assert rows["B1Batch_20260303-000000-3333"]["status"] == hist.STATUS_FAILED
    assert rows["B1Batch_20260304-000000-4444"]["status"] == hist.STATUS_CANCELLED


def test_missing_run_info_is_tolerated(tmp_path):
    """G：没有 run_info.json 时仍可读，并给出 warning，状态按任务实际。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = _make_task_run(root, "B1Run_20260401-000000-5555",
                            with_info=False,
                            statuses={"G1": "success", "G2": "failed"})

    row = hist.list_b1_runs(root)[0]

    assert row["run_id"] == run_id
    assert row["status"] == hist.STATUS_COMPLETED_WITH_ERRORS
    assert any("run_info" in w for w in row["warnings"])
    assert row["info_path"] == ""


def test_corrupt_tasks_json_does_not_crash(tmp_path):
    """H：损坏的 b1_tasks.json 返回 incomplete，其他运行照常列出。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    good = _make_task_run(root, "B1Batch_20260501-000000-6666", family="F3H")
    broken_dir = b1.ProjectPaths(root).run_root("B1Batch_20260502-000000-7777")
    broken_dir.mkdir(parents=True, exist_ok=True)
    (broken_dir / b1.B1_TASK_FILE).write_text("{ not json", encoding="utf-8")

    rows = hist.list_b1_runs(root)
    by_id = {row["run_id"]: row for row in rows}

    assert good in by_id
    broken = by_id["B1Batch_20260502-000000-7777"]
    assert broken["status"] == hist.STATUS_INCOMPLETE
    assert broken["source"] == "directory"
    assert "无法解析" in broken["error"]
    detail = hist.get_b1_run_detail(root, "B1Batch_20260502-000000-7777")
    assert detail["tasks"] == []


def test_history_files_are_not_modified(tmp_path):
    """I：读取前后所有历史文件的大小与 mtime 不变。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_legacy(root, {"G1": "succeeded"})
    run_id = _make_task_run(root, "B1Run_20260601-000000-8888", family="F3H")
    before = _snapshot(root)

    hist.list_b1_runs(root)
    hist.get_b1_run_detail(root, run_id)
    hist.get_b1_run_detail(root, "Run_20260101-000000-aaaa")

    assert _snapshot(root) == before


def test_legacy_readers_unchanged(tmp_path):
    """J：旧读取器返回结构不受适配层影响。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_legacy(root, {"G1": "succeeded", "G2": "succeeded"})
    _make_task_run(root, "B1Batch_20260602-000000-9999", family="F3H")

    legacy_before = b1.b1_history(root)
    batch_before = b1.b1_batch_history(root)
    hist.list_b1_runs(root)
    legacy_after = b1.b1_history(root)
    batch_after = b1.b1_batch_history(root)

    assert legacy_before == legacy_after
    assert [row["run_id"] for row in batch_before] == [
        row["run_id"] for row in batch_after]
    assert set(legacy_after[0]) >= {"run_id", "genomes", "reports", "status"}
    assert set(batch_after[0]) >= {"run_id", "tasks", "summary", "created_at"}


def test_same_run_id_is_not_duplicated(tmp_path):
    """K：同一 run_id 只保留一条（任务式优先）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = "B1Run_20260701-000000-aaaa"
    _make_legacy(root, {"G1": "succeeded"}, run_id=run_id,
                 created_at="2026-07-01T00:00:00+00:00")
    _make_task_run(root, run_id, family="F3H", genomes=("G1",),
                   created_at="2026-07-01T00:00:00+00:00")

    rows = hist.list_b1_runs(root)

    assert [row["run_id"] for row in rows].count(run_id) == 1
    assert rows[0]["source"] == "b1_tasks.json"
    assert rows[0]["n_tasks"] == 1


def test_detail_for_legacy_and_task_runs(tmp_path):
    """补充：详情结构对两种运行都可用。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    legacy_id = _make_legacy(root, {"G1": "succeeded", "G2": "failed"})
    task_id = _make_task_run(root, "B1Run_20260801-000000-bbbb", family="F3H",
                             statuses={"G1": "success", "G2": "cached"},
                             cache={"G1": True, "G2": True},
                             created_at="2026-08-01T00:00:00+00:00")

    legacy = hist.get_b1_run_detail(root, legacy_id)
    assert legacy["kind"] == hist.KIND_LEGACY
    assert len(legacy["genomes"]) == 2
    assert legacy["tasks"] == []

    task = hist.get_b1_run_detail(root, task_id)
    assert task["kind"] == hist.KIND_SINGLE
    assert len(task["tasks"]) == 2
    assert {g["genome_id"] for g in task["genomes"]} == {"G1", "G2"}
    by_gid = {g["genome_id"]: g for g in task["genomes"]}
    assert by_gid["G1"]["status"] == hist.STATUS_COMPLETED

    with pytest.raises(PanVariomeError, match="不存在"):
        hist.get_b1_run_detail(root, "NOPE")


def test_kind_detection_prefers_file_content(tmp_path):
    """补充：目录名与文件 kind 冲突时以文件为准。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    # 目录名像 batch，但 run_info 声明 B1Run
    run_id = "B1Batch_20260901-000000-cccc"
    _make_task_run(root, run_id, family="F3H", info_kind="B1Run")

    row = hist.list_b1_runs(root)[0]

    assert row["kind"] == hist.KIND_SINGLE

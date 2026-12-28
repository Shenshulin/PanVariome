"""Phase 6.3：按 Genome 的统一状态聚合测试。"""

from __future__ import annotations

import json
from pathlib import Path

from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_history as hist

from test_project_b1 import _multi_project


def _make_run(root, run_id, families, genomes, *, statuses=None,
              created_at="2026-05-01T00:00:00+00:00", kind="B1Batch",
              with_info=True) -> str:
    payload = b1.build_b1_family_genome_tasks(root, families, genomes, run_id=run_id)
    payload["created_at"] = created_at
    statuses = statuses or {}
    for row in payload["tasks"]:
        key = (row["family_id"], row["genome_id"])
        row["status"] = statuses.get(key, "success")
        row["finished_at"] = created_at
        row["result_dir"] = str(
            b1.ProjectPaths(root).run_root(run_id) / "families"
            / row["family_id"] / row["genome_id"] / "results")
        if row["status"] == "failed":
            row["error"] = f"{key[0]}×{key[1]} 模拟失败"
    b1._save_batch(root, run_id, payload)
    if with_info:
        b1.write_b1_run_info(root, {
            "schema_version": 1, "kind": kind, "run_id": run_id,
            "status": "completed", "created_at": created_at,
            "completed_at": created_at, "error": None})
    return run_id


def _by_genome(rows):
    return {row["genome_id"]: row for row in rows}


def test_no_history_shows_not_run(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)

    rows = _by_genome(hist.aggregate_b1_genome_status(root, ["G1", "G2"]))

    assert rows["G1"]["status"] == hist.GENOME_STATUS_NOT_RUN
    assert rows["G1"]["latest_run_id"] == ""
    assert rows["G1"]["results_available"] is False


def test_legacy_single_genome_success(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    from test_project_b1_history import _make_legacy
    run_id = _make_legacy(root, {"G1": "succeeded", "G2": "failed"},
                          run_id="Run_20260101-000000-aaaa",
                          created_at="2026-01-01T00:00:00+00:00")

    rows = _by_genome(hist.aggregate_b1_genome_status(root, ["G1", "G2"]))

    assert rows["G1"]["status"] == hist.GENOME_STATUS_COMPLETED
    assert rows["G1"]["latest_run_id"] == run_id
    assert rows["G1"]["latest_run_kind"] == hist.KIND_LEGACY
    assert rows["G2"]["status"] == hist.GENOME_STATUS_FAILED


def test_b1run_single_family_success(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = _make_run(root, "B1Run_20260201-000000-bbbb", ["F3H"], ["G1", "G2"],
                       kind="B1Run")

    rows = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))

    assert rows["G1"]["status"] == hist.GENOME_STATUS_COMPLETED
    assert rows["G1"]["latest_run_id"] == run_id
    assert rows["G1"]["families"] == ["F3H"]
    assert rows["G1"]["successful_families"] == 1
    assert rows["G1"]["total_families"] == 1
    assert rows["G1"]["results_available"] is True


def test_b1run_multi_family_all_success(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Run_20260202-000000-cccc", ["F3H", "UGT"], ["G1"],
              kind="B1Run")

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["status"] == hist.GENOME_STATUS_COMPLETED
    assert set(row["families"]) == {"F3H", "UGT"}
    assert row["total_families"] == 2
    assert row["successful_families"] == 2


def test_batch_multi_family_multi_genome(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Batch_20260203-000000-dddd", ["F3H", "UGT"], ["G1", "G2"])

    rows = _by_genome(hist.aggregate_b1_genome_status(root, ["G1", "G2"]))

    for gid in ("G1", "G2"):
        assert rows[gid]["status"] == hist.GENOME_STATUS_COMPLETED
        assert rows[gid]["total_families"] == 2
        assert rows[gid]["successful_families"] == 2


def test_partial_family_failure_is_not_completed(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Batch_20260204-000000-eeee", ["F3H", "UGT"], ["G1"],
              statuses={("UGT", "G1"): "failed"})

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["status"] == hist.GENOME_STATUS_PARTIALLY_COMPLETED
    assert row["successful_families"] == 1
    assert row["failed_families"] == 1
    assert row["results_available"] is True


def test_newest_run_wins(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    old = _make_run(root, "B1Batch_20260205-000000-ffff", ["F3H"], ["G1"],
                    created_at="2026-02-05T00:00:00+00:00")
    new = _make_run(root, "B1Batch_20260305-000000-aaaa", ["F3H"], ["G1"],
                    statuses={("F3H", "G1"): "failed"},
                    created_at="2026-03-05T00:00:00+00:00")

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["latest_run_id"] == new
    assert row["status"] == hist.GENOME_STATUS_FAILED
    assert any(old in w for w in row["warnings"])      # 提示存在更早的完整运行


def test_latest_incomplete_does_not_merge_old_batch(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Batch_20260206-000000-bbbb", ["F3H"], ["G1"],
              created_at="2026-02-06T00:00:00+00:00")
    pending = _make_run(root, "B1Batch_20260306-000000-cccc", ["F3H", "UGT"], ["G1"],
                        statuses={("F3H", "G1"): "pending",
                                  ("UGT", "G1"): "pending"},
                        created_at="2026-03-06T00:00:00+00:00")

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["latest_run_id"] == pending
    assert row["status"] == hist.GENOME_STATUS_INCOMPLETE
    assert row["successful_families"] == 0        # 绝不把旧批次结果拼进来
    assert row["total_families"] == 2


def test_running_requires_real_task_state(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20260307-000000-dddd", ["F3H"], ["G1"],
                    statuses={("F3H", "G1"): "running"},
                    created_at="2026-03-07T00:00:00+00:00")

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["latest_run_id"] == run
    assert row["status"] == hist.GENOME_STATUS_RUNNING


def test_corrupt_history_is_ignored_for_genome(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    good = _make_run(root, "B1Batch_20260208-000000-eeee", ["F3H"], ["G1"],
                     created_at="2026-02-08T00:00:00+00:00")
    broken = b1.ProjectPaths(root).run_root("B1Batch_20260308-000000-ffff")
    broken.mkdir(parents=True, exist_ok=True)
    (broken / b1.B1_TASK_FILE).write_text("{ bad", encoding="utf-8")

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["latest_run_id"] == good        # 损坏记录没有 genome 归属
    assert row["status"] == hist.GENOME_STATUS_COMPLETED


def test_multiple_genomes_are_independent(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Batch_20260209-000000-1111", ["F3H", "UGT"], ["G1", "G2"],
              statuses={("UGT", "G2"): "failed"})

    rows = _by_genome(hist.aggregate_b1_genome_status(root, ["G1", "G2"]))

    assert rows["G1"]["status"] == hist.GENOME_STATUS_COMPLETED
    assert rows["G2"]["status"] == hist.GENOME_STATUS_PARTIALLY_COMPLETED


def test_same_timestamp_is_deterministic(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    stamp = "2026-03-09T00:00:00+00:00"
    _make_run(root, "B1Batch_20260309-000000-2222", ["F3H"], ["G1"],
              created_at=stamp, statuses={("F3H", "G1"): "failed"})
    _make_run(root, "B1Batch_20260309-000000-3333", ["F3H"], ["G1"],
              created_at=stamp)

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    # 时间相同按 run_id 降序取一条，结果稳定且只来自这一个运行
    assert row["latest_run_id"] == "B1Batch_20260309-000000-3333"
    assert row["status"] == hist.GENOME_STATUS_COMPLETED


def test_aggregate_accepts_injected_entries(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Batch_20260210-000000-4444", ["F3H"], ["G1"])
    entries = hist.list_b1_runs(root)

    rows = hist.aggregate_b1_genome_status(root, ["G1"], entries=entries,
                                          detail_loader=lambda rid: hist.get_b1_run_detail(root, rid))
    assert rows[0]["status"] == hist.GENOME_STATUS_COMPLETED


def test_missing_run_info_still_aggregates(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _make_run(root, "B1Run_20260211-000000-5555", ["F3H"], ["G1"],
              kind="B1Run", with_info=False)

    row = _by_genome(hist.aggregate_b1_genome_status(root, ["G1"]))["G1"]

    assert row["status"] == hist.GENOME_STATUS_COMPLETED
    assert row["latest_run_kind"] == hist.KIND_SINGLE     # 由前缀兜底判定

"""Phase 3：统一调度器 `run_b1_tasks` 与状态机测试。

覆盖：单任务 / 多任务串行、失败隔离、缓存命中、Force Rerun、取消、
批次入口委托、状态持久化、串行等价性、真实并发度、目录隔离、
并发写入与同指纹缓存竞争。
"""

from __future__ import annotations

import json
import threading
import time
from types import SimpleNamespace

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project


def _install_fake(monkeypatch, *, fail: tuple[str, str] | None = None,
                  delay: float = 0.0) -> dict:
    """线程安全的 run_family_project 替身：记录并发度、校验项目副本隔离。"""
    state = {"active": 0, "max_active": 0, "calls": [], "violations": []}
    guard = threading.Lock()

    def fake(project, **kwargs):
        gid = kwargs["genome_ids"][0]
        fam = kwargs["reference_dataset"].labels[0]
        with guard:
            state["active"] += 1
            state["max_active"] = max(state["max_active"], state["active"])
            state["calls"].append((fam, gid))
            if list(project.genome_collection.genome_ids()) != [gid]:
                state["violations"].append(
                    (fam, gid, list(project.genome_collection.genome_ids())))
        try:
            if delay:
                time.sleep(delay)
            if fail == (fam, gid):
                raise PanVariomeError("模拟单任务失败")
            run_id = kwargs["run_id"]
            paths = kwargs["project_paths"]
            results = paths.run_genome_results(run_id, gid)
            results.mkdir(parents=True, exist_ok=True)
            for name in b1.B1_TASK_CACHE_FILES:
                if name.endswith(".json"):
                    text = "{}"
                elif name.endswith((".fa", ".fasta")):
                    text = ">g1\nMKAVLGGHHI\n"
                elif name.endswith(".html"):
                    text = "<html><body>ok</body></html>"
                else:
                    text = "Family\tValue\nfam\t1\n"
                (results / name).write_text(text, encoding="utf-8")
            return SimpleNamespace(
                ok=True, run_id=run_id, errors={},
                per_genome={gid: [{"Family": fam}]},
                reference_ids=[fam], report_paths={}, to_dict=lambda: {})
        finally:
            with guard:
                state["active"] -= 1

    monkeypatch.setattr(b1, "run_family_project", fake)
    return state


def _build(root, families=None, genomes=None):
    payload = b1.build_b1_family_genome_tasks(root, families, genomes)
    return [b1.B1Task.from_dict(row) for row in payload["tasks"]]


def _one(root, family="F3H", genome="G1"):
    return _build(root, [family], [genome])[0]


def test_scheduler_runs_single_task(tmp_path, monkeypatch):
    """A：一个 Task 也能走统一调度器。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    result = b1.run_b1_tasks(DummyCtx(), root, [_one(root)], force=True)

    assert result["summary"]["success"] == 1
    assert result["tasks"][0]["status"] == "success"
    assert result["tasks"][0]["started_at"] and result["tasks"][0]["finished_at"]
    assert len(state["calls"]) == 1


def test_scheduler_serial_multiple_tasks(tmp_path, monkeypatch):
    """B：2 Family × 2 Genome 串行执行，目录互不相同。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=True)

    assert result["summary"]["success"] == 4
    assert len(state["calls"]) == 4
    assert state["max_active"] == 1          # 默认串行
    assert len({row["result_dir"] for row in result["tasks"]}) == 4
    assert state["violations"] == []


def test_scheduler_isolates_failure(tmp_path, monkeypatch):
    """C：单任务失败不影响其他任务。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch, fail=("UGT", "G2"))
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=True)

    assert result["summary"]["failed"] == 1
    assert result["summary"]["success"] == 3
    assert len(state["calls"]) == 4
    failed = [row for row in result["tasks"] if row["status"] == "failed"][0]
    assert (failed["family_name"], failed["genome_id"]) == ("UGT", "G2")
    assert "模拟单任务失败" in failed["error"]


def test_scheduler_marks_cache_hit(tmp_path, monkeypatch):
    """D/E：第二次命中记为 cached；Force Rerun 重新执行。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)

    first = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=False)
    assert first["summary"]["success"] == 4
    assert first["summary"]["cached"] == 0

    second = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=False)
    assert second["summary"]["cached"] == 4
    assert second["summary"]["success"] == 0
    assert len(state["calls"]) == 4        # 命中后没有再跑分析

    third = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=True)
    assert third["summary"]["success"] == 4
    assert len(state["calls"]) == 8


def test_scheduler_cancel_stops_before_start(tmp_path, monkeypatch):
    """F：取消后不再提交新任务，未启动任务标记 cancelled。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)

    class CancelCtx(DummyCtx):
        def __init__(self) -> None:
            self.count = 0

        def check(self) -> None:
            self.count += 1
            if self.count >= 2:
                raise b1.Cancelled("用户取消")

    result = b1.run_b1_tasks(CancelCtx(), root, _build(root), force=True)

    assert result["cancelled"] is True
    assert result["summary"]["cancelled"] == 4
    assert len(state["calls"]) == 0
    assert all(row["status"] == "cancelled" for row in result["tasks"])


def test_batch_entry_delegates_to_scheduler(tmp_path, monkeypatch):
    """H：批次入口只选任务，执行交给 run_b1_tasks。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    seen: dict = {}

    def fake_scheduler(ctx, root_arg, tasks, *, max_concurrency=1, force=False,
                       payload=None):
        seen.update(root=root_arg, tasks=list(tasks),
                    max_concurrency=max_concurrency, force=force, payload=payload)
        return {"ok": True, "run_id": "X", "cancelled": False,
                "summary": {"total": len(tasks)}, "tasks": [t.to_dict() for t in tasks]}

    monkeypatch.setattr(b1, "run_b1_tasks", fake_scheduler)
    out = b1.run_b1_family_genome_batch(DummyCtx(), root, ["F3H"], ["G1"])

    assert out["run_id"] == "X"
    assert seen["max_concurrency"] == 1
    assert len(seen["tasks"]) == 1
    assert isinstance(seen["tasks"][0], b1.B1Task)
    assert seen["payload"]["schema_version"] == 1
    assert seen["payload"]["tasks"][0]["family_id"] == "F3H"


def test_b1_tasks_json_persisted_with_final_states(tmp_path, monkeypatch):
    """J：状态全部落到 b1_tasks.json，schema_version 仍为 1。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch, fail=("UGT", "G2"))
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root), force=True)

    path = b1.b1_batch_path(root, result["run_id"])
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["schema_version"] == 1
    assert payload["summary"] == result["summary"]
    assert len(payload["tasks"]) == 4
    assert {row["status"] for row in payload["tasks"]} == {"success", "failed"}
    assert all(row["finished_at"] for row in payload["tasks"])
    assert all(row["started_at"] for row in payload["tasks"])


def test_serial_equivalence_with_batch_entry(tmp_path, monkeypatch):
    """K：max_concurrency=1 与批次入口产出同样的摘要与状态。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    batch = b1.run_b1_family_genome_batch(DummyCtx(), root, force=True)
    direct = b1.run_b1_tasks(DummyCtx(), root, _build(root),
                             max_concurrency=1, force=True)

    assert batch["summary"] == direct["summary"]
    assert [row["status"] for row in batch["tasks"]] == \
           [row["status"] for row in direct["tasks"]]


def test_concurrency_two_is_real(tmp_path, monkeypatch):
    """L：max_concurrency=2 时确实有两个任务同时在跑。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch, delay=0.25)
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root),
                             max_concurrency=2, force=True)

    assert result["summary"]["success"] == 4
    assert state["max_active"] == 2


def test_concurrency_three_is_real(tmp_path, monkeypatch):
    """L：max_concurrency=3 时并发度确实到 3。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch, delay=0.3)
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root),
                             max_concurrency=3, force=True)

    assert result["summary"]["success"] == 4
    assert state["max_active"] == 3


def test_concurrent_tasks_keep_directories_isolated(tmp_path, monkeypatch):
    """M：并发下每个任务只看到自己的 Genome，结果目录互不覆盖。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch, delay=0.2)
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root),
                             max_concurrency=2, force=True)

    assert state["violations"] == []
    dirs = [row["result_dir"] for row in result["tasks"]]
    assert len(set(dirs)) == 4
    for rel in dirs:
        assert b1.Path(rel).is_dir()
        assert len(list(b1.Path(rel).iterdir())) == 8


def test_concurrent_json_write_is_safe(tmp_path, monkeypatch):
    """N：并发收尾时 b1_tasks.json 不被写坏，也不留临时文件。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch, delay=0.15)
    result = b1.run_b1_tasks(DummyCtx(), root, _build(root),
                             max_concurrency=3, force=True)

    run_root = b1.ProjectPaths(root).run_root(result["run_id"])
    payload = json.loads(b1.b1_batch_path(root, result["run_id"]).read_text(encoding="utf-8"))
    assert payload["summary"]["success"] == 4
    assert all(row["status"] == "success" for row in payload["tasks"])
    assert not list(run_root.glob(".*.tmp"))


def test_same_fingerprint_concurrent_publish(tmp_path, monkeypatch):
    """O：同一 fingerprint 的并发发布不会互相破坏（不同 run 目录、同输入）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch, delay=0.1)

    first = _one(root, "F3H", "G1")
    second = _one(root, "F3H", "G1")
    assert first.run_id != second.run_id
    assert b1.b1_task_fingerprint(b1.ProjectPaths(root), first,
                                  b1.b1_config(root))[0] == \
           b1.b1_task_fingerprint(b1.ProjectPaths(root), second,
                                  b1.b1_config(root))[0]

    project, paths = b1._project(root)
    config = b1.b1_config(root)
    outcomes: list[dict] = []
    errors: list[BaseException] = []

    def worker(task):
        try:
            outcomes.append(b1.run_single_b1_task(
                task, project=project, ctx=DummyCtx(), paths=paths,
                config=config, force=True))
        except BaseException as exc:  # noqa: BLE001
            errors.append(exc)

    threads = [threading.Thread(target=worker, args=(task,))
               for task in (first, second)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errors == []
    assert len(outcomes) == 2 and all(o["ok"] for o in outcomes)
    valid, reason, files = b1.validate_b1_cache(
        root, first.cache_fingerprint,
        b1.b1_task_fingerprint(paths, first, config)[1], first)
    assert valid, reason
    assert len(files) == len(b1.B1_TASK_CACHE_FILES)

"""Phase 4：缓存策略与失败语义测试。

重点验证「科学计算成功、缓存发布失败」时的状态表达，以及并发/损坏/遗留
临时目录等边界。全部在临时项目里用替身模拟，不触碰真实用户缓存。
"""

from __future__ import annotations

import json
import threading
from types import SimpleNamespace

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project


def _install_fake(monkeypatch, *, files: int | None = None) -> dict:
    """run_family_project 替身；`files` 指定写出前 N 个结果文件（模拟不完整）。"""
    state = {"calls": []}

    def fake(project, **kwargs):
        gid = kwargs["genome_ids"][0]
        fam = kwargs["reference_dataset"].labels[0]
        state["calls"].append((fam, gid))
        run_id = kwargs["run_id"]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        names = list(b1.B1_TASK_CACHE_FILES)
        if files is not None:
            names = names[:files]
        for name in names:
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

    monkeypatch.setattr(b1, "run_family_project", fake)
    return state


def _tasks(root, families=None, genomes=None):
    payload = b1.build_b1_family_genome_tasks(root, families, genomes)
    return [b1.B1Task.from_dict(row) for row in payload["tasks"]]


def _one(root, family="F3H", genome="G1"):
    return _tasks(root, [family], [genome])[0]


def _cache_dir(root, task):
    return b1.b1_cache_dir(root, task.cache_fingerprint)


def _validate(root, task):
    _project, paths = b1._project(root)
    return b1.validate_b1_cache(
        root, task.cache_fingerprint,
        b1.b1_task_fingerprint(paths, task, b1.b1_config(root))[1], task)


def test_normal_publish_marks_published(tmp_path, monkeypatch):
    """A：正常发布 → cache_published=True，缓存元数据与 8 个文件齐备。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    task = _one(root)
    project, paths = b1._project(root)

    result = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths,
        config=b1.b1_config(root), force=True)

    assert result["cache_published"] is True
    assert result["cache_warning"] is None
    assert _validate(root, task)[0] is True
    completion = json.loads(
        (_cache_dir(root, task) / b1.B1_CACHE_COMPLETION).read_text(encoding="utf-8"))
    assert completion["status"] == "success"
    assert set(completion["files"]) == set(b1.B1_TASK_CACHE_FILES)


def test_cache_hit_does_not_recompute(tmp_path, monkeypatch):
    """B：命中缓存不重复执行科学计算，也不误记为 success。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    b1.run_b1_tasks(DummyCtx(), root, _tasks(root), max_concurrency=1, force=False)
    second = b1.run_b1_tasks(DummyCtx(), root, _tasks(root),
                             max_concurrency=1, force=False)

    assert len(state["calls"]) == 4
    assert second["summary"]["cached"] == 4
    assert second["summary"]["success"] == 0
    assert all(row["status"] == "cached" for row in second["tasks"])
    assert all(row["cache_published"] is True for row in second["tasks"])


def test_force_rerun_republishes(tmp_path, monkeypatch):
    """C：Force Rerun 重新计算并重新发布缓存。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    b1.run_b1_tasks(DummyCtx(), root, _tasks(root), max_concurrency=1, force=False)
    forced = b1.run_b1_tasks(DummyCtx(), root, _tasks(root),
                             max_concurrency=1, force=True)

    assert len(state["calls"]) == 8
    assert forced["summary"]["success"] == 4
    assert all(row["cache_published"] is True for row in forced["tasks"])


def test_publish_failure_keeps_results_and_warns(tmp_path, monkeypatch):
    """D/E：发布失败 → 科学结果完整保留、任务 success、带 cache_warning。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)

    def boom(*args, **kwargs):
        raise OSError("模拟磁盘只读")

    monkeypatch.setattr(b1, "_publish_b1_cache", boom)
    result = b1.run_b1_tasks(DummyCtx(), root, _tasks(root),
                             max_concurrency=1, force=True)

    assert result["ok"] is True                     # 科学计算成功
    assert result["summary"]["success"] == 4
    assert result["summary"]["failed"] == 0
    for row in result["tasks"]:
        assert row["status"] == "success"
        assert row["error"] is None
        assert row["cache_published"] is False
        assert "模拟磁盘只读" in (row["cache_warning"] or "")
        assert b1.Path(row["result_dir"]).is_dir()
        assert len(list(b1.Path(row["result_dir"]).iterdir())) == 8


def test_publish_failure_then_next_run_recovers(tmp_path, monkeypatch):
    """F：发布失败后下一次运行能重新计算并成功发布。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    original = b1._publish_b1_cache
    calls = {"n": 0}

    def flaky(*args, **kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            raise OSError("模拟一次性写失败")
        return original(*args, **kwargs)

    monkeypatch.setattr(b1, "_publish_b1_cache", flaky)
    task1 = _one(root)
    project, paths = b1._project(root)
    config = b1.b1_config(root)

    first = b1.run_single_b1_task(task1, project=project, ctx=DummyCtx(),
                                  paths=paths, config=config, force=True)
    assert first["cache_published"] is False
    assert _validate(root, task1)[0] is False

    task2 = _one(root)
    second = b1.run_single_b1_task(task2, project=project, ctx=DummyCtx(),
                                   paths=paths, config=config, force=True)
    assert second["cache_published"] is True
    assert second["cache_warning"] is None
    assert _validate(root, task2)[0] is True
    assert len(state["calls"]) == 2


def test_corrupted_cache_is_not_reused(tmp_path, monkeypatch):
    """G：缓存文件被破坏后不误判为有效，下一次重新计算。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    state = _install_fake(monkeypatch)
    task = _one(root)
    project, paths = b1._project(root)
    config = b1.b1_config(root)

    b1.run_single_b1_task(task, project=project, ctx=DummyCtx(),
                          paths=paths, config=config, force=True)
    assert _validate(root, task)[0] is True

    victim = _cache_dir(root, task) / b1.B1_CACHE_RESULTS / "family_summary.tsv"
    victim.write_text("被破坏\n", encoding="utf-8")

    valid, reason, _files = _validate(root, task)
    assert valid is False
    assert "SHA256" in reason or "不匹配" in reason

    again = b1.run_single_b1_task(task, project=project, ctx=DummyCtx(),
                                  paths=paths, config=config, force=False)
    assert again["cached"] is False
    assert len(state["calls"]) == 2
    assert _validate(root, task)[0] is True


def test_same_fingerprint_concurrent_publish(tmp_path, monkeypatch):
    """H：同 fingerprint 并发发布串行化，两次都成功且元数据一致。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    a = _one(root)
    b = _one(root)
    assert a.run_id != b.run_id
    project, paths = b1._project(root)
    config = b1.b1_config(root)
    out: list[dict] = []
    errs: list[BaseException] = []

    def worker(task):
        try:
            out.append(b1.run_single_b1_task(
                task, project=project, ctx=DummyCtx(), paths=paths,
                config=config, force=True))
        except BaseException as exc:  # noqa: BLE001
            errs.append(exc)

    threads = [threading.Thread(target=worker, args=(t,)) for t in (a, b)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errs == []
    assert len(out) == 2 and all(o["cache_published"] for o in out)
    valid, reason, files = _validate(root, a)
    assert valid, reason
    assert len(files) == len(b1.B1_TASK_CACHE_FILES)
    meta = json.loads((_cache_dir(root, a) / b1.B1_CACHE_METADATA)
                      .read_text(encoding="utf-8"))
    comp = json.loads((_cache_dir(root, a) / b1.B1_CACHE_COMPLETION)
                      .read_text(encoding="utf-8"))
    assert meta["fingerprint"] == comp["fingerprint"] == a.cache_fingerprint


def test_different_fingerprint_concurrent_publish(tmp_path, monkeypatch):
    """I：不同 fingerprint 并发发布互不干扰。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    tasks = _tasks(root)
    project, paths = b1._project(root)
    config = b1.b1_config(root)
    out: list[dict] = []
    errs: list[BaseException] = []

    def worker(task):
        try:
            out.append(b1.run_single_b1_task(
                task, project=project, ctx=DummyCtx(), paths=paths,
                config=config, force=True))
        except BaseException as exc:  # noqa: BLE001
            errs.append(exc)

    threads = [threading.Thread(target=worker, args=(t,)) for t in tasks]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errs == []
    assert len(out) == 4
    for task in tasks:
        assert _validate(root, task)[0] is True
    assert len({t.cache_fingerprint for t in tasks}) == 4


def test_stale_tmp_dir_does_not_break_publish(tmp_path, monkeypatch):
    """J：异常退出遗留的临时目录不影响校验与发布（已知限制：不会自动清理）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    task = _one(root)
    cache_root = b1.ProjectPaths(root).root / b1.B1_CACHE_ROOT
    cache_root.mkdir(parents=True, exist_ok=True)
    stale = cache_root / f".{task.cache_fingerprint}.tmp-stale"
    stale.mkdir()
    (stale / "junk.txt").write_text("x", encoding="utf-8")

    project, paths = b1._project(root)
    result = b1.run_single_b1_task(
        task, project=project, ctx=DummyCtx(), paths=paths,
        config=b1.b1_config(root), force=True)

    assert result["cache_published"] is True
    assert _validate(root, task)[0] is True
    assert stale.is_dir()          # 遗留目录不被自动删除（已知限制）


def test_incomplete_results_do_not_overwrite_existing_cache(tmp_path, monkeypatch):
    """K：结果不完整时直接失败，已有有效缓存不被覆盖。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install_fake(monkeypatch)
    task = _one(root)
    project, paths = b1._project(root)
    config = b1.b1_config(root)

    b1.run_single_b1_task(task, project=project, ctx=DummyCtx(),
                          paths=paths, config=config, force=True)
    assert _validate(root, task)[0] is True
    before = json.loads((_cache_dir(root, task) / b1.B1_CACHE_COMPLETION)
                        .read_text(encoding="utf-8"))

    _install_fake(monkeypatch, files=3)
    fresh = _one(root)          # 新的 run 目录，避免上一次的完整结果掩盖缺失
    with pytest.raises(PanVariomeError, match="任务结果不完整"):
        b1.run_single_b1_task(fresh, project=project, ctx=DummyCtx(),
                              paths=paths, config=config, force=True)

    after = json.loads((_cache_dir(root, task) / b1.B1_CACHE_COMPLETION)
                       .read_text(encoding="utf-8"))
    assert after == before
    assert _validate(root, task)[0] is True

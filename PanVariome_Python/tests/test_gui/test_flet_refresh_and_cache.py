"""Flet 数据切换性能优化：异步刷新 helper、缓存与 Results 去重测试。"""

from __future__ import annotations

import asyncio
import threading
from types import SimpleNamespace

import pytest

from panvariome.flet_app.refresh_runner import safe_update, schedule_refresh
from panvariome.gui import services_cache as sc
from panvariome.gui import services_project as sp
from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b2 as b2
from panvariome.gui.services_og import OGDataStore


class _FakePage:
    def __init__(self) -> None:
        self.tasks: list[asyncio.Task] = []
        self.updates: list[tuple] = []

    def run_task(self, fn, *args):
        task = asyncio.ensure_future(fn(*args))
        self.tasks.append(task)
        return task

    def update(self, *controls) -> None:
        self.updates.append(tuple(controls))


# ---------------------------------------------------------------------------
# refresh_runner
# ---------------------------------------------------------------------------


def test_schedule_refresh_sync_fallback_without_page_and_without_run_task():
    applied: list[int] = []
    owner = SimpleNamespace(page=None)
    assert schedule_refresh(owner, lambda: 7, applied.append) is False
    assert applied == [7]

    owner.page = SimpleNamespace(update=lambda *a: None)
    assert schedule_refresh(owner, lambda: 8, applied.append) is False
    assert applied == [7, 8]


def test_schedule_refresh_async_applies_on_ui_thread():
    async def scenario():
        page = _FakePage()
        owner = SimpleNamespace(page=page)
        applied: list[int] = []
        assert schedule_refresh(owner, lambda: 42, applied.append) is True
        assert owner._refresh_busy is True
        await asyncio.gather(*page.tasks)
        assert applied == [42]
        assert owner._refresh_busy is False

    asyncio.run(scenario())


def test_schedule_refresh_drops_stale_result():
    entered = threading.Event()
    release = threading.Event()

    def slow_loader():
        entered.set()
        release.wait(2)
        return "old"

    async def scenario():
        page = _FakePage()
        owner = SimpleNamespace(page=page)
        old_applied: list[str] = []
        new_applied: list[str] = []
        schedule_refresh(owner, slow_loader, old_applied.append)
        await asyncio.to_thread(entered.wait, 1)
        schedule_refresh(owner, lambda: "new", new_applied.append)
        release.set()
        await asyncio.gather(*page.tasks)
        assert old_applied == []
        assert new_applied == ["new"]
        assert owner._refresh_busy is False

    asyncio.run(scenario())


def test_schedule_refresh_calls_error_handler_and_clears_busy():
    async def scenario():
        page = _FakePage()
        owner = SimpleNamespace(page=page)
        errors: list[Exception] = []

        def boom():
            raise ValueError("boom")

        schedule_refresh(owner, boom, lambda _: None, on_error=errors.append)
        await asyncio.gather(*page.tasks)
        assert len(errors) == 1 and isinstance(errors[0], ValueError)
        assert owner._refresh_busy is False

    asyncio.run(scenario())


def test_safe_update_targets_controls_and_swallows_failures():
    calls: list[tuple] = []
    owner = SimpleNamespace(page=SimpleNamespace(update=lambda *c: calls.append(c)))
    safe_update(owner, "a", "b")
    assert calls == [("a", "b")]

    class BrokenPage:
        def update(self, *c):
            raise RuntimeError("closed")

    safe_update(SimpleNamespace(page=BrokenPage()), "a")
    safe_update(SimpleNamespace(page=None), "a")


# ---------------------------------------------------------------------------
# services_cache
# ---------------------------------------------------------------------------


def test_services_cache_stat_keyed_and_namespace_clear(tmp_path):
    path = tmp_path / "a.txt"
    path.write_text("one", encoding="utf-8")
    calls: list[int] = []

    def build():
        calls.append(1)
        return path.read_text(encoding="utf-8")

    sig = sc.file_signature(path)
    assert sc.cached("test.ns", "k", sig, build) == "one"
    assert sc.cached("test.ns", "k", sig, build) == "one"
    assert len(calls) == 1
    path.write_text("two", encoding="utf-8")
    assert sc.cached("test.ns", "k", sc.file_signature(path), build) == "two"
    assert len(calls) == 2
    sc.clear_caches("test.ns")
    assert sc.cached("test.ns", "k", sc.file_signature(path), build) == "two"
    assert len(calls) == 3
    sc.clear_caches("test.ns")


def test_project_snapshot_cached_and_invalidated_by_input_change(tmp_path, monkeypatch):
    from test_project_b1 import _project

    controller, root, _ref = _project(tmp_path)
    assert controller.b1_config()["ok"] is True
    sc.clear_caches("project.snapshot")
    build_calls: list[int] = []
    orig_build = sp._build_project_snapshot

    def wrapper_build(*args, **kwargs):
        build_calls.append(1)
        return orig_build(*args, **kwargs)

    monkeypatch.setattr(sp, "_build_project_snapshot", wrapper_build)
    project_calls: list[int] = []
    orig_project = sp._project

    def wrapper_project(*args, **kwargs):
        project_calls.append(1)
        return orig_project(*args, **kwargs)

    monkeypatch.setattr(sp, "_project", wrapper_project)
    snap1 = sp.project_snapshot(root)
    assert len(build_calls) == 1
    assert len(project_calls) == 1  # history 不再每个 genome 重读 project.json
    snap2 = sp.project_snapshot(root)
    assert len(build_calls) == 1
    assert snap2 == snap1
    protein = tmp_path / "inputs" / "G1" / "G1.pep.fa"
    protein.write_text(protein.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    snap3 = sp.project_snapshot(root)
    assert len(build_calls) == 2
    assert (snap3["genomes"][0]["files_info"]["protein_fasta"]["sha256"]
            != snap1["genomes"][0]["files_info"]["protein_fasta"]["sha256"])
    sc.clear_caches("project.snapshot")


def test_b1_reference_validation_cached_and_invalidated(tmp_path, monkeypatch):
    path = tmp_path / "fam.fa"
    path.write_text(">a\nMKAVL\n", encoding="utf-8")
    sc.clear_caches("b1.reference_validation")
    calls: list[int] = []
    orig = b1.validate_reference

    def wrapper(p, **kwargs):
        calls.append(1)
        return orig(p, **kwargs)

    monkeypatch.setattr(b1, "validate_reference", wrapper)
    first = b1.validate_b1_reference(path, label="FAM")
    second = b1.validate_b1_reference(path, label="FAM")
    assert first == second and first["ok"]
    assert len(calls) == 1
    path.write_text(">a\nMKAVL\n>b\nMKAVL\n", encoding="utf-8")
    third = b1.validate_b1_reference(path, label="FAM")
    assert len(calls) == 2 and third["n_records"] == 2
    sc.clear_caches("b1.reference_validation")


def test_b1_row_count_cached_and_streamed(tmp_path, monkeypatch):
    path = tmp_path / "hits.tsv"
    path.write_text("a\tb\n1\t2\n", encoding="utf-8")
    sc.clear_caches("b1.row_count")
    calls: list[int] = []
    orig = b1._row_count_uncached

    def wrapper(p):
        calls.append(1)
        return orig(p)

    monkeypatch.setattr(b1, "_row_count_uncached", wrapper)
    assert b1._row_count(path) == 1
    assert b1._row_count(path) == 1
    assert len(calls) == 1
    path.write_text("a\tb\n1\t2\n3\t4\n", encoding="utf-8")
    assert b1._row_count(path) == 2
    assert len(calls) == 2
    sc.clear_caches("b1.row_count")


def test_b2_row_count_and_tsv_cache_and_copy(tmp_path, monkeypatch):
    path = tmp_path / "pfam_hits.tsv"
    path.write_text("A\tB\n1\t2\n", encoding="utf-8")
    sc.clear_caches("b2.row_count")
    sc.clear_caches("b2.tsv_rows")
    count_calls: list[int] = []
    read_calls: list[int] = []
    orig_count = b2._row_count_uncached
    orig_read = b2._read_tsv_uncached

    def wrap_count(p):
        count_calls.append(1)
        return orig_count(p)

    def wrap_read(p):
        read_calls.append(1)
        return orig_read(p)

    monkeypatch.setattr(b2, "_row_count_uncached", wrap_count)
    monkeypatch.setattr(b2, "_read_tsv_uncached", wrap_read)
    assert b2._row_count(path) == 1
    assert b2._row_count(path) == 1
    assert len(count_calls) == 1
    rows1 = b2._read_tsv(path)
    rows1[0]["A"] = "mutated"
    rows2 = b2._read_tsv(path)
    assert rows2[0]["A"] == "1"
    assert len(read_calls) == 1
    path.write_text("A\tB\n1\t2\n3\t4\n", encoding="utf-8")
    assert b2._row_count(path) == 2
    assert len(b2._read_tsv(path)) == 2
    assert len(count_calls) == 2 and len(read_calls) == 2
    sc.clear_caches("b2.row_count")
    sc.clear_caches("b2.tsv_rows")


# ---------------------------------------------------------------------------
# OG cache
# ---------------------------------------------------------------------------


def test_og_store_caches_derived_matrix_until_source_changes():
    store = OGDataStore()
    store.gene_count = SimpleNamespace(
        mat=SimpleNamespace(shape=(2, 1)),
        raw=None, file="", dropped=None,
    )
    calls: list[int] = []

    def fake_derive(gene_count, trait):
        calls.append(1)
        return SimpleNamespace(mat=None, genomes=[], raw=None, file="", dropped=None)

    import panvariome.gui.services_og as services_og
    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(services_og.pg_io, "derive_og_matrix", fake_derive)
    try:
        first = store.og
        second = store.og
        assert first is second
        assert len(calls) == 1
        store.trait = SimpleNamespace(genomes=["G1"])
        third = store.og
        assert third is not first
        assert len(calls) == 2
    finally:
        monkeypatch.undo()


# ---------------------------------------------------------------------------
# Results 去重、懒加载
# ---------------------------------------------------------------------------


class _ResultsController:
    def __init__(self, root):
        self.root = str(root)
        self.calls: list[tuple] = []

    def has_project(self):
        return True

    def unified_summary(self):
        self.calls.append(("summary",))
        return []

    def family_qc_runs(self, method="all"):
        self.calls.append(("runs", method))
        return []

    def family_qc_families(self, method, run_id):
        self.calls.append(("families", method, run_id))
        return []

    def family_qc_lengths(self, method, run_id, family, evidence_levels=None):
        self.calls.append(("lengths", method, run_id, family))
        return {}

    def check_integration_genomes(self, b1_id, b2_id):
        self.calls.append(("check", b1_id, b2_id))
        return {"common_genomes": [], "only_b1_genomes": [], "only_b2_genomes": []}


def test_results_refresh_dedupes_runs(tmp_path):
    from panvariome.flet_app.app import ResultsView

    controller = _ResultsController(tmp_path)
    view = ResultsView(controller, lambda *a, **k: None)
    view.refresh()
    assert controller.calls.count(("summary",)) == 1
    assert controller.calls.count(("runs", "all")) == 1
    assert ("runs", "integrated") not in controller.calls
    assert not hasattr(view, "alignment_qc_panel")
    assert not hasattr(view, "gene_family_qc_panel")
    assert view.qc_expander.title == "Family QC (B1/B2)"


def test_results_async_chain_keeps_independent_tokens(tmp_path, monkeypatch):
    from panvariome.flet_app.app import ResultsView

    class Controller(_ResultsController):
        def unified_summary(self):
            self.calls.append(("summary",))
            return [{"Run": "R1"}]

        def family_qc_runs(self, method="all"):
            self.calls.append(("runs", method))
            return [{"method": "b1", "run_id": "B1_1", "families": ["F1"]}]

        def family_qc_families(self, method, run_id):
            self.calls.append(("families", method, run_id))
            return [{"key": "F1", "label": "F1"}]

        def family_qc_lengths(self, method, run_id, family, evidence_levels=None):
            self.calls.append(("lengths", method, run_id, family))
            return {"G1": {"p1": 100}}

    controller = Controller(tmp_path)
    page = _FakePage()
    view = ResultsView(controller, lambda *a, **k: None)
    view._render_qc_chart = lambda: None
    monkeypatch.setattr(ResultsView, "page", property(lambda self: page))

    async def scenario():
        view.refresh()
        for _ in range(10):
            if not page.tasks:
                break
            pending = list(page.tasks)
            page.tasks.clear()
            await asyncio.gather(*pending)
        assert [str(o.key) for o in view.qc_family.options] == ["F1"]
        assert view.qc_lengths == {"G1": [100]}
        assert controller.calls.count(("runs", "all")) == 1

    asyncio.run(scenario())


def test_project_view_refresh_schedules_background_load(monkeypatch):
    from panvariome.flet_app.app import ProjectView

    class VM:
        project_id = "P1"
        root = "C:/p"
        n_genomes = 1
        warnings = []

        def table_rows(self):
            return [("G1",)]

    class Controller:
        def has_project(self):
            return True

        def snapshot(self):
            return VM()

    page = _FakePage()
    view = ProjectView(Controller(), lambda *a, **k: None)
    monkeypatch.setattr(ProjectView, "page", property(lambda self: page))

    async def scenario():
        view.refresh()
        assert view.project_label.value == "No project open"
        await asyncio.gather(*page.tasks)
        assert view.project_label.value == "P1 · C:/p"
        assert view.summary.value == "Genomes: 1 · warnings: 0"

    asyncio.run(scenario())

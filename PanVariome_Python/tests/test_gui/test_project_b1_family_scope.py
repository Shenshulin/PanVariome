"""Phase 6.5：`run_b1_task` 按 Family 选择的范围测试。"""

from __future__ import annotations

import json

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project
from test_project_b1_run_report import _install


def _run_ids(root) -> list[str]:
    return sorted(path.name for path in (b1.Path(root) / "runs").glob("B1Run_*"))


def test_family_scope_runs_only_selected_family(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"],
                            family_ids=["F3H"])

    runs = _run_ids(root)
    assert len(runs) == 1
    assert result["reference_ids"] == ["F3H"]
    payload = json.loads(
        (b1.Path(root) / "runs" / runs[0] / "b1_tasks.json").read_text(encoding="utf-8"))
    assert {row["family_id"] for row in payload["tasks"]} == {"F3H"}
    assert {row["genome_id"] for row in payload["tasks"]} == {"G1"}


def test_multi_family_scope_creates_one_run_per_family(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"],
                            family_ids=["F3H", "UGT"])

    assert len(_run_ids(root)) == 2
    assert result["reference_ids"] == ["F3H", "UGT"]


def test_default_scope_is_all_families(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])

    assert len(_run_ids(root)) == 2
    assert sorted(result["reference_ids"]) == ["F3H", "UGT"]


def test_unknown_family_is_rejected(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    with pytest.raises(PanVariomeError, match="Family 不存在"):
        b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"], family_ids=["NOPE"])
    assert _run_ids(root) == []


def test_controller_submit_b1_forwards_family_ids(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    captured: dict[str, object] = {}

    class Runner:
        def submit(self, fn, **kwargs):
            captured.update(fn=fn, kwargs=kwargs)
            return None

    controller = _c
    controller.submit_b1(Runner(), ["G1"], family_ids=["F3H"], force=True)

    assert captured["fn"] is b1.run_b1_task
    assert captured["kwargs"]["family_ids"] == ["F3H"]
    assert captured["kwargs"]["genome_ids"] == ["G1"]
    assert captured["kwargs"]["force"] is True

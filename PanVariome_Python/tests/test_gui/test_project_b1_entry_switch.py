"""Phase 5.2D：旧单次运行入口切换到 B1Run 架构的验收测试。"""

from __future__ import annotations

import hashlib
import json

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project, _project
from test_project_b1_run_report import _install


class RecCtx(DummyCtx):
    def __init__(self) -> None:
        self.notes: list[str] = []
        self.steps: list[tuple[int, int, str]] = []

    def note(self, text):
        self.notes.append(str(text))

    def step(self, done, total, text):
        self.steps.append((int(done), int(total), str(text)))


def _project_json(root) -> dict:
    return json.loads((b1.Path(root) / "project.json").read_text(encoding="utf-8"))


def _sha(path) -> str:
    return hashlib.sha256(b1.Path(path).read_bytes()).hexdigest()


def _b1runs(root) -> list[str]:
    return sorted(p.name for p in b1.Path(root, "runs").glob("B1Run_*"))


def _single(tmp_path, gids=("G1",)):
    """单 Family 临时项目，并保存 B1 配置（让 validation 通过）。"""
    controller, root, ref = _project(tmp_path, gids)
    controller.save_b1_config(ref)
    return root


def test_run_selected_creates_b1run(tmp_path, monkeypatch):
    """A：Run Selected（指定 genome_ids）创建 B1Run_*。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])

    assert len(result["run_ids"]) == 1
    assert result["run_id"].startswith("B1Run_")
    assert len(_b1runs(root)) == 1
    tasks = result["runs"][0]["tasks"]
    assert [t["genome_id"] for t in tasks] == ["G1"]


def test_run_all_prepared_creates_b1run(tmp_path, monkeypatch):
    """B：Run All Prepared（genome_ids=None）覆盖全部 prepared Genome。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root)

    assert len(result["run_ids"]) == 1
    assert result["genome_ids"] == ["G1", "G2"]
    assert {t["genome_id"] for t in result["runs"][0]["tasks"]} == {"G1", "G2"}


def test_no_legacy_run_dirs_created(tmp_path, monkeypatch):
    """C：不再创建 Run_*。"""
    root = _single(tmp_path, ("G1",))
    _install(monkeypatch)

    b1.run_b1_task(DummyCtx(), root)

    assert list(b1.Path(root, "runs").glob("Run_*")) == []
    assert _b1runs(root)


def test_project_json_unchanged(tmp_path, monkeypatch):
    """D：project.json 逐字节不变，project_runs 不新增。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)
    before_sha = _sha(b1.Path(root) / "project.json")
    before_runs = len(_project_json(root)["project_runs"])

    b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])

    assert _sha(b1.Path(root) / "project.json") == before_sha
    assert len(_project_json(root)["project_runs"]) == before_runs


def test_return_payload_is_gui_compatible(tmp_path, monkeypatch):
    """E：旧字段齐全且语义未变（GUI 只读 ok/run_id/reported_errors）。"""
    root = _single(tmp_path, ("G1",))
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])

    for key in ("ok", "run_id", "status", "display_status", "history",
                "selected", "force", "genome_ids", "reference_ids",
                "reported_errors", "runs"):
        assert key in result, key
    assert result["ok"] is True
    assert result["status"] == "succeeded"
    assert result["display_status"] == "completed"
    assert result["reported_errors"] == {}
    assert result["history"] == []                       # 旧历史读取器结果（空项目）
    assert result["selected"]["genomes"][0]["display_status"] == "completed"
    assert isinstance(result["reference_ids"], list) and result["reference_ids"]


def test_progress_and_log_are_forwarded(tmp_path, monkeypatch):
    """F：进度按任务总数单调推进，日志透传。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)
    ctx = RecCtx()

    b1.run_b1_task(ctx, root, genome_ids=["G1", "G2"])

    assert ctx.steps, "没有收到进度回调"
    total = ctx.steps[-1][1]
    assert total == 2
    assert [s[0] for s in ctx.steps] == sorted(s[0] for s in ctx.steps)
    assert ctx.steps[-1][0] == total
    assert any("单次运行 Family" in n for n in ctx.notes)
    assert any("运行任务" in n for n in ctx.notes)


def test_cancel_propagates_as_cancelled(tmp_path, monkeypatch):
    """G：用户取消 → 抛 Cancelled（GUI 走 cancelled 信号）。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)

    class CancelCtx(DummyCtx):
        def __init__(self) -> None:
            self.count = 0

        def check(self) -> None:
            self.count += 1
            if self.count >= 3:
                raise b1.Cancelled("用户取消")

    with pytest.raises(b1.Cancelled):
        b1.run_b1_task(CancelCtx(), root, genome_ids=["G1", "G2"])


def test_execution_error_is_reported(tmp_path, monkeypatch):
    """G2：引擎异常被任务层隔离，通过 ok/status/reported_errors 回传。"""
    root = _single(tmp_path, ("G1",))
    _install(monkeypatch)

    def boom(project, **kwargs):
        raise PanVariomeError("模拟引擎故障")

    monkeypatch.setattr(b1, "run_family_project", boom)
    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])

    assert result["ok"] is False
    assert result["status"] == "failed"
    assert "模拟引擎故障" in result["reported_errors"]["G1"]
    assert result["runs"][0]["tasks"][0]["status"] == "failed"


def test_project_summary_and_run_info_generated(tmp_path, monkeypatch):
    """H/I：运行级报告与 run_info 都在 B1Run 根目录。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    run_root = b1.ProjectPaths(root).run_root(result["run_id"])

    summary_dir = run_root / b1.B1_RUN_SUMMARY_DIR
    assert summary_dir.is_dir()
    assert len(list(summary_dir.iterdir())) == 7

    info = json.loads((run_root / b1.B1_RUN_INFO_FILE).read_text(encoding="utf-8"))
    assert info["kind"] == "B1Run"
    assert info["status"] == "completed"
    assert info["report"]["status"] == "generated"
    assert info["summary"]["success"] == 2


def test_cache_hit_on_second_run(tmp_path, monkeypatch):
    """J：同输入第二次运行命中任务缓存。"""
    root = _single(tmp_path, ("G1", "G2"))
    _install(monkeypatch)

    first = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    second = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])

    assert first["runs"][0]["summary"]["success"] == 2
    assert second["runs"][0]["summary"]["cached"] == 2
    assert second["ok"] is True
    assert len(second["run_ids"]) == 1
    assert second["run_id"] != first["run_id"]      # 每次运行独立目录


def test_legacy_history_reader_untouched(tmp_path, monkeypatch):
    """K：b1_history 仍按旧规则读 project_runs（不再新增条目）。"""
    root = _single(tmp_path, ("G1",))
    _install(monkeypatch)

    before = b1.b1_history(root)
    b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])
    after = b1.b1_history(root)

    assert before == after == []
    assert _project_json(root)["project_runs"] == []


def test_batch_entry_still_uses_b1batch(tmp_path, monkeypatch):
    """L：B1Batch 入口不受影响。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    batch = b1.run_b1_family_genome_batch(DummyCtx(), root, ["F3H"], ["G1"])

    assert batch["run_id"].startswith("B1Batch_")
    assert not batch["run_id"].startswith("B1Run_")
    assert b1.ProjectPaths(root).run_root(batch["run_id"]).is_dir()


def test_multi_family_creates_one_run_per_family(tmp_path, monkeypatch):
    """补充：多 Family 项目 → 每 Family 一个 B1Run，覆盖不变。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1"])

    assert len(result["run_ids"]) == 2
    assert len(_b1runs(root)) == 2
    assert {r["run_id"] for r in result["runs"]} == set(result["run_ids"])
    assert result["reference_ids"] == ["F3H", "UGT"]
    assert result["status"] == "succeeded"


def test_per_genome_states_are_independent(tmp_path, monkeypatch):
    """M：单 Genome 失败不污染其他任务的终态。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch, fail=(("F3H", "G2"),))

    result = b1.run_b1_task(DummyCtx(), root, genome_ids=["G1", "G2"])
    run = next(r for r in result["runs"]
               if any(t["family_id"] == "F3H" for t in r["tasks"]))
    rows = {row["genome_id"]: row for row in run["tasks"]}

    assert rows["G1"]["status"] == "success"
    assert rows["G2"]["status"] == "failed"
    assert "模拟单任务失败" in result["reported_errors"]["G2"]
    assert result["status"] == "partial"
    assert result["ok"] is True

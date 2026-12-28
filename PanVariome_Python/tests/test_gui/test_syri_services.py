"""Phase 1E：SyRI GUI Service 适配层测试（Mock，不依赖 Runtime）。"""

from __future__ import annotations

from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_syri
from panvariome.integrations import syri as syri_backend


class FakeController:
    def __init__(self, project=None):
        self.project = project or {}
        self.root = Path("D:/fake")

    def has_project(self):
        return True

    def open_project(self, root):
        assert str(root) == str(self.root)
        return {"ok": True, "root": str(root), "project": self.project}


def _write_fasta(path: Path, names=("Chr1",), seq="ACGTACGT"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{n}\n{seq}\n" for n in names), encoding="utf-8")
    return path


def test_project_dna_fastas(tmp_path):
    a = _write_fasta(tmp_path / "A.fa")
    controller = FakeController({"genomes": [
        {"genome_id": "A", "dna_fasta": str(a)},
        {"genome_id": "B", "dna_fasta": str(tmp_path / "missing.fa")},
        {"genome_id": "C", "dna_fasta": ""},
    ]})
    rows = services_syri.project_dna_fastas(controller)
    assert [row["genome_id"] for row in rows] == ["A", "B"]
    assert rows[0]["exists"] is True and rows[0]["bytes"] == a.stat().st_size
    assert rows[1]["exists"] is False


def test_describe_input_and_numeric_chromosomes(tmp_path):
    path = _write_fasta(tmp_path / "numeric.fa", names=("1", "Chr2"))
    info = services_syri.describe_input(path)
    assert info["sequence_count"] == 2
    assert info["numeric_chromosomes"] == ["1"]
    assert len(info["sha256"]) == 64
    assert info["bytes"] == path.stat().st_size


def test_validate_syri_inputs_errors_and_warnings(tmp_path):
    ref = _write_fasta(tmp_path / "ref.fa", names=("Chr1",))
    qry = _write_fasta(tmp_path / "qry.fa", names=("ChrA",))
    out = tmp_path / "out"
    out.mkdir()

    same = services_syri.validate_syri_inputs(ref, ref, out)
    assert same["ok"] is False
    assert any("同一个文件" in e for e in same["errors"])

    ok = services_syri.validate_syri_inputs(ref, qry, out)
    assert ok["ok"] is True
    assert any("无交集" in w or "不匹配" in w for w in ok["warnings"])

    (out / "samplesyri.out").write_text("x", encoding="utf-8")
    conflict = services_syri.validate_syri_inputs(ref, qry, out)
    assert conflict["ok"] is False
    assert any("已有结果" in e for e in conflict["errors"])


def test_runtime_and_result_helpers(monkeypatch):
    monkeypatch.setattr(syri_backend, "check_syri_runtime",
                        lambda *a, **k: {"overall": "PASS"})
    assert services_syri.check_syri_runtime()["overall"] == "PASS"
    rows = services_syri.result_to_rows({"status": "WARNING", "warnings": ["w"]})
    assert rows[0] == ("Status", "WARNING")
    assert ("警告", "w") in rows


class FakeCtx:
    def __init__(self):
        self.steps = []
        self.notes = []
        self._cancelled = False

    @property
    def cancelled(self):
        return self._cancelled

    def check(self):
        pass

    def step(self, done, total, text=""):
        self.steps.append((done, total, text))

    def note(self, text):
        self.notes.append(text)


def test_run_syri_task_uses_backend(monkeypatch, tmp_path):
    ref = _write_fasta(tmp_path / "ref.fa")
    qry = _write_fasta(tmp_path / "qry.fa")
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(services_syri, "validate_syri_inputs",
                        lambda *a, **k: {"ok": True, "errors": [], "warnings": [],
                                         "reference": {"path": str(ref)},
                                         "query": {"path": str(qry)},
                                         "chromosome_matching": {"category": "EXACT"}})
    captured = {}

    def fake_backend(*args, **kwargs):
        captured["args"] = args
        captured.update(kwargs)
        return {"status": "SUCCESS", "warnings": [], "failure_reasons": []}

    monkeypatch.setattr(syri_backend, "run_syri_from_fasta", fake_backend)
    ctx = FakeCtx()
    result = services_syri.run_syri_task(
        ctx, reference=ref, query=qry, out_dir=out, preset="asm10", threads=2)

    assert result["status"] == "SUCCESS"
    assert captured["preset"] == "asm10" and captured["threads"] == 2
    assert "input_snapshot" in result
    assert ctx.steps[0][0] == 0 and ctx.steps[-1][0] == 4


def test_submit_syri_task_page_lock(monkeypatch):
    class FakeRunner:
        def __init__(self):
            self.kwargs = None

        def submit(self, fn, **kwargs):
            self.kwargs = kwargs
            return "task"

    runner = FakeRunner()
    assert services_syri.submit_syri_task(runner, reference="a") == "task"
    assert runner.kwargs["reference"] == "a"


def test_real_project_controller_signature_and_dna_paths():
    from panvariome.gui.controllers import ProjectController

    root = Path(__file__).resolve().parents[2] / "dev" / "syri_phase1e2" / "project2"
    if not (root / "project.json").is_file():
        pytest.skip("Phase 1E-2 测试项目不存在")
    controller = ProjectController(root)
    rows = services_syri.project_dna_fastas(controller)
    assert {row["genome_id"] for row in rows} == {"TAIR10Chr4", "LerChr4"}
    assert all(row["exists"] and Path(row["path"]).is_file() for row in rows)


def test_run_syri_task_passes_cancel_callback(monkeypatch, tmp_path):
    ref = _write_fasta(tmp_path / "ref.fa")
    qry = _write_fasta(tmp_path / "qry.fa")
    out = tmp_path / "out"; out.mkdir()
    monkeypatch.setattr(services_syri, "validate_syri_inputs",
                        lambda *a, **k: {"ok": True, "errors": [], "warnings": [],
                                         "reference": {"path": str(ref)},
                                         "query": {"path": str(qry)},
                                         "chromosome_matching": {"category": "EXACT"}})
    captured = {}

    def fake_backend(*args, **kwargs):
        captured.update(kwargs)
        return {"status": "CANCELLED", "warnings": [], "failure_reasons": ["用户取消"]}

    monkeypatch.setattr(syri_backend, "run_syri_from_fasta", fake_backend)
    ctx = FakeCtx()
    ctx._cancelled = True
    result = services_syri.run_syri_task(ctx, reference=ref, query=qry, out_dir=out)
    assert result["status"] == "CANCELLED"
    assert captured["cancel"]() is True

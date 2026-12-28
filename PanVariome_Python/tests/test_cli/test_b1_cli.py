"""CLI 与 GUI 对齐：b1 run/runs/report/outputs/qc/filter + og inputs。"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

ROOT = Path(__file__).resolve().parents[1]
for extra in (ROOT / "test_gui",):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

from panvariome.cli import app  # noqa: E402
from test_project_b1 import _multi_project  # noqa: E402
from test_project_b1_run_outputs import _make_artifacts  # noqa: E402

runner = CliRunner()


def _project(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261206-120000-aaaa")
    return root, run


def test_b1_outputs_and_runs(tmp_path):
    root, run = _project(tmp_path)

    result = runner.invoke(app, ["b1", "outputs", "-p", str(root), "--run", run])
    assert result.exit_code == 0, result.output
    assert "结果目录" in result.output
    assert (root / "B1_results" / run / "candidate_counts.tsv").is_file()

    listed = runner.invoke(app, ["b1", "runs", "-p", str(root)])
    assert listed.exit_code == 0, listed.output
    assert run in listed.output


def test_b1_qc_and_filter(tmp_path):
    root, run = _project(tmp_path)
    runner.invoke(app, ["b1", "outputs", "-p", str(root), "--run", run])

    qc = runner.invoke(app, ["b1", "qc", "-p", str(root), "--run", run,
                             "--family", "F3H"])
    assert qc.exit_code == 0, qc.output
    assert "G1" in qc.output and "Median" in qc.output

    filtered = runner.invoke(app, ["b1", "filter", "-p", str(root), "--run", run,
                                   "--family", "F3H", "--min", "100", "--max", "1000"])
    assert filtered.exit_code == 0, filtered.output
    assert "过滤完成" in filtered.output
    out_dir = root / "B1_results" / run / "filtered_candidates" / "F3H"
    assert (out_dir / "F3H_G1.fa").is_file()
    assert (out_dir / "filter_summary.tsv").is_file()


def test_b1_run_creates_batch_report_outputs(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    from panvariome.gui import services_project_b1 as b1_services
    from test_project_b1_run_report import _install

    _install(monkeypatch)
    result = runner.invoke(app, ["b1", "run", "-p", str(root),
                                 "-f", "F3H", "-g", "G1", "-g", "G2"])
    assert result.exit_code == 0, result.output
    assert "B1 运行" in result.output
    assert "候选报告" in result.output
    assert "结果目录" in result.output

    runs = sorted((root / "runs").glob("B1Batch_*"))
    assert len(runs) == 1
    assert (runs[0] / "reports" / "b1_candidate_report.html").is_file()
    assert (root / "B1_results" / runs[0].name / "candidate_counts.tsv").is_file()


def test_b1_run_json(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    from test_project_b1_run_report import _install

    _install(monkeypatch)
    result = runner.invoke(app, ["b1", "run", "-p", str(root), "--json",
                                 "-f", "F3H", "-g", "G1"])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["ok"] is True
    assert payload["run_id"].startswith("B1Batch_")
    assert payload["report"]["ok"] is True
    assert payload["outputs"]["ok"] is True


def test_og_inputs_cli(tmp_path):
    run = "B1Batch_20261206-130000-bbbb"
    base = tmp_path / "B1_results" / run / "filtered_candidates"
    for family in ("4CL", "BAN"):
        folder = base / family
        folder.mkdir(parents=True)
        (folder / f"{family}_G1.fa").write_text(
            f">p_{family}\n{'M' * 50}\n", encoding="utf-8")
        (folder / f"{family}_G2.fa").write_text(
            f">q_{family}\n{'K' * 60}\n", encoding="utf-8")

    merged = runner.invoke(app, ["og", "inputs", "--filtered-dir", str(base)])
    assert merged.exit_code == 0, merged.output
    assert "按 Genome 合并" in merged.output
    out = tmp_path / "B1_results" / run / "og_inputs" / "4CL_BAN"
    assert (out / "G1.fa").is_file() and (out / "G2.fa").is_file()

    split = runner.invoke(app, ["og", "inputs", "--filtered-dir", str(base),
                                "--no-merge", "--json"])
    assert split.exit_code == 0, split.output
    payload = json.loads(split.output)
    assert payload["merged"] is False
    assert set(payload["species"]) == {"4CL_G1", "4CL_G2", "BAN_G1", "BAN_G2"}


def test_b1_report_cli(tmp_path):
    root, run = _project(tmp_path)
    runner.invoke(app, ["b1", "outputs", "-p", str(root), "--run", run])

    result = runner.invoke(app, ["b1", "report", "-p", str(root), "--run", run,
                                 "--json"])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["ok"] is True
    assert Path(payload["report_html"]).is_file()

"""`homology summarize` 的 CLI 端到端测试。

用 `fixtures/summary_real/`（真实 blastp / hmmsearch 产物的固化副本）跑 CLI，
不重跑外部工具、不改动命中数值。
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from typer.testing import CliRunner

from panvariome.cli import app

runner = CliRunner()
FIX = Path(__file__).parent / "fixtures" / "summary_real"


@pytest.fixture(scope="module")
def runs_dir(tmp_path_factory) -> Path:
    root = tmp_path_factory.mktemp("summary_cli_fixture") / "runs"
    shutil.copytree(FIX, root)
    return root


def _invoke(runs_dir: Path, out: Path, *extra: str):
    return runner.invoke(app, [
        "homology", "summarize",
        "--run", f"b1={runs_dir / 'b1'}",
        "--run", f"b2={runs_dir / 'b2'}",
        "--family-name", "demo",
        "--output", str(out),
        *extra,
    ])


def test_cli_basic_end_to_end(runs_dir, tmp_path):
    out = tmp_path / "out"
    res = _invoke(runs_dir, out)
    assert res.exit_code == 0, res.output
    for name in ("homology_results.tsv", "family_count_summary.tsv",
                 "gene_id_map.tsv", "family_matrix.tsv",
                 "family_matrix_long.tsv", "homology_summary.json",
                 "homology_summary.html"):
        assert (out / name).is_file(), name
    assert (out / "og_input" / "og_manifest.json").is_file()
    rep = json.loads((out / "homology_summary.json").read_text(encoding="utf-8"))
    assert rep["totals"]["n_runs"] == 2
    assert rep["totals"]["n_rows"] > 0
    assert "同源鉴定汇总" in res.output
    assert "OG 契约" in res.output


def test_cli_reports_tools_and_thresholds(runs_dir, tmp_path):
    out = tmp_path / "out"
    assert _invoke(runs_dir, out).exit_code == 0
    rep = json.loads((out / "homology_summary.json").read_text(encoding="utf-8"))
    assert [r["mode"] for r in rep["runs"]] == [
        "family-sequence", "family-pfam"]
    assert all(r["tools"] for r in rep["runs"])
    assert all(r["params"] or r["thresholds"] for r in rep["runs"])


def test_cli_requires_at_least_one_run(tmp_path):
    res = runner.invoke(app, ["homology", "summarize",
                              "--output", str(tmp_path / "out")])
    assert res.exit_code == 1
    assert "至少" in res.output


def test_cli_rejects_unknown_run_name(runs_dir, tmp_path):
    res = runner.invoke(app, [
        "homology", "summarize", "--run", f"b1={runs_dir / 'b1'}",
        "--species", "nope=Bna", "--output", str(tmp_path / "out")])
    assert res.exit_code == 1
    assert "运行名不存在" in res.output


def test_cli_rejects_pair_without_equals(runs_dir, tmp_path):
    res = runner.invoke(app, [
        "homology", "summarize", "--run", f"b1={runs_dir / 'b1'}",
        "--species", "Bna", "--output", str(tmp_path / "out")])
    assert res.exit_code == 1
    assert "名称=值" in res.output


def test_cli_rejects_unrecognized_run_dir(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    res = runner.invoke(app, ["homology", "summarize",
                              "--run", f"x={empty}",
                              "--output", str(tmp_path / "out")])
    assert res.exit_code == 1
    assert "无法识别" in res.output


def test_cli_outputs_deterministic_across_runs(runs_dir, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    assert _invoke(runs_dir, a).exit_code == 0
    assert _invoke(runs_dir, b).exit_code == 0
    for name in ("homology_results.tsv", "family_matrix.tsv",
                 "gene_id_map.tsv"):
        assert (a / name).read_bytes() == (b / name).read_bytes(), name

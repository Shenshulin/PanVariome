"""CLI parity smoke tests for extended command groups."""

from __future__ import annotations

import json
import sys
from pathlib import Path

from typer.testing import CliRunner

ROOT = Path(__file__).resolve().parents[1]
for extra in (ROOT / "test_gui",):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

from panvariome.cli import app  # noqa: E402
from test_project_b1 import _multi_project  # noqa: E402

runner = CliRunner()


def test_settings_paths_and_logs_list(tmp_path, monkeypatch):
    from panvariome.core import apppaths

    monkeypatch.setenv("PANVAR_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("PANVAR_DATA_HOME", str(tmp_path / "data"))
    result = runner.invoke(app, ["settings", "paths", "--json"])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["app_dir"]
    logs = runner.invoke(app, ["logs", "list", "--json"])
    assert logs.exit_code == 0, logs.output
    assert json.loads(logs.output) == []


def test_project_genome_and_b1_config_cli(tmp_path):
    _c, root, _ref, _second, _proteome = _multi_project(tmp_path)

    shown = runner.invoke(app, ["project", "show", "-p", str(root), "--json"])
    assert shown.exit_code == 0, shown.output
    assert "genomes" in json.loads(shown.output)

    genomes = runner.invoke(app, ["genome", "list", "-p", str(root), "--json"])
    assert genomes.exit_code == 0, genomes.output
    assert len(json.loads(genomes.output)) == 2

    cfg = runner.invoke(app, ["b1", "config", "show", "-p", str(root), "--json"])
    assert cfg.exit_code == 0, cfg.output
    cfg_payload = json.loads(cfg.output)
    assert cfg_payload["candidate_strategy"] == "family_candidate"
    forward_defaults = {
        "evalue": 1e-10, "max_target_seqs": 10,
        "min_identity": 50.0, "min_qcov": 50.0, "min_scov": 50.0,
    }
    for key, value in forward_defaults.items():
        assert cfg_payload["params"][key] == value
    reverse_removed = {
        "reverse_min_identity", "reverse_min_qcov", "reverse_min_scov",
    }
    assert reverse_removed.isdisjoint(cfg_payload["params"])
    assert reverse_removed.isdisjoint(cfg_payload["reverse_params"])
    assert cfg_payload["reverse_params"]["reverse_evalue"] == 1e-10
    assert cfg_payload["reverse_params"]["reverse_max_target_seqs"] == 1

    help_text = runner.invoke(app, ["b1", "config", "save", "--help"])
    assert help_text.exit_code == 0, help_text.output
    for flag in ("--min-identity", "--min-qcov", "--min-scov"):
        assert flag in help_text.output
    for flag in ("--reverse-min-identity", "--reverse-min-qcov",
                 "--reverse-min-scov"):
        assert flag not in help_text.output

    saved = runner.invoke(app, [
        "b1", "config", "save", "-p", str(root),
        "--candidate-strategy", "one_to_one_rbh_only",
        "--evalue", "1e-9", "--max-target-seqs", "5",
        "--min-identity", "40", "--min-qcov", "45", "--min-scov", "55",
        "--json",
    ])
    assert saved.exit_code == 0, saved.output
    payload = json.loads(saved.output)
    assert payload["candidate_strategy"] == "one_to_one_rbh_only"
    assert payload["candidate_strategy_label"] == "Strict RBH only"
    saved_params = payload["params"]
    assert saved_params["evalue"] == 1e-9
    assert saved_params["max_target_seqs"] == 5
    assert saved_params["min_identity"] == 40.0
    assert saved_params["min_qcov"] == 45.0
    assert saved_params["min_scov"] == 55.0

    bad = runner.invoke(app, [
        "b1", "config", "save", "-p", str(root),
        "--candidate-strategy", "not-a-strategy",
    ])
    assert bad.exit_code == 1
    assert "候选策略" in bad.output


def test_b1_validate_history_detail_delete(tmp_path):
    _c, root, _ref, _second, _proteome = _multi_project(tmp_path)

    validated = runner.invoke(app, ["b1", "validate", "-p", str(root), "--json"])
    assert validated.exit_code == 0, validated.output
    assert json.loads(validated.output)["ok"] is True

    history = runner.invoke(app, ["b1", "history", "-p", str(root), "--json"])
    assert history.exit_code == 0, history.output
    assert isinstance(json.loads(history.output), list)


def test_b2_config_show_and_mcscanx_runs(tmp_path):
    _c, root, _ref, _second, _proteome = _multi_project(tmp_path)

    cfg = runner.invoke(app, ["b2", "config", "show", "-p", str(root), "--json"])
    assert cfg.exit_code == 0, cfg.output
    assert json.loads(cfg.output)["configured"] is False

    runs = runner.invoke(app, ["mcscanx", "runs", "-p", str(root), "--json"])
    assert runs.exit_code == 0, runs.output
    assert json.loads(runs.output) == []

    summary = runner.invoke(app, ["results", "summary", "-p", str(root), "--json"])
    assert summary.exit_code == 0, summary.output
    assert isinstance(json.loads(summary.output), list)


def test_og_session_import_genecount(tmp_path):
    gc = tmp_path / "Orthogroups.GeneCount.tsv"
    gc.write_text(
        "Orthogroup\tG1\tG2\nOG1\t1\t2\nOG2\t0\t1\n", encoding="utf-8")
    session = tmp_path / "og_session.json"
    result = runner.invoke(app, [
        "og", "import-genecount", "--file", str(gc), "--session", str(session),
        "--json",
    ])
    assert result.exit_code == 0, result.output
    assert session.is_file()
    assert json.loads(session.read_text(encoding="utf-8"))["gene_count"] == str(gc.resolve())

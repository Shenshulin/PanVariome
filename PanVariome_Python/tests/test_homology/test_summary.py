"""Phase 7：B1/B2 结果汇总与 OG 衔接测试。

夹具 `fixtures/summary_real/` 是真实外部工具产物的固化副本；测试不重跑工具。
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.summary.aggregate import (
    MATRIX_MODES, build_bundle, build_family_matrix, write_deliverables,
)
from panvariome.homology.summary.og_bridge import validate_og_input
from panvariome.homology.summary.readers import (
    ALL_COLUMNS, METHOD_B1, METHOD_B2, SourceSpec, concat_runs, detect_mode, read_run,
)
from panvariome.homology.workflow import SummaryConfig, run_summary

FIX = Path(__file__).parent / "fixtures" / "summary_real"


@pytest.fixture(scope="module")
def runs_dir(tmp_path_factory) -> Path:
    root = tmp_path_factory.mktemp("summary_fixture") / "runs"
    shutil.copytree(FIX, root)
    return root


@pytest.fixture(scope="module")
def specs(runs_dir) -> list[SourceSpec]:
    return [SourceSpec("b1", runs_dir / "b1"), SourceSpec("b2", runs_dir / "b2")]


@pytest.fixture(scope="module")
def runs(specs) -> list:
    return [read_run(s) for s in specs]


@pytest.fixture(scope="module")
def bundle(runs):
    return build_bundle(runs, family_name="demo")


@pytest.fixture(scope="module")
def summary(specs, tmp_path_factory):
    out = tmp_path_factory.mktemp("summary_out") / "out"
    return run_summary(SummaryConfig(runs=specs, out_dir=out, family_name="demo"))


def test_detect_mode_two_types(runs_dir):
    assert detect_mode(runs_dir / "b1")[0] == "family-sequence"
    assert detect_mode(runs_dir / "b2")[0] == "family-pfam"


def test_detect_mode_rejects_module_mismatch(runs_dir, tmp_path):
    d = tmp_path / "bad"
    d.mkdir()
    rep = json.loads((runs_dir / "b1" / "family_report.json").read_text(
        encoding="utf-8"))
    rep["module"] = "homology.family_pfam"
    (d / "family_report.json").write_text(
        json.dumps(rep, ensure_ascii=False), encoding="utf-8")
    with pytest.raises(PanVariomeError, match="module 字段与文件名不符"):
        detect_mode(d)


def test_detect_mode_rejects_unknown_dir(tmp_path):
    with pytest.raises(PanVariomeError, match="无法识别"):
        detect_mode(tmp_path)


def test_read_run_aligns_columns_and_methods(runs):
    for r in runs:
        assert list(r.members.columns) == list(ALL_COLUMNS)
    assert runs[0].method == METHOD_B1 and runs[1].method == METHOD_B2
    assert set(runs[0].members["Source_Mode"]) == {"family-sequence"}
    assert set(runs[1].members["Source_Mode"]) == {"family-pfam"}


def test_concat_runs_keeps_every_row_and_provenance(runs):
    table = concat_runs(runs)
    assert len(table) == sum(len(r.members) for r in runs)
    assert set(table["Source_Mode"]) == {"family-sequence", "family-pfam"}
    assert set(table["Method"]) == {METHOD_B1, METHOD_B2}
    assert (table["Source_Run"] != "").all()


def test_matrix_only_uses_b1_b2(bundle):
    long, wide = build_family_matrix(bundle)
    assert set(long["Source_Mode"]) <= set(MATRIX_MODES)
    assert len(wide) > 0


def test_matrix_never_merges_b1_and_b2_rows(bundle):
    long, _ = build_family_matrix(bundle)
    assert len(long) == long.groupby(
        ["Family_ID", "Source_Mode", "Source_Method", "Species"]).ngroups
    b1 = set(long.loc[long["Source_Mode"] == "family-sequence", "Family_ID"])
    b2 = set(long.loc[long["Source_Mode"] == "family-pfam", "Family_ID"])
    assert b1 and b2 and b1.isdisjoint(b2)


def test_write_deliverables_creates_by_mode_files(bundle, tmp_path):
    out = tmp_path / "out"
    write_deliverables(bundle, out)
    for name in ("family_sequence.tsv", "family_pfam.tsv"):
        p = out / "by_mode" / name
        assert p.is_file()
        header = p.read_text(encoding="utf-8").splitlines()[0].split("\t")
        assert header == list(ALL_COLUMNS)


def test_run_summary_creates_outputs_and_og_contract(summary):
    out = summary.out_dir
    assert (out / "homology_results.tsv").is_file()
    assert (out / "family_matrix.tsv").is_file()
    assert (out / "homology_summary.json").is_file()
    assert (out / "og_input" / "og_manifest.json").is_file()
    assert validate_og_input(summary.og_input) == []
    manifest = json.loads((out / "og_input" / "og_manifest.json").read_text(
        encoding="utf-8"))
    assert manifest["excluded_modes"] == []


def test_run_summary_is_deterministic(specs, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    run_summary(SummaryConfig(runs=specs, out_dir=a, family_name="demo"))
    run_summary(SummaryConfig(runs=specs, out_dir=b, family_name="demo"))
    for name in ("homology_results.tsv", "family_matrix.tsv"):
        assert (a / name).read_bytes() == (b / name).read_bytes(), name


def test_by_species_files_are_written(summary):
    out = summary.out_dir / "by_species"
    assert out.is_dir()
    files = {p.name for p in out.iterdir()}
    assert "SpA.homologs.tsv" in files
    assert "HsA.homologs.tsv" in files

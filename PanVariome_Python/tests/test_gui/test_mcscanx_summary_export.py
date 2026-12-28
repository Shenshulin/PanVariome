"""MCScanX summary / gene classification 读取与导出测试。"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx as svc


def _make_run(root: Path, run_id: str = "MCScanX_test") -> Path:
    run_dir = root / "runs" / run_id
    results = run_dir / "results"
    results.mkdir(parents=True)
    summary_rows = [{
        "Genome": "G1", "Total_Genes": 3, "Singleton": 1, "Dispersed": 0,
        "Proximal": 0, "Tandem": 1, "WGD/Segmental": 1,
    }]
    pd.DataFrame(summary_rows).to_csv(
        results / "duplicate_summary.tsv", sep="\t", index=False,
        encoding="utf-8", lineterminator="\n")
    pd.DataFrame([
        {"Genome": "G1", "Gene_ID": "g1", "Protein_ID": "p1",
         "Code": 4, "Class": "WGD/Segmental"},
        {"Genome": "G1", "Gene_ID": "g2", "Protein_ID": "p2",
         "Code": 3, "Class": "Tandem"},
        {"Genome": "G1", "Gene_ID": "g3", "Protein_ID": "p3",
         "Code": 0, "Class": "Singleton"},
    ]).to_csv(
        results / "gene_classification.tsv", sep="\t", index=False,
        encoding="utf-8", lineterminator="\n")
    (run_dir / "summary.json").write_text(json.dumps({
        "ok": True, "run_id": run_id, "n_genes": 3,
        "by_genome": summary_rows, "by_class": {},
    }), encoding="utf-8")
    return run_dir


def test_load_summary_and_classification_preview(tmp_path):
    _make_run(tmp_path)
    summary = svc.load_mcscanx_summary(tmp_path, "MCScanX_test")
    assert list(summary.columns) == list(svc.SUMMARY_COLUMNS)
    assert int(summary.iloc[0]["Total_Genes"]) == 3
    assert int(summary.iloc[0]["WGD/Segmental"]) == 1

    preview = svc.load_mcscanx_classification_preview(
        tmp_path, "MCScanX_test", limit=2)
    assert list(preview.columns) == list(svc.CLASSIFICATION_COLUMNS)
    assert len(preview) == 2
    assert list(preview["Gene_ID"]) == ["g1", "g2"]


def test_export_summary_and_classification(tmp_path):
    run_dir = _make_run(tmp_path)
    target = tmp_path / "out"
    target.mkdir()

    summary_path = svc.export_mcscanx_summary(tmp_path, "MCScanX_test", target)
    class_path = svc.export_mcscanx_classification(
        tmp_path, "MCScanX_test", target)

    assert summary_path.name == "duplicate_summary.tsv"
    assert class_path.name == "gene_classification.tsv"
    assert summary_path.read_bytes() == (
        run_dir / "results" / "duplicate_summary.tsv").read_bytes()
    assert class_path.read_bytes() == (
        run_dir / "results" / "gene_classification.tsv").read_bytes()


def test_summary_falls_back_to_summary_json(tmp_path):
    run_dir = tmp_path / "runs" / "MCScanX_json_only"
    run_dir.mkdir(parents=True)
    (run_dir / "summary.json").write_text(json.dumps({
        "ok": True, "by_genome": [{
            "Genome": "G2", "Total_Genes": 5, "Singleton": 2,
            "Dispersed": 1, "Proximal": 1, "Tandem": 1,
            "WGD/Segmental": 0,
        }],
    }), encoding="utf-8")
    summary = svc.load_mcscanx_summary(tmp_path, "MCScanX_json_only")
    assert summary.iloc[0]["Genome"] == "G2"
    assert int(summary.iloc[0]["Total_Genes"]) == 5


def test_legacy_classification_and_summary_fallback(tmp_path):
    run_dir = tmp_path / "runs" / "MCScanX_legacy"
    inputs = run_dir / "inputs"
    inputs.mkdir(parents=True)
    (inputs / "mcscanx_input.gene_type").write_text(
        "G1__p1\t4\nG1__p2\t3\n", encoding="utf-8")
    (inputs / "mcscanx_input.id_map.tsv").write_text(
        "Prefix_ID\tGenome\tGene_ID\tProtein_ID\n"
        "G1__p1\tG1\tgene1\tp1\nG1__p2\tG1\tgene2\tp2\n",
        encoding="utf-8")

    summary = svc.load_mcscanx_summary(tmp_path, "MCScanX_legacy")
    assert int(summary.iloc[0]["Total_Genes"]) == 2
    assert int(summary.iloc[0]["Tandem"]) == 1
    preview = svc.load_mcscanx_classification_preview(
        tmp_path, "MCScanX_legacy", limit=10)
    assert list(preview["Class"]) == ["WGD/Segmental", "Tandem"]


def test_missing_mcscanx_run_raises(tmp_path):
    with pytest.raises(PanVariomeError, match="MCScanX run not found"):
        svc.load_mcscanx_summary(tmp_path, "MCScanX_missing")

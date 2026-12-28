"""MCScanX 按用户 Gene_ID / Protein_ID 查询分类与 Ka/Ks 结果测试。"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx as svc


def _make_run(root: Path, run_id: str = "MCScanX_query") -> Path:
    run_dir = root / "runs" / run_id
    results = run_dir / "results"
    results.mkdir(parents=True)
    pd.DataFrame([
        {"Genome": "G1", "Gene_ID": "gene1", "Protein_ID": "p1",
         "Code": 4, "Class": "WGD/Segmental"},
        {"Genome": "G1", "Gene_ID": "gene2", "Protein_ID": "p2",
         "Code": 3, "Class": "Tandem"},
        {"Genome": "G2", "Gene_ID": "gene3", "Protein_ID": "p3",
         "Code": 0, "Class": "Singleton"},
    ]).to_csv(results / "gene_classification.tsv", sep="\t", index=False,
              encoding="utf-8", lineterminator="\n")
    (run_dir / "summary.json").write_text(json.dumps({
        "ok": True, "run_id": run_id, "n_genes": 3, "by_genome": [],
    }), encoding="utf-8")
    return run_dir


def _write_kaks(run_dir: Path) -> None:
    rows = pd.DataFrame([
        {"Block_ID": 1, "Genome_A": "G1", "Gene_A": "gene1",
         "Protein_A": "p1", "Genome_B": "G1", "Gene_B": "gene2",
         "Protein_B": "p2", "Ka": 0.1, "Ks": 0.2, "Ka_Ks": 0.5,
         "Codon_Pairs": 100, "Method": "NG86", "Status": "ok",
         "E_value": 1e-20, "Source_File": "a.collinearity"},
        {"Block_ID": 2, "Genome_A": "G1", "Gene_A": "gene1",
         "Protein_A": "p1", "Genome_B": "G2", "Gene_B": "gene3",
         "Protein_B": "p3", "Ka": 0.2, "Ks": 0.4, "Ka_Ks": 0.5,
         "Codon_Pairs": 110, "Method": "NG86", "Status": "ok",
         "E_value": 1e-25, "Source_File": "b.collinearity"},
        {"Block_ID": 3, "Genome_A": "G2", "Gene_A": "gene3",
         "Protein_A": "p3", "Genome_B": "G2", "Gene_B": "gene4",
         "Protein_B": "p4", "Ka": 0.3, "Ks": 0.6, "Ka_Ks": 0.5,
         "Codon_Pairs": 120, "Method": "NG86", "Status": "ok",
         "E_value": 1e-30, "Source_File": "c.collinearity"},
    ])
    svc._write_kaks_cache(
        svc._kaks_cache_path(run_dir), rows,
        {"schema_version": svc.KAKS_CACHE_SCHEMA_VERSION,
         "created_at": "2026-01-01T00:00:00", "n_pairs_total": 3,
         "n_pairs_with_cds": 3})


def test_parse_mcscanx_gene_ids_formats():
    raw = (
        "\ufeff# comment\nGene_ID\n>p1 description\n"
        "gene1, gene2; gene1\nG2\tp3\nG1__p4\n\n"
    )
    assert svc.parse_mcscanx_gene_ids(raw) == [
        "p1", "gene1", "gene2", "G2__p3", "G1__p4"]


def test_query_classification_by_ids_gene_protein_and_genome_prefix(tmp_path):
    _make_run(tmp_path)
    info = svc.query_mcscanx_classification_by_ids(
        tmp_path, "MCScanX_query",
        "gene1, p2\nG2__p3\nG1__p1\nmissing")
    assert list(info["table"].columns) == list(svc.CLASSIFICATION_COLUMNS)
    assert len(info["table"]) == 3
    assert info["n_rows"] == 3
    assert info["matched_ids"] == ["gene1", "p2", "G2__p3", "G1__p1"]
    assert info["unmatched_ids"] == ["missing"]


def test_query_kaks_by_ids_readonly_and_matched_side(tmp_path):
    run_dir = _make_run(tmp_path)
    _write_kaks(run_dir)
    info = svc.query_mcscanx_kaks_by_ids(
        tmp_path, "MCScanX_query", "gene1, p3, G2__p4, missing")
    assert info["available"] is True
    assert info["n_rows"] == 3
    table = info["table"]
    assert list(table.columns[:len(svc.KAKS_EXPORT_COLUMNS)]) == list(
        svc.KAKS_EXPORT_COLUMNS)
    assert "Matched_Side" in table.columns
    sides = dict(zip(table["Block_ID"].astype(int), table["Matched_Side"]))
    assert sides == {1: "A", 2: "Both", 3: "Both"}
    assert info["unmatched_ids"] == ["missing"]

    b_only = svc.query_mcscanx_kaks_by_ids(
        tmp_path, "MCScanX_query", "G2__p4")
    assert list(b_only["table"]["Matched_Side"]) == ["B"]


def test_query_kaks_missing_cache_does_not_compute(tmp_path):
    _make_run(tmp_path)
    info = svc.query_mcscanx_kaks_by_ids(tmp_path, "MCScanX_query", "gene1")
    assert info["available"] is False
    assert info["n_rows"] == 0
    assert info["warnings"]
    assert "Compute Ka/Ks" in info["warnings"][0]
    assert not (tmp_path / "runs" / "MCScanX_query" / "results"
                / "collinear_gene_kaks.sqlite").exists()


def test_query_mcscanx_by_ids_sources(tmp_path):
    run_dir = _make_run(tmp_path)
    _write_kaks(run_dir)
    both = svc.query_mcscanx_by_ids(
        tmp_path, "MCScanX_query", "gene1, p3, missing", source="both")
    assert both["classification"]["n_rows"] == 2
    assert both["kaks"]["n_rows"] == 3
    assert both["matched_ids"] == ["gene1", "p3"]
    assert both["unmatched_ids"] == ["missing"]

    cls_only = svc.query_mcscanx_by_ids(
        tmp_path, "MCScanX_query", "gene1", source="classification")
    assert cls_only["classification"]["n_rows"] == 1
    assert cls_only["kaks"]["requested"] is False

    kaks_only = svc.query_mcscanx_by_ids(
        tmp_path, "MCScanX_query", "gene1", source="kaks")
    assert kaks_only["classification"]["requested"] is False
    assert kaks_only["kaks"]["n_rows"] == 2


def test_query_classification_legacy_fallback(tmp_path):
    run_dir = tmp_path / "runs" / "MCScanX_legacy"
    inputs = run_dir / "inputs"
    inputs.mkdir(parents=True)
    (inputs / "mcscanx_input.gene_type").write_text(
        "G1__p1\t4\nG1__p2\t3\n", encoding="utf-8")
    (inputs / "mcscanx_input.id_map.tsv").write_text(
        "Prefix_ID\tGenome\tGene_ID\tProtein_ID\n"
        "G1__p1\tG1\tgene1\tp1\nG1__p2\tG1\tgene2\tp2\n",
        encoding="utf-8")
    info = svc.query_mcscanx_classification_by_ids(
        tmp_path, "MCScanX_legacy", "gene2, p1")
    assert len(info["table"]) == 2
    assert set(info["table"]["Class"]) == {"WGD/Segmental", "Tandem"}


def test_query_invalid_source_raises(tmp_path):
    _make_run(tmp_path)
    with pytest.raises(PanVariomeError, match="未知查询来源"):
        svc.query_mcscanx_by_ids(tmp_path, "MCScanX_query", "gene1",
                                 source="bad")

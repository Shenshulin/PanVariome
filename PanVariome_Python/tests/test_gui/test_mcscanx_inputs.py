"""MCScanX 输入构建：GFF/FASTA/ID 前缀与错误处理。"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx as svc

from test_project_b1 import _multi_project

BLAST_LINE = "G1__p1\tG1__p1\t100\t10\t0\t0\t1\t10\t1\t10\t1e-10\t50\n"


@pytest.fixture
def fake_diamond(monkeypatch):
    monkeypatch.setattr(svc.diamond, "make_db", lambda *a, **k: None)

    def fake_run(query, db, out, **kwargs):
        Path(out).write_text(BLAST_LINE, encoding="utf-8")
        return SimpleNamespace(n_hits=1)

    monkeypatch.setattr(svc.diamond, "run_mcscanx_blastp", fake_run)


def test_genomes_and_inputs(tmp_path, fake_diamond):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    rows = svc.mcscanx_genomes(root)
    assert {row["genome_id"] for row in rows} == {"G1", "G2"}
    assert all(row["prepared"] for row in rows)

    run_dir = tmp_path / "run"
    info = svc.build_mcscanx_inputs(root, ["G1", "G2"], run_dir)

    gff = Path(info["gff"]).read_text(encoding="utf-8").strip().splitlines()
    assert gff and all(len(line.split("\t")) == 4 for line in gff)
    # MCScanX 4 列顺序：chr, gene, start, end
    assert all(line.split("\t")[1].startswith(("G1__", "G2__")) for line in gff)

    fasta = Path(info["fasta"]).read_text(encoding="utf-8")
    assert fasta.count(">") == int(info["n_genes"])
    assert ">G1__" in fasta and ">G2__" in fasta

    mapping = pd.read_csv(info["id_map"], sep="\t", dtype=str,
                          keep_default_na=False)
    assert len(mapping) == int(info["n_genes"])
    assert set(mapping["Genome"]) == {"G1", "G2"}
    assert mapping["Prefix_ID"].is_unique
    assert Path(info["blast"]).is_file()


def test_missing_prepared_mapping_raises(tmp_path, fake_diamond):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    mapping = root / "genomes" / "G1" / "prepared" / "gene_protein_map.tsv"
    mapping.unlink()

    with pytest.raises(PanVariomeError):
        svc.build_mcscanx_inputs(root, ["G1", "G2"], tmp_path / "run")


def test_unknown_genome_raises(tmp_path, fake_diamond):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    with pytest.raises(PanVariomeError):
        svc.build_mcscanx_inputs(root, ["NOPE"], tmp_path / "run")


def test_self_blast_inputs_requires_two_genes(tmp_path, fake_diamond):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    # 测试夹具每个基因组只有 1 个基因，自比对分类至少需要 2 个
    with pytest.raises(PanVariomeError):
        svc.build_self_blast_inputs(root, "G1", tmp_path / "self_g1")

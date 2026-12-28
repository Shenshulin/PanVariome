"""`query-gene` / `matrix` 两个命令的接线测试。

只验「参数接得通、口径没写反、CSV 真能导」；排版细节交给人工看。
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.sv import gff as G
from panvariome.sv.index import build_index

runner = CliRunner()

GFF_ROWS = (
    "##gff-version 3",
    "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=g1",
    "chr1\tt\tfive_prime_UTR\t1000\t1100\t.\t+\t.\tID=u5;Parent=g1",
    "chr1\tt\tCDS\t1200\t1300\t.\t+\t0\tID=c1;Parent=g1",
    "chr1\tt\tCDS\t1500\t1600\t.\t+\t0\tID=c2;Parent=g1",
    "chr1\tt\tthree_prime_UTR\t1900\t2000\t.\t+\t.\tID=u3;Parent=g1",
    "chr1\tt\tgene\t8000\t9000\t.\t+\t.\tID=g2",
)

ROWS_A = (
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1250", "d1", "p1", "DEL", "-"),
    ("chr1", "1590", "1590", "A", "ACGTACGTACG", "chr1", "1590", "1590", "i1", "p1", "INS", "-"),
    ("chr1", "1950", "1960", "ACGTACGTACG", "A", "chr1", "1950", "1950", "d2", "p1", "DEL", "-"),
)

ROWS_B = (
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1260", "d1", "p1", "DEL", "-"),
    ("chr1", "1300", "1310", "ACGTACGTACG", "A", "chr1", "1300", "1310", "d3", "p1", "DEL", "-"),
)


def _write(path: Path, rows) -> Path:
    path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def qdb(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("cli_query")
    a = _write(d / "zs_Asyri.out", ROWS_A)
    b = _write(d / "zs_Bsyri.out", ROWS_B)
    gff = d / "ref.gff3"
    gff.write_text("\n".join(GFF_ROWS) + "\n", encoding="utf-8")
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([a, b], d / "q.db", gff=ann, gff_path=gff)
    assert res.ok, res.message
    return d / "q.db"


def test_query_gene_runs(qdb):
    result = runner.invoke(app, ["query-gene", "g1", "--db", str(qdb), "--top", "3"])
    assert result.exit_code == 0, result.output
    assert "g1" in result.output
    assert "区域构成" in result.output
    assert "命中明细" in result.output


def test_query_gene_missing_gene_reported(qdb):
    result = runner.invoke(app, ["query-gene", "nope", "--db", str(qdb)])
    assert result.exit_code == 0
    assert "未找到" in result.output
    assert "nope" in result.output


def test_query_gene_csv(qdb, tmp_path):
    out = tmp_path / "detail.csv"
    result = runner.invoke(app, ["query-gene", "g1", "--db", str(qdb), "--csv", str(out)])
    assert result.exit_code == 0, result.output
    assert out.exists()
    raw = out.read_bytes()
    assert raw.startswith(b"\xef\xbb\xbf")          # BOM：Excel 打开不乱码
    text = raw.decode("utf-8-sig")
    header = text.splitlines()[0].split(",")
    assert header == ["Gene", "Sample", "Type", "Length", "Region", "Chr",
                      "Start", "End", "ID", "N samples"]
    assert "DEL" in text


def test_matrix_merged_csv(qdb, tmp_path):
    out = tmp_path / "m.csv"
    result = runner.invoke(
        app, ["matrix", "g1", "--db", str(qdb), "--top", "2", "--csv", str(out)]
    )
    assert result.exit_code == 0, result.output
    assert "携带样本数分布" in result.output
    with out.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    assert rows[0] == ["Gene", "SV", "A", "B"]
    body = rows[1:]
    assert body and all(v in {"0", "1"} for v in body[0][2:])
    # 容差 100 下 A 的 1250 与 B 的 1300 并簇 -> 该行两个样本都是 1
    merged = [r for r in body if r[1].startswith("DEL 1,250")]
    assert merged and merged[0][2:] == ["1", "1"]


def test_matrix_by_gene_view(qdb):
    result = runner.invoke(
        app, ["matrix", "g1", "--db", str(qdb), "--view", "gene", "--gene", "g1"]
    )
    assert result.exit_code == 0, result.output
    assert "按基因视图" in result.output


def test_matrix_empty_window(qdb):
    result = runner.invoke(app, ["matrix", "g2", "--db", str(qdb)])
    assert result.exit_code == 0
    assert "没有命中" in result.output


def test_matrix_bad_view_exits_1(qdb):
    result = runner.invoke(app, ["matrix", "g1", "--db", str(qdb), "--view", "nope"])
    assert result.exit_code == 1
    assert "merged" in result.output


def test_query_requires_existing_db(tmp_path):
    result = runner.invoke(app, ["query-gene", "g1", "--db", str(tmp_path / "nope.db")])
    assert result.exit_code == 1
    assert "数据库不存在" in result.output

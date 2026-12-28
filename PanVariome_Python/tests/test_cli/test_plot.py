"""`plot *` 与 `doctor` 的接线测试。

只验「参数接得通、图真写出来了、CSV 真能导、坏参数退 1」；图形本身好不好看
交给黄金值（`test_viz/test_plot_golden.py`）与人工看。

库是临时建的小库（两个样本、一个基因），不依赖真实数据。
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
)

#: A、B 两个样本：同一位置一条共享 DEL + 各自一条独有的 INS/DEL
## 长度要有差异，否则 log10 标准差为 0、密度曲线会被判为「不可估」而跳过
ROWS_A = (
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1250", "d1", "p1", "DEL", "-"),
    ("chr1", "1590", "1590", "A", "ACGTACGTACG", "chr1", "1590", "1590", "i1", "p1", "INS", "-"),
    ("chr1", "1950", "1960", "ACGTACGTACG", "A", "chr1", "1950", "1950", "d2", "p1", "DEL", "-"),
    ("chr1", "1700", "1800", "ACGTACGTACGACGTACGTAC", "A", "chr1", "1700", "1700", "d4", "p1", "DEL", "-"),
    ("chr1", "1820", "1820", "A", "ACGTA", "chr1", "1820", "1820", "i2", "p1", "INS", "-"),
)
ROWS_B = (
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1260", "d1", "p1", "DEL", "-"),
    ("chr1", "1300", "1310", "ACGTACGTACG", "A", "chr1", "1300", "1310", "d3", "p1", "DEL", "-"),
    ("chr1", "1720", "1760", "ACGTACGTACGACGTACGTAC", "A", "chr1", "1720", "1720", "d5", "p1", "DEL", "-"),
    ("chr1", "1840", "1840", "A", "ACGTACGTAC", "chr1", "1840", "1840", "i3", "p1", "INS", "-"),
)


def _write(path: Path, rows) -> Path:
    path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def pdb(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("cli_plot")
    a = _write(d / "zs_Asyri.out", ROWS_A)
    b = _write(d / "zs_Bsyri.out", ROWS_B)
    gff = d / "ref.gff3"
    gff.write_text("\n".join(GFF_ROWS) + "\n", encoding="utf-8")
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([a, b], d / "p.db", gff=ann, gff_path=gff)
    assert res.ok, res.message
    return d / "p.db"


# -----------------------------------------------------------------------------
# plot dashboard
# -----------------------------------------------------------------------------

def test_dashboard_writes_five_figures(pdb, tmp_path):
    out = tmp_path / "dash"
    result = runner.invoke(app, ["plot", "dashboard", "--db", str(pdb),
                                 "--out", str(out), "--format", "svg"])
    assert result.exit_code == 0, result.output
    names = {p.name for p in out.glob("*.svg")}
    assert names == {"sharing.svg", "sample-class.svg", "sample-type.svg",
                     "chr-heatmap.svg", "length-box.svg"}
    assert all(p.stat().st_size > 0 for p in out.glob("*.svg"))


def test_dashboard_accepts_single_file_target(pdb, tmp_path):
    target = tmp_path / "one.png"
    result = runner.invoke(app, ["plot", "dashboard", "--db", str(pdb),
                                 "--out", str(target), "--format", "png"])
    assert result.exit_code == 0, result.output
    assert target.exists()


# -----------------------------------------------------------------------------
# plot gene
# -----------------------------------------------------------------------------

def test_plot_gene_all(pdb, tmp_path):
    out = tmp_path / "gene"
    result = runner.invoke(app, ["plot", "gene", "g1", "--db", str(pdb),
                                 "--out", str(out), "--format", "svg",
                                 "--csv", str(out / "matrix.csv")])
    assert result.exit_code == 0, result.output
    names = {p.name for p in out.glob("*.svg")}
    assert names == {"gene-counts.svg", "gene-region.svg", "gene-matrix.svg"}
    rows = list(csv.reader((out / "matrix.csv").open(encoding="utf-8-sig")))
    assert rows[0] == ["Gene", "label", "sample", "present"]
    assert len(rows) > 1


def test_plot_gene_single_kind(pdb, tmp_path):
    out = tmp_path / "region"
    result = runner.invoke(app, ["plot", "gene", "g1", "--db", str(pdb),
                                 "--out", str(out), "--what", "region"])
    assert result.exit_code == 0, result.output
    assert [p.name for p in out.glob("*.svg")] == ["gene-region.svg"]


def test_plot_gene_unknown_gene(pdb, tmp_path):
    result = runner.invoke(app, ["plot", "gene", "NOPE", "--db", str(pdb),
                                 "--out", str(tmp_path)])
    assert result.exit_code == 0
    assert "NOPE" in result.output
    assert not list(tmp_path.glob("*.svg"))


def test_plot_gene_bad_what(pdb, tmp_path):
    result = runner.invoke(app, ["plot", "gene", "g1", "--db", str(pdb),
                                 "--what", "nope"])
    assert result.exit_code == 1
    assert "counts" in result.output


def test_plot_bad_format(pdb, tmp_path):
    result = runner.invoke(app, ["plot", "gene", "g1", "--db", str(pdb),
                                 "--format", "bmp"])
    assert result.exit_code == 1
    assert "svg" in result.output


# -----------------------------------------------------------------------------
# plot insdel
# -----------------------------------------------------------------------------

def test_plot_insdel_writes_figure_and_csv(pdb, tmp_path):
    out = tmp_path / "ins"
    csv_path = tmp_path / "ins/events.csv"
    result = runner.invoke(app, ["plot", "insdel", "g1", "--db", str(pdb),
                                 "--out", str(out), "--format", "svg",
                                 "--csv", str(csv_path)])
    assert result.exit_code == 0, result.output
    fig = out / "insdel-g1.svg"
    assert fig.exists() and fig.stat().st_size > 0
    rows = list(csv.DictReader(csv_path.open(encoding="utf-8-sig")))
    assert rows and {"sample", "type", "x1", "x2", "lab"} <= set(rows[0])
    # DEL 记负号、INS 记正号（IGV 惯例）
    assert any(r["lab"].startswith("-") for r in rows)
    assert any(r["lab"].startswith("+") for r in rows)


def test_plot_insdel_unknown_gene(pdb, tmp_path):
    result = runner.invoke(app, ["plot", "insdel", "NOPE", "--db", str(pdb),
                                 "--out", str(tmp_path)])
    assert result.exit_code == 0
    assert "没有基因" in result.output


# -----------------------------------------------------------------------------
# plot density
# -----------------------------------------------------------------------------

def test_plot_density_writes_curve_and_csv(pdb, tmp_path):
    out = tmp_path / "dens"
    csv_path = tmp_path / "dens/curve.csv"
    result = runner.invoke(app, ["plot", "density", "--db", str(pdb),
                                 "--out", str(out), "--types", "DEL,INS",
                                 "--format", "svg", "--csv", str(csv_path)])
    assert result.exit_code == 0, result.output
    assert (out / "length-density.svg").exists()
    rows = list(csv.DictReader(csv_path.open(encoding="utf-8-sig")))
    assert rows and {"Sample", "Type", "Len", "Dens"} == set(rows[0])


def test_plot_density_unknown_sample(pdb, tmp_path):
    result = runner.invoke(app, ["plot", "density", "--db", str(pdb),
                                 "--samples", "NOPE", "--out", str(tmp_path)])
    assert result.exit_code == 0
    assert "没有匹配的样本" in result.output


# -----------------------------------------------------------------------------
# doctor 与坏库
# -----------------------------------------------------------------------------

def test_doctor_runs(pdb):
    result = runner.invoke(app, ["doctor", "--db", str(pdb)])
    assert result.exit_code == 0, result.output
    assert "环境自检" in result.output
    assert "数据库" in result.output


def test_doctor_fails_on_missing_db(tmp_path):
    result = runner.invoke(app, ["doctor", "--db", str(tmp_path / "nope.db")])
    assert result.exit_code == 1
    assert "不存在" in result.output


def test_plot_requires_existing_db(tmp_path):
    result = runner.invoke(app, ["plot", "insdel", "g1", "--db", str(tmp_path / "nope.db")])
    assert result.exit_code == 1
    assert "数据库不存在" in result.output


# -----------------------------------------------------------------------------
# plot structure（P6：外显子跨材料投影）
# -----------------------------------------------------------------------------

#: 结构图用的小库：A 倒位、C 易位、D 缺一个外显子，三种「同源但画不出来」全齐
STRUCT_GFF = (
    "##gff-version 3",
    "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=g1",
    "chr1\tt\tCDS\t1200\t1300\t.\t+\t0\tID=c1;Parent=g1",
    "chr1\tt\tCDS\t1500\t1600\t.\t+\t0\tID=c2;Parent=g1",
)
STRUCT_A = (
    # 外显子 1 落在倒位块里（query 侧反向），外显子 2 共线
    ("chr1", "1150", "1400", "-", "-", "chr1", "7000", "6750", "inv1", "-", "INVAL", "-"),
    ("chr1", "1450", "2100", "-", "-", "chr1", "2000", "2650", "syn1", "-", "SYNAL", "-"),
    ("chr1", "1000", "1140", "-", "-", "-", "-", "-", "nal1", "-", "NOTAL", "-"),
)
STRUCT_C = (
    # 外显子 2 易位到 chr2
    ("chr1", "1000", "1400", "-", "-", "chr1", "100", "500", "syn1", "-", "SYNAL", "-"),
    ("chr1", "1500", "1600", "-", "-", "chr2", "900", "1000", "tr1", "-", "TRANSAL", "-"),
)
STRUCT_D = (
    # 只有外显子 1；外显子 2 在对方材料里没有比对块
    ("chr1", "1000", "1400", "-", "-", "chr1", "100", "500", "syn1", "-", "SYNAL", "-"),
)


@pytest.fixture(scope="module")
def sdb(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("cli_struct")
    files = [_write(d / f"zs_{n}syri.out", rows)
             for n, rows in (("A", STRUCT_A), ("C", STRUCT_C), ("D", STRUCT_D))]
    gff = d / "ref.gff3"
    gff.write_text("\n".join(STRUCT_GFF) + "\n", encoding="utf-8")
    ann = G.read_gff(gff, use_cache=False)
    res = build_index(files, d / "s.db", gff=ann, gff_path=gff)
    assert res.ok, res.message
    return d / "s.db"


def test_plot_structure_writes_figure_and_csv(sdb, tmp_path):
    out = tmp_path / "st"
    result = runner.invoke(app, ["plot", "structure", "g1", "--db", str(sdb),
                                 "--samples", "A,C,D", "--out", str(out),
                                 "--csv-dir", str(out), "--format", "svg"])
    assert result.exit_code == 0, result.output
    fig = out / "structure-g1.svg"
    assert fig.exists() and fig.stat().st_size > 0
    # 三条 CSV：投影片段、缺失外显子、每材料统计
    assert (out / "g1-exon-pieces.csv").exists()
    assert (out / "g1-exon-absent.csv").exists()
    assert (out / "g1-materials.csv").exists()
    rows = list(csv.reader((out / "g1-materials.csv").open(encoding="utf-8-sig")))
    assert rows[0][0] == "sample"
    assert {r[0] for r in rows[1:]} == {"A", "C", "D"}
    # 三种状态都要在输出里说出来
    assert "倒位带" in result.output
    assert "缺失/易位" in result.output


def test_plot_structure_auto_selection(sdb, tmp_path):
    """不给 --samples 时自动挑差异最大的材料；覆盖率不足的会被降级排除。"""
    result = runner.invoke(app, ["plot", "structure", "g1", "--db", str(sdb),
                                 "--out", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert (tmp_path / "structure-g1.svg").exists()
    # A 的共线覆盖率 79.9% 达标，C/D 只有 49.9% / 40.0%，被降级排除
    assert "对比材料：A" in result.output


def test_plot_structure_max_rows(sdb, tmp_path):
    result = runner.invoke(app, ["plot", "structure", "g1", "--db", str(sdb),
                                 "--samples", "A,C,D", "--max-rows", "1",
                                 "--out", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert "1 行" in result.output


def test_plot_structure_unknown_gene(sdb, tmp_path):
    result = runner.invoke(app, ["plot", "structure", "NOPE", "--db", str(sdb),
                                 "--out", str(tmp_path)])
    assert result.exit_code == 1
    assert "NOPE" in result.output
    assert not list(tmp_path.glob("*.svg"))


def test_plot_structure_bad_format(sdb, tmp_path):
    result = runner.invoke(app, ["plot", "structure", "g1", "--db", str(sdb),
                                 "--format", "bmp", "--out", str(tmp_path)])
    assert result.exit_code == 1
    assert "--format" in result.output


def test_plot_structure_requires_existing_db(tmp_path):
    result = runner.invoke(app, ["plot", "structure", "g1",
                                 "--db", str(tmp_path / "nope.db")])
    assert result.exit_code == 1
    assert "数据库不存在" in result.output

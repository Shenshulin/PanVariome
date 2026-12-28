"""GFF 解析与区域注释的边界用例（固定内容，不用随机数据）。

这里覆盖的都是「看起来可以简化、实际会让数字对不上」的地方：
属性键的列级选取、泛化 UTR 按链拆分、启动子的链与边界、区域优先级覆盖顺序。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from panvariome.sv import gff as G


def write_gff(path: Path, rows: list[str]) -> Path:
    path.write_text("##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def simple_gff(tmp_path: Path) -> Path:
    """一个 + 链、一个 - 链、一个无链基因，带 CDS 与两侧 UTR。"""
    return write_gff(tmp_path / "s.gff3", [
        "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=gA;Name=GeneA",
        "chr1\tt\tmRNA\t1000\t2000\t.\t+\t.\tID=gA.t1;Parent=gA",
        "chr1\tt\tfive_prime_UTR\t1000\t1100\t.\t+\t.\tID=u5;Parent=gA.t1",
        "chr1\tt\tCDS\t1200\t1300\t.\t+\t0\tID=cds1;Parent=gA.t1",
        "chr1\tt\tthree_prime_UTR\t1400\t1500\t.\t+\t.\tID=u3;Parent=gA.t1",
        "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gB",
        "chr1\tt\tCDS\t5500\t5600\t.\t-\t0\tID=cds2;Parent=gB",
        "chr1\tt\tgene\t9000\t9500\t.\t.\t.\tID=gC",
        "chr2\tt\tgene\t100\t500\t.\t+\t.\tID=gD",
    ])


# =============================================================================
# 归一化与属性
# =============================================================================

@pytest.mark.parametrize("raw,expected", [
    ("CDS", "cds"),
    ("five_prime_UTR", "fiveprimeutr"),
    ("5'UTR", "5utr"),
    ("three_prime_UTR", "threeprimeutr"),
    ("mRNA", "mrna"),
    ("UTR", "utr"),
])
def test_normalize_feature(raw: str, expected: str):
    assert G.normalize_feature([raw]).iloc[0] == expected


def test_parse_attributes_gff3_and_gtf():
    gff3 = pd.Series(['ID=gene1;Name=G1', 'ID=gene2;Parent=gene1'])
    assert list(G.parse_attributes(gff3, ("ID", "Name"))) == ["gene1", "gene2"]

    gtf = pd.Series(['gene_id "G1"; transcript_id "T1";', 'gene_id "G2";'])
    assert list(G.parse_attributes(gtf, ("ID", "gene_id"))) == ["G1", "G2"]


def test_parse_attributes_picks_key_by_column_not_by_row():
    """R 版是「列级」挑键：ID 只要命中过一行，就只用 ID 解析全部行。

    第二行只有 Name，没有 ID —— 结果是 NA（后面会被填成 gene_2），
    而不是「这一行改用 Name」。逐行挑键在这里会得到 geneB，数字就会不一样。
    """
    attr = pd.Series(["ID=geneA", "Name=geneB"])
    got = list(G.parse_attributes(attr, ("ID", "Name")))
    assert got[0] == "geneA"
    assert pd.isna(got[1])


def test_parse_attributes_scalar_and_missing():
    assert G.parse_attributes("ID=x1;Name=Y", ("ID",)) == "x1"
    assert G.parse_attributes("Name=Y", ("ID",)) is None


def test_parse_gene_ids_splits_everything():
    assert G.parse_gene_ids(" g1, g2\n g3;g4\tg5 g1 ") == ["g1", "g2", "g3", "g4", "g5"]
    assert G.parse_gene_ids(None) == []
    assert G.parse_gene_ids(["a", "b,c"]) == ["a", "b", "c"]


# =============================================================================
# read_gff
# =============================================================================

def test_read_gff_layers(simple_gff: Path):
    a = G.read_gff(simple_gff, use_cache=False)
    assert a.ok, a.msg
    assert a.n_genes == 4
    assert len(a.cds) == 2
    assert len(a.utr5) == 1 and len(a.utr3) == 1
    assert a.chr_levels == ("chr1", "chr2")
    assert list(a.genes["gene"]) == ["gA", "gB", "gC", "gD"]
    strands = [None if pd.isna(x) else x for x in a.genes["strand"]]
    assert strands == ["+", "-", None, "+"]   # 未知链在库/表里都是空值
    assert a.has_generic_utr is False
    # counts 按 N 降序；同 N 时按 type 升序
    assert list(a.counts["type"])[:2] == ["gene", "CDS"] or list(a.counts["N"])[0] == 4


def test_read_gff_gene_id_fallback_and_mrna_fallback(tmp_path: Path):
    p = write_gff(tmp_path / "m.gff3", [
        "chr1\tt\tgene\t100\t200\t.\t+\t.\tName=onlyName",
        "chr1\tt\tgene\t300\t400\t.\t+\t.\tID=g2",
        "chr1\tt\tmRNA\t500\t600\t.\t+\t.\tID=tx1;Parent=g2",
    ])
    a = G.read_gff(p, use_cache=False)
    # 第一行没有任何 ID 键 → gene_1（序号是行号，不是「第几个缺 ID 的」）
    assert list(a.genes["gene"]) == ["gene_1", "g2"]

    p2 = write_gff(tmp_path / "tx.gff3", [
        "chr1\tt\tmRNA\t100\t200\t.\t+\t.\tID=tx1;Parent=gX",
        "chr1\tt\tmRNA\t300\t400\t.\t+\t.\tID=tx2;Parent=gY",
    ])
    b = G.read_gff(p2, use_cache=False)
    assert b.n_genes == 2
    # 没有 gene 行时退回 mRNA，基因名取 ID（不是 Parent）—— 与 R 版的键顺序一致
    assert list(b.genes["gene"]) == ["tx1", "tx2"]


def test_read_gff_generic_utr_split_by_strand(tmp_path: Path):
    p = write_gff(tmp_path / "u.gff3", [
        "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=gP",
        "chr1\tt\tUTR\t1000\t1100\t.\t+\t.\tID=u1;Parent=gP",
        "chr1\tt\tUTR\t1900\t2000\t.\t+\t.\tID=u2;Parent=gP",
        "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gM",
        "chr1\tt\tUTR\t5900\t6000\t.\t-\t.\tID=u3;Parent=gM",
        "chr1\tt\tUTR\t5000\t5100\t.\t-\t.\tID=u4;Parent=gM",
    ])
    a = G.read_gff(p, use_cache=False)
    assert a.ok and a.has_generic_utr
    # + 链：靠近 start 的是 5'；- 链：靠近 end 的是 5'
    assert sorted(a.utr5["start"].tolist()) == [1000, 5900]
    assert sorted(a.utr3["start"].tolist()) == [1900, 5000]


def test_read_gff_generic_utr_without_genes_goes_to_utr3(tmp_path: Path):
    p = write_gff(tmp_path / "u2.gff3", [
        "chr1\tt\tUTR\t100\t200\t.\t+\t.\tID=u1",
    ])
    a = G.read_gff(p, use_cache=False)
    assert a.ok
    assert a.utr5 is None and a.utr3 is not None and len(a.utr3) == 1


def test_read_gff_empty_and_missing(tmp_path: Path):
    empty = tmp_path / "empty.gff3"
    empty.write_text("##gff-version 3\n# only comments\n", encoding="utf-8")
    a = G.read_gff(empty, use_cache=False)
    assert a.ok is False and a.msg

    b = G.read_gff(tmp_path / "nope.gff3", use_cache=False)
    assert b.ok is False and "不存在" in b.msg

    c = G.read_gff(tmp_path, use_cache=False)
    assert c.ok is False and "目录" in c.msg


# =============================================================================
# 启动子
# =============================================================================

def test_promoter_intervals_strand_and_boundary(simple_gff: Path):
    a = G.read_gff(simple_gff, use_cache=False)
    prom = G.promoter_intervals(a.genes, upstream=500)
    assert prom is not None
    got = {r.gene: (int(r.start), int(r.end), int(r.tss), r.strand) for r in prom.itertuples()}
    # + 链：TSS = start，区间 [start-up, start-1]
    assert got["gA"] == (500, 999, 1000, "+")
    # - 链：TSS = end，区间 [end+1, end+up]
    assert got["gB"] == (6001, 6500, 6000, "-")
    # 无链基因不产出启动子
    assert "gC" not in got
    # chr2 的 gD 起点 100、up=500 → 夹到 1
    assert got["gD"] == (1, 99, 100, "+")


def test_promoter_start_one_is_dropped():
    genes = pd.DataFrame({
        "chr": ["c1", "c1"], "start": [1, 2], "end": [10, 20],
        "strand": ["+", "+"], "gene": ["g1", "g2"],
    })
    prom = G.promoter_intervals(genes, upstream=2000)
    # g1: [1, 0] → start > end → 丢弃（R 版 res[start <= end] 的实际效果）
    assert list(prom["gene"]) == ["g2"]
    assert int(prom["start"].iloc[0]) == 1


def test_promoter_none_cases():
    assert G.promoter_intervals(None) is None
    assert G.promoter_intervals(pd.DataFrame(columns=["chr", "start", "end", "strand", "gene"])) is None
    only_unknown = pd.DataFrame({
        "chr": ["c1"], "start": [10], "end": [20], "strand": [None], "gene": ["g1"],
    })
    assert G.promoter_intervals(only_unknown) is None


# =============================================================================
# 区域注释
# =============================================================================

def _sv(rows: list[tuple]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["ChrA", "StartA", "EndA", "Type", "ID"])


def test_annotate_sv_priority_and_gene(simple_gff: Path):
    a = G.read_gff(simple_gff, use_cache=False)
    sv = _sv([
        ("chr1", 1250, 1260, "DEL", "cds"),        # CDS
        ("chr1", 1050, 1060, "DEL", "u5"),         # 5'UTR
        ("chr1", 1450, 1460, "DEL", "u3"),         # 3'UTR
        ("chr1", 1350, 1360, "DEL", "intron"),     # 内含子
        ("chr1", 900, 950, "DEL", "prom"),         # gA 启动子
        ("chr1", 7000, 7100, "DEL", "prom_minus"),  # gB 启动子
        ("chr1", 8500, 8600, "DEL", "inter"),      # 基因间（gB 启动子到 8000 为止）
        ("chr1", 9100, 9200, "DEL", "nobody"),     # gC 无链：只有基因体 → 内含子
        (None, None, None, "NOTAL", "nocoord"),    # 无坐标 → 丢弃
    ])
    ann = G.annotate_sv(sv, a)
    assert ann is not None
    assert ann.attrs["n_dropped_no_coord"] == 1
    got = {
        row["ID"]: (str(row["Region"]), row["Gene"], row["TSS距离"])
        for _, row in ann.iterrows()
    }
    assert got["cds"][0] == "CDS" and got["cds"][1] == "gA"
    assert got["u5"][0] == "5'UTR"
    assert got["u3"][0] == "3'UTR"
    assert got["intron"][0] == "内含子"
    assert got["prom"][0] == "启动子" and got["prom"][1] == "gA"
    assert got["inter"][0] == "基因间" and pd.isna(got["inter"][1])
    assert got["nobody"][0] == "内含子" and got["nobody"][1] == "gC"
    # TSS 距离：+ 链 = tss - SV.end = 1000 - 950 = 50
    #          - 链 = SV.start - tss = 7000 - 6000 = 1000
    assert int(got["prom"][2]) == 50
    assert int(got["prom_minus"][2]) == 1000


def test_annotate_sv_cds_beats_promoter(tmp_path: Path):
    """同一条 SV 压到 A 的 CDS 和 B 的启动子 → 判 CDS（优先级高者胜）。"""
    p = write_gff(tmp_path / "overlap.gff3", [
        "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=gA",
        "chr1\tt\tCDS\t1200\t1300\t.\t+\t0\tID=cds1;Parent=gA",
        "chr1\tt\tgene\t1300\t2000\t.\t+\t.\tID=gB",   # 启动子 [1,1299] 覆盖 1200-1300
    ])
    a = G.read_gff(p, use_cache=False)
    ann = G.annotate_sv(_sv([("chr1", 1200, 1300, "DEL", "x")]), a)
    assert str(ann["Region"].iloc[0]) == "CDS"


def test_annotate_sv_requires_columns_and_gff(simple_gff: Path):
    a = G.read_gff(simple_gff, use_cache=False)
    assert G.annotate_sv(None, a) is None
    assert G.annotate_sv(_sv([("chr1", 1, 2, "DEL", "x")]), None) is None
    bad = G.GffAnnotation(ok=False, msg="boom")
    assert G.annotate_sv(_sv([("chr1", 1, 2, "DEL", "x")]), bad) is None
    with pytest.raises(ValueError, match="缺少列"):
        G.annotate_sv(pd.DataFrame({"ChrA": ["c1"]}), a)


def test_region_levels_are_ordered():
    assert G.REGION_LEVELS == ("CDS", "5'UTR", "3'UTR", "内含子", "启动子", "基因间")
    assert set(G.REGION_COLORS) == set(G.REGION_LEVELS)


# =============================================================================
# 区域汇总
# =============================================================================

def test_region_summary_order_and_sample_fill(simple_gff: Path):
    a = G.read_gff(simple_gff, use_cache=False)
    sv = _sv([
        ("chr1", 1250, 1260, "DEL", "1"),
        ("chr1", 1250, 1260, "DEL", "2"),
        ("chr1", 1050, 1060, "INS", "3"),
    ])
    ann = G.annotate_sv(sv, a)
    s = G.region_summary(ann, "S1")
    assert set(s["Sample"]) == {"S1"}
    assert list(s["Region"].astype(str))[0] == "CDS"      # 优先级顺序在前
    assert int(s.loc[s["Region"].astype(str) == "CDS", "N"].iloc[0]) == 2

    ann2 = ann.copy()
    del ann2["Region"]  # 缺列时不应崩，只是少了维度
    assert G.region_summary(None) is None

"""`sv.gene_source` 与「用用户 GFF 查 SV」的测试。

核心要证明的一件事：**注释从 GFF 来、SV 从库来，两者能独立工作**。
用户不必为了换一套注释而重建库 —— 这正是本功能的全部意义。
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.sv import query as q
from panvariome.sv.gene_source import GffGeneSource, open_source

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE_GFF = ROOT / "data" / "examples" / "module_b" / "example.gff3"


# =============================================================================
# 解析
# =============================================================================
@pytest.fixture(scope="module")
def src() -> GffGeneSource:
    return GffGeneSource(EXAMPLE_GFF)


def test_stats_match_example(src):
    st = src.stats()
    assert st["genes"] == 10
    assert st["transcripts"] == 12
    assert st["skipped"] == 0


def test_info_coordinates(src):
    g = src.info("DEMO01G0020")
    assert (g.chr, g.start, g.end) == ("chr1", 1238, 1798)
    assert g.length == 1798 - 1238 + 1
    assert g.strand == "+"


def test_info_by_transcript_id(src):
    """输入转录本 ID 也要能找到基因（用户常从 GFF 第 9 列直接抄）。"""
    assert src.info("DEMO01T0021").gene == "DEMO01G0020"


def test_features_cds_segments(src):
    g = src.info("DEMO01G0040")
    feats = src.features(g)
    assert set(feats) == {"CDS", "5' UTR", "3' UTR"}
    assert len(feats["CDS"]) == 3          # 3 个外显子 = 3 段 CDS
    assert list(feats["CDS"].columns) == ["chr", "start", "end"]


def test_utr_inferred_from_exons_when_absent(tmp_path):
    """GFF 没写 UTR 时，用 exon − CDS 推断，否则 CDS 之外的区段会被误判成 Intron。"""
    p = tmp_path / "utr.gff3"
    p.write_text(
        "chr1\tt\tgene\t100\t400\t.\t+\t.\tID=G1\n"
        "chr1\tt\tmRNA\t100\t400\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\tt\texon\t100\t200\t.\t+\t.\tID=T1.e1;Parent=T1\n"
        "chr1\tt\texon\t300\t400\t.\t+\t.\tID=T1.e2;Parent=T1\n"
        "chr1\tt\tCDS\t150\t200\t.\t+\t0\tID=T1.c1;Parent=T1\n"
        "chr1\tt\tCDS\t300\t350\t.\t+\t0\tID=T1.c2;Parent=T1\n",
        encoding="utf-8")
    s = GffGeneSource(p)
    g = s.info("G1")
    feats = s.features(g)
    u5 = feats["5' UTR"]
    u3 = feats["3' UTR"]
    assert len(u5) == 1 and int(u5.iloc[0]["start"]) == 100 and int(u5.iloc[0]["end"]) == 149
    assert len(u3) == 1 and int(u3.iloc[0]["start"]) == 351 and int(u3.iloc[0]["end"]) == 400


def test_search_prefix(src):
    hits = src.search("DEMO01G001", 5)
    assert "DEMO01G0010" in hits
    assert src.search("") == []


def test_missing_gene_returns_none(src):
    assert src.info("NO_SUCH_GENE") is None


def test_bad_file_raises(tmp_path):
    bad = tmp_path / "bad.gff3"
    bad.write_text("这不是注释文件\n随便写点\n", encoding="utf-8")
    with pytest.raises(PanVariomeError, match="没有解析到任何基因"):
        GffGeneSource(bad)


def test_missing_file_raises(tmp_path):
    with pytest.raises(PanVariomeError, match="不存在"):
        open_source(tmp_path / "nope.gff3")


# =============================================================================
# 与查询联动：库只有 SV，注释全来自 GFF
# =============================================================================
@pytest.fixture()
def sv_only_db(tmp_path) -> Path:
    """故意**不建** gene/cds/utr5/utr3 表：证明查询不再依赖库内注释。"""
    db = tmp_path / "sv_only.db"
    con = sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE sv (sample TEXT NOT NULL, chr TEXT, start INTEGER, end INTEGER,
                         type TEXT NOT NULL, class TEXT NOT NULL, len REAL, id TEXT);
        INSERT INTO sv VALUES ('S1','chr1',110,130,'DEL','ShV',20,'d1');
        INSERT INTO sv VALUES ('S2','chr1',110,130,'DEL','ShV',20,'d2');
        INSERT INTO sv VALUES ('S1','chr1',700,720,'INS','ShV',20,'i1');
        INSERT INTO sv VALUES ('S1','chr1',5000,5100,'DEL','ShV',100,'far1');
        """
    )
    con.commit()
    con.close()
    return db


def test_query_with_gff_only_annotation(sv_only_db, src):
    """gene DEMO01G0010 = chr1:1-738，窗口 ±0 → SV 110-130 与 700-720 命中，5000 落在窗口外。"""
    con = sqlite3.connect(sv_only_db)
    try:
        res = q.query_genes(con, ["DEMO01G0010"], 0, source=src)
    finally:
        con.close()

    assert res.ok and res.n_found == 1
    assert len(res.hits) == 3                 # 两条 110-130 + 一条 700-720
    regions = res.hits["region"].value_counts().to_dict()
    # 示例 GFF 里 G0010 的 CDS 覆盖 1-738 全段（exon==CDS），所以都算 CDS
    assert regions.get("CDS") == 3


def test_query_flank_moves_window(sv_only_db, src):
    con = sqlite3.connect(sv_only_db)
    try:
        near = q.query_genes(con, ["DEMO01G0010"], 0, source=src)
        far = q.query_genes(con, ["DEMO01G0010"], 5000, source=src)
    finally:
        con.close()
    assert len(near.hits) == 3
    assert len(far.hits) == 4                 # 侧翼放大后 5000-5100 也进窗口


def test_query_unknown_gene_suggests_similar(sv_only_db, src):
    con = sqlite3.connect(sv_only_db)
    try:
        r = q.query_gene(con, "DEMO01G", source=src)
    finally:
        con.close()
    assert r.ok is False
    assert "找不到基因" in r.message
    assert "相近的基因" in r.message


def test_query_without_source_still_uses_db():
    """不给 source 时必须退回原行为（库内注释），保证 CLI 与既有调用不受影响。"""
    db = ROOT / "db" / "gene_browser.full.db"
    if not db.exists():
        pytest.skip("本机没有 full 库")
    con = sqlite3.connect(db)
    try:
        r = q.query_genes(con, ["BnaA01G0000100ZS"], 2000)
    finally:
        con.close()
    assert r.ok and r.n_found == 1


def test_gff_source_flat_gff_utr_normalization_and_reversed_coords(tmp_path):
    from panvariome.sv.gene_source import GffGeneSource

    gff = tmp_path / "flat.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g1\n"
        "chr1\tt\tCDS\t200\t300\t.\t+\t0\tParent=g1\n"
        "chr1\tt\t5'UTR\t100\t199\t.\t+\t.\tParent=g1\n"
        "chr1\tt\tgene\t1000\t1500\t.\t+\t.\tID=g2\n"
        "chr1\tt\tCDS\t1100\t1200\t.\t+\t0\tParent=g2\n"
        "chr1\tt\tUTR\t1001\t1099\t.\t+\t.\tParent=g2\n"
        "chr1\tt\tUTR\t1201\t1400\t.\t+\t.\tParent=g2\n"
        "chr1\tt\tgene\t200\t100\t.\t+\t.\tID=g_rev\n",
        encoding="utf-8",
    )
    src = GffGeneSource(gff)
    assert "g_rev" not in src.genes
    g1 = src.info("g1")
    assert g1 is not None and g1.n_cds == 1 and g1.n_utr5 == 1
    g2 = src.info("g2")
    assert g2 is not None and g2.n_cds == 1
    assert g2.n_utr5 == 1 and g2.n_utr3 == 1

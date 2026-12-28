"""查询层口径（小样本库，坐标固定、手算得出）。

这里验证的是「读 R 源码才看得出来」的几条规则，任何一条改错金标准都会歪：

1. `gene_info()` 的特征计数是**完全落在基因内**，不是相交；
2. 窗口取 SV 是**相交**（`start <= win_end AND end >= win_start`），所以基因两侧
   各 2 kb 的 SV 也会进来；
3. 区域优先级：CDS > 5'UTR > 3'UTR > Intron > Flank（后覆盖前）；
4. `n_samples` 只数「这批 hits 里」有哪些样本携带同一条 SV；
5. `gene_insdel()` 固定只看 INS/DEL，重复行合并成一条并记 `n_rec`。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.database import open_db
from panvariome.sv import gff as G
from panvariome.sv import matrix as M
from panvariome.sv import query as Q
from panvariome.sv.index import build_index

#: 基因 g1 = chr1:1000-2000（+），两个 CDS + 两侧 UTR；g2 = chr2:5000-5500（-，无特征）
GFF_ROWS = (
    "##gff-version 3",
    "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=g1",
    "chr1\tt\tmRNA\t1000\t2000\t.\t+\t.\tID=g1.t1;Parent=g1",
    "chr1\tt\tfive_prime_UTR\t1000\t1100\t.\t+\t.\tID=u5;Parent=g1.t1",
    "chr1\tt\tCDS\t1200\t1300\t.\t+\t0\tID=c1;Parent=g1.t1",
    "chr1\tt\tCDS\t1500\t1600\t.\t+\t0\tID=c2;Parent=g1.t1",
    "chr1\tt\tthree_prime_UTR\t1900\t2000\t.\t+\t.\tID=u3;Parent=g1.t1",
    "chr2\tt\tgene\t5000\t5500\t.\t-\t.\tID=g2",
    "chr1\tt\tgene\t8000\t9000\t.\t+\t.\tID=g3",   # 窗口里一条 SV 都没有
)

#: 样本 A：5'UTR / CDS / 3'UTR / Flank / Intron 各一条，CDS 处再加一条完全重复行
ROWS_A = (
    ("chr1", "1000", "1010", "ACGTACGTACG", "A", "chr1", "1000", "1000", "d1", "p1", "DEL", "-"),
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1250", "d2", "p1", "DEL", "-"),
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1250", "d2", "p1", "DEL", "-"),
    ("chr1", "1590", "1590", "A", "ACGTACGTACG", "chr1", "1590", "1590", "i1", "p1", "INS", "-"),
    ("chr1", "1950", "1960", "ACGTACGTACG", "A", "chr1", "1950", "1950", "d3", "p1", "DEL", "-"),
    ("chr1", "3000", "3010", "ACGTACGTACG", "A", "chr1", "3000", "3000", "d4", "p1", "DEL", "-"),
    ("chr1", "1700", "1720", "-", "-", "chr1", "1700", "1720", "t1", "p1", "TRANS", "-"),
    ("chr2", "5000", "5010", "ACGTACGTACG", "A", "chr2", "5000", "5000", "d5", "p2", "DEL", "-"),
)

#: 样本 B：与 A 共用一条 DEL 与一条 INS；再加一条起点差 50 bp 的 DEL（容差合并的边界）
ROWS_B = (
    ("chr1", "1250", "1260", "ACGTACGTACG", "A", "chr1", "1250", "1260", "d2", "p1", "DEL", "-"),
    ("chr1", "1300", "1310", "ACGTACGTACG", "A", "chr1", "1300", "1310", "d6", "p1", "DEL", "-"),
    ("chr1", "1590", "1590", "A", "ACGTACGTACG", "chr1", "1590", "1590", "i1", "p1", "INS", "-"),
)


def _write(path: Path, rows) -> Path:
    path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def db(tmp_path_factory) -> Path:
    """两个样本 + 一份注释，用真实建库流程产出的小库。"""
    d = tmp_path_factory.mktemp("query")
    out_a = _write(d / "zs_Asyri.out", ROWS_A)
    out_b = _write(d / "zs_Bsyri.out", ROWS_B)
    gff = d / "ref.gff3"
    gff.write_text("\n".join(GFF_ROWS) + "\n", encoding="utf-8")
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([out_a, out_b], d / "q.db", gff=ann, gff_path=gff)
    assert res.ok, res.message
    return d / "q.db"


# -----------------------------------------------------------------------------
# 基因定位与信息
# -----------------------------------------------------------------------------

def test_lookup_and_info(db):
    with open_db(db) as conn:
        g = Q.lookup_gene(conn, "g1")
        assert g is not None
        assert (g.chr, g.start, g.end, g.strand) == ("chr1", 1000, 2000, "+")
        assert g.length == 1001

        info = Q.gene_info(conn, "g1")
        assert (info.n_cds, info.n_utr5, info.n_utr3) == (2, 1, 1)

        # 找不到返回 None（不抛异常），调用方据此给「找不到基因」
        assert Q.lookup_gene(conn, "nope") is None
        assert Q.gene_info(conn, "nope") is None


def test_search_gene_prefix(db):
    with open_db(db) as conn:
        assert Q.search_gene(conn, "g") == ["g1", "g2", "g3"]
        assert Q.search_gene(conn, "g2") == ["g2"]
        assert Q.search_gene(conn, "x") == []


def test_gene_features_counted_only_when_fully_inside(db):
    """特征「部分伸出基因」不计入 n_cds（R 版 count_in 用 start>= / end<=）。"""
    with open_db(db) as conn:
        conn.execute("SELECT 1")               # 只读库，下面用独立写入的临时库验证
    # 直接构造一条伸出基因的 CDS：1200-2100，只有它时 n_cds 必须为 0
    import sqlite3
    import shutil
    import tempfile

    tmp = Path(tempfile.mkdtemp()) / "edge.db"
    shutil.copy(db, tmp)
    c = sqlite3.connect(tmp)
    c.execute("DELETE FROM cds")
    c.execute("INSERT INTO cds (chr, start, end) VALUES ('chr1', 1200, 2100)")
    c.commit()
    c.close()
    with open_db(tmp) as conn:
        info = Q.gene_info(conn, "g1")
    assert info.n_cds == 0
    assert info.n_utr5 == 1                   # 这条 UTR 仍完全在基因内


# -----------------------------------------------------------------------------
# 单基因查询
# -----------------------------------------------------------------------------

def test_window_is_intersection_not_containment(db):
    """窗口 = [start-flank, end+flank]，判定是相交：基因外 1 bp 的 SV 也会命中。"""
    with open_db(db) as conn:
        r0 = Q.query_gene(conn, "g1", flank=0)
        # flank=0 时窗口就是基因体：3000-3010 在窗口外，不能被查出来
        assert r0.hits is not None
        assert "d4" not in set(r0.hits["id"])

        r2k = Q.query_gene(conn, "g1", flank=2000)
        assert "d4" in set(r2k.hits["id"])    # 3000 落在 4000 以内
        assert "d5" not in set(r2k.hits["id"])  # chr2 的 SV 不属于这个基因


def test_hits_columns_regions_and_n_samples(db):
    with open_db(db) as conn:
        r = Q.query_gene(conn, "g1", flank=2000)
    hits = r.hits
    assert list(hits.columns) == list(Q.HIT_COLUMNS)
    assert len(hits) == 10                    # A 的 7 条 chr1 + B 的 3 条

    region_of = dict(zip(hits["id"], hits["region"]))
    assert region_of["d1"] == "5' UTR"        # 1000-1010
    assert region_of["d2"] == "CDS"           # 1250-1260，与两条 CDS 中的第一条相交
    assert region_of["d6"] == "CDS"           # 1300 正好是 CDS1 的末位
    assert region_of["i1"] == "CDS"           # 1590 在 CDS2 内
    assert region_of["d3"] == "3' UTR"        # 1950-1960
    assert region_of["t1"] == "Intron"        # 1700-1720 在基因体内、不在任何特征上
    assert region_of["d4"] == "Flank"         # 3000 在窗口内但基因体外

    # 共享标注：d2 在 A（两行）与 B 各一条 -> 2 个样本；i1 同理
    n_of = hits.drop_duplicates(subset=["chr", "start", "end", "type", "len"])
    n_of = dict(zip(n_of["id"], n_of["n_samples"]))
    assert n_of["d2"] == 2
    assert n_of["i1"] == 2
    assert n_of["d1"] == 1


def test_region_summary_order_and_share(db):
    with open_db(db) as conn:
        r = Q.query_gene(conn, "g1", flank=2000)
    counts = dict(zip(r.region_summary["region"], r.region_summary["n"]))
    assert counts == {"CDS": 6, "Intron": 1, "Flank": 1, "3' UTR": 1, "5' UTR": 1}
    # 数量降序；同数按 REGION_LEVELS 优先级（CDS > 5'UTR > 3'UTR > Intron > Flank）
    assert list(r.region_summary["region"])[:2] == ["CDS", "5' UTR"]


def test_query_with_type_and_length_filters(db):
    with open_db(db) as conn:
        r = Q.query_gene(conn, "g1", flank=2000, types=["INS"])
        assert set(r.hits["type"]) == {"INS"}
        assert len(r.hits) == 2

        r_len = Q.query_gene(conn, "g1", flank=2000, len_min=11)
        assert len(r_len.hits) == 1 and r_len.hits.iloc[0]["id"] == "t1"   # TRANS 跨度 21

        r_none = Q.query_gene(conn, "g1", flank=2000, types=["SNP"])
        assert r_none.hits is None and "没有命中" in r_none.message


def test_missing_gene_and_empty_window(db):
    with open_db(db) as conn:
        bad = Q.query_gene(conn, "nope")
        assert bad.ok is False and "找不到基因" in bad.message

        empty = Q.query_gene(conn, "g3", flank=0)      # g3 窗口内没有 SV
        assert empty.ok is True and empty.hits is None


def test_query_genes_multi(db):
    with open_db(db) as conn:
        r = Q.query_genes(conn, ["g1", "nope", "g1", " g2 "], flank=2000)
    assert r.n_genes == 3            # 去重去空后：g1, nope, g2
    assert r.n_found == 2
    assert r.not_found == ["nope"]
    assert list(r.hits.columns)[0] == "Gene"
    assert set(r.hits["Gene"]) == {"g1", "g2"}
    # summary 的排序：Gene -> sample -> 数量降序 -> type
    s = r.summary
    assert list(s["Gene"].unique()) == ["g1", "g2"]     # 按输入顺序
    first = s.iloc[0]
    assert first["Gene"] == "g1"
    # 同一 (Gene, sample) 内按数量降序
    same = s[(s["Gene"] == first["Gene"]) & (s["sample"] == first["sample"])]
    assert list(same["n"]) == sorted(same["n"], reverse=True)


# -----------------------------------------------------------------------------
# 基因片段与 INS/DEL 轨道
# -----------------------------------------------------------------------------

def test_gene_segments_layers(db):
    with open_db(db) as conn:
        seg = Q.gene_segments(conn, "g1")
    assert seg is not None
    assert list(seg.columns) == ["start", "end", "kind", "Gene"]
    assert set(seg["kind"]) == {"CDS", "5' UTR", "3' UTR"}
    # 各层按 start 升序（CDS 两条 1200/1500）
    cds = seg[seg["kind"] == "CDS"]["start"].tolist()
    assert cds == [1200, 1500]


def test_gene_insdel_dedupes_and_filters(db):
    with open_db(db) as conn:
        g = Q.gene_info(conn, "g1")
        out = Q.gene_insdel(conn, [g], flank=2000, len_min=0)
    ev = out["events"]
    assert set(ev["type"]) <= {"INS", "DEL"}          # TRANS 不进轨道
    # A 里 d2 有两行完全重复 -> 合成一条，n_rec = 2
    row = ev[(ev["sample"] == "A") & (ev["start"] == 1250)].iloc[0]
    assert row["n_rec"] == 2
    # 阈值过滤：只留 >= 11 bp
    with open_db(db) as conn:
        g = Q.gene_info(conn, "g1")
        hi = Q.gene_insdel(conn, [g], flank=2000, len_min=11)
    assert hi["events"] is None or (hi["events"]["len"] >= 11).all()
    assert hi["n_all"] > 0        # 阈值把窗口清空时，额外给出「不限长度」的条数


# -----------------------------------------------------------------------------
# 矩阵（库驱动，验证样本全集与 0/1 宽表）
# -----------------------------------------------------------------------------

def test_matrix_from_db(db):
    with open_db(db) as conn:
        samples = Q.sample_names(conn)
        r = Q.query_genes(conn, ["g1"], flank=2000)
        m = M.build_presence_matrix(r.hits, 100, 100, samples)
    assert samples == ["A", "B"]
    assert m is not None
    # DEL 1000 / DEL 1250+1300 / DEL 1950 / DEL 3000 / INS 1590 / TRANS 1700 = 6 簇
    assert m.n_sv == 6
    wide = M.matrix_wide(m, merged=True)
    assert list(wide.columns) == ["Gene", "SV", "A", "B"]
    assert wide[["A", "B"]].isin([0, 1]).all().all()
    # 容差 100 时 B 的 1300 与 A 的 1250 并成一簇 -> 该行 A/B 都是 1
    merged_row = wide[wide["SV"].str.startswith("DEL 1,250")]
    assert len(merged_row) == 1
    assert merged_row[["A", "B"]].to_numpy().tolist() == [[1, 1]]

    # 容差 0 时它们是两簇，“B 单独”的那条只有 B 为 1
    m0 = M.build_presence_matrix(r.hits, 0, 0, samples)
    assert m0.n_sv == 7
    w0 = M.matrix_wide(m0, merged=True)
    assert len(w0) == 7


def test_matrix_focus_gene_falls_back(db):
    with open_db(db) as conn:
        r = Q.query_genes(conn, ["g1"], flank=2000)
        m = M.build_presence_matrix(r.hits, 100, 100, Q.sample_names(conn))
    assert M.focus_gene(m, "g1") == "g1"
    assert M.focus_gene(m, "not-in-matrix") == "g1"     # 选项缩水后退回第一个
    assert M.focus_gene(None, "x") is None

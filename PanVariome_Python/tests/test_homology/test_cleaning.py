"""Stage 1 解析与清洗的测试。

测试数据全部是**真实 GFF3 / FASTA 格式**的小样本（任务书第七节要求
「使用小型真实格式测试文件和可重复的测试结果」），并且刻意覆盖了任务书列出的
全部边界：多转录本、ID 映射、`*` 清理、内部终止符、重复 ID、空序列。

样本分两个物种风格，因为 PEP header 的惯例不同会让匹配策略走向不同分支：

* **TAIR 风格**：gene `AT1G01010` / transcript `AT1G01010.1`，PEP 用转录本 ID
* **Bna 风格**：gene `BnaC03G0029800ZS` / transcript `BnaC03T0029800ZS`，PEP 用基因 ID
"""

from __future__ import annotations

from pathlib import Path

import pytest

from panvariome.homology.cleaning import read_gff3, read_pep
from panvariome.homology.cleaning.sequence_cleaner import (
    STATUS_EMPTY, STATUS_EMPTY_AFTER, STATUS_INTERNAL, STATUS_OK,
    STATUS_TERMINAL_REMOVED, clean_sequence,
)
from panvariome.homology.cleaning.transcript_selector import (
    TIE_BREAK, build_plan, select_longest,
)


def _w(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


#: TAIR 风格的三个基因：G1 有两个转录本（长短不同），G2 有两个同长度转录本，
#: G3 只有一个转录本。坐标与 CDS 长度都取自真实注释的典型形态。
GFF_TAIR = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t100\t2000\t.\t+\t.\tID=AT1G01010\n"
    "chr1\ttest\tmRNA\t100\t2000\t.\t+\t.\tID=AT1G01010.1;Parent=AT1G01010\n"
    "chr1\ttest\texon\t100\t500\t.\t+\t.\tID=ex1;Parent=AT1G01010.1\n"
    "chr1\ttest\tCDS\t100\t500\t.\t+\t0\tID=cds1;Parent=AT1G01010.1\n"
    "chr1\ttest\texon\t1000\t1300\t.\t+\t.\tID=ex2;Parent=AT1G01010.1\n"
    "chr1\ttest\tCDS\t1000\t1300\t.\t+\t0\tID=cds2;Parent=AT1G01010.1\n"
    "chr1\ttest\tmRNA\t100\t2000\t.\t+\t.\tID=AT1G01010.2;Parent=AT1G01010\n"
    "chr1\ttest\texon\t100\t2000\t.\t+\t.\tID=ex3;Parent=AT1G01010.2\n"
    "chr1\ttest\tCDS\t100\t2000\t.\t+\t0\tID=cds3;Parent=AT1G01010.2\n"
    "chr1\ttest\tgene\t5000\t6000\t.\t-\t.\tID=AT1G01020\n"
    "chr1\ttest\tmRNA\t5000\t6000\t.\t-\t.\tID=AT1G01020.1;Parent=AT1G01020\n"
    "chr1\ttest\tCDS\t5000\t6000\t.\t-\t0\tID=cds4;Parent=AT1G01020.1\n"
    "chr1\ttest\tmRNA\t5000\t6000\t.\t-\t.\tID=AT1G01020.2;Parent=AT1G01020\n"
    "chr1\ttest\tCDS\t5000\t6000\t.\t-\t0\tID=cds5;Parent=AT1G01020.2\n"
    "chr1\ttest\tgene\t7000\t8000\t.\t+\t.\tID=AT1G01030\n"
    "chr1\ttest\tmRNA\t7000\t8000\t.\t+\t.\tID=AT1G01030.1;Parent=AT1G01030\n"
    "chr1\ttest\tCDS\t7000\t8000\t.\t+\t0\tID=cds6;Parent=AT1G01030.1\n"
)

#: PEP：转录本 ID 直接出现在 header 上。
#: AT1G01010.2 比 .1 长（G1 应选 .2）；AT1G01020.1 与 .2 等长（并列）；
#: AT1G01030.1 带末端 `*`。
PEP_TAIR = (
    ">AT1G01010.1 desc one\nMKAVLGGHHI\n"
    ">AT1G01010.2 desc two\nMKAVLGGHHIMKAVLGGHHIWWW\n"
    ">AT1G01020.1\nMKAVLGGHHI\n"
    ">AT1G01020.2\nMKAVLGGHHV\n"
    ">AT1G01030.1\nMKAVLGGHHI*\n"
)

#: Bna 风格：gene `BnaC03G0029800ZS` / transcript `BnaC03T0029800ZS`，
#: PEP header 用的是**基因** ID —— 匹配模式会走到 `gene`。
GFF_BNA = (
    "##gff-version 3\n"
    "chrC03\tEVM\tgene\t100\t3000\t.\t-\t.\tID=BnaC03G0029800ZS;Name=BnaC03G0029800ZS\n"
    "chrC03\tEVM\tmRNA\t100\t3000\t.\t-\t.\tID=BnaC03T0029800ZS;Parent=BnaC03G0029800ZS\n"
    "chrC03\tEVM\tCDS\t100\t300\t.\t-\t0\tID=cds.a;Parent=BnaC03T0029800ZS\n"
    "chrC03\tEVM\tCDS\t1000\t1200\t.\t-\t0\tID=cds.b;Parent=BnaC03T0029800ZS\n"
    "chrC03\tEVM\tgene\t5000\t6000\t.\t+\t.\tID=BnaC03G0009600ZS\n"
    "chrC03\tEVM\tmRNA\t5000\t6000\t.\t+\t.\tID=BnaC03T0009600ZS;Parent=BnaC03G0009600ZS\n"
    "chrC03\tEVM\tCDS\t5000\t6000\t.\t+\t0\tID=cds.c;Parent=BnaC03T0009600ZS\n"
)

PEP_BNA = (
    ">BnaC03G0029800ZS\nMKAVLGGHHIMKAVLGGHHI\n"
    ">BnaC03G0009600ZS\nMKAVLGGHHIWWWQQQ\n"
)


# =============================================================================
# GFF3 解析
# =============================================================================


def test_gff_parses_gene_transcript_cds_hierarchy(tmp_path):
    idx = read_gff3(_w(tmp_path, "a.gff3", GFF_TAIR))
    assert idx.n_genes == 3
    assert idx.n_transcripts == 5
    assert idx.feature_counts["gene"] == 3
    assert idx.feature_counts["mrna"] == 5
    assert idx.feature_counts["cds"] == 6

    g1 = idx.genes["AT1G01010"]
    assert g1.chr == "chr1" and g1.strand == "+"
    assert g1.n_transcripts == 2
    tx = g1.transcripts["AT1G01010.1"]
    assert tx.n_cds == 2 and tx.cds_len == 401 + 301
    assert tx.n_exon == 2


def test_gff_strand_only_accepts_plus_minus(tmp_path):
    text = (
        "chr1\tt\tgene\t1\t9\t.\t?\t.\tID=g1\n"
        "chr1\tt\tmRNA\t1\t9\t.\t.\t.\tID=t1;Parent=g1\n"
        "chr1\tt\tCDS\t1\t9\t.\t.\t0\tID=c1;Parent=t1\n"
    )
    idx = read_gff3(_w(tmp_path, "s.gff3", text))
    assert idx.genes["g1"].strand is None
    assert idx.genes["g1"].transcripts["t1"].strand is None


def test_gff_cds_before_mrna_is_order_independent(tmp_path):
    """CDS 行出现在 mRNA 之前，长度仍要算对（单遍扫描 + 后置回填的意义）。"""
    text = (
        "chr1\tt\tCDS\t100\t300\t.\t+\t0\tID=c1;Parent=t1\n"
        "chr1\tt\tmRNA\t100\t300\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tt\tgene\t100\t300\t.\t+\t.\tID=g1\n"
    )
    idx = read_gff3(_w(tmp_path, "o.gff3", text))
    tx = idx.genes["g1"].transcripts["t1"]
    assert tx.n_cds == 1
    assert tx.cds_len == 201


def test_gff_reports_orphan_transcript_without_dropping(tmp_path):
    """Parent 指向不存在的 gene：建占位基因 + 告警，不丢转录本。"""
    text = (
        "chr1\tt\tmRNA\t1\t100\t.\t+\t.\tID=t9;Parent=G_MISSING\n"
        "chr1\tt\tCDS\t1\t100\t.\t+\t0\tID=c9;Parent=t9\n"
    )
    idx = read_gff3(_w(tmp_path, "orphan.gff3", text))
    assert "G_MISSING" in idx.genes
    assert idx.genes["G_MISSING"].transcripts["t9"].cds_len == 100
    assert idx.issues.get("orphan_transcript") is not None


def test_gff_reports_duplicate_gene_id_and_merges_span(tmp_path):
    text = (
        "chr1\tt\tgene\t100\t200\t.\t+\t.\tID=g1\n"
        "chr1\tt\tgene\t150\t900\t.\t+\t.\tID=g1\n"
        "chr1\tt\tmRNA\t100\t900\t.\t+\t.\tID=t1;Parent=g1\n"
    )
    idx = read_gff3(_w(tmp_path, "dup.gff3", text))
    assert idx.n_genes == 1
    assert (idx.genes["g1"].start, idx.genes["g1"].end) == (100, 900)
    assert idx.issues.get("duplicate_gene_id").count == 1


def test_gff_bad_coordinate_is_reported_not_crashed(tmp_path):
    text = (
        "chr1\tt\tgene\tABC\t200\t.\t+\t.\tID=g1\n"
        "chr1\tt\tgene\t900\t100\t.\t+\t.\tID=g2\n"
        "chr1\tt\tgene\t100\t200\t.\t+\t.\tID=g3\n"
    )
    idx = read_gff3(_w(tmp_path, "bad.gff3", text))
    assert idx.n_genes == 1 and "g3" in idx.genes
    assert idx.issues.get("bad_coordinate").count == 2


def test_gff_transcript_without_cds_is_flagged(tmp_path):
    text = (
        "chr1\tt\tgene\t1\t100\t.\t+\t.\tID=g1\n"
        "chr1\tt\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
    )
    idx = read_gff3(_w(tmp_path, "nocds.gff3", text))
    assert idx.issues.get("transcript_no_cds") is not None


def test_gff_gtf_style_attributes_are_parsed(tmp_path):
    text = (
        'chr1\tt\tgene\t1\t100\t.\t+\t.\tgene_id "g1";\n'
        'chr1\tt\ttranscript\t1\t100\t.\t+\t.\ttranscript_id "t1"; gene_id "g1";\n'
        'chr1\tt\tCDS\t1\t99\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
    )
    idx = read_gff3(_w(tmp_path, "a.gtf", text))
    assert idx.fmt == "gtf"
    assert idx.genes["g1"].transcripts["t1"].cds_len == 99


def test_gff_missing_file_does_not_raise(tmp_path):
    idx = read_gff3(tmp_path / "nope.gff3")
    assert idx.n_genes == 0
    assert idx.issues.get("file_missing") is not None


# =============================================================================
# PEP 解析
# =============================================================================


def test_pep_keeps_full_header_and_counts_stops(tmp_path):
    pf, st = read_pep(_w(tmp_path, "a.pep", PEP_TAIR))
    assert st.n_records == 5
    rec = pf.by_id()["AT1G01030.1"]
    assert rec.seq == "MKAVLGGHHI*"
    assert rec.n_terminal_stop == 1 and rec.n_internal_stop == 0
    assert rec.length_no_stop == 10
    assert pf.records[0].description == "desc one"


def test_pep_internal_stop_counted_separately(tmp_path):
    text = ">p1\nMKAV*LGGHHI**\n"
    pf, st = read_pep(_w(tmp_path, "i.pep", text))
    rec = pf.records[0]
    assert rec.n_internal_stop == 1
    assert rec.n_terminal_stop == 2
    assert rec.has_internal_stop
    assert st.n_internal_stop == 1
    assert "p1" in st.internal_stop_ids
    assert pf.issues.get("internal_stop") is not None


def test_pep_duplicate_ids_are_counted_and_kept(tmp_path):
    text = ">p1\nMKAV\n>p1\nGGHH\n>p2\nWWW\n"
    pf, st = read_pep(_w(tmp_path, "d.pep", text))
    assert st.n_dup_ids == 1
    assert len(pf) == 3, "重复 ID 不合并"
    assert pf.duplicates() == {"p1": 2}
    assert pf.by_id()["p1"].seq == "MKAV", "取第一个"


def test_pep_empty_sequence_is_flagged(tmp_path):
    text = ">p1\n>p2\nMKAV\n"
    pf, st = read_pep(_w(tmp_path, "e.pep", text))
    assert st.n_empty == 1
    assert pf.by_id()["p1"].seq == ""
    assert pf.issues.get("empty_seq") is not None


def test_pep_bad_chars_reported(tmp_path):
    text = ">p1\nMKAV123!\n"
    _pf, st = read_pep(_w(tmp_path, "b.pep", text))
    assert st.n_bad_chars == 4
    assert st.bad_char_counts == {"1": 1, "2": 1, "3": 1, "!": 1}


def test_pep_multiline_and_whitespace(tmp_path):
    text = ">p1\nMKAV\n GGHH \nIWWW\n"
    pf, _st = read_pep(_w(tmp_path, "m.pep", text))
    assert pf.records[0].seq == "MKAVGGHHIWWW"


# =============================================================================
# 序列清洗
# =============================================================================


def test_clean_strips_terminal_stop():
    r = clean_sequence("MKAV*")
    assert r.seq == "MKAV"
    assert r.status == STATUS_TERMINAL_REMOVED
    assert r.usable


def test_clean_keeps_internal_stop_and_marks_abnormal():
    """内部 `*` 不得被清掉当正常蛋白 —— 序列原样保留，状态标异常。"""
    r = clean_sequence("MK*AV")
    assert r.seq == "MK*AV", "内部 * 不删除"
    assert r.status == STATUS_INTERNAL
    assert not r.usable


def test_clean_all_stop_is_empty_after_clean():
    assert clean_sequence("***").status == STATUS_EMPTY_AFTER
    assert clean_sequence("").status == STATUS_EMPTY


def test_clean_ok_when_no_stop():
    r = clean_sequence("MKAV")
    assert r.status == STATUS_OK and r.n_terminal == 0


def test_clean_reports_unusual_chars_without_changing_them():
    """`X`/`Z` 是模糊码（合法），不是非法字符 —— 两者分开报，都不替换。"""
    r = clean_sequence("MKAVXZ")
    assert r.seq == "MKAVXZ", "模糊码不替换"
    assert r.ambiguous == "XZ"
    assert r.unusual == ""


def test_clean_separates_illegal_chars_from_ambiguous_codes():
    r = clean_sequence("MKAV1X")
    assert r.unusual == "1"
    assert r.ambiguous == "X"


# =============================================================================
# 最长转录本筛选
# =============================================================================


def test_select_picks_longest_transcript(tmp_path):
    idx = read_gff3(_w(tmp_path, "a.gff3", GFF_TAIR))
    pf, _ = read_pep(_w(tmp_path, "a.pep", PEP_TAIR))
    res = select_longest(idx, pf)
    assert res.plan.mode == "transcript"
    by = res.by_gene()
    assert by["AT1G01010"].transcript_id == "AT1G01010.2", "23 aa 比 10 aa 长"
    assert by["AT1G01010"].length == 23
    reasons = {(r[1], r[4]) for r in res.removed}
    assert ("AT1G01010.1", "shorter_than_longest") in reasons


def test_select_tie_is_broken_deterministically_by_id(tmp_path):
    """同长度必须给出确定性结果，并记录在案。"""
    idx = read_gff3(_w(tmp_path, "a.gff3", GFF_TAIR))
    pf, _ = read_pep(_w(tmp_path, "a.pep", PEP_TAIR))
    res = select_longest(idx, pf)
    sel = res.by_gene()["AT1G01020"]
    assert sel.tie_broken
    assert sel.transcript_id == "AT1G01020.1", "码位序 .1 < .2"
    assert sel.tie_ids == ["AT1G01020.1", "AT1G01020.2"]
    assert res.issues.get("tie_broken") is not None
    assert TIE_BREAK == "codepoint-ascending"


def test_select_does_not_use_fasta_order(tmp_path):
    """把 FASTA 记录顺序颠倒，选中结果必须完全不变。"""
    idx = read_gff3(_w(tmp_path, "a.gff3", GFF_TAIR))
    pf1, _ = read_pep(_w(tmp_path, "a.pep", PEP_TAIR))
    lines = PEP_TAIR.strip().split("\n")
    pairs = [lines[i:i + 2] for i in range(0, len(lines), 2)]
    reversed_pep = "\n".join(sum(reversed(pairs), []))
    pf2, _ = read_pep(_w(tmp_path, "b.pep", reversed_pep))

    r1 = {s.gene_id: s.transcript_id for s in select_longest(idx, pf1)}
    r2 = {s.gene_id: s.transcript_id for s in select_longest(idx, pf2)}
    assert r1 == r2


def test_select_gene_mode_when_pep_uses_gene_ids(tmp_path):
    idx = read_gff3(_w(tmp_path, "b.gff3", GFF_BNA))
    pf, _ = read_pep(_w(tmp_path, "b.pep", PEP_BNA))
    plan = build_plan(idx, pf)
    assert plan.mode == "gene"
    assert plan.n_matched == 2

    res = select_longest(idx, pf, plan)
    by = res.by_gene()
    assert by["BnaC03G0029800ZS"].transcript_id == "BnaC03T0029800ZS"
    assert by["BnaC03G0029800ZS"].length == 20


def test_select_gene_prefix_mode(tmp_path):
    """PEP 用 `AT1G01010.1`，但 GFF 里 mRNA 只有 `AT1G01010`（无后缀）。"""
    gff = (
        "chr1\tt\tgene\t1\t900\t.\t+\t.\tID=AT1G01010\n"
        "chr1\tt\tmRNA\t1\t900\t.\t+\t.\tID=AT1G01010;Parent=AT1G01010\n"
        "chr1\tt\tCDS\t1\t900\t.\t+\t0\tID=c;Parent=AT1G01010\n"
    )
    pep = ">AT1G01010.1\nMKAVLGGHHI\n"
    idx = read_gff3(_w(tmp_path, "p.gff3", gff))
    pf, _ = read_pep(_w(tmp_path, "p.pep", pep))
    plan = build_plan(idx, pf)
    assert plan.mode == "gene_prefix"
    res = select_longest(idx, pf, plan)
    assert res.selections[0].gene_id == "AT1G01010"


def test_select_reports_unmapped_proteins(tmp_path):
    idx = read_gff3(_w(tmp_path, "b.gff3", GFF_BNA))
    pf, _ = read_pep(_w(tmp_path, "x.pep",
                           PEP_BNA + ">UNKNOWN_1\nMKAV\n"))
    res = select_longest(idx, pf)
    assert ("UNKNOWN_1", "not_in_gff") in res.unmapped_proteins
    assert res.issues.get("unmapped_protein") is not None


def test_select_all_id_mismatch_yields_warning_not_silence(tmp_path):
    idx = read_gff3(_w(tmp_path, "b.gff3", GFF_BNA))
    pf, _ = read_pep(_w(tmp_path, "y.pep", ">zzz1\nMKAV\n>zzz2\nWWWW\n"))
    res = select_longest(idx, pf)
    assert res.plan.mode == "none"
    assert len(res.selections) == 0
    assert len(res.unmapped_proteins) == 2
    assert res.issues.get("id_mismatch") is not None


def test_select_gene_without_protein_is_listed(tmp_path):
    idx = read_gff3(_w(tmp_path, "a.gff3", GFF_TAIR))
    # 只给两个基因的蛋白，第三个基因缺
    pep = (">AT1G01010.1\nMKAV\n>AT1G01010.2\nMKAVWW\n"
           ">AT1G01020.1\nMKAV\n>AT1G01020.2\nMKAV\n")
    pf, _ = read_pep(_w(tmp_path, "m.pep", pep))
    res = select_longest(idx, pf)
    assert res.genes_without_protein == ["AT1G01030"]
    assert res.issues.get("gene_without_protein") is not None

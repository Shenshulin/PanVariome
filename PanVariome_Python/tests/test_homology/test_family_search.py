"""B1 家族检索的**判定层**单元测试：阈值、去重、排名、统一字段、汇总。

这里不跑 BLAST。理由与已删除的旧 RBH 测试一致：判定规则与外部工具无关，
混在一起会让「BLAST 没跑通」和「规则写错了」两类失败长得一样。真实二进制
的端到端测试在 `test_family_sequence_cli.py`。

重点锁住的三件事
----------------
1. **列名与列序严格等于任务书第五节**（下游按位置拼接，改名就崩）；
2. **Strict RBH 分类**：先取反向原始最佳，再判质量，逐条正向关系独立分类；
3. **缺失不编造**：映射表没有的蛋白，`Gene_ID` / `Transcript_ID` 是空串，
   不是 `Protein_ID` 的回填。
"""

from __future__ import annotations

import random
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.family import sequence_search as S
from panvariome.homology.reporting import family_report as RF
from panvariome.integrations.blast import BLAST_COLS


def mk(rows: list[tuple]) -> pd.DataFrame:
    """构造 `-outfmt 6` 同构的表（10 列，数值列转 float）。"""
    df = pd.DataFrame(rows, columns=list(BLAST_COLS))
    for c in ("pident", "length", "qlen", "slen", "qcovs", "qcovhsp",
              "evalue", "bitscore"):
        df[c] = pd.to_numeric(df[c])
    return df


def row(ref: str, prot: str, *, pident: float = 90.0, length: int = 100,
        qlen: int = 100, slen: int = 100, qcovs: float = 100.0,
        evalue: float = 1e-50, bitscore: float = 400.0) -> tuple:
    return (ref, prot, pident, length, qlen, slen, qcovs, qcovs, evalue, bitscore)


# =============================================================================
# 统一字段（任务书第五节）
# =============================================================================


def test_unified_columns_match_taskbook():
    """列名与列序是硬约束：下游按位置消费，改名/换序都会静默错位。"""
    assert S.UNIFIED_COLUMNS == (
        "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
        "Method", "Identity", "Alignment_Length", "Query_Coverage",
        "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
    )
    out = S.empty_members()
    assert list(out.columns) == list(S.UNIFIED_COLUMNS + S.EXTRA_COLUMNS)
    assert out.shape[0] == 0


def test_b1_method_is_distinct_from_b2():
    """B1/B2 不共用 Method 值。"""
    assert S.METHOD == "blastp_family"
    from panvariome.homology.family.pfam_search import METHOD as PFAM_METHOD
    assert PFAM_METHOD != S.METHOD


def test_all_members_are_candidate():
    """B1 不分级：没有 RBH 就没有「确认」这一等，全部是候选。"""
    assert S.HOMOLOGY_CLASS == "candidate"
    df = mk([row("r1", "g1"), row("r1", "g2")])
    out = S.to_unified(df, species="sp1")
    assert set(out["Homology_Class"]) == {"candidate"}
    assert set(out["Method"]) == {S.METHOD}


# =============================================================================
# 阈值
# =============================================================================


def test_all_thresholds_zero_means_disabled():
    p = S.FamilySearchParams(
        evalue=0.0, min_identity=0.0, min_qcov=0.0, min_scov=0.0)
    df = mk([row("r1", "g1", pident=10.0, qcovs=5.0, evalue=1e-3)])
    kept, n = S.apply_thresholds(df, p)
    assert n == 0 and len(kept) == 1


def test_b1_default_params_are_five_new_values():
    p = S.FamilySearchParams()
    assert p.evalue == 1e-10
    assert p.max_target_seqs == 10
    assert p.min_identity == 50.0
    assert p.min_qcov == 50.0
    assert p.min_scov == 50.0


def test_b1_reverse_default_params_match_forward_except_retained_one():
    forward = S.FamilySearchParams()
    reverse = S.ReverseSearchParams()
    assert reverse.evalue == forward.evalue == 1e-10
    assert reverse.min_identity == forward.min_identity == 50.0
    assert reverse.min_qcov == forward.min_qcov == 50.0
    assert reverse.min_scov == forward.min_scov == 50.0
    assert reverse.max_target_seqs == 1
    assert reverse.as_dict() == {
        "reverse_evalue": 1e-10,
        "reverse_max_target_seqs": 1,
        "reverse_min_identity": 50.0,
        "reverse_min_qcov": 50.0,
        "reverse_min_scov": 50.0,
    }


def test_limit_retained_hits_keeps_top_n_by_bitscore():
    df = mk([
        row("r1", "g1", bitscore=100.0),
        row("r1", "g2", bitscore=500.0),
        row("r1", "g3", bitscore=300.0),
        row("r1", "g4", bitscore=200.0),
    ])
    out, n = S.limit_retained_hits(df, 2)
    assert n == 2
    assert out["sseqid"].tolist() == ["g2", "g3"]


def test_limit_retained_hits_keeps_all_when_fewer_than_n():
    df = mk([row("r1", "g1", bitscore=100.0), row("r1", "g2", bitscore=200.0)])
    out, n = S.limit_retained_hits(df, 10)
    assert n == 0 and len(out) == 2


def test_limit_retained_hits_is_per_query_and_tie_breaks():
    df = mk([
        row("r1", "gA", bitscore=500.0, evalue=1e-40),
        row("r1", "gB", bitscore=500.0, evalue=1e-40),
        row("r1", "gC", bitscore=400.0),
        row("r2", "gX", bitscore=900.0),
        row("r2", "gY", bitscore=800.0),
    ])
    out, n = S.limit_retained_hits(df, 1)
    assert n == 3
    assert set(out["sseqid"]) == {"gA", "gX"}
    out2, _ = S.limit_retained_hits(df, 2)
    r1 = out2.loc[out2["qseqid"] == "r1"]
    assert r1["sseqid"].tolist() == ["gA", "gB"]  # 同分按 sseqid 码位序


def test_limit_retained_hits_zero_or_negative_means_unlimited():
    df = mk([row("r1", f"g{i}", bitscore=100.0 - i) for i in range(5)])
    out, n = S.limit_retained_hits(df, 0)
    assert n == 0 and len(out) == 5
    out2, n2 = S.limit_retained_hits(df, -1)
    assert n2 == 0 and len(out2) == 5


def test_four_condition_filter_then_top_n_lets_lower_score_pass():
    # 高 bitscore 的 g1 不满足 identity，被四条件过滤后，g3 应进入前 N
    p = S.FamilySearchParams(
        evalue=1e-10, min_identity=50.0, min_qcov=50.0, min_scov=50.0,
        max_target_seqs=1)
    df = mk([
        row("r1", "g1", pident=30.0, bitscore=900.0),
        row("r1", "g2", pident=90.0, bitscore=500.0),
        row("r1", "g3", pident=90.0, bitscore=400.0),
    ])
    filtered, n_filtered = S.apply_thresholds(df, p)
    assert n_filtered == 1
    kept, n_limited = S.limit_retained_hits(filtered, p.max_target_seqs)
    assert n_limited == 1
    assert kept["sseqid"].tolist() == ["g2"]


def test_min_identity_filters():
    p = S.FamilySearchParams(min_identity=80.0)
    df = mk([row("r1", "g1", pident=99.0), row("r1", "g2", pident=50.0)])
    kept, n = S.apply_thresholds(df, p)
    assert n == 1
    assert kept["sseqid"].tolist() == ["g1"]


def test_min_qcov_filters():
    p = S.FamilySearchParams(min_qcov=60.0)
    df = mk([row("r1", "g1", qcovs=90.0), row("r1", "g2", qcovs=30.0)])
    kept, n = S.apply_thresholds(df, p)
    assert n == 1
    assert kept["sseqid"].tolist() == ["g1"]


def test_min_scov_filters():
    """Subject_Coverage = length / slen × 100。"""
    p = S.FamilySearchParams(min_scov=50.0)
    df = mk([
        row("r1", "g1", length=100, slen=100),   # 100%
        row("r1", "g2", length=40, slen=100),    # 40%  → 筛掉
    ])
    kept, n = S.apply_thresholds(df, p)
    assert n == 1
    assert kept["sseqid"].tolist() == ["g1"]


def test_evalue_rechecked_at_apply_layer():
    """BLAST 已按 -evalue 过滤，这里再校一遍是幂等的（防 max_hsps>1 时的漏网）。"""
    p = S.FamilySearchParams(evalue=1e-10)
    df = mk([row("r1", "g1", evalue=1e-50), row("r1", "g2", evalue=1e-3)])
    kept, n = S.apply_thresholds(df, p)
    assert n == 1


def test_nan_numeric_hits_are_dropped():
    """无法验证的命中不能当合格 —— 不能静默通过。"""
    p = S.FamilySearchParams()
    df = mk([row("r1", "g1")])
    df.loc[0, "evalue"] = float("nan")
    kept, n = S.apply_thresholds(df, p)
    assert n == 1 and len(kept) == 0


def test_scov_nan_when_subject_length_zero():
    df = mk([row("r1", "g1", length=50, slen=0)])
    cov = S._scov(df)
    assert pd.isna(cov.iat[0]), "slen 为 0 时应给 NaN，不能编造 100 或 inf"


# =============================================================================
# 去重与排名
# =============================================================================


def test_dedup_keeps_best_hsp_per_pair():
    df = mk([
        row("r1", "g1", bitscore=300.0),
        row("r1", "g1", bitscore=500.0),
        row("r1", "g2", bitscore=200.0),
    ])
    out, n = S.dedup_pairs(df)
    assert n == 1
    assert len(out) == 2
    got = out.loc[out["sseqid"] == "g1", "bitscore"].iat[0]
    assert got == 500.0


def test_rank_is_one_based_per_reference():
    df = mk([
        row("r1", "g1", bitscore=100.0),
        row("r1", "g2", bitscore=500.0),
        row("r2", "g3", bitscore=200.0),
    ])
    out = S.to_unified(df, species="sp1")
    got = dict(zip(out["Protein_ID"], out["Reference_Rank"]))
    assert got == {"g2": 1, "g1": 2, "g3": 1}


def test_rank_independent_of_input_row_order():
    """同一份数据打乱输入 5 次，排名必须逐字相同。

    BLAST 对同分命中的输出顺序受线程数影响。若排名依赖「先出现的先排」，
    同一份数据在两台机器上会给不同的 Reference_Rank。
    """
    rows = [
        row("r1", "g1", bitscore=500.0, evalue=1e-40),
        row("r1", "g2", bitscore=500.0, evalue=1e-40),
        row("r1", "g3", bitscore=500.0, evalue=1e-40),
        row("r1", "g4", bitscore=300.0, evalue=1e-20),
    ]
    baseline = S.to_unified(mk(rows), species="sp1")
    want = baseline[["Protein_ID", "Reference_Rank"]].to_records(index=False).tolist()

    rng = random.Random(20261119)
    for _ in range(5):
        shuffled = rows[:]
        rng.shuffle(shuffled)
        got_df = S.to_unified(mk(shuffled), species="sp1")
        got = got_df[["Protein_ID", "Reference_Rank"]].to_records(index=False).tolist()
        assert got == want


def test_rank_tie_break_by_protein_id():
    """完全同分时按 Protein_ID 码位序 —— 确定性，不靠输入顺序。"""
    df = mk([
        row("r1", "gB", bitscore=500.0, evalue=1e-40),
        row("r1", "gA", bitscore=500.0, evalue=1e-40),
    ])
    out = S.to_unified(df, species="sp1")
    got = dict(zip(out["Protein_ID"], out["Reference_Rank"]))
    assert got == {"gA": 1, "gB": 2}


def test_rank_does_not_drop_paralogs():
    """排名只是标注，**不筛任何行**（任务书 B1：保留全部候选）。"""
    df = mk([row("r1", f"g{i}", bitscore=500.0 - i) for i in range(6)])
    out = S.to_unified(df, species="sp1")
    assert len(out) == 6
    assert sorted(out["Reference_Rank"]) == [1, 2, 3, 4, 5, 6]


# =============================================================================
# 家族级反向验证
# =============================================================================


def test_best_reference_per_gene_tie_break():
    """同分先看 evalue，再看参考 ID 码位序，不靠 BLAST 输出顺序。"""
    rev = mk([
        row("g1", "rB", bitscore=500.0, evalue=1e-40),
        row("g1", "rA", bitscore=500.0, evalue=1e-40),
    ])
    assert S.best_reference_per_gene(rev) == {"g1": "rA"}
    rev = mk([
        row("g1", "rB", bitscore=500.0, evalue=1e-50),
        row("g1", "rA", bitscore=500.0, evalue=1e-40),
    ])
    assert S.best_reference_per_gene(rev) == {"g1": "rB"}


def test_reverse_validation_keeps_all_hits_of_validated_gene():
    """家族级口径：反向最佳是同家族另一成员也算通过，不要求等于正向参考。"""
    fwd = mk([
        row("r1", "g1", bitscore=300.0),
        row("r2", "g1", bitscore=200.0),
        row("r1", "g2", bitscore=100.0),
    ])
    rev = mk([
        row("g1", "r2", bitscore=500.0),
        row("g2", "outside", bitscore=500.0),
    ])
    out, stats, best = S.reverse_validated_forward(
        fwd, rev, ["r1", "r2"], S.FamilySearchParams())
    assert set(out["sseqid"]) == {"g1"}
    assert best["g1"] == "r2"
    assert stats["n_candidates"] == 2
    assert stats["n_reverse_valid"] == 1
    assert stats["n_removed_by_reverse"] == 1


def test_reverse_validation_applies_same_thresholds():
    """反向命中也必须过阈值，不能靠一个低质量反向 hit 保留候选。"""
    fwd = mk([row("r1", "g1")])
    rev = mk([row("g1", "r1", pident=40.0)])
    out, stats, _ = S.reverse_validated_forward(
        fwd, rev, ["r1"], S.FamilySearchParams(min_identity=80.0))
    assert len(out) == 0
    assert stats["n_reverse_filtered"] == 1
    assert stats["n_removed_by_reverse"] == 1


# =============================================================================
# 映射表
# =============================================================================


def test_mapping_fills_gene_and_transcript():
    df = mk([row("r1", "protA")])
    out = S.to_unified(df, species="sp1",
                       mapping={"protA": ("geneA", "txA")})
    r = out.iloc[0]
    assert r["Protein_ID"] == "protA"
    assert r["Gene_ID"] == "geneA"
    assert r["Transcript_ID"] == "txA"


def test_mapping_missing_leaves_empty_not_guessed():
    """任务书第五节：缺失字段允许为空，但不能编造。"""
    df = mk([row("r1", "unknownProt")])
    out = S.to_unified(df, species="sp1", mapping={"other": ("g", "t")})
    r = out.iloc[0]
    assert r["Gene_ID"] == ""
    assert r["Transcript_ID"] == ""
    assert r["Protein_ID"] == "unknownProt"


def test_load_mapping_reads_clean_output(tmp_path: Path):
    p = tmp_path / "mapping.tsv"
    p.write_text(
        "Species\tGene_ID\tTranscript_ID\tProtein_ID\tNotes\n"
        "Sp\tg1\tt1\tp1\t\n"
        "Sp\tg2\tt2\tp2\t\n", encoding="utf-8")
    m = S.load_mapping(p)
    assert m["p1"] == ("g1", "t1")
    assert m["p2"] == ("g2", "t2")


def test_load_mapping_rejects_missing_columns(tmp_path: Path):
    """猜列名就是静默匹配的另一种形式 —— 直接报错。"""
    p = tmp_path / "bad.tsv"
    p.write_text("Species\tID\nSp\tx\n", encoding="utf-8")
    with pytest.raises(PanVariomeError, match="缺少列"):
        S.load_mapping(p)


def test_load_mapping_keeps_first_on_duplicate(tmp_path: Path):
    p = tmp_path / "dup.tsv"
    p.write_text(
        "Species\tGene_ID\tTranscript_ID\tProtein_ID\n"
        "Sp\tg1\tt1\tp\n"
        "Sp\tg9\tt9\tp\n", encoding="utf-8")
    assert S.load_mapping(p)["p"] == ("g1", "t1")


def test_load_mapping_missing_file(tmp_path: Path):
    with pytest.raises(PanVariomeError, match="映射表不存在"):
        S.load_mapping(tmp_path / "nope.tsv")


# =============================================================================
# 汇总
# =============================================================================


def _fam_members(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    for c in S.UNIFIED_COLUMNS + S.EXTRA_COLUMNS:
        if c not in df:
            df[c] = ""
    return df


def _stat(rows: list[dict], **kwargs) -> dict:
    out = S.build_family_summary(_fam_members(rows), ref_total=2, **kwargs)
    return out.iloc[0].to_dict() if len(out) else {}


def test_summary_counts_per_species():
    df = pd.concat([
        mk([row("r1", "a"), row("r1", "b"), row("r2", "a")]),
        mk([row("r1", "c")]),
    ], ignore_index=True)
    members = S.to_unified(df, species="sp1")
    members.loc[members["Protein_ID"] == "c", "Species"] = "sp2"

    summ = S.build_summary(members, ref_total=2, family_name="MYB")
    row1 = summ.set_index("Species").loc["sp1"]
    assert list(summ.columns) == list(S.FAMILY_SUMMARY_COLUMNS)
    assert row1["N_Members"] == 3
    assert row1["N_Unique_Proteins"] == 2      # a 被两个参考命中，只算一个蛋白
    assert row1["N_Reference_Hit"] == 2
    assert row1["N_Reference_Total"] == 2
    assert row1["Family"] == "MYB"


def test_summary_empty_is_still_typed():
    summ = S.build_summary(S.empty_members(), ref_total=3)
    assert len(summ) == 0
    assert list(summ.columns) == list(S.FAMILY_SUMMARY_COLUMNS)


def test_summary_one_strict_rbh_relation():
    st = _stat([{
        "Species": "sp1", "Reference_ID": "A", "Target_ID": "X",
        "Protein_ID": "X", "Gene_ID": "GX", "RBH_Status": S.RBH_STRICT,
    }])
    assert st["Forward_Relationship_Count"] == 1
    assert st["Strict_RBH_Relationship_Count"] == 1
    assert st["Strict_RBH_Unique_Protein_Count"] == 1
    assert st["Strict_RBH_Unique_Gene_Count"] == 1
    assert st["Family_Candidate_Unique_Gene_Count"] == 1


def test_summary_multiple_reference_target_relationships():
    st = _stat([
        {"Species": "sp1", "Reference_ID": "A", "Target_ID": "X",
         "Protein_ID": "X", "Gene_ID": "GX", "RBH_Status": S.RBH_STRICT},
        {"Species": "sp1", "Reference_ID": "B", "Target_ID": "X",
         "Protein_ID": "X", "Gene_ID": "GX", "RBH_Status": S.RBH_NON_FAMILY_MEMBER},
        {"Species": "sp1", "Reference_ID": "C", "Target_ID": "Y",
         "Protein_ID": "Y", "Gene_ID": "GY", "RBH_Status": S.RBH_NON_FAMILY},
    ])
    assert st["Forward_Relationship_Count"] == 3
    assert st["Strict_RBH_Relationship_Count"] == 1
    assert st["Non_RBH_Family_Relationship_Count"] == 1
    assert st["Non_RBH_NonFamily_Relationship_Count"] == 1
    assert st["Forward_Unique_Protein_Count"] == 2
    assert st["Forward_Unique_Gene_Count"] == 2
    assert st["Family_Candidate_Unique_Gene_Count"] == 1


def test_summary_multiple_targets_same_gene():
    st = _stat([
        {"Species": "sp1", "Reference_ID": "A", "Target_ID": "X1",
         "Protein_ID": "X1", "Gene_ID": "G1", "RBH_Status": S.RBH_STRICT},
        {"Species": "sp1", "Reference_ID": "B", "Target_ID": "X2",
         "Protein_ID": "X2", "Gene_ID": "G1", "RBH_Status": S.RBH_STRICT},
    ])
    assert st["Strict_RBH_Relationship_Count"] == 2
    assert st["Strict_RBH_Unique_Protein_Count"] == 2
    assert st["Strict_RBH_Unique_Gene_Count"] == 1


def test_summary_all_six_statuses():
    statuses = [
        S.RBH_STRICT, S.RBH_NON_FAMILY_MEMBER, S.RBH_NON_FAMILY,
        S.RBH_UNRESOLVED, S.RBH_LOW_QUALITY, S.RBH_FORWARD_ONLY,
    ]
    st = _stat([
        {"Species": "sp1", "Reference_ID": f"R{i}", "Target_ID": f"T{i}",
         "Protein_ID": f"T{i}", "Gene_ID": f"G{i}", "RBH_Status": status}
        for i, status in enumerate(statuses)
    ])
    assert st["Forward_Relationship_Count"] == 6
    assert st["Strict_RBH_Relationship_Count"] == 1
    assert st["Non_RBH_Family_Relationship_Count"] == 1
    assert st["Non_RBH_NonFamily_Relationship_Count"] == 1
    assert st["Reverse_Unresolved_Relationship_Count"] == 1
    assert st["Reverse_Low_Quality_Relationship_Count"] == 1
    assert st["Forward_Only_Relationship_Count"] == 1
    assert st["Reverse_Search_Completed_Target_Count"] == 5


def test_summary_missing_gene_id_is_counted_separately():
    st = _stat([
        {"Species": "sp1", "Reference_ID": "A", "Target_ID": "X",
         "Protein_ID": "X", "Gene_ID": "", "RBH_Status": S.RBH_STRICT},
        {"Species": "sp1", "Reference_ID": "B", "Target_ID": "Y",
         "Protein_ID": "Y", "Gene_ID": "GY", "RBH_Status": S.RBH_STRICT},
    ])
    assert st["Forward_Unique_Protein_Count"] == 2
    assert st["Forward_Unique_Gene_Count"] == 1
    assert st["Unmapped_Protein_Count"] == 1


def test_summary_duplicate_rows_are_not_counted_twice():
    row = {"Species": "sp1", "Reference_ID": "A", "Target_ID": "X",
           "Protein_ID": "X", "Gene_ID": "GX", "RBH_Status": S.RBH_STRICT}
    st = _stat([dict(row), dict(row)])
    assert st["Forward_Relationship_Count"] == 1
    assert st["Strict_RBH_Relationship_Count"] == 1
    assert st["Strict_RBH_Unique_Protein_Count"] == 1
    assert st["Strict_RBH_Unique_Gene_Count"] == 1


def test_relationship_key_includes_genome_and_family():
    base = {"Reference_ID": "A", "Target_ID": "X", "Protein_ID": "X",
            "Gene_ID": "GX", "RBH_Status": S.RBH_STRICT}
    rows = [
        {**base, "Genome_ID": "G1", "Family": "F1"},
        {**base, "Genome_ID": "G1", "Family": "F1"},
        {**base, "Genome_ID": "G1", "Family": "F2"},
        {**base, "Genome_ID": "G2", "Family": "F1"},
    ]
    clean = S.deduplicate_relationships(_fam_members(rows))
    assert len(clean) == 3


def test_summary_relationship_gene_and_protein_counts_are_independent():
    st = _stat([
        {"Species": "sp1", "Reference_ID": "A", "Target_ID": "X1",
         "Protein_ID": "X1", "Gene_ID": "G1", "RBH_Status": S.RBH_STRICT},
        {"Species": "sp1", "Reference_ID": "B", "Target_ID": "X2",
         "Protein_ID": "X2", "Gene_ID": "G1", "RBH_Status": S.RBH_NON_FAMILY_MEMBER},
        {"Species": "sp1", "Reference_ID": "C", "Target_ID": "X2",
         "Protein_ID": "X2", "Gene_ID": "G1", "RBH_Status": S.RBH_NON_FAMILY},
    ])
    assert st["Forward_Relationship_Count"] == 3
    assert st["Forward_Unique_Protein_Count"] == 2
    assert st["Forward_Unique_Gene_Count"] == 1
    assert st["Non_RBH_NonFamily_Unique_Gene_Count"] == 1


# =============================================================================
# 项目级报告计数
# =============================================================================


def test_reference_gene_count_from_manifest():
    manifest = {"references": [
        {"label": "F1", "n_records": 3},
        {"label": "F2", "n_records": 2},
    ]}
    assert RF._reference_gene_count(manifest) == 5
    assert RF._reference_gene_count({"references": []}) == 0


def test_project_round_counts_sum_per_reference_reports():
    per_result = {"A": [
        {"report": {"per_species": [{
            "species": "A", "n_forward_hits": 12,
            "n_reverse_candidates": 4, "n_reverse_valid": 3,
            "n_removed_by_reverse": 1,
        }]}},
        {"report": {"per_species": [{
            "species": "A", "n_forward_hits": 8,
            "n_reverse_candidates": 4, "n_reverse_valid": 4,
            "n_removed_by_reverse": 0,
        }]}},
    ]}
    per_genome = {"A": pd.DataFrame({"Protein_ID": ["p1", "p2", "p3", "p4", "p5", "p6", "p7"]})}
    got = RF._b1_round_counts(per_result, per_genome, ["A", "B"])
    assert got["A"] == {
        "n_first_round_hits": 20,
        "n_first_round_genes": 8,
        "n_reverse_kept_genes": 7,
        "n_unique_remaining_genes": 7,
        "n_reverse_removed_genes": 1,
        "n_final_members": 7,
    }
    assert got["B"]["n_first_round_hits"] == 0


# =============================================================================
# Phase 3：Strict RBH 分类
# =============================================================================


def test_select_reverse_best_uses_raw_hits_before_quality():
    """低质量第一名不能被过滤掉再让第二名顶上。"""
    reverse = mk([
        row("X", "B", pident=40.0, bitscore=500.0),
        row("X", "A", pident=99.0, bitscore=400.0),
    ])
    best, n_dup = S.select_reverse_best(reverse)
    assert n_dup == 0
    assert len(best) == 1
    assert best.iloc[0]["sseqid"] == "B"
    best_map = S.reverse_best_map(best, S.ReverseSearchParams(min_identity=80.0))
    assert best_map["X"]["Reverse_Best_Hit"] == "B"
    assert best_map["X"]["Reverse_Quality_Passed"] is False


def test_classify_relation_all_statuses():
    family = {"A", "B"}
    good_a = {"Reverse_Best_Hit": "A", "Reverse_Quality_Passed": True}
    good_b = {"Reverse_Best_Hit": "B", "Reverse_Quality_Passed": True}
    good_c = {"Reverse_Best_Hit": "C", "Reverse_Quality_Passed": True}
    low_a = {"Reverse_Best_Hit": "A", "Reverse_Quality_Passed": False}

    def classify(forward: str, best, completed: bool = True):
        return S.classify_relation(
            forward_reference=forward, target_id="X", best=best,
            family_ids=family, reverse_completed=completed)

    assert classify("A", good_a) == ("Strict_RBH", "strict_rbh")
    assert classify("B", good_a) == ("Non_RBH_Family", "candidate")
    assert classify("A", good_c) == ("Non_RBH_NonFamily", "candidate")
    assert classify("A", low_a) == ("Reverse_Low_Quality", "candidate")
    assert classify("A", None) == ("Reverse_Unresolved", "candidate")
    assert classify("A", good_a, completed=False) == ("Forward_Only", "candidate")


def test_reverse_best_tie_uses_deterministic_best_without_blocking_strict():
    reverse = mk([
        row("X", "A", bitscore=500.0, evalue=1e-40),
        row("X", "B", bitscore=500.0, evalue=1e-40),
    ])
    best, _n_dup = S.select_reverse_best(reverse)
    assert best.iloc[0]["sseqid"] == "A"
    best_map = S.reverse_best_map(best, S.ReverseSearchParams())
    assert best_map["X"]["Reverse_Best_Hit"] == "A"
    assert S.classify_relation(
        forward_reference="A", target_id="X", best=best_map["X"],
        family_ids={"A", "B"}, reverse_completed=True,
    ) == ("Strict_RBH", "strict_rbh")
    assert S.classify_relation(
        forward_reference="B", target_id="X", best=best_map["X"],
        family_ids={"A", "B"}, reverse_completed=True,
    ) == ("Non_RBH_Family", "candidate")


def test_one_reference_can_match_multiple_candidates():
    members = pd.DataFrame([
        {"Species": "sp1", "Reference_ID": "A", "Protein_ID": "X",
         "Forward_Reference_ID": "A", "Target_ID": "X", "Reference_Rank": 1,
         "Forward_Bitscore": 500.0, "Forward_E_value": 1e-40,
         "Homology_Class": "candidate"},
        {"Species": "sp1", "Reference_ID": "A", "Protein_ID": "Y",
         "Forward_Reference_ID": "A", "Target_ID": "Y", "Reference_Rank": 2,
         "Forward_Bitscore": 500.0, "Forward_E_value": 1e-40,
         "Homology_Class": "candidate"},
    ])
    best_map = {
        "X": {"Reverse_Best_Hit": "A", "Reverse_Quality_Passed": True},
        "Y": {"Reverse_Best_Hit": "A", "Reverse_Quality_Passed": True},
    }
    out = S.apply_rbh_status(
        members, best_map=best_map, family_ids={"A"}, reverse_completed=True)
    assert list(out["RBH_Status"]) == ["Strict_RBH", "Strict_RBH"]


def test_apply_rbh_status_keeps_every_forward_relationship():
    members = pd.DataFrame([
        {"Species": "sp1", "Reference_ID": "A", "Protein_ID": "X",
         "Forward_Reference_ID": "A", "Target_ID": "X", "Reference_Rank": 1,
         "Forward_Bitscore": 500.0, "Forward_E_value": 1e-40,
         "Homology_Class": "candidate"},
        {"Species": "sp1", "Reference_ID": "B", "Protein_ID": "X",
         "Forward_Reference_ID": "B", "Target_ID": "X", "Reference_Rank": 1,
         "Forward_Bitscore": 400.0, "Forward_E_value": 1e-30,
         "Homology_Class": "candidate"},
        {"Species": "sp1", "Reference_ID": "A", "Protein_ID": "Y",
         "Forward_Reference_ID": "A", "Target_ID": "Y", "Reference_Rank": 2,
         "Forward_Bitscore": 300.0, "Forward_E_value": 1e-20,
         "Homology_Class": "candidate"},
    ])
    best_map = {
        "X": {"Reverse_Best_Hit": "A", "Reverse_Quality_Passed": True,
              "Reverse_Identity": 95.0, "Reverse_E_value": 1e-30},
    }
    out = S.apply_rbh_status(
        members, best_map=best_map, family_ids={"A", "B"}, reverse_completed=True)
    assert list(out["RBH_Status"]) == [
        "Strict_RBH", "Non_RBH_Family", "Reverse_Unresolved"]
    assert list(out["Homology_Class"]) == ["strict_rbh", "candidate", "candidate"]
    assert out.loc[0, "Reverse_Best_Hit"] == "A"

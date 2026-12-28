"""Mode B2（Pfam HMM）判定层测试：解析 / 覆盖度 / 聚合 / 分级。

测试分两类：

1. **真实 HMMER 输出的黄金值对照** —— `tests/golden/hmmer_fixtures/` 里的
   domtblout/tblout 是 HMMER 3.4 真实跑出来的，`hmmer_pkinase.json` 是 R 版
   `hf_build_hits()` / `hf_classify()` 处理同一份文件的结果。逐字段比对，
   证明我们的解析与聚合口径与 R 一致。
2. **构造表测规则** —— 并集、tie-break、GA 策略这些用构造数据测，边界更清楚。

不在这里跑 hmmsearch：外部进程测试在 `test_pfam_cli.py`，跳过条件明确。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.family import domtblout as D
from panvariome.homology.family import domain_filter as F
from panvariome.homology.family import hmm_model as H
from panvariome.homology.family import pfam_search as P

FIX = Path(__file__).resolve().parents[1] / "golden" / "hmmer_fixtures"
GOLDEN = Path(__file__).resolve().parents[1] / "golden" / "hmmer_pkinase.json"


# =============================================================================
# HMM 文件解析
# =============================================================================


def test_parse_pfam_model_with_ga():
    res = H.parse_hmm_file(FIX / "Pkinase.hmm")
    assert res.magic_ok
    assert res.n_blocks == 1
    assert res.n_models == 1
    m = res.models[0]
    assert m.name == "Pkinase"
    assert m.accession == "PF00069.32"
    assert m.length == 262
    assert m.alphabet == "amino"
    # Pfam 的 GA 行是「序列 GA + domain GA」两个数
    assert m.ga == pytest.approx((31.7, 31.7))
    assert m.has_ga and m.seq_ga == pytest.approx(31.7) and m.dom_ga == pytest.approx(31.7)
    assert res.all_have_ga


def test_parse_self_built_model_without_ga():
    res = H.parse_hmm_file(FIX / "TestFam.hmm")
    m = res.models[0]
    assert m.name == "TestFam"
    assert m.length == 66
    assert m.ga is None
    assert not m.has_ga
    assert not res.all_have_ga


def test_parse_ga_with_single_value():
    """旧模型可能只写一个 GA；不能编造第二个数，两者取同值。"""
    assert H._parse_ga("25.0;") == pytest.approx((25.0, 25.0))
    assert H._parse_ga("31.7 29.4;") == pytest.approx((31.7, 29.4))
    assert H._parse_ga(";") is None


def test_validate_rejects_non_hmmer3(tmp_path):
    bad = tmp_path / "broken.hmm"
    bad.write_text("NOTAHMM\nNAME x\nLENG 10\n//\n", encoding="utf-8")
    ok, errs, _ = H.validate_hmm(bad)
    assert not ok
    assert any("HMMER3/f" in e for e in errs)


def test_validate_require_ga(tmp_path):
    ok, errs, _ = H.validate_hmm(FIX / "TestFam.hmm", require_ga=True)
    assert not ok
    assert any("GA" in e for e in errs)
    # 不要求时必须通过（自建模型没有 GA 是正常的）
    assert H.validate_hmm(FIX / "TestFam.hmm")[0]


def test_validate_rejects_empty(tmp_path):
    empty = tmp_path / "e.hmm"
    empty.write_text("", encoding="utf-8")
    ok, errs, _ = H.validate_hmm(empty)
    assert not ok and errs


# =============================================================================
# 闭区间并集
# =============================================================================


@pytest.mark.parametrize(
    "starts,ends,expect",
    [
        ([], [], 0),
        ([1], [10], 10),
        # starts/ends 是**配对**的两个列表：[1,50] + [51,100]
        ([1, 51], [50, 100], 100),      # 相接，合并后 1..100
        ([1, 11], [10, 20], 20),        # 重叠 1 个位置，不能算 21
        ([37, 25], [66, 62], 42),       # 乱序 + 包含：[25,66] = 42
        ([1, 41], [40, 80], 80),        # 相邻（s <= ce+1）
        ([1, 10], [100, 200], 200),     # [1,100] 完全包含 [10,200] 的前半
        ([1, 2], [5, 3], 5),            # [2,3] 内嵌在 [1,5] 里
    ],
)
def test_interval_union_closed_interval(starts, ends, expect):
    assert D.interval_union(starts, ends) == expect


def test_interval_union_skips_invalid():
    # 负起点、end<start、NaN 一律忽略，不让它们把总长算成负数
    assert D.interval_union([-5, 1, float("nan")], [10, 0, 10]) == 0
    assert D.interval_union([1, 5], [10, float("nan")]) == 10


# =============================================================================
# domtblout 解析
# =============================================================================


def test_parse_domtblout_columns():
    r = D.parse_domtblout(FIX / "pkinase_ga.domtblout")
    assert r.n_rows == 5
    assert r.skipped == 0
    assert list(r.table.columns) == list(D.DOMTBL_COLUMNS)
    row = r.table.iloc[0]
    assert row["query_name"] == "Pkinase"
    assert row["qlen"] == 262 and row["tlen"] == 480


def test_parse_domtblout_zero_hits_is_ok():
    r = D.parse_domtblout(FIX / "no_hits.domtblout")
    assert r.n_rows == 0
    assert r.table.empty
    assert list(r.table.columns) == list(D.DOMTBL_COLUMNS)


def test_parse_domtblout_skips_short_rows(tmp_path):
    p = tmp_path / "x.domtblout"
    p.write_text("# header\nonly three columns\n", encoding="utf-8")
    r = D.parse_domtblout(p)
    assert r.n_rows == 0
    assert r.skipped == 1
    assert r.errors


def test_parse_domtblout_drops_bad_coordinates(tmp_path):
    """qlen=0 的行会让 coverage 除出 inf，必须丢弃并告知。"""
    good = (FIX / "pkinase_ga.domtblout").read_text(encoding="utf-8").splitlines()
    data = [ln for ln in good if ln.strip() and not ln.startswith("#")]
    fields = data[0].split()
    fields[5] = "0"  # qlen = 0
    bad_line = " ".join(fields)
    p = tmp_path / "bad.domtblout"
    p.write_text("\n".join([ln for ln in good if ln.startswith("#")] + [bad_line, data[1]]),
                 encoding="utf-8")
    r = D.parse_domtblout(p)
    assert r.n_rows == 1
    assert r.skipped >= 1
    assert any("非法" in e for e in r.errors)


# =============================================================================
# 覆盖度
# =============================================================================


def test_domain_coverage_uses_own_denominators():
    """HMM coverage 除以模型长度，protein coverage 除以蛋白长度 —— 不能混用。"""
    dom = pd.DataFrame({
        "target_name": ["p1"], "query_name": ["m1"],
        "tlen": [1000], "qlen": [200],
        "hmm_from": [1], "hmm_to": [100],
        "ali_from": [1], "ali_to": [100],
        "dom_i_evalue": [1e-10], "dom_score": [50.0],
        "full_evalue": [1e-10], "full_score": [50.0], "full_bias": [0.0],
        "dom_index": [1], "dom_of": [1], "dom_c_evalue": [1e-10],
        "dom_bias": [0.0], "env_from": [1], "env_to": [100],
        "dom_accuracy": [0.9], "description": ["-"],
    })
    out = D.add_domain_coverage(dom)
    assert out["hmm_span"].iat[0] == 100
    assert out["hmm_coverage"].iat[0] == pytest.approx(0.5)      # 100/200
    assert out["protein_coverage"].iat[0] == pytest.approx(0.1)  # 100/1000
    # 用错分母时会是 100/1000 = 0.1；这里断言不是它
    assert out["hmm_coverage"].iat[0] != pytest.approx(0.1)


def test_aggregate_multidomain_union():
    """真实 HMMER 输出里 sp1_noise1 有两个重叠 domain，并集应是 42 而不是 30+38。"""
    r = D.parse_domtblout(FIX / "multidomain.domtblout")
    assert r.n_rows == 5
    agg = D.aggregate_domains(r.table)
    noise = agg[agg["target_name"] == "sp1_noise1"].iloc[0]
    assert noise["n_domains"] == 2
    # domain: hmm 37-66（span 30）与 25-62（span 38）→ 并集 25..66 = 42
    assert noise["hmm_coverage"] == pytest.approx(42 / 66)
    assert noise["hmm_coverage_max_domain"] == pytest.approx(38 / 66)


def test_aggregate_zero_rows():
    agg = D.aggregate_domains(D.parse_domtblout(FIX / "no_hits.domtblout").table)
    assert len(agg) == 0
    assert "hmm_coverage" in agg.columns


# =============================================================================
# 序列级组装
# =============================================================================


def test_build_sequence_hits_from_real_outputs():
    tbl = D.parse_tblout(FIX / "pkinase_ga.tblout").table
    dom = D.parse_domtblout(FIX / "pkinase_ga.domtblout").table
    hits = D.build_sequence_hits(tbl, dom, model_lengths={"Pkinase": 262})
    assert len(hits) == 5
    assert hits["n_domains"].tolist() == [1] * 5
    # merge 后必须排序，否则同一份数据在不同机器上落出不同 TSV
    assert hits["protein_id"].tolist() == sorted(hits["protein_id"].tolist())


def test_build_sequence_hits_model_length_fallback():
    """零命中时 domtblout 没行，模型长度只能从 HMM 元数据补。"""
    empty_dom = D.parse_domtblout(FIX / "no_hits.domtblout").table
    tbl = pd.DataFrame([{
        "target_name": "p1", "target_acc": "-", "query_name": "m1",
        "query_acc": "-", "full_evalue": 1e-9, "full_score": 40.0,
        "full_bias": 0.0, "best_dom_evalue": 1e-9, "best_dom_score": 39.0,
        "best_dom_bias": 0.0, "exp": 1.0, "reg": 1, "clu": 1, "ov": 1,
        "env": 1, "dom": 1, "rep": 1, "inc": 1, "description": "-",
    }])
    hits = D.build_sequence_hits(tbl, empty_dom, model_lengths={"m1": 150})
    assert hits["model_length"].iat[0] == 150
    assert hits["n_domains"].iat[0] == 0


# =============================================================================
# 分级
# =============================================================================


def _mk_seq(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(rows)


def test_classify_three_levels():
    p = F.PfamParams(min_hmm_coverage=0.7)
    df = _mk_seq([
        # 显著 + 覆盖够 → high
        {"full_evalue": 1e-20, "best_dom_evalue": 1e-20, "full_score": 100.0,
         "hmm_coverage": 0.9, "protein_coverage": 0.5, "n_domains": 1,
         "max_domain_bit_score": 99.0},
        # 显著但只覆盖 30% → partial
        {"full_evalue": 1e-20, "best_dom_evalue": 1e-20, "full_score": 90.0,
         "hmm_coverage": 0.3, "protein_coverage": 0.2, "n_domains": 1,
         "max_domain_bit_score": 88.0},
        # 不显著 → low
        {"full_evalue": 1e-2, "best_dom_evalue": 1e-2, "full_score": 20.0,
         "hmm_coverage": 0.9, "protein_coverage": 0.5, "n_domains": 1,
         "max_domain_bit_score": 19.0},
    ])
    out = F.classify(df, p)
    assert out["evidence_level"].tolist() == [
        F.LEVEL_HIGH, F.LEVEL_PARTIAL, F.LEVEL_LOW]
    assert out["significant"].tolist() == [True, True, False]
    assert (out["interpretation"] == F.INTERPRETATION).all()


def test_classify_ga_mode_ignores_evalue():
    """GA 模式下显著性由 HMMER 裁决，不能再被 E-value 否掉。"""
    df = _mk_seq([{
        "full_evalue": 1e-2, "best_dom_evalue": 1e-2, "full_score": 40.0,
        "hmm_coverage": 0.95, "protein_coverage": 0.4, "n_domains": 1,
        "max_domain_bit_score": 39.0,
    }])
    p = F.PfamParams(full_evalue=1e-20, dom_evalue=1e-20)
    assert F.classify(df, p, ga_applied=False)["evidence_level"].iat[0] == F.LEVEL_LOW
    assert F.classify(df, p, ga_applied=True)["evidence_level"].iat[0] == F.LEVEL_HIGH


def test_classify_min_bit_score_gate():
    df = _mk_seq([{
        "full_evalue": 1e-20, "best_dom_evalue": 1e-20, "full_score": 30.0,
        "hmm_coverage": 0.95, "protein_coverage": 0.4, "n_domains": 1,
        "max_domain_bit_score": 29.0,
    }])
    p = F.PfamParams(min_bit_score=50.0)
    assert F.classify(df, p)["evidence_level"].iat[0] == F.LEVEL_LOW


def test_classify_empty():
    out = F.classify(D.parse_domtblout(FIX / "no_hits.domtblout").table, F.PfamParams())
    assert len(out) == 0
    assert "evidence_level" in out.columns
    assert F.level_counts(out) == {lv: 0 for lv in F.LEVELS}


def test_filter_level():
    df = _mk_seq([
        {"evidence_level": F.LEVEL_HIGH}, {"evidence_level": F.LEVEL_PARTIAL},
        {"evidence_level": F.LEVEL_LOW},
    ])
    assert len(F.filter_level(df, F.LEVEL_HIGH)) == 1
    assert len(F.filter_level(df, F.LEVEL_PARTIAL)) == 2
    assert len(F.filter_level(df, F.LEVEL_LOW)) == 3
    with pytest.raises(PanVariomeError):
        F.filter_level(df, "nope")


def test_params_validation():
    with pytest.raises(PanVariomeError):
        F.PfamParams(min_hmm_coverage=1.5)
    with pytest.raises(PanVariomeError):
        F.PfamParams(threads=0)
    with pytest.raises(PanVariomeError):
        F.PfamParams(ga_policy="maybe")
    p = F.PfamParams()
    # None 要落成 dom_evalue 的值（不是保留 None）
    assert p.partial_dom_evalue == p.dom_evalue


# =============================================================================
# GA 策略
# =============================================================================


def test_decide_cut_ga_auto_all_have_ga():
    models = H.parse_hmm_file(FIX / "Pkinase.hmm").models
    cut, warns = P.decide_cut_ga(models, F.GA_AUTO, "Pkinase.hmm")
    assert cut is True and not warns


def test_decide_cut_ga_auto_none_have_ga():
    models = H.parse_hmm_file(FIX / "TestFam.hmm").models
    cut, warns = P.decide_cut_ga(models, F.GA_AUTO, "TestFam.hmm")
    assert cut is False
    assert any("都没有 GA" in w for w in warns)


def test_decide_cut_ga_auto_mixed():
    a = H.parse_hmm_file(FIX / "Pkinase.hmm").models[0]
    b = H.parse_hmm_file(FIX / "TestFam.hmm").models[0]
    cut, warns = P.decide_cut_ga([a, b], F.GA_AUTO, "mixed.hmm")
    assert cut is False
    assert any("只有 1 / 2" in w for w in warns)


def test_decide_cut_ga_require_fails_without_ga():
    models = H.parse_hmm_file(FIX / "TestFam.hmm").models
    with pytest.raises(PanVariomeError):
        P.decide_cut_ga(models, F.GA_REQUIRE, "TestFam.hmm")


def test_decide_cut_ga_ignore():
    models = H.parse_hmm_file(FIX / "Pkinase.hmm").models
    cut, warns = P.decide_cut_ga(models, F.GA_IGNORE, "Pkinase.hmm")
    assert cut is False and not warns


# =============================================================================
# 最佳 domain 与统一字段
# =============================================================================


def test_best_domains_picks_highest_score():
    dom = pd.DataFrame([
        {"target_name": "p1", "query_name": "m1", "dom_score": 10.0,
         "dom_i_evalue": 1e-5, "dom_index": 1, "ali_from": 1, "ali_to": 50,
         "hmm_from": 1, "hmm_to": 50, "hmm_coverage": 0.2,
         "protein_coverage": 0.1, "hmm_span": 50, "protein_span": 50},
        {"target_name": "p1", "query_name": "m1", "dom_score": 99.0,
         "dom_i_evalue": 1e-30, "dom_index": 2, "ali_from": 200, "ali_to": 260,
         "hmm_from": 100, "hmm_to": 160, "hmm_coverage": 0.6,
         "protein_coverage": 0.3, "hmm_span": 61, "protein_span": 61},
    ])
    best = P.best_domains(dom)
    assert len(best) == 1
    assert best["best_dom_score"].iat[0] == 99.0
    assert best["best_ali_from"].iat[0] == 200


def test_best_domains_tie_break_is_deterministic():
    rows = []
    for i in range(1, 6):
        rows.append({"target_name": "p1", "query_name": "m1", "dom_score": 50.0,
                     "dom_i_evalue": 1e-10, "dom_index": i,
                     "ali_from": i, "ali_to": i + 10, "hmm_from": 1, "hmm_to": 10,
                     "hmm_coverage": 0.1, "protein_coverage": 0.1,
                     "hmm_span": 10, "protein_span": 10})
    base = pd.DataFrame(rows)
    first = P.best_domains(base)["best_dom_index"].iat[0]
    for seed in range(5):
        shuffled = base.sample(frac=1.0, random_state=seed).reset_index(drop=True)
        assert P.best_domains(shuffled)["best_dom_index"].iat[0] == first
    assert first == 1  # 同分同 evalue 时取最小 dom_index


def test_to_unified_field_mapping():
    tbl = D.parse_tblout(FIX / "pkinase_ga.tblout").table
    dom = D.add_domain_coverage(D.parse_domtblout(FIX / "pkinase_ga.domtblout").table)
    hits = D.build_sequence_hits(tbl, dom, model_lengths={"Pkinase": 262})
    hits = F.classify(hits, F.PfamParams())
    m = P.to_unified(hits, dom, species="sp1",
                     model_accessions={"Pkinase": "PF00069.32"})
    assert list(m.columns) == list(
        P.UNIFIED_COLUMNS + P.PFAM_COLUMNS + P.EXTRA_COLUMNS)
    row = m[m["Protein_ID"] == "sp|P31749|AKT1_HUMAN"].iloc[0]
    assert row["Method"] == P.METHOD
    assert row["Homology_Class"] == P.HOMOLOGY_CLASS
    assert row["Pfam_ID"] == "PF00069.32"
    assert row["Reference_ID"] == "Pkinase"
    # HMM 没有 identity，必须留空而不是拿 coverage 顶替
    assert pd.isna(row["Identity"])
    # 30 列全在，且 Pfam 专属列都填上了
    assert row["Domain_Start"] == 150 and row["Domain_End"] == 408
    assert row["Domain_Coverage"] == pytest.approx(100.0)


def test_to_unified_empty():
    m = P.to_unified(pd.DataFrame(), pd.DataFrame(), species="x")
    assert len(m) == 0
    assert list(m.columns) == list(
        P.UNIFIED_COLUMNS + P.PFAM_COLUMNS + P.EXTRA_COLUMNS)


def test_to_unified_mapping_fills_gene_ids():
    tbl = D.parse_tblout(FIX / "pkinase_ga.tblout").table
    dom = D.add_domain_coverage(D.parse_domtblout(FIX / "pkinase_ga.domtblout").table)
    hits = F.classify(D.build_sequence_hits(tbl, dom, model_lengths={"Pkinase": 262}),
                      F.PfamParams())
    pid = "sp|P31749|AKT1_HUMAN"
    m = P.to_unified(hits, dom, species="sp1",
                     mapping={pid: ("AKT1", "AKT1.1")})
    row = m[m["Protein_ID"] == pid].iloc[0]
    assert row["Gene_ID"] == "AKT1"
    assert row["Transcript_ID"] == "AKT1.1"


# =============================================================================
# R 黄金值逐字段对照
# =============================================================================


@pytest.fixture(scope="module")
def golden() -> dict:
    if not GOLDEN.is_file():  # pragma: no cover - 仓库里一定有
        pytest.skip("缺少 hmmer_pkinase.json 黄金值文件")
    return json.loads(GOLDEN.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def our_hits():
    tbl = D.parse_tblout(FIX / "pkinase_ga.tblout").table
    dom = D.parse_domtblout(FIX / "pkinase_ga.domtblout").table
    hits = D.build_sequence_hits(tbl, dom, model_lengths={"Pkinase": 262})
    return F.classify(hits, F.PfamParams())


def test_golden_shape(golden):
    assert golden["source"]["n_seq"] == 5
    assert golden["source"]["n_dom"] == 5
    assert len(golden["seq"]["protein_id"]) == 5


@pytest.mark.parametrize(
    "col",
    ["full_evalue", "full_score", "best_dom_evalue", "hmm_coverage",
     "protein_coverage", "hmm_coverage_max_domain",
     "protein_coverage_max_domain", "max_domain_bit_score", "min_dom_i_evalue"],
)
def test_golden_sequence_level(golden, our_hits, col):
    """逐字段与 R 的 hf_build_hits 输出比对（浮点相对误差 1e-9）。"""
    for i, pid in enumerate(golden["seq"]["protein_id"]):
        expected = golden["seq"][col][i]
        got = our_hits.loc[our_hits["protein_id"] == pid, col].iat[0]
        assert float(got) == pytest.approx(float(expected), rel=1e-9, abs=1e-12), \
            f"{pid} 的 {col} 不一致"


def test_golden_sequence_integer_fields(golden, our_hits):
    for i, pid in enumerate(golden["seq"]["protein_id"]):
        row = our_hits[our_hits["protein_id"] == pid].iloc[0]
        assert int(row["n_domains"]) == int(golden["seq"]["n_domains"][i])
        assert int(row["model_length"]) == int(golden["seq"]["model_length"][i])
        assert int(row["protein_length"]) == int(golden["seq"]["protein_length"][i])


def test_golden_evidence_level(golden, our_hits):
    """分级结论必须与 R 的 hf_classify 完全一致。"""
    for i, pid in enumerate(golden["seq"]["protein_id"]):
        got = our_hits.loc[our_hits["protein_id"] == pid, "evidence_level"].iat[0]
        assert got == golden["seq"]["evidence_level"][i], f"{pid} 的分级不一致"
        assert bool(our_hits.loc[
            our_hits["protein_id"] == pid, "significant"].iat[0]) == bool(
            golden["seq"]["significant"][i])


def test_golden_domain_level(golden):
    """domain 级的 span / coverage 与 R 的 hf_add_domain_coverage 一致。"""
    dom = D.add_domain_coverage(
        D.parse_domtblout(FIX / "pkinase_ga.domtblout").table)
    g = golden["dom"]
    assert len(g["target_name"]) == len(dom)
    for i, tgt in enumerate(g["target_name"]):
        row = dom[dom["target_name"] == tgt].iloc[0]
        assert int(row["hmm_from"]) == int(g["hmm_start"][i])
        assert int(row["hmm_to"]) == int(g["hmm_end"][i])
        assert int(row["ali_from"]) == int(g["ali_start"][i])
        assert int(row["ali_to"]) == int(g["ali_end"][i])
        assert float(row["hmm_span"]) == pytest.approx(float(g["hmm_span"][i]))
        assert float(row["protein_span"]) == pytest.approx(float(g["protein_span"][i]))
        assert float(row["hmm_coverage"]) == pytest.approx(
            float(g["hmm_coverage"][i]), rel=1e-9)
        assert float(row["protein_coverage"]) == pytest.approx(
            float(g["protein_coverage"][i]), rel=1e-9)

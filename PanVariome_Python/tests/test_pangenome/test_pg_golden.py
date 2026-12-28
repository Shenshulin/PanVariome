"""P6 泛基因组：与 R 版逐值比对。

黄金值由 `tests/golden/make_golden_pg.R` 生成，**调 R 版真实函数**取数；输入表由那个
脚本写到 `tests/golden/pg_fixtures/`，这里读同一份文件，避免两边各写一份测试数据
而悄悄跑偏。

覆盖：
1. `pt()` 本身（自实现不完全 Beta → t 分布，先钉住底层）；
2. 五类划分的全部参数组合（`n` × `softcore` × `shell_min`）；
3. 分类表 / 汇总 / 每基因组计数；
4. 读表与派生（GeneCount 剔 Total、og.txt 保留 Total、性状表交集、全 0 行剔除）；
5. 累积曲线的确定性部分（`summarise_curve` / `curve_to_long`）；
6. 关联统计（Spearman 与 Welch t 的 P、BH 校正）；
7. 出图数据与单 OG 明细。

**不比对** `pan_accumulation` 的逐点值：R 用 `set.seed()+sample.int()`，Python 用
`default_rng()`，置换序列本来就不同（见 `docs/DECISIONS.md` 的 P6 条目），
那边只验结构性质，见 `test_pg_small.py`。
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
from _digest import frame_digest  # noqa: E402

from panvariome.pangenome import association as A  # noqa: E402
from panvariome.pangenome import og as OG  # noqa: E402
from panvariome.pangenome.io import (  # noqa: E402
    derive_og_matrix,
    load_gene_count,
    load_og_matrix,
    load_trait_table,
)

FIXTURES = Path(__file__).resolve().parents[1] / "golden" / "pg_fixtures"

#: 关联表里跨数量级的列，用 `%.8g` 与 R 的 `sprintf("%.8g", ...)` 对齐
NUM_G = ("EffectSize", "P", "P_adj", "negLog10P", "Mean1", "Mean2",
         "SD1", "SD2", "Difference")
GFMT = {c: "%.8g" for c in NUM_G}

SP_COLS = ["Orthogroup", "Trait", "N", "States", "EffectSize", "P", "P_adj", "negLog10P"]
TT_COLS = ["Orthogroup", "Trait", "State1", "State2", "N1", "N2", "Mean1", "Mean2",
           "SD1", "SD2", "Difference", "Direction", "P", "P_adj", "negLog10P"]


def _cmp(label: str, got: dict, want: dict) -> None:
    assert got["n"] == want["n"], f"{label} 行数：py={got['n']} r={want['n']}"
    assert got["md5"] == want["md5"], f"{label} md5"


def _mat_from(pack: dict) -> pd.DataFrame:
    """把黄金里打包的矩阵还原成 DataFrame（列名就是 `cols` 里的基因组）。"""
    raise RuntimeError("不该直接还原；见各用例")  # pragma: no cover


# =============================================================================
# 1. t 分布
# =============================================================================

def test_t_distribution_matches_r(golden_pg):
    for key, case in golden_pg["tdist"].items():
        q = case["q"] if isinstance(case["q"], list) else [case["q"]]
        df = float(case["df"])
        two = case["two_sided"] if isinstance(case["two_sided"], list) else [
            case["two_sided"]]
        for qi, want_t, want_c in zip(q, two, case["cdf"] if isinstance(
                case["cdf"], list) else [case["cdf"]]):
            got_t = f"{A.t_two_sided_p(float(qi), df):.12g}"
            assert got_t == want_t, f"{key} 双尾 t={qi}"
            # cdf 用同一套 betainc 推（pt(q) = 1 - two_sided/2，q>0 时）
            if float(qi) > 0:
                got_c = f"{1.0 - A.t_two_sided_p(float(qi), df) / 2.0:.12g}"
                assert got_c == want_c, f"{key} cdf t={qi}"


def test_betainc_basic_identities():
    assert A.betainc(1.0, 1.0, 0.5) == pytest.approx(0.5)
    assert A.betainc(0.5, 0.5, 0.5) == pytest.approx(0.5)
    assert A.betainc(2.0, 3.0, 0.0) == 0.0
    assert A.betainc(2.0, 3.0, 1.0) == 1.0
    # I_x(a,b) 单调
    xs = np.linspace(0.01, 0.99, 25)
    vals = [A.betainc(2.0, 5.0, float(x)) for x in xs]
    assert all(b >= a for a, b in zip(vals, vals[1:]))


# =============================================================================
# 2. 五类划分
# =============================================================================

def test_classify_occupancy_matches_r(golden_pg):
    for key, case in golden_pg["classify"].items():
        occ = case["occ"] if isinstance(case["occ"], list) else [case["occ"]]
        got = list(OG.classify_occupancy(
            occ, int(case["n"]), bool(case["softcore"]), int(case["shell_min"])).astype(str))
        want = case["cls"] if isinstance(case["cls"], list) else [case["cls"]]
        assert got == want, f"{key}：py={got} r={want}"


def test_classify_order_is_top_down():
    """先到先得：`shell_min=2` 时 occ=2 属于 Shell，不是 Cloud。"""
    got = list(OG.classify_occupancy([2], 6, True, 2).astype(str))
    assert got == ["Shell"]
    got = list(OG.classify_occupancy([2], 6, True, 3).astype(str))
    assert got == ["Cloud"]


# =============================================================================
# 3. 分类表 / 汇总 / 每基因组计数
# =============================================================================

def _fixed_matrix() -> pd.DataFrame:
    data = [
        [1, 1, 1, 1],   # o1 Core
        [1, 1, 1, 0],   # o2 Soft-core
        [1, 1, 0, 0],   # o3 Shell
        [1, 0, 0, 0],   # o4 Private
        [2, 3, 0, 0],   # o5 Shell（拷贝数 > 1）
        [0, 0, 1, 1],   # o6 occ=2 -> shell_min=3 时落 Cloud
    ]
    return pd.DataFrame(data, index=[f"o{i}" for i in range(1, 7)],
                        columns=["gA", "gB", "gC", "gD"], dtype="float64")


def test_pan_classification_matches_r(golden_pg):
    m = _fixed_matrix()
    g = golden_pg["matrix"]
    _cmp("pan", frame_digest(OG.pan_classification(m), ["Orthogroup", "Occupancy",
                                                       "Class", "TotalCN"]), g["pan"])
    _cmp("pan_nosc", frame_digest(
        OG.pan_classification(m, softcore=False),
        ["Orthogroup", "Occupancy", "Class", "TotalCN"]), g["pan_nosc"])
    _cmp("pan_sm2", frame_digest(
        OG.pan_classification(m, shell_min=2),
        ["Orthogroup", "Occupancy", "Class", "TotalCN"]), g["pan_sm2"])


def test_class_summary_matches_r(golden_pg):
    m = _fixed_matrix()
    pan = OG.pan_classification(m)
    s = OG.class_summary(pan)
    _cmp("summary", frame_digest(s, ["Class", "n", "percentage"],
                                 formats={"percentage": "%.10g"}), golden_pg["matrix"]["summary"])

    want_cls = golden_pg["matrix"]["summary_rows"]
    want_n = golden_pg["matrix"]["summary_n"]
    assert list(s["Class"].astype(str)) == (want_cls if isinstance(want_cls, list)
                                            else [want_cls])
    assert [int(x) for x in s["n"]] == (want_n if isinstance(want_n, list) else [want_n])


def test_class_summary_always_five_rows():
    pan = OG.pan_classification(_fixed_matrix())
    s = OG.class_summary(pan)
    assert len(s) == 5
    assert list(s["Class"].astype(str)) == list(OG.CLASS_LEVELS)
    assert s["percentage"].sum() == pytest.approx(100.0)


def test_gene_summary_matches_totalcn():
    m = _fixed_matrix()
    pan = OG.pan_classification(m)
    s = OG.gene_summary(pan)
    assert len(s) == 5
    assert list(s["Class"].astype(str)) == list(OG.CLASS_LEVELS)
    assert int(s["n"].sum()) == int(pd.to_numeric(pan["TotalCN"]).sum())
    assert s["percentage"].sum() == pytest.approx(100.0)


def test_per_genome_gene_number_matches_totalcn():
    m = _fixed_matrix()
    pan = OG.pan_classification(m)
    got = OG.per_genome_class_counts(m, pan)
    for g in m.columns:
        total = int(pd.to_numeric(m[g], errors="coerce").fillna(0.0).sum())
        assert int(got.loc[got["Genome"] == g, "Gene_number"].sum()) == total


def test_per_genome_class_counts_matches_r(golden_pg):
    m = _fixed_matrix()
    pan = OG.pan_classification(m)
    got = OG.per_genome_class_counts(m, pan)
    _cmp("per_genome", frame_digest(got, ["Genome", "Class", "OG_number"]),
         golden_pg["matrix"]["per_genome"])


def test_per_genome_aligns_by_orthogroup():
    """上游把 `pan_df` 排过序也不能错位（R 版靠调用方保证顺序，这里按名字对齐）。"""
    m = _fixed_matrix()
    pan = OG.pan_classification(m)
    shuffled = pan.sample(frac=1.0, random_state=0)
    a = OG.per_genome_class_counts(m, pan)
    b = OG.per_genome_class_counts(m, shuffled)
    pd.testing.assert_frame_equal(a, b)


# =============================================================================
# 4. 读表与派生
# =============================================================================

def test_load_gene_count_matches_r(golden_pg):
    gc = load_gene_count(FIXTURES / "GeneCount.tsv")
    assert gc is not None
    io = golden_pg["io"]
    assert gc.genomes == (io["gc_genomes"] if isinstance(io["gc_genomes"], list)
                          else [io["gc_genomes"]])
    # Total 必须已经剔掉
    assert "Total" not in gc.mat.columns
    flat = gc.mat.reset_index()
    flat = flat.rename(columns={flat.columns[0]: "Orthogroup"})
    _cmp("gc_mat", frame_digest(flat, ["Orthogroup", "gA", "gB", "gC", "gD"]),
         io["gc_mat"])


def test_load_og_matrix_keeps_total(golden_pg):
    og = load_og_matrix(FIXTURES / "og.txt")
    assert og is not None
    io = golden_pg["io"]
    assert "Total" in og.mat.columns
    flat = og.mat.reset_index()
    flat = flat.rename(columns={flat.columns[0]: "Orthogroup"})
    _cmp("og_mat", frame_digest(flat, ["Orthogroup", "gA", "gB", "gC", "gD", "Total"]),
         io["og_mat"])


def test_load_semicolon_file(golden_pg):
    """分隔符嗅探：分号文件也要认。"""
    gc = load_gene_count(FIXTURES / "semi.txt")
    assert gc is not None
    want = golden_pg["io"]["semi_genomes"]
    assert gc.genomes == (want if isinstance(want, list) else [want])


def test_load_trait_table_matches_r(golden_pg):
    tr = load_trait_table(FIXTURES / "trait.txt")
    assert tr is not None
    io = golden_pg["io"]
    assert tr.genomes == (io["trait_genomes"] if isinstance(io["trait_genomes"], list)
                          else [io["trait_genomes"]])
    _cmp("trait_df", frame_digest(tr.df, ["ID", "gA", "gB", "gC", "gD"]), io["trait_df"])


def test_derive_og_matrix_matches_r(golden_pg):
    gc = load_gene_count(FIXTURES / "GeneCount.tsv")
    tr = load_trait_table(FIXTURES / "trait.txt")
    io = golden_pg["io"]

    der = derive_og_matrix(gc, tr)
    assert der is not None
    assert der.genomes == (io["derived_genomes"]
                           if isinstance(io["derived_genomes"], list)
                           else [io["derived_genomes"]])
    assert der.dropped == int(io["derived_dropped"])
    assert der.file == io["derived_file"]
    flat = der.mat.reset_index()
    flat = flat.rename(columns={flat.columns[0]: "Orthogroup"})
    _cmp("derived", frame_digest(flat, ["Orthogroup", "gA", "gB"]), io["derived"])


def test_derive_og_matrix_without_trait(golden_pg):
    gc = load_gene_count(FIXTURES / "GeneCount.tsv")
    io = golden_pg["io"]
    der = derive_og_matrix(gc, None)
    assert der is not None
    want = io["derived_nohdr_genomes"]
    assert der.genomes == (want if isinstance(want, list) else [want])
    flat = der.mat.reset_index()
    flat = flat.rename(columns={flat.columns[0]: "Orthogroup"})
    _cmp("derived_nohdr", frame_digest(flat, ["Orthogroup", "gA", "gB", "gC", "gD"]),
         io["derived_nohdr"])


# =============================================================================
# 5. 累积曲线（确定性部分）
# =============================================================================

CURVE_FIXED = pd.DataFrame({
    "Replicate": [1] * 3 + [2] * 3 + [3] * 3 + [4] * 3,
    "n_genomes": [1, 2, 3] * 4,
    "Pan": [10, 18, 22, 9, 17, 22, 11, 19, 22, 10, 18, 21],
    "Core": [5, 3, 2, 4, 3, 2, 6, 3, 2, 5, 2, 2],
})


def test_summarise_curve_matches_r(golden_pg):
    s = OG.summarise_curve(CURVE_FIXED)
    gfmt = {c: "%.10g" for c in ("Pan_mean", "Pan_lo", "Pan_hi",
                                 "Core_mean", "Core_lo", "Core_hi")}
    _cmp("curve_sum", frame_digest(
        s, ["n_genomes", "Pan_mean", "Pan_lo", "Pan_hi", "Core_mean", "Core_lo",
            "Core_hi"], formats=gfmt), golden_pg["curve"]["sum"])

    want_n = golden_pg["curve"]["n_genomes"]
    assert [int(x) for x in s["n_genomes"]] == (want_n if isinstance(want_n, list)
                                                else [want_n])


def test_curve_to_long_matches_r(golden_pg):
    s = OG.summarise_curve(CURVE_FIXED)
    long = OG.curve_to_long(s)
    gfmt = {c: "%.10g" for c in ("Mean", "Lower", "Upper")}
    _cmp("curve_long", frame_digest(long, ["n_genomes", "Type", "Mean", "Lower",
                                          "Upper"], formats=gfmt),
         golden_pg["curve"]["long"])
    # 先 Pan 后 Core
    assert list(long["Type"].unique()) == list(OG.CURVE_TYPES)


# =============================================================================
# 6. 关联统计
# =============================================================================

def _assoc_inputs() -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    data = [
        [0, 1, 2, 3, 1, 2],
        [0, 0, 1, 1, 2, 2],
        [1, 1, 1, 0, 0, 0],
        [0, 0, 2, 2, 2, 0],
        [3, 3, 3, 3, 3, 3],
        [0, 1, 0, 1, 0, 1],
        [1, 2, 3, 0, 1, 2],
        [2, 2, 0, 0, 3, 3],
    ]
    mat = pd.DataFrame(data, index=[f"a{i}" for i in range(1, 9)],
                       columns=[f"g{i}" for i in range(1, 7)], dtype="float64")
    trait = pd.DataFrame({
        "ID": ["T1", "T2", "T3"],
        "g1": [1.0, 10.0, -1.0], "g2": [2.0, 11.0, -2.0], "g3": [3.0, 12.5, 0.0],
        "g4": [4.0, 9.0, 1.5], "g5": [5.0, 8.0, 2.5], "g6": [6.0, np.nan, 3.5],
    })
    return mat, trait, [f"g{i}" for i in range(1, 7)]


def test_p_adjust_bh_matches_r(golden_pg):
    """BH 校正逐值对齐；`n` 取非 NA 个数（R 惰性默认参数的等效结果），NA 原位保留。"""
    p = golden_pg["assoc"]["p_adjust_in"]
    want = golden_pg["assoc"]["p_adjust_bh"]
    got = A.p_adjust_bh(np.asarray(p if isinstance(p, list) else [p], dtype="float64"))
    # R 的 sprintf("%.10g", NA) 给 "NA"（不是 "nan"），这里对齐成同一口径
    assert [("NA" if np.isnan(v) else f"{v:.10g}") for v in got] == (
        want if isinstance(want, list) else [want])


def test_spearman_matches_r(golden_pg):
    mat, trait, genomes = _assoc_inputs()
    g = golden_pg["assoc"]
    _cmp("spearman_none", frame_digest(
        A.spearman_multi(mat, trait, genomes, adjust="none"), SP_COLS, formats=GFMT),
        g["spearman_none"])
    _cmp("spearman_bh", frame_digest(
        A.spearman_multi(mat, trait, genomes, adjust="BH"), SP_COLS, formats=GFMT),
        g["spearman_bh"])


def test_ttest_matches_r(golden_pg):
    mat, trait, genomes = _assoc_inputs()
    g = golden_pg["assoc"]
    _cmp("ttest_bh", frame_digest(
        A.ttest_two(mat, trait, genomes, adjust="BH"), TT_COLS, formats=GFMT),
        g["ttest_bh"])
    _cmp("ttest_none", frame_digest(
        A.ttest_two(mat, trait, genomes, adjust="none"), TT_COLS, formats=GFMT),
        g["ttest_none"])


def test_ttest_head_values(golden_pg):
    """逐值核对前几行，md5 挂了时能直接指出是哪个数不一样。"""
    mat, trait, genomes = _assoc_inputs()
    res = A.ttest_two(mat, trait, genomes, adjust="BH")
    head = golden_pg["assoc"]["ttest_head"]
    head = head if isinstance(head, list) else [head]
    for i, want in enumerate(head):
        row = res.iloc[i]
        assert str(row["Orthogroup"]) == str(want["Orthogroup"])
        assert str(row["Trait"]) == str(want["Trait"])
        assert float(row["State1"]) == float(want["State1"])
        assert int(row["N1"]) == int(want["N1"])
        for col in ("Mean1", "Mean2", "P", "P_adj"):
            assert f"{float(row[col]):.10g}" == str(want[col]), f"第 {i} 行 {col}"


def test_ttest_bh_is_per_trait():
    """BH 必须按 Trait 分组做；整表一起校正会得到不同的 P_adj。"""
    mat, trait, genomes = _assoc_inputs()
    res = A.ttest_two(mat, trait, genomes, adjust="BH")
    whole = A.p_adjust_bh(res["P"].to_numpy(dtype="float64"))
    per = res["P_adj"].to_numpy(dtype="float64")
    assert not np.allclose(whole, per), "分组校正与整表校正应当不同"


def test_spearman_constant_trait_gives_nan_p():
    """性状全相同时秩相关无定义（R 给 NA，不报错）。"""
    mat, trait, genomes = _assoc_inputs()
    flat = trait.copy()
    flat.loc[flat["ID"] == "T3", genomes] = 1.0
    res = A.spearman_multi(mat, flat, genomes, adjust="none")
    assert res is not None
    sub = res.loc[res["Trait"] == "T3"]
    assert len(sub) > 0
    assert sub["P"].isna().all()


# =============================================================================
# 7. 出图数据与单 OG 明细
# =============================================================================

def test_two_state_plot_data_matches_r(golden_pg):
    mat, trait, genomes = _assoc_inputs()
    tt = A.ttest_two(mat, trait, genomes, adjust="BH")
    res = A.two_state_plot_data(tt, mat, trait, genomes)
    assert res is not None
    g = golden_pg["plot"]
    data = res["data"].copy()
    data["State"] = data["State"].astype(str)
    data["Facet"] = data["Facet"].astype(str)
    _cmp("plot_data", frame_digest(
        data, ["Orthogroup", "Trait", "Genome", "State", "Value", "P_adj", "Facet"],
        formats={"Value": "%.10g", "P_adj": "%.10g"}), g["data"])

    lab = res["labels"].copy()
    lab["Facet"] = lab["Facet"].astype(str)
    _cmp("plot_labels", frame_digest(
        lab, ["Facet", "P_adj", "Label", "y_max", "y_min", "y_position"],
        formats={"P_adj": "%.10g", "y_max": "%.10g", "y_min": "%.10g",
                 "y_position": "%.10g"}), g["labels"])


def test_two_state_plot_data_caps_facets():
    mat, trait, genomes = _assoc_inputs()
    tt = A.ttest_two(mat, trait, genomes, adjust="BH")
    full = A.two_state_plot_data(tt, mat, trait, genomes, max_facet=48)
    small = A.two_state_plot_data(tt, mat, trait, genomes, max_facet=1)
    assert full is not None and small is not None
    assert small["data"]["Facet"].nunique() == 1
    assert full["data"]["Facet"].nunique() >= small["data"]["Facet"].nunique()


def test_single_og_table_matches_r(golden_pg):
    mat, trait, genomes = _assoc_inputs()
    got = A.single_og_table("a1", mat, trait, genomes, ["T1", "T2"])
    _cmp("single", frame_digest(got, ["Genome", "CopyNumber", "T1", "T2"]),
         golden_pg["single"]["table"])


def test_single_og_table_missing_og_returns_empty():
    """R 版对不存在的 OG 会 `subscript out of bounds` 报错；这里返回空表（刻意差异）。"""
    mat, trait, genomes = _assoc_inputs()
    got = A.single_og_table("zzz", mat, trait, genomes, ["T1"])
    assert len(got) == 0
    assert list(got.columns) == ["Genome", "CopyNumber", "T1"]

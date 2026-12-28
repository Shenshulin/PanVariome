"""OG Analysis ③~⑧ 页的取数口径：与**在线版** R 实现逐值比对。

黄金值由 `tests/golden/make_golden_og_pages.R` 生成（只调 `R/pg_utils.R` 的真实函数，
按 `R/pg_module.R` 的 `pg_server()` 取数口径逐页算一遍）；输入表放在
`tests/golden/og_pages/inputs/`，R 与 Python 读同一份文件。

覆盖（对应在线版页签编号）：

* ③ Pangenome composition —— 五类分类、汇总、每基因组五类计数（GeneCount 与派生矩阵两种数据源）
* ⑤ Copy-number heatmap —— `order(Class, -Occupancy, Orthogroup)` 与等间距抽样
* ⑥ Multi-state OG association —— Spearman + 整表 BH
* ⑦ Two-state OG association —— Welch t + 按性状 BH
* ⑧ Single-OG lookup —— 明细与检验方法（Welch t / Spearman）

**不比对** ④ Core-Pan 曲线的逐点值：R 用 `set.seed()+sample.int()`，Python 用
`default_rng()`，置换序列本来就不同（见 `docs/DECISIONS.md` 的 P6 条目）。
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from panvariome.pangenome import association as A
from panvariome.pangenome import og as OG
from panvariome.pangenome.io import (
    derive_og_matrix, load_gene_count, load_trait_table,
)

FIX = Path(__file__).resolve().parents[1] / "golden" / "og_pages"
DATA = FIX / "inputs"

pytestmark = pytest.mark.skipif(
    not (FIX / "meta.json").exists(),
    reason="缺少 tests/golden/og_pages（用 make_golden_og_pages.R 生成）")


@pytest.fixture(scope="module")
def data():
    gc = load_gene_count(DATA / "Orthogroups.GeneCount.tsv")
    trait = load_trait_table(DATA / "trait.txt")
    og = derive_og_matrix(gc, trait)
    return gc, trait, og


# ---- 共用：派生矩阵 -------------------------------------------------------
def test_derived_matrix_matches_r(data):
    gc, trait, og = data
    meta = json.loads((FIX / "meta.json").read_text(encoding="utf-8"))
    assert gc.mat.shape == (meta["gc_rows"], meta["gc_cols"])
    assert og.mat.shape == (meta["og_rows"], meta["og_cols"])
    assert og.dropped == meta["og_dropped"]
    assert [str(c) for c in og.mat.columns] == list(meta["og_genomes"])


def _read(name: str) -> pd.DataFrame:
    return pd.read_csv(FIX / name)


# ---- ③ Pangenome composition ---------------------------------------------
@pytest.mark.parametrize("source", ["gc", "og"])
def test_composition_classification(data, source):
    gc, trait, og = data
    mat = gc.mat if source == "gc" else og.mat
    pan = OG.pan_classification(mat, softcore=True, shell_min=3)
    ref = _read(f"comp_{source}_pan.csv")

    assert list(pan["Orthogroup"].astype(str)) == list(ref["Orthogroup"].astype(str))
    assert list(pan["Occupancy"].astype(int)) == list(ref["Occupancy"].astype(int))
    assert list(pan["Class"].astype(str)) == list(ref["Class"].astype(str))
    assert list(pan["TotalCN"].astype(int)) == list(ref["TotalCN"].astype(int))


def test_composition_summary_and_per_genome(data):
    gc, _trait, og = data
    pan = OG.pan_classification(gc.mat, softcore=True, shell_min=3)
    summary = OG.class_summary(pan)
    ref = _read("comp_gc_summary.csv")

    assert list(summary["n"].astype(int)) == list(ref["n"].astype(int))
    assert np.allclose(summary["percentage"].to_numpy(float),
                       ref["percentage"].to_numpy(float), atol=1e-9)

    per = OG.per_genome_class_counts(gc.mat, pan)
    ref_per = _read("comp_gc_per_genome.csv")
    mine = (per.assign(Class=per["Class"].astype(str))
            .set_index(["Genome", "Class"])["OG_number"].astype(int).sort_index())
    theirs = (ref_per.assign(Class=ref_per["Class"].astype(str))
              .set_index(["Genome", "Class"])["OG_number"].astype(int).sort_index())
    assert list(mine.index) == list(theirs.index)
    assert list(mine.to_numpy()) == list(theirs.to_numpy())


# ---- ⑤ 热图排序与抽样 -----------------------------------------------------
@pytest.mark.parametrize("name,max_og", [("heat_order_all", 400), ("heat_order_50", 50)])
def test_heatmap_order(data, name, max_og):
    gc, _trait, _og = data
    pan = OG.pan_classification(gc.mat, softcore=True, shell_min=3)
    ref_ids = [ln.strip() for ln in (FIX / f"{name}.txt").read_text(
        encoding="utf-8").splitlines() if ln.strip()]
    assert OG.heatmap_order(gc.mat, pan, max_og=max_og) == ref_ids


# ---- ⑥ Multi-state Spearman ----------------------------------------------
def test_multi_state_association(data):
    _gc, trait, og = data
    genomes = [str(c) for c in og.mat.columns]
    res = A.spearman_multi(og.mat, trait, genomes, min_n=3, min_states=3, adjust="BH")
    ref = _read("multi.csv")
    assert res is not None
    assert len(res) == len(ref)

    key = ["Orthogroup", "Trait"]
    a = res.sort_values(key).reset_index(drop=True)
    b = ref.sort_values(key).reset_index(drop=True)
    assert list(a["Orthogroup"]) == list(b["Orthogroup"])
    assert list(a["Trait"]) == list(b["Trait"])
    for col in ("N", "States"):
        assert list(a[col].astype(int)) == list(b[col].astype(int))
    for col in ("EffectSize", "P", "P_adj", "negLog10P"):
        assert np.allclose(a[col].to_numpy(float), b[col].to_numpy(float),
                           rtol=0, atol=1e-9, equal_nan=True), col


# ---- ⑦ Two-state Welch t -------------------------------------------------
def test_two_state_association(data):
    _gc, trait, og = data
    genomes = [str(c) for c in og.mat.columns]
    res = A.ttest_two(og.mat, trait, genomes, min_group=2, adjust="BH")
    ref = _read("two.csv")
    assert res is not None
    assert len(res) == len(ref)

    key = ["Orthogroup", "Trait"]
    a = res.sort_values(key).reset_index(drop=True)
    b = ref.sort_values(key).reset_index(drop=True)
    for col in ("N1", "N2"):
        assert list(a[col].astype(int)) == list(b[col].astype(int))
    assert list(a["Direction"]) == list(b["Direction"])
    for col in ("Mean1", "Mean2", "SD1", "SD2", "Difference", "P", "P_adj", "negLog10P"):
        assert np.allclose(a[col].to_numpy(float), b[col].to_numpy(float),
                           rtol=0, atol=1e-8, equal_nan=True), col


# ---- ⑧ Single-OG lookup --------------------------------------------------
def test_single_og_lookup(data):
    _gc, trait, og = data
    genomes = [str(c) for c in og.mat.columns]
    cases = json.loads((FIX / "single_meta.json").read_text(encoding="utf-8"))
    assert cases, "黄金值里没有单 OG 用例"

    for case in cases:
        detail = A.single_og_detail(case["og"], og.mat, trait, genomes, case["trait"])
        ref = _read(case["file"])
        assert list(detail["Genome"]) == list(ref["Genome"])
        assert np.allclose(detail["CopyNumber"].to_numpy(float),
                           ref["CopyNumber"].to_numpy(float), equal_nan=True)
        assert np.allclose(detail["Value"].to_numpy(float),
                           ref["Value"].to_numpy(float), equal_nan=True)

        test = A.single_og_test(detail["CopyNumber"].to_numpy(float),
                                detail["Value"].to_numpy(float))
        r_method = case["method"]
        assert test["method"] == ("—" if r_method == "-" else r_method)
        r_p = case.get("p")
        if r_p is None:
            assert math.isnan(float(test["p"]))
        else:
            assert abs(float(test["p"]) - float(r_p)) <= 1e-12 * max(1.0, abs(float(r_p)))

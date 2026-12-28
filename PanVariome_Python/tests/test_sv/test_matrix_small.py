"""容差合并与矩阵口径（纯 DataFrame，不依赖库）。

`gb_sv_presence_matrix` 的合并规则只有一个，但边界很多，这里逐条钉住：
* 三条件**同时**满足才合并（起点/终点差 ≤ pos_tol，长度差 ≤ len_tol）；
* 单链聚类：A–B、B–C 各自在容差内时 A/C 也进同一簇（即使 A–C 超容差）；
* 不同 Gene / chr / type 永不合并（分组键，不是容差键）；
* 代表坐标取簇内中位数（`as.integer` 向零截断），`sv_ord` 按基因内坐标升序重排；
* 行标签是 `type 起点–终点`（千分位 + en dash），与 R 版 `sprintf("%s %s–%s")` 一致。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from panvariome.sv import matrix as M


def _hits(rows: list[tuple]) -> pd.DataFrame:
    """rows: (Gene, chr, type, start, end, len, sample)"""
    return pd.DataFrame(rows, columns=["Gene", "chr", "type", "start", "end", "len", "sample"])


def test_exact_duplicates_merge_at_zero_tolerance():
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1000, 1100, 100, "B"),
    ])
    m = M.build_presence_matrix(hits, 0, 0)
    assert m.n_sv == 1
    assert m.svs.iloc[0]["type"] == "DEL"
    assert (m.svs.iloc[0]["start"], m.svs.iloc[0]["end"]) == (1000, 1100)
    assert len(m.mat) == 2


def test_tolerance_boundaries():
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1050, 1150, 100, "B"),   # 起点/终点各差 50，长度相同
    ])
    assert M.build_presence_matrix(hits, 0, 0).n_sv == 2
    assert M.build_presence_matrix(hits, 50, 0).n_sv == 1
    assert M.build_presence_matrix(hits, 49, 0).n_sv == 2

    # 长度差 150 > len_tol 100 -> 不合并，即使坐标一致
    diff_len = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1000, 1100, 250, "B"),
    ])
    assert M.build_presence_matrix(diff_len, 100, 100).n_sv == 2
    assert M.build_presence_matrix(diff_len, 100, 150).n_sv == 1


def test_single_linkage_chains():
    """A(1000) – B(1080) – C(1160)：A–C 差 160 但仍同簇（链式传递）。"""
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1080, 1180, 100, "B"),
        ("g1", "chr1", "DEL", 1160, 1260, 100, "C"),
    ])
    m = M.build_presence_matrix(hits, 100, 100)
    assert m.n_sv == 1
    assert set(m.mat["sample"]) == {"A", "B", "C"}
    # 中位数代表坐标：starts 1000/1080/1160 -> 1080；ends 1100/1180/1260 -> 1180
    row = m.svs.iloc[0]
    assert (row["start"], row["end"]) == (1080, 1180)


def test_grouping_keys_never_merge():
    """不同 Gene / chr / type 即使坐标完全相同也不合并。"""
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g2", "chr1", "DEL", 1000, 1100, 100, "A"),   # 不同基因
        ("g1", "chr2", "DEL", 1000, 1100, 100, "A"),   # 不同染色体
        ("g1", "chr1", "INS", 1000, 1100, 100, "A"),   # 不同类型
    ])
    m = M.build_presence_matrix(hits, 100, 100)
    assert m.n_sv == 4
    assert list(m.svs["Gene"].unique()) == ["g1", "g2"]


def test_median_truncates_like_r_as_integer():
    """偶数个点时中位数可能是 x.5，R 的 as.integer() 向零截断（不是四舍五入）。"""
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1001, 1101, 100, "B"),
    ])
    m = M.build_presence_matrix(hits, 100, 100)
    row = m.svs.iloc[0]
    assert row["start"] == 1000 and row["end"] == 1100     # 1000.5 -> 1000


def test_labels_and_sv_ord():
    hits = _hits([
        ("g1", "chr1", "INS", 1234567, 1234567, 10, "A"),
        ("g1", "chr1", "DEL", 2000, 2100, 100, "A"),
        ("g2", "chr1", "DEL", 10, 20, 10, "B"),
    ])
    m = M.build_presence_matrix(hits, 0, 0)
    assert m.n_sv == 3
    g1 = m.svs[m.svs["Gene"] == "g1"].sort_values("sv_ord")
    # sv_ord 按基因内坐标升序：DEL 2000 在 INS 1,234,567 之前
    assert list(g1["sv_ord"]) == [1, 2]
    assert list(g1["label"]) == ["DEL 2,000\u20132,100", "INS 1,234,567\u20131,234,567"]
    assert m.svs[m.svs["Gene"] == "g2"].iloc[0]["sv_ord"] == 1     # 每个基因各自从 1 起


def test_requires_gene_column_when_missing():
    hits = _hits([("g1", "chr1", "DEL", 1, 10, 9, "A")]).drop(columns="Gene")
    with pytest.raises(ValueError, match="Gene"):
        M.build_presence_matrix(hits)
    m = M.build_presence_matrix(hits, gene="g1")        # 传了 gene 就自动补
    assert m is not None and m.svs.iloc[0]["Gene"] == "g1"


def test_wide_includes_absent_samples_and_order():
    """样本全集里「一条都没命中」的样本要留整列 0；列顺序跟 R 的 dcast（码位序）。"""
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "B"),
    ])
    m = M.build_presence_matrix(hits, 100, 100, all_samples=["C", "B", "A"])
    wide = M.matrix_wide(m, merged=True)
    assert list(wide.columns) == ["Gene", "SV", "A", "B", "C"]
    assert wide.iloc[0][["A", "B", "C"]].tolist() == [0, 1, 0]
    assert wide.dtypes[["A", "B", "C"]].eq("int64").all()


def test_carriers_counts():
    hits = _hits([
        ("g1", "chr1", "DEL", 1000, 1100, 100, "A"),
        ("g1", "chr1", "DEL", 1020, 1120, 100, "B"),
        ("g1", "chr1", "INS", 3000, 3000, 5, "A"),
    ])
    m = M.build_presence_matrix(hits, 100, 100)
    carr = m.carriers()
    got = dict(zip(carr["type"], carr["n_carrier"]))
    assert got == {"DEL": 2, "INS": 1}


def test_view_rows_merged_orders_by_carriers_and_caps():
    rows = [("g1", "chr1", "DEL", 100 + i * 10_000, 200 + i * 10_000, 100, "A") for i in range(5)]
    rows += [
        ("g1", "chr1", "INS", 9_000_000, 9_000_000, 5, "A"),
        ("g1", "chr1", "INS", 9_000_000, 9_000_000, 5, "B"),
        ("g1", "chr1", "INS", 9_000_000, 9_000_000, 5, "C"),
    ]
    m = M.build_presence_matrix(_hits(rows), 100, 100)

    view = M.view_rows(m, merged=True, max_rows=3)
    assert view is not None
    assert view["n_all_sv"] == 6
    assert view["dropped"] == 3
    assert len(view["svs"]) == 3
    # 携带样本最多的排第一（3 个样本 -> n_carrier = 3）
    assert view["svs"].iloc[0]["n_carrier"] == 3
    assert view["svs"].iloc[0]["label"].startswith("INS")
    # 网格是完整笛卡尔积：3 行 × 3 个样本
    assert len(view["grid"]) == 9
    assert set(view["grid"]["present"]) == {0, 1}


def test_view_rows_gene_view_caps_by_sv_ord():
    rows = [("g1", "chr1", "DEL", 1000 + i * 10_000, 1100 + i * 10_000, 100, "A") for i in range(4)]
    m = M.build_presence_matrix(_hits(rows), 100, 100)
    view = M.view_rows(m, merged=False, gene="g1", max_rows=2)
    assert view["dropped"] == 2
    assert list(view["svs"]["sv_ord"]) == [1, 2]        # 保留靠前的位点
    assert view["gene"] == "g1"
    # 传入不存在的基因时不筛（保持全部），但 gene 字段为 None
    view2 = M.view_rows(m, merged=False, gene="nope")
    assert view2["gene"] is None and len(view2["svs"]) == 4

"""`sv.gff.gene_sv_overlap` 的 R 黄金值比对 + 语义自检。

黄金值由 `tests/golden/make_golden_gene_overlap.R` 用
`R/syri_gff.R::syri_gene_sv_overlap()` 在 C locale 下生成，
并把**同一份**构造输入写成 TSV（`gene_overlap_fixtures/`）；
Python 侧读这两份 TSV，不做二次构造，保证输入逐字一致。

夹具覆盖：基因体命中、仅启动子命中、同一 SV 同时压到两者（Kind 合并）、
+ / - / 未知链、起点为 1 因而无启动子、NA 坐标被丢弃、跨染色体不命中、
找不到的基因、多 Sample 共用基因。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.sv.gff import gene_sv_overlap

GOLDEN = Path(__file__).resolve().parents[1] / "golden"
FIX = GOLDEN / "gene_overlap_fixtures"


def _as_list(v):
    """jsonlite::toJSON(auto_unbox=TRUE) 会把长度 1 的向量写成标量。"""
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


@pytest.fixture(scope="module")
def golden() -> dict:
    p = GOLDEN / "gene_overlap.json"
    if not p.is_file():
        pytest.skip("gene_overlap.json 不存在，先运行 make_golden_gene_overlap.R")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def inputs():
    for name in ("genes.tsv", "sv.tsv", "gene_ids.txt"):
        if not (FIX / name).is_file():
            pytest.skip(f"夹具不存在：{FIX / name}")
    genes = pd.read_csv(FIX / "genes.tsv", sep="\t", dtype=str,
                        keep_default_na=False, na_values=[""])
    for c in ("start", "end"):
        genes[c] = pd.to_numeric(genes[c]).astype("int64")
    sv = pd.read_csv(FIX / "sv.tsv", sep="\t")
    ids = (FIX / "gene_ids.txt").read_text(encoding="utf-8").splitlines()
    return genes, sv, ids


@pytest.fixture(scope="module")
def result(inputs, golden):
    genes, sv, ids = inputs
    return gene_sv_overlap(sv, genes, ids, upstream=int(golden["upstream"]))


# ---------------------------------------------------------------------------
# 与 R 逐字段比对
# ---------------------------------------------------------------------------

def test_meta_matches_r(result, golden):
    assert result is not None
    assert result["n_found"] == golden["n_found"]
    assert result["n_missing"] == golden["n_missing"]
    assert list(result["missing"]) == _as_list(golden["missing"])


def test_summary_columns_match_r(result, golden):
    assert list(result["summary"].columns) == list(golden["summary_cols"])


def test_detail_columns_match_r(result, golden):
    assert result["detail"] is not None
    assert list(result["detail"].columns) == list(golden["detail_cols"])


def test_summary_rows_match_r(result, golden):
    got = result["summary"]
    want = golden["summary"]
    assert len(got) == len(want)
    num = {"Start", "End", "n_SV", "n_gene_body", "n_promoter"}
    for i, (_, row) in enumerate(got.iterrows()):
        w = want[i]
        for c in golden["summary_cols"]:
            if c in num:
                assert int(row[c]) == int(w[c]), (i, c, row[c], w[c])
            else:
                assert str(row[c]) == str(w[c]), (i, c, row[c], w[c])


def test_detail_rows_match_r(result, golden):
    got = result["detail"]
    want = golden["detail"]
    assert len(got) == len(want)
    num = {"StartA", "EndA", "Len"}
    for i, (_, row) in enumerate(got.iterrows()):
        w = want[i]
        for c in golden["detail_cols"]:
            if c in num:
                assert int(row[c]) == int(w[c]), (i, c, row[c], w[c])
            else:
                assert str(row[c]) == str(w[c]), (i, c, row[c], w[c])


def test_kind_merge_and_unique_counts(result):
    """同一 SV 同时压到基因体与启动子 → 一条 'Gene body + Promoter'，n_SV 只算 1。"""
    d = result["detail"]
    both = d[d["Kind"] == "Gene body + Promoter"]
    assert len(both) == 1 and both.iloc[0]["ID"] == "V3"
    s = result["summary"].set_index("Gene")
    assert int(s.loc["G1", "n_SV"]) == 4
    assert int(s.loc["G1", "n_gene_body"]) == 3
    assert int(s.loc["G1", "n_promoter"]) == 2


def test_sort_orders_match_r(result, golden):
    """summary 按 -n_SV / Gene；detail 按 Gene / ChrA / StartA。"""
    assert list(result["summary"]["Gene"]) == [r["Gene"] for r in golden["summary"]]
    want_detail = [(r["Gene"], r["ChrA"], int(r["StartA"]))
                   for r in golden["detail"]]
    got_detail = [(str(r.Gene), str(r.ChrA), int(r.StartA))
                  for r in result["detail"].itertuples(index=False)]
    assert got_detail == want_detail


# ---------------------------------------------------------------------------
# 语义自检（不依赖黄金值）
# ---------------------------------------------------------------------------

def test_empty_genes_returns_none():
    assert gene_sv_overlap(None, None, "G1") is None
    assert gene_sv_overlap(None, pd.DataFrame(), "G1") is None


def test_empty_ids_returns_none(inputs):
    genes, sv, _ = inputs
    assert gene_sv_overlap(sv, genes, None) is None
    assert gene_sv_overlap(sv, genes, "  ") is None
    assert gene_sv_overlap(sv, genes, []) is None


def test_missing_sv_columns_raises(inputs):
    genes, _, ids = inputs
    with pytest.raises(ValueError, match="缺少列"):
        gene_sv_overlap(pd.DataFrame({"ChrA": ["chr1"]}), genes, ids)


def test_all_na_coords_still_returns_summary(inputs):
    genes, _, ids = inputs
    sv = pd.DataFrame({
        "ChrA": [None], "StartA": [float("nan")], "EndA": [float("nan")],
        "Sample": ["S"], "ID": ["V"], "Type": ["DEL"],
    })
    r = gene_sv_overlap(sv, genes, ids, upstream=2000)
    assert r is not None and r["detail"] is None
    assert (r["summary"]["n_SV"] == 0).all()
    assert r["n_found"] == 5 and r["n_missing"] == 1


def test_no_hits_keeps_zero_rows(inputs):
    genes, _, ids = inputs
    sv = pd.DataFrame({
        "ChrA": ["chr9"], "StartA": [10], "EndA": [20],
        "Sample": ["S"], "ID": ["V"], "Type": ["DEL"],
    })
    r = gene_sv_overlap(sv, genes, ids, upstream=2000)
    assert r is not None and r["detail"] is None
    assert list(r["summary"].columns) == [
        "Gene", "Chr", "Start", "End", "Strand",
        "n_SV", "n_gene_body", "n_promoter"]
    assert len(r["summary"]) == 5


def test_duplicate_ids_deduplicated(inputs):
    genes, sv, _ = inputs
    r = gene_sv_overlap(sv, genes, ["G1", "G1", "G2", "G2"], upstream=2000)
    assert r["n_found"] == 2 and r["n_missing"] == 0
    assert list(r["summary"]["Gene"]) == ["G1", "G2"]


def test_custom_upstream_changes_promoter_hits(inputs):
    genes, sv, ids = inputs
    small = gene_sv_overlap(sv, genes, ids, upstream=100)
    large = gene_sv_overlap(sv, genes, ids, upstream=10000)
    assert int(small["summary"].set_index("Gene").loc["G1", "n_promoter"]) <= \
           int(large["summary"].set_index("Gene").loc["G1", "n_promoter"])


def test_string_ids_are_parsed(inputs):
    genes, sv, _ = inputs
    r = gene_sv_overlap(sv, genes, "G1, G2; G3\nG_MISSING")
    assert r["n_found"] == 3 and r["n_missing"] == 1


def test_no_promoter_for_gene_starting_at_one(inputs):
    """+ 链且 start=1 的基因没有启动子区间（R 版 res[start<=end] 的效果）。"""
    genes, sv, ids = inputs
    r = gene_sv_overlap(sv, genes, ids, upstream=2000)
    s = r["summary"].set_index("Gene")
    assert int(s.loc["G3", "n_promoter"]) == 0

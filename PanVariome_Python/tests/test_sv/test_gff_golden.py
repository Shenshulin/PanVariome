"""与 R 版 `syri_read_gff()` 的逐行比对（真实 120 MB 注释，10 万基因）。

四张区间表 + 启动子表各取一次 md5，口径见 `tests/golden/make_golden_gff.R`。
这比「基因数对不对」强得多：基因 ID 的取法、链方向的判定、启动子边界
（尤其起点为 1 的基因）只要有一处偏，md5 立刻不同。
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))

from panvariome.sv import gff as G  # noqa: E402

pytestmark = [pytest.mark.golden, pytest.mark.slow]


def _fmt(df: pd.DataFrame | None, cols: list[str]) -> pd.DataFrame | None:
    """与 R 脚本 `fmt_table()` 相同的格式化：整数 %.0f、缺失 NA、先按列排序。"""
    if df is None or len(df) == 0:
        return None
    d = df.loc[:, cols].sort_values(cols, kind="mergesort")
    out: dict[str, list[str]] = {}
    for c in cols:
        v = d[c]
        if pd.api.types.is_numeric_dtype(v) and not pd.api.types.is_bool_dtype(v):
            out[c] = ["NA" if pd.isna(x) else f"{float(x):.0f}" for x in v]
        else:
            out[c] = ["NA" if x is None or pd.isna(x) else str(x) for x in v]
    return pd.DataFrame(out, columns=cols)


def _md5(df: pd.DataFrame | None) -> str | None:
    if df is None or len(df) == 0:
        return None
    text = "\n".join("\t".join(r) for r in df.itertuples(index=False, name=None)) + "\n"
    return hashlib.md5(text.encode("utf-8")).hexdigest()


@pytest.fixture(scope="module")
def ann(real_gff: Path, golden_gff: dict):
    assert real_gff.stat().st_size == golden_gff["source_size"], "注释文件大小变了，请重新生成黄金值"
    a = G.read_gff(real_gff, use_cache=False)
    assert a.ok, a.msg
    return a


def test_source_unchanged(real_gff: Path, golden_gff: dict):
    assert real_gff.stat().st_size == golden_gff["source_size"]
    assert int(real_gff.stat().st_mtime) == int(golden_gff["source_mtime"])


def test_layer_counts(ann, golden_gff: dict):
    s = ann.summary()
    assert s["n_rows"] == golden_gff["n_rows"]
    assert s["n_genes"] == golden_gff["n_genes"]
    assert s["n_cds"] == golden_gff["n_cds"]
    assert s["n_utr5"] == golden_gff["n_utr5"]
    assert s["n_utr3"] == golden_gff["n_utr3"]
    assert s["n_chr"] == golden_gff["n_chr"]
    assert ann.has_generic_utr is golden_gff["has_generic_utr"]


def test_counts_table(ann, golden_gff: dict):
    got = list(zip(ann.counts["type"], ann.counts["N"]))
    want = [(c["type"], c["N"]) for c in golden_gff["counts"]]
    assert got == want


def test_genes_md5(ann, golden_gff: dict):
    df = _fmt(ann.genes, ["chr", "start", "end", "strand", "gene"])
    assert _md5(df) == golden_gff["md5"]["genes"]


@pytest.mark.parametrize("layer", ["cds", "utr5", "utr3"])
def test_interval_tables_md5(ann, golden_gff: dict, layer: str):
    df = _fmt(getattr(ann, layer), ["chr", "start", "end"])
    assert _md5(df) == golden_gff["md5"][layer]


def test_promoter_md5(ann, golden_gff: dict):
    prom = G.promoter_intervals(ann.genes)
    assert len(prom) == golden_gff["n_promoter"]
    df = _fmt(prom, ["chr", "start", "end", "gene", "strand", "tss"])
    assert _md5(df) == golden_gff["md5"]["promoter"]

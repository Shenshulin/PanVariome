"""与 R 版 `syri_annotate_sv()` 的逐行比对（真实 314 万条 SV）。

比对的是**三列一起**：`Region` / `Gene` / `TSS距离`，按原始行序拼接后取 md5。
只要区域优先级的覆盖顺序、基因名的取法或启动子距离的符号错一处，md5 就不同。

R 版实现里这两处特别容易「看起来对」：
* 优先级是靠「由低到高依次赋值」实现的（CDS 最后覆盖），不是 if/else 链；
* `Gene` 先取启动子基因、再被基因体基因覆盖，而 `TSS距离` 一旦来自启动子就不再清除
  —— 所以「区域=内含子 但 TSS距离 有值」是正常现象，不要以为是脏数据。
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd
import pytest

from panvariome.sv import gff as G
from panvariome.sv import parser as P

pytestmark = [pytest.mark.golden, pytest.mark.slow]


def _as_text(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float) and value != value:
        return "NA"
    if str(value) == "<NA>":
        return "NA"
    return str(value)


@pytest.fixture(scope="module")
def annotated(real_out: Path, real_gff: Path, golden_annot: dict):
    if real_out.stat().st_size != golden_annot["source_size"]:
        pytest.fail("源 .out 大小变了，请重新运行 make_golden_annot.R")
    gff = G.read_gff(real_gff)
    assert gff.ok, gff.msg
    sv = P.read_positions(real_out)
    ann = G.annotate_sv(sv, gff)
    assert ann is not None
    return ann


def test_row_and_drop_counts(annotated, golden_annot: dict):
    assert len(annotated) == golden_annot["n_rows"]
    assert annotated.attrs["n_dropped_no_coord"] == golden_annot["n_dropped"]


def test_region_counts(annotated, golden_annot: dict):
    got = {
        str(k): int(v)
        for k, v in annotated["Region"].value_counts().reindex(list(G.REGION_LEVELS)).items()
    }
    want = {c["Region"]: c["N"] for c in golden_annot["region_counts"]}
    assert got == want


def test_rows_md5(annotated, golden_annot: dict):
    lines = [
        f"{i}\t{region}\t{_as_text(gene)}\t{_as_text(dist)}"
        for i, (region, gene, dist) in enumerate(
            zip(annotated["Region"].astype(str), annotated["Gene"], annotated["TSS距离"]),
            start=1,
        )
    ]
    md5 = hashlib.md5(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()
    assert md5 == golden_annot["md5"]


def test_region_is_ordered_categorical(annotated):
    assert list(annotated["Region"].cat.categories) == list(G.REGION_LEVELS)
    assert annotated["Region"].cat.ordered is True

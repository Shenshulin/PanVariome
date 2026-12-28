"""长度口径测试（对应 `R/syri_io.R::.syri_variant_len`）。

这是整个迁移里最容易「看起来对、实际错」的一处：SYRI 的 INS 参考跨度恒为 1，
DEL 的参考跨度比实际缺失多 1。所以这里逐类钉死，而不是只测一个总和。
"""

from __future__ import annotations

import numpy as np
import pytest

from panvariome.sv.parser import variant_length


def test_del_uses_allele_length_difference():
    # 参考 10 bp、替代 3 bp -> 缺失 7 bp（不是 end-start+1 = 11）
    out = variant_length("DEL", 100, 110, "ACGTACGTAC", "ACG")
    assert out.tolist() == [7.0]


def test_ins_uses_allele_length_difference():
    # SYRI 对 INS 把 StartA/EndA 写成同一锚点，参考跨度恒为 1，真实长度只在 AltSeq
    out = variant_length("INS", 200, 200, "A", "AAAAAA")
    assert out.tolist() == [5.0]


def test_snp_is_always_one():
    out = variant_length("SNP", 300, 300, "A", "T")
    assert out.tolist() == [1.0]


def test_other_types_use_reference_span():
    out = variant_length(["INV", "TRANS", "SYNAL"], [1, 100, 10], [20, 199, 99], None, None)
    assert out.tolist() == [20.0, 100.0, 90.0]


def test_negative_length_becomes_nan():
    # DEL 但替代比参考长（数据异常）：结果为负，R 版记为 NA
    out = variant_length("DEL", 10, 12, "AC", "ACGTACGT")
    assert np.isnan(out[0])


def test_zero_length_becomes_nan():
    # 同长度 DEL -> 0 -> NA
    out = variant_length("DEL", 10, 12, "ACG", "ACG")
    assert np.isnan(out[0])


@pytest.mark.parametrize("missing", ["-", "."])
def test_missing_allele_falls_back_to_span(missing):
    # 两条序列缺失时 DEL/INS 不能按等位基因差算，退回参考跨度（R 的 has_allele 掩码）
    out = variant_length("DEL", 400, 450, missing, missing)
    assert out.tolist() == [51.0]


def test_missing_coordinate_gives_nan_for_non_shv():
    out = variant_length("NOTAL", None, None, "-", "-")
    assert np.isnan(out[0])


def test_scalar_input_supported():
    out = variant_length("INS", "5", "5", "A", "AAA")
    assert out.shape == (1,)
    assert out[0] == 2.0


def test_mixed_vector_matches_r_semantics():
    types = ["DEL", "INS", "SNP", "INV", "DEL"]
    starts = [10, 5, 7, 1, 10]
    ends = [15, 5, 7, 20, 14]
    refs = ["ACGTACGTAC", "A", "A", "-", "-"]
    alts = ["ACG", "AAAAAA", "T", "-", "-"]
    got = variant_length(types, starts, ends, refs, alts)
    assert got.tolist() == [7.0, 5.0, 1.0, 20.0, 5.0]


def test_length_mismatch_raises():
    with pytest.raises(ValueError, match="长度"):
        variant_length(["DEL", "INS"], [1, 2, 3], [2, 3, 4],
                       ["A", "A", "A"], ["AA", "AA", "AA"])

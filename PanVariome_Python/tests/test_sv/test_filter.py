"""过滤口径测试（`R/gb_util.R` + `R/query.R::.gb_filter_where / gb_filter_active`）。

重点钉住三条「反直觉但必须保留」的规则：
1. 勾选全部 20 类 = 未过滤（否则默认全选会退化成全表扫描）；
2. `len_min <= 1` 且无上限 = 未过滤（否则 NOTAL 的统计会凭空变少）；
3. 区间条件固定带 `chr IS NOT NULL`（B 侧未比对区没有参考坐标）。
"""

from __future__ import annotations

import pytest

from panvariome.sv import filter as F


def test_type_vocabulary_matches_r():
    assert len(F.ALL_TYPES) == 20
    assert len(F.STRUCTURAL_TYPES) == 19
    assert F.ALL_TYPES[0] == "SYN"
    assert F.ALL_TYPES[-1] == "NOTAL"
    assert "SNP" in F.ALL_TYPES and "SNP" not in F.STRUCTURAL_TYPES
    # 显示顺序：SR -> ShV -> AL -> NOTAL
    assert F.ALL_TYPES.index("HDR") < F.ALL_TYPES.index("SNP") < F.ALL_TYPES.index("SYNAL")


@pytest.mark.parametrize(
    ("type_name", "expected"),
    [
        ("DEL", "ShV"),
        ("INS", "ShV"),
        ("SNP", "ShV"),
        ("TRANS", "SR"),
        ("INVTR", "SR"),
        ("SYNAL", "AL"),
        ("INVDPAL", "AL"),
        ("NOTAL", "NOTAL"),
        ("UNKNOWN_TYPE", "其他"),
        ("", "其他"),
        (None, "其他"),
    ],
)
def test_class_of(type_name, expected):
    assert F.class_of(type_name) == expected


def test_where_clause_default_only_requires_chr():
    sql, params = F.where_clause()
    assert sql == "chr IS NOT NULL"
    assert params == []


def test_where_clause_order_and_params():
    sql, params = F.where_clause(["DEL", "INS"], 50, 1000)
    assert sql == "chr IS NOT NULL AND type IN (?, ?) AND len >= ? AND len <= ?"
    assert params == ["DEL", "INS", 50.0, 1000.0]


def test_where_clause_alias():
    sql, _ = F.where_clause(["DEL"], alias="s")
    assert sql == "s.chr IS NOT NULL AND s.type IN (?)"


def test_where_clause_skips_non_finite_bounds():
    sql, params = F.where_clause(["DEL"], float("nan"), float("inf"))
    assert sql == "chr IS NOT NULL AND type IN (?)"
    assert params == ["DEL"]


def test_empty_types_means_no_type_filter():
    sql, params = F.where_clause([])
    assert sql == "chr IS NOT NULL"
    assert params == []


def test_string_type_is_not_split_into_characters():
    spec = F.FilterSpec.from_values("DEL")
    assert spec.types == ("DEL",)


def test_is_active_all_types_with_default_length_is_false():
    # 默认视图：全选 + 不限长度 -> 未过滤（走预聚合表）
    assert F.is_active(F.ALL_TYPES, 1, None) is False
    assert F.is_active(None, None, None) is False


def test_is_active_len_min_above_one():
    assert F.is_active(F.ALL_TYPES, 50, None) is True
    assert F.is_active(F.ALL_TYPES, 1.0001, None) is True


def test_is_active_len_max_alone():
    assert F.is_active(F.ALL_TYPES, 1, 1_000_000) is True


def test_is_active_subset_of_types():
    assert F.is_active(["DEL"], 1, None) is True
    # 顺序不同但集合相同 -> 仍算未过滤（R 用 setequal）
    assert F.is_active(list(reversed(F.ALL_TYPES)), 1, None) is False


def test_unknown_types_reported_but_not_fatal():
    spec = F.FilterSpec.from_values(["DEL", "DELX"])
    assert spec.unknown_types() == ["DELX"]
    sql, params = spec.where_clause()
    assert params == ["DEL", "DELX"]


def test_describe():
    assert F.FilterSpec.from_values().describe().startswith("未过滤")
    assert "DEL" in F.FilterSpec.from_values(["DEL"], 50).describe()


def test_region_overlap_clause_uses_intersection_semantics():
    # 跨窗口边界的 SV 也要算进来：start <= win_end AND end >= win_start
    sql, params = F.region_overlap_clause("BnaA01G001", 1000, 2000)
    assert sql == "chr = ? AND start <= ? AND end >= ?"
    assert params == ["BnaA01G001", 2000, 1000]


# =============================================================================
# 逗号/分号分隔的类型串（回归：曾经被整体当成一个类型，静默返回 0 条）
# =============================================================================
def test_from_values_splits_comma_string():
    spec = F.FilterSpec.from_values(types="DEL,INS")
    assert spec.types == ("DEL", "INS")


def test_from_values_splits_semicolon_and_spaces():
    assert F.FilterSpec.from_values(types="DEL; INS , INV").types == ("DEL", "INS", "INV")


def test_from_values_single_type_still_works():
    assert F.FilterSpec.from_values(types="DEL").types == ("DEL",)


def test_from_values_empty_string_means_no_filter():
    assert F.FilterSpec.from_values(types="").types is None
    assert F.FilterSpec.from_values(types="  ,  ").types is None


def test_from_values_dedupes():
    assert F.FilterSpec.from_values(types="DEL,DEL,INS").types == ("DEL", "INS")

"""SV 类型词表与过滤口径。

R 源
----
`R/syri_io.R`  SYRI_SR / SYRI_AL / SYRI_SHV / SYRI_CLASS_OF / SYRI_TYPE_LABEL /
              SYRI_TYPE_DISPLAY_ORDER / SYRI_UNPLACED
`R/gb_util.R`  GB_DROP_SNP / GB_ALL_TYPES / GB_STRUCTURAL_TYPES / GB_FACET_* / GB_MATRIX_*
`R/query.R`    .gb_filter_where() / gb_filter_active()

三条必须保留的「反直觉」规则
--------------------------
1. **勾选全部 20 类 = 未过滤**：否则默认全选会退化成全表扫描（7700 万行）；
2. **len_min <= 1 且无上限 = 未过滤**：这样「把范围设成 1 到不限」不会意外改变 NOTAL
   的数字（B 侧未比对区没有长度，一旦过滤就被排除）；
3. **区间查询固定带 `chr IS NOT NULL`**：B 侧未比对区没有参考坐标，必须排除。

这里只放「口径」，不放 SQL 之外的计算；所有函数对空值/NaN 的处理都与 R 对齐并有测试。
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Iterable, Sequence

from panvariome.config import as_bool
from panvariome.logging import get_logger

log = get_logger(__name__)

# =============================================================================
# 类型词表（20 类）
# =============================================================================

#: 结构重排（SR）
SYRI_SR: tuple[str, ...] = ("SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP", "HDR")
#: 比对块（AL）
SYRI_AL: tuple[str, ...] = ("SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL")
#: 短变异（ShV）
SYRI_SHV: tuple[str, ...] = ("SNP", "INS", "DEL", "CPG", "CPL", "TDM")

#: 大类顺序（R 版 factor levels，含「其他」兜底）
SYRI_CLASS_LEVELS: tuple[str, ...] = ("SR", "AL", "ShV", "NOTAL", "其他")

#: 类型 -> 大类；词表外一律「其他」（Q5：不丢弃、不报错）
CLASS_OF: dict[str, str] = {
    **{t: "SR" for t in SYRI_SR},
    **{t: "AL" for t in SYRI_AL},
    **{t: "ShV" for t in SYRI_SHV},
    "NOTAL": "NOTAL",
}

#: 界面显示名（与 R 版逐字一致，含中文说明）
TYPE_LABEL: dict[str, str] = {
    "SYN": "SYN 共线性区",
    "INV": "INV 倒位",
    "TRANS": "TRANS 易位",
    "INVTR": "INVTR 倒位易位",
    "DUP": "DUP 重复",
    "INVDP": "INVDP 倒位重复",
    "HDR": "HDR 高分化区",
    "SYNAL": "SYNAL 共线性比对",
    "INVAL": "INVAL 倒位比对",
    "TRANSAL": "TRANSAL 易位比对",
    "INVTRAL": "INVTRAL 倒位易位比对",
    "DUPAL": "DUPAL 重复比对",
    "INVDPAL": "INVDPAL 倒位重复比对",
    "SNP": "SNP 单碱基变异",
    "INS": "INS 插入",
    "DEL": "DEL 缺失",
    "CPG": "CPG 拷贝增加",
    "CPL": "CPL 拷贝丢失",
    "TDM": "TDM 串联重复",
    "NOTAL": "NOTAL 未比对区",
}

#: 界面勾选框顺序：先结构重排，再短变异，再比对块，最后未比对区（共 20 类）
TYPE_DISPLAY_ORDER: tuple[str, ...] = (*SYRI_SR, *SYRI_SHV, *SYRI_AL, "NOTAL")

#: 长度密度曲线默认勾选
DEFAULT_TYPES: tuple[str, ...] = ("DUP", "INS", "DEL", "INV", "TRANS")

#: B 侧未比对区在按染色体汇总时的占位标签
UNPLACED: str = "(B侧未比对)"

#: 目录扫描的默认文件名模式
DEFAULT_PATTERN: str = r"\.out$"


def class_of(type_value: str | None) -> str:
    """类型 -> 大类；未知类型与缺失值都归「其他」（Q5）。"""
    if type_value is None:
        return "其他"
    return CLASS_OF.get(str(type_value), "其他")


def class_of_many(values: Iterable[str | None]) -> list[str]:
    """批量版本，避免 polars/Series 侧逐值调用 Python 函数时的歧义。"""
    return [class_of(v) for v in values]


# =============================================================================
# 分析口径开关
# =============================================================================

def drop_snp_from_env(default: bool = True) -> bool:
    """`GB_DROP_SNP` 的解析结果（默认丢弃 SNP，只有明确写假值才保留）。"""
    return as_bool(os.environ.get("GB_DROP_SNP"), default=default)


#: 是否把 SNP 排除在分析范围外。模块导入时读一次，与 R 版 `GB_DROP_SNP` 的行为一致。
DROP_SNP: bool = drop_snp_from_env()

#: 全部 20 类
ALL_TYPES: tuple[str, ...] = TYPE_DISPLAY_ORDER

#: 结构变异预设 = 除 SNP 外 19 类
STRUCTURAL_TYPES: tuple[str, ...] = tuple(t for t in TYPE_DISPLAY_ORDER if t != "SNP")

# =============================================================================
# 分面 / 矩阵预算（P5 绘图用，先集中定义，避免散落 magic number）
# =============================================================================

FACET_MIN_PX: int = 170        # 每个基因分面的最低可读高度
FACET_MAX_GENES: int = 12      # 一张图最多分面多少个基因
FACET_MAX_PX: int = 2400       # 单张图像素高度硬上限
MATRIX_ROW_PX: int = 16        # 存在/缺失矩阵每行 SV 的高度
MATRIX_MAX_ROWS: int = 120     # 矩阵图最多画多少行 SV

# =============================================================================
# 过滤条件
# =============================================================================

@dataclass(frozen=True, slots=True)
class FilterSpec:
    """一次查询的过滤条件。

    `types=None` 或空序列表示「不限类型」；`len_min=1`（或不传）且 `len_max=None`
    表示「不限长度」。这两条判定与 R 版 `.gb_filter_where` / `gb_filter_active` 一致。
    """

    types: tuple[str, ...] | None = None
    len_min: float | None = None
    len_max: float | None = None

    # ---- 构造 ----------------------------------------------------------------
    @classmethod
    def from_values(
        cls,
        types: Sequence[str] | str | None = None,
        len_min: float | int | None = None,
        len_max: float | int | None = None,
    ) -> "FilterSpec":
        """接受 list/str/标量等宽松输入；字符串会按单类型处理而不是逐字符拆开。"""
        if types is None:
            tup: tuple[str, ...] | None = None
        elif isinstance(types, str):
            # 字符串按**逗号/分号/空白**拆开。CLI 的 --types 文档写的是
            # 「逗号分隔」，但这里原先整体当成一个类型，导致
            # `--types DEL,INS` 静默返回 0 条 —— 是实打实的缺陷，已修。
            import re as _re

            parts = [p.strip() for p in _re.split(r"[,;\s]+", types) if p.strip()]
            tup = tuple(dict.fromkeys(parts)) or None
        else:
            tup = tuple(dict.fromkeys(str(t) for t in types)) or None
        return cls(
            types=tup,
            len_min=None if len_min is None else float(len_min),
            len_max=None if len_max is None else float(len_max),
        )

    # ---- 判定 ----------------------------------------------------------------
    def where_clause(self, *, alias: str | None = None) -> tuple[str, list[object]]:
        """生成 SQL 片段与参数列表。

        始终以 `chr IS NOT NULL` 开头（B 侧未比对区没有参考坐标，必须排除），
        与 R 版 `.gb_filter_where` 逐字一致：条件的**出现顺序**也保持一致，
        这样 explain 出来的执行计划可与 R 版对照。
        """
        prefix = f"{alias}." if alias else ""
        conds = [f"{prefix}chr IS NOT NULL"]
        params: list[object] = []

        if self.types:
            marks = ", ".join("?" for _ in self.types)
            conds.append(f"{prefix}type IN ({marks})")
            params.extend(self.types)

        if self.len_min is not None and math.isfinite(self.len_min):
            conds.append(f"{prefix}len >= ?")
            params.append(float(self.len_min))

        if self.len_max is not None and math.isfinite(self.len_max):
            conds.append(f"{prefix}len <= ?")
            params.append(float(self.len_max))

        return " AND ".join(conds), params

    def is_active(self) -> bool:
        """是否真的在过滤；`False` 时上层应走预聚合表而不是扫 `sv`。"""
        has_len = (
            (self.len_min is not None and math.isfinite(self.len_min) and self.len_min > 1)
            or (self.len_max is not None and math.isfinite(self.len_max))
        )
        has_type = bool(self.types) and set(self.types) != set(ALL_TYPES)
        return has_len or has_type

    # ---- 校验 ----------------------------------------------------------------
    def unknown_types(self) -> list[str]:
        """词表之外的类型（多半是拼写错误）；只提示，不改变 SQL 行为。"""
        if not self.types:
            return []
        known = set(ALL_TYPES) | {"其他"}
        return [t for t in self.types if t not in known]

    def describe(self) -> str:
        """给人看的一行摘要（日志/CLI 用）。"""
        if not self.is_active():
            return "未过滤（全部类型，全长度）"
        parts: list[str] = []
        if self.types and set(self.types) != set(ALL_TYPES):
            shown = ", ".join(self.types[:6])
            more = "" if len(self.types) <= 6 else f" 等 {len(self.types)} 类"
            parts.append(f"类型 {shown}{more}")
        if self.len_min is not None and self.len_min > 1:
            parts.append(f"len >= {self.len_min:g}")
        if self.len_max is not None:
            parts.append(f"len <= {self.len_max:g}")
        return "；".join(parts) if parts else "未过滤（全部类型，全长度）"


def where_clause(
    types: Sequence[str] | str | None = None,
    len_min: float | int | None = None,
    len_max: float | int | None = None,
    *,
    alias: str | None = None,
) -> tuple[str, list[object]]:
    """函数式入口，等价于 `FilterSpec.from_values(...).where_clause()`。"""
    return FilterSpec.from_values(types, len_min, len_max).where_clause(alias=alias)


def is_active(
    types: Sequence[str] | str | None = None,
    len_min: float | int | None = None,
    len_max: float | int | None = None,
) -> bool:
    """函数式入口，等价于 `FilterSpec.from_values(...).is_active()`。"""
    return FilterSpec.from_values(types, len_min, len_max).is_active()


def region_overlap_clause(gene_id: str, win_start: int, win_end: int,
                          *, alias: str | None = None) -> tuple[str, list[object]]:
    """基因窗口查询的区间条件。

    R 版 `gb_gene_query` 用 `chr = ? AND start <= win_end AND end >= win_start`：
    注意是 **半开区间语义上的「相交」判定**，不是 `start >= win_start & end <= win_end`，
    所以跨窗口边界的 SV 也会被算进来。
    """
    prefix = f"{alias}." if alias else ""
    sql = (f"{prefix}chr = ? AND {prefix}start <= ? AND {prefix}end >= ?")
    return sql, [gene_id, int(win_end), int(win_start)]


__all__ = [
    "SYRI_SR", "SYRI_AL", "SYRI_SHV", "SYRI_CLASS_LEVELS", "CLASS_OF",
    "TYPE_LABEL", "TYPE_DISPLAY_ORDER", "DEFAULT_TYPES", "UNPLACED", "DEFAULT_PATTERN",
    "ALL_TYPES", "STRUCTURAL_TYPES", "DROP_SNP", "drop_snp_from_env",
    "FACET_MIN_PX", "FACET_MAX_GENES", "FACET_MAX_PX", "MATRIX_ROW_PX", "MATRIX_MAX_ROWS",
    "class_of", "class_of_many", "FilterSpec", "where_clause", "is_active",
    "region_overlap_clause",
]

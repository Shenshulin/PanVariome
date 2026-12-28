"""参考基因家族锚定的 RBH（**兼容薄封装**，P6 遗留路径）。

**2026-11-19 起实现已迁至 `panvariome.homology.family.og_family`**
（用户决策 4：Module B 的 `homology/family` 取代 `pangenome/family.py`，
后者只保留兼容层）。本文件不再包含任何算法实现，只做 re-export：

* 模块路径 `panvariome.pangenome.family` 与全部历史符号保持不变，
  P6 的 27 项 R 黄金值测试（`test_og_golden.py` / `test_og_small.py`）
  继续按原样 `from panvariome.pangenome import family as F2` 通过；
* `__all__` 逐字沿用原实现，`from ... import *` 行为不变；
* 连 `__all__` 之外的历史私有名（`_make_unique` / `write` / `_fmt` …）
  也显式导出，并由 `__getattr__` 兜底，避免任何旧调用方断链。

新代码请直接用：

* OG 家族检索实现 → `panvariome.homology.family.og_family`
* Module B → OG 的统一接口 → `panvariome.homology.summary.og_bridge`
"""

from __future__ import annotations

from panvariome.homology.family import og_family as _impl
from panvariome.homology.family.og_family import (  # noqa: F401
    # 常量
    BH_COLS, RBH_CLASSES, HITS_COLUMNS, SUMMARY_COLUMNS, DEFAULT_PARAMS,
    RESULTS_DIRNAME,
    # 类型
    FamilyUnavailableError, Aligner, FamilyResult,
    # 公共函数
    fa_safe, empty_bh, empty_hits, classify, summary, matrix, methods,
    params, read_results, compute, write,
    # 历史私有名（测试与旧调用方在用，不进 __all__ 但必须可访问）
    _locale_first, _to_num, _round, _make_unique, _write_tsv, _isna, _fmt,
)

#: 与原实现逐字一致（不要在此新增名字，`from ... import *` 的契约不能变）
__all__ = list(_impl.__all__)


def __getattr__(name: str):  # pragma: no cover - 兼容兜底
    """任何遗漏的模块级名字都委托给实现模块。"""
    try:
        return getattr(_impl, name)
    except AttributeError:
        raise AttributeError(
            f"module {__name__!r} has no attribute {name!r}") from None


def __dir__() -> list[str]:  # pragma: no cover
    return sorted(set(globals()) | set(dir(_impl)))

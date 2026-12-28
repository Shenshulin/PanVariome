"""`pangenome/family.py` 转薄封装后的兼容性守门测试（用户决策 4）。

保证：实现迁到 `homology.family.og_family` 后，旧路径的**全部**符号仍可用、
`__all__` 逐字不变、且薄封装里确实没有再留一份算法实现。
"""

from __future__ import annotations

from pathlib import Path

from panvariome.homology.family import og_family as impl
from panvariome.pangenome import family as compat


def test_all_is_identical_to_implementation():
    assert compat.__all__ == impl.__all__
    assert compat.__all__ == [
        "BH_COLS", "RBH_CLASSES", "HITS_COLUMNS", "SUMMARY_COLUMNS", "DEFAULT_PARAMS",
        "RESULTS_DIRNAME", "FamilyUnavailableError", "Aligner", "FamilyResult",
        "fa_safe", "empty_bh", "empty_hits", "classify", "summary", "matrix", "methods",
        "params", "read_results", "compute",
    ]


def test_every_exported_symbol_is_the_same_object():
    for name in compat.__all__:
        assert getattr(compat, name) is getattr(impl, name), name


def test_historical_private_names_still_reachable():
    # 测试与旧调用方直接用 F2._make_unique / F2.write，不在 __all__ 里但不能断
    for name in ("_make_unique", "write", "_fmt", "_write_tsv",
                 "_locale_first", "_to_num", "_round", "_isna"):
        assert getattr(compat, name) is getattr(impl, name), name


def test_dir_falls_back_to_implementation():
    assert "np" in dir(compat)          # 实现模块的模块级依赖也能兜底访问
    assert compat.np is impl.np


def test_classify_behaviour_is_unchanged():
    """薄封装不得改变任何数值：空输入经兼容路径与实现路径结果一致。"""
    fwd = compat.empty_bh()
    rev = compat.empty_bh()
    got = compat.classify(fwd, rev, ["r1"], rbh_mode="family")
    want = impl.classify(compat.empty_bh(), compat.empty_bh(), ["r1"],
                         rbh_mode="family")
    hits, n_filtered = got
    # 只比「兼容路径 == 实现路径」，不硬套列名（classify 自有列序，别猜）
    assert list(hits.columns) == list(want[0].columns)
    assert hits.equals(want[0])
    assert n_filtered == want[1] == 0
    assert len(hits) == 0


def test_compat_module_has_no_algorithm_implementation():
    src = Path(compat.__file__).read_text(encoding="utf-8")
    for marker in ("def classify(", "def compute(", "def summary(",
                   "def matrix(", "import numpy", "import pandas"):
        assert marker not in src, f"薄封装里不该再有实现：{marker}"
    assert "from panvariome.homology.family import og_family" in src


def test_implementation_importable_from_homology_family():
    assert impl.__name__ == "panvariome.homology.family.og_family"
    assert impl.RBH_CLASSES == ("strict", "family", "forward_only")

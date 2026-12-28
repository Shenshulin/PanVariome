"""结构图几何的单测（不依赖真实库）。

黄金比对（`test_struct_golden.py`）证明「和 R 一样」；这里补的是**不需要库**的
边界行为，让快测试（无真实数据的环境）也能覆盖 P6：

* `pick_divergent` 的降级与同分排序；
* `structure_n_rows` 的封顶与未知样本；
* `structure_geometry` 的行坐标、2 px 渲染下限、x 范围、行标签文案；
* 空数据时的占位图（不能抛异常）。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from panvariome.visualization.genome import (
    EXON_HALF_H,
    GB_STRUCT_ROW_PX,
    pick_divergent,
    plot_gene_structure,
    structure_geometry,
    structure_n_rows,
)


def _stats(rows: list[dict]) -> pd.DataFrame:
    base = {"primary_chr": "chr1", "span_ref": 1000.0, "chrB": "chr1",
            "blocks": "SYNAL", "n_block": 1, "reason": "no aligned block"}
    out = []
    for r in rows:
        d = {**base, "anchor": 100.0, "span_qry": 1000.0, "cov_pct": 100.0,
             "status": "ok"}
        d.update(r)
        out.append(d)
    return pd.DataFrame(out)


def _data(stats=None, pieces=None, absent=None) -> dict:
    win = pd.DataFrame([{
        "Gene": "g1", "chr": "chr1", "gene_start": 1000, "gene_end": 1999,
        "strand": "+", "win_start": 0, "win_end": 3999,
    }])
    exons = pd.DataFrame({
        "Gene": ["g1", "g1"], "exon_id": [1, 2],
        "start": [1000, 1800], "end": [1100, 1900], "len": [101, 101],
        "kind": ["CDS", "CDS"],
    })
    return {"window": win, "exons": exons, "stats": stats,
            "pieces": pieces, "absent": absent}


def _pieces(rows: list[dict]) -> pd.DataFrame:
    base = {"ref_start": 0, "ref_end": 0, "block": "SYNAL", "chrB": "chr1",
            "reversed": False, "on_primary": True}
    out = []
    for r in rows:
        d = {**base}
        d.update(r)
        out.append(d)
    return pd.DataFrame(out)


# =============================================================================
# pick_divergent
# =============================================================================

def test_pick_divergent_prefers_big_span_change():
    stats = _stats([
        {"sample": "same", "span_qry": 1000.0},
        {"sample": "short", "span_qry": 500.0},
        {"sample": "long", "span_qry": 2000.0},
    ])
    got = pick_divergent(stats, 2)
    assert got == ["long", "short"] or got == ["short", "long"]
    assert "same" not in got


def test_pick_divergent_skips_absent_rows():
    stats = _stats([
        {"sample": "dead", "status": "absent", "anchor": float("nan"),
         "cov_pct": 0.0, "span_qry": float("nan")},
        {"sample": "live", "span_qry": 900.0},
    ])
    assert pick_divergent(stats, 3) == ["live"]


def test_pick_divergent_drops_low_coverage_when_a_good_row_exists():
    """有 ≥60% 的行时，<60% 的行只算「大部分没比上」，不参与选样。"""
    stats = _stats([
        {"sample": "good", "cov_pct": 90.0, "span_qry": 1000.0},
        {"sample": "bad", "cov_pct": 20.0, "span_qry": 100.0},
    ])
    assert pick_divergent(stats, 3) == ["good"]


def test_pick_divergent_keeps_all_rows_when_none_reach_60():
    """一行都不到 60% 时**不裁列**（裁了就空了），仍按 score 排：覆盖率越低分越高。"""
    stats = _stats([
        {"sample": "b", "cov_pct": 20.0, "span_qry": 100.0},
        {"sample": "a", "cov_pct": 50.0, "span_qry": 100.0},
    ])
    assert pick_divergent(stats, 3) == ["b", "a"]


def test_pick_divergent_falls_back_when_stats_empty_of_ok():
    """一行 ok/partial 都没有时退化为「有记录的前 n 个」（让 absent 行也能画）。"""
    stats = _stats([
        {"sample": "x", "status": "absent", "anchor": float("nan"), "cov_pct": 10.0},
        {"sample": "y", "status": "absent", "anchor": float("nan"), "cov_pct": 30.0},
    ])
    assert pick_divergent(stats, 2) == ["y", "x"]


def test_pick_divergent_ties_use_c_locale():
    """同分时按 **C 序**（区分大小写）排，这是 data.table `DT[order()]` 的口径。"""
    stats = _stats([
        {"sample": "ganganF73", "span_qry": 1000.0},
        {"sample": "NY", "span_qry": 1000.0},
        {"sample": "darmor", "span_qry": 1000.0},
    ])
    assert pick_divergent(stats, 3) == ["NY", "darmor", "ganganF73"]


def test_pick_divergent_edge_inputs():
    assert pick_divergent(None) == []
    assert pick_divergent(pd.DataFrame(), 3) == []
    assert pick_divergent(_stats([{"sample": "a"}]), 0) == []
    assert pick_divergent(_stats([{"sample": "a"}]), -1) == []
    # 非数值 n 退回默认 3
    stats = _stats([{"sample": f"s{i}", "span_qry": 1000.0 + i} for i in range(5)])
    assert len(pick_divergent(stats, None)) == 3  # type: ignore[arg-type]


# =============================================================================
# structure_n_rows
# =============================================================================

def test_structure_n_rows_counts_reference_row():
    data = _data(stats=_stats([{"sample": "a"}, {"sample": "b"}]))
    assert structure_n_rows(data, ["a"], 16) == 2
    assert structure_n_rows(data, ["a", "b"], 16) == 3
    assert structure_n_rows(data, None, 16) == 3      # ref + 自动挑 2 个
    assert structure_n_rows(data, ["a"], 1) == 1      # 只留参考行
    assert structure_n_rows(data, ["a", "b"], 2) == 2


def test_structure_n_rows_without_stats():
    assert structure_n_rows(_data(stats=None)) == 1
    assert structure_n_rows(None) == 1


def test_structure_n_rows_ignores_unknown_samples():
    data = _data(stats=_stats([{"sample": "a"}]))
    assert structure_n_rows(data, ["zzz"], 16) == 1
    assert structure_n_rows(data, ["zzz", "a", "a"], 16) == 2


# =============================================================================
# structure_geometry
# =============================================================================

def test_geometry_rows_and_axis():
    data = _data(
        stats=_stats([{"sample": "a"}, {"sample": "b"}]),
        pieces=_pieces([
            {"sample": "a", "exon_id": 1, "q_start": 5000, "q_end": 5100},
            {"sample": "a", "exon_id": 2, "q_start": 5800, "q_end": 5900},
        ]),
    )
    geo = structure_geometry(data)
    assert geo is not None
    assert geo["rows"] == ["ZS11", "a", "b"]
    assert geo["n_row"] == 3
    # 参考行 y=0，其后逐行 +1
    assert geo["ref"]["y"].tolist() == [0.0, 0.0]
    row = geo["row"]
    assert row is not None
    assert set(row["y"].unique()) == {1.0}            # 只有 a 有投影片段
    # 行内坐标 = query 坐标 − anchor（anchor 取 stats 的 100）
    first = row.loc[row["exon_id"] == 1].iloc[0]
    assert first["x1"] == pytest.approx(4900.0)
    assert first["x2"] == pytest.approx(5000.0)


def test_geometry_exon_render_floor():
    """2 px 渲染下限：窄外显子也要有可见宽度（`glen / plot_px * 2`）。"""
    data = _data(stats=_stats([{"sample": "a"}]))
    geo = structure_geometry(data, plot_px=1000.0)
    assert geo is not None
    assert geo["min_bp"] == pytest.approx((1999 - 1000 + 1) / 1000.0 * 2.0)
    # 外显子 len = 101 bp，但矩形宽取 x2 - x1 = end - start = 100（R 的 `x1 + w` 口径）
    assert geo["ref"]["w"].tolist() == [100.0, 100.0]


def test_geometry_reversed_piece_marks_inverted_band():
    data = _data(
        stats=_stats([
            {"sample": "inv", "span_qry": 100.0, "cov_pct": 99.0},
            {"sample": "fwd", "cov_pct": 10.0},
        ]),
        pieces=_pieces([
            {"sample": "inv", "exon_id": 1, "q_start": 900, "q_end": 800,
             "reversed": True},
            {"sample": "inv", "exon_id": 2, "q_start": 1000, "q_end": 1100},
        ]),
    )
    geo = structure_geometry(data, samples=["inv"])
    assert geo is not None
    row = geo["row"]
    assert row is not None and len(row) == 2
    assert bool(row.loc[row["exon_id"] == 1, "reversed"].iloc[0]) is True
    # 倒位标记是**整条带**的：相邻两行里任何一个外显子反向，这条梯形带就整体换色
    # （R 版 `is_rev <- any(mm$rev)`），所以这里全部为 True 才对
    poly = geo["poly"]
    assert poly is not None
    assert bool(poly["rev"].all())
    rail = geo["rail"]
    assert rail is not None and rail.iloc[0]["lab"] == "inverted block"


def test_geometry_collinear_band_is_not_marked_inverted():
    data = _data(
        stats=_stats([{"sample": "fwd", "cov_pct": 99.0}]),
        pieces=_pieces([
            {"sample": "fwd", "exon_id": 1, "q_start": 5000, "q_end": 5100},
            {"sample": "fwd", "exon_id": 2, "q_start": 5800, "q_end": 5900},
        ]),
    )
    geo = structure_geometry(data, samples=["fwd"])
    assert geo is not None
    poly = geo["poly"]
    assert poly is not None
    assert not bool(poly["rev"].any())
    assert geo["rail"] is None


def test_geometry_translocated_is_pinned_to_reference():
    """易位片段的 x 位置取**参考行**外显子区间，不是 query 坐标。"""
    data = _data(
        stats=_stats([{"sample": "tr", "primary_chr": "chr2", "cov_pct": 99.0}]),
        pieces=_pieces([
            {"sample": "tr", "exon_id": 1, "q_start": 5000, "q_end": 5100,
             "block": "TRANSAL", "chrB": "chr2", "on_primary": False},
        ]),
    )
    geo = structure_geometry(data, samples=["tr"])
    assert geo is not None
    mark = geo["mark"]
    assert mark is not None
    assert mark.iloc[0]["mark_kind"] == "trans"
    # 参考外显子 1 是 1000–1100，行内坐标 0–100
    assert mark.iloc[0]["x1"] == pytest.approx(0.0)
    assert mark.iloc[0]["x2"] == pytest.approx(100.0)


def test_geometry_absent_mark_uses_reference_position():
    data = _data(
        stats=_stats([{"sample": "miss", "cov_pct": 99.0, "reason": "NOTAL"}]),
        absent=pd.DataFrame({"sample": ["miss"], "exon_id": [2]}),
        pieces=_pieces([{"sample": "miss", "exon_id": 1,
                         "q_start": 5000, "q_end": 5100}]),
    )
    geo = structure_geometry(data, samples=["miss"])
    assert geo is not None
    mark = geo["mark"]
    assert mark is not None
    assert mark.iloc[0]["mark_kind"] == "absent"
    assert mark.iloc[0]["exon_id"] == 2
    assert "NOTAL" in mark.iloc[0]["tip"]


def test_geometry_ylab_text():
    data = _data(
        stats=_stats([
            {"sample": "ok1", "span_qry": 995.0},
            {"sample": "part", "span_qry": 800.0, "cov_pct": 81.4,
             "status": "partial"},
            {"sample": "gone", "status": "absent", "anchor": float("nan"),
             "cov_pct": 0.0, "span_qry": float("nan"), "reason": "NOTAL"},
        ]),
    )
    geo = structure_geometry(data, samples=["ok1", "part", "gone"])
    assert geo is not None
    ylab = geo["ylab"]
    assert ylab[0] == "ZS11 (ref)\n1,000 bp"
    assert ylab[1] == "ok1\n995 bp"
    assert ylab[2] == "part\n800 bp \u00b7 81% aligned"
    assert ylab[3] == "gone\nabsent \u00b7 NOTAL"


def test_geometry_ref_name_is_excluded_from_rows():
    """参考名与某个材料同名时，那一行只能是参考行。"""
    data = _data(stats=_stats([{"sample": "ZS11"}, {"sample": "other"}]))
    geo = structure_geometry(data, samples=["ZS11", "other"])
    assert geo is not None
    assert geo["rows"] == ["ZS11", "other"]
    assert geo["sel"] == ["other"]


def test_geometry_bad_numbers_fall_back():
    data = _data(stats=_stats([{"sample": "a"}]))
    geo = structure_geometry(data, diff_min=float("nan"), plot_px=10)
    assert geo is not None
    assert geo["diff_min"] == 50.0
    assert geo["plot_px"] == 880.0


def test_geometry_without_exons_or_blocks():
    geo = structure_geometry({"window": _data()["window"], "exons": None,
                              "stats": None, "pieces": None, "absent": None})
    assert geo is not None
    assert geo["n_row"] == 1
    assert geo["ref"] is not None and len(geo["ref"]) == 0
    assert geo["poly"] is None and geo["row"] is None


# =============================================================================
# plot 入口
# =============================================================================

def test_plot_gene_structure_returns_figure():
    plt = pytest.importorskip("matplotlib.pyplot")
    data = _data(
        stats=_stats([{"sample": "a"}]),
        pieces=_pieces([{"sample": "a", "exon_id": 1, "q_start": 5000, "q_end": 5100}]),
    )
    fig = plot_gene_structure(data)
    assert fig is not None
    assert fig.axes, "至少要有一个坐标轴"
    # 行数决定画布高度
    expect = max(3.4, (2 * GB_STRUCT_ROW_PX + 190) / 100.0)
    assert fig.get_size_inches()[1] == pytest.approx(expect)
    plt.close(fig)


def test_plot_gene_structure_empty_paths():
    plt = pytest.importorskip("matplotlib.pyplot")
    for arg in (None, {"window": _data()["window"], "exons": None}):
        fig = plot_gene_structure(arg)
        assert fig is not None
        plt.close(fig)
    fig = plot_gene_structure(_data())
    assert fig is not None
    plt.close(fig)


def test_exon_half_height_matches_r():
    """`h_ex = 0.115` 是 R 版写死的，改了外显子方块高度就会和图注对不上。"""
    assert EXON_HALF_H == pytest.approx(0.115)

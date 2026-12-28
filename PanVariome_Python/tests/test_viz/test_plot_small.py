"""绘图模块的单测：几何计算、分面决策、空状态、导出。

黄金比对在 `test_plot_golden.py`；这里只用固定的小 DataFrame 验「口径没写反、
边界不崩」，不依赖真实库。小表内容与真实数据结构同构，不是随机数。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from panvariome.visualization import export, genome, heatmap, layout, stats


# -----------------------------------------------------------------------------
# 固定小数据
# -----------------------------------------------------------------------------

def _window(gene: str = "g1", start: int = 1000, end: int = 2000, flank: int = 100) -> pd.DataFrame:
    return pd.DataFrame([{
        "Gene": gene, "chr": "chr1", "gene_start": start, "gene_end": end,
        "strand": "+", "win_start": start - flank, "win_end": end + flank,
    }])


def _events(rows: list[tuple]) -> pd.DataFrame:
    """(sample, type, start, end, len, region, n_rec)"""
    return pd.DataFrame(
        [{"Gene": "g1", "chr": "chr1", "sample": s, "type": t, "start": a, "end": b,
          "len": ln, "region": r, "n_rec": n}
         for s, t, a, b, ln, r, n in rows]
    )


def _segments() -> pd.DataFrame:
    return pd.DataFrame([
        {"start": 1100, "end": 1200, "kind": "CDS", "Gene": "g1"},
        {"start": 1300, "end": 1350, "kind": "5' UTR", "Gene": "g1"},
    ])


# -----------------------------------------------------------------------------
# INS/DEL 几何
# -----------------------------------------------------------------------------

def test_insdel_geometry_true_scale_and_one_px_floor():
    """DEL 画真实宽度；INS（start==end）至少占 1 px。"""
    data = {
        "window": _window(), "segments": _segments(), "all_samples": ["A", "B"],
        "events": _events([
            ("A", "DEL", 1200, 1500, 300, "CDS", 1),
            ("B", "INS", 1400, 1400, 1, "Intron", 1),
        ]),
    }
    geo = genome.insdel_geometry(data, plot_px=880)
    assert geo is not None
    ev = geo["events"].set_index("type")
    bp_per_px = (2100 - 900) / 880
    assert ev.loc["DEL", "x1"] == 1200
    assert ev.loc["DEL", "x2"] == 1500
    assert ev.loc["DEL", "w_px"] == pytest.approx(300 / bp_per_px)
    # INS 是点插入：宽度被抬到 1 px，而不是 0
    assert ev.loc["INS", "w_px"] == pytest.approx(1.0)
    assert ev.loc["DEL", "lab"] == "-300 bp"
    assert ev.loc["INS", "lab"] == "+1 bp"


def test_insdel_geometry_clips_to_window():
    """越界的事件被裁到窗口内，坐标不会跑到窗外。"""
    data = {
        "window": _window(start=1000, end=2000, flank=0), "segments": _segments(),
        "all_samples": ["A"],
        "events": _events([("A", "DEL", 900, 2100, 1200, "Flank", 1)]),
    }
    geo = genome.insdel_geometry(data)
    row = geo["events"].iloc[0]  # type: ignore[index]
    assert row["x1"] == 1000
    assert row["x2"] == 2000


def test_insdel_lane_order_by_count_then_name():
    data = {
        "window": _window(), "segments": _segments(), "all_samples": ["b", "a", "c"],
        "events": _events([
            ("a", "DEL", 1200, 1300, 100, "CDS", 1),
            ("c", "DEL", 1200, 1300, 100, "CDS", 1),
            ("b", "INS", 1400, 1400, 5, "CDS", 1),
            ("b", "INS", 1410, 1410, 6, "CDS", 1),
        ]),
    }
    geo = genome.insdel_geometry(data, order_by="n")
    # b 有 2 条事件排第一；a、c 各 1 条，同数按名字
    assert list(geo["lanes"]) == ["b", "a", "c"]  # type: ignore[arg-type]
    assert geo["y_lab"][1] == "b (2)"  # type: ignore[index]
    by_name = genome.insdel_geometry(data, order_by="name")
    assert list(by_name["lanes"]) == ["a", "b", "c"]  # type: ignore[arg-type]


def test_insdel_only_event_and_empty():
    data = {
        "window": _window(), "segments": _segments(), "all_samples": ["a", "b"],
        "events": _events([("a", "DEL", 1200, 1300, 100, "CDS", 1)]),
    }
    assert genome.insdel_lanes(data) == 2
    assert genome.insdel_lanes(data, only_event=True) == 1
    assert list(genome.insdel_geometry(data, only_event=True)["lanes"]) == ["a"]  # type: ignore[index]

    empty = dict(data, events=None)
    geo_empty = genome.insdel_geometry(empty)
    assert geo_empty is not None
    assert len(geo_empty["events"]) == 0
    # 没有事件时图上给空状态；泳道数仍然成立（只是没东西可画）
    assert genome.insdel_lanes(empty) == 2


def test_insdel_label_picking_keeps_longest():
    """同一行挤在一起时，长事件的标注优先占位。"""
    rows = []
    for i in range(6):
        rows.append(("A", "DEL", 1200 + i * 2, 1200 + i * 2 + (100 + i), 100 + i, "CDS", 1))
    data = {"window": _window(), "segments": _segments(), "all_samples": ["A"],
            "events": _events(rows)}
    geo = genome.insdel_geometry(data)
    ev = geo["events"]  # type: ignore[index]
    # 只有最长的 4 条进入候选，最终能标上的更少
    assert int(ev["show_lab"].sum()) >= 1
    shown = ev.loc[ev["show_lab"].astype(bool), "len"].tolist()
    assert max(shown) == max(ev["len"])


# -----------------------------------------------------------------------------
# 矩阵网格
# -----------------------------------------------------------------------------

class _M:
    """最小 MatrixResult 替身（只要 mat / svs / n_sv / all_samples 四个字段）。"""

    def __init__(self, svs: pd.DataFrame, mat: pd.DataFrame, samples: list[str]):
        self.svs = svs
        self.mat = mat
        self.n_sv = len(svs)
        self.all_samples = samples


def _fake_matrix() -> _M:
    svs = pd.DataFrame({
        "Gene": ["g1", "g1", "g2"],
        "chr": ["chr1"] * 3,
        "cl": [1, 2, 3],
        "start": [100, 200, 300],
        "end": [110, 210, 310],
        "type": ["DEL", "INS", "DEL"],
        "sv_ord": [1, 2, 1],
        "label": ["DEL 100\u2013110", "INS 200\u2013210", "DEL 300\u2013310"],
    })
    mat = pd.DataFrame({
        "Gene": ["g1", "g2"],
        "cl": [1, 3],
        "sample": ["A", "B"],
        "sv_ord": [1, 1],
        "label": ["DEL 100\u2013110", "DEL 300\u2013310"],
    })
    return _M(svs, mat, ["A", "B"])


def test_matrix_grid_fills_absent_with_zero():
    info = heatmap.matrix_grid(_fake_matrix())
    grid = info["grid"]  # type: ignore[index]
    assert len(grid) == 3 * 2  # 3 簇 × 2 样本
    assert int(grid["present"].sum()) == 2
    absent = grid[(grid["Gene"] == "g1") & (grid["sv_ord"] == 2)]
    assert absent["present"].tolist() == [0, 0]


def test_matrix_grid_marks_column_order_and_labels():
    info = heatmap.matrix_grid(_fake_matrix(), all_samples=["B", "A"])
    assert list(info["samples"]) == ["B", "A"]  # type: ignore[arg-type]
    grid = info["grid"]  # type: ignore[index]
    # 行序按 svs 顺序（先 g1 后 g2）
    assert grid["Gene"].drop_duplicates().tolist() == ["g1", "g2"]


def test_matrix_grid_empty():
    assert heatmap.matrix_grid(None) is None
    empty = _M(pd.DataFrame(), pd.DataFrame(), [])
    assert heatmap.matrix_grid(empty) is None


# -----------------------------------------------------------------------------
# 分面决策
# -----------------------------------------------------------------------------

def test_gene_count_layout_single_gene_has_no_facet():
    summary = pd.DataFrame({
        "Gene": ["g1"] * 2, "sample": ["A", "B"], "type": ["DEL", "INS"], "n": [1, 2],
    })
    lay = genome.gene_count_layout(summary)
    assert lay["has_gene"] is False
    assert lay["title"] == "SVs overlapping the gene window, per sample"


def test_gene_count_layout_pooled_title():
    summary = pd.DataFrame({
        "sample": ["A", "B"], "type": ["DEL", "INS"], "n": [3, 4],
    })
    lay = genome.gene_count_layout(summary, pooled_genes=3)
    assert lay["pooled"] is True
    assert "3 gene windows pooled" in str(lay["subtitle"])
    assert lay["title"].startswith("SVs overlapping all query gene windows")


def test_gene_count_layout_drops_extra_genes():
    genes = [f"g{i}" for i in range(20)]
    summary = pd.DataFrame({
        "Gene": genes, "sample": ["A"] * 20, "type": ["DEL"] * 20, "n": [1] * 20,
    })
    lay = genome.gene_count_layout(summary)
    assert lay["has_gene"] is True
    assert lay["dropped"] == 20 - layout.FACET_MAX_GENES
    assert "narrow the query" in str(lay["subtitle"])


# -----------------------------------------------------------------------------
# 空状态与导出
# -----------------------------------------------------------------------------

@pytest.mark.parametrize("fn", [
    lambda: genome.plot_sharing(None),
    lambda: genome.plot_sample_class(None),
    lambda: genome.plot_sample_type(None),
    lambda: genome.plot_chr_heatmap(None),
    lambda: genome.plot_length_box(None),
    lambda: genome.plot_gene_counts(None),
    lambda: genome.plot_region(None),
    lambda: heatmap.plot_presence_matrix(None),
    lambda: stats.plot_density(None),
])
def test_empty_inputs_render_placeholder(fn):
    fig = fn()
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("No data" in t or "No SV" in t or "No gene" in t for t in texts)


def test_export_writes_each_format(tmp_path):
    fig = genome.plot_sharing(pd.DataFrame({"n_samples": [1, 2], "n_distinct": [5, 3]}))
    for suffix in (".svg", ".png", ".pdf"):
        out = export.save_figure(fig, tmp_path / f"x{suffix}", dpi=72, close=False)
        assert out.exists() and out.stat().st_size > 0


def test_export_rejects_unknown_format(tmp_path):
    fig = genome.plot_sharing(pd.DataFrame({"n_samples": [1], "n_distinct": [5]}))
    with pytest.raises(export.UnsupportedFormatError):
        export.save_figure(fig, tmp_path / "x.bmp")


def test_save_placeholder(tmp_path):
    out = export.save_placeholder(tmp_path / "empty.svg", "No SV in this window")
    assert out.exists()
    assert "No SV" in out.read_text(encoding="utf-8")


def test_save_table_is_bom_and_lf(tmp_path):
    df = pd.DataFrame({"Gene": ["g1"], "n": [1]})
    out = export.save_table(tmp_path / "t.csv", df)
    raw = out.read_bytes()
    assert raw.startswith(b"\xef\xbb\xbf")
    assert b"\r\n" not in raw


# -----------------------------------------------------------------------------
# 版式工具
# -----------------------------------------------------------------------------

def test_fmt_num_and_nice_len_edges():
    assert layout.fmt_num(0) == "0"
    assert layout.fmt_num(-1234.5) == "-1,234.5"
    assert layout.fmt_num(float("nan")) == "nan"
    assert layout.nice_len(0) == 1.0
    assert layout.nice_len(float("inf")) == 1.0
    assert layout.nice_len(0.9) == 0.5


def test_pick_labels_empty():
    assert layout.pick_labels([], [], []).size == 0


def test_facet_height_clamps():
    assert layout.facet_height(0) == 320
    assert layout.facet_height(1000) == layout.FACET_MAX_PX


def test_chr_levels_puts_unplaced_last():
    out = layout.chr_levels(["chr2", "(B侧未比对)", "chr1", None, "chr2"])
    assert out == ["chr1", "chr2", "(B侧未比对)"]


def test_bw_nrd0_matches_r_formula():
    """R: 0.9 * min(sd, IQR/1.34) * n^(-1/5)，n=2000 时带宽 ≈ 0.0458179。"""
    x = np.linspace(2.5, 2.8, 2000)
    bw = stats.bw_nrd0(x)
    sd = float(np.std(x, ddof=1))
    assert bw == pytest.approx(0.9 * sd * 2000 ** -0.2, rel=1e-12)


def test_length_density_skips_constant_lengths():
    res = stats.length_density_data({"A": {"DEL": [10.0] * 50}}, ["DEL"])
    assert res["data"] is None
    assert res["skipped"] == ["A/DEL"]


def test_length_density_types_required():
    res = stats.length_density_data({"A": {"DEL": [10.0, 20.0]}}, [])
    assert res["msg"] == "Select at least one SV type"

"""`visualization/syri_plots.py`（R/syri_plot.R 扫描页）的口径测试。

输入是固定构造的长表（格式与真实 `syri_bind_types()` / `region_summary()` 一致），
用来验证各分支的**数据处理口径**：mode、percent、分面、截断、过滤、排序、标签阈值。
这些是纯数据函数，不需要 R 环境，也不假装是 R 黄金值比对。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from panvariome.visualization import stats
from panvariome.visualization.syri_plots import (
    CHR_LEVELS, CLASS_LEVELS, REGION_MODES, TYPE_STACK_MODES,
    chr_distribution_data, class_composition_data, gene_overlap_data,
    plot_chr_distribution, plot_class_composition, plot_gene_overlap,
    plot_region_by_type, plot_type_heatmap, plot_type_stack,
    region_by_type_data, type_heatmap_data, type_stack_data,
)


@pytest.fixture(autouse=True)
def _close_figures():
    """绘图测试会累积 figure，跑完统一关掉，避免污染其它测试的 warning。"""
    yield
    import matplotlib.pyplot as plt

    plt.close("all")


@pytest.fixture
def long():
    """Sample / Class / Type / N 长表（两个样本、两种类型）。"""
    return pd.DataFrame({
        "Sample": ["S1", "S1", "S1", "S1", "S2", "S2", "S2", "S2"],
        "Class": ["SR", "SR", "ShV", "ShV", "SR", "SR", "ShV", "ShV"],
        "Type": ["DEL", "INS", "DEL", "INS", "DEL", "INS", "DEL", "INS"],
        "N": [100, 20, 5, 1, 50, 30, 10, 2],
    })


@pytest.fixture
def region_long():
    return pd.DataFrame({
        "Sample": ["S1", "S1", "S1", "S2", "S2", "S2"],
        "Region": ["CDS", "启动子", "基因间", "CDS", "启动子", "基因间"],
        "Type": ["DEL", "DEL", "DEL", "DEL", "INS", "INS"],
        "N": [10, 5, 900, 20, 8, 700],
    })


# ---------------------------------------------------------------------------
# 1. type_stack：三个 mode
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("mode", TYPE_STACK_MODES)
def test_type_stack_all_modes(long, mode):
    r = type_stack_data(long, ["DEL", "INS"], mode=mode)
    assert r["data"] is not None
    assert r["meta"]["mode"] == mode
    assert list(r["data"].columns) == [
        "Sample", "Class", "Type", "N", "Total", "Share", "Y", "Lab"]
    assert r["meta"]["type_order"] == ["DEL", "INS"]   # 按总计数降序


def test_type_stack_percent_sums_to_100(long):
    d = type_stack_data(long, ["DEL", "INS"], mode="percent")["data"]
    for _s, g in d.groupby("Sample"):
        assert float(g["Y"].sum()) == pytest.approx(100.0)
    assert d.loc[d["Lab"] != "", "Lab"].str.endswith("%").all()


def test_type_stack_dodge_log_uses_raw_counts(long):
    d = type_stack_data(long, ["DEL", "INS"], mode="dodge_log")["data"]
    assert (d["Y"] == d["N"]).all()
    assert r"log10" in str(type_stack_data(long, ["DEL", "INS"],
                                           mode="dodge_log")["meta"]["subtitle"])


def test_type_stack_stack_uses_raw_counts(long):
    d = type_stack_data(long, ["DEL", "INS"], mode="stack")["data"]
    assert (d["Y"] == d["N"]).all()
    # 占比 >= 2% 才标注；S1/ShV/INS 的 1/126 < 2% 应为空
    tiny = d[(d["Sample"] == "S1") & (d["Class"] == "ShV") &
             (d["Type"] == "INS")]
    assert tiny.iloc[0]["Lab"] == ""


def test_type_stack_show_labels_false(long):
    d = type_stack_data(long, ["DEL", "INS"], show_labels=False)["data"]
    assert (d["Lab"] == "").all()


def test_type_stack_extra_sub(long):
    meta = type_stack_data(long, ["DEL"], extra_sub="len>=5000")["meta"]
    assert meta["subtitle"].endswith("; len>=5000")


def test_type_stack_invalid_mode(long):
    with pytest.raises(ValueError, match="mode"):
        type_stack_data(long, ["DEL"], mode="bogus")


def test_type_stack_empty(long):
    assert type_stack_data(None, ["DEL"])["data"] is None
    assert type_stack_data(long, [])["data"] is None
    assert type_stack_data(long, ["NOPE"])["data"] is None


def test_type_stack_missing_columns(long):
    with pytest.raises(ValueError, match="缺少列"):
        type_stack_data(long.drop(columns=["Class"]), ["DEL"])


# ---------------------------------------------------------------------------
# 2. region_by_type：percent / 分面 / 排除基因间
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("mode", REGION_MODES)
def test_region_modes(region_long, mode):
    r = region_by_type_data(region_long, mode=mode)
    assert r["data"] is not None
    assert r["meta"]["mode"] == mode
    assert r["meta"]["multi"] is True


def test_region_percent_sums_to_100_per_type(region_long):
    d = region_by_type_data(region_long, mode="percent")["data"]
    for _t, g in d.groupby("Type"):
        assert float(g["Y"].sum()) == pytest.approx(100.0)


def test_region_facet_uses_per_sample_totals(region_long):
    pooled = region_by_type_data(region_long, facet_by_sample=False)["data"]
    faceted = region_by_type_data(region_long, facet_by_sample=True)["data"]
    assert "Sample" in faceted.columns
    assert pooled["Total"].tolist() != faceted["Total"].tolist()
    # 分面时 Total 按 (Sample, Type) 求和
    for (_s, _t), g in faceted.groupby(["Sample", "Type"]):
        assert float(g["Total"].iloc[0]) == float(g["N"].sum())


def test_region_drop_intergenic(region_long):
    d = region_by_type_data(region_long, drop_intergenic=True)["data"]
    assert "基因间" not in set(d["Region"])
    assert "intergenic excluded" in region_by_type_data(
        region_long, drop_intergenic=True)["meta"]["subtitle"]


def test_region_order_follows_levels(region_long):
    meta = region_by_type_data(region_long)["meta"]
    assert meta["region_order"][0] in ("CDS", "启动子", "基因间")
    assert all(x in ("CDS", "5'UTR", "3'UTR", "内含子", "启动子", "基因间")
               for x in meta["region_order"])


def test_region_empty(region_long):
    assert region_by_type_data(None)["data"] is None
    with pytest.raises(ValueError, match="mode"):
        region_by_type_data(region_long, mode="log")


# ---------------------------------------------------------------------------
# 3. gene_overlap：截断前 N
# ---------------------------------------------------------------------------

@pytest.fixture
def detail():
    rows = []
    for g, n in (("G1", 5), ("G2", 3), ("G3", 1)):
        for k in range(n):
            rows.append({"Gene": g, "Type": "DEL" if k % 2 else "INS",
                         "ID": f"V{g}{k}"})
    return pd.DataFrame(rows)


def test_gene_overlap_truncates(detail):
    r = gene_overlap_data(detail, max_genes=2)
    assert r["meta"]["truncated"] is True
    assert r["meta"]["n_gene"] == 3
    assert set(r["data"]["Gene"]) == {"G1", "G2"}
    assert "Top 2 of 3" in r["meta"]["subtitle"]


def test_gene_overlap_no_truncation(detail):
    r = gene_overlap_data(detail, max_genes=30)
    assert r["meta"]["truncated"] is False
    assert "3 gene(s)" in r["meta"]["subtitle"]
    assert int(r["data"]["N"].sum()) == len(detail)


def test_gene_overlap_order_by_count(detail):
    assert gene_overlap_data(detail)["meta"]["gene_order"] == ["G1", "G2", "G3"]


def test_gene_overlap_empty(detail):
    assert gene_overlap_data(None)["data"] is None
    assert gene_overlap_data(detail.iloc[0:0])["data"] is None


# ---------------------------------------------------------------------------
# 4. class_composition：percent（R 三个未挂界面的图之一）
# ---------------------------------------------------------------------------

def test_class_composition_percent(long):
    d = class_composition_data(long, percent=True)["data"]
    for _s, g in d.groupby("Sample"):
        assert float(g["Pct"].sum()) == pytest.approx(100.0)
    assert class_composition_data(long, percent=True)["meta"]["y_col"] == "Pct"


def test_class_composition_counts(long):
    m = class_composition_data(long, percent=False)["meta"]
    assert m["y_col"] == "N" and m["ylab"] == "Count"
    assert all(c in CLASS_LEVELS for c in m["class_order"])


# ---------------------------------------------------------------------------
# 5. chr_distribution：level / normalize / 过滤（R 未挂界面图之二）
# ---------------------------------------------------------------------------

@pytest.fixture
def chr_long(long):
    d = long.copy()
    d["ChrA"] = ["chr1", "chr1", "chr2", "chr2"] * 2
    return d


@pytest.mark.parametrize("level", CHR_LEVELS)
def test_chr_levels(chr_long, level):
    r = chr_distribution_data(chr_long, level=level)
    assert r["meta"]["level"] == level
    assert level in r["data"].columns


def test_chr_normalize(chr_long):
    d = chr_distribution_data(chr_long, normalize=True)["data"]
    for (_s, _c), g in d.groupby(["Sample", "ChrA"]):
        assert float(g["Pct"].sum()) == pytest.approx(100.0)
    assert "normalised" in chr_distribution_data(
        chr_long, normalize=True)["meta"]["subtitle"]


def test_chr_filters(chr_long):
    d = chr_distribution_data(chr_long, samples=["S1"], classes=["SR"])["data"]
    assert set(d["Sample"]) == {"S1"} and set(d["Class"]) == {"SR"}
    assert chr_distribution_data(chr_long, samples=["NOPE"])["data"] is None


def test_chr_invalid_level(chr_long):
    with pytest.raises(ValueError, match="level"):
        chr_distribution_data(chr_long, level="Gene")


# ---------------------------------------------------------------------------
# 6. type_heatmap：drop_shv（R 未挂界面图之三）
# ---------------------------------------------------------------------------

def test_heatmap_drop_shv(long):
    d = type_heatmap_data(long, drop_shv=True)["data"]
    assert "ShV" not in set(d["Class"])
    assert (d["Fill"] == np.log10(d["N"] + 1)).all()


def test_heatmap_type_order_and_labels(long):
    m = type_heatmap_data(long)["meta"]
    assert m["type_order"] == ["DEL", "INS"]   # 总数 165 vs 53
    d = type_heatmap_data(long)["data"]
    assert all(x == "" or "," in x or x.isdigit() for x in d["Label"])


# ---------------------------------------------------------------------------
# 7. density facet：真正分面（P6 第三处只做一半的分支）
# ---------------------------------------------------------------------------

def test_density_facet_creates_one_axes_per_sample():
    res = {
        "data": pd.DataFrame({
            "Sample": ["S1", "S1", "S1", "S2", "S2", "S2"],
            "Type": ["DEL"] * 6,
            "Len": [10.0, 100.0, 1000.0] * 2,
            "Dens": [0.1, 0.5, 0.2, 0.2, 0.4, 0.3],
        }),
        "n_by_type": {"DEL": 6}, "skipped": [], "msg": "",
    }
    fig_flat = stats.plot_density(res, facet=False)
    fig_facet = stats.plot_density(res, facet=True)
    assert len(fig_flat.axes) == 1
    assert len(fig_facet.axes) == 2, "facet=True 必须按 Sample 分面"
    assert [ax.get_title(loc="left") for ax in fig_facet.axes] == ["S1", "S2"]


def test_density_facet_layout_is_a_grid():
    """15 个样本要排成网格（4 列 4 行），不是一列 39 英寸高的长条。

    在线版用 `facet_wrap` 排网格；早先的实现按一列往下排，15 个样本在窗口里
    每个子图只剩十几像素 —— 曲线看起来就是一条直线。
    """
    n = 15
    res = {
        "data": pd.DataFrame({
            "Sample": [f"S{i}" for i in range(n) for _ in range(3)],
            "Type": ["DEL"] * 3 * n,
            "Len": [10.0, 100.0, 1000.0] * n,
            "Dens": [0.1, 0.5, 0.2] * n,
        }),
        "n_by_type": {"DEL": 3 * n}, "skipped": [], "msg": "",
    }
    fig = stats.plot_density(res, facet=True)
    # 4 列 × 4 行 = 16 格放 15 个样本，多出来那一格藏掉
    assert len(fig.axes) == 16
    assert sum(1 for ax in fig.axes if ax.get_visible()) == n
    # 图例只有一条（按类型）、挂在 figure 上的右侧；不再塞进第一个子图
    assert fig.legends, "分面时图例应该在 figure 级别"
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ["DEL"]
    # 高度按行数长（4 行 ≈ 9.2 英寸），不是按样本数线性长
    assert fig.get_size_inches()[1] < 12


# ---------------------------------------------------------------------------
# 8. 绘图函数冒烟（能产出 figure，不是占位）
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("prep,draw", [
    (lambda l: type_stack_data(l, ["DEL", "INS"]), plot_type_stack),
    (lambda l: type_stack_data(l, ["DEL"], mode="percent"), plot_type_stack),
    (lambda l: type_stack_data(l, ["DEL"], mode="dodge_log"), plot_type_stack),
    (lambda l: class_composition_data(l, percent=True), plot_class_composition),
    (lambda l: type_heatmap_data(l, drop_shv=True), plot_type_heatmap),
    (lambda l: gene_overlap_data(pd.DataFrame(
        {"Gene": ["G1", "G1", "G2"], "Type": ["DEL", "INS", "DEL"]})),
     plot_gene_overlap),
])
def test_plots_return_figure(long, prep, draw):
    fig = draw(prep(long))
    assert fig is not None
    assert len(fig.axes) >= 1


def test_region_and_chr_plots_return_figure(region_long, chr_long):
    assert len(plot_region_by_type(
        region_by_type_data(region_long, facet_by_sample=True)).axes) == 2
    assert plot_chr_distribution(
        chr_distribution_data(chr_long, level="Type")).axes[0] is not None

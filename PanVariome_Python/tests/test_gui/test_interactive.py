"""交互图（Plotly）层测试。

只验证「交互图能构建、hover 带真数据、HTML 单文件自包含」，不赌浏览器像素。
关键约束：交互层必须复用已有聚合数据，不能重算 SV，也不能把原始行塞进 HTML。
"""

from __future__ import annotations

import pandas as pd
import pytest

from panvariome.gui import interactive as I


@pytest.fixture
def scan_payload() -> dict:
    import pickle
    from pathlib import Path

    p = Path("validation/online_sv/gui/_scan_payload.pkl")
    if not p.exists():
        pytest.skip("扫描缓存不存在（跑一次 shoot_gui_sv.py 生成）")
    return pickle.loads(p.read_bytes())


def _texts(fig) -> list[str]:
    out: list[str] = []
    for tr in fig.data:
        ht = getattr(tr, "hovertemplate", None)
        if ht:
            out.append(str(ht))
    return out


def test_sample_class_hover_has_class_names(scan_payload):
    fig = I.build("sample_class", {"df": scan_payload["sample_class"]})
    assert fig is not None and len(fig.data) >= 3
    ht = " ".join(_texts(fig))
    for cls in ("SR", "ShV"):
        assert cls in ht


def test_type_stack_modes(scan_payload):
    for mode in ("stack", "percent", "dodge_log"):
        fig = I.build("type_stack", {"df": scan_payload["type_long"],
                                      "mode": mode, "types": ["DEL", "INS"]})
        assert fig is not None, mode
        assert len(fig.data) == 2
        if mode == "dodge_log":
            assert fig.layout.yaxis.type == "log"
        if mode == "percent":
            assert any("%" in t for t in _texts(fig))


def test_heatmaps_have_hover_with_counts(scan_payload):
    for name, key in (("chr_heatmap", "chr_long"),):
        fig = I.build(name, {"df": scan_payload[key]})
        assert fig is not None and len(fig.data) == 1
        assert "%{z:,.0f}" in _texts(fig)[0]


def test_length_box_keeps_quantiles():
    df = pd.DataFrame({
        "sample": ["S1", "S2"], "p0": [10, 20], "p10": [12, 22],
        "p25": [15, 25], "p50": [20, 30], "p75": [30, 40],
        "p90": [50, 60], "p100": [100, 200], "n": [100, 200],
    })
    fig = I.build("len_box", {"df": df})
    assert fig is not None and len(fig.data) == 2
    ht = " ".join(_texts(fig))
    assert "P25" in ht and "P90" in ht


def test_density_uses_core_kde(scan_payload):
    fig = I.build("len_density", {
        "len_samples": scan_payload["len_samples"],
        "types": ["DEL"], "adjust": 1.0,
    })
    assert fig is not None and len(fig.data) > 1
    assert fig.layout.xaxis.type == "log"
    ht = " ".join(_texts(fig))
    assert "Sample" not in ht or "%{customdata[0]}" in ht


def test_gene_heatmap_shows_counts_in_hover():
    df = pd.DataFrame({
        "Gene": ["G1", "G1", "G2"], "sample": ["S1", "S2", "S1"],
        "type": ["DEL", "INS", "DEL"], "n": [3, 5, 7],
    })
    fig = I.build("gene_heatmap", {"df": df})
    assert fig is not None
    assert "%{text}" in _texts(fig)[0]


def test_unknown_chart_falls_back_to_static_image():
    from panvariome.gui import charts

    fig = I.build("not_a_real_chart", None, charts.placeholder_figure("x"))
    assert fig is not None
    assert any(getattr(l, "source", "").startswith("data:image/png;base64,")
               for l in fig.layout.images)


def test_to_html_is_self_contained():
    from panvariome.gui import charts

    pfig = I.build("unknown", None, charts.placeholder_figure("x"))
    html = I.to_html(pfig, title="demo <test>")
    assert "Plotly.newPlot" in html
    assert "plotly.js v" in html or "plotly.js" in html
    assert "demo &lt;test&gt;" in html
    assert not html.lstrip().startswith("<html")  # 片段由外层包成完整页

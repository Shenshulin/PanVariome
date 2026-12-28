"""画布尺寸纯逻辑（`panvariome.gui.canvas_size`）的单元测试。

P1 阶段只测「算得对不对」，不涉及 Qt、不涉及 `FigureView`。
`FigureView` 的行为测试见同目录 `test_canvas_size_view.py`（P2/P3 追加）。
"""

from __future__ import annotations

import math

import pytest

from panvariome.gui import canvas_size as cs


# =============================================================================
# 桩：只提供 axes 列表的假 Figure（auto_size 只用得到这个）
# =============================================================================
class _Ax:
    def __init__(self, label: str = "") -> None:
        self._label = label

    def get_label(self) -> str:
        return self._label


class _Fig:
    def __init__(self, panels: int = 1, colorbars: int = 0) -> None:
        self.axes = ([_Ax() for _ in range(panels)]
                     + [_Ax("<colorbar>") for _ in range(colorbars)])


# =============================================================================
# 单位换算
# =============================================================================
def test_cm_to_inch_exact():
    assert cs.to_inch(2.54, "cm") == pytest.approx(1.0)
    assert cs.to_inch(21.0, "cm") == pytest.approx(8.2677, abs=1e-4)
    assert cs.to_inch(1.0, "inch") == pytest.approx(1.0)


def test_unit_round_trip():
    for value in (1.0, 8.27, 29.7, 100.0):
        back = cs.from_inch(cs.to_inch(value, "cm"), "cm")
        assert back == pytest.approx(value)


def test_convert_unit_keeps_physical_size():
    assert cs.convert_unit(21.0, "cm", "inch") == pytest.approx(8.2677, abs=1e-4)
    assert cs.convert_unit(8.27, "inch", "cm") == pytest.approx(21.0058, abs=1e-4)


@pytest.mark.parametrize("bad", ["mm", "pt", "INCH", ""])
def test_unknown_unit_rejected(bad):
    with pytest.raises(ValueError, match="不支持的单位"):
        cs.to_inch(1.0, bad)
    with pytest.raises(ValueError, match="不支持的单位"):
        cs.from_inch(1.0, bad)
    with pytest.raises(ValueError, match="不支持的单位"):
        cs.format_size(1.0, 1.0, bad)


@pytest.mark.parametrize("bad", [0, -1, float("nan"), float("inf")])
def test_non_positive_or_non_finite_rejected(bad):
    with pytest.raises(ValueError, match="正的有限数"):
        cs.to_inch(bad, "cm")


# =============================================================================
# 预设与边界
# =============================================================================
def test_preset_table_is_consistent():
    assert cs.PRESET_ORDER == ("A4 横向", "A4 纵向", "宽屏 16:9", "大型组合图")
    assert set(cs.PRESET_ORDER) == set(cs.PRESETS)
    for name in cs.PRESET_ORDER:
        w, h = cs.preset_size(name)
        assert cs.MIN_INCH <= w <= cs.MAX_INCH
        assert cs.MIN_INCH <= h <= cs.MAX_INCH


def test_preset_a4_orientation():
    lw, lh = cs.preset_size("A4 横向")
    pw, ph = cs.preset_size("A4 纵向")
    assert lw > lh and ph > pw
    assert cs.convert_unit(lw, "inch", "cm") == pytest.approx(29.7, abs=0.05)


def test_preset_unknown_raises():
    with pytest.raises(KeyError, match="未知预设"):
        cs.preset_size("B5")


def test_clamp_size_both_ends():
    assert cs.clamp_size(0.5, 100.0) == (cs.MIN_INCH, cs.MAX_INCH)
    assert cs.clamp_size(10.0, 6.0) == (10.0, 6.0)


# =============================================================================
# 文本格式
# =============================================================================
def test_format_size_precision_per_unit():
    assert cs.format_size(8.2677, 11.6929, "cm") == "21.0 × 29.7 cm"
    assert cs.format_size(8.27, 11.69, "inch") == "8.27 × 11.69 inch"


def test_format_pixel_size():
    assert cs.format_pixel_size(11.69, 8.27, 300) == "3507 × 2481 px @300dpi"
    assert cs.format_pixel_size(10.0, 6.0, 300) == "3000 × 1800 px @300dpi"


# =============================================================================
# 自动估算
# =============================================================================
def test_auto_size_none_is_single_plot_default():
    assert cs.auto_size(None) == cs.clamp_size(*cs.DEFAULT_INCH)


def test_auto_size_single_axes_equals_default():
    assert cs.auto_size(_Fig(1)) == cs.clamp_size(*cs.DEFAULT_INCH)


def test_auto_size_ignores_colorbar_axes():
    """「一张热图 + 色标」不能被当成 2 个面板。"""
    assert cs.auto_size(_Fig(1, colorbars=1)) == cs.auto_size(_Fig(1))
    assert cs.auto_size(_Fig(4, colorbars=2)) == cs.auto_size(_Fig(4))


def test_auto_size_grows_with_panel_count():
    sizes = [cs.auto_size(_Fig(k)) for k in (1, 4, 9, 24)]
    widths = [w for w, _ in sizes]
    heights = [h for _, h in sizes]
    assert widths == sorted(widths)
    assert heights == sorted(heights)
    assert widths[-1] > widths[0] and heights[-1] > heights[0]


def test_auto_size_grid_math():
    """k=4 → 2×2 网格：4.6*2+1.4 = 10.6，3.0*2+1.8 = 7.8。"""
    assert cs.auto_size(_Fig(4)) == pytest.approx((10.6, 7.8))
    """k=9 → 3×3 网格：4.6*3+1.4 = 15.2，3.0*3+1.8 = 10.8。"""
    assert cs.auto_size(_Fig(9)) == pytest.approx((15.2, 10.8))


def test_auto_size_clamped_for_huge_grid():
    w, h = cs.auto_size(_Fig(400))
    assert w == cs.MAX_INCH and h == cs.MAX_INCH


def test_auto_size_reads_real_matplotlib_figure():
    """真 Figure 上也要能算（只读 axes，不碰数据）。"""
    plt = pytest.importorskip("matplotlib.pyplot")
    fig = plt.figure()
    try:
        assert cs.auto_size(fig) == cs.clamp_size(*cs.DEFAULT_INCH)  # 无子图按单图算
        for i in range(1, 5):                                        # 2×2 → 10.6 × 7.8
            fig.add_subplot(2, 2, i)
        assert cs.auto_size(fig) == pytest.approx((10.6, 7.8))
    finally:
        plt.close(fig)


# =============================================================================
# CanvasSpec
# =============================================================================
def test_spec_aspect_and_labels():
    spec = cs.CanvasSpec(width_in=11.69, height_in=8.27, mode="preset", unit="cm")
    assert spec.aspect == pytest.approx(11.69 / 8.27)
    assert spec.width("cm") == pytest.approx(29.6926, abs=1e-3)
    assert spec.label() == "29.7 × 21.0 cm"
    assert spec.label("inch") == "11.69 × 8.27 inch"
    assert spec.pixels(300) == "3507 × 2481 px @300dpi"


def test_spec_auto_uses_default():
    spec = cs.spec_auto()
    assert spec.mode == "auto"
    assert (spec.width_in, spec.height_in) == cs.clamp_size(*cs.DEFAULT_INCH)


def test_spec_auto_with_base_ignores_fig():
    spec = cs.spec_auto(_Fig(9), base=(7.0, 5.0))
    assert (spec.width_in, spec.height_in) == (7.0, 5.0)


def test_spec_preset_and_custom_modes():
    pre = cs.spec_preset("A4 横向")
    assert pre.mode == "preset"
    assert (pre.width_in, pre.height_in) == cs.preset_size("A4 横向")

    cus = cs.spec_custom(21.0, 29.7, unit="cm")
    assert cus.mode == "custom"
    assert cus.width_in == pytest.approx(8.268, abs=1e-3)
    assert cus.height_in == pytest.approx(11.693, abs=1e-3)


def test_spec_custom_clamps_out_of_range_input():
    spec = cs.spec_custom(0.5, 999.0, unit="inch")
    assert (spec.width_in, spec.height_in) == (cs.MIN_INCH, cs.MAX_INCH)


def test_with_unit_keeps_physical_size():
    spec = cs.spec_preset("A4 横向", unit="cm")
    swapped = cs.with_unit(spec, "inch")
    assert swapped.width_in == spec.width_in
    assert swapped.height_in == spec.height_in
    assert swapped.unit == "inch"
    assert swapped.label().startswith("11.69")


# =============================================================================
# 宽高比锁定
# =============================================================================
def test_aspect_lock_records_current_ratio():
    spec = cs.spec_custom(10.0, 5.0, unit="inch")
    locked = cs.set_aspect_lock(spec, True)
    assert locked.locked_aspect == pytest.approx(2.0)
    assert cs.set_aspect_lock(locked, False).locked_aspect is None


def test_resize_width_without_lock_keeps_height():
    spec = cs.spec_custom(10.0, 5.0, unit="inch")
    out = cs.resize_width(spec, 14.0)
    assert (out.width_in, out.height_in) == (14.0, 5.0)
    assert out.mode == "custom"


def test_resize_width_with_lock_syncs_height():
    spec = cs.set_aspect_lock(cs.spec_custom(10.0, 5.0, unit="inch"), True)
    out = cs.resize_width(spec, 20.0)
    assert (out.width_in, out.height_in) == (20.0, 10.0)


def test_resize_height_with_lock_syncs_width():
    spec = cs.set_aspect_lock(cs.spec_custom(10.0, 5.0, unit="inch"), True)
    out = cs.resize_height(spec, 12.0)
    assert (out.width_in, out.height_in) == (24.0, 12.0)


def test_resize_respects_bounds_and_keeps_ratio():
    """锁 2:1 时把宽度拉到 80in：宽度夹到 40，高度跟着夹到 20。"""
    spec = cs.set_aspect_lock(cs.spec_custom(10.0, 5.0, unit="inch"), True)
    out = cs.resize_width(spec, 80.0)
    assert (out.width_in, out.height_in) == (cs.MAX_INCH, cs.MAX_INCH / 2)

    """反向：宽度压到 2in 会让高度只有 1in，应改成 4×2。"""
    out2 = cs.resize_width(spec, 2.0)
    assert (out2.width_in, out2.height_in) == (4.0, 2.0)
    assert out2.width_in / out2.height_in == pytest.approx(2.0)


# =============================================================================
# 序列化（QSettings 记忆用）
# =============================================================================
def test_spec_dict_round_trip():
    spec = cs.set_aspect_lock(
        cs.spec_custom(21.0, 29.7, unit="cm"), True)
    data = spec.to_dict()
    back = cs.CanvasSpec.from_dict(data)
    assert back.width_in == pytest.approx(spec.width_in)
    assert back.height_in == pytest.approx(spec.height_in)
    assert back.mode == "custom" and back.unit == "cm"
    assert back.locked_aspect == pytest.approx(spec.locked_aspect)


@pytest.mark.parametrize("raw", [None, {}, {"width_in": "x"}, {"width_in": 0},
                                 {"height_in": float("nan")}])
def test_spec_from_dict_falls_back_to_auto(raw):
    spec = cs.CanvasSpec.from_dict(raw)
    assert spec.mode == "auto"
    assert (spec.width_in, spec.height_in) == cs.clamp_size(*cs.DEFAULT_INCH)


def test_spec_from_dict_sanitizes_bad_enums():
    spec = cs.CanvasSpec.from_dict(
        {"width_in": 10, "height_in": 6, "mode": "bogus",
         "unit": "pt", "locked_aspect": -3})
    assert spec.mode == "auto"
    assert spec.unit == cs.DEFAULT_UNIT
    assert spec.locked_aspect is None


def test_spec_from_dict_clamps_out_of_range():
    spec = cs.CanvasSpec.from_dict({"width_in": 0.5, "height_in": 500})
    assert (spec.width_in, spec.height_in) == (cs.MIN_INCH, cs.MAX_INCH)


def test_spec_is_frozen():
    spec = cs.spec_auto()
    with pytest.raises(Exception):
        spec.width_in = 12.0  # type: ignore[misc]


def test_all_exported_names_resolve():
    for name in cs.__all__:
        assert hasattr(cs, name), name
    assert not any(math.isnan(v) for name in cs.PRESET_ORDER
                   for v in cs.preset_size(name))

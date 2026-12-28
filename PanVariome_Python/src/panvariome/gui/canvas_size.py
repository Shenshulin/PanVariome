"""画布尺寸的纯逻辑：单位换算、预设、自动估算、宽高比锁定。

**不 import Qt、不 import pyplot**，只读 `figure.axes` 的结构 —— 这样无头环境
也能把边界算清楚，`FigureView` 只负责把算好的英寸数套到画布上。

设计上把两件事彻底分开（对应需求「预览 DPI 与导出 DPI 独立管理」）：

* **画布尺寸**（本模块的 `CanvasSpec.width_in/height_in`，单位恒为英寸）
  —— 会进 `Figure.set_size_inches()`，决定导出文件的物理尺寸；
* **预览比例** —— `FigureView` 里改 `Figure.dpi` 与画布控件的像素大小，
  与英寸数无关，不影响导出。

单位只影响**显示与输入**：`CanvasSpec` 内部永远存英寸，`unit` 仅是「用哪个
单位给人看」。所以「切到 inch」不会改变物理尺寸，只会把 21.0 显示成 8.27。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any, Literal, Mapping

__all__ = [
    "UNIT_TO_INCH", "UNITS", "DEFAULT_UNIT", "PRESETS", "PRESET_ORDER",
    "MIN_INCH", "MAX_INCH", "DEFAULT_INCH",
    "CanvasMode", "CanvasSpec",
    "to_inch", "from_inch", "convert_unit", "clamp_value", "clamp_size",
    "format_size", "format_pixel_size", "auto_size",
    "preset_names", "preset_size", "spec_auto", "spec_preset", "spec_custom",
    "resize_width", "resize_height", "with_unit", "set_aspect_lock",
]

# =============================================================================
# 单位
# =============================================================================

#: 单位 -> 英寸的换算系数
UNIT_TO_INCH: dict[str, float] = {
    "cm": 1.0 / 2.54,
    "inch": 1.0,
}

#: 支持的显示单位（顺序即下拉框顺序，默认 cm —— 用户按 A4 尺寸思考）
UNITS: tuple[str, ...] = ("cm", "inch")
DEFAULT_UNIT: str = "cm"

#: 单位 -> 小数位（cm 1 位够用；inch 2 位，8.27 这种值不会被截成 8.3）
_DECIMALS: dict[str, int] = {"cm": 1, "inch": 2}

# =============================================================================
# 预设与边界
# =============================================================================

#: 预设画布（英寸）。A4 取 11.69×8.27in（297×210mm），宽屏取标准 16:9。
PRESETS: dict[str, tuple[float, float]] = {
    "A4 横向": (11.69, 8.27),
    "A4 纵向": (8.27, 11.69),
    "宽屏 16:9": (13.33, 7.50),
    "大型组合图": (20.00, 12.00),
}

#: 下拉框展示顺序（dict 有序，但显式列出避免以后被重排）
PRESET_ORDER: tuple[str, ...] = (
    "A4 横向", "A4 纵向", "宽屏 16:9", "大型组合图",
)

#: 允许的画布尺寸范围（英寸）。下限 2in 约 5cm，再小轴标签必然重叠；
#: 上限 40in 是 A0 宽度的两倍，够「大型组合图 + 更多分面」用。
MIN_INCH: float = 2.0
MAX_INCH: float = 40.0

#: 单图（只有一个坐标轴）的自动尺寸，与现有 charts.py 的常见取值一致
DEFAULT_INCH: tuple[float, float] = (9.0, 4.8)

#: 自动估算用的单面板格子尺寸（英寸）与页边距
_CELL_INCH: tuple[float, float] = (4.6, 3.0)
_PAD_INCH: tuple[float, float] = (1.4, 1.8)

CanvasMode = Literal["auto", "preset", "custom"]


# =============================================================================
# 换算
# =============================================================================

def _check_unit(unit: str) -> str:
    if unit not in UNIT_TO_INCH:
        raise ValueError(
            f"不支持的单位：{unit!r}（可用：{', '.join(UNITS)}）")
    return unit


def to_inch(value: float, unit: str = "inch") -> float:
    """把 `unit` 下的数值换成英寸。"""
    _check_unit(unit)
    v = float(value)
    if not math.isfinite(v) or v <= 0:
        raise ValueError(f"画布尺寸必须是正的有限数，收到 {value!r}")
    return v * UNIT_TO_INCH[unit]


def from_inch(value_in: float, unit: str = "inch") -> float:
    """把英寸换成 `unit` 下的数值。"""
    _check_unit(unit)
    return float(value_in) / UNIT_TO_INCH[unit]


def convert_unit(value: float, src: str, dst: str) -> float:
    """`src` 单位下的数值换成 `dst` 单位（物理尺寸不变）。"""
    return from_inch(to_inch(value, src), dst)


def clamp_value(value_in: float) -> float:
    """把单个英寸值夹到 `[MIN_INCH, MAX_INCH]`。"""
    return float(min(max(float(value_in), MIN_INCH), MAX_INCH))


def clamp_size(width_in: float, height_in: float) -> tuple[float, float]:
    """宽高同时夹到允许范围，保留 3 位小数。"""
    return (round(clamp_value(width_in), 3), round(clamp_value(height_in), 3))


def format_size(width_in: float, height_in: float, unit: str = DEFAULT_UNIT) -> str:
    """「21.0 × 29.7 cm」这种给人看的尺寸串。"""
    _check_unit(unit)
    d = _DECIMALS[unit]
    return (f"{from_inch(width_in, unit):.{d}f} × "
            f"{from_inch(height_in, unit):.{d}f} {unit}")


def format_pixel_size(width_in: float, height_in: float, dpi: int) -> str:
    """导出像素尺寸，例如 `2481 × 3508 px @300dpi`。"""
    return f"{int(round(width_in * dpi))} × {int(round(height_in * dpi))} px @{int(dpi)}dpi"


# =============================================================================
# 自动估算
# =============================================================================

def _visible_axes(fig: Any) -> list[Any]:
    """取「真正的子图」列表，跳过色标轴。

    matplotlib 给 colorbar 的 Axes 打了 `label="<colorbar>"`；不排掉的话
    「一张图 + 一个色标」会被当成 2 个面板，尺寸凭空翻倍。
    """
    axes = list(getattr(fig, "axes", None) or [])
    out: list[Any] = []
    for ax in axes:
        try:
            if ax.get_label() == "<colorbar>":
                continue
        except Exception:  # noqa: BLE001 - 老版本/自定义 Axes 没有 get_label
            pass
        out.append(ax)
    return out


def auto_size(fig: Any = None) -> tuple[float, float]:
    """按子图数量估一个画布尺寸（英寸）。

    规则（刻意简单、可预测）：

    * 单图 —— 直接用 `DEFAULT_INCH`（9.0 × 4.8），也就是现在绝大多数图的样子；
    * 多面板 —— 按 `cols = ceil(sqrt(k))`、`rows = ceil(k / cols)` 排成网格，
      `w = 4.6·cols + 1.4`、`h = 3.0·rows + 1.8`，格子够大才不会让分面挤成一条线；
    * 结果一律夹到 `[MIN_INCH, MAX_INCH]`。

    只读 `fig.axes` 的数量，**不碰任何绘图数据**。
    """
    k = len(_visible_axes(fig)) if fig is not None else 1
    if k <= 1:
        return clamp_size(*DEFAULT_INCH)

    cols = int(math.ceil(math.sqrt(k)))
    rows = int(math.ceil(k / cols))
    w = _CELL_INCH[0] * cols + _PAD_INCH[0]
    h = _CELL_INCH[1] * rows + _PAD_INCH[1]
    return clamp_size(w, h)


# =============================================================================
# 规格对象
# =============================================================================

@dataclass(frozen=True)
class CanvasSpec:
    """一张图的目标画布尺寸（英寸）与它的来源。

    `mode` 只用于界面回显与记忆：

    * `auto` —— 尺寸由 `auto_size(fig)` 算出；
    * `preset` —— 用户选了 `PRESETS` 里的一项；
    * `custom` —— 用户手填宽高。

    `locked_aspect` 非空时，改宽度会同步改高度（值 = 宽/高）。
    """

    width_in: float
    height_in: float
    mode: CanvasMode = "auto"
    unit: str = DEFAULT_UNIT
    locked_aspect: float | None = None

    # ---- 派生量 -------------------------------------------------------
    @property
    def aspect(self) -> float:
        return self.width_in / self.height_in if self.height_in else 1.0

    def width(self, unit: str | None = None) -> float:
        return from_inch(self.width_in, unit or self.unit)

    def height(self, unit: str | None = None) -> float:
        return from_inch(self.height_in, unit or self.unit)

    def size(self, unit: str | None = None) -> tuple[float, float]:
        return (self.width(unit), self.height(unit))

    def label(self, unit: str | None = None) -> str:
        return format_size(self.width_in, self.height_in, unit or self.unit)

    def pixels(self, dpi: int) -> str:
        return format_pixel_size(self.width_in, self.height_in, dpi)

    # ---- 序列化（QSettings 用） ----------------------------------------
    def to_dict(self) -> dict[str, Any]:
        return {
            "width_in": round(float(self.width_in), 4),
            "height_in": round(float(self.height_in), 4),
            "mode": self.mode,
            "unit": self.unit,
            "locked_aspect": (None if self.locked_aspect is None
                              else round(float(self.locked_aspect), 6)),
        }

    @classmethod
    def from_dict(cls, raw: Mapping[str, Any] | None,
                  *, fallback: tuple[float, float] | None = None) -> "CanvasSpec":
        """从记忆里的字典还原；任何字段坏掉都退回 `fallback`（默认 auto 单图尺寸）。"""
        base = fallback or DEFAULT_INCH
        if not raw:
            return spec_auto(base=base)
        try:
            w = float(raw.get("width_in", base[0]))
            h = float(raw.get("height_in", base[1]))
            if not (math.isfinite(w) and math.isfinite(h)) or w <= 0 or h <= 0:
                raise ValueError("尺寸非法")
        except (TypeError, ValueError):
            return spec_auto(base=base)

        unit = str(raw.get("unit", DEFAULT_UNIT))
        if unit not in UNIT_TO_INCH:
            unit = DEFAULT_UNIT
        mode = str(raw.get("mode", "auto"))
        if mode not in ("auto", "preset", "custom"):
            mode = "auto"
        lock = raw.get("locked_aspect")
        try:
            lock = None if lock is None else float(lock)
        except (TypeError, ValueError):
            lock = None
        w, h = clamp_size(w, h)
        return cls(width_in=w, height_in=h, mode=mode, unit=unit,   # type: ignore[arg-type]
                   locked_aspect=lock if lock and lock > 0 else None)


# =============================================================================
# 构造与变更
# =============================================================================

def spec_auto(fig: Any = None, *, unit: str = DEFAULT_UNIT,
              base: tuple[float, float] | None = None) -> CanvasSpec:
    """自动模式；`base` 给了就直接用（不读 fig）。"""
    w, h = base if base else auto_size(fig)
    w, h = clamp_size(w, h)
    return CanvasSpec(width_in=w, height_in=h, mode="auto", unit=unit)


def preset_names() -> tuple[str, ...]:
    return PRESET_ORDER


def preset_size(name: str) -> tuple[float, float]:
    if name not in PRESETS:
        raise KeyError(f"未知预设：{name!r}（可用：{', '.join(PRESET_ORDER)}）")
    return clamp_size(*PRESETS[name])


def spec_preset(name: str, *, unit: str = DEFAULT_UNIT,
                locked_aspect: float | None = None) -> CanvasSpec:
    w, h = preset_size(name)
    return CanvasSpec(width_in=w, height_in=h, mode="preset", unit=unit,
                      locked_aspect=locked_aspect)


def spec_custom(width: float, height: float, *, unit: str = DEFAULT_UNIT,
                locked_aspect: float | None = None) -> CanvasSpec:
    """按 `unit` 下用户输入的两个数值建规格（内部转英寸）。"""
    w, h = clamp_size(to_inch(width, unit), to_inch(height, unit))
    return CanvasSpec(width_in=w, height_in=h, mode="custom", unit=unit,
                      locked_aspect=locked_aspect)


def with_unit(spec: CanvasSpec, unit: str) -> CanvasSpec:
    """只换显示单位，物理尺寸不变。"""
    _check_unit(unit)
    return replace(spec, unit=unit)


def set_aspect_lock(spec: CanvasSpec, locked: bool) -> CanvasSpec:
    """打开锁定时记住当前宽高比；关闭时清空。"""
    return replace(spec, locked_aspect=(spec.aspect if locked else None))


def resize_width(spec: CanvasSpec, width_in: float) -> CanvasSpec:
    """改宽度；锁了宽高比就同步高度（触到上下限时反推宽度）。"""
    w = clamp_value(width_in)
    if not spec.locked_aspect:
        return replace(spec, width_in=round(w, 3), mode="custom")
    h = w / spec.locked_aspect
    if h < MIN_INCH or h > MAX_INCH:
        h = clamp_value(h)
        w = clamp_value(h * spec.locked_aspect)
    return replace(spec, width_in=round(w, 3), height_in=round(h, 3), mode="custom")


def resize_height(spec: CanvasSpec, height_in: float) -> CanvasSpec:
    """改高度；锁了宽高比就同步宽度。"""
    h = clamp_value(height_in)
    if not spec.locked_aspect:
        return replace(spec, height_in=round(h, 3), mode="custom")
    w = h * spec.locked_aspect
    if w < MIN_INCH or w > MAX_INCH:
        w = clamp_value(w)
        h = clamp_value(w / spec.locked_aspect)
    return replace(spec, width_in=round(w, 3), height_in=round(h, 3), mode="custom")

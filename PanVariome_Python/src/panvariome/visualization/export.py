"""导出：SVG / PNG / PDF / CSV。

R 源
----
* `R/syri_plot.R::.syri_save_svg()` 及其 PNG/PDF 变体 —— 出版级导出；
* `.syri_save_svg_placeholder()` —— 没有数据时导出一张写着原因的空图，
  而不是让下载失败；
* `R/ui_kit.R` 的下载按钮约定 —— CSV 一律 UTF-8 BOM，便于 Excel 直接打开
  （本模块的 `save_table()` 转调 `core.io.write_csv`，口径只在一处定义）。

与 R 版的差异
-------------
R 版优先用 `svglite`（文字是 `<text>`，可在 Illustrator 里继续编辑），没装则回退
cairo（文字转轮廓）。matplotlib 的 SVG 后端默认就是文本元素，等价于 svglite 那条
路径；`svg.fonttype = "none"` 保证文字保持为 `<text>`，不转轮廓。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable, Mapping

from panvariome.core.io import write_csv
from panvariome.visualization.layout import empty_figure, require_pyplot

#: 导出格式 -> matplotlib 后端名
FORMATS: dict[str, str] = {
    ".svg": "svg",
    ".png": "png",
    ".pdf": "pdf",
    ".jpg": "jpg",
    ".jpeg": "jpeg",
    ".tif": "tiff",
    ".tiff": "tiff",
}

#: 位图默认 DPI（R 版 ggsave 默认 300）
DEFAULT_DPI: int = 300


class UnsupportedFormatError(ValueError):
    """后缀不在支持列表里。"""


def _setup_rcparams() -> None:
    plt = require_pyplot()
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "svg.fonttype": "none",     # SVG 里保留可编辑文字（对齐 svglite）
        "pdf.fonttype": 42,         # PDF 里嵌入 TrueType，不转轮廓
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "axes.unicode_minus": False,
    })


def save_figure(
    fig,
    path: str | Path,
    *,
    width: float | None = None,
    height: float | None = None,
    dpi: int = DEFAULT_DPI,
    close: bool = True,
    tight: bool = False,
) -> Path:
    """把 figure 存成 SVG/PNG/PDF（格式由后缀决定），返回实际路径。

    `width` / `height` 单位是**英寸**（与 R 的 `ggsave(units="in")` 一致）；
    给了就临时改画布尺寸，不给就用 figure 自己的尺寸。

    `tight=False`（默认）保留 `subplots_adjust()` 留出的边距：画布尺寸固定，
    45° 轴标签不会被裁；`tight=True` 才裁到内容边界（内容溢出的图不要用，
    旋转过的刻度标签会被切掉一截）。
    """
    _setup_rcparams()
    p = Path(path)
    fmt = FORMATS.get(p.suffix.lower())
    if fmt is None:
        raise UnsupportedFormatError(
            f"不支持的图片格式：{p.suffix or '(无后缀)'}"
            f"（可用：{', '.join(sorted(FORMATS))}）"
        )
    if p.parent and not p.parent.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
    if width and height:
        fig.set_size_inches(width, height)
    fig.savefig(p, format=fmt, dpi=dpi,
                bbox_inches="tight" if tight else None, facecolor="white")
    if close:
        plt = require_pyplot()
        plt.close(fig)
    return p


def save_placeholder(
    path: str | Path,
    msg: str,
    *,
    width: float = 10.0,
    height: float = 6.0,
    dpi: int = DEFAULT_DPI,
) -> Path:
    """没有数据时导出一张写着原因的空图（`.syri_save_svg_placeholder`）。"""
    fig = empty_figure(msg, width, height)
    return save_figure(fig, path, dpi=dpi)


def save_table(
    path: str | Path,
    rows: Any,
    columns: Iterable[str] | None = None,
) -> Path:
    """把图背后的数据表导出成 CSV（UTF-8 BOM + LF，Excel 直接打开不乱码）。"""
    import pandas as pd

    p = Path(path)
    df = rows.copy() if isinstance(rows, pd.DataFrame) else pd.DataFrame(list(rows))
    if columns is not None:
        df = df.loc[:, list(columns)]
    return write_csv(df, p)


__all__ = [
    "FORMATS", "DEFAULT_DPI", "UnsupportedFormatError",
    "save_figure", "save_placeholder", "save_table",
]

# -*- coding: utf-8 -*-
"""图卡尺寸回归：导出图片的宽高比必须与 figure 原生画布一致。

曾出现的问题：
* `figure_png_bytes()` 曾用 `bbox_inches="tight"` 裁边，导出 PNG 的宽高比
  与窗口里显示的整张 figure 不同。
"""

from __future__ import annotations

import io

from panvariome.gui import charts


def test_png_keeps_figure_aspect_ratio():
    """导出 PNG 的宽高比必须等于 figure 原生画布（与窗口所见一致）。"""
    from PIL import Image

    fig = charts.placeholder_figure("x", width=9.0, height=3.0)
    png = charts.figure_png_bytes(fig, dpi=100)
    im = Image.open(io.BytesIO(png))
    w_in, h_in = fig.get_size_inches()
    assert abs(im.width / im.height - w_in / h_in) < 0.02

"""PanVariome 的共享服务层、控制器与展示模型（纯 Python，不依赖 Qt）。

说明
----
本包不再包含 PySide6 桌面 UI；图形界面统一由 `panvariome.flet_app`（Flet）提供。
这里的模块被 Flet 前端、CLI 与测试共用：

- `services*.py`    「纯参数 → 纯数据」的服务层，不依赖 Qt，可单测
- `charts.py` / `og_charts.py` / `b1_charts.py`  绘图
- `controllers/`   页面与任务之间的控制器
- `models/`        纯 Python 展示模型（不含控件）
- `canvas_size.py` / `export.py` / `report.py` / `interactive.py`  画布、导出与报告

约束：本包**不重新实现任何分析逻辑**，一律调 `panvariome.sv.*` /
`panvariome.homology.*` 的既有函数，确保 GUI 与 CLI 结果一致。
"""

from __future__ import annotations

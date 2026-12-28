"""绘图与导出（P5 / P6）：看板图、扫描页图、基因窗口图、热图、出版级导出。

模块分工
--------
* `layout`      —— 配色、主题、刻度、分面预算、标签防重叠（纯计算，可与 R 逐值比对）
* `genome`      —— `R/gb_plot.R` 看板五图 + 基因窗口图 + INS/DEL 真实比例轨道
* `syri_plots`  —— `R/syri_plot.R` **扫描页**图形（类型堆叠 / 区域 / 基因重叠 /
                   大类构成 / 染色体分布 / 样本×类型热图），含全部 mode 分支
* `heatmap`     —— 存在/缺失矩阵、样本×类型热图
* `stats`       —— 长度核密度（数据与图分开，`--csv` 导的是同一份数据；
                   `facet=True` 按 Sample 分面）
* `export`      —— SVG / PNG / PDF / CSV 落盘

图内文字一律英文、字体优先 Arial，与 R 版 `R/syri_plot.R` 的 `SYRI_FONT` 约定一致。
"""

__all__ = ["layout", "genome", "syri_plots", "heatmap", "stats", "export"]

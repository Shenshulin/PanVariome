"""泛基因组主线（P6）。

模块分工：

| 模块 | 职责 |
|---|---|
| `io` | 读表（分隔符嗅探 / 表头判定 / NA 口径）与矩阵派生 |
| `og` | 五类划分、分类汇总、Core–Pan 累积曲线 |
| `association` | 多状态 Spearman、两状态 Welch t + BH、出图数据 |
| `fasta` | FASTA 读写、蛋白判定、输入校验（header 粘连硬拒绝） |
| `rbh` | RBH 基因对 → 连通分量（并查集） |
| `orthofinder` | OrthoFinder 结果定位 / 解析 / 交叉校验 / 主转换 |
| `diamond` | 逐对 RBH 的编排（比对器注入） |
| `family` | 参考家族锚定的 RBH（比对器注入） |

外部比对器（`DIAMOND` / `orthologr`）一律以注入方式接入，见 `docs/DECISIONS.md`。
"""

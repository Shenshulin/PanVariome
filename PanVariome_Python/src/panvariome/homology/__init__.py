"""同源基因鉴定（Module B）。

模块分工
--------
| 子包 | 职责 |
|---|---|
| `cleaning` | GFF3/PEP 解析、最长转录本筛选、序列清洗、ID 映射、清洗报告 |
| `family` | B1：参考家族序列 BLAST + 家族级反向验证；B2：Pfam HMM |

与 `pangenome/` 的边界
----------------------
`pangenome.family` 服务于 **OG 构建**；本模块的 `family` 服务于 **基因家族鉴定**。
B1 保留全部通过家族级反向验证的候选，包括旁系同源，不做严格 RBH 剪枝。
"""

from __future__ import annotations

from .models import Gene, GffIndex, Issue, IssueLog, PepFile, Protein, Transcript

__all__ = [
    "Issue", "IssueLog",
    "Transcript", "Gene", "GffIndex",
    "Protein", "PepFile",
]

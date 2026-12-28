"""Stage 1：数据清洗。

流程
----
`gff_parser` → `pep_parser` → `transcript_selector`（最长蛋白）→ `sequence_cleaner`
（`*` 处理）→ `id_mapper`（三者映射）→ `cleaning_report`（HTML/JSON）。

每一步都不静默丢弃数据：对不上的记录进 IssueLog，最终进报告。
"""

from __future__ import annotations

from .gff_parser import parse_attributes, read_gff3
from .pep_parser import PepStats, read_pep

__all__ = ["parse_attributes", "read_gff3", "PepStats", "read_pep"]

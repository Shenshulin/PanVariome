"""Gene Family Mode 编排层。

本包不实现新的同源算法，只把 `run_sequence_search` / `run_pfam_search`
按多目标基因组调度，并输出候选成员与矩阵。
"""

from __future__ import annotations

from .common import (
    TARGET_COLUMNS,
    TARGET_REQUIRED,
    TargetGenome,
    annotate_mapping,
    load_targets,
    parse_target,
    write_mode_df,
)
from .family_mode import (
    FamilyModeConfig,
    FamilyModeOutput,
    run_family_mode,
)
__all__ = [
    "TARGET_COLUMNS", "TARGET_REQUIRED", "TargetGenome", "parse_target",
    "load_targets", "annotate_mapping", "write_mode_df",
    "FamilyModeConfig", "FamilyModeOutput", "run_family_mode",
]

"""同源证据层（Phase 4）：结构 + 只读适配 + 落盘。

已接 Sequence / OrthoFinder / DIAMOND / IQ-TREE gene_tree / MCScanX synteny；
其余证据类型状态为 `not_run`。本包不产生同源判定，也不提供任何统一置信度分数。
"""

from .adapters import (
    collect_evidence, from_family_sequence_run,
)
from .diamond_adapter import (
    DiamondEvidenceOutput, from_diamond_run, run_diamond_evidence,
)
from .gene_tree_adapter import from_iqtree_run, merge_tree_pairs
from .orthofinder_adapter import from_orthofinder_run
from .synteny_adapter import (
    SyntenyEvidenceOutput, from_mcscanx_run, merge_synteny_pairs,
    run_mcscanx_evidence,
)
from .io import (
    ITEM_COLUMNS, PAIR_COLUMNS, REPORT_NOTES, bundle_frames, read_bundle,
    write_bundle,
)
from .project import (
    ExternalEvidenceInputs, ProjectEvidenceOutput, collect_project_evidence,
)
from .models import (
    EVIDENCE_KINDS, EVIDENCE_STATUSES, RELATION_LABELS, STATUS_MISSING,
    STATUS_NOT_RUN, STATUS_PRESENT, EvidenceBundle, EvidenceError, EvidenceItem,
    HomologyEvidence,
)

__all__ = [
    "EVIDENCE_KINDS", "EVIDENCE_STATUSES", "RELATION_LABELS",
    "STATUS_PRESENT", "STATUS_MISSING", "STATUS_NOT_RUN",
    "EvidenceError", "EvidenceItem", "HomologyEvidence", "EvidenceBundle",
    "from_family_sequence_run", "collect_evidence",
    "from_orthofinder_run", "from_diamond_run", "run_diamond_evidence",
    "DiamondEvidenceOutput", "from_iqtree_run", "merge_tree_pairs",
    "from_mcscanx_run", "merge_synteny_pairs", "run_mcscanx_evidence",
    "SyntenyEvidenceOutput",
    "PAIR_COLUMNS", "ITEM_COLUMNS", "REPORT_NOTES",
    "bundle_frames", "write_bundle", "read_bundle",
    "ExternalEvidenceInputs", "ProjectEvidenceOutput", "collect_project_evidence",
]

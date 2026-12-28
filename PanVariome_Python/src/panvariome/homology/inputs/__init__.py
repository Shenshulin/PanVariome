"""PanHomo 输入标准化层（Phase 2）。

每个基因组独立执行：

    Genome Input → FASTA Validation → GFF3 Parsing
    → CDS Extraction / Protein Mapping → Transcript Selection
    → Protein Preparation → Gene Mapping → Validation Report

两种输入形式：

* DNA FASTA + GFF3：按 GFF3 CDS 段提取、翻译蛋白；
* Protein FASTA + GFF3：直接用蛋白，按 GFF3 建映射；
* 两者都给：先翻译再逐 ID 比对序列，不一致直接拒绝（不合并、不静默选一个）。

所有算法（最长转录本选择、清洗、ID 映射）一律调用 `homology.cleaning` /
`homology.workflow`，本层只做路径解析、输入检查与结果落盘。
"""

from .translation import TranslationIssue, translate_cds_fasta
from .validator import (
    InputValidation,
    ValidationIssue,
    validate_genome_input,
    validate_manifest,
    validate_reference,
    validate_reference_dataset,
)
from .preparation import (
    PREPARED_FILES,
    PreparedGenome,
    prepare_all,
    prepare_genome,
)

__all__ = [
    "TranslationIssue", "translate_cds_fasta",
    "InputValidation", "ValidationIssue",
    "validate_reference", "validate_reference_dataset",
    "validate_genome_input", "validate_manifest",
    "PREPARED_FILES", "PreparedGenome", "prepare_all", "prepare_genome",
]

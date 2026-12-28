"""Genome-centric 统一注释模型（Phase 2，叠加在既有 Module B 之上）。

设计边界
--------
* **包装而非替换**：`GeneRecord.transcript` 等直接持有既有
  `homology.models.Gene / Transcript`，不复制字段、不改其语义。
* **显式而非推断**：`Genome_ID / Species / Assembly / Subgenome` 只能来自
  清单或调用方参数；文件名与染色体名一律不参与推断，缺失留空。
* **可选而非默认**：本包不改变 `run_clean` 的既有产物；只有显式传入清单
  时才并行写出 `genome_annotation.json` / `gene_protein_map.tsv`。
"""

from __future__ import annotations

from .annotation_model import (
    MAPPING_MAPPED,
    MAPPING_PARTIAL,
    MAPPING_UNMAPPED,
    REMOVED,
    SELECTED,
    TIE_BROKEN,
    UNMAPPED,
    CDSSegment,
    Chromosome,
    GeneRecord,
    GenomeAnnotation,
    GenomeSpec,
    ProteinRecord,
    TranscriptRecord,
)
from .gene_protein_map import (
    GENOME_COLUMNS,
    EXTENDED_MAPPING_COLUMNS,
    build_extended_mapping,
    normalise_mapping,
    read_mapping,
)
from .genome_manager import (
    MANIFEST_COLUMNS,
    MANIFEST_REQUIRED,
    GenomeManager,
    build_annotation,
    load_manifest,
    write_annotation,
)

__all__ = [
    "SELECTED", "TIE_BROKEN", "REMOVED", "UNMAPPED",
    "MAPPING_MAPPED", "MAPPING_PARTIAL", "MAPPING_UNMAPPED",
    "CDSSegment", "Chromosome", "GeneRecord", "GenomeAnnotation", "GenomeSpec",
    "ProteinRecord", "TranscriptRecord",
    "GENOME_COLUMNS", "EXTENDED_MAPPING_COLUMNS", "build_extended_mapping",
    "normalise_mapping", "read_mapping",
    "MANIFEST_COLUMNS", "MANIFEST_REQUIRED", "GenomeManager", "build_annotation",
    "load_manifest", "write_annotation",
]

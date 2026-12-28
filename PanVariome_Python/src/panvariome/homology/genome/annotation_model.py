"""统一基因组注释数据模型（Phase 2）。

为什么新建包而不改 `homology/models.py`
----------------------------------------
`Gene` / `Transcript` / `Protein` 的字段与顺序是被 Stage 1 测试钉死的既有契约。
本模块用**包装**的方式在其之上补 Genome / Chromosome / Subgenome / 选择状态 /
CDS 坐标段，旧调用方一行不用改。

三条硬规则
----------
1. **不猜测**：`species / assembly / subgenome` 只能由调用方或清单显式给出；
   文件名、染色体名、GFF source 都不参与推断（GFF source 只记 provenance）。
2. **允许缺失**：所有元数据字段都可以是空串，报告里明确「未提供」。
3. **不判定同源**：这里只描述「注释里有什么、清洗选了谁」，不产出一律的
   ortholog / homeolog 标签 —— 那是 Phase 4 证据层的事。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterator

from ..models import Gene, IssueLog, Transcript

#: 注释模型版本（写进产物 provenance，便于以后兼容读取）
GENOME_SCHEMA = "panhomo-genome/1"

#: 转录本选择状态（取值固定，不要另造别名）
SELECTED = "selected"
TIE_BROKEN = "tie_broken"
REMOVED = "removed"
UNMAPPED = "unmapped"
SELECTION_STATUSES = (SELECTED, TIE_BROKEN, REMOVED, UNMAPPED)

#: ID 映射状态（与 `summary/og_bridge.py` 的 id_map 取值一致）
MAPPING_MAPPED = "mapped"
MAPPING_PARTIAL = "partial"
MAPPING_UNMAPPED = "unmapped"
MAPPING_STATUSES = (MAPPING_MAPPED, MAPPING_PARTIAL, MAPPING_UNMAPPED)


@dataclass(slots=True)
class GenomeSpec:
    """一个基因组的**显式**输入声明。

    清单加载器（`genome_manager.load_manifest`）会强制 `Genome_ID / Species /
    GFF / PEP` 四项齐全；直接构造 API 使用时只强制 `genome_id`，其余留空
    表示「未提供」，绝不从路径猜出来。
    """

    genome_id: str
    gff: Path
    pep: Path
    species: str = ""
    assembly: str = ""
    subgenome: str = ""
    annotation_source: str = ""
    #: 若来自清单，记录清单路径供 provenance 使用
    manifest: Path | None = None

    def __post_init__(self) -> None:
        self.genome_id = str(self.genome_id).strip()
        if not self.genome_id:
            raise ValueError("Genome_ID 不能为空（不允许从文件名推断）")
        self.gff = Path(self.gff)
        self.pep = Path(self.pep)
        for attr in ("species", "assembly", "subgenome", "annotation_source"):
            setattr(self, attr, str(getattr(self, attr) or "").strip())
        self.manifest = Path(self.manifest) if self.manifest is not None else None


@dataclass(slots=True)
class CDSSegment:
    """一段 CDS 的精确坐标（1-based closed）。"""

    chr: str
    start: int
    end: int
    strand: str | None = None

    @property
    def length(self) -> int:
        return max(0, self.end - self.start + 1)

    def as_dict(self) -> dict[str, Any]:
        return {"chr": self.chr, "start": self.start, "end": self.end,
                "strand": self.strand or "", "length": self.length}


@dataclass(slots=True)
class ProteinRecord:
    """清洗后的蛋白与它在 genome→gene→transcript 链上的位置。"""

    protein_id: str
    original_protein_id: str = ""
    sequence: str = ""
    gene_id: str | None = None
    transcript_id: str | None = None
    genome_id: str | None = None
    mapping_status: str = MAPPING_UNMAPPED
    description: str = ""

    def as_dict(self, *, with_sequence: bool = True) -> dict[str, Any]:
        out: dict[str, Any] = {
            "protein_id": self.protein_id,
            "original_protein_id": self.original_protein_id,
            "gene_id": self.gene_id or "",
            "transcript_id": self.transcript_id or "",
            "genome_id": self.genome_id or "",
            "mapping_status": self.mapping_status,
            "description": self.description,
        }
        if with_sequence:
            out["sequence"] = self.sequence
        return out


@dataclass(slots=True)
class TranscriptRecord:
    """包装既有 `Transcript`，补 CDS 段、蛋白与选择状态。"""

    transcript: Transcript
    cds: list[CDSSegment] = field(default_factory=list)
    protein: ProteinRecord | None = None
    selection_status: str = UNMAPPED
    selection_reason: str | None = None
    genome_id: str = ""

    @property
    def transcript_id(self) -> str:
        return self.transcript.transcript_id

    @property
    def gene_id(self) -> str:
        return self.transcript.gene_id

    @property
    def selected(self) -> bool:
        return self.selection_status in (SELECTED, TIE_BROKEN)

    def as_dict(self, *, with_sequence: bool = True) -> dict[str, Any]:
        t = self.transcript
        return {
            "transcript_id": t.transcript_id,
            "gene_id": t.gene_id,
            "chr": t.chr,
            "start": t.start,
            "end": t.end,
            "strand": t.strand or "",
            "feature": t.feature,
            "source": t.source,
            "n_cds": t.n_cds,
            "n_exon": t.n_exon,
            "cds_len": t.cds_len,
            "genome_id": self.genome_id,
            "selection_status": self.selection_status,
            "selection_reason": self.selection_reason or "",
            "cds_segments": [seg.as_dict() for seg in self.cds],
            "protein": (self.protein.as_dict(with_sequence=with_sequence)
                        if self.protein is not None else None),
        }


@dataclass(slots=True)
class GeneRecord:
    """包装既有 `Gene`，按 GFF 出现顺序持有全部转录本。"""

    gene: Gene
    transcripts: dict[str, TranscriptRecord] = field(default_factory=dict)
    genome_id: str = ""

    @property
    def gene_id(self) -> str:
        return self.gene.gene_id

    @property
    def chr(self) -> str:
        return self.gene.chr

    def __iter__(self) -> Iterator[TranscriptRecord]:
        return iter(self.transcripts.values())

    def as_dict(self, *, with_sequence: bool = True) -> dict[str, Any]:
        g = self.gene
        return {
            "gene_id": g.gene_id,
            "chr": g.chr,
            "start": g.start,
            "end": g.end,
            "strand": g.strand or "",
            "feature": g.feature,
            "source": g.source,
            "genome_id": self.genome_id,
            "transcripts": [t.as_dict(with_sequence=with_sequence)
                            for t in self.transcripts.values()],
        }


@dataclass(slots=True)
class Chromosome:
    """染色体/ scaffolds。长度来自 GFF `##sequence-region`，缺省留空。"""

    name: str
    genome_id: str = ""
    length: int | None = None
    genes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "genome_id": self.genome_id,
                "length": self.length, "n_genes": len(self.genes)}


@dataclass(slots=True)
class GenomeAnnotation:
    """一个基因组的完整注释视图（可序列化为 `genome_annotation.json`）。"""

    genome_id: str
    species: str = ""
    assembly: str = ""
    subgenome: str = ""
    annotation_source: str = ""
    chromosomes: dict[str, Chromosome] = field(default_factory=dict)
    genes: dict[str, GeneRecord] = field(default_factory=dict)
    proteins: dict[str, ProteinRecord] = field(default_factory=dict)
    provenance: dict[str, Any] = field(default_factory=dict)
    issues: IssueLog = field(default_factory=IssueLog)

    def gene(self, gene_id: str) -> GeneRecord | None:
        return self.genes.get(gene_id)

    def transcript(self, transcript_id: str) -> TranscriptRecord | None:
        for g in self.genes.values():
            hit = g.transcripts.get(transcript_id)
            if hit is not None:
                return hit
        return None

    def protein(self, protein_id: str) -> ProteinRecord | None:
        return self.proteins.get(protein_id)

    def selected(self) -> list[TranscriptRecord]:
        """每个基因被选中的转录本（含同长度并列后被选中的那条）。"""
        return [t for g in self.genes.values() for t in g
                if t.selected]

    def as_dict(self, *, with_sequence: bool = True) -> dict[str, Any]:
        return {
            "schema": GENOME_SCHEMA,
            "genome_id": self.genome_id,
            "species": self.species,
            "assembly": self.assembly,
            "subgenome": self.subgenome,
            "annotation_source": self.annotation_source,
            "counts": {
                "chromosomes": len(self.chromosomes),
                "genes": len(self.genes),
                "transcripts": sum(len(g.transcripts) for g in self.genes.values()),
                "proteins": len(self.proteins),
            },
            "chromosomes": [c.as_dict() for c in self.chromosomes.values()],
            "genes": [g.as_dict(with_sequence=with_sequence)
                      for g in self.genes.values()],
            "proteins": [p.as_dict(with_sequence=with_sequence)
                         for p in self.proteins.values()],
            "provenance": self.provenance,
            "issues": self.issues.summary(),
        }


__all__ = [
    "GENOME_SCHEMA", "SELECTED", "TIE_BROKEN", "REMOVED", "UNMAPPED",
    "SELECTION_STATUSES", "MAPPING_MAPPED", "MAPPING_PARTIAL",
    "MAPPING_UNMAPPED", "MAPPING_STATUSES",
    "GenomeSpec", "CDSSegment", "ProteinRecord", "TranscriptRecord",
    "GeneRecord", "Chromosome", "GenomeAnnotation",
]

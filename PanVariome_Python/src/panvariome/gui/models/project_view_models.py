"""项目级 GUI 展示模型（纯 Python，不含 QWidget / Qt Model）。"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

GENOME_TABLE_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Input", "DNA FASTA", "Protein FASTA", "CDS FASTA", "GFF3",
    "Input Validation", "Preparation", "Error",
)

BATCH_PAIR_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "DNA FASTA", "Protein FASTA", "GFF3", "CDS FASTA", "Status", "Message",
)


@dataclass(slots=True)
class GenomeRowVM:
    genome_id: str
    input_kind: str = ""
    dna_fasta: str = ""
    protein_fasta: str = ""
    cds_fasta: str = ""
    gff3: str = ""
    input_validation: str = "not_checked"
    preparation: str = "not_prepared"
    error: str = ""
    prepared_files: list[str] = field(default_factory=list)
    prepared_dir: str = ""
    files_info: dict[str, dict[str, Any]] = field(default_factory=dict)
    stale: bool = False
    needs_repreparation: bool = False
    last_replaced_at: str = ""
    replacement_history: list[dict[str, Any]] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "GenomeRowVM":
        return cls(
            genome_id=str(data.get("genome_id") or ""),
            input_kind=str(data.get("input_kind") or ""),
            dna_fasta=str(data.get("dna_fasta") or ""),
            protein_fasta=str(data.get("protein_fasta") or ""),
            cds_fasta=str(data.get("cds_fasta") or ""),
            gff3=str(data.get("gff3") or ""),
            input_validation=str(data.get("input_validation") or "not_checked"),
            preparation=str(data.get("preparation") or "not_prepared"),
            error=str(data.get("error") or ""),
            prepared_files=[str(p) for p in data.get("prepared_files") or ()],
            prepared_dir=str(data.get("prepared_dir") or ""),
            files_info=dict(data.get("files_info") or {}),
            stale=bool(data.get("stale") or False),
            needs_repreparation=bool(data.get("needs_repreparation") or False),
            last_replaced_at=str(data.get("last_replaced_at") or ""),
            replacement_history=list(data.get("replacement_history") or []),
        )

    def table_row(self) -> tuple[str, ...]:
        return (
            self.genome_id, self.input_kind, self.dna_fasta, self.protein_fasta,
            self.cds_fasta, self.gff3, self.input_validation, self.preparation, self.error,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "genome_id": self.genome_id,
            "input_kind": self.input_kind,
            "dna_fasta": self.dna_fasta,
            "protein_fasta": self.protein_fasta,
            "cds_fasta": self.cds_fasta,
            "gff3": self.gff3,
            "input_validation": self.input_validation,
            "preparation": self.preparation,
            "error": self.error,
            "prepared_files": list(self.prepared_files),
            "prepared_dir": self.prepared_dir,
            "files_info": dict(self.files_info),
            "stale": self.stale,
            "needs_repreparation": self.needs_repreparation,
            "last_replaced_at": self.last_replaced_at,
            "replacement_history": list(self.replacement_history),
        }


@dataclass(slots=True)
class ProjectOverviewVM:
    project_id: str = ""
    project_name: str = ""
    root: str = ""
    n_genomes: int = 0
    created_at: str = ""
    genomes: list[GenomeRowVM] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ProjectOverviewVM":
        return cls(
            project_id=str(data.get("project_id") or ""),
            project_name=str(data.get("project_name") or ""),
            root=str(data.get("root") or ""),
            n_genomes=int(data.get("n_genomes") or 0),
            created_at=str(data.get("created_at") or ""),
            genomes=[GenomeRowVM.from_dict(row)
                     for row in data.get("genomes") or ()],
            warnings=[str(w) for w in data.get("warnings") or ()],
        )

    def table_rows(self) -> list[tuple[str, ...]]:
        return [row.table_row() for row in self.genomes]

    def genome_ids(self) -> list[str]:
        return [row.genome_id for row in self.genomes]

    def get(self, genome_id: str) -> GenomeRowVM | None:
        for row in self.genomes:
            if row.genome_id == genome_id:
                return row
        return None

    def to_dict(self) -> dict[str, Any]:
        return {
            "project_id": self.project_id,
            "project_name": self.project_name,
            "root": self.root,
            "n_genomes": self.n_genomes,
            "created_at": self.created_at,
            "genomes": [row.to_dict() for row in self.genomes],
            "warnings": list(self.warnings),
        }


__all__ = [
    "GENOME_TABLE_COLUMNS", "BATCH_PAIR_COLUMNS", "GenomeRowVM", "ProjectOverviewVM",
]

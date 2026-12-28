"""OrthoFinder Windows Runtime 适配层的标准数据模型。

Phase 1.1 结论：PanVariome 已有 `OgMatrix` 作为 GeneCount 标准模型，
本模块只描述「运行请求 / 输入物种 / ID 映射 / 运行结果」，不重复造 OG 模型。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from panvariome.pangenome.io import OgMatrix

__all__ = [
    "SpeciesInput", "GeneMapping", "OrthofinderRunRequest", "RuntimeVersions",
    "ResultFiles", "OrthofinderRunResult", "ConvertedResult",
]


@dataclass(frozen=True, slots=True)
class SpeciesInput:
    """一个输入物种；路径同时保留用户原始位置与 staging 位置。"""

    species_id: str                     # PanVariome 稳定 ID，也是 staging 文件名茎
    species_name: str
    fasta_path: Path                    # 用户原始 FASTA
    staged_fasta_path: Path             # staging 目录中的 <species_id>.fa
    original_filename: str
    sequence_count: int
    fasta_sha256: str
    gene_ids: tuple[str, ...] = ()      # header 标准化后的纯 gene ID，与 FASTA 顺序一致
    headers: tuple[str, ...] = ()       # 原始 header（含描述），仅用于追溯
    warnings: tuple[str, ...] = ()

    @property
    def internal_gene_ids(self) -> tuple[str, ...]:
        return tuple(f"{self.species_id}|{gid}" for gid in self.gene_ids)


@dataclass(frozen=True, slots=True)
class GeneMapping:
    """一个基因从原始 FASTA 到 OrthoFinder 输出的完整映射。"""

    species_id: str
    original_id: str
    orthofinder_species_id: str
    orthofinder_sequence_id: str

    @property
    def internal_gene_id(self) -> str:
        return f"{self.species_id}|{self.original_id}"


@dataclass(frozen=True, slots=True)
class OrthofinderRunRequest:
    """一次 OG-only 推断请求。"""

    input_species: tuple[SpeciesInput, ...]
    staging_dir: Path
    output_dir: Path                    # 必须不存在；父目录必须存在
    threads: int
    run_name: str
    timeout_seconds: float
    project_workdir: Path | None = None
    log_path: Path | None = None
    extra_args: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class RuntimeVersions:
    """一次运行使用的冻结运行时版本与校验信息。"""

    python: str = ""
    orthofinder: str = ""
    orthofinder_commit: str = ""
    numpy: str = ""
    scipy: str = ""
    scikit_learn: str = ""
    biopython: str = ""
    joblib: str = ""
    threadpoolctl: str = ""
    mcl: str = ""
    diamond: str = ""
    diamond_sha256: str = ""
    command: tuple[str, ...] = ()

    def as_dict(self) -> dict[str, object]:
        return {
            "python": self.python, "orthofinder": self.orthofinder,
            "orthofinder_commit": self.orthofinder_commit,
            "numpy": self.numpy, "scipy": self.scipy,
            "scikit_learn": self.scikit_learn, "biopython": self.biopython,
            "joblib": self.joblib, "threadpoolctl": self.threadpoolctl,
            "mcl": self.mcl, "diamond": self.diamond,
            "diamond_sha256": self.diamond_sha256,
            "command": list(self.command),
        }


@dataclass(frozen=True, slots=True)
class ResultFiles:
    """结果文件路径集合（不直接暴露给 GUI）。"""

    results_dir: Path | None = None
    orthogroups: Path | None = None
    unassigned: Path | None = None
    gene_count: Path | None = None
    sequence_ids: Path | None = None
    species_ids: Path | None = None
    log: Path | None = None
    converted_dir: Path | None = None
    conversion_report: Path | None = None


RunStatus = Literal["queued", "running", "completed", "failed", "cancelled", "timeout"]


@dataclass(slots=True)
class OrthofinderRunResult:
    """一次 Runtime 执行的可追踪结果。"""

    status: RunStatus = "queued"
    returncode: int | None = None
    result_dir: Path | None = None
    log_path: Path | None = None
    elapsed_seconds: float = 0.0
    versions: RuntimeVersions = field(default_factory=RuntimeVersions)
    species: tuple[SpeciesInput, ...] = ()
    files: ResultFiles = field(default_factory=ResultFiles)
    errors: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()


@dataclass(slots=True)
class ConvertedResult:
    """转换完成、可交给现有 OG 数据链路的结果。"""

    gene_count: OgMatrix
    species: tuple[SpeciesInput, ...]
    mappings: tuple[GeneMapping, ...]
    run: OrthofinderRunResult
    files: ResultFiles = field(default_factory=ResultFiles)
    warnings: tuple[str, ...] = ()

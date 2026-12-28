"""Multi-genome 项目数据模型（Phase 2）。

设计要点
--------
1. `MultiGenomeProject` 是**项目容器**，不是单基因组对象；单基因组项目就是
   `genome_collection` 只有一个元素的特例，不维护第二套工作流。
2. 每个 `GenomeInput` 独立持有：Genome_ID、DNA/Protein FASTA（至少一种）、GFF3、
   可选 Assembly / Subgenome / Annotation Source。ID 由用户显式给出，
   这里**不**从文件名、染色体名或 GFF source 推断。
3. `GenomeRun` 记录每个基因组的独立运行状态、日志与错误；`AnalysisRun` 记录
   一次项目级分析，含所有 genome_runs。两者都有稳定的 `run_id`。
4. 全部模型可 JSON 序列化（路径转字符串），供 `project.json` / `status.json`
   持久化与 GUI 状态同步使用。
"""

from __future__ import annotations

import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

#: 分析模式（Phase 2 只做项目组织，不执行搜索；值固定，Phase 3/4 复用）
ANALYSIS_MODES = ("family",)
FAMILY_METHODS = ("sequence", "pfam")
REFERENCE_KINDS = ("family_sequence", "family_pfam")

#: 项目 / 基因组运行状态（取值固定，GUI 与 status.json 共用）
STATUS_PENDING = "pending"
STATUS_PREPARING = "preparing"
STATUS_PREPARED = "prepared"
STATUS_READY = "ready"
STATUS_RUNNING = "running"
STATUS_SUCCEEDED = "succeeded"
STATUS_FAILED = "failed"
STATUS_CANCELLED = "cancelled"
#: Phase 3 新增：部分成功（有基因组成功、也有失败）；旧版读取方遇到此值
#: 可按「非全成功」处理，不影响旧字段兼容。
STATUS_PARTIAL = "partial"

PROJECT_RUN_STATUSES = (
    STATUS_PENDING, STATUS_PREPARING, STATUS_PREPARED, STATUS_READY,
    STATUS_RUNNING, STATUS_SUCCEEDED, STATUS_FAILED, STATUS_CANCELLED,
    STATUS_PARTIAL,
)
GENOME_RUN_STATUSES = PROJECT_RUN_STATUSES


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def new_run_id(prefix: str = "Run") -> str:
    """生成可读且唯一的运行 ID（默认 `Run_YYYYMMDD-HHMMSS-xxxx`）。"""
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    return f"{prefix}_{stamp}-{uuid.uuid4().hex[:4]}"


def _p(value: str | Path | None) -> Path | None:
    return Path(value) if value not in (None, "") else None


# ---------------------------------------------------------------------------
# 输入
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class GenomeInput:
    """一个目标基因组的显式输入声明。

    * `genome_id` 必填、唯一，由用户给出，禁止推断；
    * `dna_fasta` / `protein_fasta` / `cds_fasta` 至少提供一种；
      Preparation 按 Protein > CDS > DNA+GFF3 的优先级选择蛋白来源；
    * `gff3` 必填（两模式都要注释回填）；
    * 元数据（assembly / subgenome / annotation_source）显式为空时就是
      「未提供」，报告里标注，不推断。
    """

    genome_id: str
    gff3: str | Path
    dna_fasta: str | Path | None = None
    protein_fasta: str | Path | None = None
    cds_fasta: str | Path | None = None
    species: str = ""
    assembly: str = ""
    subgenome: str = ""
    annotation_source: str = ""
    #: 输入清单来源（仅 provenance）
    manifest: str | Path | None = None

    def __post_init__(self) -> None:
        self.genome_id = str(self.genome_id or "").strip()
        if not self.genome_id:
            raise ValueError("Genome_ID 必填，且必须由用户显式提供（禁止从文件名推断）")
        if not str(self.gff3 or "").strip():
            raise ValueError(f"基因组 {self.genome_id} 缺少 GFF3")
        self.gff3 = Path(self.gff3)
        self.dna_fasta = _p(self.dna_fasta)
        self.protein_fasta = _p(self.protein_fasta)
        self.cds_fasta = _p(self.cds_fasta)
        if self.dna_fasta is None and self.protein_fasta is None and self.cds_fasta is None:
            raise ValueError(
                f"基因组 {self.genome_id} 必须提供 DNA FASTA、Protein FASTA 或 CDS FASTA（至少一种）")
        for attr in ("species", "assembly", "subgenome", "annotation_source"):
            setattr(self, attr, str(getattr(self, attr) or "").strip())
        self.manifest = _p(self.manifest)

    @property
    def input_kind(self) -> str:
        parts = []
        if self.dna_fasta:
            parts.append("dna")
        if self.protein_fasta:
            parts.append("protein")
        if self.cds_fasta:
            parts.append("cds")
        return "+".join(parts) or "protein"

    def to_dict(self) -> dict[str, Any]:
        return {
            "genome_id": self.genome_id,
            "gff3": str(self.gff3),
            "dna_fasta": str(self.dna_fasta) if self.dna_fasta else "",
            "protein_fasta": str(self.protein_fasta) if self.protein_fasta else "",
            "cds_fasta": str(self.cds_fasta) if self.cds_fasta else "",
            "species": self.species,
            "assembly": self.assembly,
            "subgenome": self.subgenome,
            "annotation_source": self.annotation_source,
            "manifest": str(self.manifest) if self.manifest else "",
            "input_kind": self.input_kind,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "GenomeInput":
        return cls(
            genome_id=str(d.get("genome_id", "")),
            gff3=d.get("gff3", ""),
            dna_fasta=d.get("dna_fasta") or None,
            protein_fasta=d.get("protein_fasta") or None,
            cds_fasta=d.get("cds_fasta") or None,
            species=str(d.get("species") or ""),
            assembly=str(d.get("assembly") or ""),
            subgenome=str(d.get("subgenome") or ""),
            annotation_source=str(d.get("annotation_source") or ""),
            manifest=d.get("manifest") or None,
        )


@dataclass(slots=True)
class GenomeCollection:
    """项目里的基因组集合；按用户给定顺序保序，Genome_ID 重复直接拒绝。"""

    inputs: dict[str, GenomeInput] = field(default_factory=dict)

    def add(self, genome: GenomeInput) -> GenomeInput:
        if genome.genome_id in self.inputs:
            raise ValueError(f"Genome_ID 重复：{genome.genome_id}")
        self.inputs[genome.genome_id] = genome
        return genome

    def get(self, genome_id: str) -> GenomeInput:
        try:
            return self.inputs[genome_id]
        except KeyError:
            raise KeyError(f"未声明的 Genome_ID：{genome_id}") from None

    def remove(self, genome_id: str) -> None:
        self.inputs.pop(genome_id, None)

    def genome_ids(self) -> list[str]:
        return list(self.inputs)

    def __len__(self) -> int:
        return len(self.inputs)

    def __iter__(self):
        return iter(self.inputs.values())

    def to_dict(self) -> list[dict[str, Any]]:
        return [g.to_dict() for g in self.inputs.values()]

    @classmethod
    def from_dict(cls, rows: list[dict[str, Any]]) -> "GenomeCollection":
        out = cls()
        for row in rows or ():
            out.add(GenomeInput.from_dict(row))
        return out


# ---------------------------------------------------------------------------
# 参考数据集 / 配置
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class ReferenceDataset:
    """一次分析共用的参考集（Family 序列/HMM）。"""

    kind: str = ""
    files: list[str] = field(default_factory=list)
    #: Family 可为每个参考标注家族名
    labels: list[str] = field(default_factory=list)
    trait_table: str = ""

    def __post_init__(self) -> None:
        self.kind = str(self.kind or "")
        self.files = [str(p) for p in self.files]
        self.labels = [str(x) for x in self.labels]
        if self.labels and len(self.labels) != len(self.files):
            raise ValueError("参考集 labels 数量必须与 files 一致")

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "files": list(self.files),
                "labels": list(self.labels), "trait_table": self.trait_table}

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> "ReferenceDataset":
        d = d or {}
        return cls(kind=str(d.get("kind") or ""),
                   files=list(d.get("files") or []),
                   labels=list(d.get("labels") or []),
                   trait_table=str(d.get("trait_table") or ""))


@dataclass(slots=True)
class AnalysisConfig:
    """分析模式与默认参数；Phase 2 只保存，不执行。"""

    mode: str = ""
    method: str = ""
    params: dict[str, Any] = field(default_factory=dict)
    #: 并发上限（默认 2，避免 BLAST/HMMER 同时占满 CPU/内存）
    max_concurrency: int = 2
    report: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.mode = str(self.mode or "")
        self.method = str(self.method or "")
        if self.mode and self.mode not in ANALYSIS_MODES:
            raise ValueError(f"未知分析模式：{self.mode}（应为 {' / '.join(ANALYSIS_MODES)}）")
        if self.method and self.method not in FAMILY_METHODS:
            raise ValueError(f"未知 Family 方法：{self.method}")
        if self.max_concurrency < 1:
            raise ValueError("max_concurrency 至少为 1")

    def to_dict(self) -> dict[str, Any]:
        return {"mode": self.mode, "method": self.method,
                "params": dict(self.params),
                "max_concurrency": self.max_concurrency,
                "report": dict(self.report)}

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> "AnalysisConfig":
        d = d or {}
        return cls(mode=str(d.get("mode") or ""), method=str(d.get("method") or ""),
                   params=dict(d.get("params") or {}),
                   max_concurrency=int(d.get("max_concurrency") or 2),
                   report=dict(d.get("report") or {}))


# ---------------------------------------------------------------------------
# 运行状态
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class GenomeRun:
    """一个基因组在一次分析中的独立运行状态。"""

    genome_id: str
    run_id: str
    status: str = STATUS_PENDING
    prepared_proteins: str = ""
    output_directory: str = ""
    logs: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    created_at: str = field(default_factory=_now)
    completed_at: str = ""
    #: Phase 3 新增：当前阶段 / 开始时间 / 最近错误（旧 JSON 缺这些字段时自动补默认）
    current_stage: str = ""
    started_at: str = ""
    error_message: str = ""

    def __post_init__(self) -> None:
        if self.status not in GENOME_RUN_STATUSES:
            raise ValueError(f"未知基因组运行状态：{self.status}")
        self.logs = [str(x) for x in self.logs]
        self.errors = [str(x) for x in self.errors]
        if not self.started_at:
            self.started_at = self.created_at

    def mark(self, status: str, *, error: str = "", stage: str = "") -> None:
        if status not in GENOME_RUN_STATUSES:
            raise ValueError(f"未知基因组运行状态：{status}")
        self.status = status
        if stage:
            self.current_stage = stage
        if error:
            self.error_message = str(error)
            self.errors.append(str(error))
        if status in (STATUS_SUCCEEDED, STATUS_FAILED, STATUS_CANCELLED):
            self.completed_at = _now()

    def to_dict(self) -> dict[str, Any]:
        return {
            "genome_id": self.genome_id, "run_id": self.run_id,
            "status": self.status, "prepared_proteins": self.prepared_proteins,
            "output_directory": self.output_directory, "logs": list(self.logs),
            "errors": list(self.errors), "created_at": self.created_at,
            "completed_at": self.completed_at,
            "current_stage": self.current_stage,
            "started_at": self.started_at,
            "error_message": self.error_message,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "GenomeRun":
        return cls(
            genome_id=str(d.get("genome_id", "")),
            run_id=str(d.get("run_id") or new_run_id("Genome")),
            status=str(d.get("status") or STATUS_PENDING),
            prepared_proteins=str(d.get("prepared_proteins") or ""),
            output_directory=str(d.get("output_directory") or ""),
            logs=list(d.get("logs") or []), errors=list(d.get("errors") or []),
            created_at=str(d.get("created_at") or _now()),
            completed_at=str(d.get("completed_at") or ""),
            current_stage=str(d.get("current_stage") or ""),
            started_at=str(d.get("started_at") or ""),
            error_message=str(d.get("error_message") or ""),
        )


@dataclass(slots=True)
class AnalysisRun:
    """一次项目级分析；`genome_runs` 按 genome_id 索引。"""

    run_id: str
    project_id: str
    analysis_mode: str = ""
    reference_dataset: ReferenceDataset = field(default_factory=ReferenceDataset)
    genome_runs: dict[str, GenomeRun] = field(default_factory=dict)
    status: str = STATUS_PENDING
    created_at: str = field(default_factory=_now)
    completed_at: str = ""
    config_snapshot: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.status not in PROJECT_RUN_STATUSES:
            raise ValueError(f"未知运行态：{self.status}")
        if isinstance(self.reference_dataset, dict):
            self.reference_dataset = ReferenceDataset.from_dict(self.reference_dataset)
        self.genome_runs = {
            str(k): (v if isinstance(v, GenomeRun) else GenomeRun.from_dict(v))
            for k, v in self.genome_runs.items()
        }

    def add_genome_run(self, gr: GenomeRun) -> None:
        if gr.genome_id in self.genome_runs:
            raise ValueError(f"Genome_ID 重复的运行记录：{gr.genome_id}")
        self.genome_runs[gr.genome_id] = gr

    def sync_status(self) -> str:
        """按 genome_runs 推导项目级状态；单个失败不抹掉其他基因组的结果。"""
        states = [g.status for g in self.genome_runs.values()]
        if not states:
            self.status = STATUS_PENDING
        elif all(s == STATUS_SUCCEEDED for s in states):
            self.status = STATUS_SUCCEEDED
            if not self.completed_at:
                self.completed_at = _now()
        elif any(s == STATUS_RUNNING or s == STATUS_PREPARING for s in states):
            self.status = STATUS_RUNNING
        elif any(s == STATUS_FAILED for s in states):
            # Phase 3：部分成功 ≠ 全部失败；旧版读方按「非全成功」处理即可
            self.status = (STATUS_PARTIAL
                           if any(s == STATUS_SUCCEEDED for s in states)
                           else STATUS_FAILED)
        elif any(s == STATUS_CANCELLED for s in states):
            self.status = STATUS_CANCELLED
        elif all(s == STATUS_PREPARED for s in states):
            self.status = STATUS_PREPARED
        elif all(s == STATUS_READY for s in states):
            self.status = STATUS_READY
        else:
            self.status = STATUS_PENDING
        return self.status

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id, "project_id": self.project_id,
            "analysis_mode": self.analysis_mode,
            "reference_dataset": self.reference_dataset.to_dict(),
            "genome_runs": {k: v.to_dict() for k, v in self.genome_runs.items()},
            "status": self.status, "created_at": self.created_at,
            "completed_at": self.completed_at,
            "config_snapshot": dict(self.config_snapshot),
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "AnalysisRun":
        return cls(
            run_id=str(d.get("run_id") or new_run_id()),
            project_id=str(d.get("project_id") or ""),
            analysis_mode=str(d.get("analysis_mode") or ""),
            reference_dataset=ReferenceDataset.from_dict(d.get("reference_dataset")),
            genome_runs=dict(d.get("genome_runs") or {}),
            status=str(d.get("status") or STATUS_PENDING),
            created_at=str(d.get("created_at") or _now()),
            completed_at=str(d.get("completed_at") or ""),
            config_snapshot=dict(d.get("config_snapshot") or {}),
        )


# ---------------------------------------------------------------------------
# 项目容器
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class MultiGenomeProject:
    """项目容器：一个 reference + 多个 genome，单基因组是元素数为 1 的特例。"""

    project_id: str
    project_name: str = ""
    reference_dataset: ReferenceDataset = field(default_factory=ReferenceDataset)
    genome_collection: GenomeCollection = field(default_factory=GenomeCollection)
    analysis_config: AnalysisConfig = field(default_factory=AnalysisConfig)
    project_runs: list[AnalysisRun] = field(default_factory=list)
    root: Path | None = None
    created_at: str = field(default_factory=_now)

    def __post_init__(self) -> None:
        self.project_id = str(self.project_id or "").strip()
        if not self.project_id:
            raise ValueError("project_id 不能为空")
        self.project_name = str(self.project_name or "")
        if isinstance(self.reference_dataset, dict):
            self.reference_dataset = ReferenceDataset.from_dict(self.reference_dataset)
        if isinstance(self.genome_collection, list):
            self.genome_collection = GenomeCollection.from_dict(self.genome_collection)
        if isinstance(self.analysis_config, dict):
            self.analysis_config = AnalysisConfig.from_dict(self.analysis_config)
        self.project_runs = [
            r if isinstance(r, AnalysisRun) else AnalysisRun.from_dict(r)
            for r in self.project_runs
        ]
        self.root = _p(self.root)

    @property
    def n_genomes(self) -> int:
        return len(self.genome_collection)

    def new_run(self, *, run_id: str | None = None,
                analysis_mode: str | None = None,
                reference: ReferenceDataset | None = None) -> AnalysisRun:
        """创建并登记一次项目级运行，为**每个基因组**建独立 GenomeRun。

        注意：这里只建状态记录，不执行任何搜索（Phase 3/4 才接编排）。
        """
        run = AnalysisRun(
            run_id=run_id or new_run_id(),
            project_id=self.project_id,
            analysis_mode=analysis_mode or self.analysis_config.mode,
            reference_dataset=reference or self.reference_dataset,
            config_snapshot=self.analysis_config.to_dict(),
        )
        for gid in self.genome_collection.genome_ids():
            run.add_genome_run(GenomeRun(
                genome_id=gid, run_id=new_run_id(f"Genome-{gid}"),
                status=STATUS_PENDING))
        run.sync_status()
        self.project_runs.append(run)
        return run

    def get_run(self, run_id: str) -> AnalysisRun:
        for run in self.project_runs:
            if run.run_id == run_id:
                return run
        raise KeyError(f"未找到运行：{run_id}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "panhomo-project/1",
            "project_id": self.project_id,
            "project_name": self.project_name,
            "reference_dataset": self.reference_dataset.to_dict(),
            "genomes": self.genome_collection.to_dict(),
            "analysis_config": self.analysis_config.to_dict(),
            "project_runs": [r.to_dict() for r in self.project_runs],
            "root": str(self.root) if self.root else "",
            "created_at": self.created_at,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "MultiGenomeProject":
        return cls(
            project_id=str(d.get("project_id") or ""),
            project_name=str(d.get("project_name") or ""),
            reference_dataset=ReferenceDataset.from_dict(d.get("reference_dataset")),
            genome_collection=GenomeCollection.from_dict(list(d.get("genomes") or [])),
            analysis_config=AnalysisConfig.from_dict(d.get("analysis_config")),
            project_runs=[AnalysisRun.from_dict(r) for r in d.get("project_runs") or []],
            root=d.get("root") or None,
            created_at=str(d.get("created_at") or _now()),
        )


__all__ = [
    "ANALYSIS_MODES", "FAMILY_METHODS", "REFERENCE_KINDS",
    "STATUS_PENDING", "STATUS_PREPARING", "STATUS_PREPARED", "STATUS_READY",
    "STATUS_RUNNING", "STATUS_SUCCEEDED", "STATUS_FAILED", "STATUS_CANCELLED",
    "PROJECT_RUN_STATUSES", "GENOME_RUN_STATUSES",
    "GenomeInput", "GenomeCollection", "ReferenceDataset", "AnalysisConfig",
    "GenomeRun", "AnalysisRun", "MultiGenomeProject", "new_run_id",
]

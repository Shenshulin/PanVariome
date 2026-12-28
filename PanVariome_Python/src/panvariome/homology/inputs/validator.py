"""输入文件检查（Phase 2）。

对每个基因组独立检查、独立报告；一个基因组无效不影响其他基因组。
只做检查，不改文件、不调用外部工具。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

from panvariome.core.exceptions import PanVariomeError

from ..core.models import GenomeInput
from ..fasta import check_fasta, duplicate_ids, fasta_ids
from ..genome.genome_manager import MANIFEST_REQUIRED, load_manifest

ERROR = "error"
WARN = "warn"
INFO = "info"


@dataclass(slots=True)
class ValidationIssue:
    level: str
    code: str
    message: str
    field: str = ""

    def __post_init__(self) -> None:
        if self.level not in (ERROR, WARN, INFO):
            raise ValueError(f"未知校验级别：{self.level}")

    def to_dict(self) -> dict[str, str]:
        return {"level": self.level, "code": self.code,
                "message": self.message, "field": self.field}


@dataclass(slots=True)
class InputValidation:
    genome_id: str
    ok: bool = True
    issues: list[ValidationIssue] = field(default_factory=list)
    counts: dict[str, int] = field(default_factory=dict)

    def add(self, level: str, code: str, message: str, *, field: str = "") -> None:
        self.issues.append(ValidationIssue(level, code, message, field))
        if level == ERROR:
            self.ok = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "genome_id": self.genome_id,
            "ok": self.ok,
            "counts": dict(self.counts),
            "issues": [i.to_dict() for i in self.issues],
        }


def validate_reference(path: str | Path, *, label: str = "参考 FASTA",
                       min_records: int = 1) -> tuple[int, InputValidation]:
    """参考 FASTA / HMM 的路径与记录数检查。

    返回 `(记录数, InputValidation)`；记录数对 HMM 为模型数。
    """
    v = InputValidation(genome_id=label)
    p = Path(path)
    if not p.is_file():
        v.add(ERROR, "file_missing", f"{label} 不存在：{p}", field="path")
        return 0, v
    if p.stat().st_size == 0:
        v.add(ERROR, "empty_file", f"{label} 是空文件：{p}", field="path")
        return 0, v

    if p.suffix.lower() in (".hmm", ".hmm3"):
        n = _count_hmm_models(p)
        v.counts["models"] = n
        if n < min_records:
            v.add(ERROR, "too_few_models",
                  f"{label} 只有 {n} 个 HMM 模型，至少 {min_records}", field="path")
        return n, v

    try:
        n, dup = check_fasta(p, label=label, min_records=min_records)
    except PanVariomeError as exc:
        v.add(ERROR, "fasta_invalid", str(exc), field="path")
        return 0, v
    v.counts["records"] = n
    if dup:
        v.add(ERROR, "duplicate_ids", f"{label} 有 {len(dup)} 个重复 ID", field="path")
    return n, v


def _count_hmm_models(path: Path) -> int:
    """数 HMMER3 模型的 `NAME` 行（不解析全模型，够做输入检查）。"""
    n = 0
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("NAME ") or line.startswith("NAME\t"):
                n += 1
    return n


def validate_reference_dataset(dataset: Any) -> InputValidation:
    """校验项目共用参考集：Family 序列 FASTA 或 HMM。"""
    v = InputValidation(genome_id="reference_dataset")
    files = list(getattr(dataset, "files", []) or [])
    labels = list(getattr(dataset, "labels", []) or [])
    kind = str(getattr(dataset, "kind", "") or "")
    if not files:
        v.add(ERROR, "no_reference", "未提供任何参考文件", field="files")
        return v
    if labels and len(labels) != len(files):
        v.add(ERROR, "label_mismatch", "参考集 labels 数量与 files 不一致", field="labels")
    for i, f in enumerate(files):
        label = labels[i] if i < len(labels) else f"参考{i + 1}"
        n, sub = validate_reference(f, label=f"{label} ({kind or 'reference'})")
        for issue in sub.issues:
            v.issues.append(issue)
        if not sub.ok:
            v.ok = False
        v.counts[f"file_{i}"] = n
    return v


def validate_genome_input(genome: GenomeInput, *, require_gff: bool = True) -> InputValidation:
    """检查一个基因组的 FASTA / GFF3 输入，返回结构化报告。"""
    v = InputValidation(genome_id=genome.genome_id)

    # 元数据：显式缺失只告警，不推断
    for field_name in ("assembly", "subgenome", "annotation_source", "species"):
        if not getattr(genome, field_name):
            v.add(WARN, f"missing_{field_name}",
                  f"{genome.genome_id} 未提供 {field_name}，留空（不推断）",
                  field=field_name)

    gff = Path(genome.gff3)
    if require_gff:
        if not gff.is_file():
            v.add(ERROR, "gff_missing", f"GFF3 不存在：{gff}", field="gff3")
        elif gff.stat().st_size == 0:
            v.add(ERROR, "gff_empty", f"GFF3 是空文件：{gff}", field="gff3")
        else:
            v.counts["gff_bytes"] = gff.stat().st_size

    for key, label in (("dna_fasta", "DNA FASTA"),
                       ("protein_fasta", "Protein FASTA"),
                       ("cds_fasta", "CDS FASTA")):
        p = getattr(genome, key)
        if p is None:
            continue
        pp = Path(p)
        if not pp.is_file():
            v.add(ERROR, f"{key}_missing", f"{label} 不存在：{pp}", field=key)
            continue
        if pp.stat().st_size == 0:
            v.add(ERROR, f"{key}_empty", f"{label} 是空文件：{pp}", field=key)
            continue
        try:
            if key == "cds_fasta":
                # CDS 中同一转录本 ID 可能出现多条（不同长度/版本）；
                # 入口不拒绝，准备阶段按最长转录本去重。
                n, _dup = check_fasta(
                    pp, label=f"{genome.genome_id} {label}",
                    allow_duplicates=True)
                v.counts[key] = n
                dups = duplicate_ids(pp)
                if dups:
                    v.add(WARN, "cds_fasta_duplicate",
                          f"{label} 有 {len(dups)} 个重复 ID；"
                          "准备阶段将保留每个 ID 的最长转录本",
                          field=key)
                continue
            n, dup = check_fasta(pp, label=f"{genome.genome_id} {label}")
            v.counts[key] = n
            if dup and len(dup) > 0:
                v.add(ERROR, f"{key}_duplicate",
                      f"{label} 有 {len(dup)} 个重复 ID（不做自动改名）", field=key)
        except PanVariomeError as exc:
            v.add(ERROR, f"{key}_invalid", str(exc), field=key)
    return v


def validate_manifest(path: str | Path) -> InputValidation:
    """检查多基因组清单本身（Genome_ID 显式、必填列、无重复）。"""
    v = InputValidation(genome_id="manifest")
    try:
        specs = load_manifest(path)
    except (OSError, ValueError) as exc:
        v.add(ERROR, "manifest_invalid", str(exc), field="manifest")
        return v
    ids: set[str] = set()
    for spec in specs:
        if spec.genome_id in ids:
            v.add(ERROR, "duplicate_genome_id",
                  f"Genome_ID 重复：{spec.genome_id}", field="Genome_ID")
        ids.add(spec.genome_id)
        for col in MANIFEST_REQUIRED:
            if not str(getattr(spec, col.lower(), "") or "").strip() \
                    and col not in ("Species",):
                v.add(WARN, f"missing_{col}",
                      f"{spec.genome_id} 清单缺少 {col}", field=col)
    v.counts["genomes"] = len(specs)
    return v


def check_chromosome_id_consistency(gff3: str | Path,
                                    dna_fasta: str | Path) -> tuple[list[dict[str, str]], dict[str, int]]:
    """比较 GFF3 seqid 与 DNA FASTA 序列 ID；只报告，不自动改名或猜测。"""
    import gzip

    gff = Path(gff3)
    dna = Path(dna_fasta)
    dna_ids = fasta_ids(dna)
    dna_set = set(dna_ids)
    gff_set: set[str] = set()
    gff_order: list[str] = []
    try:
        opener = (lambda: gzip.open(gff, "rt", encoding="utf-8", errors="replace")) \
            if gff.suffix.lower() == ".gz" else \
            (lambda: gff.open("r", encoding="utf-8", errors="replace"))
        with opener() as fh:
            for raw in fh:
                if not raw or raw.startswith("#"):
                    continue
                seqid = raw.split("\t", 1)[0].strip()
                if seqid and seqid not in gff_set:
                    gff_set.add(seqid)
                    gff_order.append(seqid)
    except OSError:
        pass

    rows: list[dict[str, str]] = []
    matched = gff_only = dna_only = 0
    for seqid in gff_order:
        if seqid in dna_set:
            matched += 1
            rows.append({"GFF3_SeqID": seqid, "DNA_FASTA_SeqID": seqid,
                         "Match_Status": "matched", "Reason": ""})
        else:
            gff_only += 1
            rows.append({"GFF3_SeqID": seqid, "DNA_FASTA_SeqID": "",
                         "Match_Status": "gff_only",
                         "Reason": "GFF3 seqid 在 DNA FASTA 中不存在"})
    for seqid in dna_ids:
        if seqid not in gff_set:
            dna_only += 1
            rows.append({"GFF3_SeqID": "", "DNA_FASTA_SeqID": seqid,
                         "Match_Status": "dna_only",
                         "Reason": "DNA FASTA 序列未被 GFF3 引用"})
    return rows, {
        "gff3_seqids": len(gff_set),
        "dna_fasta_seqids": len(dna_set),
        "matched": matched,
        "gff_only": gff_only,
        "dna_only": dna_only,
    }


__all__ = [
    "ERROR", "WARN", "INFO", "ValidationIssue", "InputValidation",
    "validate_reference", "validate_reference_dataset", "validate_genome_input",
    "validate_manifest", "check_chromosome_id_consistency",
]

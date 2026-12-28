"""多基因组清单加载与注释模型构建（Phase 2）。

清单格式
--------
TSV（推荐，列序不强制，按表头识别）：

    Genome_ID<TAB>Species<TAB>GFF<TAB>PEP<TAB>Assembly<TAB>Subgenome<TAB>Annotation_Source
    Bna_ZS11_A<TAB>Brassica napus<TAB>gff/A.gff3<TAB>pep/A.pep<TAB>ZS11v0<TAB>A<TAB>EVM

JSON 等价（`{"genomes": [...]}` 或直接数组）：

    {"genomes": [{"Genome_ID": "Bna_ZS11_A", "Species": "Brassica napus",
                  "GFF": "gff/A.gff3", "PEP": "pep/A.pep", "Subgenome": "A"}]}

相对路径一律相对**清单所在目录**解析。必填：Genome_ID / Species / GFF / PEP；
Assembly / Subgenome / Annotation_Source 允许缺省，留空并告警。

绝不从文件名或染色体名猜物种与亚基因组 —— 缺失就是缺失，报告里显示空串。
"""

from __future__ import annotations

import csv
import json
from collections.abc import Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ...logging import get_logger
from ..cleaning import read_gff3, read_pep
from ..cleaning.transcript_selector import select_longest
from .annotation_model import (
    GENOME_SCHEMA,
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

log = get_logger(__name__)

#: 清单列（建议顺序）；表头大小写不敏感
MANIFEST_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Species", "GFF", "PEP",
    "Assembly", "Subgenome", "Annotation_Source",
)
MANIFEST_REQUIRED: tuple[str, ...] = ("Genome_ID", "Species", "GFF", "PEP")

#: 常见别名 → 规范字段名
_ALIASES: dict[str, str] = {
    "ID": "Genome_ID",
    "GENOME": "Genome_ID",
    "GENOMEID": "Genome_ID",
    "GFF3": "GFF",
    "ANNOTATION": "GFF",
    "FASTA": "PEP",
    "PROTEIN_FASTA": "PEP",
    "SOURCE": "Annotation_Source",
}


def _canon_key(raw: object) -> str:
    key = str(raw or "").strip().replace("-", "_").upper()
    return _ALIASES.get(key, key)


def _normalise_row(row: dict[object, object]) -> dict[str, str]:
    out: dict[str, str] = {}
    for k, v in row.items():
        key = _canon_key(k)
        if key and key in {c.upper() for c in MANIFEST_COLUMNS}:
            canon = next(c for c in MANIFEST_COLUMNS if c.upper() == key)
            out[canon] = "" if v is None else str(v).strip()
    return out


def _spec_from_row(row: dict[str, str], base: Path, manifest_path: Path) -> GenomeSpec:
    missing = [c for c in MANIFEST_REQUIRED if not row.get(c, "").strip()]
    if missing:
        raise ValueError(
            f"基因组清单缺少必填字段 {', '.join(missing)}（不允许从文件名推断，行：{row}）")

    def resolve(col: str) -> Path:
        p = Path(row[col])
        return p if p.is_absolute() else (base / p)

    spec = GenomeSpec(
        genome_id=row["Genome_ID"], gff=resolve("GFF"), pep=resolve("PEP"),
        species=row.get("Species", ""), assembly=row.get("Assembly", ""),
        subgenome=row.get("Subgenome", ""),
        annotation_source=row.get("Annotation_Source", ""),
        manifest=manifest_path,
    )
    for col in ("Assembly", "Subgenome", "Annotation_Source"):
        if not getattr(spec, col.lower()):
            log.warning("基因组 %s 未提供 %s，留空（不推断）", spec.genome_id, col)
    return spec


def load_manifest(path: str | Path) -> list[GenomeSpec]:
    """读取多基因组清单；返回按文件中顺序排列的 `GenomeSpec` 列表。

    `Genome_ID` 重复直接报错 —— 稳定标识重复会让下游证据表无法归因。
    """
    p = Path(str(path))
    if not p.is_file():
        raise FileNotFoundError(f"基因组清单不存在：{p}")
    base = p.parent

    if p.suffix.lower() == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        raw_rows = data.get("genomes", []) if isinstance(data, dict) else data
        if not isinstance(raw_rows, list):
            raise ValueError("JSON 清单必须是数组或含 `genomes` 数组的对象")
        rows = [_normalise_row(r) for r in raw_rows if isinstance(r, dict)]
    else:
        with p.open("r", encoding="utf-8-sig", newline="") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            sep = "," if (p.suffix.lower() == ".csv" and "\t" not in sample) else "\t"
            rows = [_normalise_row(r) for r in csv.DictReader(fh, delimiter=sep)]

    specs: list[GenomeSpec] = []
    seen: set[str] = set()
    for row in rows:
        spec = _spec_from_row(row, base, p)
        if spec.genome_id in seen:
            raise ValueError(f"Genome_ID 重复：{spec.genome_id}（清单 {p}）")
        seen.add(spec.genome_id)
        specs.append(spec)
    if not specs:
        raise ValueError(f"基因组清单为空：{p}")
    return specs


class GenomeManager:
    """管理一组显式声明的基因组，并按需构建统一注释模型。"""

    def __init__(self, specs: Sequence[GenomeSpec] | None = None) -> None:
        self._specs: dict[str, GenomeSpec] = {}
        for spec in specs or ():
            self.add(spec)

    def add(self, spec: GenomeSpec) -> GenomeSpec:
        if spec.genome_id in self._specs:
            raise ValueError(f"Genome_ID 重复：{spec.genome_id}")
        self._specs[spec.genome_id] = spec
        return spec

    def load(self, path: str | Path) -> list[GenomeSpec]:
        """从清单追加基因组。"""
        added = load_manifest(path)
        for spec in added:
            self.add(spec)
        return added

    def get(self, genome_id: str) -> GenomeSpec:
        try:
            return self._specs[genome_id]
        except KeyError:
            raise KeyError(f"未声明的 Genome_ID：{genome_id}") from None

    def genome_ids(self) -> list[str]:
        return list(self._specs)

    def __len__(self) -> int:
        return len(self._specs)

    def __iter__(self):
        return iter(self._specs.values())

    def build(self, genome_id: str, **kwargs: Any) -> GenomeAnnotation:
        """按 genome_id 构建注释模型；`kwargs` 同 `build_annotation`。"""
        return build_annotation(self.get(genome_id), **kwargs)


def build_annotation(
    spec: GenomeSpec, *,
    idx=None, pep_file=None, sel=None,
    cleaned_sequences: dict[str, str] | None = None,
) -> GenomeAnnotation:
    """把 GFF + PEP + 选择结果组装成 `GenomeAnnotation`。

    可复用 `run_clean` 已解析的 `idx/pep_file/sel`，避免为生成并行产物重读大文件。
    `cleaned_sequences` 是 `{protein_id: 清洗后序列}`，缺省时用 FASTA 原序列
    （此时 `sequence` 可能仍带末端 `*`，provenance 里会标明）。
    """
    if idx is None:
        idx = read_gff3(spec.gff)
    if pep_file is None:
        pep_file, _ = read_pep(spec.pep)
    if sel is None:
        sel = select_longest(idx, pep_file)

    by_id = pep_file.by_id()
    chosen = sel.by_gene()
    # 落选原因按 (gene, transcript) 关联（同一转录本只对应一条落选蛋白）
    reason_by_pair = {(g, t): r for g, t, _p, _ln, r in sel.removed}
    clean_seq = cleaned_sequences or {}

    ann = GenomeAnnotation(
        genome_id=spec.genome_id,
        species=spec.species,
        assembly=spec.assembly,
        subgenome=spec.subgenome,
        annotation_source=(spec.annotation_source
                           or (idx.source_values[0] if len(idx.source_values) == 1 else "")),
    )

    for gid in idx.order:
        gene = idx.genes[gid]
        rec = GeneRecord(gene=gene, genome_id=spec.genome_id)
        s = chosen.get(gid)
        for tx in gene:
            if s is not None and tx.transcript_id == s.transcript_id:
                status = TIE_BROKEN if s.tie_broken else SELECTED
                reason = "tie_broken" if s.tie_broken else None
            else:
                reason = reason_by_pair.get((gid, tx.transcript_id)) \
                    or "no_protein_in_pep"
                status = REMOVED if reason != "no_protein_in_pep" else UNMAPPED

            protein: ProteinRecord | None = None
            if status in (SELECTED, TIE_BROKEN):
                raw = by_id.get(s.protein_id)  # type: ignore[union-attr]
                if raw is not None:
                    protein = ProteinRecord(
                        protein_id=s.protein_id,  # type: ignore[union-attr]
                        original_protein_id=raw.protein_id,
                        sequence=clean_seq.get(s.protein_id, raw.seq),  # type: ignore[union-attr]
                        gene_id=gid,
                        transcript_id=s.transcript_id or None,  # type: ignore[union-attr]
                        genome_id=spec.genome_id,
                        mapping_status=(MAPPING_MAPPED if s.transcript_id else MAPPING_PARTIAL),
                        description=raw.description,
                    )
                    ann.proteins[protein.protein_id] = protein

            rec.transcripts[tx.transcript_id] = TranscriptRecord(
                transcript=tx,
                cds=[CDSSegment(*seg) for seg in tx.cds_segments],
                protein=protein,
                selection_status=status,
                selection_reason=reason,
                genome_id=spec.genome_id,
            )
        ann.genes[gid] = rec

    # 未映射蛋白也进模型：留空 gene/transcript，映射状态标 unmapped
    for pid, why in sel.unmapped_proteins:
        if pid in ann.proteins:
            continue
        raw = by_id.get(pid)
        ann.proteins[pid] = ProteinRecord(
            protein_id=pid,
            original_protein_id=raw.protein_id if raw is not None else pid,
            sequence=clean_seq.get(pid, raw.seq if raw is not None else ""),
            genome_id=spec.genome_id,
            mapping_status=MAPPING_UNMAPPED,
            description=raw.description if raw is not None else "",
        )
        # 原因只在 provenance 里聚合，不伪造 gene/transcript 关系

    # 染色体来自 GFF 实际记录；长度缺省留空，不从名称推断
    for gid, rec in ann.genes.items():
        name = rec.gene.chr
        chrom = ann.chromosomes.get(name)
        if chrom is None:
            chrom = Chromosome(name=name, genome_id=spec.genome_id)
            ann.chromosomes[name] = chrom
        chrom.genes.append(gid)

    for src in idx.issues.rows():
        ann.issues.add(str(src["code"]), str(src["detail"]), str(src["where"]))
    for src in sel.issues.rows():
        ann.issues.add(str(src["code"]), str(src["detail"]), str(src["where"]))

    source_origin = ("explicit" if spec.annotation_source else
                     "gff_single_source" if len(idx.source_values) == 1 else "not_provided")
    ann.provenance = {
        "schema": GENOME_SCHEMA,
        "gff": str(spec.gff),
        "pep": str(spec.pep),
        "manifest": str(spec.manifest) if spec.manifest else "",
        "parsed_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "gff_format": idx.fmt,
        "gff_sources": list(idx.source_values),
        "annotation_source_origin": source_origin,
        "subgenome_origin": "explicit" if spec.subgenome else "not_provided",
        "species_origin": "manifest" if spec.manifest else "explicit_api",
        "sequence_origin": "cleaned" if clean_seq else "raw_fasta",
        "id_match_mode": sel.plan.mode,
        "unmapped_proteins": len(sel.unmapped_proteins),
    }
    return ann


def write_annotation(ann: GenomeAnnotation, path: str | Path) -> Path:
    """把注释模型写成自包含 JSON（UTF-8、LF）。"""
    p = Path(str(path))
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(ann.as_dict(), ensure_ascii=False, indent=2) + "\n",
                 encoding="utf-8", newline="\n")
    return p


__all__ = [
    "MANIFEST_COLUMNS", "MANIFEST_REQUIRED", "GenomeManager",
    "load_manifest", "build_annotation", "write_annotation",
]

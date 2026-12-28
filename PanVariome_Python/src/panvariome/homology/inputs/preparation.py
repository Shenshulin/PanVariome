"""单基因组输入标准化（Phase 2）。

输入优先级：Protein FASTA > CDS FASTA（直接翻译）> DNA + GFF3（提取 CDS 翻译）。
所有已有 Protein/CDS 均作为最终来源，不因 DNA/GFF3 的染色体命名差异阻断。
"""

from __future__ import annotations

import json
import os
import shutil
import tempfile
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

from ...logging import get_logger

from ..core.models import (
    STATUS_FAILED, STATUS_PREPARED, STATUS_PREPARING,
    GenomeCollection, GenomeInput, GenomeRun,
)
from ..core.store import (
    PREPARED_FILES, ProjectPaths, VALIDATION_JSON,
)
from ..fasta import fasta_ids
from ..genome.gene_protein_map import EXTENDED_MAPPING_NAME
from ..workflow import OUT_FILES as CLEAN_OUT_FILES
from ..workflow import CleanConfig, run_clean
from .translation import translate_cds_fasta, translate_cds_records
from .validator import (
    ERROR, WARN, InputValidation, check_chromosome_id_consistency,
    validate_genome_input,
)

log = get_logger(__name__)

#: prepared/ 产物名（任务书 §4）
PROTEINS_NAME = "proteins.fasta"
MAPPING_NAME = "gene_protein_map.tsv"
TRANSCRIPT_MAPPING_NAME = "transcript_mapping.tsv"
TRANSCRIPT_STATISTICS_NAME = "transcript_statistics.tsv"
ALTERNATIVE_TRANSCRIPTS_NAME = "alternative_transcripts.tsv"
DUPLICATE_PROTEINS_NAME = "duplicate_proteins.tsv"
CHROMOSOME_ID_CHECK_NAME = "chromosome_id_check.tsv"
INPUT_FINGERPRINT_NAME = "input_fingerprint.json"
STALE_MARKER_NAME = "STALE.json"
GENOME_PREPARATION_SCHEMA_VERSION = 2

NEW_REPORT_NAMES = (
    TRANSCRIPT_STATISTICS_NAME, ALTERNATIVE_TRANSCRIPTS_NAME,
    DUPLICATE_PROTEINS_NAME, CHROMOSOME_ID_CHECK_NAME,
)


@dataclass(slots=True)
class PreparedGenome:
    genome_id: str
    ok: bool = False
    error: str = ""
    out_dir: Path | None = None
    files: dict[str, Path] = field(default_factory=dict)
    validation: InputValidation | None = None
    translation: dict[str, Any] = field(default_factory=dict)
    clean_report: dict[str, Any] = field(default_factory=dict)
    stats: dict[str, int] = field(default_factory=dict)
    input_fingerprint: dict[str, Any] = field(default_factory=dict)
    source_priority: str = ""
    protein_cds_check: dict[str, Any] = field(default_factory=dict)
    chromosome_id_check: dict[str, int] = field(default_factory=dict)
    stale: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": GENOME_PREPARATION_SCHEMA_VERSION,
            "genome_id": self.genome_id, "ok": self.ok, "error": self.error,
            "out_dir": str(self.out_dir) if self.out_dir else "",
            "files": {k: str(v) for k, v in self.files.items()},
            "validation": self.validation.to_dict() if self.validation else {},
            "translation": dict(self.translation),
            "stats": dict(self.stats),
            "input_fingerprint": dict(self.input_fingerprint),
            "source_priority": self.source_priority,
            "protein_cds_check": dict(self.protein_cds_check),
            "chromosome_id_check": dict(self.chromosome_id_check),
            "stale": bool(self.stale),
            "prepared_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }


def _copy(src: Path, dst: Path) -> Path:
    if src.resolve() == dst.resolve():
        return dst
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)
    return dst


def _atomic_copy(src: Path, dst: Path) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}")
    try:
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
        return dst
    finally:
        tmp.unlink(missing_ok=True)


def _write_json_file(path: Path, payload: dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}")
    try:
        tmp.write_text(text, encoding="utf-8", newline="\n")
        os.replace(tmp, path)
        return path
    finally:
        tmp.unlink(missing_ok=True)


def _promote_prepared(stage: Path, prepared: Path) -> None:
    """把 stage 中全部文件切换到 prepared；失败时从备份恢复。"""
    prepared.mkdir(parents=True, exist_ok=True)
    names = [p.name for p in stage.iterdir() if p.is_file()]
    backup = Path(tempfile.mkdtemp(prefix=".promote_backup_", dir=str(prepared.parent)))
    moved: list[str] = []
    try:
        for name in names:
            target = prepared / name
            if target.is_file():
                shutil.copy2(target, backup / name)
            _atomic_copy(stage / name, target)
            moved.append(name)
    except Exception:
        for name in moved:
            target = prepared / name
            saved = backup / name
            try:
                if saved.is_file():
                    shutil.copy2(saved, target)
                else:
                    target.unlink(missing_ok=True)
            except OSError:
                pass
        raise
    finally:
        shutil.rmtree(backup, ignore_errors=True)


def _consistency(genome: GenomeInput, translated_fasta: Path,
                 validation: InputValidation) -> None:
    """保留旧接口：DNA 翻译与 Protein 的严格一致性（仅显式检查时使用）。"""
    if genome.protein_fasta is None:
        return
    translated = set(fasta_ids(translated_fasta))
    provided = set(fasta_ids(genome.protein_fasta))
    only_dna = sorted(translated - provided)
    only_pep = sorted(provided - translated)
    if only_dna or only_pep:
        validation.add(ERROR, "dna_protein_id_mismatch",
                       f"DNA 翻译与提供的 Protein FASTA ID 不一致："
                       f"仅 DNA {len(only_dna)} 条、仅 Protein {len(only_pep)} 条",
                       field="protein_fasta")
        return
    from ...pangenome.fasta import read_fasta

    def sequences(path: Path) -> dict[str, str]:
        return {i: s.upper().rstrip("*") for i, s in read_fasta(path).items()}

    a, b = sequences(translated_fasta), sequences(genome.protein_fasta)
    bad = [pid for pid in a if a[pid] != b.get(pid)]
    if bad:
        validation.add(ERROR, "dna_protein_sequence_mismatch",
                       f"DNA 翻译与 Protein FASTA 有 {len(bad)} 条序列不一致",
                       field="protein_fasta")
    else:
        validation.counts["cross_check_ok"] = len(a)


def _prepared_cds(genome: GenomeInput, target_dir: Path) -> Path | None:
    """CDS 有重复 ID 时保留最长转录本，写到 prepared/cds.fasta。"""
    if not genome.cds_fasta:
        return None
    from ..cleaning.id_mapper import write_fasta
    from .translation import _iter_fasta_records

    best: dict[str, str] = {}
    for ident, seq in _iter_fasta_records(genome.cds_fasta):
        key = str(ident).strip()
        if not key:
            continue
        if key not in best or len(str(seq)) > len(best[key]):
            best[key] = str(seq)
    target = target_dir / "cds.fasta"
    write_fasta([(key, "", seq) for key, seq in best.items()], target)
    return target


def _sha_or_empty(path: str | Path | None) -> str:
    if not path:
        return ""
    p = Path(path)
    if not p.is_file():
        return ""
    from ..workflows.cache import sha256_file

    try:
        return sha256_file(p)
    except OSError:
        return ""


def _file_state(path: str | Path | None) -> dict[str, Any]:
    if not path:
        return {"path": "", "size": None, "mtime_ns": None}
    p = Path(path)
    try:
        st = p.stat()
        return {"path": str(p), "size": st.st_size, "mtime_ns": st.st_mtime_ns}
    except OSError:
        return {"path": str(p), "size": None, "mtime_ns": None}


def genome_input_fingerprint(
    genome: GenomeInput, *, keep_internal: bool = False, fasta_width: int = 60,
) -> dict[str, Any]:
    """用户显式输入文件和 Preparation 参数的稳定指纹（含 SHA256）。"""
    return {
        "schema_version": GENOME_PREPARATION_SCHEMA_VERSION,
        "genome_id": genome.genome_id,
        "input_kind": genome.input_kind,
        "dna_fasta": str(genome.dna_fasta) if genome.dna_fasta else "",
        "dna_fasta_sha256": _sha_or_empty(genome.dna_fasta),
        "protein_fasta": str(genome.protein_fasta) if genome.protein_fasta else "",
        "protein_fasta_sha256": _sha_or_empty(genome.protein_fasta),
        "cds_fasta": str(genome.cds_fasta) if genome.cds_fasta else "",
        "cds_fasta_sha256": _sha_or_empty(genome.cds_fasta),
        "gff3": str(genome.gff3),
        "gff3_sha256": _sha_or_empty(genome.gff3),
        "assembly": genome.assembly,
        "subgenome": genome.subgenome,
        "annotation_source": genome.annotation_source,
        "species": genome.species,
        "keep_internal_stop": bool(keep_internal),
        "fasta_width": int(fasta_width),
        "file_stats": {
            "gff3": _file_state(genome.gff3),
            "dna_fasta": _file_state(genome.dna_fasta),
            "protein_fasta": _file_state(genome.protein_fasta),
            "cds_fasta": _file_state(genome.cds_fasta),
        },
    }


def _stored_fingerprint(prepared: Path) -> dict[str, Any] | None:
    path = prepared / INPUT_FINGERPRINT_NAME
    if not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def preparation_is_stale(
    genome: GenomeInput, paths: ProjectPaths, *,
    keep_internal: bool = False, fasta_width: int = 60,
) -> bool:
    """prepared 是否对应旧输入；无 prepared 或未变化返回 False。"""
    prepared = paths.genome_prepared(genome.genome_id)
    if not (prepared / PROTEINS_NAME).is_file():
        return False
    if (prepared / STALE_MARKER_NAME).is_file():
        return True
    stored = _stored_fingerprint(prepared)
    if stored is None:
        return True
    # 快速路径：路径/大小/mtime 一致则无需重算大文件 SHA256
    cur_stats = {
        "gff3": _file_state(genome.gff3),
        "dna_fasta": _file_state(genome.dna_fasta),
        "protein_fasta": _file_state(genome.protein_fasta),
        "cds_fasta": _file_state(genome.cds_fasta),
    }
    if stored.get("file_stats") == cur_stats:
        # 逐项比较非哈希字段，避免为未变输入重复计算大文件 SHA
        cheap_ok = (
            stored.get("genome_id") == genome.genome_id
            and stored.get("input_kind") == genome.input_kind
            and stored.get("dna_fasta") == (str(genome.dna_fasta) if genome.dna_fasta else "")
            and stored.get("protein_fasta") == (str(genome.protein_fasta) if genome.protein_fasta else "")
            and stored.get("cds_fasta") == (str(genome.cds_fasta) if genome.cds_fasta else "")
            and stored.get("gff3") == str(genome.gff3)
            and stored.get("assembly") == genome.assembly
            and stored.get("subgenome") == genome.subgenome
            and stored.get("annotation_source") == genome.annotation_source
            and stored.get("species") == genome.species
            and stored.get("keep_internal_stop") == bool(keep_internal)
            and stored.get("fasta_width") == int(fasta_width)
            and stored.get("schema_version") == GENOME_PREPARATION_SCHEMA_VERSION
        )
        if cheap_ok:
            return False
    current = genome_input_fingerprint(
        genome, keep_internal=keep_internal, fasta_width=fasta_width)
    return current != stored


def _write_chromosome_check(path: Path, rows: Sequence[dict[str, str]]) -> None:
    from ..cleaning.id_mapper import write_tsv

    cols = ["GFF3_SeqID", "DNA_FASTA_SeqID", "Match_Status", "Reason"]
    import pandas as pd

    write_tsv(pd.DataFrame(rows, columns=cols), path)


def _compare_protein_cds(protein_fasta: Path, cds_proteins: dict[str, str]) -> dict[str, Any]:
    from ...pangenome.fasta import read_fasta

    protein = read_fasta(protein_fasta)
    pseqs: dict[str, str] = {}
    for ident, seq in zip(protein.ids, protein.seqs):
        key = str(ident)
        if key not in pseqs:
            pseqs[key] = str(seq).upper().rstrip("*")
    p_ids = set(pseqs)
    c_ids = set(cds_proteins)
    common = sorted(p_ids & c_ids)
    seq_bad = sum(
        1 for pid in common
        if pseqs[pid] != cds_proteins[pid].upper().rstrip("*"))
    return {
        "protein_count": len(p_ids),
        "cds_translated_count": len(c_ids),
        "matched_ids": len(common),
        "protein_only_ids": len(p_ids - c_ids),
        "cds_only_ids": len(c_ids - p_ids),
        "sequence_mismatch": seq_bad,
    }


def _fail_prepare(out: PreparedGenome, validation: InputValidation, paths: ProjectPaths,
                  prepared: Path, error: str, expected_fp: dict[str, Any]) -> PreparedGenome:
    out.ok = False
    out.error = error
    out.validation = validation
    prepared.mkdir(parents=True, exist_ok=True)
    old_fp = _stored_fingerprint(prepared)
    if old_fp is not None and old_fp != expected_fp:
        out.stale = True
        _write_json_file(prepared / STALE_MARKER_NAME, {
            "stale": True,
            "reason": "Input files changed before preparation succeeded",
            "detected_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "current_fingerprint": expected_fp,
        })
    try:
        paths.write_validation(out.genome_id, validation.to_dict())
        paths.write_preparation(out.genome_id, out.to_dict())
    except OSError:
        pass
    return out


def prepare_genome(
    genome: GenomeInput,
    paths: ProjectPaths,
    *,
    keep_internal: bool = False,
    fasta_width: int = 60,
    force: bool = False,
) -> PreparedGenome:
    """标准化一个基因组并写入独立 `prepared/` 目录。"""
    out = PreparedGenome(genome_id=genome.genome_id,
                         out_dir=paths.genome_prepared(genome.genome_id))
    prepared = out.out_dir
    prepared.mkdir(parents=True, exist_ok=True)
    targets = {name: prepared / name for name in PREPARED_FILES}
    expected_fp = genome_input_fingerprint(
        genome, keep_internal=keep_internal, fasta_width=fasta_width)
    out.input_fingerprint = expected_fp

    # 复用要求：五个固定产物齐全 + 输入指纹完全一致 + 非 STALE。
    stored_fp = _stored_fingerprint(prepared)
    stale = preparation_is_stale(genome, paths, keep_internal=keep_internal,
                                 fasta_width=fasta_width)
    if (not force and not stale
            and all(p.is_file() for p in targets.values())
            and stored_fp is not None):
        out.ok = True
        out.files = dict(targets)
        for extra_name in (*NEW_REPORT_NAMES, "cds.fasta"):
            extra = prepared / extra_name
            if extra.is_file():
                out.files[extra_name] = extra
        out.validation = InputValidation(genome_id=genome.genome_id)
        out.stale = False
        log.info("基因组 %s 已有完整且输入未变化的 prepared/，复用（force=0）",
                 genome.genome_id)
        return out

    validation = validate_genome_input(genome)
    out.validation = validation
    if not validation.ok:
        out.error = "; ".join(i.message for i in validation.issues if i.level == ERROR)
        return _fail_prepare(out, validation, paths, prepared, out.error, expected_fp)

    work = paths.genome_root(genome.genome_id) / ".prepare_work"
    work.mkdir(parents=True, exist_ok=True)
    dna_fasta = Path(genome.dna_fasta) if genome.dna_fasta else None
    protein_fasta = Path(genome.protein_fasta) if genome.protein_fasta else None
    cds_fasta = Path(genome.cds_fasta) if genome.cds_fasta else None
    stage = work / f"prepared_stage_{uuid.uuid4().hex[:8]}"
    if stage.exists():
        shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True, exist_ok=True)

    try:
        # 1) 染色体 ID 检查：只告警，不阻断已有 Protein/CDS。
        chrom_rows: list[dict[str, str]] = []
        chrom_counts = {"gff3_seqids": 0, "dna_fasta_seqids": 0,
                        "matched": 0, "gff_only": 0, "dna_only": 0}
        if dna_fasta is not None and Path(genome.gff3).is_file():
            chrom_rows, chrom_counts = check_chromosome_id_consistency(
                genome.gff3, dna_fasta)
            validation.counts.update({f"chromosome_id_{k}": v
                                      for k, v in chrom_counts.items()})
            if chrom_counts["gff_only"] or chrom_counts["dna_only"]:
                validation.add(
                    WARN, "chromosome_id_mismatch",
                    f"DNA FASTA 与 GFF3 染色体 ID 不一致：完全匹配 "
                    f"{chrom_counts['matched']}，仅 GFF3 {chrom_counts['gff_only']}，"
                    f"仅 DNA {chrom_counts['dna_only']}；不自动改名，"
                    f"已有 Protein/CDS 仍可继续使用",
                    field="dna_fasta")
        out.chromosome_id_check = chrom_counts
        _write_chromosome_check(stage / CHROMOSOME_ID_CHECK_NAME, chrom_rows)

        # 2) 选择蛋白来源：Protein > CDS（翻译）> DNA+GFF3（提取 CDS 翻译）。
        source_pep: Path
        clean_work = work / "clean"
        if clean_work.exists():
            shutil.rmtree(clean_work, ignore_errors=True)
        if protein_fasta is not None:
            out.source_priority = "protein_fasta"
            source_pep = protein_fasta
            if cds_fasta is not None:
                tr = translate_cds_records(
                    cds_fasta, write_fasta=work / "translated_from_cds.fasta")
                out.translation = tr.to_dict()
                for issue in tr.issues:
                    validation.add(WARN, issue.code, issue.message, field="cds_fasta")
                out.protein_cds_check = _compare_protein_cds(protein_fasta, tr.proteins)
                if (out.protein_cds_check["protein_only_ids"]
                        or out.protein_cds_check["cds_only_ids"]):
                    validation.add(
                        WARN, "protein_cds_id_mismatch",
                        f"Protein 与 CDS 翻译 ID 不完全一致：仅 Protein "
                        f"{out.protein_cds_check['protein_only_ids']}，仅 CDS "
                        f"{out.protein_cds_check['cds_only_ids']}；Protein 作为最终来源",
                        field="cds_fasta")
                if out.protein_cds_check["sequence_mismatch"]:
                    validation.add(
                        WARN, "protein_cds_sequence_mismatch",
                        f"Protein 与 CDS 翻译有 "
                        f"{out.protein_cds_check['sequence_mismatch']} 条序列不一致；"
                        "Protein 作为最终来源，CDS 独立保留",
                        field="cds_fasta")
        elif cds_fasta is not None:
            out.source_priority = "cds_fasta"
            tr = translate_cds_records(
                cds_fasta, write_fasta=work / "translated_proteins.fasta")
            out.translation = tr.to_dict()
            for issue in tr.issues:
                validation.add(WARN, issue.code, issue.message, field="cds_fasta")
            if tr.n_translated == 0:
                validation.add(ERROR, "cds_translation_empty",
                               "CDS FASTA 未能翻译出任何蛋白", field="cds_fasta")
            source_pep = work / "translated_proteins.fasta"
        elif dna_fasta is not None:
            out.source_priority = "dna_gff3"
            translated_fasta = work / "translated_proteins.fasta"
            tr = translate_cds_fasta(dna_fasta, genome.gff3,
                                     write_fasta=translated_fasta)
            out.translation = tr.to_dict()
            for issue in tr.issues:
                level = ERROR if issue.code in ("contig_missing", "cds_out_of_range") else WARN
                validation.add(level, issue.code, issue.message, field="dna_fasta")
            source_pep = translated_fasta
        else:
            validation.add(ERROR, "no_protein_source",
                           "没有可用的 Protein/CDS/DNA 输入", field="protein_fasta")
            source_pep = Path("")

        if not validation.ok:
            out.error = "准备失败，见 input_validation.json"
            return _fail_prepare(out, validation, paths, prepared, out.error, expected_fp)

        cfg = CleanConfig(
            pep=source_pep, gff=Path(genome.gff3), out_dir=clean_work,
            species=genome.species, keep_internal=keep_internal,
            fasta_width=fasta_width,
        )
        cleaned = run_clean(cfg)
        out.clean_report = cleaned.report
        out.stats = {k: int(v) for k, v in cleaned.stats.items() if isinstance(v, int)}
        if not cleaned.ok:
            out.error = cleaned.error or "清洗失败"
            return _fail_prepare(out, validation, paths, prepared, out.error, expected_fp)

        files = cleaned.files
        _copy(files["proteins"], stage / PROTEINS_NAME)
        _copy(files["mapping"], stage / TRANSCRIPT_MAPPING_NAME)
        for key, filename in (
                ("transcript_statistics", TRANSCRIPT_STATISTICS_NAME),
                ("alternative_transcripts", ALTERNATIVE_TRANSCRIPTS_NAME),
                ("duplicate_proteins", DUPLICATE_PROTEINS_NAME)):
            if key in files:
                _copy(files[key], stage / filename)
        ext = work / "clean" / EXTENDED_MAPPING_NAME
        if ext.is_file():
            _copy(ext, stage / MAPPING_NAME)
        else:
            from ..genome.gene_protein_map import (
                EXTENDED_MAPPING_COLUMNS, write_mapping,
            )
            import pandas as pd

            df = pd.read_csv(files["mapping"], sep="\t", dtype=str,
                             keep_default_na=False, encoding="utf-8-sig")
            for col, value in (
                ("Genome_ID", genome.genome_id), ("Assembly", genome.assembly),
                ("Subgenome", genome.subgenome),
                ("Annotation_Source", genome.annotation_source),
                ("Chromosome", ""),
            ):
                df[col] = value
            write_mapping(df.loc[:, list(EXTENDED_MAPPING_COLUMNS)], stage / MAPPING_NAME)

        cds_target = _prepared_cds(genome, stage) if cds_fasta is not None else None
        _write_json_file(stage / "input_validation.json", validation.to_dict())
        out.files = dict(targets)
        for extra_name in (*NEW_REPORT_NAMES, "cds.fasta"):
            extra = stage / extra_name
            if extra.is_file():
                out.files[extra_name] = prepared / extra_name
        if cds_target is not None:
            out.files["cds_fasta"] = prepared / "cds.fasta"
        out.ok = True
        out.stale = False
        _write_json_file(stage / INPUT_FINGERPRINT_NAME, expected_fp)
        _write_json_file(stage / "preparation_report.json", out.to_dict())
        _promote_prepared(stage, prepared)
        (prepared / STALE_MARKER_NAME).unlink(missing_ok=True)
        # 返回的 files 与实际 prepared 路径一致
        out.files = {k: prepared / Path(v).name for k, v in out.files.items()}
        log.info("基因组 %s 准备完成：来源=%s", genome.genome_id, out.source_priority)
        return out
    except Exception as exc:  # noqa: BLE001 - 单基因组失败不能影响其他基因组
        log.exception("基因组 %s 标准化失败", genome.genome_id)
        return _fail_prepare(out, validation, paths, prepared,
                             f"{type(exc).__name__}: {exc}", expected_fp)
    finally:
        shutil.rmtree(stage, ignore_errors=True)


def prepare_all(
    collection: GenomeCollection,
    paths: ProjectPaths,
    *,
    run: GenomeRun | None = None,
    keep_internal: bool = False,
    fasta_width: int = 60,
    force: bool = False,
) -> dict[str, PreparedGenome]:
    """批量标准化；顺序处理，单基因组失败不中断其他基因组。"""
    results: dict[str, PreparedGenome] = {}
    for genome in collection:
        if run is not None:
            gr = run.genome_runs.get(genome.genome_id)
            if gr is not None:
                gr.mark(STATUS_PREPARING)
        res = prepare_genome(genome, paths, keep_internal=keep_internal,
                            fasta_width=fasta_width, force=force)
        results[genome.genome_id] = res
        if run is not None:
            gr = run.genome_runs.get(genome.genome_id)
            if gr is not None:
                gr.prepared_proteins = str(res.files.get(PROTEINS_NAME, ""))
                gr.output_directory = str(res.out_dir) if res.out_dir else ""
                if res.ok:
                    gr.mark(STATUS_PREPARED)
                else:
                    gr.mark(STATUS_FAILED, error=res.error)
    return results


__all__ = [
    "PROTEINS_NAME", "MAPPING_NAME", "TRANSCRIPT_MAPPING_NAME",
    "TRANSCRIPT_STATISTICS_NAME", "ALTERNATIVE_TRANSCRIPTS_NAME",
    "DUPLICATE_PROTEINS_NAME", "CHROMOSOME_ID_CHECK_NAME",
    "INPUT_FINGERPRINT_NAME", "STALE_MARKER_NAME",
    "GENOME_PREPARATION_SCHEMA_VERSION", "PreparedGenome",
    "genome_input_fingerprint", "preparation_is_stale",
    "prepare_genome", "prepare_all",
]

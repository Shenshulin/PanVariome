"""OrthoFinder Windows Runtime 的 FASTA 校验与 staging。

原则：只读用户原始文件；staging 中只写入标准化 header（纯 gene ID），
原始 header 仅记录在 input_manifest 中用于追溯，序列字符保持不变。
"""
from __future__ import annotations

import hashlib
import json
import re
from datetime import datetime
from pathlib import Path

from .orthofinder_exceptions import InputValidationError
from .orthofinder_models import SpeciesInput

__all__ = [
    "discover_fasta_files", "normalize_fasta_header", "write_normalized_fasta",
    "prepare_inputs", "write_input_manifest",
]

_FASTA_SUFFIXES = {".fa", ".fasta", ".faa", ".pep", ".fas"}
_CANONICAL = set("ACDEFGHIKLMNPQRSTVWY")
_TOLERATED = {"X"}                       # 明确容忍但告警；不静默改写
_ID_RE = re.compile(r"^[A-Za-z0-9_.\-|]+$")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def discover_fasta_files(directory: str | Path) -> list[Path]:
    """列出目录里的 FASTA 文件（不递归，按文件名排序）。"""
    d = Path(directory)
    if not d.is_dir():
        raise InputValidationError(f"FASTA 目录不存在：{d}")
    return sorted(p for p in d.iterdir() if p.is_file() and p.suffix.lower() in _FASTA_SUFFIXES)


def normalize_fasta_header(header_line: str) -> str:
    """把 FASTA header 标准化为第一个空白字符之前的 gene ID。"""
    raw = header_line.strip()
    if not raw.startswith(">"):
        raise InputValidationError("FASTA header 必须以 '>' 开头")
    body = raw[1:].strip()
    if not body:
        raise InputValidationError("FASTA header 缺少 gene ID")
    gene_id = body.split()[0]
    if not gene_id:
        raise InputValidationError("FASTA header 缺少 gene ID")
    return gene_id


def write_normalized_fasta(path: Path, gene_ids: list[str], sequences: list[str]) -> None:
    """把标准化 ID 与原始序列字符写入 staging FASTA。"""
    if len(gene_ids) != len(sequences):
        raise InputValidationError("gene ID 数量与序列数量不一致")
    with path.open("w", encoding="ascii", newline="\n") as fh:
        for gene_id, seq in zip(gene_ids, sequences):
            fh.write(f">{gene_id}\n")
            for start in range(0, len(seq), 60):
                fh.write(seq[start:start + 60] + "\n")


def _parse_fasta(
    path: Path, *, species_name: str | None = None,
) -> tuple[list[str], list[str], list[str], list[str]]:
    """返回 (标准化 IDs, 原始序列, 原始 headers, warnings)；严格校验，不改写序列字符。"""
    label = species_name or path.name
    if not path.is_file():
        raise InputValidationError(f"FASTA 文件不存在：{path}")
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputValidationError(f"FASTA 不可读或非 UTF-8 文本：{path}（{exc}）") from exc

    lines = [ln.rstrip("\r") for ln in text.split("\n")]
    if lines and lines[-1] == "":
        lines.pop()
    if not lines:
        raise InputValidationError(f"FASTA 为空文件：{path}")

    ids: list[str] = []
    seqs: list[str] = []
    headers: list[str] = []
    warnings: list[str] = []
    current: int | None = None
    seen: dict[str, int] = {}

    for lineno, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            try:
                gene_id = normalize_fasta_header(line)
            except InputValidationError as exc:
                raise InputValidationError(
                    f"物种 {label!r} 的 FASTA {path}:{lineno}：{exc}") from exc
            header = line[1:].strip()
            record_no = len(ids) + 1
            if gene_id in seen:
                raise InputValidationError(
                    f"物种 {label!r} 的 FASTA {path}:{lineno}："
                    f"header 标准化后重复 Gene ID {gene_id!r}；"
                    f"第 {seen[gene_id]} 条与第 {record_no} 条记录重复")
            seen[gene_id] = record_no
            if not _ID_RE.match(gene_id):
                warnings.append(
                    f"{label}: Gene ID {gene_id!r} 含非常规字符，已原样保留；"
                    "请确认 OrthoFinder/DIAMOND 能接受该 ID")
            ids.append(gene_id)
            headers.append(header)
            seqs.append("")
            current = len(ids) - 1
            continue

        if current is None:
            raise InputValidationError(f"{path}:{lineno} 序列内容出现在第一个 header 之前")
        cleaned = "".join(line.split())
        if not cleaned:
            continue
        upper = cleaned.upper()
        bad = sorted(set(upper) - _CANONICAL - _TOLERATED)
        if bad:
            raise InputValidationError(
                f"{path}:{lineno} 序列含不允许的字符：{''.join(bad)!r}；"
                "本模块不会静默改写序列")
        if "X" in upper:
            warnings.append(f"{path.name}: {ids[current]} 含未知氨基酸 X，已原样保留")
        seqs[current] += cleaned

    if not ids:
        raise InputValidationError(f"FASTA 没有任何序列记录：{path}")
    for i, seq in enumerate(seqs):
        if not seq:
            raise InputValidationError(f"{path}: 序列 {ids[i]} 为空")
    return ids, seqs, headers, warnings


def _species_id(value: str, used: set[str]) -> str:
    base = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip()).strip("._-")
    if not base or base.upper() in {"CON", "PRN", "AUX", "NUL"} \
            or re.match(r"^(?:COM[1-9]|LPT[1-9])$", base.upper()):
        raise InputValidationError(f"无法从 {value!r} 生成合法 Windows species_id")
    candidate = base
    n = 2
    while candidate in used:
        candidate = f"{base}_{n}"
        n += 1
    used.add(candidate)
    return candidate


def write_input_manifest(path: Path, species: tuple[SpeciesInput, ...],
                         *, software_version: str = "") -> Path:
    """写 input_manifest.json（含完整恢复信息）。"""
    payload = {
        "schema_version": "panvariome-orthofinder-input/1",
        "created_at": datetime.now().isoformat(timespec="seconds"),
        "software_version": software_version,
        "species": [{
            "species_id": s.species_id,
            "species_name": s.species_name,
            "original_filename": s.original_filename,
            "fasta_path": str(s.fasta_path.resolve()),
            "staged_fasta_path": str(s.staged_fasta_path.resolve()),
            "fasta_sha256": s.fasta_sha256,
            "sequence_count": s.sequence_count,
            "gene_ids": list(s.gene_ids),
            "standardized_headers": [f">{gid}" for gid in s.gene_ids],
            "headers": list(s.headers),  # 原始 header，仅用于追溯
            "warnings": list(s.warnings),
        } for s in species],
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8", newline="\n")
    return path


def prepare_inputs(
    fasta_paths: list[Path] | tuple[Path, ...],
    staging_dir: Path,
    *,
    species_names: list[str] | tuple[str, ...] | None = None,
    software_version: str = "",
) -> tuple[SpeciesInput, ...]:
    """校验 FASTA，并把标准化 header 后的内容写入 staging；原文件不变。"""
    paths = [Path(p) for p in fasta_paths]
    if len(paths) < 2:
        raise InputValidationError("OrthoFinder 集成至少需要 2 个物种 FASTA")
    if species_names is not None and len(species_names) != len(paths):
        raise InputValidationError("物种名称数量与 FASTA 数量不一致")
    staging = Path(staging_dir)
    if staging.exists():
        if not staging.is_dir() or any(staging.iterdir()):
            raise InputValidationError(f"staging 目录已存在且非空，拒绝混入旧文件：{staging}")
    else:
        try:
            staging.mkdir(parents=True)
        except OSError as exc:
            raise InputValidationError(
                f"无法创建 staging 目录：{staging}；Windows 错误：{exc}") from exc

    used: set[str] = set()
    out: list[SpeciesInput] = []
    for i, src in enumerate(paths):
        name = str(species_names[i]).strip() if species_names is not None else src.stem
        sid = _species_id(name, used)
        ids, seqs, headers, warnings = _parse_fasta(src, species_name=name)
        staged = staging / f"{sid}.fa"
        try:
            write_normalized_fasta(staged, ids, seqs)
        except OSError as exc:
            raise InputValidationError(
                f"无法写入标准化 staging FASTA {staged}：{exc}") from exc
        out.append(SpeciesInput(
            species_id=sid,
            species_name=name,
            fasta_path=src,
            staged_fasta_path=staged,
            original_filename=src.name,
            sequence_count=len(ids),
            fasta_sha256=_sha256(src),
            gene_ids=tuple(ids),
            headers=tuple(headers),
            warnings=tuple(warnings),
        ))

    write_input_manifest(staging / "input_manifest.json", tuple(out),
                         software_version=software_version)
    return tuple(out)

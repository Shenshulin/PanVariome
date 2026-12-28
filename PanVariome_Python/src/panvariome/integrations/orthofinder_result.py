"""OrthoFinder 结果解析、Gene ID 映射与现有 OG 数据链路适配。

不复制 `pangenome/orthofinder.py` 的计数/校验算法；只负责：
1. 解析 SpeciesIDs / SequenceIDs；
2. 恢复 (species_id, original_id) 映射；
3. 做基因级完整性断言；
4. 调用 `convert_result()` + `load_gene_count()` 得到现有 `OgMatrix`。
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

from panvariome.pangenome import io as pg_io
from panvariome.pangenome import orthofinder as pg_of

from .orthofinder_exceptions import ResultIntegrityError, ResultParseError
from .orthofinder_models import (
    ConvertedResult, GeneMapping, OrthofinderRunResult, ResultFiles, SpeciesInput,
)

__all__ = [
    "convert_result", "normalize_gene_count_tsv", "parse_species_ids", "parse_sequence_ids",
]


def normalize_gene_count_tsv(path: Path) -> dict[str, int]:
    """清理 OrthoFinder 原始 GeneCount 中由重复 CR 造成的空白行。

    只删除真正空白行（包括 `\r\r\n` 解析出的空行），保留所有非空记录与空字段。
    原文件若使用 CRLF 则继续写 CRLF；LF 文件继续写 LF。
    """
    if not path.is_file():
        return {"removed": 0, "changed": 0}
    original = path.read_bytes()
    text = original.decode("utf-8")
    style = "\r\n" if "\r\n" in text else "\n"
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    body = lines[:-1] if lines and lines[-1] == "" else lines
    removed = sum(1 for line in body if line.strip() == "")
    kept = [line for line in body if line.strip() != ""]
    new_text = (style.join(kept) + style) if kept else ""
    if new_text.encode("utf-8") == original:
        return {"removed": 0, "changed": 0}
    path.write_bytes(new_text.encode("utf-8"))
    return {"removed": removed, "changed": 1}


def _read_lines(path: Path) -> list[str]:
    if not path.is_file():
        raise ResultParseError(f"缺少结果文件：{path}")
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    return [ln.rstrip("\r") for ln in lines if ln.strip()]


def parse_species_ids(path: Path) -> dict[str, str]:
    """`0: Species_A.fa` -> `{0: Species_A}`。"""
    out: dict[str, str] = {}
    for line in _read_lines(path):
        if ":" not in line:
            raise ResultParseError(f"SpeciesIDs.txt 行格式无法识别：{line!r}")
        idx, name = line.split(":", 1)
        out[idx.strip()] = Path(name.strip()).stem
    return out


def parse_sequence_ids(path: Path) -> dict[str, tuple[str, str]]:
    """`0_0: Core1_A` -> `{0_0: (0, Core1_A)}`。"""
    out: dict[str, tuple[str, str]] = {}
    for line in _read_lines(path):
        if ":" not in line:
            raise ResultParseError(f"SequenceIDs.txt 行格式无法识别：{line!r}")
        sid, gene = line.split(":", 1)
        sid = sid.strip()
        gene = gene.strip()
        if "_" not in sid:
            raise ResultParseError(f"SequenceIDs.txt 中 sequence id 格式异常：{sid!r}")
        sp_idx, _seq_idx = sid.split("_", 1)
        out[sid] = (sp_idx, gene)
    return out


def _read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    lines = _read_lines(path)
    if not lines:
        raise ResultParseError(f"结果表为空：{path}")
    header = lines[0].split("\t")
    rows = [ln.split("\t") for ln in lines[1:]]
    return header, rows


def _unassigned_by_species(path: Path) -> dict[str, list[str]]:
    header, rows = _read_tsv(path)
    cols = [c.strip() for c in header[1:]]
    out: dict[str, list[str]] = {c: [] for c in cols}
    for row in rows:
        for i, sp in enumerate(cols, 1):
            cell = row[i] if i < len(row) else ""
            out[sp].extend(x.strip() for x in str(cell).split(",") if x.strip())
    return out


def _species_lookup(species: tuple[SpeciesInput, ...]) -> dict[str, SpeciesInput]:
    return {s.staged_fasta_path.stem: s for s in species}


def build_gene_mappings(
    result_dir: Path, species: tuple[SpeciesInput, ...],
) -> tuple[list[GeneMapping], dict[str, SpeciesInput]]:
    """恢复 Sequence ID -> 原始 FASTA ID -> (species_id, original_id) 映射。"""
    wd = result_dir / "WorkingDirectory"
    sp_ids = parse_species_ids(wd / "SpeciesIDs.txt")
    seq_ids = parse_sequence_ids(wd / "SequenceIDs.txt")
    by_of_species = _species_lookup(species)

    mappings: list[GeneMapping] = []
    seen: set[tuple[str, str]] = set()
    for seq_id, (sp_idx, gene) in seq_ids.items():
        of_species = sp_ids.get(sp_idx)
        if of_species is None:
            raise ResultParseError(f"SequenceIDs.txt 的 species index {sp_idx!r} 无对应 SpeciesID")
        src = by_of_species.get(of_species)
        if src is None:
            raise ResultParseError(f"OrthoFinder 物种 {of_species!r} 不在 input manifest 中")
        key = (src.species_id, gene)
        if key in seen:
            raise ResultIntegrityError(f"同一物种出现重复原始 Gene ID：{key}")
        seen.add(key)
        mappings.append(GeneMapping(
            species_id=src.species_id, original_id=gene,
            orthofinder_species_id=of_species, orthofinder_sequence_id=seq_id))
    return mappings, by_of_species


def _counter_of_input(species: tuple[SpeciesInput, ...]) -> Counter[tuple[str, str]]:
    c: Counter[tuple[str, str]] = Counter()
    for s in species:
        c.update((s.species_id, gid) for gid in s.gene_ids)
    return c


def _flatten_genes(value: Any) -> list[str]:
    """Orthogroups 成员表是 list[list[str]]；未分配表是 list[str]。"""
    out: list[str] = []
    if isinstance(value, (list, tuple)):
        for item in value:
            if isinstance(item, (list, tuple)):
                out.extend(x.strip() for x in item if str(x).strip())
            else:
                text = str(item).strip()
                if text:
                    out.append(text)
    return out


def _counter_of_genes(
    by_of_species: dict[str, SpeciesInput],
    genes_by_of_species: dict[str, Any],
    context: str,
) -> Counter[tuple[str, str]]:
    c: Counter[tuple[str, str]] = Counter()
    for of_species, genes in genes_by_of_species.items():
        src = by_of_species.get(of_species)
        if src is None:
            raise ResultParseError(f"{context} 含未知 OrthoFinder 物种 {of_species!r}")
        c.update((src.species_id, g) for g in _flatten_genes(genes))
    return c


def validate_gene_integrity(
    species: tuple[SpeciesInput, ...],
    mappings: list[GeneMapping],
    result_dir: Path,
) -> tuple[int, int]:
    """返回 (assigned_gene_count, unassigned_gene_count)，失败时抛异常。"""
    expected = _counter_of_input(species)
    mapped = Counter((m.species_id, m.original_id) for m in mappings)
    if mapped != expected:
        missing = sorted(set(expected) - set(mapped))
        extra = sorted(set(mapped) - set(expected))
        raise ResultIntegrityError(
            f"SequenceIDs 映射与输入基因不一致；缺少={missing[:5]} 额外={extra[:5]}")

    og = pg_of.read_orthogroups(result_dir)
    if not og.get("ok"):
        raise ResultParseError(str(og.get("message") or "Orthogroups.tsv 解析失败"))
    members = og["members"]
    assert isinstance(members, dict)
    by_of_species = _species_lookup(species)

    assigned = _counter_of_genes(by_of_species, members, "Orthogroups.tsv")  # type: ignore[arg-type]
    un_path = result_dir / "Orthogroups" / "Orthogroups_UnassignedGenes.tsv"
    unassigned = _counter_of_genes(
        by_of_species, _unassigned_by_species(un_path), "UnassignedGenes") if un_path.is_file() \
        else Counter()

    combined = assigned + unassigned
    overlap = {k for k in assigned if k in unassigned}
    if overlap:
        raise ResultIntegrityError(f"基因同时出现在 OG 与未分配集合：{sorted(overlap)[:5]}")
    if combined != expected:
        missing = sorted(set(expected) - set(combined))
        extra = sorted(set(combined) - set(expected))
        dup = sorted(k for k, v in combined.items() if v > 1)
        raise ResultIntegrityError(
            f"基因完整性校验失败；缺少={missing[:5]} 额外={extra[:5]} 重复={dup[:5]}")
    return sum(assigned.values()), sum(unassigned.values())


def convert_result(
    run: OrthofinderRunResult,
    species: tuple[SpeciesInput, ...],
    *,
    converted_dir: Path | None = None,
) -> ConvertedResult:
    """把一次成功运行转换为 PanVariome 现有 `OgMatrix`。"""
    if run.status != "completed" or run.result_dir is None:
        raise ResultParseError(f"只能转换成功运行的结果（当前状态 {run.status}）")
    result_dir = Path(run.result_dir)
    gc_format = normalize_gene_count_tsv(
        result_dir / "Orthogroups" / "Orthogroups.GeneCount.tsv")
    mappings, by_of_species = build_gene_mappings(result_dir, species)
    assigned_n, unassigned_n = validate_gene_integrity(species, mappings, result_dir)

    out_dir = converted_dir or result_dir.parent / "converted"
    converted = pg_of.convert_result(
        result_dir, out_dir,
        species_order=[s.staged_fasta_path.stem for s in species],
        params=run.versions.as_dict(), block_on_mismatch=True)
    if not converted.get("ok"):
        raise ResultIntegrityError("; ".join(str(x) for x in converted["report"].get("errors", [])))

    paths = converted["paths"]
    gc_path = Path(str(paths["gene_count"]))
    matrix = pg_io.load_gene_count(gc_path)
    if matrix is None:
        raise ResultParseError(f"转换后的 GeneCount 无法读取：{gc_path}")

    og = pg_of.read_orthogroups(result_dir)
    members = og["members"]
    order = [s.staged_fasta_path.stem for s in species]
    calc = pg_of.count_matrix(og["og"], order, members)  # type: ignore[arg-type]
    if list(matrix.mat.columns) != order:
        raise ResultIntegrityError(
            f"GeneCount 物种列顺序错误：{list(matrix.mat.columns)} != {order}")
    if calc.to_numpy().tolist() != matrix.mat.to_numpy(dtype=float).tolist():
        raise ResultIntegrityError("转换后 GeneCount 与成员表逐格不一致")

    files = ResultFiles(
        results_dir=result_dir,
        orthogroups=result_dir / "Orthogroups" / "Orthogroups.tsv",
        gene_count=result_dir / "Orthogroups" / "Orthogroups.GeneCount.tsv",
        unassigned=result_dir / "Orthogroups" / "Orthogroups_UnassignedGenes.tsv",
        sequence_ids=result_dir / "WorkingDirectory" / "SequenceIDs.txt",
        species_ids=result_dir / "WorkingDirectory" / "SpeciesIDs.txt",
        log=run.log_path,
        converted_dir=out_dir,
        conversion_report=Path(str(paths["report"])),
    )
    warnings = tuple(str(x) for x in converted["report"].get("warnings", []))
    if gc_format["removed"]:
        warnings += (f"已清理 Orthogroups.GeneCount.tsv 空白行 "
                     f"{gc_format['removed']} 条",)
    warnings += (f"基因完整性：OG 成员 {assigned_n}，未分配 {unassigned_n}",)
    return ConvertedResult(gene_count=matrix, species=species,
                           mappings=tuple(mappings), run=run, files=files,
                           warnings=warnings)

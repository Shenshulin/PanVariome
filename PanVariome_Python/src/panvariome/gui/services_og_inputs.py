"""从 B1 过滤结果生成 OrthoFinder 输入（Phase 6.9）。

用户在 OG 页选择 B1 的输出目录、运行号与基因家族：

* 同一 Genome 的多个家族可以合并为一个 FASTA（默认）；
* 也可以按“家族_Genome”拆成多个输入；
* 序列优先取 `filtered_candidates`，缺失时回退 `candidate_genes`；
* 只读已有 FASTA，生成的新文件写在 `<out>/<run_id>/og_inputs/<tag>/`。
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.pangenome.fasta import read_fasta

FILTERED_DIR = "filtered_candidates"
CANDIDATE_DIR = "candidate_genes"
OG_INPUT_DIR = "og_inputs"


def list_output_runs(out_root: str | Path) -> list[str]:
    base = Path(out_root)
    if not base.is_dir():
        return []
    runs: list[str] = []
    for path in base.iterdir():
        if not path.is_dir():
            continue
        if (path / FILTERED_DIR).is_dir() or (path / CANDIDATE_DIR).is_dir():
            runs.append(path.name)
    return sorted(runs, reverse=True)


def list_run_families(out_root: str | Path, run_id: str) -> list[str]:
    base = Path(out_root) / str(run_id)
    for name in (FILTERED_DIR, CANDIDATE_DIR):
        folder = base / name
        if not folder.is_dir():
            continue
        families = sorted(p.name for p in folder.iterdir() if p.is_dir())
        if families:
            return families
    return []


def _family_folder(out_root: Path, run_id: str, family: str) -> tuple[Path | None, str]:
    base = out_root / str(run_id)
    filtered = base / FILTERED_DIR / family
    if filtered.is_dir():
        return filtered, FILTERED_DIR
    candidate = base / CANDIDATE_DIR / family
    if candidate.is_dir():
        return candidate, CANDIDATE_DIR
    return None, ""


def _genome_from_stem(stem: str, family: str) -> str:
    name = stem[len(family) + 1:] if stem.startswith(f"{family}_") else stem
    suffix = ".candidates"
    if name.endswith(suffix):
        name = name[: -len(suffix)]
    return name


def collect_family_files(out_root: str | Path, run_id: str,
                         families: Sequence[str]) -> dict[str, dict[str, Path]]:
    base = Path(out_root)
    result: dict[str, dict[str, Path]] = {}
    for family in families:
        folder, _kind = _family_folder(base, run_id, family)
        files: dict[str, Path] = {}
        if folder is not None:
            for path in sorted(folder.glob("*.fa")):
                genome = _genome_from_stem(path.stem, family)
                if genome and genome not in files:
                    files[genome] = path
        result[family] = files
    return result


def _read_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    seen: set[str] = set()
    for ident, seq in read_fasta(path).items():
        key = str(ident).strip()
        text = str(seq).strip()
        if not key or not text or key in seen:
            continue
        seen.add(key)
        records.append((key, text))
    return records


def _tag(families: Iterable[str]) -> str:
    text = "+".join(sorted(str(f) for f in families))
    return re.sub(r"[^0-9A-Za-z_.-]+", "_", text).strip("_") or "families"


def build_og_fastas(
    out_root: str | Path,
    run_id: str,
    families: Sequence[str],
    *,
    merge_per_genome: bool = True,
    dest_dir: str | Path | None = None,
) -> dict[str, Any]:
    """兼容入口：从 `<out>/<run_id>/(filtered_candidates|candidate_genes)` 生成。"""
    base = Path(out_root) / str(run_id)
    filtered = base / FILTERED_DIR
    if not filtered.is_dir():
        filtered = base / CANDIDATE_DIR
    result = build_og_fastas_from_dir(
        filtered, families, merge_per_genome=merge_per_genome, dest_dir=dest_dir)
    result["run_id"] = str(run_id)
    return result


def families_in_filtered_dir(filtered_dir: str | Path) -> list[str]:
    """过滤目录下的家族子目录（排除 og_inputs 等非家族目录）。"""
    base = Path(filtered_dir)
    if not base.is_dir():
        return []
    return sorted(path.name for path in base.iterdir()
                  if path.is_dir() and path.name != OG_INPUT_DIR)


def _files_in_family_dir(family_dir: Path, family: str) -> dict[str, Path]:
    files: dict[str, Path] = {}
    if not family_dir.is_dir():
        return files
    for path in sorted(family_dir.glob("*.fa")):
        genome = _genome_from_stem(path.stem, family)
        if genome and genome not in files:
            files[genome] = path
    return files


def build_og_fastas_from_dir(
    filtered_dir: str | Path,
    families: Sequence[str],
    *,
    merge_per_genome: bool = True,
    dest_dir: str | Path | None = None,
) -> dict[str, Any]:
    """直接以 `filtered_candidates` 目录为输入，生成 OrthoFinder FASTA。

    只选 1 个家族时不做合并（每个 Genome 一个 `<Genome>.fa`）；
    选多个家族且 `merge_per_genome=True` 时按 Genome 合并并去重；
    否则按 `家族_Genome` 拆分。
    """
    base = Path(filtered_dir)
    if not base.is_dir():
        raise PanVariomeError(f"目录不存在：{base}")
    wanted = [str(f) for f in families if str(f)]
    if not wanted:
        raise PanVariomeError("请至少选择一个基因家族")
    mapping = {family: _files_in_family_dir(base / family, family)
               for family in wanted}
    missing = [family for family in wanted if not mapping[family]]
    if missing:
        raise PanVariomeError("以下家族没有可用的候选 FASTA：" + ", ".join(missing))

    merged = bool(merge_per_genome) and len(wanted) > 1
    target = (Path(dest_dir) if dest_dir is not None
              else base.parent / OG_INPUT_DIR / _tag(wanted))
    target.mkdir(parents=True, exist_ok=True)

    warnings: list[str] = []
    files: dict[str, str] = {}
    species: list[str] = []
    if len(wanted) == 1:
        family = wanted[0]
        for genome, path in sorted(mapping[family].items()):
            records = _read_records(path)
            if not records:
                warnings.append(f"{family}/{genome}: 没有序列")
                continue
            dest = target / f"{genome}.fa"
            write_fasta([(ident, "", seq) for ident, seq in records], dest, width=60)
            files[genome] = str(dest)
            species.append(genome)
    elif merged:
        genomes = sorted({genome for family in wanted
                          for genome in mapping[family]})
        for genome in genomes:
            records: list[tuple[str, str]] = []
            seen: set[str] = set()
            for family in wanted:
                path = mapping[family].get(genome)
                if path is None:
                    continue
                for ident, seq in _read_records(path):
                    if ident in seen:
                        continue
                    seen.add(ident)
                    records.append((ident, seq))
            if not records:
                warnings.append(f"{genome}: 合并后没有序列")
                continue
            dest = target / f"{genome}.fa"
            write_fasta([(ident, "", seq) for ident, seq in records], dest, width=60)
            files[genome] = str(dest)
            species.append(genome)
    else:
        for family in wanted:
            for genome, path in sorted(mapping[family].items()):
                records = _read_records(path)
                if not records:
                    warnings.append(f"{family}/{genome}: 没有序列")
                    continue
                label = f"{family}_{genome}"
                dest = target / f"{label}.fa"
                write_fasta([(ident, "", seq) for ident, seq in records], dest, width=60)
                files[label] = str(dest)
                species.append(label)

    if len(species) < 2:
        raise PanVariomeError("OrthoFinder 至少需要 2 个物种 FASTA")
    return {
        "ok": True,
        "families": wanted,
        "merged": merged,
        "dir": str(target),
        "files": files,
        "species": species,
        "warnings": warnings,
    }



__all__ = [
    "FILTERED_DIR", "CANDIDATE_DIR", "OG_INPUT_DIR",
    "list_output_runs", "list_run_families", "collect_family_files",
    "families_in_filtered_dir", "build_og_fastas", "build_og_fastas_from_dir",
]

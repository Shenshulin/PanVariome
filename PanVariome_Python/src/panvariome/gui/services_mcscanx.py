"""MCScanX 全基因组共线性分析（Genome Evolution）。

输入来自项目里已准备（preparation 完成）的基因组：
`genomes/<gid>/prepared/proteins.fasta` + `gene_protein_map.tsv` + 项目 GFF3。

流程：GFF/FASTA 合并（ID 前缀）→ DIAMOND 12 列 m8 → MCScanX →
duplicate_gene_classifier → 解析为 TSV/summary。

所有产物写在 `<项目根>/runs/MCScanX_<时间>-<id>/`，与 B1 运行目录同级；
先写 `.staging`，成功后再原子改名，失败清理临时目录。
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import time
import uuid
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from panvariome import __version__
from panvariome.core import process, toolconfig
from panvariome.core.exceptions import Cancelled, PanVariomeError
from panvariome.homology.cleaning.gff_parser import read_gff3
from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.homology.core.models import new_run_id
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.genome.gene_protein_map import read_mapping
from panvariome.homology.workflows import family_cache as _fcache
from panvariome.integrations import diamond
from panvariome.pangenome.fasta import read_fasta

from . import services_project as sp
from .services_project_b1_outputs import resolve_run_output_dir

__all__ = [
    "CLASS_LABELS", "SUMMARY_COLUMNS", "CLASSIFICATION_COLUMNS",
    "MCScanXParams", "mcscanx_genomes",
    "build_mcscanx_inputs", "parse_gene_type", "parse_collinearity",
    "run_mcscanx_task", "list_mcscanx_runs", "analyze_identified_genes",
    "parse_collinearity_pairs", "compute_collinear_kaks",
    "query_family_collinear_kaks", "KAKS_EXPORT_COLUMNS", "FAMILY_KAKS_COLUMNS",
    "load_mcscanx_summary", "load_mcscanx_classification_preview",
    "export_mcscanx_summary", "export_mcscanx_classification",
    "parse_mcscanx_gene_ids",
    "query_mcscanx_classification_by_ids", "query_mcscanx_kaks_by_ids",
    "query_mcscanx_by_ids",
    "build_self_blast_inputs",
    "MCSCANX_CACHE_SCHEMA_VERSION", "MCSCANX_CACHE_ROOT",
    "mcscanx_cache_dir", "mcscanx_genome_fingerprint",
    "validate_mcscanx_genome_cache", "publish_mcscanx_genome_cache",
    "restore_mcscanx_genome_cache",
    "mcscanx_result_fingerprints", "mcscanx_stable_run_id",
]

CLASS_LABELS: dict[int, str] = {
    0: "Singleton",
    1: "Dispersed",
    2: "Proximal",
    3: "Tandem",
    4: "WGD/Segmental",
}
SUMMARY_COLUMNS: tuple[str, ...] = (
    "Genome", "Total_Genes", "Singleton", "Dispersed",
    "Proximal", "Tandem", "WGD/Segmental",
)
CLASSIFICATION_COLUMNS: tuple[str, ...] = (
    "Genome", "Gene_ID", "Protein_ID", "Code", "Class",
)

# -- per-genome self 结果缓存 ----------------------------------------------
MCSCANX_CACHE_SCHEMA_VERSION = 1
MCSCANX_CACHE_ROOT = Path("cache") / "mcscanx"
MCSCANX_CACHE_MANIFEST = "manifest.json"
MCSCANX_CACHE_COMPLETION = "completion.json"
MCSCANX_CACHE_SELF = "self"
# 必需的自比对产物；`.tandem` 是可选文件（无串联重复时不生成）。
_MCSCANX_SELF_REQUIRED = (
    ".gff", ".fasta", ".id_map.tsv", "self_db.dmnd", ".blast",
    ".collinearity", ".gene_type",
)

_DEFAULT_PARAMS: dict[str, Any] = {
    "min_block": 5,
    "evalue": 1e-5,
    "top": 5,
    "threads": min(4, os.cpu_count() or 1),
    "cross_genome": False,
}


def _params(raw: Mapping[str, Any] | None) -> dict[str, Any]:
    out = dict(_DEFAULT_PARAMS)
    for key in out:
        if raw and raw.get(key) not in (None, ""):
            out[key] = raw[key]
    out["min_block"] = max(1, int(out["min_block"]))
    out["evalue"] = float(out["evalue"])
    out["top"] = max(1, int(out["top"]))
    out["threads"] = max(1, int(out["threads"]))
    out["cross_genome"] = bool(out.get("cross_genome"))
    return out


def _path_root(root: str | Path) -> Path:
    return Path(root).expanduser().resolve()


# -- per-genome 缓存：fingerprint / 校验 / 发布 / 恢复 --------------------

def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _stable_json(payload: Mapping[str, Any]) -> str:
    return json.dumps(payload, ensure_ascii=False, sort_keys=True,
                      separators=(",", ":"))


def _sha256_text(text: str) -> str:
    return sha256(text.encode("utf-8")).hexdigest()


def _sha256_file(path: str | Path) -> str:
    h = sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(dict(payload), fh, ensure_ascii=False, indent=2)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    except OSError:
        tmp.unlink(missing_ok=True)
        raise
    return path


def _mcscanx_genome_fingerprint_payload(
    genome_id: str,
    *,
    proteins_sha: str,
    mapping_sha: str,
    gff3_sha: str,
    params: Mapping[str, Any],
    diamond_version: str,
    mcscanx_sha: str,
) -> dict[str, Any]:
    """self 结果的稳定指纹载荷（threads 与 cross_genome 不影响 self 结果）。"""
    return {
        "schema_version": MCSCANX_CACHE_SCHEMA_VERSION,
        "genome_id": str(genome_id),
        "proteins_sha256": str(proteins_sha),
        "gene_protein_map_sha256": str(mapping_sha),
        "gff3_sha256": str(gff3_sha),
        "min_block": int(params.get("min_block") or 0),
        "evalue": float(params.get("evalue") or 0.0),
        "top": int(params.get("top") or 0),
        "panvariome_version": __version__,
        "diamond_version": str(diamond_version or "unknown"),
        "mcscanx_sha256": str(mcscanx_sha or ""),
    }


def mcscanx_genome_fingerprint(
    genome_id: str,
    *,
    proteins_sha: str,
    mapping_sha: str,
    gff3_sha: str,
    params: Mapping[str, Any],
    diamond_version: str,
    mcscanx_sha: str,
) -> str:
    """单个 Genome self 结果的缓存指纹。"""
    payload = _mcscanx_genome_fingerprint_payload(
        genome_id, proteins_sha=proteins_sha, mapping_sha=mapping_sha,
        gff3_sha=gff3_sha, params=params, diamond_version=diamond_version,
        mcscanx_sha=mcscanx_sha)
    return _sha256_text(_stable_json(payload))


def mcscanx_cache_dir(root: str | Path, genome_id: str,
                      fingerprint: str) -> Path:
    return (ProjectPaths(_path_root(root)).root / MCSCANX_CACHE_ROOT
            / str(genome_id) / str(fingerprint))


def _self_file_names(genome_id: str) -> list[str]:
    return [f"{genome_id}{suffix}" if suffix.startswith(".")
            else suffix for suffix in _MCSCANX_SELF_REQUIRED]


def validate_mcscanx_genome_cache(
    root: str | Path, genome_id: str, fingerprint: str,
) -> tuple[bool, str, dict[str, Path]]:
    """检查缓存 manifest/completion、schema/fingerprint、状态与文件哈希。"""
    cache_dir = mcscanx_cache_dir(root, genome_id, fingerprint)
    manifest_path = cache_dir / MCSCANX_CACHE_MANIFEST
    completion_path = cache_dir / MCSCANX_CACHE_COMPLETION
    if not manifest_path.is_file() or not completion_path.is_file():
        return False, "缓存 manifest 或 completion 缺失", {}
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        completion = json.loads(completion_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return False, f"缓存 JSON 无法解析：{exc}", {}
    if manifest.get("schema_version") != MCSCANX_CACHE_SCHEMA_VERSION \
            or completion.get("schema_version") != MCSCANX_CACHE_SCHEMA_VERSION:
        return False, "缓存 schema 不匹配", {}
    if manifest.get("fingerprint") != fingerprint \
            or completion.get("fingerprint") != fingerprint:
        return False, "缓存 fingerprint 不匹配", {}
    if completion.get("status") != "success":
        return False, "缓存状态不是 success", {}
    if str(completion.get("genome_id") or "") != str(genome_id):
        return False, "缓存 Genome 身份不匹配", {}
    hashes = dict(completion.get("files") or {})
    names = _self_file_names(str(genome_id))
    tandem_name = f"{genome_id}.tandem"
    if tandem_name in hashes:
        names.append(tandem_name)
    files: dict[str, Path] = {}
    for name in names:
        path = cache_dir / MCSCANX_CACHE_SELF / name
        if not path.is_file():
            return False, f"缺少缓存文件：{name}", {}
        # 无 DIAMOND 命中 / 无共线性区块时 MCScanX 会写出合法的空文件；
        # 完整性仍由 completion.json 里的 SHA256 保证。
        if path.stat().st_size == 0 and not name.endswith(
                (".blast", ".collinearity", ".tandem")):
            return False, f"缓存文件为空：{name}", {}
        if name not in hashes:
            return False, f"缓存文件未登记 SHA256：{name}", {}
        if hashes[name] != _sha256_file(path):
            return False, f"缓存文件 SHA256 不匹配：{name}", {}
        files[name] = path
    return True, "", files


def publish_mcscanx_genome_cache(
    root: str | Path,
    genome_id: str,
    fingerprint: str,
    payload: Mapping[str, Any],
    self_dir: str | Path,
) -> Path:
    """把一次成功的 self 产物原子发布到 `<project>/cache/mcscanx/<gid>/<fp>/`。"""
    base = ProjectPaths(_path_root(root)).root / MCSCANX_CACHE_ROOT / str(genome_id)
    base.mkdir(parents=True, exist_ok=True)
    final = base / str(fingerprint)
    if final.is_dir() and validate_mcscanx_genome_cache(
            root, genome_id, fingerprint)[0]:
        return final
    tmp = Path(tempfile.mkdtemp(prefix=f".{fingerprint}.", dir=str(base)))
    try:
        cache_self = tmp / MCSCANX_CACHE_SELF
        cache_self.mkdir(parents=True, exist_ok=True)
        required = _self_file_names(str(genome_id))
        for name in required:
            source = Path(self_dir) / name
            if not source.is_file():
                raise PanVariomeError("缓存发布缺少 self 产物：" + name)
            shutil.copy2(source, cache_self / name)
        tandem = Path(self_dir) / f"{genome_id}.tandem"
        if tandem.is_file():
            shutil.copy2(tandem, cache_self / tandem.name)
        names = sorted(p.name for p in cache_self.iterdir() if p.is_file())
        hashes = {name: _sha256_file(cache_self / name) for name in names}
        _atomic_write_json(tmp / MCSCANX_CACHE_MANIFEST, {
            "schema_version": MCSCANX_CACHE_SCHEMA_VERSION,
            "fingerprint": str(fingerprint),
            "fingerprint_payload": dict(payload),
            "genome_id": str(genome_id),
            "created_at": _utc_now(),
        })
        _atomic_write_json(tmp / MCSCANX_CACHE_COMPLETION, {
            "schema_version": MCSCANX_CACHE_SCHEMA_VERSION,
            "status": "success",
            "fingerprint": str(fingerprint),
            "genome_id": str(genome_id),
            "created_at": _utc_now(),
            "files": hashes,
        })
        backup = base / f".{fingerprint}.old-{uuid.uuid4().hex[:8]}"
        if final.exists():
            os.replace(final, backup)
        os.replace(tmp, final)
        if backup.exists():
            shutil.rmtree(backup, ignore_errors=True)
        return final
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def restore_mcscanx_genome_cache(
    cache_files: Mapping[str, Path], dest: str | Path,
) -> dict[str, str]:
    """把缓存 self 文件复制到当前运行的 self/<gid>/。"""
    target = Path(dest)
    target.mkdir(parents=True, exist_ok=True)
    restored: dict[str, str] = {}
    for name, source in cache_files.items():
        out = target / name
        shutil.copy2(source, out)
        restored[name] = str(out)
    return restored


def _result_params(params: Mapping[str, Any] | None) -> dict[str, Any]:
    """只保留会改变 MCScanX 结果的参数；threads 不影响结果。"""
    cfg = _params(params)
    return {key: cfg[key] for key in ("min_block", "evalue", "top", "cross_genome")}


def mcscanx_result_fingerprints(
    root: str | Path,
    genome_ids: Sequence[str],
    params: Mapping[str, Any] | None = None,
    *,
    diamond_version: str | None = None,
    mcscanx_sha: str | None = None,
) -> dict[str, tuple[str, dict[str, Any]]]:
    """计算每个 Genome 的 self 结果指纹；供稳定运行目录与缓存校验共用。"""
    root_path = _path_root(root)
    rows = {row["genome_id"]: row for row in mcscanx_genomes(root_path)}
    cfg = _params(params)
    dmnd = str(diamond_version if diamond_version is not None else _diamond_version())
    mcs = str(mcscanx_sha if mcscanx_sha is not None else _mcscanx_tool_sha())
    out: dict[str, tuple[str, dict[str, Any]]] = {}
    for gid in sorted({str(item) for item in genome_ids}):
        row = rows.get(gid)
        if not row or not row.get("prepared"):
            continue
        try:
            proteins_sha, mapping_sha, gff3_sha = _cache_input_hashes(row)
            payload = _mcscanx_genome_fingerprint_payload(
                gid, proteins_sha=proteins_sha, mapping_sha=mapping_sha,
                gff3_sha=gff3_sha, params=cfg, diamond_version=dmnd,
                mcscanx_sha=mcs)
            out[gid] = (_sha256_text(_stable_json(payload)), payload)
        except Exception:  # noqa: BLE001 - 指纹失败交给运行路径处理
            continue
    return out


def mcscanx_stable_run_id(
    genome_ids: Sequence[str],
    params: Mapping[str, Any] | None,
    fingerprints: Mapping[str, tuple[str, dict[str, Any]]],
) -> str:
    """同一组 Genome + 同一结果参数 → 同一项目内输出目录后缀。"""
    wanted = sorted({str(item) for item in genome_ids})
    payload = {
        "schema_version": MCSCANX_CACHE_SCHEMA_VERSION,
        "genomes": wanted,
        "params": _result_params(params),
        "genome_fingerprints": {gid: value[0]
                                for gid, value in sorted(fingerprints.items())},
    }
    return _sha256_text(_stable_json(payload))[:16]


def _validate_reusable_mcscanx_run(
    root: str | Path,
    wanted: Sequence[str],
    cfg: Mapping[str, Any],
    run_key: str,
    fingerprints: Mapping[str, tuple[str, dict[str, Any]]],
) -> Path | None:
    """已完成的整次结果是否可直接复用。"""
    run_dir = ProjectPaths(_path_root(root)).run_root(f"MCScanX_{run_key}")
    summary_path = run_dir / "summary.json"
    if not summary_path.is_file():
        return None
    try:
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if summary.get("ok") is not True or summary.get("run_key") != run_key:
        return None
    if set(summary.get("genomes") or ()) != set(wanted):
        return None
    if summary.get("params") and _result_params(summary.get("params")) != _result_params(cfg):
        return None
    results = run_dir / "results"
    for name in ("gene_classification.tsv", "duplicate_summary.tsv",
                 "collinearity_blocks.tsv"):
        if not (results / name).is_file():
            return None
    for gid in wanted:
        pair = fingerprints.get(gid)
        if pair is None:
            return None
        valid, _reason, _files = validate_mcscanx_genome_cache(
            root, gid, pair[0])
        if not valid:
            return None
    return run_dir


def _cache_input_hashes(row: Mapping[str, Any]) -> tuple[str, str, str]:
    return (
        _sha256_file(Path(str(row["proteins"]))),
        _sha256_file(Path(str(row["mapping"]))),
        _sha256_file(Path(str(row["gff3"]))),
    )


def _mcscanx_tool_sha() -> str:
    """MCScanX 没有 --version，用 exe 文件 SHA256 作为工具身份。"""
    try:
        return _sha256_file(_tool("mcscanx"))
    except Exception:  # noqa: BLE001 - 指纹降级，由正常运行报缺工具
        return ""


def _diamond_version() -> str:
    try:
        return _fcache.diamond_version() or "unknown"
    except Exception:  # noqa: BLE001
        return "unknown"


# -- 项目基因组 -----------------------------------------------------------

def mcscanx_genomes(root: str | Path) -> list[dict[str, Any]]:
    """列出项目基因组及 MCScanX 可运行状态（不抛异常，逐行给 error）。"""
    root_path = _path_root(root)
    payload = sp.open_project(root_path)
    project = dict(payload.get("project") or {})
    paths = ProjectPaths(root_path)
    snapshot = sp.project_snapshot(root_path)
    prep_by_id = {str(row.get("genome_id") or ""): row
                  for row in snapshot.get("genomes") or []}
    rows: list[dict[str, Any]] = []
    for genome in project.get("genomes") or ():
        gid = str(genome.get("genome_id") or "")
        prepared = paths.genome_prepared(gid)
        proteins = prepared / "proteins.fasta"
        mapping = prepared / "gene_protein_map.tsv"
        gff3 = Path(str(genome.get("gff3") or ""))
        errors: list[str] = []
        prep_row = prep_by_id.get(gid) or {}
        prep_status = str(prep_row.get("preparation") or sp.STATUS_NOT_PREPARED)
        if prep_status != sp.STATUS_PREPARED:
            suffix = "（STALE，请重新运行 Preparation）" if prep_status == sp.STATUS_STALE else ""
            errors.append(f"Preparation 状态为 {prep_status}{suffix}")
        if not gff3.is_file():
            errors.append(f"GFF3 不存在：{gff3}")
        if not proteins.is_file():
            errors.append("缺少 prepared/proteins.fasta")
        if not mapping.is_file():
            errors.append("缺少 prepared/gene_protein_map.tsv")
        prepared_cds = prepared / "cds.fasta"
        original_cds = Path(str(genome.get("cds_fasta") or "")) if genome.get("cds_fasta") else None
        cds_path = (prepared_cds if prepared_cds.is_file()
                    else (original_cds if original_cds is not None and original_cds.is_file() else None))
        rows.append({
            "genome_id": gid,
            "species": str(genome.get("species") or gid),
            "gff3": str(gff3),
            "prepared": not errors,
            "error": "; ".join(errors),
            "proteins": str(proteins),
            "mapping": str(mapping),
            "cds": str(cds_path) if cds_path is not None else "",
            "has_cds": cds_path is not None,
        })
    return rows


# -- 输入构建 -------------------------------------------------------------

def _read_proteins(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for ident, seq in read_fasta(path).items():
        key = str(ident).strip()
        if key and key not in out:
            out[key] = str(seq).strip()
    return out


def _collect_genome(row: Mapping[str, Any], gid: str, logs: Path):
    """读一个基因组：映射 + GFF 坐标 + 蛋白，返回前缀化的 GFF/FASTA/映射行。"""
    mapping = read_mapping(row["mapping"])
    dup_genes = mapping["Gene_ID"][mapping["Gene_ID"].duplicated()]
    if not dup_genes.empty:
        sample = ", ".join(sorted(set(dup_genes.astype(str)))[:5])
        raise PanVariomeError(
            f"{gid} 的 gene_protein_map.tsv 有多个蛋白对应同一 Gene_ID：{sample}")
    dup_proteins = mapping["Protein_ID"][mapping["Protein_ID"].duplicated()]
    if not dup_proteins.empty:
        sample = ", ".join(sorted(set(dup_proteins.astype(str)))[:5])
        raise PanVariomeError(f"{gid} 的映射表 Protein_ID 重复：{sample}")

    idx = read_gff3(row["gff3"])
    if len(idx) == 0:
        raise PanVariomeError(f"{gid} 的 GFF3 无法解析或没有基因：{row['gff3']}")

    proteins = _read_proteins(Path(row["proteins"]))
    gff_lines: list[str] = []
    records: list[tuple[str, str, str]] = []
    map_rows: list[dict[str, Any]] = []
    missing_coords: list[str] = []
    missing_proteins: list[str] = []
    for _, item in mapping.iterrows():
        protein_id = str(item.get("Protein_ID") or "").strip()
        gene_id = str(item.get("Gene_ID") or "").strip()
        if not protein_id or not gene_id:
            continue
        seq = proteins.get(protein_id)
        if not seq:
            missing_proteins.append(f"{gid}\t{protein_id}")
            continue
        gene = idx.genes.get(gene_id)
        if gene is None:
            missing_coords.append(f"{gid}\t{gene_id}")
            continue
        prefix_id = f"{gid}__{protein_id}"
        # MCScanX 的 4 列 GFF 是 `chr gene start end`；chr 必须带 Genome 前缀，
        # 否则不同基因组的同名染色体（chr1）会被 MCScanX 当成同一条。
        chrom = f"{gid}__{gene.chr}".replace(" ", "_")
        gff_lines.append(f"{chrom}\t{prefix_id}\t{gene.start}\t{gene.end}")
        records.append((prefix_id, "", seq))
        map_rows.append({
            "Prefix_ID": prefix_id,
            "Genome": gid,
            "Gene_ID": gene_id,
            "Protein_ID": protein_id,
            "Chromosome": gene.chr,
            "Start": int(gene.start),
            "End": int(gene.end),
            "Strand": gene.strand or "",
        })
    if missing_proteins:
        detail = logs / f"missing_proteins_{gid}.txt"
        detail.write_text("\n".join(missing_proteins) + "\n", encoding="utf-8")
        raise PanVariomeError(
            f"{len(missing_proteins)} 个蛋白在 prepared/proteins.fasta 中缺失，"
            f"详见 {detail}")
    if missing_coords:
        detail = logs / f"missing_ids_{gid}.txt"
        detail.write_text("\n".join(missing_coords) + "\n", encoding="utf-8")
        raise PanVariomeError(
            f"{len(missing_coords)} 个基因在 GFF3 中找不到坐标，详见 {detail}")
    return gff_lines, records, map_rows


def _write_inputs(dest: Path, name: str, gff_lines, records, map_rows) -> dict[str, str]:
    dest.mkdir(parents=True, exist_ok=True)
    gff_path = dest / f"{name}.gff"
    gff_path.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    fasta_path = dest / f"{name}.fasta"
    write_fasta(records, fasta_path, width=60)
    id_map_path = dest / f"{name}.id_map.tsv"
    pd.DataFrame(map_rows).to_csv(id_map_path, sep="\t", index=False,
                                  encoding="utf-8", lineterminator="\n")
    return {"gff": str(gff_path), "fasta": str(fasta_path),
            "id_map": str(id_map_path), "name": name,
            "n_genes": len(records)}


def build_mcscanx_inputs(
    root: str | Path,
    genome_ids: Sequence[str],
    run_dir: str | Path,
    *,
    ctx: Any | None = None,
    params: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """把所选基因组整理成 MCScanX 的 `.gff`/`.blast`（12 列，全 vs 全）。"""
    cfg = _params(params)
    root_path = _path_root(root)
    genomes = {row["genome_id"]: row for row in mcscanx_genomes(root_path)}
    wanted = [str(g) for g in genome_ids]
    if not wanted:
        raise PanVariomeError("请至少选择一个已准备的基因组")
    unknown = [gid for gid in wanted if gid not in genomes]
    if unknown:
        raise PanVariomeError("项目里没有这些基因组：" + ", ".join(unknown))
    missing = [gid for gid in wanted if not genomes[gid]["prepared"]]
    if missing:
        detail = "; ".join(f"{gid}: {genomes[gid]['error']}" for gid in missing)
        raise PanVariomeError("以下基因组未准备完成，不能分析：" + detail)

    run_path = Path(run_dir)
    inputs = run_path / "inputs"
    logs = run_path / "logs"
    inputs.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)

    gff_lines: list[str] = []
    records: list[tuple[str, str, str]] = []
    map_rows: list[dict[str, Any]] = []
    total = len(wanted)
    for index, gid in enumerate(wanted, start=1):
        if ctx is not None:
            ctx.check()
            ctx.step(index - 1, total + 2, f"读取 {gid} 的注释与蛋白")
        lines, recs, rows = _collect_genome(genomes[gid], gid, logs)
        gff_lines.extend(lines)
        records.extend(recs)
        map_rows.extend(rows)
    if len(records) < 2:
        raise PanVariomeError("可用基因少于 2 个，无法做 MCScanX 分析")

    written = _write_inputs(inputs, "mcscanx_input", gff_lines, records, map_rows)
    if ctx is not None:
        ctx.step(total, total + 2, "构建 DIAMOND 数据库（全 vs 全）")
    db_prefix = inputs / "combined"
    diamond.make_db(Path(written["fasta"]), db_prefix,
                    log_path=logs / "diamond_makedb.log")
    if ctx is not None:
        ctx.step(total + 1, total + 2, "DIAMOND 全 vs 全（12 列 m8）")
    blast_path = inputs / "mcscanx_input.blast"
    run = diamond.run_mcscanx_blastp(
        Path(written["fasta"]), db_prefix, blast_path,
        evalue=cfg["evalue"], max_target_seqs=cfg["top"],
        threads=cfg["threads"], log_path=logs / "diamond_blastp.log")
    return {
        "gff": written["gff"], "fasta": written["fasta"],
        "blast": str(blast_path), "id_map": written["id_map"],
        "n_genes": len(records), "n_hits": int(run.n_hits),
        "genomes": wanted, "params": cfg,
    }


def build_self_blast_inputs(
    root: str | Path,
    gid: str,
    dest: str | Path,
    *,
    ctx: Any | None = None,
    params: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """单个基因组自己的 `.gff` + 自比对 12 列 `.blast`（基因复制类型用）。"""
    cfg = _params(params)
    rows = {row["genome_id"]: row for row in mcscanx_genomes(root)}
    row = rows.get(str(gid))
    if row is None:
        raise PanVariomeError(f"项目里没有基因组：{gid}")
    if not row["prepared"]:
        raise PanVariomeError(f"{gid} 未准备完成：{row['error']}")
    target = Path(dest)
    logs = target.parent / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    if ctx is not None:
        ctx.check()
    gff_lines, records, map_rows = _collect_genome(row, str(gid), logs)
    if len(records) < 2:
        raise PanVariomeError(f"{gid} 可用基因少于 2 个，无法分类")
    written = _write_inputs(target, str(gid), gff_lines, records, map_rows)
    db_prefix = target / "self_db"
    diamond.make_db(Path(written["fasta"]), db_prefix,
                    log_path=logs / f"diamond_makedb_{gid}.log")
    blast_path = target / f"{gid}.blast"
    if ctx is not None:
        ctx.step(0, 1, f"{gid}: DIAMOND 自比对（12 列 m8）")
    run = diamond.run_mcscanx_blastp(
        Path(written["fasta"]), db_prefix, blast_path,
        evalue=cfg["evalue"], max_target_seqs=cfg["top"],
        threads=cfg["threads"], log_path=logs / f"diamond_self_{gid}.log")
    return {**written, "blast": str(blast_path), "n_hits": int(run.n_hits),
            "genome": str(gid)}


# -- 历史结果兼容 ---------------------------------------------------------

def _has_classification(run_dir: Path) -> bool:
    if (run_dir / "results" / "gene_classification.tsv").is_file():
        return True
    if (run_dir / "results").is_dir() and any(
            (run_dir / "results").glob("*.gene_type")):
        return True
    if (run_dir / "inputs").is_dir() and any(
            (run_dir / "inputs").glob("*.gene_type")):
        return True
    return False


def _read_id_map(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                        encoding="utf-8-sig")
    out: dict[str, dict[str, str]] = {}
    for _, row in frame.iterrows():
        key = str(row.get("Prefix_ID") or "")
        if key:
            out[key] = {str(k): str(v) for k, v in row.items()}
    return out


def _classification_frame(run_dir: Path) -> pd.DataFrame | None:
    """兼容旧/新运行目录，返回 Genome/Gene_ID/Protein_ID/Code/Class 表。"""
    direct = run_dir / "results" / "gene_classification.tsv"
    if direct.is_file():
        frame = pd.read_csv(direct, sep="\t", dtype=str,
                            keep_default_na=False, encoding="utf-8-sig")
        if {"Genome", "Gene_ID", "Protein_ID", "Code", "Class"} <= set(frame.columns):
            return frame

    frames: list[pd.DataFrame] = []
    candidates: list[tuple[Path, Path | None]] = []
    results = run_dir / "results"
    if results.is_dir():
        for gt in sorted(results.glob("*.gene_type")):
            gid = gt.stem
            id_map = run_dir / "self" / gid / f"{gid}.id_map.tsv"
            if not id_map.is_file():
                id_map = run_dir / "inputs" / "mcscanx_input.id_map.tsv"
            candidates.append((gt, id_map))
    inputs = run_dir / "inputs"
    if inputs.is_dir():
        for gt in sorted(inputs.glob("*.gene_type")):
            id_map = inputs / "mcscanx_input.id_map.tsv"
            candidates.append((gt, id_map))
    for gt, id_map_path in candidates:
        id_map = _read_id_map(id_map_path) if id_map_path is not None else {}
        frame = parse_gene_type(gt)
        rows = []
        for _, item in frame.iterrows():
            prefix = str(item["Prefix_ID"])
            mapped = id_map.get(prefix)
            if mapped:
                genome = mapped.get("Genome", "")
                gene = mapped.get("Gene_ID", "")
                protein = mapped.get("Protein_ID", prefix)
            else:
                genome, _, protein = prefix.partition("__")
                gene = ""
            rows.append({"Genome": genome or "", "Gene_ID": gene,
                         "Protein_ID": protein or prefix,
                         "Code": int(item["Code"]), "Class": item["Class"]})
        if rows:
            frames.append(pd.DataFrame(rows))
    if not frames:
        return None
    frame = pd.concat(frames, ignore_index=True)
    return frame.drop_duplicates(["Genome", "Protein_ID"])


def _mcscanx_run_dir(root: str | Path, run_id: str) -> Path:
    rid = str(run_id or "").strip()
    if not rid:
        raise PanVariomeError("MCScanX run_id 不能为空")
    run_dir = ProjectPaths(_path_root(root)).run_root(rid)
    if not run_dir.is_dir():
        raise PanVariomeError(f"MCScanX run not found: {rid}")
    return run_dir


def load_mcscanx_summary(root: str | Path, run_id: str) -> pd.DataFrame:
    """读取 MCScanX per-genome duplication summary。"""
    run_dir = _mcscanx_run_dir(root, run_id)
    direct = run_dir / "results" / "duplicate_summary.tsv"
    if direct.is_file():
        frame = pd.read_csv(direct, sep="\t", dtype=str,
                            keep_default_na=False, encoding="utf-8-sig")
        if set(SUMMARY_COLUMNS) <= set(frame.columns):
            return frame.loc[:, list(SUMMARY_COLUMNS)].reset_index(drop=True)

    summary_path = run_dir / "summary.json"
    if summary_path.is_file():
        try:
            payload = json.loads(summary_path.read_text(encoding="utf-8"))
            rows = list(payload.get("by_genome") or [])
        except (OSError, ValueError):
            rows = []
        if rows:
            frame = pd.DataFrame(rows).reindex(columns=list(SUMMARY_COLUMNS))
            return frame.fillna(0).reset_index(drop=True)

    classification = _classification_frame(run_dir)
    if classification is not None and not classification.empty:
        rows: list[dict[str, Any]] = []
        for genome, group in classification.groupby("Genome", sort=True):
            counts = group["Class"].value_counts().to_dict()
            row: dict[str, Any] = {"Genome": str(genome),
                                   "Total_Genes": int(len(group))}
            for label in CLASS_LABELS.values():
                row[label] = int(counts.get(label, 0))
            rows.append(row)
        if rows:
            return pd.DataFrame(rows, columns=list(SUMMARY_COLUMNS))
    raise PanVariomeError(f"MCScanX summary 不存在：{run_id}")


def load_mcscanx_classification_preview(
    root: str | Path, run_id: str, *, limit: int | None = 500,
) -> pd.DataFrame:
    """读取逐基因复制类型预览（大表只读前 limit 行）。"""
    run_dir = _mcscanx_run_dir(root, run_id)
    direct = run_dir / "results" / "gene_classification.tsv"
    if direct.is_file():
        kwargs: dict[str, Any] = {
            "sep": "\t", "dtype": str, "keep_default_na": False,
            "encoding": "utf-8-sig",
        }
        if limit is not None and int(limit) > 0:
            kwargs["nrows"] = int(limit)
        frame = pd.read_csv(direct, **kwargs)
        if set(CLASSIFICATION_COLUMNS) <= set(frame.columns):
            return frame.loc[:, list(CLASSIFICATION_COLUMNS)].reset_index(drop=True)

    frame = _classification_frame(run_dir)
    if frame is None or frame.empty:
        raise PanVariomeError(f"MCScanX gene classification 不存在：{run_id}")
    if set(CLASSIFICATION_COLUMNS) <= set(frame.columns):
        frame = frame.loc[:, list(CLASSIFICATION_COLUMNS)]
    if limit is not None and int(limit) > 0:
        frame = frame.head(int(limit))
    return frame.reset_index(drop=True)


def export_mcscanx_summary(
    root: str | Path, run_id: str, target_dir: str | Path,
) -> Path:
    """导出 duplicate_summary.tsv 到目标目录。"""
    run_dir = _mcscanx_run_dir(root, run_id)
    target = Path(target_dir).expanduser().resolve()
    target.mkdir(parents=True, exist_ok=True)
    dest = target / "duplicate_summary.tsv"
    direct = run_dir / "results" / "duplicate_summary.tsv"
    if direct.is_file():
        shutil.copy2(direct, dest)
        return dest
    load_mcscanx_summary(root, run_id).to_csv(
        dest, sep="\t", index=False, encoding="utf-8", lineterminator="\n")
    return dest


def export_mcscanx_classification(
    root: str | Path, run_id: str, target_dir: str | Path,
) -> Path:
    """导出完整 gene_classification.tsv 到目标目录。"""
    run_dir = _mcscanx_run_dir(root, run_id)
    target = Path(target_dir).expanduser().resolve()
    target.mkdir(parents=True, exist_ok=True)
    dest = target / "gene_classification.tsv"
    direct = run_dir / "results" / "gene_classification.tsv"
    if direct.is_file():
        shutil.copy2(direct, dest)
        return dest
    frame = _classification_frame(run_dir)
    if frame is None or frame.empty:
        raise PanVariomeError(f"MCScanX gene classification 不存在：{run_id}")
    if set(CLASSIFICATION_COLUMNS) <= set(frame.columns):
        frame = frame.loc[:, list(CLASSIFICATION_COLUMNS)]
    frame.to_csv(dest, sep="\t", index=False, encoding="utf-8", lineterminator="\n")
    return dest


_GENE_ID_HEADER_TOKENS = {
    "gene_id", "geneid", "protein_id", "proteinid", "id", "gene", "protein",
    "genome", "genome_id", "genomeid", "transcript_id", "transcriptid",
}


def parse_mcscanx_gene_ids(raw: str | Sequence[str]) -> list[str]:
    """解析粘贴文本/文件内容为去重保序的基因或蛋白 ID 列表。"""
    if isinstance(raw, str):
        text = raw.lstrip("\ufeff")
        lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    else:
        lines = [str(item) for item in raw]

    out: list[str] = []
    seen: set[str] = set()

    def add(token: str) -> None:
        value = str(token or "").strip()
        if value and value not in seen:
            seen.add(value)
            out.append(value)

    for line in lines:
        text = str(line or "").lstrip("\ufeff").strip()
        if not text or text.startswith("#"):
            continue
        if text.startswith(">"):
            header = text[1:].strip()
            if header:
                add(header.split()[0])
            continue
        if "\t" in text:
            parts = [part.strip() for part in text.split("\t") if part.strip()]
            if not parts:
                continue
            low = [part.lower() for part in parts]
            if all(part in _GENE_ID_HEADER_TOKENS for part in low):
                continue
            if len(parts) >= 2:
                if (parts[0].lower() in _GENE_ID_HEADER_TOKENS
                        and parts[1].lower() in _GENE_ID_HEADER_TOKENS):
                    continue
                add(f"{parts[0]}__{parts[1]}")
            else:
                add(parts[0])
            continue
        tokens = [part.strip() for part in re.split(r"[\s,;]+", text)
                  if part.strip()]
        if not tokens:
            continue
        if all(token.lower() in _GENE_ID_HEADER_TOKENS for token in tokens):
            continue
        for token in tokens:
            if token.lower() in _GENE_ID_HEADER_TOKENS:
                continue
            add(token)
    return out


def _split_id_token(token: str) -> tuple[str, str]:
    text = str(token or "").strip()
    if "__" in text:
        genome, local = text.split("__", 1)
        if genome and local:
            return genome, local
    return "", text


def _prefixed_id_sets(tokens: Sequence[str]) -> dict[str, set[str]]:
    prefixed: dict[str, set[str]] = {}
    for token in tokens:
        genome, local = _split_id_token(token)
        if genome:
            prefixed.setdefault(genome, set()).add(local)
    return prefixed


def _filter_classification_by_tokens(frame: pd.DataFrame,
                                     tokens: Sequence[str]) -> pd.DataFrame:
    if frame.empty or not tokens:
        return frame.iloc[0:0]
    gene = frame["Gene_ID"].astype(str)
    protein = frame["Protein_ID"].astype(str)
    genome = frame["Genome"].astype(str)
    token_set = set(tokens)
    mask = gene.isin(token_set) | protein.isin(token_set)
    for gid, locals_ in _prefixed_id_sets(tokens).items():
        mask |= (genome == gid) & (gene.isin(locals_) | protein.isin(locals_))
    return frame.loc[mask]


def _matched_tokens(tokens: Sequence[str], bare_values: set[str],
                    pair_values: set[str]) -> tuple[list[str], list[str]]:
    matched: list[str] = []
    unmatched: list[str] = []
    for token in tokens:
        if token in bare_values or token in pair_values:
            matched.append(token)
        else:
            unmatched.append(token)
    return matched, unmatched


def query_mcscanx_classification_by_ids(
    root: str | Path, mcscanx_run_id: str,
    ids: str | Sequence[str], *, chunksize: int = 200_000,
) -> dict[str, Any]:
    """从 gene_classification.tsv 中提取用户指定 Gene_ID/Protein_ID 的行。"""
    run_dir = _mcscanx_run_dir(root, mcscanx_run_id)
    tokens = parse_mcscanx_gene_ids(ids)
    empty = pd.DataFrame(columns=list(CLASSIFICATION_COLUMNS))
    if not tokens:
        return {"ok": True, "run_id": str(mcscanx_run_id), "table": empty,
                "n_input": 0, "n_unique": 0, "n_rows": 0,
                "matched_ids": [], "unmatched_ids": [], "warnings": []}

    frames: list[pd.DataFrame] = []
    direct = run_dir / "results" / "gene_classification.tsv"
    direct_ok = False
    if direct.is_file():
        try:
            reader = pd.read_csv(
                direct, sep="\t", dtype=str, keep_default_na=False,
                encoding="utf-8-sig", usecols=list(CLASSIFICATION_COLUMNS),
                chunksize=max(1, int(chunksize)))
            for chunk in reader:
                hit = _filter_classification_by_tokens(chunk, tokens)
                if not hit.empty:
                    frames.append(hit)
            direct_ok = True
        except (ValueError, OSError, pd.errors.ParserError):
            direct_ok = False
            frames = []
    if not direct_ok:
        frame = _classification_frame(run_dir)
        if frame is not None and not frame.empty:
            hit = _filter_classification_by_tokens(frame, tokens)
            if not hit.empty:
                frames.append(hit)

    if frames:
        table = pd.concat(frames, ignore_index=True)
        table = table.loc[:, list(CLASSIFICATION_COLUMNS)]
        table = table.drop_duplicates(
            ["Genome", "Gene_ID", "Protein_ID"]).reset_index(drop=True)
    else:
        table = empty.copy()

    bare: set[str] = set()
    pairs: set[str] = set()
    if not table.empty:
        bare = (set(table["Gene_ID"].astype(str))
                | set(table["Protein_ID"].astype(str)))
        for genome, gene, protein in zip(
                table["Genome"].astype(str), table["Gene_ID"].astype(str),
                table["Protein_ID"].astype(str)):
            if genome and gene:
                pairs.add(f"{genome}__{gene}")
            if genome and protein:
                pairs.add(f"{genome}__{protein}")
    matched, unmatched = _matched_tokens(tokens, bare, pairs)
    return {
        "ok": True,
        "run_id": str(mcscanx_run_id),
        "table": table,
        "n_input": len(tokens),
        "n_unique": len(tokens),
        "n_rows": int(len(table)),
        "matched_ids": matched,
        "unmatched_ids": unmatched,
        "warnings": [],
    }


def _empty_kaks_query_table() -> pd.DataFrame:
    return pd.DataFrame(columns=list(KAKS_EXPORT_COLUMNS) + ["Matched_Side"])


def _kaks_row_matches(genome: str, gene: str, protein: str,
                      token_set: set[str],
                      prefixed: Mapping[str, set[str]]) -> bool:
    if gene in token_set or protein in token_set:
        return True
    locals_ = prefixed.get(genome)
    return bool(locals_ and (gene in locals_ or protein in locals_))


def query_mcscanx_kaks_by_ids(
    root: str | Path, mcscanx_run_id: str,
    ids: str | Sequence[str], *, batch_size: int = 100,
) -> dict[str, Any]:
    """从已有 collinear_gene_kaks.sqlite 只读提取与输入 ID 相关的 pair。"""
    run_dir = _mcscanx_run_dir(root, mcscanx_run_id)
    tokens = parse_mcscanx_gene_ids(ids)
    cache_path = _kaks_cache_path(run_dir)
    empty = _empty_kaks_query_table()
    base = {
        "ok": True, "run_id": str(mcscanx_run_id), "available": False,
        "table": empty, "n_rows": 0, "n_input": len(tokens),
        "n_unique": len(tokens), "matched_ids": [],
        "unmatched_ids": list(tokens), "cache_path": str(cache_path),
        "cache_created_at": "", "warnings": [],
    }
    if not tokens:
        base["requested"] = True
        return base
    if not cache_path.is_file():
        base["requested"] = True
        base["warnings"] = [
            "Ka/Ks result not found for this run; run Compute Ka/Ks first."]
        return base

    cols = [db_col for db_col, _ext in _KAKS_COLUMN_TO_DB]
    frames: list[pd.DataFrame] = []
    meta: dict[str, Any] = {}
    try:
        conn = sqlite3.connect(f"file:{cache_path.as_posix()}?mode=ro", uri=True)
        try:
            tables = {row[0] for row in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            if "kaks" not in tables:
                base["requested"] = True
                base["warnings"] = ["Ka/Ks cache table is missing."]
                return base
            meta = _read_kaks_meta(conn)
            for start in range(0, len(tokens), max(1, int(batch_size))):
                batch = tokens[start:start + max(1, int(batch_size))]
                parts: list[str] = []
                params: list[Any] = []
                for token in batch:
                    genome, local = _split_id_token(token)
                    if genome:
                        parts.append(
                            "((genome_a = ? AND (gene_a = ? OR protein_a = ?)) "
                            "OR (genome_b = ? AND (gene_b = ? OR protein_b = ?)))")
                        params.extend([genome, local, local, genome, local, local])
                    else:
                        parts.append(
                            "(gene_a = ? OR gene_b = ? OR protein_a = ? OR protein_b = ?)")
                        params.extend([token, token, token, token])
                sql = f"SELECT {', '.join(cols)} FROM kaks WHERE " + " OR ".join(parts)
                frame = pd.read_sql_query(sql, conn, params=params)
                if not frame.empty:
                    frames.append(frame)
        finally:
            conn.close()
    except (sqlite3.Error, OSError) as exc:
        base["requested"] = True
        base["warnings"] = [f"Failed to read Ka/Ks cache: {exc}"]
        return base

    rename = {db_col: ext for db_col, ext in _KAKS_COLUMN_TO_DB}
    if frames:
        table = pd.concat(frames, ignore_index=True).rename(columns=rename)
    else:
        table = pd.DataFrame(columns=list(KAKS_EXPORT_COLUMNS))
    for column in KAKS_EXPORT_COLUMNS:
        if column not in table.columns:
            table[column] = None
    table = table.loc[:, list(KAKS_EXPORT_COLUMNS)]
    if not table.empty:
        table = table.drop_duplicates(
            ["Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B", "Source_File"]
        ).reset_index(drop=True)
        token_set = set(tokens)
        prefixed = _prefixed_id_sets(tokens)
        sides = []
        for row in table.to_dict("records"):
            a = _kaks_row_matches(
                str(row.get("Genome_A") or ""), str(row.get("Gene_A") or ""),
                str(row.get("Protein_A") or ""), token_set, prefixed)
            b = _kaks_row_matches(
                str(row.get("Genome_B") or ""), str(row.get("Gene_B") or ""),
                str(row.get("Protein_B") or ""), token_set, prefixed)
            sides.append("Both" if a and b else ("A" if a else "B"))
        table["Matched_Side"] = sides
        table = table.sort_values(
            ["Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B"],
            kind="mergesort").reset_index(drop=True)
    else:
        table["Matched_Side"] = []

    bare: set[str] = set()
    pairs: set[str] = set()
    if not table.empty:
        for side in ("A", "B"):
            genes = table[f"Gene_{side}"].astype(str)
            proteins = table[f"Protein_{side}"].astype(str)
            genomes = table[f"Genome_{side}"].astype(str)
            bare |= set(genes) | set(proteins)
            for genome, gene, protein in zip(genomes, genes, proteins):
                if genome and gene:
                    pairs.add(f"{genome}__{gene}")
                if genome and protein:
                    pairs.add(f"{genome}__{protein}")
    matched, unmatched = _matched_tokens(tokens, bare, pairs)
    base.update({
        "requested": True,
        "available": True,
        "table": table,
        "n_rows": int(len(table)),
        "matched_ids": matched,
        "unmatched_ids": unmatched,
        "cache_created_at": str(meta.get("created_at") or ""),
        "warnings": [],
    })
    return base


def query_mcscanx_by_ids(
    root: str | Path, mcscanx_run_id: str,
    ids: str | Sequence[str], *, source: str = "both",
) -> dict[str, Any]:
    """统一按用户 ID 查询分类结果和/或已有 Ka/Ks 结果。"""
    src = str(source or "both").strip().lower()
    if src not in {"classification", "kaks", "both"}:
        raise PanVariomeError(
            f"未知查询来源：{source}（可用：classification / kaks / both）")
    tokens = parse_mcscanx_gene_ids(ids)
    empty_cls = pd.DataFrame(columns=list(CLASSIFICATION_COLUMNS))
    cls = (query_mcscanx_classification_by_ids(root, mcscanx_run_id, tokens)
           if src in ("classification", "both")
           else {"ok": True, "run_id": str(mcscanx_run_id), "table": empty_cls,
                 "n_input": len(tokens), "n_unique": len(tokens), "n_rows": 0,
                 "matched_ids": [], "unmatched_ids": list(tokens),
                 "warnings": [], "requested": False})
    kaks = (query_mcscanx_kaks_by_ids(root, mcscanx_run_id, tokens)
            if src in ("kaks", "both")
            else {"ok": True, "run_id": str(mcscanx_run_id), "available": False,
                  "requested": False, "table": _empty_kaks_query_table(),
                  "n_rows": 0, "n_input": len(tokens), "n_unique": len(tokens),
                  "matched_ids": [], "unmatched_ids": list(tokens),
                  "cache_path": "", "cache_created_at": "", "warnings": []})
    matched_union = (set(cls.get("matched_ids") or [])
                     | set(kaks.get("matched_ids") or []))
    unmatched = [token for token in tokens if token not in matched_union]
    warnings = list(cls.get("warnings") or []) + list(kaks.get("warnings") or [])
    return {
        "ok": True,
        "run_id": str(mcscanx_run_id),
        "source": src,
        "n_input": len(tokens),
        "n_unique": len(tokens),
        "classification": cls,
        "kaks": kaks,
        "matched_ids": [token for token in tokens if token in matched_union],
        "unmatched_ids": unmatched,
        "warnings": warnings,
    }


# -- 结果解析 -------------------------------------------------------------

def parse_gene_type(path: str | Path) -> pd.DataFrame:
    """`.gene_type` → `Prefix_ID / Code / Class`（code 4 合并 WGD/Segmental）。"""
    frame = pd.read_csv(path, sep="\t", header=None, dtype=str,
                        names=["Prefix_ID", "Code"], keep_default_na=False)
    frame["Code"] = pd.to_numeric(frame["Code"], errors="coerce").fillna(-1).astype(int)
    frame["Class"] = frame["Code"].map(CLASS_LABELS).fillna("Unknown")
    return frame


def _split_chr_label(label: str) -> tuple[str, str]:
    """`G1__chr1` → (G1, chr1)；没有前缀时 genome 为空。"""
    text = str(label)
    if "__" in text:
        genome, chrom = text.split("__", 1)
        return genome, chrom
    return "", text


_BLOCK_RE = re.compile(
    r"^## Alignment (\d+): score=([0-9.eE+-]+) e_value=([0-9.eE+-]+) "
    r"N=(\d+) (\S+)&(\S+) (\S+)")


def parse_collinearity(path: str | Path) -> pd.DataFrame:
    """`.collinearity` → 每个区块一行（含首对基因）。"""
    rows: list[dict[str, Any]] = []
    block: dict[str, Any] | None = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            match = _BLOCK_RE.match(line.rstrip("\r\n"))
            if match:
                if block:
                    rows.append(block)
                genome_a, chr_a = _split_chr_label(match.group(5))
                genome_b, chr_b = _split_chr_label(match.group(6))
                block = {
                    "Block_ID": int(match.group(1)),
                    "Score": float(match.group(2)),
                    "E_value": float(match.group(3)),
                    "Gene_Count": int(match.group(4)),
                    "Genome_A": genome_a,
                    "Genome_B": genome_b,
                    "Chr_A": chr_a,
                    "Chr_B": chr_b,
                    "Orientation": match.group(7),
                    "First_A": "",
                    "First_B": "",
                }
                continue
            if block is None or not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 3 and not block["First_A"]:
                block["First_A"] = parts[1].strip()
                block["First_B"] = parts[2].strip()
    if block:
        rows.append(block)
    return pd.DataFrame(rows, columns=[
        "Block_ID", "Genome_A", "Genome_B", "Chr_A", "Chr_B", "Orientation",
        "Score", "E_value", "Gene_Count", "First_A", "First_B"])


# -- 共线性基因对 Ka/Ks -------------------------------------------------------

KAKS_EXPORT_COLUMNS = [
    "Block_ID", "Genome_A", "Gene_A", "Protein_A", "Genome_B", "Gene_B",
    "Protein_B", "Ka", "Ks", "Ka_Ks", "Codon_Pairs", "Method", "Status",
    "E_value", "Source_File",
]

FAMILY_KAKS_COLUMNS = [
    "Family", "Block_ID", "Genome_A", "Gene_A", "Protein_A", "Class_A",
    "Genome_B", "Gene_B", "Protein_B", "Class_B",
    "Ka", "Ks", "Ka_Ks", "Codon_Pairs", "Method", "Status",
    "E_value", "Source_File",
]

_PAIR_RE = re.compile(r"^\s*\d+-\s*\d+:\s*(\S+)\s+(\S+)\s+(\S+)")


def parse_collinearity_pairs(path: str | Path) -> pd.DataFrame:
    """解析 `.collinearity` 中每个区块的全部共线性基因对。"""
    rows: list[dict[str, Any]] = []
    block_id: int | None = None
    src = Path(path)
    with src.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            m = _BLOCK_RE.match(line)
            if m:
                block_id = int(m.group(1))
                continue
            if block_id is None or not line.strip() or line.startswith("#"):
                continue
            pm = _PAIR_RE.match(line)
            if not pm:
                continue
            try:
                evalue = float(pm.group(3))
            except ValueError:
                evalue = float("nan")
            rows.append({
                "Block_ID": block_id,
                "Prefix_A": pm.group(1),
                "Prefix_B": pm.group(2),
                "E_value": evalue,
                "Source_File": src.name,
            })
    return pd.DataFrame(rows, columns=[
        "Block_ID", "Prefix_A", "Prefix_B", "E_value", "Source_File"])


def _kaks_bio():
    """加载随包 OrthoFinder Python 中的 Biopython（含 NG86 与 PairwiseAligner）。"""
    try:
        from Bio import Align
        from Bio.Align import substitution_matrices
        from Bio.Align.analysis import calculate_dn_ds
        from Bio.Seq import Seq
        return Align, substitution_matrices, calculate_dn_ds, Seq
    except ImportError:
        from panvariome.core import apppaths
        candidates = [
            apppaths.app_dir() / "external_tools" / "orthofinder" / "runtime" /
            "python" / "Lib" / "site-packages",
        ]
        for cand in candidates:
            if cand.is_dir() and str(cand) not in sys.path:
                sys.path.insert(0, str(cand))
        from Bio import Align
        from Bio.Align import substitution_matrices
        from Bio.Align.analysis import calculate_dn_ds
        from Bio.Seq import Seq
        return Align, substitution_matrices, calculate_dn_ds, Seq


_KAKS_CACHE: dict[str, Any] = {}


def _get_kaks_tools() -> tuple[Any, Any, Any, Any]:
    if not _KAKS_CACHE:
        Align, sub, calc, Seq = _kaks_bio()
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.substitution_matrix = sub.load("BLOSUM62")
        aligner.open_gap_score = -10
        aligner.extend_gap_score = -0.5
        _KAKS_CACHE.update({"Alignment": Align.Alignment,
                            "aligner": aligner,
                            "calculate_dn_ds": calc,
                            "Seq": Seq})
    return (_KAKS_CACHE["Alignment"], _KAKS_CACHE["aligner"],
            _KAKS_CACHE["calculate_dn_ds"], _KAKS_CACHE["Seq"])


def _prepare_cds(seq: str, Seq: Any) -> tuple[str | None, str | None, str | None]:
    s = re.sub(r"[^A-Za-z]", "", str(seq or "")).upper().replace("U", "T")
    if not s:
        return None, None, "empty_cds"
    s = s[: len(s) // 3 * 3]
    if len(s) < 6:
        return None, None, "cds_too_short"
    if set(s) - set("ACGT"):
        return None, None, "invalid_cds_base"
    protein = str(Seq(s).translate())
    if protein.endswith("*"):
        protein = protein[:-1]
        s = s[:-3]
    if not protein:
        return None, None, "empty_protein"
    if "*" in protein:
        return None, None, "internal_stop"
    return s, protein, None


def _pair_kaks(seq_a: str, seq_b: str) -> dict[str, Any]:
    """计算一对 CDS 的 Ka/Ks（NG86 + Jukes-Cantor 校正，Biopython 实现）。"""
    Alignment, aligner, calculate_dn_ds, Seq = _get_kaks_tools()
    cds_a, prot_a, err_a = _prepare_cds(seq_a, Seq)
    cds_b, prot_b, err_b = _prepare_cds(seq_b, Seq)
    if err_a or err_b or cds_a is None or cds_b is None or prot_a is None or prot_b is None:
        return {"Ka": float("nan"), "Ks": float("nan"), "Ka_Ks": float("nan"),
                "Codon_Pairs": 0, "Status": err_a or err_b or "invalid_cds"}
    try:
        if len(cds_a) == len(cds_b):
            coords = np.array([[0, len(cds_a)], [0, len(cds_b)]], dtype=np.int64)
            codon_pairs = len(cds_a) // 3
        else:
            hit = aligner.align(prot_a, prot_b)[0]
            aligned = hit.aligned
            c1: list[int] = []
            c2: list[int] = []
            for i in range(aligned.shape[1]):
                a0, a1 = aligned[0, i]
                b0, b1 = aligned[1, i]
                c1.extend([int(a0) * 3, int(a1) * 3])
                c2.extend([int(b0) * 3, int(b1) * 3])
            if not c1:
                return {"Ka": float("nan"), "Ks": float("nan"), "Ka_Ks": float("nan"),
                        "Codon_Pairs": 0, "Status": "alignment_empty"}
            coords = np.array([c1, c2], dtype=np.int64)
            codon_pairs = sum((int(aligned[0, i, 1]) - int(aligned[0, i, 0]))
                              for i in range(aligned.shape[1]))
        alignment = Alignment([cds_a, cds_b], coordinates=coords)
        dn, ds = calculate_dn_ds(alignment, method="NG86")
        dn = float(dn)
        ds = float(ds)
        if dn < 0 or ds < 0:
            status = "saturated"
            ka = float("nan") if dn < 0 else dn
            ks = float("nan") if ds < 0 else ds
            ratio = float("nan")
        else:
            status = "ok"
            ka, ks = dn, ds
            ratio = (dn / ds) if ds > 0 else float("nan")
        return {"Ka": ka, "Ks": ks, "Ka_Ks": ratio,
                "Codon_Pairs": int(codon_pairs), "Status": status}
    except Exception as exc:  # noqa: BLE001
        return {"Ka": float("nan"), "Ks": float("nan"), "Ka_Ks": float("nan"),
                "Codon_Pairs": 0, "Status": f"error: {exc}"}


def _load_run_prefix_map(run_dir: Path) -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    for path in sorted(run_dir.glob("self/*/*.id_map.tsv")):
        try:
            frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        except Exception:  # noqa: BLE001
            continue
        for _, row in frame.iterrows():
            prefix = str(row.get("Prefix_ID") or "").strip()
            if prefix:
                mapping[prefix] = {
                    "Genome": str(row.get("Genome") or "").strip(),
                    "Gene_ID": str(row.get("Gene_ID") or "").strip(),
                    "Protein_ID": str(row.get("Protein_ID") or "").strip(),
                }
    for path in sorted(run_dir.glob("cross/*.id_map.tsv")):
        try:
            frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        except Exception:  # noqa: BLE001
            continue
        for _, row in frame.iterrows():
            prefix = str(row.get("Prefix_ID") or "").strip()
            if prefix:
                mapping[prefix] = {
                    "Genome": str(row.get("Genome") or "").strip(),
                    "Gene_ID": str(row.get("Gene_ID") or "").strip(),
                    "Protein_ID": str(row.get("Protein_ID") or "").strip(),
                }
    if not mapping:
        for path in sorted(run_dir.glob("inputs/*.id_map.tsv")):
            try:
                frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            except Exception:  # noqa: BLE001
                continue
            for _, row in frame.iterrows():
                prefix = str(row.get("Prefix_ID") or "").strip()
                if prefix:
                    mapping[prefix] = {
                        "Genome": str(row.get("Genome") or "").strip(),
                        "Gene_ID": str(row.get("Gene_ID") or "").strip(),
                        "Protein_ID": str(row.get("Protein_ID") or "").strip(),
                    }
    if mapping:
        return mapping
    cls = run_dir / "results" / "gene_classification.tsv"
    if cls.is_file():
        try:
            frame = pd.read_csv(cls, sep="\t", dtype=str, keep_default_na=False)
        except Exception:  # noqa: BLE001
            frame = pd.DataFrame()
        for _, row in frame.iterrows():
            genome = str(row.get("Genome") or "").strip()
            protein = str(row.get("Protein_ID") or "").strip()
            gene = str(row.get("Gene_ID") or "").strip()
            if genome and protein:
                mapping[f"{genome}__{protein}"] = {
                    "Genome": genome, "Gene_ID": gene, "Protein_ID": protein}
    return mapping


def _load_cds_sources(root_path: Path, genomes: Sequence[str]
                      ) -> tuple[dict[str, Path], list[str]]:
    """解析每个 Genome 的 CDS FASTA 源路径（不读取序列）。"""
    payload = sp.open_project(root_path)
    project = dict(payload.get("project") or {})
    rows = {str(g.get("genome_id") or ""): g for g in project.get("genomes") or ()}
    paths = ProjectPaths(root_path)
    sources: dict[str, Path] = {}
    missing: list[str] = []
    for gid in genomes:
        genome = rows.get(gid) or {}
        prepared = paths.genome_prepared(gid) / "cds.fasta"
        original = Path(str(genome.get("cds_fasta") or "")) if genome.get("cds_fasta") else None
        source = (prepared if prepared.is_file()
                  else (original if original is not None and original.is_file() else None))
        if source is None:
            missing.append(gid)
        else:
            sources[gid] = source
    return sources, missing


def _read_cds_maps(sources: Mapping[str, Path]
                   ) -> tuple[dict[str, dict[str, str]], list[str]]:
    maps: dict[str, dict[str, str]] = {}
    missing: list[str] = []
    for gid, source in sources.items():
        seqs: dict[str, str] = {}
        for ident, seq in read_fasta(source).items():
            key = str(ident).strip()
            if key:
                seqs[key] = str(seq)
        if seqs:
            maps[gid] = seqs
        else:
            missing.append(gid)
    return maps, missing


def _load_cds_maps(root_path: Path, genomes: Sequence[str]
                   ) -> tuple[dict[str, dict[str, str]], list[str]]:
    sources, missing = _load_cds_sources(root_path, genomes)
    maps, read_missing = _read_cds_maps(sources)
    return maps, sorted(set(missing) | set(read_missing))


def _run_pair_kaks(
    pairs: pd.DataFrame,
    prefix_map: dict[str, dict[str, str]],
    cds_maps: dict[str, dict[str, str]],
    *,
    progress: Any | None = None,
    family: str | None = None,
    class_map: dict[tuple[str, str], str] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """对给定 pair 逐条计算 Ka/Ks；全量和家族查询共用。"""
    rows: list[dict[str, Any]] = []
    n_computed = 0
    n_saturated = 0
    n_failed = 0
    n_missing_cds = 0
    n_missing_map = 0
    total_pairs = len(pairs)
    for pair_index, (_, pair) in enumerate(pairs.iterrows()):
        if progress is not None and pair_index % 500 == 0:
            try:
                progress(pair_index, total_pairs)
            except Exception:  # noqa: BLE001 - 进度回调不能中断计算
                pass
        pa = str(pair.get("Prefix_A") or "")
        pb = str(pair.get("Prefix_B") or "")
        ma = prefix_map.get(pa)
        mb = prefix_map.get(pb)
        if not ma or not mb:
            n_missing_map += 1
            continue
        ga, gb = ma["Genome"], mb["Genome"]
        if ga not in cds_maps or gb not in cds_maps:
            n_missing_cds += 1
            continue
        cds_a = cds_maps[ga].get(ma["Protein_ID"]) or cds_maps[ga].get(ma["Gene_ID"])
        cds_b = cds_maps[gb].get(mb["Protein_ID"]) or cds_maps[gb].get(mb["Gene_ID"])
        if not cds_a or not cds_b:
            n_missing_cds += 1
            continue
        res = _pair_kaks(cds_a, cds_b)
        status = str(res.get("Status") or "")
        if status == "ok":
            n_computed += 1
        elif status == "saturated":
            n_saturated += 1
        else:
            n_failed += 1
        row: dict[str, Any] = {
            "Block_ID": int(pair.get("Block_ID") or 0),
            "Genome_A": ga, "Gene_A": ma["Gene_ID"], "Protein_A": ma["Protein_ID"],
            "Genome_B": gb, "Gene_B": mb["Gene_ID"], "Protein_B": mb["Protein_ID"],
            "Ka": res["Ka"], "Ks": res["Ks"], "Ka_Ks": res["Ka_Ks"],
            "Codon_Pairs": res["Codon_Pairs"], "Method": "NG86",
            "Status": status, "E_value": pair.get("E_value"),
            "Source_File": pair.get("Source_File"),
        }
        if family is not None:
            cmap = class_map or {}
            row["Family"] = family
            row["Class_A"] = cmap.get((ga, ma["Protein_ID"]), "")
            row["Class_B"] = cmap.get((gb, mb["Protein_ID"]), "")
        rows.append(row)
    if progress is not None:
        try:
            progress(total_pairs, total_pairs)
        except Exception:  # noqa: BLE001
            pass
    return rows, {
        "n_computed": n_computed,
        "n_saturated": n_saturated,
        "n_failed": n_failed,
        "n_skipped_missing_cds": n_missing_cds,
        "n_skipped_missing_map": n_missing_map,
    }


def _run_collinearity_files(run_dir: Path) -> list[Path]:
    results = run_dir / "results"
    files = sorted(results.glob("*.collinearity"))
    if not files:
        files = (sorted(run_dir.glob("self/*/*.collinearity"))
                 + sorted(run_dir.glob("cross/*.collinearity")))
    return files


def _read_pairs(files: Sequence[Path]) -> pd.DataFrame:
    frames = [parse_collinearity_pairs(p) for p in files]
    if any(not f.empty for f in frames):
        return pd.concat([f for f in frames if not f.empty], ignore_index=True)
    return pd.DataFrame(columns=["Block_ID", "Prefix_A", "Prefix_B", "E_value", "Source_File"])


# -- Ka/Ks SQLite 缓存 --------------------------------------------------------

KAKS_CACHE_SCHEMA_VERSION = 1
KAKS_CACHE_DIRNAME = "results"
KAKS_CACHE_NAME = "collinear_gene_kaks.sqlite"
KAKS_SELF_CACHE_SCHEMA_VERSION = 1
KAKS_ALGORITHM_VERSION = 1
KAKS_SELF_CACHE_ROOT = Path("cache") / "mcscanx_kaks" / "self"
KAKS_SELF_CACHE_NAME = "collinear_gene_kaks.sqlite"
_SELF_KAKS_DB_COLUMNS = [
    ("prefix_a", "Prefix_A"), ("prefix_b", "Prefix_B"),
    ("protein_a", "Protein_A"), ("protein_b", "Protein_B"),
    ("ka", "Ka"), ("ks", "Ks"), ("ka_ks", "Ka_Ks"),
    ("codon_pairs", "Codon_Pairs"), ("method", "Method"), ("status", "Status"),
]

_KAKS_COLUMN_TO_DB = [
    ("block_id", "Block_ID"), ("genome_a", "Genome_A"), ("gene_a", "Gene_A"),
    ("protein_a", "Protein_A"), ("genome_b", "Genome_B"), ("gene_b", "Gene_B"),
    ("protein_b", "Protein_B"), ("ka", "Ka"), ("ks", "Ks"), ("ka_ks", "Ka_Ks"),
    ("codon_pairs", "Codon_Pairs"), ("method", "Method"), ("status", "Status"),
    ("e_value", "E_value"), ("source_file", "Source_File"),
]


def _kaks_cache_path(run_dir: Path) -> Path:
    return run_dir / KAKS_CACHE_DIRNAME / KAKS_CACHE_NAME


def _kaks_fingerprint(
    run_dir: Path,
    coll_files: Sequence[Path],
    prefix_map: Mapping[str, Mapping[str, str]],
    cds_sources: Mapping[str, Path],
    missing_cds_genomes: Sequence[str],
) -> str:
    def rel(path: Path) -> str:
        try:
            return str(path.resolve().relative_to(run_dir.resolve())).replace("\\", "/")
        except (OSError, ValueError):
            return path.name

    def file_info(path: Path) -> dict[str, Any]:
        try:
            st = path.stat()
            return {"path": rel(path), "size": int(st.st_size),
                    "sha256": _sha256_file(path)}
        except OSError:
            return {"path": rel(path), "size": 0, "sha256": ""}

    payload = {
        "schema_version": KAKS_CACHE_SCHEMA_VERSION,
        "method": "NG86",
        "collinearity": [file_info(p) for p in sorted(coll_files)],
        "prefix_map": {
            str(k): [
                str(v.get("Genome") or ""),
                str(v.get("Gene_ID") or ""),
                str(v.get("Protein_ID") or ""),
            ]
            for k, v in sorted(prefix_map.items())
        },
        "cds": [
            {"genome": gid, **file_info(path)}
            for gid, path in sorted(cds_sources.items())
        ],
        "missing_cds_genomes": sorted(str(x) for x in missing_cds_genomes),
    }
    return _sha256_text(_stable_json(payload))


def _read_kaks_meta(conn: sqlite3.Connection) -> dict[str, Any]:
    meta: dict[str, Any] = {}
    try:
        rows = conn.execute("SELECT key, value FROM meta").fetchall()
    except sqlite3.Error:
        return meta
    for key, value in rows:
        try:
            meta[str(key)] = json.loads(str(value))
        except (TypeError, ValueError):
            meta[str(key)] = value
    return meta


def _validate_kaks_cache(cache_path: Path, fingerprint: str) -> tuple[bool, dict[str, Any]]:
    if not cache_path.is_file() or cache_path.stat().st_size <= 0:
        return False, {}
    try:
        conn = sqlite3.connect(f"file:{cache_path.as_posix()}?mode=ro", uri=True)
        try:
            meta = _read_kaks_meta(conn)
            if int(meta.get("schema_version") or 0) != KAKS_CACHE_SCHEMA_VERSION:
                return False, meta
            if str(meta.get("fingerprint") or "") != str(fingerprint):
                return False, meta
            row = conn.execute("SELECT COUNT(*) FROM kaks").fetchone()
            if row is None:
                return False, meta
            if "n_pairs_with_cds" in meta and int(meta["n_pairs_with_cds"]) != int(row[0]):
                return False, meta
            return True, meta
        finally:
            conn.close()
    except (sqlite3.Error, OSError):
        return False, {}


def _write_kaks_cache(cache_path: Path, table: pd.DataFrame, meta: Mapping[str, Any]) -> Path:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = cache_path.with_name(
        f".{cache_path.name}.{uuid.uuid4().hex[:8]}.tmp")
    conn = None
    try:
        conn = sqlite3.connect(tmp_path)
        conn.execute("PRAGMA journal_mode = MEMORY")
        conn.execute("PRAGMA synchronous = OFF")
        # 冻结 EXE 的 SQLite 临时目录可能不可用；索引排序必须走内存，
        # 否则 CREATE INDEX 会报 "unable to open database file"。
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("PRAGMA cache_size = -262144")
        conn.execute("BEGIN")
        conn.execute("""
            CREATE TABLE kaks (
                block_id INTEGER, genome_a TEXT, gene_a TEXT, protein_a TEXT,
                genome_b TEXT, gene_b TEXT, protein_b TEXT,
                ka REAL, ks REAL, ka_ks REAL, codon_pairs INTEGER,
                method TEXT, status TEXT, e_value REAL, source_file TEXT
            )
        """)
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
        db_cols = [c for c, _ in _KAKS_COLUMN_TO_DB]
        sql = (f"INSERT INTO kaks ({', '.join(db_cols)}) VALUES "
               f"({', '.join('?' for _ in db_cols)})")
        rows: list[tuple[Any, ...]] = []
        for record in table.to_dict("records"):
            vals: list[Any] = []
            for db_col, col in _KAKS_COLUMN_TO_DB:
                val = record.get(col)
                if val is None or (isinstance(val, float) and pd.isna(val)):
                    vals.append(None)
                elif db_col == "block_id":
                    try:
                        vals.append(int(val))
                    except (TypeError, ValueError):
                        vals.append(0)
                elif db_col == "codon_pairs":
                    try:
                        vals.append(int(val))
                    except (TypeError, ValueError):
                        vals.append(0)
                elif db_col in ("ka", "ks", "ka_ks", "e_value"):
                    try:
                        vals.append(float(val))
                    except (TypeError, ValueError):
                        vals.append(None)
                else:
                    vals.append(str(val))
            rows.append(tuple(vals))
        if rows:
            conn.executemany(sql, rows)
        conn.execute("CREATE INDEX idx_kaks_a ON kaks(genome_a, protein_a)")
        conn.execute("CREATE INDEX idx_kaks_b ON kaks(genome_b, protein_b)")
        conn.execute("CREATE INDEX idx_kaks_block ON kaks(block_id)")
        conn.executemany(
            "INSERT INTO meta(key, value) VALUES (?, ?)",
            [(str(k), _stable_json(v)) for k, v in meta.items()],
        )
        conn.execute("COMMIT")
        conn.close()
        conn = None
        os.replace(tmp_path, cache_path)
        return cache_path
    except Exception as exc:
        if conn is not None:
            try:
                conn.close()
            except sqlite3.Error:
                pass
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        if isinstance(exc, (sqlite3.Error, OSError)):
            raise PanVariomeError(
                f"Could not write Ka/Ks cache: {cache_path} ({exc})") from exc
        raise


def _read_kaks_cache(cache_path: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    conn = sqlite3.connect(f"file:{cache_path.as_posix()}?mode=ro", uri=True)
    try:
        meta = _read_kaks_meta(conn)
        cols = [c for c, _ in _KAKS_COLUMN_TO_DB]
        frame = pd.read_sql_query(
            f"SELECT {', '.join(cols)} FROM kaks", conn)
    finally:
        conn.close()
    rename = {db_col: ext for db_col, ext in _KAKS_COLUMN_TO_DB}
    frame = frame.rename(columns=rename)
    for col in KAKS_EXPORT_COLUMNS:
        if col not in frame.columns:
            frame[col] = None
    frame = frame.loc[:, KAKS_EXPORT_COLUMNS]
    if not frame.empty:
        frame = frame.sort_values(
            ["Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B"],
            kind="mergesort").reset_index(drop=True)
    return frame, meta


def _kaks_result_from_meta(
    run_id: str,
    table: pd.DataFrame,
    meta: Mapping[str, Any],
    *,
    from_cache: bool,
    cache_path: Path | None = None,
) -> dict[str, Any]:
    return {
        "ok": True,
        "run_id": str(run_id),
        "table": table,
        "n_pairs_total": int(meta.get("n_pairs_total") or 0),
        "n_pairs_with_cds": int(len(table)),
        "n_computed": int(meta.get("n_computed") or 0),
        "n_saturated": int(meta.get("n_saturated") or 0),
        "n_skipped_missing_cds": int(meta.get("n_skipped_missing_cds") or 0),
        "n_skipped_missing_map": int(meta.get("n_skipped_missing_map") or 0),
        "n_failed": int(meta.get("n_failed") or 0),
        "cds_genomes": list(meta.get("cds_genomes") or []),
        "missing_cds_genomes": list(meta.get("missing_cds_genomes") or []),
        "method": str(meta.get("method") or "NG86"),
        "warnings": list(meta.get("warnings") or []),
        "from_cache": bool(from_cache),
        "cache_path": str(cache_path) if cache_path is not None else "",
        "cache_created_at": str(meta.get("created_at") or ""),
        "self_cache_genomes_hit": [],
        "self_cache_genomes_miss": [],
        "self_cache_paths": {},
    }


def _self_kaks_cache_dir(root_path: Path, genome_id: str, fingerprint: str) -> Path:
    return root_path / KAKS_SELF_CACHE_ROOT / str(genome_id) / str(fingerprint)


def _self_kaks_cache_path(root_path: Path, genome_id: str, fingerprint: str) -> Path:
    return _self_kaks_cache_dir(root_path, genome_id, fingerprint) / KAKS_SELF_CACHE_NAME


def _self_file_info(path: Path, base: Path | None = None) -> dict[str, Any]:
    try:
        st = path.stat()
        try:
            name = str(path.resolve().relative_to((base or path.parent).resolve())).replace("\\", "/")
        except (OSError, ValueError):
            name = path.name
        return {"path": name, "size": int(st.st_size), "sha256": _sha256_file(path)}
    except OSError:
        return {"path": path.name, "size": 0, "sha256": ""}


def _self_kaks_fingerprint(
    root_path: Path,
    genome_id: str,
    entries: Sequence[Mapping[str, Any]],
    prefix_map: Mapping[str, Mapping[str, str]],
    cds_source: Path,
) -> str:
    pairs_payload = []
    for entry in entries:
        pair = entry.get("pair") or {}
        ma = entry.get("ma") or {}
        mb = entry.get("mb") or {}
        pairs_payload.append([
            str(pair.get("Prefix_A") or ""),
            str(pair.get("Prefix_B") or ""),
            str(ma.get("Gene_ID") or ""),
            str(ma.get("Protein_ID") or ""),
            str(mb.get("Gene_ID") or ""),
            str(mb.get("Protein_ID") or ""),
        ])
    pairs_payload.sort()
    prefix_entries = sorted([
        [str(k), str(v.get("Genome") or ""), str(v.get("Gene_ID") or ""),
         str(v.get("Protein_ID") or "")]
        for k, v in prefix_map.items()
        if str(v.get("Genome") or "") == str(genome_id)
    ])
    payload = {
        "schema_version": KAKS_SELF_CACHE_SCHEMA_VERSION,
        "algorithm_version": KAKS_ALGORITHM_VERSION,
        "method": "NG86",
        "panvariome_version": __version__,
        "genome_id": str(genome_id),
        "pairs": pairs_payload,
        "prefix_map": prefix_entries,
        "cds": _self_file_info(cds_source, root_path),
    }
    return _sha256_text(_stable_json(payload))


def _validate_self_kaks_cache(
    cache_path: Path, fingerprint: str,
) -> tuple[bool, dict[str, Any]]:
    if not cache_path.is_file() or cache_path.stat().st_size <= 0:
        return False, {}
    try:
        conn = sqlite3.connect(f"file:{cache_path.as_posix()}?mode=ro", uri=True)
        try:
            meta = _read_kaks_meta(conn)
            if int(meta.get("schema_version") or 0) != KAKS_SELF_CACHE_SCHEMA_VERSION:
                return False, meta
            if str(meta.get("fingerprint") or "") != str(fingerprint):
                return False, meta
            row = conn.execute("SELECT COUNT(*) FROM self_kaks").fetchone()
            if row is None:
                return False, meta
            if "n_pairs" in meta and int(meta["n_pairs"]) != int(row[0]):
                return False, meta
            return True, meta
        finally:
            conn.close()
    except (sqlite3.Error, OSError):
        return False, {}


def _write_self_kaks_cache(
    cache_path: Path, table: pd.DataFrame, meta: Mapping[str, Any],
) -> Path:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = cache_path.with_name(f".{cache_path.name}.{uuid.uuid4().hex[:8]}.tmp")
    conn = None
    try:
        conn = sqlite3.connect(tmp_path)
        conn.execute("PRAGMA journal_mode = MEMORY")
        conn.execute("PRAGMA synchronous = OFF")
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("PRAGMA cache_size = -262144")
        conn.execute("BEGIN")
        conn.execute("""
            CREATE TABLE self_kaks (
                prefix_a TEXT, prefix_b TEXT, protein_a TEXT, protein_b TEXT,
                ka REAL, ks REAL, ka_ks REAL, codon_pairs INTEGER,
                method TEXT, status TEXT
            )
        """)
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
        db_cols = [c for c, _ in _SELF_KAKS_DB_COLUMNS]
        sql = (f"INSERT INTO self_kaks ({', '.join(db_cols)}) VALUES "
               f"({', '.join('?' for _ in db_cols)})")
        rows: list[tuple[Any, ...]] = []
        for record in table.to_dict("records"):
            vals: list[Any] = []
            for db_col, col in _SELF_KAKS_DB_COLUMNS:
                val = record.get(col)
                if val is None or (isinstance(val, float) and pd.isna(val)):
                    vals.append(None)
                elif db_col == "codon_pairs":
                    try:
                        vals.append(int(val))
                    except (TypeError, ValueError):
                        vals.append(0)
                elif db_col in ("ka", "ks", "ka_ks"):
                    try:
                        vals.append(float(val))
                    except (TypeError, ValueError):
                        vals.append(None)
                else:
                    vals.append(str(val))
            rows.append(tuple(vals))
        if rows:
            conn.executemany(sql, rows)
        conn.execute("CREATE INDEX idx_self_kaks_a ON self_kaks(prefix_a, prefix_b)")
        conn.execute("CREATE INDEX idx_self_kaks_b ON self_kaks(protein_a, protein_b)")
        conn.executemany(
            "INSERT INTO meta(key, value) VALUES (?, ?)",
            [(str(k), _stable_json(v)) for k, v in meta.items()],
        )
        conn.execute("COMMIT")
        conn.close()
        conn = None
        os.replace(tmp_path, cache_path)
        return cache_path
    except Exception as exc:
        if conn is not None:
            try:
                conn.close()
            except sqlite3.Error:
                pass
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        if isinstance(exc, (sqlite3.Error, OSError)):
            raise PanVariomeError(
                f"Could not write self Ka/Ks cache: {cache_path} ({exc})") from exc
        raise


def _read_self_kaks_cache(cache_path: Path) -> tuple[dict[tuple[str, str], dict[str, Any]], dict[str, Any]]:
    conn = sqlite3.connect(f"file:{cache_path.as_posix()}?mode=ro", uri=True)
    try:
        meta = _read_kaks_meta(conn)
        cols = [c for c, _ in _SELF_KAKS_DB_COLUMNS]
        frame = pd.read_sql_query(f"SELECT {', '.join(cols)} FROM self_kaks", conn)
    finally:
        conn.close()
    frame = frame.rename(columns={c: ext for c, ext in _SELF_KAKS_DB_COLUMNS})
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for record in frame.to_dict("records"):
        key = (str(record.get("Prefix_A") or ""), str(record.get("Prefix_B") or ""))
        out[key] = record
    return out, meta


def _count_row_statuses(rows: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    n_computed = n_saturated = n_failed = 0
    for row in rows:
        status = str(row.get("Status") or "")
        if status == "ok":
            n_computed += 1
        elif status == "saturated":
            n_saturated += 1
        else:
            n_failed += 1
    return {"n_computed": n_computed, "n_saturated": n_saturated, "n_failed": n_failed}


def _self_pair_result_row(
    entry: Mapping[str, Any], values: Mapping[str, Any],
) -> dict[str, Any]:
    pair = entry.get("pair") or {}
    ma = entry.get("ma") or {}
    mb = entry.get("mb") or {}
    ga = str(ma.get("Genome") or "")
    gb = str(mb.get("Genome") or "")
    return {
        "Block_ID": int(pair.get("Block_ID") or 0),
        "Genome_A": ga, "Gene_A": str(ma.get("Gene_ID") or ""),
        "Protein_A": str(ma.get("Protein_ID") or ""),
        "Genome_B": gb, "Gene_B": str(mb.get("Gene_ID") or ""),
        "Protein_B": str(mb.get("Protein_ID") or ""),
        "Ka": values.get("Ka"), "Ks": values.get("Ks"),
        "Ka_Ks": values.get("Ka_Ks"),
        "Codon_Pairs": int(values.get("Codon_Pairs") or 0),
        "Method": str(values.get("Method") or "NG86"),
        "Status": str(values.get("Status") or ""),
        "E_value": pair.get("E_value"), "Source_File": pair.get("Source_File"),
    }


def compute_collinear_kaks(
    root: str | Path,
    mcscanx_run_id: str,
    *,
    progress: Any | None = None,
    force: bool = False,
) -> dict[str, Any]:
    """计算 MCScanX 共线性基因对的 Ka/Ks（需要双方 Genome 有上传的 CDS FASTA）。

    self pair 按 Genome 使用 `cache/mcscanx_kaks/self/<gid>/<fp>/` 共享缓存；
    cross pair 仍按当前 run 计算。run 级 SQLite 保留为当前 run 的物化兼容层。
    """
    root_path = _path_root(root)
    run_dir = ProjectPaths(root_path).run_root(str(mcscanx_run_id))
    if not run_dir.is_dir():
        raise PanVariomeError(f"MCScanX run not found: {mcscanx_run_id}")
    coll_files = _run_collinearity_files(run_dir)
    if not coll_files:
        raise PanVariomeError(f"MCScanX run {mcscanx_run_id} has no .collinearity files")
    pairs = _read_pairs(coll_files)
    prefix_map = _load_run_prefix_map(run_dir)
    genome_ids = sorted({str(v.get("Genome") or "") for v in prefix_map.values() if v.get("Genome")})
    cds_sources, missing_genomes = _load_cds_sources(root_path, genome_ids)
    if not cds_sources:
        raise PanVariomeError(
            "No uploaded CDS FASTA found for the genomes in this MCScanX run. "
            "Upload CDS FASTA in Genome Collection, run Preparation, then run MCScanX again.")
    fingerprint = _kaks_fingerprint(
        run_dir, coll_files, prefix_map, cds_sources, missing_genomes)
    cache_path = _kaks_cache_path(run_dir)
    if not force:
        valid, meta = _validate_kaks_cache(cache_path, fingerprint)
        if valid:
            try:
                table, meta = _read_kaks_cache(cache_path)
                return _kaks_result_from_meta(
                    str(mcscanx_run_id), table, meta,
                    from_cache=True, cache_path=cache_path)
            except (sqlite3.Error, OSError, ValueError):
                pass
    cds_maps, read_missing = _read_cds_maps(cds_sources)
    missing_genomes = sorted(set(missing_genomes) | set(read_missing))
    if not cds_maps:
        raise PanVariomeError(
            "No uploaded CDS FASTA found for the genomes in this MCScanX run. "
            "Upload CDS FASTA in Genome Collection, run Preparation, then run MCScanX again.")

    # 按 Prefix map 拆分 self pair 与其余 pair；未映射 pair 交给 cross 逻辑统计。
    self_groups: dict[str, list[dict[str, Any]]] = {}
    other_rows: list[dict[str, Any]] = []
    for _, pair in pairs.iterrows():
        pa = str(pair.get("Prefix_A") or "")
        pb = str(pair.get("Prefix_B") or "")
        ma = prefix_map.get(pa)
        mb = prefix_map.get(pb)
        if ma and mb and str(ma.get("Genome") or "") == str(mb.get("Genome") or "") and ma.get("Genome"):
            gid = str(ma.get("Genome") or "")
            self_groups.setdefault(gid, []).append({
                "pair": pair.to_dict(), "ma": ma, "mb": mb,
            })
        else:
            other_rows.append(pair.to_dict())
    other_pairs = pd.DataFrame(
        other_rows, columns=list(pairs.columns)) if other_rows else pd.DataFrame(columns=list(pairs.columns))
    other_rows_out, other_stats = _run_pair_kaks(
        other_pairs, prefix_map, cds_maps, progress=progress)

    self_rows_out: list[dict[str, Any]] = []
    self_hit: list[str] = []
    self_miss: list[str] = []
    self_cache_paths: dict[str, str] = {}
    n_self_missing_cds = 0
    warnings: list[str] = []
    for gid in sorted(self_groups):
        entries = self_groups[gid]
        cds_source = cds_sources.get(gid)
        cds_map = cds_maps.get(gid) or {}
        if cds_source is None or not cds_map:
            n_self_missing_cds += len(entries)
            self_miss.append(gid)
            continue
        fp = _self_kaks_fingerprint(root_path, gid, entries, prefix_map, cds_source)
        self_path = _self_kaks_cache_path(root_path, gid, fp)
        hit = False
        measurements: dict[tuple[str, str], dict[str, Any]] | None = None
        if not force:
            valid_self, _meta = _validate_self_kaks_cache(self_path, fp)
            if valid_self:
                try:
                    cached, _meta = _read_self_kaks_cache(self_path)
                except (sqlite3.Error, OSError, ValueError):
                    cached = None
                expected = {
                    (str(e["pair"].get("Prefix_A") or ""), str(e["pair"].get("Prefix_B") or ""))
                    for e in entries
                }
                if cached is not None and expected <= set(cached):
                    measurements = cached
                    hit = True
        if hit and measurements is not None:
            for entry in entries:
                key = (str(entry["pair"].get("Prefix_A") or ""),
                       str(entry["pair"].get("Prefix_B") or ""))
                self_rows_out.append(_self_pair_result_row(entry, measurements[key]))
            self_hit.append(gid)
            self_cache_paths[gid] = str(self_path)
            continue

        # self cache miss / force / 不完整：只重算当前 Genome 的 self pairs。
        cache_table_rows: list[dict[str, Any]] = []
        cache_complete = True
        for entry in entries:
            pair = entry["pair"]
            ma = entry["ma"]
            mb = entry["mb"]
            cds_a = cds_map.get(str(ma.get("Protein_ID") or "")) or cds_map.get(str(ma.get("Gene_ID") or ""))
            cds_b = cds_map.get(str(mb.get("Protein_ID") or "")) or cds_map.get(str(mb.get("Gene_ID") or ""))
            if not cds_a or not cds_b:
                n_self_missing_cds += 1
                cache_complete = False
                continue
            res = _pair_kaks(cds_a, cds_b)
            row = _self_pair_result_row(entry, res)
            self_rows_out.append(row)
            cache_table_rows.append({
                "Prefix_A": str(pair.get("Prefix_A") or ""),
                "Prefix_B": str(pair.get("Prefix_B") or ""),
                "Protein_A": str(ma.get("Protein_ID") or ""),
                "Protein_B": str(mb.get("Protein_ID") or ""),
                "Ka": res.get("Ka"), "Ks": res.get("Ks"), "Ka_Ks": res.get("Ka_Ks"),
                "Codon_Pairs": res.get("Codon_Pairs"), "Method": "NG86",
                "Status": res.get("Status"),
            })
        self_miss.append(gid)
        if cache_complete and cache_table_rows:
            try:
                self_meta = {
                    "schema_version": KAKS_SELF_CACHE_SCHEMA_VERSION,
                    "algorithm_version": KAKS_ALGORITHM_VERSION,
                    "fingerprint": fp,
                    "genome_id": gid,
                    "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "method": "NG86",
                    "n_pairs": len(cache_table_rows),
                    **_count_row_statuses(cache_table_rows),
                }
                _write_self_kaks_cache(
                    self_path, pd.DataFrame(cache_table_rows), self_meta)
                self_cache_paths[gid] = str(self_path)
            except Exception as exc:  # noqa: BLE001 - 缓存失败不阻断计算结果
                warnings.append(f"Self Ka/Ks cache write failed for {gid}: {exc}")

    rows = list(other_rows_out) + self_rows_out
    table = pd.DataFrame(rows, columns=KAKS_EXPORT_COLUMNS)
    if not table.empty:
        table = table.sort_values(
            ["Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B"]).reset_index(drop=True)
    status_counts = _count_row_statuses(rows)
    n_skipped_missing_cds = int(other_stats["n_skipped_missing_cds"]) + int(n_self_missing_cds)
    n_skipped_missing_map = int(other_stats["n_skipped_missing_map"])
    if missing_genomes:
        warnings.append("No CDS FASTA for genomes: " + ", ".join(missing_genomes))
    if n_skipped_missing_cds:
        warnings.append(f"Skipped {n_skipped_missing_cds:,} pairs without CDS sequence for both genes")
    if n_skipped_missing_map:
        warnings.append(f"Skipped {n_skipped_missing_map:,} pairs missing gene ID mapping")
    created_at = time.strftime("%Y-%m-%d %H:%M:%S")
    meta: dict[str, Any] = {
        "schema_version": KAKS_CACHE_SCHEMA_VERSION,
        "fingerprint": fingerprint,
        "created_at": created_at,
        "method": "NG86",
        "run_id": str(mcscanx_run_id),
        "n_pairs_total": int(len(pairs)),
        "n_pairs_with_cds": int(len(table)),
        "n_computed": int(status_counts["n_computed"]),
        "n_saturated": int(status_counts["n_saturated"]),
        "n_failed": int(status_counts["n_failed"]),
        "n_skipped_missing_cds": int(n_skipped_missing_cds),
        "n_skipped_missing_map": int(n_skipped_missing_map),
        "cds_genomes": sorted(cds_maps),
        "missing_cds_genomes": missing_genomes,
        "warnings": warnings,
    }
    _write_kaks_cache(cache_path, table, meta)
    result = _kaks_result_from_meta(
        str(mcscanx_run_id), table, meta,
        from_cache=False, cache_path=cache_path)
    result.update({
        "self_cache_genomes_hit": sorted(self_hit),
        "self_cache_genomes_miss": sorted(self_miss),
        "self_cache_paths": self_cache_paths,
    })
    return result


def _load_class_map(run_dir: Path) -> dict[tuple[str, str], str]:
    frame = _classification_frame(run_dir)
    out: dict[tuple[str, str], str] = {}
    if frame is None:
        return out
    for _, row in frame.iterrows():
        genome = str(row.get("Genome") or "").strip()
        protein = str(row.get("Protein_ID") or "").strip()
        if genome and protein:
            out[(genome, protein)] = str(row.get("Class") or "")
    return out


def _load_family_members(root_path: Path, b1_run_id: str, family: str
                         ) -> tuple[dict[str, set[str]], list[str]]:
    fam = str(family or "").strip()
    if not fam or fam == "All families" or Path(fam).name != fam:
        raise PanVariomeError("Select a specific family; All families is not supported for family Ka/Ks")
    b1_dir = resolve_run_output_dir(root_path, str(b1_run_id))
    filtered = b1_dir / "filtered_candidates"
    if not filtered.is_dir():
        raise PanVariomeError(
            f"B1 run {b1_run_id} has no filtered_candidates; run Export Filtered in Family QC first")
    fam_dir = filtered / fam
    if not fam_dir.is_dir():
        raise PanVariomeError(f"Family filtered directory not found: {fam_dir}")
    fastas = sorted(set(fam_dir.glob("*.fa")) | set(fam_dir.glob("*.fasta")))
    members: dict[str, set[str]] = {}
    if not fastas:
        return members, [f"{fam}: no filtered FASTA files"]
    for fasta in fastas:
        genome = _genome_from_filtered_name(fasta.stem, fam)
        ids = members.setdefault(genome, set())
        for protein_id, _seq in read_fasta(fasta).items():
            pid = str(protein_id).strip()
            if pid:
                ids.add(pid)
    return members, []


def query_family_collinear_kaks(
    root: str | Path,
    mcscanx_run_id: str,
    b1_run_id: str,
    family: str,
    *,
    progress: Any | None = None,
    force: bool = False,
) -> dict[str, Any]:
    """从全量 Ka/Ks 缓存过滤某个 B1 Family 内部的共线性基因对。"""
    root_path = _path_root(root)
    run_dir = ProjectPaths(root_path).run_root(str(mcscanx_run_id))
    if not run_dir.is_dir():
        raise PanVariomeError(f"MCScanX run not found: {mcscanx_run_id}")
    members, warnings = _load_family_members(root_path, str(b1_run_id), str(family))
    n_family_members = int(sum(len(v) for v in members.values()))
    full = compute_collinear_kaks(
        root_path, str(mcscanx_run_id), progress=progress, force=force)
    full_table = full.get("table")
    if not isinstance(full_table, pd.DataFrame):
        full_table = pd.DataFrame(columns=KAKS_EXPORT_COLUMNS)
    class_map = _load_class_map(run_dir)
    prefix_map = _load_run_prefix_map(run_dir)
    coll_files = _run_collinearity_files(run_dir)
    pairs = _read_pairs(coll_files) if coll_files else pd.DataFrame(
        columns=["Block_ID", "Prefix_A", "Prefix_B", "E_value", "Source_File"])
    run_genomes = {str(v.get("Genome") or "") for v in prefix_map.values() if v.get("Genome")}
    overlap = sorted(set(members) & run_genomes)
    prefix_pairs = {(str(v.get("Genome") or ""), str(v.get("Protein_ID") or ""))
                    for v in prefix_map.values()}
    member_pairs = {(g, p) for g, pids in members.items() for p in pids}
    n_members_without_mcscanx = int(len(member_pairs - prefix_pairs))
    if n_members_without_mcscanx:
        warnings.append(f"{n_members_without_mcscanx:,} family members are not present in this MCScanX run")

    def _resolve(prefix: str) -> tuple[str, str] | None:
        rec = prefix_map.get(prefix)
        if rec:
            return str(rec.get("Genome") or ""), str(rec.get("Protein_ID") or "")
        if "__" in prefix:
            genome, protein = prefix.split("__", 1)
            return genome, protein
        return None

    raw_family_pairs: list[tuple[tuple[str, str], tuple[str, str], bool]] = []
    for _, pair in pairs.iterrows():
        pa = str(pair.get("Prefix_A") or "")
        pb = str(pair.get("Prefix_B") or "")
        ra = _resolve(pa)
        rb = _resolve(pb)
        if ra is None or rb is None:
            continue
        if ra not in member_pairs or rb not in member_pairs:
            continue
        mapped = pa in prefix_map and pb in prefix_map
        raw_family_pairs.append((ra, rb, mapped))
    n_family_raw = len(raw_family_pairs)
    extra_missing_map = sum(1 for _a, _b, mapped in raw_family_pairs if not mapped)
    unique_keys = {tuple(sorted((ra, rb))) for ra, rb, _m in raw_family_pairs}
    n_family_unique = len(unique_keys)

    mask = full_table.apply(
        lambda row: (str(row.get("Genome_A") or ""), str(row.get("Protein_A") or "")) in member_pairs
        and (str(row.get("Genome_B") or ""), str(row.get("Protein_B") or "")) in member_pairs,
        axis=1) if len(full_table) else pd.Series(dtype=bool)
    filtered = full_table.loc[mask].copy() if len(full_table) else full_table.copy()
    if len(filtered):
        filtered["Family"] = str(family)
        filtered["Class_A"] = [
            class_map.get((str(ga), str(pa)), "")
            for ga, pa in zip(filtered["Genome_A"], filtered["Protein_A"])
        ]
        filtered["Class_B"] = [
            class_map.get((str(gb), str(pb)), "")
            for gb, pb in zip(filtered["Genome_B"], filtered["Protein_B"])
        ]
        filtered = filtered.loc[:, FAMILY_KAKS_COLUMNS]
        filtered = filtered.sort_values(
            ["Block_ID", "Genome_A", "Gene_A", "Genome_B", "Gene_B"]).reset_index(drop=True)
    else:
        filtered = pd.DataFrame(columns=FAMILY_KAKS_COLUMNS)

    relevant_genomes = sorted({
        g for ra, rb, _m in raw_family_pairs for g in (ra[0], rb[0]) if g
    })
    cds_genomes = set(full.get("cds_genomes") or [])
    if raw_family_pairs and relevant_genomes and not (set(relevant_genomes) & cds_genomes):
        raise PanVariomeError(
            "No uploaded CDS FASTA found for the family genomes in this MCScanX run "
            f"({', '.join(relevant_genomes)}). Upload CDS FASTA in Genome Collection, "
            "run Preparation, then run MCScanX again.")
    if relevant_genomes:
        missing_cds = sorted(g for g in relevant_genomes if g not in cds_genomes)
    else:
        missing_cds = list(full.get("missing_cds_genomes") or [])
    if missing_cds:
        warnings.append("No CDS FASTA for genomes: " + ", ".join(missing_cds))
    statuses = filtered["Status"].astype(str) if len(filtered) else pd.Series(dtype=str)
    n_computed = int((statuses == "ok").sum())
    n_saturated = int((statuses == "saturated").sum())
    n_failed = int(len(filtered) - n_computed - n_saturated)
    mapped_raw = n_family_raw - extra_missing_map
    n_skipped_missing_cds = max(0, int(mapped_raw - len(filtered)))
    if n_skipped_missing_cds:
        warnings.append(f"Skipped {n_skipped_missing_cds:,} family pairs without CDS sequence")
    if extra_missing_map:
        warnings.append(f"Skipped {extra_missing_map:,} family pairs missing MCScanX mapping")
    if not raw_family_pairs and n_family_members:
        warnings.append("No collinear gene pairs found with both genes inside this family")
    from_cache = bool(full.get("from_cache"))
    return {
        "ok": True,
        "run_id": str(mcscanx_run_id),
        "b1_run_id": str(b1_run_id),
        "family": str(family),
        "table": filtered,
        "n_family_members": n_family_members,
        "n_family_genomes": int(len(members)),
        "n_run_genomes_overlap": len(overlap),
        "n_pairs_mcscanx": int(full.get("n_pairs_total") or 0),
        "n_pairs_family_raw": int(n_family_raw),
        "n_pairs_family_unique": int(n_family_unique),
        "n_pairs_with_cds": int(len(filtered)),
        "n_computed": n_computed,
        "n_saturated": n_saturated,
        "n_failed": n_failed,
        "n_skipped_missing_cds": int(n_skipped_missing_cds),
        "n_skipped_missing_map": int(extra_missing_map),
        "n_members_without_mcscanx": n_members_without_mcscanx,
        "cds_genomes": sorted(cds_genomes),
        "missing_cds_genomes": missing_cds,
        "method": str(full.get("method") or "NG86"),
        "warnings": warnings,
        "from_cache": from_cache,
        "from_full_cache": from_cache,
        "full_cache_path": str(full.get("cache_path") or ""),
        "cache_created_at": str(full.get("cache_created_at") or ""),
        "self_cache_genomes_hit": list(full.get("self_cache_genomes_hit") or []),
        "self_cache_genomes_miss": list(full.get("self_cache_genomes_miss") or []),
        "self_cache_paths": dict(full.get("self_cache_paths") or {}),
    }


# -- 任务执行 -------------------------------------------------------------

def _tool(name: str) -> Path:
    bundled = toolconfig.bundled_tool_path(name)
    if bundled is not None:
        return bundled
    exe = process.resolve_tool(name, required=False)
    if exe is None:
        raise PanVariomeError(f"找不到 {name} 可执行文件；请检查 external_tools/mcscanx")
    return exe


def _run_tool(ctx: Any, exe: Path, args: Sequence[str], *, cwd: Path,
              log_path: Path, step: int, total: int, label: str) -> None:
    ctx.check()
    ctx.step(step, total, label)
    res = process.run([exe, *args], cwd=cwd, log_path=log_path, check=False,
                      timeout=process.DEFAULT_TIMEOUT)
    if not res.ok:
        tail = res.stderr_tail or res.stdout_tail or ""
        raise PanVariomeError(
            f"{label} 失败（返回码 {res.returncode}）：{tail.strip()[:400]}")


def _collect_self_outputs(
    gid: str, self_dir: Path, results: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """解析并复制一个 Genome 的 self 产物；返回分类表、区块表、tandem 行数。"""
    gene_type = self_dir / f"{gid}.gene_type"
    if not gene_type.is_file():
        raise PanVariomeError(f"{gid} 未生成 .gene_type")
    type_frame = parse_gene_type(gene_type)
    shutil.copy2(gene_type, results / gene_type.name)
    block_frame = pd.DataFrame()
    coll = self_dir / f"{gid}.collinearity"
    if coll.is_file():
        block_frame = parse_collinearity(coll)
        shutil.copy2(coll, results / coll.name)
    tandem_pairs = 0
    tandem = self_dir / f"{gid}.tandem"
    if tandem.is_file():
        shutil.copy2(tandem, results / tandem.name)
        tandem_pairs = _line_count(tandem)
    return type_frame, block_frame, tandem_pairs


def _id_map_row_count(path: str | Path) -> int:
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            return max(0, sum(1 for line in fh if line.strip()) - 1)
    except OSError:
        return 0


def run_mcscanx_task(
    ctx: Any,
    *,
    root: str | Path,
    genome_ids: Sequence[str],
    params: Mapping[str, Any] | None = None,
    reuse_cache: bool = True,
    reuse_run: bool = False,
) -> dict[str, Any]:
    """MCScanX 运行：默认每基因组自比对（区块 + 复制类型），跨基因组区块可选。

    `reuse_cache=True` 时，每个 Genome 的 self 结果先查项目缓存；命中则跳过
    DIAMOND/MCScanX/classifier，直接恢复并解析。`cross/` 始终重新计算。
    """
    root_path = _path_root(root)
    paths = ProjectPaths(root_path)
    started = time.time()
    cfg = _params(params)
    wanted = sorted({str(g) for g in genome_ids})
    if not wanted:
        raise PanVariomeError("请至少选择一个已准备的基因组")
    n = len(wanted)

    genome_rows = {row["genome_id"]: row for row in mcscanx_genomes(root_path)}
    unknown = [gid for gid in wanted if gid not in genome_rows]
    if unknown:
        raise PanVariomeError("项目里没有这些基因组：" + ", ".join(unknown))
    unprepared = [gid for gid in wanted if not genome_rows[gid]["prepared"]]
    if unprepared:
        detail = "; ".join(
            f"{gid}: {genome_rows[gid]['error']}" for gid in unprepared)
        raise PanVariomeError("以下基因组未准备完成，不能分析：" + detail)

    cache_enabled = bool(reuse_cache)
    diamond_version = _diamond_version() if cache_enabled else "unknown"
    mcscanx_sha = _mcscanx_tool_sha() if cache_enabled else ""
    fingerprints = mcscanx_result_fingerprints(
        root_path, wanted, cfg,
        diamond_version=diamond_version, mcscanx_sha=mcscanx_sha) if cache_enabled else {}
    run_key = (mcscanx_stable_run_id(wanted, cfg, fingerprints)
               if cache_enabled and len(fingerprints) == n else "")
    run_id = f"MCScanX_{run_key}" if run_key else new_run_id("MCScanX")
    final = paths.run_root(run_id)

    # 同一组 Genome + 同一组结果参数：整次结果已完成且 self 缓存有效时直接复用。
    reusable = (_validate_reusable_mcscanx_run(
        root_path, wanted, cfg, run_key, fingerprints)
        if run_key and reuse_run else None)
    if reusable is not None:
        try:
            reused = json.loads((reusable / "summary.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            reused = {}
        reused.update({
            "ok": True,
            "reused_run": True,
            "run_id": reusable.name,
            "run_key": run_key,
            "dir": str(reusable),
            "output_dir": str(reusable),
            "genomes": wanted,
            "cached_genomes": list(wanted),
            "computed_genomes": [],
            "genome_cache": {gid: {"hit": True, "fingerprint": fingerprints[gid][0]}
                             for gid in wanted},
            "elapsed_seconds": 0.0,
        })
        ctx.note(f"复用项目内已有 MCScanX 结果：{reusable}")
        return reused

    staging = final  # 直接写最终目录：Windows 上目录改名会被杀软/索引器短暂锁住
    if staging.exists():
        shutil.rmtree(staging, ignore_errors=True)
    for attempt in range(5):
        try:
            staging.mkdir(parents=True, exist_ok=False)
            break
        except PermissionError:
            if attempt == 4:
                raise
            time.sleep(0.5 * (attempt + 1))
    try:
        ctx.note(f"MCScanX 运行 {run_id}（自比对分类" +
                 (" + 跨基因组区块）" if cfg["cross_genome"] else "）"))
        results = staging / "results"
        logs = staging / "logs"
        bin_dir = staging / "bin"
        results.mkdir(parents=True, exist_ok=True)
        logs.mkdir(parents=True, exist_ok=True)
        bin_dir.mkdir(parents=True, exist_ok=True)

        # Windows 实测：exe 与工作目录跨盘时 MCScanX 写结果会 Permission denied；
        # 复制到 staging/bin（与项目同盘）再执行。
        exe = bin_dir / "MCScanX.exe"
        shutil.copy2(_tool("mcscanx"), exe)
        classifier = bin_dir / "duplicate_gene_classifier.exe"
        shutil.copy2(_tool("duplicate_gene_classifier"), classifier)

        total_steps = 2 * n + (2 if cfg["cross_genome"] else 0) + 2
        type_frames: list[pd.DataFrame] = []
        block_frames: list[pd.DataFrame] = []
        tandem_pairs = 0
        self_inputs: dict[str, dict[str, Any]] = {}
        cross_info: dict[str, Any] | None = None
        cached_genomes: list[str] = []
        computed_genomes: list[str] = []
        genome_cache: dict[str, dict[str, Any]] = {}
        step = 0
        for gid in wanted:
            ctx.check()
            row = genome_rows[gid]
            fingerprint, payload = fingerprints.get(gid, ("", {}))
            if cache_enabled and not fingerprint:
                ctx.note(f"{gid}: 缓存指纹计算失败，本次跳过缓存")
            ctx.step(step + 1, total_steps, f"{gid}: 自比对输入")
            self_dir = staging / "self" / gid
            prefix = self_dir / gid

            if fingerprint:
                try:
                    valid, reason, cache_files = validate_mcscanx_genome_cache(
                        root_path, gid, fingerprint)
                except Exception as exc:  # noqa: BLE001
                    valid, reason, cache_files = False, f"缓存校验异常：{exc}", {}
                if valid:
                    try:
                        restore_mcscanx_genome_cache(cache_files, self_dir)
                        type_frame, block_frame, tpairs = _collect_self_outputs(
                            gid, self_dir, results)
                    except Exception as exc:  # noqa: BLE001 - 损坏缓存回退重算
                        ctx.note(f"{gid}: 缓存恢复失败，改为重新计算（{exc}）")
                    else:
                        type_frames.append(type_frame)
                        if not block_frame.empty:
                            block_frames.append(block_frame)
                        tandem_pairs += tpairs
                        self_inputs[gid] = {
                            "gff": str(self_dir / f"{gid}.gff"),
                            "fasta": str(self_dir / f"{gid}.fasta"),
                            "id_map": str(self_dir / f"{gid}.id_map.tsv"),
                            "blast": str(self_dir / f"{gid}.blast"),
                            "name": gid, "genome": gid,
                            "n_genes": _id_map_row_count(
                                self_dir / f"{gid}.id_map.tsv"),
                        }
                        cached_genomes.append(gid)
                        genome_cache[gid] = {
                            "hit": True, "fingerprint": fingerprint}
                        ctx.note(f"{gid}: 命中 self 缓存，跳过 DIAMOND/MCScanX")
                        step += 2
                        continue
                elif reason:
                    ctx.note(f"{gid}: 缓存未命中（{reason}）")

            self_inputs[gid] = build_self_blast_inputs(
                root_path, gid, self_dir, params=cfg)
            ctx.step(step + 2, total_steps, f"{gid}: MCScanX")
            _run_tool(ctx, exe, [
                str(prefix), "-s", str(cfg["min_block"]),
                "-e", f"{cfg['evalue']:g}"],
                      cwd=self_dir, log_path=logs / f"mcscanx_{gid}.log",
                      step=step + 2, total=total_steps,
                      label=f"{gid} 基因组内共线性")
            _run_tool(ctx, classifier, [str(prefix)],
                      cwd=self_dir, log_path=logs / f"classifier_{gid}.log",
                      step=step + 2, total=total_steps,
                      label=f"{gid} 重复类型分类")
            type_frame, block_frame, tpairs = _collect_self_outputs(
                gid, self_dir, results)
            type_frames.append(type_frame)
            if not block_frame.empty:
                block_frames.append(block_frame)
            tandem_pairs += tpairs
            computed_genomes.append(gid)
            published = False
            if fingerprint:
                try:
                    publish_mcscanx_genome_cache(
                        root_path, gid, fingerprint, payload, self_dir)
                    published = True
                except Exception as exc:  # noqa: BLE001 - 发布失败不影响结果
                    ctx.note(f"{gid}: 缓存发布失败，结果仍保留（{exc}）")
            genome_cache[gid] = {
                "hit": False, "fingerprint": fingerprint,
                "published": published}
            step += 2

        if cfg["cross_genome"]:
            ctx.check()
            ctx.step(step + 1, total_steps, "跨基因组区块：DIAMOND 全 vs 全")
            cross_info = build_mcscanx_inputs(
                root_path, wanted, staging / "cross", params=cfg)
            prefix = Path(cross_info["gff"]).with_suffix("")
            inputs_dir = Path(cross_info["gff"]).parent
            _run_tool(ctx, exe, [str(prefix), "-s", str(cfg["min_block"]),
                                 "-e", f"{cfg['evalue']:g}"],
                      cwd=inputs_dir, log_path=logs / "mcscanx_cross.log",
                      step=step + 2, total=total_steps,
                      label="跨基因组共线性区块")
            cross_coll = Path(str(prefix) + ".collinearity")
            if cross_coll.is_file():
                block_frames.append(parse_collinearity(cross_coll))
                shutil.copy2(cross_coll, results / "cross.collinearity")
            cross_tandem = Path(str(prefix) + ".tandem")
            if cross_tandem.is_file():
                tandem_pairs += _line_count(cross_tandem)
            step += 2

        ctx.step(total_steps - 1, total_steps, "解析 MCScanX 结果")
        id_map = pd.read_csv(
            next(iter(self_inputs.values()))["id_map"], sep="\t", dtype=str,
            keep_default_na=False)
        for gid in wanted[1:]:
            id_map = pd.concat([id_map, pd.read_csv(
                self_inputs[gid]["id_map"], sep="\t", dtype=str,
                keep_default_na=False)], ignore_index=True)
        merged = pd.concat(type_frames, ignore_index=True).merge(
            id_map, on="Prefix_ID", how="left")
        merged = merged.loc[:, ["Genome", "Gene_ID", "Protein_ID", "Code", "Class"]]
        merged = merged.sort_values(["Genome", "Gene_ID"]).reset_index(drop=True)
        merged.to_csv(results / "gene_classification.tsv", sep="\t", index=False,
                      encoding="utf-8", lineterminator="\n")

        block_table = (pd.concat([f for f in block_frames if not f.empty],
                                 ignore_index=True)
                       if any(not f.empty for f in block_frames)
                       else pd.DataFrame(columns=[
                           "Block_ID", "Genome_A", "Genome_B", "Chr_A", "Chr_B",
                           "Orientation", "Score", "E_value", "Gene_Count",
                           "First_A", "First_B"]))
        block_table.to_csv(results / "collinearity_blocks.tsv", sep="\t",
                           index=False, encoding="utf-8", lineterminator="\n")

        summary_rows: list[dict[str, Any]] = []
        for genome, group in merged.groupby("Genome", sort=True):
            row = {"Genome": genome, "Total_Genes": int(len(group))}
            counts = group["Class"].value_counts().to_dict()
            for label in CLASS_LABELS.values():
                row[label] = int(counts.get(label, 0))
            summary_rows.append(row)
        summary_frame = pd.DataFrame(summary_rows)
        summary_frame.to_csv(results / "duplicate_summary.tsv", sep="\t",
                             index=False, encoding="utf-8", lineterminator="\n")

        summary = {
            "ok": True,
            "reused_run": False,
            "run_id": run_id,
            "run_key": run_key,
            "created_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "elapsed_seconds": round(time.time() - started, 2),
            "genomes": wanted,
            "params": cfg,
            "classification_mode": "intra-genome",
            "blocks_mode": "cross+self" if cfg["cross_genome"] else "self-only",
            "n_genes": int(len(merged)),
            "n_blocks": int(len(block_table)),
            "n_tandem_pairs": int(tandem_pairs),
            "by_genome": summary_rows,
            "by_class": {label: int((merged["Class"] == label).sum())
                         for label in CLASS_LABELS.values()},
            "cached_genomes": cached_genomes,
            "computed_genomes": computed_genomes,
            "genome_cache": genome_cache,
            "dir": str(final),
            "output_dir": str(final),
            "inputs": {"self": self_inputs, "cross": cross_info},
        }
        (staging / "summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        ctx.step(total_steps, total_steps, "完成")
        return summary
    except Cancelled:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise


def _line_count(path: Path) -> int:
    if not path.is_file():
        return 0
    with open(path, "rb") as fh:
        return sum(1 for line in fh if line.strip())

def list_mcscanx_runs(root: str | Path) -> list[dict[str, Any]]:
    """列出项目里已有的 MCScanX 运行（最新在前）。"""
    runs_dir = ProjectPaths(_path_root(root)).root / "runs"
    rows: list[dict[str, Any]] = []
    if not runs_dir.is_dir():
        return rows
    for path in runs_dir.glob("MCScanX_*"):
        if not path.is_dir() or path.name.endswith(".staging"):
            continue
        summary_path = path / "summary.json"
        if not summary_path.is_file():
            if not _has_classification(path):
                continue
            rows.append({
                "run_id": path.name, "ok": True, "dir": str(path),
                "created_at": time.strftime(
                    "%Y-%m-%dT%H:%M:%S", time.localtime(path.stat().st_mtime)),
                "genomes": [], "n_genes": 0, "n_blocks": 0,
                "classification_mode": "legacy", "legacy": True,
            })
            continue
        try:
            data = json.loads(summary_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            rows.append({"run_id": path.name, "ok": False, "dir": str(path),
                         "error": f"summary.json 读取失败：{exc}",
                         "created_at": ""})
            continue
        rows.append({
            "run_id": path.name,
            "ok": True,
            "dir": str(path),
            "created_at": str(data.get("created_at") or ""),
            "genomes": list(data.get("genomes") or ()),
            "n_genes": int(data.get("n_genes") or 0),
            "n_blocks": int(data.get("n_blocks") or 0),
            "classification_mode": str(data.get("classification_mode") or ""),
            "legacy": False,
        })
    rows.sort(key=lambda row: (str(row.get("created_at") or ""), row["run_id"]),
              reverse=True)
    return rows


def _genome_from_filtered_name(stem: str, family: str) -> str:
    name = stem[len(family) + 1:] if stem.startswith(f"{family}_") else stem
    if name.endswith(".candidates"):
        name = name[: -len(".candidates")]
    return name


def analyze_identified_genes(
    root: str | Path,
    mcscanx_run_id: str,
    b1_run_id: str,
    family: str | None = None,
) -> dict[str, Any]:
    """B1 `filtered_candidates` 中的基因 × MCScanX 全基因组复制类型。"""
    root_path = _path_root(root)
    paths = ProjectPaths(root_path)
    run_dir = paths.run_root(str(mcscanx_run_id))
    classes = _classification_frame(run_dir)
    if classes is None:
        raise PanVariomeError(
            f"MCScanX 运行 {mcscanx_run_id} 里找不到可用的基因分类结果")
    needed = {"Genome", "Gene_ID", "Protein_ID", "Code", "Class"}
    missing_columns = needed - set(classes.columns)
    if missing_columns:
        raise PanVariomeError(
            "MCScanX 分类表缺少列：" + ", ".join(sorted(missing_columns)))
    classes = classes.drop_duplicates(["Genome", "Protein_ID"])

    b1_dir = resolve_run_output_dir(root_path, str(b1_run_id))
    filtered = b1_dir / "filtered_candidates"
    if not filtered.is_dir():
        raise PanVariomeError(
            f"B1 运行 {b1_run_id} 没有 filtered_candidates；"
            "请先在 Family QC 里执行 Export Filtered")

    if family:
        families = [str(family)]
    else:
        families = sorted(p.name for p in filtered.iterdir() if p.is_dir())
    if not families:
        raise PanVariomeError(f"{filtered} 下没有任何家族目录")

    warnings: list[str] = []
    rows: list[dict[str, Any]] = []
    for fam in families:
        fam_dir = filtered / fam
        if not fam_dir.is_dir():
            raise PanVariomeError(f"找不到家族过滤目录：{fam_dir}")
        fastas = sorted(fam_dir.glob("*.fa"))
        if not fastas:
            warnings.append(f"{fam}: 没有过滤后的 FASTA")
            continue
        for fasta in fastas:
            genome = _genome_from_filtered_name(fasta.stem, fam)
            sub = classes[classes["Genome"].astype(str) == genome]
            by_protein = {str(r["Protein_ID"]): r for _, r in sub.iterrows()}
            for protein_id, _seq in read_fasta(fasta).items():
                pid = str(protein_id).strip()
                if not pid:
                    continue
                hit = by_protein.get(pid)
                if hit is None:
                    rows.append({"Family": fam, "Genome": genome,
                                 "Protein_ID": pid, "Gene_ID": "",
                                 "Code": -1, "Class": "Not classified"})
                else:
                    try:
                        code = int(str(hit.get("Code") or -1))
                    except ValueError:
                        code = -1
                    rows.append({"Family": fam, "Genome": genome,
                                 "Protein_ID": pid,
                                 "Gene_ID": str(hit.get("Gene_ID") or ""),
                                 "Code": code,
                                 "Class": str(hit.get("Class") or "Unknown")})
    if not rows:
        raise PanVariomeError("所选范围内没有可分析的过滤基因")

    table = pd.DataFrame(rows, columns=[
        "Family", "Genome", "Protein_ID", "Gene_ID", "Code", "Class"])
    table = table.sort_values(["Family", "Genome", "Protein_ID"]).reset_index(drop=True)

    labels = list(CLASS_LABELS.values())
    summary_rows: list[dict[str, Any]] = []
    for fam, group in table.groupby("Family", sort=True):
        counts = group["Class"].value_counts().to_dict()
        row = {"Family": fam, "Total_Genes": int(len(group))}
        for label in labels:
            row[label] = int(counts.get(label, 0))
        row["Not_Classified"] = int(counts.get("Not classified", 0))
        summary_rows.append(row)
    total = {
        "Family": "ALL",
        "Total_Genes": int(len(table)),
        **{label: int((table["Class"] == label).sum()) for label in labels},
        "Not_Classified": int((table["Class"] == "Not classified").sum()),
    }
    summary = pd.DataFrame(summary_rows + [total])
    by_class = {label: int(total[label]) for label in labels}
    return {
        "ok": True,
        "mcscanx_run_id": str(mcscanx_run_id),
        "b1_run_id": str(b1_run_id),
        "families": families,
        "table": table,
        "summary": summary,
        "by_class": by_class,
        "n_genes": int(len(table)),
        "n_missing": int(total["Not_Classified"]),
        "warnings": warnings,
    }


"""Phase 4：B1 / B2 各自的 fingerprint 与缓存规则。

边界
----
* 只复用 `workflows/cache.py` 的通用原语（sha256_file / write_db_manifest 等）。
* B1 与 B2 的指纹字典、算法版本、工具版本字段、缓存 manifest 各自独立，
  不混成一套评分或一套规则。
* B2 只检查 HMM 索引文件存在，不借用 BLAST DB 的 manifest（后缀完全不同）。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Sequence

from . import cache as _cache

#: B1/B2 各自算法版本
B1_ALGORITHM_VERSION = "family-sequence/9"
B2_ALGORITHM_VERSION = "family-pfam/1"
WORKFLOW_VERSION = "4.0"
FINGERPRINT_NAME = "workflow_fingerprint.json"
HMM_INDEX_SUFFIXES = (".h3m", ".h3i", ".h3f", ".h3p")


def _tool_version(module: str, key: str) -> str:
    """从 integrations 模块的 version_info() 取单个工具版本；失败返回空串。"""
    try:
        from importlib import import_module

        info = import_module(f"panvariome.integrations.{module}").version_info()
        if isinstance(info, dict) and info.get(key):
            return str(info[key])
    except Exception:  # noqa: BLE001 - 离线/工具缺失时指纹仍可写
        pass
    return ""


def blast_version() -> str:
    """BLAST 版本（兼容保留；B1 已改用 DIAMOND，不再使用）。"""
    return _tool_version("blast", "blastp")


def diamond_version() -> str:
    """DIAMOND 版本（B1 用）。"""
    return _tool_version("diamond", "diamond")


def hmmsearch_version() -> str:
    """HMMER 版本（B2 用）；独立字段，不塞进 blast_version。"""
    return _tool_version("hmmer", "hmmsearch")


def _base(
    *,
    method: str,
    project_id: str,
    run_id: str,
    genome_id: str,
    proteins: Path,
    mapping: Path,
    input_fingerprint: Mapping[str, Any],
    algorithm_version: str,
) -> dict[str, Any]:
    from ... import __version__

    return {
        "workflow_version": WORKFLOW_VERSION,
        "software_version": __version__,
        "project_id": project_id,
        "run_id": run_id,
        "analysis_mode": "family",
        "method": method,
        "genome_id": genome_id,
        "prepared_protein_path": str(proteins),
        "target_protein_sha256": _cache.sha256_file(proteins),
        "prepared_protein_sha256": _cache.sha256_file(proteins),
        "gene_protein_map_sha256": _cache.sha256_file(mapping),
        "input_fingerprint": dict(input_fingerprint),
        "algorithm_version": algorithm_version,
        "software_versions": {
            "panvariome": __version__,
        },
    }


def sequence_fingerprint(
    *,
    project_id: str,
    run_id: str,
    genome_id: str,
    proteins: Path,
    mapping: Path,
    input_fingerprint: Mapping[str, Any],
    references: Sequence[tuple[str, Path]],
    params: Mapping[str, Any],
    reference_proteome: Path | None = None,
    reference_proteome_sha256: str = "",
    reference_proteome_count: int = 0,
    mapping_digest: str = "",
) -> dict[str, Any]:
    """B1 指纹：家族 FASTA + 全蛋白组 + 正反向参数 + 工具版本。"""
    fp = _base(
        method="sequence", project_id=project_id, run_id=run_id,
        genome_id=genome_id, proteins=proteins, mapping=mapping,
        input_fingerprint=input_fingerprint, algorithm_version=B1_ALGORITHM_VERSION,
    )
    fp["diamond_version"] = diamond_version()
    fp["software_versions"]["diamond"] = fp["diamond_version"]
    rp = Path(reference_proteome) if reference_proteome else None
    fp["reference_proteome"] = str(rp) if rp else ""
    fp["reference_proteome_sha256"] = (
        str(reference_proteome_sha256) or (_cache.sha256_file(rp) if rp and rp.is_file() else ""))
    fp["reference_proteome_count"] = int(
        reference_proteome_count or (len(_fasta_ids(rp)) if rp and rp.is_file() else 0))
    fp["mapping_digest"] = str(mapping_digest)
    fp["forward_database_type"] = "target_genome_proteome"
    fp["reverse_database_type"] = "full_reference_proteome"
    fp["references"] = [{
        "reference_label": str(label),
        "reference_path": str(path),
        "reference_sha256": _cache.sha256_file(path),
        "reference_sequence_count": len(_fasta_ids(path)),
        "label": str(label),
        "sha256": _cache.sha256_file(path),
    } for label, path in references]
    fp["params"] = dict(params)
    return fp


def pfam_fingerprint(
    *,
    project_id: str,
    run_id: str,
    genome_id: str,
    proteins: Path,
    mapping: Path,
    input_fingerprint: Mapping[str, Any],
    models: Sequence[tuple[str, Path]],
    params: Mapping[str, Any],
) -> dict[str, Any]:
    """B2 指纹：每个 HMM 的 SHA + 模型数 + 完整 PfamParams + HMMER 版本。"""
    fp = _base(
        method="pfam", project_id=project_id, run_id=run_id,
        genome_id=genome_id, proteins=proteins, mapping=mapping,
        input_fingerprint=input_fingerprint, algorithm_version=B2_ALGORITHM_VERSION,
    )
    fp["hmmsearch_version"] = hmmsearch_version()
    fp["software_versions"]["hmmer"] = fp["hmmsearch_version"]
    refs = []
    for label, path in models:
        refs.append({
            "reference_label": str(label),
            "reference_path": str(path),
            "reference_sha256": _cache.sha256_file(path),
            "label": str(label),
            "sha256": _cache.sha256_file(path),
        })
    fp["models"] = refs
    fp["references"] = refs  # 兼容 check_reusable 的通用比较机制
    fp["params"] = dict(params)
    return fp


def _fasta_ids(path: Path) -> list[str]:
    from ..fasta import fasta_ids

    return fasta_ids(path)


def reusable(
    results_dir: Path,
    expected: Mapping[str, Any],
    result_files: Sequence[str],
    *,
    algorithm_version: str,
    tool_field: str,
    extra_required: Sequence[str] = (),
) -> bool:
    """B1/B2 各自的可复用判定：文件完整 + 字段精确相等 + 版本一致。"""
    import json

    if not all((results_dir / f).is_file() for f in result_files):
        return False
    fp_path = results_dir / FINGERPRINT_NAME
    if not fp_path.is_file():
        return False
    try:
        actual = json.loads(fp_path.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return False
    if not isinstance(actual, dict):
        return False
    required = ("workflow_version", "software_version", "project_id", "run_id",
                "analysis_mode", "method", "genome_id",
                "target_protein_sha256", "gene_protein_map_sha256",
                "input_fingerprint", "params", "algorithm_version", tool_field)
    if (actual.get("workflow_version") != WORKFLOW_VERSION
            or actual.get("algorithm_version") != algorithm_version
            or actual.get("analysis_mode") != "family"):
        return False
    if any(k not in actual or actual[k] != expected.get(k) for k in required):
        return False
    if any(k not in actual or actual[k] != expected.get(k) for k in extra_required):
        return False
    e_refs = expected.get("references")
    a_refs = actual.get("references")
    if not isinstance(a_refs, list) or not isinstance(e_refs, list) or len(a_refs) != len(e_refs):
        return False
    keys = ("reference_label", "reference_path", "reference_sha256")
    return all(all(a.get(k) == e.get(k) for k in keys) for a, e in zip(a_refs, e_refs))


def write(results_dir: Path, fp: Mapping[str, Any]) -> Path:
    return _cache.write_fingerprint(results_dir, fp)


def hmm_index_ready(model: Path, work_dir: Path) -> bool:
    """B2 的 HMM 索引自检：只检查 manifest 之外的索引文件是否存在。

    不复用 BLAST DB 的 manifest（后缀不同，规则不同）；索引缺失时由
    hmmsearch/hmmpress 自己重建（本函数仅给 workflow 提供状态判断）。
    """
    stem = model.name
    return all((work_dir / (stem + ext)).is_file() for ext in HMM_INDEX_SUFFIXES)


__all__ = [
    "B1_ALGORITHM_VERSION", "B2_ALGORITHM_VERSION", "WORKFLOW_VERSION",
    "FINGERPRINT_NAME", "HMM_INDEX_SUFFIXES",
    "blast_version", "diamond_version", "hmmsearch_version",
    "sequence_fingerprint", "pfam_fingerprint", "reusable", "write",
    "hmm_index_ready",
]

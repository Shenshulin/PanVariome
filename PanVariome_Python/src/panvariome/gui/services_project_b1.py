"""项目级 B1 Sequence Gene Family GUI Service 薄封装。

只调用 Phase 4 `run_family_project` 与 Phase 2 验证器；不重新实现 BLASTP、
hit 过滤、旁系候选保留、fingerprint 或项目报告。所有后台任务只返回普通数据。
"""

from __future__ import annotations

import base64
import copy
import html as html_lib
import io
import os
import shutil
from collections.abc import Mapping, Sequence
from dataclasses import MISSING, asdict, dataclass, field, fields
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
import tempfile
import threading
import uuid
from types import SimpleNamespace
from typing import Any

import pandas as pd

from panvariome import __version__
from panvariome.core.exceptions import ExternalToolError, PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.homology.core.models import ReferenceDataset, new_run_id
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.fasta import header_id, safe_tag
from panvariome.homology.family.sequence_search import (
    FamilySearchParams,
    RBH_FORWARD_ONLY,
    RBH_LOW_QUALITY,
    RBH_NON_FAMILY,
    RBH_NON_FAMILY_MEMBER,
    RBH_STRICT,
    RBH_UNRESOLVED,
)
from panvariome.homology.inputs.validator import validate_reference
from panvariome.homology.workflows import family_cache as _fcache
from panvariome.pangenome.fasta import read_fasta
from panvariome.homology.workflows.family_workflow import (
    B1_RESULT_FILES,
    run_family_project,
)

from . import services_project as sp
from .services_cache import cached, file_signature
from panvariome.core.exceptions import Cancelled

# 第一轮正向阈值（min_identity / min_qcov / min_scov）已恢复为正式参数，
# 不再从配置/任务中清理；仅反向 min_* 仍按旧口径清理。
B1_REMOVED_FORWARD_THRESHOLDS: tuple[str, ...] = ()
B1_REMOVED_REVERSE_THRESHOLDS: tuple[str, ...] = (
    "reverse_min_identity", "reverse_min_qcov", "reverse_min_scov",
)
B1_REMOVED_THRESHOLD_FIELDS: tuple[str, ...] = (
    B1_REMOVED_FORWARD_THRESHOLDS + B1_REMOVED_REVERSE_THRESHOLDS
)

B1_PARAM_FIELDS: tuple[str, ...] = tuple(
    f.name for f in fields(FamilySearchParams)
    if f.name != "family_name" and f.name not in B1_REMOVED_FORWARD_THRESHOLDS)

REVERSE_PARAM_DEFAULTS: dict[str, Any] = {
    "reverse_evalue": 1e-10,
    "reverse_max_target_seqs": 1,
}
REVERSE_PARAM_FIELDS: tuple[str, ...] = tuple(REVERSE_PARAM_DEFAULTS)
REVERSE_INT_FIELDS = {"reverse_max_target_seqs"}
REVERSE_FLOAT_FIELDS = {"reverse_evalue"}
B1_CANDIDATE_STRATEGY_FAMILY = "family_candidate"
B1_CANDIDATE_STRATEGY_STRICT = "one_to_one_rbh_only"
B1_CANDIDATE_STRATEGY_LEGACY_STRICT = "strict_rbh_only"
B1_CANDIDATE_STRATEGY_DEFAULT = B1_CANDIDATE_STRATEGY_FAMILY
B1_CANDIDATE_STRATEGY_OPTIONS: tuple[tuple[str, str], ...] = (
    (B1_CANDIDATE_STRATEGY_FAMILY,
     "Family Candidate (Strict RBH + Non-RBH Family)"),
    (B1_CANDIDATE_STRATEGY_STRICT, "Strict RBH only"),
)
_B1_CANDIDATE_STATUSES_BY_STRATEGY: dict[str, frozenset[str]] = {
    B1_CANDIDATE_STRATEGY_FAMILY: frozenset({RBH_STRICT, RBH_NON_FAMILY_MEMBER}),
    B1_CANDIDATE_STRATEGY_STRICT: frozenset({RBH_STRICT}),
}
_B1_CANDIDATE_STRATEGY_LABELS: dict[str, str] = dict(B1_CANDIDATE_STRATEGY_OPTIONS)
CONFIG_PATH_KEYS: tuple[str, ...] = ("reference_proteome",)
CONFIG_TEXT_KEYS: tuple[str, ...] = ("reference_proteome_label",)
_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")

B1_REPORT_FILES: tuple[str, ...] = (
    "family_presence_matrix.tsv", "family_gene_matrix.tsv",
    "genome_statistics.tsv", "project_family_report.json",
    "project_family_report.html",
    "strict_rbh_presence_matrix.tsv", "candidate_presence_matrix.tsv",
)
B1_MATRIX_STRICT_NAME = "strict_rbh_presence_matrix.tsv"
B1_MATRIX_CANDIDATE_NAME = "candidate_presence_matrix.tsv"
MATRIX_METADATA_NAME = "matrix_metadata.json"
B1_CONFIG_VERSION = 2
B1_TASK_SCHEMA_VERSION = 1
B1_TASK_STATUSES = (
    "pending", "running", "success", "cached", "failed", "cancelled",
)
B1_TASK_FILE = "b1_tasks.json"
B1_CACHE_SCHEMA_VERSION = 1
B1_CACHE_ROOT = Path("cache") / "b1"
B1_CACHE_METADATA = "cache_metadata.json"
B1_CACHE_COMPLETION = "completion.json"
B1_CACHE_RESULTS = "results"
B1_TASK_CACHE_FILES = (
    "sequence_hits.tsv", "family_summary.tsv", "annotated_results.tsv",
    "run_metadata.json", "family_members.tsv", "family_members.fasta",
    "family_report.json", "family_report.html",
)
B1_FAMILY_RESULT_FILES = (
    "family_members.tsv", "family_members.fasta",
    "family_summary.tsv", "family_report.json", "family_report.html",
)
FAMILY_FASTA_SUFFIXES: tuple[str, ...] = (".fa", ".fasta", ".faa", ".pep")
B1_PROTEIN_STATISTICS_FILE = "b1_protein_statistics.tsv"
B1_PROTEIN_FILTER_STATS_FILE = "b1_protein_filter_statistics.tsv"
PROTEIN_FILTERED_FASTA_SUFFIX = ".b1_proteins.filtered.fasta"
PROTEIN_STATS_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Protein_Count", "Mean_Length", "Median_Length",
    "Min_Length", "Max_Length", "Total_AA", "Status",
)
PROTEIN_FILTER_STATS_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Original_Count", "Retained_Count", "Removed_Count",
    "Retained_Percentage", "Min_Length", "Max_Length", "Status",
)
STATUS_PROTEIN_OK = "OK"
STATUS_PROTEIN_EMPTY = "Empty"
STATUS_PROTEIN_NOT_AVAILABLE = "Not Available"
STATUS_PROTEIN_INVALID = "Invalid Sequence"
STATUS_PROTEIN_FILTER_NO_FASTA = "Not Available"

# ---- B1/B2 统一 Protein QC 命名（Phase 4.3.2）---------------------------
#: GUI 统一视图里 method 的取值是 "b1" / "b2"（services_project_results.py:54）。
#: 历史 Run 的 config_snapshot["method"] 可能是空串 / sequence / pfam 等，
#: 这里集中归一化，未知 method 必须报错，不静默套用 B1。
_METHOD_ALIASES: dict[str, str] = {
    "b1": "b1", "": "b1", "sequence": "b1", "family-sequence": "b1",
    "b2": "b2", "pfam": "b2", "family-pfam": "b2",
}
_PROTEIN_NAMES: dict[str, dict[str, str]] = {
    "b1": {
        "fasta_suffix": ".b1_proteins.fasta",
        "filtered_suffix": ".b1_proteins.filtered.fasta",
        "stats_file": "b1_protein_statistics.tsv",
        "filter_stats_file": "b1_protein_filter_statistics.tsv",
    },
    "b2": {
        "fasta_suffix": ".b2_proteins.fasta",
        "filtered_suffix": ".b2_proteins.filtered.fasta",
        "stats_file": "b2_protein_statistics.tsv",
        "filter_stats_file": "b2_protein_filter_statistics.tsv",
    },
}


def normalize_protein_method(method: str | None) -> str:
    """把 Run 的 method 归一化为 'b1' / 'b2'；未知值抛 PanVariomeError。"""
    key = str(method or "").strip().lower().replace("_", "-")
    if key not in _METHOD_ALIASES:
        raise PanVariomeError(
            f"未知蛋白质统计方法：{method!r}（仅支持 b1 / b2）")
    return _METHOD_ALIASES[key]


def get_protein_fasta_suffix(method: str | None) -> str:
    """当前方法的最终蛋白 FASTA 后缀（B1/B2 对称）。"""
    return _PROTEIN_NAMES[normalize_protein_method(method)]["fasta_suffix"]


def get_protein_output_names(method: str | None) -> dict[str, str]:
    """当前方法的过滤 FASTA 后缀与统计 TSV 文件名。"""
    return dict(_PROTEIN_NAMES[normalize_protein_method(method)])


def unique_protein_lengths(fasta: Any) -> list[int]:
    """按 Protein_ID 去重后返回完整蛋白长度（保留首次出现顺序）。

    `read_fasta` 保留重复 ID（Fasta.ids/seqs 平行列表）。长度统计必须以
    唯一 Protein_ID 为单位，避免同一蛋白被重复计数；长度口径沿用既有
    `len(str(seq).strip())`，不按 HMM domain 坐标推算。
    """
    seen: set[str] = set()
    lengths: list[int] = []
    for ident, seq in getattr(fasta, "items", lambda: [])():
        key = str(ident).strip()
        if not key or key in seen:
            continue
        text = str(seq).strip()
        if not text:
            continue
        seen.add(key)
        lengths.append(len(text))
    return lengths

#: Phase 4.3：项目级 B1 结果的 RBH 分类过滤。只做显示层过滤，不重算、不改原始 TSV。
RBH_FILTER_ALL = "All"
RBH_FILTER_STRICT = "Strict RBH"
RBH_FILTER_CANDIDATE = "Family Candidate"
RBH_FILTER_NON_FAMILY = "Non-family"
RBH_FILTER_UNRESOLVED = "Reverse Unresolved"
RBH_FILTER_LOW_QUALITY = "Reverse Low Quality"
RBH_FILTER_FORWARD_ONLY = "Forward Only"
RBH_FILTER_LABELS: tuple[str, ...] = (
    RBH_FILTER_ALL,
    RBH_FILTER_STRICT,
    RBH_FILTER_CANDIDATE,
    RBH_FILTER_NON_FAMILY,
    RBH_FILTER_UNRESOLVED,
    RBH_FILTER_LOW_QUALITY,
    RBH_FILTER_FORWARD_ONLY,
)
RBH_FILTER_STATUSES: dict[str, frozenset[str]] = {
    RBH_FILTER_STRICT: frozenset({RBH_STRICT}),
    RBH_FILTER_CANDIDATE: frozenset({RBH_STRICT, RBH_NON_FAMILY_MEMBER}),
    RBH_FILTER_NON_FAMILY: frozenset({RBH_NON_FAMILY}),
    RBH_FILTER_UNRESOLVED: frozenset({RBH_UNRESOLVED}),
    RBH_FILTER_LOW_QUALITY: frozenset({RBH_LOW_QUALITY}),
    RBH_FILTER_FORWARD_ONLY: frozenset({RBH_FORWARD_ONLY}),
}
RBH_COLUMN = "RBH_Status"


def has_rbh_column(rows: Sequence[Mapping[str, Any]]) -> bool:
    """结果是否带 RBH_Status 列；旧结果缺列时只应提供 All。"""
    return any(RBH_COLUMN in row for row in rows)


def filter_rows_by_rbh(
    rows: Sequence[Mapping[str, Any]], category: str,
) -> list[dict[str, Any]]:
    """按 RBH 分类过滤 B1 明细行；纯函数，不修改入参。

    * All（含未知类别）原样返回，兼容没有 RBH_Status 列的旧结果。
    * Family Candidate = Strict_RBH + Non_RBH_Family。
    * 缺列或状态值为空的行在任何具体分类下都不命中。
    """
    if category == RBH_FILTER_ALL or category not in RBH_FILTER_STATUSES:
        return [dict(row) for row in rows]
    allowed = RBH_FILTER_STATUSES[category]
    return [dict(row) for row in rows
            if str(row.get(RBH_COLUMN, "") or "").strip() in allowed]

STATUS_NOT_RUN = "not_run"
STATUS_QUEUED = "queued"
STATUS_RUNNING = "running"
STATUS_COMPLETED = "completed"
STATUS_FAILED = "failed"
STATUS_CANCELLED = "cancelled"
STATUS_PARTIAL = "partial"

_RUN_STATE_MAP = {
    "pending": STATUS_QUEUED,
    "preparing": STATUS_QUEUED,
    "prepared": STATUS_QUEUED,
    "ready": STATUS_QUEUED,
    "running": STATUS_RUNNING,
    "succeeded": STATUS_COMPLETED,
    "failed": STATUS_FAILED,
    "cancelled": STATUS_CANCELLED,
    "partial": STATUS_PARTIAL,
}


def _root(root: str | Path) -> Path:
    return Path(root).expanduser().resolve()


def _state(status: str) -> str:
    return _RUN_STATE_MAP.get(str(status or ""), STATUS_NOT_RUN)


def _default_params() -> dict[str, Any]:
    values = FamilySearchParams()
    return {name: getattr(values, name) for name in B1_PARAM_FIELDS}


def normalize_b1_candidate_strategy(value: Any) -> str:
    """校验并归一化 B1 最终候选策略；空值回默认，非法值抛错。"""
    key = str(value or "").strip().lower()
    if not key:
        return B1_CANDIDATE_STRATEGY_DEFAULT
    if key == B1_CANDIDATE_STRATEGY_LEGACY_STRICT:
        key = B1_CANDIDATE_STRATEGY_STRICT
    if key not in _B1_CANDIDATE_STATUSES_BY_STRATEGY:
        allowed = ", ".join(key for key, _label in B1_CANDIDATE_STRATEGY_OPTIONS)
        raise PanVariomeError(
            f"未知的 B1 候选策略：{value!r}（可用：{allowed}）")
    return key


def b1_candidate_strategy_from_mapping(raw: Mapping[str, Any] | None) -> str:
    """从旧配置/旧 Run 读取策略；缺失或非法值回默认，保持历史口径。"""
    if not isinstance(raw, Mapping):
        return B1_CANDIDATE_STRATEGY_DEFAULT
    value = raw.get("candidate_strategy")
    if value in (None, ""):
        value = raw.get("strategy")
    try:
        return normalize_b1_candidate_strategy(value)
    except PanVariomeError:
        return B1_CANDIDATE_STRATEGY_DEFAULT


def candidate_statuses_for_strategy(strategy: Any) -> frozenset[str]:
    """返回某策略下最终候选集允许的 RBH_Status 集合。"""
    key = b1_candidate_strategy_from_mapping({"candidate_strategy": strategy})
    return _B1_CANDIDATE_STATUSES_BY_STRATEGY[key]


def b1_candidate_strategy_label(strategy: Any) -> str:
    """返回策略的展示名称。"""
    key = b1_candidate_strategy_from_mapping({"candidate_strategy": strategy})
    return _B1_CANDIDATE_STRATEGY_LABELS[key]


def b1_candidate_strategy_from_payload(payload: Mapping[str, Any] | None) -> str:
    """从 Run payload 的 params_snapshot 解析策略；旧 Run 回默认。"""
    if not isinstance(payload, Mapping):
        return B1_CANDIDATE_STRATEGY_DEFAULT
    snapshot = payload.get("params_snapshot")
    if isinstance(snapshot, Mapping):
        if snapshot.get("candidate_strategy") not in (None, ""):
            return b1_candidate_strategy_from_mapping(snapshot)
        forward = snapshot.get("forward_params")
        if isinstance(forward, Mapping) and forward.get("candidate_strategy") not in (None, ""):
            return b1_candidate_strategy_from_mapping(forward)
    if payload.get("candidate_strategy") not in (None, ""):
        return b1_candidate_strategy_from_mapping(payload)
    return B1_CANDIDATE_STRATEGY_DEFAULT


def _clean_params(params: Mapping[str, Any] | None) -> dict[str, Any]:
    out = _default_params()
    for key in B1_PARAM_FIELDS:
        if params is not None and key in params and params[key] not in (None, ""):
            out[key] = params[key]
    return out


def _clean_reverse_params(params: Mapping[str, Any] | None) -> dict[str, Any]:
    out = dict(REVERSE_PARAM_DEFAULTS)
    for key in REVERSE_PARAM_FIELDS:
        if params is not None and key in params and params[key] not in (None, ""):
            raw = params[key]
            try:
                out[key] = int(raw) if key in REVERSE_INT_FIELDS else float(raw)
            except (TypeError, ValueError):
                continue
    return out


def validate_b1_forward_params(params: Mapping[str, Any] | None) -> dict[str, Any]:
    """校验并规范化 B1 第一轮（正向）参数。

    规则：E-value 有限且 > 0；max_target_seqs 为正整数；Identity / Query
    Coverage / Subject Coverage 在 0–100（0 表示关闭该条件）；max_hsps /
    threads / min_ref_seqs 为正整数。非法值抛 PanVariomeError。
    """
    out = _clean_params(params)
    try:
        evalue = float(out["evalue"])
    except (TypeError, ValueError) as exc:
        raise PanVariomeError(f"B1 E-value 必须是数字：{out['evalue']!r}") from exc
    if not math.isfinite(evalue) or evalue <= 0:
        raise PanVariomeError("B1 E-value 必须大于 0")
    out["evalue"] = evalue
    try:
        retained = int(out["max_target_seqs"])
    except (TypeError, ValueError) as exc:
        raise PanVariomeError(
            f"B1 保留的结果条目数必须是正整数：{out['max_target_seqs']!r}") from exc
    if retained < 1:
        raise PanVariomeError("B1 保留的结果条目数必须 >= 1")
    out["max_target_seqs"] = retained
    for key, label in (
        ("min_identity", "Identity (%)"),
        ("min_qcov", "Query Coverage (%)"),
        ("min_scov", "Subject Coverage (%)"),
    ):
        try:
            value = float(out[key])
        except (TypeError, ValueError) as exc:
            raise PanVariomeError(f"B1 {label} 必须是数字：{out[key]!r}") from exc
        if not math.isfinite(value) or value < 0 or value > 100:
            raise PanVariomeError(f"B1 {label} 必须在 0–100 之间")
        out[key] = value
    for key, label in (
        ("max_hsps", "max_hsps"),
        ("threads", "threads"),
        ("min_ref_seqs", "min_ref_seqs"),
    ):
        try:
            value = int(out[key])
        except (TypeError, ValueError) as exc:
            raise PanVariomeError(f"B1 {label} 必须是正整数：{out[key]!r}") from exc
        if value < 1:
            raise PanVariomeError(f"B1 {label} 必须 >= 1")
        out[key] = value
    return out


def _sha256_file(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _inspect_fasta(path: Path, label: str) -> dict[str, Any]:
    """流式检查蛋白 FASTA：重复 ID、空序列、非法字符，并返回 ID 列表。"""
    result: dict[str, Any] = {
        "path": str(path), "exists": path.is_file(), "ids": [],
        "errors": [], "warnings": [],
    }
    if not path.is_file():
        result["errors"].append(f"{label} 不存在：{path}")
        return result
    if path.stat().st_size == 0:
        result["errors"].append(f"{label} 是空文件：{path}")
        return result

    seen: set[str] = set()
    current = ""
    length = 0
    invalid: set[str] = set()

    def flush() -> None:
        nonlocal current, length, invalid
        if not current:
            return
        if length == 0:
            result["errors"].append(f"{label} 中 {current} 的序列为空")
        if invalid:
            preview = "".join(sorted(invalid)[:12])
            result["errors"].append(
                f"{label} 中 {current} 含非法氨基酸字符：{preview}")
        current, length, invalid = "", 0, set()

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                ident = header_id(line)
                if not ident:
                    result["errors"].append(f"{label} 第 {lineno} 行 header 没有蛋白 ID")
                    continue
                if ident in seen:
                    result["errors"].append(f"{label} 存在重复蛋白 ID：{ident}")
                    continue
                seen.add(ident)
                result["ids"].append(ident)
                current = ident
                continue
            if not current:
                result["errors"].append(f"{label} 第 {lineno} 行在 header 之前出现序列")
                continue
            seq = "".join(line.split()).upper()
            length += len(seq)
            invalid.update(set(seq) - _AMINO_ACIDS)
    flush()
    result["n_records"] = len(result["ids"])
    return result


def validate_b1_inputs(
    reference_proteome: str | Path,
    family_fasta: str | Path,
    *,
    reference_species_name: str = "",
    family_label: str = "",
) -> dict[str, Any]:
    """同时验证 Reference Proteome 与 Family Reference，并检查 ID 子集关系。"""
    proteome = Path(reference_proteome).expanduser().resolve() if str(reference_proteome or "").strip() else Path()
    family = Path(family_fasta).expanduser().resolve() if str(family_fasta or "").strip() else Path()
    ref_name = str(reference_species_name or "").strip() or (proteome.stem if proteome.name else "")
    fam_name = str(family_label or "").strip() or (family.stem if family.name else "")

    p_info = _inspect_fasta(proteome, "Reference Proteome FASTA")
    f_info = _inspect_fasta(family, "Family Reference FASTA")
    errors = [str(x) for x in p_info["errors"] + f_info["errors"]]
    warnings = [str(x) for x in p_info["warnings"] + f_info["warnings"]]

    proteome_ids = list(dict.fromkeys(p_info["ids"]))
    family_ids = list(dict.fromkeys(f_info["ids"]))
    proteome_set = set(proteome_ids)
    unmatched = [i for i in family_ids if i not in proteome_set]
    matched = [i for i in family_ids if i in proteome_set]
    for ident in unmatched:
        errors.append(f"Family Reference 蛋白 ID 无法映射到 Reference Proteome：{ident}")
    if not proteome_ids:
        errors.append("Reference Proteome FASTA 没有可用蛋白 ID")
    if not family_ids:
        errors.append("Family Reference FASTA 没有可用蛋白 ID")

    mapping = {ident: ident for ident in matched}
    mapping_sha = sha256("\n".join(matched).encode("utf-8")).hexdigest()
    return {
        "ok": not errors,
        "errors": errors,
        "warnings": warnings,
        "reference_proteome": {
            "path": str(proteome), "exists": proteome.is_file(),
            "name": ref_name, "n_records": int(p_info.get("n_records", 0)),
            "sha256": _sha256_file(proteome) if proteome.is_file() else "",
        },
        "family_reference": {
            "path": str(family), "exists": family.is_file(),
            "name": fam_name, "n_records": int(f_info.get("n_records", 0)),
            "sha256": _sha256_file(family) if family.is_file() else "",
        },
        "n_reference_proteins": int(p_info.get("n_records", 0)),
        "n_family_proteins": int(f_info.get("n_records", 0)),
        "n_matched": len(matched),
        "n_unmatched": len(unmatched),
        "unmatched_ids": unmatched,
        "mapping_status": "ok" if not unmatched and not errors else "failed",
        "family_to_proteome_mapping": mapping,
        "mapping_sha256": mapping_sha,
    }


def _family_name(item: Mapping[str, Any], path: Path) -> str:
    raw = item.get("family_name", item.get("label", ""))
    return str(raw or "").strip() or (path.stem if path.name else "")


def _family_path(item: Mapping[str, Any]) -> str:
    return str(item.get("reference_fasta", item.get("path", "")) or "").strip()


def validate_b1_families(
    families: Sequence[Mapping[str, Any]],
    reference_proteome: str | Path = "",
    *,
    reference_species_name: str = "",
) -> dict[str, Any]:
    """逐个校验多个 Family 参考 FASTA，并逐一检查 Reference Proteome 覆盖。

    每个 Family 的错误都带 Family 名称和文件路径，不把多个 Family 的 ID
    混在一起后丢失归属。
    """
    entries = list(families or ())
    proteome = (Path(reference_proteome).expanduser().resolve()
                if str(reference_proteome or "").strip() else Path())
    seen_names: dict[str, str] = {}
    seen_paths: dict[str, str] = {}
    rows: list[dict[str, Any]] = []
    all_errors: list[str] = []
    all_warnings: list[str] = []

    for index, item in enumerate(entries, 1):
        path = Path(_family_path(item)).expanduser()
        if str(path) not in ("", "."):
            path = path.resolve()
        name = _family_name(item, path)
        errors: list[str] = []
        warnings: list[str] = []

        if not name:
            errors.append("Family Name 不能为空")
        else:
            key = name.casefold()
            if key in seen_names:
                errors.append(f"Family Name 重复：{name}；已存在 {seen_names[key]}")
            else:
                seen_names[key] = str(path)
        if not str(path) or str(path) == ".":
            errors.append("缺少 Family Reference FASTA 路径")
        else:
            if path.suffix.lower() not in FAMILY_FASTA_SUFFIXES:
                errors.append(
                    f"不支持的 Family Reference 扩展名：{path.suffix or '(无)'}；"
                    f"允许：{', '.join(FAMILY_FASTA_SUFFIXES)}")
            key_path = str(path).casefold()
            if key_path in seen_paths:
                errors.append(f"同一个 Family Reference 文件被重复添加：{path}")
            else:
                seen_paths[key_path] = name

        checked = validate_b1_reference(path, label=name) if str(path) and str(path) != "." else {
            "ok": False, "path": "", "exists": False, "family_label": name,
            "n_records": 0, "errors": ["缺少 Family Reference FASTA 路径"],
            "warnings": [], "validation": {},
        }
        errors.extend(str(x) for x in checked.get("errors", []))
        warnings.extend(str(x) for x in checked.get("warnings", []))
        n_proteome = 0
        n_matched = 0
        n_unmatched = 0
        mapping_status = "not_checked"
        if proteome.name and str(path) and str(path) != ".":
            pair = validate_b1_inputs(
                proteome, path, reference_species_name=reference_species_name,
                family_label=name)
            n_proteome = int(pair.get("n_reference_proteins", 0))
            n_matched = int(pair.get("n_matched", 0))
            n_unmatched = int(pair.get("n_unmatched", 0))
            mapping_status = str(pair.get("mapping_status", "failed"))
            errors.extend(
                f"Family {name}（{path.name}）：{msg}" for msg in pair.get("errors", []))
        elif not proteome.name:
            mapping_status = "no_reference_proteome"
            warnings.append("未提供 Reference Proteome，暂不能检查家族 ID 覆盖")

        errors = list(dict.fromkeys(errors))
        warnings = list(dict.fromkeys(warnings))
        status = "valid" if not errors else "invalid"
        if errors:
            all_errors.extend(
                e if e.startswith("Family ") else f"Family {name or index}（{path.name}）：{e}"
                for e in errors)
        all_warnings.extend(warnings)
        rows.append({
            "family_id": name or f"family_{index}",
            "family_name": name,
            "reference_fasta": str(path) if str(path) != "." else "",
            "n_records": int(checked.get("n_records", 0)),
            "validation_status": status,
            "errors": errors,
            "warnings": warnings,
            "n_reference_proteins": n_proteome,
            "n_matched": n_matched,
            "n_unmatched": n_unmatched,
            "mapping_status": mapping_status,
            "sha256": _sha256_file(path) if str(path) and path.is_file() else "",
        })

    return {
        "ok": bool(rows) and not all_errors,
        "families": rows,
        "errors": list(dict.fromkeys(all_errors)),
        "warnings": list(dict.fromkeys(all_warnings)),
        "n_families": len(rows),
        "reference_proteome": {
            "path": str(proteome) if proteome.name else "",
            "exists": proteome.is_file(),
            "name": str(reference_species_name or "").strip()
            or (proteome.stem if proteome.name else ""),
        },
    }


def ensure_b1_ready(root: str | Path) -> dict[str, Any]:
    """旧项目可以打开，但不能在缺少 Reference Proteome 时运行新版 B1。"""
    config = b1_config(root)
    path = str(config.get("reference_proteome") or "")
    if not path:
        raise PanVariomeError("缺少 Reference Proteome FASTA，请先在 B1 配置中补充并保存")
    candidate = Path(path).expanduser().resolve()
    if not candidate.is_file():
        raise PanVariomeError(f"Reference Proteome FASTA 不存在：{candidate}")
    rows = list(config.get("families") or ())
    if not rows:
        raise PanVariomeError("缺少 Family Reference FASTA，请先添加并保存")
    checked = validate_b1_families(
        rows, candidate,
        reference_species_name=str(config.get("reference_proteome_label") or ""))
    if not checked["ok"]:
        raise PanVariomeError(
            "Family Reference 校验失败：" + "; ".join(checked["errors"][:12]))
    return config


def _row_count_uncached(path: Path) -> int | None:
    if not path.is_file():
        return None
    try:
        if path.stat().st_size == 0:
            return None
        with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            count = 0
            first = True
            for line in fh:
                if first:
                    first = False
                    continue
                if line.strip():
                    count += 1
            return max(int(count), 0)
    except Exception:  # noqa: BLE001 - 统计失败不应阻断状态读取
        return None


def _row_count(path: Path) -> int | None:
    return cached(
        "b1.row_count", str(path), file_signature(path),
        lambda: _row_count_uncached(path), max_entries=512,
    )


def _project(root: str | Path):
    return sp._project(root)


def validate_b1_reference(reference_fasta: str | Path, *,
                          label: str = "") -> dict[str, Any]:
    """复用 Phase 2 validate_reference 检查参考蛋白 FASTA（按 stat 缓存）。"""
    path = Path(reference_fasta).expanduser().resolve()
    family_label = label.strip() or path.stem
    signature = (file_signature(path), family_label)

    def build() -> dict[str, Any]:
        count, validation = validate_reference(path, label=family_label, min_records=1)
        errors = [str(i.message) for i in validation.issues if i.level == "error"]
        warnings = [str(i.message) for i in validation.issues if i.level == "warn"]
        if path.suffix.lower() not in FAMILY_FASTA_SUFFIXES:
            errors.append(
                f"不支持的 Family Reference 扩展名：{path.suffix or '(无)'}；"
                f"允许：{', '.join(FAMILY_FASTA_SUFFIXES)}")
        if int(count) == 1:
            warnings.append(
                f"{family_label} 只有 1 条参考蛋白；单条序列的家族含义有限，请确认")
        return {
            "ok": bool(validation.ok) and not errors,
            "path": str(path),
            "exists": path.is_file(),
            "family_label": family_label,
            "n_records": int(count),
            "validation": validation.to_dict(),
            "errors": errors,
            "warnings": warnings,
        }

    return cached(
        "b1.reference_validation",
        (str(path), family_label), signature, build, max_entries=128,
    )


def _families_from_project(project: Any) -> list[dict[str, Any]]:
    """读取 families 数组；旧项目回退为 ReferenceDataset 的单条记录。"""
    raw = dict(project.analysis_config.params or {})
    stored = raw.get("families")
    families: list[dict[str, Any]] = []
    if isinstance(stored, list):
        for item in stored:
            if not isinstance(item, Mapping):
                continue
            path = _family_path(item)
            if not path:
                continue
            families.append({
                "family_id": str(item.get("family_id") or Path(path).stem),
                "family_name": _family_name(item, Path(path)),
                "reference_fasta": path,
                "validation_status": str(item.get("validation_status") or ""),
            })
    if families:
        return families

    ref = project.reference_dataset
    files = list(getattr(ref, "files", []) or [])
    labels = list(getattr(ref, "labels", []) or [])
    for i, path in enumerate(files):
        name = str(labels[i]) if i < len(labels) else Path(str(path)).stem
        families.append({
            "family_id": name,
            "family_name": name,
            "reference_fasta": str(path),
            "validation_status": "",
        })
    return families


def b1_config(root: str | Path) -> dict[str, Any]:
    """从项目已有字段读取 B1 配置；旧单 Family 自动转换为 families[1]。"""
    project, paths = _project(root)
    raw = dict(project.analysis_config.params or {})
    families = _families_from_project(project)
    first_checked: dict[str, Any] | None = None
    for row_index, row in enumerate(families):
        path = str(row.get("reference_fasta") or "")
        checked = validate_b1_reference(path, label=str(row.get("family_name") or "")) \
            if path else None
        if checked is not None:
            row["n_records"] = int(checked.get("n_records", 0))
            row["validation_status"] = "valid" if checked.get("ok") else "invalid"
            row["errors"] = list(checked.get("errors", []))
            row["warnings"] = list(checked.get("warnings", []))
            if row_index == 0:
                first_checked = checked
        else:
            row["n_records"] = 0
            row["validation_status"] = "invalid"
            row["errors"] = ["缺少 Family Reference FASTA 路径"]
            row["warnings"] = []

    first = families[0] if families else {
        "family_id": "", "family_name": "", "reference_fasta": "",
        "n_records": 0, "validation_status": "", "errors": [], "warnings": [],
    }
    reference_path = str(first.get("reference_fasta") or "")
    family_label = str(first.get("family_name") or "")
    validation = first_checked if reference_path else None
    params = _clean_params(raw)
    params.update(_clean_reverse_params(raw))
    reference_proteome = str(raw.get("reference_proteome") or "")
    reference_proteome_label = str(raw.get("reference_proteome_label") or "")
    params.update({
        "reference_proteome": reference_proteome,
        "reference_proteome_label": reference_proteome_label,
    })
    candidate_strategy = b1_candidate_strategy_from_mapping(raw)
    return {
        "ok": True,
        "config_version": int(raw.get("b1_config_version") or 1),
        "kind": project.reference_dataset.kind,
        "reference_path": reference_path,
        "family_label": family_label,
        "families": families,
        "n_families": len(families),
        "reference_proteome": reference_proteome,
        "reference_proteome_label": reference_proteome_label,
        "has_reference_proteome": bool(reference_proteome),
        "candidate_strategy": candidate_strategy,
        "candidate_strategy_label": b1_candidate_strategy_label(candidate_strategy),
        "params": params,
        "reverse_params": _clean_reverse_params(raw),
        "validation": validation,
        "reference_dir": str(paths.reference_dir),
    }


def save_b1_config(
    root: str | Path,
    reference_fasta: str | Path,
    *,
    family_label: str = "",
    families: Sequence[Mapping[str, Any]] | None = None,
    params: Mapping[str, Any] | None = None,
    reference_proteome: str | Path = "",
    reference_proteome_label: str = "",
    reverse_params: Mapping[str, Any] | None = None,
    candidate_strategy: str | None = None,
) -> dict[str, Any]:
    """保存多个 Family FASTA、Reference Proteome、正反向参数与候选策略。"""
    rp_name = str(reference_proteome_label or "").strip()
    family_items: list[dict[str, Any]] = list(families or ())
    if not family_items:
        family_items = [{
            "family_name": family_label or Path(str(reference_fasta)).stem,
            "reference_fasta": str(reference_fasta or ""),
        }]
    checked = validate_b1_families(
        family_items, reference_proteome, reference_species_name=rp_name)
    if not checked["ok"]:
        raise PanVariomeError(
            "Family Reference 校验失败：" + "; ".join(checked["errors"][:12]))

    rp_path = ""
    rp_name = str(checked["reference_proteome"].get("name") or rp_name)
    if str(reference_proteome or "").strip():
        rp_path = str(checked["reference_proteome"].get("path") or "")

    project, _paths = _project(root)
    existing_raw = dict(project.analysis_config.params or {})
    if candidate_strategy is None:
        strategy = b1_candidate_strategy_from_mapping(existing_raw)
    else:
        strategy = normalize_b1_candidate_strategy(candidate_strategy)
    rows = list(checked["families"])
    project.reference_dataset = ReferenceDataset(
        kind="family_sequence",
        files=[str(row["reference_fasta"]) for row in rows],
        labels=[str(row["family_name"]) for row in rows],
    )
    stored = validate_b1_forward_params(params)
    stored.update(_clean_reverse_params(reverse_params if reverse_params is not None else params))
    stored.update({
        "reference_proteome": rp_path,
        "reference_proteome_label": rp_name,
        "candidate_strategy": strategy,
        "b1_config_version": B1_CONFIG_VERSION,
        "families": [{
            "family_id": row["family_id"],
            "family_name": row["family_name"],
            "reference_fasta": row["reference_fasta"],
            "validation_status": row["validation_status"],
            "n_records": row["n_records"],
            "sha256": row["sha256"],
            "errors": list(row.get("errors") or ()),
            "warnings": list(row.get("warnings") or ()),
        } for row in rows],
    })
    project.analysis_config.mode = "family"
    project.analysis_config.method = "sequence"
    for key in B1_REMOVED_THRESHOLD_FIELDS:
        project.analysis_config.params.pop(key, None)
    project.analysis_config.params.update(stored)
    sp.save_project(root, project)
    return {"ok": True, **b1_config(root)}


def prepared_genomes(root: str | Path) -> list[dict[str, Any]]:
    """只有 preparation 完成的 Genome 才能参与 B1。"""
    snapshot = sp.project_snapshot(root)
    return [row for row in snapshot["genomes"]
            if str(row.get("preparation")) == sp.STATUS_PREPARED]


def _is_b1_run(run: Any) -> bool:
    snapshot = dict(getattr(run, "config_snapshot", {}) or {})
    mode = str(getattr(run, "analysis_mode", "") or snapshot.get("mode") or "")
    method = str(snapshot.get("method") or "")
    return mode == "family" and method in ("", "sequence")


def b1_history(root: str | Path) -> list[dict[str, Any]]:
    """从 project.json 与 status.json 语义读取历史 B1 run；不虚构结果。"""
    project, paths = _project(root)
    runs: list[dict[str, Any]] = []
    for run in project.project_runs:
        if not _is_b1_run(run):
            continue
        genomes: list[dict[str, Any]] = []
        for gid, gr in run.genome_runs.items():
            results_dir = paths.run_genome_results(run.run_id, gid)
            result_files = {name: str(results_dir / name)
                            for name in B1_RESULT_FILES if (results_dir / name).is_file()}
            hits = _row_count(results_dir / "sequence_hits.tsv")
            genomes.append({
                "genome_id": gid,
                "status": str(gr.status or ""),
                "display_status": _state(gr.status),
                "current_stage": str(gr.current_stage or ""),
                "error": str(gr.error_message or ""),
                "n_hits": hits,
                "results_available": len(result_files) == len(B1_RESULT_FILES),
                "result_files": result_files,
                "output_dir": str(results_dir),
            })
        summary_dir = paths.project_summary(run.run_id)
        reports = {name: str(summary_dir / name)
                   for name in B1_REPORT_FILES if (summary_dir / name).is_file()}
        runs.append({
            "run_id": str(run.run_id),
            "status": str(run.status or ""),
            "display_status": _state(run.status),
            "created_at": str(run.created_at or ""),
            "completed_at": str(run.completed_at or ""),
            "genomes": genomes,
            "reports": reports,
        })
    return runs


def _summarise_run(root: str | Path, run_id: str, *,
                   errors: Mapping[str, str] | None = None) -> dict[str, Any]:
    history = b1_history(root)
    selected = next((r for r in history if r["run_id"] == run_id), None)
    if selected is None:
        selected = {
            "run_id": run_id,
            "status": "pending",
            "display_status": STATUS_QUEUED,
            "created_at": "",
            "completed_at": "",
            "genomes": [],
            "reports": {},
        }
    if errors:
        by_gid = {row["genome_id"]: row for row in selected["genomes"]}
        for gid, message in errors.items():
            row = by_gid.setdefault(gid, {
                "genome_id": gid, "status": "failed",
                "display_status": STATUS_FAILED, "current_stage": "",
                "error": "", "n_hits": None, "results_available": False,
                "result_files": {}, "output_dir": "",
            })
            row["display_status"] = STATUS_FAILED
            row["error"] = str(message)
    return {
        "ok": bool(selected["status"] in ("succeeded", "partial")),
        "run_id": run_id,
        "status": selected["status"],
        "display_status": selected["display_status"],
        "history": history,
        "selected": selected,
    }


# ---- B1 Family × Genome 批次任务模型与调度 ------------------------------

def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    except OSError as exc:
        tmp.unlink(missing_ok=True)
        raise PanVariomeError(f"写入批次任务文件失败：{path}；{exc}") from exc
    return path


@dataclass(slots=True)
class B1Task:
    """B1 的唯一标准任务模型：一个 Task = 一个 Family × Genome。

    单家族分析就是一个 Task，多家族分析就是多个 Task。两种 GUI 入口最终都
    产出并消费这个结构，差别只在编排层，不在数据模型。
    """

    task_id: str
    run_id: str
    family_id: str
    family_name: str
    reference_fasta: str
    genome_id: str
    target_proteome: str
    status: str = "pending"
    started_at: str | None = None
    finished_at: str | None = None
    error: str | None = None
    result_dir: str | None = None
    log_path: str | None = None
    cache_fingerprint: str | None = None
    cache_reason: str | None = None
    # 缓存状态与科学计算状态分开记录（Phase 4）：
    #   None = 未尝试发布（旧记录/不适用），True = 已发布或命中，False = 发布失败
    cache_published: bool | None = None
    cache_warning: str | None = None
    # 统一模型新增字段；给默认值，旧 b1_tasks.json 不带这两列也能直接读。
    project_id: str = ""
    params: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "B1Task":
        """从 `b1_tasks.json` 的一行还原任务。

        兼容口径与 Phase 1 之前一致，只补两处：
        * 缺失的**可选**字段走 dataclass 默认值（新增字段因此自动拿到默认值）；
        * 缺失的**必填**字段仍补 `None`，不为一个缺字段的旧文件抛错。
        未知字段忽略（与本项目其它 JSON 读取一致）。
        """
        payload: dict[str, Any] = {}
        for name, f in cls.__dataclass_fields__.items():
            if name in data:
                payload[name] = data[name]
            elif f.default is MISSING and f.default_factory is MISSING:
                payload[name] = None
        return cls(**payload)


#: 兼容别名：Phase 1 之前的 import 与调用点继续有效。
B1FamilyGenomeTask = B1Task


def b1_task_id(run_id: str, family_id: str, genome_id: str) -> str:
    raw = f"{run_id}|{family_id}|{genome_id}".encode("utf-8")
    return sha256(raw).hexdigest()[:12]


def _batch_root(root: str | Path, batch_run_id: str) -> Path:
    return ProjectPaths(root).run_root(batch_run_id)


def b1_batch_path(root: str | Path, batch_run_id: str) -> Path:
    return _batch_root(root, batch_run_id) / B1_TASK_FILE


def _task_summary(tasks: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    out = {status: 0 for status in B1_TASK_STATUSES}
    out["total"] = len(tasks)
    for row in tasks:
        status = str(row.get("status") or "pending")
        if status in out:
            out[status] += 1
    return out


def _save_batch(root: str | Path, batch_run_id: str,
                payload: dict[str, Any]) -> Path:
    payload["summary"] = _task_summary(list(payload.get("tasks") or ()))
    return _atomic_write_json(b1_batch_path(root, batch_run_id), payload)


#: `b1_tasks.json` 的写入串行化：并发执行时多个任务同时收尾，只能有一个写入者。
_SAVE_LOCK = threading.Lock()
#: 同一 fingerprint 的缓存发布串行化（不同 fingerprint 互不阻塞）。
_FP_LOCKS: dict[str, threading.Lock] = {}
_FP_LOCKS_GUARD = threading.Lock()


def _fingerprint_lock(fingerprint: str) -> threading.Lock:
    with _FP_LOCKS_GUARD:
        lock = _FP_LOCKS.get(fingerprint)
        if lock is None:
            lock = _FP_LOCKS[fingerprint] = threading.Lock()
        return lock


#: `B1Run_*` 的运行级元数据；任务状态仍以 `b1_tasks.json` 为准，这里只是快照。
B1_RUN_INFO_FILE = "run_info.json"
#: B1Run 根目录下的运行级汇总目录（与旧 Run_*/B1Batch_* 同名同结构）。
B1_RUN_SUMMARY_DIR = "project_summary"
B1_RUN_INFO_SCHEMA_VERSION = 1
B1_RUN_STATUS_RUNNING = "running"
B1_RUN_STATUS_COMPLETED = "completed"
B1_RUN_STATUS_COMPLETED_WITH_ERRORS = "completed_with_errors"
B1_RUN_STATUS_CANCELLED = "cancelled"
B1_RUN_STATUS_INCOMPLETE = "incomplete"
B1_RUN_STATUSES = (
    B1_RUN_STATUS_RUNNING, B1_RUN_STATUS_COMPLETED,
    B1_RUN_STATUS_COMPLETED_WITH_ERRORS, B1_RUN_STATUS_CANCELLED,
    B1_RUN_STATUS_INCOMPLETE,
)
_UNFINISHED_TASK_STATUSES = frozenset({"pending", "running"})


def _b1_run_status(tasks: Sequence[Mapping[str, Any]]) -> str:
    """由任务终态推导运行级状态；不建立第二套状态机。

    * 还有 pending/running → `incomplete`（中断或仍在跑，绝不标 completed）
    * 有 cancelled → `cancelled`（用户中止优先于个别失败）
    * 有 failed → `completed_with_errors`
    * 其余（success/cached）→ `completed`
    """
    states = [str(row.get("status") or "pending") for row in tasks]
    if not states:
        return B1_RUN_STATUS_INCOMPLETE
    if any(state in _UNFINISHED_TASK_STATUSES for state in states):
        return B1_RUN_STATUS_INCOMPLETE
    if any(state == "cancelled" for state in states):
        return B1_RUN_STATUS_CANCELLED
    if any(state == "failed" for state in states):
        return B1_RUN_STATUS_COMPLETED_WITH_ERRORS
    return B1_RUN_STATUS_COMPLETED


def _b1_run_info_payload(
    payload: Mapping[str, Any],
    tasks: Sequence[Any],
    *,
    status: str | None = None,
    error: str | None = None,
    report: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """组装运行级元数据快照（纯函数，不写盘）。

    `summary` 直接复用 `_task_summary()`，因此与 `b1_tasks.json` 的统计同源。
    """
    rows = [row.to_dict() if isinstance(row, B1Task) else dict(row) for row in tasks]
    snapshot = dict(payload.get("params_snapshot") or {})
    families = list(snapshot.get("families") or ())
    family_id = ""
    family_label = ""
    if families:
        family_id = str(families[0].get("family_id") or families[0].get("family_name") or "")
        family_label = str(families[0].get("family_name") or family_id)
    if not family_id and rows:
        family_id = str(rows[0].get("family_id") or "")
        family_label = str(rows[0].get("family_name") or family_id)
    return {
        "schema_version": B1_RUN_INFO_SCHEMA_VERSION,
        "kind": "B1Run",
        "run_id": str(payload.get("run_id") or ""),
        "project_id": str(rows[0].get("project_id") or "") if rows else "",
        "family_id": family_id,
        "family_label": family_label,
        "genome_ids": [str(row.get("genome_id") or "") for row in rows],
        "created_at": str(payload.get("created_at") or ""),
        "completed_at": payload.get("completed_at") or None,
        "status": status or _b1_run_status(rows),
        "params_snapshot": snapshot,
        "summary": _task_summary(rows),
        "cache_published_count": sum(1 for row in rows if row.get("cache_published") is True),
        "cache_warning_count": sum(1 for row in rows if row.get("cache_warning")),
        "error": error,
        "report": _report_brief(report),
    }


def _report_brief(report: Mapping[str, Any] | None) -> dict[str, Any]:
    """run_info 里只放报告的紧凑状态，不塞 7 个文件路径。"""
    if not report:
        return {"status": "pending", "path": "", "file_count": 0, "error": None}
    return {
        "status": str(report.get("status") or "pending"),
        "path": str(report.get("path") or ""),
        "file_count": int(report.get("file_count") or 0),
        "error": report.get("error"),
    }


def write_b1_run_info(root: str | Path, info: Mapping[str, Any]) -> Path:
    """把运行级元数据原子写入 `runs/<run_id>/run_info.json`。

    唯一写入责任方是 `run_b1_single_family()`（初始化一次、结束后一次），各 Task
    不写这个文件。写入采用临时文件 + `os.replace`，失败时旧文件保持完整。
    """
    run_id = str(info.get("run_id") or "").strip()
    if not run_id:
        raise PanVariomeError("run_info 缺少 run_id，无法定位运行目录")
    target = ProjectPaths(root).run_root(run_id) / B1_RUN_INFO_FILE
    return _atomic_write_json(target, dict(info))


def _load_b1_batch_uncached(path: Path, batch_run_id: str) -> dict[str, Any]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise PanVariomeError(f"B1 批次文件读取失败：{path}；{exc}") from exc
    version = int(payload.get("schema_version") or 0)
    if version != B1_TASK_SCHEMA_VERSION:
        raise PanVariomeError(
            f"不支持的 B1 批次 schema：{version}（期望 {B1_TASK_SCHEMA_VERSION}）")
    return payload


def load_b1_batch(root: str | Path, batch_run_id: str) -> dict[str, Any]:
    path = b1_batch_path(root, batch_run_id)
    if not path.is_file():
        raise PanVariomeError(f"B1 批次不存在：{batch_run_id}")
    return cached(
        "b1.batch_json", str(path), file_signature(path),
        lambda: _load_b1_batch_uncached(path, batch_run_id), max_entries=128,
    )


def _read_json_file(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _b1_run_config_snapshot(project: Any, family: Mapping[str, Any],
                            candidate_strategy: str | None = None) -> dict[str, Any]:
    """报告用配置快照：与项目配置一致，但 `params.families` 只保留本次运行的 Family。

    旧单次运行会把整份项目配置写进报告（含其它 Family），对一次单家族运行是误导；
    这里只裁剪这一个列表，字段与结构不变，统计与科学口径不受影响。
    """
    snapshot = project.analysis_config.to_dict()
    params = dict(snapshot.get("params") or {})
    fam_id = str(family.get("family_id") or family.get("family_name") or "")
    families = [dict(item) for item in (params.get("families") or ())
                if str(item.get("family_id") or item.get("family_name") or "") == fam_id]
    if not families and fam_id:
        families = [{k: family.get(k) for k in
                     ("family_id", "family_name", "reference_fasta", "sha256")}]
    params["families"] = families
    if candidate_strategy is not None:
        params["candidate_strategy"] = b1_candidate_strategy_from_mapping(
            {"candidate_strategy": candidate_strategy})
    snapshot["params"] = params
    return snapshot


def generate_b1_run_report(root: str | Path, run_id: str) -> dict[str, Any]:
    """用**本次 B1Run** 的任务结果重建运行级 `project_summary/`（7 个文件）。

    适配层职责，不碰算法：
    * 成功/缓存命中的任务 → `annotated_results.tsv` 作为 `per_genome`，
      `run_metadata.json.results` 作为 `per_result`；
    * 失败/取消的 Genome 只保留状态（在报告里以空结果 + 错误出现），不伪造数据；
    * 参考清单直接复用任务目录里引擎写出的 `reference_manifest.json`；
    * 输入校验取自 `genomes/<gid>/prepared/input_validation.json`（引擎原样落盘）。

    报告先写进同目录临时夹再整体改名，失败时不留半套文件；本函数**不抛异常**，
    调用方据 `ok/status/error` 决定如何记录，绝不改动任务状态。
    """
    from panvariome.homology.core.models import (
        STATUS_CANCELLED as M_CANCELLED,
        STATUS_FAILED as M_FAILED,
        STATUS_PENDING as M_PENDING,
        STATUS_PARTIAL as M_PARTIAL,
        STATUS_RUNNING as M_RUNNING,
        STATUS_SUCCEEDED as M_SUCCEEDED,
    )
    from panvariome.homology.reporting.family_report import write_sequence_report

    run_root = ProjectPaths(root).run_root(run_id)
    out_dir = run_root / B1_RUN_SUMMARY_DIR
    try:
        payload = load_b1_batch(root, run_id)
        candidate_strategy = b1_candidate_strategy_from_payload(payload)
        project, paths = _project(root)
        rows = list(payload.get("tasks") or ())
        genome_ids = [str(g) for g in (payload.get("genome_ids") or ())]
        by_genome = {str(row.get("genome_id") or ""): row for row in rows}

        usable: list[Mapping[str, Any]] = []
        for row in rows:
            result_dir = str(row.get("result_dir") or "")
            if str(row.get("status") or "") not in ("success", "cached"):
                continue
            if not result_dir or not Path(result_dir).is_dir():
                continue
            usable.append(row)
        if not usable:
            return {"ok": False, "status": "skipped", "path": str(out_dir),
                    "files": {}, "file_count": 0,
                    "error": "没有可汇总的成功任务（全部失败或取消）"}

        per_genome: dict[str, pd.DataFrame] = {}
        per_result: dict[str, list[Any]] = {}
        genome_meta: dict[str, dict[str, str]] = {}
        input_checks: dict[str, Any] = {}
        for row in usable:
            gid = str(row.get("genome_id") or "")
            results_dir = Path(str(row["result_dir"]))
            annot = results_dir / "annotated_results.tsv"
            if not annot.is_file():
                raise PanVariomeError(
                    f"任务 {gid} 标记成功但缺少 annotated_results.tsv：{annot}")
            per_genome[gid] = pd.read_csv(
                annot, sep="\t", dtype=str, keep_default_na=False,
                encoding="utf-8-sig")
            meta = _read_json_file(results_dir / "run_metadata.json")
            per_result[gid] = list(meta.get("results") or [])
            proteins = Path(str(meta.get("prepared_proteins")
                                 or row.get("target_proteome") or ""))
            n_proteins = 0
            if proteins.is_file():
                n_proteins = sum(1 for line in proteins.open(encoding="utf-8")
                                 if line.startswith(">"))
            genome_meta[gid] = {"n_proteins": str(n_proteins)}
            input_checks[gid] = _read_json_file(
                paths.genome_prepared(gid) / "input_validation.json")

        manifest: dict[str, Any] = {}
        for row in usable:
            candidate = Path(str(row["result_dir"])).parent / "reference_manifest.json"
            manifest = _read_json_file(candidate)
            if manifest:
                break
        if not manifest:
            families = list((payload.get("params_snapshot") or {}).get("families") or ())
            manifest = {
                "kind": "family_sequence", "method": "sequence",
                "n_references": len(families),
                "references": [{
                    "label": str(f.get("family_name") or f.get("family_id") or ""),
                    "path": str(f.get("reference_fasta") or ""),
                    "sha256": str(f.get("sha256") or ""),
                } for f in families],
                "note": "参考名称由用户提供，不从文件名推断",
            }

        families = list((payload.get("params_snapshot") or {}).get("families") or ())
        fam = families[0] if families else {}
        family_label = str(fam.get("family_name") or fam.get("family_id") or "")
        dataset = ReferenceDataset(
            kind="family_sequence",
            files=[str(fam.get("reference_fasta") or "")],
            labels=[family_label],
        )

        status_map = {"success": M_SUCCEEDED, "cached": M_SUCCEEDED,
                      "failed": M_FAILED, "cancelled": M_CANCELLED,
                      "pending": M_PENDING, "running": M_RUNNING}
        genome_runs = {}
        for gid in genome_ids:
            row = by_genome.get(gid) or {}
            task_status = str(row.get("status") or "pending")
            genome_runs[gid] = SimpleNamespace(
                status=status_map.get(task_status, M_PENDING),
                # 与引擎口径一致：跑完是 stage5，命中缓存是复用结果
                current_stage={"success": "stage5",
                               "cached": "stage4(reused)"}.get(task_status, ""),
                error_message=str(row.get("error") or ""),
            )
        states = [gr.status for gr in genome_runs.values()]
        if states and all(s == M_SUCCEEDED for s in states):
            run_status = M_SUCCEEDED
        elif any(s == M_RUNNING for s in states):
            run_status = M_RUNNING
        elif any(s == M_FAILED for s in states):
            run_status = M_PARTIAL if any(s == M_SUCCEEDED for s in states) else M_FAILED
        elif any(s == M_CANCELLED for s in states):
            run_status = M_CANCELLED
        else:
            run_status = M_PENDING

        run = SimpleNamespace(
            run_id=run_id,
            status=run_status,
            analysis_mode="family",
            created_at=str(payload.get("created_at") or ""),
            completed_at=str(payload.get("completed_at") or ""),
            config_snapshot=_b1_run_config_snapshot(
                project, fam, candidate_strategy=candidate_strategy),
            reference_dataset=dataset,
            genome_runs=genome_runs,
        )

        run_root.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{B1_RUN_SUMMARY_DIR}.", dir=str(run_root)))
        try:
            written = write_sequence_report(
                project, run, out_dir=staging,
                per_genome=per_genome, genome_ids=genome_ids,
                genome_meta=genome_meta, reference_manifest=manifest,
                input_checks=input_checks, per_result=per_result,
                candidate_statuses=candidate_statuses_for_strategy(
                    candidate_strategy))
            if out_dir.exists():
                shutil.rmtree(out_dir, ignore_errors=True)
            os.replace(staging, out_dir)
        except Exception:
            shutil.rmtree(staging, ignore_errors=True)
            raise
        return {"ok": True, "status": "generated", "path": str(out_dir),
                "files": {k: str(v) for k, v in written.items()},
                "file_count": len(written), "error": None}
    except Exception as exc:  # noqa: BLE001 - 报告失败不得影响任务结果
        return {"ok": False, "status": "failed", "path": str(out_dir),
                "files": {}, "file_count": 0,
                "error": f"{type(exc).__name__}: {exc}"}


def b1_batch_history(root: str | Path) -> list[dict[str, Any]]:
    batch_root = ProjectPaths(root).root / "runs"
    if not batch_root.is_dir():
        return []
    out: list[dict[str, Any]] = []
    for path in sorted(batch_root.glob(f"*/{B1_TASK_FILE}")):
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        out.append(payload)
    return sorted(out, key=lambda row: str(row.get("created_at") or ""), reverse=True)


def _selected_b1_families(config: Mapping[str, Any],
                          family_ids: Sequence[str] | None) -> list[dict[str, Any]]:
    families = [dict(row) for row in (config.get("families") or ())
                if str(row.get("validation_status") or "") == "valid"
                and str(row.get("reference_fasta") or "")]
    if family_ids is None:
        return families
    wanted = {str(value).casefold() for value in family_ids}
    rows = [row for row in families
            if str(row.get("family_id") or row.get("family_name") or "").casefold()
            in wanted]
    found = {str(row.get("family_id") or row.get("family_name") or "").casefold()
             for row in rows}
    missing = wanted - found
    if missing:
        raise PanVariomeError(
            "以下 Family 不存在或未通过校验：" + ", ".join(sorted(missing)))
    return rows


def _target_proteome(paths: ProjectPaths, genome_id: str) -> tuple[Path, Path]:
    prepared = paths.genome_prepared(genome_id)
    proteins = prepared / "proteins.fasta"
    mapping = prepared / "gene_protein_map.tsv"
    if not proteins.is_file() or not mapping.is_file():
        raise PanVariomeError(
            f"Genome {genome_id} 未完成 preparation，缺少 proteins.fasta 或映射文件")
    return proteins, mapping


class _TaskProjectPaths(ProjectPaths):
    """把 run_family_project 的输出重定向到单个 Family × Genome 任务目录。

    输入读取（prepared 目录）仍委托给原项目 paths，避免污染项目共享配置。
    """

    def __init__(self, source: ProjectPaths, task_root: Path,
                 run_id: str, genome_id: str) -> None:
        super().__init__(task_root)
        self._source = source
        self._run_id = run_id
        self._genome_id = genome_id

    def genome_root(self, genome_id: str) -> Path:
        return self._source.genome_root(genome_id)

    def genome_input(self, genome_id: str) -> Path:
        return self._source.genome_input(genome_id)

    def genome_prepared(self, genome_id: str) -> Path:
        return self._source.genome_prepared(genome_id)

    def run_root(self, run_id: str) -> Path:
        return self.root

    def run_genome_dir(self, run_id: str, genome_id: str) -> Path:
        return self.root

    def run_genome_results(self, run_id: str, genome_id: str) -> Path:
        return self.root / "results"

    def run_genome_evidence(self, run_id: str, genome_id: str) -> Path:
        return self.root / "evidence"

    def run_genome_logs(self, run_id: str, genome_id: str) -> Path:
        return self.root / "logs"

    def project_summary(self, run_id: str) -> Path:
        return self.root / "project_summary"

    def reports(self, run_id: str) -> Path:
        return self.root / "reports"

    def save_project(self, project: Any) -> Path:
        payload = project.to_dict()
        payload["root"] = str(self.root)
        return _atomic_write_json(self.root / "project.json", payload)

    def save_run(self, project: Any, run_id: str) -> tuple[Path, Path]:
        run = project.get_run(run_id)
        cfg = _atomic_write_json(self.run_config(run_id), {
            "run_id": run_id,
            "project_id": project.project_id,
            "analysis_mode": run.analysis_mode,
            "reference_dataset": run.reference_dataset.to_dict(),
            "config": project.analysis_config.to_dict(),
        })
        status = _atomic_write_json(self.run_status(run_id), {
            "run_id": run_id,
            "status": run.status,
            "created_at": run.created_at,
            "completed_at": run.completed_at,
            "genomes": {gid: gr.to_dict() for gid, gr in run.genome_runs.items()},
        })
        return cfg, status


def build_b1_family_genome_tasks(
    root: str | Path,
    family_ids: Sequence[str] | None = None,
    genome_ids: Sequence[str] | None = None,
    *,
    run_id: str | None = None,
) -> dict[str, Any]:
    """构建 Family × Genome 任务并落盘 `b1_tasks.json`。

    `run_id` 只用于运行目录命名（批次用 `B1Batch_*`，单次运行用 `B1Run_*`），
    默认仍是 `B1Batch_*`，行为与 Phase 5.1 之前完全一致。
    """
    project, paths = _project(root)
    config = b1_config(root)
    families = _selected_b1_families(config, family_ids)
    available = {str(row.get("genome_id") or "") for row in prepared_genomes(root)}
    selected = list(genome_ids) if genome_ids is not None else sorted(available)
    unknown = [gid for gid in selected if gid not in available]
    if unknown:
        raise PanVariomeError(
            "以下 Genome 未完成 preparation，不能创建 B1 任务：" + ", ".join(unknown))
    if not selected:
        raise PanVariomeError("没有可执行的 prepared Genome")

    batch_run_id = str(run_id) if run_id else new_run_id("B1Batch")
    tasks: list[dict[str, Any]] = []
    family_meta: list[dict[str, Any]] = []
    genome_meta: list[dict[str, Any]] = []
    # 任务参数快照：与 `b1_task_fingerprint()` 同源（config.params + 项目现有默认值），
    # 只写进任务记录，不参与指纹、不改变传给 run_family_project 的参数。
    snapshot_params = {
        **_clean_params(config.get("params") or {}),
        **_clean_reverse_params(config.get("params") or {}),
    }
    project_id = str(getattr(project, "project_id", "") or "")
    for family in families:
        fam_id = str(family.get("family_id") or family.get("family_name") or "")
        fam_name = str(family.get("family_name") or fam_id)
        fam_path = str(family.get("reference_fasta") or "")
        family_meta.append({
            "family_id": fam_id, "family_name": fam_name,
            "reference_fasta": fam_path, "sha256": _sha256_file(Path(fam_path)),
        })
        for gid in selected:
            proteins, mapping = _target_proteome(paths, gid)
            task = B1FamilyGenomeTask(
                task_id=b1_task_id(batch_run_id, fam_id, gid),
                run_id=batch_run_id,
                family_id=fam_id,
                family_name=fam_name,
                reference_fasta=fam_path,
                genome_id=gid,
                target_proteome=str(proteins),
                project_id=project_id,
                params=dict(snapshot_params),
            )
            tasks.append(task.to_dict())
    for gid in selected:
        proteins, mapping = _target_proteome(paths, gid)
        genome_meta.append({
            "genome_id": gid,
            "target_proteome": str(proteins),
            "sha256": _sha256_file(proteins),
            "gene_protein_map": str(mapping),
        })

    proteome_path = str(config.get("reference_proteome") or "")
    payload = {
        "schema_version": B1_TASK_SCHEMA_VERSION,
        "run_id": batch_run_id,
        "created_at": _utc_now(),
        "completed_at": None,
        "family_ids": [row["family_id"] for row in family_meta],
        "genome_ids": list(selected),
        "params_snapshot": {
            "reference_proteome": {
                "path": proteome_path,
                "sha256": _sha256_file(Path(proteome_path)) if proteome_path else "",
            },
            "families": family_meta,
            "genomes": genome_meta,
            "forward_params": dict(config.get("params") or {}),
            "reverse_params": dict(config.get("reverse_params") or {}),
            "candidate_strategy": (
                config.get("candidate_strategy") or B1_CANDIDATE_STRATEGY_DEFAULT),
        },
        "tasks": tasks,
    }
    _save_batch(root, batch_run_id, payload)
    return payload


def _stable_json(payload: Mapping[str, Any]) -> str:
    return json.dumps(payload, ensure_ascii=False, sort_keys=True,
                      separators=(",", ":"))


def _family_for_task(config: Mapping[str, Any], task: B1FamilyGenomeTask) -> dict[str, Any]:
    family = next((dict(row) for row in (config.get("families") or ())
                   if str(row.get("family_id") or row.get("family_name") or "")
                   == task.family_id), None)
    if family is None:
        raise PanVariomeError(f"任务引用的 Family 不存在：{task.family_id}")
    return family


def b1_task_fingerprint(
    paths: ProjectPaths,
    task: B1FamilyGenomeTask,
    config: Mapping[str, Any],
) -> tuple[str, dict[str, Any]]:
    """构造 Family × Genome 稳定缓存指纹。"""
    family = _family_for_task(config, task)
    proteins, mapping = _target_proteome(paths, task.genome_id)
    proteome_path = str(config.get("reference_proteome") or "")
    diamond_version = _fcache.diamond_version() or "unknown"
    forward = _clean_params(config.get("params") or {})
    reverse = _clean_reverse_params(config.get("params") or {})
    payload = {
        "schema_version": B1_CACHE_SCHEMA_VERSION,
        "algorithm_version": _fcache.B1_ALGORITHM_VERSION,
        "workflow_version": _fcache.WORKFLOW_VERSION,
        "panvariome_version": __version__,
        "python_version": sys.version.split()[0],
        "family_id": task.family_id,
        "family_name": task.family_name,
        "genome_id": task.genome_id,
        "family_reference_fasta_sha256": _sha256_file(Path(family["reference_fasta"])),
        "reference_proteome_sha256": (
            _sha256_file(Path(proteome_path)) if proteome_path else ""),
        "target_proteome_sha256": _sha256_file(proteins),
        "gene_protein_map_sha256": _sha256_file(mapping),
        "forward_parameters": forward,
        "reverse_parameters": reverse,
        "search_tool": "diamond blastp",
        "search_tool_version": diamond_version,
        "relevant_runtime_version": {
            "panvariome": __version__,
            "python": sys.version.split()[0],
            "workflow": _fcache.WORKFLOW_VERSION,
            "algorithm": _fcache.B1_ALGORITHM_VERSION,
        },
    }
    return sha256(_stable_json(payload).encode("utf-8")).hexdigest(), payload


def b1_cache_dir(root: str | Path, fingerprint: str) -> Path:
    return ProjectPaths(root).root / B1_CACHE_ROOT / fingerprint


def _cache_result_ok(path: Path, name: str) -> tuple[bool, str]:
    if not path.is_file():
        return False, f"缺少结果文件：{name}"
    if path.stat().st_size == 0 and not name.endswith((".fa", ".fasta")):
        return False, f"结果文件为空：{name}"
    try:
        if name.endswith(".json"):
            json.loads(path.read_text(encoding="utf-8"))
        elif name.endswith((".tsv", ".txt")):
            pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                        encoding="utf-8-sig", nrows=1)
        elif name.endswith((".fa", ".fasta")):
            text = path.read_text(encoding="utf-8", errors="replace")
            if text.strip() and not text.lstrip().startswith(">"):
                return False, f"FASTA 格式无效：{name}"
        else:
            path.read_text(encoding="utf-8", errors="replace")
    except Exception as exc:  # noqa: BLE001 - 缓存完整性检查
        return False, f"结果文件无法解析：{name}；{type(exc).__name__}: {exc}"
    return True, ""


def validate_b1_cache(
    root: str | Path,
    fingerprint: str,
    expected: Mapping[str, Any],
    task: B1FamilyGenomeTask,
) -> tuple[bool, str, dict[str, Path]]:
    cache_dir = b1_cache_dir(root, fingerprint)
    meta_path = cache_dir / B1_CACHE_METADATA
    completion_path = cache_dir / B1_CACHE_COMPLETION
    if not meta_path.is_file() or not completion_path.is_file():
        return False, "缓存元数据或完成标记缺失", {}
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        completion = json.loads(completion_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return False, f"缓存 JSON 无法解析：{exc}", {}
    if meta.get("schema_version") != B1_CACHE_SCHEMA_VERSION:
        return False, "缓存 schema 不匹配", {}
    if meta.get("fingerprint") != fingerprint:
        return False, "缓存 fingerprint 不匹配", {}
    if completion.get("status") != "success":
        return False, "缓存状态不是 success", {}
    if completion.get("family_id") != task.family_id \
            or completion.get("genome_id") != task.genome_id:
        return False, "缓存 Family / Genome 身份不匹配", {}
    hashes = dict(completion.get("files") or {})
    files: dict[str, Path] = {}
    for name in B1_TASK_CACHE_FILES:
        path = cache_dir / B1_CACHE_RESULTS / name
        ok, reason = _cache_result_ok(path, name)
        if not ok:
            return False, reason, {}
        if hashes.get(name) != _sha256_file(path):
            return False, f"结果文件 SHA256 不匹配：{name}", {}
        files[name] = path
    return True, "", files


def _restore_b1_cache(
    cache_files: Mapping[str, Path],
    task_paths: _TaskProjectPaths,
    task: B1FamilyGenomeTask,
) -> dict[str, Any]:
    results_dir = task_paths.run_genome_results(task.run_id, task.genome_id)
    family_dir = task_paths.run_genome_dir(task.run_id, task.genome_id) \
        / "references" / safe_tag(task.family_name)
    results_dir.mkdir(parents=True, exist_ok=True)
    family_dir.mkdir(parents=True, exist_ok=True)
    for name, source in cache_files.items():
        shutil.copy2(source, results_dir / name)  # 安全复制，不用硬链接或符号链接
        if name in B1_FAMILY_RESULT_FILES:
            shutil.copy2(source, family_dir / name)
    return {"result_dir": str(results_dir), "family_result_dir": str(family_dir)}


def _publish_b1_cache(
    root: str | Path,
    fingerprint: str,
    payload: Mapping[str, Any],
    task: B1FamilyGenomeTask,
    files: Mapping[str, str],
) -> Path:
    cache_root = ProjectPaths(root).root / B1_CACHE_ROOT
    cache_root.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{fingerprint}.", dir=str(cache_root)))
    try:
        result_root = tmp / B1_CACHE_RESULTS
        result_root.mkdir(parents=True, exist_ok=True)
        for name, source in files.items():
            source_path = Path(source)
            if source_path.is_file():
                shutil.copy2(source_path, result_root / name)
        missing = [name for name in B1_TASK_CACHE_FILES
                   if not (result_root / name).is_file()]
        if missing:
            raise PanVariomeError("缓存发布缺少结果文件：" + ", ".join(missing))
        hashes = {name: _sha256_file(result_root / name) for name in B1_TASK_CACHE_FILES}
        _atomic_write_json(tmp / B1_CACHE_METADATA, {
            "schema_version": B1_CACHE_SCHEMA_VERSION,
            "fingerprint": fingerprint,
            "fingerprint_payload": dict(payload),
            "created_at": _utc_now(),
        })
        _atomic_write_json(tmp / B1_CACHE_COMPLETION, {
            "schema_version": B1_CACHE_SCHEMA_VERSION,
            "status": "success",
            "fingerprint": fingerprint,
            "family_id": task.family_id,
            "family_name": task.family_name,
            "genome_id": task.genome_id,
            "created_at": _utc_now(),
            "files": hashes,
        })
        final = cache_root / fingerprint
        backup = cache_root / f".{fingerprint}.old-{uuid.uuid4().hex[:8]}"
        if final.exists():
            os.replace(final, backup)
        os.replace(tmp, final)
        if backup.exists():
            shutil.rmtree(backup, ignore_errors=True)
        return final
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def _task_error_text(exc: BaseException) -> str:
    """任务失败文本。外部工具错误必须带返回码与 stderr 尾部。

    只写一句「diamond makedb 失败」的话，事后无法区分「参数/数据错」和
    「进程根本没起来」（后者返回码是 0xC0000xxx、日志全空），等于没法排查。
    """
    text = f"{type(exc).__name__}: {exc}"
    if not isinstance(exc, ExternalToolError):
        return text
    bits: list[str] = []
    if exc.returncode is not None:
        code = int(exc.returncode)
        hexed = f" / 0x{code & 0xFFFFFFFF:08X}" if code < 0 else ""
        bits.append(f"返回码 {code}{hexed}")
    tail = (exc.stderr_tail or "").strip()
    if tail:
        bits.append("stderr: " + " ⏎ ".join(tail.splitlines()[-5:]))
    return f"{text}；{'；'.join(bits)}" if bits else text


def run_single_b1_task(
    task: B1Task,
    *,
    project: Any,
    ctx: Any,
    paths: ProjectPaths,
    config: Mapping[str, Any],
    force: bool = False,
) -> dict[str, Any]:
    """执行一个 Family × Genome 任务（唯一单任务执行入口）。

    上下文（`project` / `ctx` / `paths` / `config`）显式传入，不依赖全局状态，
    因此可以在 GUI 线程池里调用，也可以在 CLI 或测试里直接调用。

    行为与 Phase 2 之前完全一致：输入检查 → 指纹 → 缓存命中/恢复 → 项目副本
    剔除其他 Genome → `run_family_project` → 收集 8 个结果文件 → 原子发布缓存。
    """
    check = getattr(ctx, "check", lambda: None)
    note = getattr(ctx, "note", lambda _text: None)
    check()

    family = _family_for_task(config, task)
    prepared = {str(row.get("genome_id") or "") for row in prepared_genomes(paths.root)}
    if task.genome_id not in prepared:
        raise PanVariomeError(f"Genome 未准备：{task.genome_id}")

    task_root = _batch_root(paths.root, task.run_id) / "families" \
        / safe_tag(task.family_id) / safe_tag(task.genome_id)
    task_paths = _TaskProjectPaths(paths, task_root, task.run_id, task.genome_id)
    fingerprint, fp_payload = b1_task_fingerprint(paths, task, config)
    task.cache_fingerprint = fingerprint
    task.cache_reason = None

    if not force:
        valid, reason, cache_files = validate_b1_cache(
            paths.root, fingerprint, fp_payload, task)
        if valid:
            restored = _restore_b1_cache(cache_files, task_paths, task)
            note(f"缓存命中：{task.family_name} × {task.genome_id}")
            return {
                "ok": True,
                "cached": True,
                "run_id": task.run_id,
                "result_dir": restored["result_dir"],
                "family_result_dir": restored["family_result_dir"],
                "files": {name: str(path) for name, path in cache_files.items()},
                "n_hits": None,
                "reference_ids": [task.family_name],
                "log_path": str(task_paths.run_genome_logs(task.run_id, task.genome_id)),
                "cache_fingerprint": fingerprint,
                "cache_reason": "cache hit",
                "cache_published": True,
                "cache_warning": None,
            }
        task.cache_reason = reason or "缓存无效"
        note(f"缓存未命中：{task.cache_reason}；执行实际分析")
    else:
        task.cache_reason = "force rerun：跳过缓存读取"
        note(task.cache_reason)

    single_dataset = ReferenceDataset(
        kind="family_sequence",
        files=[task.reference_fasta],
        labels=[task.family_name],
    )
    task_project = copy.deepcopy(project)
    for key in B1_REMOVED_THRESHOLD_FIELDS:
        task_project.analysis_config.params.pop(key, None)
    # 单任务项目副本只保留当前 Genome，避免 run_family_project 为未执行的
    # 其他 Genome 建立 pending/running 状态，导致整个 run 被判为未成功。
    for other_gid in list(task_project.genome_collection.genome_ids()):
        if other_gid != task.genome_id:
            task_project.genome_collection.remove(other_gid)

    def _progress(gid: str, stage: str, message: str) -> None:
        note(f"{task.family_name} / {gid} / {stage}: {message}")
        check()

    output = run_family_project(
        task_project,
        reference_dataset=single_dataset,
        method="sequence",
        config=copy.deepcopy(task_project.analysis_config),
        output_dir=task_root,
        force=True,
        genome_ids=[task.genome_id],
        progress_callback=_progress,
        run_id=task.run_id,
        project_paths=task_paths,
    )
    check()
    error = dict(output.errors or {}).get(task.genome_id) or ""
    if not output.ok or error:
        raise PanVariomeError(error or "B1 单任务失败")

    results_dir = task_paths.run_genome_results(task.run_id, task.genome_id)
    family_dir = task_paths.run_genome_dir(task.run_id, task.genome_id) \
        / "references" / safe_tag(task.family_name)
    files: dict[str, str] = {}
    for base in (results_dir, family_dir):
        for name in B1_RESULT_FILES + B1_FAMILY_RESULT_FILES:
            path = base / name
            if path.is_file() and name not in files:
                files[name] = str(path)
    missing = [name for name in B1_TASK_CACHE_FILES if name not in files]
    if missing:
        raise PanVariomeError("任务结果不完整，不能发布缓存：" + ", ".join(missing))
    # 同一 fingerprint 的发布串行化：并发任务不会互相踩掉对方的缓存目录。
    # 科学结果此时已完整写出：缓存发布失败只降级为警告，不丢弃结果、也不把任务判成失败。
    cache_published = True
    cache_warning: str | None = None
    try:
        with _fingerprint_lock(fingerprint):
            cache_dir = _publish_b1_cache(paths.root, fingerprint, fp_payload, task, files)
        note(f"缓存已发布：{cache_dir}")
    except (OSError, PanVariomeError) as exc:
        cache_published = False
        cache_warning = (f"缓存发布失败，科学结果已保留可正常使用："
                         f"{type(exc).__name__}: {exc}")
        note(cache_warning)

    rows = list(output.per_genome.get(task.genome_id) or ())
    return {
        "ok": True,
        "cached": False,
        "run_id": output.run_id,
        "result_dir": str(results_dir),
        "family_result_dir": str(family_dir),
        "files": files,
        "n_hits": len(rows),
        "reference_ids": list(output.reference_ids or []),
        "log_path": str(task_paths.run_genome_logs(task.run_id, task.genome_id)),
        "cache_fingerprint": fingerprint,
        "cache_reason": task.cache_reason or "published",
        "cache_published": cache_published,
        "cache_warning": cache_warning,
    }


def run_b1_family_genome_task(
    project: Any,
    task: B1FamilyGenomeTask,
    ctx: Any,
    paths: ProjectPaths,
    config: Mapping[str, Any],
    *,
    force: bool = False,
) -> dict[str, Any]:
    """兼容包装：签名、返回值、异常语义不变，转调 `run_single_b1_task`。"""
    return run_single_b1_task(
        task, project=project, ctx=ctx, paths=paths, config=config, force=force)


def run_b1_tasks(
    ctx: Any,
    root: str | Path,
    tasks: Sequence[B1Task],
    *,
    max_concurrency: int = 1,
    force: bool = False,
    payload: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """统一的 B1 调度器：串行或受控并发地执行一组 Family × Genome 任务。

    任务状态（pending/running/success/cached/failed/cancelled）与
    `b1_tasks.json` 的写入只有这里一个责任方；`run_single_b1_task` 只负责执行
    并返回结果，不碰状态文件。

    `max_concurrency` 只能由调用方显式传入，默认 1（串行）；本函数不读取项目里
    任何并发配置。`payload` 传入既有的批次记录（含 params_snapshot），为 `None`
    时按任务自动生成一份最小记录。
    """
    note = getattr(ctx, "note", lambda _text: None)
    step = getattr(ctx, "step", None)
    check = getattr(ctx, "check", lambda: None)

    rows = [row if isinstance(row, B1Task) else B1Task.from_dict(row) for row in tasks]
    if not rows:
        raise PanVariomeError("没有可执行的 B1 任务")
    run_id = rows[0].run_id
    if any(row.run_id != run_id for row in rows):
        raise PanVariomeError("同一批次内的任务必须共享同一个 run_id")

    project, paths = _project(root)
    config = b1_config(root)
    if payload is None:
        payload = {
            "schema_version": B1_TASK_SCHEMA_VERSION,
            "run_id": run_id,
            "created_at": _utc_now(),
            "completed_at": None,
            "family_ids": sorted({row.family_id for row in rows}),
            "genome_ids": sorted({row.genome_id for row in rows}),
            "params_snapshot": {},
            "tasks": [],
        }

    total = len(rows)
    done = 0
    cancelled = False

    def _persist() -> None:
        with _SAVE_LOCK:
            payload["tasks"] = [row.to_dict() for row in rows]
            _save_batch(root, run_id, payload)

    def _run(row: B1Task) -> None:
        """执行一个任务并写回状态；取消继续上抛，由调度器停止后续提交。"""
        row.status = "running"
        row.started_at = _utc_now()
        row.error = None
        _persist()
        note(f"运行任务：{row.family_name} × {row.genome_id}")
        try:
            result = run_single_b1_task(
                row, project=project, ctx=ctx, paths=paths, config=config, force=force)
        except Cancelled:
            row.status = "cancelled"
            row.error = "用户取消；当前任务未确认完成"
            row.finished_at = _utc_now()
            _persist()
            raise
        except Exception as exc:  # noqa: BLE001 - 单任务失败隔离
            row.status = "failed"
            row.error = _task_error_text(exc)
        else:
            row.status = "cached" if result.get("cached") else "success"
            row.result_dir = str(result.get("result_dir") or "")
            row.log_path = str(result.get("log_path") or "")
            row.cache_fingerprint = str(result.get("cache_fingerprint") or "") or None
            row.cache_reason = str(result.get("cache_reason") or "") or None
            row.cache_published = result.get("cache_published")
            row.cache_warning = result.get("cache_warning") or None
            row.error = None
        row.finished_at = _utc_now()
        _persist()

    _persist()
    note(f"B1 批次 {run_id}：共 {total} 个任务")

    workers = max(1, int(max_concurrency or 1))
    if workers == 1:
        for row in rows:
            try:
                check()
            except Cancelled:
                cancelled = True
                break
            try:
                _run(row)
            except Cancelled:
                cancelled = True
                break
            done += 1
            if step is not None:
                step(done, total, f"{row.family_name} × {row.genome_id} → {row.status}")
            try:
                check()
            except Cancelled:
                cancelled = True
                break
    else:
        from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

        index = 0
        running: dict[Any, B1Task] = {}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            while index < total or running:
                while not cancelled and index < total and len(running) < workers:
                    try:
                        check()
                    except Cancelled:
                        cancelled = True
                        break
                    row = rows[index]
                    index += 1
                    running[pool.submit(_run, row)] = row
                if not running:
                    break
                finished, _ = wait(list(running), return_when=FIRST_COMPLETED)
                for future in finished:
                    row = running.pop(future)
                    try:
                        future.result()
                    except Cancelled:
                        cancelled = True
                        continue
                    except Exception as exc:  # noqa: BLE001 - 兜底，正常不会触发
                        row.status = "failed"
                        row.error = _task_error_text(exc)
                        row.finished_at = _utc_now()
                        _persist()
                    done += 1
                    if step is not None:
                        step(done, total,
                             f"{row.family_name} × {row.genome_id} → {row.status}")

    if cancelled:
        for row in rows:
            if row.status == "pending":
                row.status = "cancelled"
                row.error = "批次取消，任务未启动"
                row.finished_at = _utc_now()
        note("批次已取消；未启动任务标记为 cancelled")

    payload["completed_at"] = _utc_now()
    _persist()
    summary = dict(payload.get("summary") or {})
    note(f"B1 批次完成：{summary}")
    return {"ok": not cancelled and summary.get("failed", 0) == 0,
            "run_id": run_id, "cancelled": cancelled,
            "summary": summary, "tasks": payload["tasks"]}


def run_b1_family_genome_batch(
    ctx: Any,
    root: str | Path,
    family_ids: Sequence[str] | None = None,
    genome_ids: Sequence[str] | None = None,
    *,
    force: bool = False,
) -> dict[str, Any]:
    """批次入口：只负责「选任务 + 落盘任务」，执行全部交给 `run_b1_tasks`。"""
    note = getattr(ctx, "note", lambda _text: None)
    note("正在创建 B1 Family × Genome 批次任务")
    payload = build_b1_family_genome_tasks(root, family_ids, genome_ids)
    tasks = [B1Task.from_dict(row) for row in payload["tasks"]]
    result = run_b1_tasks(ctx, root, tasks, max_concurrency=1, force=force,
                          payload=payload)
    # 一次运行只交一份汇报：跑完立刻生成「候选基因数量」报告。
    # 报告失败不影响任务状态与返回值中的 ok/summary/tasks。
    usable = sum(1 for row in result.get("tasks") or ()
                 if str(row.get("status") or "") in ("success", "cached"))
    if usable:
        try:
            from . import services_project_b1_report as _report

            info = _report.generate_b1_candidate_report(root, result["run_id"])
            result["report"] = info
            if info.get("ok"):
                note(f"候选基因汇报已生成：{info.get('report_html')}")
            else:
                note(f"候选基因汇报未生成：{info.get('error')}")
        except Exception as exc:  # noqa: BLE001 - 汇报失败不能拖垮运行
            result["report"] = {"ok": False, "status": "failed",
                                "error": f"{type(exc).__name__}: {exc}"}
            note(f"候选基因汇报生成失败：{type(exc).__name__}: {exc}")
    else:
        result["report"] = {"ok": False, "status": "skipped",
                            "error": "没有可汇总的成功任务（全部失败或取消）"}

    # 结果输出目录：候选基因 FASTA / 筛选过程表 / 数量表
    try:
        from . import services_project_b1_outputs as _outputs

        info = _outputs.export_b1_run_outputs(root, result["run_id"])
        result["outputs"] = info
        note(f"结果输出目录：{info.get('output_dir')}")
    except Exception as exc:  # noqa: BLE001 - 导出失败不能拖垮运行
        result["outputs"] = {"ok": False,
                             "error": f"{type(exc).__name__}: {exc}"}
        note(f"结果输出目录生成失败：{type(exc).__name__}: {exc}")
    return result



def run_b1_single_family(
    ctx: Any,
    root: str | Path,
    family_id: str,
    genome_ids: Sequence[str] | None = None,
    *,
    force: bool = False,
    max_concurrency: int = 1,
) -> dict[str, Any]:
    """单次运行：1 Family × M Genome → M 个 `B1Task` → 统一调度。

    运行目录固定为 `runs/B1Run_<时间>-<id>/`（`b1_tasks.json` 落在该目录），
    每个 Genome 一个任务、一个独立工作目录；不写 `project.json`、不登记
    `project.project_runs`。任务构建复用 `build_b1_family_genome_tasks()`，
    因此参数快照、校验规则与批次路径完全一致。
    """
    note = getattr(ctx, "note", lambda _text: None)
    payload = build_b1_family_genome_tasks(
        root, [family_id], genome_ids, run_id=new_run_id("B1Run"))
    tasks = [B1Task.from_dict(row) for row in payload["tasks"]]
    # 初始化运行级元数据：此时一个任务都还没跑，状态只能是 running。
    write_b1_run_info(root, _b1_run_info_payload(
        payload, tasks, status=B1_RUN_STATUS_RUNNING))
    note(f"B1Run {payload['run_id']}：{len(tasks)} 个 Genome")

    try:
        result = run_b1_tasks(ctx, root, tasks, max_concurrency=max_concurrency,
                              force=force, payload=payload)
    except Exception as exc:  # noqa: BLE001 - 先把"未完成"记下来，再原样抛出
        try:
            write_b1_run_info(root, _b1_run_info_payload(
                payload, tasks, status=B1_RUN_STATUS_INCOMPLETE, error=str(exc)))
        except (OSError, PanVariomeError):
            pass
        raise

    info = _b1_run_info_payload(payload, tasks)
    run_info_error: str | None = None
    run_info_path = ""
    try:
        run_info_path = str(write_b1_run_info(root, info))
    except (OSError, PanVariomeError) as exc:
        # 任务状态以 b1_tasks.json 为准；元数据写失败不改变任务结果。
        run_info_error = f"{type(exc).__name__}: {exc}"
        note(f"run_info 写入失败：{run_info_error}")

    # 运行级报告：只汇总本次 B1Run 的任务结果；失败只记录，不改任务状态。
    report = generate_b1_run_report(root, str(payload["run_id"]))
    if not report["ok"]:
        note(f"运行级报告未生成：{report['error']}")
    try:
        info = _b1_run_info_payload(payload, tasks, report=report)
        run_info_path = str(write_b1_run_info(root, info)) or run_info_path
    except (OSError, PanVariomeError) as exc:
        if run_info_error is None:
            run_info_error = f"{type(exc).__name__}: {exc}"
        note(f"run_info 写入失败：{run_info_error}")

    result["run_status"] = info["status"]
    result["run_info_path"] = run_info_path
    result["run_info_error"] = run_info_error
    result["report"] = report
    return result


def _b1_aggregate_status(runs: Sequence[Mapping[str, Any]]) -> str:
    """把多个 B1Run 的任务终态合成旧入口需要的 run 级状态。

    沿用 models 的状态词表：`succeeded / partial / failed / cancelled / pending`。
    """
    tasks = [row for run in runs for row in (run.get("tasks") or ())]
    if not tasks:
        return "pending"
    states = [str(row.get("status") or "pending") for row in tasks]
    if any(state == "cancelled" for state in states):
        return "cancelled"
    has_ok = any(state in ("success", "cached") for state in states)
    has_failed = any(state == "failed" for state in states)
    if has_failed:
        return "partial" if has_ok else "failed"
    if any(state in ("pending", "running") for state in states):
        return "pending"
    return "succeeded"


def _b1_legacy_selected(runs: Sequence[Mapping[str, Any]],
                        status: str, display: str) -> dict[str, Any]:
    """旧返回里 `selected` 字段的最小兼容形状（GUI 不消费，外部调用方可能用）。"""
    states = {"success": "succeeded", "cached": "succeeded"}
    genomes: list[dict[str, Any]] = []
    seen: set[str] = set()
    for run in runs:
        for row in run.get("tasks") or ():
            gid = str(row.get("genome_id") or "")
            if not gid or gid in seen:
                continue
            seen.add(gid)
            task_status = str(row.get("status") or "")
            mapped = states.get(task_status, task_status)
            genomes.append({
                "genome_id": gid,
                "status": mapped,
                "display_status": _state(mapped),
                "current_stage": "",
                "error": str(row.get("error") or ""),
                "n_hits": None,
                "results_available": bool(row.get("result_dir")),
                "result_files": dict(row.get("files") or {}),
                "output_dir": str(row.get("result_dir") or ""),
            })
    return {
        "run_id": str(runs[0].get("run_id") or "") if runs else "",
        "status": status,
        "display_status": display,
        "created_at": "",
        "completed_at": "",
        "genomes": genomes,
        "reports": {},
    }


def run_b1_task(ctx: Any, root: str | Path, *,
                genome_ids: Sequence[str] | None = None,
                family_ids: Sequence[str] | None = None,
                force: bool = False) -> dict[str, Any]:
    """兼容入口：单次运行改走 `B1Run_*`（1 Family × M Genome 任务集）。

    对所选 Genome 跑所选 Family（`family_ids=None` 时跑全部已配置 Family）：
    每个 Family 调一次 `run_b1_single_family()`，各产出一个 `B1Run_*`，不再创建
    `Run_*`、不再写 `project.json` 的 `project_runs`。

    返回值保留旧字段（`ok/run_id/status/display_status/history/selected/
    force/genome_ids/reference_ids/reported_errors`），另加 `runs`（逐个运行明细）。
    """
    note = getattr(ctx, "note", lambda _text: None)
    check = getattr(ctx, "check", lambda: None)
    step = getattr(ctx, "step", None)

    note("正在加载 B1 项目配置")
    config = b1_config(root)
    if not config.get("validation") or not config["validation"].get("ok"):
        raise PanVariomeError("B1 参考蛋白 FASTA 无效或不存在，请先校验配置")

    available = {row["genome_id"] for row in prepared_genomes(root)}
    selected = list(genome_ids) if genome_ids is not None else sorted(available)
    unknown = [gid for gid in selected if gid not in available]
    if unknown:
        raise PanVariomeError(
            "以下 Genome 未完成 preparation，不能执行 B1：" + ", ".join(unknown))
    if not selected:
        raise PanVariomeError("没有可执行的 prepared Genome")

    families = _selected_b1_families(config, family_ids)
    if not families:
        raise PanVariomeError("缺少可用的 Family Reference FASTA，请先校验并保存配置")

    note(f"正在运行 B1：{', '.join(selected)}（{len(families)} 个 Family）")
    total_tasks = max(len(families) * len(selected), 1)
    offset = {"done": 0}
    runs: list[dict[str, Any]] = []
    reported: dict[str, str] = {}

    for family in families:
        check()
        label = str(family.get("family_name") or family.get("family_id") or "")
        base = offset["done"]

        def _step(done: int, total: int, text: str, base: int = base) -> None:
            if step is not None:
                step(min(base + int(done), total_tasks), total_tasks, text)

        proxy = SimpleNamespace(note=lambda text: note(text),
                                check=lambda: check(),
                                step=_step)
        note(f"单次运行 Family：{label}")
        result = run_b1_single_family(proxy, root, label, selected, force=force)
        runs.append(result)
        offset["done"] = base + len(selected)
        for row in result.get("tasks") or ():
            if str(row.get("status")) == "failed" and row.get("error"):
                gid = str(row.get("genome_id") or "")
                reported[gid] = (reported[gid] + "；" if gid in reported else "") \
                    + str(row["error"])
        if result.get("cancelled"):
            raise Cancelled("用户取消")

    check()
    status = _b1_aggregate_status(runs)
    display = _state(status)
    return {
        "ok": status in ("succeeded", "partial"),
        "run_id": str(runs[0].get("run_id") or "") if runs else "",
        "run_ids": [str(run.get("run_id") or "") for run in runs],
        "status": status,
        "display_status": display,
        "history": b1_history(root),
        "selected": _b1_legacy_selected(runs, status, display),
        "force": bool(force),
        "genome_ids": selected,
        "reference_ids": [str(row.get("family_name") or row.get("family_id") or "")
                          for row in families],
        "reported_errors": reported,
        "runs": runs,
    }


def _read_tsv(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return []
    return frame.to_dict("records")


def b1_result_tables(root: str | Path, run_id: str) -> dict[str, Any]:
    """读取真实 B1 产物；不重算 BLAST 或家族矩阵。"""
    project, paths = _project(root)
    hits: list[dict[str, Any]] = []
    genomes: list[dict[str, Any]] = []
    run = next((r for r in project.project_runs if r.run_id == run_id), None)
    for gid in (run.genome_runs if run else {}):
        results = paths.run_genome_results(run_id, gid)
        rows = _read_tsv(results / "sequence_hits.tsv")
        for row in rows:
            row.setdefault("Genome_ID", gid)
        hits.extend(rows)
        genomes.append({
            "genome_id": gid, "n_hits": len(rows),
            "results_available": all((results / name).is_file()
                                     for name in B1_RESULT_FILES),
        })
    summary_dir = paths.project_summary(run_id)
    report_json = summary_dir / "project_family_report.json"
    project_report: dict[str, Any] = {}
    if report_json.is_file():
        try:
            parsed = json.loads(report_json.read_text(encoding="utf-8"))
            if isinstance(parsed, dict):
                project_report = parsed
        except (OSError, json.JSONDecodeError):
            project_report = {}
    return {
        "hit_details": hits,
        "presence_matrix": _read_tsv(summary_dir / B1_REPORT_FILES[0]),
        "gene_matrix": _read_tsv(summary_dir / B1_REPORT_FILES[1]),
        "genome_statistics": _read_tsv(summary_dir / B1_REPORT_FILES[2]),
        "strict_rbh_matrix": _read_tsv(summary_dir / B1_MATRIX_STRICT_NAME),
        "candidate_matrix": _read_tsv(summary_dir / B1_MATRIX_CANDIDATE_NAME),
        "protein_statistics": _read_tsv(
            _root(root) / "runs" / run_id / "export" / B1_PROTEIN_STATISTICS_FILE),
        "genomes": genomes,
        "project_report": project_report,
        "reports": {name: str(summary_dir / name)
                    for name in B1_REPORT_FILES if (summary_dir / name).is_file()},
    }


def compute_final_protein_statistics(root: str | Path, run_id: str,
                                     fasta_dir: str | Path | None = None,
                                     method: str = "b1") -> list[dict[str, Any]]:
    """从最终导出的 `<Genome_ID>.<b1|b2>_proteins.fasta` 统计蛋白数量与长度。

    只读最终 FASTA：不使用 candidates.fasta，不从命中 TSV 推算，
    不按 RBH/Pfam 分类再筛选。按 (Genome_ID, Protein_ID) 去重后统计，
    长度沿用既有口径。缺失/读取失败/空文件标记状态，不伪装成 0。
    """
    suffix = get_protein_fasta_suffix(method)
    root = _root(root)
    export_dir = (Path(fasta_dir).expanduser().resolve() if fasta_dir
                  else root / "runs" / run_id / "export")
    rows: list[dict[str, Any]] = []
    project, paths = _project(root)
    run = next((r for r in project.project_runs if r.run_id == run_id), None)
    if run is None:
        # Phase 6.4：任务式运行（B1Run/B1Batch）没有 project_runs 记录，
        # 直接从任务目录的 family_members.fasta 统计，口径与导出 FASTA 一致。
        from . import services_project_b1_results as _results

        stats, _lengths = _results.b1_task_protein_data(root, run_id)
        return stats
    genome_ids = list(run.genome_runs.keys()) if run else []
    for gid in genome_ids:
        fasta_path = export_dir / f"{gid}{suffix}"
        base = {"Genome_ID": gid, "Protein_Count": "", "Mean_Length": "",
                "Median_Length": "", "Min_Length": "", "Max_Length": "",
                "Total_AA": "", "Status": STATUS_PROTEIN_NOT_AVAILABLE}
        if not fasta_path.is_file():
            rows.append(base)
            continue
        try:
            fasta = read_fasta(fasta_path)
        except Exception:  # noqa: BLE001
            rows.append(base)
            continue
        lengths = unique_protein_lengths(fasta)
        if not lengths:
            rows.append({**base, "Status": STATUS_PROTEIN_EMPTY})
            continue
        rows.append({
            "Genome_ID": gid,
            "Protein_Count": len(lengths),
            "Mean_Length": round(float(pd.Series(lengths).mean()), 2),
            "Median_Length": float(pd.Series(lengths).median()),
            "Min_Length": min(lengths),
            "Max_Length": max(lengths),
            "Total_AA": sum(lengths),
            "Status": STATUS_PROTEIN_OK,
        })
    return rows


def final_protein_lengths_by_genome(root: str | Path, run_id: str,
                                    fasta_dir: str | Path | None = None,
                                    method: str = "b1") -> dict[str, list[int]]:
    """读最终 FASTA，返回 {Genome_ID: [每条唯一有效蛋白的氨基酸长度]}。"""
    suffix = get_protein_fasta_suffix(method)
    root = _root(root)
    export_dir = (Path(fasta_dir).expanduser().resolve() if fasta_dir
                  else root / "runs" / run_id / "export")
    project, paths = _project(root)
    run = next((r for r in project.project_runs if r.run_id == run_id), None)
    if run is None:
        # Phase 6.4：任务式运行按任务目录统计长度分布
        from . import services_project_b1_results as _results

        _stats, lengths = _results.b1_task_protein_data(root, run_id)
        return lengths
    genome_ids = list(run.genome_runs.keys()) if run else []
    result: dict[str, list[int]] = {}
    for gid in genome_ids:
        result[gid] = unique_protein_lengths(read_fasta(export_dir / f"{gid}{suffix}"))
    return result


def write_final_protein_statistics(root: str | Path, run_id: str,
                                   dest: str | Path | None = None,
                                   method: str = "b1") -> Path:
    """写出 `<method>_protein_statistics.tsv`，返回路径。"""
    names = get_protein_output_names(method)
    target = Path(dest) if dest else (_root(root) / "runs" / run_id
                                      / "export" / names["stats_file"])
    target.parent.mkdir(parents=True, exist_ok=True)
    rows = compute_final_protein_statistics(root, run_id, target.parent, method=method)
    pd.DataFrame(rows, columns=list(PROTEIN_STATS_COLUMNS)).to_csv(
        target, sep="\t", index=False, encoding="utf-8")
    return target


def validate_protein_length_filter(min_length: int, max_length: int) -> str:
    """校验长度过滤参数；返回空串表示有效，否则返回错误说明。"""
    if isinstance(min_length, bool) or isinstance(max_length, bool):
        return "长度必须为整数"
    if not isinstance(min_length, int) or not isinstance(max_length, int):
        return "长度必须为整数"
    if min_length <= 0:
        return "最小长度必须为正整数"
    if max_length <= min_length:
        return "最大长度必须大于最小长度"
    return ""


def _is_valid_protein_sequence(seq: str) -> bool:
    """只含标准/常见氨基酸字符且非空即为有效序列。"""
    text = str(seq or "").strip().upper()
    if not text:
        return False
    return set(text) <= set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")


def apply_protein_length_filter(
    root: str | Path, run_id: str, min_length: int, max_length: int,
    fasta_dir: str | Path | None = None, method: str = "b1",
) -> dict[str, Any]:
    """按闭区间 [min_length, max_length] 过滤最终 FASTA，生成过滤文件与统计。

    原始 FASTA 只读、不覆盖；过滤结果写
    `<Genome_ID>.<method>_proteins.filtered.fasta`，B1/B2 互不覆盖。
    不重新执行分析，不改变分类 / 矩阵 / 缓存。
    """
    names = get_protein_output_names(method)
    error = validate_protein_length_filter(min_length, max_length)
    if error:
        raise PanVariomeError(error)
    root = _root(root)
    export_dir = (Path(fasta_dir).expanduser().resolve() if fasta_dir
                  else root / "runs" / run_id / "export")
    export_dir.mkdir(parents=True, exist_ok=True)
    project, paths = _project(root)
    run = next((r for r in project.project_runs if r.run_id == run_id), None)
    genome_ids = list(run.genome_runs.keys()) if run else []

    filtered_paths: dict[str, str] = {}
    stats_rows: list[dict[str, Any]] = []
    length_rows: dict[str, list[int]] = {}
    for gid in genome_ids:
        src = export_dir / f"{gid}{names['fasta_suffix']}"
        base = {
            "Genome_ID": gid, "Original_Count": "", "Retained_Count": "",
            "Removed_Count": "", "Retained_Percentage": "", "Min_Length": "",
            "Max_Length": "", "Status": STATUS_PROTEIN_FILTER_NO_FASTA,
        }
        if not src.is_file():
            stats_rows.append(base)
            length_rows[gid] = []
            continue
        try:
            fasta = read_fasta(src)
        except Exception:  # noqa: BLE001
            stats_rows.append(base)
            length_rows[gid] = []
            continue
        seen_ids: set[str] = set()
        pairs: list[tuple[str, str]] = []
        for ident, seq in zip(fasta.ids, fasta.seqs):
            key = str(ident).strip()
            if not key or key in seen_ids:
                continue
            seen_ids.add(key)
            pairs.append((key, str(seq)))
        original = len(pairs)
        valid: list[tuple[str, str, int]] = []
        invalid = 0
        for ident, seq in pairs:
            text = str(seq).strip()
            if not _is_valid_protein_sequence(text):
                invalid += 1
                continue
            valid.append((ident, text, len(text)))
        retained = [(i, s) for i, s, length in valid
                    if min_length <= length <= max_length]
        retained_lengths = [length for _, _, length in valid
                            if min_length <= length <= max_length]
        status = STATUS_PROTEIN_OK if valid else STATUS_PROTEIN_EMPTY
        if invalid and not valid:
            status = STATUS_PROTEIN_INVALID
        stats_rows.append({
            "Genome_ID": gid,
            "Original_Count": original,
            "Retained_Count": len(retained),
            "Removed_Count": original - len(retained),
            "Retained_Percentage": round(100.0 * len(retained) / original, 2) if original else "",
            "Min_Length": min(retained_lengths) if retained_lengths else "",
            "Max_Length": max(retained_lengths) if retained_lengths else "",
            "Status": status,
        })
        length_rows[gid] = retained_lengths
        dest = export_dir / f"{gid}{names['filtered_suffix']}"
        write_fasta([(ident, "", seq) for ident, seq in retained], dest, width=60)
        filtered_paths[gid] = str(dest)
    filter_stats_path = export_dir / names["filter_stats_file"]
    pd.DataFrame(stats_rows, columns=list(PROTEIN_FILTER_STATS_COLUMNS)).to_csv(
        filter_stats_path, sep="\t", index=False, encoding="utf-8")
    filtered_stats_rows: list[dict[str, Any]] = []
    for row in stats_rows:
        if not row.get("Retained_Count"):
            filtered_stats_rows.append({
                "Genome_ID": row["Genome_ID"], "Protein_Count": "", "Mean_Length": "",
                "Median_Length": "", "Min_Length": "", "Max_Length": "", "Total_AA": "",
                "Status": row.get("Status", STATUS_PROTEIN_FILTER_NO_FASTA),
            })
            continue
        lengths = length_rows[row["Genome_ID"]]
        series = pd.Series(lengths)
        filtered_stats_rows.append({
            "Genome_ID": row["Genome_ID"], "Protein_Count": len(lengths),
            "Mean_Length": round(float(series.mean()), 2),
            "Median_Length": float(series.median()),
            "Min_Length": min(lengths), "Max_Length": max(lengths),
            "Total_AA": int(series.sum()), "Status": STATUS_PROTEIN_OK,
        })
    return {
        "ok": True, "method": normalize_protein_method(method),
        "min_length": min_length, "max_length": max_length,
        "filtered_fasta": filtered_paths, "lengths_by_genome": length_rows,
        "filter_stats": stats_rows, "protein_stats": filtered_stats_rows,
        "filter_stats_path": str(filter_stats_path),
    }


def _figure_data_uri(fig: Any) -> str:
    """把 matplotlib Figure 渲染成 base64 PNG data URI。"""
    from . import charts

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def _enhance_html_with_protein_stats(
    html_path: Path, root: str | Path, run_id: str,
    fasta_dir: str | Path,
) -> None:
    """在导出的 B1 HTML 副本中注入最终蛋白统计（两图 + 表）。"""
    from . import charts

    if not html_path.is_file():
        return
    try:
        rows = compute_final_protein_statistics(root, run_id, fasta_dir)
        lengths = final_protein_lengths_by_genome(root, run_id, fasta_dir)
        count_fig = charts.b1_protein_count_figure(rows)
        length_fig = charts.b1_protein_length_box_figure(lengths)
        count_img = _figure_data_uri(count_fig)
        length_img = _figure_data_uri(length_fig)
        header = "".join(f"<th>{html_lib.escape(c)}</th>" for c in PROTEIN_STATS_COLUMNS)
        body = "".join(
            "<tr>" + "".join(f"<td>{html_lib.escape(str(r.get(c, '')))}</td>"
                             for c in PROTEIN_STATS_COLUMNS) + "</tr>"
            for r in rows)
        section = (
            "<h2>Final Protein Statistics（来自最终导出的 B1 FASTA）</h2>"
            "<p>统计直接读取 &lt;Genome_ID&gt;.b1_proteins.fasta；不使用 candidates.fasta，"
            "不从 sequence_hits.tsv 推算，不按 RBH_Status 再筛选。</p>"
            f"<figure><img alt='Final B1 Protein Count' src='{count_img}'>"
            "<figcaption>各 Genome 最终 B1 蛋白数（降序）</figcaption></figure>"
            f"<figure><img alt='Protein Length Distribution' src='{length_img}'>"
            "<figcaption>各 Genome 最终 B1 蛋白长度分布（箱线图）</figcaption></figure>"
            f"<table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table>"
        )
        # 若已生成长度过滤统计，附加过滤表
        filter_tsv = Path(fasta_dir) / B1_PROTEIN_FILTER_STATS_FILE
        if filter_tsv.is_file():
            try:
                fdf = pd.read_csv(filter_tsv, sep="\t", dtype=str, keep_default_na=False)
                if len(fdf):
                    fheader = "".join(f"<th>{html_lib.escape(c)}</th>"
                                      for c in PROTEIN_FILTER_STATS_COLUMNS if c in fdf)
                    fbody = "".join(
                        "<tr>" + "".join(
                            f"<td>{html_lib.escape(str(r.get(c, '')))}</td>"
                            for c in PROTEIN_FILTER_STATS_COLUMNS if c in fdf) + "</tr>"
                        for _, r in fdf.iterrows())
                    section += ("<h2>Filtered Protein Statistics</h2>"
                                f"<table><thead><tr>{fheader}</tr></thead>"
                                f"<tbody>{fbody}</tbody></table>")
            except Exception:  # noqa: BLE001
                pass
        doc = html_path.read_text(encoding="utf-8")
        doc = doc.replace("</body>", section + "</body>")
        html_path.write_text(doc, encoding="utf-8", newline="\n")
    except Exception:  # noqa: BLE001 - HTML 增强失败不应破坏导出主流程
        pass


def _b1_readme(tables: Mapping[str, Any], report: Mapping[str, Any],
               copied: Mapping[str, str], missing: Sequence[str],
               candidate_strategy: str | None = None) -> str:
    """导出说明：只描述真实产物，不伪造不存在的文件。"""
    from panvariome import __version__

    if candidate_strategy is None:
        config_params = dict((report.get("config") or {}).get("params") or {})
        candidate_strategy = b1_candidate_strategy_from_mapping(config_params)
    else:
        candidate_strategy = b1_candidate_strategy_from_mapping(
            {"candidate_strategy": candidate_strategy})
    strategy_label = b1_candidate_strategy_label(candidate_strategy)
    if candidate_strategy == B1_CANDIDATE_STRATEGY_STRICT:
        candidate_definition = (
            "Strict_RBH only; Strict_RBH requires Reverse_Best_Hit == "
            "Forward_Reference_ID (not merely within the same family) and reverse "
            "quality passed; one reference may match multiple candidates.")
        candidate_matrix_definition = "only Strict_RBH relations."
    else:
        candidate_definition = (
            "Strict_RBH + Non_RBH_Family only; excludes Non_RBH_NonFamily, "
            "Reverse_Unresolved, Reverse_Low_Quality and Forward_Only.")
        candidate_matrix_definition = "Strict_RBH and Non_RBH_Family relations."

    lines: list[str] = []
    lines.append("PanHomo B1 Results Export")
    lines.append(f"Software Version: {__version__}")
    lines.append(f"Run ID: {report.get('run', {}).get('run_id', '')}")
    config = report.get("config") or {}
    dataset = report.get("reference_dataset") or {}
    labels = dataset.get("labels") or []
    files = dataset.get("files") or []
    lines.append(f"Reference Species: {labels[0] if labels else config.get('reference_proteome_label', 'NA')}")
    lines.append(f"Reference Proteome: {config.get('reference_proteome', 'NA')}")
    lines.append(f"Family Reference: {', '.join(str(f) for f in files) if files else 'NA'}")
    lines.append(f"Candidate Strategy: {strategy_label}")
    lines.append("")
    lines.append("Genomes and analysis status:")
    for genome in tables.get("genomes") or ():
        gid = genome.get("genome_id", "")
        status = (report.get("genomes") or {}).get(gid, {}).get("status", "NA")
        lines.append(f"  - {gid}: {status}")
    if not tables.get("genomes"):
        lines.append("  - NA")
    lines.append("")
    lines.append("Exported files:")
    for name, path in sorted(copied.items()):
        lines.append(f"  - {name}: {Path(path).name}")
    lines.append("")
    lines.append("Statistical units:")
    lines.append("  - Relationship: one Forward_Reference_ID -> Target_ID relation (deduplicated by Genome_ID + Family + Forward_Reference_ID + Target_ID).")
    lines.append("  - Protein: unique Target_ID (falls back to Protein_ID when Target_ID is empty).")
    lines.append("  - Gene: unique Gene_ID; rows with empty Gene_ID are never counted as genes.")
    lines.append("")
    lines.append("Definitions:")
    lines.append("  - Strict RBH: RBH_Status == Strict_RBH (Reverse_Best_Hit == Forward_Reference_ID and reverse quality passed; one reference may match multiple candidates; forward best and bidirectional uniqueness are not required).")
    lines.append(f"  - Family Candidate: {candidate_definition}")
    lines.append("")
    lines.append("Gene presence matrices (Family + Gene_ID rows x Genome_ID columns):")
    lines.append("  - strict_rbh_presence_matrix.tsv: only Strict_RBH relations.")
    lines.append(f"  - candidate_presence_matrix.tsv: {candidate_matrix_definition}")
    lines.append("  - 1 = the analyzed genome has at least one matching Gene_ID.")
    lines.append("  - 0 = the genome was analyzed successfully but the gene was not detected.")
    lines.append("  - 空字符串（empty cell）= the genome was not run, failed, cancelled, or has no usable results.")
    lines.append("")
    lines.append("Gene_ID handling: proteins without Gene_ID are counted in protein-level statistics but excluded from every Unique Gene Count and from gene presence matrices.")
    lines.append("Failed / not-run genomes: never converted to zero; their statistics are 'Not available' and matrix cells are empty.")
    lines.append("")
    checks = report.get("matrix_checks") or []
    lines.append("Matrix checks:")
    if checks:
        for warning in checks:
            lines.append(f"  - WARNING: {warning}")
    else:
        lines.append("  - PASS: Strict RBH Gene Set is a subset of Candidate Gene Set.")
    lines.append("")
    lines.append("Final protein statistics:")
    lines.append("  - b1_protein_statistics.tsv: per-genome protein count and length summary computed directly from <Genome_ID>.b1_proteins.fasta.")
    lines.append("  - Status Not Available = FASTA missing or unreadable; Empty = analyzed but no valid sequences; OK = statistics computed.")
    lines.append("  - <Genome_ID>.b1_proteins.filtered.fasta: optional length-filtered copy of the original FASTA (original FASTA is never modified).")
    lines.append("  - b1_protein_filter_statistics.tsv: per-genome original/retained/removed counts for the applied length range.")
    lines.append("")
    lines.append("Old vs new matrices:")
    lines.append("  - family_presence_matrix.tsv: legacy Family x Genome, any forward hit = 1.")
    lines.append("  - family_gene_matrix.tsv: legacy Reference_ID x Genome matrix, not a target Gene_ID matrix.")
    lines.append("  - strict_rbh_presence_matrix.tsv / candidate_presence_matrix.tsv: new Family + Gene_ID x Genome matrices.")
    if missing:
        lines.append("")
        lines.append("Not present in this run (not created as fake results):")
        for name in missing:
            lines.append(f"  - {name}")
    lines.append("")
    return "\n".join(lines)


def export_b1_results(root: str | Path, run_id: str,
                      export_dir: str | Path | None = None) -> dict[str, Any]:
    project, paths = _project(root)
    target = Path(export_dir).expanduser().resolve() if export_dir else (
        paths.run_root(run_id) / "export")
    target.mkdir(parents=True, exist_ok=True)
    tables = b1_result_tables(root, run_id)
    report = tables.get("project_report") or {}

    written: dict[str, str] = {}
    table_map = {
        "hit_details": "b1_hit_details.tsv",
        "presence_matrix": "b1_presence_matrix.tsv",
        "gene_matrix": "b1_gene_matrix.tsv",
        "genome_statistics": "b1_genome_statistics.tsv",
        "strict_rbh_matrix": B1_MATRIX_STRICT_NAME,
        "candidate_matrix": B1_MATRIX_CANDIDATE_NAME,
    }
    for key, filename in table_map.items():
        dest = target / filename
        pd.DataFrame(tables.get(key) or []).to_csv(
            dest, sep="\t", index=False, encoding="utf-8")
        written[key] = str(dest)

    copied: dict[str, str] = {filename: path
                              for path, filename in ((v, k) for k, v in written.items())}
    missing: list[str] = []
    summary_dir = paths.project_summary(run_id)
    optional_sources: dict[str, Path | None] = {
        "project_family_report.json": summary_dir / "project_family_report.json",
        "family_summary.tsv": None,
        "sequence_hits.tsv": None,
        "family_members.tsv": None,
        MATRIX_METADATA_NAME: summary_dir / MATRIX_METADATA_NAME,
    }
    genome_dirs = [paths.run_genome_results(run_id, str(g.get("genome_id") or ""))
                   for g in tables.get("genomes") or ()]
    for name in ("family_summary.tsv", "sequence_hits.tsv", "family_members.tsv"):
        found: Path | None = None
        for gdir in genome_dirs:
            candidates = [gdir / name, gdir / "references" / name]
            candidates.extend(sorted(gdir.glob(f"references/*/{name}")))
            for candidate in candidates:
                if candidate.is_file():
                    found = candidate
                    break
            if found is not None:
                break
        if found is not None:
            optional_sources[name] = found
    for name, source in optional_sources.items():
        if source is None or not Path(source).is_file():
            missing.append(name)
            continue
        dest = target / name
        dest.write_bytes(Path(source).read_bytes())
        copied[name] = str(dest)

    fasta_by_genome: dict[str, str] = {}
    snapshot_by_id = {str(row.get("genome_id") or ""): row
                      for row in sp.project_snapshot(root).get("genomes") or []}
    for genome in tables.get("genomes") or ():
        gid = str(genome.get("genome_id") or "")
        prep_row = snapshot_by_id.get(gid) or {}
        prep_status = str(prep_row.get("preparation") or "")
        if prep_status in (sp.STATUS_STALE, sp.STATUS_FAILED):
            raise PanVariomeError(
                f"Genome {gid} 的 Preparation 状态为 {prep_status}，"
                "不能导出旧 prepared 蛋白；请重新运行 Preparation")
        ids = sorted({str(row.get("Protein_ID") or "")
                      for row in tables.get("hit_details") or ()
                      if str(row.get("Genome_ID") or "") == gid and row.get("Protein_ID")})
        source = paths.genome_prepared(gid) / "proteins.fasta"
        if not source.is_file() or not ids:
            continue
        data = dict(read_fasta(source).items())
        records = [(pid, "", data[pid]) for pid in ids if pid in data]
        if not records:
            continue
        dest = target / f"{gid}.b1_proteins.fasta"
        write_fasta(records, dest, width=60)
        fasta_by_genome[gid] = str(dest)

    # 最终蛋白统计：直接读刚导出的 FASTA，不从 hits 推算
    protein_stats_path = write_final_protein_statistics(root, run_id, target / B1_PROTEIN_STATISTICS_FILE)
    written["protein_statistics"] = str(protein_stats_path)
    copied[B1_PROTEIN_STATISTICS_FILE] = str(protein_stats_path)

    # 已生成的长度过滤产物（若存在）随导出包一起带走，不重新计算
    source_export = _root(root) / "runs" / run_id / "export"
    if source_export.resolve() != target.resolve():
        for src in sorted(source_export.glob(f"*{PROTEIN_FILTERED_FASTA_SUFFIX}")):
            dest = target / src.name
            dest.write_bytes(src.read_bytes())
            copied[src.name] = str(dest)
        filter_stats_src = source_export / B1_PROTEIN_FILTER_STATS_FILE
        if filter_stats_src.is_file():
            dest = target / B1_PROTEIN_FILTER_STATS_FILE
            dest.write_bytes(filter_stats_src.read_bytes())
            copied[B1_PROTEIN_FILTER_STATS_FILE] = str(dest)

    reports: dict[str, str] = {}
    for name, source in (tables.get("reports") or {}).items():
        src = Path(source)
        if src.is_file():
            dest = target / src.name
            dest.write_bytes(src.read_bytes())
            if name == "project_family_report.html":
                _enhance_html_with_protein_stats(dest, root, run_id, target)
            reports[name] = str(dest)
            copied[src.name] = str(dest)
    readme = target / "README.txt"
    candidate_strategy = b1_candidate_strategy_from_mapping(
        dict((report.get("config") or {}).get("params") or {}))
    readme.write_text(
        _b1_readme(tables, report, copied, missing,
                   candidate_strategy=candidate_strategy),
        encoding="utf-8")
    copied["README.txt"] = str(readme)
    return {"ok": True, "export_dir": str(target), "tables": written,
            "homolog_proteins": fasta_by_genome, "reports": reports,
            "copied_files": copied, "missing_files": missing, "readme": str(readme)}


__all__ = [
    "B1_PARAM_FIELDS", "B1_REPORT_FILES", "B1_CONFIG_VERSION",
    "B1_TASK_SCHEMA_VERSION", "B1_TASK_STATUSES", "B1_CACHE_SCHEMA_VERSION",
    "B1_CANDIDATE_STRATEGY_FAMILY", "B1_CANDIDATE_STRATEGY_STRICT",
    "B1_CANDIDATE_STRATEGY_LEGACY_STRICT",
    "B1_CANDIDATE_STRATEGY_DEFAULT", "B1_CANDIDATE_STRATEGY_OPTIONS",
    "B1_REMOVED_FORWARD_THRESHOLDS", "B1_REMOVED_REVERSE_THRESHOLDS",
    "B1_REMOVED_THRESHOLD_FIELDS",
    "normalize_b1_candidate_strategy", "b1_candidate_strategy_from_mapping",
    "candidate_statuses_for_strategy", "b1_candidate_strategy_label",
    "b1_candidate_strategy_from_payload",
    "FAMILY_FASTA_SUFFIXES", "validate_b1_families",
    "B1FamilyGenomeTask", "B1Task", "b1_task_id", "build_b1_family_genome_tasks",
    "run_single_b1_task", "run_b1_tasks",
    "run_b1_single_family",
    "write_b1_run_info", "B1_RUN_INFO_FILE", "B1_RUN_STATUSES",
    "generate_b1_run_report", "B1_RUN_SUMMARY_DIR",
    "run_b1_family_genome_task", "run_b1_family_genome_batch",
    "b1_task_fingerprint", "validate_b1_cache", "load_b1_batch", "b1_batch_history",
    "STATUS_NOT_RUN", "STATUS_QUEUED", "STATUS_RUNNING",
    "STATUS_COMPLETED", "STATUS_FAILED", "STATUS_CANCELLED", "STATUS_PARTIAL",
    "RBH_FILTER_LABELS", "RBH_FILTER_STATUSES", "RBH_COLUMN",
    "has_rbh_column", "filter_rows_by_rbh",
    "B1_PROTEIN_STATISTICS_FILE", "PROTEIN_STATS_COLUMNS",
    "normalize_protein_method", "get_protein_fasta_suffix",
    "get_protein_output_names", "unique_protein_lengths",
    "compute_final_protein_statistics", "final_protein_lengths_by_genome",
    "write_final_protein_statistics", "validate_protein_length_filter",
    "apply_protein_length_filter", "PROTEIN_FILTER_STATS_COLUMNS",
    "PROTEIN_FILTERED_FASTA_SUFFIX", "B1_PROTEIN_FILTER_STATS_FILE",
    "validate_b1_reference", "b1_config", "save_b1_config",
    "prepared_genomes", "b1_history", "b1_result_tables",
    "export_b1_results", "run_b1_task",
]

"""B1 Family × Genome 批次结果汇总、矩阵与 CSV 导出。"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.family.sequence_search import (
    RBH_FORWARD_ONLY, RBH_LOW_QUALITY, RBH_NON_FAMILY,
    RBH_NON_FAMILY_MEMBER, RBH_STRICT, RBH_UNRESOLVED,
)

from .services_project_b1 import (
    B1_CANDIDATE_STRATEGY_DEFAULT,
    STATUS_PROTEIN_EMPTY,
    STATUS_PROTEIN_NOT_AVAILABLE,
    STATUS_PROTEIN_OK,
    b1_candidate_strategy_from_payload,
    candidate_statuses_for_strategy,
    load_b1_batch,
    unique_protein_lengths,
)
from panvariome.pangenome.fasta import read_fasta

TASK_SUMMARY_COLUMNS: tuple[str, ...] = (
    "batch_run_id", "task_id", "family_id", "family_name", "genome_id",
    "genome_name", "task_status", "result_status", "error_message",
    "result_directory", "candidate_count", "strict_rbh_count",
    "non_rbh_family_count", "non_rbh_nonfamily_count",
    "reverse_unresolved_count", "reverse_low_quality_count",
    "forward_only_count",
)
TASK_STATUS_COLUMNS: tuple[str, ...] = (
    "task_id", "family_id", "family_name", "genome_id", "task_status",
    "candidate_count", "strict_rbh_count", "result_directory",
    "cache_status", "error_message", "start_time", "finish_time",
)
CANDIDATE_COLUMNS: tuple[str, ...] = (
    "task_id", "Family_ID", "Family_Name", "Genome_ID", "Gene_ID",
    "Reference_Family_Gene_ID", "Forward_Evalue", "Forward_Identity",
    "Forward_Query_Coverage", "Forward_Subject_Coverage",
    "Reverse_Best_Hit_ID", "Reverse_Evalue", "Reverse_Bitscore",
    "Reverse_Identity", "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
    "RBH_Status", "Homology_Class",
)
EXPORT_FILES: dict[str, str] = {
    "task_summary": "b1_family_genome_summary.csv",
    "candidate_details": "b1_candidate_details.csv",
    "strict_matrix": "b1_strict_rbh_presence_matrix.csv",
    "candidate_matrix": "b1_candidate_presence_matrix.csv",
    "task_status": "b1_task_status.csv",
}
_ACTIVE_OK = {"success", "cached"}


@dataclass(slots=True)
class B1BatchResults:
    batch_run_id: str
    task_summary: pd.DataFrame
    candidate_details: pd.DataFrame
    strict_matrix: pd.DataFrame
    candidate_matrix: pd.DataFrame
    task_status: pd.DataFrame = None  # type: ignore[assignment]
    candidate_strategy: str = B1_CANDIDATE_STRATEGY_DEFAULT

    def __post_init__(self) -> None:
        if self.task_status is None:
            self.task_status = pd.DataFrame(columns=TASK_STATUS_COLUMNS)


def _read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                       encoding="utf-8-sig")


def _candidate_file(task: Mapping[str, Any]) -> Path | None:
    raw = str(task.get("result_dir") or "")
    if not raw:
        return None
    base = Path(raw)
    for name in ("annotated_results.tsv", "family_members.tsv"):
        path = base / name
        if path.is_file():
            return path
    return None


def _empty_details() -> pd.DataFrame:
    return pd.DataFrame(columns=CANDIDATE_COLUMNS)


def _normalize_details(raw: pd.DataFrame, task: Mapping[str, Any]) -> pd.DataFrame:
    def pick(*names: str) -> pd.Series:
        for name in names:
            if name in raw.columns:
                return raw[name].astype(str)
        return pd.Series([""] * len(raw), index=raw.index, dtype=str)

    out = pd.DataFrame({
        "task_id": str(task.get("task_id") or ""),
        "Family_ID": str(task.get("family_id") or ""),
        "Family_Name": str(task.get("family_name") or ""),
        "Genome_ID": str(task.get("genome_id") or ""),
        "Gene_ID": pick("Gene_ID", "Protein_ID"),
        "Reference_Family_Gene_ID": pick("Reference_ID", "Forward_Reference_ID"),
        "Forward_Evalue": pick("Forward_E_value", "E_value"),
        "Forward_Identity": pick("Forward_Identity", "Identity"),
        "Forward_Query_Coverage": pick("Forward_Query_Coverage", "Query_Coverage"),
        "Forward_Subject_Coverage": pick("Forward_Subject_Coverage", "Subject_Coverage"),
        "Reverse_Best_Hit_ID": pick("Reverse_Best_Hit"),
        "Reverse_Evalue": pick("Reverse_E_value"),
        "Reverse_Bitscore": pick("Reverse_Bitscore"),
        "Reverse_Identity": pick("Reverse_Identity"),
        "Reverse_Query_Coverage": pick("Reverse_Query_Coverage"),
        "Reverse_Subject_Coverage": pick("Reverse_Subject_Coverage"),
        "RBH_Status": pick("RBH_Status"),
        "Homology_Class": pick("Homology_Class"),
    })
    return out.loc[:, CANDIDATE_COLUMNS]


def _counts(details: pd.DataFrame) -> dict[str, int]:
    status = details["RBH_Status"].astype(str)
    return {
        "candidate_count": int(len(details)),
        "strict_rbh_count": int((status == RBH_STRICT).sum()),
        "non_rbh_family_count": int((status == RBH_NON_FAMILY_MEMBER).sum()),
        "non_rbh_nonfamily_count": int((status == RBH_NON_FAMILY).sum()),
        "reverse_unresolved_count": int((status == RBH_UNRESOLVED).sum()),
        "reverse_low_quality_count": int((status == RBH_LOW_QUALITY).sum()),
        "forward_only_count": int((status == RBH_FORWARD_ONLY).sum()),
    }


def _result_for_task(task: Mapping[str, Any]) -> tuple[str, pd.DataFrame, str]:
    status = str(task.get("status") or "pending")
    if status not in _ACTIVE_OK:
        return status, _empty_details(), str(task.get("error") or "")
    path = _candidate_file(task)
    if path is None:
        return "incomplete", _empty_details(), "缺少 annotated_results.tsv / family_members.tsv"
    try:
        raw = _read_tsv(path)
    except Exception as exc:  # noqa: BLE001
        return "incomplete", _empty_details(), f"结果文件无法解析：{exc}"
    missing = [c for c in ("Gene_ID", "RBH_Status") if c not in raw.columns]
    if missing:
        return ("incomplete", _empty_details(),
                "结果文件缺少必要列：" + ", ".join(missing))
    details = _normalize_details(raw, task)
    if details.empty:
        return "ok", details, ""
    return "ok", details, ""


def _matrix(
    task_summary: pd.DataFrame, *, candidate: bool,
    candidate_strategy: str = B1_CANDIDATE_STRATEGY_DEFAULT,
) -> pd.DataFrame:
    families = sorted(set(task_summary["family_name"].astype(str)), key=str.casefold)
    genomes = sorted(set(task_summary["genome_id"].astype(str)), key=str.casefold)
    mat = pd.DataFrame("", index=families, columns=genomes, dtype=object)
    statuses = candidate_statuses_for_strategy(candidate_strategy) if candidate else set()
    for _, row in task_summary.iterrows():
        if row["result_status"] != "ok":
            continue
        family = str(row["family_name"])
        genome = str(row["genome_id"])
        if candidate:
            value = int(
                (int(row["strict_rbh_count"]) if RBH_STRICT in statuses else 0)
                + (int(row["non_rbh_family_count"])
                   if RBH_NON_FAMILY_MEMBER in statuses else 0)
            ) > 0
        else:
            value = int(row["strict_rbh_count"]) > 0
        mat.at[family, genome] = "1" if value else "0"
    mat.index.name = "Family"
    return mat


def aggregate_b1_batch(root: str | Path, batch_run_id: str) -> B1BatchResults:
    """汇总一个 B1 批次，生成汇总表、明细表、两种 presence matrix 和任务状态表。"""
    payload = load_b1_batch(root, batch_run_id)
    candidate_strategy = b1_candidate_strategy_from_payload(payload)
    tasks = list(payload.get("tasks") or ())
    summary_rows: list[dict[str, Any]] = []
    detail_frames: list[pd.DataFrame] = []
    status_rows: list[dict[str, Any]] = []
    for task in tasks:
        result_status, details, parse_error = _result_for_task(task)
        counts = _counts(details)
        error = str(task.get("error") or parse_error or "")
        summary_rows.append({
            "batch_run_id": batch_run_id,
            "task_id": str(task.get("task_id") or ""),
            "family_id": str(task.get("family_id") or ""),
            "family_name": str(task.get("family_name") or ""),
            "genome_id": str(task.get("genome_id") or ""),
            "genome_name": str(task.get("genome_id") or ""),
            "task_status": str(task.get("status") or "pending"),
            "result_status": result_status,
            "error_message": error,
            "result_directory": str(task.get("result_dir") or ""),
            **counts,
        })
        status_rows.append({
            "task_id": str(task.get("task_id") or ""),
            "family_id": str(task.get("family_id") or ""),
            "family_name": str(task.get("family_name") or ""),
            "genome_id": str(task.get("genome_id") or ""),
            "task_status": str(task.get("status") or "pending"),
            "candidate_count": counts["candidate_count"],
            "strict_rbh_count": counts["strict_rbh_count"],
            "result_directory": str(task.get("result_dir") or ""),
            "cache_status": (
                "cached" if str(task.get("status")) == "cached"
                else "published" if task.get("cache_fingerprint")
                else "not_cached"),
            "error_message": error,
            "start_time": str(task.get("started_at") or ""),
            "finish_time": str(task.get("finished_at") or ""),
        })
        if not details.empty:
            detail_frames.append(details)

    task_summary = pd.DataFrame(summary_rows, columns=TASK_SUMMARY_COLUMNS)
    if not task_summary.empty:
        task_summary = task_summary.sort_values(
            ["family_name", "genome_id"], key=lambda s: s.str.casefold()
        ).reset_index(drop=True)
    task_status = pd.DataFrame(status_rows, columns=TASK_STATUS_COLUMNS)
    if not task_status.empty:
        task_status = task_status.sort_values(
            ["family_name", "genome_id"], key=lambda s: s.str.casefold()
        ).reset_index(drop=True)
    details = (pd.concat(detail_frames, ignore_index=True)
               if detail_frames else _empty_details())
    if not details.empty:
        details = details.sort_values(
            ["Family_Name", "Genome_ID", "Gene_ID", "Reference_Family_Gene_ID", "task_id"],
            key=lambda s: s.str.casefold()
        ).reset_index(drop=True)
    strict = _matrix(task_summary, candidate=False)
    candidate = _matrix(task_summary, candidate=True,
                        candidate_strategy=candidate_strategy)
    return B1BatchResults(
        batch_run_id=batch_run_id,
        task_summary=task_summary,
        candidate_details=details,
        strict_matrix=strict,
        candidate_matrix=candidate,
        task_status=task_status,
        candidate_strategy=candidate_strategy,
    )


def export_b1_batch_results(
    root: str | Path, batch_run_id: str,
    export_dir: str | Path | None = None,
) -> dict[str, str]:
    """把批次汇总、明细、矩阵和任务状态导出为稳定 UTF-8 CSV。"""
    result = aggregate_b1_batch(root, batch_run_id)
    target = (Path(export_dir) if export_dir is not None
              else ProjectPaths(root).run_root(batch_run_id) / "exports")
    target.mkdir(parents=True, exist_ok=True)
    paths = {
        "task_summary": target / EXPORT_FILES["task_summary"],
        "candidate_details": target / EXPORT_FILES["candidate_details"],
        "strict_matrix": target / EXPORT_FILES["strict_matrix"],
        "candidate_matrix": target / EXPORT_FILES["candidate_matrix"],
        "task_status": target / EXPORT_FILES["task_status"],
    }
    result.task_summary.to_csv(
        paths["task_summary"], index=False, encoding="utf-8", lineterminator="\n")
    result.candidate_details.to_csv(
        paths["candidate_details"], index=False, encoding="utf-8", lineterminator="\n")
    result.strict_matrix.to_csv(
        paths["strict_matrix"], index=True, index_label="Family",
        encoding="utf-8", lineterminator="\n")
    result.candidate_matrix.to_csv(
        paths["candidate_matrix"], index=True, index_label="Family",
        encoding="utf-8", lineterminator="\n")
    result.task_status.to_csv(
        paths["task_status"], index=False, encoding="utf-8", lineterminator="\n")
    return {key: str(path) for key, path in paths.items()}


# ===========================================================================
# Phase 6.4：任务式运行（B1Run / B1Batch）的结果表
#
# Unified Homology Results 只需要「一个 run_id → 若干张 list[dict] 表」。
# 这里把每个任务目录里的真实产物读成同一套表，按 Family 分行，
# 让多 Family 的结果可以在一张表里一起看。
# ===========================================================================

def _read_tsv_frame(path: Path) -> pd.DataFrame | None:
    if not path.is_file():
        return None
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                           encoding="utf-8-sig")
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return None


def _task_refs_dir(task: Mapping[str, Any]) -> Path:
    """任务目录下的 `references/<Family>/`（成员表与 FASTA 都在这里）。"""
    result_dir = Path(str(task.get("result_dir") or ""))
    refs = result_dir.parent / "references"
    family = str(task.get("family_name") or task.get("family_id") or "")
    candidate = refs / family
    if candidate.is_dir():
        return candidate
    if refs.is_dir():
        subdirs = [p for p in refs.iterdir() if p.is_dir()]
        if subdirs:
            return subdirs[0]
    return candidate


def _numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce").dropna()


def _mean(values: pd.Series | list) -> float | str:
    series = pd.Series(values).dropna() if not isinstance(values, pd.Series) else values
    return round(float(series.mean()), 2) if len(series) else ""


def _length_stats(lengths: list[int]) -> dict[str, Any]:
    if not lengths:
        return {"Protein_Count": 0, "Mean_Length": "", "Median_Length": "",
                "Min_Length": "", "Max_Length": "", "Total_AA": "",
                "Status": STATUS_PROTEIN_EMPTY}
    series = pd.Series(lengths)
    return {
        "Protein_Count": int(len(lengths)),
        "Mean_Length": round(float(series.mean()), 2),
        "Median_Length": float(series.median()),
        "Min_Length": int(min(lengths)),
        "Max_Length": int(max(lengths)),
        "Total_AA": int(sum(lengths)),
        "Status": STATUS_PROTEIN_OK,
    }


def _ok_tasks(payload: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    tasks: list[Mapping[str, Any]] = []
    for task in payload.get("tasks") or ():
        if str(task.get("status") or "") not in _ACTIVE_OK:
            continue
        result_dir = str(task.get("result_dir") or "")
        if result_dir and Path(result_dir).is_dir():
            tasks.append(task)
    return tasks


def _task_protein_length_maps(
    root: str | Path,
    run_id: str,
) -> dict[str, dict[str, int]]:
    """`{Genome_ID: {Protein_ID: 长度}}`，只读任务目录里的 `family_members.fasta`。

    跨 Family 取并集（同一 Protein_ID 保留首次长度），长度口径沿用
    `unique_protein_lengths` 的 `len(seq.strip())`。
    """
    payload = load_b1_batch(root, run_id)
    by_genome: dict[str, dict[str, int]] = {}
    for task in _ok_tasks(payload):
        gid = str(task.get("genome_id") or "")
        fasta_path = _task_refs_dir(task) / "family_members.fasta"
        if not gid or not fasta_path.is_file():
            continue
        bucket = by_genome.setdefault(gid, {})
        for ident, seq in read_fasta(fasta_path).items():
            key = str(ident).strip()
            if key and key not in bucket:
                bucket[key] = len(str(seq).strip())
    return by_genome


def b1_task_protein_data(
    root: str | Path,
    run_id: str,
) -> tuple[list[dict[str, Any]], dict[str, list[int]]]:
    """按 Genome 统计最终成员蛋白数量与长度（只读 `family_members.fasta`）。

    长度口径与 `services_project_b1.compute_final_protein_statistics` 一致：
    以 Protein_ID 去重后的序列长度为准；跨 Family 取并集。
    """
    payload = load_b1_batch(root, run_id)
    by_genome = _task_protein_length_maps(root, run_id)
    order: list[str] = []
    for task in _ok_tasks(payload):
        gid = str(task.get("genome_id") or "")
        if gid and gid not in order:
            order.append(gid)

    declared = [str(g) for g in (payload.get("genome_ids") or ()) if str(g)]
    genome_ids = declared or order
    rows: list[dict[str, Any]] = []
    for gid in genome_ids:
        lengths = list(by_genome.get(gid, {}).values())
        rows.append({"Genome_ID": gid, **_length_stats(lengths)})
    lengths_out = {gid: list(values.values()) for gid, values in by_genome.items()}
    return rows, lengths_out


def b1_task_result_tables(
    root: str | Path,
    run_id: str,
) -> dict[str, list[dict[str, Any]]]:
    """把一次任务式运行的结果读成 Unified Results 需要的表。

    表名与旧 `b1_result_tables()` 保持同名，页面无需分支；多 Family 通过
    `Family` 列与 `family_summary` 的「每 Family 一行」体现。
    """
    payload = load_b1_batch(root, run_id)
    tasks = _ok_tasks(payload)
    protein_rows, _protein_lists = b1_task_protein_data(root, run_id)
    protein_lengths = _task_protein_length_maps(root, run_id)

    hits: list[dict[str, Any]] = []
    family_rows: list[dict[str, Any]] = []
    genome_genes: dict[str, set[str]] = {}
    genome_proteins: dict[str, set[str]] = {}
    genome_families: dict[str, set[str]] = {}
    genome_rel: dict[str, int] = {}
    genome_align: dict[str, list[float]] = {}

    for task in tasks:
        gid = str(task.get("genome_id") or "")
        family = str(task.get("family_name") or task.get("family_id") or "")
        results_dir = Path(str(task["result_dir"]))
        refs_dir = _task_refs_dir(task)
        annot = _read_tsv_frame(results_dir / "annotated_results.tsv")
        if annot is None:
            annot = _read_tsv_frame(results_dir / "sequence_hits.tsv")
        members = _read_tsv_frame(refs_dir / "family_members.tsv")

        source = members if members is not None else annot
        genes: set[str] = set()
        proteins: set[str] = set()
        if source is not None and not source.empty:
            if "Gene_ID" in source:
                genes = {str(x).strip() for x in source["Gene_ID"] if str(x).strip()}
            if "Protein_ID" in source:
                proteins = {str(x).strip() for x in source["Protein_ID"] if str(x).strip()}
        relationships = int(len(annot)) if annot is not None else int(len(members or ()))
        alignment = (_numeric(annot["Alignment_Length"])
                     if annot is not None and "Alignment_Length" in annot
                     else pd.Series(dtype=float))

        lengths = [protein_lengths.get(gid, {}).get(pid, 0) for pid in proteins]
        # 上面按 Protein_ID 取长度；FASTA 里没有的记为 0，统计时剔除
        family_lengths = [int(x) for x in lengths if x]
        stats = _length_stats(family_lengths)
        family_rows.append({
            "Family": family,
            "Genome_ID": gid,
            "Gene_Count": int(len(genes)),
            "Protein_Count": int(len(proteins)),
            "Candidate_Relationships": relationships,
            "Mean_Alignment_Length": _mean(alignment),
            "Proteins_With_Length": stats["Protein_Count"],
            "Mean_Protein_Length": stats["Mean_Length"],
            "Median_Protein_Length": stats["Median_Length"],
            "Min_Protein_Length": stats["Min_Length"],
            "Max_Protein_Length": stats["Max_Length"],
            "Total_AA": stats["Total_AA"],
            "Protein_Status": stats["Status"],
        })

        genome_genes.setdefault(gid, set()).update(genes)
        genome_proteins.setdefault(gid, set()).update(proteins)
        genome_families.setdefault(gid, set()).add(family)
        genome_rel[gid] = genome_rel.get(gid, 0) + relationships
        genome_align.setdefault(gid, []).extend(alignment.tolist())

        if annot is not None and not annot.empty:
            frame = annot.copy()
            if "Family" not in frame or not str(frame["Family"].iloc[0] or "").strip():
                frame["Family"] = family
            if "Genome_ID" not in frame or not str(frame["Genome_ID"].iloc[0] or "").strip():
                frame["Genome_ID"] = gid
            if "Protein_ID" in frame:
                mapping = protein_lengths.get(gid, {})
                frame["Protein_Length"] = frame["Protein_ID"].map(
                    lambda pid: mapping.get(str(pid).strip(), ""))
            hits.extend(frame.to_dict("records"))

    family_rows.sort(key=lambda row: (str(row["Family"]).casefold(), row["Genome_ID"]))
    genome_rows: list[dict[str, Any]] = []
    for gid in sorted(genome_genes):
        lengths = list(protein_lengths.get(gid, {}).values())
        genome_rows.append({
            "Genome_ID": gid,
            "Family_Count": len(genome_families.get(gid, set())),
            "Gene_Count": len(genome_genes[gid]),
            "Protein_Count": len(genome_proteins[gid]),
            "Candidate_Relationships": genome_rel.get(gid, 0),
            "Mean_Alignment_Length": _mean(pd.Series(genome_align.get(gid, []))),
            "Mean_Protein_Length": _mean(pd.Series(lengths)),
        })

    tables: dict[str, list[dict[str, Any]]] = {
        "hit_details": hits,
        "family_summary": family_rows,
        "genome_statistics": genome_rows,
        "protein_statistics": protein_rows,
    }

    # 矩阵优先读运行级 project_summary（B1Run 有）；B1Batch 没有则用批次聚合结果。
    summary_dir = ProjectPaths(root).run_root(run_id) / "project_summary"
    for key, name in (
        ("presence_matrix", "family_presence_matrix.tsv"),
        ("gene_matrix", "family_gene_matrix.tsv"),
        ("strict_rbh_matrix", "strict_rbh_presence_matrix.tsv"),
        ("candidate_matrix", "candidate_presence_matrix.tsv"),
    ):
        frame = _read_tsv_frame(summary_dir / name)
        if frame is not None and not frame.empty:
            tables[key] = frame.to_dict("records")
    if "strict_rbh_matrix" not in tables:
        try:
            aggregated = aggregate_b1_batch(root, run_id)
            for key, frame in (("strict_rbh_matrix", aggregated.strict_matrix),
                               ("candidate_matrix", aggregated.candidate_matrix)):
                if frame is not None and not frame.empty:
                    tables[key] = frame.reset_index().to_dict("records")
        except Exception:  # noqa: BLE001 - 矩阵失败不影响其它表
            pass
    return tables


__all__ = [
    "TASK_SUMMARY_COLUMNS", "TASK_STATUS_COLUMNS", "CANDIDATE_COLUMNS",
    "EXPORT_FILES", "B1BatchResults", "aggregate_b1_batch",
    "export_b1_batch_results",
    "b1_task_result_tables", "b1_task_protein_data",
]

"""项目级统一鉴定结果管理：只读汇总 B1/B2 的真实历史与产物。

不重算任何鉴定结果；导出委托给各方法自己的 export 接口。
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

from panvariome.core.exceptions import PanVariomeError

from . import services_project_b1 as b1
from . import services_project_b1_history as b1_history
from . import services_project_b1_results as b1_results
from . import services_project_b2 as b2

METHOD_LABELS: dict[str, str] = {
    "b1": "Gene Family / B1 Sequence",
    "b2": "Pfam HMM / B2",
}
METHOD_KEYS = tuple(METHOD_LABELS)


def _b1_task_rows(root: str | Path) -> list[dict[str, Any]]:
    """把任务式运行（B1Run / B1Batch）映射成旧 history 的行结构。"""
    rows: list[dict[str, Any]] = []
    for entry in b1_history.list_b1_runs(root):
        if entry.get("kind") == b1_history.KIND_LEGACY:
            continue
        status = str(entry.get("status") or "")
        genomes = [{
            "genome_id": gid,
            "status": status,
            "display_status": str(entry.get("display_status") or ""),
            "n_hits": None,          # 任务记录不含命中数，选中详情里再算
            "error": "",
            "results_available": status in (b1_history.STATUS_COMPLETED,
                                            b1_history.STATUS_COMPLETED_WITH_ERRORS),
        } for gid in entry.get("genome_ids") or ()]
        rows.append({
            "run_id": str(entry.get("run_id") or ""),
            "status": status,
            "display_status": str(entry.get("display_status") or ""),
            "created_at": str(entry.get("created_at") or ""),
            "completed_at": str(entry.get("completed_at") or ""),
            "genomes": genomes,
            "reports": dict(entry.get("report_paths") or {}),
            "_kind": str(entry.get("kind") or ""),
            "_families": list(entry.get("family_labels") or ()),
        })
    return rows


def _history(root: str | Path, method: str) -> list[dict[str, Any]]:
    if method == "b1":
        return list(b1.b1_history(root)) + _b1_task_rows(root)
    if method == "b2":
        return b2.b2_history(root)
    raise PanVariomeError(f"未知鉴定方法：{method}")


def _export(root: str | Path, method: str, run_id: str,
            export_dir: str | Path | None = None) -> dict[str, Any]:
    if method == "b1":
        kind = _b1_kind(root, run_id)
        if kind and kind != b1_history.KIND_LEGACY:
            return b1_results.export_b1_batch_results(root, run_id, export_dir)
        return b1.export_b1_results(root, run_id, export_dir)
    if method == "b2":
        return b2.export_b2_results(root, run_id, export_dir)
    raise PanVariomeError(f"未知鉴定方法：{method}")


def unified_runs(root: str | Path, *, method: str = "all",
                 keyword: str = "") -> list[dict[str, Any]]:
    """把 B1/B2 的 run 汇总成统一视图；`keyword` 只过滤 run_id 与方法名。"""
    wanted = METHOD_KEYS if method in ("all", "") else (method,)
    unknown = [m for m in wanted if m not in METHOD_LABELS]
    if unknown:
        raise PanVariomeError("未知鉴定方法：" + ", ".join(unknown))
    needle = str(keyword or "").strip().lower()
    rows: list[dict[str, Any]] = []
    for key in wanted:
        for run in _history(root, key):
            genomes = list(run.get("genomes") or ())
            known_hits = [int(g["n_hits"]) for g in genomes
                          if isinstance(g.get("n_hits"), int)]
            all_hits_known = bool(genomes) and len(known_hits) == len(genomes)
            families = list(run.get("_families") or ())
            row = {
                "method": key,
                "method_label": METHOD_LABELS[key],
                "run_id": str(run.get("run_id") or ""),
                "kind": str(run.get("_kind") or "legacy_run"),
                "status": str(run.get("status") or ""),
                "display_status": str(run.get("display_status") or ""),
                "created_at": str(run.get("created_at") or ""),
                "completed_at": str(run.get("completed_at") or ""),
                "n_genomes": len(genomes),
                "n_completed": sum(g.get("display_status") == "completed" for g in genomes),
                "n_failed": sum(g.get("display_status") in ("failed", "partial")
                                for g in genomes),
                # 任务式运行不在此处读文件：命中数留空，选中后由详情统计
                "n_hits": sum(known_hits) if all_hits_known else "",
                "n_hits_known": len(known_hits) if all_hits_known else 0,
                "n_families": len(families),
                "families": ", ".join(families),
                "n_reports": len(run.get("reports") or {}),
                "errors": "; ".join(f"{g.get('genome_id')}: {g.get('error')}"
                                    for g in genomes if g.get("error")),
            }
            if needle and needle not in row["run_id"].lower() and (
                    needle not in row["method"].lower()
                    and needle not in row["method_label"].lower()):
                continue
            rows.append(row)
    rows.sort(key=lambda r: (r["created_at"], r["run_id"]))
    return rows


def unified_summary(root: str | Path) -> list[dict[str, Any]]:
    rows = unified_runs(root)
    out: list[dict[str, Any]] = []
    for key in METHOD_KEYS:
        subset = [r for r in rows if r["method"] == key]
        out.append({
            "method": key,
            "method_label": METHOD_LABELS[key],
            "n_runs": len(subset),
            "n_hits": sum(int(r["n_hits"]) for r in subset
                          if isinstance(r.get("n_hits"), int)),
            "n_hits_known": sum(1 for r in subset
                                if isinstance(r.get("n_hits"), int)),
            "n_failed": sum(r["n_failed"] for r in subset),
            "latest_run": subset[-1]["run_id"] if subset else "",
        })
    return out


def _b1_kind(root: str | Path, run_id: str) -> str:
    entry = next((row for row in b1_history.list_b1_runs(root)
                  if row.get("run_id") == run_id), None)
    return str(entry.get("kind") or "") if entry else ""


def method_result_tables(root: str | Path, method: str,
                         run_id: str) -> dict[str, Any]:
    if method == "b1":
        kind = _b1_kind(root, run_id)
        if kind and kind != b1_history.KIND_LEGACY:
            return b1_results.b1_task_result_tables(root, run_id)
        return b1.b1_result_tables(root, run_id)
    if method == "b2":
        return b2.b2_result_tables(root, run_id)
    raise PanVariomeError(f"未知鉴定方法：{method}")


def export_method_results(root: str | Path, method: str, run_id: str,
                          export_dir: str | Path | None = None) -> dict[str, Any]:
    return _export(root, method, run_id, export_dir)


__all__ = [
    "METHOD_LABELS", "METHOD_KEYS", "unified_runs", "unified_summary",
    "method_result_tables", "export_method_results",
]

"""B1 统一历史读取适配层（Phase 6.1，只读）。

三种历史运行统一成一个列表：

* `Run_*`     —— 旧单次运行，数据源是 `project.json` 的 `project_runs`，
                 读取器沿用 `services_project_b1.b1_history()`；
* `B1Batch_*` —— 任务式批次运行，数据源 `runs/<id>/b1_tasks.json`；
* `B1Run_*`   —— 统一后的单次运行，同样是 `b1_tasks.json`，另有 `run_info.json`
                 记录运行级元数据。

设计约束（与任务书一致）：

1. 全程只读：不迁移、不改写、不删除任何历史文件；
2. 不修改旧读取器（`b1_history` / `b1_batch_history`）的语义，本模块只做上层合并；
3. 运行类型不只看目录前缀：优先读 `run_info.json` / `b1_tasks.json` 里的 `kind`，
   前缀仅作兜底；
4. 状态一律由**文件里的真实任务/基因组状态**聚合，不凭目录名猜测，也不把
   「文件损坏/任务没跑完」伪造成成功；
5. 原始字段保留在 `raw` 里（列表视图去掉体积最大的 `tasks`，详情里给全量）。
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping, Sequence

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.core.store import ProjectPaths

from . import services_project_b1 as b1
from .services_cache import cached, file_signature

#: 运行类型
KIND_LEGACY = "legacy_run"      # Run_*
KIND_BATCH = "batch"            # B1Batch_*
KIND_SINGLE = "single"          # B1Run_*
KIND_TASK = "task_run"          # 有 b1_tasks.json 但无法更精确判定

#: 统一状态（与任务终态同一套词表）
STATUS_COMPLETED = "completed"
STATUS_COMPLETED_WITH_ERRORS = "completed_with_errors"
STATUS_FAILED = "failed"
STATUS_CANCELLED = "cancelled"
STATUS_RUNNING = "running"
STATUS_PENDING = "pending"
STATUS_INCOMPLETE = "incomplete"

UNIFIED_STATUSES: tuple[str, ...] = (
    STATUS_COMPLETED, STATUS_COMPLETED_WITH_ERRORS, STATUS_FAILED,
    STATUS_CANCELLED, STATUS_RUNNING, STATUS_PENDING, STATUS_INCOMPLETE,
)

#: 列表项字段（详情在此基础上多 `tasks` / `genomes` / `reports`）
ENTRY_FIELDS: tuple[str, ...] = (
    "run_id", "kind", "source", "status", "display_status",
    "created_at", "completed_at", "family_ids", "family_labels",
    "genome_ids", "n_tasks", "n_genomes", "summary",
    "cache_published_count", "cache_warning_count",
    "report_paths", "path", "task_path", "info_path",
    "error", "warnings", "raw",
)

_DISPLAY = {
    STATUS_COMPLETED: "completed",
    STATUS_COMPLETED_WITH_ERRORS: "partial",
    STATUS_FAILED: "failed",
    STATUS_CANCELLED: "cancelled",
    STATUS_RUNNING: "running",
    STATUS_PENDING: "pending",
    STATUS_INCOMPLETE: "incomplete",
}

_LEGACY_GENOME_TO_BUCKET = {
    "succeeded": "success",
    "failed": "failed",
    "cancelled": "cancelled",
    "canceled": "cancelled",
    "running": "running",
    "preparing": "running",
}

_ZERO_SUMMARY = {"pending": 0, "running": 0, "success": 0, "cached": 0,
                 "failed": 0, "cancelled": 0, "total": 0}


def _read_json_uncached(path: Path) -> tuple[dict[str, Any] | None, str]:
    """读 JSON；失败返回 `(None, 原因)`，不抛异常（历史列表不能被单文件拖垮）。"""
    if not path.is_file():
        return None, f"文件不存在：{path.name}"
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return None, f"{path.name} 无法解析：{type(exc).__name__}: {exc}"
    if not isinstance(data, dict):
        return None, f"{path.name} 顶层不是对象"
    return data, ""


def _read_json(path: Path) -> tuple[dict[str, Any] | None, str]:
    return cached(
        "b1.history_json", str(path), file_signature(path),
        lambda: _read_json_uncached(path), max_entries=256,
    )


def _status_from_summary(summary: Mapping[str, Any]) -> str:
    total = int(summary.get("total") or 0)
    if total <= 0:
        return STATUS_INCOMPLETE
    if int(summary.get("pending") or 0) or int(summary.get("running") or 0):
        return STATUS_INCOMPLETE
    if int(summary.get("cancelled") or 0):
        return STATUS_CANCELLED
    failed = int(summary.get("failed") or 0)
    if failed:
        ok = int(summary.get("success") or 0) + int(summary.get("cached") or 0)
        return STATUS_COMPLETED_WITH_ERRORS if ok else STATUS_FAILED
    return STATUS_COMPLETED


def _normalise_summary(raw: Mapping[str, Any] | None,
                       tasks: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    if not raw:
        return dict(b1._task_summary(list(tasks)))
    summary = dict(_ZERO_SUMMARY)
    for key in summary:
        try:
            summary[key] = int(raw.get(key) or 0)
        except (TypeError, ValueError):
            summary[key] = 0
    return summary


def _legacy_summary(genomes: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    summary = dict(_ZERO_SUMMARY)
    summary["total"] = len(genomes)
    for row in genomes:
        status = str(row.get("status") or "").strip().lower()
        bucket = _LEGACY_GENOME_TO_BUCKET.get(status, "pending")
        summary[bucket] += 1
    return summary


def _report_files(run_root: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for folder in (b1.B1_RUN_SUMMARY_DIR, "reports", "exports"):
        directory = run_root / folder
        try:
            if not directory.is_dir():
                continue
            entries = sorted(directory.iterdir())
        except OSError:
            # 目录无读权限（跨账号/ACL）时跳过，不能让一条记录拖垮整个历史
            continue
        for path in entries:
            try:
                if path.is_file():
                    out[path.name] = str(path)
            except OSError:
                continue
    return out


def _task_kind(run_root: Path, run_id: str, payload: Mapping[str, Any],
               info: Mapping[str, Any]) -> str:
    """先看文件里的 `kind`，再看前缀兜底；绝不只凭目录名。"""
    for source in (info.get("kind"), payload.get("kind")):
        if str(source or "").strip() == "B1Run":
            return KIND_SINGLE
        if str(source or "").strip() == "B1Batch":
            return KIND_BATCH
    if run_id.startswith("B1Run_"):
        return KIND_SINGLE
    if run_id.startswith("B1Batch_"):
        return KIND_BATCH
    return KIND_TASK


def _entry_from_legacy(root: str | Path, row: Mapping[str, Any]) -> dict[str, Any]:
    run_id = str(row.get("run_id") or "")
    genomes = list(row.get("genomes") or ())
    summary = _legacy_summary(genomes)
    status = _status_from_summary(summary)
    run_root = ProjectPaths(root).run_root(run_id)
    warnings: list[str] = []
    labels: list[str] = []
    run_cfg, err = _read_json(ProjectPaths(root).run_config(run_id))
    if run_cfg is None:
        warnings.append(err)
    else:
        families = list(((run_cfg.get("config") or {}).get("params") or {})
                        .get("families") or ())
        labels = [str(f.get("family_name") or f.get("family_id") or "")
                  for f in families if isinstance(f, Mapping)]
    return {
        "run_id": run_id,
        "kind": KIND_LEGACY,
        "source": "project.json",
        "status": status,
        "display_status": _DISPLAY.get(status, status),
        "created_at": str(row.get("created_at") or ""),
        "completed_at": str(row.get("completed_at") or ""),
        "family_ids": labels,
        "family_labels": labels,
        "genome_ids": [str(g.get("genome_id") or "") for g in genomes],
        "n_tasks": None,
        "n_genomes": len(genomes),
        "summary": summary,
        "cache_published_count": None,
        "cache_warning_count": None,
        "report_paths": dict(row.get("reports") or {}),
        "path": str(run_root),
        "task_path": "",
        "info_path": "",
        "error": "",
        "warnings": warnings,
        "raw": dict(row),
    }


def _entry_from_tasks(run_root: Path, run_id: str,
                      payload: Mapping[str, Any]) -> dict[str, Any]:
    tasks = list(payload.get("tasks") or ())
    info, info_err = _read_json(run_root / b1.B1_RUN_INFO_FILE)
    warnings: list[str] = []
    kind = _task_kind(run_root, run_id, payload, info or {})
    if info is None:
        # 只有 B1Run 才约定有 run_info.json；B1Batch 没有是正常的。
        if kind == KIND_SINGLE:
            warnings.append(f"缺少运行级元数据：{info_err}")
        info = {}
    if int(payload.get("schema_version") or 0) != b1.B1_TASK_SCHEMA_VERSION:
        warnings.append(
            f"b1_tasks.json schema 为 {payload.get('schema_version')!r}，"
            f"期望 {b1.B1_TASK_SCHEMA_VERSION}")
    summary = _normalise_summary(payload.get("summary"), tasks)
    status = _status_from_summary(summary)
    declared = str(info.get("status") or "").strip()
    if declared and declared != status:
        warnings.append(f"run_info 声明状态为 {declared}，按任务实际状态判为 {status}")

    family_ids = [str(x) for x in (payload.get("family_ids") or ()) if str(x)]
    family_labels = [str(x) for x in (payload.get("family_labels") or ()) if str(x)]
    params = payload.get("params_snapshot") or {}
    families = list(params.get("families") or ())
    if families:
        family_ids = [str(f.get("family_id") or f.get("family_name") or "")
                      for f in families if isinstance(f, Mapping)]
        family_labels = [str(f.get("family_name") or f.get("family_id") or "")
                         for f in families if isinstance(f, Mapping)]

    cache_published = sum(1 for row in tasks if row.get("cache_published") is True)
    cache_warnings = sum(1 for row in tasks if row.get("cache_warning"))
    raw = {k: v for k, v in payload.items() if k != "tasks"}
    return {
        "run_id": run_id,
        "kind": kind,
        "source": "b1_tasks.json",
        "status": status,
        "display_status": _DISPLAY.get(status, status),
        "created_at": str(payload.get("created_at")
                          or info.get("created_at") or ""),
        "completed_at": str(info.get("completed_at")
                            or payload.get("completed_at") or ""),
        "family_ids": family_ids,
        "family_labels": family_labels,
        "genome_ids": [str(x) for x in (payload.get("genome_ids")
                                        or info.get("genome_ids") or ()) if str(x)],
        "n_tasks": len(tasks),
        "n_genomes": len({str(row.get("genome_id") or "") for row in tasks}),
        "summary": summary,
        "cache_published_count": cache_published,
        "cache_warning_count": cache_warnings,
        "report_paths": _report_files(run_root),
        "path": str(run_root),
        "task_path": str(run_root / b1.B1_TASK_FILE),
        "info_path": str(run_root / b1.B1_RUN_INFO_FILE) if info else "",
        "error": str(info.get("error") or ""),
        "warnings": warnings,
        "raw": raw,
    }


def _entry_broken(run_root: Path, run_id: str, reason: str) -> dict[str, Any]:
    """`b1_tasks.json` 损坏：返回可识别的 incomplete，占位但绝不崩列表。"""
    return {
        "run_id": run_id,
        "kind": KIND_TASK,
        "source": "directory",
        "status": STATUS_INCOMPLETE,
        "display_status": _DISPLAY[STATUS_INCOMPLETE],
        "created_at": "",
        "completed_at": "",
        "family_ids": [],
        "family_labels": [],
        "genome_ids": [],
        "n_tasks": 0,
        "n_genomes": 0,
        "summary": dict(_ZERO_SUMMARY),
        "cache_published_count": None,
        "cache_warning_count": None,
        "report_paths": {},
        "path": str(run_root),
        "task_path": str(run_root / b1.B1_TASK_FILE),
        "info_path": "",
        "error": reason,
        "warnings": [reason],
        "raw": {},
    }


def _scan_task_runs(root: str | Path) -> list[dict[str, Any]]:
    runs_dir = ProjectPaths(root).root / "runs"
    if not runs_dir.is_dir():
        return []
    out: list[dict[str, Any]] = []
    for task_path in sorted(runs_dir.glob(f"*/{b1.B1_TASK_FILE}")):
        run_root = task_path.parent
        run_id = run_root.name
        payload, reason = _read_json(task_path)
        if payload is None:
            out.append(_entry_broken(run_root, run_id, reason))
            continue
        out.append(_entry_from_tasks(run_root, run_id, payload))
    return out


def list_b1_runs(
    root: str | Path,
    *,
    kinds: Sequence[str] | None = None,
    newest_first: bool = True,
) -> list[dict[str, Any]]:
    """合并三种历史运行，按真实 `created_at` 排序（默认新的在前）。

    只读；不迁移、不改写任何文件。同一 `run_id` 只保留一条（任务式优先，
    因为它带完整任务与缓存信息）。
    """
    entries: list[dict[str, Any]] = []
    legacy = [_entry_from_legacy(root, row) for row in b1.b1_history(root)]
    entries.extend(legacy)
    entries.extend(_scan_task_runs(root))

    merged: dict[str, dict[str, Any]] = {}
    for entry in entries:
        run_id = str(entry.get("run_id") or "")
        if not run_id:
            continue
        current = merged.get(run_id)
        if current is None:
            merged[run_id] = entry
            continue
        if current["source"] == "project.json" and entry["source"] != "project.json":
            merged[run_id] = entry
        else:
            merged[run_id].setdefault("warnings", []).append(
                "同一 run_id 出现多次，已去重（保留首次解析结果）")

    rows = list(merged.values())
    if kinds:
        wanted = {str(k) for k in kinds}
        rows = [row for row in rows if row["kind"] in wanted]
    rows.sort(key=lambda row: (str(row.get("created_at") or ""), str(row["run_id"])),
              reverse=bool(newest_first))
    return rows


def _genome_rows(tasks: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """按 Genome 聚合任务状态（一个 Genome 可能对应多个 Family 任务）。"""
    buckets: dict[str, dict[str, Any]] = {}
    for row in tasks:
        gid = str(row.get("genome_id") or "")
        if not gid:
            continue
        item = buckets.setdefault(gid, {
            "genome_id": gid, "task_ids": [], "statuses": [],
            "error": "", "result_dir": "", "cache_reasons": [],
        })
        item["task_ids"].append(str(row.get("task_id") or ""))
        item["statuses"].append(str(row.get("status") or "pending"))
        if row.get("error") and not item["error"]:
            item["error"] = str(row["error"])
        if row.get("result_dir") and not item["result_dir"]:
            item["result_dir"] = str(row["result_dir"])
        if row.get("cache_reason"):
            item["cache_reasons"].append(str(row["cache_reason"]))
    out: list[dict[str, Any]] = []
    for gid, item in buckets.items():
        statuses = item["statuses"]
        if any(s == "failed" for s in statuses):
            status = STATUS_COMPLETED_WITH_ERRORS if any(
                s in ("success", "cached") for s in statuses) else STATUS_FAILED
        elif any(s == "cancelled" for s in statuses):
            status = STATUS_CANCELLED
        elif any(s in ("pending", "running") for s in statuses):
            status = STATUS_INCOMPLETE
        else:
            status = STATUS_COMPLETED
        out.append({
            "genome_id": gid,
            "status": status,
            "display_status": _DISPLAY.get(status, status),
            "task_ids": item["task_ids"],
            "task_statuses": statuses,
            "error": item["error"],
            "result_dir": item["result_dir"],
            "cache_reasons": item["cache_reasons"],
        })
    out.sort(key=lambda row: row["genome_id"])
    return out


def get_b1_run_detail(root: str | Path, run_id: str) -> dict[str, Any]:
    """单次运行的完整视图：列表字段 + 任务明细 / Genome 聚合 / 报告路径。"""
    target = str(run_id or "").strip()
    if not target:
        raise PanVariomeError("run_id 不能为空")
    entry = next((row for row in list_b1_runs(root)
                  if row["run_id"] == target), None)
    if entry is None:
        raise PanVariomeError(f"B1 运行不存在：{target}")
    detail = dict(entry)
    if entry["kind"] == KIND_LEGACY:
        row = next((r for r in b1.b1_history(root) if r["run_id"] == target), {})
        genomes = list(row.get("genomes") or ())
        detail["genomes"] = genomes
        detail["tasks"] = []
        detail["reports"] = dict(row.get("reports") or {})
    else:
        payload, reason = _read_json(Path(entry["task_path"]))
        tasks = list((payload or {}).get("tasks") or ())
        detail["tasks"] = tasks
        detail["genomes"] = _genome_rows(tasks)
        detail["reports"] = dict(entry["report_paths"])
        if payload is None and reason not in detail["warnings"]:
            detail["warnings"].append(reason)
    return detail


# ===========================================================================
# Phase 6.3：按 Genome 的统一状态聚合
# ===========================================================================

GENOME_STATUS_NOT_RUN = "not_run"
GENOME_STATUS_COMPLETED = "completed"
GENOME_STATUS_PARTIALLY_COMPLETED = "partially_completed"
GENOME_STATUS_FAILED = "failed"
GENOME_STATUS_RUNNING = "running"
GENOME_STATUS_INCOMPLETE = "incomplete"
GENOME_STATUSES: tuple[str, ...] = (
    GENOME_STATUS_NOT_RUN, GENOME_STATUS_COMPLETED,
    GENOME_STATUS_PARTIALLY_COMPLETED, GENOME_STATUS_FAILED,
    GENOME_STATUS_RUNNING, GENOME_STATUS_INCOMPLETE,
)

_OK_TASK_STATES = frozenset({"success", "cached"})
_LEGACY_GENOME_STATE = {
    "succeeded": GENOME_STATUS_COMPLETED,
    "failed": GENOME_STATUS_FAILED,
    "cancelled": GENOME_STATUS_INCOMPLETE,
    "canceled": GENOME_STATUS_INCOMPLETE,
    "running": GENOME_STATUS_RUNNING,
    "preparing": GENOME_STATUS_RUNNING,
}


def _family_of(task: Mapping[str, Any]) -> str:
    return str(task.get("family_name") or task.get("family_id") or "")


def _family_state(tasks: Sequence[Mapping[str, Any]]) -> str:
    """单个 Family 在某个 Genome 上的状态（同一 Family 可能有多条任务）。"""
    states = {str(row.get("status") or "pending") for row in tasks}
    if "failed" in states:
        return GENOME_STATUS_FAILED
    if "running" in states:
        return GENOME_STATUS_RUNNING
    if "pending" in states:
        return GENOME_STATUS_INCOMPLETE
    if "cancelled" in states:
        return GENOME_STATUS_INCOMPLETE
    if states <= _OK_TASK_STATES:
        return GENOME_STATUS_COMPLETED
    return GENOME_STATUS_INCOMPLETE


def _empty_genome_status(genome_id: str) -> dict[str, Any]:
    return {
        "genome_id": genome_id,
        "latest_run_id": "",
        "latest_run_kind": "",
        "status": GENOME_STATUS_NOT_RUN,
        "families": [],
        "successful_families": 0,
        "failed_families": 0,
        "pending_families": 0,
        "total_families": 0,
        "hits": None,
        "results_available": False,
        "error": "",
        "warnings": [],
    }


def summarize_b1_genome_status(
    entry: Mapping[str, Any],
    detail: Mapping[str, Any],
    genome_id: str,
) -> dict[str, Any]:
    """纯函数：由「一条历史 entry + 其详情」算某个 Genome 的聚合状态。

    只使用这一条运行的数据，不跨批次拼接；判断依据全部来自文件里的真实
    任务/基因组状态。
    """
    gid = str(genome_id or "")
    row = _empty_genome_status(gid)
    if not gid:
        return row
    row["latest_run_id"] = str(entry.get("run_id") or "")
    row["latest_run_kind"] = str(entry.get("kind") or "")
    warnings: list[str] = list(entry.get("warnings") or ())

    if str(entry.get("kind") or "") == KIND_LEGACY:
        genome_rows = [r for r in (detail.get("genomes") or ())
                       if str(r.get("genome_id") or "") == gid]
        if not genome_rows:
            row["warnings"] = warnings + ["该运行没有这个 Genome 的记录"]
            row["status"] = GENOME_STATUS_INCOMPLETE
            return row
        source = genome_rows[0]
        state = str(source.get("status") or "").strip().lower()
        row["status"] = _LEGACY_GENOME_STATE.get(state, GENOME_STATUS_INCOMPLETE)
        labels = [str(x) for x in (entry.get("family_labels") or ()) if str(x)]
        total = max(len(labels), 1)
        row["families"] = labels
        row["total_families"] = total
        if row["status"] == GENOME_STATUS_COMPLETED:
            row["successful_families"] = total
        elif row["status"] == GENOME_STATUS_FAILED:
            row["failed_families"] = total
        else:
            row["pending_families"] = total
        row["hits"] = source.get("n_hits")
        row["results_available"] = bool(source.get("results_available"))
        row["error"] = str(source.get("error") or "")
        if state == "cancelled":
            warnings.append("该运行已取消")
        row["warnings"] = warnings
        return row

    tasks = [r for r in (detail.get("tasks") or ())
             if str(r.get("genome_id") or "") == gid]
    if not tasks:
        row["warnings"] = warnings + ["该运行没有这个 Genome 的任务"]
        row["status"] = GENOME_STATUS_INCOMPLETE
        return row

    buckets: dict[str, list[Mapping[str, Any]]] = {}
    for task in tasks:
        buckets.setdefault(_family_of(task), []).append(task)
    families = [name for name in buckets if name]
    row["families"] = families
    row["total_families"] = len(families)
    states = {name: _family_state(rows) for name, rows in buckets.items()}
    ok = [n for n, s in states.items() if s == GENOME_STATUS_COMPLETED]
    bad = [n for n, s in states.items() if s == GENOME_STATUS_FAILED]
    run = [n for n, s in states.items() if s == GENOME_STATUS_RUNNING]
    rest = [n for n, s in states.items()
            if s not in (GENOME_STATUS_COMPLETED, GENOME_STATUS_FAILED,
                         GENOME_STATUS_RUNNING)]
    row["successful_families"] = len(ok)
    row["failed_families"] = len(bad)
    row["pending_families"] = len(rest) + len(run)

    if not families:
        row["status"] = GENOME_STATUS_INCOMPLETE
        warnings.append("任务缺少 Family 名称")
    elif len(ok) == len(families):
        row["status"] = GENOME_STATUS_COMPLETED
    elif ok and bad:
        row["status"] = GENOME_STATUS_PARTIALLY_COMPLETED
    elif bad and not ok and not rest and not run:
        row["status"] = GENOME_STATUS_FAILED
    elif run:
        row["status"] = GENOME_STATUS_RUNNING
    elif bad and rest:
        row["status"] = GENOME_STATUS_FAILED
        warnings.append("部分 Family 未完成")
    else:
        row["status"] = GENOME_STATUS_INCOMPLETE
    if rest and row["status"] != GENOME_STATUS_COMPLETED:
        warnings.append("部分 Family 未完成或已取消")
    row["results_available"] = row["status"] in (
        GENOME_STATUS_COMPLETED, GENOME_STATUS_PARTIALLY_COMPLETED)
    for task in tasks:
        if task.get("error"):
            row["error"] = str(task["error"])
            break
    row["warnings"] = warnings
    return row


def aggregate_b1_genome_status(
    root: str | Path,
    genome_ids: Sequence[str] | None = None,
    *,
    entries: Sequence[Mapping[str, Any]] | None = None,
    detail_loader: Any = None,
) -> list[dict[str, Any]]:
    """按 Genome 汇总「最新一条包含它的运行」的状态。

    * 每个 Genome 只取**最新**的一条运行，绝不跨批次拼接任务；
    * 每个运行只读一次详情（同一 run 的多个 Genome 复用）；
    * 最新运行不完整时如实显示 incomplete，并在 warnings 里提示存在更早的完整运行。
    """
    rows = list(entries) if entries is not None else list_b1_runs(root)
    if genome_ids is None:
        merged: list[str] = []
        seen: set[str] = set()
        for entry in rows:
            for gid in entry.get("genome_ids") or ():
                text = str(gid or "")
                if text and text not in seen:
                    seen.add(text)
                    merged.append(text)
        ids = merged
    else:
        ids = [str(g) for g in genome_ids if str(g)]
    loader = detail_loader or (lambda run_id: get_b1_run_detail(root, run_id))
    cache: dict[str, dict[str, Any]] = {}
    out: list[dict[str, Any]] = []
    for gid in ids:
        candidates = [entry for entry in rows
                      if gid in [str(x) for x in (entry.get("genome_ids") or ())]]
        if not candidates:
            out.append(_empty_genome_status(gid))
            continue
        entry = candidates[0]            # rows 已按 created_at 降序
        run_id = str(entry.get("run_id") or "")
        detail = cache.get(run_id)
        if detail is None:
            detail = loader(run_id)
            cache[run_id] = detail
        status = summarize_b1_genome_status(entry, detail, gid)
        if status["status"] in (GENOME_STATUS_INCOMPLETE, GENOME_STATUS_FAILED,
                                GENOME_STATUS_RUNNING):
            older = next((row["run_id"] for row in candidates[1:]
                          if row.get("status") == STATUS_COMPLETED), "")
            if older:
                status["warnings"].append(f"存在更早的完整运行：{older}")
        out.append(status)
    return out


__all__ = [
    "KIND_LEGACY", "KIND_BATCH", "KIND_SINGLE", "KIND_TASK",
    "STATUS_COMPLETED", "STATUS_COMPLETED_WITH_ERRORS", "STATUS_FAILED",
    "STATUS_CANCELLED", "STATUS_RUNNING", "STATUS_PENDING", "STATUS_INCOMPLETE",
    "UNIFIED_STATUSES", "ENTRY_FIELDS",
    "GENOME_STATUSES", "GENOME_STATUS_NOT_RUN", "GENOME_STATUS_COMPLETED",
    "GENOME_STATUS_PARTIALLY_COMPLETED", "GENOME_STATUS_FAILED",
    "GENOME_STATUS_RUNNING", "GENOME_STATUS_INCOMPLETE",
    "list_b1_runs", "get_b1_run_detail",
    "summarize_b1_genome_status", "aggregate_b1_genome_status",
]

"""项目级 B2 Pfam/HMM Gene Family GUI Service 薄封装。

只调用 Phase 4 `run_family_project(method="pfam")` 与已有 HMMER/HMM 验证器；
不在 GUI 层实现 hmmsearch、domain 过滤、GA 策略或缓存。后台任务只返回普通数据。
"""

from __future__ import annotations

import json
import os
import shutil
import uuid
from collections.abc import Mapping, Sequence
from dataclasses import fields
from pathlib import Path
from typing import Any

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.core.models import AnalysisConfig, ReferenceDataset
from panvariome.homology.family.domain_filter import GA_POLICIES, PfamParams
from panvariome.homology.reporting.family_report import (
    B2_MATRIX_DOMAIN, B2_MATRIX_EVIDENCE, B2_MATRIX_PRESENCE, STATS,
)
from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.homology.fasta import safe_tag
from panvariome.homology.family.hmm_model import parse_hmm_file, validate_hmm
from panvariome.homology.workflows.family_workflow import (
    B2_RESULT_FILES, run_family_project,
)
from panvariome.integrations import hmmer
from panvariome.pangenome.fasta import read_fasta

from . import services_project as sp
from .services_cache import cached, file_signature

B2_PARAM_FIELDS: tuple[str, ...] = tuple(
    f.name for f in fields(PfamParams) if f.name != "family_name")
B2_REPORT_FILES: tuple[str, ...] = (
    B2_MATRIX_PRESENCE, B2_MATRIX_DOMAIN, B2_MATRIX_EVIDENCE, STATS,
    "project_pfam_report.json", "project_pfam_report.html",
)
B2_CONFIG_NAME = "b2_config.json"
B2_CONFIG_SCHEMA = "panhomo-b2-gui-config/1"
B2_EVIDENCE_LEVELS: tuple[str, ...] = (
    "high_confidence", "partial_domain", "low_confidence",
)
B2_FAMILY_QC_DIRNAME = "family_qc_b2"
_B2_QC_SUMMARY_COLUMNS = [
    "Genome", "Original_Count", "Retained_Count", "Removed_Count",
    "Retained_Percentage", "Min_Length", "Max_Length",
]

_STATUS_MAP = {
    "pending": "queued", "preparing": "queued", "prepared": "queued",
    "ready": "queued", "running": "running", "succeeded": "completed",
    "failed": "failed", "cancelled": "cancelled", "partial": "partial",
}

_FLOAT_FIELDS = frozenset({
    "full_evalue", "dom_evalue", "partial_dom_evalue", "min_bit_score",
    "min_dom_bit_score", "min_hmm_coverage", "min_protein_coverage",
    "report_evalue", "report_dom_evalue", "timeout",
})
_INT_FIELDS = frozenset({"threads"})
_TEXT_FIELDS = frozenset({"ga_policy"})


def _root(root: str | Path) -> Path:
    return Path(root).expanduser().resolve()


def _state(status: str) -> str:
    return _STATUS_MAP.get(str(status or ""), "not_run")


def _config_path(root: str | Path) -> Path:
    return _root(root) / B2_CONFIG_NAME


def _read_json(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return payload if isinstance(payload, dict) else None


def _default_params() -> dict[str, Any]:
    values = PfamParams()
    return {name: getattr(values, name) for name in B2_PARAM_FIELDS}


def _coerce_param(name: str, value: Any) -> Any:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        if name in _INT_FIELDS:
            return int(text)
        if name in _FLOAT_FIELDS:
            return float(text)
    except (TypeError, ValueError) as exc:
        raise PanVariomeError(f"B2 参数 {name} 数值无效：{value}") from exc
    return text


def _clean_params(params: Mapping[str, Any] | None) -> dict[str, Any]:
    out = _default_params()
    for key in B2_PARAM_FIELDS:
        if params is not None and key in params and params[key] not in (None, ""):
            out[key] = _coerce_param(key, params[key])
    try:
        PfamParams(**out)
    except PanVariomeError:
        raise
    except (TypeError, ValueError) as exc:
        raise PanVariomeError(f"B2 参数无效：{exc}") from exc
    return out


def _project(root: str | Path):
    return sp._project(root)


def hmmsearch_status(hmmsearch_path: str | Path = "") -> dict[str, Any]:
    """用项目已有 HMMER 探测机制检查 hmmsearch 与版本。"""
    info: dict[str, Any] = {
        "found": False, "path": "", "version": "", "error": "", "tools": {},
    }
    extra: list[Path] = []
    if str(hmmsearch_path or "").strip():
        exe = Path(str(hmmsearch_path)).expanduser().resolve()
        if not exe.is_file():
            info["error"] = f"hmmsearch 路径不存在：{exe}"
            return info
        extra = [exe.parent]
        info["path"] = str(exe)
        info["version"] = hmmer.capture_version(exe) or ""
        info["found"] = True
    else:
        try:
            exe = hmmer.locate_hmmsearch(required=False)
        except PanVariomeError as exc:
            info["error"] = str(exc)
            return info
        if exe is not None:
            info["path"] = str(exe)
            info["version"] = hmmer.capture_version(exe) or ""
            info["found"] = True
    try:
        raw = hmmer.status(extra=extra or None)
        info["tools"] = {
            name: {"found": bool(row.get("found")),
                   "path": str(row.get("path") or ""),
                   "version": str(row.get("version") or "")}
            for name, row in (raw or {}).items()
        }
    except Exception as exc:  # noqa: BLE001 - 状态探测失败不阻断配置
        info["error"] = f"HMMER 状态读取失败：{exc}"
    if not info["found"] and not info["error"]:
        info["error"] = (
            "找不到 hmmsearch。请安装 HMMER，或在 B2 面板指定 hmmsearch 路径，"
            "或设置 PANVAR_HMMSEARCH 环境变量。")
    return info


def validate_b2_hmm(
    hmm_files: str | Path | Sequence[str | Path],
    *, require_ga: bool = False,
) -> dict[str, Any]:
    """校验一个或多个 HMM 文本文件，返回基本信息供 GUI 预览（按 stat 缓存）。"""
    if isinstance(hmm_files, (str, Path)):
        paths = [Path(hmm_files).expanduser().resolve()]
    else:
        paths = [Path(p).expanduser().resolve() for p in hmm_files]
    signature = (tuple(file_signature(p) for p in paths), bool(require_ga))

    def build() -> dict[str, Any]:
        errors: list[str] = []
        warnings: list[str] = []
        files: list[dict[str, Any]] = []
        if not paths:
            errors.append("未选择任何 HMM 文件")
        for path in paths:
            ok, file_errors, file_warnings = validate_hmm(path, require_ga=require_ga)
            errors.extend(file_errors)
            warnings.extend(file_warnings)
            item: dict[str, Any] = {
                "path": str(path), "name": path.name, "ok": bool(ok),
                "errors": list(file_errors), "warnings": list(file_warnings),
                "n_models": 0, "n_blocks": 0, "ga_count": 0,
                "all_have_ga": False, "models": [],
            }
            if path.is_file() and path.stat().st_size:
                try:
                    parsed = parse_hmm_file(path)
                    item.update({
                        "n_models": parsed.n_models,
                        "n_blocks": parsed.n_blocks,
                        "ga_count": parsed.ga_count,
                        "all_have_ga": parsed.all_have_ga,
                        "models": [m.as_dict() for m in parsed.models[:20]],
                    })
                except Exception as exc:  # noqa: BLE001 - validate_hmm 已记录主错误
                    item["errors"].append(f"模型摘要读取失败：{exc}")
                    item["ok"] = False
            files.append(item)
        n_models = sum(int(item.get("n_models") or 0) for item in files)
        return {
            "ok": bool(files) and not errors,
            "files": files,
            "errors": errors,
            "warnings": warnings,
            "n_files": len(files),
            "n_models": n_models,
            "ga_policy_hint": (
                "所有模型都有 GA 阈值" if files and all(f["all_have_ga"] for f in files)
                else "部分或全部模型没有 GA；ga_policy=auto 会使用 E-value 阈值"),
        }

    return cached(
        "b2.hmm_validation",
        tuple(str(p) for p in paths), signature, build, max_entries=64,
    )


def b2_config(root: str | Path) -> dict[str, Any]:
    payload = _read_json(_config_path(root))
    if not payload:
        return {
            "ok": False, "configured": False, "path": str(_config_path(root)),
            "schema": B2_CONFIG_SCHEMA, "hmm_files": [], "labels": [],
            "params": _default_params(), "validation": None,
            "hmmsearch": hmmsearch_status(), "hmmsearch_path": "",
        }
    hmm_files = [str(p) for p in payload.get("hmm_files") or ()]
    validation = None
    if hmm_files:
        validation = validate_b2_hmm(hmm_files)
    return {
        "ok": True,
        "configured": True,
        "path": str(_config_path(root)),
        "schema": str(payload.get("schema") or B2_CONFIG_SCHEMA),
        "hmm_files": hmm_files,
        "labels": [str(x) for x in payload.get("labels") or ()],
        "params": _clean_params(payload.get("params")),
        "validation": validation,
        "hmmsearch_path": str(payload.get("hmmsearch_path") or ""),
        "hmmsearch": hmmsearch_status(str(payload.get("hmmsearch_path") or "")),
    }


def save_b2_config(
    root: str | Path,
    hmm_files: str | Path | Sequence[str | Path],
    *,
    family_label: str = "",
    params: Mapping[str, Any] | None = None,
    hmmsearch_path: str | Path = "",
) -> dict[str, Any]:
    paths = _batch_paths(hmm_files)
    checked = validate_b2_hmm(paths)
    if not checked["ok"]:
        raise PanVariomeError("HMM 文件校验失败：" + "; ".join(checked["errors"]))
    tool = hmmsearch_status(hmmsearch_path)
    if hmmsearch_path and not tool["found"]:
        raise PanVariomeError(tool["error"] or "hmmsearch 不可用")
    payload = {
        "schema": B2_CONFIG_SCHEMA,
        "hmm_files": [str(p) for p in paths],
        "labels": [family_label.strip() or p.stem for p in paths],
        "params": _clean_params(params),
        "hmmsearch_path": str(hmmsearch_path or ""),
    }
    _config_path(root).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return {"ok": True, **b2_config(root)}


def _batch_paths(values: str | Path | Sequence[str | Path]) -> list[Path]:
    if isinstance(values, (str, Path)):
        values = [values]
    return [Path(v).expanduser().resolve() for v in values if str(v).strip()]


def b2_prepared_genomes(root: str | Path) -> list[dict[str, Any]]:
    snapshot = sp.project_snapshot(root)
    return [row for row in snapshot["genomes"]
            if str(row.get("preparation")) == sp.STATUS_PREPARED]


def _is_b2_run(run: Any) -> bool:
    snapshot = dict(getattr(run, "config_snapshot", {}) or {})
    mode = str(getattr(run, "analysis_mode", "") or snapshot.get("mode") or "")
    method = str(snapshot.get("method") or "")
    kind = str(getattr(getattr(run, "reference_dataset", None), "kind", "") or "")
    return mode == "family" and (method == "pfam" or kind == "family_pfam")


def _row_count_uncached(path: Path) -> int | None:
    """流式统计 TSV 数据行数（不含 header），避免历史刷新时整表 pandas 解析。"""
    if not path.is_file():
        return None
    try:
        if path.stat().st_size == 0:
            return None
        with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            first = True
            count = 0
            for line in fh:
                if first:
                    first = False
                    continue
                if line.strip():
                    count += 1
            return max(int(count), 0)
    except Exception:  # noqa: BLE001
        return None


def _row_count(path: Path) -> int | None:
    return cached(
        "b2.row_count", str(path), file_signature(path),
        lambda: _row_count_uncached(path), max_entries=512,
    )


def b2_history(root: str | Path) -> list[dict[str, Any]]:
    project, paths = _project(root)
    runs: list[dict[str, Any]] = []
    for run in project.project_runs:
        if not _is_b2_run(run):
            continue
        genomes: list[dict[str, Any]] = []
        for gid, gr in run.genome_runs.items():
            results_dir = paths.run_genome_results(run.run_id, gid)
            result_files = {name: str(results_dir / name)
                            for name in B2_RESULT_FILES if (results_dir / name).is_file()}
            genomes.append({
                "genome_id": gid,
                "status": str(gr.status or ""),
                "display_status": _state(gr.status),
                "current_stage": str(gr.current_stage or ""),
                "error": str(gr.error_message or ""),
                "n_hits": _row_count(results_dir / "pfam_hits.tsv"),
                "results_available": len(result_files) == len(B2_RESULT_FILES),
                "result_files": result_files,
                "output_dir": str(results_dir),
            })
        summary_dir = paths.project_summary(run.run_id)
        reports = {name: str(summary_dir / name)
                   for name in B2_REPORT_FILES if (summary_dir / name).is_file()}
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


def b2_history_overview(root: str | Path) -> list[dict[str, Any]]:
    """B2 History 列表用的派生概览（最新在前）；不改变 b2_history 的既有契约。"""
    root_path = _root(root)
    _project_obj, paths = _project(root_path)
    rows: list[dict[str, Any]] = []
    for run in b2_history(root_path):
        rid = str(run.get("run_id") or "")
        genomes = list(run.get("genomes") or [])
        reports = dict(run.get("reports") or {})
        run_dir = paths.run_root(rid)
        export_dir = run_dir / "export"
        status = str(run.get("status") or "")
        display = str(run.get("display_status") or status)
        genome_ids = [str(g.get("genome_id") or "") for g in genomes if g.get("genome_id")]
        n_genomes = len(genomes)
        n_completed = sum(1 for g in genomes
                          if str(g.get("display_status") or "") == "completed"
                          or str(g.get("status") or "") == "succeeded")
        n_failed = sum(1 for g in genomes
                       if str(g.get("display_status") or "") == "failed")
        known_hits = [g.get("n_hits") for g in genomes if isinstance(g.get("n_hits"), int)]
        n_hits_known = len(known_hits)
        n_hits = int(sum(known_hits)) if n_genomes and n_hits_known == n_genomes else None
        results_count = sum(1 for g in genomes if g.get("results_available"))
        has_results = results_count > 0
        has_html = any(str(name).lower().endswith((".html", ".htm")) for name in reports)
        warnings: list[str] = []
        if status in ("running", "preparing", "pending", "ready"):
            warnings.append(f"Run status: {status}")
        if display == "completed" and not has_results:
            warnings.append("Completed but no result files available")
        elif genomes and 0 < results_count < n_genomes:
            warnings.append(f"Only {results_count}/{n_genomes} genomes have complete result files")
        if not run_dir.is_dir():
            warnings.append("Run folder missing")
        if not reports:
            warnings.append("No project summary reports")
        elif not has_html:
            warnings.append("HTML report missing")
        rows.append({
            "method": "b2",
            "run_id": rid,
            "status": status,
            "display_status": display,
            "created_at": str(run.get("created_at") or ""),
            "completed_at": str(run.get("completed_at") or ""),
            "genomes": genomes,
            "genome_ids": genome_ids,
            "n_genomes": n_genomes,
            "n_completed": n_completed,
            "n_failed": n_failed,
            "n_hits": n_hits,
            "n_hits_known": n_hits_known,
            "results_available_count": results_count,
            "has_results": has_results,
            "reports": reports,
            "n_reports": len(reports),
            "has_html_report": has_html,
            "run_dir": str(run_dir),
            "export_dir": str(export_dir),
            "has_export": export_dir.is_dir(),
            "warnings": warnings,
        })
    rows.sort(key=lambda r: (r.get("created_at") or "", r.get("run_id") or ""),
              reverse=True)
    return rows


def b2_run_output_dir(root: str | Path, run_id: str) -> Path:
    """返回 B2 Run 的运行目录；不存在或不是 B2 Run 时抛错。"""
    project, paths = _project(root)
    rid = str(run_id or "")
    run = next((r for r in project.project_runs if r.run_id == rid), None)
    if run is None:
        raise PanVariomeError(f"B2 run not found: {run_id}")
    if not _is_b2_run(run):
        raise PanVariomeError(f"Not a B2 run: {run_id}")
    return paths.run_root(rid)


def delete_b2_run(
    root: str | Path,
    run_id: str,
    *,
    force: bool = False,
) -> dict[str, Any]:
    """删除一个 B2 Run：同步移除 project_runs 记录与 runs/<run_id>/ 目录。"""
    root_path = _root(root)
    project, paths = _project(root_path)
    rid = str(run_id or "")
    run = next((r for r in project.project_runs if r.run_id == rid), None)
    if run is None:
        raise PanVariomeError(f"B2 run not found: {run_id}")
    if not _is_b2_run(run):
        raise PanVariomeError(f"Not a B2 run: {run_id}")
    running_states = {"running", "preparing"}
    is_running = (str(run.status or "") in running_states
                  or any(str(gr.status or "") in running_states
                         for gr in run.genome_runs.values()))
    if is_running and not force:
        raise PanVariomeError(
            "Run is still running; use force delete only for stale runs")
    referenced: list[str] = []
    for other in project.project_runs:
        if other.run_id == rid:
            continue
        snapshot = dict(other.config_snapshot or {})
        if (str(snapshot.get("kind") or "") == "derived_integrated"
                or str(snapshot.get("method") or "") == "integrated") and \
                str(snapshot.get("b2_run_id") or "") == rid:
            referenced.append(str(other.run_id))
    run_dir = paths.run_root(rid)
    runs_base = root_path / "runs"
    runs_base.mkdir(parents=True, exist_ok=True)
    warnings: list[str] = []
    if referenced:
        warnings.append(
            "Referenced by integrated result(s): " + ", ".join(referenced))
    quarantine: Path | None = None
    if run_dir.exists():
        if not run_dir.is_dir():
            raise PanVariomeError(f"Run path is not a directory: {run_dir}")
        try:
            run_dir.resolve().relative_to(runs_base.resolve())
        except ValueError as exc:
            raise PanVariomeError(f"Run path is outside runs directory: {run_dir}") from exc
        quarantine = runs_base / f".deleting-{safe_tag(rid)}-{uuid.uuid4().hex[:8]}"
        os.replace(run_dir, quarantine)
    original_runs = list(project.project_runs)
    project.project_runs = [r for r in project.project_runs if r.run_id != rid]
    try:
        paths.save_project(project)
    except Exception:
        project.project_runs = original_runs
        if quarantine is not None and quarantine.exists() and not run_dir.exists():
            try:
                os.replace(quarantine, run_dir)
            except OSError:
                pass
        raise
    deleted_dir = False
    quarantine_left = ""
    if quarantine is not None:
        try:
            shutil.rmtree(quarantine)
            deleted_dir = True
        except OSError as exc:
            quarantine_left = str(quarantine)
            warnings.append(f"Could not remove run folder {quarantine}: {exc}")
    else:
        warnings.append("Run folder was missing; removed project record only")
    return {
        "ok": True,
        "run_id": rid,
        "deleted_record": True,
        "deleted_dir": deleted_dir,
        "run_dir": str(run_dir),
        "quarantine_dir": quarantine_left,
        "referenced_by_integrated": referenced,
        "warnings": warnings,
    }


def _summarise_run(root: str | Path, run_id: str,
                   *, errors: Mapping[str, str] | None = None) -> dict[str, Any]:
    history = b2_history(root)
    selected = next((r for r in history if r["run_id"] == run_id), None)
    if selected is None:
        selected = {"run_id": run_id, "status": "pending", "display_status": "queued",
                    "created_at": "", "completed_at": "", "genomes": [], "reports": {}}
    if errors:
        by_gid = {row["genome_id"]: row for row in selected["genomes"]}
        for gid, message in errors.items():
            row = by_gid.setdefault(gid, {
                "genome_id": gid, "status": "failed", "display_status": "failed",
                "current_stage": "", "error": "", "n_hits": None,
                "results_available": False, "result_files": {}, "output_dir": "",
            })
            row["display_status"] = "failed"
            row["error"] = str(message)
    return {
        "ok": bool(selected["status"] in ("succeeded", "partial")),
        "run_id": run_id, "status": selected["status"],
        "display_status": selected["display_status"],
        "history": history, "selected": selected,
    }


def run_b2_task(ctx: Any, root: str | Path, *,
                genome_ids: Sequence[str] | None = None,
                force: bool = False) -> dict[str, Any]:
    """TaskRunner 任务：后台调用 Phase 4 B2/pfam 工作流。"""
    note = getattr(ctx, "note", lambda _text: None)
    check = getattr(ctx, "check", lambda: None)
    step = getattr(ctx, "step", None)

    note("正在加载 B2 项目配置")
    project, paths = _project(root)
    cfg = b2_config(root)
    if not cfg.get("configured") or not (cfg.get("validation") or {}).get("ok"):
        raise PanVariomeError("B2 HMM 配置无效，请先校验并保存配置")
    tool = hmmsearch_status(str(cfg.get("hmmsearch_path") or ""))
    if not tool.get("found"):
        raise PanVariomeError(tool.get("error") or "hmmsearch 不可用")

    available = {row["genome_id"] for row in b2_prepared_genomes(root)}
    selected = list(genome_ids) if genome_ids is not None else sorted(available)
    unknown = [gid for gid in selected if gid not in available]
    if unknown:
        raise PanVariomeError(
            "以下 Genome 未完成 preparation，不能执行 B2：" + ", ".join(unknown))
    if not selected:
        raise PanVariomeError("没有可执行的 prepared Genome")

    files = [Path(p) for p in cfg["hmm_files"]]
    labels = list(cfg.get("labels") or [p.stem for p in files])
    params = _clean_params(cfg.get("params"))
    reference = ReferenceDataset(kind="family_pfam",
                                 files=[str(p) for p in files], labels=labels)
    pfam_cfg = AnalysisConfig(mode="family", method="pfam", params=params)
    original_cfg = project.analysis_config

    progress = {"current": 0, "total": max(len(selected) * 5, 1)}
    stage_order = {"stage1": 1, "stage2": 2, "stage3": 3, "stage4": 4, "stage5": 5}

    def _progress(gid: str, stage: str, message: str) -> None:
        check()
        text = f"{gid} / {stage}: {message}"
        if step is not None and stage in stage_order:
            progress["current"] = min(progress["current"] + 1, progress["total"])
            step(progress["current"], progress["total"], text)
        else:
            note(text)

    env_key = "PANVAR_HMMSEARCH"
    old_env = os.environ.get(env_key)
    tool_path = str(cfg.get("hmmsearch_path") or tool.get("path") or "")
    if tool_path:
        os.environ[env_key] = tool_path
    note(f"正在运行 B2：{', '.join(selected)}")
    try:
        project.analysis_config = pfam_cfg
        output = run_family_project(
            project,
            reference_dataset=reference,
            method="pfam",
            config=pfam_cfg,
            output_dir=None,
            force=bool(force),
            genome_ids=selected,
            progress_callback=_progress,
            project_paths=paths,
        )
    except Exception as exc:  # noqa: BLE001
        if isinstance(exc, PanVariomeError):
            raise
        raise PanVariomeError(f"B2 运行失败：{type(exc).__name__}: {exc}") from exc
    finally:
        project.analysis_config = original_cfg
        try:
            paths.save_project(project)
        except OSError:  # noqa: BLE001 - 恢复配置失败不能吞掉主异常
            pass
        if old_env is None:
            os.environ.pop(env_key, None)
        else:
            os.environ[env_key] = old_env

    run_id = str(getattr(output, "run_id", "") or "")
    errors = dict(getattr(output, "errors", {}) or {})
    note("正在读取 B2 结果与运行状态")
    summary = _summarise_run(root, run_id, errors=errors)
    summary["ok"] = bool(getattr(output, "ok", False)) and summary["ok"]
    summary["force"] = bool(force)
    summary["genome_ids"] = selected
    summary["reference_ids"] = list(getattr(output, "reference_ids", ()) or ())
    summary["reported_errors"] = errors
    summary["hmmsearch"] = {"path": tool_path, "version": tool.get("version", "")}
    return summary


def _read_tsv_uncached(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return []
    return frame.to_dict("records")


def _read_tsv(path: Path) -> list[dict[str, Any]]:
    rows = cached(
        "b2.tsv_rows", str(path), file_signature(path),
        lambda: _read_tsv_uncached(path), max_entries=32,
    )
    # 调用方可能修改行字典（如补充 Genome_ID），返回浅拷贝避免污染缓存。
    return [dict(row) for row in rows]


def b2_result_tables(root: str | Path, run_id: str) -> dict[str, Any]:
    project, paths = _project(root)
    hits: list[dict[str, Any]] = []
    domains: list[dict[str, Any]] = []
    genomes: list[dict[str, Any]] = []
    run = next((r for r in project.project_runs if r.run_id == run_id), None)
    for gid in (run.genome_runs if run else {}):
        results = paths.run_genome_results(run_id, gid)
        rows = _read_tsv(results / "pfam_hits.tsv")
        dom_rows = _read_tsv(results / "domain_evidence.tsv")
        for row in rows:
            row.setdefault("Genome_ID", gid)
        for row in dom_rows:
            row.setdefault("Genome_ID", gid)
        hits.extend(rows)
        domains.extend(dom_rows)
        genomes.append({
            "genome_id": gid, "n_hits": len(rows), "n_domains": len(dom_rows),
            "results_available": all((results / name).is_file()
                                     for name in B2_RESULT_FILES),
        })
    summary_dir = paths.project_summary(run_id)
    tables = {
        "hit_details": hits,
        "domain_evidence": domains,
        "presence_matrix": _read_tsv(summary_dir / B2_MATRIX_PRESENCE),
        "domain_matrix": _read_tsv(summary_dir / B2_MATRIX_DOMAIN),
        "evidence_matrix": _read_tsv(summary_dir / B2_MATRIX_EVIDENCE),
        "genome_statistics": _read_tsv(summary_dir / STATS),
        "genomes": genomes,
        "reports": {name: str(summary_dir / name)
                    for name in B2_REPORT_FILES if (summary_dir / name).is_file()},
    }
    return tables


def export_b2_results(root: str | Path, run_id: str,
                      export_dir: str | Path | None = None) -> dict[str, Any]:
    project, paths = _project(root)
    rid = str(run_id or "")
    run = next((r for r in project.project_runs if r.run_id == rid), None)
    if run is None:
        raise PanVariomeError(f"B2 run not found: {run_id}")
    if not _is_b2_run(run):
        raise PanVariomeError(f"Not a B2 run: {run_id}")
    has_any = any(
        (paths.run_genome_results(rid, gid) / "pfam_hits.tsv").is_file()
        for gid in run.genome_runs
    )
    if not has_any:
        raise PanVariomeError(f"No B2 result files available for run: {run_id}")
    target = Path(export_dir).expanduser().resolve() if export_dir else (
        paths.run_root(rid) / "export")
    target.mkdir(parents=True, exist_ok=True)
    tables = b2_result_tables(root, run_id)
    written: dict[str, str] = {}
    for key in ("hit_details", "domain_evidence", "presence_matrix",
                "domain_matrix", "evidence_matrix", "genome_statistics"):
        frame = pd.DataFrame(tables.get(key) or [])
        dest = target / f"b2_{key}.tsv"
        frame.to_csv(dest, sep="\t", index=False, encoding="utf-8")
        written[key] = str(dest)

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
        dest = target / f"{gid}.b2_proteins.fasta"
        write_fasta(records, dest, width=60)
        fasta_by_genome[gid] = str(dest)

    reports: dict[str, str] = {}
    for name, source in (tables.get("reports") or {}).items():
        src = Path(source)
        if src.is_file():
            dest = target / src.name
            dest.write_bytes(src.read_bytes())
            reports[name] = str(dest)
    return {
        "ok": True, "export_dir": str(target), "tables": written,
        "homolog_proteins": fasta_by_genome, "reports": reports,
    }


# -- B2 Family QC ------------------------------------------------------------

def _b2_qc_genomes(root: str | Path, run_id: str) -> tuple[Any, list[str]]:
    project, paths = _project(root)
    run = next((r for r in project.project_runs if r.run_id == str(run_id)), None)
    genomes = list(run.genome_runs) if run else []
    if not genomes:
        base = paths.run_root(str(run_id)) / "genomes"
        if base.is_dir():
            genomes = sorted(p.name for p in base.iterdir() if p.is_dir())
    return paths, list(genomes)


def _b2_evidence_set(evidence_levels: Sequence[str] | None) -> set[str] | None:
    if evidence_levels is None:
        return None
    values = [str(x).strip() for x in evidence_levels if str(x).strip()]
    if not values:
        raise PanVariomeError("Select at least one evidence level")
    unknown = sorted(set(values) - set(B2_EVIDENCE_LEVELS))
    if unknown:
        raise PanVariomeError("Unknown B2 evidence level(s): " + ", ".join(unknown))
    return set(values)


def _b2_model_and_pfam(row: Mapping[str, Any]) -> tuple[str, str]:
    model = str(row.get("Model_Name") or row.get("Reference_ID") or "").strip()
    pfam = str(row.get("Pfam_ID") or "").strip()
    if not model and pfam:
        model = pfam
    return model, pfam


def _b2_int_length(value: Any) -> int | None:
    text = str(value or "").strip()
    if not text:
        return None
    try:
        num = float(text)
    except ValueError:
        return None
    if num <= 0 or num != int(num):
        return None
    return int(num)


def _b2_seq_length(seq: Any) -> int:
    return len("".join(str(seq or "").split()))


def _b2_load_genome_sequences(paths: Any, run_id: str, gid: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    results = paths.run_genome_results(str(run_id), gid)
    by_species = (results.parent / "references" / "pfam" / "by_species"
                  / f"{safe_tag(gid)}.family.fasta")
    if by_species.is_file():
        seqs.update({str(k): str(v) for k, v in read_fasta(by_species).items()})
    if not seqs:
        prepared = paths.genome_prepared(gid) / "proteins.fasta"
        if prepared.is_file():
            seqs.update({str(k): str(v) for k, v in read_fasta(prepared).items()})
    return seqs


def list_b2_family_qc_runs(root: str | Path) -> list[dict[str, Any]]:
    """列出可用于 Family QC 的 B2 运行（最新在前，含 method/has_output）。"""
    rows: list[dict[str, Any]] = []
    for run in b2_history(root):
        genomes = list(run.get("genomes") or [])
        has_output = any(
            isinstance(g.get("n_hits"), int)
            and (Path(str(g.get("output_dir") or "")) / "pfam_hits.tsv").is_file()
            for g in genomes
        )
        rows.append({
            "method": "b2",
            "run_id": str(run.get("run_id") or ""),
            "status": str(run.get("status") or ""),
            "display_status": str(run.get("display_status") or ""),
            "created_at": str(run.get("created_at") or ""),
            "completed_at": str(run.get("completed_at") or ""),
            "has_output": bool(has_output),
            "families": [],
            "genomes": genomes,
        })
    rows.sort(key=lambda r: (r.get("created_at") or "", r.get("run_id") or ""),
              reverse=True)
    return rows


def list_b2_family_qc_models(root: str | Path, run_id: str) -> list[dict[str, Any]]:
    """枚举一个 B2 Run 的 HMM 模型：以 Model_Name/Reference_ID 为键，Pfam_ID 为副标签。"""
    paths, genomes = _b2_qc_genomes(root, run_id)
    model_pfams: dict[str, set[str]] = {}
    for gid in genomes:
        results = paths.run_genome_results(str(run_id), gid)
        for name in ("domain_evidence.tsv", "pfam_hits.tsv"):
            for row in _read_tsv(results / name):
                model, pfam = _b2_model_and_pfam(row)
                if not model:
                    continue
                pset = model_pfams.setdefault(model, set())
                if pfam:
                    pset.add(pfam)
    out: list[dict[str, Any]] = []
    for model in sorted(model_pfams, key=lambda x: (x.casefold(), x)):
        pfams = sorted(model_pfams[model])
        label = model + (f" [{', '.join(pfams)}]" if pfams else "")
        out.append({
            "key": model,
            "label": label,
            "pfam_id": pfams[0] if pfams else "",
            "pfam_ids": pfams,
        })
    return out


def b2_family_candidate_lengths(
    root: str | Path,
    run_id: str,
    model_name: str,
    *,
    evidence_levels: Sequence[str] | None = None,
) -> dict[str, dict[str, int]]:
    """返回某 B2 HMM 模型的候选蛋白长度 `{Genome_ID: {Protein_ID: length}}`。"""
    model = str(model_name or "").strip()
    if not model:
        raise PanVariomeError("Select a B2 model first")
    levels = _b2_evidence_set(evidence_levels)
    paths, genomes = _b2_qc_genomes(root, run_id)
    result: dict[str, dict[str, int]] = {}
    for gid in sorted(genomes):
        results = paths.run_genome_results(str(run_id), gid)
        hits = _read_tsv(results / "pfam_hits.tsv")
        domain_rows = _read_tsv(results / "domain_evidence.tsv")
        cand_ids: list[str] = []
        seen: set[str] = set()
        for row in hits:
            hit_model, _pfam = _b2_model_and_pfam(row)
            if hit_model != model:
                continue
            if levels is not None:
                if str(row.get("Evidence_Level") or "").strip() not in levels:
                    continue
            pid = str(row.get("Protein_ID") or "").strip()
            if pid and pid not in seen:
                seen.add(pid)
                cand_ids.append(pid)
        if not cand_ids:
            continue
        domain_lengths: dict[str, int] = {}
        for row in domain_rows:
            dom_model, _pfam = _b2_model_and_pfam(row)
            if dom_model != model:
                continue
            pid = str(row.get("Protein_ID") or "").strip()
            length = _b2_int_length(row.get("Protein_Length"))
            if pid and length is not None and pid not in domain_lengths:
                domain_lengths[pid] = length
        seqs: dict[str, str] | None = None
        lengths: dict[str, int] = {}
        for pid in cand_ids:
            length = domain_lengths.get(pid)
            if length is None:
                if seqs is None:
                    seqs = _b2_load_genome_sequences(paths, str(run_id), gid)
                seq = seqs.get(pid)
                if seq:
                    length = _b2_seq_length(seq)
            if length is not None:
                lengths[pid] = int(length)
        if lengths:
            result[str(gid)] = {k: lengths[k] for k in sorted(lengths)}
    return result


def _b2_load_genome_sequences_for_ids(
    paths: Any, run_id: str, gid: str, ids: set[str],
) -> dict[str, str]:
    """读取指定候选 ID 的序列：by_species 优先，缺失 ID 按 prepared 逐 ID 兜底。"""
    seqs: dict[str, str] = {}
    results = paths.run_genome_results(str(run_id), gid)
    by_species = (results.parent / "references" / "pfam" / "by_species"
                  / f"{safe_tag(gid)}.family.fasta")
    if by_species.is_file():
        seqs.update({str(k): str(v) for k, v in read_fasta(by_species).items()})
    if set(seqs) < set(ids):
        prepared = paths.genome_prepared(gid) / "proteins.fasta"
        if prepared.is_file():
            for pid, seq in read_fasta(prepared).items():
                key = str(pid)
                if key in ids and key not in seqs:
                    seqs[key] = str(seq)
    return {pid: seqs[pid] for pid in ids if pid in seqs}


def b2_run_candidate_sequences(
    root: str | Path,
    run_id: str,
    model_name: str | None = None,
    *,
    evidence_levels: Sequence[str] | None = None,
) -> dict[str, Any]:
    """聚合 B2 某模型或全部模型的候选序列/长度/来源模型，供整合结果使用。"""
    _b2_evidence_set(evidence_levels)
    paths, _genomes = _b2_qc_genomes(root, run_id)
    if model_name:
        with_hits = [str(model_name)]
    else:
        with_hits = [str(m.get("key") or "")
                     for m in list_b2_family_qc_models(root, run_id)
                     if m.get("key")]
    sequences: dict[str, dict[str, str]] = {}
    lengths: dict[str, dict[str, int]] = {}
    sources: dict[str, dict[str, list[str]]] = {}
    missing_sequences: dict[str, list[str]] = {}
    used_models: list[str] = []
    for model in with_hits:
        lens = b2_family_candidate_lengths(
            root, run_id, model, evidence_levels=evidence_levels)
        if lens:
            used_models.append(model)
        for gid, pid_lengths in lens.items():
            seqs = _b2_load_genome_sequences_for_ids(
                paths, str(run_id), str(gid), set(pid_lengths))
            for pid, length in pid_lengths.items():
                lengths.setdefault(str(gid), {})[str(pid)] = int(length)
                src = sources.setdefault(str(gid), {}).setdefault(str(pid), [])
                if model not in src:
                    src.append(model)
                if pid in seqs:
                    sequences.setdefault(str(gid), {}).setdefault(str(pid), seqs[pid])
                else:
                    missing_sequences.setdefault(str(gid), [])
                    if pid not in missing_sequences[str(gid)]:
                        missing_sequences[str(gid)].append(str(pid))
    return {
        "sequences": sequences,
        "lengths": lengths,
        "sources": sources,
        "models": used_models,
        "missing_sequences": missing_sequences,
    }


def b2_family_candidate_sequences(
    root: str | Path,
    run_id: str,
    model_name: str,
    *,
    evidence_levels: Sequence[str] | None = None,
) -> dict[str, dict[str, str]]:
    bundle = b2_run_candidate_sequences(
        root, run_id, model_name, evidence_levels=evidence_levels)
    return bundle["sequences"]


def b2_run_genomes(root: str | Path, run_id: str) -> list[str]:
    runs = {str(r.get("run_id") or "") for r in b2_history(root)}
    if str(run_id) not in runs:
        raise PanVariomeError(f"B2 run not found: {run_id}")
    _paths, genomes = _b2_qc_genomes(root, str(run_id))
    return sorted(str(g) for g in genomes if str(g))


def filter_b2_family_candidates(
    root: str | Path,
    run_id: str,
    model_name: str,
    min_length: int,
    max_length: int,
    *,
    evidence_levels: Sequence[str] | None = None,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """按模型和长度闭区间过滤 B2 候选蛋白并导出 FASTA/统计表。"""
    from .services_project_b1 import validate_protein_length_filter

    error = validate_protein_length_filter(min_length, max_length)
    if error:
        raise PanVariomeError(error)
    levels = _b2_evidence_set(evidence_levels)
    model = str(model_name or "").strip()
    lengths = b2_family_candidate_lengths(
        root, run_id, model, evidence_levels=evidence_levels)
    if not lengths:
        raise PanVariomeError(f"No candidate proteins found for B2 model: {model}")
    project, paths = _project(root)
    target = (Path(out_dir).expanduser().resolve() if out_dir is not None
              else paths.run_root(str(run_id)) / B2_FAMILY_QC_DIRNAME / safe_tag(model))
    target.mkdir(parents=True, exist_ok=True)
    safe_model = safe_tag(model)
    files: dict[str, str] = {}
    rows: list[dict[str, Any]] = []
    warnings: list[str] = []
    total_retained = total_removed = 0
    for gid in sorted(lengths):
        genome_lengths = lengths[gid]
        original = len(genome_lengths)
        retained_ids = [pid for pid, length in genome_lengths.items()
                        if min_length <= length <= max_length]
        seqs = _b2_load_genome_sequences(paths, str(run_id), gid)
        records: list[tuple[str, str, str]] = []
        for pid in retained_ids:
            seq = seqs.get(pid)
            if not seq:
                warnings.append(f"{gid}: missing sequence for {pid}")
                continue
            actual = _b2_seq_length(seq)
            if actual != genome_lengths[pid]:
                warnings.append(
                    f"{gid}: sequence length mismatch for {pid} "
                    f"(expected {genome_lengths[pid]}, got {actual})")
                continue
            records.append((pid, "", seq))
        dest = target / f"{safe_model}_{safe_tag(gid)}.fa"
        write_fasta(records, dest, width=60)
        files[gid] = str(dest)
        retained_n = len(records)
        removed_n = original - retained_n
        total_retained += retained_n
        total_removed += removed_n
        pct = round(retained_n / original * 100.0, 2) if original else 0.0
        rows.append({
            "Genome": gid,
            "Original_Count": original,
            "Retained_Count": retained_n,
            "Removed_Count": removed_n,
            "Retained_Percentage": pct,
            "Min_Length": int(min_length),
            "Max_Length": int(max_length),
        })
    summary_path = target / "filter_summary.tsv"
    pd.DataFrame(rows, columns=_B2_QC_SUMMARY_COLUMNS).to_csv(
        summary_path, sep="\t", index=False, encoding="utf-8",
        lineterminator="\n")
    models = list_b2_family_qc_models(root, str(run_id))
    model_info = next((m for m in models if m.get("key") == model), {})
    metadata = {
        "method": "b2",
        "run_id": str(run_id),
        "model_name": model,
        "pfam_id": str(model_info.get("pfam_id") or ""),
        "pfam_ids": list(model_info.get("pfam_ids") or []),
        "evidence_levels": sorted(levels) if levels is not None else list(B2_EVIDENCE_LEVELS),
        "min_length": int(min_length),
        "max_length": int(max_length),
        "warnings": warnings,
    }
    metadata_path = target / "filter_metadata.json"
    metadata_path.write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return {
        "ok": True,
        "method": "b2",
        "family": model,
        "model_name": model,
        "pfam_id": str(model_info.get("pfam_id") or ""),
        "min_length": int(min_length),
        "max_length": int(max_length),
        "evidence_levels": sorted(levels) if levels is not None else [],
        "out_dir": str(target),
        "files": files,
        "summary_path": str(summary_path),
        "metadata_path": str(metadata_path),
        "retained": int(total_retained),
        "removed": int(total_removed),
        "warnings": warnings,
    }


__all__ = [
    "B2_PARAM_FIELDS", "B2_REPORT_FILES", "B2_CONFIG_NAME",
    "hmmsearch_status", "validate_b2_hmm", "b2_config", "save_b2_config",
    "b2_prepared_genomes", "b2_history", "b2_result_tables",
    "export_b2_results", "run_b2_task",
    "B2_EVIDENCE_LEVELS", "list_b2_family_qc_runs", "list_b2_family_qc_models",
    "b2_family_candidate_lengths", "filter_b2_family_candidates",
    "b2_history_overview", "b2_run_output_dir", "delete_b2_run",
    "b2_family_candidate_sequences", "b2_run_candidate_sequences",
    "b2_run_genomes",
]

"""Windows 冻结 Runtime 的执行器：流式日志、取消、超时与进程树终止。

本模块不直接依赖任何 GUI 框架；`task_context` 使用鸭子类型（`note/cancelled/step`）。
"""
from __future__ import annotations

import os
import queue
import re
import subprocess
import threading
import time
from dataclasses import replace
from pathlib import Path
from typing import Any, Callable

from .orthofinder_models import OrthofinderRunRequest, OrthofinderRunResult, ResultFiles
from .orthofinder_runtime import (
    RuntimeInfo, build_command, build_environment, collect_versions, locate_runtime,
)

__all__ = ["run_native", "terminate_process_tree", "is_fatal_line"]

_FATAL_RE = re.compile(r"^\s*(?:ERROR|FATAL)(?:\s*[:\-]|\b)", re.I)
_TRACEBACK_RE = re.compile(r"^\s*Traceback \(most recent call last\):")


def is_fatal_line(line: str) -> bool:
    """只把行首 ERROR/FATAL/Traceback 当致命；普通 WARNING 不算。"""
    return bool(_FATAL_RE.match(line) or _TRACEBACK_RE.match(line))


def terminate_process_tree(proc: subprocess.Popen[str]) -> None:
    """终止父进程及其所有子进程（Windows taskkill /T /F）。"""
    if proc.poll() is not None:
        return
    if os.name == "nt":
        try:
            subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"],
                           capture_output=True, timeout=10, check=False)
        except (OSError, subprocess.TimeoutExpired):
            pass
    else:
        try:
            os.killpg(proc.pid, 9)  # type: ignore[attr-defined]
        except Exception:
            pass
    if proc.poll() is None:
        try:
            proc.kill()
        except OSError:
            pass


def _find_result_dir(output_dir: Path) -> Path | None:
    try:
        from panvariome.pangenome import orthofinder as pg_of
    except Exception:
        return None
    found = pg_of.find_results_dir(output_dir)
    return Path(str(found["dir"])) if found.get("ok") and found.get("dir") else None


def _required_files(result_dir: Path | None) -> ResultFiles:
    if result_dir is None:
        return ResultFiles()
    og = result_dir / "Orthogroups" / "Orthogroups.tsv"
    gc = result_dir / "Orthogroups" / "Orthogroups.GeneCount.tsv"
    un = result_dir / "Orthogroups" / "Orthogroups_UnassignedGenes.tsv"
    wd = result_dir / "WorkingDirectory"
    return ResultFiles(
        results_dir=result_dir,
        orthogroups=og if og.is_file() else None,
        gene_count=gc if gc.is_file() else None,
        unassigned=un if un.is_file() else None,
        sequence_ids=wd / "SequenceIDs.txt" if (wd / "SequenceIDs.txt").is_file() else None,
        species_ids=wd / "SpeciesIDs.txt" if (wd / "SpeciesIDs.txt").is_file() else None,
    )


def run_native(
    request: OrthofinderRunRequest,
    runtime: RuntimeInfo | None = None,
    *,
    on_line: Callable[[str], None] | None = None,
    cancel: Callable[[], bool] | None = None,
    task_context: Any | None = None,
) -> OrthofinderRunResult:
    """执行冻结 Runtime；返回结果对象，不抛「运行失败」类异常（配置错误除外）。"""
    runtime = runtime or locate_runtime()
    versions = collect_versions(runtime)
    cmd = build_command(request, runtime)
    versions = replace(versions, command=tuple(cmd))

    log_path = request.log_path or request.output_dir.parent / f"{request.run_name}.log"
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    result = OrthofinderRunResult(
        status="running", log_path=log_path, species=request.input_species,
        versions=versions,
    )
    env = build_environment(runtime)
    started = time.monotonic()
    errors: list[str] = []
    warnings: list[str] = []

    kwargs: dict[str, Any] = {}
    if os.name == "nt" and hasattr(subprocess, "CREATE_NEW_PROCESS_GROUP"):
        kwargs["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP

    with log_path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("CMD: " + repr(cmd) + "\n")
        fh.write("CWD: " + str(request.project_workdir or runtime.root) + "\n\n")
        fh.flush()
        proc = subprocess.Popen(
            cmd, cwd=str(request.project_workdir or runtime.root), env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            encoding="utf-8", errors="replace", bufsize=1, **kwargs)

        lines: queue.Queue[str | None] = queue.Queue()

        def reader() -> None:
            try:
                assert proc.stdout is not None
                for raw in proc.stdout:
                    lines.put(raw.rstrip("\n"))
            finally:
                lines.put(None)

        threading.Thread(target=reader, daemon=True).start()
        reason: str | None = None
        n_line = 0

        while True:
            try:
                item = lines.get(timeout=0.2)
            except queue.Empty:
                elapsed = time.monotonic() - started
                if cancel is not None and cancel():
                    reason = "cancelled"; terminate_process_tree(proc); break
                if task_context is not None and getattr(task_context, "cancelled", False):
                    reason = "cancelled"; terminate_process_tree(proc); break
                if request.timeout_seconds > 0 and elapsed >= request.timeout_seconds:
                    reason = "timeout"; terminate_process_tree(proc); break
                continue

            if item is None:
                break

            n_line += 1
            fh.write(item + "\n")
            fh.flush()
            if on_line is not None:
                on_line(item)
            if task_context is not None:
                note = getattr(task_context, "note", None)
                if callable(note):
                    note(item)
                step = getattr(task_context, "step", None)
                if callable(step):
                    step(n_line, 0, "OrthoFinder 运行中")

            if is_fatal_line(item):
                errors.append(item.strip())
            elif "WARNING" in item.upper():
                warnings.append(item.strip())

            elapsed = time.monotonic() - started
            if cancel is not None and cancel():
                reason = "cancelled"; terminate_process_tree(proc); break
            if task_context is not None and getattr(task_context, "cancelled", False):
                reason = "cancelled"; terminate_process_tree(proc); break
            if request.timeout_seconds > 0 and elapsed >= request.timeout_seconds:
                reason = "timeout"; terminate_process_tree(proc); break

        try:
            rc = proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            terminate_process_tree(proc)
            rc = proc.wait(timeout=10)
        result.returncode = rc

    result.elapsed_seconds = round(time.monotonic() - started, 3)
    result.files = _required_files(_find_result_dir(request.output_dir))
    result.result_dir = result.files.results_dir

    if reason == "cancelled":
        result.status = "cancelled"
        result.errors = tuple(["用户取消"] + errors)
    elif reason == "timeout":
        result.status = "timeout"
        result.errors = tuple([f"运行超时（{request.timeout_seconds}s）"] + errors)
    elif rc != 0:
        result.status = "failed"
        result.errors = tuple([f"OrthoFinder 退出码 {rc}"] + errors)
    elif errors:
        result.status = "failed"
        result.errors = tuple(errors)
    elif result.files.orthogroups is None or result.files.gene_count is None:
        result.status = "failed"
        result.errors = ("结果文件不完整：缺少 Orthogroups.tsv 或 GeneCount.tsv",)
    else:
        result.status = "completed"
    result.warnings = tuple(warnings)
    return result

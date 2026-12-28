"""GUI 服务：把 Windows Runtime 集成适配层接到现有 OGDataStore。

本模块只做编排，不实现算法；长任务由调用方通过现有 `TaskRunner` 提交。
"""
from __future__ import annotations

import json
import shutil
import traceback
import uuid
from datetime import datetime
from pathlib import Path
from typing import Any, Sequence

from ..core import apppaths
from ..integrations import orthofinder_input as of_input
from ..integrations import orthofinder_result as of_result
from ..integrations import orthofinder_runner as of_runner
from ..integrations import orthofinder_runtime as of_runtime
from ..integrations.orthofinder_exceptions import (
    ExecutionError, ExecutionTimeoutError, InputValidationError,
)
from ..integrations.orthofinder_models import (
    ConvertedResult, OrthofinderRunRequest, OrthofinderRunResult,
)
from panvariome.core.exceptions import Cancelled
from .services_og import ImportReport, OGDataStore

__all__ = [
    "WINDOWS_MAX_PATH", "orthofinder_longest_path", "orthofinder_path_length",
    "max_run_id_length", "make_run_id", "create_staging_directory",
    "run_orthofinder_windows_task", "apply_converted_result",
]

WINDOWS_MAX_PATH = 259
_OF_WORKDIR = "WorkingDirectory"
_OF_ID_PAIRS_FILE = "clusters_OrthoFinder_I1.2.txt_id_pairs.txt"


def _split_species(text: str) -> list[str] | None:
    names = [x.strip() for x in text.replace("\n", ",").split(",") if x.strip()]
    return names or None


def orthofinder_longest_path(out_root: Path, run_id: str) -> Path:
    """构造 OrthoFinder 在当前 Runtime 结构下最长、最深的预期文件路径。

    来自 `files.py:80-82`（Results_<name>/WorkingDirectory）和
    `files.py:329-334`（clusters_<id>.txt + "_id_pairs.txt"）。
    """
    return (Path(out_root).resolve()
            / f"run_{run_id}"
            / f"Results_{run_id}"
            / _OF_WORKDIR
            / _OF_ID_PAIRS_FILE)


def orthofinder_path_length(out_root: Path, run_id: str) -> int:
    return len(str(orthofinder_longest_path(out_root, run_id)))


def max_run_id_length(out_root: Path) -> int:
    """二分求出保证最长预期路径 <= WINDOWS_MAX_PATH 的 run_id 上限。"""
    low, high = 0, 1024
    while low < high:
        mid = (low + high + 1) // 2
        if orthofinder_path_length(out_root, "x" * mid) <= WINDOWS_MAX_PATH:
            low = mid
        else:
            high = mid - 1
    return low


def make_run_id(out_root: Path, run_name: str | None, stamp: str,
                unique_suffix: str) -> str:
    """生成满足 Windows 路径预算的 run_id；只缩短用户可读前缀。"""
    root = Path(out_root).resolve()
    minimum = f"{stamp}_{unique_suffix}"
    budget = max_run_id_length(root)
    if len(minimum) > budget:
        longest = str(orthofinder_longest_path(root, minimum))
        message = (
            "OG 推断无法启动：输出目录路径过长，无法容纳最短 run_id。\n\n"
            f"输出根目录：{root}\n"
            f"最长预期路径：{longest}\n"
            f"当前长度：{len(longest)}\n"
            f"允许最大长度：{WINDOWS_MAX_PATH}\n\n"
            "建议：更换更短的输出目录，例如 D:\\pv 或 userdata 下的结果目录。"
        )
        raise InputValidationError(message)

    prefix = run_name or "og"
    # 有前缀时格式为 prefix + "_" + stamp + "_" + suffix，比最短格式多一个下划线。
    prefix_budget = budget - len(stamp) - 2 - len(unique_suffix)
    if prefix_budget > 0:
        prefix = prefix[:prefix_budget]
    else:
        prefix = ""
    run_id = f"{prefix}_{stamp}_{unique_suffix}" if prefix else minimum
    if orthofinder_path_length(root, run_id) > WINDOWS_MAX_PATH:
        raise InputValidationError(
            f"生成的 run_id 仍超出路径预算：run_id={run_id}；root={root}")
    return run_id


def _assert_usable_dir(path: Path) -> None:
    probe = path / f".write_test_{uuid.uuid4().hex}"
    try:
        with probe.open("x", encoding="ascii") as fh:
            fh.write("ok")
    except OSError as exc:
        raise InputValidationError(
            f"staging_root 写入测试失败：path={path}；"
            f"probe={probe}；operation=write；Windows 错误：{exc}") from exc
    try:
        probe.unlink()
    except OSError as exc:
        raise InputValidationError(
            f"staging_root 写入测试失败：path={path}；"
            f"probe={probe}；operation=unlink；Windows 错误：{exc}") from exc


def create_staging_directory(staging_root: Path, run_id: str) -> Path:
    """有界地创建唯一 staging 子目录；PermissionError 不重试。"""
    root = Path(staging_root).resolve()
    try:
        root.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise InputValidationError(
            f"无法创建 staging 根目录：staging_root={root}；"
            f"operation=mkdir；Windows 错误：{exc}") from exc
    if not root.is_dir():
        raise InputValidationError(
            f"staging 根目录不是目录：staging_root={root}；operation=is_dir")
    _assert_usable_dir(root)

    for _attempt in range(10):
        candidate = root / f"of_{run_id}_{uuid.uuid4().hex}"
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            continue
        except PermissionError as exc:
            raise InputValidationError(
                f"无法创建 staging 子目录：staging_root={root}；"
                f"candidate={candidate}；operation=mkdir；Windows 错误：{exc}") from exc
        except OSError as exc:
            raise InputValidationError(
                f"无法创建 staging 子目录：staging_root={root}；"
                f"candidate={candidate}；operation=mkdir；Windows 错误：{exc}") from exc

    raise InputValidationError(
        f"10 次名称冲突后仍无法创建唯一 staging 目录：staging_root={root}；"
        f"run_id={run_id}；operation=mkdir")


def _assert_output_root_ready(ctx: Any, root: Path) -> None:
    """在启动 Runtime 前验证输出根目录可创建任务目录并实际写入。"""
    ctx.note("[OG] 开始检查输出目录")
    ctx.note(f"[OG] output_root={root}")
    probe_dir = root / f".og_dir_test_{uuid.uuid4().hex}"
    try:
        if root.exists() and not root.is_dir():
            raise NotADirectoryError(f"输出路径指向普通文件：{root}")
        root.mkdir(parents=True, exist_ok=True)
        if not root.is_dir():
            raise NotADirectoryError(f"输出路径不是目录：{root}")
        probe_dir.mkdir(parents=True, exist_ok=False)
        ok, error = apppaths.check_writable(
            probe_dir, probe_name=f".og_write_test_{uuid.uuid4().hex}")
        if not ok:
            raise error or OSError(f"未知写入错误：{probe_dir}")
    except OSError as exc:
        message = (
            "OG 推断无法启动：输出目录不可写。\n\n"
            f"目录：{root}\n\n"
            f"原因：{exc}\n\n"
            "建议：选择一个具有写入权限的输出目录，"
            "例如 PanVariome userdata/orthofinder_results。"
        )
        ctx.note(f"[OG] 输出目录预检失败：\n{message}")
        raise InputValidationError(message) from exc
    finally:
        if probe_dir.exists():
            try:
                shutil.rmtree(probe_dir)
            except OSError as exc:
                ctx.note(f"警告：清理输出目录预检临时目录失败：{probe_dir}；{exc}")
    ctx.note(f"[OG] 输出目录可写：{root}")


def _cleanup_staging(ctx: Any, staging_dir: Path) -> None:
    try:
        shutil.rmtree(staging_dir)
    except OSError as exc:
        ctx.note(f"警告：清理 staging 失败：{staging_dir}；{exc}")


def run_orthofinder_windows_task(
    ctx: Any,
    *,
    fasta_paths: Sequence[Path],
    out_root: Path | None = None,
    species_text: str = "",
    threads: int = 2,
    timeout_seconds: float = 3600.0,
    run_name: str | None = None,
    project_root: Path | None = None,
    runtime_root: Path | None = None,
) -> ConvertedResult:
    """在现有 TaskContext 中执行一次 Windows Runtime OG-only 推断并转换结果。"""
    ctx.note("检查 OrthoFinder Windows Runtime…")
    info = of_runtime.locate_runtime(runtime_root)
    versions = of_runtime.collect_versions(info)

    root = Path(out_root) if out_root is not None else apppaths.outputs_dir() / "orthofinder_windows"
    root = root.resolve()
    _assert_output_root_ready(ctx, root)

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    unique_suffix = uuid.uuid4().hex[:8]
    run_id = make_run_id(root, run_name, stamp, unique_suffix)
    longest_path = orthofinder_longest_path(root, run_id)
    longest_len = len(str(longest_path))
    ctx.note(f"[OG] 最长预期路径长度={longest_len}/{WINDOWS_MAX_PATH}")
    if longest_len > WINDOWS_MAX_PATH:
        raise InputValidationError(
            "OG 推断无法启动：OrthoFinder 最长预期路径超过 Windows MAX_PATH。\n\n"
            f"路径：{longest_path}\n长度：{longest_len}\n允许最大长度：{WINDOWS_MAX_PATH}\n\n"
            "建议：更换更短的输出目录，例如 D:\\pv 或 userdata 下的结果目录。")

    output_dir = (root / f"run_{run_id}").resolve()

    staging_root = apppaths.staging_dir()
    ctx.note("[OG] 开始准备 staging 目录")
    ctx.note(f"[OG] staging_root={staging_root}")
    try:
        staging_dir = create_staging_directory(staging_root, run_id)
    except Exception:
        ctx.note(f"[OG] staging 创建失败：\n{traceback.format_exc()}")
        raise
    ctx.note(f"[OG] staging 目录创建成功：{staging_dir}")

    keep_staging = False
    try:
        ctx.note("校验并准备 FASTA staging…")
        species = of_input.prepare_inputs(
            list(fasta_paths), staging_dir,
            species_names=_split_species(species_text),
            software_version=versions.orthofinder)
        ctx.step(1, 4, "FASTA staging 完成")

        log_dir = apppaths.logs_dir()
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / f"og_{run_id}.log"

        request = OrthofinderRunRequest(
            input_species=species, staging_dir=staging_dir, output_dir=output_dir,
            threads=int(threads), run_name=run_id, timeout_seconds=float(timeout_seconds),
            project_workdir=project_root or root,
            log_path=log_path)

        cmd = of_runtime.build_command(request, info)
        ctx.note("命令：" + " ".join(cmd))

        run: OrthofinderRunResult = of_runner.run_native(
            request, info, on_line=lambda line: ctx.note(line),
            cancel=lambda: bool(getattr(ctx, "cancelled", False)), task_context=ctx)
        ctx.step(3, 4, "Runtime 执行结束：" + run.status)

        if getattr(ctx, "cancelled", False):
            raise Cancelled("用户已取消 OrthoFinder 运行")
        if run.status == "cancelled":
            raise Cancelled("用户已取消 OrthoFinder 运行")
        if run.status == "timeout":
            raise ExecutionTimeoutError(f"OrthoFinder 运行超时（{timeout_seconds}s）",
                                        log_path=str(run.log_path or ""))
        if run.status != "completed":
            raise ExecutionError("；".join(run.errors[:3]) or "OrthoFinder 运行失败",
                                 log_path=str(run.log_path or ""), returncode=run.returncode)

        converted = of_result.convert_result(
            run, species, converted_dir=output_dir / "converted")
        if getattr(ctx, "cancelled", False):
            raise Cancelled("用户已取消 OrthoFinder 运行")

        metadata = {
            "status": run.status,
            "returncode": run.returncode,
            "elapsed_seconds": run.elapsed_seconds,
            "versions": run.versions.as_dict(),
            "species": [{
                "species_id": s.species_id, "species_name": s.species_name,
                "source_fasta": str(s.fasta_path), "staged_fasta": str(s.staged_fasta_path),
                "sha256": s.fasta_sha256, "sequence_count": s.sequence_count,
            } for s in species],
            "files": {
                "log": str(run.log_path or ""), "results_dir": str(run.result_dir or ""),
                "converted_dir": str(converted.files.converted_dir or ""),
            },
            "warnings": list(run.warnings) + list(converted.warnings),
            "generated_at": datetime.now().isoformat(timespec="seconds"),
        }
        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / "run_metadata.json").write_text(
            json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        shutil.copy2(staging_dir / "input_manifest.json",
                     output_dir / "input_manifest.json")
        ctx.step(4, 4, "结果转换完成")
        return converted
    finally:
        if not keep_staging:
            _cleanup_staging(ctx, staging_dir)


def apply_converted_result(store: OGDataStore, converted: ConvertedResult) -> ImportReport:
    """把转换结果灌入现有 OGDataStore，不改项目 schema。"""
    report = ImportReport(
        "orthofinder_og", True, str(converted.files.results_dir or ""),
        [f"OG 行数：{converted.gene_count.mat.shape[0]}",
         f"Genome 列数：{converted.gene_count.mat.shape[1]}",
         f"映射基因数：{len(converted.mappings)}"])
    mapping_rows = [{
        "species_id": m.species_id, "original_id": m.original_id,
        "orthofinder_species_id": m.orthofinder_species_id,
        "orthofinder_sequence_id": m.orthofinder_sequence_id,
    } for m in converted.mappings]
    metadata = {
        "converted_dir": str(converted.files.converted_dir or ""),
        "results_dir": str(converted.files.results_dir or ""),
        "mappings": mapping_rows,
        "versions": converted.run.versions.as_dict(),
        "warnings": list(converted.warnings),
    }
    # 先构造完整数据，再一次性提交，避免中途异常留下半套 store 状态。
    store.gene_count = converted.gene_count
    store.orthofinder = metadata
    store.reports.append(report)
    return report

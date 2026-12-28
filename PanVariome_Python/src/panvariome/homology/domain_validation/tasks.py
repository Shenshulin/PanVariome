"""Domain Validation 任务持久化、批次 Gate 与恢复逻辑。

严格遵循 docs/phase2_design_revision.md：

* 每批最多 30 个 Job；批内全部进入终态后才开下一批。
* SUBMISSION_UNKNOWN / JOB_NOT_FOUND / BLOCKED 不自动重新提交；
  只有 `user_approved=True` 才能回到 PENDING。
* Task metadata 原子写入；中断恢复时不重复提交已完成任务。
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

from panvariome.core.exceptions import PanVariomeError
from panvariome.integrations.domain_api_client import (
    ApiErrorCode, DomainApiClient, DomainApiError,
)

from .cache import DomainCache, atomic_write_json
from .models import (
    DomainTask, SequenceType, SubmissionMode, TaskStatus, transition,
)

__all__ = [
    "MAX_JOBS_PER_BATCH", "BatchGate", "TaskStore", "TaskManager",
]

MAX_JOBS_PER_BATCH = 30
_TERMINAL = {
    TaskStatus.COMPLETED, TaskStatus.FAILED, TaskStatus.BLOCKED,
    TaskStatus.JOB_NOT_FOUND, TaskStatus.CANCELLED, TaskStatus.SUBMISSION_UNKNOWN,
}
_RECOVERABLE_WITH_JOB = {TaskStatus.SUBMITTING, TaskStatus.RUNNING,
                         TaskStatus.DOWNLOADING, TaskStatus.PARSING}


class BatchGate:
    """批次门控：每批 ≤30 Job，全部终态后才开下一批。"""

    def __init__(self, max_jobs: int = MAX_JOBS_PER_BATCH) -> None:
        self.max_jobs = int(max_jobs)
        self._active: set[str] = set()

    @property
    def active_count(self) -> int:
        return len(self._active)

    @property
    def batch_open(self) -> bool:
        return bool(self._active)

    def can_submit(self) -> bool:
        return len(self._active) < self.max_jobs

    def acquire(self, task_id: str) -> bool:
        if task_id in self._active:
            return True
        if not self.can_submit():
            return False
        self._active.add(task_id)
        return True

    def mark_terminal(self, task_id: str) -> None:
        self._active.discard(task_id)

    def reset(self) -> None:
        self._active.clear()


class TaskStore:
    """任务元数据 JSON 原子持久化。"""

    def __init__(self, path: Path | str) -> None:
        self.path = Path(path).expanduser().resolve()

    def load(self) -> list[DomainTask]:
        if not self.path.is_file():
            return []
        try:
            payload = json.loads(self.path.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            return []
        rows = payload.get("tasks", []) if isinstance(payload, Mapping) else payload
        result: list[DomainTask] = []
        for row in rows or []:
            try:
                result.append(DomainTask.from_dict(row))
            except Exception:  # noqa: BLE001
                continue
        return result

    def save(self, tasks: Sequence[DomainTask]) -> Path:
        payload = {"schema": "panhomo-domain-tasks/1",
                   "tasks": [t.to_dict() for t in tasks]}
        return atomic_write_json(self.path, payload)

    def upsert(self, tasks: Sequence[DomainTask], task: DomainTask) -> list[DomainTask]:
        rows = list(tasks)
        for i, existing in enumerate(rows):
            if existing.task_id == task.task_id:
                rows[i] = task
                break
        else:
            rows.append(task)
        self.save(rows)
        return rows


class TaskManager:
    """任务去重、状态推进、批次控制与中断恢复。

    网络请求仍由调用方在 TaskRunner 后台线程触发；本类只管理状态与元数据。
    """

    def __init__(self, store: TaskStore, *, cache: DomainCache | None = None,
                 client: DomainApiClient | None = None,
                 gate: BatchGate | None = None) -> None:
        self.store = store
        self.cache = cache
        self.client = client
        self.gate = gate or BatchGate()

    # ---- 创建与去重 -----------------------------------------------------
    def create_task(self, *, sequence_sha256: str,
                    analysis_fingerprint: str,
                    sequence_id: str, sequence_type: SequenceType,
                    run_id: str = "", genome_id: str = "",
                    submission_mode: SubmissionMode = SubmissionMode.SINGLE) -> tuple[DomainTask, bool]:
        """返回 (task, created)。相同 dedupe_key 已存在则不重复创建。"""
        if submission_mode is SubmissionMode.MULTI:
            raise PanVariomeError("Multi-sequence Job 尚未启用；Phase 2 只支持 single")
        tasks = self.store.load()
        key = (sequence_sha256, analysis_fingerprint)
        for existing in tasks:
            if existing.dedupe_key() == key and existing.status not in (
                    TaskStatus.FAILED, TaskStatus.CANCELLED):
                return existing, False
        task = DomainTask(
            run_id=run_id, genome_id=genome_id, sequence_id=sequence_id,
            sequence_sha256=sequence_sha256,
            sequence_type=SequenceType(sequence_type),
            analysis_fingerprint=analysis_fingerprint,
            submission_mode=SubmissionMode.SINGLE,
        )
        self.store.upsert(tasks, task)
        return task, True

    # ---- 状态推进 -------------------------------------------------------
    def set_status(self, task: DomainTask, target: TaskStatus, *,
                   user_approved: bool = False,
                   api_job_id: str | None = None,
                   error_code: str = "", error_message: str = "") -> DomainTask:
        all_tasks = self.store.load()
        current = next((t for t in all_tasks if t.task_id == task.task_id), task)
        new_status = transition(current.status, target, user_approved=user_approved)
        current.status = new_status
        if api_job_id is not None:
            current.api_job_id = api_job_id
        if error_code:
            current.error_code = error_code
        if error_message:
            current.error_message = error_message
        if new_status in _TERMINAL:
            current.completion_time = current.completion_time or _now()
            self.gate.mark_terminal(current.task_id)
        if new_status == TaskStatus.PENDING:
            current.completion_time = ""
        self.store.upsert(all_tasks, current)
        task.status = current.status
        task.api_job_id = current.api_job_id
        task.error_code = current.error_code
        task.error_message = current.error_message
        task.completion_time = current.completion_time
        return current

    def requeue(self, task: DomainTask, *, user_approved: bool) -> DomainTask:
        """用户主动把 FAILED/BLOCKED/JOB_NOT_FOUND/SUBMISSION_UNKNOWN 重置为 PENDING。"""
        return self.set_status(task, TaskStatus.PENDING, user_approved=user_approved)

    # ---- 批次提交选择 ---------------------------------------------------
    def next_submittable(self, tasks: Sequence[DomainTask] | None = None) -> DomainTask | None:
        rows = list(tasks if tasks is not None else self.store.load())
        if not self.gate.can_submit():
            return None
        candidates = [t for t in rows if t.status == TaskStatus.PENDING]
        if not candidates:
            return None
        # 稳定顺序：先参考后候选，再按 sequence_id
        candidates.sort(key=lambda t: (t.sequence_type != SequenceType.REFERENCE,
                                       t.sequence_id))
        return candidates[0]

    def acquire(self, task: DomainTask) -> bool:
        return self.gate.acquire(task.task_id)

    # ---- 恢复 -----------------------------------------------------------
    def recover(self, *, client: DomainApiClient | None = None) -> dict[str, Any]:
        """中断恢复：只轮询已有 Job，绝不自动重新提交。

        - COMPLETED：校验 artifact 存在，缺则仅重新下载结果（需 cache/client）
        - SUBMITTING/RUNNING/DOWNLOADING/PARSING：用 API_Job_ID 继续 poll
        - NOT_FOUND -> JOB_NOT_FOUND（保留 job id，不回 PENDING）
        - SUBMISSION_UNKNOWN / BLOCKED / FAILED / JOB_NOT_FOUND：保持原状态
        """
        api = client or self.client
        tasks = self.store.load()
        summary = {"poll": 0, "not_found": 0, "completed": 0, "unchanged": 0,
                   "redownload": 0}
        for task in tasks:
            if task.status in _RECOVERABLE_WITH_JOB and task.api_job_id:
                if api is None:
                    summary["unchanged"] += 1
                    continue
                try:
                    status = api.get_status(task.api_job_id)
                except DomainApiError as exc:
                    if exc.code == ApiErrorCode.JOB_NOT_FOUND:
                        self.set_status(task, TaskStatus.JOB_NOT_FOUND,
                                        error_code=exc.code.value,
                                        error_message=str(exc))
                        summary["not_found"] += 1
                    else:
                        summary["unchanged"] += 1
                    continue
                summary["poll"] += 1
                if status == "FINISHED":
                    self.set_status(task, TaskStatus.DOWNLOADING)
                    summary["completed"] += 1
                elif status == "NOT_FOUND":
                    self.set_status(task, TaskStatus.JOB_NOT_FOUND,
                                    error_code=ApiErrorCode.JOB_NOT_FOUND.value,
                                    error_message="API 返回 NOT_FOUND；保留原 job id")
                    summary["not_found"] += 1
                elif status in ("FAILED", "ERROR"):
                    self.set_status(
                        task, TaskStatus.FAILED,
                        error_code=ApiErrorCode.INVALID_RESPONSE.value,
                        error_message=f"API job status={status}")
                    summary["unchanged"] += 1
                else:
                    summary["unchanged"] += 1
            elif task.status == TaskStatus.COMPLETED and self.cache is not None:
                if not self.cache.has_analysis(task.analysis_fingerprint):
                    summary["redownload"] += 1
            else:
                summary["unchanged"] += 1
        return summary


def _now() -> str:
    from datetime import datetime, timezone
    return datetime.now(timezone.utc).isoformat(timespec="seconds")

"""Domain Validation 任务模型与状态机。

状态机严格遵循 docs/phase2_design_revision.md：

* SUBMISSION_UNKNOWN：POST 已发出但未获得明确响应，禁止自动重新提交；
* JOB_NOT_FOUND：保留原 API_Job_ID，禁止自动重置 PENDING；
* BLOCKED：fair-use 封锁，只能由用户主动恢复。

只有显式 `user_approved=True` 才能从终态/异常态回到 PENDING。
"""

from __future__ import annotations

import uuid
from dataclasses import dataclass, field, fields
from datetime import datetime, timezone
from enum import Enum
from typing import Any, Mapping

from panvariome.core.exceptions import PanVariomeError

__all__ = [
    "SequenceType", "SubmissionMode", "TaskStatus", "InvalidTaskTransition",
    "DomainTask", "allowed_transitions", "transition", "new_task_id", "utc_now",
]


class SequenceType(str, Enum):
    REFERENCE = "Reference"
    CANDIDATE = "Candidate"


class SubmissionMode(str, Enum):
    """Phase 2 只实现 SINGLE；MULTI 为预留接口，未启用。"""
    SINGLE = "single"
    MULTI = "multi"


class TaskStatus(str, Enum):
    PENDING = "PENDING"
    SUBMITTING = "SUBMITTING"
    SUBMISSION_UNKNOWN = "SUBMISSION_UNKNOWN"
    RUNNING = "RUNNING"
    DOWNLOADING = "DOWNLOADING"
    PARSING = "PARSING"
    COMPLETED = "COMPLETED"
    FAILED = "FAILED"
    BLOCKED = "BLOCKED"
    JOB_NOT_FOUND = "JOB_NOT_FOUND"
    CANCELLED = "CANCELLED"


class InvalidTaskTransition(PanVariomeError):
    """非法状态迁移。"""


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def new_task_id() -> str:
    return f"dom-{uuid.uuid4().hex}"


#: 允许的迁移边。用户主动恢复用 PENDING 入边表达，调用方必须传
#: `user_approved=True`，避免在恢复流程里被自动触发。
_ALLOWED: dict[TaskStatus, set[TaskStatus]] = {
    TaskStatus.PENDING: {TaskStatus.SUBMITTING, TaskStatus.CANCELLED},
    TaskStatus.SUBMITTING: {
        TaskStatus.RUNNING, TaskStatus.FAILED, TaskStatus.BLOCKED,
        TaskStatus.SUBMISSION_UNKNOWN, TaskStatus.CANCELLED,
    },
    TaskStatus.SUBMISSION_UNKNOWN: {TaskStatus.PENDING, TaskStatus.CANCELLED},
    TaskStatus.RUNNING: {
        TaskStatus.DOWNLOADING, TaskStatus.FAILED, TaskStatus.JOB_NOT_FOUND,
        TaskStatus.CANCELLED,
    },
    TaskStatus.DOWNLOADING: {
        TaskStatus.PARSING, TaskStatus.FAILED, TaskStatus.JOB_NOT_FOUND,
        TaskStatus.CANCELLED,
    },
    TaskStatus.PARSING: {TaskStatus.COMPLETED, TaskStatus.FAILED, TaskStatus.CANCELLED},
    TaskStatus.COMPLETED: set(),
    TaskStatus.FAILED: {TaskStatus.PENDING, TaskStatus.CANCELLED},
    TaskStatus.BLOCKED: {TaskStatus.PENDING, TaskStatus.CANCELLED},
    TaskStatus.JOB_NOT_FOUND: {TaskStatus.PENDING, TaskStatus.CANCELLED},
    TaskStatus.CANCELLED: set(),
}

_USER_APPROVED_ONLY = {
    (TaskStatus.SUBMISSION_UNKNOWN, TaskStatus.PENDING),
    (TaskStatus.FAILED, TaskStatus.PENDING),
    (TaskStatus.BLOCKED, TaskStatus.PENDING),
    (TaskStatus.JOB_NOT_FOUND, TaskStatus.PENDING),
}


def allowed_transitions(status: TaskStatus) -> frozenset[TaskStatus]:
    return frozenset(_ALLOWED.get(TaskStatus(status), set()))


def transition(status: TaskStatus, target: TaskStatus, *,
               user_approved: bool = False) -> TaskStatus:
    """校验并返回目标状态；非法迁移抛 `InvalidTaskTransition`。"""
    status, target = TaskStatus(status), TaskStatus(target)
    if target not in _ALLOWED.get(status, set()):
        raise InvalidTaskTransition(f"不允许的状态迁移：{status.value} -> {target.value}")
    if (status, target) in _USER_APPROVED_ONLY and not user_approved:
        raise InvalidTaskTransition(
            f"{status.value} -> {target.value} 必须由用户主动确认，不能自动执行")
    return target


@dataclass(slots=True)
class DomainTask:
    """一个序列的结构域分析任务。"""
    task_id: str = field(default_factory=new_task_id)
    run_id: str = ""
    genome_id: str = ""
    sequence_id: str = ""
    sequence_sha256: str = ""
    sequence_type: SequenceType = SequenceType.CANDIDATE
    api_job_id: str = ""
    status: TaskStatus = TaskStatus.PENDING
    retry_count: int = 0
    error_code: str = ""
    error_message: str = ""
    submission_time: str = ""
    completion_time: str = ""
    analysis_fingerprint: str = ""
    submission_mode: SubmissionMode = SubmissionMode.SINGLE
    #: 原始响应/中间文件路径由 Result Artifact 管理，这里只存引用。
    raw_response_path: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "task_id": self.task_id, "run_id": self.run_id,
            "genome_id": self.genome_id, "sequence_id": self.sequence_id,
            "sequence_sha256": self.sequence_sha256,
            "sequence_type": self.sequence_type.value,
            "api_job_id": self.api_job_id, "status": self.status.value,
            "retry_count": int(self.retry_count),
            "error_code": self.error_code, "error_message": self.error_message,
            "submission_time": self.submission_time,
            "completion_time": self.completion_time,
            "analysis_fingerprint": self.analysis_fingerprint,
            "submission_mode": self.submission_mode.value,
            "raw_response_path": self.raw_response_path,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "DomainTask":
        known = {f.name for f in fields(cls)}
        payload = {k: v for k, v in data.items() if k in known}
        for key, enum_cls in (("sequence_type", SequenceType),
                              ("status", TaskStatus),
                              ("submission_mode", SubmissionMode)):
            if key in payload and not isinstance(payload[key], enum_cls):
                try:
                    payload[key] = enum_cls(str(payload[key]))
                except ValueError:
                    payload[key] = None
            if payload.get(key) is None:
                payload.pop(key, None)
        return cls(**payload)

    def dedupe_key(self) -> tuple[str, str]:
        return (self.sequence_sha256, self.analysis_fingerprint)

"""Domain Architecture Validation 基础设施（Phase 2）。

只提供 API 客户端之上的任务管理、缓存、原子持久化与能力检查；
不包含架构分组、候选比较、分类、GUI，也不触碰 B1/B2 与 family-sequence/5。
"""

from .capability import CapabilityReport, check_api_capability
from .cache import (
    DomainCache, analysis_fingerprint, atomic_write_json, sequence_sha256,
)
from .models import DomainTask, SequenceType, SubmissionMode, TaskStatus
from .tasks import BatchGate, MAX_JOBS_PER_BATCH, TaskManager, TaskStore

__all__ = [
    "CapabilityReport", "check_api_capability", "DomainCache",
    "analysis_fingerprint", "sequence_sha256", "atomic_write_json",
    "DomainTask", "SequenceType", "SubmissionMode", "TaskStatus",
    "BatchGate", "MAX_JOBS_PER_BATCH", "TaskManager", "TaskStore",
]

"""API 可用性检查服务（用户主动触发）。

严格遵循 docs/phase2_design_revision.md 第 6 节：

1. 不自动反复提交任务；
2. 用户主动触发一次测试；
3. 首先验证服务状态（只读 InterPro lookup + iprscan5 status 端点）；
4. 服务允许时只提交一条测试序列；
5. 成功后保存 Job ID 和原始结果；
6. 服务仍封锁时明确报告，不继续提交。

本模块所有网络调用都是同步的；调用方必须在 TaskRunner 后台线程执行。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Mapping

from panvariome.integrations.domain_api_client import (
    INTERPRO_LOOKUP_URL, TEST_JOB_ID, ApiErrorCode, DomainApiClient, DomainApiError,
)

from .cache import DomainCache

__all__ = ["CapabilityReport", "check_api_capability"]

TEST_SEQUENCE = "MSDVAIVKEGWLHKRGEYIKTWRPRYFLLKNDGTFIGYKERPQDVDQREAPLNNFSVAQC"


@dataclass(slots=True)
class CapabilityReport:
    available: bool = False
    blocked: bool = False
    precheck_ok: bool = False
    submit_attempted: bool = False
    job_id: str = ""
    error_code: str = ""
    message: str = ""
    raw_response: str = ""
    checked_at: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))

    def to_dict(self) -> dict[str, Any]:
        return {
            "available": self.available, "blocked": self.blocked,
            "precheck_ok": self.precheck_ok,
            "submit_attempted": self.submit_attempted,
            "job_id": self.job_id, "error_code": self.error_code,
            "message": self.message, "raw_response": self.raw_response,
            "checked_at": self.checked_at,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "CapabilityReport":
        return cls(**{k: v for k, v in data.items() if k in {
            "available", "blocked", "precheck_ok", "submit_attempted",
            "job_id", "error_code", "message", "raw_response", "checked_at"}})


def check_api_capability(*, client: DomainApiClient, cache: DomainCache,
                         email: str,
                         test_sequence: str = TEST_SEQUENCE) -> CapabilityReport:
    """执行一次用户主动触发的能力检查。不做循环重试。"""
    report = CapabilityReport()

    # Step 1: 只读预检（InterPro lookup API）
    try:
        response = client.transport("GET", INTERPRO_LOOKUP_URL, data=None,
                                    headers={"Accept": "application/json"},
                                    timeout=30.0)
        if response.status_code >= 400:
            report.message = f"InterPro lookup 预检失败：HTTP {response.status_code}"
            cache.save_capability(report.to_dict())
            return report
    except Exception as exc:  # noqa: BLE001
        report.message = f"InterPro lookup 预检异常：{type(exc).__name__}: {exc}"
        cache.save_capability(report.to_dict())
        return report

    # Step 2: 只读预检 iprscan5 status 端点（不存在的 job id）
    try:
        status = client.get_status(TEST_JOB_ID)
        # NOT_FOUND 表示端点有效；其余状态也可继续，只要不是封锁错误
        report.precheck_ok = True
        if status == "NOT_FOUND":
            report.message = "只读预检通过：status 端点有效"
    except DomainApiError as exc:
        if exc.code == ApiErrorCode.BLOCKED_TEMPORARY:
            report.blocked = True
            report.error_code = exc.code.value
            report.message = "InterProScan 服务临时封锁，未提交测试序列"
            report.raw_response = exc.raw_body.decode("utf-8", "replace")
            cache.save_capability(report.to_dict())
            return report
        report.message = f"status 预检异常：{exc.code.value}: {exc}"
        report.error_code = exc.code.value
        cache.save_capability(report.to_dict())
        return report
    except Exception as exc:  # noqa: BLE001
        report.message = f"status 预检异常：{type(exc).__name__}: {exc}"
        cache.save_capability(report.to_dict())
        return report

    # Step 3: 只提交一条测试序列
    report.submit_attempted = True
    try:
        job_id = client.submit_job(test_sequence, email=email)
    except DomainApiError as exc:
        report.error_code = exc.code.value
        report.message = f"测试提交失败：{exc.code.value}: {exc}"
        report.raw_response = exc.raw_body.decode("utf-8", "replace")
        report.blocked = exc.code in (ApiErrorCode.BLOCKED_TEMPORARY,
                                      ApiErrorCode.RATE_LIMITED,
                                      ApiErrorCode.FORBIDDEN)
        cache.save_capability(report.to_dict())
        return report
    except Exception as exc:  # noqa: BLE001
        report.error_code = ApiErrorCode.UNKNOWN.value
        report.message = f"测试提交异常：{type(exc).__name__}: {exc}"
        cache.save_capability(report.to_dict())
        return report

    # Step 4: 成功：保存 Job ID 与原始 JSON 结果
    report.job_id = job_id
    try:
        raw = client.get_result(job_id, fmt="json")
        artifact = cache.put_artifact(
            "api-capability-test", "json", raw, sequence_type="capability",
            version_source="capability-check")
        report.message = f"API 可用；测试 Job {job_id}；原始结果 {artifact}"
        report.available = True
    except DomainApiError as exc:
        # 提交成功但结果暂未就绪：保留 job id，不重复提交
        report.message = (f"测试 Job 已提交：{job_id}，但结果获取失败："
                          f"{exc.code.value}: {exc}")
        report.error_code = exc.code.value
    cache.save_capability(report.to_dict())
    return report

"""InterProScan REST API 客户端（Domain Validation Phase 2）。

严格遵循 docs/phase2_design_revision.md：

* 默认且本阶段唯一实现的提交模式是 **Single-sequence Job**；
  Multi-sequence Job 只保留枚举接口，未启用。
* `BLOCKED_TEMPORARY` / `SUBMISSION_UNKNOWN` / `JOB_NOT_FOUND` / `FORBIDDEN`
  不自动重试或重新提交。
* 只有 `NETWORK_TIMEOUT` / `NETWORK_ERROR` / `SERVER_ERROR` 进入指数退避重试；
  `RATE_LIMITED`(429) 最多重试一次。
* HTTP 传输层可注入（transport），便于 mock 测试；所有网络调用是同步阻塞的，
  调用方必须在后台线程/任务中执行，不得放在 GUI 主线程。

端点（可配置 base URL，应对迁移期变化）：

    POST {base}/run/
    GET  {base}/status/{job_id}
    GET  {base}/result/{job_id}/{fmt}
"""

from __future__ import annotations

import json
import os
import random
import socket
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from enum import Enum
from typing import Any, Callable, Mapping

from panvariome.core.exceptions import PanVariomeError

__all__ = [
    "ApiErrorCode", "DomainApiError", "HttpResponse", "DomainApiClient",
    "classify_api_error", "validate_api_response", "DEFAULT_BASE_URL",
    "INTERPRO_LOOKUP_URL", "normalize_status",
]

DEFAULT_BASE_URL = "https://www.ebi.ac.uk/Tools/services/rest/iprscan5"
BASE_URL_ENV = "PANVAR_IPRSCAN_BASE"
INTERPRO_LOOKUP_URL = "https://www.ebi.ac.uk/interpro/api/entry/interpro/IPR000719"
TEST_JOB_ID = "INVALID_JOB_PANVAR_CAPABILITY"

#: 明文状态归一化为有限集合；未知值归到 ERROR，原始值由调用方保留。
KNOWN_STATUSES = ("RUNNING", "FINISHED", "FAILED", "ERROR", "NOT_FOUND")
normalize_status = lambda text: str(text or "").strip().upper() or "ERROR"  # noqa: E731


class ApiErrorCode(str, Enum):
    BLOCKED_TEMPORARY = "BLOCKED_TEMPORARY"
    RATE_LIMITED = "RATE_LIMITED"
    FORBIDDEN = "FORBIDDEN"
    NETWORK_TIMEOUT = "NETWORK_TIMEOUT"
    NETWORK_ERROR = "NETWORK_ERROR"
    SERVER_ERROR = "SERVER_ERROR"
    JOB_NOT_FOUND = "JOB_NOT_FOUND"
    SUBMISSION_UNKNOWN = "SUBMISSION_UNKNOWN"
    INVALID_RESPONSE = "INVALID_RESPONSE"
    UNKNOWN = "UNKNOWN"


class DomainApiError(PanVariomeError):
    """带分类码的 API 异常。

    `raw_body` 保存服务端原始响应（封锁 XML / 错误 XML 等），便于追溯。
    `job_id_hint` 用于 SUBMISSION_UNKNOWN：POST 已发出但响应不明时，
    服务端可能已经创建了 job，不能自动重新提交。
    """

    def __init__(self, code: ApiErrorCode, message: str, *,
                 http_status: int | None = None,
                 raw_body: bytes | None = None,
                 job_id_hint: str | None = None) -> None:
        super().__init__(message)
        self.code = code
        self.http_status = http_status
        self.raw_body = raw_body or b""
        self.job_id_hint = job_id_hint


@dataclass(slots=True)
class HttpResponse:
    status_code: int
    body: bytes
    headers: Mapping[str, str] | None = None


Transport = Callable[..., HttpResponse]


def _default_transport(method: str, url: str, *, data: bytes | None,
                       headers: Mapping[str, str] | None,
                       timeout: float) -> HttpResponse:
    req = urllib.request.Request(url, data=data, method=method)
    for key, value in (headers or {}).items():
        req.add_header(key, value)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return HttpResponse(status_code=int(resp.status), body=resp.read(),
                            headers=dict(resp.headers.items()))


def _body_text(response: HttpResponse | None) -> str:
    if response is None:
        return ""
    return response.body.decode("utf-8", "replace")


def classify_api_error(exc: BaseException | None,
                       response: HttpResponse | None = None) -> ApiErrorCode:
    """把任意异常/HTTP 响应归到有限的 `ApiErrorCode`。"""
    if isinstance(exc, DomainApiError):
        return exc.code
    if response is not None:
        text = _body_text(response)
        low = text.lower()
        if response.status_code == 400 and ("blocked" in low or "fair-use" in low or "fair use" in low):
            return ApiErrorCode.BLOCKED_TEMPORARY
        if response.status_code == 403:
            return ApiErrorCode.FORBIDDEN
        if response.status_code == 429:
            return ApiErrorCode.RATE_LIMITED
        if response.status_code == 404:
            return ApiErrorCode.JOB_NOT_FOUND
        if 500 <= response.status_code < 600:
            return ApiErrorCode.SERVER_ERROR
        if response.status_code >= 400:
            return ApiErrorCode.INVALID_RESPONSE
    if exc is None:
        return ApiErrorCode.UNKNOWN
    if isinstance(exc, (socket.timeout, TimeoutError)):
        return ApiErrorCode.NETWORK_TIMEOUT
    if isinstance(exc, urllib.error.HTTPError):
        return classify_api_error(None, HttpResponse(
            status_code=int(exc.code), body=exc.read()))
    if isinstance(exc, urllib.error.URLError):
        reason = str(getattr(exc, "reason", "") or "").lower()
        if "timed out" in reason or "timeout" in reason:
            return ApiErrorCode.NETWORK_TIMEOUT
        return ApiErrorCode.NETWORK_ERROR
    if isinstance(exc, (ConnectionError, OSError)):
        return ApiErrorCode.NETWORK_ERROR
    return ApiErrorCode.UNKNOWN


def _is_timeout_code(code: ApiErrorCode) -> bool:
    return code in (ApiErrorCode.NETWORK_TIMEOUT, ApiErrorCode.NETWORK_ERROR,
                    ApiErrorCode.SERVER_ERROR)


def validate_api_response(payload: bytes, *, fmt: str = "json") -> bool:
    """校验结果载荷可解析且非空；不判断 domain 内容语义。"""
    if not payload or not payload.strip():
        return False
    fmt = fmt.lower()
    try:
        if fmt == "json":
            parsed = json.loads(payload.decode("utf-8", "replace"))
            return isinstance(parsed, (list, dict)) and bool(parsed)
        if fmt == "xml":
            root = ET.fromstring(payload)
            return root is not None
        if fmt == "tsv":
            text = payload.decode("utf-8", "replace")
            return "\t" in text and bool(text.strip())
    except Exception:  # noqa: BLE001
        return False
    return False


class DomainApiClient:
    """可注入 transport/sleep 的 API 客户端；同步阻塞，调用方负责放到后台线程。"""

    def __init__(self, *, base_url: str | None = None,
                 email: str = "",
                 transport: Transport | None = None,
                 sleep: Callable[[float], None] | None = None,
                 max_retries: int = 3,
                 rate_limit_retries: int = 1,
                 jitter: bool = True) -> None:
        self.base_url = (base_url or os.environ.get(BASE_URL_ENV)
                         or DEFAULT_BASE_URL).rstrip("/")
        self.email = email
        self.transport = transport or _default_transport
        self.sleep = sleep or time.sleep
        self.max_retries = max(0, max_retries)
        self.rate_limit_retries = max(0, rate_limit_retries)
        self.jitter = jitter

    # ---- 端点 ---------------------------------------------------------
    def submit_url(self) -> str:
        return f"{self.base_url}/run/"

    def status_url(self, job_id: str) -> str:
        return f"{self.base_url}/status/{urllib.parse.quote(job_id, safe='')}"

    def result_url(self, job_id: str, fmt: str) -> str:
        return (f"{self.base_url}/result/"
                f"{urllib.parse.quote(job_id, safe='')}/{urllib.parse.quote(fmt, safe='')}")

    # ---- 内部 HTTP + 重试 ----------------------------------------------
    def _request(self, method: str, url: str,
                 data: bytes | None = None,
                 headers: Mapping[str, str] | None = None,
                 timeout: float = 30.0, *, submit: bool = False) -> HttpResponse:
        """发一次请求并按错误码决定是否重试。

        `submit=True` 时网络异常映射为 SUBMISSION_UNKNOWN，绝不自动重提。
        """
        attempt = 0
        rate_attempt = 0
        while True:
            response: HttpResponse | None = None
            error: BaseException | None = None
            try:
                response = self.transport(
                    method, url, data=data, headers=headers, timeout=timeout)
                if response.status_code < 400:
                    return response
                error = DomainApiError(
                    classify_api_error(None, response),
                    f"HTTP {response.status_code}: {_body_text(response)[:200]}",
                    http_status=response.status_code, raw_body=response.body)
            except Exception as exc:  # noqa: BLE001
                error = exc
                response = None

            code = classify_api_error(error, response)
            if submit and code in (ApiErrorCode.NETWORK_TIMEOUT,
                                   ApiErrorCode.NETWORK_ERROR):
                # POST 已发出但结果不明：服务端可能已建 job，禁止自动重提。
                raise DomainApiError(
                    ApiErrorCode.SUBMISSION_UNKNOWN,
                    "提交请求已发出但未收到明确响应，禁止自动重新提交",
                    http_status=(response.status_code if response else None),
                    raw_body=(response.body if response else b""))

            raw = response.body if response else b""
            http_status = response.status_code if response else None
            if code in (ApiErrorCode.BLOCKED_TEMPORARY, ApiErrorCode.FORBIDDEN,
                        ApiErrorCode.JOB_NOT_FOUND, ApiErrorCode.SUBMISSION_UNKNOWN,
                        ApiErrorCode.INVALID_RESPONSE):
                raise DomainApiError(code, str(error), http_status=http_status, raw_body=raw)

            if code == ApiErrorCode.RATE_LIMITED:
                if rate_attempt >= self.rate_limit_retries:
                    raise DomainApiError(code, str(error), http_status=http_status, raw_body=raw)
                rate_attempt += 1
                delay = 2.0 * rate_attempt
            elif _is_timeout_code(code):
                if attempt >= self.max_retries:
                    raise DomainApiError(code, str(error), http_status=http_status, raw_body=raw)
                attempt += 1
                delay = min(2.0 ** attempt, 8.0)
            else:
                raise DomainApiError(code, str(error), http_status=http_status, raw_body=raw)

            if self.jitter:
                delay += random.uniform(0.0, 0.5)
            self.sleep(delay)

    # ---- 公开接口 ------------------------------------------------------
    def submit_job(self, sequence: str, *, email: str | None = None,
                   stype: str = "protein") -> str:
        """提交**单条**蛋白序列，返回 job_id（plain text）。"""
        if not sequence or not str(sequence).strip():
            raise DomainApiError(ApiErrorCode.INVALID_RESPONSE, "提交序列为空")
        contact = email if email is not None else self.email
        if not contact:
            raise DomainApiError(ApiErrorCode.INVALID_RESPONSE,
                                 "提交 InterProScan job 必须提供有效 email")
        body = urllib.parse.urlencode({
            "email": contact,
            "sequence": str(sequence).strip(),
            "stype": stype,
        }).encode("utf-8")
        response = self._request(
            "POST", self.submit_url(), data=body,
            headers={"Content-Type": "application/x-www-form-urlencoded",
                     "Accept": "text/plain"},
            timeout=60.0, submit=True)
        job_id = response.body.decode("utf-8", "replace").strip()
        if not job_id:
            raise DomainApiError(ApiErrorCode.INVALID_RESPONSE, "提交返回空 job id",
                                 raw_body=response.body)
        return job_id

    def get_status(self, job_id: str) -> str:
        """查询 job 状态；未知值归一化为 ERROR。"""
        response = self._request("GET", self.status_url(job_id), data=None,
                                 headers={"Accept": "text/plain"}, timeout=30.0)
        status = normalize_status(response.body.decode("utf-8", "replace"))
        if status not in KNOWN_STATUSES:
            status = "ERROR"
        return status

    def get_result(self, job_id: str, *, fmt: str = "json",
                   validate: bool = True) -> bytes:
        """下载原始结果字节；默认校验可解析性，原始字节原样返回。"""
        if fmt.lower() not in ("json", "tsv", "xml"):
            raise DomainApiError(ApiErrorCode.INVALID_RESPONSE,
                                 f"不支持的结果格式：{fmt}")
        response = self._request("GET", self.result_url(job_id, fmt), data=None,
                                 headers={"Accept": f"text/{fmt}"}, timeout=120.0)
        if validate and not validate_api_response(response.body, fmt=fmt):
            raise DomainApiError(ApiErrorCode.INVALID_RESPONSE,
                                 f"{fmt} 结果解析失败或为空",
                                 http_status=response.status_code,
                                 raw_body=response.body)
        return response.body

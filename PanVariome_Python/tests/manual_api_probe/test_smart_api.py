"""SMART 在线服务独立探针（不 import PanHomo 业务模块）。

先检查历史 SOAP/WSDL 地址；只有拿到有效 WSDL 才用 zeep 检查 service/port/
operation 与原始序列提交能力。任何不确定状态如实记录，不模拟网页接口。
"""

from __future__ import annotations

import ssl
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

WSDL_URLS = (
    "http://smart.embl.de/webservice",
    "https://smart.embl.de/webservice",
)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass
class SmartReport:
    provider: str = "SMART"
    connectivity: str = "NOT_TESTED"
    api_response: str = "NOT_TESTED"
    raw_sequence_submission: str = "NOT_TESTED"
    job_status: str = "NOT_TESTED"
    result_download: str = "NOT_TESTED"
    domain_annotation: str = "NOT_TESTED"
    error: str | None = None
    details: dict[str, Any] = field(default_factory=dict)
    checked_at: str = field(default_factory=_now)

    def to_dict(self) -> dict[str, Any]:
        return {
            "provider": self.provider, "connectivity": self.connectivity,
            "api_response": self.api_response,
            "raw_sequence_submission": self.raw_sequence_submission,
            "job_status": self.job_status,
            "result_download": self.result_download,
            "domain_annotation": self.domain_annotation,
            "error": self.error, "details": self.details,
            "checked_at": self.checked_at,
        }


def _get(url: str, *, context: ssl.SSLContext | None = None) -> dict[str, Any]:
    req = urllib.request.Request(url, method="GET",
                                 headers={"User-Agent": "PanHomo-manual-probe/1.0"})
    t0 = time.perf_counter()
    try:
        with urllib.request.urlopen(req, timeout=30, context=context) as resp:
            body = resp.read()
            return {
                "requested_url": url,
                "http_status": int(resp.status),
                "redirected": str(resp.geturl()) != url,
                "final_url": str(resp.geturl()),
                "content_type": str(resp.headers.get("Content-Type", "")),
                "elapsed_seconds": round(time.perf_counter() - t0, 3),
                "body_prefix": body[:1000].decode("utf-8", "replace"),
                "body_length": len(body),
            }
    except urllib.error.HTTPError as e:
        return {
            "requested_url": url, "http_status": int(e.code),
            "redirected": False, "final_url": url,
            "content_type": str(e.headers.get("Content-Type", "")),
            "elapsed_seconds": round(time.perf_counter() - t0, 3),
            "body_prefix": e.read(1000).decode("utf-8", "replace"),
            "error": f"HTTPError {e.code}",
        }
    except Exception as exc:  # noqa: BLE001
        return {
            "requested_url": url, "http_status": None,
            "redirected": False, "final_url": url,
            "content_type": "", "elapsed_seconds": round(time.perf_counter() - t0, 3),
            "body_prefix": "", "error": f"{type(exc).__name__}: {exc}",
        }


def run(results: Path) -> SmartReport:
    report = SmartReport()
    wsdl_checks: list[dict[str, Any]] = []
    valid_wsdl: str | None = None

    noverify_ctx = ssl.create_default_context()
    noverify_ctx.check_hostname = False
    noverify_ctx.verify_mode = ssl.CERT_NONE

    for url in WSDL_URLS:
        info = _get(url)
        # 本机证书链缺失时，补充一次仅忽略本地证书校验的 GET，
        # 用于区分「本地 TLS 配置问题」与「服务本身不可用」。
        if (info.get("http_status") is None
                and "CERTIFICATE_VERIFY_FAILED" in str(info.get("error", "")).upper()):
            retry = _get(url, context=noverify_ctx)
            info["ssl_verify_retry"] = retry
            if retry.get("http_status") is not None:
                info["http_status"] = retry.get("http_status")
                info["content_type"] = retry.get("content_type")
                info["final_url"] = retry.get("final_url")
                info["body_prefix"] = retry.get("body_prefix", "")
                info["body_length"] = retry.get("body_length", 0)
                info["certificate_note"] = (
                    "首次请求因本机缺少 CA 证书失败；忽略本地证书校验后取得响应")
        prefix = info.get("body_prefix", "")
        upper = prefix.upper()
        info["looks_like_wsdl_xml"] = (
            ("<WSDL" in upper or "WSDL:" in upper or "<?XML" in upper)
            and ("DEFINITIONS" in upper or "SERVICE" in upper)
        )
        info["has_soap_service"] = "SERVICE" in upper and "SOAP" in upper
        info["has_port"] = "PORT" in upper
        info["has_operation"] = "OPERATION" in upper
        wsdl_checks.append(info)
        if info.get("http_status") == 200 and info.get("looks_like_wsdl_xml"):
            valid_wsdl = url

    report.details["wsdl_checks"] = wsdl_checks
    report.connectivity = "PASS" if any(
        c.get("http_status") == 200 for c in wsdl_checks) else "FAIL"

    if valid_wsdl is None:
        report.api_response = "WSDL_UNAVAILABLE"
        report.raw_sequence_submission = "WSDL_UNAVAILABLE"
        report.error = ("两个历史 WSDL 地址均未返回有效 WSDL/XML 定义；"
                        "不尝试网页隐藏接口或未公开接口")
        return report

    # 有效 WSDL：用 zeep 检查服务/端口/operation
    try:
        from zeep import Client  # type: ignore
    except Exception as exc:  # noqa: BLE001
        report.api_response = "SOAP_UNAVAILABLE"
        report.raw_sequence_submission = "SOAP_UNAVAILABLE"
        report.error = f"zeep 不可用，无法读取 WSDL：{type(exc).__name__}: {exc}"
        return report

    try:
        client = Client(valid_wsdl)
        services: dict[str, Any] = {}
        for service_name, service in client.wsdl.services.items():
            ports: dict[str, Any] = {}
            for port_name, port in service.ports.items():
                operations = sorted(port.binding.operations.keys())
                ports[port_name] = {"operations": operations}
            services[service_name] = ports
        report.details["zeep_services"] = services
        report.api_response = "PASS"
    except Exception as exc:  # noqa: BLE001
        report.api_response = "SOAP_UNAVAILABLE"
        report.raw_sequence_submission = "SOAP_UNAVAILABLE"
        report.error = f"zeep 读取 WSDL/服务失败：{type(exc).__name__}: {exc}"
        return report

    # 判断是否支持原始氨基酸序列：检查 operation 参数名/类型文本
    all_ops = [
        (service_name, port_name, op_name)
        for service_name, ports in services.items()
        for port_name, info in ports.items()
        for op_name in info["operations"]
    ]
    raw_sequence_ops: list[str] = []
    id_only_ops: list[str] = []
    for service_name, port_name, op_name in all_ops:
        try:
            op = (client.wsdl.services[service_name].ports[port_name]
                  .binding.operations[op_name])
            signature = str(op.input.signature).lower()
            # 粗略判断：显式 sequence/seq 参数视为候选；uniprot/accession/id 视为数据库 ID
            if "sequence" in signature or "seq" in signature:
                raw_sequence_ops.append(f"{op_name}: {signature[:300]}")
            elif any(k in signature for k in ("uniprot", "accession", "entry", "id")):
                id_only_ops.append(f"{op_name}: {signature[:300]}")
        except Exception:  # noqa: BLE001
            continue

    report.details["raw_sequence_operations"] = raw_sequence_ops
    report.details["id_only_operations"] = id_only_ops

    if not raw_sequence_ops:
        report.raw_sequence_submission = "RAW_SEQUENCE_SUBMISSION_UNSUPPORTED"
        report.error = ("WSDL/SOAP 可读取，但未发现接受原始氨基酸序列的 operation；"
                        "仅支持数据库 ID 不能替代本次油菜序列测试")
        return report

    # 本阶段边界：即便发现候选 operation，也不在未验证返回语义前擅自提交。
    report.raw_sequence_submission = "NOT_TESTED_UNVERIFIED_OPERATION"
    report.error = ("发现疑似接受原始序列的 operation，但返回状态/结果语义未经验证；"
                    "按任务边界不提交，报告为未验证")


def run_probe(results: Path) -> SmartReport:
    return run(results)

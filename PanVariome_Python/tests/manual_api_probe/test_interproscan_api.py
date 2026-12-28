"""InterProScan REST API 独立探针（不 import PanHomo 业务模块）。"""

from __future__ import annotations

import json
import os
import socket
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

BASE = "https://www.ebi.ac.uk/Tools/services/rest/iprscan5"
INVALID_JOB = "INVALID_JOB_123"
POLL_INTERVAL_SEC = 15
MAX_WAIT_SEC = 30 * 60
HTTP_TIMEOUT = 60


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass
class ProbeReport:
    provider: str = "InterProScan"
    connectivity: str = "NOT_TESTED"
    api_response: str = "NOT_TESTED"
    raw_sequence_submission: str = "NOT_TESTED"
    job_status: str = "NOT_TESTED"
    job_id: str = ""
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
            "job_status": self.job_status, "job_id": self.job_id,
            "result_download": self.result_download,
            "domain_annotation": self.domain_annotation, "error": self.error,
            "details": self.details, "checked_at": self.checked_at,
        }


def _request(method: str, url: str, *, data: bytes | None = None,
             headers: dict[str, str] | None = None,
             timeout: int = HTTP_TIMEOUT) -> tuple[int, str, bytes, str, float]:
    req = urllib.request.Request(url, data=data, method=method)
    for key, value in (headers or {}).items():
        req.add_header(key, value)
    t0 = time.perf_counter()
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = resp.read()
            return (int(resp.status),
                    str(resp.headers.get("Content-Type", "")), body,
                    str(resp.geturl()), time.perf_counter() - t0)
    except urllib.error.HTTPError as e:
        body = e.read()
        return (int(e.code), str(e.headers.get("Content-Type", "")), body,
                str(e.geturl() if hasattr(e, "geturl") else url),
                time.perf_counter() - t0)


def connectivity(results: Path, report: ProbeReport) -> None:
    detail: dict[str, Any] = {}
    for name, url in (("root", f"{BASE}/"),
                      ("status_invalid", f"{BASE}/status/{INVALID_JOB}")):
        try:
            status, ctype, body, final_url, elapsed = _request("GET", url)
            text = body.decode("utf-8", "replace")
            detail[name] = {
                "url": url, "http_status": status, "content_type": ctype,
                "final_url": final_url, "elapsed_seconds": round(elapsed, 3),
                "body_preview": text[:500],
            }
            if name == "status_invalid":
                # NOT_FOUND 是无效 Job 的预期结果，不是 API 不可用
                ok = status == 200 and text.strip().upper() == "NOT_FOUND"
            else:
                ok = 200 <= status < 400
            detail[name]["ok"] = ok
        except Exception as exc:  # noqa: BLE001
            detail[name] = {"url": url, "error": f"{type(exc).__name__}: {exc}", "ok": False}
    report.details["connectivity"] = detail
    report.connectivity = "PASS" if all(v.get("ok") for v in detail.values()) else "FAIL"
    report.api_response = "PASS" if report.connectivity == "PASS" else "FAIL"


def submit_and_poll(results: Path, report: ProbeReport, sequence: str) -> None:
    email = os.environ.get("INTERPRO_EMAIL", "").strip()
    if not email:
        report.raw_sequence_submission = "NOT_TESTED_EMAIL_MISSING"
        report.error = "INTERPRO_EMAIL 未设置；按规则不提交（不写死邮箱）"
        return

    body = urllib.parse.urlencode({
        "email": email, "sequence": sequence, "stype": "p",
    }).encode("utf-8")
    submit_url = f"{BASE}/run/"
    try:
        status, ctype, raw, final_url, elapsed = _request(
            "POST", submit_url, data=body,
            headers={"Content-Type": "application/x-www-form-urlencoded",
                     "Accept": "text/plain"}, timeout=HTTP_TIMEOUT)
    except (socket.timeout, TimeoutError) as exc:
        report.raw_sequence_submission = "SUBMISSION_UNKNOWN"
        report.error = f"POST 超时/连接中断：{exc}；不自动重新提交"
        (results / "interproscan_submit_response.txt").write_text(
            f"SUBMISSION_UNKNOWN: {exc}\n", encoding="utf-8")
        return
    except Exception as exc:  # noqa: BLE001
        report.raw_sequence_submission = "SUBMIT_FAILED"
        report.error = f"{type(exc).__name__}: {exc}"
        (results / "interproscan_submit_response.txt").write_text(
            f"SUBMIT_FAILED: {exc}\n", encoding="utf-8")
        return

    (results / "interproscan_submit_response.txt").write_bytes(raw)
    text = raw.decode("utf-8", "replace")
    report.details["submit"] = {
        "url": submit_url, "http_status": status, "content_type": ctype,
        "final_url": final_url, "elapsed_seconds": round(elapsed, 3),
        "raw_preview": text[:500],
    }

    lower = text.lower()
    if status >= 400 and ("blocked" in lower or "fair-use" in lower or "fair use" in lower):
        report.raw_sequence_submission = "BLOCKED_TEMPORARY"
        report.error = "服务返回 temporarily blocked / fair-use；立即停止，不重试"
        return
    if status >= 400:
        report.raw_sequence_submission = "SUBMIT_FAILED"
        report.error = f"HTTP {status}: {text[:300]}"
        return

    job_id = text.strip()
    if not job_id:
        report.raw_sequence_submission = "SUBMIT_FAILED"
        report.error = "提交成功但返回空 Job ID"
        return

    # 成功获得 Job ID 后立即落盘，避免中断丢失
    report.raw_sequence_submission = "PASS"
    report.job_id = job_id
    (results / "interproscan_job_id.txt").write_text(job_id + "\n", encoding="utf-8")
    report.details["job_id_saved"] = str(results / "interproscan_job_id.txt")

    # 状态轮询（15s，最长 30min）
    deadline = time.monotonic() + MAX_WAIT_SEC
    last_status = ""
    while time.monotonic() < deadline:
        try:
            s, _ct, b, _fu, _el = _request("GET", f"{BASE}/status/{job_id}")
            last_status = b.decode("utf-8", "replace").strip().upper()
        except Exception as exc:  # noqa: BLE001
            last_status = f"ERROR: {type(exc).__name__}: {exc}"
        if last_status in ("FINISHED", "ERROR", "FAILURE", "NOT_FOUND"):
            break
        time.sleep(POLL_INTERVAL_SEC)

    report.job_status = last_status or "ERROR"
    report.details["last_status"] = last_status
    if report.job_status != "FINISHED":
        report.error = f"Job 未成功完成：{report.job_status}"
        return

    # 结果下载
    try:
        s, ctype, raw_json, _fu, _el = _request(
            "GET", f"{BASE}/result/{job_id}/json", timeout=HTTP_TIMEOUT)
    except Exception as exc:  # noqa: BLE001
        report.result_download = "FAIL"
        report.error = f"结果下载异常：{type(exc).__name__}: {exc}"
        return
    (results / "interproscan_result_raw_response.txt").write_bytes(raw_json)
    if s >= 400:
        report.result_download = "FAIL"
        report.error = f"结果下载 HTTP {s}: {raw_json.decode('utf-8','replace')[:300]}"
        return
    try:
        parsed = json.loads(raw_json.decode("utf-8", "replace"))
    except Exception as exc:  # noqa: BLE001
        report.result_download = "FAIL"
        report.error = f"结果不是合法 JSON：{exc}"
        return
    (results / "interproscan_result.json").write_bytes(raw_json)
    report.result_download = "PASS"
    report.details["result"] = {
        "http_status": s, "content_type": ctype,
        "valid_json": True, "top_level_type": type(parsed).__name__,
    }

    # 结构域字段检查（无命中也算正常完成）
    text_json = raw_json.decode("utf-8", "replace")
    has_protein_id = '"protein"' in text_json or "protein" in text_json
    has_signature = ("signature" in text_json.lower()
                     or "member_database" in text_json.lower()
                     or "interpro" in text_json.lower())
    has_location = ("start" in text_json.lower() and "end" in text_json.lower())
    has_db_acc = ("accession" in text_json.lower() or "id" in text_json.lower())
    report.domain_annotation = "PASS" if (has_signature and has_location) else "NO_DOMAIN_HIT"
    report.details["result"].update({
        "contains_protein_id": has_protein_id,
        "contains_signature_or_domain": has_signature,
        "contains_start_end": has_location,
        "contains_database_accession": has_db_acc,
    })


def run(results: Path, sequence: str, *, probe_only: bool = False) -> ProbeReport:
    report = ProbeReport()
    connectivity(results, report)
    if not probe_only:
        submit_and_poll(results, report, sequence)
    else:
        report.raw_sequence_submission = "NOT_TESTED_PROBE_ONLY"
    return report

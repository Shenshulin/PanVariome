"""Domain Validation Phase 2 基础设施测试（全部 mock HTTP，不访问真实 API）。"""

from __future__ import annotations

import json
import socket
import urllib.error
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.domain_validation import (
    BatchGate, DomainCache, DomainTask, SequenceType, TaskManager, TaskStatus,
    TaskStore, analysis_fingerprint, sequence_sha256,
)
from panvariome.homology.domain_validation.capability import (
    TEST_SEQUENCE, check_api_capability,
)
from panvariome.homology.domain_validation.models import (
    InvalidTaskTransition, SubmissionMode, transition,
)
from panvariome.homology.domain_validation.tasks import MAX_JOBS_PER_BATCH
from panvariome.integrations.domain_api_client import (
    INTERPRO_LOOKUP_URL, ApiErrorCode, DomainApiClient, DomainApiError, HttpResponse,
    classify_api_error, validate_api_response,
)


# =============================================================================
# helpers
# =============================================================================
def mock_transport(responses):
    """responses: list[HttpResponse | Exception]，按顺序返回。"""
    it = iter(responses)

    def transport(method, url, *, data, headers, timeout):
        item = next(it)
        if isinstance(item, BaseException):
            raise item
        return item

    return transport


def client_with(responses, **kwargs):
    sleeps = []
    client = DomainApiClient(
        base_url="https://mock.invalid/iprscan5", email="test@example.com",
        transport=mock_transport(responses),
        sleep=lambda s: sleeps.append(s), jitter=False, **kwargs)
    return client, sleeps


VALID_JSON = json.dumps([{"protein": "P1", "matches": []}]).encode()


# =============================================================================
# API mock + error classification
# =============================================================================
def test_submit_job_success_single_sequence():
    client, _ = client_with([HttpResponse(200, b"iprscan5-R1234\n")])
    job = client.submit_job("MKVIL", email="x@example.com")
    assert job == "iprscan5-R1234"
    assert client.submit_url().endswith("/run/")


def test_submit_job_empty_sequence_rejected():
    client, _ = client_with([])
    with pytest.raises(DomainApiError) as e:
        client.submit_job("   ")
    assert e.value.code == ApiErrorCode.INVALID_RESPONSE


def test_classify_api_error_blocked_xml():
    body = b"<error><description>You have been temporarily blocked</description></error>"
    code = classify_api_error(None, HttpResponse(400, body))
    assert code == ApiErrorCode.BLOCKED_TEMPORARY


def test_classify_api_error_http_codes():
    assert classify_api_error(None, HttpResponse(403, b"")) == ApiErrorCode.FORBIDDEN
    assert classify_api_error(None, HttpResponse(429, b"")) == ApiErrorCode.RATE_LIMITED
    assert classify_api_error(None, HttpResponse(404, b"")) == ApiErrorCode.JOB_NOT_FOUND
    assert classify_api_error(None, HttpResponse(500, b"")) == ApiErrorCode.SERVER_ERROR
    assert classify_api_error(socket.timeout(), None) == ApiErrorCode.NETWORK_TIMEOUT
    assert classify_api_error(ConnectionError("boom"), None) == ApiErrorCode.NETWORK_ERROR


def test_validate_api_response():
    assert validate_api_response(VALID_JSON, fmt="json") is True
    assert validate_api_response(b"not json", fmt="json") is False
    assert validate_api_response(b"", fmt="json") is False
    assert validate_api_response(b"<root><x/></root>", fmt="xml") is True
    assert validate_api_response(b"a\tb\n1\t2\n", fmt="tsv") is True


def test_get_status_and_result():
    client, _ = client_with([
        HttpResponse(200, b"FINISHED\n"), HttpResponse(200, VALID_JSON),
    ])
    assert client.get_status("J1") == "FINISHED"
    assert client.get_result("J1", fmt="json") == VALID_JSON
    assert client.result_url("J1", "json").endswith("/result/J1/json")


def test_unknown_status_normalized_to_error():
    client, _ = client_with([HttpResponse(200, b"WEIRD_STATE\n")])
    assert client.get_status("J1") == "ERROR"


# =============================================================================
# retry / backoff boundaries
# =============================================================================
def test_server_error_retries_then_succeeds():
    client, sleeps = client_with([
        HttpResponse(500, b"err"), HttpResponse(503, b"err"), HttpResponse(200, b"J2\n"),
    ])
    assert client.submit_job("MKVIL") == "J2"
    assert len(sleeps) == 2
    assert sleeps[0] == 2.0 and sleeps[1] == 4.0


def test_timeout_retries_max_three():
    responses = [socket.timeout()] * 4
    client, sleeps = client_with(responses)
    with pytest.raises(DomainApiError) as e:
        client.get_status("J1")
    assert e.value.code == ApiErrorCode.NETWORK_TIMEOUT
    assert len(sleeps) == 3


def test_rate_limited_only_one_retry():
    client, sleeps = client_with([
        HttpResponse(429, b"slow down"), HttpResponse(200, b"FINISHED\n"),
    ])
    assert client.get_status("J1") == "FINISHED"
    assert sleeps == [2.0]


def test_blocked_never_retried():
    body = b"<error>You have been temporarily blocked from submitting new jobs</error>"
    client, sleeps = client_with([HttpResponse(400, body)])
    with pytest.raises(DomainApiError) as e:
        client.submit_job("MKVIL")
    assert e.value.code == ApiErrorCode.BLOCKED_TEMPORARY
    assert e.value.raw_body == body
    assert sleeps == []


def test_forbidden_never_retried():
    client, sleeps = client_with([HttpResponse(403, b"no")])
    with pytest.raises(DomainApiError) as e:
        client.get_status("J1")
    assert e.value.code == ApiErrorCode.FORBIDDEN
    assert sleeps == []


def test_submission_unknown_on_submit_timeout_no_retry():
    client, sleeps = client_with([socket.timeout()])
    with pytest.raises(DomainApiError) as e:
        client.submit_job("MKVIL")
    assert e.value.code == ApiErrorCode.SUBMISSION_UNKNOWN
    assert sleeps == []


def test_job_not_found_never_retried():
    client, sleeps = client_with([HttpResponse(404, b"missing")])
    with pytest.raises(DomainApiError) as e:
        client.get_result("J1", fmt="json")
    assert e.value.code == ApiErrorCode.JOB_NOT_FOUND
    assert sleeps == []


# =============================================================================
# state machine
# =============================================================================
def test_state_machine_happy_path():
    assert transition(TaskStatus.PENDING, TaskStatus.SUBMITTING) == TaskStatus.SUBMITTING
    assert transition(TaskStatus.SUBMITTING, TaskStatus.RUNNING) == TaskStatus.RUNNING
    assert transition(TaskStatus.RUNNING, TaskStatus.DOWNLOADING) == TaskStatus.DOWNLOADING
    assert transition(TaskStatus.DOWNLOADING, TaskStatus.PARSING) == TaskStatus.PARSING
    assert transition(TaskStatus.PARSING, TaskStatus.COMPLETED) == TaskStatus.COMPLETED


def test_state_machine_rejects_submission_unknown_auto_requeue():
    with pytest.raises(InvalidTaskTransition):
        transition(TaskStatus.SUBMISSION_UNKNOWN, TaskStatus.PENDING)
    assert transition(TaskStatus.SUBMISSION_UNKNOWN, TaskStatus.PENDING,
                      user_approved=True) == TaskStatus.PENDING


def test_state_machine_rejects_job_not_found_auto_requeue():
    with pytest.raises(InvalidTaskTransition):
        transition(TaskStatus.JOB_NOT_FOUND, TaskStatus.PENDING)
    assert transition(TaskStatus.JOB_NOT_FOUND, TaskStatus.PENDING,
                      user_approved=True) == TaskStatus.PENDING


def test_state_machine_rejects_blocked_auto_requeue():
    with pytest.raises(InvalidTaskTransition):
        transition(TaskStatus.BLOCKED, TaskStatus.PENDING)
    with pytest.raises(InvalidTaskTransition):
        transition(TaskStatus.COMPLETED, TaskStatus.PENDING, user_approved=True)


# =============================================================================
# batch gate
# =============================================================================
def test_batch_gate_limits_30_jobs():
    gate = BatchGate()
    for i in range(MAX_JOBS_PER_BATCH):
        assert gate.acquire(f"t{i}") is True
    assert gate.acquire("overflow") is False
    assert gate.batch_open is True
    gate.mark_terminal("t0")
    assert gate.can_submit() is False or gate.active_count == 29
    for i in range(1, MAX_JOBS_PER_BATCH):
        gate.mark_terminal(f"t{i}")
    assert gate.batch_open is False
    assert gate.acquire("next-batch") is True


# =============================================================================
# task store / recovery / dedupe
# =============================================================================
def make_manager(tmp_path):
    store = TaskStore(tmp_path / "tasks.json")
    cache = DomainCache(tmp_path / "cache")
    manager = TaskManager(store, cache=cache, gate=BatchGate())
    return manager, store, cache


def test_task_store_atomic_round_trip(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, created = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.REFERENCE)
    assert created is True
    loaded = store.load()
    assert len(loaded) == 1
    assert loaded[0].task_id == task.task_id
    # 原子写不应留下 tmp 文件
    assert not list((tmp_path).glob(".tasks.json.*.tmp"))


def test_create_task_dedupe(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    kwargs = dict(sequence_sha256="abc", analysis_fingerprint="fp1",
                  sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    t1, c1 = manager.create_task(**kwargs)
    t2, c2 = manager.create_task(**kwargs)
    assert c1 is True and c2 is False
    assert t1.task_id == t2.task_id


def test_create_task_rejects_multi_mode(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    with pytest.raises(PanVariomeError):
        manager.create_task(
            sequence_sha256="abc", analysis_fingerprint="fp1",
            sequence_id="P1", sequence_type=SequenceType.CANDIDATE,
            submission_mode=SubmissionMode.MULTI)


def test_set_status_updates_job_id_and_terminal(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, _ = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    manager.set_status(task, TaskStatus.SUBMITTING)
    manager.set_status(task, TaskStatus.RUNNING, api_job_id="J9")
    assert store.load()[0].api_job_id == "J9"
    manager.set_status(task, TaskStatus.DOWNLOADING)
    manager.set_status(task, TaskStatus.PARSING)
    manager.set_status(task, TaskStatus.COMPLETED)
    assert store.load()[0].status == TaskStatus.COMPLETED
    assert store.load()[0].completion_time


def test_requeue_requires_user_approved(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, _ = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    manager.set_status(task, TaskStatus.SUBMITTING)
    manager.set_status(task, TaskStatus.SUBMISSION_UNKNOWN)
    with pytest.raises(InvalidTaskTransition):
        manager.requeue(task, user_approved=False)
    manager.requeue(task, user_approved=True)
    assert store.load()[0].status == TaskStatus.PENDING


def test_recover_running_job_continues_poll(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, _ = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    manager.set_status(task, TaskStatus.SUBMITTING)
    manager.set_status(task, TaskStatus.RUNNING, api_job_id="J42")
    client, _ = client_with([HttpResponse(200, b"FINISHED\n")])
    summary = manager.recover(client=client)
    assert summary["poll"] == 1
    assert store.load()[0].status == TaskStatus.DOWNLOADING


def test_recover_not_found_keeps_job_id(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, _ = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    manager.set_status(task, TaskStatus.SUBMITTING)
    manager.set_status(task, TaskStatus.RUNNING, api_job_id="J77")
    client, _ = client_with([HttpResponse(200, b"NOT_FOUND\n")])
    manager.recover(client=client)
    restored = store.load()[0]
    assert restored.status == TaskStatus.JOB_NOT_FOUND
    assert restored.api_job_id == "J77"


def test_recover_does_not_resubmit_unknown(tmp_path):
    manager, store, cache = make_manager(tmp_path)
    task, _ = manager.create_task(
        sequence_sha256="abc", analysis_fingerprint="fp1",
        sequence_id="P1", sequence_type=SequenceType.CANDIDATE)
    manager.set_status(task, TaskStatus.SUBMITTING)
    manager.set_status(task, TaskStatus.SUBMISSION_UNKNOWN)
    client, _ = client_with([])  # 任何调用都会 StopIteration
    summary = manager.recover(client=client)
    assert summary["unchanged"] >= 1
    assert store.load()[0].status == TaskStatus.SUBMISSION_UNKNOWN


# =============================================================================
# fingerprint / cache / artifacts
# =============================================================================
def test_fingerprint_excludes_output_format():
    seq = sequence_sha256("MKAVLK")
    f1 = analysis_fingerprint(seq_sha256=seq, analysis_params={"stype": "protein"})
    f2 = analysis_fingerprint(seq_sha256=seq, analysis_params={"stype": "protein"})
    assert f1 == f2
    f3 = analysis_fingerprint(seq_sha256=seq, analysis_params={"stype": "nucleic"})
    assert f1 != f3


def test_fingerprint_version_unknown_explicit():
    seq = sequence_sha256("MKAVLK")
    f_unknown = analysis_fingerprint(seq_sha256=seq, api_service_version="unknown",
                                     interproscan_version="unknown")
    f_real = analysis_fingerprint(seq_sha256=seq, api_service_version="5",
                                  interproscan_version="5.78")
    assert f_unknown != f_real


def test_cache_artifacts_and_hit(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    fp = "fp-artifact"
    cache.put_artifact(fp, "json", VALID_JSON, sequence_type="candidate",
                       seq_sha256="abc", version_source="unknown")
    assert cache.has_analysis(fp, sequence_type="candidate") is True
    assert cache.has_artifact(fp, "json", sequence_type="candidate") is True
    assert cache.get_artifact(fp, "json", sequence_type="candidate") == VALID_JSON
    # 输出格式独立 artifact，不影响分析指纹
    cache.put_artifact(fp, "tsv", b"a\tb\n1\t2\n", sequence_type="candidate")
    assert cache.has_artifact(fp, "tsv", sequence_type="candidate") is True
    assert cache.load_manifest(fp, sequence_type="candidate").analysis_fingerprint == fp


def test_cache_force_refresh_and_invalidate(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    fp = "fp-refresh"
    cache.put_artifact(fp, "json", VALID_JSON, sequence_type="candidate")
    cache.put_artifact(fp, "json", b"[]", sequence_type="candidate", force_refresh=True)
    assert cache.get_artifact(fp, "json", sequence_type="candidate") == b"[]"
    cache.invalidate(fp, sequence_type="candidate")
    assert cache.has_analysis(fp, sequence_type="candidate") is False


def test_cache_reference_independent_of_run(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    fp = "fp-ref"
    cache.put_artifact(fp, "json", VALID_JSON, sequence_type="reference")
    assert cache.has_analysis(fp, sequence_type="reference") is True
    assert cache.has_analysis(fp, sequence_type="candidate") is False


def test_atomic_write_no_tmp_left(tmp_path):
    from panvariome.homology.domain_validation.cache import atomic_write_text
    path = tmp_path / "sub" / "x.json"
    atomic_write_text(path, '{"ok": true}')
    assert path.read_text(encoding="utf-8") == '{"ok": true}'
    assert not list((tmp_path / "sub").glob("*.tmp"))


# =============================================================================
# capability check (user-triggered, single test sequence)
# =============================================================================
def test_capability_check_blocked_no_submit(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    blocked = HttpResponse(400, b"<error>You have been temporarily blocked</error>")
    # precheck lookup ok, status blocked
    client, _ = client_with([
        HttpResponse(200, b"{}"), blocked,
    ])
    report = check_api_capability(client=client, cache=cache, email="x@example.com")
    assert report.blocked is True
    assert report.available is False
    assert report.submit_attempted is False
    assert cache.load_capability()["blocked"] is True


def test_capability_check_success_saves_job_and_result(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    client, _ = client_with([
        HttpResponse(200, b"{}"),                       # lookup
        HttpResponse(200, b"NOT_FOUND\n"),              # status precheck
        HttpResponse(200, b"iprscan5-RCAP\n"),          # submit
        HttpResponse(200, VALID_JSON),                  # result
    ])
    report = check_api_capability(client=client, cache=cache, email="x@example.com")
    assert report.available is True
    assert report.job_id == "iprscan5-RCAP"
    assert report.precheck_ok is True
    assert cache.load_capability()["job_id"] == "iprscan5-RCAP"
    assert cache.get_artifact("api-capability-test", "json",
                              sequence_type="capability") == VALID_JSON


def test_capability_check_submission_unknown_not_retried(tmp_path):
    cache = DomainCache(tmp_path / "cache")
    client, _ = client_with([
        HttpResponse(200, b"{}"), HttpResponse(200, b"NOT_FOUND\n"), socket.timeout(),
    ])
    report = check_api_capability(client=client, cache=cache, email="x@example.com")
    assert report.available is False
    assert report.error_code == ApiErrorCode.SUBMISSION_UNKNOWN.value
    assert report.submit_attempted is True

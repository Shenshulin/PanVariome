"""SyRI 独立 Runtime 后端（Phase 1D-2 可靠性加固版）。

Runtime 布局::

    <runtime>/
      python/python.exe
      bin/run_syri.py
      bin/check_runtime.py
      syri_src/syri/...
      metadata/runtime-lock.json + SHA256SUMS

只从安装目录定位 SyRI Runtime，绝不回退到系统 PATH 中的 syri。
本模块不做 GUI / 任务管理；所有调用返回结构化结果。
"""
from __future__ import annotations

import gzip
import hashlib
import json
import logging
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
import uuid
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal, Sequence

from ..core import apppaths
from ..core.exceptions import PanVariomeError

__all__ = [
    "SyriRuntimeInfo", "locate_syri_runtime", "verify_syri_runtime",
    "check_syri_runtime", "get_syri_version", "validate_syri_outputs",
    "run_syri_paf", "run_syri_from_fasta", "format_syri_result",
]

RunStatus = Literal["SUCCESS", "WARNING", "FAILED", "VALIDATION_FAILED", "TIMEOUT", "CANCEL_REQUESTED", "CANCELLED"]

_RELATIVE_RUNTIME = Path("external_tools") / "syri" / "runtime"
EXPECTED_RUNTIME_LOCK_SHA256 = "53b75a51c53e722aeef806684f5e7724501ce72776da658ebbc2ee1055c36573"
EXPECTED_SYRI_VERSION = "1.8.2"
EXPECTED_PYTHON = "3.12.10"
EXPECTED_NUMPY = "2.5.5"
EXPECTED_PANDAS = "3.1.2"
EXPECTED_SCIPY = "1.18.1"
EXPECTED_IGRAPH = "1.0.0"

_FATAL_RE = re.compile(
    r"(Traceback \(most recent call last\)|^\s*ERROR\b|\bERROR\s+-|"
    r"not a valid folder|Numerical chromosome id|Incorrect CIGAR|"
    r"CIGAR string is not present|Cannot open|No such file|failed to write|"
    r"Exiting\.)", re.IGNORECASE)
_WARN_RE = re.compile(r"(WARNING|WARN\s+-|do not align|automatically)", re.IGNORECASE)
logger = logging.getLogger(__name__)


@dataclass(frozen=True, slots=True)
class SyriRuntimeInfo:
    root: Path
    python: Path
    runner: Path
    checker: Path
    syri_src: Path


def _app_dir() -> Path:
    return apppaths.app_dir()


def locate_syri_runtime(runtime_root: str | Path | None = None) -> SyriRuntimeInfo:
    candidates: list[Path] = []
    if runtime_root is not None:
        candidates.append(Path(runtime_root))
    env = os.environ.get("PANVAR_SYRI_RUNTIME")
    if env:
        candidates.append(Path(env))
    candidates.append(_app_dir() / _RELATIVE_RUNTIME)
    if not apppaths.is_frozen():
        dev_runtime = _app_dir() / "dev" / "syri_windows_phase1a" / "runtime"
        logger.info("SyRI 开发态回退候选：%s", dev_runtime)
        candidates.append(dev_runtime)
    for root in candidates:
        root = root.expanduser().resolve()
        python = root / "python" / "python.exe"
        runner = root / "bin" / "run_syri.py"
        checker = root / "bin" / "check_runtime.py"
        syri_src = root / "syri_src" / "syri"
        if python.is_file() and runner.is_file() and checker.is_file() and syri_src.is_dir():
            return SyriRuntimeInfo(root, python, runner, checker, syri_src)
    raise PanVariomeError(
        "未找到 SyRI 独立 Runtime；请设置 PANVAR_SYRI_RUNTIME 或把 runtime 放到 "
        f"{_app_dir() / _RELATIVE_RUNTIME}")


def _env() -> dict[str, str]:
    return {
        "SystemRoot": os.environ.get("SystemRoot", r"C:/Windows"),
        "PATH": r"C:/Windows/System32;C:/Windows",
        "PYTHONNOUSERSITE": "1",
    }


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_syri_runtime(runtime_root: str | Path | None = None) -> dict[str, Any]:
    """校验锁哈希、完整 SHA256 清单和版本；失败抛 PanVariomeError。"""
    info = locate_syri_runtime(runtime_root)
    lock_path = info.root / "metadata" / "runtime-lock.json"
    sums_path = info.root / "metadata" / "SHA256SUMS"
    if not lock_path.is_file() or not sums_path.is_file():
        raise PanVariomeError("SyRI Runtime 缺少 metadata/runtime-lock.json 或 SHA256SUMS")
    lock_sha = _sha256_file(lock_path)
    if lock_sha != EXPECTED_RUNTIME_LOCK_SHA256:
        raise PanVariomeError(
            f"SyRI Runtime 锁哈希不匹配：期望 {EXPECTED_RUNTIME_LOCK_SHA256}，实际 {lock_sha}")
    try:
        lock = json.loads(lock_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise PanVariomeError(f"SyRI Runtime 锁无法解析：{exc}") from exc
    expected = {
        "syri_version": EXPECTED_SYRI_VERSION, "python": EXPECTED_PYTHON,
        "numpy": EXPECTED_NUMPY, "pandas": EXPECTED_PANDAS,
        "scipy": EXPECTED_SCIPY, "igraph": EXPECTED_IGRAPH,
    }
    for key, value in expected.items():
        actual = str(lock.get(key, ""))
        if actual != value:
            raise PanVariomeError(f"SyRI Runtime 版本不匹配：{key} 期望 {value}，实际 {actual}")
    sums_sha = _sha256_file(sums_path)
    if sums_sha != str(lock.get("sha256sums_sha256", "")):
        raise PanVariomeError("SyRI Runtime SHA256SUMS 自身哈希与 runtime-lock 不一致")
    errors: list[str] = []
    checked = 0
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, _, rel = line.partition("  ")
        path = info.root / rel if rel else None
        if path is None or not path.is_file():
            errors.append(f"缺少文件：{rel}")
            continue
        if _sha256_file(path) != digest:
            errors.append(f"哈希不匹配：{rel}")
        checked += 1
    if checked != int(lock.get("file_count", -1)):
        errors.append(f"文件数不一致：清单 {checked}，锁 {lock.get('file_count')}")
    if errors:
        raise PanVariomeError("SyRI Runtime 校验失败：" + "；".join(errors[:8]))
    return {"ok": True, "files": checked, "lock_sha256": lock_sha,
            "sums_sha256": sums_sha, "lock": lock}


def check_syri_runtime(runtime_root: str | Path | None = None,
                       minimap2: str | Path | None = None) -> dict[str, Any]:
    info = locate_syri_runtime(runtime_root)
    try:
        verification = verify_syri_runtime(runtime_root)
    except PanVariomeError as exc:
        return {"overall": "FAIL", "error": str(exc), "verification": None}
    cmd = [str(info.python), str(info.checker)]
    if minimap2 is not None:
        cmd.append(str(minimap2))
    proc = _run_process_tree(cmd, cwd=info.root)
    try:
        payload = json.loads(proc["stdout"])
    except json.JSONDecodeError:
        payload = {"overall": "FAIL", "stdout": proc["stdout"], "stderr": proc["stderr"]}
    payload["returncode"] = proc["returncode"]
    payload["verification"] = verification
    if payload.get("overall") == "PASS" and not verification.get("ok"):
        payload["overall"] = "FAIL"
    return payload


def get_syri_version(runtime_root: str | Path | None = None) -> str:
    info = locate_syri_runtime(runtime_root)
    proc = _run_process_tree([str(info.python), "-c", "import syri; print(syri.__version__)"],
                             cwd=info.root)
    if proc["returncode"] != 0:
        raise PanVariomeError(proc["stderr"].strip() or "无法读取 SyRI 版本")
    return proc["stdout"].strip()


def _classify_stderr(text: str) -> tuple[list[str], list[str]]:
    lines = [line.strip() for line in (text or "").splitlines() if line.strip()]
    fatals = [line for line in lines if _FATAL_RE.search(line)]
    warnings = [line for line in lines if _WARN_RE.search(line) and line not in fatals]
    return fatals, warnings


def _read_text(path: Path) -> list[str]:
    try:
        return path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []


def _fasta_headers(path: Path) -> list[str]:
    opener = gzip.open if path.suffix.lower() in (".gz", ".gzip") else open
    headers: list[str] = []
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    headers.append(line[1:].strip().split()[0] if line[1:].strip() else "")
    except (OSError, EOFError, UnicodeDecodeError):
        return []
    return headers


def chromosome_matching_diagnostics(reference: str | Path, query: str | Path,
                                    out_dir: str | Path | None = None,
                                    prefix: str = "sample", *,
                                    reference_names: Sequence[str] | None = None,
                                    query_names: Sequence[str] | None = None) -> dict[str, Any]:
    ref = Path(reference).resolve()
    qry = Path(query).resolve()
    a = list(reference_names) if reference_names is not None else _fasta_headers(ref)
    b = list(query_names) if query_names is not None else _fasta_headers(qry)
    set_a, set_b = set(a), set(b)
    if not a or not b:
        category = "INVALID_INPUT"
    elif set_a == set_b and len(a) == len(b):
        category = "EXACT"
    elif set_a & set_b:
        category = "PARTIAL"
    else:
        category = "NONE"
    result: dict[str, Any] = {
        "category": category,
        "reference_count": len(a), "query_count": len(b),
        "reference_names": a[:20], "query_names": b[:20],
        "common_names": sorted(set_a & set_b)[:20],
        "only_reference": sorted(set_a - set_b)[:20],
        "only_query": sorted(set_b - set_a)[:20],
        "numeric_names": sorted(n for n in set_a | set_b if n.isdigit()),
        "duplicate_reference_names": len(a) != len(set_a),
        "duplicate_query_names": len(b) != len(set_b),
        "message": "",
    }
    if category == "NONE":
        result["message"] = "参考与查询染色体名称无交集；SyRI 无法自动匹配，请检查 FASTA 标题"
    elif category == "PARTIAL":
        result["message"] = "染色体名称部分匹配；请检查 SyRI 自动生成的 mapids 文件"
    elif category == "INVALID_INPUT":
        result["message"] = "输入 FASTA 为空或无法解析，不能判断染色体对应关系"
    elif result["numeric_names"]:
        result["message"] = "存在纯数字染色体名，SyRI 会拒绝；请使用 Chr1 这类非纯数字名称"
    if out_dir is not None:
        mapids = Path(out_dir) / f"{prefix}mapids.txt"
        if mapids.is_file():
            pairs = []
            for line in _read_text(mapids):
                parts = line.split()
                if len(parts) >= 2:
                    pairs.append({"query": parts[0], "reference": parts[1]})
            result["mapids"] = pairs[:50]
            result["mapids_count"] = len(pairs)
    return result


def validate_syri_outputs(out_dir: str | Path, prefix: str = "sample") -> dict[str, Any]:
    """验证 SyRI 输出内容；合法零 SV 结果允许通过。"""
    out = Path(out_dir)
    checks: dict[str, Any] = {}
    fatal: list[str] = []
    warnings: list[str] = []
    for suffix in ("out", "vcf", "summary"):
        path = out / f"{prefix}syri.{suffix}"
        checks[suffix] = {"path": str(path), "exists": path.is_file(),
                          "bytes": path.stat().st_size if path.is_file() else 0}
        if not path.is_file():
            fatal.append(f"缺少输出文件：{path.name}")
    if checks["out"]["exists"]:
        lines = _read_text(Path(checks["out"]["path"]))
        records = [line for line in lines if line and not line.startswith("#")]
        widths = sorted({len(line.split("\t")) for line in records})
        checks["out"].update({"records": len(records), "field_widths": widths})
        if widths and widths != [12]:
            fatal.append(f".out 字段数异常：{widths}")
    if checks["vcf"]["exists"]:
        lines = _read_text(Path(checks["vcf"]["path"]))
        records = [line for line in lines if line and not line.startswith("#")]
        header = lines[0] if lines else ""
        checks["vcf"].update({"records": len(records), "header": header[:80],
                              "version": "VCFv4.3" if "VCFv4.3" in header else ""})
        if not header.startswith("##fileformat=VCF"):
            fatal.append(".vcf 缺少 VCF 版本声明")
        if any(len(line.split("\t")) < 8 for line in records):
            fatal.append(".vcf 存在字段数不足的记录")
    if checks["summary"]["exists"]:
        lines = _read_text(Path(checks["summary"]["path"]))
        categories = [line.split("\t")[0].strip("# ") for line in lines
                      if line.startswith("#") and "\t" in line]
        checks["summary"].update({"categories": categories[:30]})
        if "#Variation_type" not in "\n".join(lines):
            fatal.append(".summary 缺少 Variation_type 表头")
    ok = not fatal
    return {"ok": ok, "checks": checks, "fatals": fatal, "warnings": warnings,
            "status": "SUCCESS" if ok else "VALIDATION_FAILED"}


def _run_process_tree(cmd: list[str], *, cwd: Path,
                      timeout: float | None = None,
                      cancel: Any | None = None) -> dict[str, Any]:
    """启动进程并轮询；超时或 cancel 时按 PID 清理本任务进程树。"""
    created_flags = subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0
    started = datetime.now(timezone.utc).isoformat()
    proc = subprocess.Popen(
        cmd, cwd=str(cwd), env=_env(), stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, text=True, errors="replace",
        creationflags=created_flags)
    timed_out = False
    cancelled = False
    cleanup_error = ""
    out, err = "", ""
    clock = time.monotonic()
    while True:
        try:
            out, err = proc.communicate(timeout=0.2)
            break
        except subprocess.TimeoutExpired:
            if cancel is not None and cancel():
                cancelled = True
                cleanup_error = _terminate_tree(proc)
                break
            if timeout is not None and time.monotonic() - clock >= timeout:
                timed_out = True
                cleanup_error = _terminate_tree(proc)
                break
    if cancelled or timed_out:
        try:
            out, err = proc.communicate(timeout=5)
        except subprocess.TimeoutExpired:
            out, err = out or "", err or ""
    return {"returncode": proc.returncode, "stdout": out or "", "stderr": err or "",
            "timed_out": timed_out, "cancelled": cancelled,
            "cleanup_error": cleanup_error,
            "started_at": started,
            "finished_at": datetime.now(timezone.utc).isoformat(),
            "pid": proc.pid}


def _terminate_tree(proc: subprocess.Popen) -> str:
    errors: list[str] = []
    try:
        if os.name == "nt":
            try:
                proc.send_signal(signal.CTRL_BREAK_EVENT)
                proc.wait(timeout=3)
            except Exception:
                taskkill = r"C:/Windows/System32/taskkill.exe"
                result = subprocess.run(
                    [taskkill, "/PID", str(proc.pid), "/T", "/F"],
                    capture_output=True, text=True, timeout=15)
                if result.returncode != 0:
                    errors.append(result.stderr.strip() or "taskkill failed")
        else:
            proc.terminate()
            proc.wait(timeout=3)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    return "；".join(errors)


def _new_result(command: list[str], started: str) -> dict[str, Any]:
    return {"status": "FAILED", "command": command,
            "started_at": started, "finished_at": "",
            "stage_timings": {}, "returncodes": {}, "stdout": "", "stderr": "",
            "outputs": {}, "validation": None, "diagnostics": {},
            "failure_reasons": [], "warnings": [], "log_files": [],
            "runtime": "", "temp_dir": ""}


def _write_diagnostics(out: Path, result: dict[str, Any]) -> str:
    diag_dir = out / ".syri_diagnostics"
    diag_dir.mkdir(parents=True, exist_ok=True)
    path = diag_dir / f"syri_{uuid.uuid4().hex[:10]}.json"
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    return str(path)


def _commit_files(temp: Path, out: Path, names: list[str], *, overwrite: bool) -> tuple[list[str], list[str]]:
    moved: list[tuple[Path, Path]] = []
    try:
        for name in names:
            src, dst = temp / name, out / name
            if not src.is_file():
                continue
            if dst.exists() and not overwrite:
                raise PanVariomeError(f"提交结果时发现已有文件，拒绝覆盖：{dst}")
            src.replace(dst)
            moved.append((dst, src))
        return [str(dst) for dst, _ in moved], []
    except Exception as exc:
        for dst, src in reversed(moved):
            try:
                dst.replace(src)
            except OSError:
                pass
        return [], [f"{type(exc).__name__}: {exc}"]


def _finalize_result(result: dict[str, Any], validation: dict[str, Any],
                     proc: dict[str, Any], *, timeout: float | None = None) -> dict[str, Any]:
    fatals, warnings = _classify_stderr(proc.get("stderr", ""))
    all_fatals = fatals + validation["fatals"]
    result["stderr"] = proc.get("stderr", "")
    result["stdout"] = proc.get("stdout", "")
    result["validation"] = validation
    result["failure_reasons"] = all_fatals
    result["warnings"] = warnings + validation["warnings"]
    if proc.get("cancelled"):
        result["status"] = "CANCELLED"
    elif proc.get("timed_out") or timeout is not None and result.get("status") == "TIMEOUT":
        result["status"] = "TIMEOUT"
    elif proc.get("returncode") not in (0, None):
        result["status"] = "FAILED"
        result["failure_reasons"].append(f"退出码 {proc['returncode']}")
    elif all_fatals or not validation["ok"]:
        result["status"] = "VALIDATION_FAILED"
    elif result["warnings"]:
        result["status"] = "WARNING"
    else:
        result["status"] = "SUCCESS"
    return result


def _prepare_temp_parent(out: Path, *, cancel: Any | None = None) -> None:
    """Prepare the output directory and fail fast if it cannot hold a temp dir.

    On Windows ``tempfile.mkdtemp`` treats ``PermissionError`` as a random-name
    collision and retries instead of surfacing the error. On protected folders
    this spins forever without writing a log. Probe with a plain ``mkdir``
    first so the caller gets an immediate, actionable error.
    """
    if cancel is not None and cancel():
        raise PanVariomeError("用户取消：未创建临时目录")
    if out.exists() and not out.is_dir():
        raise PanVariomeError(f"输出路径不是目录：{out}")
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise PanVariomeError(f"无法创建输出目录：{out}（{exc}）") from exc
    probe = out / f".panvar_write_probe_{uuid.uuid4().hex[:12]}"
    try:
        probe.mkdir()
    except OSError as exc:
        raise PanVariomeError(f"输出目录不可写：{out}（{exc}）") from exc
    else:
        try:
            probe.rmdir()
        except OSError:
            pass
    if cancel is not None and cancel():
        raise PanVariomeError("用户取消：未创建临时目录")


def _make_temp_dir(out: Path, prefix: str, *, cancel: Any | None = None) -> Path:
    _prepare_temp_parent(out, cancel=cancel)
    try:
        return Path(tempfile.mkdtemp(prefix=prefix, dir=out))
    except OSError as exc:
        raise PanVariomeError(f"无法创建 syRI 临时目录（{out}）：{exc}") from exc


def _cancelled_result(out: Path, started: str, message: str, *,
                      cmd: list[str] | None = None, **fields: Any) -> dict[str, Any]:
    """Return the usual structured result when cancel arrives before launch."""
    result = _new_result(cmd or [], started)
    result.update(fields)
    result.update({
        "status": "CANCELLED",
        "out_dir": str(out),
        "failure_reasons": [message],
        "finished_at": datetime.now(timezone.utc).isoformat(),
    })
    try:
        result["diagnostic_file"] = _write_diagnostics(out, result)
    except OSError:
        pass
    return result


def format_syri_result(result: dict[str, Any]) -> str:
    """GUI 可直接展示的简明文本。"""
    lines = [f"状态：{result.get('status')}"]
    if result.get("failure_reasons"):
        lines.append("失败原因：" + "；".join(result["failure_reasons"][:5]))
    if result.get("warnings"):
        lines.append("警告：" + "；".join(result["warnings"][:5]))
    for label, value in (("Reference", result.get("reference")),
                         ("Query", result.get("query")),
                         ("输出目录", result.get("out_dir")),
                         ("PaF", result.get("paf")),
                         ("日志", result.get("log"))):
        if value:
            lines.append(f"{label}：{value}")
    return "\n".join(lines)


def run_syri_paf(paf: str | Path, reference: str | Path, query: str | Path,
                 out_dir: str | Path, *, prefix: str = "sample",
                 log_name: str = "syri.log", runtime_root: str | Path | None = None,
                 timeout: float | None = None, overwrite: bool = False,
                 cancel: Any | None = None, ncores: int | None = None) -> dict[str, Any]:
    started = datetime.now(timezone.utc).isoformat()
    info = locate_syri_runtime(runtime_root)
    verify_syri_runtime(runtime_root)
    paf = Path(paf).resolve()
    ref = Path(reference).resolve()
    qry = Path(query).resolve()
    out = Path(out_dir).resolve()
    final_names = [f"{prefix}syri.{s}" for s in ("out", "vcf", "summary")]
    final_names += [f"{prefix}{log_name}", f"{prefix}mapids.txt"]
    existing = [out / n for n in final_names if (out / n).exists()]
    if existing and not overwrite:
        raise PanVariomeError(f"输出已存在，拒绝覆盖：{existing[0]}")
    if out.exists() and not out.is_dir():
        raise PanVariomeError(f"输出路径不是目录：{out}")

    nc = 1 if ncores is None else max(1, min(int(ncores), 4))
    cmd = [str(info.python), str(info.runner), "-c", str(paf), "-F", "P",
           "-r", str(ref), "-q", str(qry), "--prefix", prefix,
           "--lf", log_name]
    if nc > 1:
        cmd += ["--nc", str(nc)]
    cmd += ["--dir", "{TEMP}"]
    result = _new_result(cmd, started)
    result.update({"runtime": str(info.root), "reference": str(ref), "query": str(qry),
                   "out_dir": str(out), "prefix": prefix})
    result["diagnostics"]["chromosome_matching"] = chromosome_matching_diagnostics(
        ref, qry, None, prefix)
    try:
        temp = _make_temp_dir(out, ".syri_tmp_", cancel=cancel)
    except PanVariomeError as exc:
        if cancel is not None and cancel() and "用户取消" in str(exc):
            return _cancelled_result(
                out, started, str(exc), cmd=cmd, runtime=str(info.root),
                reference=str(ref), query=str(qry), prefix=prefix,
                diagnostics=result["diagnostics"])
        raise
    result["temp_dir"] = str(temp)
    actual_cmd = list(cmd)
    actual_cmd[-1] = str(temp)
    result["command"] = actual_cmd
    try:
        proc = _run_process_tree(actual_cmd, cwd=temp, timeout=timeout, cancel=cancel)
        validation = validate_syri_outputs(temp, prefix)
        result["stage_timings"]["syri_seconds"] = (
            datetime.fromisoformat(proc["finished_at"])
            - datetime.fromisoformat(proc["started_at"])).total_seconds()
        result["returncodes"]["syri"] = proc["returncode"]
        result.update({"log": str(temp / f"{prefix}{log_name}")})
        if proc["cleanup_error"]:
            result["warnings"].append("进程树清理告警：" + proc["cleanup_error"])
        _finalize_result(result, validation, proc, timeout=timeout)
        if proc.get("cancelled"):
            result["failure_reasons"].append("用户取消：进程树已终止")
        if result["status"] in ("SUCCESS", "WARNING"):
            moved, commit_errors = _commit_files(temp, out, final_names, overwrite=overwrite)
            result["log_files"] = moved
            if commit_errors:
                result["status"] = "FAILED"
                result["failure_reasons"].extend(commit_errors)
        result["outputs"] = validate_syri_outputs(out, prefix)
        result["diagnostics"]["chromosome_matching"] = chromosome_matching_diagnostics(
            ref, qry, out, prefix)
    finally:
        if result["status"] not in ("SUCCESS", "WARNING"):
            result["diagnostic_file"] = _write_diagnostics(out, result)
        shutil.rmtree(temp, ignore_errors=True)
        result["temp_dir"] = ""
        result["finished_at"] = datetime.now(timezone.utc).isoformat()
    return result


def run_syri_from_fasta(reference: str | Path, query: str | Path,
                        out_dir: str | Path, *, preset: str = "asm5",
                        threads: int = 1, prefix: str = "sample",
                        runtime_root: str | Path | None = None,
                        minimap2: str | Path | None = None,
                        timeout: float | None = None,
                        overwrite: bool = False,
                        cancel: Any | None = None) -> dict[str, Any]:
    """minimap2 → PAF+CIGAR → SyRI；临时目录运行，成功后原子提交。"""
    from . import minimap2_runtime as mm

    started = datetime.now(timezone.utc).isoformat()
    ref = Path(reference).resolve()
    qry = Path(query).resolve()
    out = Path(out_dir).resolve()
    if not ref.is_file() or ref.stat().st_size == 0:
        raise PanVariomeError(f"Reference FASTA 不存在或为空：{ref}")
    if not qry.is_file() or qry.stat().st_size == 0:
        raise PanVariomeError(f"Query FASTA 不存在或为空：{qry}")
    if out.exists() and not out.is_dir():
        raise PanVariomeError(f"输出路径不是目录：{out}")

    info = locate_syri_runtime(runtime_root)
    verify_syri_runtime(runtime_root)
    exe = Path(minimap2).resolve() if minimap2 is not None else mm.locate_minimap2()
    final_names = ["alignment.paf"] + [f"{prefix}syri.{s}" for s in ("out", "vcf", "summary")]
    final_names += [f"{prefix}syri.log", f"{prefix}mapids.txt"]
    existing = [out / n for n in final_names if (out / n).exists()]
    if existing and not overwrite:
        raise PanVariomeError(f"输出已存在，拒绝覆盖：{existing[0]}")

    try:
        temp = _make_temp_dir(out, ".syri_run_tmp_", cancel=cancel)
    except PanVariomeError as exc:
        if cancel is not None and cancel() and "用户取消" in str(exc):
            return _cancelled_result(
                out, started, str(exc), runtime=str(info.root),
                reference=str(ref), query=str(qry), prefix=prefix)
        raise
    paf = temp / "alignment.paf"
    mm_cmd = [str(exe), "-cx", str(preset), "--eqx", "--cs=long",
              "-t", str(int(threads)), "-o", str(paf), str(ref), str(qry)]
    result = _new_result(mm_cmd, started)
    result.update({"runtime": str(info.root), "reference": str(ref), "query": str(qry),
                   "out_dir": str(out), "prefix": prefix, "paf": str(paf),
                   "threads": int(threads), "temp_dir": str(temp)})
    result["diagnostics"]["chromosome_matching"] = chromosome_matching_diagnostics(ref, qry)
    try:
        proc = _run_process_tree(mm_cmd, cwd=temp, timeout=timeout, cancel=cancel)
        result["returncodes"]["minimap2"] = proc["returncode"]
        result["stage_timings"]["minimap2_seconds"] = (
            datetime.fromisoformat(proc["finished_at"])
            - datetime.fromisoformat(proc["started_at"])).total_seconds()
        result["stdout"] = proc["stdout"]
        result["stderr"] = proc["stderr"]
        if proc["cleanup_error"]:
            result["warnings"].append("minimap2 进程树清理告警：" + proc["cleanup_error"])
        if proc.get("cancelled"):
            result["status"] = "CANCELLED"
            result["failure_reasons"].append("用户取消：minimap2 进程树已终止")
        elif proc["timed_out"]:
            result["status"] = "TIMEOUT"
            result["failure_reasons"].append(f"minimap2 超时：{timeout}s")
        elif proc["returncode"] != 0 or not paf.is_file() or paf.stat().st_size == 0:
            result["status"] = "FAILED"
            result["failure_reasons"].append(
                f"minimap2 失败（退出码 {proc['returncode']}，PAF {'缺失' if not paf.is_file() else '为空'}）")
        else:
            sy = run_syri_paf(paf, ref, qry, temp, prefix=prefix,
                              runtime_root=runtime_root, timeout=timeout,
                              overwrite=True, cancel=cancel,
                              ncores=int(threads))
            result["syri"] = sy
            result["command"] = [mm_cmd, sy["command"]]
            for key in ("returncodes", "stage_timings", "warnings", "failure_reasons"):
                if key == "returncodes":
                    result[key].update(sy.get(key, {}))
                elif key == "stage_timings":
                    result[key].update(sy.get(key, {}))
                else:
                    result[key].extend(sy.get(key, []))
            result["diagnostics"]["chromosome_matching"] = sy.get(
                "diagnostics", {}).get("chromosome_matching", result["diagnostics"]["chromosome_matching"])
            result["status"] = sy["status"]
            result["outputs"] = sy["outputs"]
            result["log"] = sy.get("log", "")
            if result["status"] in ("SUCCESS", "WARNING"):
                committed, commit_errors = _commit_files(temp, out, final_names, overwrite=overwrite)
                result["log_files"] = committed
                if commit_errors:
                    result["status"] = "FAILED"
                    result["failure_reasons"].extend(commit_errors)
                result["outputs"] = validate_syri_outputs(out, prefix)
    finally:
        if result["status"] not in ("SUCCESS", "WARNING"):
            result["diagnostic_file"] = _write_diagnostics(out, result)
        shutil.rmtree(temp, ignore_errors=True)
        result["temp_dir"] = ""
        result["paf"] = str(out / "alignment.paf") if result["status"] in ("SUCCESS", "WARNING") else ""
        result["finished_at"] = datetime.now(timezone.utc).isoformat()
    return result

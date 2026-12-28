"""Phase 1D-2：SyRI 后端可靠性测试。"""

from __future__ import annotations

import json
import subprocess
import tempfile
import uuid
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.integrations import syri as syri_backend

PROJECT_ROOT = Path(__file__).resolve().parents[2]
RUNTIME = PROJECT_ROOT / "dev" / "syri_windows_phase1a" / "runtime"
FIXED_RUNTIME = PROJECT_ROOT / "external_tools" / "syri" / "runtime"
SYNTH = PROJECT_ROOT / "dev" / "syri_windows_phase0e" / "results" / "synthetic"
pytestmark = pytest.mark.skipif(
    not (RUNTIME / "python" / "python.exe").is_file(),
    reason="Phase 1A SyRI Runtime 不存在")


def _work_dir(name):
    path = PROJECT_ROOT / "build" / "syri_backend_tests" / f"{name}_{uuid.uuid4().hex[:8]}"
    path.mkdir(parents=True, exist_ok=True)
    return path


def test_locate_check_version():
    info = syri_backend.locate_syri_runtime(RUNTIME)
    assert info.python.is_file()
    assert syri_backend.check_syri_runtime(RUNTIME)["overall"] == "PASS"
    assert syri_backend.get_syri_version(RUNTIME) == "1.8.2"


def test_run_syri_paf_matches_phase0e_baseline():
    out = _work_dir("paf")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="syn", runtime_root=RUNTIME)

    assert result["status"] in ("SUCCESS", "WARNING")
    assert result["validation"]["ok"] is True
    assert "ERROR" not in json.dumps(result["warnings"])
    for suffix in ("out", "summary"):
        produced = out / f"synsyri.{suffix}"
        baseline = SYNTH / f"synsyri.{suffix}"
        assert produced.is_file()
        assert produced.read_bytes() == baseline.read_bytes()
    produced_vcf = out / "synsyri.vcf"
    baseline_vcf = SYNTH / "synsyri.vcf"
    assert produced_vcf.is_file()
    # VCF 的 fileDate 是运行日期，不属于计算结果；比较时去掉该行。
    def _vcf_body(path):
        return [line for line in path.read_text(encoding="utf-8").splitlines()
                if not line.startswith("##fileDate=")]
    assert _vcf_body(produced_vcf) == _vcf_body(baseline_vcf)
    assert not list(out.glob(".syri_tmp_*"))

    with pytest.raises(PanVariomeError, match="拒绝覆盖"):
        syri_backend.run_syri_paf(
            SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
            out, prefix="syn", runtime_root=RUNTIME)


def test_fixed_runtime_ncores2_matches_phase0e_baseline():
    if not (FIXED_RUNTIME / "python" / "python.exe").is_file():
        pytest.skip("fixed SyRI Runtime 不存在")
    out = _work_dir("fixed_nc2")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="syn", runtime_root=FIXED_RUNTIME, ncores=2)

    assert result["status"] in ("SUCCESS", "WARNING")
    assert result["validation"]["ok"] is True
    for suffix in ("out", "summary"):
        produced = out / f"synsyri.{suffix}"
        baseline = SYNTH / f"synsyri.{suffix}"
        assert produced.is_file()
        assert produced.read_bytes() == baseline.read_bytes()
    assert not list(out.glob(".syri_tmp_*"))


def test_fixed_runtime_path_table_and_error_classification():
    python = FIXED_RUNTIME / "python" / "python.exe"
    if not python.is_file():
        pytest.skip("fixed SyRI Runtime 不存在")
    code = (
        "import syri.tdfunc as t; "
        "from concurrent.futures.process import BrokenProcessPool; "
        "p = t.PathTable([0, 2, 4], [10, 11, 20, 21]); "
        "assert len(p) == 2; "
        "assert list(p[0]) == [10, 11]; "
        "assert list(p[-1]) == [20, 21]; "
        "assert len(t.PathTable.empty()) == 0; "
        "assert t._is_terminal_resource_error(MemoryError()); "
        "assert t._is_terminal_resource_error(BrokenProcessPool('x')); "
        "assert t._is_terminal_resource_error(RuntimeError('ERROR - getProfitableTrans path cap exceeded')); "
        "assert not t._is_terminal_resource_error(ValueError('other'))"
    )
    proc = subprocess.run([str(python), "-I", "-c", code],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr


def test_fixed_runtime_long_chain_keeps_only_maximal_path():
    """长链 DAG 只保留 root->sink 最大路径，不生成 O(N²) 子路径导致 OOM。"""
    python = FIXED_RUNTIME / "python" / "python.exe"
    if not python.is_file():
        pytest.skip("fixed SyRI Runtime 不存在")
    code = r'''
import pandas as pd
from syri.tdfunc import getBlocks
N = 3000
step = 1000
rows = []
for i in range(N):
    s = i * step
    rows.append((s, s + step - 1, s, s + step - 1, 1, 'chrA', 'chrB', 1.0, step, step))
cols = ["aStart","aEnd","bStart","bEnd","bDir","aChr","bChr","iden","aLen","bLen"]
blocks = pd.DataFrame(rows, columns=cols)
anno = pd.DataFrame(columns=["aStart","aEnd","bStart","bEnd","aChr","bChr"]).astype({
    "aStart":"int64","aEnd":"int64","bStart":"int64","bEnd":"int64","aChr":"str","bChr":"str"})
res = getBlocks(blocks, 0, annoCoords=anno, threshold=50, tUC=50, tUP=0.5, tdgl=100)
assert len(res) == 1, len(res)
assert len(res.flat) == N, len(res.flat)
assert int(res[0][0]) == 0 and int(res[0][-1]) == N - 1
print("paths=1 flat=%d" % len(res.flat))
'''
    proc = subprocess.run([str(python), "-I", "-c", code],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert "paths=1 flat=3000" in proc.stdout


def test_run_syri_from_fasta(tmp_path):
    minimap2 = PROJECT_ROOT / "external_tools" / "minimap2" / "bin" / "minimap2.exe"
    if not minimap2.is_file():
        pytest.skip("minimap2 不存在")
    out = _work_dir("fasta")
    result = syri_backend.run_syri_from_fasta(
        SYNTH / "ref.fa", SYNTH / "query.fa", out,
        runtime_root=RUNTIME, minimap2=minimap2)

    assert result["status"] in ("SUCCESS", "WARNING")
    assert (out / "alignment.paf").is_file()
    assert result["outputs"]["ok"] is True
    assert result["diagnostics"]["chromosome_matching"]["category"] == "EXACT"


def test_frozen_does_not_fall_back_to_dev(tmp_path, monkeypatch):
    app = tmp_path / "app"
    dev = _fake_runtime(app / "dev" / "syri_windows_phase1a" / "runtime")
    monkeypatch.setattr(syri_backend, "_app_dir", lambda: app)

    monkeypatch.setattr(syri_backend.apppaths, "is_frozen", lambda: False)
    assert syri_backend.locate_syri_runtime().root == dev

    monkeypatch.setattr(syri_backend.apppaths, "is_frozen", lambda: True)
    with pytest.raises(PanVariomeError, match="未找到 SyRI"):
        syri_backend.locate_syri_runtime()

    ext = _fake_runtime(app / "external_tools" / "syri" / "runtime")
    assert syri_backend.locate_syri_runtime().root == ext


def _fake_runtime(root: Path) -> Path:
    (root / "python").mkdir(parents=True, exist_ok=True)
    (root / "bin").mkdir(parents=True, exist_ok=True)
    (root / "syri_src" / "syri").mkdir(parents=True, exist_ok=True)
    (root / "python" / "python.exe").write_text("x", encoding="utf-8")
    (root / "bin" / "run_syri.py").write_text("x", encoding="utf-8")
    (root / "bin" / "check_runtime.py").write_text("x", encoding="utf-8")
    return root


def test_lock_and_version_mismatch_are_rejected(monkeypatch):
    with monkeypatch.context() as ctx:
        ctx.setattr(syri_backend, "EXPECTED_RUNTIME_LOCK_SHA256", "0" * 64)
        with pytest.raises(PanVariomeError, match="锁哈希不匹配"):
            syri_backend.verify_syri_runtime(RUNTIME)
    with monkeypatch.context() as ctx:
        ctx.setattr(syri_backend, "EXPECTED_NUMPY", "0.0.0")
        with pytest.raises(PanVariomeError, match="版本不匹配"):
            syri_backend.verify_syri_runtime(RUNTIME)


def _fake_outputs(out: Path, prefix="sample", *, out_ok=True, vcf_ok=True, summary_ok=True):
    if out_ok:
        (out / f"{prefix}syri.out").write_text("# header\n1\t2\t3\t4\t5\t6\t7\t8\t9\tA\tB\t100=\n", encoding="utf-8")
    if vcf_ok:
        (out / f"{prefix}syri.vcf").write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
    if summary_ok:
        (out / f"{prefix}syri.summary").write_text("#Variation_type\tCount\tLength_ref\tLength_qry\nSNPs\t0\t0\t0\n", encoding="utf-8")


def test_validate_outputs_allows_zero_sv_and_detects_missing(tmp_path):
    _fake_outputs(tmp_path)
    ok = syri_backend.validate_syri_outputs(tmp_path)
    assert ok["ok"] is True
    assert ok["status"] == "SUCCESS"
    (tmp_path / "samplesyri.vcf").unlink()
    bad = syri_backend.validate_syri_outputs(tmp_path)
    assert bad["ok"] is False
    assert any("vcf" in item for item in bad["fatals"])


def test_rc_zero_fatal_stderr_is_rejected(monkeypatch):
    result = syri_backend._new_result(["fake"], "2026-01-01T00:00:00+00:00")
    validation = {"ok": True, "fatals": [], "warnings": []}
    proc = {"returncode": 0, "stdout": "", "stderr": "Running SyRI - ERROR - Numerical chromosome id: 1 found. Exiting.",
            "timed_out": False, "cleanup_error": "",
            "started_at": "2026-01-01T00:00:00+00:00",
            "finished_at": "2026-01-01T00:00:01+00:00"}
    result = syri_backend._finalize_result(result, validation, proc)
    assert result["status"] == "VALIDATION_FAILED"
    assert result["failure_reasons"]


def test_missing_input_and_existing_results(tmp_path):
    with pytest.raises(PanVariomeError, match="不存在或为空"):
        syri_backend.run_syri_from_fasta(tmp_path / "missing.fa", tmp_path / "missing2.fa", tmp_path / "out")
    out = _work_dir("existing")
    _fake_outputs(out)
    before = {p.name: p.read_bytes() for p in out.glob("samplesyri.*")}
    with pytest.raises(PanVariomeError, match="拒绝覆盖"):
        syri_backend.run_syri_paf(SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa", out, runtime_root=RUNTIME)
    after = {p.name: p.read_bytes() for p in out.glob("samplesyri.*")}
    assert before == after


def test_timeout_status_and_no_temp_residue(monkeypatch):
    monkeypatch.setattr(syri_backend, "verify_syri_runtime", lambda *a, **k: {"ok": True})
    out = _work_dir("timeout")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="to", runtime_root=RUNTIME, timeout=0.5)
    assert result["status"] == "TIMEOUT"
    assert not list(out.glob(".syri_tmp_*"))
    assert Path(result["diagnostic_file"]).is_file()


def test_numeric_chromosome_error_is_validation_failed():
    import random
    minimap2 = PROJECT_ROOT / "external_tools" / "minimap2" / "bin" / "minimap2.exe"
    if not minimap2.is_file():
        pytest.skip("minimap2 不存在")
    random.seed(11)
    seq = "".join(random.choice("ACGT") for _ in range(4000))
    ref = _work_dir("num_ref") / "ref.fa"
    qry = ref.parent / "query.fa"
    ref.write_text(">1\n" + seq + "\n", encoding="utf-8")
    qry.write_text(">1\n" + seq + "\n", encoding="utf-8")
    out = _work_dir("numeric_error")
    result = syri_backend.run_syri_from_fasta(
        ref, qry, out, runtime_root=RUNTIME, minimap2=minimap2)

    assert result["status"] == "VALIDATION_FAILED"
    assert not (out / "alignment.paf").exists()
    assert not (out / "samplesyri.out").exists()
    assert "Numerical chromosome id" in " ".join(result["failure_reasons"])
    assert Path(result["diagnostic_file"]).is_file()


def test_timeout_leaves_no_task_process(monkeypatch):
    import psutil

    def pids():
        found = set()
        for proc in psutil.process_iter(["pid", "cmdline"]):
            text = " ".join(proc.info.get("cmdline") or [])
            if "syri_windows_phase1a" in text or "SyRI_Phase1C_Test" in text:
                if "python.exe" in text or "minimap2.exe" in text:
                    found.add(proc.info["pid"])
        return found

    monkeypatch.setattr(syri_backend, "verify_syri_runtime", lambda *a, **k: {"ok": True})
    before = pids()
    out = _work_dir("timeout_proc")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="to", runtime_root=RUNTIME, timeout=0.5)
    after = pids()
    assert result["status"] == "TIMEOUT"
    assert not after - before


def test_numeric_chromosome_error_is_validation_failed():
    import random
    minimap2 = PROJECT_ROOT / "external_tools" / "minimap2" / "bin" / "minimap2.exe"
    if not minimap2.is_file():
        pytest.skip("minimap2 不存在")
    random.seed(11)
    seq = "".join(random.choice("ACGT") for _ in range(4000))
    ref = _work_dir("num_ref") / "ref.fa"
    qry = ref.parent / "query.fa"
    ref.write_text(">1\n" + seq + "\n", encoding="utf-8")
    qry.write_text(">1\n" + seq + "\n", encoding="utf-8")
    out = _work_dir("numeric_error")
    result = syri_backend.run_syri_from_fasta(
        ref, qry, out, runtime_root=RUNTIME, minimap2=minimap2)

    assert result["status"] == "VALIDATION_FAILED"
    assert not (out / "alignment.paf").exists()
    assert not (out / "samplesyri.out").exists()
    assert "Numerical chromosome id" in " ".join(result["failure_reasons"])
    assert Path(result["diagnostic_file"]).is_file()


def test_timeout_leaves_no_task_process(monkeypatch):
    import psutil

    def pids():
        found = set()
        for proc in psutil.process_iter(["pid", "cmdline"]):
            text = " ".join(proc.info.get("cmdline") or [])
            if "syri_windows_phase1a" in text or "SyRI_Phase1C_Test" in text:
                if "python.exe" in text or "minimap2.exe" in text:
                    found.add(proc.info["pid"])
        return found

    monkeypatch.setattr(syri_backend, "verify_syri_runtime", lambda *a, **k: {"ok": True})
    before = pids()
    out = _work_dir("timeout_proc")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="to", runtime_root=RUNTIME, timeout=0.5)
    after = pids()
    assert result["status"] == "TIMEOUT"
    assert not after - before


def test_cancel_terminates_process_and_does_not_commit(monkeypatch):
    monkeypatch.setattr(syri_backend, "verify_syri_runtime", lambda *a, **k: {"ok": True})
    out = _work_dir("cancel_backend")
    result = syri_backend.run_syri_paf(
        SYNTH / "alignment.paf", SYNTH / "ref.fa", SYNTH / "query.fa",
        out, prefix="cancel", runtime_root=RUNTIME, cancel=lambda: True)
    assert result["status"] == "CANCELLED"
    assert not (out / "cancelsyri.out").exists()
    assert Path(result["diagnostic_file"]).is_file()


def test_unwritable_output_dir_fails_fast(monkeypatch):
    out = _work_dir("unwritable")
    real_mkdir = Path.mkdir

    def deny_probe_mkdir(self, *args, **kwargs):
        if self.name.startswith(".panvar_write_probe_"):
            raise PermissionError(5, "Access is denied")
        return real_mkdir(self, *args, **kwargs)

    monkeypatch.setattr(Path, "mkdir", deny_probe_mkdir)
    with pytest.raises(PanVariomeError, match="输出目录不可写"):
        syri_backend._make_temp_dir(out, ".x_")

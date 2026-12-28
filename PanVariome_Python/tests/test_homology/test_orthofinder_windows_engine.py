"""Phase 1.2：OrthoFinder Windows 集成适配层测试。

除 `test_real_runtime_end_to_end` 外均为纯 Python/文件测试；
真实端到端测试使用冻结 Runtime，不用 mock 代替成功。
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from panvariome.core import apppaths
from panvariome.gui import services_og_windows as svc
from panvariome.gui.services_og import OGDataStore
from panvariome.gui.services_og_windows import (
    WINDOWS_MAX_PATH, apply_converted_result, create_staging_directory, make_run_id,
    max_run_id_length, orthofinder_longest_path, orthofinder_path_length,
    run_orthofinder_windows_task,
)
from panvariome.core.exceptions import Cancelled
from panvariome.integrations import orthofinder_input as of_input
from panvariome.integrations import orthofinder_result as of_result
from panvariome.integrations import orthofinder_runner as of_runner
from panvariome.integrations import orthofinder_runtime as of_runtime
from panvariome.integrations.orthofinder_exceptions import (
    InputValidationError, OutputPathError,
)
from panvariome.integrations.orthofinder_models import (
    OrthofinderRunRequest, OrthofinderRunResult, RuntimeVersions,
)
from panvariome.pangenome.io import OgMatrix

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "dev" / "orthofinder_windows" / "tests" / "fixtures" / "phase0_6" / "fasta"
GOLDEN = (ROOT / "docs" / "orthofinder_windows" / "artifacts_0_9"
          / "results_repeat_01" / "Results_phase06")


def test_default_runtime_root_uses_bundled_path_when_frozen(tmp_path, monkeypatch):
    app = tmp_path / "PanVariomeFlet"
    bundled = app / "external_tools" / "orthofinder" / "runtime"
    bundled.mkdir(parents=True)
    monkeypatch.setattr(apppaths, "is_frozen", lambda: True)
    monkeypatch.setattr(apppaths, "app_dir", lambda: app)
    assert of_runtime.default_runtime_root() == bundled


def write_fasta(path: Path, records: dict[str, str] | list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    items = records.items() if isinstance(records, dict) else records
    path.write_text("".join(f">{k}\n{v}\n" for k, v in items), encoding="ascii")
    return path


class Ctx:
    cancelled = False

    def __init__(self) -> None:
        self.logs: list[str] = []

    def note(self, message: str) -> None:
        self.logs.append(str(message))

    def step(self, done: int, total: int, text: str = "") -> None:
        self.logs.append(f"STEP {done}/{total} {text}")


def test_prepare_inputs_valid_and_manifest(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", {"g1": "ACDEFGH", "g2": "MKLPQ"})
    b = write_fasta(tmp_path / "B.fa", {"g1": "ACDEFGH", "g3": "WYVV"})
    stage = tmp_path / "stage"
    species = of_input.prepare_inputs([a, b], stage, species_names=["SpA", "SpB"])
    assert [s.species_id for s in species] == ["SpA", "SpB"]
    assert sum(s.sequence_count for s in species) == 4
    staged_ids, staged_seqs, _, _ = of_input._parse_fasta(stage / "SpA.fa")
    assert staged_ids == ["g1", "g2"]
    assert staged_seqs == ["ACDEFGH", "MKLPQ"]
    import json
    manifest = json.loads((stage / "input_manifest.json").read_text(encoding="utf-8"))
    assert [x["species_id"] for x in manifest["species"]] == ["SpA", "SpB"]
    assert manifest["species"][0]["gene_ids"] == ["g1", "g2"]


def test_cross_species_same_gene_id_allowed(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", {"same": "ACDEFGH"})
    b = write_fasta(tmp_path / "B.fa", {"same": "MKLPQ"})
    species = of_input.prepare_inputs([a, b], tmp_path / "stage")
    assert species[0].internal_gene_ids == ("A|same",)
    assert species[1].internal_gene_ids == ("B|same",)


def test_windows_species_id_is_sanitized(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", {"g1": "ACDEFGH"})
    b = write_fasta(tmp_path / "B.fa", {"g2": "MKLPQ"})
    species = of_input.prepare_inputs([a, b], tmp_path / "stage",
                                      species_names=["A|B", "C"])
    assert [s.species_id for s in species] == ["A_B", "C"]
    assert all(s.staged_fasta_path.is_file() for s in species)


def test_duplicate_gene_id_rejected(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", [("g1", "ACDEFGH"), ("g1", "MKLPQ")])
    with pytest.raises(InputValidationError, match="重复 Gene ID"):
        of_input.prepare_inputs([a, write_fasta(tmp_path / "B.fa", {"g2": "WY"})],
                                tmp_path / "stage")


def test_empty_and_invalid_sequence_rejected(tmp_path: Path) -> None:
    empty = write_fasta(tmp_path / "empty.fa", {})
    good = write_fasta(tmp_path / "good.fa", {"g": "ACDE"})
    with pytest.raises(InputValidationError):
        of_input.prepare_inputs([empty, good], tmp_path / "stage1")
    bad = write_fasta(tmp_path / "bad.fa", {"g": "AC*DE"})
    with pytest.raises(InputValidationError, match="不允许的字符"):
        of_input.prepare_inputs([bad, good], tmp_path / "stage2")


def test_input_path_with_space_and_chinese(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "species A 中文.fa", {"g1": "ACDEFGH"})
    b = write_fasta(tmp_path / "species B.fa", {"g2": "MKLPQ"})
    species = of_input.prepare_inputs([a, b], tmp_path / "stage")
    assert all(s.staged_fasta_path.is_file() for s in species)
    assert all(" " not in s.species_id and s.species_id.isascii() for s in species)


def test_runtime_locate_and_command(tmp_path: Path) -> None:
    info = of_runtime.locate_runtime()
    assert info.diamond_exe.name == "diamond.exe"
    assert info.mcl_exe.name == "mcl.exe"
    paths = sorted(FIXTURES.glob("*.fa"))
    staging = tmp_path / "stage"
    of_input.prepare_inputs(paths, staging)
    req = OrthofinderRunRequest(
        input_species=(), staging_dir=staging, output_dir=tmp_path / "out",
        threads=2, run_name="unit", timeout_seconds=60)
    cmd = of_runtime.build_command(req, info)
    assert cmd[0] == str(info.python_exe)
    assert cmd[1] == str(info.launcher)
    assert cmd[cmd.index("-S") + 1] == "diamond"
    assert "-og" in cmd
    assert cmd[cmd.index("-o") + 1] == str(tmp_path / "out")


def test_output_path_spaces_rejected(tmp_path: Path) -> None:
    info = of_runtime.locate_runtime()
    staging = tmp_path / "stage"
    staging.mkdir()
    (staging / "A.fa").write_text(">a\nACDE\n", encoding="ascii")
    out = tmp_path / "out with space"
    req = OrthofinderRunRequest((), staging, out, 2, "unit", 60)
    with pytest.raises(OutputPathError):
        of_runtime.build_command(req, info)


def test_fatal_line_detection() -> None:
    assert of_runner.is_fatal_line("ERROR: non-default output directory already exists")
    assert of_runner.is_fatal_line("Traceback (most recent call last):")
    assert not of_runner.is_fatal_line("WARNING: program called by OrthoFinder produced stderr")


def test_process_tree_termination_uses_taskkill(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []
    state = {"poll": None}

    def fake_run(args: list[str], **_: object) -> object:
        calls.append(args)
        state["poll"] = 0
        return subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(subprocess, "run", fake_run)

    class FakeProc:
        pid = 12345
        def poll(self) -> int | None:
            return state["poll"]
        def kill(self) -> None:
            raise AssertionError("taskkill 应优先终止整棵树")

    of_runner.terminate_process_tree(FakeProc())  # type: ignore[arg-type]
    assert calls and calls[0][:2] == ["taskkill", "/PID"] and "/T" in calls[0] and "/F" in calls[0]


def _stage_fixture_species(tmp_path: Path) -> tuple[Path, tuple[object, ...]]:
    paths = sorted(FIXTURES.glob("*.fa"))
    species = of_input.prepare_inputs(paths, tmp_path / "stage")
    return GOLDEN, species  # type: ignore[return-value]


def test_sequence_id_mapping_from_golden(tmp_path: Path) -> None:
    golden, species = _stage_fixture_species(tmp_path)
    mappings, _ = of_result.build_gene_mappings(golden, species)  # type: ignore[arg-type]
    assert len(mappings) == 24
    assert any(m.original_id == "Core1_A" and m.species_id == "Species_A" for m in mappings)


def test_golden_conversion_gene_integrity_and_og_pipeline(tmp_path: Path) -> None:
    golden, species = _stage_fixture_species(tmp_path)
    run = OrthofinderRunResult(status="completed", result_dir=golden,
                               species=species)  # type: ignore[arg-type]
    converted = of_result.convert_result(run, species,  # type: ignore[arg-type]
                                         converted_dir=tmp_path / "converted")
    assert converted.gene_count.mat.shape == (2, 3)
    assert len(converted.mappings) == 24
    assert list(converted.gene_count.mat.columns) == ["Species_A", "Species_B", "Species_C"]
    store = OGDataStore()
    report = apply_converted_result(store, converted)
    assert report.ok and store.gene_count is converted.gene_count
    cls = store.pan_classification()
    assert cls is not None and len(cls) == 2


@pytest.mark.slow
def test_real_runtime_end_to_end() -> None:
    # Windows Runtime 在本机不能写 C:\Temp（Phase 0.3F 已记录），使用 D: 开发目录。
    out_root = ROOT / "dev" / "orthofinder_windows" / "tmp_1_2" / "e2e"
    ctx = Ctx()
    converted = run_orthofinder_windows_task(
        ctx, fasta_paths=sorted(FIXTURES.glob("*.fa")),
        out_root=out_root, threads=2, run_name="real")
    assert converted.run.status == "completed"
    assert converted.run.returncode == 0
    assert len(converted.mappings) == 24
    assert converted.gene_count.mat.shape == (2, 3)
    assert converted.files.results_dir is not None
    assert (converted.files.results_dir.parent / "run_metadata.json").is_file()
    assert any("完成" in line for line in ctx.logs)


# ---- Phase 1.2.1: staging path & lifecycle -------------------------------
def _stub_runtime(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, *,
                  status: str = "completed") -> dict[str, object]:
    seen: dict[str, object] = {"run_called": False}

    def fake_locate(*_a: object, **_k: object) -> object:
        return object()

    def fake_versions(_info: object) -> RuntimeVersions:
        return RuntimeVersions()

    def fake_cmd(request: OrthofinderRunRequest, _info: object) -> list[str]:
        return ["python.exe", "run_orthofinder.py", "-og", str(request.output_dir)]

    def fake_run(request: OrthofinderRunRequest, _info: object,
                 **_kwargs: object) -> OrthofinderRunResult:
        seen["run_called"] = True
        seen["request"] = request
        seen.setdefault("requests", []).append(request)
        return OrthofinderRunResult(
            status=status,  # type: ignore[arg-type]
            returncode=0 if status == "completed" else 1,
            result_dir=request.output_dir,
            log_path=tmp_path / "run.log",
            versions=RuntimeVersions(),
            warnings=())

    def fake_convert(run: OrthofinderRunResult, _species: object, *,
                     converted_dir: Path | None = None) -> SimpleNamespace:
        seen["converted_dir"] = converted_dir
        mat = OgMatrix(
            pd.DataFrame({"Species_A": [1], "Species_B": [0]}, index=["OG0000000"]),
            ["Species_A", "Species_B"])
        return SimpleNamespace(
            gene_count=mat, mappings=(), warnings=(), run=run,
            files=SimpleNamespace(converted_dir=converted_dir,
                                  results_dir=run.result_dir))

    monkeypatch.setattr(svc.of_runtime, "locate_runtime", fake_locate)
    monkeypatch.setattr(svc.of_runtime, "collect_versions", fake_versions)
    monkeypatch.setattr(svc.of_runtime, "build_command", fake_cmd)
    monkeypatch.setattr(svc.of_runner, "run_native", fake_run)
    monkeypatch.setattr(svc.of_result, "convert_result", fake_convert)
    monkeypatch.setattr(svc.apppaths, "staging_dir", lambda: tmp_path / "staging_root")
    return seen


def _two_fasta(tmp_path: Path) -> tuple[Path, Path]:
    return (write_fasta(tmp_path / "A.fa", {"g1": "ACDEFGH"}),
            write_fasta(tmp_path / "B.fa", {"g2": "MKLPQ"}))


def test_staging_uses_localappdata(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path, status="cancelled")
    a, b = _two_fasta(tmp_path)
    with pytest.raises(Cancelled):
        run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                     out_root=tmp_path / "out", run_name="unit")
    staging = seen["request"].staging_dir  # type: ignore[union-attr]
    assert str(staging).startswith(str(tmp_path / "staging_root"))
    assert staging.name.startswith("of_unit_")  # type: ignore[union-attr]


def test_no_double_timestamp(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    a, b = _two_fasta(tmp_path)
    run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                 out_root=tmp_path / "out", run_name="unit")
    out: Path = seen["request"].output_dir  # type: ignore[union-attr]
    stamp = re.search(r"\d{8}_\d{6}", out.name)
    assert stamp is not None
    assert out.name.count(stamp.group(0)) == 1
    assert out.name.startswith("run_unit_")


def test_prepare_inputs_accepts_empty_existing_dir(tmp_path: Path) -> None:
    a, b = _two_fasta(tmp_path)
    stage = tmp_path / "existing"
    stage.mkdir()
    species = of_input.prepare_inputs([a, b], stage)
    assert len(species) == 2
    assert (stage / "A.fa").is_file()


def test_prepare_inputs_rejects_nonempty_existing_dir(tmp_path: Path) -> None:
    a, b = _two_fasta(tmp_path)
    stage = tmp_path / "existing"
    stage.mkdir()
    (stage / "stale.fa").write_text(">x\nACDE\n", encoding="ascii")
    with pytest.raises(InputValidationError, match="非空"):
        of_input.prepare_inputs([a, b], stage)


def test_staging_unwritable_reports_full_path(tmp_path: Path,
                                              monkeypatch: pytest.MonkeyPatch) -> None:
    _stub_runtime(monkeypatch, tmp_path, status="cancelled")
    a, b = _two_fasta(tmp_path)

    def deny(path: Path) -> None:
        raise InputValidationError(
            f"staging 目录不可写：{path}；Windows 错误：模拟拒绝访问")

    monkeypatch.setattr(svc, "_assert_usable_dir", deny)
    with pytest.raises(InputValidationError) as exc:
        run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                     out_root=tmp_path / "out", run_name="denied")
    assert "staging 目录不可写" in str(exc.value)
    assert "staging_root" in str(exc.value)


def test_staging_cleanup_on_cancel(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path, status="cancelled")
    a, b = _two_fasta(tmp_path)
    with pytest.raises(Cancelled):
        run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                     out_root=tmp_path / "out", run_name="cancel")
    staging: Path = seen["request"].staging_dir  # type: ignore[union-attr]
    assert not staging.exists()
    assert (tmp_path / "staging_root").is_dir()


def test_two_sequential_runs_no_conflict(tmp_path: Path,
                                         monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path, status="cancelled")
    a, b = _two_fasta(tmp_path)
    paths: list[Path] = []
    for name in ("first", "second"):
        with pytest.raises(Cancelled):
            run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                         out_root=tmp_path / "out", run_name=name)
        paths.append(seen["request"].staging_dir)  # type: ignore[union-attr]
    assert paths[0] != paths[1]
    assert all(not p.exists() for p in paths)


def test_two_concurrent_runs_no_conflict(tmp_path: Path,
                                         monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path, status="cancelled")
    a, b = _two_fasta(tmp_path)

    def run_one(name: str) -> None:
        with pytest.raises(Cancelled):
            run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                         out_root=tmp_path / "out", run_name=name)

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run_one, ("parallel_a", "parallel_b")))
    requests = seen["requests"]
    assert isinstance(requests, list) and len(requests) == 2
    assert requests[0].staging_dir != requests[1].staging_dir


def test_fasta_paths_with_spaces_phase121(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "species A.fa", {"g1": "ACDEFGH"})
    b = write_fasta(tmp_path / "species B.fa", {"g2": "MKLPQ"})
    species = of_input.prepare_inputs([a, b], tmp_path / "stage")
    assert all(s.staged_fasta_path.is_file() for s in species)


def test_fasta_from_different_drives(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", {"g1": "ACDEFGH"})
    other = ROOT / "dev" / "orthofinder_windows" / "tmp_1_2_1" / "other_drive"
    other.mkdir(parents=True, exist_ok=True)
    b = write_fasta(other / "B.fa", {"g2": "MKLPQ"})
    try:
        if Path(a).drive == b.drive:
            pytest.skip("当前机器只有一个可用磁盘")
        species = of_input.prepare_inputs([a, b], tmp_path / "stage")
        assert len(species) == 2
    finally:
        shutil.rmtree(other, ignore_errors=True)


def test_success_cleans_staging_and_keeps_manifest(tmp_path: Path,
                                                    monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    a, b = _two_fasta(tmp_path)
    converted = run_orthofinder_windows_task(
        Ctx(), fasta_paths=[a, b], out_root=tmp_path / "out", run_name="ok")
    staging: Path = seen["request"].staging_dir  # type: ignore[union-attr]
    out: Path = seen["request"].output_dir  # type: ignore[union-attr]
    assert converted.run.status == "completed"
    assert not staging.exists()
    assert (out / "input_manifest.json").is_file()
    assert (out / "run_metadata.json").is_file()
    manifest = json.loads((out / "input_manifest.json").read_text(encoding="utf-8"))
    assert sorted(s["species_id"] for s in manifest["species"]) == ["A", "B"]


# ---- Phase 1.2E: bounded staging directory creation ----------------------
def test_create_staging_directory_normal(tmp_path: Path) -> None:
    root = tmp_path / "missing" / "staging"
    d1 = create_staging_directory(root, "og_run")
    d2 = create_staging_directory(root, "og_run")
    assert root.is_dir()
    assert d1.is_dir() and d2.is_dir()
    assert d1 != d2
    assert d1.name.startswith("of_og_run_")
    assert not list(root.glob(".write_test_*"))


def test_create_staging_directory_permission_error_no_retry(tmp_path: Path,
                                                            monkeypatch: pytest.MonkeyPatch) -> None:
    original = Path.mkdir
    attempts: list[Path] = []

    def fake_mkdir(self: Path, *args: object, **kwargs: object) -> None:
        if self.name.startswith("of_"):
            attempts.append(self)
            raise PermissionError(5, "拒绝访问", str(self), 5)
        original(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "mkdir", fake_mkdir)
    with pytest.raises(InputValidationError) as exc:
        create_staging_directory(tmp_path / "staging", "og_denied")
    text = str(exc.value)
    assert "staging_root" in text and "candidate" in text and "operation=mkdir" in text
    assert "5" in text
    assert len(attempts) == 1


def test_create_staging_directory_name_conflict_bounded(tmp_path: Path,
                                                        monkeypatch: pytest.MonkeyPatch) -> None:
    original = Path.mkdir
    attempts = {"n": 0}

    def fake_mkdir(self: Path, *args: object, **kwargs: object) -> None:
        if self.name.startswith("of_"):
            attempts["n"] += 1
            raise FileExistsError(17, "exists", str(self), 17)
        original(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "mkdir", fake_mkdir)
    with pytest.raises(InputValidationError, match="10 次名称冲突"):
        create_staging_directory(tmp_path / "staging", "og_conflict")
    assert attempts["n"] == 10


def test_create_staging_directory_other_oserror_no_retry(tmp_path: Path,
                                                         monkeypatch: pytest.MonkeyPatch) -> None:
    original = Path.mkdir
    attempts = {"n": 0}

    def fake_mkdir(self: Path, *args: object, **kwargs: object) -> None:
        if self.name.startswith("of_"):
            attempts["n"] += 1
            raise OSError(30, "read-only filesystem", str(self), 30)
        original(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "mkdir", fake_mkdir)
    with pytest.raises(InputValidationError) as exc:
        create_staging_directory(tmp_path / "staging", "og_oserror")
    assert "read-only filesystem" in str(exc.value)
    assert attempts["n"] == 1


def test_create_staging_directory_write_test_permission_error(tmp_path: Path,
                                                              monkeypatch: pytest.MonkeyPatch) -> None:
    original = Path.open

    def fake_open(self: Path, *args: object, **kwargs: object) -> object:
        if self.name.startswith(".write_test_"):
            raise PermissionError(5, "拒绝访问", str(self), 5)
        return original(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "open", fake_open)
    staging = tmp_path / "staging"
    with pytest.raises(InputValidationError) as exc:
        create_staging_directory(staging, "og_write_denied")
    assert "operation=write" in str(exc.value)
    assert "5" in str(exc.value)
    assert not [p for p in staging.glob("of_*") if p.is_dir()]


def test_create_staging_directory_write_test_unlink_failure(tmp_path: Path,
                                                            monkeypatch: pytest.MonkeyPatch) -> None:
    original_unlink = Path.unlink
    staging = tmp_path / "staging"
    staging.mkdir(parents=True)

    def fake_unlink(self: Path, *args: object, **kwargs: object) -> None:
        if self.name.startswith(".write_test_"):
            raise PermissionError(5, "拒绝访问", str(self), 5)
        original_unlink(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "unlink", fake_unlink)
    with pytest.raises(InputValidationError) as exc:
        create_staging_directory(staging, "og_unlink_denied")
    assert "operation=unlink" in str(exc.value)
    assert not [p for p in staging.glob("of_*") if p.is_dir()]
    for p in staging.glob(".write_test_*"):
        original_unlink(p)


def test_service_staging_failure_does_not_start_runtime(tmp_path: Path,
                                                        monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)

    def fail_create(root: Path, run_id: str) -> Path:
        raise InputValidationError(f"模拟 staging 创建失败：{root} / {run_id}")

    monkeypatch.setattr(svc, "create_staging_directory", fail_create)
    a, b = _two_fasta(tmp_path)
    ctx = Ctx()
    with pytest.raises(InputValidationError):
        run_orthofinder_windows_task(ctx, fasta_paths=[a, b],
                                     out_root=tmp_path / "out", run_name="fail")
    assert seen["run_called"] is False
    assert any("staging 创建失败" in line for line in ctx.logs)


# ---- Output root preflight ------------------------------------------------
def _no_probe_left(root: Path) -> None:
    assert not list(root.rglob(".og_dir_test_*"))
    assert not list(root.rglob(".og_write_test_*"))


def test_apppaths_check_writable_unique_probe(tmp_path: Path) -> None:
    p = tmp_path / "missing" / "out"
    name = f".probe_{uuid.uuid4().hex}"
    ok, error = apppaths.check_writable(p, probe_name=name)
    assert ok is True and error is None
    assert p.is_dir()
    assert not (p / name).exists()


def test_output_root_preflight_userdata_results(tmp_path: Path,
                                                monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "userdata" / "orthofinder_results"
    a, b = _two_fasta(tmp_path)
    converted = run_orthofinder_windows_task(
        Ctx(), fasta_paths=[a, b], out_root=out, run_name="preflight_ok")
    assert converted.run.status == "completed"
    assert seen["run_called"] is True
    assert out.is_dir()
    _no_probe_left(out)


def test_output_root_preflight_creates_missing_dir(tmp_path: Path,
                                                   monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "missing_parent" / "child" / "out"
    a, b = _two_fasta(tmp_path)
    converted = run_orthofinder_windows_task(
        Ctx(), fasta_paths=[a, b], out_root=out, run_name="preflight_new")
    assert converted.run.status == "completed"
    assert out.is_dir()
    assert seen["run_called"] is True
    _no_probe_left(out)


def test_output_root_preflight_denied_does_not_start_runtime(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "D_test"
    a, b = _two_fasta(tmp_path)

    def deny(path: Path, *, probe_name: str = "") -> tuple[bool, OSError]:
        return False, PermissionError(5, "拒绝访问", str(path), 5)

    monkeypatch.setattr(svc.apppaths, "check_writable", deny)
    ctx = Ctx()
    with pytest.raises(InputValidationError) as exc:
        run_orthofinder_windows_task(ctx, fasta_paths=[a, b],
                                     out_root=out, run_name="preflight_denied")
    text = str(exc.value)
    assert "OG 推断无法启动：输出目录不可写" in text
    assert str(out) in text
    assert "5" in text
    assert any("输出目录预检失败" in line for line in ctx.logs)
    assert seen["run_called"] is False
    assert not list((tmp_path / "staging_root").glob("of_*")) if (
        tmp_path / "staging_root").exists() else True


def test_output_root_preflight_rejects_file_path(tmp_path: Path,
                                                 monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "out_is_file"
    out.write_text("not a directory", encoding="ascii")
    a, b = _two_fasta(tmp_path)
    with pytest.raises(InputValidationError, match="普通文件"):
        run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                     out_root=out, run_name="preflight_file")
    assert seen["run_called"] is False


def test_output_root_preflight_two_sequential_runs(tmp_path: Path,
                                                   monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "userdata" / "orthofinder_results"
    a, b = _two_fasta(tmp_path)
    for name in ("seq1", "seq2"):
        converted = run_orthofinder_windows_task(
            Ctx(), fasta_paths=[a, b], out_root=out, run_name=name)
        assert converted.run.status == "completed"
    requests = seen["requests"]
    assert isinstance(requests, list) and len(requests) == 2
    assert requests[0].output_dir != requests[1].output_dir
    assert requests[0].staging_dir != requests[1].staging_dir
    _no_probe_left(out)


# ---- Phase 1.4: dynamic run_id / MAX_PATH budget -------------------------
def test_max_path_short_root_keeps_timestamp_and_full_uuid() -> None:
    root = Path(r"D:\pv")
    stamp = "20261202_170000"
    suffix = uuid.uuid4().hex[:8]
    long_name = "long_user_name_" * 15
    rid = make_run_id(root, long_name, stamp, suffix)
    assert rid.endswith(f"_{stamp}_{suffix}")
    assert rid != long_name
    assert orthofinder_path_length(root, rid) <= WINDOWS_MAX_PATH
    assert len(rid) < len(long_name) + len(stamp) + len(suffix) + 2


def test_max_path_long_root_dynamically_shortens_prefix() -> None:
    root = Path(r"D:\pv") / "deep" / "nested" / "orthofinder_results"
    stamp = "20261202_170001"
    suffix = uuid.uuid4().hex[:8]
    long_name = "user_prefix_" * 20
    rid = make_run_id(root, long_name, stamp, suffix)
    assert rid.endswith(f"_{stamp}_{suffix}")
    assert orthofinder_path_length(root, rid) <= WINDOWS_MAX_PATH
    assert len(rid) < len(long_name) + len(stamp) + len(suffix) + 2


def test_max_path_extreme_root_fails_before_staging(tmp_path: Path,
                                                    monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    extreme = Path("D:/") / ("a" * 120) / ("b" * 120) / "orthofinder_results"
    monkeypatch.setattr(svc, "_assert_output_root_ready", lambda _ctx, _root: None)
    a, b = _two_fasta(tmp_path)

    with pytest.raises(InputValidationError, match="路径过长"):
        run_orthofinder_windows_task(Ctx(), fasta_paths=[a, b],
                                     out_root=extreme, run_name="too_long")
    assert seen["run_called"] is False
    staging_root = tmp_path / "staging_root"
    assert not staging_root.exists() or not list(staging_root.glob("of_*"))


def test_max_path_run_id_uniqueness_preserved() -> None:
    root = Path(r"D:\pv")
    stamp = "20261202_170002"
    suffixes = [uuid.uuid4().hex[:8] for _ in range(32)]
    rids = [make_run_id(root, "same_prefix", stamp, s) for s in suffixes]
    assert len(set(rids)) == len(rids)
    for rid, suffix in zip(rids, suffixes):
        assert rid.endswith(f"_{stamp}_{suffix}")
        assert re.search(rf"_{re.escape(suffix)}$", rid)


def test_max_path_boundary_258_259_260(tmp_path: Path) -> None:
    # run_id 在路径中出现两次，长度 n 会令完整路径增加 2n。
    # 构造 base=target-2 的根目录，再用 1 字符 run_id 命中 258/259/260。
    base0 = orthofinder_path_length(tmp_path, "")
    for target, should_pass in ((258, True), (259, True), (260, False)):
        pad = (target - 2) - base0 - 1
        assert pad > 0
        root = tmp_path / ("p" * pad)
        assert orthofinder_path_length(root, "") == target - 2
        assert orthofinder_path_length(root, "x") == target
        assert (max_run_id_length(root) >= 1) is should_pass


def test_max_path_run_id_links_log_output_and_staging(tmp_path: Path,
                                                     monkeypatch: pytest.MonkeyPatch) -> None:
    seen = _stub_runtime(monkeypatch, tmp_path)
    out = tmp_path / "userdata" / "orthofinder_results"
    a, b = _two_fasta(tmp_path)
    run_orthofinder_windows_task(
        Ctx(), fasta_paths=[a, b], out_root=out,
        run_name="very_long_user_defined_run_name_" * 5)
    request: OrthofinderRunRequest = seen["request"]  # type: ignore[assignment]
    rid = request.run_name
    assert re.search(r"\d{8}_\d{6}_[0-9a-f]{8}$", rid)
    assert request.output_dir.name == f"run_{rid}"
    assert request.log_path.name == f"og_{rid}.log"
    assert orthofinder_path_length(out, rid) <= WINDOWS_MAX_PATH
    assert not Path(request.staging_dir).exists()

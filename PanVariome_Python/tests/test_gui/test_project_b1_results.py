"""Phase 4: B1 Family × Genome 结果汇总、矩阵和导出测试。"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_results as res

DETAIL_COLUMNS = (
    "Gene_ID", "Reference_ID", "Forward_E_value", "Forward_Identity",
    "Forward_Query_Coverage", "Forward_Subject_Coverage",
    "Reverse_Best_Hit", "Reverse_E_value", "Reverse_Bitscore",
    "Reverse_Identity", "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
    "RBH_Status", "Homology_Class",
)


def _batch(root: Path, batch_id: str = "B1Batch_test") -> Path:
    path = root / "runs" / batch_id / b1.B1_TASK_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": b1.B1_TASK_SCHEMA_VERSION,
        "run_id": batch_id,
        "created_at": "2026-01-01T00:00:00+00:00",
        "completed_at": None,
        "family_ids": [],
        "genome_ids": [],
        "params_snapshot": {},
        "tasks": [],
    }
    path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    return path


def _task(
    batch_id: str, family: str, genome: str, status: str,
    result_dir: str = "", *, error: str = "",
) -> dict[str, object]:
    return {
        "task_id": b1.b1_task_id(batch_id, family, genome),
        "run_id": batch_id,
        "family_id": family,
        "family_name": family,
        "reference_fasta": f"/refs/{family}.fa",
        "genome_id": genome,
        "target_proteome": f"/genomes/{genome}/proteins.fasta",
        "status": status,
        "started_at": "2026-01-01T00:00:01+00:00",
        "finished_at": "2026-01-01T00:00:02+00:00",
        "error": error,
        "result_dir": result_dir,
        "log_path": "",
        "cache_fingerprint": "fp" if status == "cached" else None,
        "cache_reason": "cache hit" if status == "cached" else None,
    }


def _write_task(root: Path, task: dict[str, object], rows: list[dict[str, str]]) -> None:
    result = root / "runs" / "B1Batch_test" / "families" / str(task["family_name"]) \
        / str(task["genome_id"]) / "results"
    result.mkdir(parents=True, exist_ok=True)
    matrix = [{c: row.get(c, "") for c in DETAIL_COLUMNS} for row in rows]
    pd.DataFrame(matrix, columns=DETAIL_COLUMNS).to_csv(
        result / "annotated_results.tsv", sep="\t", index=False)
    task["result_dir"] = str(result)
    task["cache_fingerprint"] = task.get("cache_fingerprint") or "fp"


def _save(root: Path, tasks: list[dict[str, object]]) -> None:
    path = root / "runs" / "B1Batch_test" / b1.B1_TASK_FILE
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload["tasks"] = tasks
    path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")


def test_matrix_zero_one_empty_and_details(tmp_path: Path) -> None:
    _batch(tmp_path)
    tasks = [
        _task("B1Batch_test", "F3H", "G1", "success"),
        _task("B1Batch_test", "F3H", "G2", "success"),
        _task("B1Batch_test", "UGT", "G1", "success"),
        _task("B1Batch_test", "UGT", "G2", "failed", error="boom"),
        _task("B1Batch_test", "MYB", "G1", "pending"),
        _task("B1Batch_test", "MYB", "G2", "cancelled"),
        _task("B1Batch_test", "WRKY", "G1", "running"),
        _task("B1Batch_test", "WRKY", "G2", "cached"),
    ]
    _write_task(tmp_path, tasks[0], [{
        "Gene_ID": "g1", "Reference_ID": "r1", "RBH_Status": "Strict_RBH",
        "Homology_Class": "candidate", "Forward_E_value": "1e-20",
    }])
    _write_task(tmp_path, tasks[1], [{
        "Gene_ID": "g2", "Reference_ID": "r1", "RBH_Status": "Non_RBH_Family",
        "Homology_Class": "candidate",
    }])
    _write_task(tmp_path, tasks[2], [])
    _write_task(tmp_path, tasks[7], [])
    _save(tmp_path, tasks)

    result = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    assert result.strict_matrix.loc["F3H", "G1"] == "1"
    assert result.strict_matrix.loc["F3H", "G2"] == "0"
    assert result.strict_matrix.loc["UGT", "G1"] == "0"
    assert result.strict_matrix.loc["UGT", "G2"] == ""
    assert result.strict_matrix.loc["MYB", "G1"] == ""
    assert result.strict_matrix.loc["WRKY", "G2"] == "0"
    assert result.candidate_matrix.loc["F3H", "G2"] == "1"
    assert result.candidate_matrix.loc["UGT", "G1"] == "0"
    assert result.candidate_matrix.loc["UGT", "G2"] == ""

    assert set(result.candidate_details["Family_Name"]) == {"F3H"}
    assert len(result.candidate_details) == 2
    status = result.task_status.set_index(["family_name", "genome_id"])
    assert status.loc[("UGT", "G2"), "task_status"] == "failed"
    assert status.loc[("UGT", "G2"), "result_directory"] == ""
    assert result.task_summary.set_index(["family_name", "genome_id"]).loc[
        ("UGT", "G2"), "result_status"] == "failed"


def test_all_rbh_status_counts(tmp_path: Path) -> None:
    _batch(tmp_path)
    task = _task("B1Batch_test", "F3H", "G1", "success")
    statuses = [
        "Strict_RBH", "Non_RBH_Family", "Non_RBH_NonFamily",
        "Reverse_Unresolved", "Reverse_Low_Quality", "Forward_Only",
    ]
    _write_task(tmp_path, task, [
        {"Gene_ID": f"g{i}", "Reference_ID": "r1", "RBH_Status": s,
         "Homology_Class": "candidate"} for i, s in enumerate(statuses)
    ])
    _save(tmp_path, [task])
    result = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    row = result.task_summary.iloc[0]
    assert row["candidate_count"] == 6
    assert row["strict_rbh_count"] == 1
    assert row["non_rbh_family_count"] == 1
    assert row["non_rbh_nonfamily_count"] == 1
    assert row["reverse_unresolved_count"] == 1
    assert row["reverse_low_quality_count"] == 1
    assert row["forward_only_count"] == 1
    assert result.strict_matrix.loc["F3H", "G1"] == "1"
    assert result.candidate_matrix.loc["F3H", "G1"] == "1"


def test_missing_and_corrupt_results_are_incomplete(tmp_path: Path) -> None:
    _batch(tmp_path)
    missing = _task("B1Batch_test", "F3H", "G1", "success")
    corrupt = _task("B1Batch_test", "UGT", "G1", "success")
    bad_dir = tmp_path / "runs" / "B1Batch_test" / "families" / "UGT" / "G1" / "results"
    bad_dir.mkdir(parents=True)
    (bad_dir / "annotated_results.tsv").write_text("not a valid table", encoding="utf-8")
    corrupt["result_dir"] = str(bad_dir)
    _save(tmp_path, [missing, corrupt])
    result = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    status = result.task_summary.set_index("family_name")["result_status"]
    assert status.loc["F3H"] == "incomplete"
    assert status.loc["UGT"] == "incomplete"
    assert result.strict_matrix.loc["F3H", "G1"] == ""
    assert result.strict_matrix.loc["UGT", "G1"] == ""


def test_cached_task_participates_and_zero_hit_cached(tmp_path: Path) -> None:
    _batch(tmp_path)
    cached = _task("B1Batch_test", "F3H", "G1", "cached")
    zero = _task("B1Batch_test", "UGT", "G1", "cached")
    _write_task(tmp_path, cached, [{
        "Gene_ID": "g1", "Reference_ID": "r1", "RBH_Status": "Strict_RBH",
        "Homology_Class": "candidate"}])
    _write_task(tmp_path, zero, [])
    _save(tmp_path, [cached, zero])
    result = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    assert result.strict_matrix.loc["F3H", "G1"] == "1"
    assert result.strict_matrix.loc["UGT", "G1"] == "0"
    assert result.task_status.set_index("family_name").loc[
        "F3H", "cache_status"] == "cached"


def test_export_csv_roundtrip_and_determinism(tmp_path: Path) -> None:
    _batch(tmp_path)
    task = _task("B1Batch_test", "F3H", "G1", "success")
    _write_task(tmp_path, task, [{
        "Gene_ID": "g1", "Reference_ID": "r1", "RBH_Status": "Strict_RBH",
        "Homology_Class": "candidate"}])
    _save(tmp_path, [task])
    first = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    second = res.aggregate_b1_batch(tmp_path, "B1Batch_test")
    pd.testing.assert_frame_equal(first.task_summary, second.task_summary)
    pd.testing.assert_frame_equal(first.candidate_details, second.candidate_details)
    pd.testing.assert_frame_equal(first.strict_matrix, second.strict_matrix)

    paths = res.export_b1_batch_results(tmp_path, "B1Batch_test")
    assert set(paths) == set(res.EXPORT_FILES)
    for path in paths.values():
        assert Path(path).is_file()
    summary = pd.read_csv(paths["task_summary"], dtype=str, keep_default_na=False)
    details = pd.read_csv(paths["candidate_details"], dtype=str, keep_default_na=False)
    strict = pd.read_csv(paths["strict_matrix"], index_col=0, dtype=str,
                         keep_default_na=False)
    assert list(summary.columns) == list(res.TASK_SUMMARY_COLUMNS)
    assert list(details.columns) == list(res.CANDIDATE_COLUMNS)
    assert strict.loc["F3H", "G1"] == "1"

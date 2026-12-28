"""Phase 5: B1 报告统计、图表和 HTML 报告测试。"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_report as report

DETAIL_COLUMNS = (
    "Gene_ID", "Reference_ID", "Forward_E_value", "Forward_Identity",
    "Forward_Query_Coverage", "Forward_Subject_Coverage",
    "Reverse_Best_Hit", "Reverse_E_value", "Reverse_Bitscore",
    "Reverse_Identity", "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
    "RBH_Status", "Homology_Class",
)


def _task(batch: str, family: str, genome: str, status: str,
          result_dir: str = "", error: str = "") -> dict[str, object]:
    return {
        "task_id": b1.b1_task_id(batch, family, genome),
        "run_id": batch, "family_id": family, "family_name": family,
        "reference_fasta": f"/ref/{family}.fa", "genome_id": genome,
        "target_proteome": f"/genome/{genome}.fa", "status": status,
        "started_at": "2026-01-01T00:00:00+00:00",
        "finished_at": "2026-01-01T00:00:01+00:00",
        "error": error, "result_dir": result_dir, "log_path": "",
        "cache_fingerprint": "fp" if status == "cached" else None,
        "cache_reason": "cache hit" if status == "cached" else None,
    }


def _write(root: Path, batch: str, task: dict[str, object],
           rows: list[dict[str, str]]) -> None:
    result = root / "runs" / batch / "families" / str(task["family_name"]) \
        / str(task["genome_id"]) / "results"
    result.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{c: r.get(c, "") for c in DETAIL_COLUMNS} for r in rows],
                 columns=DETAIL_COLUMNS).to_csv(
        result / "annotated_results.tsv", sep="\t", index=False)
    task["result_dir"] = str(result)


def _save(root: Path, batch: str, tasks: list[dict[str, object]]) -> None:
    path = root / "runs" / batch / b1.B1_TASK_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({
        "schema_version": b1.B1_TASK_SCHEMA_VERSION,
        "run_id": batch, "created_at": "2026-01-01T00:00:00+00:00",
        "completed_at": "2026-01-01T00:00:10+00:00",
        "family_ids": [], "genome_ids": [], "params_snapshot": {},
        "tasks": tasks,
    }, ensure_ascii=False), encoding="utf-8")


def _fixture(root: Path) -> str:
    batch = "B1Batch_test"
    f1 = _task(batch, "F3H", "G1", "success")
    f2 = _task(batch, "F3H", "G2", "success")
    u1 = _task(batch, "UGT", "G1", "failed", error="boom")
    u2 = _task(batch, "UGT", "G2", "cached")
    _write(root, batch, f1, [
        {"Gene_ID": "g1", "Reference_ID": "r1", "RBH_Status": "Strict_RBH",
         "Homology_Class": "candidate"},
        {"Gene_ID": "g1", "Reference_ID": "r2", "RBH_Status": "Strict_RBH",
         "Homology_Class": "candidate"},
        {"Gene_ID": "g2", "Reference_ID": "r3", "RBH_Status": "Non_RBH_Family",
         "Homology_Class": "candidate"},
    ])
    _write(root, batch, f2, [])
    _write(root, batch, u2, [
        {"Gene_ID": "g3", "Reference_ID": "r4",
         "RBH_Status": "Non_RBH_NonFamily", "Homology_Class": "candidate"},
    ])
    _save(root, batch, [f1, f2, u1, u2])
    return batch


def test_overview_family_genome_and_copy_number(tmp_path: Path) -> None:
    batch = _fixture(tmp_path)
    stats = report.build_b1_statistics(tmp_path, batch)
    overview = stats.batch_overview
    assert overview["Family_Count"] == 2
    assert overview["Genome_Count"] == 2
    assert overview["Task_Count"] == 4
    assert overview["Success_Count"] == 2
    assert overview["Cached_Count"] == 1
    assert overview["Failed_Count"] == 1
    assert overview["Candidate_Gene_Count"] == 2
    assert overview["Strict_RBH_Gene_Count"] == 1
    assert overview["Non_RBH_Family_Gene_Count"] == 1

    family = stats.family_statistics.set_index("Family_Name")
    assert family.loc["F3H", "Candidate_Gene_Count"] == 2
    assert family.loc["F3H", "Strict_RBH_Gene_Count"] == 1
    assert family.loc["F3H", "Per_Genome_Candidate_Counts"] == "G1=2; G2=0"
    assert family.loc["UGT", "Candidate_Gene_Count"] == 0

    genome = stats.genome_statistics.set_index("Genome_ID")
    assert genome.loc["G1", "Detected_Family_Count"] == 1
    assert genome.loc["G1", "Candidate_Gene_Count"] == 2
    assert genome.loc["G2", "Candidate_Gene_Count"] == 0

    assert stats.copy_number_matrix.loc["F3H", "G1"] == 2
    assert stats.copy_number_matrix.loc["F3H", "G2"] == 0
    assert stats.copy_number_matrix.loc["UGT", "G1"] == ""
    assert stats.copy_number_matrix.loc["UGT", "G2"] == 0


def test_rbh_statistics_and_zero_hit(tmp_path: Path) -> None:
    batch = _fixture(tmp_path)
    stats = report.build_b1_statistics(tmp_path, batch)
    global_table = stats.rbh_global.set_index("RBH_Status")
    assert global_table.loc["Strict_RBH", "Count"] == 2
    assert global_table.loc["Non_RBH_Family", "Count"] == 1
    assert global_table.loc["Non_RBH_NonFamily", "Count"] == 1
    assert global_table["Percentage"].sum() == 100.0
    assert stats.rbh_family_wide.loc["F3H", "Strict_RBH"] == 2
    assert stats.rbh_family_wide.loc["F3H", "Non_RBH_Family"] == 1
    assert stats.copy_number_matrix.loc["F3H", "G2"] == 0
    assert stats.copy_number_matrix.loc["UGT", "G1"] == ""


def test_copy_number_deduplicates_gene_and_keeps_family_separate(tmp_path: Path) -> None:
    batch = _fixture(tmp_path)
    stats = report.build_b1_statistics(tmp_path, batch)
    assert stats.copy_number_matrix.loc["F3H", "G1"] == 2
    rows = stats.copy_number_long.set_index(["Family_Name", "Genome_ID"])
    assert int(rows.loc[("F3H", "G1"), "Candidate_Gene_Count"]) == 2


def test_html_report_is_self_contained_and_deterministic(tmp_path: Path) -> None:
    batch = _fixture(tmp_path)
    first = report.generate_b1_batch_report(tmp_path, batch)
    second = report.generate_b1_batch_report(tmp_path, batch)
    html = Path(first["report_html"]).read_text(encoding="utf-8")
    assert "B1 Batch Report" in html
    assert "data:image/png;base64," in html
    assert html.count("<img") >= 4
    assert "失败" in html or "failed" in html
    assert Path(first["report_html"]).read_bytes() == Path(second["report_html"]).read_bytes()
    for path in first["statistics"].values():
        assert Path(path).is_file()
    family = pd.read_csv(first["statistics"]["family_statistics"],
                         dtype=str, keep_default_na=False)
    assert "Candidate_Gene_Count" in family.columns
    assert family.loc[family["Family_Name"] == "F3H", "Candidate_Gene_Count"].iloc[0] == "2"


def test_missing_results_are_marked(tmp_path: Path) -> None:
    batch = "B1Batch_test"
    task = _task(batch, "F3H", "G1", "success")
    _save(tmp_path, batch, [task])
    stats = report.build_b1_statistics(tmp_path, batch)
    assert stats.batch_overview["Candidate_Gene_Count"] == 0
    assert stats.copy_number_matrix.loc["F3H", "G1"] == ""
    assert stats.rbh_global["Count"].sum() == 0

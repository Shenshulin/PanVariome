"""Phase 6.4：B1 任务式运行接入 Unified Homology Results 的服务层测试。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_history as hist
from panvariome.gui import services_project_b1_results as b1_results
from panvariome.gui import services_project_results as R

from test_project_b1 import _multi_project
from test_project_b1_history import _make_legacy


ANNOT_HEADER = (
    "Species\tGenome_ID\tGene_ID\tProtein_ID\tFamily\tRBH_Status\t"
    "Alignment_Length\tIdentity\tE_value\n"
)


def _make_run(root, run_id, families, genomes, *, statuses=None,
              created_at="2026-08-01T00:00:00+00:00", kind="B1Batch") -> str:
    """造一个任务式运行，并在每个任务目录写真实的 annotated/members/fasta。"""
    payload = b1.build_b1_family_genome_tasks(root, families, genomes, run_id=run_id)
    payload["created_at"] = created_at
    statuses = statuses or {}
    for row in payload["tasks"]:
        fam = row["family_id"]
        gid = row["genome_id"]
        row["status"] = statuses.get((fam, gid), "success")
        row["finished_at"] = created_at
        if row["status"] == "failed":
            row["error"] = "模拟失败"
        task_root = (b1.ProjectPaths(root).run_root(run_id) / "families" / fam / gid)
        results = task_root / "results"
        results.mkdir(parents=True, exist_ok=True)
        refs = task_root / "references" / fam
        refs.mkdir(parents=True, exist_ok=True)
        # 每个 (family, genome) 用独立蛋白 ID，便于验证跨家族并集
        p1 = f"{fam}_{gid}_P1"
        p2 = f"{fam}_{gid}_P2"
        g1 = f"{fam}_{gid}_G1"
        g2 = f"{fam}_{gid}_G2"
        annot = ANNOT_HEADER + (
            f"{gid}\t{gid}\t{g1}\t{p1}\t{fam}\tStrict_RBH\t100\t95.0\t1e-30\n"
            f"{gid}\t{gid}\t{g2}\t{p2}\t{fam}\tNon_RBH_Family\t200\t90.0\t1e-20\n")
        members = ANNOT_HEADER.replace("Alignment_Length\tIdentity\tE_value", "") + (
            f"{gid}\t{gid}\t{g1}\t{p1}\t{fam}\tStrict_RBH\t100\n"
            f"{gid}\t{gid}\t{g2}\t{p2}\t{fam}\tNon_RBH_Family\t200\n")
        (results / "annotated_results.tsv").write_text(annot, encoding="utf-8")
        (refs / "family_members.tsv").write_text(members, encoding="utf-8")
        (refs / "family_members.fasta").write_text(
            f">{p1}\n{'M' * 50}\n>{p2}\n{'K' * 80}\n", encoding="utf-8")
        row["result_dir"] = str(results)
    b1._save_batch(root, run_id, payload)
    if kind == "B1Run":
        b1.write_b1_run_info(root, {
            "schema_version": 1, "kind": "B1Run", "run_id": run_id,
            "status": "completed", "created_at": created_at,
            "completed_at": created_at, "error": None})
    elif kind == "B1Batch":
        b1.write_b1_run_info(root, {
            "schema_version": 1, "kind": "B1Batch", "run_id": run_id,
            "status": "completed", "created_at": created_at,
            "completed_at": created_at, "error": None})
    return run_id


def _rows_by_id(root):
    return {row["run_id"]: row for row in R.unified_runs(root)}


def test_unified_list_includes_task_runs(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Run_20260801-000000-aaaa", ["F3H"], ["G1", "G2"],
                    kind="B1Run")

    row = _rows_by_id(root)[run]

    assert row["method"] == "b1"
    assert row["kind"] == "single"
    assert row["n_genomes"] == 2
    assert row["n_completed"] == 2
    assert row["n_failed"] == 0
    assert row["n_families"] == 1
    assert row["families"] == "F3H"
    assert row["n_hits"] == ""          # 任务式运行选中后才统计
    assert row["n_hits_known"] == 0


def test_legacy_rows_keep_hits(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    legacy = _make_legacy(root, {"G1": "succeeded", "G2": "succeeded"},
                          run_id="Run_20260101-000000-aaaa",
                          created_at="2026-01-01T00:00:00+00:00")

    row = _rows_by_id(root)[legacy]

    assert row["kind"] == "legacy_run"
    assert isinstance(row["n_hits"], int)
    assert row["n_hits_known"] == 2          # 两个 Genome 都有命中数


def test_multi_family_tables_show_every_family(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20260802-000000-bbbb", ["F3H", "UGT"],
                    ["G1", "G2"])

    tables = R.method_result_tables(root, "b1", run)
    family_rows = tables["family_summary"]

    assert {row["Family"] for row in family_rows} == {"F3H", "UGT"}
    assert len(family_rows) == 4                      # 2 Family × 2 Genome
    for row in family_rows:
        assert row["Gene_Count"] == 2
        assert row["Protein_Count"] == 2
        assert row["Candidate_Relationships"] == 2
        assert row["Mean_Alignment_Length"] == 150.0
        assert row["Median_Protein_Length"] == 65.0
        assert row["Min_Protein_Length"] == 50
        assert row["Max_Protein_Length"] == 80
        assert row["Total_AA"] == 130
        assert row["Protein_Status"] == "OK"


def test_hit_details_carry_family_and_protein_length(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20260803-000000-cccc", ["F3H", "UGT"], ["G1"])

    hits = R.method_result_tables(root, "b1", run)["hit_details"]

    assert len(hits) == 4                              # 2 Family × 2 行
    assert {row["Family"] for row in hits} == {"F3H", "UGT"}
    assert all("Protein_Length" in row for row in hits)
    assert {int(row["Protein_Length"]) for row in hits} == {50, 80}


def test_protein_statistics_union_across_families(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Run_20260804-000000-dddd", ["F3H", "UGT"], ["G1"],
                    kind="B1Run")

    stats = R.method_result_tables(root, "b1", run)["protein_statistics"]
    row = next(r for r in stats if r["Genome_ID"] == "G1")

    assert row["Protein_Count"] == 4                  # 两个家族各 2 个不同蛋白
    assert row["Min_Length"] == 50 and row["Max_Length"] == 80
    assert row["Total_AA"] == 260
    assert row["Status"] == "OK"
    # QC 页走同一口径
    qc = b1.compute_final_protein_statistics(root, run)
    assert qc == stats
    lengths = b1.final_protein_lengths_by_genome(root, run)
    assert lengths["G1"] == [50, 80, 50, 80]


def test_failed_tasks_are_excluded(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20260805-000000-eeee", ["F3H"], ["G1", "G2"],
                    statuses={("F3H", "G2"): "failed"})

    tables = R.method_result_tables(root, "b1", run)

    assert [row["Genome_ID"] for row in tables["family_summary"]] == ["G1"]
    assert {row["Genome_ID"] for row in tables["hit_details"]} == {"G1"}


def test_legacy_dispatch_keeps_old_reader(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    legacy = _make_legacy(root, {"G1": "succeeded"},
                          run_id="Run_20260101-000000-aaaa")
    called: list[str] = []

    def fake_tables(root_arg, run_id):
        called.append(run_id)
        return {"hit_details": [], "legacy": True}

    monkeypatch.setattr(b1, "b1_result_tables", fake_tables)
    tables = R.method_result_tables(root, "b1", legacy)

    assert called == [legacy]
    assert tables.get("legacy") is True


def test_export_dispatch_for_task_run(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Run_20260806-000000-ffff", ["F3H"], ["G1"], kind="B1Run")
    seen: dict = {}

    def fake_export(root_arg, run_id, export_dir=None):
        seen.update(run_id=run_id, export_dir=export_dir)
        return {"task_summary": "x.csv"}

    monkeypatch.setattr(b1_results, "export_b1_batch_results", fake_export)
    out = R.export_method_results(root, "b1", run, str(tmp_path / "out"))

    assert out == {"task_summary": "x.csv"}
    assert seen["run_id"] == run


def test_empty_or_missing_run_dir_is_tolerated(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Run_20260807-000000-1111", ["F3H"], ["G1"], kind="B1Run")
    for path in (b1.ProjectPaths(root).run_root(run) / "families").rglob("*"):
        if path.is_file():
            path.unlink()

    tables = R.method_result_tables(root, "b1", run)

    # 任务目录还在但产物被删：如实给 0，而不是伪造结果
    assert len(tables["family_summary"]) == 1
    assert tables["family_summary"][0]["Gene_Count"] == 0
    assert tables["family_summary"][0]["Protein_Status"] != "OK"
    assert tables["hit_details"] == []
    assert tables["protein_statistics"][0]["Status"] != "OK"

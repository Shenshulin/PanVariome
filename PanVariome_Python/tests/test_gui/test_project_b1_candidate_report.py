"""Phase 6.6：一次运行一份「候选基因数量」汇报。"""

from __future__ import annotations

import json

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_report as rep
from panvariome.gui import services_project_b1_results as res

from test_project_b1 import DummyCtx, _multi_project
from test_project_b1_unified_results import _make_run


def _results(root, run_id) -> res.B1BatchResults:
    return res.aggregate_b1_batch(root, run_id)


def test_candidate_counts_per_family_and_genome(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20261205-100000-aaaa", ["F3H", "UGT"], ["G1", "G2"])

    counts = rep.build_b1_candidate_counts(_results(root, run))

    assert list(counts.columns) == list(rep.CANDIDATE_COUNT_COLUMNS)
    assert len(counts) == 4                                  # 2 Family × 2 Genome
    assert (counts["Candidate_Gene_Count"] == 2).all()       # 每个任务 2 个候选基因
    assert set(counts["Family_Name"]) == {"F3H", "UGT"}


def test_failed_task_is_blank_not_zero(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20261205-100100-bbbb", ["F3H"], ["G1", "G2"],
                    statuses={("F3H", "G2"): "failed"})

    counts = rep.build_b1_candidate_counts(_results(root, run))
    rows = {row["Genome_ID"]: row for row in counts.to_dict("records")}

    assert rows["G1"]["Candidate_Gene_Count"] == 2
    assert rows["G2"]["Candidate_Gene_Count"] == ""


def test_family_totals_and_detected_genomes(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20261205-100200-cccc", ["F3H", "UGT"], ["G1", "G2"],
                    statuses={("UGT", "G2"): "failed"})

    totals = rep.build_b1_family_candidate_totals(
        rep.build_b1_candidate_counts(_results(root, run)))
    rows = {row["Family_Name"]: row for row in totals.to_dict("records")}

    assert rows["F3H"]["Candidate_Gene_Count"] == 4
    assert rows["F3H"]["Detected_Genome_Count"] == 2
    assert rows["UGT"]["Candidate_Gene_Count"] == 2
    assert rows["UGT"]["Detected_Genome_Count"] == 1
    assert rows["UGT"]["Genome_Count"] == 2


def test_generate_report_only_contains_counts(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_run(root, "B1Batch_20261205-100300-dddd", ["F3H", "UGT"], ["G1"])

    info = rep.generate_b1_candidate_report(root, run)

    assert info["ok"] is True
    assert info["candidate_gene_count"] == 4
    html_path = b1.Path(info["report_html"])
    assert html_path.is_file() and html_path.name == "b1_candidate_report.html"
    assert b1.Path(info["tables"]["counts"]).is_file()
    assert b1.Path(info["tables"]["totals"]).is_file()
    text = html_path.read_text(encoding="utf-8")
    assert "Family: F3H" in text and "Family: UGT" in text
    assert "候选基因合计" in text
    # 只汇报数量：不含旧的统计/矩阵/图表章节
    for forbidden in ("RBH Classification", "Candidate Copy Number",
                      "Presence Matrix", "Charts"):
        assert forbidden not in text
    tsv = pd.read_csv(info["tables"]["counts"], sep="\t")
    assert tsv["Candidate_Gene_Count"].tolist() == [2, 2]


def test_batch_entry_generates_report(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    from test_project_b1_run_report import _install
    _install(monkeypatch)

    result = b1.run_b1_family_genome_batch(
        DummyCtx(), root, ["F3H"], ["G1"], force=True)

    assert result["ok"] is True
    assert result["report"]["ok"] is True
    assert b1.Path(result["report"]["report_html"]).is_file()
    assert str(result["report"]["report_html"]).endswith("b1_candidate_report.html")


def test_batch_entry_skips_report_when_all_failed(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)

    def boom(project, **kwargs):
        raise PanVariomeError("mock engine down")

    monkeypatch.setattr(b1, "run_family_project", boom)
    result = b1.run_b1_family_genome_batch(
        DummyCtx(), root, ["F3H"], ["G1"], force=True)

    assert result["ok"] is False
    assert result["report"]["ok"] is False
    assert result["report"]["status"] == "skipped"
    assert not b1.Path(result["run_id"] and
                       (b1.ProjectPaths(root).run_root(result["run_id"])
                        / "reports" / "b1_candidate_report.html")).is_file()

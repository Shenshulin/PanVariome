"""Phase 6.7：运行结果输出目录（候选基因 / 筛选过程 / 数量表）。"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b1_outputs as out
from panvariome.gui import services_project_b1_report as rep

from test_project_b1 import DummyCtx, _multi_project
from test_project_b1_run_report import _install


FORWARD_HEADER = "Species\tGenome_ID\tGene_ID\tProtein_ID\tFamily\tRBH_Status\tAlignment_Length\n"


def _make_artifacts(root, run_id: str, *, family: str = "F3H",
                    genome: str = "G1", status: str = "success") -> str:
    payload = b1.build_b1_family_genome_tasks(root, [family], [genome],
                                              run_id=run_id)
    payload["created_at"] = "2026-12-05T10:00:00+00:00"
    task_root = b1.ProjectPaths(root).run_root(run_id) / "families" / family / genome
    results = task_root / "results"
    refs = task_root / "references" / family
    (refs / "work" / "blast").mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)

    (results / "sequence_hits.tsv").write_text(
        FORWARD_HEADER
        + f"{genome}\t{genome}\tg1\tp1\t{family}\tStrict_RBH\t100\n"
        + f"{genome}\t{genome}\tg2\tp2\t{family}\tNon_RBH_NonFamily\t90\n",
        encoding="utf-8")
    (refs / "family_members.tsv").write_text(
        FORWARD_HEADER
        + f"{genome}\t{genome}\tg1\tp1\t{family}\tStrict_RBH\t100\n"
        + f"{genome}\t{genome}\tg2\tp2\t{family}\tNon_RBH_NonFamily\t90\n"
        + f"{genome}\t{genome}\tg3\tp3\t{family}\tNon_RBH_Family\t80\n",
        encoding="utf-8")
    (refs / "family_members.fasta").write_text(
        ">p1\n" + "M" * 50 + "\n>p2\n" + "K" * 60 + "\n>p3\n" + "R" * 70 + "\n",
        encoding="utf-8")
    (refs / "work" / "blast" / f"{genome}.reverse.tsv").write_text(
        "p1\tAT1G51680\t90.0\t50\t50\t50\t100\t1e-30\t200\n"
        "p2\tAT2G37040\t80.0\t60\t60\t60\t100\t1e-20\t150\n",
        encoding="utf-8")

    for row in payload["tasks"]:
        row["status"] = status
        row["result_dir"] = str(results)
        row["finished_at"] = "2026-12-05T10:01:00+00:00"
        if status == "failed":
            row["error"] = "模拟失败"
    b1._save_batch(root, run_id, payload)
    return run_id


def _counts(root, run_id, out_dir) -> dict[str, dict]:
    info = out.export_b1_run_outputs(root, run_id, out_dir)
    frame = pd.read_csv(info["counts_path"], sep="\t", keep_default_na=False)
    return info, {row["Genome"]: row for row in frame.to_dict("records")}


def test_output_layout_and_candidate_fasta(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-200000-aaaa")
    target = tmp_path / "deliver"

    info, rows = _counts(root, run, target)

    base = Path(info["output_dir"])
    assert base == (target / run).resolve()
    assert (base / "candidate_genes" / "F3H" / "F3H_G1.fa").is_file()
    assert (base / "screening_process" / "F3H" / "G1.forward.tsv").is_file()
    assert (base / "screening_process" / "F3H" / "G1.reverse.tsv").is_file()
    assert (base / "screening_process" / "F3H" / "G1.candidates.tsv").is_file()
    assert (base / "candidate_counts.tsv").is_file()

    fasta = (base / "candidate_genes" / "F3H" / "F3H_G1.fa").read_text(
        encoding="utf-8")
    assert fasta.count(">") == 2                      # 只有 2 条候选（p1/p3）
    assert ">p1" in fasta and ">p3" in fasta and ">p2" not in fasta


def test_counts_rows_and_unique(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-200100-bbbb")

    _info, rows = _counts(root, run, tmp_path / "deliver")
    row = rows["G1"]

    assert int(row["Forward_Entries"]) == 2
    assert int(row["Forward_Unique_Genes"]) == 2
    assert int(row["Reverse_Entries"]) == 2
    assert int(row["Reverse_Unique_Targets"]) == 2
    assert int(row["Final_Candidate_Entries"]) == 2   # Strict_RBH + Non_RBH_Family
    assert int(row["Final_Candidate_Genes"]) == 2


def test_reverse_table_gets_header(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-200200-cccc")
    info = out.export_b1_run_outputs(root, run, tmp_path / "deliver")

    reverse = (Path(info["output_dir"]) / "screening_process" / "F3H"
               / "G1.reverse.tsv").read_text(encoding="utf-8").splitlines()
    assert reverse[0].split("\t")[:3] == ["qseqid", "sseqid", "pident"]
    assert len(reverse) == 3


def test_failed_task_has_no_files_and_dash_counts(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261205-200300-dddd", status="failed")

    _info, rows = _counts(root, run, tmp_path / "deliver")
    row = rows["G1"]

    assert row["Forward_Entries"] == "-"
    assert row["Final_Candidate_Genes"] == "-"
    base = tmp_path / "deliver" / run
    assert not (base / "candidate_genes").exists()
    assert not (base / "screening_process").exists()


def test_multi_family_directories_are_separate(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    first = _make_artifacts(root, "B1Batch_20261205-200400-eeee", family="F3H")
    second = _make_artifacts(root, "B1Batch_20261205-200401-ffff", family="UGT")

    out.export_b1_run_outputs(root, first, tmp_path / "deliver")
    info2 = out.export_b1_run_outputs(root, second, tmp_path / "deliver")

    base = Path(info2["output_dir"])
    assert (base / "candidate_genes" / "UGT").is_dir()
    assert not (base / "candidate_genes" / "F3H").exists()


def test_output_dir_settings_roundtrip(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)

    assert out.load_b1_output_dir(root) == ""
    assert out.resolve_b1_output_root(root) == (root / out.DEFAULT_OUTPUT_DIRNAME)

    saved = out.save_b1_output_dir(root, tmp_path / "custom_out")
    assert saved == str(tmp_path / "custom_out")
    assert out.load_b1_output_dir(root) == saved
    assert out.resolve_b1_output_root(root) == (tmp_path / "custom_out").resolve()

    out.save_b1_output_dir(root, "")
    assert out.load_b1_output_dir(root) == ""
    assert json.loads((root / out.SETTINGS_FILE).read_text(encoding="utf-8")) == {
        "output_dir": ""}


def test_batch_entry_exports_outputs(tmp_path, monkeypatch):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_family_genome_batch(
        DummyCtx(), root, ["F3H"], ["G1"], force=True)

    assert result["ok"] is True
    outputs = result["outputs"]
    assert outputs["ok"] is True
    assert Path(outputs["output_dir"]).is_dir()
    assert (Path(outputs["output_dir"]) / "candidate_counts.tsv").is_file()
    last = out.load_b1_last_run(root)
    assert last["run_id"] == result["run_id"]
    assert last["output_dir"] == outputs["output_dir"]
    last = out.load_b1_last_run(root)
    assert last["run_id"] == result["run_id"]
    assert last["output_dir"] == outputs["output_dir"]
    assert any(row["Genome"] == "G1" for row in outputs["counts"])
    row = next(row for row in outputs["counts"] if row["Genome"] == "G1")
    assert isinstance(row["Forward_Entries"], int)          # 该任务产物齐全
    assert row["Final_Candidate_Genes"] == "-"              # 假引擎没有成员表


def test_task_only_run_is_listed_and_usable(tmp_path):
    """没有导出目录的 B1 任务式运行也要能选，并能从任务结果读家族/长度。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run = _make_artifacts(root, "B1Batch_20261206-200500-ffff")

    rows = out.list_b1_output_runs(root)
    assert [row["run_id"] for row in rows] == [run]
    assert rows[0]["has_output"] is False

    assert out.list_b1_run_families(root, run) == ["F3H"]
    lengths = out.family_candidate_lengths(root, run, "F3H")
    assert set(lengths) == {"G1"}
    assert sorted(lengths["G1"].values()) == [50, 70]

    filtered = out.filter_b1_family_candidates(root, run, "F3H", 100, 1000)
    assert "filtered_candidates" in filtered["out_dir"]
    assert (root / "runs" / run / "filtered_candidates" / "F3H" / "F3H_G1.fa").is_file()
    assert out.list_b1_output_runs(root)[0]["has_output"] is True


def test_b1_run_reference_counts_sources_fallbacks_and_controller(tmp_path):
    """B1 参考序列数按 family_report.json → family_summary.tsv → snapshot 取值。"""
    from panvariome.gui.controllers import ProjectController

    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_id = "B1Batch_20261207-120000-rrrr"
    base = b1.b1_batch_path(root, run_id).parent
    tasks = []
    for fam in ("4CL", "UGT", "F3H"):
        result_dir = base / "families" / fam / "G1" / "results"
        result_dir.mkdir(parents=True, exist_ok=True)
        tasks.append({"family_name": fam, "result_dir": str(result_dir),
                      "status": "success"})
    ref_4cl = base / "families" / "4CL" / "G1" / "references" / "4CL"
    ref_4cl.mkdir(parents=True, exist_ok=True)
    (ref_4cl / "family_report.json").write_text(
        json.dumps({"inputs": {"reference": {"n_sequences": 7}}}),
        encoding="utf-8")
    (base / "families" / "UGT" / "G1" / "results" / "family_summary.tsv").write_text(
        "Genome\tReference_Protein_Count\tFinal_Candidate_Genes\n"
        "G1\t11\t3\n", encoding="utf-8")
    b1._save_batch(root, run_id, {
        "schema_version": 1,
        "tasks": tasks,
        "params_snapshot": {"families": [{"family_name": "F3H", "n_records": 13}]},
    })

    assert out.b1_run_reference_counts(root, run_id) == {
        "4CL": 7, "UGT": 11, "F3H": 13}
    controller = ProjectController(root)
    assert controller.family_qc_reference_counts("b1", run_id) == {
        "4CL": 7, "UGT": 11, "F3H": 13}
    assert controller.family_qc_reference_counts("b2", run_id) == {}
    assert controller.family_qc_reference_counts("integrated", run_id) == {}

    # 损坏的 family_report.json 不应抛异常，其余来源仍可读
    (ref_4cl / "family_report.json").write_text("{broken", encoding="utf-8")
    tolerant = out.b1_run_reference_counts(root, run_id)
    assert tolerant["UGT"] == 11 and tolerant["F3H"] == 13
    assert out.b1_run_reference_counts(root, "NO_SUCH_RUN") == {}

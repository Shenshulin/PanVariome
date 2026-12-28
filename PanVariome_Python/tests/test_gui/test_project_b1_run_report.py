"""Phase 5.2C：B1Run 运行级 project_summary 测试。

全部在临时项目里用替身模拟任务结果，不触发真实 DIAMOND；真实口径对照见
Phase 5.2C 报告中的实测说明。
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project_b1 as b1

from test_project_b1 import DummyCtx, _multi_project

REPORT_FILES = {
    "family_presence_matrix.tsv",
    "family_gene_matrix.tsv",
    "strict_rbh_presence_matrix.tsv",
    "candidate_presence_matrix.tsv",
    "genome_statistics.tsv",
    "project_family_report.json",
    "project_family_report.html",
}


def _rows(gid: str, family: str, n: int = 2) -> str:
    header = ("Species\tGenome_ID\tGene_ID\tProtein_ID\tTarget_ID\tReference_ID\t"
              "Forward_Reference_ID\tFamily\tRBH_Status\tIdentity\tE_value\t"
              "Bit_Score\tHomology_Class\tReference_Rank\n")
    body = "".join(
        f"{gid}\t{gid}\t{gid}_g{i}\t{gid}_p{i}\t{gid}_p{i}\tref{i}\tref{i}\t"
        f"{family}\tStrict_RBH\t95.0\t1e-30\t500.0\tcandidate\t{i + 1}\n"
        for i in range(n))
    return header + body


def _install(monkeypatch, *, fail=(), empty=()):
    """写 8 个任务结果文件；`fail` 里的 Genome 抛错，`empty` 里只写表头。"""

    def fake(project, **kwargs):
        gid = kwargs["genome_ids"][0]
        family = kwargs["reference_dataset"].labels[0]
        run_id = kwargs["run_id"]
        paths = kwargs["project_paths"]
        results = paths.run_genome_results(run_id, gid)
        results.mkdir(parents=True, exist_ok=True)
        if (family, gid) in fail:
            raise PanVariomeError("模拟单任务失败")
        annot = "" if gid in empty else _rows(gid, family)
        if gid in empty:
            annot = ("Species\tGenome_ID\tGene_ID\tProtein_ID\tFamily\t"
                     "RBH_Status\n")
        meta = {
            "genome_id": gid, "run_id": run_id, "method": "sequence",
            "prepared_proteins": str(
                b1.ProjectPaths(project.root).genome_prepared(gid) / "proteins.fasta"),
            "results": [{"family": family, "ref": "ref.fa", "n_members": 2,
                         "files": {}, "report": {"per_species": [
                             {"species": gid, "n_first_round_hits": 2,
                              "n_first_round_genes": 2, "n_reverse_kept_genes": 2,
                              "n_unique_remaining_genes": 2,
                              "n_reverse_removed_genes": 0,
                              "n_final_members": 2}]}}],
            "status": "ok",
        }
        payloads = {
            "sequence_hits.tsv": annot,
            "annotated_results.tsv": annot,
            "family_summary.tsv": "Family\tValue\nfam\t1\n",
            "run_metadata.json": json.dumps(meta, ensure_ascii=False),
            # 任务级 project_summary 是引擎的独立产物，这里只放一个标记文件
            "family_members.tsv": "Gene_ID\nx\n",
            "family_members.fasta": ">x\nMKAVLGGHHI\n",
            "family_report.json": "{}",
            "family_report.html": "<html></html>",
        }
        for name, text in payloads.items():
            (results / name).write_text(text, encoding="utf-8")
        return SimpleNamespace(ok=True, run_id=run_id, errors={},
                               per_genome={gid: [{"Family": family}]},
                               reference_ids=[family], report_paths={},
                               to_dict=lambda: {})

    monkeypatch.setattr(b1, "run_family_project", fake)


def _summary_dir(root, run_id):
    return b1.ProjectPaths(root).run_root(run_id) / b1.B1_RUN_SUMMARY_DIR


def _info(root, run_id):
    return json.loads((b1.ProjectPaths(root).run_root(run_id) / "run_info.json")
                      .read_text(encoding="utf-8"))


def _matrix_columns(path):
    header = path.read_text(encoding="utf-8").splitlines()[0]
    return header.split("\t")


def test_successful_run_generates_seven_files(tmp_path, monkeypatch):
    """A：两个成功 Genome → 7 个报告文件齐全。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    out = _summary_dir(root, result["run_id"])

    assert result["report"]["ok"] is True
    assert result["report"]["file_count"] == 7
    assert {p.name for p in out.iterdir()} == REPORT_FILES
    report = json.loads((out / "project_family_report.json").read_text(encoding="utf-8"))
    assert report["schema"] == "panhomo-family-report/1-sequence"
    assert report["run"]["run_id"] == result["run_id"]
    assert set(report["genomes"]) == {"G1", "G2"}
    assert report["genomes"]["G1"]["status"] == "succeeded"
    assert report["reference_manifest"]["references"]


def test_cached_run_still_generates_report(tmp_path, monkeypatch):
    """B：缓存命中的任务也能生成报告（结果由缓存恢复）。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    second = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    assert second["summary"]["cached"] == 2
    assert second["report"]["ok"] is True
    out = _summary_dir(root, second["run_id"])
    assert {p.name for p in out.iterdir()} == REPORT_FILES


def test_empty_members_still_in_matrix(tmp_path, monkeypatch):
    """C：成功但无成员 → 仍进矩阵（该 Genome 列为空），不报错。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch, empty=("G2",))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    out = _summary_dir(root, result["run_id"])
    assert result["report"]["ok"] is True
    assert "G2" in _matrix_columns(out / "strict_rbh_presence_matrix.tsv")
    stats = (out / "genome_statistics.tsv").read_text(encoding="utf-8")
    assert "G2" in stats


def test_partial_failure_only_uses_valid_results(tmp_path, monkeypatch):
    """D：部分失败 → 仅纳入有效结果，失败 Genome 保留状态不伪造数据。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch, fail=(("F3H", "G2"),))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    out = _summary_dir(root, result["run_id"])
    report = json.loads((out / "project_family_report.json").read_text(encoding="utf-8"))

    assert result["summary"]["failed"] == 1
    assert result["report"]["ok"] is True
    assert report["genomes"]["G1"]["status"] == "succeeded"
    assert report["genomes"]["G2"]["status"] == "failed"
    assert "模拟单任务失败" in report["genomes"]["G2"]["error_message"]
    # 失败 Genome 不产生命中行
    hits = (out / "project_family_report.json").read_text(encoding="utf-8")
    assert "G2_g0" not in hits


def test_all_failed_skips_report(tmp_path, monkeypatch):
    """E：全部失败 → 不生成报告，也不伪造空报告。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch, fail=(("F3H", "G1"), ("F3H", "G2")))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    assert result["summary"]["failed"] == 2
    assert result["report"]["ok"] is False
    assert result["report"]["status"] == "skipped"
    assert not _summary_dir(root, result["run_id"]).exists()
    info = _info(root, result["run_id"])
    assert info["report"]["status"] == "skipped"
    assert info["status"] == "completed_with_errors"


def test_report_failure_does_not_touch_tasks(tmp_path, monkeypatch):
    """F：报告生成失败 → 任务仍 success，错误只记录在 report/run_info。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)
    import panvariome.homology.reporting.family_report as fr

    def boom(*args, **kwargs):
        raise RuntimeError("模拟绘图失败")

    monkeypatch.setattr(fr, "write_sequence_report", boom)
    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])

    assert result["summary"]["success"] == 2
    assert result["report"]["ok"] is False
    assert "模拟绘图失败" in result["report"]["error"]
    assert not _summary_dir(root, result["run_id"]).exists()
    rows = json.loads(b1.b1_batch_path(root, result["run_id"]).read_text(encoding="utf-8"))
    assert all(row["status"] == "success" for row in rows["tasks"])
    info = _info(root, result["run_id"])
    assert info["report"]["status"] == "failed"
    assert info["status"] == "completed"


def test_report_only_contains_current_run(tmp_path, monkeypatch):
    """G：报告只包含本次 B1Run 的 Family 与 Genome。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    first = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"])
    b1.run_b1_single_family(DummyCtx(), root, "UGT", ["G2"])

    out = _summary_dir(root, first["run_id"])
    text = "".join(p.read_text(encoding="utf-8") for p in out.iterdir())
    assert "F3H" in text
    assert "UGT" not in text
    assert "G1" in text
    assert "G2" not in text


def test_summary_path_is_run_level(tmp_path, monkeypatch):
    """H：报告写在 B1Run 根目录，不在任何任务目录下。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    run_root = b1.ProjectPaths(root).run_root(result["run_id"])
    out = run_root / b1.B1_RUN_SUMMARY_DIR

    assert out.parent == run_root
    assert "families" not in out.parts
    for row in result["tasks"]:
        assert b1.Path(row["result_dir"]).parent.parent.parent != out
        assert b1.Path(row["result_dir"]).name == "results"


def test_task_level_results_untouched(tmp_path, monkeypatch):
    """补充：运行级汇总不覆盖任务目录里的结果与任务级 project_summary。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    for row in result["tasks"]:
        results = b1.Path(row["result_dir"])
        assert (results / "annotated_results.tsv").is_file()
        assert (results / "sequence_hits.tsv").is_file()
        assert (results / "family_summary.tsv").is_file()


def test_legacy_run_and_batch_untouched(tmp_path, monkeypatch):
    """I：不产生 Run_*，旧历史读取不变，B1Batch 路径仍走 reports/。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)
    history_before = len(b1.b1_history(root))

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1"])

    run_root = b1.ProjectPaths(root).run_root(result["run_id"])
    assert run_root.name.startswith("B1Run_")
    assert not list(b1.Path(root, "runs").glob("Run_*"))
    assert len(b1.b1_history(root)) == history_before
    batch = b1.run_b1_family_genome_batch(DummyCtx(), root, ["F3H"], ["G1"])
    assert b1.ProjectPaths(root).run_root(batch["run_id"]).name.startswith("B1Batch_")


def test_run_info_report_status_matches_files(tmp_path, monkeypatch):
    """J：run_info 的报告状态与实际文件一致。"""
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    _install(monkeypatch)

    result = b1.run_b1_single_family(DummyCtx(), root, "F3H", ["G1", "G2"])
    info = _info(root, result["run_id"])
    out = _summary_dir(root, result["run_id"])

    assert info["report"]["status"] == "generated"
    assert info["report"]["file_count"] == 7
    assert info["report"]["path"] == str(out)
    assert len(list(out.iterdir())) == info["report"]["file_count"]
    assert info["status"] == "completed"
    assert info["summary"]["success"] == 2

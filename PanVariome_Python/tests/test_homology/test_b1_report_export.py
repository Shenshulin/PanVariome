"""Phase 4.4：项目级 B1 HTML 报告与结果导出测试。

只验证读取/组织/展示已有结果：统计口径复用 Phase 4.1/4.2，HTML 与 JSON 一致，
导出文件逐值一致且不伪造缺失文件。
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from panvariome.homology.core.models import STATUS_FAILED, STATUS_SUCCEEDED
from panvariome.homology.reporting import family_report as fr
from panvariome.gui import services_project_b1 as b1svc


def _gr(status: str, error: str = "") -> SimpleNamespace:
    return SimpleNamespace(status=status, current_stage="stage5", error_message=error)


def _run() -> SimpleNamespace:
    return SimpleNamespace(
        run_id="RUN44", status="partial", analysis_mode="family",
        created_at="2026-11-28T00:00:00", completed_at="2026-11-28T00:01:00",
        config_snapshot={
            "reference_proteome": "/ref/proteome.fa",
            "reference_proteome_label": "Demo species",
        },
        reference_dataset=SimpleNamespace(
            to_dict=lambda: {"kind": "family_sequence",
                             "labels": ["Demo species"], "files": ["/ref/family.fa"]}),
        genome_runs={"G1": _gr(STATUS_SUCCEEDED), "G2": _gr(STATUS_FAILED, "模拟失败")},
    )


def _project() -> SimpleNamespace:
    return SimpleNamespace(project_id="P44", project_name="Phase44", n_genomes=2)


def _row(status: str, gene: str, target: str, family: str = "F1",
         ref: str = "ref1") -> dict:
    return {
        "Species": "G1", "Genome_ID": "G1", "Family": family,
        "Forward_Reference_ID": ref, "Reference_ID": ref, "Target_ID": target,
        "Protein_ID": target, "Gene_ID": gene, "RBH_Status": status,
        "Identity": "80", "Query_Coverage": "90", "E_value": "1e-10",
        "Reverse_Best_Hit": ref, "Reverse_Identity": "85",
        "Reverse_Query_Coverage": "88", "Reverse_E_value": "1e-12",
        "Reverse_Quality_Passed": "yes", "Homology_Class": "candidate",
    }


ROWS_G1 = [
    _row("Strict_RBH", "g1", "p1"),
    _row("Strict_RBH", "g1", "p1"),  # 完全重复关系，统计去重
    _row("Non_RBH_Family", "g2", "p2"),
    _row("Non_RBH_NonFamily", "g3", "p3"),
    _row("Reverse_Unresolved", "g4", "p4"),
    _row("Reverse_Low_Quality", "g5", "p5"),
    _row("Forward_Only", "", "p6"),  # 缺失 Gene_ID
]


def _write_report(tmp_path: Path, candidate_statuses=None) -> dict:
    run = _run()
    per_genome = {"G1": pd.DataFrame(ROWS_G1), "G2": pd.DataFrame()}
    meta = {"G1": {"n_proteins": "100"}, "G2": {"n_proteins": "80"}}
    manifest = {
        "references": [{"family": "F1", "n_records": "2"}],
    }
    kwargs = {}
    if candidate_statuses is not None:
        kwargs["candidate_statuses"] = candidate_statuses
    paths = fr.write_sequence_report(
        _project(), run, out_dir=tmp_path, per_genome=per_genome,
        genome_ids=["G1", "G2"], genome_meta=meta,
        reference_manifest=manifest, input_checks={},
        per_result={"G1": [{"family": "F1", "report": {}}]},
        **kwargs,
    )
    return {k: Path(v) for k, v in paths.items()}


# -- HTML 报告 ------------------------------------------------------------
def test_html_success_genome_statistics(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    assert "Run ID" in html and "RUN44" in html
    assert "G1" in html and "G2" in html
    assert "Relationship" in html and "Protein" in html and "Gene" in html
    assert "Strict RBH 关系数" in html
    assert "Strict RBH 唯一基因数" in html
    assert "Family Candidate 唯一基因数" in html


def test_html_strict_relationship_deduplicated(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    # 两条完全重复的 Strict_RBH 关系只应算一条
    assert "Strict RBH 关系数</td><td>Relationship</td><td>1</td>" in html


def test_html_failed_genome_not_zero(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    assert "Not available（失败/未运行/无可用结果，不按 0 展示）" in html
    assert "模拟失败" not in html or "Not available" in html


def test_html_rbh_categories_and_candidate(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    for label in ("Strict RBH", "Non-RBH Family", "Non-RBH NonFamily",
                  "Reverse Unresolved", "Reverse Low Quality", "Forward Only",
                  "Family Candidate"):
        assert label in html


def test_html_family_candidate_excludes_other_statuses(tmp_path):
    paths = _write_report(tmp_path)
    report = json.loads(paths["report_json"].read_text(encoding="utf-8"))
    cat = report["b1_statistics"]["categories"]["Family Candidate"]
    assert cat["rbh_statuses"] == ["Non_RBH_Family", "Strict_RBH"]
    assert cat["relationship_count"] == 2  # 1 Strict + 1 Non_RBH_Family
    assert cat["unique_gene_count"] == 2


def test_strict_only_core_report_candidate_matrix_and_categories(tmp_path):
    paths = _write_report(tmp_path, candidate_statuses=frozenset({"Strict_RBH"}))
    report = json.loads(paths["report_json"].read_text(encoding="utf-8"))
    cat = report["b1_statistics"]["categories"]["Family Candidate"]
    assert cat["rbh_statuses"] == ["Strict_RBH"]
    assert cat["relationship_count"] == 1
    assert cat["unique_gene_count"] == 1

    strict = pd.read_csv(paths["strict_presence"], sep="\t", dtype=str,
                         keep_default_na=False)
    candidate = pd.read_csv(paths["candidate_presence"], sep="\t", dtype=str,
                            keep_default_na=False)
    pd.testing.assert_frame_equal(strict, candidate)
    html = paths["report_html"].read_text(encoding="utf-8")
    assert "Family Candidate = RBH_Status == Strict_RBH" in html


def test_html_gene_id_missing_not_counted(tmp_path):
    paths = _write_report(tmp_path)
    report = json.loads(paths["report_json"].read_text(encoding="utf-8"))
    stats = report["b1_statistics"]["genomes"]["G1"]["counts"]
    assert stats["Forward_Unique_Gene_Count"] == 5  # p6 无 Gene_ID
    assert stats["Unmapped_Protein_Count"] == 1


def test_html_matrix_links_and_semantics(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    assert "strict_rbh_presence_matrix.tsv" in html
    assert "candidate_presence_matrix.tsv" in html
    assert "0 = 该 Genome 已成功分析但未检出" in html
    assert "空字符串" in html


def test_html_matrix_checks_displayed(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    assert "Matrix Checks" in html
    assert "Strict RBH Gene Set" in html


def test_html_hit_details_columns(tmp_path):
    paths = _write_report(tmp_path)
    html = paths["report_html"].read_text(encoding="utf-8")
    for col in ("Forward_Reference_ID", "Target_ID", "Gene_ID", "RBH_Status",
                "Reverse_Best_Hit", "Homology_Class"):
        assert col in html


def test_html_json_consistency(tmp_path):
    paths = _write_report(tmp_path)
    report = json.loads(paths["report_json"].read_text(encoding="utf-8"))
    html = paths["report_html"].read_text(encoding="utf-8")
    strict_genes = report["b1_statistics"]["genomes"]["G1"]["counts"]["Strict_RBH_Unique_Gene_Count"]
    candidate_genes = report["b1_statistics"]["genomes"]["G1"]["counts"]["Family_Candidate_Unique_Gene_Count"]
    assert f"<td>{strict_genes}</td>" in html
    assert f"<td>{candidate_genes}</td>" in html


# -- Export Results -------------------------------------------------------
def _export_project(tmp_path: Path):
    """构造最小项目供导出服务读取真实产物。"""
    from panvariome.homology.core.models import (
        GenomeCollection, GenomeInput, MultiGenomeProject, ReferenceDataset,
    )
    from panvariome.homology.core.store import ProjectPaths

    root = tmp_path / "proj"
    paths = ProjectPaths(root)
    collection = GenomeCollection()
    for gid in ("G1", "G2"):
        gff = root / "inputs" / f"{gid}.gff3"
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text("##gff-version 3\n", encoding="utf-8")
        pep = root / "inputs" / f"{gid}.fasta"
        pep.write_text(f">p{gid}\nMKMK\n", encoding="utf-8")
        collection.add(GenomeInput(genome_id=gid, gff3=gff, protein_fasta=pep,
                                   species=gid, subgenome="A"))
    project = MultiGenomeProject(project_id="P44", project_name="Export",
                                 genome_collection=collection, root=root)
    paths.create_skeleton(project)
    run = project.new_run(run_id="RUN44", analysis_mode="family",
                          reference=ReferenceDataset(kind="family_sequence"))
    run.config_snapshot["method"] = "sequence"
    run.config_snapshot["reference_proteome"] = "/ref/proteome.fa"
    paths.create_run_skeleton(project, "RUN44")
    for gid in ("G1", "G2"):
        results = paths.run_genome_results("RUN44", gid)
        results.mkdir(parents=True, exist_ok=True)
        rows = ROWS_G1 if gid == "G1" else []
        columns = list(ROWS_G1[0]) if ROWS_G1 else []
        pd.DataFrame(rows, columns=columns).to_csv(
            results / "sequence_hits.tsv", sep="\t", index=False)
        refdir = results / "references" / "F1"
        refdir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows, columns=columns).to_csv(
            refdir / "family_members.tsv", sep="\t", index=False)
        pd.DataFrame([{"Family": "F1", "N_Members": 1}]).to_csv(
            refdir / "family_summary.tsv", sep="\t", index=False)
        run.genome_runs[gid].mark(
            STATUS_SUCCEEDED if gid == "G1" else STATUS_FAILED, stage="stage5")
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, "RUN44")
    summary = paths.project_summary("RUN44")
    report_paths = _write_report(summary)
    return root, paths, report_paths


def test_export_all_core_files(tmp_path):
    root, _paths, _rp = _export_project(tmp_path)
    out = tmp_path / "export"
    payload = b1svc.export_b1_results(root, "RUN44", out)
    assert payload["ok"]
    names = {Path(p).name for p in payload["copied_files"].values()}
    for expected in (
        "b1_hit_details.tsv", "b1_presence_matrix.tsv", "b1_gene_matrix.tsv",
        "b1_genome_statistics.tsv", "strict_rbh_presence_matrix.tsv",
        "candidate_presence_matrix.tsv", "project_family_report.json",
        "family_summary.tsv", "sequence_hits.tsv", "family_members.tsv",
        "b1_protein_statistics.tsv", "README.txt",
    ):
        assert expected in names, expected


def test_export_matrices_byte_identical(tmp_path):
    root, paths, report_paths = _export_project(tmp_path)
    out = tmp_path / "export"
    b1svc.export_b1_results(root, "RUN44", out)
    for name in ("strict_rbh_presence_matrix.tsv", "candidate_presence_matrix.tsv"):
        assert (out / name).read_bytes() == (paths.project_summary("RUN44") / name).read_bytes()


def test_export_json_byte_identical(tmp_path):
    root, paths, _rp = _export_project(tmp_path)
    out = tmp_path / "export"
    b1svc.export_b1_results(root, "RUN44", out)
    src = paths.project_summary("RUN44") / "project_family_report.json"
    assert (out / "project_family_report.json").read_bytes() == src.read_bytes()


def test_export_readme_content(tmp_path):
    root, _paths, _rp = _export_project(tmp_path)
    out = tmp_path / "export"
    b1svc.export_b1_results(root, "RUN44", out)
    readme = (out / "README.txt").read_text(encoding="utf-8")
    for text in ("Run ID", "Reference Species", "Reference Proteome", "Family Reference",
                 "Relationship", "Protein", "Gene", "Strict RBH", "Family Candidate",
                 "0 =", "1 =", "空", "Gene_ID", "Matrix checks",
                 "family_presence_matrix.tsv", "family_gene_matrix.tsv"):
        assert text in readme, text


def test_export_does_not_fake_matrix_metadata(tmp_path):
    root, _paths, _rp = _export_project(tmp_path)
    out = tmp_path / "export"
    payload = b1svc.export_b1_results(root, "RUN44", out)
    assert not (out / "matrix_metadata.json").exists()
    assert "matrix_metadata.json" in payload["missing_files"]


def test_export_preserves_old_matrix_semantics(tmp_path):
    root, _paths, _rp = _export_project(tmp_path)
    out = tmp_path / "export"
    b1svc.export_b1_results(root, "RUN44", out)
    presence = pd.read_csv(out / "b1_presence_matrix.tsv", sep="\t")
    gene = pd.read_csv(out / "b1_gene_matrix.tsv", sep="\t")
    assert "Family" in presence.columns and "G1" in presence.columns
    # 旧 family_gene_matrix.tsv 是 Reference_ID × Genome 的长表，不是目标基因矩阵
    assert "Reference_ID" in gene.columns and "Genome_ID" in gene.columns
    assert "Gene_ID" not in gene.columns
    assert "Family" in gene.columns

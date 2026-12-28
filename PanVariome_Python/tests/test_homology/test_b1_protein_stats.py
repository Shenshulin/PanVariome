"""Phase Final：B1 最终蛋白统计（数量 / 长度）测试。

统计只读取最终导出的 <Genome_ID>.b1_proteins.fasta，
不使用 candidates.fasta、不从 sequence_hits.tsv 推算、不按 RBH_Status 筛选。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from panvariome.gui import services_project_b1 as b1svc


def _project_with_runs(root: Path, gids: tuple[str, ...] = ("G1", "G2", "G3")) -> Path:
    from panvariome.homology.core.models import (
        GenomeCollection, GenomeInput, MultiGenomeProject, ReferenceDataset,
    )
    from panvariome.homology.core.store import ProjectPaths

    paths = ProjectPaths(root)
    collection = GenomeCollection()
    for gid in gids:
        gff = root / "inputs" / f"{gid}.gff3"
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text("##gff-version 3\n", encoding="utf-8")
        pep = root / "inputs" / f"{gid}.fasta"
        pep.write_text(f">p{gid}\nMKMK\n", encoding="utf-8")
        collection.add(GenomeInput(genome_id=gid, gff3=gff, protein_fasta=pep,
                                   species=gid, subgenome="A"))
    project = MultiGenomeProject(project_id="PSTAT", project_name="Stats",
                                 genome_collection=collection, root=root)
    paths.create_skeleton(project)
    run = project.new_run(run_id="RUNSTAT", analysis_mode="family",
                          reference=ReferenceDataset(kind="family_sequence"))
    run.config_snapshot["method"] = "sequence"
    paths.create_run_skeleton(project, "RUNSTAT")
    for gid in gids:
        run.genome_runs[gid].mark("succeeded", stage="stage5")
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, "RUNSTAT")
    return root


def _write_fasta(path: Path, seqs: list[str], *, header: bool = True) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for i, seq in enumerate(seqs):
        if header:
            lines.append(f">p{i}")
        lines.append(seq)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _stats(root: Path) -> list[dict]:
    return b1svc.compute_final_protein_statistics(root, "RUNSTAT")


def test_multiple_genomes_different_counts(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    _write_fasta(d / "G1.b1_proteins.fasta", ["AAAA", "AA", "AAAAAA"])
    _write_fasta(d / "G2.b1_proteins.fasta", ["AAAA", "AAAAAA"])
    _write_fasta(d / "G3.b1_proteins.fasta", ["A"])
    rows = {r["Genome_ID"]: r for r in _stats(root)}
    assert rows["G1"]["Protein_Count"] == 3
    assert rows["G2"]["Protein_Count"] == 2
    assert rows["G3"]["Protein_Count"] == 1
    assert all(r["Status"] == "OK" for r in rows.values())


def test_length_statistics(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    _write_fasta(d / "G1.b1_proteins.fasta", ["AAAA", "AA", "AAAAAA"])
    _write_fasta(d / "G2.b1_proteins.fasta", ["AAAAAAAA", "AAAAAAAAAA"])
    _write_fasta(d / "G3.b1_proteins.fasta", ["A"])
    rows = {r["Genome_ID"]: r for r in _stats(root)}
    assert rows["G1"]["Min_Length"] == 2
    assert rows["G1"]["Max_Length"] == 6
    assert rows["G1"]["Median_Length"] == 4
    assert rows["G1"]["Total_AA"] == 12
    assert rows["G2"]["Mean_Length"] == 9
    assert rows["G3"]["Min_Length"] == rows["G3"]["Max_Length"] == 1


def test_empty_fasta_marked_empty_not_zero(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    (d).mkdir(parents=True, exist_ok=True)
    (d / "G1.b1_proteins.fasta").write_text("", encoding="utf-8")
    rows = {r["Genome_ID"]: r for r in _stats(root)}
    assert rows["G1"]["Status"] == b1svc.STATUS_PROTEIN_EMPTY
    assert rows["G1"]["Protein_Count"] == ""


def test_missing_fasta_marked_not_available(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    rows = {r["Genome_ID"]: r for r in _stats(root)}
    assert all(r["Status"] == b1svc.STATUS_PROTEIN_NOT_AVAILABLE for r in rows.values())
    assert all(r["Protein_Count"] == "" for r in rows.values())


def test_invalid_or_empty_sequences_excluded(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    d.mkdir(parents=True, exist_ok=True)
    # 一条正常 + 一条空序列：空序列不计入有效蛋白
    (d / "G1.b1_proteins.fasta").write_text(">p0\nAAAA\n>p1\n\n", encoding="utf-8")
    rows = {r["Genome_ID"]: r for r in _stats(root)}
    assert rows["G1"]["Status"] == "OK"
    assert rows["G1"]["Protein_Count"] == 1
    assert rows["G1"]["Total_AA"] == 4


def test_write_tsv_matches_fasta(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    _write_fasta(d / "G1.b1_proteins.fasta", ["AAAA", "AAAAAA"])
    _write_fasta(d / "G2.b1_proteins.fasta", ["AA"])
    out = b1svc.write_final_protein_statistics(root, "RUNSTAT")
    assert out.name == "b1_protein_statistics.tsv"
    df = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False)
    g1 = df[df["Genome_ID"] == "G1"].iloc[0]
    assert int(g1["Protein_Count"]) == 2
    assert int(g1["Total_AA"]) == 10
    assert g1["Status"] == "OK"
    g3 = df[df["Genome_ID"] == "G3"].iloc[0]
    assert g3["Status"] == b1svc.STATUS_PROTEIN_NOT_AVAILABLE


def test_lengths_by_genome(tmp_path):
    root = _project_with_runs(tmp_path / "p")
    d = root / "runs" / "RUNSTAT" / "export"
    _write_fasta(d / "G1.b1_proteins.fasta", ["AAAA", "AA"])
    lengths = b1svc.final_protein_lengths_by_genome(root, "RUNSTAT")
    assert lengths["G1"] == [4, 2]
    assert lengths["G2"] == []


def test_charts_handle_empty_and_data(tmp_path):
    from panvariome.gui import charts

    rows = [
        {"Genome_ID": "G1", "Status": "OK", "Protein_Count": 5},
        {"Genome_ID": "G2", "Status": "Not Available", "Protein_Count": ""},
    ]
    fig1 = charts.b1_protein_count_figure(rows)
    fig2 = charts.b1_protein_length_box_figure(
        {"G1": [10, 20, 30, 100], "G2": []})
    assert fig1 is not None and fig2 is not None
    empty = charts.b1_protein_count_figure([])
    assert empty is not None
    # Filtered 视图标题参数
    assert charts.b1_protein_count_figure(
        rows, title="Filtered B1 Protein Count") is not None
    assert charts.b1_protein_length_box_figure(
        {"G1": [10, 20]}, title="Filtered B1 Protein Length Distribution") is not None


def test_family_qc_count_figure_empty_and_data():
    from panvariome.gui import charts

    empty = charts.family_qc_count_figure({})
    assert empty is not None and hasattr(empty, "savefig")
    assert charts.family_qc_count_figure({"G1": 0, "G2": None}) is not None
    fig = charts.family_qc_count_figure(
        {"G2": 5, "G1": 3, "G3": 0},
        title="4CL identified genes per genome")
    assert fig is not None and fig.axes
    assert len(fig.axes[0].patches) == 2
    labels = [t.get_text() for t in fig.axes[0].get_xticklabels()]
    assert labels == ["G1", "G2"]
    assert fig.axes[0].get_title() == "4CL identified genes per genome"


# =============================================================================
# Length filter
# =============================================================================
def _with_lengths(root: Path, mapping: dict[str, list[str]]) -> dict[str, str]:
    d = root / "runs" / "RUNSTAT" / "export"
    d.mkdir(parents=True, exist_ok=True)
    originals: dict[str, str] = {}
    for gid, seqs in mapping.items():
        p = d / f"{gid}.b1_proteins.fasta"
        _write_fasta(p, seqs)
        originals[gid] = p.read_text(encoding="utf-8")
    return originals


def test_validate_length_filter():
    assert b1svc.validate_protein_length_filter(10, 100) == ""
    assert "正整数" in b1svc.validate_protein_length_filter(0, 100)
    assert "正整数" in b1svc.validate_protein_length_filter(-1, 100)
    assert "大于" in b1svc.validate_protein_length_filter(100, 100)
    assert "大于" in b1svc.validate_protein_length_filter(100, 50)


def test_filter_boundaries_inclusive(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    _with_lengths(root, {"G1": ["AAA", "AAAA", "AAAAA", "AAAAAA"]})
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 4, 5)
    # 4 和 5 均包含（闭区间）
    assert payload["lengths_by_genome"]["G1"] == [4, 5]
    row = payload["filter_stats"][0]
    assert row["Original_Count"] == 4
    assert row["Retained_Count"] == 2
    assert row["Removed_Count"] == 2
    assert row["Min_Length"] == 4 and row["Max_Length"] == 5


def test_filter_below_min_and_above_max(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    _with_lengths(root, {"G1": ["AA", "AAAA", "AAAAAAAAAA"]})
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 3, 6)
    assert payload["lengths_by_genome"]["G1"] == [4]
    assert payload["filter_stats"][0]["Removed_Count"] == 2
    assert payload["protein_stats"][0]["Protein_Count"] == 1


def test_filter_empty_and_invalid_sequences(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    d = root / "runs" / "RUNSTAT" / "export"
    d.mkdir(parents=True, exist_ok=True)
    # 一条有效、一条空、一条非法字符
    (d / "G1.b1_proteins.fasta").write_text(
        ">p0\nAAAA\n>p1\n\n>p2\n@@@@\n", encoding="utf-8")
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 1, 100)
    assert payload["lengths_by_genome"]["G1"] == [4]
    row = payload["filter_stats"][0]
    assert row["Original_Count"] == 3
    assert row["Retained_Count"] == 1
    # 非法序列单独标记，不静默丢弃
    assert row["Status"] == b1svc.STATUS_PROTEIN_OK


def test_filter_original_fasta_unchanged(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    originals = _with_lengths(root, {"G1": ["AAA", "AAAA", "AAAAAA"]})
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 4, 5)
    src = root / "runs" / "RUNSTAT" / "export" / "G1.b1_proteins.fasta"
    assert src.read_text(encoding="utf-8") == originals["G1"]
    filtered = Path(payload["filtered_fasta"]["G1"])
    assert filtered.name == "G1.b1_proteins.filtered.fasta"
    assert filtered.read_text(encoding="utf-8").count(">") == 1


def test_filter_multiple_genomes_independent(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1", "G2"))
    _with_lengths(root, {"G1": ["AAAA", "AAAAAAAA"], "G2": ["AA", "AAAA"]})
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 3, 5)
    assert payload["lengths_by_genome"]["G1"] == [4]
    assert payload["lengths_by_genome"]["G2"] == [4]
    stats = {r["Genome_ID"]: r for r in payload["filter_stats"]}
    assert stats["G1"]["Original_Count"] == 2
    assert stats["G2"]["Original_Count"] == 2


def test_filter_tsv_matches_filtered_fasta(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    _with_lengths(root, {"G1": ["AAA", "AAAA", "AAAAA"]})
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 4, 5)
    df = pd.read_csv(payload["filter_stats_path"], sep="\t", dtype=str,
                     keep_default_na=False)
    # 4 和 5 均保留
    assert df.iloc[0]["Retained_Count"] == "2"
    filtered = Path(payload["filtered_fasta"]["G1"])
    assert filtered.read_text(encoding="utf-8").count(">") == 2
    orig = b1svc.compute_final_protein_statistics(root, "RUNSTAT")
    assert orig[0]["Protein_Count"] == 3  # all view still shows all


def test_filter_missing_fasta_not_zero(tmp_path):
    root = _project_with_runs(tmp_path / "p", ("G1",))
    payload = b1svc.apply_protein_length_filter(root, "RUNSTAT", 10, 100)
    row = payload["filter_stats"][0]
    assert row["Retained_Count"] == ""
    assert row["Status"] == b1svc.STATUS_PROTEIN_FILTER_NO_FASTA


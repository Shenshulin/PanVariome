"""Genome Preparation 新输入优先级、报告与 Genome 文件替换测试。"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_project as svc
from panvariome.homology.core.models import GenomeCollection, GenomeInput
from panvariome.homology.core.store import PREPARED_FILES, ProjectPaths
from panvariome.homology.inputs.preparation import (
    CHROMOSOME_ID_CHECK_NAME, INPUT_FINGERPRINT_NAME, STALE_MARKER_NAME,
    prepare_genome, preparation_is_stale,
)
from panvariome.homology.inputs.validator import validate_genome_input

DNA = "ATGAAAGCG" + "GTTCTGGGG" + "GGGCATCAC" + "ATT"
PROTEIN = "MKAVLGGHHI"
GFF_ONE = (
    "##gff-version 3\n"
    "scaffold1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "scaffold1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "scaffold1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)
GFF_TWO_TX = (
    "##gff-version 3\n"
    "scaffold1\ttest\tgene\t1\t60\t.\t+\t.\tID=g1\n"
    "scaffold1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "scaffold1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
    "scaffold1\ttest\tmRNA\t40\t60\t.\t+\t.\tID=t2;Parent=g1\n"
    "scaffold1\ttest\tCDS\t40\t60\t.\t+\t0\tID=c2;Parent=t2\n"
)


def _w(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _project(tmp_path: Path):
    root = tmp_path / "project"
    svc.create_project(project_id="P1", root=root, project_name="prep")
    return root


def _files(d: Path, *, dna: bool = False, protein: bool = False,
           cds: bool = False, gff: str = GFF_ONE) -> dict[str, Path]:
    out = {"gff3": _w(d / "g.gff3", gff)}
    if dna:
        out["dna_fasta"] = _w(d / "dna.fa", f">chr1\n{DNA}\n")
    if protein:
        out["protein_fasta"] = _w(d / "pep.fa", f">t1\n{PROTEIN}\n")
    if cds:
        out["cds_fasta"] = _w(d / "cds.fa", f">t1\n{DNA}\n")
    return out


def test_dna_gff_protein_mismatch_uses_protein_and_warns(tmp_path):
    root = _project(tmp_path)
    files = _files(tmp_path / "in", dna=True, protein=True)
    svc.add_genome(root, genome_id="G1", **files)
    res = svc.prepare_one(root, "G1")
    assert res["ok"] is True
    assert res["source_priority"] == "protein_fasta"
    prepared = Path(res["out_dir"])
    assert (prepared / "proteins.fasta").is_file()
    assert (prepared / CHROMOSOME_ID_CHECK_NAME).is_file()
    issues = res["validation"]["issues"]
    assert any(i["code"] == "chromosome_id_mismatch" for i in issues)
    table = pd.read_csv(prepared / CHROMOSOME_ID_CHECK_NAME, sep="\t")
    assert set(table["Match_Status"]) >= {"gff_only", "dna_only"}


def test_dna_gff_cds_mismatch_uses_cds(tmp_path):
    root = _project(tmp_path)
    files = _files(tmp_path / "in", dna=True, cds=True)
    svc.add_genome(root, genome_id="G1", **files)
    res = svc.prepare_one(root, "G1")
    assert res["ok"] is True
    assert res["source_priority"] == "cds_fasta"
    assert PROTEIN in (Path(res["out_dir"]) / "proteins.fasta").read_text(encoding="utf-8")


def test_protein_and_cds_partial_mismatch_not_fatal(tmp_path):
    root = _project(tmp_path)
    files = _files(tmp_path / "in", protein=True, cds=True)
    _w(files["protein_fasta"], f">t1\n{PROTEIN}\n>t_extra\nMKAVL\n")
    svc.add_genome(root, genome_id="G1", **files)
    res = svc.prepare_one(root, "G1")
    assert res["ok"] is True
    assert res["source_priority"] == "protein_fasta"
    assert (Path(res["out_dir"]) / "cds.fasta").is_file()
    assert res["protein_cds_check"]["protein_only_ids"] == 1
    assert any(i["code"] == "protein_cds_id_mismatch"
               for i in res["validation"]["issues"])


def test_cds_only_preparation(tmp_path):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    genome = GenomeInput("G1", _w(d / "g.gff3", GFF_ONE),
                         cds_fasta=_w(d / "c.fa", f">t1\n{DNA}\n"))
    assert genome.input_kind == "cds"
    res = prepare_genome(genome, paths)
    assert res.ok and res.source_priority == "cds_fasta"
    assert res.files["proteins.fasta"].is_file()


def test_multiple_transcripts_and_reports(tmp_path):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    gff = _w(d / "g.gff3", GFF_TWO_TX)
    pep = _w(d / "p.fa", f">t1\n{PROTEIN}\n>t2\nMKAVLGGHHM\n")
    genome = GenomeInput("G1", gff, protein_fasta=pep)
    res = prepare_genome(genome, paths)
    assert res.ok
    prepared = res.out_dir
    for name in ("transcript_statistics.tsv", "alternative_transcripts.tsv",
                 "duplicate_proteins.tsv", "chromosome_id_check.tsv",
                 INPUT_FINGERPRINT_NAME):
        assert (prepared / name).is_file(), name
    stats = pd.read_csv(prepared / "transcript_statistics.tsv", sep="\t")
    assert stats.loc[0, "Transcript_Count"] == 2
    assert stats.loc[0, "Protein_Count"] == 2
    alt = pd.read_csv(prepared / "alternative_transcripts.tsv", sep="\t")
    assert len(alt) == 2
    assert alt["Transcript_ID"].tolist() == ["t1", "t2"]  # 同长按码位序


def test_duplicate_proteins_report_and_internal_stop(tmp_path):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    gff = _w(d / "g.gff3", GFF_TWO_TX)
    pep = _w(d / "p.fa", f">t1\n{PROTEIN}\n>t2\n{PROTEIN}\n")
    genome = GenomeInput("G1", gff, protein_fasta=pep)
    res = prepare_genome(genome, paths)
    assert res.ok
    dup = pd.read_csv(res.out_dir / "duplicate_proteins.tsv", sep="\t")
    assert len(dup) == 2 and dup["Duplicate_Group"].nunique() == 1

    # 内部终止符仍进入 abnormal 报告，不进入最终 proteins.fasta
    pep2 = _w(tmp_path / "p2.fa", ">t1\nMKAV*GGHH\n>t2\nMKAVLGGHHM\n")
    res2 = prepare_genome(GenomeInput("G2", gff, protein_fasta=pep2),
                          ProjectPaths(tmp_path / "proj2"))
    assert res2.ok
    assert "MKAV*GGHH" not in (res2.out_dir / "proteins.fasta").read_text(encoding="utf-8")


def test_duplicate_fasta_id_is_error(tmp_path):
    d = tmp_path / "in"
    files = _files(d, protein=True)
    _w(files["protein_fasta"], f">t1\n{PROTEIN}\n>t1\n{PROTEIN}\n")
    v = validate_genome_input(GenomeInput("G1", files["gff3"],
                                          protein_fasta=files["protein_fasta"]))
    assert v.ok is False


def test_reparent_failure_and_history(tmp_path):
    root = _project(tmp_path)
    files = _files(tmp_path / "in", dna=True, protein=True, cds=True)
    svc.add_genome(root, genome_id="G1", **files)
    assert svc.prepare_one(root, "G1")["ok"]
    old_project = (root / "project.json").read_text(encoding="utf-8")

    new_protein = _w(tmp_path / "new" / "pep.fa", ">t1\nMKAVLGGHHM\n")
    res = svc.replace_genome_files(root, "G1", protein_fasta=new_protein)
    assert res["ok"] and "protein_fasta" in res["replaced"]
    assert res["replaced"]["protein_fasta"]["new_sha256"]
    assert res["stale"] is True and res["needs_repreparation"] is True
    snap = svc.project_snapshot(root)["genomes"][0]
    assert snap["preparation"] == "stale"
    assert snap["needs_repreparation"] is True
    assert snap["replacement_history"] and snap["last_replaced_at"]
    assert (Path(snap["prepared_dir"]) / STALE_MARKER_NAME).is_file()
    # 未替换的 DNA/CDS/GFF 仍保留
    proj = json.loads((root / "project.json").read_text(encoding="utf-8"))
    row = proj["genomes"][0]
    assert row["dna_fasta"] == str(files["dna_fasta"])
    assert row["cds_fasta"] == str(files["cds_fasta"])
    assert row["gff3"] == str(files["gff3"])

    # 重跑成功后恢复 prepared
    again = svc.prepare_one(root, "G1")
    assert again["ok"] is True
    snap2 = svc.project_snapshot(root)["genomes"][0]
    assert snap2["preparation"] == "prepared"
    assert not (Path(snap2["prepared_dir"]) / STALE_MARKER_NAME).exists()

    # 无效替换失败回滚，不写历史
    bad = _w(tmp_path / "bad.fa", "not fasta\n")
    before = (root / "project.json").read_bytes()
    with pytest.raises(PanVariomeError):
        svc.replace_genome_files(root, "G1", protein_fasta=bad)
    assert (root / "project.json").read_bytes() == before
    assert len(svc.get_genome_file_history(root, "G1")) == 1


def test_replace_multiple_and_rerun_parameter(tmp_path):
    root = _project(tmp_path)
    files = _files(tmp_path / "in", protein=True)
    svc.add_genome(root, genome_id="G1", **files)
    assert svc.prepare_one(root, "G1")["ok"]
    new_dna = _w(tmp_path / "new" / "dna.fa", f">chr1\n{DNA}\n")
    new_gff = _w(tmp_path / "new" / "g.gff3", GFF_ONE)
    res = svc.replace_genome_files(
        root, "G1", dna_fasta=new_dna, gff3=new_gff, rerun_preparation=True)
    assert res["ok"] and set(res["replaced"]) == {"dna_fasta", "gff3"}
    assert res["preparation"]["ok"] is True
    assert res["stale"] is False
    snap = svc.project_snapshot(root)["genomes"][0]
    assert snap["preparation"] == "prepared"
    assert len(svc.get_genome_file_history(root, "G1")) == 1


def test_fingerprint_detects_external_change(tmp_path):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    pep = _w(d / "p.fa", f">t1\n{PROTEIN}\n")
    genome = GenomeInput("G1", _w(d / "g.gff3", GFF_ONE), protein_fasta=pep)
    assert prepare_genome(genome, paths).ok
    assert preparation_is_stale(genome, paths) is False
    _w(pep, ">t1\nMKAVLGGHHM\n")
    assert preparation_is_stale(genome, paths) is True
    res = prepare_genome(genome, paths)
    assert res.ok and "MKAVLGGHHM" in (res.out_dir / "proteins.fasta").read_text(
        encoding="utf-8")


def test_compressed_protein_and_gff_inputs(tmp_path):
    import gzip
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    d.mkdir(parents=True)
    gff = d / "g.gff3.gz"
    with gzip.open(gff, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write(GFF_ONE)
    pep = d / "p.fa.gz"
    with gzip.open(pep, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write(f">t1\n{PROTEIN}\n")
    res = prepare_genome(GenomeInput("G1", gff, protein_fasta=pep), paths)
    assert res.ok
    assert PROTEIN in res.files["proteins.fasta"].read_text(encoding="utf-8")

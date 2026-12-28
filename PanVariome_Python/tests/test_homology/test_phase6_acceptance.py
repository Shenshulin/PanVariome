"""Phase 6 验收：输入来源、转录本报告、替换回滚与下游 STALE 隔离。"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx as mc
from panvariome.gui import services_project as sp
from panvariome.gui import services_project_b1 as b1
from panvariome.gui import services_project_b2 as b2
from panvariome.homology.core.models import GenomeInput
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.inputs import preparation as prep_mod
from panvariome.homology.inputs.preparation import (
    CHROMOSOME_ID_CHECK_NAME, INPUT_FINGERPRINT_NAME, STALE_MARKER_NAME,
    prepare_genome,
)

DNA = "ATGAAAGCG" + "GTTCTGGGG" + "GGGCATCAC" + "ATT"
PROTEIN = "MKAVLGGHHI"
GFF = (
    "##gff-version 3\n"
    "scaffold1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "scaffold1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "scaffold1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)


def _w(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _project(tmp_path: Path):
    root = tmp_path / "project"
    sp.create_project(project_id="P6", root=root, project_name="phase6")
    return root


def _files(d: Path, *, dna=False, protein=False, cds=False) -> dict[str, Path]:
    out = {"gff3": _w(d / "g.gff3", GFF)}
    if dna:
        out["dna_fasta"] = _w(d / "dna.fa", f">scaffold1\n{DNA}\n")
    if protein:
        out["protein_fasta"] = _w(d / "pep.fa", f">t1\n{PROTEIN}\n")
    if cds:
        out["cds_fasta"] = _w(d / "cds.fa", f">t1\n{DNA}\n")
    return out


# ---------------------------------------------------------------------------
# Phase 6.1 输入来源
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("case", ["A", "B", "C", "D", "E", "F"])
def test_phase6_1_input_source_priority(tmp_path, monkeypatch, case):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    flags = {
        "A": dict(dna=True, protein=True),
        "B": dict(dna=True, cds=True),
        "C": dict(protein=True, cds=True),
        "D": dict(protein=True),
        "E": dict(cds=True),
        "F": dict(dna=True),
    }[case]
    files = _files(d, **flags)
    calls = {"dna_translate": 0, "cds_translate": 0}
    real_dna = prep_mod.translate_cds_fasta
    real_cds = prep_mod.translate_cds_records

    def spy_dna(*args, **kwargs):
        calls["dna_translate"] += 1
        return real_dna(*args, **kwargs)

    def spy_cds(*args, **kwargs):
        calls["cds_translate"] += 1
        return real_cds(*args, **kwargs)

    monkeypatch.setattr(prep_mod, "translate_cds_fasta", spy_dna)
    monkeypatch.setattr(prep_mod, "translate_cds_records", spy_cds)
    genome = GenomeInput("G1", **files)
    res = prepare_genome(genome, paths)
    assert res.ok, res.error

    expected_source = {
        "A": "protein_fasta", "B": "cds_fasta", "C": "protein_fasta",
        "D": "protein_fasta", "E": "cds_fasta", "F": "dna_gff3",
    }[case]
    assert res.source_priority == expected_source
    assert calls["dna_translate"] == (1 if case == "F" else 0)
    assert calls["cds_translate"] == (1 if case in ("B", "C", "E") else 0)
    proteins = (res.out_dir / "proteins.fasta").read_text(encoding="utf-8")
    assert PROTEIN in proteins
    if case in ("B", "C", "E"):
        assert (res.out_dir / "cds.fasta").is_file()
    if case in ("C", "E"):
        # C 与 E 都保留 CDS；E 由 CDS 翻译出最终蛋白
        assert (res.out_dir / "cds.fasta").read_text(encoding="utf-8").count(">") == 1
    fp = json.loads((res.out_dir / INPUT_FINGERPRINT_NAME).read_text(encoding="utf-8"))
    for key in ("dna_fasta_sha256", "protein_fasta_sha256",
                "cds_fasta_sha256", "gff3_sha256"):
        path = files.get(key.replace("_sha256", ""))
        assert fp[key] == (_sha(path) if path else "")
    assert fp["input_kind"] == genome.input_kind


# ---------------------------------------------------------------------------
# Phase 6.2 转录本与报告
# ---------------------------------------------------------------------------
def test_phase6_2_transcript_reports_and_fasta_consistency(tmp_path):
    paths = ProjectPaths(tmp_path / "proj")
    d = tmp_path / "in"
    gff_text = (
        "##gff-version 3\n"
        "chr1\tt\tgene\t1\t200\t.\t+\t.\tID=g1\n"
        "chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tt\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
        "chr1\tt\tmRNA\t40\t69\t.\t+\t.\tID=t2;Parent=g1\n"
        "chr1\tt\tCDS\t40\t69\t.\t+\t0\tID=c2;Parent=t2\n"
        "chr1\tt\tgene\t1\t200\t.\t+\t.\tID=g2\n"
        "chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t3;Parent=g2\n"
        "chr1\tt\tCDS\t1\t30\t.\t+\t0\tID=c3;Parent=t3\n"
        "chr1\tt\tmRNA\t40\t69\t.\t+\t.\tID=t4;Parent=g2\n"
        "chr1\tt\tCDS\t40\t69\t.\t+\t0\tID=c4;Parent=t4\n"
        "chr1\tt\tgene\t1\t200\t.\t+\t.\tID=g3\n"
        "chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t5;Parent=g3\n"
        "chr1\tt\tCDS\t1\t30\t.\t+\t0\tID=c5;Parent=t5\n"
        "chr1\tt\tmRNA\t40\t69\t.\t+\t.\tID=t6;Parent=g3\n"
        "chr1\tt\tCDS\t40\t69\t.\t+\t0\tID=c6;Parent=t6\n"
        "chr1\tt\tgene\t1\t200\t.\t+\t.\tID=g4\n"
        "chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t7;Parent=g4\n"
        "chr1\tt\tCDS\t1\t30\t.\t+\t0\tID=c7;Parent=t7\n"
    )
    gff = _w(d / "g.gff3", gff_text)
    pep = _w(d / "p.fa", "\n".join([
        ">t1", "MKAVLGGHHM",      # 同长并列
        ">t2", "MKAVLGGHHI",      # 同长并列，t1 码位更小
        ">t3", "MKAVLGGHHIMK",    # 更长
        ">t4", "MKAVLGG",         # 更短
        ">t5", "MKAVLGGHHI",      # 不同 ID 相同序列
        ">t6", "MKAVLGGHHI",      # 与 t5 相同序列
        ">t7", "MKAV*GGHHI",      # 内部终止符
        ">u1", "MKAVLGGHHM",      # 未映射到 GFF
    ]) + "\n")
    res = prepare_genome(GenomeInput("G1", gff, protein_fasta=pep), paths)
    assert res.ok, res.error
    out = res.out_dir
    stats = pd.read_csv(out / "transcript_statistics.tsv", sep="\t")
    by_gene = stats.set_index("Gene_ID")
    assert by_gene.loc["g1", "Transcript_Count"] == 2
    assert by_gene.loc["g1", "Protein_Count"] == 2
    assert by_gene.loc["g1", "Longest_Protein_Length"] == 10
    assert by_gene.loc["g2", "Longest_Protein_Length"] == 12
    assert by_gene.loc["g2", "Shortest_Protein_Length"] == 7

    alt = pd.read_csv(out / "alternative_transcripts.tsv", sep="\t")
    sel_map = {r.Protein_ID: r.Selected for r in alt.itertuples()}
    assert sel_map["t1"] == 1 and sel_map["t2"] == 0   # 同长按码位
    assert sel_map["t3"] == 1 and sel_map["t4"] == 0
    assert sel_map["t5"] == 1 and sel_map["t6"] == 0
    dup = pd.read_csv(out / "duplicate_proteins.tsv", sep="\t")
    assert set(dup["Protein_ID"]) >= {"t2", "t5", "t6"}
    assert dup["Duplicate_Group"].nunique() >= 1

    # 最终 FASTA 记录数与 transcript_mapping 选中行一致
    id_count = (out / "proteins.fasta").read_text(encoding="utf-8").count(">")
    mapping = pd.read_csv(out / "transcript_mapping.tsv", sep="\t",
                          dtype=str, keep_default_na=False)
    assert id_count == len(mapping) == int((mapping["Selected"] == "1").sum())
    # g4 只有 t7 且含内部终止符：不进入最终蛋白，但报告记录 abnormal
    assert "t7" not in mapping["Protein_ID"].tolist()
    work = paths.genome_root("G1") / ".prepare_work" / "clean"
    unmapped = pd.read_csv(work / "unmapped_proteins.tsv", sep="\t", dtype=str,
                           keep_default_na=False)
    assert "u1" in unmapped["Protein_ID"].tolist()
    abnormal = pd.read_csv(work / "abnormal_sequences.tsv", sep="\t", dtype=str,
                           keep_default_na=False)
    assert "t7" in abnormal["Protein_ID"].tolist()
    assert res.stats["n_unmapped"] == 1


# ---------------------------------------------------------------------------
# Phase 6.3 替换与回滚
# ---------------------------------------------------------------------------
def test_phase6_3_replacements_rollback_and_staged_prepare(tmp_path):
    root = _project(tmp_path)
    inp = _files(tmp_path / "in", dna=True, protein=True, cds=True)
    sp.add_genome(root, genome_id="G1", **inp)
    assert sp.prepare_one(root, "G1")["ok"]
    prepared = Path(root / "genomes" / "G1" / "prepared")
    old_proteins = (prepared / "proteins.fasta").read_bytes()
    history_path = root / "genomes" / "G1" / "file_history.json"

    def state():
        snap = sp.project_snapshot(root)["genomes"][0]
        return snap["preparation"], snap["needs_repreparation"]

    replacements = [
        ("protein_fasta", _w(tmp_path / "new" / "p.fa", ">t1\nMKAVLGGHHM\n")),
        ("cds_fasta", _w(tmp_path / "new" / "c.fa", f">t1\n{DNA}\n")),
        ("dna_fasta", _w(tmp_path / "new" / "d.fa", f">scaffold1\n{DNA}\n")),
        ("gff3", _w(tmp_path / "new" / "g.gff3", GFF)),
    ]
    for kind, new_file in replacements:
        old_row = json.loads((root / "project.json").read_text(encoding="utf-8"))["genomes"][0]
        old_path = old_row[kind]
        res = sp.replace_genome_files(root, "G1", **{kind: new_file})
        assert res["ok"] and kind in res["replaced"]
        item = res["replaced"][kind]
        assert item["old_path"] == str(old_path)
        assert item["new_path"] == str(new_file.resolve())
        assert item["old_sha256"] == _sha(Path(old_path))
        assert item["new_sha256"] == _sha(new_file)
        assert (prepared / STALE_MARKER_NAME).is_file()
        assert state() == ("stale", True)
        hist = json.loads(history_path.read_text(encoding="utf-8"))
        assert hist[-1]["replaced"][kind]["new_sha256"] == _sha(new_file)
        new_row = json.loads((root / "project.json").read_text(encoding="utf-8"))["genomes"][0]
        assert new_row[kind] == str(new_file.resolve())
        # 重跑 Preparation 恢复
        again = sp.prepare_one(root, "G1")
        assert again["ok"] is True
        assert state() == ("prepared", False)
        assert not (prepared / STALE_MARKER_NAME).exists()
        assert (prepared / INPUT_FINGERPRINT_NAME).is_file()

    # 多文件替换
    multi = {
        "dna_fasta": _w(tmp_path / "multi" / "d.fa", f">scaffold1\n{DNA}\n"),
        "protein_fasta": _w(tmp_path / "multi" / "p.fa", ">t1\nMKAVLGGHHM\n"),
    }
    res = sp.replace_genome_files(root, "G1", **multi)
    assert set(res["replaced"]) == {"dna_fasta", "protein_fasta"}
    assert len(sp.get_genome_file_history(root, "G1")) == 5
    assert state() == ("stale", True)
    assert sp.prepare_one(root, "G1")["ok"]

    # 替换失败：校验不通过，project/history 不变
    before_project = (root / "project.json").read_bytes()
    before_hist = history_path.read_bytes()
    bad = _w(tmp_path / "bad" / "p.fa", "not fasta\n")
    with pytest.raises(PanVariomeError):
        sp.replace_genome_files(root, "G1", protein_fasta=bad)
    assert (root / "project.json").read_bytes() == before_project
    assert history_path.read_bytes() == before_hist

    # Preparation 失败：旧 prepared 保留，标记 STALE / 非 prepared，不混用
    good_protein = _w(tmp_path / "newp" / "p.fa", ">t1\nMKAVLGGHHM\n")
    # 用空基因 GFF 使清洗失败（校验层只查非空，Preparation 阶段失败）
    empty_gff = _w(tmp_path / "bad" / "empty.gff3", "##gff-version 3\n")
    sp.replace_genome_files(root, "G1", protein_fasta=good_protein, gff3=empty_gff)
    before = (prepared / "proteins.fasta").read_bytes()
    failed = sp.prepare_one(root, "G1")
    assert failed["ok"] is False
    assert (prepared / "proteins.fasta").read_bytes() == before
    assert state()[0] in ("stale", "failed")
    assert state()[1] is True
    # 换回有效 GFF，重新准备恢复
    sp.replace_genome_files(root, "G1", gff3=_w(tmp_path / "new" / "g2.gff3", GFF))
    assert sp.prepare_one(root, "G1")["ok"]
    assert state() == ("prepared", False)


# ---------------------------------------------------------------------------
# Phase 6.4 下游 STALE 隔离
# ---------------------------------------------------------------------------
def test_phase6_4_downstream_rejects_stale_and_recovers(tmp_path):
    root = _project(tmp_path)
    inp = _files(tmp_path / "in", dna=True, protein=True, cds=True)
    sp.add_genome(root, genome_id="G1", **inp)
    assert sp.prepare_one(root, "G1")["ok"]
    assert {r["genome_id"] for r in b1.prepared_genomes(root)} == {"G1"}
    assert {r["genome_id"] for r in b2.b2_prepared_genomes(root)} == {"G1"}
    assert mc.mcscanx_genomes(root)[0]["prepared"] is True

    new_pep = _w(tmp_path / "new" / "p.fa", ">t1\nMKAVLGGHHM\n")
    sp.replace_genome_files(root, "G1", protein_fasta=new_pep)
    assert sp.project_snapshot(root)["genomes"][0]["preparation"] == "stale"
    assert b1.prepared_genomes(root) == []
    assert b2.b2_prepared_genomes(root) == []
    mc_row = mc.mcscanx_genomes(root)[0]
    assert mc_row["prepared"] is False
    assert "stale" in mc_row["error"]

    class Ctx:
        cancelled = False
        def note(self, _text): pass
        def step(self, *_a): pass
        def check(self): pass

    with pytest.raises(PanVariomeError, match="未准备完成"):
        mc.run_mcscanx_task(Ctx(), root=root, genome_ids=["G1"])

    # 重新 Preparation 后恢复
    assert sp.prepare_one(root, "G1")["ok"]
    assert {r["genome_id"] for r in b1.prepared_genomes(root)} == {"G1"}
    assert {r["genome_id"] for r in b2.b2_prepared_genomes(root)} == {"G1"}
    assert mc.mcscanx_genomes(root)[0]["prepared"] is True

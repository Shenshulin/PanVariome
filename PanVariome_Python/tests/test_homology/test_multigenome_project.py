"""Phase 2：多基因组项目模型与输入标准化测试。

覆盖任务书 §9 的 12 项：单/双基因组、不同 FASTA 类型、ID 重复、无效输入、
缺 GFF3、准备失败、独立目录、状态一致、ID 不串线、蛋白不混合、重试隔离。

所有数据都是真实格式的小样本（GFF3 / FASTA），不 mock 算法。
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from panvariome.homology.core import (
    GenomeCollection, GenomeInput, MultiGenomeProject, new_run_id,
)
from panvariome.homology.core.models import (
    STATUS_FAILED, STATUS_PREPARED, STATUS_PENDING, STATUS_SUCCEEDED,
    AnalysisRun, GenomeRun,
)
from panvariome.homology.core.store import (
    PREPARED_FILES, ProjectPaths, genome_dir_name, load_project,
)
from panvariome.homology.inputs import (
    prepare_all, prepare_genome, translate_cds_fasta, validate_genome_input,
)
from panvariome.homology.inputs.translation import translate

# ---------------------------------------------------------------------------
# fixture 数据：一个基因 + 一个转录本 + 一段 CDS；正链；蛋白 10 aa
# ---------------------------------------------------------------------------
DNA = "ATGAAAGCG" + "GTTCTGGGG" + "GGGCATCAC" + "ATT"  # 30 bp → MKAVLGGHHI
PROTEIN = "MKAVLGGHHI"

GFF = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)
GFF_OTHER_ID = GFF.replace("g1", "geneB").replace("t1", "txB").replace("c1", "cdsB")


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _genome_files(tmp_path: Path, tag: str, *, kind: str = "protein") -> dict:
    """造一个基因组的输入文件；kind ∈ protein / dna / both / bad / no_gff。"""
    d = tmp_path / "inputs" / tag
    d.mkdir(parents=True, exist_ok=True)
    gff = _write(d / f"{tag}.gff3", GFF_OTHER_ID if tag == "B" else GFF)
    out: dict[str, object] = {"gff3": gff}
    if kind in ("protein", "both"):
        # header 与 GFF 的转录本 ID 对齐：A/C 用 t1，B 用 txB
        pid = "txB" if tag == "B" else "t1"
        out["protein_fasta"] = _write(d / f"{tag}.pep.fa", f">{pid}\n{PROTEIN}\n")
    if kind in ("dna", "both"):
        out["dna_fasta"] = _write(d / f"{tag}.dna.fa", f">chr1\n{DNA}\n")
    if kind == "bad":
        # 真正的非法输入：Protein FASTA 重复 ID（旧语义 DNA/Protein 不一致已改为 Protein 优先）
        out["protein_fasta"] = _write(d / f"{tag}.pep.fa", ">t1\nM\n>t1\nM\n")
        out["dna_fasta"] = _write(d / f"{tag}.dna.fa", ">chr1\nATGNNNTAG\n")
    if kind == "no_gff":
        out["gff3"] = d / "missing.gff3"
        out["protein_fasta"] = _write(d / f"{tag}.pep.fa", f">t1\n{PROTEIN}\n")
    return out


def _input(tag: str, files: dict) -> GenomeInput:
    return GenomeInput(
        genome_id=tag, gff3=files["gff3"],
        dna_fasta=files.get("dna_fasta"), protein_fasta=files.get("protein_fasta"),
        species=f"sp{tag}", assembly=f"asm{tag}",
        subgenome="A" if tag == "A" else "", annotation_source="test",
    )


def _project(tmp_path: Path, tags: list[str], kinds: dict[str, str] | None = None) -> tuple:
    kinds = kinds or {t: "protein" for t in tags}
    coll = GenomeCollection()
    for t in tags:
        coll.add(_input(t, _genome_files(tmp_path, t, kind=kinds[t])))
    proj = MultiGenomeProject(project_id="P1", project_name="测试项目",
                              genome_collection=coll)
    paths = ProjectPaths(tmp_path / "project")
    return proj, paths


# ===========================================================================
# 1. 单基因组项目
# ===========================================================================
def test_single_genome_project(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A"])
    assert proj.n_genomes == 1
    assert paths.create_skeleton(proj).is_dir()
    assert paths.save_project(proj).is_file()
    loaded, _ = load_project(paths.root)
    assert loaded.project_id == "P1" and loaded.n_genomes == 1
    assert loaded.genome_collection.get("A").assembly == "asmA"


# ===========================================================================
# 2. 两个基因组项目
# ===========================================================================
def test_two_genome_project(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    run = proj.new_run()
    paths.create_skeleton(proj)
    assert len(run.genome_runs) == 2
    assert set(run.genome_runs) == {"A", "B"}
    for gid in ("A", "B"):
        assert paths.run_genome_results(run.run_id, gid).is_dir()
        assert paths.run_genome_logs(run.run_id, gid).is_dir()


# ===========================================================================
# 3. 多个基因组使用不同 FASTA 类型
# ===========================================================================
def test_mixed_input_types(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B", "C"],
                           {"A": "dna", "B": "protein", "C": "both"})
    assert proj.genome_collection.get("A").input_kind == "dna"
    assert proj.genome_collection.get("B").input_kind == "protein"
    assert proj.genome_collection.get("C").input_kind == "dna+protein"
    results = prepare_all(proj.genome_collection, paths)
    assert all(r.ok for r in results.values()), {k: r.error for k, r in results.items()}


# ===========================================================================
# 4. Genome_ID 重复
# ===========================================================================
def test_duplicate_genome_id_rejected(tmp_path: Path):
    files = _genome_files(tmp_path, "A")
    coll = GenomeCollection()
    coll.add(_input("A", files))
    with pytest.raises(ValueError, match="Genome_ID 重复"):
        coll.add(_input("A", files))
    with pytest.raises(ValueError, match="必填"):
        GenomeInput(genome_id="", gff3=files["gff3"], protein_fasta=files["protein_fasta"])


# ===========================================================================
# 5. 部分基因组输入无效
# ===========================================================================
def test_partial_invalid_input(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"], {"A": "protein", "B": "bad"})
    # bad 用 A 的 GFF（转录本 ID 不匹配），且 DNA 有 N → 翻译出 X
    files_b = proj.genome_collection.get("B")
    files_b.gff3 = _genome_files(tmp_path, "A")["gff3"]
    run = AnalysisRun(run_id=new_run_id(), project_id=proj.project_id)
    for gid in proj.genome_collection.genome_ids():
        run.add_genome_run(GenomeRun(genome_id=gid, run_id=new_run_id()))
    results = prepare_all(proj.genome_collection, paths, run=run)
    assert results["A"].ok is True
    assert results["B"].ok is False
    assert run.genome_runs["A"].status == STATUS_PREPARED
    assert run.genome_runs["B"].status == STATUS_FAILED
    run.sync_status()
    assert run.status == STATUS_FAILED
    assert PREPARED_FILES[0] in [p.name for p in paths.genome_prepared("A").iterdir()]


# ===========================================================================
# 6. 部分基因组缺少 GFF3
# ===========================================================================
def test_missing_gff3_is_error(tmp_path: Path):
    files = _genome_files(tmp_path, "X", kind="no_gff")
    v = validate_genome_input(_input("X", files))
    assert v.ok is False
    assert any(i.code == "gff_missing" for i in v.issues)
    with pytest.raises(ValueError, match="缺少 GFF3"):
        GenomeInput(genome_id="X", gff3="", protein_fasta=files["protein_fasta"])


# ===========================================================================
# 7. 单个基因组准备失败
# ===========================================================================
def test_prepare_failure_writes_report(tmp_path: Path):
    files = _genome_files(tmp_path, "bad", kind="bad")
    g = _input("bad", files)
    paths = ProjectPaths(tmp_path / "proj")
    res = prepare_genome(g, paths)
    assert res.ok is False
    assert (paths.genome_prepared("bad") / "input_validation.json").is_file()
    report = json.loads((paths.genome_prepared("bad") / "preparation_report.json")
                        .read_text(encoding="utf-8"))
    assert report["ok"] is False and report["error"]


# ===========================================================================
# 8. 多基因组独立目录
# ===========================================================================
def test_independent_prepared_dirs(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    prepare_all(proj.genome_collection, paths)
    a, b = paths.genome_prepared("A"), paths.genome_prepared("B")
    assert a != b and a.is_dir() and b.is_dir()
    assert paths.genome_root("A") != paths.genome_root("B")
    assert set(f.name for f in a.iterdir()) >= set(PREPARED_FILES)
    assert set(f.name for f in b.iterdir()) >= set(PREPARED_FILES)


# ===========================================================================
# 9. 项目级与基因组级状态一致性
# ===========================================================================
def test_run_status_consistency(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    run = proj.new_run()
    assert run.status == STATUS_PENDING
    results = prepare_all(proj.genome_collection, paths, run=run)
    assert all(r.ok for r in results.values())
    assert all(g.status == STATUS_PREPARED for g in run.genome_runs.values())
    paths.save_run(proj, run.run_id)
    status = json.loads(paths.run_status(run.run_id).read_text(encoding="utf-8"))
    for gid in ("A", "B"):
        assert status["genomes"][gid]["status"] == STATUS_PREPARED
        assert status["genomes"][gid]["prepared_proteins"].endswith("proteins.fasta")


# ===========================================================================
# 10. 不同基因组 ID 映射不串线
# ===========================================================================
def test_id_mapping_not_crossed(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    prepare_all(proj.genome_collection, paths)
    import pandas as pd

    a = pd.read_csv(paths.genome_prepared("A") / "gene_protein_map.tsv",
                    sep="\t", dtype=str, keep_default_na=False)
    b = pd.read_csv(paths.genome_prepared("B") / "gene_protein_map.tsv",
                    sep="\t", dtype=str, keep_default_na=False)
    assert set(a["Genome_ID"]) == {"A"}
    assert set(b["Genome_ID"]) == {"B"}
    assert any("Bna" in str(x) for x in b.columns) is False  # 未用 Bna 风格 ID
    assert set(a["Assembly"]) == {"asmA"}
    assert set(b["Assembly"]) == {"asmB"}
    assert len(list(MultiGenomeProject.from_dict(proj.to_dict()).genome_collection)) == 2


# ===========================================================================
# 11. 不同基因组蛋白序列不混合
# ===========================================================================
def test_proteins_not_mixed(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    prepare_all(proj.genome_collection, paths)
    from panvariome.homology.fasta import fasta_ids

    ids_a = fasta_ids(paths.genome_prepared("A") / "proteins.fasta")
    ids_b = fasta_ids(paths.genome_prepared("B") / "proteins.fasta")
    assert set(ids_a) == {"t1"}
    assert set(ids_b) == {"txB"}
    assert not (set(ids_a) & set(ids_b)), "两个基因组蛋白 ID 不应混在同一文件"
    text_a = (paths.genome_prepared("A") / "proteins.fasta").read_text(encoding="utf-8")
    text_b = (paths.genome_prepared("B") / "proteins.fasta").read_text(encoding="utf-8")
    assert PROTEIN in text_a and PROTEIN in text_b
    assert len(set(ids_a + ids_b)) == 2


# ===========================================================================
# 12. 单个基因组重试不覆盖其他基因组结果
# ===========================================================================
def test_retry_does_not_overwrite_others(tmp_path: Path):
    proj, paths = _project(tmp_path, ["A", "B"])
    prepare_all(proj.genome_collection, paths)
    a_map = (paths.genome_prepared("A") / "gene_protein_map.tsv").read_bytes()
    marker = paths.genome_prepared("B") / "prepared_marker.txt"
    marker.write_text("do-not-touch", encoding="utf-8")
    # 只重试 A（force=True）；B 的 prepared/ 必须原封不动
    res_a = prepare_genome(proj.genome_collection.get("A"), paths, force=True)
    assert res_a.ok
    assert (paths.genome_prepared("A") / "gene_protein_map.tsv").read_bytes()
    assert marker.read_text(encoding="utf-8") == "do-not-touch"
    assert (paths.genome_prepared("B") / "proteins.fasta").is_file()
    # 不 force 时复用已有产物，也不动 B
    res_b = prepare_genome(proj.genome_collection.get("B"), paths)
    assert res_b.ok and res_b.files
    assert marker.read_text(encoding="utf-8") == "do-not-touch"


# ===========================================================================
# 翻译口径（Phase 2 新增能力的直接测试）
# ===========================================================================
def test_translate_cds_produces_expected_protein(tmp_path: Path):
    assert translate(DNA) == (PROTEIN, False)
    dna = _write(tmp_path / "g.fa", ">chr1\n" + DNA + "\n")
    gff = _write(tmp_path / "g.gff3", GFF)
    out = translate_cds_fasta(dna, gff, write_fasta=tmp_path / "proteins.fa")
    assert out.n_transcripts == 1 and out.n_translated == 1
    assert out.proteins["t1"] == PROTEIN
    assert (tmp_path / "proteins.fa").read_text(encoding="utf-8").count(">") == 1


def test_protein_is_preferred_over_dna_translation(tmp_path: Path):
    files = _genome_files(tmp_path, "C", kind="both")
    g = _input("C", files)
    paths = ProjectPaths(tmp_path / "proj")
    res = prepare_genome(g, paths)
    assert res.ok
    assert res.source_priority == "protein_fasta"
    # 人为改坏蛋白：仍以提供的 Protein 为准，不为 DNA 重新生成。
    _write(files["protein_fasta"], ">t1\nMKAVLGGHHX\n")
    again = prepare_genome(g, paths, force=True)
    assert again.ok is True
    proteins = (paths.genome_prepared("C") / "proteins.fasta").read_text(encoding="utf-8")
    assert "MKAVLGGHHX" in proteins


def test_genome_id_safe_tag():
    assert genome_dir_name("Genome/A:B") != "Genome/A:B"
    assert "/" not in genome_dir_name("Genome/A:B")

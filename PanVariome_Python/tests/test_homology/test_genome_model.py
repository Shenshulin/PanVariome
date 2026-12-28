"""Phase 2：Genome-centric 统一注释模型测试。

覆盖报告 §5 Phase 2 的验收点：模型构建、ID 映射、缺失字段留空、
亚基因组不被推断、旧产物可读、可选并行产物不破坏既有清洗输出。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from panvariome.homology.cleaning import read_gff3, read_pep
from panvariome.homology.cleaning.id_mapper import MAPPING_COLUMNS
from panvariome.homology.cleaning.transcript_selector import select_longest
from panvariome.homology.genome import (
    EXTENDED_MAPPING_COLUMNS,
    GENOME_COLUMNS,
    REMOVED,
    SELECTED,
    GenomeManager,
    GenomeSpec,
    build_annotation,
    build_extended_mapping,
    load_manifest,
    normalise_mapping,
    read_mapping,
    write_annotation,
)
from panvariome.homology.workflow import CleanConfig, run_clean

GFF = (
    "##gff-version 3\n"
    "chrA01\tEVM\tgene\t100\t2000\t.\t+\t.\tID=G1\n"
    "chrA01\tEVM\tmRNA\t100\t2000\t.\t+\t.\tID=T1;Parent=G1\n"
    "chrA01\tEVM\tCDS\t100\t300\t.\t+\t0\tID=c1;Parent=T1\n"
    "chrA01\tEVM\tCDS\t1000\t1200\t.\t+\t0\tID=c2;Parent=T1\n"
    "chrA01\tEVM\tmRNA\t100\t2000\t.\t+\t.\tID=T2;Parent=G1\n"
    "chrA01\tEVM\tCDS\t100\t2000\t.\t+\t0\tID=c3;Parent=T2\n"
)
PEP = (
    ">T1 short\nMKAVLGGHHI\n"
    ">T2 long\nMKAVLGGHHIMKAVLGGHHI\n"
)


def _w(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _inputs(tmp_path: Path) -> tuple[Path, Path]:
    return (_w(tmp_path / "in.gff3", GFF),
            _w(tmp_path / "in.pep", PEP))


def _manifest(tmp_path: Path, *, subgenome: str = "", assembly: str = "ZS11") -> Path:
    return _w(tmp_path / "genomes.tsv",
              "Genome_ID\tSpecies\tGFF\tPEP\tAssembly\tSubgenome\tAnnotation_Source\n"
              f"Bna_A\tBrassica napus\tin.gff3\tin.pep\t{assembly}\t{subgenome}\tEVM\n")


# ---------------------------------------------------------------------------
# 1. GFF 追加字段
# ---------------------------------------------------------------------------

def test_gff_preserves_source_and_cds_segments(tmp_path):
    gff, _ = _inputs(tmp_path)
    idx = read_gff3(gff)
    gene = idx.genes["G1"]
    assert gene.source == "EVM"
    assert idx.source_values == ["EVM"]

    t1 = gene.transcripts["T1"]
    assert t1.source == "EVM"
    assert t1.n_cds == 2 and t1.cds_len == 201 + 201
    # 既有模型里存的是原始坐标元组，统一注释模型会包装成 CDSSegment
    assert t1.cds_segments == [
        ("chrA01", 100, 300, "+"), ("chrA01", 1000, 1200, "+")]


# ---------------------------------------------------------------------------
# 2. 清单
# ---------------------------------------------------------------------------

def test_manifest_tsv_relative_paths_and_empty_optional(tmp_path):
    gff, pep = _inputs(tmp_path)
    mp = _manifest(tmp_path, subgenome="")
    specs = load_manifest(mp)
    assert len(specs) == 1
    s = specs[0]
    assert s.genome_id == "Bna_A"
    assert s.species == "Brassica napus"
    assert s.subgenome == ""          # 不从 chrA01 推断 A
    assert s.assembly == "ZS11"
    assert s.gff.resolve() == gff.resolve()
    assert s.pep.resolve() == pep.resolve()
    assert s.manifest == mp


def test_manifest_json_form(tmp_path):
    gff, pep = _inputs(tmp_path)
    mp = _w(tmp_path / "genomes.json", json.dumps({"genomes": [{
        "genome_id": "G_A", "species": "Demo", "gff": "in.gff3", "pep": "in.pep",
        "subgenome": "A",
    }]}))
    s = load_manifest(mp)[0]
    assert s.genome_id == "G_A" and s.subgenome == "A"
    assert s.gff.resolve() == gff.resolve() and s.pep.resolve() == pep.resolve()


@pytest.mark.parametrize("line", [
    "Bna_A\t\tin.gff3\tin.pep\tZS11\tA\tEVM",      # 缺 Species
    "\tin.gff3\tin.pep\tZS11\tA\tEVM",             # 缺 Genome_ID（列错位）
])
def test_manifest_rejects_missing_required(tmp_path, line):
    _inputs(tmp_path)
    mp = _w(tmp_path / "bad.tsv",
            "Genome_ID\tSpecies\tGFF\tPEP\tAssembly\tSubgenome\tAnnotation_Source\n"
            + line + "\n")
    with pytest.raises(ValueError, match="必填字段|Genome_ID"):
        load_manifest(mp)


def test_manifest_rejects_duplicate_genome_id(tmp_path):
    _inputs(tmp_path)
    mp = _w(tmp_path / "dup.tsv",
            "Genome_ID\tSpecies\tGFF\tPEP\n"
            "G1\tS\tin.gff3\tin.pep\nG1\tS\tin.gff3\tin.pep\n")
    with pytest.raises(ValueError, match="Genome_ID 重复"):
        load_manifest(mp)


def test_manager_get_and_duplicate(tmp_path):
    gff, pep = _inputs(tmp_path)
    mgr = GenomeManager([GenomeSpec("g1", gff, pep, "S")])
    assert mgr.genome_ids() == ["g1"] and len(mgr) == 1
    with pytest.raises(KeyError, match="未声明"):
        mgr.get("nope")
    with pytest.raises(ValueError, match="重复"):
        mgr.add(GenomeSpec("g1", gff, pep, "S"))


# ---------------------------------------------------------------------------
# 3. 注释模型
# ---------------------------------------------------------------------------

def _parsed(tmp_path):
    gff, pep = _inputs(tmp_path)
    idx = read_gff3(gff)
    pep_file, _ = read_pep(pep)
    return idx, pep_file, select_longest(idx, pep_file)


def test_build_annotation_status_and_no_subgenome_inference(tmp_path):
    idx, pep_file, sel = _parsed(tmp_path)
    spec = GenomeSpec("Bna_A", tmp_path / "in.gff3", tmp_path / "in.pep",
                      species="Brassica napus", subgenome="")
    ann = build_annotation(spec, idx=idx, pep_file=pep_file, sel=sel)

    assert ann.genome_id == "Bna_A" and ann.species == "Brassica napus"
    assert ann.subgenome == ""              # chrA01 不得推断为 A
    assert ann.assembly == ""
    assert ann.annotation_source == "EVM"  # GFF 唯一 source 可记录，非猜测字段
    assert list(ann.chromosomes) == ["chrA01"]
    assert ann.chromosomes["chrA01"].length is None
    assert ann.provenance["subgenome_origin"] == "not_provided"

    rec = ann.gene("G1")
    assert rec is not None and rec.gene.source == "EVM"
    t1, t2 = rec.transcripts["T1"], rec.transcripts["T2"]
    assert t1.selection_status == REMOVED
    assert t1.selection_reason == "shorter_than_longest"
    assert t2.selection_status == SELECTED
    assert t2.selected and not t1.selected
    assert len(t2.cds) == 1 and t2.cds[0].length == 1901
    assert t2.protein is not None
    assert t2.protein.sequence == "MKAVLGGHHIMKAVLGGHHI"
    assert t2.protein.mapping_status == "mapped"
    assert t2.protein.gene_id == "G1" and t2.protein.transcript_id == "T2"
    assert ann.protein("T2") is t2.protein

    d = ann.as_dict()
    assert d["schema"] == "panhomo-genome/1"
    # 被清洗剔除的落选转录本不产蛋白记录（只有选中项 + 未映射项入表）
    assert d["counts"] == {"chromosomes": 1, "genes": 1,
                           "transcripts": 2, "proteins": 1}


def test_build_annotation_explicit_metadata_and_cleaned_sequence(tmp_path):
    idx, pep_file, sel = _parsed(tmp_path)
    spec = GenomeSpec("G_A", tmp_path / "in.gff3", tmp_path / "in.pep",
                      species="Demo", subgenome="A", assembly="ASM1",
                      annotation_source="Maker")
    ann = build_annotation(spec, idx=idx, pep_file=pep_file, sel=sel,
                           cleaned_sequences={"T2": "CLEANED"})
    assert ann.subgenome == "A" and ann.annotation_source == "Maker"
    assert ann.provenance["subgenome_origin"] == "explicit"
    assert ann.provenance["sequence_origin"] == "cleaned"
    assert ann.gene("G1").transcripts["T2"].protein.sequence == "CLEANED"

    p = write_annotation(ann, tmp_path / "out" / "genome_annotation.json")
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["genome_id"] == "G_A" and data["subgenome"] == "A"
    assert data["genes"][0]["transcripts"][1]["cds_segments"][0]["start"] == 100


# ---------------------------------------------------------------------------
# 4. 扩展 ID 映射表
# ---------------------------------------------------------------------------

def test_extended_mapping_appends_columns_and_legacy_read(tmp_path):
    idx, pep_file, sel = _parsed(tmp_path)
    df = build_extended_mapping("Demo", idx, pep_file, sel,
                                genome_id="G_A", assembly="ASM1", subgenome="A",
                                annotation_source="EVM")
    assert tuple(df.columns[:12]) == MAPPING_COLUMNS
    assert tuple(df.columns[12:]) == GENOME_COLUMNS
    assert tuple(df.columns) == EXTENDED_MAPPING_COLUMNS
    assert len(df) == 1
    assert df.iloc[0]["Genome_ID"] == "G_A"
    assert df.iloc[0]["Subgenome"] == "A"
    assert df.iloc[0]["Chromosome"] == "chrA01"

    p = tmp_path / "gene_protein_map.tsv"
    df.to_csv(p, sep="\t", index=False)
    back = read_mapping(p)
    assert tuple(back.columns) == EXTENDED_MAPPING_COLUMNS
    assert back.iloc[0]["Protein_ID"] == "T2"

    # 旧表（只有 12 列）仍可读，新增列补空串而不是 NaN
    legacy = df[list(MAPPING_COLUMNS)]
    lp = tmp_path / "legacy.tsv"
    legacy.to_csv(lp, sep="\t", index=False)
    old = read_mapping(lp)
    assert tuple(old.columns) == EXTENDED_MAPPING_COLUMNS
    assert all(old.iloc[0][c] == "" for c in GENOME_COLUMNS)
    assert normalise_mapping(pd.DataFrame([{"Protein_ID": "x", "Genome_ID": None}])) \
        .iloc[0]["Genome_ID"] == ""


# ---------------------------------------------------------------------------
# 5. run_clean 可选并行产物
# ---------------------------------------------------------------------------

def test_run_clean_without_manifest_is_unchanged(tmp_path):
    gff, pep = _inputs(tmp_path)
    out = tmp_path / "plain"
    res = run_clean(CleanConfig(pep=pep, gff=gff, out_dir=out, species="Demo"))
    assert res.ok
    assert set(res.files) == {"proteins", "mapping", "removed", "unmapped",
                              "abnormal", "transcript_statistics",
                              "alternative_transcripts", "duplicate_proteins",
                              "report_json", "report_html"}
    assert res.files["mapping"].read_text(encoding="utf-8").splitlines()[0] \
        == "\t".join(MAPPING_COLUMNS)


def test_run_clean_optional_artifacts(tmp_path):
    gff, pep = _inputs(tmp_path)
    mp = _manifest(tmp_path, subgenome="A")
    out = tmp_path / "with_ann"
    res = run_clean(CleanConfig(pep=pep, gff=gff, out_dir=out, species="Demo",
                                annotation_manifest=mp))
    assert res.ok
    for key in ("proteins", "mapping", "removed", "unmapped", "abnormal",
                "report_json", "report_html", "annotation_json", "extended_mapping"):
        assert key in res.files
    # 旧文件逐字不变（表头仍是 12 列）
    assert res.files["mapping"].read_text(encoding="utf-8").splitlines()[0] \
        == "\t".join(MAPPING_COLUMNS)
    assert res.files["extended_mapping"].read_text(encoding="utf-8").splitlines()[0] \
        == "\t".join(EXTENDED_MAPPING_COLUMNS)

    ann = json.loads(res.files["annotation_json"].read_text(encoding="utf-8"))
    assert ann["genome_id"] == "Bna_A" and ann["subgenome"] == "A"
    assert ann["counts"]["genes"] == 1
    ext = read_mapping(res.files["extended_mapping"])
    assert ext.iloc[0]["Genome_ID"] == "Bna_A"
    assert ext.iloc[0]["Chromosome"] == "chrA01"


def test_run_clean_rejects_manifest_with_multiple_genomes(tmp_path):
    gff, pep = _inputs(tmp_path)
    mp = _w(tmp_path / "multi.tsv",
            "Genome_ID\tSpecies\tGFF\tPEP\n"
            "G1\tS\tin.gff3\tin.pep\nG2\tS\tin.gff3\tin.pep\n")
    with pytest.raises(ValueError, match="--genome-id"):
        run_clean(CleanConfig(pep=pep, gff=gff, out_dir=tmp_path / "multi_out",
                              species="Demo", annotation_manifest=mp))

    # 指定 Genome_ID 后可用
    res = run_clean(CleanConfig(pep=pep, gff=gff, out_dir=tmp_path / "multi_out2",
                                species="Demo", annotation_manifest=mp,
                                annotation_genome_id="G2"))
    assert res.ok and "annotation_json" in res.files


def test_run_clean_rejects_manifest_file_mismatch(tmp_path):
    gff, pep = _inputs(tmp_path)
    other = _w(tmp_path / "other.gff3", GFF)
    mp = _w(tmp_path / "wrong.tsv",
            "Genome_ID\tSpecies\tGFF\tPEP\nG1\tS\tother.gff3\tin.pep\n")
    with pytest.raises(ValueError, match="不一致"):
        run_clean(CleanConfig(pep=pep, gff=gff, out_dir=tmp_path / "bad_out",
                              species="Demo", annotation_manifest=mp))

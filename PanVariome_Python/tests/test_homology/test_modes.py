"""Phase 3：Family Mode 编排入口测试。

判定算法本身由 test_family_search / test_pfam_search 覆盖；
这里只测**编排层**：多基因组归因、候选不被截断、元数据回填、A/C 分布、
矩阵、失败隔离、旧单文件入口不受影响。核心检索用可注入的 runner 替身，
另有一个 slow 用例用真实 BLAST/HMMER 跑端到端。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.family.pfam_search import PfamSearchOutput, empty_members as empty_pfam
from panvariome.homology.family.sequence_search import (
    FamilySearchOutput, UNIFIED_COLUMNS, EXTRA_COLUMNS,
)
from panvariome.homology.modes import (
    FamilyModeConfig,
    TargetGenome,
    load_targets,
    parse_target,
    run_family_mode,
)

cli = CliRunner()

MAPPING = (
    "Protein_ID\tGene_ID\tTranscript_ID\tChromosome\tSubgenome\n"
    "P_A1\tG_A1\tT_A1\tchrA01\tA\n"
    "P_C1\tG_C1\tT_C1\tchrC01\tC\n"
)


def _w(p: Path, text: str) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def _targets(tmp_path: Path) -> list[TargetGenome]:
    a = _w(tmp_path / "A.pep", ">P_A1\nMKAAAA\n")
    c = _w(tmp_path / "C.pep", ">P_C1\nMKCCCC\n")
    ma = _w(tmp_path / "A.map.tsv", MAPPING)
    mc = _w(tmp_path / "C.map.tsv", MAPPING)
    return [
        TargetGenome("Demo_A", a, ma, species="Demo", subgenome="A", assembly="ASM"),
        TargetGenome("Demo_C", c, mc, species="Demo", subgenome="C", assembly="ASM"),
    ]


# ---------------------------------------------------------------------------
# 目标声明
# ---------------------------------------------------------------------------

def test_parse_target_requires_explicit_genome_id(tmp_path):
    p = _w(tmp_path / "A.pep", ">x\nAA\n")
    with pytest.raises(ValueError, match="Genome_ID=路径"):
        parse_target(str(p))
    t = parse_target(f"Demo_A={p}")
    assert t.genome_id == "Demo_A" and t.proteins == p
    assert t.subgenome == "" and t.species == ""   # 不从路径推断


def test_load_targets_tsv_and_json(tmp_path):
    _w(tmp_path / "A.pep", ">x\nAA\n")
    _w(tmp_path / "B.pep", ">y\nCC\n")
    tsv = _w(tmp_path / "targets.tsv",
             "Genome_ID\tSpecies\tProteins\tMapping\tAssembly\tSubgenome\n"
             "GA\tDemo\tA.pep\t\tASM\tA\nGC\tDemo\tB.pep\t\tASM\tC\n")
    specs = load_targets(tsv)
    assert [s.genome_id for s in specs] == ["GA", "GC"]
    assert [s.subgenome for s in specs] == ["A", "C"]
    assert specs[0].proteins.resolve() == (tmp_path / "A.pep").resolve()

    js = _w(tmp_path / "targets.json", json.dumps({"targets": [
        {"genome_id": "GX", "species": "Demo", "proteins": "A.pep", "subgenome": "A"}]}))
    assert load_targets(js)[0].proteins.resolve() == (tmp_path / "A.pep").resolve()


def test_load_targets_rejects_duplicate_and_missing(tmp_path):
    _w(tmp_path / "A.pep", ">x\nAA\n")
    bad = _w(tmp_path / "bad.tsv",
             "Genome_ID\tProteins\nG1\tA.pep\nG1\tA.pep\n")
    with pytest.raises(ValueError, match="重复"):
        load_targets(bad)
    bad2 = _w(tmp_path / "bad2.tsv", "Genome_ID\tProteins\nG1\t\n")
    with pytest.raises(ValueError, match="必填"):
        load_targets(bad2)


# ---------------------------------------------------------------------------
# Gene Family 主入口
# ---------------------------------------------------------------------------

def _fake_family(monkeypatch):
    def fake_seq(cfg):
        cols = list(UNIFIED_COLUMNS + EXTRA_COLUMNS)
        gid = "A" if cfg.targets[0].path.name.endswith("A.pep") else "C"
        rows = []
        for i, pid in enumerate((f"P_{gid}1", f"P_{gid}2")):
            rows.append({
                "Species": gid, "Gene_ID": pid, "Transcript_ID": pid,
                "Protein_ID": pid, "Reference_ID": "FAM1", "Method": "blastp_family",
                "Identity": 80.0 - i, "Alignment_Length": 100,
                "Query_Coverage": 90.0, "Subject_Coverage": 90.0,
                "E_value": 1e-20, "Bit_Score": 100.0 - i,
                "Homology_Class": "candidate", "Reference_Rank": i + 1,
            })
        return FamilySearchOutput(
            ok=True, members=pd.DataFrame(rows, columns=cols),
            files={"members": cfg.out_dir / "family_members.tsv"}, report={})

    def fake_pfam(cfg):
        base = empty_pfam()
        rows = []
        for pid in ("P_A1", "P_C1"):
            row = {c: "" for c in base.columns}
            row.update({"Species": cfg.targets[0].species, "Protein_ID": pid,
                        "Reference_ID": "PF00069", "Method": "pfam_hmm",
                        "Homology_Class": "candidate", "Pfam_ID": "PF00069.32",
                        "Evidence_Level": "high_confidence"})
            rows.append(row)
        return PfamSearchOutput(
            ok=True, members=pd.DataFrame(rows, columns=base.columns),
            files={"members": cfg.out_dir / "family_members.tsv"}, report={})

    monkeypatch.setattr(
        "panvariome.homology.modes.family_mode.run_sequence_search", fake_seq)
    monkeypatch.setattr(
        "panvariome.homology.modes.family_mode.run_pfam_search", fake_pfam)
    monkeypatch.setattr(
        "panvariome.homology.modes.family_mode.blast.make_db",
        lambda *_args, **_kwargs: None)


def test_family_mode_sequence_distribution_and_matrix(tmp_path, monkeypatch):
    tgts = _targets(tmp_path)
    ref = _w(tmp_path / "fam.fa", ">F1\nMKFAM\n")
    _fake_family(monkeypatch)
    out = run_family_mode(FamilyModeConfig(
        method="sequence", references=[ref], targets=tgts, out_dir=tmp_path / "seq",
        reference_proteome=ref))
    assert out.ok and len(out.members) == 4
    assert set(out.members["Homology_Class"]) == {"candidate"}
    assert set(out.members["Source_Mode"]) == {"family-sequence"}
    assert set(out.members["Family"]) == {"fam"}
    a = out.members[out.members["Genome_ID"] == "Demo_A"].iloc[0]
    assert a["Subgenome"] == "A" and a["Chromosome"] == "chrA01"

    assert len(out.distribution) == 2
    assert set(out.distribution["Subgenome"]) == {"A", "C"}
    assert list(out.matrix_wide.columns) == ["Family", "Demo_A", "Demo_C"]
    assert int(out.matrix_wide.iloc[0]["Demo_A"]) == 2
    assert "family_mode_matrix_long.tsv" in {p.name for p in out.files.values()}


def test_family_mode_pfam_family_label_from_pfam_id(tmp_path, monkeypatch):
    tgts = _targets(tmp_path)
    hmm = _w(tmp_path / "m.hmm", "HMMER3/f\n")
    _fake_family(monkeypatch)
    out = run_family_mode(FamilyModeConfig(
        method="pfam", references=[hmm], targets=tgts, out_dir=tmp_path / "pfam"))
    assert out.ok
    assert set(out.members["Family"]) == {"PF00069.32"}
    assert set(out.members["Source_Mode"]) == {"family-pfam"}
    assert len(out.distribution) == 2


def test_family_mode_rejects_bad_method_and_missing_refs(tmp_path):
    tgts = _targets(tmp_path)
    with pytest.raises(ValueError, match="不支持的 Method"):
        FamilyModeConfig(method="blast", references=[Path("x")],
                         targets=tgts, out_dir=tmp_path / "x")
    with pytest.raises(ValueError, match="至少需要一个参考"):
        FamilyModeConfig(method="sequence", references=[], targets=tgts,
                         out_dir=tmp_path / "x")


def test_family_mode_cli_pfam(tmp_path, monkeypatch):
    tgts = _targets(tmp_path)
    hmm = _w(tmp_path / "m.hmm", "HMMER3/f\n")
    mf = _w(tmp_path / "targets.tsv",
            "Genome_ID\tSpecies\tProteins\tSubgenome\n"
            f"Demo_A\tDemo\t{tgts[0].proteins}\tA\n"
            f"Demo_C\tDemo\t{tgts[1].proteins}\tC\n")
    _fake_family(monkeypatch)
    r = cli.invoke(app, ["homology", "family-mode", "--method", "pfam",
                         "--model", str(hmm), "--targets-file", str(mf),
                         "-o", str(tmp_path / "cli_pfam")])
    assert r.exit_code == 0, r.output
    assert "候选成员" in r.output
    assert (tmp_path / "cli_pfam" / "family_mode_distribution.tsv").is_file()


@pytest.mark.slow
def test_modes_end_to_end_with_real_tools(tmp_path):
    """真实 DIAMOND / HMMER 端到端；工具缺失时跳过，绝不退回模拟数据。"""
    from panvariome.integrations import diamond, hmmer

    if diamond.locate_diamond(required=False) is None \
            or hmmer.locate_hmmsearch(required=False) is None:
        pytest.skip("未找到 DIAMOND / HMMER")
    root = Path(__file__).resolve().parents[2]
    ex = root / "data" / "examples" / "module_b"
    pep = ex / "example.proteins.fasta"
    ref = ex / "reference" / "family_reference.fasta"
    hmm = ex / "reference" / "Pkinase.hmm"
    mf = _w(tmp_path / "targets.tsv",
            "Genome_ID\tSpecies\tProteins\tSubgenome\n"
            f"GA\tDemo\t{pep}\tA\nGC\tDemo\t{pep}\tC\n")

    r2 = cli.invoke(app, ["homology", "family-mode", "--method", "sequence",
                          "--ref", str(ref), "--reference-proteome", str(pep),
                          "--targets-file", str(mf),
                          "-o", str(tmp_path / "s")])
    assert r2.exit_code == 0, r2.output
    assert (tmp_path / "s" / "family_mode_matrix_wide.tsv").is_file()

    r3 = cli.invoke(app, ["homology", "family-mode", "--method", "pfam",
                          "--model", str(hmm), "--targets-file", str(mf),
                          "-o", str(tmp_path / "f")])
    assert r3.exit_code == 0, r3.output
    dist = pd.read_csv(tmp_path / "f" / "family_mode_distribution.tsv", sep="\t")
    assert len(dist) >= 1

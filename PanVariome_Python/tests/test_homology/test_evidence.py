"""Phase 4 证据层：结构约束、只读适配、落盘与 CLI。

夹具全部是手写 TSV，不跑 BLAST/HMMER：这里测的是「既有产物 → 证据项」的
转换与红线，真实比对由 test_family_sequence_cli.py 覆盖。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.homology.evidence import (
    EVIDENCE_KINDS, STATUS_NOT_RUN,
    EvidenceBundle, EvidenceError, EvidenceItem, HomologyEvidence,
    collect_evidence, from_family_sequence_run, read_bundle, write_bundle,
)

runner = CliRunner()

MEMBER_COLS = [
    "Family", "Source_Mode", "Protein_ID", "Reference_ID", "Method", "Identity",
    "Alignment_Length", "Query_Coverage", "Subject_Coverage", "E_value",
    "Bit_Score", "Homology_Class", "Reference_Rank", "Genome_ID", "Species",
    "Assembly", "Subgenome", "Chromosome", "Gene_ID", "Transcript_ID",
]


def _write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=cols).to_csv(path, sep="\t", index=False)


@pytest.fixture()
def family_run(tmp_path: Path) -> Path:
    d = tmp_path / "run_family"
    rows = [
        dict(Family="F1", Source_Mode="family-sequence", Protein_ID="P_A1",
             Reference_ID="REF1", Method="blastp_family", Identity="91",
             Alignment_Length="280", Query_Coverage="99", Subject_Coverage="97",
             E_value="1e-30", Bit_Score="420", Homology_Class="candidate",
             Reference_Rank="1", Genome_ID="GA", Species="Demo", Assembly="ASM1",
             Subgenome="A", Chromosome="chrA01", Gene_ID="GENE_A1",
             Transcript_ID="TX_A1.1"),
    ]
    _write_tsv(d / "family_mode_members.tsv", MEMBER_COLS, rows)
    (d / "family_mode_report.json").write_text(json.dumps({
        "version": "0.14.0a1", "method": "sequence",
        "params": {"evalue": 1e-5}, "inputs": {"n_genomes": 1},
    }), encoding="utf-8")
    return d


# =============================================================================
# 1) 数据结构与红线
# =============================================================================
def test_item_roundtrip_and_status_validation():
    it = EvidenceItem(kind="sequence", value={"pident": 98.0},
                      source_run="run1", method="blastp_rbh")
    back = EvidenceItem.from_dict(it.to_dict())
    assert back == it
    with pytest.raises(EvidenceError, match="未知证据状态"):
        EvidenceItem(kind="sequence", value={}, status="probably")


def test_every_kind_has_explicit_status():
    bundle = EvidenceBundle([HomologyEvidence(
        pair_id="p1", ref_id="R", candidate_id="C", relation_label="unresolved")])
    counts = bundle.status_counts()
    assert set(counts) == set(EVIDENCE_KINDS)
    assert all(counts[k][STATUS_NOT_RUN] == 1 for k in EVIDENCE_KINDS)


def test_strict_rbh_needs_direct_rbh_evidence():
    pair = HomologyEvidence(pair_id="p1", ref_id="R", candidate_id="C",
                            relation_label="strict_rbh")
    with pytest.raises(EvidenceError, match="RBH strict"):
        pair.validate()
    pair.add(EvidenceItem(kind="rbh", value={"rbh_class": "strict"}))
    pair.validate()


def test_homeolog_cannot_be_called_from_subgenome_alone():
    pair = HomologyEvidence(pair_id="p1", ref_id="R", candidate_id="C",
                            subgenome="A", relation_label="putative_homeolog")
    pair.add(EvidenceItem(kind="subgenome", value={"subgenome_a": "A",
                                                   "subgenome_b": "C"}))
    with pytest.raises(EvidenceError, match="基因树或共线性"):
        pair.validate()
    pair.add(EvidenceItem(kind="synteny", value={"block_id": "S1"}))
    pair.validate()


def test_no_unified_score_in_serialized_output(tmp_path: Path):
    pair = HomologyEvidence(pair_id="p1", ref_id="R", candidate_id="C",
                            relation_label="strict_rbh",
                            provenance={"Source_Run": "run1"})
    pair.add(EvidenceItem(kind="sequence", value={"bitscore": 500.0}))
    pair.add(EvidenceItem(kind="rbh", value={"rbh_class": "strict"}))
    paths = write_bundle(EvidenceBundle([pair]), tmp_path / "out")
    report = json.loads(paths["report"].read_text(encoding="utf-8"))
    forbidden = {"score", "confidence", "confidence_score", "unified_score", "weight"}
    for p in report["pairs"]:
        for bucket in (p, p["provenance"], *p["evidence"].values()):
            assert not (set(bucket) & forbidden)
    # 原始 bitscore 是方法自己的数值，允许保留；统一分数不允许。
    assert report["pairs"][0]["evidence"]["sequence"]["value"]["bitscore"] == 500.0


# =============================================================================
# 2) 只读适配器
# =============================================================================
def test_family_sequence_adapter_marks_rbh_not_run(family_run: Path):
    pairs = from_family_sequence_run(family_run)
    assert len(pairs) == 1
    p = pairs[0]
    assert p.relation_label == "candidate_homolog"
    assert p.family_id == "F1"
    assert p.item("sequence").value["identity"] == 91.0
    assert p.item("rbh").status == STATUS_NOT_RUN
    assert p.item("synteny").status == STATUS_NOT_RUN


def test_family_pfam_run_is_rejected_not_mislabeled(tmp_path: Path):
    d = tmp_path / "run_pfam"
    cols = MEMBER_COLS + ["Pfam_ID", "Domain_Start", "Domain_End",
                          "Domain_Evalue", "Domain_Coverage", "Evidence_Level",
                          "Significant"]
    _write_tsv(d / "family_mode_members.tsv", cols, [{
        "Family": "Pkinase", "Protein_ID": "P_A1", "Reference_ID": "Pkinase",
        "Method": "pfam_hmm", "Pfam_ID": "PF00069.32", "Genome_ID": "GA",
    }])
    (d / "family_mode_report.json").write_text(
        json.dumps({"method": "pfam"}), encoding="utf-8")
    with pytest.raises(EvidenceError, match="Pfam/HMM 产物，尚未接入"):
        from_family_sequence_run(d)


def test_collect_and_roundtrip(family_run: Path, tmp_path: Path):
    bundle = collect_evidence([family_run])
    assert len(bundle.pairs) == 1
    assert bundle.status_counts()["rbh"][STATUS_NOT_RUN] == 1
    paths = write_bundle(bundle, tmp_path / "evidence")
    assert all(p.is_file() for p in paths.values())
    items = pd.read_csv(paths["items"], sep="\t", dtype=str, keep_default_na=False)
    assert len(items) == len(bundle.pairs) * len(EVIDENCE_KINDS)
    assert set(items["Evidence_Kind"]) == set(EVIDENCE_KINDS)
    assert "未接入" in " ".join(items["Note"].tolist())
    back = read_bundle(paths["report"])
    assert len(back.pairs) == len(bundle.pairs)
    assert back.pairs[0].to_dict() == bundle.pairs[0].to_dict()


# =============================================================================
# 3) CLI
# =============================================================================
def test_cli_evidence_writes_tables(family_run: Path, tmp_path: Path):
    out = tmp_path / "cli_evidence"
    result = runner.invoke(app, [
        "homology", "evidence", "-F", str(family_run),
        "-o", str(out),
    ])
    assert result.exit_code == 0, result.output
    assert (out / "evidence_pairs.tsv").is_file()
    assert (out / "evidence_items.tsv").is_file()
    assert (out / "evidence_report.json").is_file()
    assert "candidate 不等于确认同源" in result.output


def test_cli_evidence_requires_an_input(tmp_path: Path):
    result = runner.invoke(app, ["homology", "evidence", "-o", str(tmp_path)])
    assert result.exit_code != 0

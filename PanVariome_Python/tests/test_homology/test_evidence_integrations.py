"""Phase 4 后续：OrthoFinder 结果导入 + DIAMOND runner 的证据接入。

导入/解析用手写夹具；真实 DIAMOND 端到端单独标 slow，缺工具就跳过。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.homology.evidence import (
    EvidenceError, collect_evidence, from_diamond_run, from_orthofinder_run,
    read_bundle, run_diamond_evidence, write_bundle,
)
from panvariome.homology.evidence.diamond_rbh import HITS_COLUMNS
from panvariome.integrations import blast, diamond

runner = CliRunner()
ROOT = Path(__file__).resolve().parents[2]
PEP = ROOT / "data" / "examples" / "module_b" / "example.proteins.fasta"


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


@pytest.fixture()
def of_run(tmp_path: Path) -> Path:
    d = tmp_path / "Results_2026"
    _write(d / "Orthogroups" / "Orthogroups.tsv",
           "Orthogroup\tA\tB\nOG0000000\tG1,G2\tH1\nOG0000001\tG3\t\n")
    _write(d / "Orthogroups" / "Orthogroups.GeneCount.tsv",
           "Orthogroup\tA\tB\tTotal\nOG0000000\t2\t1\t3\nOG0000001\t1\t0\t1\n")
    _write(d / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt",
           "((A:1,B:1)root:1);\n")
    _write(d / "Gene_Trees" / "OG0000000.treefile",
           "(G1:0.1,(G2:0.2,H1:0.3):0.4);\n")
    return d


@pytest.fixture()
def diamond_run(tmp_path: Path) -> Path:
    d = tmp_path / "diamond_run"
    d.mkdir(parents=True, exist_ok=True)
    rows = [
        dict(ref_id="R1", gene_id="P_A1", rbh_class="strict", candidate_reason="",
             best_ref_id="R1", best_gene_id="P_A1", pident="99", evalue="1e-50",
             bitscore="400", qcovhsp="100", alig_length="250",
             n_ref_hits_of_gene="1", Genome_ID="GA"),
        dict(ref_id="R1", gene_id="P_C1", rbh_class="candidate",
             candidate_reason="no_reverse_hit", best_ref_id="", best_gene_id="",
             pident="90", evalue="1e-20", bitscore="250", qcovhsp="95",
             alig_length="240", n_ref_hits_of_gene="2", Genome_ID="GC"),
    ]
    pd.DataFrame(rows, columns=list(HITS_COLUMNS) + ["Genome_ID"]).to_csv(
        d / "diamond_hits.tsv", sep="\t", index=False)
    _write(d / "diamond_report.json", json.dumps({
        "tool_version": "diamond version 2.1.8",
        "params": {"evalue": 1e-5, "max_target_seqs": 0},
        "inputs": {"n_ref": 1},
    }))
    return d


# =============================================================================
# OrthoFinder 结果导入（只读）
# =============================================================================
def test_orthofinder_import_keeps_candidate_and_tree_provenance(of_run: Path):
    pairs = from_orthofinder_run(of_run)
    assert len(pairs) == 2                     # G1×H1、G2×H1；跨物种才成对
    assert {p.relation_label for p in pairs} == {"candidate_homolog"}
    assert all(p.provenance["Orthogroup_ID"] == "OG0000000" for p in pairs)
    assert all(p.item("gene_tree").status == "present" for p in pairs)
    assert all(p.item("rbh").status == "not_run" for p in pairs)
    assert "Species_Tree" in pairs[0].provenance
    assert pairs[0].pair_id.startswith("orthofinder|OG0000000|A:")


def test_orthofinder_without_gene_tree_is_not_run(of_run: Path):
    (of_run / "Gene_Trees" / "OG0000000.treefile").unlink()
    pairs = from_orthofinder_run(of_run)
    assert all(p.item("gene_tree").status == "not_run" for p in pairs)
    assert all("Species_Tree" in p.provenance for p in pairs)


def test_orthofinder_genecount_mismatch_is_rejected(of_run: Path):
    p = of_run / "Orthogroups" / "Orthogroups.GeneCount.tsv"
    p.write_text(p.read_text(encoding="utf-8").replace("2\t1\t3", "2\t9\t3"),
                 encoding="utf-8")
    with pytest.raises(EvidenceError, match="交叉校验失败"):
        from_orthofinder_run(of_run)


def test_orthofinder_pair_cap_is_recorded(of_run: Path, tmp_path: Path):
    pairs = from_orthofinder_run(of_run, max_pairs_per_og=1)
    assert len(pairs) == 1
    assert pairs[0].provenance["N_Pair_Total"] == 2
    assert "Truncation_Note" in pairs[0].provenance


def test_cli_evidence_accepts_orthofinder_run(of_run: Path, tmp_path: Path):
    out = tmp_path / "ev"
    res = runner.invoke(app, ["homology", "evidence", "-O", str(of_run), "-o", str(out)])
    assert res.exit_code == 0, res.output
    pairs = pd.read_csv(out / "evidence_pairs.tsv", sep="\t", dtype=str,
                        keep_default_na=False)
    assert len(pairs) == 2
    assert set(pairs["Source_Mode"]) == {"orthofinder-import"}


# =============================================================================
# DIAMOND 适配（读已有 hits）
# =============================================================================
def test_diamond_adapter_keeps_method_separate(diamond_run: Path):
    pairs = from_diamond_run(diamond_run)
    assert [p.relation_label for p in pairs] == ["strict_rbh", "candidate_homolog"]
    assert all(p.provenance["Method"] == "diamond_rbh" for p in pairs)
    assert all(p.item("sequence").method == "diamond_rbh" for p in pairs)
    assert pairs[0].item("sequence").value["bitscore"] == 400.0
    assert pairs[0].item("rbh").value["rbh_class"] == "strict"
    assert "qcovs_note" in pairs[0].provenance or "Qcovs_Note" in pairs[0].provenance


def test_collect_evidence_merges_all_four_sources(
        of_run: Path, diamond_run: Path):
    bundle = collect_evidence(orthofinder_runs=[of_run], diamond_runs=[diamond_run])
    assert len(bundle.pairs) == 4
    modes = {p.provenance["Source_Mode"] for p in bundle.pairs}
    assert modes == {"orthofinder-import", "diamond-evidence"}


def test_diamond_status_shape():
    st = diamond.status()
    assert set(st) >= {"name", "found", "path", "version"}
    assert st["name"] == "diamond"


def test_diamond_read_table_and_blast_adapter(tmp_path: Path):
    p = tmp_path / "hits.tsv"
    # DIAMOND --outfmt 6 不写表头；列顺序由 DIAMOND_COLS 固定。
    _write(p, "R1\tP1\t99\t100\t100\t100\t100\t1e-30\t250\n")
    df = diamond.read_table(p)
    assert list(df.columns) == list(diamond.DIAMOND_COLS)
    adapted = diamond.to_blast_table(df)
    assert list(adapted.columns) == list(blast.BLAST_COLS)
    assert adapted.iloc[0]["qcovs"] == adapted.iloc[0]["qcovhsp"] == 100.0


# =============================================================================
# 真实 DIAMOND 端到端（慢，需本机有 diamond）
# =============================================================================
@pytest.mark.slow
def test_diamond_runner_end_to_end(tmp_path: Path):
    if not PEP.is_file() or diamond.locate() is None:
        pytest.skip("示例蛋白或 DIAMOND 不可用，跳过真实端到端测试")
    out = tmp_path / "dia_e2e"
    outcome = run_diamond_evidence(PEP, PEP, out, name="Demo", threads=2, timeout=600)
    assert outcome.ok
    assert outcome.files["hits"].is_file()
    assert outcome.report["stats"]["n_hits"] > 0
    assert len(outcome.bundle.pairs) > 0
    assert {p.provenance["Method"] for p in outcome.bundle.pairs} == {"diamond_rbh"}
    files = write_bundle(outcome.bundle, out / "evidence")
    assert read_bundle(files["report"]).pairs


@pytest.mark.slow
def test_cli_diamond_evidence_end_to_end(tmp_path: Path):
    if not PEP.is_file() or diamond.locate() is None:
        pytest.skip("示例蛋白或 DIAMOND 不可用，跳过真实端到端测试")
    out = tmp_path / "cli_dia"
    res = runner.invoke(app, [
        "homology", "diamond-evidence", "-q", str(PEP), "-s", str(PEP),
        "-o", str(out), "-t", "2",
    ])
    assert res.exit_code == 0, res.output
    assert (out / "diamond_hits.tsv").is_file()
    assert (out / "evidence" / "evidence_report.json").is_file()

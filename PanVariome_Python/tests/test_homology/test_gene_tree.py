"""Phase 4：MAFFT / FAMSA 比对 runner 与 IQ-TREE gene_tree 证据。

快测用 monkeypatch 伪造外部进程，精确检查命令构造与坏输出分支；真实工具
（本机 TBtools 自带的 IQ-TREE）另以 `slow` 标记单独跑。所有测试都不联网、
不改黄金文件，也不自动升级任何关系标签。
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.core import process
from panvariome.core.exceptions import ExternalToolError, ParseError
from panvariome.homology.evidence import (
    STATUS_MISSING, STATUS_PRESENT, EvidenceBundle, EvidenceItem, HomologyEvidence,
    collect_evidence, from_iqtree_run, merge_tree_pairs, read_bundle,
)
from panvariome.integrations import famsa, iqtree, mafft
from panvariome.integrations.newick import pair_topology, parse_newick

runner = CliRunner()
FASTA = ">REF1\nMKTAYIAKQRQISFVKSHFSRQ\n>P_A1\nMKTAYIAKQRQISFVKSHFSRQ\n>P_C1\nMKTAYIAKQRQISFVKSHFSRA\n"
#: IQ-TREE 1.x 做 bootstrap 至少要求 4 条序列；真工具测试额外给一条外群。
FASTA4 = FASTA + ">OUT\nMKTAYIAKQRQISFVKSHFGKQ\n"


def _result(cmd, *, code: int = 0) -> process.RunResult:
    return process.RunResult(
        cmd=[str(x) for x in cmd], returncode=code, seconds=0.01)


# =============================================================================
# Newick 解析
# =============================================================================
def test_newick_parser_extracts_clades_and_support():
    tree = parse_newick("(A:0.1,(B:0.2,C:0.3)95:0.4)100;\n")
    assert tree.leaves == ("A", "B", "C")
    bc = [c for c in tree.clades if c.leaves == frozenset({"B", "C"})]
    assert len(bc) == 1 and bc[0].support == 95.0
    topo = pair_topology(tree, "B", "C")
    assert topo["topology"] == "sister_pair" and topo["support"] == 95.0
    assert pair_topology(tree, "B", "NOPE") is None


def test_newick_parser_rejects_broken_tree():
    with pytest.raises(ParseError):
        parse_newick("(A,(B,C)")
    with pytest.raises(ParseError):
        parse_newick("(A,A);")


# =============================================================================
# 比对 runner（伪造进程，只验证命令与落盘）
# =============================================================================
def test_mafft_runner_writes_stdout_to_output(monkeypatch, tmp_path: Path):
    src = tmp_path / "in.fasta"
    src.write_text(FASTA, encoding="utf-8")
    seen: dict[str, object] = {}

    def fake_run(cmd, **kw):
        seen["cmd"] = [str(x) for x in cmd]
        kw["stdout_path"].write_text(FASTA, encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mafft, "locate_mafft", lambda **kw: Path("mafft"))
    monkeypatch.setattr(process, "run", fake_run)
    out = tmp_path / "out" / "aln.fasta"
    run = mafft.run_alignment(src, out, strategy="linsi", threads=4)
    assert run.n_sequences == 3
    assert "--linsi" in seen["cmd"] and "--thread" in seen["cmd"]
    assert out.read_text(encoding="utf-8").startswith(">REF1")


def test_mafft_runner_rejects_bad_alignment(monkeypatch, tmp_path: Path):
    src = tmp_path / "in.fasta"
    src.write_text(FASTA, encoding="utf-8")

    def fake_run(cmd, **kw):
        kw["stdout_path"].write_text("not a fasta\n", encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mafft, "locate_mafft", lambda **kw: Path("mafft"))
    monkeypatch.setattr(process, "run", fake_run)
    with pytest.raises(ExternalToolError, match="有效比对"):
        mafft.run_alignment(src, tmp_path / "bad.fasta")


def test_famsa_runner_positional_output(monkeypatch, tmp_path: Path):
    src = tmp_path / "in.fasta"
    src.write_text(FASTA, encoding="utf-8")
    seen: dict[str, object] = {}

    def fake_run(cmd, **kw):
        seen["cmd"] = [str(x) for x in cmd]
        Path(cmd[-1]).write_text(FASTA, encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(famsa, "locate_famsa", lambda **kw: Path("famsa"))
    monkeypatch.setattr(process, "run", fake_run)
    out = tmp_path / "out" / "aln.fasta"
    run = famsa.run_alignment(src, out, threads=2)
    assert run.n_sequences == 3
    assert seen["cmd"][:3] == ["famsa", "-t", "2"]
    assert seen["cmd"][-2:] == [str(src), str(out)]


# =============================================================================
# IQ-TREE runner 与证据适配
# =============================================================================
def test_iqtree_runner_parses_treefile(monkeypatch, tmp_path: Path):
    msa = tmp_path / "aln.fasta"
    msa.write_text(FASTA, encoding="utf-8")
    seen: dict[str, object] = {}

    def fake_run(cmd, **kw):
        seen["cmd"] = [str(x) for x in cmd]
        prefix = Path(cmd[cmd.index("--prefix") + 1])
        Path(str(prefix) + ".treefile").write_text(
            "(REF1:0.1,(P_A1:0.2,P_C1:0.3)92:0.4);\n", encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(iqtree, "locate_iqtree", lambda **kw: Path("iqtree2"))
    monkeypatch.setattr(process, "run", fake_run)
    run = iqtree.run_tree(msa, tmp_path / "tree" / "t")
    assert run.tree.leaves == ("P_A1", "P_C1", "REF1")
    assert "-B" in seen["cmd"] and "--prefix" in seen["cmd"]


def test_iqtree_runner_rejects_bad_tree(monkeypatch, tmp_path: Path):
    msa = tmp_path / "aln.fasta"
    msa.write_text(FASTA, encoding="utf-8")

    def fake_run(cmd, **kw):
        prefix = Path(cmd[cmd.index("--prefix") + 1])
        Path(str(prefix) + ".treefile").write_text("(BROKEN;\n", encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(iqtree, "locate_iqtree", lambda **kw: Path("iqtree2"))
    monkeypatch.setattr(process, "run", fake_run)
    with pytest.raises(ParseError, match="无法解析"):
        iqtree.run_tree(msa, tmp_path / "bad")


@pytest.fixture()
def tree_run(tmp_path: Path) -> Path:
    d = tmp_path / "tree_run"
    d.mkdir()
    (d / "tree.treefile").write_text(
        "((REF1:0.1,P_A1:0.2)92:0.3,P_C1:0.4)100;\n", encoding="utf-8")
    (d / "gene_tree_report.json").write_text(json.dumps({
        "version": "0.16.0a1", "tool": "iqtree2", "tool_version": "IQ-TREE 2.3",
        "params": {"model": "JTT", "bootstrap": 1000, "program": "iqtree2"},
        "inputs": {"msa": "aln.fasta", "aligner": "mafft"},
        "tree_file": "tree.treefile",
    }), encoding="utf-8")
    return d


def test_tree_adapter_present_and_missing(tree_run: Path):
    pairs = [("REF1", "P_A1"), ("REF1", "NO_SUCH_LEAF")]
    out = from_iqtree_run(tree_run, pairs=pairs)
    assert len(out) == 2
    first = out[0].item("gene_tree")
    assert first.status == STATUS_PRESENT
    assert first.value["support"] == 92.0
    assert first.value["aligner"] == "mafft"
    assert out[0].relation_label == "candidate_homolog"
    second = out[1].item("gene_tree")
    assert second.status == STATUS_MISSING and second.value is None


def test_merge_tree_never_upgrades_label(tree_run: Path):
    bundle = EvidenceBundle([HomologyEvidence(
        pair_id="rbh|REF1|P_A1|GA", ref_id="REF1", candidate_id="P_A1",
        relation_label="strict_rbh",
        evidence={"rbh": EvidenceItem(
            kind="rbh", value={"rbh_class": "strict"}, method="blastp_rbh")},
    )])
    trees = from_iqtree_run(tree_run, pairs=[("REF1", "P_A1")])
    assert merge_tree_pairs(bundle, trees) == 0  # 合并进已有对，未新增
    assert bundle.pairs[0].relation_label == "strict_rbh"
    assert bundle.pairs[0].item("gene_tree").value["support"] == 92.0
    bundle.validate()


def test_collect_evidence_tree_only_creates_explicit_pairs(tree_run: Path):
    bundle = collect_evidence(gene_tree_runs=[tree_run],
                              tree_pairs=[("REF1", "P_C1")])
    assert len(bundle.pairs) == 1
    assert bundle.status_counts()["gene_tree"][STATUS_PRESENT] == 1
    assert bundle.status_counts()["synteny"]["not_run"] == 1


def test_gene_tree_evidence_cli(tree_run: Path, tmp_path: Path):
    out = tmp_path / "evidence"
    result = runner.invoke(app, [
        "homology", "gene-tree-evidence", "-T", str(tree_run),
        "--pair", "REF1=P_A1", "-o", str(out),
    ])
    assert result.exit_code == 0, result.output
    bundle = read_bundle(out / "evidence_report.json")
    assert len(bundle.pairs) == 1
    assert bundle.pairs[0].item("gene_tree").status == STATUS_PRESENT
    assert "不自动升级" in result.output


def test_align_cli_uses_selected_aligner(monkeypatch, tmp_path: Path):
    def fake_famsa(fasta, output, **kw):
        Path(output).write_text(FASTA, encoding="utf-8")
        return famsa.AlignmentRun(
            out_path=Path(output), n_sequences=3, seconds=0.01,
            returncode=0, log_path=None, params={"program": "famsa"})

    monkeypatch.setattr(famsa, "run_alignment", fake_famsa)
    monkeypatch.setattr(famsa, "version", lambda: "FAMSA 2.4.1")
    src = tmp_path / "in.fasta"
    src.write_text(FASTA, encoding="utf-8")
    out = tmp_path / "out.fasta"
    result = runner.invoke(app, [
        "homology", "align", "-f", str(src), "-o", str(out), "--aligner", "famsa"])
    assert result.exit_code == 0, result.output
    report = json.loads((tmp_path / "align_report.json").read_text(encoding="utf-8"))
    assert report["tool"] == "famsa" and report["n_sequences"] == 3


@pytest.mark.slow
def test_iqtree_real_end_to_end(tmp_path: Path):
    """真工具 E2E：本机若有 IQ-TREE 才跑，没有则跳过（不安装、不联网）。"""
    if iqtree.locate() is None:
        pytest.skip("未安装 IQ-TREE")
    msa = tmp_path / "aln.fasta"
    msa.write_text(FASTA4, encoding="utf-8")
    out = tmp_path / "tree_run"
    result = runner.invoke(app, [
        "homology", "gene-tree", "--msa", str(msa), "-o", str(out),
        "--bootstrap", "100", "-T", "1", "--aligner", "manual"])
    assert result.exit_code == 0, result.output
    report = json.loads((out / "gene_tree_report.json").read_text(encoding="utf-8"))
    assert report["n_leaves"] >= 2
    ev = runner.invoke(app, [
        "homology", "gene-tree-evidence", "-T", str(out),
        "--pair", "REF1=P_A1", "-o", str(tmp_path / "ev")])
    assert ev.exit_code == 0, ev.output

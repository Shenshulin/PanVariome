"""`homology clean` 的端到端测试。

夹具 `fixtures/mini.gff3` + `mini.pep` 是**从真实注释子集抽出来的**（`Bna_ZS11.gff3`
的前若干个基因，含 4 个多转录本基因、8 条带末端 `*` 的序列），格式与真实数据完全一致，
只是规模压到 20 个基因以便进仓库。

这里验的是「参数接得通、六个文件真写出来了、内容自洽」；解析与择优的细节规则
交给 `test_cleaning.py` 的单测。
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from panvariome.cli import app

runner = CliRunner()

FIX = Path(__file__).parent / "fixtures"
GFF = FIX / "mini.gff3"
PEP = FIX / "mini.pep"

#: 夹具规模（与生成脚本一致，改动夹具时同步改这里）
N_GENES = 20
N_TRANSCRIPTS = 24
N_MULTI_TX_GENES = 4


def _run(out_dir: Path, *extra: str):
    return runner.invoke(app, [
        "homology", "clean", "--pep", str(PEP), "--gff", str(GFF),
        "--output", str(out_dir), "--species", "MiniSp", *extra,
    ])


@pytest.fixture(scope="module")
def cleaned(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("clean") / "out"
    res = _run(out)
    assert res.exit_code == 0, res.output
    return out


# =============================================================================
# 正常路径
# =============================================================================


def test_writes_all_expected_files(cleaned):
    for name in ("cleaned_proteins.fasta", "gene_transcript_mapping.tsv",
                 "removed_transcripts.tsv", "unmapped_proteins.tsv",
                 "abnormal_sequences.tsv", "cleaning_report.html",
                 "cleaning_report.json"):
        assert (cleaned / name).is_file(), name


def test_mapping_has_one_row_per_gene(cleaned):
    lines = (cleaned / "gene_transcript_mapping.tsv").read_text(
        encoding="utf-8").splitlines()
    assert len(lines) - 1 == N_GENES
    header = lines[0].split("\t")
    for col in ("Species", "Gene_ID", "Transcript_ID", "Protein_ID",
                "Protein_Length", "Selected"):
        assert col in header
    assert all(row.split("\t")[header.index("Species")] == "MiniSp"
               for row in lines[1:])


def test_removed_lists_every_losing_transcript(cleaned):
    lines = (cleaned / "removed_transcripts.tsv").read_text(
        encoding="utf-8").splitlines()
    assert len(lines) - 1 == N_TRANSCRIPTS - N_GENES
    assert "shorter_than_longest" in (cleaned / "removed_transcripts.tsv").read_text(
        encoding="utf-8")


def test_cleaned_fasta_has_no_stop_char(cleaned):
    """夹具里有 8 条带末端 `*`，输出必须全部去掉。"""
    text = (cleaned / "cleaned_proteins.fasta").read_text(encoding="utf-8")
    assert "*" not in text
    n_headers = sum(1 for ln in text.splitlines() if ln.startswith(">"))
    assert n_headers == N_GENES


def test_fasta_sequences_match_mapping_lengths(cleaned):
    """FASTA 里的实际长度必须等于 mapping 表记录的 `Protein_Length`。"""
    text = (cleaned / "cleaned_proteins.fasta").read_text(encoding="utf-8")
    seqs: dict[str, str] = {}
    cur = None
    for ln in text.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = ""
        elif cur:
            seqs[cur] += ln.strip()

    rows = (cleaned / "gene_transcript_mapping.tsv").read_text(
        encoding="utf-8").splitlines()
    hdr = rows[0].split("\t")
    i_pid = hdr.index("Protein_ID")
    i_len = hdr.index("Protein_Length")
    for row in rows[1:]:
        f = row.split("\t")
        assert len(seqs[f[i_pid]]) == int(f[i_len]), f[i_pid]


def test_unmapped_is_header_only_when_all_matched(cleaned):
    """夹具的 PEP 与 GFF 完全配套，未映射表应只有表头 —— 不是空文件。"""
    lines = (cleaned / "unmapped_proteins.tsv").read_text(
        encoding="utf-8").splitlines()
    assert len(lines) == 1
    assert lines[0].startswith("Species\tProtein_ID")


def test_json_report_records_match_mode_and_tie_break(cleaned):
    rep = json.loads((cleaned / "cleaning_report.json").read_text(encoding="utf-8"))
    assert rep["species"] == "MiniSp"
    assert rep["matching"]["mode"] == "transcript"
    assert rep["matching"]["n_matched"] == N_TRANSCRIPTS
    assert rep["selection"]["tie_break"] == "codepoint-ascending"
    assert rep["selection"]["n_selected"] == N_GENES
    assert rep["annotation"]["n_genes"] == N_GENES
    assert rep["proteins"]["n_terminal_stop"] == 8
    # 参数必须留在报告里（任务书要求所有阈值可查）
    assert rep["params"]["tie_break"] == "codepoint-ascending"


def test_html_report_is_self_contained(cleaned):
    html = (cleaned / "cleaning_report.html").read_text(encoding="utf-8")
    assert html.startswith("<!DOCTYPE html>")
    assert "数据清洗报告" in html
    for section in ("ID 匹配", "最长转录本筛选", "告警明细", "参数记录"):
        assert section in html
    # 不引外部资源，才能离线打开
    assert "http://" not in html and "https://" not in html
    assert "<script" not in html


def test_cli_prints_summary(cleaned):
    res = _run_quick()
    assert res.exit_code == 0
    assert "数据清洗" in res.output
    assert "选出" in res.output


def _run_quick():
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        return _run(Path(d))


# =============================================================================
# 错误路径：报告仍要生成
# =============================================================================


def test_mismatched_ids_fails_but_still_writes_report(tmp_path):
    bad_pep = tmp_path / "bad.pep"
    bad_pep.write_text(">ZZZ1\nMKAV\n>ZZZ2\nWWWW\n", encoding="utf-8")
    out = tmp_path / "out"
    res = runner.invoke(app, ["homology", "clean", "--pep", str(bad_pep),
                              "--gff", str(GFF), "--output", str(out)])
    assert res.exit_code == 1
    assert (out / "cleaning_report.json").is_file()
    assert (out / "unmapped_proteins.tsv").is_file()
    rep = json.loads((out / "cleaning_report.json").read_text(encoding="utf-8"))
    assert rep["matching"]["mode"] == "none"
    assert rep["proteins"]["n_records"] == 2
    # 未映射的蛋白一条都没丢
    unm = (out / "unmapped_proteins.tsv").read_text(encoding="utf-8").splitlines()
    assert len(unm) - 1 == 2


def test_empty_gff_fails_with_message(tmp_path):
    empty = tmp_path / "empty.gff3"
    empty.write_text("##gff-version 3\n", encoding="utf-8")
    res = runner.invoke(app, ["homology", "clean", "--pep", str(PEP),
                              "--gff", str(empty), "--output", str(tmp_path / "o")])
    assert res.exit_code == 1
    assert "没有" in res.output


def test_missing_pep_file_is_rejected_by_cli(tmp_path):
    res = runner.invoke(app, ["homology", "clean", "--pep", str(tmp_path / "nope.pep"),
                              "--gff", str(GFF), "--output", str(tmp_path / "o")])
    assert res.exit_code != 0


def test_keep_internal_stop_flag_keeps_sequence(tmp_path):
    """带内部终止符的序列：默认剔除，`--keep-internal-stop` 时保留并标记。"""
    gff = tmp_path / "a.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tt\tgene\t1\t900\t.\t+\t.\tID=g1\n"
        "chr1\tt\tmRNA\t1\t900\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tt\tCDS\t1\t900\t.\t+\t0\tID=c1;Parent=t1\n",
        encoding="utf-8")
    pep = tmp_path / "a.pep"
    pep.write_text(">t1\nMKAV*GGHH\n", encoding="utf-8")

    out1 = tmp_path / "o1"
    r1 = runner.invoke(app, ["homology", "clean", "--pep", str(pep),
                             "--gff", str(gff), "--output", str(out1)])
    assert r1.exit_code == 0
    assert (out1 / "cleaned_proteins.fasta").read_text(encoding="utf-8").strip() == ""
    ab = (out1 / "abnormal_sequences.tsv").read_text(encoding="utf-8")
    assert "internal_stop" in ab

    out2 = tmp_path / "o2"
    r2 = runner.invoke(app, ["homology", "clean", "--pep", str(pep), "--gff", str(gff),
                             "--output", str(out2), "--keep-internal-stop"])
    assert r2.exit_code == 0
    text = (out2 / "cleaned_proteins.fasta").read_text(encoding="utf-8")
    assert ">t1" in text and "MKAV*GGHH" in text

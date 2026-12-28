"""Phase 4：MCScanX 共线性 runner 与 `synteny` 证据。

快测用伪造的 `.collinearity` 与伪造进程，精确检查解析、命令构造（**选项必须在
prefix 之前**）与三种状态语义；真实 MCScanX + BLAST 的端到端另以 `slow` 标记。

红线（每个测试都在守）：
* 不因为进了共线性块就把 `relation_label` 升级成 ortholog / paralog / homeolog；
* 亚基因组 / 同染色体本身不算证据；
* 「跑了但不在块里」是 `missing`（阴性），不是 `not_run`。
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.core import process
from panvariome.core.exceptions import ParseError, ToolNotFoundError
from panvariome.homology.evidence import (
    STATUS_MISSING, STATUS_NOT_RUN, STATUS_PRESENT, EvidenceBundle,
    EvidenceItem, HomologyEvidence, collect_evidence, from_mcscanx_run,
    merge_synteny_pairs, read_bundle,
)
from panvariome.integrations import mcscanx

runner = CliRunner()

COLLINEARITY = """\
############### Parameters ###############
# MATCH_SCORE: 50
# MATCH_SIZE: 3
# GAP_PENALTY: -1
# OVERLAP_WINDOW: 5
# E_VALUE: 1e-05
# MAX GAPS: 25
############### Statistics ###############
# Number of collinear genes: 5, Percentage: 62.50
# Number of all genes: 8
##########################################
## Alignment 0: score=300.0 e_value=1.2e-9 N=3 chrA&chrB plus
  0-  0:\tA1\tB1\t1e-90
  0-  1:\tA2\tB2\t2e-90
  0-  2:\tA3\tB3\t3e-90
## Alignment 1: score=120.0 e_value=4e-5 N=2 chrA&chrA minus
  1-  0:\tA5\tA7\t5e-40
  1-  1:\tA6\tA8\t6e-40
"""

GFF = """\
chrA\tA1\t1000\t1400
chrA\tA2\t2000\t2400
chrA\tA3\t3000\t3400
chrA\tA5\t5000\t5400
chrA\tA6\t6000\t6400
chrA\tA7\t7000\t7400
chrA\tA8\t8000\t8400
chrB\tB1\t1000\t1400
chrB\tB2\t2000\t2400
chrB\tB3\t3000\t3400
"""

BLAST12 = (
    "A1\tB1\t99.0\t100\t1\t0\t1\t100\t1\t100\t1e-90\t300\n"
    "A2\tB2\t98.0\t100\t2\t0\t1\t100\t1\t100\t2e-90\t290\n"
)


def _result(cmd, *, code: int = 0) -> process.RunResult:
    return process.RunResult(
        cmd=[str(x) for x in cmd], returncode=code, seconds=0.01)


@pytest.fixture()
def syn_run(tmp_path: Path) -> Path:
    """一个只读导入用的 MCScanX 运行目录（collinearity + 同前缀 gff）。"""
    d = tmp_path / "mcscanx_run"
    d.mkdir()
    (d / "run.collinearity").write_text(COLLINEARITY, encoding="utf-8")
    (d / "run.gff").write_text(GFF, encoding="utf-8")
    return d


# =============================================================================
# 解析
# =============================================================================
def test_parse_collinearity_reads_blocks_and_rows(syn_run: Path):
    blocks = mcscanx.parse_collinearity(syn_run / "run.collinearity")
    assert [b.block_id for b in blocks] == [0, 1]
    b0, b1 = blocks
    assert (b0.chr_a, b0.chr_b, b0.orientation) == ("chrA", "chrB", "plus")
    assert b0.score == 300.0 and b0.e_value == 1.2e-9 and b0.n_genes == 3
    assert [(p.gene_a, p.gene_b, p.index) for p in b0.pairs] == [
        ("A1", "B1", 0), ("A2", "B2", 1), ("A3", "B3", 2)]
    assert b0.pairs[0].evalue == 1e-90
    # 种内共线性块：两侧同一染色体、朝向 minus
    assert b1.same_chromosome is True and b1.orientation == "minus"


def test_parse_collinearity_accepts_single_hash_header(tmp_path: Path):
    """有些移植版写 `# Alignment`（单井号），不能因此漏解析。"""
    p = tmp_path / "x.collinearity"
    p.write_text("# Alignment 0: score=50 e_value=1e-3 N=1 chrA&chrB plus\n"
                 "  0-  0:\tA1\tB1\t1e-9\n", encoding="utf-8")
    blocks = mcscanx.parse_collinearity(p)
    assert len(blocks) == 1 and blocks[0].pairs[0].gene_a == "A1"


def test_parse_collinearity_empty_is_real_negative(tmp_path: Path):
    """0 个 alignment 是真实阴性结果，不是解析失败。"""
    p = tmp_path / "empty.collinearity"
    p.write_text("############### Statistics ###############\n"
                 "# Number of collinear genes: 0, Percentage: 0.00\n"
                 "# Number of all genes: 10\n"
                 "##########################################\n", encoding="utf-8")
    assert mcscanx.parse_collinearity(p) == []
    head = mcscanx.parse_header(p)
    assert head.n_all_genes == 10 and head.n_collinear_genes == 0


def test_parse_header_reads_effective_params(syn_run: Path):
    head = mcscanx.parse_header(syn_run / "run.collinearity")
    assert head.params["MATCH_SIZE"] == "3"
    assert head.params["E_VALUE"] == "1e-05"
    assert head.n_all_genes == 8


def test_parse_collinearity_missing_file(tmp_path: Path):
    with pytest.raises(ParseError):
        mcscanx.parse_collinearity(tmp_path / "nope.collinearity")


# =============================================================================
# 输入准备
# =============================================================================
def test_write_gff_sorts_by_chromosome_then_start(tmp_path: Path):
    """MCScanX 按行序给基因编号，所以必须按「染色体首见顺序 + 起点」排序。"""
    out = mcscanx.write_gff(
        [("chrB", "B2", 2000, 2400), ("chrA", "A2", 2000, 2400),
         ("chrB", "B1", 1000, 1400), ("chrA", "A1", 1000, 1400)],
        tmp_path / "x.gff")
    rows = [line.split("\t") for line in out.read_text(encoding="utf-8").splitlines()]
    assert [(r[0], r[1]) for r in rows] == [
        ("chrB", "B1"), ("chrB", "B2"), ("chrA", "A1"), ("chrA", "A2")]


def test_write_gff_rejects_duplicate_gene_names(tmp_path: Path):
    """重复基因名会让 MCScanX 编号错乱，必须显式拒绝而不是静默去重。"""
    with pytest.raises(ParseError, match="重复"):
        mcscanx.write_gff([("chrA", "G1", 1, 100), ("chrA", "G1", 200, 300)],
                          tmp_path / "x.gff")


def test_write_gff_rejects_bad_coordinates(tmp_path: Path):
    with pytest.raises(ParseError):
        mcscanx.write_gff([("chrA", "G1", "start", 100)], tmp_path / "x.gff")


def test_read_gff_rows_from_gff3_uses_gene_features(tmp_path: Path):
    p = tmp_path / "a.gff3"
    p.write_text(
        "##gff-version 3\n"
        "chr1\ttool\tgene\t10\t100\t.\t+\t.\tID=g1\n"
        "chr1\ttool\tmRNA\t10\t100\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr2\ttool\tgene\t10\t100\t.\t-\t.\tID=g2\n", encoding="utf-8")
    assert mcscanx.read_gff_rows(p) == [
        ("chr1", "g1", "10", "100"), ("chr2", "g2", "10", "100")]


def test_check_blast_table_rejects_space_separated(tmp_path: Path):
    p = tmp_path / "bad.blast"
    p.write_text("A1 B1 99 100 0 0 1 100 1 100 1e-9 200\n", encoding="utf-8")
    with pytest.raises(ParseError, match="列"):
        mcscanx.check_blast_table(p)


def test_check_blast_table_accepts_12_columns(tmp_path: Path):
    p = tmp_path / "ok.blast"
    p.write_text(BLAST12, encoding="utf-8")
    assert mcscanx.check_blast_table(p) == (2, 0)


# =============================================================================
# 命令构造（核心回归：选项必须在 prefix 之前）
# =============================================================================
def test_build_command_puts_options_before_prefix():
    """实测：`MCScanX syn -s 3` 会被静默忽略（文件头仍是默认 5）。"""
    cmd = mcscanx.build_command("MCScanX.exe", "out/run", match_size=3,
                                e_value=1e-10)
    assert cmd[-1] == "out/run", "prefix 必须是最后一个参数"
    i = cmd.index("-s")
    assert cmd[i + 1] == "3"
    assert cmd.index("-s") < cmd.index("out/run")
    assert "-a" in cmd and cmd[-2] == "-a"
    assert mcscanx.build_command("x", "p", pairwise_only=False)[-1] == "p"


def test_param_check_flags_silently_ignored_options():
    head = mcscanx.McscanxHeader(params={"MATCH_SIZE": "5", "MATCH_SCORE": "50"})
    warns = mcscanx._check_params(
        {"match_score": 50, "gap_penalty": -1, "match_size": 3, "e_value": 1e-5,
         "max_gaps": 25, "overlap_window": 5}, head)
    assert len(warns) == 1 and "MATCH_SIZE" in warns[0]


def test_run_mcscanx_uses_absolute_prefix_and_isolated_cwd(
        monkeypatch, tmp_path: Path):
    """相对前缀 + cwd 会拼成 out/out/prefix，实测报 Can't open ...。"""
    seen: dict[str, object] = {}
    gff = tmp_path / "run.gff"
    gff.write_text(GFF, encoding="utf-8")
    blast = tmp_path / "run.blast"
    blast.write_text(BLAST12, encoding="utf-8")

    def fake_run(cmd, **kw):
        seen["cmd"] = [str(c) for c in cmd]
        seen["cwd"] = kw.get("cwd")
        prefix = Path(str(cmd[-1]))
        assert prefix.is_absolute()
        prefix.with_suffix(".collinearity").write_text(COLLINEARITY, encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mcscanx, "locate_mcscanx", lambda **kw: Path("MCScanX.exe"))
    monkeypatch.setattr(mcscanx.process, "run", fake_run)
    run = mcscanx.run_mcscanx(gff, blast, tmp_path / "out", match_size=3)
    assert Path(seen["cwd"]).is_absolute()
    assert len(run.blocks) == 2
    assert run.param_warnings == []
    assert run.params["match_size"] == 3


def test_run_mcscanx_reports_missing_tool(monkeypatch, tmp_path: Path):
    (tmp_path / "run.gff").write_text(GFF, encoding="utf-8")
    (tmp_path / "run.blast").write_text(BLAST12, encoding="utf-8")

    def fake_locate(*, required: bool = False, **kw):
        if required:
            raise ToolNotFoundError("MCScanX", searched=["MCScanX"], env_vars=())
        return None

    monkeypatch.setattr(mcscanx, "locate_mcscanx", fake_locate)
    with pytest.raises(ToolNotFoundError):
        mcscanx.run_mcscanx(tmp_path / "run.gff", tmp_path / "run.blast",
                            tmp_path / "out")


def test_run_mcscanx_detects_no_output_and_bad_exit(monkeypatch, tmp_path: Path):
    (tmp_path / "run.gff").write_text(GFF, encoding="utf-8")
    (tmp_path / "run.blast").write_text(BLAST12, encoding="utf-8")
    monkeypatch.setattr(mcscanx, "locate_mcscanx", lambda **kw: Path("MCScanX.exe"))
    monkeypatch.setattr(mcscanx.process, "run", lambda cmd, **kw: _result(cmd))
    with pytest.raises(Exception, match="collinearity"):
        mcscanx.run_mcscanx(tmp_path / "run.gff", tmp_path / "run.blast",
                            tmp_path / "out")

    def fail(cmd, **kw):
        return process.RunResult(cmd=[str(c) for c in cmd], returncode=1, seconds=0.1,
                                 stderr_tail="boom")

    monkeypatch.setattr(mcscanx.process, "run", fail)
    with pytest.raises(Exception, match="MCScanX"):
        mcscanx.run_mcscanx(tmp_path / "run.gff", tmp_path / "run.blast",
                            tmp_path / "out2")


def test_run_mcscanx_rejects_when_no_genes_were_read(monkeypatch, tmp_path: Path):
    """gff 命名/格式不对时 MCScanX 静默输出 0 个基因，必须拦下而不是当阴性。"""
    (tmp_path / "run.gff").write_text(GFF, encoding="utf-8")
    (tmp_path / "run.blast").write_text(BLAST12, encoding="utf-8")

    def fake_run(cmd, **kw):
        prefix = Path(str(cmd[-1]))
        prefix.with_suffix(".collinearity").write_text(
            "# Number of collinear genes: 0, Percentage: -nan\n"
            "# Number of all genes: 0\n", encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mcscanx, "locate_mcscanx", lambda **kw: Path("MCScanX.exe"))
    monkeypatch.setattr(mcscanx.process, "run", fake_run)
    with pytest.raises(ParseError, match="没有读到任何基因"):
        mcscanx.run_mcscanx(tmp_path / "run.gff", tmp_path / "run.blast",
                            tmp_path / "out")


# =============================================================================
# 证据适配
# =============================================================================
def test_anchor_pair_becomes_present(syn_run: Path):
    got = from_mcscanx_run(syn_run, pairs=[("A1", "B1")])
    assert len(got) == 1
    pair = got[0]
    item = pair.item("synteny")
    assert item.status == STATUS_PRESENT
    v = item.value
    assert v["block_id"] == 0 and v["block_n_genes"] == 3
    assert v["chr_ref"] == "chrA" and v["chr_candidate"] == "chrB"
    assert v["same_side"] is False and v["same_chromosome"] is False
    assert v["position_delta"] == 0
    # 红线：进了块也不升级标签
    assert pair.relation_label == "candidate_homolog"


def test_reverse_order_matches_same_block(syn_run: Path):
    """候选对的 REF/CAND 顺序与块内 A/B 相反时也要命中。"""
    got = from_mcscanx_run(syn_run, pairs=[("B1", "A1")])
    item = got[0].item("synteny")
    assert item.status == STATUS_PRESENT
    assert item.value["chr_ref"] == "chrB" and item.value["chr_candidate"] == "chrA"


def test_same_side_pair_is_present_and_flagged(syn_run: Path):
    """块内同侧的两个基因（种内共线性 / 旁系同源线索）也应有证据，并明确标 same_side。"""
    got = from_mcscanx_run(syn_run, pairs=[("A5", "A6")])
    item = got[0].item("synteny")
    assert item.status == STATUS_PRESENT
    assert item.value["same_side"] is True
    assert item.value["same_chromosome"] is True
    # 同染色体 + 同侧仍然不能自动变成 paralog
    assert got[0].relation_label == "candidate_homolog"

def test_pair_in_block_but_not_anchor_is_missing(syn_run: Path):
    """A1 与 B3 各自都在块里，但不是同一锚点对 —— 不能算共线性证据。"""
    got = from_mcscanx_run(syn_run, pairs=[("A1", "B3")])
    item = got[0].item("synteny")
    assert item.status == STATUS_MISSING
    assert item.value is None
    assert "不在任何共线性块" in item.note


def test_gene_outside_input_is_missing_with_different_note(syn_run: Path):
    got = from_mcscanx_run(syn_run, pairs=[("A1", "Z9")])
    item = got[0].item("synteny")
    assert item.status == STATUS_MISSING
    assert "gff" in item.note


def test_id_map_is_explicit_not_inferred(syn_run: Path):
    """蛋白 ID 与基因 ID 不同源时必须显式给映射，不做后缀裁剪猜测。"""
    no_map = from_mcscanx_run(syn_run, pairs=[("P1", "P2")])
    assert no_map[0].item("synteny").status == STATUS_MISSING
    mapped = from_mcscanx_run(syn_run, pairs=[("P1", "P2")],
                              id_map={"P1": "A1", "P2": "B1"})
    assert mapped[0].item("synteny").status == STATUS_PRESENT
    # pair_id 仍用候选自己的 ID，映射只影响查找
    assert mapped[0].ref_id == "P1" and mapped[0].candidate_id == "P2"


def test_other_evidence_kinds_stay_not_run(syn_run: Path):
    pair = from_mcscanx_run(syn_run, pairs=[("A1", "B1")])[0]
    for kind in ("sequence", "rbh", "gene_tree", "ks", "gene_structure", "subgenome"):
        assert pair.item(kind).status == STATUS_NOT_RUN


def test_no_pairs_returns_nothing(syn_run: Path):
    """没有候选对时不能凭一个共线性块凭空造出候选关系。"""
    assert from_mcscanx_run(syn_run) == []


def test_missing_run_dir(tmp_path: Path):
    with pytest.raises(Exception, match="不存在"):
        from_mcscanx_run(tmp_path / "nope")


def test_empty_collinearity_marks_all_pairs_missing(tmp_path: Path):
    d = tmp_path / "empty_run"
    d.mkdir()
    (d / "run.collinearity").write_text(
        "# Number of collinear genes: 0, Percentage: 0.00\n"
        "# Number of all genes: 8\n", encoding="utf-8")
    (d / "run.gff").write_text(GFF, encoding="utf-8")
    got = from_mcscanx_run(d, pairs=[("A1", "B1"), ("A2", "B2")])
    assert [p.item("synteny").status for p in got] == [STATUS_MISSING, STATUS_MISSING]


def test_collect_evidence_merges_synteny_into_existing_pairs(syn_run: Path):
    """共线性要能并到已有候选对上，而不是新增一堆孤立 pair。"""
    base = EvidenceBundle()
    p = HomologyEvidence(pair_id="rbh|A1|B1|x", ref_id="A1", candidate_id="B1")
    p.add(EvidenceItem(kind="rbh", value={"rbh_class": "strict"},
                       source_run="x", method="blastp_rbh"))
    base.add(p)

    n = merge_synteny_pairs(base, from_mcscanx_run(syn_run, bundle=base))
    assert n == 0 and len(base.pairs) == 1
    assert base.pairs[0].item("synteny").status == STATUS_PRESENT
    assert base.pairs[0].item("rbh").status == STATUS_PRESENT


def test_collect_evidence_without_pairs_stays_empty(syn_run: Path):
    """只给共线性目录、没有候选对来源时不能凭空造候选关系。"""
    assert collect_evidence(mcscanx_runs=[syn_run]).pairs == []


def test_label_upgrade_requires_evidence(syn_run: Path):
    """只有亚基因组信息不得判 homeolog；有共线性证据才能填该标签。"""
    pair = from_mcscanx_run(syn_run, pairs=[("A1", "B1")])[0]
    pair.subgenome = "A"
    pair.relation_label = "putative_homeolog"
    pair.validate()  # 有 synteny present，允许

    bare = from_mcscanx_run(syn_run, pairs=[("A1", "B3")])[0]
    bare.relation_label = "putative_homeolog"
    with pytest.raises(Exception, match="基因树或共线性"):
        bare.validate()


# =============================================================================
# CLI
# =============================================================================
def test_cli_import_mode_writes_evidence(syn_run: Path, tmp_path: Path):
    out = tmp_path / "ev"
    result = runner.invoke(app, [
        "homology", "evidence", "-M", str(syn_run),
        "--pair", "A1=B1", "--pair", "A1=B3", "-o", str(out)])
    assert result.exit_code == 0, result.output
    bundle = read_bundle(out / "evidence_report.json")
    statuses = {p.candidate_id: p.item("synteny").status for p in bundle.pairs}
    assert statuses == {"B1": STATUS_PRESENT, "B3": STATUS_MISSING}


def test_cli_mcscanx_evidence_end_to_end(monkeypatch, tmp_path: Path):
    """用 12 列 blast 表 + 伪造进程跑完整命令，验证产物与报告。"""
    gff = tmp_path / "genes.gff"
    gff.write_text(GFF, encoding="utf-8")
    blast_table = tmp_path / "self.blast"
    blast_table.write_text(BLAST12, encoding="utf-8")

    def fake_run(cmd, **kw):
        prefix = Path(str(cmd[-1]))
        prefix.with_suffix(".collinearity").write_text(COLLINEARITY, encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mcscanx, "locate_mcscanx", lambda **kw: Path("MCScanX.exe"))
    monkeypatch.setattr(mcscanx.process, "run", fake_run)
    out = tmp_path / "syn"
    result = runner.invoke(app, [
        "homology", "mcscanx-evidence", "-G", str(gff), "-B", str(blast_table),
        "-p", "A1=B1", "-n", "run", "--match-size", "3", "-o", str(out)])
    assert result.exit_code == 0, result.output
    report = json.loads((out / "mcscanx_report.json").read_text(encoding="utf-8"))
    assert report["stats"]["n_blocks"] == 2
    assert report["tool"] == "MCScanX" and report["tool_version"] is None
    bundle = read_bundle(out / "evidence_report.json")
    assert bundle.pairs[0].item("synteny").status == STATUS_PRESENT
    assert "不自动升级" in result.output


def test_cli_requires_pep_or_blast(tmp_path: Path):
    gff = tmp_path / "genes.gff"
    gff.write_text(GFF, encoding="utf-8")
    result = runner.invoke(app, [
        "homology", "mcscanx-evidence", "-G", str(gff), "-o", str(tmp_path / "o")])
    assert result.exit_code == 1
    assert "pep" in result.output or "blast" in result.output


def test_cli_param_warning_is_surfaced(monkeypatch, tmp_path: Path):
    """MCScanX 忽略选项时必须在 CLI 上告警，不能静默按默认值算。"""
    gff = tmp_path / "genes.gff"
    gff.write_text(GFF, encoding="utf-8")
    blast_table = tmp_path / "self.blast"
    blast_table.write_text(BLAST12, encoding="utf-8")

    def fake_run(cmd, **kw):
        prefix = Path(str(cmd[-1]))
        # 伪造「选项被忽略」：文件头仍是 MATCH_SIZE 5
        prefix.with_suffix(".collinearity").write_text(
            COLLINEARITY.replace("MATCH_SIZE: 3", "MATCH_SIZE: 5"), encoding="utf-8")
        return _result(cmd)

    monkeypatch.setattr(mcscanx, "locate_mcscanx", lambda **kw: Path("MCScanX.exe"))
    monkeypatch.setattr(mcscanx.process, "run", fake_run)
    result = runner.invoke(app, [
        "homology", "mcscanx-evidence", "-G", str(gff), "-B", str(blast_table),
        "--match-size", "3", "-o", str(tmp_path / "o")])
    assert result.exit_code == 0, result.output
    assert "MATCH_SIZE" in result.output


# =============================================================================
# 真工具 E2E
# =============================================================================
@pytest.mark.slow
def test_real_mcscanx_end_to_end(tmp_path: Path):
    """真 MCScanX + blastp：两段同源基因座 → 一个共线性块 → synteny present。"""
    if mcscanx.locate() is None:
        pytest.skip("未安装 MCScanX")
    from panvariome.integrations import blast as blast_mod
    if blast_mod.locate_blastp(required=False) is None:
        pytest.skip("未安装 BLAST+")

    rng = random.Random(11)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    # 实测：5 个锚点时 MCScanX 仍报 0 个块，8 个才稳定出块；测试按 8 个建。
    core = ["".join(rng.choice(aa) for _ in range(120)) for _ in range(8)]
    # B 侧给一个点突变：既能命中对应的 A，又不会退化成完全相同的自命中
    mut = [s[:60] + ("A" if s[60] != "A" else "C") + s[61:] for s in core]
    fasta = tmp_path / "prot.fasta"
    fasta.write_text("".join(
        f">A{i}\n{a}\n>B{i}\n{b}\n"
        for i, (a, b) in enumerate(zip(core, mut), 1)), encoding="utf-8")
    gff = tmp_path / "genes.gff"
    rows = [("chrA", f"A{i}", 1000 * i, 1000 * i + 900) for i in range(1, len(core) + 1)]
    rows += [("chrB", f"B{i}", 1000 * i, 1000 * i + 900) for i in range(1, len(core) + 1)]
    gff.write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n",
                   encoding="utf-8")

    out = tmp_path / "syn"
    result = runner.invoke(app, [
        "homology", "mcscanx-evidence", "-G", str(gff), "-q", str(fasta),
        "-p", "A1=B1", "-p", "A1=B2", "-n", "run", "--match-size", "3", "-o", str(out)])
    assert result.exit_code == 0, result.output
    report = json.loads((out / "mcscanx_report.json").read_text(encoding="utf-8"))
    assert report["stats"]["n_blocks"] >= 1
    assert report["param_warnings"] == []
    bundle = read_bundle(out / "evidence_report.json")
    assert bundle.pairs[0].item("synteny").status == STATUS_PRESENT

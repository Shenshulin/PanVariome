"""`homology family-sequence` 的**真实 DIAMOND 端到端**测试。

不允许用模拟的比对结果宣称真实算法已通过测试。
所以这里跑本机 `diamond` 真实二进制，断言它真跑出来的数字；找不到 `diamond`
时 `skip`，绝不退回假数据。

为什么把「旁系同源保留」作为主断言
--------------------------------
新版 B1 会对每条 Reference—Target 关系独立判定 Strict RBH，但**不会删除
Non-RBH 关系**。`mini.pep` 里同一家族的 24 条高相似蛋白正好是天然样本 ——
如果实现里偷偷加了「每个参考只留 top1」，`test_paralogs_are_kept` 会立刻失败。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.homology.family import (
    EXTRA_COLUMNS, UNIFIED_COLUMNS, FamilySearchConfig, FamilySearchParams,
    ReverseSearchParams, TargetProteome, run_sequence_search,
)
from panvariome.homology.fasta import fasta_ids, subset_fasta
from panvariome.integrations import diamond

runner = CliRunner()

FIX = Path(__file__).parent / "fixtures"
PEP = FIX / "mini.pep"

#: 实测基准（diamond blastp，-evalue 1e-5 -max-target-seqs 5000）
N_REF = 4
N_TARGET = 24
N_MEMBERS = N_REF * N_TARGET   # 96：4 个参考 × 24 个目标蛋白，无 HSP 膨胀

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def diamond_path() -> Path:
    p = diamond.locate_diamond(required=False)
    if p is None:
        pytest.skip("未找到 diamond，跳过真实比对测试（设置 PANVAR_DIAMOND 后重跑）")
    return p


@pytest.fixture(scope="module")
def mini(tmp_path_factory) -> dict[str, Path]:
    """参考集（前 4 条）+ 目标物种 A（全部 24）/ B（前 12）+ 一份映射表。"""
    d = tmp_path_factory.mktemp("fs_inputs")
    ids = fasta_ids(PEP)
    ref = d / "ref4.fa"
    subset_fasta(PEP, ids[:N_REF], ref)
    spb = d / "spB.fa"
    subset_fasta(PEP, ids[:12], spb)

    # 映射表按 protein → gene 的规则造（`T0000X00` 转录本对应 `G0000X00` 基因）
    mapping = d / "mapping.tsv"
    lines = ["Species\tGene_ID\tTranscript_ID\tProtein_ID\tNotes"]
    for pid in ids:
        gene = pid.replace("T", "G", 1) if "T" in pid else pid
        lines.append(f"SpA\t{gene}\t{pid}\t{pid}\t")
    mapping.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {"dir": d, "ref": ref, "spb": spb, "mapping": mapping}


@pytest.fixture(scope="module")
def res_single(mini, diamond_path) -> object:
    """单物种：4 参考 × 24 目标。"""
    return run_sequence_search(FamilySearchConfig(
        reference=mini["ref"],
        reference_proteome=PEP,
        targets=[TargetProteome("SpA", PEP)],
        out_dir=mini["dir"] / "out_single",
        params=FamilySearchParams(
            evalue=1e-5, threads=2, family_name="DemoFamily",
            min_identity=0.0, min_qcov=0.0, min_scov=0.0, max_target_seqs=5000),
    ))


@pytest.fixture(scope="module")
def res_two(mini, diamond_path) -> object:
    """两物种 + 映射表。"""
    return run_sequence_search(FamilySearchConfig(
        reference=mini["ref"],
        reference_proteome=PEP,
        targets=[
            TargetProteome("SpA", PEP, mini["mapping"]),
            TargetProteome("SpB", mini["spb"]),
        ],
        out_dir=mini["dir"] / "out_two",
        params=FamilySearchParams(
            evalue=1e-5, threads=2, family_name="DemoFamily",
            min_identity=0.0, min_qcov=0.0, min_scov=0.0, max_target_seqs=5000),
        # 该 fixture 专门验证正向关系在反向全部合格时不被删除，显式关闭
        # 反向质量阈值并保留全部反向命中；与数据里的重复短序列无关。
        reverse_params=ReverseSearchParams(
            evalue=1e-5, max_target_seqs=5000,
            min_identity=0.0, min_qcov=0.0, min_scov=0.0),
    ))


def _read(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


# =============================================================================
# 基本结果
# =============================================================================


def test_single_species_members(res_single):
    tot = res_single.report["totals"]
    assert tot["n_reference"] == N_REF
    assert tot["n_species"] == 1
    assert tot["n_raw_hits"] == N_MEMBERS
    assert tot["n_members"] == N_MEMBERS
    assert tot["n_unique_proteins"] == N_TARGET


def test_every_reference_hits_something(res_single):
    per = res_single.report["per_species"][0]
    assert per["n_reference_hit"] == N_REF
    warnings = " ".join(res_single.report["warnings"])
    assert "反向 BLAST 未完成" not in warnings
    assert "Forward_Only" not in warnings


def test_reverse_database_uses_full_reference_proteome(res_single):
    rp = res_single.report["inputs"]["reference_proteome"]
    assert Path(rp["path"]).resolve() == PEP.resolve()
    assert rp["database_type"] == "full_reference_proteome"
    assert Path(str(rp["db_prefix"]) + ".dmnd").is_file()


def test_candidate_fasta_is_deduplicated(res_single):
    candidates = (
        Path(res_single.files["members"]).parent
        / "work" / "reverse" / "SpA" / "candidates.fasta")
    assert candidates.is_file()
    assert sum(1 for line in candidates.read_text(encoding="utf-8").splitlines()
               if line.startswith(">")) == N_TARGET


def test_missing_reference_proteome_is_rejected(mini, diamond_path):
    with pytest.raises(Exception, match="Reference Proteome"):
        run_sequence_search(FamilySearchConfig(
            reference=mini["ref"],
            targets=[TargetProteome("SpA", PEP)],
            out_dir=mini["dir"] / "out_missing_rp",
        ))


def test_paralogs_are_kept(res_single):
    """核心：每个参考命中 24 个蛋白，所有正向关系都保留。

    新版会标出 Strict_RBH，但不会把 Non-RBH 关系删掉；若混入
    「每参考只留 top1」，这里只能是 1。
    """
    m = res_single.members
    per_ref = m.groupby("Reference_ID").size()
    assert (per_ref == N_TARGET).all(), f"每个参考应命中全部目标，实际 {per_ref.to_dict()}"

    below_top = int((m["Reference_Rank"] > 1).sum())
    assert below_top == N_MEMBERS - N_REF, (
        f"rank>1 的行数应为 {N_MEMBERS - N_REF}，实际 {below_top}："
        "这些正是 B1 必须保留的旁系同源")


def test_exactly_one_rank1_per_reference(res_single):
    m = res_single.members
    rank1 = m.loc[m["Reference_Rank"] == 1]
    assert len(rank1) == N_REF
    assert rank1.groupby("Reference_ID").size().max() == 1


def test_all_rows_are_candidate_and_same_method(res_single):
    m = res_single.members
    assert set(m["Homology_Class"]) <= {"candidate", "strict_rbh"}
    # Homology_Class 必须与 RBH_Status 一致：Strict_RBH -> strict_rbh，其余 -> candidate。
    # 不假设数据一定产生 Strict_RBH（DIAMOND 与 BLAST 的命中分布不同）。
    strict = m["RBH_Status"] == "Strict_RBH"
    assert set(m.loc[strict, "Homology_Class"]) <= {"strict_rbh"}
    assert set(m.loc[~strict, "Homology_Class"]) <= {"candidate"}
    assert set(m["Method"]) == {"blastp_family"}


def test_unified_columns_written_to_tsv(res_single):
    df = _read(res_single.files["members"])
    assert list(df.columns) == list(UNIFIED_COLUMNS + EXTRA_COLUMNS)
    assert len(df) == N_MEMBERS


# =============================================================================
# 阈值链路
# =============================================================================


def test_threshold_is_really_applied(mini, diamond_path):
    """把阈值设成不可能满足的值：成员必须清零，且全部计入「被筛掉」。

    这条不依赖数据特性（fixture 里 Identity 全是 100），只验证参数真的
    传到了筛选层 —— 参数解析对了但没生效，是这类工具最常见的静默错误。
    """
    res = run_sequence_search(FamilySearchConfig(
        reference=mini["ref"],
        reference_proteome=PEP,
        targets=[TargetProteome("SpA", PEP)],
        out_dir=mini["dir"] / "out_thr",
        params=FamilySearchParams(evalue=1e-5, threads=2, min_identity=101.0),
    ))
    tot = res.report["totals"]
    assert tot["n_members"] == 0
    assert tot["n_filtered_by_threshold"] == N_MEMBERS
    assert len(res.members) == 0
    # 空结果也要写表头
    df = _read(res.files["members"])
    assert list(df.columns)[0] == "Species" and len(df) == 0


def test_threshold_flags_recorded_in_report(res_single):
    thr = res_single.report["thresholds"]
    assert thr["evalue"]["value"] == 1e-5
    assert thr["evalue"]["enabled"] is True
    assert thr["min_identity"]["enabled"] is False
    assert thr["min_identity"]["value"] == 0.0
    assert thr["max_target_seqs"]["value"] == 5000
    assert thr["max_target_seqs"]["enabled"] is True


def test_no_threshold_emits_note(res_single):
    notes = " ".join(res_single.report["notes"])
    assert "未启用任何附加阈值" in notes


# =============================================================================
# 多物种
# =============================================================================


def test_multi_species_summary(res_two):
    summ = res_two.summary
    assert list(summ["Species"]) == ["SpA", "SpB"]
    a = summ.set_index("Species").loc["SpA"]
    b = summ.set_index("Species").loc["SpB"]
    assert a["N_Unique_Proteins"] == N_TARGET
    assert b["N_Unique_Proteins"] == 12


def test_multi_species_members_tagged(res_two):
    m = res_two.members
    assert set(m["Species"]) == {"SpA", "SpB"}
    assert len(m.loc[m["Species"] == "SpA"]) == N_REF * N_TARGET
    assert len(m.loc[m["Species"] == "SpB"]) == N_REF * 12


def test_rank_restarts_per_species(res_two):
    for _, grp in res_two.members.groupby(["Species", "Reference_ID"]):
        assert (grp["Reference_Rank"] == 1).sum() == 1


def test_per_species_fasta_matches_members(res_two):
    fa = Path(res_two.files["fasta_SpA"])
    assert len(fasta_ids(fa)) == N_TARGET
    fb = Path(res_two.files["fasta_SpB"])
    assert len(fasta_ids(fb)) == 12


def test_merged_fasta_counts_all(res_two):
    merged = fasta_ids(res_two.files["fasta"])
    assert len(merged) == N_TARGET + 12


def test_cross_species_duplicate_ids_warn(res_two):
    """SpA 与 SpB 共用前 12 条记录 → 合并 FASTA 必然有同名 ID，必须告警。"""
    joined = " ".join(res_two.report["warnings"])
    assert "重复出现" in joined
    assert "by_species" in joined


# =============================================================================
# 映射表
# =============================================================================


def test_mapping_fills_gene_id(res_two):
    df = _read(res_two.files["members"])
    a = df.loc[df["Species"] == "SpA"].iloc[0]
    assert a["Gene_ID"].startswith("Bnascaffold")
    assert "G" in a["Gene_ID"]
    assert a["Transcript_ID"] == a["Protein_ID"]


def test_missing_mapping_leaves_blank(res_two):
    df = _read(res_two.files["members"])
    b = df.loc[df["Species"] == "SpB"].iloc[0]
    assert b["Gene_ID"] == ""
    assert b["Transcript_ID"] == ""


def test_mapping_absent_emits_note(res_two):
    notes = " ".join(res_two.report["notes"])
    assert "未提供 Gene/Transcript 映射表" in notes
    assert "SpB" in notes


# =============================================================================
# 报告
# =============================================================================


def test_report_json_fields(res_two):
    p = Path(res_two.files["report_json"])
    rep = json.loads(p.read_text(encoding="utf-8"))
    for k in ("module", "version", "mode", "method", "family_name",
              "elapsed_seconds", "inputs", "params", "thresholds", "tools",
              "per_species", "totals", "summary", "warnings", "notes"):
        assert k in rep, f"报告缺字段 {k}"
    assert rep["module"] == "homology.family.sequence"
    assert rep["method"] == "blastp_family"
    assert rep["params"]["max_hsps"] == 1
    assert rep["tools"]["diamond"], "必须记录 DIAMOND 版本（外部工具可追溯）"
    assert rep["tools"]["search_tool"] == "diamond blastp"
    assert rep["tools"]["diamond_columns"]


def test_reverse_defaults_reach_report_and_diamond(res_single):
    rep = res_single.report
    assert rep["thresholds"]["reverse_evalue"]["value"] == 1e-10
    assert rep["thresholds"]["reverse_evalue"]["enabled"] is True
    assert rep["thresholds"]["reverse_min_identity"]["value"] == 50.0
    assert rep["thresholds"]["reverse_min_qcov"]["value"] == 50.0
    assert rep["thresholds"]["reverse_min_scov"]["value"] == 50.0
    blast = rep["per_species"][0]["reverse_blast"]
    assert blast["params"]["evalue"] == 1e-10
    assert blast["params"]["max_target_seqs"] == 1


def test_report_records_reverse_validation(res_two):
    tot = res_two.report["totals"]
    expected_candidates = N_TARGET + N_TARGET // 2  # SpA 24 + SpB 12
    assert tot["n_forward_hits"] == N_MEMBERS + N_TARGET // 2 * N_REF
    assert tot["n_reverse_candidates"] == expected_candidates
    assert tot["n_reverse_best"] == expected_candidates
    assert tot["n_reverse_valid"] == N_MEMBERS + N_TARGET // 2 * N_REF
    assert tot["n_removed_by_reverse"] == 0
    per = res_two.report["per_species"][0]
    assert per["n_forward_hits"] == N_MEMBERS
    assert per["n_reverse_candidates"] == N_TARGET
    assert per["n_reverse_best"] == N_TARGET
    assert per["n_reverse_valid"] == N_MEMBERS
    notes = " ".join(res_two.report["notes"])
    assert "家族级反向验证" in notes
    assert "Strict_RBH" in notes


def test_report_summary_is_list_of_records(res_two):
    rep = json.loads(Path(res_two.files["report_json"]).read_text(encoding="utf-8"))
    assert isinstance(rep["summary"], list)
    assert {r["Species"] for r in rep["summary"]} == {"SpA", "SpB"}


def test_html_is_self_contained(res_two):
    """不能有外部资源 —— 否则离线打开就是一页空白。"""
    text = Path(res_two.files["report_html"]).read_text(encoding="utf-8")
    assert text.startswith("<!DOCTYPE html>")
    for bad in ("http://", "https://", "<script src", "<link rel=\"stylesheet\""):
        assert bad not in text, f"HTML 含外部引用：{bad}"
    assert "DemoFamily" in text
    assert "SpA" in text


def test_html_renders_no_hits_gracefully(mini, diamond_path):
    """零命中时报告不能说「通过」，也不能崩。"""
    res = run_sequence_search(FamilySearchConfig(
        reference=mini["ref"],
        reference_proteome=PEP,
        targets=[TargetProteome("SpA", PEP)],
        out_dir=mini["dir"] / "out_zero",
        params=FamilySearchParams(evalue=1e-5, threads=2, min_identity=101.0),
    ))
    text = Path(res.files["report_html"]).read_text(encoding="utf-8")
    assert "没有任何成员通过筛选" in text


# =============================================================================
# CLI
# =============================================================================


def test_cli_end_to_end(mini, diamond_path, tmp_path):
    out = tmp_path / "cli_out"
    res = runner.invoke(app, [
        "homology", "family-sequence",
        "--reference", str(mini["ref"]),
        "--reference-proteome", str(PEP),
        "--target", f"SpA={PEP}",
        "--target", f"SpB={mini['spb']}",
        "--mapping", f"SpA={mini['mapping']}",
        "--family-name", "CliFamily",
        "--output", str(out),
        "--threads", "2",
        "--min-identity", "0", "--min-qcov", "0", "--min-scov", "0",
        "--max-target-seqs", "5000",
    ])
    assert res.exit_code == 0, res.output
    assert "CliFamily" in res.output
    assert (out / "family_members.tsv").is_file()
    assert (out / "family_summary.tsv").is_file()
    assert (out / "family_report.html").is_file()
    assert (out / "by_species").is_dir()


def test_cli_rejects_duplicate_species(mini, diamond_path):
    res = runner.invoke(app, [
        "homology", "family-sequence",
        "--reference", str(mini["ref"]),
        "--reference-proteome", str(PEP),
        "--target", f"Sp={PEP}",
        "--target", f"Sp={mini['spb']}",
        "--output", str(mini["dir"] / "dup"),
    ])
    assert res.exit_code != 0
    assert "重复" in res.output


def test_cli_rejects_unknown_mapping_species(mini, diamond_path):
    res = runner.invoke(app, [
        "homology", "family-sequence",
        "--reference", str(mini["ref"]),
        "--reference-proteome", str(PEP),
        "--target", f"SpA={PEP}",
        "--mapping", f"Ghost={mini['mapping']}",
        "--output", str(mini["dir"] / "ghost"),
    ])
    assert res.exit_code != 0
    assert "不存在" in res.output


def test_cli_exposes_all_thresholds():
    res = runner.invoke(app, ["homology", "family-sequence", "--help"])
    assert res.exit_code == 0
    for opt in ("--max-target-seqs", "--evalue", "--threads", "--family-name",
                "--reference-proteome", "--min-identity", "--min-qcov", "--min-scov"):
        assert opt in res.output, f"缺少参数 {opt}"
    assert "1e-10" in res.output
    assert "50.0" in res.output


def test_cli_rejects_missing_reference_file(mini, diamond_path, tmp_path):
    res = runner.invoke(app, [
        "homology", "family-sequence",
        "--reference", str(tmp_path / "nope.fa"),
        "--reference-proteome", str(PEP),
        "--target", f"SpA={PEP}",
        "--output", str(tmp_path / "o"),
    ])
    # Typer 的 exists=True 会以非零退出并提示路径
    assert res.exit_code != 0

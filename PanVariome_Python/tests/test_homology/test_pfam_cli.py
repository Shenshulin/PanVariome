"""`homology family-pfam` 的**真实 HMMER 端到端**测试。

任务书第九节第 11 条：不允许用模拟结果宣称真实算法已通过测试。这里跑本机
`hmmsearch` 真实二进制（HMMER 3.4），用它真跑出来的 domtblout/tblout；找不到
二进制时 `skip`，绝不退回预置数据。

为什么用 Pkinase（PF00069）而不是自建模型
-----------------------------------------
1. 它**带 GA 阈值**（31.7），能验证 `--cut_ga` 真的生效 —— 自建模型没有 GA，
   这条路径根本走不到。
2. 目标序列是 UniProt 的真实激酶（ABL1/SRC/EGFR/AKT1/AKT3）与真实非激酶
   （胰岛素/溶菌酶/细菌蛋白），命中与不命中都是可解释的。
3. Pfam 模型与序列都随仓库固化在 `tests/golden/hmmer_fixtures/`，测试不联网。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from panvariome.cli import app
from panvariome.homology.family import (
    PfamParams, PfamSearchConfig, TargetProteome, run_pfam_search,
)
from panvariome.integrations import hmmer

runner = CliRunner()

FIX = Path(__file__).resolve().parents[1] / "golden" / "hmmer_fixtures"
PKINASE = FIX / "Pkinase.hmm"
PROTEOME = FIX / "pkinase_proteome.faa"
TESTFAM = FIX / "TestFam.hmm"
SMALL = FIX / "small_proteome.faa"

#: 实测基准：8 条蛋白里 5 条是真激酶（3 条阴性），GA 31.7
N_KINASES = 5
GA_PKINASE = 31.7

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def hmmsearch_path() -> Path:
    p = hmmer.locate_hmmsearch(required=False)
    if p is None:
        pytest.skip("未找到 hmmsearch，跳过真实 HMMER 测试"
                    "（设置 PANVAR_HMMSEARCH 后重跑）")
    return p


def _hmm_can_write(d: Path) -> bool:
    """跑一个极小任务，确认这台机器上 HMMER 能往 `d` 写输出。

    实测 HMMER 3.4 的 Windows 构建在部分目录（本机为 C: 盘任意目录）下会报
    “Failed to open ... for writing”，而 Python 同目录可写。这是二进制行为，
    不是权限问题。测试要真实执行，所以先探测、必要时换目录，而不是跳过。
    """
    try:
        hmmer.run_hmmsearch(TESTFAM, FIX / "negative.faa", d / "probe",
                            name="probe", threads=1, timeout=120)
        return True
    except Exception:
        return False


@pytest.fixture(scope="module")
def hmm_root(tmp_path_factory, request) -> Path:
    """HMMER 可写的工作根目录（优先 pytest 临时目录，受限时退到项目内）。

    退到项目内时会注册清理，避免把几十个 HMMER 输出留在仓库里。
    """
    base = tmp_path_factory.mktemp("hmmer_work")
    if _hmm_can_write(base):
        return base
    alt = Path(__file__).resolve().parents[1] / ".pytest_hmm_tmp"
    alt.mkdir(parents=True, exist_ok=True)
    if not _hmm_can_write(alt):
        pytest.skip("HMMER 在测试可用的目录里都无法写输出，跳过"
                    "（见 hmmer.run_hmmsearch 的提示）")
    import shutil

    request.addfinalizer(lambda: shutil.rmtree(alt, ignore_errors=True))
    return alt


@pytest.fixture(scope="module")
def pkinase_run(hmm_root) -> object:
    return run_pfam_search(PfamSearchConfig(
        models=[PKINASE],
        targets=[TargetProteome("Hs", PROTEOME)],
        out_dir=hmm_root / "pkinase" / "out",
        params=PfamParams(family_name="Pkinase", threads=2),
    ))


# =============================================================================
# 真实 HMMER 主链路
# =============================================================================


def test_real_hmmsearch_finds_exact_kinases(pkinase_run):
    """8 条真实蛋白里应有 5 条激酶命中，3 条阴性不命中。"""
    m = pkinase_run.members
    assert len(m) == N_KINASES
    names = set(m["Protein_ID"])
    assert "sp|P31749|AKT1_HUMAN" in names
    assert "sp|P00533|EGFR_HUMAN" in names
    # 阴性序列（胰岛素 / 溶菌酶 / 细菌蛋白）不能出现
    for neg in ("P01308", "P00698", "P0A7V8"):
        assert not any(neg in n for n in names), f"{neg} 不该命中 Pkinase"


def test_ga_threshold_was_applied(pkinase_run):
    """`--cut_ga` 必须真的传给了 HMMER，且命中分数都在 GA 之上。"""
    rep = pkinase_run.report
    assert rep["ga"]["policy"] == "auto"
    assert rep["ga"]["n_models_with_ga"] == 1
    assert rep["inputs"]["models"][0]["cut_ga"] is True
    assert rep["ga"]["applied_files"], "GA 没有生效"

    per = rep["per_search"][0]
    assert per["ga_applied"] is True
    assert per["hmmer"]["params"]["cut_ga"] is True
    # GA 模式下不能同时给 -E/--domE（HMMER 会报 incompatible options）
    assert per["hmmer"]["params"]["evalue"] is None
    assert per["hmmer"]["params"]["dom_evalue"] is None

    scores = pd.to_numeric(pkinase_run.members["Bit_Score"], errors="coerce")
    assert scores.min() >= GA_PKINASE, "有命中低于 GA 阈值却出现在结果里"


def test_unified_fields(pkinase_run):
    m = pkinase_run.members
    assert list(m.columns)[:13] == list(
        __import__("panvariome.homology.family", fromlist=["UNIFIED_COLUMNS"]).UNIFIED_COLUMNS)
    row = m[m["Protein_ID"] == "sp|P31749|AKT1_HUMAN"].iloc[0]
    assert row["Method"] == "pfam_hmm"
    assert row["Homology_Class"] == "candidate"
    assert row["Pfam_ID"] == "PF00069.32"
    assert pd.isna(row["Identity"]), "HMM 没有 identity，不能编造"
    assert row["Evidence_Level"] == "high_confidence"
    assert 149 <= int(row["Domain_Start"]) <= 151
    assert 407 <= int(row["Domain_End"]) <= 409
    assert float(row["Domain_Coverage"]) > 95.0


def test_domain_table(pkinase_run):
    d = pkinase_run.domains
    assert len(d) == N_KINASES
    assert list(d.columns) == list(
        __import__("panvariome.homology.family.pfam_search",
                   fromlist=["DOMAIN_COLUMNS"]).DOMAIN_COLUMNS)
    row = d[d["Protein_ID"] == "sp|P00519|ABL1_HUMAN"].iloc[0]
    assert int(row["Domain_Start"]) == 244
    assert int(row["Domain_End"]) == 491
    assert float(row["Domain_Coverage"]) == pytest.approx(0.9771, abs=1e-3)
    assert row["Pfam_ID"] == "PF00069.32"


def test_outputs_exist(pkinase_run):
    for key in ("members", "domains", "summary", "fasta", "report_json",
                "report_html"):
        p = pkinase_run.files[key]
        assert p.exists() and p.stat().st_size > 0, f"{key} 没写出来"
    # HTML 必须自包含
    html = pkinase_run.files["report_html"].read_text(encoding="utf-8")
    assert "<script src" not in html
    assert "http://" not in html and "https://" not in html
    rep = json.loads(pkinase_run.files["report_json"].read_text(encoding="utf-8"))
    assert rep["method"] == "pfam_hmm"
    assert rep["tools"]["hmmsearch"], "必须记录 HMMER 版本（任务书第九节第 9 条）"


def test_member_fasta_contains_members(pkinase_run):
    from panvariome.homology.fasta import fasta_ids
    ids = fasta_ids(pkinase_run.files["fasta"])
    assert len(ids) == N_KINASES
    assert set(ids) == set(pkinase_run.members["Protein_ID"])


# =============================================================================
# 无 GA / partial_domain
# =============================================================================


@pytest.fixture(scope="module")
def testfam_run(hmm_root) -> object:
    return run_pfam_search(PfamSearchConfig(
        models=[TESTFAM],
        targets=[TargetProteome("Small", SMALL)],
        out_dir=hmm_root / "testfam" / "out",
        params=PfamParams(family_name="TestFam", threads=2),
    ))


def test_model_without_ga_falls_back(testfam_run):
    """自建模型没有 GA：必须退回 -E/--domE，并在报告里说清楚。"""
    rep = testfam_run.report
    assert rep["ga"]["n_models_with_ga"] == 0
    assert rep["inputs"]["models"][0]["cut_ga"] is False
    per = rep["per_search"][0]
    assert per["ga_applied"] is False
    assert per["hmmer"]["params"]["evalue"] == pytest.approx(10.0)
    assert any("都没有 GA" in w for w in rep["warnings"])


def test_partial_domain_detected(testfam_run):
    """sp1_partial 只有 36 aa（模型 66），必须是 partial_domain 而不是 high。"""
    m = testfam_run.members
    row = m[m["Protein_ID"] == "sp1_partial"].iloc[0]
    assert row["Evidence_Level"] == "partial_domain"
    assert 50.0 < float(row["Query_Coverage"]) < 60.0

    # 多 domain 的 sp1_noise1 并集覆盖 42/66 = 63.6%，同样不够 70%
    noise = m[m["Protein_ID"] == "sp1_noise1"].iloc[0]
    assert noise["Evidence_Level"] == "partial_domain"
    assert 60.0 < float(noise["Query_Coverage"]) < 66.0

    high = m[m["Evidence_Level"] == "high_confidence"]
    assert set(high["Protein_ID"]) == {"sp1_hit1", "sp1_hit2"}


def test_partial_domain_count_in_report(testfam_run):
    tot = testfam_run.report["totals"]
    assert tot["n_partial_domain"] == 2
    assert tot["n_high_confidence"] == 2
    assert tot["n_low_confidence"] == 0


# =============================================================================
# GA 策略
# =============================================================================


def test_ignore_policy_uses_evalue(hmm_root):
    res = run_pfam_search(PfamSearchConfig(
        models=[PKINASE], targets=[TargetProteome("Hs", PROTEOME)],
        out_dir=hmm_root / "ignore",
        params=PfamParams(ga_policy="ignore", threads=2),
    ))
    per = res.report["per_search"][0]
    assert per["ga_applied"] is False
    assert per["hmmer"]["params"]["evalue"] == pytest.approx(10.0)
    # 同一批数据，ignore 模式下命中集合可以不同（报告阈值更宽），
    # 但已确认的强激酶不能消失
    assert len(res.members) >= N_KINASES - 0


def test_require_policy_rejects_model_without_ga(hmm_root):
    from panvariome.core.exceptions import PanVariomeError
    with pytest.raises(PanVariomeError):
        run_pfam_search(PfamSearchConfig(
            models=[TESTFAM], targets=[TargetProteome("Small", SMALL)],
            out_dir=hmm_root / "req",
            params=PfamParams(ga_policy="require", threads=2),
        ))


def test_multiple_species(hmm_root):
    from panvariome.homology.fasta import fasta_ids, subset_fasta
    ids = fasta_ids(PROTEOME)
    sub = hmm_root / "sub.faa"
    subset_fasta(PROTEOME, ids[:3], sub)
    res = run_pfam_search(PfamSearchConfig(
        models=[PKINASE],
        targets=[TargetProteome("A", sub), TargetProteome("B", PROTEOME)],
        out_dir=hmm_root / "multi",
        params=PfamParams(threads=2),
    ))
    assert set(res.members["Species"]) == {"A", "B"}
    assert res.report["totals"]["n_species"] == 2


# =============================================================================
# CLI
# =============================================================================


def test_cli_end_to_end(hmm_root, hmmsearch_path):
    out = hmm_root / "cli"
    res = runner.invoke(app, [
        "homology", "family-pfam",
        "--model", str(PKINASE),
        "--target", f"Hs={PROTEOME}",
        "--output", str(out),
        "--family-name", "PkinaseCLI",
        "--threads", "2",
    ])
    assert res.exit_code == 0, res.output
    assert "high_confidence" in res.output
    assert (out / "family_members.tsv").exists()
    assert (out / "domain_annotation.tsv").exists()
    rows = pd.read_csv(out / "family_members.tsv", sep="\t", keep_default_na=False)
    assert len(rows) == N_KINASES
    assert (rows["Method"] == "pfam_hmm").all()


def test_cli_rejects_duplicate_species(hmm_root, hmmsearch_path):
    res = runner.invoke(app, [
        "homology", "family-pfam",
        "--model", str(PKINASE),
        "--target", f"Hs={PROTEOME}",
        "--target", f"Hs={SMALL}",
        "--output", str(hmm_root / "dup"),
    ])
    assert res.exit_code != 0
    assert "重复" in res.output


def test_cli_reports_missing_tool(monkeypatch, tmp_path):
    """工具找不到时必须给出可操作提示，而不是 traceback。"""
    monkeypatch.setenv("PANVAR_HMMSEARCH", str(tmp_path / "nope.exe"))
    monkeypatch.setenv("HMMSEARCH_BIN", str(tmp_path / "nope.exe"))
    if hmmer.locate_hmmsearch(required=False, extra=()) is not None:
        pytest.skip("本机 PATH 上仍有 hmmsearch，无法构造「工具缺失」场景")
    res = runner.invoke(app, [
        "homology", "family-pfam",
        "--model", str(PKINASE),
        "--target", f"Hs={PROTEOME}",
        "--output", str(tmp_path / "o"),
    ])
    assert res.exit_code != 0
    assert "hmmsearch" in res.output

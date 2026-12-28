"""Module B 服务层集成测试（不依赖显示器）。

覆盖任务书要求的 12 类测试里可以直接在服务层验证的部分：
示例加载、清洗执行、择长、输入校验、缺文件、坏 GFF3、坏 FASTA、错误上报、统一汇总。
取消与导出在 `test_module_b_panels.py` 里用 offscreen Qt 验证。
"""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_b as S

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "data" / "examples" / "module_b"


class Ctx:
    """最小上下文：记录进度，不做 UI 动作。"""

    def __init__(self) -> None:
        self.steps: list[tuple[int, int, str]] = []
        self.notes: list[str] = []
        self.cancelled = False

    def step(self, done: int, total: int, text: str = "") -> None:
        self.steps.append((done, total, text))

    def note(self, text: str) -> None:
        self.notes.append(text)


# =============================================================================
# 1) 示例数据加载
# =============================================================================
def test_example_available_and_loadable():
    assert S.example_available() is True
    paths = S.load_example_paths()
    assert set(paths) == {"gff", "pep", "family_ref", "hmm"}
    for v in paths.values():
        assert Path(v).is_file()


def test_example_paths_reports_missing(monkeypatch, tmp_path):
    """示例文件缺失时要给出具体缺哪个，而不是笼统一句失败。"""
    monkeypatch.setitem(S.EXAMPLE_PATHS, "hmm", tmp_path / "nope.hmm")
    with pytest.raises(PanVariomeError, match="hmm"):
        S.load_example_paths()


# =============================================================================
# 4/5/6/7) 输入校验与坏输入
# =============================================================================
def test_validate_missing_files(tmp_path):
    problems = S.validate_inputs("clean", pep="", gff="", out_dir=str(tmp_path))
    assert any("蛋白 FASTA" in p for p in problems)
    assert any("GFF3" in p for p in problems)


def test_validate_ok_for_example(tmp_path):
    p = S.load_example_paths()
    problems = S.validate_inputs("clean", pep=p["pep"], gff=p["gff"], out_dir=str(tmp_path))
    assert problems == []


def test_validate_detects_empty_file(tmp_path):
    empty = tmp_path / "empty.faa"
    empty.write_bytes(b"")
    p = S.load_example_paths()
    problems = S.validate_inputs("clean", pep=str(empty), gff=p["gff"], out_dir=str(tmp_path))
    assert any("空文件" in x for x in problems)


def test_validate_pfam_checks_hmm(tmp_path):
    p = S.load_example_paths()
    problems = S.validate_inputs("pfam", hmm="", target=p["pep"], out_dir=str(tmp_path))
    assert any("HMM" in x for x in problems)


def test_clean_rejects_broken_gff(tmp_path):
    """坏 GFF3：不能让用户拿到「成功」的假象。"""
    bad = tmp_path / "bad.gff3"
    bad.write_text("这不是 GFF3\n随便写点什么\n", encoding="utf-8")
    p = S.load_example_paths()
    with pytest.raises(PanVariomeError):
        S.run_clean_task(Ctx(), pep=p["pep"], gff=str(bad),
                         out_dir=str(tmp_path / "out"), species="X")


def test_clean_rejects_broken_fasta(tmp_path):
    bad = tmp_path / "bad.faa"
    bad.write_text("ACGT\nACGT\n", encoding="utf-8")  # 没有 `>` 头
    p = S.load_example_paths()
    with pytest.raises(PanVariomeError):
        S.run_clean_task(Ctx(), pep=str(bad), gff=p["gff"],
                         out_dir=str(tmp_path / "out"), species="X")


def test_clean_unwritable_out_dir(tmp_path):
    blocker = tmp_path / "file.txt"
    blocker.write_text("x", encoding="utf-8")
    p = S.load_example_paths()
    with pytest.raises(PanVariomeError):
        S.run_clean_task(Ctx(), pep=p["pep"], gff=p["gff"],
                         out_dir=str(blocker / "sub"), species="X")


# =============================================================================
# 2/3) 清洗执行与择长
# =============================================================================
@pytest.fixture(scope="module")
def d_tmp():
    """项目盘上的临时目录。

    **不能用 pytest 的 tmp_path**：它落在 C://Users//...//Temp，
    而 HMMER 3.4 的 Windows 构建在部分 C 盘目录无法写输出文件
    （报 `Failed to open tabular per-seq output file`）。CLI 里已有同类提示。
    """
    root = ROOT / ".pytest_tmp"
    root.mkdir(exist_ok=True)
    d = Path(tempfile.mkdtemp(prefix="modb_", dir=root))
    yield d
    shutil.rmtree(d, ignore_errors=True)


@pytest.fixture(scope="module")
def cleaned(d_tmp):
    out = d_tmp / "clean"
    p = S.load_example_paths()
    return S.run_clean_task(Ctx(), pep=p["pep"], gff=p["gff"],
                            out_dir=str(out), species="DemoBna")


def test_clean_summary_numbers(cleaned):
    text = {k: v for k, v, _ in cleaned["summary"]}
    assert text["选出 / 落选"] == "9 / 3"
    assert text["未映射蛋白"] == "0"
    assert "transcript" in text["ID 匹配"]


def test_clean_preview_rows_limited(cleaned):
    assert cleaned["rows"] is not None
    assert cleaned["n_rows"] == 9
    assert len(cleaned["rows"]) <= S.PREVIEW_ROWS
    assert "Gene_ID" in cleaned["rows"].columns


def test_clean_outputs_exist(cleaned):
    for key in ("proteins", "mapping", "removed", "unmapped", "report_json"):
        assert Path(cleaned["files"][key]).is_file(), key


def test_clean_fasta_header_is_ascii(cleaned):
    """回归：BLAST+ 建库拒绝含中文的 defline，清洗产物必须是 ASCII。"""
    first = Path(cleaned["files"]["proteins"]).read_text(encoding="utf-8").splitlines()[0]
    assert first.startswith(">")
    assert first.isascii(), first


def test_clean_warns_on_tie_and_abnormal(cleaned):
    joined = " ".join(cleaned["warnings"])
    assert "并列" in joined
    assert "异常" in joined


# =============================================================================
# DIAMOND / HMMER 依赖的流程（工具缺失时跳过，不伪装成功）
# =============================================================================
def _has(tool: str) -> bool:
    from panvariome.integrations import diamond, hmmer

    if tool == "blast":
        return diamond.locate_diamond(required=False) is not None
    return hmmer.locate_hmmsearch(required=False) is not None


@pytest.fixture(scope="module")
def chain(cleaned):
    """清洗 → 家族 → Pfam → 汇总（通路需要 BLAST，单独测）。"""
    if not (_has("blast") and _has("hmm")):
        pytest.skip("缺少 BLAST+ 或 HMMER")
    base = Path(cleaned["files"]["proteins"]).parent
    out = base.parent
    p = S.load_example_paths()
    rp = out / "reference_proteome.fa"
    rp.write_text(Path(p["pep"]).read_text(encoding="utf-8")
                  + Path(p["family_ref"]).read_text(encoding="utf-8"),
                  encoding="utf-8")
    ctx = Ctx()
    fam = S.run_family_seq_task(
        ctx, ref=p["family_ref"], reference_proteome=str(rp),
        target=str(base / "cleaned_proteins.fasta"),
        mapping=str(base / "gene_transcript_mapping.tsv"),
        out_dir=str(out / "family"), family_name="DemoKinase",
        threads=2, species="DemoBna")
    pfam = S.run_pfam_task(
        ctx, hmm=p["hmm"], target=str(base / "cleaned_proteins.fasta"),
        mapping=str(base / "gene_transcript_mapping.tsv"),
        out_dir=str(out / "pfam"), family_name="Pkinase", threads=2,
        species="DemoBna")
    summ = S.run_summarize_task(
        ctx,
        runs=[("family", str(out / "family"), "DemoBna",
               str(base / "gene_transcript_mapping.tsv")),
              ("pfam", str(out / "pfam"), "DemoBna",
               str(base / "gene_transcript_mapping.tsv"))],
        out_dir=str(out / "summary"), family_name="DemoFamily")
    return {"family": fam, "pfam": pfam, "summary": summ}


def test_family_finds_kinases(chain):
    text = {k: v for k, v, _ in chain["family"]["summary"]}
    assert int(text["唯一成员蛋白"]) >= 3      # EGFR / ABL1 / AKT3 + 截短的 EGFR
    assert chain["family"]["n_rows"] > 0
    assert "不是严格 RBH" in " ".join(chain["family"]["warnings"])


def test_pfam_uses_ga_and_grades(chain):
    text = {k: v for k, v, _ in chain["pfam"]["summary"]}
    assert text["GA 生效"] == "是"
    assert int(text["high_confidence"]) >= 3
    assert chain["pfam"]["n_rows"] > 0


def test_summary_keeps_routes_separate(chain):
    text = {k: v for k, v, _ in chain["summary"]["summary"]}
    assert text["统一表行数"] != "0"
    # 两条路各自一行，未合并成一个数
    assert int(text["　family-sequence"]) > 0
    assert int(text["　family-pfam"]) > 0
    assert "未合成统一置信度" in " ".join(chain["summary"]["warnings"])


def test_summary_og_members_are_b1_b2_only(chain):
    text = {k: v for k, v, _ in chain["summary"]["summary"]}
    n_og = int(text["OG 输入成员"].replace(",", ""))
    n_fam = int(text["　family-sequence"].replace(",", ""))
    n_pfam = int(text["　family-pfam"].replace(",", ""))
    assert n_og == n_fam + n_pfam


# =============================================================================
# 错误上报
# =============================================================================
def test_summarize_requires_known_run_dir(tmp_path):
    with pytest.raises(PanVariomeError, match="不存在"):
        S.run_summarize_task(Ctx(), runs=[("x", str(tmp_path / "nope"), "", "")],
                             out_dir=str(tmp_path / "o"))


def test_summarize_rejects_duplicate_run_names(cleaned, tmp_path):
    d = str(Path(cleaned["files"]["proteins"]).parent.parent / "summary_run")
    # 目录不存在会先报「不存在」，这里用已存在的目录测重名
    base = str(Path(cleaned["files"]["proteins"]).parent.parent)
    with pytest.raises(PanVariomeError, match="重复"):
        S.run_summarize_task(Ctx(), runs=[("a", base, "", ""), ("a", base, "", "")],
                             out_dir=str(tmp_path / "o"))

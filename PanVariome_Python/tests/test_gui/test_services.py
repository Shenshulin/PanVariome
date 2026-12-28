"""GUI 服务层测试（不需要 QApplication，纯数据进 / 纯数据出）。

这些测试的价值：GUI 的业务链路（列文件 → 扫描 → 查询）可以在没有显示器、
没有 Qt 事件循环的环境里被验证。界面本身只做「调用 + 显示」，所以只要这一层
对，界面出问题基本只剩布局与连线。
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services


class FakeCtx:
    """最小上下文：记录进度与日志，不做任何 UI 动作。"""

    def __init__(self) -> None:
        self.progress: list[tuple[int, int, str]] = []
        self.notes: list[str] = []
        self.cancelled = False
        self._n = 0

    def step(self, done: int, total: int, text: str = "") -> None:
        self.progress.append((done, total, text))

    def note(self, text: str) -> None:
        self.notes.append(text)

    def check(self) -> None:
        self._n += 1
        if self.cancelled:
            raise AssertionError("不应在未取消时抛错")


# =============================================================================
# 找文件
# =============================================================================
def test_find_syri_files(mini_dir: Path):
    ctx = FakeCtx()
    # mini_dir: 3 个 .out（含一个空文件）+ 1 个 note.txt
    files = services.find_syri_files(ctx, directory=str(mini_dir))
    assert len(files) == 3
    assert all(f.endswith(".out") for f in files)
    assert any("匹配到 3 个文件" in n for n in ctx.notes)


def test_find_syri_files_pattern_filters(mini_dir: Path, tmp_path: Path):
    (tmp_path / "a.out").write_text("x", encoding="utf-8")
    (tmp_path / "b.txt").write_text("x", encoding="utf-8")
    files = services.find_syri_files(FakeCtx(), directory=str(tmp_path), pattern=r"\.out$")
    assert [Path(f).name for f in files] == ["a.out"]


def test_find_syri_files_recursive(tmp_path: Path):
    sub = tmp_path / "sub"
    sub.mkdir()
    (sub / "deep.out").write_text("x", encoding="utf-8")
    assert services.find_syri_files(FakeCtx(), directory=str(tmp_path)) == []
    files = services.find_syri_files(FakeCtx(), directory=str(tmp_path), recursive=True)
    assert [Path(f).name for f in files] == ["deep.out"]


def test_find_syri_files_missing_dir(tmp_path: Path):
    with pytest.raises(PanVariomeError, match="目录不存在"):
        services.find_syri_files(FakeCtx(), directory=str(tmp_path / "nope"))


def test_find_syri_files_bad_regex(tmp_path: Path):
    with pytest.raises(PanVariomeError, match="正则无效"):
        services.find_syri_files(FakeCtx(), directory=str(tmp_path), pattern="*[")


# =============================================================================
# 扫描
# =============================================================================
def test_scan_files_returns_rows_and_totals(mini_dir: Path):
    ctx = FakeCtx()
    files = services.find_syri_files(ctx, directory=str(mini_dir))
    payload = services.scan_files(ctx, files=files)

    df = payload["rows"]
    assert set(["Sample", "File", "记录", "SR", "AL", "ShV", "NOTAL", "状态"]).issubset(df.columns)
    assert len(df) == 3
    # 空文件不算失败（0 条记录），所以 failed 仍为空
    assert payload["failed"] == []
    # 7 行-2 SNP = 5；3 行-1 SNP = 2；空文件 0 → 合计 7
    assert payload["totals"]["n_records"] == 7
    assert payload["totals"]["n_files"] == 3
    # 进度必须走完，且最后一次是 total/total
    assert ctx.progress[-1][0] == ctx.progress[-1][1] == 3


def test_scan_files_reports_failure_inline(tmp_path: Path):
    """坏文件不能让整批中断：坏的那行标记失败，好的照常。"""
    good = tmp_path / "good.out"
    good.write_text(
        "chr1\t100\t110\tACGT\tACG\tchr1\t100\t102\ta1\tp1\tDEL\t-\n", encoding="utf-8")
    bad = tmp_path / "bad.out"
    bad.write_bytes(b"\x00\x01\x02 not a tsv\n")

    payload = services.scan_files(FakeCtx(), files=[str(good), str(bad)])
    assert len(payload["rows"]) == 2
    statuses = list(payload["rows"]["状态"])
    assert any(s == "OK" or s.startswith("OK") for s in statuses)
    assert any(s.startswith("失败") for s in statuses)


def test_scan_files_empty_list():
    with pytest.raises(PanVariomeError, match="没有可扫描"):
        services.scan_files(FakeCtx(), files=[])


def test_scan_files_respects_cancel(mini_dir: Path):
    ctx = FakeCtx()
    files = services.find_syri_files(ctx, directory=str(mini_dir))
    ctx.cancelled = True
    with pytest.raises(Exception) as ei:
        services.scan_files(ctx, files=files)
    assert "取消" in str(ei.value)


# =============================================================================
# 查询
# =============================================================================
@pytest.fixture()
def tiny_db(tmp_path: Path) -> Path:
    """手搭一个最小库，避免依赖 268 MB 的真实库。"""
    db = tmp_path / "tiny.db"
    con = sqlite3.connect(db)
    con.executescript(
        """
        CREATE TABLE gene (gene TEXT NOT NULL, chr TEXT NOT NULL,
                           start INTEGER NOT NULL, end INTEGER NOT NULL, strand TEXT);
        CREATE TABLE cds (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE utr5 (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE utr3 (gene TEXT, chr TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE sv (sample TEXT NOT NULL, chr TEXT, start INTEGER, end INTEGER,
                         type TEXT NOT NULL, class TEXT NOT NULL, len REAL, id TEXT);
        CREATE TABLE sv_detail (sample TEXT, chr TEXT, start INTEGER, end INTEGER, type TEXT, len REAL);
        INSERT INTO gene VALUES ('G1', 'chr1', 1000, 2000, '+');
        INSERT INTO cds  VALUES ('G1', 'chr1', 1000, 2000, '+');
        INSERT INTO sv VALUES ('S1', 'chr1', 1500, 1600, 'DEL', 'ShV', 100, 'd1');
        INSERT INTO sv VALUES ('S2', 'chr1', 3000, 3100, 'INS', 'ShV', 100, 'i1');
        """
    )
    con.commit()
    con.close()
    return db


def test_query_genes_hits(tiny_db: Path):
    ctx = FakeCtx()
    payload = services.query_genes(ctx, db_path=str(tiny_db), genes=["G1"], flank=0)
    assert payload["n_found"] == 1
    assert len(payload["hits"]) == 1
    assert payload["hits"].iloc[0]["Sample"] == "S1"
    assert payload["not_found"] == []


def test_query_genes_not_found_is_not_error(tiny_db: Path):
    """基因查不到是正常输入结果，不应抛异常（用户可能只是拼错了 ID）。"""
    payload = services.query_genes(FakeCtx(), db_path=str(tiny_db), genes=["NOPE"], flank=0)
    assert payload["n_found"] == 0
    assert payload["not_found"] == ["NOPE"]
    assert payload["hits"] is None


def test_query_genes_empty_input(tiny_db: Path):
    with pytest.raises(PanVariomeError, match="至少一个基因"):
        services.query_genes(FakeCtx(), db_path=str(tiny_db), genes=["  "])


def test_query_genes_missing_db(tmp_path: Path):
    with pytest.raises(PanVariomeError, match="数据库不存在"):
        services.query_genes(FakeCtx(), db_path=str(tmp_path / "nope.db"), genes=["G1"])


def test_query_genes_flank_expands_window(tiny_db: Path):
    """flank 放大后，3000bp 处的第二个 SV 也能进窗口。"""
    payload = services.query_genes(FakeCtx(), db_path=str(tiny_db), genes=["G1"], flank=1500)
    assert len(payload["hits"]) == 2


# =============================================================================
# Module B 工具状态
# =============================================================================
def test_b_tool_status_shape():
    df = services.b_tool_status(FakeCtx())
    assert list(df.columns) == ["工具", "套件", "用途", "状态", "版本", "路径"]
    assert len(df) == len(services.B_TOOLS)
    assert set(df["状态"]).issubset({"可用", "未找到"})

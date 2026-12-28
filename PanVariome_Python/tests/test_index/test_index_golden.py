"""与 R 版 `gb_build_index()` 的逐表比对（真实 2 个样本 + 真实注释）。

黄金值由 `tests/golden/make_golden_index.R` 用 R 版真实实现生成：R 建一次临时库，
把每张表按「SQL 文本序 + 固定格式化」算 md5 后删库，仓库里只留 JSON。

比对范围是**全表逐字节**（不是行数或求和）：12 张表任一行的任一列变化都会被发现，
包括浮点分位数（`%.6f`）、`sv_detail` 的 NULL、`sv_shared` 的 `COUNT(DISTINCT sample)`。
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
from _digest import FLOATS, TABLES, table_digest  # noqa: E402

from panvariome.sv import gff as sv_gff  # noqa: E402
from panvariome.sv.index import build_index  # noqa: E402

pytestmark = [pytest.mark.golden, pytest.mark.slow]

R_OUT_DIR = Path(r"D:\syri\syri_out")


@pytest.fixture(scope="module")
def built(golden_index: dict, tmp_path_factory: pytest.TempPathFactory):
    """按黄金值的同一组输入建一次库（模块内共享，避免重复 30 s）。"""
    db = tmp_path_factory.mktemp("py_index") / "index.db"
    gff_file = R_OUT_DIR / golden_index["gff_file"]
    sources = [R_OUT_DIR / s["file"] for s in golden_index["sources"]]
    ann = sv_gff.read_gff(gff_file)
    assert ann.ok, ann.msg
    res = build_index(sources, db, samples=golden_index["samples"], gff=ann,
                      gff_path=gff_file, drop_snp=True)
    assert res.ok, res.message
    return res, db


def test_sources_unchanged(golden_index: dict):
    """源文件变了就必须重新生成黄金值，而不是让测试「差不多通过」。"""
    gff_file = R_OUT_DIR / golden_index["gff_file"]
    expect = [(gff_file, golden_index["gff_size"], golden_index["gff_mtime"])]
    for spec in golden_index["sources"]:
        expect.append((R_OUT_DIR / spec["file"], spec["size"], spec["mtime"]))
    for path, size, mtime in expect:
        assert path.exists(), f"源文件缺失：{path}"
        assert path.stat().st_size == size, f"{path.name} 大小变了，请重新生成黄金值"
        assert int(path.stat().st_mtime) == int(mtime), f"{path.name} mtime 变了，请重新生成黄金值"


def test_build_numbers_match(built, golden_index: dict):
    res, _ = built
    gold = golden_index["build"]
    assert res.n_samples == len(golden_index["samples"])
    assert res.n_total == gold["n_total"]
    assert res.n_genes == gold["n_genes"]
    assert res.n_shared == gold["n_shared"]
    assert res.n_distinct == gold["n_distinct"]
    assert res.n_coord == gold["n_coord"]
    assert res.n_snp == gold["n_snp"]


@pytest.mark.parametrize("table", sorted(TABLES))
def test_table_digest_matches(built, golden_index: dict, table: str):
    _, db = built
    conn = sqlite3.connect(db)
    try:
        got = table_digest(conn, table)
    finally:
        conn.close()
    gold = golden_index["tables"][table]
    assert got["n"] == gold["n"], f"{table} 行数不一致"
    assert got["md5"] == gold["md5"], f"{table} 内容不一致（行序或某列取值不同）"


def test_meta_matches(built, golden_index: dict):
    _, db = built
    conn = sqlite3.connect(db)
    try:
        meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
    finally:
        conn.close()
    for key, value in golden_index["meta"].items():
        assert meta.get(key) == value, f"meta.{key} 不一致"


def test_schema_is_r_compatible(built):
    """表名、列序、索引名必须与 R 版库一致，否则既有查询会静默失配。"""
    _, db = built
    conn = sqlite3.connect(db)
    try:
        tables = {r[0] for r in conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")}
        assert {"sv", "sv_detail", "gene", "cds", "utr5", "utr3", "agg_sample",
                "agg_sample_type_chr", "agg_sample_type_len", "agg_sample_len",
                "sv_shared", "sharing_hist", "meta"} <= tables
        assert list(conn.execute("PRAGMA table_info(sv)").fetchall())[0][1] == "sample"
        cols = [r[1] for r in conn.execute("PRAGMA table_info(sv)")]
        assert cols == ["sample", "chr", "start", "end", "type", "class", "len", "id"]
        idx = {r[1] for r in conn.execute("PRAGMA index_list(sv)")}
        assert {"idx_sv_chr", "idx_sv_sample", "idx_sv_len"} <= idx
    finally:
        conn.close()


def test_float_format_registry_is_complete():
    """浮点列必须登记在 FLOATS 里，否则 md5 会按整数格式化而「恰好相等」。"""
    for table, cols in FLOATS.items():
        assert set(cols) <= set(TABLES[table])

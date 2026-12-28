"""只读数据库访问测试（`R/query.R::gb_open_db` / `gb_meta`）。

真实库缺失时自动跳过（见 `tests/conftest.py`），不伪造库结构。
"""

from __future__ import annotations

import sqlite3

import pytest

from panvariome.core import database as DB
from panvariome.core.exceptions import DatabaseError
from panvariome.core.models import KNOWN_TABLES, META_KEYS, REQUIRED_TABLES


def test_missing_file_raises(tmp_path):
    with pytest.raises(DatabaseError, match="不存在"):
        DB.connect_readonly(tmp_path / "nope.db")


def test_directory_raises(tmp_path):
    with pytest.raises(DatabaseError, match="目录"):
        DB.connect_readonly(tmp_path)


def test_non_sqlite_file_raises(tmp_path):
    bad = tmp_path / "fake.db"
    bad.write_text("this is not a sqlite file", encoding="utf-8")
    with pytest.raises(DatabaseError):
        DB.connect_readonly(bad)


def test_real_db_schema(real_db):
    with DB.open_db(real_db) as conn:
        tables = DB.list_tables(conn)
        # 14 张表全部存在（本地版全量口径，含 sv_detail 的 AL 块）
        for name in KNOWN_TABLES:
            assert name in tables, f"缺表 {name}"
        assert len(tables) == 14


def test_real_db_meta(real_db):
    with DB.open_db(real_db) as conn:
        meta = DB.read_meta(conn)
    assert len(meta) == 18
    assert set(META_KEYS) <= set(meta)
    assert DB.meta_int(meta, "n_samples") == 15
    assert DB.meta_int(meta, "n_total_sv") == 902_841
    assert DB.meta_int(meta, "n_shared_sv") == 135_391
    assert DB.meta_int(meta, "n_genes") == 100_919


def test_real_db_compatible(real_db):
    with DB.open_db(real_db) as conn:
        assert DB.check_compatibility(conn) == []


def test_readonly_enforced(real_db):
    # 即使上层代码写错，SQLite 层也必须拒绝写入
    with DB.open_db(real_db) as conn:
        with pytest.raises(sqlite3.OperationalError):
            conn.execute("CREATE TABLE should_not_exist (a INTEGER)")


def test_missing_required_table(tmp_path):
    p = tmp_path / "partial.db"
    conn = sqlite3.connect(p)
    conn.execute("CREATE TABLE sv (sample TEXT)")
    conn.commit()
    conn.close()
    with pytest.raises(DatabaseError, match="缺"):
        DB.connect_readonly(p)


def test_table_counts_skips_heavy_tables(real_db):
    with DB.open_db(real_db) as conn:
        counts = DB.table_counts(conn)
    # 只跳过 sv / sv_shared（全量库上 count(*) 要几十秒）；sv_detail 与 cds 直接数
    assert "sv" not in counts and "sv_shared" not in counts
    assert counts["gene"] == 100_919
    assert counts["cds"] > 0 and counts["sv_detail"] > 0
    assert counts["cds"] == 526_075


def test_meta_int_bad_value_defaults():
    assert DB.meta_int({"x": "12"}, "x") == 12
    assert DB.meta_int({"x": ""}, "x", default=7) == 7
    assert DB.meta_int({}, "x", default=7) == 7
    assert DB.meta_int({"x": "abc"}, "x", default=-1) == -1


def test_db_summary_uses_meta_for_heavy_tables(real_db):
    info = DB.db_summary(real_db)
    assert info["size_mb"] > 0
    counts = info["counts"]
    assert counts["sv"] == 902_841        # 来自 meta.n_total_sv
    assert counts["sv_detail"] == 1_578_598
    assert info["problems"] == []


def test_required_tables_constant():
    assert REQUIRED_TABLES == ("sv", "sv_detail", "gene", "meta")

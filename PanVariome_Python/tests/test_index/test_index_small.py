"""建库流程的结构与聚合口径（小样本，固定内容）。

重点覆盖四件容易错的事：
1. SNP 只留计数、不写行（`GB_DROP_SNP` 口径）；
2. 无坐标记录（B 侧未比对区）保留入库，但不进 `n_coord` / 聚合坐标表；
3. 共享 SV = 位置 + 长度 + 类型严格相等，私有数由「有坐标数 - 共享贡献」反推；
4. 目标库已存在时默认拒绝覆盖（R 版会静默删除重建）。
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest

from panvariome.sv import gff as G
from panvariome.sv.index import EDITIONS, build_index

#: 小样本：DEL / INS / SNP×2 / INV / NOTAL / TRANS / INVAL(AL)
ROWS = (
    ("chr1", "100", "110", "ACGTACGTAC", "ACG", "chr1", "100", "102", "a1", "p1", "DEL", "-"),
    ("chr1", "200", "200", "A", "AAAAAA", "chr1", "200", "205", "a2", "p2", "INS", "-"),
    ("chr1", "300", "300", "A", "T", "chr1", "300", "300", "a3", "p3", "SNP", "-"),
    ("chr2", "500", "500", "A", "T", "chr2", "500", "500", "a4", "p4", "SNP", "-"),
    ("chr1", "400", "450", "-", "-", "chr1", "400", "450", "a5", "p5", "INV", "-"),
    ("-", "-", "-", "-", "-", "chr1", "900", "1000", "a6", "p6", "NOTAL", "-"),
    ("chr1", "600", "620", "-", "-", "chr1", "600", "620", "a7", "p7", "TRANS", "-"),
    ("chr1", "700", "760", "-", "-", "chr1", "700", "760", "a8", "p8", "INVAL", "-"),
)

GFF_ROWS = (
    "##gff-version 3",
    "chr1\tt\tgene\t90\t130\t.\t+\t.\tID=g1",
    "chr1\tt\tCDS\t100\t110\t.\t+\t0\tID=cds1;Parent=g1",
    "chr2\tt\tgene\t450\t560\t.\t-\t.\tID=g2",
)


def write_out(path: Path, rows=ROWS) -> Path:
    path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def mini(tmp_path: Path) -> tuple[Path, Path, Path]:
    out = write_out(tmp_path / "zs_DEMOsyri.out")
    gff = tmp_path / "ref.gff3"
    gff.write_text("\n".join(GFF_ROWS) + "\n", encoding="utf-8")
    return out, gff, tmp_path / "index.db"


def _q(db: Path, sql: str) -> list[tuple]:
    conn = sqlite3.connect(db)
    try:
        return conn.execute(sql).fetchall()
    finally:
        conn.close()


def test_basic_build(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([out], db, gff=ann, gff_path=gff)
    assert res.ok, res.message
    assert res.n_samples == 1
    assert res.n_total == 6          # 8 行 - 2 条 SNP
    assert res.n_snp == 2
    assert res.n_genes == 2
    assert res.n_coord == 5          # NOTAL 无坐标
    assert res.n_distinct == 5
    assert res.n_shared == 0
    assert db.exists()

    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == 6
    # SNP 行确实没写进来，但 agg 里留了条数
    assert _q(db, "SELECT n_SNP, n_total FROM agg_sample") == [(2, 6)]
    # 无坐标记录保留，chr/start/end 为 NULL
    assert _q(db, "SELECT chr, start, end FROM sv WHERE type='NOTAL'") == [(None, None, None)]
    # 明细：SR + AL + NOTAL（默认 local 口径），不含 ShV
    types = {r[0] for r in _q(db, "SELECT DISTINCT Type FROM sv_detail")}
    assert types == {"INV", "TRANS", "INVAL", "NOTAL"}
    assert _q(db, "SELECT * FROM sharing_hist") == [(1, 5)]


def test_shared_sv_needs_two_samples(mini, tmp_path: Path):
    """同一条 SV 出现在两个样本里才算共享；私有数由 n_coord - 共享贡献反推。"""
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    second = write_out(tmp_path / "zs_SECONDsyri.out")
    res = build_index([out, second], db, samples=["S1", "S2"], gff=ann, gff_path=gff)
    assert res.ok
    # 两个样本的 5 条有坐标记录完全一致 → 5 条共享、无私有
    assert res.n_shared == 5
    assert res.n_coord == 10
    assert res.n_distinct == 5
    assert _q(db, "SELECT n_samples, COUNT(*) FROM sv_shared GROUP BY n_samples") == [(2, 5)]
    assert _q(db, "SELECT n_samples, n_distinct FROM sharing_hist ORDER BY n_samples") == [
        (1, 0), (2, 5)
    ]


def test_private_count_is_coord_minus_shared(mini, tmp_path: Path):
    """第二个样本只有前 3 行 → 部分共享，私有数 = 有坐标总数 - 共享记录贡献。"""
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    second = write_out(tmp_path / "zs_PARTsyri.out", ROWS[:3])   # DEL + INS + SNP(丢)
    res = build_index([out, second], db, samples=["S1", "S2"], gff=ann, gff_path=gff)
    assert res.ok
    assert res.n_shared == 2
    assert res.n_coord == 7
    private = 7 - 2 * 2
    assert _q(db, "SELECT n_distinct FROM sharing_hist WHERE n_samples=1") == [(private,)]
    assert res.n_distinct == private + 2


def test_keep_snp(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([out], db, gff=ann, gff_path=gff, drop_snp=False)
    assert res.ok
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == 8
    assert _q(db, "SELECT n_total, n_SNP FROM agg_sample") == [(8, 2)]
    assert _q(db, "SELECT value FROM meta WHERE key='drop_snp'") == [("0",)]


def test_edition_online_drops_al(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([out], db, gff=ann, gff_path=gff, edition="online")
    assert res.ok
    types = {r[0] for r in _q(db, "SELECT DISTINCT Type FROM sv_detail")}
    assert "INVAL" not in types and "INV" in types
    assert _q(db, "SELECT value FROM meta WHERE key='detail_types'") == [
        (",".join(EDITIONS["online"]),)
    ]


def test_no_gff_builds_sv_only(mini):
    out, _gff, db = mini
    res = build_index([out], db, gff=None)
    assert res.ok
    assert res.n_genes == 0
    assert _q(db, "SELECT COUNT(*) FROM gene")[0][0] == 0
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == 6


def test_refuse_overwrite(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    assert build_index([out], db, gff=ann).ok
    second = build_index([out], db, gff=ann)
    assert second.ok is False
    assert "already exists" in second.message
    # 原库没被动过
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == 6


def test_overwrite_with_flag(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    assert build_index([out], db, gff=ann).ok
    res = build_index([out], db, gff=ann, overwrite=True)
    assert res.ok
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == 6


def test_missing_file_returns_not_ok(tmp_path: Path):
    res = build_index([tmp_path / "nope.out"], tmp_path / "x.db")
    assert res.ok is False
    assert "not found" in res.message
    assert not (tmp_path / "x.db").exists()


def test_empty_paths_returns_not_ok(tmp_path: Path):
    res = build_index([], tmp_path / "x.db")
    assert res.ok is False
    assert not (tmp_path / "x.db").exists()


def test_sample_names_default_and_unique(mini, tmp_path: Path):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    copy = tmp_path / "other" / "zs_DEMOsyri.out"
    copy.parent.mkdir()
    copy.write_bytes(out.read_bytes())
    res = build_index([out, copy], db, gff=ann)   # 同名文件在两个目录
    assert res.ok
    assert res.samples == ("DEMO", "DEMO.1")
    assert _q(db, "SELECT sample FROM agg_sample ORDER BY sample") == [("DEMO",), ("DEMO.1",)]


def test_unknown_edition(mini):
    out, _gff, db = mini
    res = build_index([out], db, edition="demo")
    assert res.ok is False
    assert "edition" in res.message


def test_indexes_and_meta(mini):
    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    res = build_index([out], db, gff=ann, gff_path=gff)
    assert res.ok
    idx = {r[0] for r in _q(db, "SELECT name FROM sqlite_master WHERE type='index'")}
    assert {"idx_sv_chr", "idx_sv_sample", "idx_sv_len", "idx_gene_id",
            "idx_gene_chr", "idx_detail_sm", "idx_shared_n", "idx_shared_chr"} <= idx
    meta = dict(_q(db, "SELECT key, value FROM meta"))
    for key in ("n_samples", "n_total_sv", "n_genes", "n_shared_sv", "n_distinct_sv",
                "chr_list", "n_snp", "drop_snp"):
        assert key in meta
    assert meta["chr_list"] == "chr1,chr2"
    assert meta["n_total_sv"] == "6"


def test_compare_db_script_reports_identical(mini):
    """`scripts/compare_db.py` 是排查「两个库到底哪张表不一样」的工具，先确认它自己能用。"""
    import subprocess
    import sys

    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    assert build_index([out], db, gff=ann, gff_path=gff).ok
    script = Path(__file__).resolve().parents[2] / "scripts" / "compare_db.py"
    proc = subprocess.run(
        [sys.executable, str(script), str(db), str(db), "--tables", "sv,gene,cds"],
        capture_output=True, text=True, encoding="utf-8",
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "全部一致" in proc.stdout


def test_compare_db_script_detects_difference(mini, tmp_path: Path):
    """**必须能报出差异** —— 否则「全部一致」这句话就没有意义。"""
    import subprocess
    import sys

    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    assert build_index([out], db, gff=ann, gff_path=gff).ok
    altered = tmp_path / "altered.db"
    altered.write_bytes(db.read_bytes())
    conn = sqlite3.connect(altered)
    conn.execute("UPDATE sv SET len = len + 0.5 WHERE id = 'a1'")
    conn.commit()
    conn.close()

    script = Path(__file__).resolve().parents[2] / "scripts" / "compare_db.py"
    proc = subprocess.run(
        [sys.executable, str(script), str(db), str(altered), "--tables", "sv"],
        capture_output=True, text=True, encoding="utf-8",
    )
    assert proc.returncode == 1
    assert "DIFF" in proc.stdout


def test_built_db_has_no_schema_problems(mini):
    """建出来的库不应报结构问题 —— `demo_file` 是分发版遗留的可选表，缺了不算错。"""
    from panvariome.core import database as DB

    out, gff, db = mini
    ann = G.read_gff(gff, use_cache=False)
    assert build_index([out], db, gff=ann, gff_path=gff).ok
    with DB.open_db(db) as conn:
        problems = DB.check_compatibility(conn)
    assert problems == [], problems
    assert not any("demo_file" in p for p in problems)


# =============================================================================
# SyRI 批次 → 索引（Flet「Open SV Analysis」路径）
# =============================================================================
def test_batch_index_uses_explicit_labels_and_online_edition(tmp_path: Path):
    """两个 Query 的产物都叫 samplesyri.out：必须用 Query label，不能变成 sample.1。"""
    from panvariome.flet_app.sv_page import build_batch_index

    out_root = tmp_path / "batch"
    entries = []
    for label, rows in (("G1", ROWS), ("G2", ROWS[:3])):
        out_dir = out_root / label
        out_dir.mkdir(parents=True)
        write_out(out_dir / "samplesyri.out", rows)
        entries.append({"label": label, "out": str(out_dir),
                        "prefix": "sample", "status": "SUCCESS"})
    # 失败 Query 的目录里即使有 .out 也不能进索引
    failed = out_root / "FAILED"
    failed.mkdir(parents=True)
    write_out(failed / "samplesyri.out")
    entries.append({"label": "FAILED", "out": str(failed),
                    "prefix": "sample", "status": "FAILED"})

    res = build_batch_index(entries, out_root)
    assert res.ok, res.message
    assert res.n_samples == 2
    assert res.samples == ("G1", "G2")
    assert res.db_path == out_root / "_panvariome" / "sv_index.sqlite"

    samples = {r[0] for r in _q(res.db_path, "SELECT DISTINCT sample FROM sv")}
    assert samples == {"G1", "G2"}
    # edition=online：明细只留 SR / NOTAL，不含 AL（INVAL）
    types = {r[0] for r in _q(res.db_path, "SELECT DISTINCT Type FROM sv_detail")}
    assert "INVAL" not in types and "NOTAL" in types
    assert _q(res.db_path, "SELECT value FROM meta WHERE key='edition'") == [("online",)]


def test_batch_index_accepts_explicit_uploaded_out_path(tmp_path: Path):
    from panvariome.flet_app.sv_page import build_batch_index

    out_root = tmp_path / "batch"
    upload = tmp_path / "external" / "foo.out"
    upload.parent.mkdir(parents=True)
    write_out(upload, ROWS)
    entries = [
        {"label": "foo", "out": str(upload.parent), "prefix": "",
         "path": str(upload), "status": "SUCCESS", "source": "upload"},
        {"label": "G1", "out": str(tmp_path / "unused"), "prefix": "sample",
         "status": "SUCCESS"},
    ]
    res = build_batch_index(entries, out_root)
    assert res.ok, res.message
    assert res.samples == ("foo",)
    samples = {r[0] for r in _q(res.db_path, "SELECT DISTINCT sample FROM sv")}
    assert samples == {"foo"}


def test_batch_index_skips_failed_explicit_path(tmp_path: Path):
    from panvariome.flet_app.sv_page import build_batch_index

    upload = tmp_path / "foo.out"
    write_out(upload, ROWS)
    res = build_batch_index([
        {"label": "foo", "out": str(upload.parent), "prefix": "",
         "path": str(upload), "status": "FAILED"},
    ], tmp_path / "out")
    assert res.ok is False


def test_batch_index_missing_output_returns_not_ok(tmp_path: Path):
    from panvariome.flet_app.sv_page import build_batch_index

    res = build_batch_index(
        [{"label": "G1", "out": str(tmp_path / "nowhere"),
          "prefix": "sample", "status": "SUCCESS"}], tmp_path / "out")
    assert res.ok is False
    assert not (tmp_path / "out" / "_panvariome" / "sv_index.sqlite").exists()


def test_batch_index_falls_back_to_user_cache_on_db_path_error(
        tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv.index import IndexBuildResult

    out_root = tmp_path / "project" / "sv_results"
    out_dir = out_root / "G1"
    out_dir.mkdir(parents=True)
    write_out(out_dir / "samplesyri.out")
    entries = [{"label": "G1", "out": str(out_dir),
                "prefix": "sample", "status": "SUCCESS"}]

    real_build = sv_page.sv_index.build_index
    calls: list[Path] = []

    def fake_build(*, db_path, **kwargs):
        calls.append(Path(db_path))
        if len(calls) == 1:
            return IndexBuildResult(
                ok=False, db_path=Path(db_path),
                message="Could not open index database: project path (unable to open database file)")
        return real_build(db_path=db_path, **kwargs)

    cache_root = tmp_path / "cache"
    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: cache_root)
    monkeypatch.setattr(sv_page.sv_index, "build_index", fake_build)

    res = sv_page.build_batch_index(entries, out_root)
    assert res.ok, res.message
    assert len(calls) == 2
    assert calls[0] == sv_page.project_sv_index_path(out_root)
    assert calls[1] == cache_root / "sv_index" / calls[1].parent.name / "sv_index.sqlite"
    assert res.db_path == calls[1]
    assert "User cache" in res.message
    assert res.db_path.is_file()


def test_batch_index_does_not_retry_on_data_error(tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv.index import IndexBuildResult

    out_root = tmp_path / "out"
    out_dir = out_root / "G1"
    out_dir.mkdir(parents=True)
    write_out(out_dir / "samplesyri.out")
    entries = [{"label": "G1", "out": str(out_dir),
                "prefix": "sample", "status": "SUCCESS"}]

    calls: list[Path] = []

    def fake_build(*, db_path, **kwargs):
        calls.append(Path(db_path))
        return IndexBuildResult(ok=False, db_path=Path(db_path),
                                message="解析 .out 失败：字段不足")

    monkeypatch.setattr(sv_page.sv_index, "build_index", fake_build)
    res = sv_page.build_batch_index(entries, out_root)
    assert res.ok is False
    assert "解析 .out 失败" in res.message
    assert len(calls) == 1


def test_discover_sv_index_prefers_project_over_user_cache(tmp_path: Path,
                                                           monkeypatch):
    from panvariome.flet_app import sv_page

    out_root = tmp_path / "project" / "sv_results"
    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: tmp_path / "cache")
    project_db = sv_page.project_sv_index_path(out_root)
    cache_db = sv_page.user_sv_index_path(out_root)
    for path in (project_db, cache_db):
        path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(path)
        try:
            conn.execute("CREATE TABLE IF NOT EXISTS t(x INT)")
            conn.commit()
        finally:
            conn.close()

    assert sv_page.discover_sv_index(out_root) == project_db
    project_db.unlink()
    assert sv_page.discover_sv_index(out_root) == cache_db



def test_batch_index_falls_back_to_project_backup_when_cache_denied(
        tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv.index import IndexBuildResult

    out_root = tmp_path / "project" / "sv_results"
    out_dir = out_root / "G1"
    out_dir.mkdir(parents=True)
    write_out(out_dir / "samplesyri.out")
    entries = [{"label": "G1", "out": str(out_dir),
                "prefix": "sample", "status": "SUCCESS"}]

    real_build = sv_page.sv_index.build_index
    calls: list[Path] = []

    def fake_build(*, db_path, **kwargs):
        calls.append(Path(db_path))
        if len(calls) < 3:
            return IndexBuildResult(
                ok=False, db_path=Path(db_path),
                message=f"Could not prepare index database path: {db_path} (PermissionError WinError 5)")
        return real_build(db_path=db_path, **kwargs)

    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: tmp_path / "cache")
    monkeypatch.setattr(sv_page.sv_index, "build_index", fake_build)
    res = sv_page.build_batch_index(entries, out_root)
    assert res.ok, res.message
    assert len(calls) == 3
    assert calls[0] == sv_page.project_sv_index_path(out_root)
    assert calls[1] == sv_page.user_sv_index_path(out_root)
    assert calls[2] == sv_page.project_backup_sv_index_path(out_root)
    assert "Project backup directory" in res.message
    assert res.db_path.is_file()


def test_batch_index_last_fallback_to_app_dir(tmp_path: Path, monkeypatch):
    from panvariome.flet_app import sv_page
    from panvariome.sv.index import IndexBuildResult

    out_root = tmp_path / "project" / "sv_results"
    out_dir = out_root / "G1"
    out_dir.mkdir(parents=True)
    write_out(out_dir / "samplesyri.out")
    entries = [{"label": "G1", "out": str(out_dir),
                "prefix": "sample", "status": "SUCCESS"}]

    real_build = sv_page.sv_index.build_index
    calls: list[Path] = []

    def fake_build(*, db_path, **kwargs):
        calls.append(Path(db_path))
        if len(calls) < 4:
            return IndexBuildResult(
                ok=False, db_path=Path(db_path),
                message=f"Could not prepare index database path: {db_path} (PermissionError WinError 5)")
        return real_build(db_path=db_path, **kwargs)

    monkeypatch.setattr(sv_page.apppaths, "cache_dir", lambda: tmp_path / "cache")
    monkeypatch.setattr(sv_page.apppaths, "app_dir", lambda: tmp_path / "app")
    monkeypatch.setattr(sv_page.sv_index, "build_index", fake_build)
    res = sv_page.build_batch_index(entries, out_root)
    assert res.ok, res.message
    assert len(calls) == 4
    assert calls[3] == sv_page.app_sv_index_path(out_root)
    assert "App directory" in res.message
    assert res.db_path.is_file()


def test_build_index_uses_memory_temp_store_and_cache(tmp_path: Path, monkeypatch):
    """冻结 EXE 的大索引不能依赖临时目录，排序必须走内存。"""
    import panvariome.sv.index as index_mod

    class ConnProxy:
        def __init__(self, conn):
            object.__setattr__(self, "_conn", conn)

        def execute(self, *args, **kwargs):
            seen.append(str(args[0]))
            return self._conn.execute(*args, **kwargs)

        def executemany(self, *args, **kwargs):
            return self._conn.executemany(*args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._conn, name)

        def __setattr__(self, name, value):
            setattr(self._conn, name, value)

    out = tmp_path / "mem.sqlite.out"
    write_out(out)
    db = tmp_path / "mem.sqlite"
    real_connect = sqlite3.connect
    seen: list[str] = []
    monkeypatch.setattr(index_mod.sqlite3, "connect",
                        lambda path: ConnProxy(real_connect(path)))
    res = index_mod.build_index([out], db_path=db)
    assert res.ok, res.message
    assert any("temp_store = MEMORY" in sql for sql in seen)
    assert any("cache_size = -262144" in sql for sql in seen)


def _write_simple_gff(path: Path, chr_name: str = "chr1", gene: str = "gA") -> Path:
    path.write_text(
        "##gff-version 3\n"
        f"{chr_name}\tt\tgene\t90\t130\t.\t+\t.\tID={gene}\n"
        f"{chr_name}\tt\tCDS\t100\t110\t.\t+\t0\tID=cds1;Parent={gene}\n",
        encoding="utf-8",
    )
    return path


def test_validate_gff_checks_chromosome_match(tmp_path: Path):
    from panvariome.sv.index import validate_gff

    gff = _write_simple_gff(tmp_path / "ok.gff3", "chr1")
    ok = validate_gff(gff, sv_chromosomes={"chr1", "chr2"})
    assert ok.ok is True and ok.matched_chrs == ("chr1",)
    bad = validate_gff(gff, sv_chromosomes={"scaffoldA01"})
    assert bad.ok is False
    assert "do not match" in bad.message
    assert "scaffoldA01" in bad.message


def test_update_gff_annotation_replaces_only_annotation_tables(tmp_path: Path):
    from panvariome.sv.gff import read_gff
    from panvariome.sv.index import update_gff_annotation

    out = tmp_path / "batch.out"
    write_out(out)
    gff1 = _write_simple_gff(tmp_path / "one.gff3", "chr1", "g1")
    gff2 = tmp_path / "two.gff3"
    gff2.write_text(
        "##gff-version 3\n"
        "chr1\tt\tgene\t90\t230\t.\t+\t.\tID=g1\n"
        "chr1\tt\tgene\t500\t600\t.\t-\t.\tID=g2\n"
        "chr1\tt\tCDS\t100\t110\t.\t+\t0\tID=c1;Parent=g1\n"
        "chr1\tt\tCDS\t520\t560\t.\t-\t0\tID=c2;Parent=g2\n",
        encoding="utf-8",
    )
    db = tmp_path / "sv.sqlite"
    res = build_index([out], db, samples=["S1"], gff=read_gff(gff1), gff_path=gff1)
    assert res.ok, res.message
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] > 0
    sv_before = _q(db, "SELECT COUNT(*) FROM sv")[0][0]

    upd = update_gff_annotation(db, gff2)
    assert upd.ok, upd.message
    assert upd.n_genes == 2
    assert _q(db, "SELECT COUNT(*) FROM gene")[0][0] == 2
    assert _q(db, "SELECT COUNT(*) FROM cds")[0][0] == 2
    assert _q(db, "SELECT COUNT(*) FROM sv")[0][0] == sv_before
    meta = dict(_q(db, "SELECT key, value FROM meta"))
    assert meta["n_genes"] == "2"
    assert meta["gff_path"] == "uploaded:two.gff3"
    assert "chr1" in meta["chr_list"]


def test_update_gff_annotation_rejects_mismatch_and_keeps_old(tmp_path: Path):
    from panvariome.sv.gff import read_gff
    from panvariome.sv.index import update_gff_annotation

    out = tmp_path / "batch.out"
    write_out(out)
    gff_ok = _write_simple_gff(tmp_path / "ok.gff3", "chr1", "g_old")
    gff_bad = _write_simple_gff(tmp_path / "bad.gff3", "chrX", "g_new")
    db = tmp_path / "sv.sqlite"
    assert build_index([out], db, samples=["S1"], gff=read_gff(gff_ok),
                       gff_path=gff_ok).ok
    upd = update_gff_annotation(db, gff_bad)
    assert upd.ok is False
    assert "do not match" in upd.message
    assert _q(db, "SELECT gene FROM gene") == [("g_old",)]
    meta = dict(_q(db, "SELECT key, value FROM meta"))
    assert meta["n_genes"] == "1"

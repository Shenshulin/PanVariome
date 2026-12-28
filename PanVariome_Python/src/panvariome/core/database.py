"""SQLite 只读访问与 schema 检查。

R 源：`R/query.R::gb_open_db` / `gb_meta` / `gb_detail`、`R/upload_index.R::.GB_INDEX_DDL`。

两条硬约束
----------
1. **只读**：一律以 URI `?mode=ro` 打开，并额外 `PRAGMA query_only=ON`。
   即使上层代码误写 INSERT，也会在 SQLite 层被拒绝，不会污染 268 MB / 3.8 GB 的原库。
2. **不猜结构**：库里的表名、列名、索引名一律现场 `PRAGMA` 读出来，再与
   `core.models.KNOWN_TABLES` 对照；对不上就报 `DatabaseError`，不静默降级 ——
   旧库与在线版库的列差异（如 `sv_detail` 是否含 AL）必须显式暴露。
"""

from __future__ import annotations

import sqlite3
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator

from panvariome.core.exceptions import DatabaseError
from panvariome.core.models import KNOWN_INDEXES, KNOWN_TABLES, OPTIONAL_TABLES, REQUIRED_TABLES
from panvariome.logging import get_logger

log = get_logger(__name__)


# -----------------------------------------------------------------------------
# 连接
# -----------------------------------------------------------------------------

def _readonly_uri(path: Path) -> str:
    """把本地路径转成 SQLite 可识别的只读 URI。

    用 `Path.as_uri()` 而不是手拼字符串：Windows 盘符冒号、中文目录、空格都会被正确转义，
    手拼 `file:{p}?mode=ro` 在 `D:\\` 或带空格路径上会失败。
    """
    return f"{path.resolve().as_uri()}?mode=ro"


def connect_readonly(path: str | Path) -> sqlite3.Connection:
    """以只读方式打开 SQLite 库。

    Raises
    ------
    DatabaseError
        文件不存在、不是 SQLite 文件、或缺少必需表。
    """
    p = Path(path)
    if not p.exists():
        raise DatabaseError(f"数据库不存在：{p}")
    if p.is_dir():
        raise DatabaseError(f"路径是目录而不是数据库文件：{p}")

    try:
        conn = sqlite3.connect(_readonly_uri(p), uri=True)
    except sqlite3.Error as exc:  # pragma: no cover - 只在极端环境触发
        raise DatabaseError(f"打开数据库失败：{p}（{exc}）") from exc

    conn.row_factory = sqlite3.Row
    try:
        conn.execute("PRAGMA query_only = ON")
        # 触发一次真实读，确认这不是「改了扩展名的空文件」
        conn.execute("SELECT count(*) FROM sqlite_master").fetchone()
    except sqlite3.DatabaseError as exc:
        conn.close()
        raise DatabaseError(f"不是有效的 SQLite 数据库：{p}（{exc}）") from exc

    missing = [t for t in REQUIRED_TABLES if not _table_exists(conn, t)]
    if missing:
        conn.close()
        raise DatabaseError(
            f"数据库缺少必需的表：{', '.join(missing)}（{p}）。"
            f"请确认这是 PanVariome/gene_browser 建出的库。"
        )
    return conn


@contextmanager
def open_db(path: str | Path) -> Iterator[sqlite3.Connection]:
    """上下文管理的只读连接，退出时关闭。"""
    conn = connect_readonly(path)
    try:
        yield conn
    finally:
        conn.close()


# -----------------------------------------------------------------------------
# 结构读取
# -----------------------------------------------------------------------------

def _table_exists(conn: sqlite3.Connection, name: str) -> bool:
    row = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ? LIMIT 1", (name,)
    ).fetchone()
    return row is not None


def list_tables(conn: sqlite3.Connection) -> list[str]:
    """按名称排序列出所有用户表（排除 `sqlite_*` 内部表）。"""
    rows = conn.execute(
        "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%' "
        "ORDER BY name"
    ).fetchall()
    return [r["name"] for r in rows]


def table_columns(conn: sqlite3.Connection, table: str) -> list[dict[str, object]]:
    """`PRAGMA table_info` 的结构化结果。

    注意 SQLite 的动态类型：`sv_shared.n_samples` 由 `CREATE TABLE AS SELECT` 生成，
    声明类型为空字符串（Q3），读取时按 INTEGER 处理。
    """
    rows = conn.execute(f'PRAGMA table_info("{table}")').fetchall()
    return [
        {
            "name": r["name"],
            "type": (r["type"] or "").upper(),
            "notnull": bool(r["notnull"]),
            "default": r["dflt_value"],
            "pk": bool(r["pk"]),
        }
        for r in rows
    ]


def inspect_schema(conn: sqlite3.Connection) -> dict[str, list[str]]:
    """表名 -> 列名列表。"""
    return {t: [c["name"] for c in table_columns(conn, t)] for t in list_tables(conn)}


def list_indexes(conn: sqlite3.Connection) -> list[str]:
    rows = conn.execute(
        "SELECT name FROM sqlite_master WHERE type = 'index' AND name NOT LIKE 'sqlite_%' "
        "ORDER BY name"
    ).fetchall()
    return [r["name"] for r in rows]


def table_counts(
    conn: sqlite3.Connection, tables: list[str] | tuple[str, ...] | None = None
) -> dict[str, int]:
    """各表行数。

    默认只跳过大表 `sv`（全量库 3247 万行，`count(*)` 要几十秒）与 `sv_shared`，
    其余表（含 `sv_detail` / `cds`）直接 `count(*)`；大表的行数由 `db_summary()`
    从 `meta` 的预聚合值回填。
    """
    heavy = {"sv", "sv_shared"}
    targets = list(tables) if tables is not None else [t for t in list_tables(conn) if t not in heavy]
    out: dict[str, int] = {}
    for t in targets:
        if not _table_exists(conn, t):
            continue
        out[t] = int(conn.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0])
    return out


def read_meta(conn: sqlite3.Connection) -> dict[str, str]:
    """`meta` 表 -> dict。值一律按字符串返回（与 R 版 `as.list(m$value)` 一致）。"""
    rows = conn.execute("SELECT key, value FROM meta").fetchall()
    return {str(r["key"]): "" if r["value"] is None else str(r["value"]) for r in rows}


def meta_int(meta: dict[str, str], key: str, default: int | None = None) -> int | None:
    """把 meta 里的字符串安全转成整数（R 版到处 `as.integer(meta$n_total_sv)`）。"""
    raw = meta.get(key)
    if raw is None or raw == "":
        return default
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        log.warning("meta[%s] 不是整数：%r，按 %s 处理", key, raw, default)
        return default


# -----------------------------------------------------------------------------
# 兼容性检查
# -----------------------------------------------------------------------------

def check_compatibility(conn: sqlite3.Connection) -> list[str]:
    """对照 `KNOWN_TABLES` 检查结构，返回人类可读的问题清单（空 = 兼容）。

    只做「列名集合」比对，不校验顺序与类型：SQLite 的列顺序在 `CREATE TABLE AS SELECT`
    之后不可控，且 R 版查询一律按列名取数。
    """
    problems: list[str] = []
    actual = inspect_schema(conn)

    for table, expected in KNOWN_TABLES.items():
        if table not in actual:
            # `demo_file` 是分发版遗留的可选表（build_index 不建），缺了不算问题
            if table not in OPTIONAL_TABLES:
                problems.append(f"缺表：{table}")
            continue
        missing = [c for c in expected if c not in actual[table]]
        if missing:
            problems.append(f"表 {table} 缺列：{', '.join(missing)}")

    extra_tables = sorted(set(actual) - set(KNOWN_TABLES))
    if extra_tables:
        log.debug("库里有 KNOWN_TABLES 之外的附加表：%s", ", ".join(extra_tables))

    idx = set(list_indexes(conn))
    for name in KNOWN_INDEXES:
        if name not in idx:
            problems.append(f"缺索引：{name}（查询会变慢，但不影响结果）")

    n_samples = meta_int(read_meta(conn), "n_samples")
    if n_samples is not None and n_samples <= 0:
        problems.append(f"meta.n_samples 异常：{n_samples}")

    return problems


def db_summary(path: str | Path, *, with_counts: bool = True) -> dict[str, object]:
    """一次性摘要：路径/大小/表/索引/meta/行数，供 `db-info` 命令与 doctor 使用。"""
    p = Path(path)
    with open_db(p) as conn:
        meta = read_meta(conn)
        summary: dict[str, object] = {
            "path": str(p),
            "size_mb": round(p.stat().st_size / 1024 ** 2, 1),
            "tables": list_tables(conn),
            "indexes": list_indexes(conn),
            "meta": meta,
            "problems": check_compatibility(conn),
        }
        if with_counts:
            # 大表用 meta 的预聚合值，避免在全量库上 count(*) 卡住
            counts = table_counts(conn)
            for key, mkey in (
                ("sv", "n_total_sv"),
                ("sv_detail", "n_detail"),
                ("sv_shared", "n_shared_sv"),
                ("gene", "n_genes"),
            ):
                if key not in counts:
                    value = meta_int(meta, mkey)
                    if value is not None:
                        counts[key] = value
            summary["counts"] = counts
    return summary


__all__ = [
    "connect_readonly", "open_db", "list_tables", "table_columns", "inspect_schema",
    "list_indexes", "table_counts", "read_meta", "meta_int", "check_compatibility",
    "db_summary",
]

"""建库黄金比对用的摘要工具（测试专用，不进入运行时）。

口径必须与 `tests/golden/make_golden_index.R` 完全一致，否则 md5 永远对不上：

1. **行序**由 SQL 的 `ORDER BY CAST(col AS TEXT), ...` 决定 —— 两边跑同一条 SQL，
   不受各自语言 locale 的字符串排序影响；
2. **内容**逐列格式化成字符串：浮点 `%.6f`、整数 `%.0f`、缺失 `NA`、文本原样；
3. **md5** 对「制表符分隔、无表头、每行以 \\n 结尾」的整段文本取。

这样一条记录里任何一位变化都会改变 md5，而 JSON 里只存几百字节。
"""

from __future__ import annotations

import hashlib
import sqlite3
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

#: 表 -> 列（顺序必须与 R 脚本的 TABLES 一致）
TABLES: dict[str, tuple[str, ...]] = {
    "sv": ("sample", "chr", "start", "end", "type", "class", "len", "id"),
    "sv_detail": ("sample", "ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB",
                  "ID", "Parent", "Type", "DupType"),
    "gene": ("gene", "chr", "start", "end", "strand"),
    "cds": ("chr", "start", "end"),
    "utr5": ("chr", "start", "end"),
    "utr3": ("chr", "start", "end"),
    "agg_sample": ("sample", "n_total", "n_SR", "n_AL", "n_ShV", "n_NOTAL", "n_SNP"),
    "agg_sample_type_chr": ("sample", "class", "type", "chr", "n"),
    "agg_sample_type_len": ("sample", "type", "n", "min", "q1", "median", "q3", "max", "total_bp"),
    "agg_sample_len": ("sample", "n", "p0", "p10", "p25", "p50", "p75", "p90", "p100"),
    "sv_shared": ("chr", "start", "end", "type", "len", "n_samples"),
    "sharing_hist": ("n_samples", "n_distinct"),
}

#: 需要按 `%.6f` 输出的浮点列
FLOATS: dict[str, tuple[str, ...]] = {
    "sv": ("len",),
    "agg_sample_type_len": ("min", "q1", "median", "q3", "max", "total_bp"),
    "agg_sample_len": ("p0", "p10", "p25", "p50", "p75", "p90", "p100"),
    "sv_shared": ("len",),
}


def _fmt_columns(
    df: pd.DataFrame,
    cols: Sequence[str],
    floats: Sequence[str],
    formats: Mapping[str, str] | None = None,
) -> pd.DataFrame:
    fmt = formats or {}
    out: dict[str, list[str]] = {}
    for c in cols:
        v = df[c]
        if c in fmt:
            # 跨数量级的列（P 值、效应量）用 "%.8g" 这类格式，逐位对齐 C 的 printf
            out[c] = ["NA" if pd.isna(x) else fmt[c] % float(x) for x in v]
        elif c in floats:
            out[c] = ["NA" if pd.isna(x) else f"{float(x):.6f}" for x in v]
        elif pd.api.types.is_bool_dtype(v):
            # R 的 `as.character(TRUE)` 是 "TRUE"，不是 Python 的 "True"
            out[c] = ["NA" if pd.isna(x) else ("TRUE" if bool(x) else "FALSE") for x in v]
        elif pd.api.types.is_numeric_dtype(v):
            out[c] = ["NA" if pd.isna(x) else f"{float(x):.0f}" for x in v]
        else:
            out[c] = ["NA" if x is None or (isinstance(x, float) and x != x) else str(x) for x in v]
    return pd.DataFrame(out, columns=list(cols))


def table_digest(
    conn: sqlite3.Connection,
    table: str,
    cols: Sequence[str] | None = None,
    floats: Sequence[str] | None = None,
) -> dict[str, object]:
    """返回 `{"n": 行数, "md5": 摘要或 None}`。"""
    cols = tuple(cols or TABLES[table])
    floats = tuple(floats if floats is not None else FLOATS.get(table, ()))
    order = ", ".join(f'CAST("{c}" AS TEXT)' for c in cols)
    select = ", ".join(f'"{c}"' for c in cols)
    df = pd.read_sql_query(f"SELECT {select} FROM {table} ORDER BY {order}", conn)
    fmt = _fmt_columns(df, cols, floats)
    if len(fmt) == 0:
        return {"n": 0, "md5": None}
    text = "\n".join("\t".join(row) for row in fmt.itertuples(index=False, name=None)) + "\n"
    return {"n": len(fmt), "md5": hashlib.md5(text.encode("utf-8")).hexdigest()}


def all_digests(db_path: str, tables: Mapping[str, Sequence[str]] | None = None) -> dict[str, dict]:
    spec = tables or TABLES
    out: dict[str, dict] = {}
    conn = sqlite3.connect(db_path)
    try:
        for name in spec:
            out[name] = table_digest(conn, name)
    finally:
        conn.close()
    return out


def frame_digest(
    df: pd.DataFrame | None,
    cols: Sequence[str] | None = None,
    floats: Sequence[str] = (),
    formats: Mapping[str, str] | None = None,
) -> dict[str, object]:
    """内存 DataFrame 的摘要，口径与 `make_golden_query.R::md5_df` 一致。

    与 `table_digest()` 的区别只在行序来源：这里按「格式化后的整行文本」排序
    （R 侧是 `order(key, method="radix")` = C 序），不依赖 SQL 的 ORDER BY。
    """
    if df is None or len(df) == 0:
        return {"n": 0, "md5": None, "cols": list(cols or [])}
    cols = list(cols or df.columns)
    fmt = _fmt_columns(df, cols, floats, formats)
    keys = fmt.agg("\u0001".join, axis=1).to_numpy()
    order = np.argsort(keys, kind="mergesort")      # 字符串按码位/字节序 = C 序
    fmt = fmt.iloc[order].reset_index(drop=True)
    text = "\n".join("\t".join(row) for row in fmt.itertuples(index=False, name=None)) + "\n"
    return {
        "n": len(fmt),
        "md5": hashlib.md5(text.encode("utf-8")).hexdigest(),
        "cols": list(cols),
    }


__all__ = ["TABLES", "FLOATS", "table_digest", "all_digests", "frame_digest"]

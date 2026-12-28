#!/usr/bin/env python
"""逐表比对两个 PanVariome 索引库（例如 R 版建的 vs Python 版建的）。

用法:
    py -3.12 scripts/compare_db.py <A.db> <B.db> [--tables sv,sv_detail,...]

为什么不是「行数相等就算通过」：行数相同、内容错位（列错位、NULL 变 0、
浮点被截断）在页面上几乎看不出来，但每一条查询结果都会错。这里对**每一行**
做一次 md5 再求和（不排序，因此不受两边排序规则影响），任何一位变化都会翻车。

浮点统一 `%.6f`、整数 `%.0f`、缺失写 `NA`，与 `tests/golden/make_golden_index.R`
的格式化口径一致；文本按原样（含大小写与空格）。
"""

from __future__ import annotations

import argparse
import hashlib
import sqlite3
import sys
import time
from pathlib import Path

#: 表 -> (列, 浮点列)。顺序与 R 脚本一致，改这里等于改校验口径
TABLES: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "sv": (("sample", "chr", "start", "end", "type", "class", "len", "id"), ("len",)),
    "sv_detail": (("sample", "ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB",
                   "ID", "Parent", "Type", "DupType"), ()),
    "gene": (("gene", "chr", "start", "end", "strand"), ()),
    "cds": (("chr", "start", "end"), ()),
    "utr5": (("chr", "start", "end"), ()),
    "utr3": (("chr", "start", "end"), ()),
    "agg_sample": (("sample", "n_total", "n_SR", "n_AL", "n_ShV", "n_NOTAL", "n_SNP"), ()),
    "agg_sample_type_chr": (("sample", "class", "type", "chr", "n"), ()),
    "agg_sample_type_len": (("sample", "type", "n", "min", "q1", "median", "q3",
                             "max", "total_bp"), ("min", "q1", "median", "q3", "max", "total_bp")),
    "agg_sample_len": (("sample", "n", "p0", "p10", "p25", "p50", "p75", "p90", "p100"),
                       ("p0", "p10", "p25", "p50", "p75", "p90", "p100")),
    "sv_shared": (("chr", "start", "end", "type", "len", "n_samples"), ("len",)),
    "sharing_hist": (("n_samples", "n_distinct"), ()),
}

MOD = 1 << 128


class _SumMd5:
    """SQLite 聚合函数：把每一行的文本做 md5，再把 128 位结果累加（模 2^128）。"""

    def __init__(self) -> None:
        self.total = 0
        self.n = 0

    def step(self, text: str | None) -> None:
        self.n += 1
        self.total = (self.total + int(hashlib.md5((text or "NA").encode()).hexdigest(), 16)) % MOD

    def finalize(self) -> str:
        return f"{self.n}:{self.total:032x}"


def _expr(cols: tuple[str, ...], floats: tuple[str, ...]) -> str:
    parts = []
    for c in cols:
        if c in floats:
            parts.append(f"IFNULL(printf('%.6f', \"{c}\"), 'NA')")
        else:
            parts.append(f"IFNULL(CAST(\"{c}\" AS TEXT), 'NA')")
    return " || char(9) || ".join(parts)


def digest(db: Path, table: str, conn: sqlite3.Connection | None = None) -> str:
    cols, floats = TABLES[table]
    own = conn is None
    con = conn or sqlite3.connect(f"file:{db.as_posix()}?mode=ro", uri=True)
    con.create_aggregate("summd5", 1, _SumMd5)
    try:
        row = con.execute(f'SELECT summd5({_expr(cols, floats)}) FROM "{table}"').fetchone()
        return str(row[0]) if row and row[0] else "0:0"
    finally:
        if own:
            con.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="逐表比对两个 PanVariome 索引库")
    ap.add_argument("left", type=Path)
    ap.add_argument("right", type=Path)
    ap.add_argument("--tables", default="", help="逗号分隔；默认全部")
    args = ap.parse_args(argv)

    names = [t.strip() for t in args.tables.split(",") if t.strip()] or list(TABLES)
    for p in (args.left, args.right):
        if not p.exists():
            print(f"库不存在：{p}", file=sys.stderr)
            return 2

    con_a = sqlite3.connect(f"file:{args.left.as_posix()}?mode=ro", uri=True)
    con_b = sqlite3.connect(f"file:{args.right.as_posix()}?mode=ro", uri=True)
    bad = 0
    print(f"A = {args.left}\nB = {args.right}\n")
    try:
        for name in names:
            t0 = time.time()
            a = digest(args.left, name, con_a)
            b = digest(args.right, name, con_b)
            same = a == b
            bad += 0 if same else 1
            mark = "OK  " if same else "DIFF"
            print(f"{mark} {name:22s} n={a.split(':')[0]:>10}  {time.time() - t0:5.1f}s"
                  + ("" if same else f"\n     A={a}\n     B={b}"))
    finally:
        con_a.close()
        con_b.close()

    print("\n全部一致" if bad == 0 else f"\n{bad} 张表不一致")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())

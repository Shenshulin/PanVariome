#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_online_db.py -- 从全量索引库裁剪出在线版索引库

裁剪口径
--------
    sv / sv_shared : type IN ('DUP','INS','DEL','INV','TRANS') AND len >= 10
    sv_detail      : type IN ('DUP','INS','DEL','INV','TRANS')   （该表无 len 列）
    gene/cds/utr5/utr3 : 全量复制

为什么必须重算而不只是过滤
--------------------------
1. 5 张 agg_* 聚合表与 sharing_hist 都是从全量 sv / sv_shared 预聚合的。
   只裁明细不重算，页面会出现「总览显示 3247 万条，实际只能查出 90 万条」的错账。
2. sv_shared 也重算（不直接过滤）。虽然它的 group key 含 type 与 len，
   本次两组条件等价（脚本里仍做交叉断言），但重算才是原始建库的语义。

用法
----
    python scripts/build_online_db.py <源库> [目标库]
    # 全量源库不随本仓库分发，必须显式传入 <源库>；目标库默认 db/gene_browser.db

产物
----
    目标库（约 100 MB）
    长度向量 rds 需要随后用 R 生成：Rscript scripts/build_online_len_rds.R
"""

import os
import sys
import math
import time
import sqlite3
from pathlib import Path

# ---------------------------------------------------------------- 参数
KEEP_TYPES = ("DUP", "INS", "DEL", "INV", "TRANS")
MIN_LEN    = 10

HERE = Path(__file__).resolve().parent
DEF_DST = HERE.parent / "db" / "gene_browser.db"

STEP_T0 = time.time()


def say(msg=""):
    print(msg, flush=True)


def step(msg):
    say("\n[%6.1fs] %s" % (time.time() - STEP_T0, msg))


# ---------------------------------------------------------------- R 兼容
def r_quantile(vals, p):
    """R 的 quantile() 默认 type=7：h = (n-1)p，在相邻次序统计量间线性插值。"""
    v = sorted(vals)
    n = len(v)
    if n == 0:
        return None
    if n == 1:
        return float(v[0])
    h = (n - 1) * p
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    return float(v[lo] + (h - lo) * (v[hi] - v[lo]))


def r_quantile_many(vals, ps):
    """一次排序算多个分位，避免 90 万条数据排 6 遍。"""
    v = sorted(vals)
    n = len(v)
    out = []
    for p in ps:
        if n == 0:
            out.append(None)
        elif n == 1:
            out.append(float(v[0]))
        else:
            h = (n - 1) * p
            lo = int(math.floor(h))
            hi = min(lo + 1, n - 1)
            out.append(float(v[lo] + (h - lo) * (v[hi] - v[lo])))
    return out


# ---------------------------------------------------------------- 主流程
def main():
    if len(sys.argv) < 2:
        sys.exit("用法：python scripts/build_online_db.py <源库> [目标库]"
                 "（全量源库不随本仓库分发，需显式指定源库路径）")
    src_path = Path(sys.argv[1]).resolve()
    dst_path = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else DEF_DST.resolve()

    if not src_path.exists():
        sys.exit("源库不存在：%s" % src_path)
    if src_path == dst_path:
        sys.exit("源库与目标库不能是同一个文件（脚本只读源库）")

    dst_path.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("", "-wal", "-shm", "-journal"):
        p = Path(str(dst_path) + suffix)
        if p.exists():
            p.unlink()

    say("源库  : %s  (%.2f GB)" % (src_path, src_path.stat().st_size / 1024 ** 3))
    say("目标库: %s" % dst_path)
    say("口径  : type IN %s  AND  len >= %d" % ("(" + ",".join(KEEP_TYPES) + ")", MIN_LEN))

    # 源库以只读方式 ATTACH：连接用 uri=True 打开，SQLite 才会把 ATTACH 的
    # 文件名也按 URI 解析，mode=ro 才真正生效（否则是可写的）。
    src_uri = src_path.as_uri() + "?mode=ro"

    # 预检：先单独开一个只读连接，确认 mode=ro 在本机 SQLite 上确实生效。
    # 不拿 ATTACH 上去试——万一 URI 没被解析，试写会真的写进源库。
    probe = sqlite3.connect(src_uri, uri=True, isolation_level=None)
    try:
        probe.execute("CREATE TABLE __ro_probe (x)")
        probe.execute("DROP TABLE __ro_probe")
        sys.exit("源库不是只读的（mode=ro 未生效），已中止")
    except sqlite3.OperationalError as e:
        if "readonly" not in str(e).lower():
            sys.exit("只读预检异常：%s" % e)
        say("只读预检: 通过（写入被拒绝：%s）" % str(e))
    finally:
        probe.close()

    dst = sqlite3.connect(str(dst_path), uri=True, isolation_level=None)
    dst.execute("PRAGMA journal_mode = OFF")
    dst.execute("PRAGMA synchronous = OFF")
    dst.execute("PRAGMA cache_size = -200000")     # 约 200 MB，加速大表复制
    dst.execute("ATTACH DATABASE ? AS src", (src_uri,))

    KEEP_SQL = "(" + ",".join("'%s'" % t for t in KEEP_TYPES) + ")"

    # ---- 1. 建表：照抄源库 DDL，保证列类型/约束/主键与原来一致 ----------
    step("1/7 创建空表（沿用源库 DDL）")
    ddl = [sql for (sql,) in dst.execute(
        "SELECT sql FROM src.sqlite_master "
        "WHERE type='table' AND name NOT LIKE 'sqlite_%' AND sql IS NOT NULL")]
    for sql in ddl:
        dst.execute(sql)
    say("      建成 %d 张表" % len(ddl))

    src_counts = {}
    for (name,) in dst.execute(
            "SELECT name FROM src.sqlite_master WHERE type='table'"):
        try:
            src_counts[name] = dst.execute(
                'SELECT COUNT(*) FROM src."%s"' % name).fetchone()[0]
        except sqlite3.Error:
            src_counts[name] = 0

    # ---- 2. sv（类型 + 长度双条件）--------------------------------------
    step("2/7 复制 sv（类型 + 长度）")
    t = time.time()
    dst.execute(
        "INSERT INTO sv (sample, chr, start, end, type, class, len, id) "
        "SELECT sample, chr, start, end, type, class, len, id "
        "FROM src.sv WHERE type IN %s AND len >= %d" % (KEEP_SQL, MIN_LEN))
    n_sv = dst.execute("SELECT COUNT(*) FROM sv").fetchone()[0]
    say("      sv = %s 行（源库 %s，剔除 %s）  用时 %.1fs"
        % (f"{n_sv:,}", f"{src_counts['sv']:,}", f"{src_counts['sv'] - n_sv:,}",
           time.time() - t))

    # ---- 3. sv_detail（无 len 列，只用类型条件）-------------------------
    step("3/7 复制 sv_detail（仅类型）")
    t = time.time()
    dst.execute(
        "INSERT INTO sv_detail (sample, ChrA, StartA, EndA, ChrB, StartB, EndB, "
        "ID, Parent, Type, DupType) "
        "SELECT sample, ChrA, StartA, EndA, ChrB, StartB, EndB, "
        "ID, Parent, Type, DupType FROM src.sv_detail WHERE Type IN %s" % KEEP_SQL)
    n_detail = dst.execute("SELECT COUNT(*) FROM sv_detail").fetchone()[0]
    say("      sv_detail = %s 行（剔除 %s）  用时 %.1fs"
        % (f"{n_detail:,}", f"{src_counts['sv_detail'] - n_detail:,}", time.time() - t))

    # ---- 4. 注释表全量 --------------------------------------------------
    step("4/7 复制注释表 gene / cds / utr5 / utr3（全量）")
    anno = {}
    for tbl in ("gene", "cds", "utr5", "utr3"):
        t = time.time()
        dst.execute('INSERT INTO "%s" SELECT * FROM src."%s"' % (tbl, tbl))
        anno[tbl] = dst.execute('SELECT COUNT(*) FROM "%s"' % tbl).fetchone()[0]
        say("      %-6s = %s 行（全量）  用时 %.1fs"
            % (tbl, f"{anno[tbl]:,}", time.time() - t))

    # ---- 5. sv_shared 重算 ---------------------------------------------
    step("5/7 重算 sv_shared")
    t = time.time()
    dst.execute(
        'INSERT INTO sv_shared (chr, start, "end", type, len, n_samples) '
        'SELECT chr, start, "end", type, len, COUNT(DISTINCT sample) '
        'FROM sv WHERE chr IS NOT NULL AND start IS NOT NULL '
        'AND "end" IS NOT NULL AND len IS NOT NULL '
        'GROUP BY chr, start, "end", type, len '
        'HAVING COUNT(DISTINCT sample) >= 2')
    n_shared = dst.execute("SELECT COUNT(*) FROM sv_shared").fetchone()[0]
    say("      sv_shared = %s 行  用时 %.1fs" % (f"{n_shared:,}", time.time() - t))

    # 交叉断言：group key 含 type 与 len，所以「重算」与「过滤源库」应当等价。
    # 若不等，说明上面这个前提被推翻了，必须停下来查，不能继续。
    n_shared_src = dst.execute(
        'SELECT COUNT(*) FROM src.sv_shared WHERE type IN %s AND len >= %d'
        % (KEEP_SQL, MIN_LEN)).fetchone()[0]
    say("      交叉校验：重算 %s vs 过滤源库 %s  -> %s"
        % (f"{n_shared:,}", f"{n_shared_src:,}",
           "一致" if n_shared == n_shared_src else "不一致！"))
    if n_shared != n_shared_src:
        sys.exit("sv_shared 两种算法不一致，已中止（需人工核查 group key 假设）")

    # ---- 6. 聚合表重算 --------------------------------------------------
    step("6/7 重算 agg_sample / agg_sample_type_chr / agg_sample_type_len / "
         "agg_sample_len / sharing_hist")
    t = time.time()

    # 样本顺序沿用源库 agg_sample 的顺序，保证页面上的样本排列与原来一致
    sample_order = [r[0] for r in dst.execute(
        "SELECT sample FROM src.agg_sample ORDER BY rowid")]
    n_SNP_by_sample = {r[0]: (r[1] or 0) for r in dst.execute(
        "SELECT sample, n_SNP FROM src.agg_sample")}

    per_sample = {s: {"n_total": 0, "cls": {}, "type_len": {}, "all_len": []}
                  for s in sample_order}
    type_chr = {}      # (sample, class, type, chr) -> n

    cur = dst.execute("SELECT sample, class, type, chr, len FROM sv")
    n_scan = 0
    for sample, klass, typ, chrom, ln in cur:
        n_scan += 1
        st = per_sample.get(sample)
        if st is None:                       # 源库 agg_sample 里没有的新样本
            st = per_sample[sample] = {"n_total": 0, "cls": {}, "type_len": {},
                                       "all_len": []}
        st["n_total"] += 1
        if klass:
            st["cls"][klass] = st["cls"].get(klass, 0) + 1
        if chrom is not None:            # 无坐标的记录不参与任何区间查询
            k = (sample, klass, typ, chrom)
            type_chr[k] = type_chr.get(k, 0) + 1
        if ln is not None and ln > 0:
            st["type_len"].setdefault(typ, []).append(ln)
            if typ != "SNP":             # SNP 恒为 1 bp，会把分布压平
                st["all_len"].append(ln)
    say("      扫描 %s 行做聚合  用时 %.1fs" % (f"{n_scan:,}", time.time() - t))
    if n_scan != n_sv:
        sys.exit("聚合扫描行数 %d != sv 行数 %d，已中止" % (n_scan, n_sv))

    # agg_sample
    rows = []
    for s in sample_order:
        st = per_sample[s]
        c = st["cls"]
        rows.append((s, st["n_total"], c.get("SR", 0), c.get("AL", 0),
                     c.get("ShV", 0), c.get("NOTAL", 0), n_SNP_by_sample.get(s, 0)))
    dst.executemany("INSERT INTO agg_sample VALUES (?,?,?,?,?,?,?)", rows)

    # agg_sample_type_chr
    dst.executemany(
        "INSERT INTO agg_sample_type_chr VALUES (?,?,?,?,?)",
        [(k[0], k[1], k[2], k[3], v) for k, v in sorted(type_chr.items())])

    # agg_sample_type_len
    rows = []
    for s in sample_order:
        for typ, vals in sorted(per_sample[s]["type_len"].items()):
            q1, med, q3 = r_quantile_many(vals, (0.25, 0.5, 0.75))
            rows.append((s, typ, len(vals), float(min(vals)), q1, med, q3,
                         float(max(vals)), float(sum(vals))))
    dst.executemany("INSERT INTO agg_sample_type_len VALUES (?,?,?,?,?,?,?,?,?)", rows)

    # agg_sample_len
    rows = []
    for s in sample_order:
        v = per_sample[s]["all_len"]
        if not v:
            continue
        p10, p25, p50, p75, p90 = r_quantile_many(v, (0.10, 0.25, 0.5, 0.75, 0.90))
        rows.append((s, len(v), float(min(v)), p10, p25, p50, p75, p90, float(max(v))))
    dst.executemany("INSERT INTO agg_sample_len VALUES (?,?,?,?,?,?,?,?,?)", rows)

    # sharing_hist
    n_coord = dst.execute(
        'SELECT COUNT(*) FROM sv WHERE chr IS NOT NULL AND start IS NOT NULL '
        'AND "end" IS NOT NULL AND len IS NOT NULL').fetchone()[0]
    shared_records = dst.execute("SELECT SUM(n_samples) FROM sv_shared").fetchone()[0] or 0
    private_count = max(n_coord - shared_records, 0)
    hist = dst.execute(
        "SELECT n_samples, COUNT(*) FROM sv_shared GROUP BY n_samples "
        "ORDER BY n_samples").fetchall()
    dst.execute("INSERT INTO sharing_hist VALUES (?,?)", (1, private_count))
    dst.executemany("INSERT INTO sharing_hist VALUES (?,?)", hist)
    n_distinct = private_count + n_shared

    say("      agg_sample            = %d 行" % len(sample_order))
    say("      agg_sample_type_chr   = %d 行" % len(type_chr))
    say("      agg_sample_type_len   = %d 行" % dst.execute(
        "SELECT COUNT(*) FROM agg_sample_type_len").fetchone()[0])
    say("      agg_sample_len        = %d 行" % dst.execute(
        "SELECT COUNT(*) FROM agg_sample_len").fetchone()[0])
    say("      sharing_hist          = %d 行（私有 %s + 共享档位 %d）"
        % (len(hist) + 1, f"{private_count:,}", len(hist)))

    # ---- 7. meta --------------------------------------------------------
    step("7/7 更新 meta")
    meta = {k: v for k, v in dst.execute("SELECT key, value FROM src.meta")}
    meta.update({
        "n_total_sv":    str(n_sv),
        "n_shared_sv":   str(n_shared),
        "n_distinct_sv": str(n_distinct),
        "build_time":    time.strftime("%Y-%m-%d %H:%M:%S"),
        # 本地路径不外泄：在线版本来就说不清这两项来源
        "data_dir":      "",
        "gff_path":      "",
        # 在线版附加记账
        "edition":       "online",
        "keep_types":    ",".join(KEEP_TYPES),
        "min_len":       str(MIN_LEN),
        "n_dropped_sv":  str(src_counts["sv"] - n_sv),
        "src_n_total_sv": str(src_counts["sv"]),
    })
    dst.execute("DELETE FROM meta")
    dst.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))

    # ---- 索引 -----------------------------------------------------------
    step("建索引")
    for sql in [s for (s,) in dst.execute(
            "SELECT sql FROM src.sqlite_master WHERE type='index' "
            "AND sql IS NOT NULL AND name NOT LIKE 'sqlite_autoindex_%'")]:
        dst.execute(sql)
    say("      重建 %d 个索引" % dst.execute(
        "SELECT COUNT(*) FROM sqlite_master WHERE type='index' "
        "AND sql IS NOT NULL AND name NOT LIKE 'sqlite_autoindex_%'").fetchone()[0])

    # ---- 收尾 -----------------------------------------------------------
    dst.execute("DETACH DATABASE src")
    step("VACUUM")
    t = time.time()
    dst.execute("VACUUM")
    say("      用时 %.1fs" % (time.time() - t))

    size_mb = dst_path.stat().st_size / 1024 ** 2
    dst.execute("PRAGMA journal_mode = DELETE")
    dst.close()

    # ---- 报告 -----------------------------------------------------------
    say("\n" + "=" * 66)
    say("产物：%s" % dst_path)
    say("体积：%.1f MB" % size_mb)
    say("=" * 66)
    say("%-22s %14s %14s" % ("表", "产物行数", "源库行数"))
    for tbl in ("sv", "sv_detail", "sv_shared", "gene", "cds", "utr5", "utr3",
                "agg_sample", "agg_sample_type_chr", "agg_sample_type_len",
                "agg_sample_len", "sharing_hist"):
        con = sqlite3.connect(str(dst_path))
        n = con.execute('SELECT COUNT(*) FROM "%s"' % tbl).fetchone()[0]
        con.close()
        say("%-22s %14s %14s" % (tbl, f"{n:,}", f"{src_counts.get(tbl, 0):,}"))
    say("")
    say("下一步：Rscript scripts/build_online_len_rds.R")
    say("总耗时 %.1f 秒" % (time.time() - STEP_T0))


if __name__ == "__main__":
    main()

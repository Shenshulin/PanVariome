#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_demo_db.py -- 从全量索引库裁剪出本地版「示例数据」的索引库

为什么要有这一步
----------------
本地版要打包分发，全量索引库 3.8 GB + 15 个 .out 共 6.6 GB，装不进安装包。
示例数据只承担「让人点开就能看见东西」的职责，因此按在线版的同一口径裁剪。

裁剪口径
--------
    sv        : type IN ('DUP','INS','DEL','INV','TRANS') AND len >= 10
                —— 与在线版 scripts/build_online_db.py 完全一致，两版数字可以直接对账
    sv_detail : type IN (SR 类 + AL 类 + NOTAL)，只剔 CPG / CPL / TDM
                —— 本地版保留「基因结构跨基因组对比」卡，它要读 AL 比对块与 NOTAL
                   未比对区；CPG/CPL/TDM 归 ShV，明细页（gb_detail 只取 SR/AL/NOTAL）
                   与结构对比的查询列表里都没有它们，留着白占 13 MB
    gene / cds / utr5 / utr3 : 全量复制（注释要完整，100,919 个基因）

为什么聚合表必须重算
--------------------
    5 张 agg_* 与 sharing_hist 都是从 sv / sv_shared 预聚合的。只裁明细不重算，
    页面会出现「总览显示 3247 万条、实际只能查出 90 万条」的错账。

用法
----
    python scripts/build_demo_db.py <源库> <目标库>
    python scripts/build_demo_db.py            # 用下面的默认路径

产物
----
    目标库（约 250 MB）
    长度向量 rds 需要随后用 R 生成：Rscript scripts/build_demo_len_rds.R
"""

import os
import re
import sys
import math
import time
import sqlite3
from pathlib import Path

# ---------------------------------------------------------------- 参数
KEEP_TYPES = ("DUP", "INS", "DEL", "INV", "TRANS")     # sv：与在线版一致
MIN_LEN    = 10

## sv_detail：明细页与结构对比会读到的全部类型（SR 类 + AL 类 + NOTAL）
## CPG / CPL / TDM 归 ShV，两个消费方都不查，剔掉
DETAIL_TYPES = (
    "SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP", "HDR",              # SR
    "SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL",         # AL
    "NOTAL",                                                           # 未比对区
)

HERE = Path(__file__).resolve().parent
DEF_SRC = HERE.parent / "db" / "gene_browser.db"
DEF_DST = HERE.parent / "db" / "gene_browser.db"

STEP_T0 = time.time()


def say(msg=""):
    print(msg, flush=True)


def step(msg):
    say("\n[%6.1fs] %s" % (time.time() - STEP_T0, msg))


# ---------------------------------------------------------------- R 兼容
def r_quantile_many(vals, ps):
    """R 的 quantile() 默认 type=7：h = (n-1)p，在相邻次序统计量间线性插值。
    一次排序算多个分位，避免几十万条数据排好几遍。"""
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


# ---------------------------------------------------------------- 文件名 -> 样本名
def sample_from_filename(name):
    """与 R/gb_util.R::gb_sample_name() 逐字同构。

    zs_HTR001syri.out -> HTR001 ; ZS_ZS9syri.out -> ZS9 ; zs11_zs4syri.out -> zs4
    去扩展名 -> 去冗余的 syri 后缀 -> 清末尾分隔符 -> 去参考前缀。
    """
    b = re.sub(r"\.gz$", "", name, flags=re.I)
    b = re.sub(r"\.(out|txt|tsv)$", "", b, flags=re.I)
    b = re.sub(r"syri$", "", b, flags=re.I)
    b = re.sub(r"[_.\s-]+$", "", b)
    b = re.sub(r"^(zs11_|zs_|ZS_)", "", b)
    return b if b else name


# ---------------------------------------------------------------- 主流程
def main():
    src_path = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DEF_SRC.resolve()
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
    say("口径  : sv = type IN %s AND len >= %d" % ("(" + ",".join(KEEP_TYPES) + ")", MIN_LEN))
    say("        sv_detail = 全量减去 CPG/CPL/TDM（保留 AL 块与 NOTAL，给结构对比用）")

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
        say("只读预检: 通过")
    finally:
        probe.close()

    dst = sqlite3.connect(str(dst_path), uri=True, isolation_level=None)
    dst.execute("PRAGMA journal_mode = OFF")
    dst.execute("PRAGMA synchronous = OFF")
    dst.execute("PRAGMA cache_size = -200000")     # 约 200 MB，加速大表复制
    dst.execute("ATTACH DATABASE ? AS src", (src_uri,))

    KEEP_SQL   = "(" + ",".join("'%s'" % t for t in KEEP_TYPES) + ")"
    DETAIL_SQL = "(" + ",".join("'%s'" % t for t in DETAIL_TYPES) + ")"

    # ---- 1. 建表：照抄源库 DDL，保证列类型/约束/主键与原来一致 ----------
    step("1/8 创建空表（沿用源库 DDL）")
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
    step("2/8 复制 sv（类型 + 长度）")
    t = time.time()
    dst.execute(
        "INSERT INTO sv (sample, chr, start, end, type, class, len, id) "
        "SELECT sample, chr, start, end, type, class, len, id "
        "FROM src.sv WHERE type IN %s AND len >= %d" % (KEEP_SQL, MIN_LEN))
    n_sv = dst.execute("SELECT COUNT(*) FROM sv").fetchone()[0]
    say("      sv = %s 行（源库 %s，剔除 %s）  用时 %.1fs"
        % (f"{n_sv:,}", f"{src_counts['sv']:,}", f"{src_counts['sv'] - n_sv:,}",
           time.time() - t))

    # ---- 3. sv_detail（SR 类 + AL 类 + NOTAL，无 len 列）---------------
    step("3/8 复制 sv_detail（保留比对块与未比对区）")
    t = time.time()
    dst.execute(
        "INSERT INTO sv_detail (sample, ChrA, StartA, EndA, ChrB, StartB, EndB, "
        "ID, Parent, Type, DupType) "
        "SELECT sample, ChrA, StartA, EndA, ChrB, StartB, EndB, "
        "ID, Parent, Type, DupType FROM src.sv_detail WHERE Type IN %s" % DETAIL_SQL)
    n_detail = dst.execute("SELECT COUNT(*) FROM sv_detail").fetchone()[0]
    say("      sv_detail = %s 行（剔除 %s）  用时 %.1fs"
        % (f"{n_detail:,}", f"{src_counts['sv_detail'] - n_detail:,}", time.time() - t))

    # ---- 4. 注释表全量 --------------------------------------------------
    step("4/8 复制注释表 gene / cds / utr5 / utr3（全量）")
    anno = {}
    for tbl in ("gene", "cds", "utr5", "utr3"):
        t = time.time()
        dst.execute('INSERT INTO "%s" SELECT * FROM src."%s"' % (tbl, tbl))
        anno[tbl] = dst.execute('SELECT COUNT(*) FROM "%s"' % tbl).fetchone()[0]
        say("      %-6s = %s 行（全量）  用时 %.1fs"
            % (tbl, f"{anno[tbl]:,}", time.time() - t))

    # ---- 5. sv_shared 重算 ---------------------------------------------
    step("5/8 重算 sv_shared")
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
    step("6/8 重算 agg_sample / agg_sample_type_chr / agg_sample_type_len / "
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
    step("7/8 更新 meta")
    meta = {k: v for k, v in dst.execute("SELECT key, value FROM src.meta")}
    ## 先留一份源库的 data_dir：下面会把它清空（分发版不该暴露构建机的路径），
    ## 但第 8 步还要靠它去扫 .out 文件名清单
    src_data_dir = (meta.get("data_dir") or "").strip()
    meta.update({
        "n_total_sv":     str(n_sv),
        "n_shared_sv":    str(n_shared),
        "n_distinct_sv":  str(n_distinct),
        "n_detail":       str(n_detail),
        "build_time":     time.strftime("%Y-%m-%d %H:%M:%S"),
        # 分发版不带 .out 原始文件，本地路径写进去只会让页面显示一条死路径
        "data_dir":       "",
        "gff_path":       "",
        # 记账：这份库是裁过的，页面据此说明口径
        "edition":        "demo",
        "keep_types":     ",".join(KEEP_TYPES),
        "min_len":        str(MIN_LEN),
        "detail_types":   ",".join(DETAIL_TYPES),
        "n_dropped_sv":   str(src_counts["sv"] - n_sv),
        "src_n_total_sv": str(src_counts["sv"]),
    })
    dst.execute("DELETE FROM meta")
    dst.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))

    # ---- 8. demo_file：原始文件名清单 ----------------------------------
    # 分发版不带 .out（6.6 GB），但页面上的「文件扫描」表要显示真实文件名与大小。
    # 在全量库所在的机器上扫一次，把清单存进库里；目标机器没有 .out 也能正确显示。
    step("8/8 记录原始 .out 文件清单（demo_file）")
    dst.execute("CREATE TABLE demo_file ("
                "sample TEXT PRIMARY KEY, file TEXT, size_mb REAL, mtime TEXT)")
    n_file = 0
    if src_data_dir and Path(src_data_dir).is_dir():
        known = set(sample_order)
        for f in sorted(Path(src_data_dir).iterdir()):
            if not f.is_file() or not f.name.lower().endswith(".out"):
                continue
            smp = sample_from_filename(f.name)
            if smp not in known:
                say("      !! %s 推不出已知样本名（得「%s」），跳过" % (f.name, smp))
                continue
            n_file += 1
            dst.execute(
                "INSERT OR REPLACE INTO demo_file VALUES (?,?,?,?)",
                (smp, f.name, round(f.stat().st_size / 1024 ** 2, 1),
                 time.strftime("%Y-%m-%d %H:%M:%S",
                               time.localtime(f.stat().st_mtime))))
        say("      已记录 %d 个文件（取自 %s）" % (n_file, src_data_dir))
    else:
        say("      源库没有记录 data_dir 或该目录不在本机，demo_file 留空")
    if n_file and n_file != len(sample_order):
        say("      !! 清单 %d 个 vs 样本 %d 个，页面会缺文件名" % (n_file, len(sample_order)))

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
    con = sqlite3.connect(str(dst_path))
    for tbl in ("sv", "sv_detail", "sv_shared", "gene", "cds", "utr5", "utr3",
                "agg_sample", "agg_sample_type_chr", "agg_sample_type_len",
                "agg_sample_len", "sharing_hist", "demo_file"):
        n = con.execute('SELECT COUNT(*) FROM "%s"' % tbl).fetchone()[0]
        say("%-22s %14s %14s" % (tbl, f"{n:,}", f"{src_counts.get(tbl, 0):,}"))
    con.close()
    say("")
    say("下一步：Rscript scripts/build_demo_len_rds.R")
    say("总耗时 %.1f 秒" % (time.time() - STEP_T0))


if __name__ == "__main__":
    main()

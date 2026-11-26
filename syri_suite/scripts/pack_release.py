#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pack_release.py -- 把本地版打成可分发的 zip

为什么要「白名单」而不是「排除法」
--------------------------------
syri_suite/db 目录里有：
    gene_browser.db                 268 MB   要打（示例库）
    gene_browser.len_by_file.rds    0.12 MB  要打（长度向量）
    gene_browser.full.db            3.8 GB   不打（全量库，只在开发机留作对照）
    gene_browser.db.bak             9.1 GB   不打（旧备份）
    test.db                         34 MB    不打（测试用例库）
排除法一旦写漏了就是 13 GB 的包，所以这里只列**要打的东西**。

用法
----
    python scripts/pack_release.py             # 输出 dist/syri_suite_<日期>.zip
    python scripts/pack_release.py --check     # 只体检，不打包

产物
----
    dist/syri_suite_<日期>.zip
"""

import os
import sys
import time
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DIST = ROOT / "dist"

## ---- 要打的东西（相对 ROOT）-------------------------------------------------
FILES = [
    "README.md", "global.R", "ui.R", "server.R", "run_app.R", "start.bat",
]
GLOBS = [
    "R/*.R",
    "www/*",
    "data/pangenome/*",
    "data/demo/*",
    ## 只带模板：config/orthofinder.json 里有构建机的真实 token，绝不能进分发包
    "config/orthofinder.example.json",
    "scripts/*",
    ## 本机同源推断引擎：DIAMOND2 可执行文件（约 8 MB，GPL-3）。
    ## 带上它，用户装好 orthologr 就能离线算同源群，不用再联网下载。
    "bin/diamond.exe",
    "bin/diamond",
    "tests/*.R",
    "tests/fixture/**/*",
]

## ---- 明确不允许进包的东西 ----------------------------------------------------
##   db/*.full.db / *.bak  全量库与旧备份（3.8 GB + 9.1 GB）
##   db/test.db            测试用例库
##   config/orthofinder.json  含真实 API token，只带 .example
##   docs/                 内部计划与评审记录
##   deploy/               服务器部署脚本，本地版用不到
FORBIDDEN_GLOBS = [
    "db/*.full.db", "db/*.bak", "db/test.db", "db/test.*",
    "config/orthofinder.json",
    "docs/*", "deploy/*",
    "*.log", "logs/*", ".workbuddy/*", ".tmp_img/*",
]

## 单个文件超过这个大小就报警（防止 again 把全量库塞进来）
WARN_MB = 350


def human(n):
    return "%.1f MB" % (n / 1024 ** 2) if n >= 1024 ** 2 else "%.0f KB" % (n / 1024)


def is_forbidden(name):
    """zip 内路径是否命中禁用清单。name 用 / 分隔。"""
    import fnmatch
    base = name.rsplit("/", 1)[-1]
    for pat in FORBIDDEN_GLOBS:
        head, _, tail = pat.rpartition("/")
        if fnmatch.fnmatch(name, pat):
            return True
        if not head and fnmatch.fnmatch(base, tail):   # 无目录的模式按文件名匹配
            return True
    return False


def collect():
    items = []
    for name in FILES:
        p = ROOT / name
        if p.is_file():
            items.append(p)
        else:
            print("  !! 缺少 %s" % name)
    for pat in GLOBS:
        items.extend(sorted(p for p in ROOT.glob(pat) if p.is_file()))
    ## 去重（保持顺序），并剔掉不该出现的
    seen, out = set(), []
    for p in items:
        rp = p.resolve()
        if rp in seen:
            continue
        seen.add(rp)
        out.append(p)
    return out


def main():
    check_only = "--check" in sys.argv
    items = collect()

    missing_required = [f for f in ("db/gene_browser.db",
                                    "db/gene_browser.len_by_file.rds",
                                    "data/demo/Bna_ZS11.gff3.gz")
                        if not (ROOT / f).exists()]

    print("=" * 70)
    print("打包清单：%d 个文件" % len(items))
    total = sum(p.stat().st_size for p in items)
    for p in items:
        mb = p.stat().st_size / 1024 ** 2
        flag = "  <-- 偏大" if mb > WARN_MB else ""
        print("  %-58s %9s%s" % (str(p.relative_to(ROOT)), human(p.stat().st_size), flag))
    for f in ("db/gene_browser.db", "db/gene_browser.len_by_file.rds"):
        if (ROOT / f).exists():
            sz = (ROOT / f).stat().st_size
            total += sz
            print("  %-58s %9s" % (f, human(sz)))
    print("-" * 70)
    print("合计：%s" % human(total))

    if missing_required:
        print("\n!! 缺少必需文件，拒绝打包：")
        for f in missing_required:
            print("   ", f)
        return 1

    ## 体量红线：全量库一旦混进来就是 GB 级
    big = [p for p in items if p.stat().st_size > 1024 ** 3]
    if big:
        print("\n!! 有下列 GB 级文件，拒绝打包：")
        for p in big:
            print("   ", p.relative_to(ROOT), human(p.stat().st_size))
        return 1

    if check_only:
        print("\n体检通过（未打包）")
        return 0

    DIST.mkdir(exist_ok=True)
    out = DIST / ("syri_suite_%s.zip" % time.strftime("%Y%m%d"))
    if out.exists():
        out.unlink()

    print("\n压缩中（sqlite 压缩率一般，这一步要一会儿）…")
    t0 = time.time()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in items:
            ## zip 规范要求 / 分隔；Windows 的 Path 会给出反斜杠，
            ## 不转的话在 Linux 上解压会得到一个名为 "db\\gene_browser.db" 的怪文件
            z.write(p, p.relative_to(ROOT).as_posix())
        for f in ("db/gene_browser.db", "db/gene_browser.len_by_file.rds"):
            p = ROOT / f
            if p.exists():
                z.write(p, f)

    print("产物：%s（%s）  用时 %.0f s"
          % (out, human(out.stat().st_size), time.time() - t0))

    ## ---- 自检：解压后不能出现被禁的文件 ----------------------------------
    print("\n自检：")
    with zipfile.ZipFile(out) as z:
        names = z.namelist()
        bad = [n for n in names if is_forbidden(n)]
        print("  条目数 %d" % len(names))
        print("  含禁用文件：%s" % ("无" if not bad else bad))
        for must in ("db/gene_browser.db", "db/gene_browser.len_by_file.rds",
                     "data/demo/Bna_ZS11.gff3.gz", "R/demo_data.R"):
            print("  含 %-38s %s" % (must + "：", "是" if must in names else "否"))
        ## 凭据检查：模板里的 token 必须是占位符
        leak = []
        for n in names:
            if n.startswith("config/") and n.endswith(".json"):
                body = z.read(n).decode("utf-8", "ignore")
                if "<" not in body or "token" not in body:
                    leak.append(n)
        print("  凭据检查：%s" % ("通过（模板里是占位符）" if not leak else "可疑：" + str(leak)))
        if bad or leak:
            return 1
    print("\n完成。分发时整包解压即可，start.bat 启动。")
    return 0


if __name__ == "__main__":
    sys.exit(main())

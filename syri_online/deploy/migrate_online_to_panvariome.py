#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把线上 nginx 里 /online/ 的入口改成 /PanVariome/（一次性迁移脚本，2026-11-26）。

线上这台机器已经跑过了；保留脚本是为了：换机器 / 回滚重放时不用手工改配置。

为什么不用 sed：80 与 443 两个 server 块内容高度相似，整文件替换会顺手改坏
别的 location。这里按行定位：
  · 先扫一遍算出每行所属的 server 块（看块内的 listen 80 / 443）
  · 只替换 "===== SYRI Online（R Shiny，127.0.0.1:3840）=====" 注释头
    到该注释下 location /online/ {...} 的右花括号这几行
  · 旧路径 /online/ 改成 301 跳到新路径，旧链接不会断
nginx -t 失败自动回滚备份。

用法：
    python3 migrate_online_to_panvariome.py            # 预演，只打印将要改的行
    python3 migrate_online_to_panvariome.py --apply    # 落地 + nginx -t + reload
    python3 migrate_online_to_panvariome.py --apply /etc/nginx/sites-available/xxx
"""
import os
import re
import shutil
import subprocess
import sys
import time

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
APPLY = "--apply" in sys.argv
CONF = ARGS[0] if ARGS else "/etc/nginx/sites-available/bpmdb.info"
MARK = "SYRI Online（R Shiny，127.0.0.1:3840）"
MARK_NEW = "location /PanVariome/"

HEAD = """    ## ===== PanVariome（R Shiny，127.0.0.1:3840）=====
    ## 在线版：只含裁剪后的油菜数据（五类 SV + len>=10）。
    ## 2026-11-26 起对外地址由 /online/ 改为 /PanVariome/；旧地址保留 301。
"""

BLOCK_HTTP = HEAD + """    location = /PanVariome {
        return 301 https://$host/PanVariome/;
    }

    location /PanVariome/ {
        ## 强制走 HTTPS：站点的凭据/上传内容不该走明文
        return 301 https://$host$request_uri;
    }

    ## 旧地址（2026-11-26 更名）：只做跳转，避免旧链接、旧文献里的地址失效
    location = /online {
        return 301 https://$host/PanVariome/;
    }

    location /online/ {
        return 301 https://$host/PanVariome/;
    }
"""

BLOCK_HTTPS = HEAD + """    ## Shiny 1.10 的资源路径是相对的，所以必须「地址带尾斜杠 + proxy_pass 末尾带 /」，
    ## 才能把 /PanVariome/xxx 剥离成 /xxx；少了尾斜杠页面会是光板。
    location = /PanVariome {
        return 301 /PanVariome/;
    }

    location /PanVariome/ {
        ## 需要登录时把下面两行取消注释；realm 用 PanVariome。
        ## 2026-11-17 起被临时注释，站点目前公开访问。
        # auth_basic "PanVariome";
        # auth_basic_user_file /etc/nginx/.htpasswd_syri;

        proxy_pass http://127.0.0.1:3840/;
        proxy_http_version 1.1;
        proxy_set_header Upgrade $http_upgrade;
        proxy_set_header Connection "upgrade";
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;

        ## Shiny 是长连接（WebSocket + 轮询），超时给足；缓冲关掉否则进度不刷新
        proxy_read_timeout 3600s;
        proxy_send_timeout 3600s;
        proxy_buffering off;

        ## ⑧ 在线计算要上传 FASTA；与 global.R 的 maxRequestSize(256 MB) 对齐
        client_max_body_size 300m;
    }

    ## 旧地址（2026-11-26 更名）：只做跳转，避免旧链接、旧文献里的地址失效
    location = /online {
        return 301 https://$host/PanVariome/;
    }

    location /online/ {
        return 301 https://$host/PanVariome/;
    }
"""


def block_kinds(lines):
    """返回与 lines 等长的列表，标明每行属于 http / https / 其他。"""
    kinds, kind = [], None
    for ln in lines:
        s = ln.strip()
        if s == "server {":
            kind = None
        if kind is None:
            if re.match(r"^listen\s+443\b", s):
                kind = "https"
            elif re.match(r"^listen\s+80\b", s):
                kind = "http"
        kinds.append(kind)
    return kinds


def find_block_end(lines, start):
    """从 start 行（含 {）开始做花括号配对，返回闭合行下标。"""
    depth = 0
    for i in range(start, len(lines)):
        depth += lines[i].count("{") - lines[i].count("}")
        if depth == 0 and i > start:
            return i
    raise SystemExit("行 %d 起的块没有闭合" % (start + 1))


def main():
    if not os.path.exists(CONF):
        sys.exit("找不到配置：%s" % CONF)

    with open(CONF, encoding="utf-8") as f:
        lines = f.read().split("\n")

    if any(MARK_NEW in ln for ln in lines):
        print("配置里已是 location /PanVariome/，无需迁移")
        return 0

    kinds = block_kinds(lines)
    targets = [i for i, ln in enumerate(lines) if MARK in ln]
    if len(targets) != 2:
        sys.exit("预期 2 个 SYRI Online 注释头（80/443），实际 %d 个：%s"
                 % (len(targets), [i + 1 for i in targets]))

    # 从后往前替换，前面的下标就不会被打乱
    for start in sorted(targets, reverse=True):
        kind = kinds[start]
        if kind not in ("http", "https"):
            sys.exit("第 %d 行所在的 server 块未识别（listen 80/443）" % (start + 1))
        loc = next((i for i in range(start, len(lines))
                    if "location /online/ {" in lines[i]), None)
        if loc is None:
            sys.exit("第 %d 行往后找不到 location /online/ {" % (start + 1))
        end = find_block_end(lines, loc)
        new = (BLOCK_HTTPS if kind == "https" else BLOCK_HTTP).rstrip("\n").split("\n")
        print("替换 %s 块：第 %d–%d 行 → %d 行新配置"
              % (kind, start + 1, end + 1, len(new)))
        lines[start:end + 1] = new

    out = "\n".join(lines)
    if not APPLY:
        print("\n--- 预演（未写入）。加 --apply 落地 ---")
        print("\n".join(ln for ln in out.split("\n")
                        if "PanVariome" in ln or "/online" in ln)[:3000])
        return 0

    backup = "%s.bak.panvariome.%s" % (CONF, time.strftime("%Y%m%d-%H%M%S"))
    shutil.copy2(CONF, backup)
    print("备份：", backup)

    with open(CONF, "w", encoding="utf-8") as f:
        f.write(out)

    t = subprocess.run(["nginx", "-t"], capture_output=True, text=True)
    print((t.stdout + t.stderr).strip())
    if t.returncode != 0:
        shutil.copy2(backup, CONF)
        sys.exit("nginx -t 失败，已回滚到 " + backup)

    subprocess.run(["systemctl", "reload", "nginx"], check=True)
    print("nginx 已 reload")
    return 0


if __name__ == "__main__":
    sys.exit(main())

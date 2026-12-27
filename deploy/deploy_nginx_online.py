#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 PanVariome Online 的 location 块插进 nginx 的 80 / 443 两个 server 块。

为什么不用 sed：443 块是从 80 块复制来的，两段文字高度相似。整文件替换
会同时命中 /syri/ 的 proxy_pass 等位置，上次就是这么把 443 块改坏的
（enable_https.sh 的花括号配对 bug 那次）。这里改成按行定位：
  · 跟踪当前处于哪个 server 块（靠块首的 listen 指令判断 80 / 443）
  · 只在 "## ===== SYRI Suite" 这个注释头**之前**插入
这样两个块各自插一次，其余一个字都不动。

对外路径：`/PanVariome/`（2026-11-26 起；此前是 `/online/`）。旧路径保留 301。
在**已经有 /online/ 的机器**上升级，请改用 migrate_online_to_panvariome.py，
它会把旧块改写成 301；本脚本只负责全新机器的首次铺开。

幂等：检测到 location /PanVariome/ 已存在就直接退出。
安全：nginx -t 失败自动回滚到备份。

用法：python3 deploy_nginx_online.py [/etc/nginx/sites-available/bpmdb.info]
"""
import os
import re
import shutil
import subprocess
import sys
import time

CONF = sys.argv[1] if len(sys.argv) > 1 else "/etc/nginx/sites-available/bpmdb.info"

MARK_APP = "location /PanVariome/"
## 历史锚点：这里是**线上 nginx 配置里既有的注释头**，不是品牌名。
## 2026-11-03 产品更名 PanVariome 时故意不动它——一旦改了，脚本在服务器上
## 匹配不到旧注释，就会把 location 块插到文件末尾，直接破坏配置。
MARK_SUITE = "SYRI Suite（R Shiny"

HEAD = """    ## ===== PanVariome（R Shiny，127.0.0.1:3840）=====
    ## 在线版：只含裁剪后的油菜数据（五类 SV + len>=10）。
    ## 与 /syri/ 完全同一套反代机制，只是端口与路径不同。
"""

BLOCK_HTTP = HEAD + """    location = /PanVariome {
        return 301 https://$host/PanVariome/;
    }

    location /PanVariome/ {
        ## 强制走 HTTPS：站点的凭据/上传内容不该走明文
        return 301 https://$host$request_uri;
    }

    ## 旧地址（2026-11-26 更名）：只做跳转，旧链接不会断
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

    ## 旧地址（2026-11-26 更名）：只做跳转，旧链接不会断
    location = /online {
        return 301 https://$host/PanVariome/;
    }

    location /online/ {
        return 301 https://$host/PanVariome/;
    }

"""


def main():
    if not os.path.exists(CONF):
        sys.exit("找不到配置：%s" % CONF)
    with open(CONF, encoding="utf-8") as f:
        lines = f.read().split("\n")

    if any(MARK_APP in ln for ln in lines):
        print("已存在 location /PanVariome/，跳过（幂等）")
        return 0
    if any("location /online/" in ln for ln in lines):
        sys.exit("该配置里已有 /online/ 旧块：请改用 migrate_online_to_panvariome.py")

    out = []
    kind = None          # 'http' / 'https' / None（块类型，遇到 server { 重置）
    inserted = {"http": 0, "https": 0}

    for ln in lines:
        stripped = ln.strip()

        # 进入 / 离开 server 块时重置块类型
        if stripped == "server {":
            kind = None
        if kind is None:
            if re.match(r"^listen\s+443\b", stripped):
                kind = "https"
            elif re.match(r"^listen\s+80\b", stripped):
                kind = "http"

        # 在每个 server 块的 SYRI 注释头之前插入对应版本
        if kind in ("http", "https") and MARK_SUITE in ln and inserted[kind] == 0:
            out.append(BLOCK_HTTPS if kind == "https" else BLOCK_HTTP)
            inserted[kind] += 1
            print("已在 %s 块（listen %s）插入" % (kind, "443" if kind == "https" else "80"))

        out.append(ln)

    if not all(inserted.values()):
        sys.exit("插入不完整：http=%d https=%d（未改文件）" % (inserted["http"], inserted["https"]))

    backup = "%s.bak.panvariome.%s" % (CONF, time.strftime("%Y%m%d-%H%M%S"))
    shutil.copy2(CONF, backup)
    print("备份：", backup)

    tmp = CONF + ".new"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write("\n".join(out))

    shutil.copy2(tmp, CONF)
    os.remove(tmp)

    t = subprocess.run(["nginx", "-t"], capture_output=True, text=True)
    ok = t.returncode == 0
    print(t.stdout.strip())
    print(t.stderr.strip())
    if not ok:
        shutil.copy2(backup, CONF)
        sys.exit("nginx -t 失败，已回滚到 " + backup)

    subprocess.run(["systemctl", "reload", "nginx"], check=True)
    print("nginx 已 reload")
    return 0


if __name__ == "__main__":
    sys.exit(main())

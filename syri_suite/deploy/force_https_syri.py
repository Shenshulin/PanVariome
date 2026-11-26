#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
给 /syri/ 加 HTTP -> HTTPS 的 301 强制跳转。

为什么单独写脚本：
  /etc/nginx/sites-available/bpmdb.info 里现在有两个 server 块（80 和 443），
  它们的 location 内容几乎完全一样（443 块是从 80 块复制来的）。用整文件
  sed 替换会把 443 块也改坏 —— 443 块里必须保留 proxy_pass。所以这里
  先定位「含 listen 80 的那个 server 块」，只在它的范围内替换。

只动两个 location：
  location = /syri   -> 301 https://$host/syri/
  location /syri/    -> 301 https://$host$request_uri
其余（Django 主站 /、/api/、/ortho/、/.well-known/acme-challenge/、shiny-server）
一律不碰；续期验证走 80 端口，不受影响。

改完 nginx -t 失败会自动还原备份，站点不会挂。幂等，可重复执行。
"""
import re
import shutil
import subprocess
import sys
import time

CONF = "/etc/nginx/sites-available/bpmdb.info"


def find_block_end(src, start):
    """从 start 起（start 处或其前有 '{'）按花括号配对，返回配对 '}' 的下标。"""
    i = src.index("{", start)
    depth = 0
    while i < len(src):
        if src[i] == "{":
            depth += 1
        elif src[i] == "}":
            depth -= 1
            if depth == 0:
                return i
        i += 1
    raise RuntimeError("花括号不配对")


def main():
    src = open(CONF, encoding="utf-8").read()

    # 幂等检查：已经改过就直接退出
    if "return 301 https://$host$request_uri;" in src:
        print("ALREADY_FORCED")
        return 0

    # ---- 1. 找 listen 80 的 server 块 ----
    port80 = None
    for m in re.finditer(r"server\s*\{", src):
        begin = m.start()
        end = find_block_end(src, begin)
        if re.search(r"listen\s+80\s*;", src[begin:end + 1]):
            port80 = (begin, end)
            break
    if not port80:
        print("ERR: 找不到 listen 80 的 server 块")
        return 1

    b_start, b_end = port80
    block = src[b_start:b_end + 1]
    new_block = block

    # ---- 2. location = /syri { ... } ----
    me = re.search(r"[ \t]*location\s*=\s*/syri\s*\{", new_block)
    if me:
        close = find_block_end(new_block, me.start())
        new_block = (
            new_block[:me.start()]
            + "    location = /syri {\n"
              "        return 301 https://$host/syri/;\n"
              "    }"
            + new_block[close + 1:]
        )
    else:
        print("WARN: 未找到 location = /syri，跳过该条")

    # ---- 3. location /syri/ { ... } ----
    ms = re.search(r"[ \t]*location\s+/syri/\s*\{", new_block)
    if not ms:
        print("ERR: 未找到 location /syri/")
        return 1
    close = find_block_end(new_block, ms.start())
    new_block = (
        new_block[:ms.start()]
        + "    location /syri/ {\n"
          "        ## 强制走 HTTPS：basic auth 密码在 HTTP 下是明文传输\n"
          "        return 301 https://$host$request_uri;\n"
          "    }"
        + new_block[close + 1:]
    )

    # ---- 4. 备份并写回 ----
    bak = CONF + ".bak_before_force_https." + time.strftime("%Y%m%d_%H%M%S")
    shutil.copy2(CONF, bak)
    print("BACKUP=" + bak)
    open(CONF, "w", encoding="utf-8").write(src[:b_start] + new_block + src[b_end + 1:])
    print("PATCHED")

    # ---- 5. 校验，失败自动回滚 ----
    r = subprocess.run(["nginx", "-t"], capture_output=True, text=True)
    if r.returncode != 0:
        shutil.copy2(bak, CONF)
        print("NGINX_TEST_FAILED_已还原")
        print((r.stderr or "")[-800:])
        return 1
    subprocess.run(["systemctl", "reload", "nginx"], check=False)
    print("RELOADED")

    # ---- 6. 自测 ----
    time.sleep(1)
    checks = [
        ("http  /syri/  期望 301", "http://127.0.0.1/syri/", ""),
        ("http  /syri   期望 301", "http://127.0.0.1/syri", ""),
        ("https /syri/  期望 401", "https://127.0.0.1/syri/", "-k"),
        ("https /syri/  跳转目标", "https://127.0.0.1/syri/", "-k"),
    ]
    for desc, url, extra in checks:
        cmd = ["curl", "-s", "-o", "/dev/null", "-w", "%{http_code}", "-H",
               "Host: bpmdb.info", "-m", "10"]
        if extra:
            cmd.append(extra)
        cmd.append(url)
        print("  %-26s -> %s" % (desc, subprocess.run(cmd, capture_output=True, text=True).stdout))

    # 其他路径不受影响
    for desc, url in [("http /ortho/health 期望 200", "http://127.0.0.1/ortho/health"),
                      ("http /            Django 主站", "http://127.0.0.1/")]:
        code = subprocess.run(
            ["curl", "-s", "-o", "/dev/null", "-w", "%{http_code}", "-H",
             "Host: bpmdb.info", "-m", "10", url],
            capture_output=True, text=True).stdout
        print("  %-26s -> %s" % (desc, code))
    return 0


if __name__ == "__main__":
    sys.exit(main())

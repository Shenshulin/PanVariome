#!/bin/bash
# HTTPS 前置准备：给 nginx 加 Let's Encrypt HTTP-01 验证路径。
# 幂等：重复执行不会重复插入。
# 443 端口放行后才能跑真正的签发（certbot certonly --webroot）。
set -u

CONF=/etc/nginx/sites-available/bpmdb.info
WEBROOT=/var/www/certbot

mkdir -p "$WEBROOT/.well-known/acme-challenge"
chmod -R 755 "$WEBROOT"
echo "WEBROOT_OK"

python3 - "$CONF" <<'PYEOF'
import sys
p = sys.argv[1]
src = open(p, encoding="utf-8").read()
if "acme-challenge" in src:
    print("ACME_EXISTS")
    raise SystemExit
block = """
    ## Let's Encrypt HTTP-01 验证路径。它是 / 的更长前缀，nginx 会优先命中；
    ## 少了这段，验证请求会被代理到 Django，签发必然失败。
    location /.well-known/acme-challenge/ {
        root /var/www/certbot;
        default_type "text/plain";
        try_files $uri =404;
    }

"""
anchor = "    location / {"
i = src.index(anchor)
open(p, "w", encoding="utf-8").write(src[:i] + block + src[i:])
print("ACME_PATCHED")
PYEOF

nginx -t 2>&1 | tail -1
systemctl reload nginx && echo "RELOADED"

# 自测：放一个探针文件，看验证路径是否真的能被访问到
echo "probe-ok" > "$WEBROOT/.well-known/acme-challenge/probe.txt"
echo "PROBE=$(curl -s -o /dev/null -w '%{http_code}' -H 'Host: bpmdb.info' \
  http://127.0.0.1/.well-known/acme-challenge/probe.txt)"
curl -s -H 'Host: bpmdb.info' http://127.0.0.1/.well-known/acme-challenge/probe.txt
rm -f "$WEBROOT/.well-known/acme-challenge/probe.txt"

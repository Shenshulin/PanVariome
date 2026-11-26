#!/bin/bash
# 证书到位后，生成 nginx 的 443 server 块。
# 做法：把现有 80 块原样复制一份，只改 listen 行 + 加证书，避免手抄漏掉
# 任何一个 location（这台机器上光反代就有 7 个）。
# 幂等：已经有 443 就什么都不做。
#
# 用法：
#   bash enable_https.sh                       # 默认 /etc/letsencrypt/live/bpmdb.info/
#   bash enable_https.sh <fullchain.pem> <privkey.pem>
# 环境变量 DOMAIN 可覆盖域名（默认 bpmdb.info）
set -u

DOMAIN=${DOMAIN:-bpmdb.info}
CERT=${1:-/etc/letsencrypt/live/$DOMAIN/fullchain.pem}
KEY=${2:-/etc/letsencrypt/live/$DOMAIN/privkey.pem}
CONF=/etc/nginx/sites-available/bpmdb.info

if [ ! -f "$CERT" ] || [ ! -f "$KEY" ]; then
    echo "NO_CERT: $CERT 或 $KEY 不存在。先签发证书（见 deploy/HTTPS.md）"
    exit 1
fi
echo "CERT=$CERT"
echo "KEY=$KEY"

cp "$CONF" "$CONF.bak_before_https.$(date +%Y%m%d_%H%M%S)" && echo "BACKUP_OK"

python3 - "$CONF" "$CERT" "$KEY" <<'PYEOF'
import sys
p, cert, key = sys.argv[1], sys.argv[2], sys.argv[3]
src = open(p, encoding="utf-8").read()

if "listen 443" in src:
    print("HTTPS_EXISTS")
    raise SystemExit

# 取第一个 server 块（从 "server {" 起，按花括号配对找结尾）
# 注意：必须等 depth 先从 0 涨到 1、再落回 0 才算闭合。
# 早期版本写成 "if depth == 0 and i > start: break"，在遇到第一个 '{'
# 之前 depth 一直是 0，循环立刻退出，block 只剩两个字符。
start = src.index("server {")
depth = 0
i = start
while i < len(src):
    if src[i] == "{":
        depth += 1
    elif src[i] == "}":
        depth -= 1
        if depth == 0:
            break
    i += 1
block = src[start:i+1]

if "server_name" not in block or "listen 80;" not in block:
    print("BLOCK_PARSE_FAILED len=%d" % len(block))
    raise SystemExit(1)

# 换监听端口 + 加证书（插在 server_name 行之后）
https = block.replace("listen 80;", "listen 443 ssl;", 1)
cert_lines = (
    "\n    ssl_certificate     %s;\n"
    "    ssl_certificate_key %s;\n"
    "    ssl_protocols       TLSv1.2 TLSv1.3;\n"
    "    ssl_session_cache   shared:SSL:10m;\n"
    "    ssl_session_timeout 10m;\n"
) % (cert, key)

anchor = "server_name"
pos = https.index(anchor)
end_of_line = https.index("\n", pos)
https = https[:end_of_line+1] + cert_lines + https[end_of_line+1:]

out = src.rstrip("\n") + "\n\n"
out += "## ===== HTTPS（由 deploy/enable_https.sh 从 80 块复制生成）=====\n"
out += "## location 与 80 块逐字一致；改了上面记得同步这里。\n"
out += https + "\n"
open(p, "w", encoding="utf-8").write(out)
print("HTTPS_BLOCK_ADDED")
PYEOF

nginx -t 2>&1 | tail -1
systemctl reload nginx && echo "RELOADED"

# 自测：本机回环走域名解析到 127.0.0.1，验证 443 块真的起来了
# 不带认证，期望 401（= TLS 通了 + basic auth 生效）。
# 不要在这里硬编码账号密码，否则每次改密码这脚本就失效了。
sleep 2
echo "HTTPS_PROBE=$(curl -s -o /dev/null -w '%{http_code}' -k \
  --resolve bpmdb.info:443:127.0.0.1 https://bpmdb.info/syri/) (期望 401)"

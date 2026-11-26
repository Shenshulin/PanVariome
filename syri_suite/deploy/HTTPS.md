# HTTPS 配置与续期（bpmdb.info）

## 当前状态：已启用 ✅

| 项 | 值 |
|---|---|
| 访问地址 | **`https://bpmdb.info/syri/`** |
| 证书颁发 | DigiCert（阿里云「个人测试证书（免费版）」） |
| 签发 / 到期 | 2026-10-30 → **2027-01-27**（90 天） |
| 覆盖域名 | `bpmdb.info`、`www.bpmdb.info`（同一张证书的 SAN） |
| 证书路径 | `/etc/nginx/ssl/bpmdb.info.pem`（含中间链，644） |
| 私钥路径 | `/etc/nginx/ssl/bpmdb.info.key`（600，仅 root 可读） |
| 协议 | TLSv1.3 / TLS1.2，HTTP–01 之外无特殊配置 |
| HTTP 行为 | `/syri/` 与 `/syri` **301 跳转到 HTTPS**；其他路径（Django 主站、`/ortho/`）保持 HTTP，不受影响 |

验证结果（2026-10-30 实测）：

```
HTTP  /syri/              → 301 https://bpmdb.info/syri/
HTTPS /syri/  无认证       → 401（basic auth 生效）
HTTPS /syri/  证书校验      → ssl_verify_result = 0（X509_V_OK，浏览器无警告）
TLS 握手                   → TLSv1.3, TLS_AES_256_GCM_SHA384
服务器下发的证书数           → 2（叶子 + DigiCert 中间证书，链完整）
HTTP  /ortho/health        → 200（未受影响）
HTTP  /                    → 200（Django 主站未受影响）
```

---

## ⚠️ 到期续期（2027-01-27 之前必须做）

阿里云免费证书**有效期只有 90 天，且不会自动续期**。到期不换，浏览器会直接报
「证书已过期」，所以建议在 **2027-01-15 前后**处理。

续期三步（跟首次申请完全一样，只是换了文件）：

**1. 重新申请并下载**

数字证书管理服务 → SSL 证书管理 → 个人测试证书（原免费证书）→ 创建证书
→ 域名填 `bpmdb.info`，验证方式选 **自动 DNS 验证**（域名 DNS 在同一账号下，全自动）
→ 签发成功后下载 **Nginx 格式**（pem + key）。

**2. 传到服务器并启用**

```bash
scp bpmdb.info.pem bpmdb:/etc/nginx/ssl/bpmdb.info.pem
scp bpmdb.info.key bpmdb:/etc/nginx/ssl/bpmdb.info.key

ssh bpmdb
chmod 600 /etc/nginx/ssl/bpmdb.info.key
chmod 644 /etc/nginx/ssl/bpmdb.info.pem
nginx -t && systemctl reload nginx    # 文件名没变，reload 即可加载新证书
```

> 文件名保持不变时，`reload` 就会读到新内容，不用改 nginx 配置。
> 想更保险的话把新文件按日期命名（如 `bpmdb.info.20270115.pem`），
> 改 443 块里的两行证书路径再 reload，出问题能立刻切回旧文件。

**3. 验证**

```bash
echo | openssl s_client -connect 47.108.196.132:443 -servername bpmdb.info 2>/dev/null \
  | openssl x509 -noout -dates        # 确认 notAfter 是新的
```

---

## nginx 配置结构

`/etc/nginx/sites-available/bpmdb.info` 里现在是**两个 server 块**：

| 块 | 作用 |
|---|---|
| `listen 80` | 原块。`/syri/` 改成 `return 301 https://...`；其余 location 原样保留 |
| `listen 443 ssl` | 从 80 块整块复制而来（7 个反代 location 一个不漏），多了证书两行 |

**为什么是复制而不是手写**：这台机器上的反代有 `/`（Django）、`/api/`、`/ortho/`、
`/syri/`、`/app_bsmdb_v0.02/`、shiny-server 等 7 处。手抄必漏，所以用
`deploy/enable_https.sh` 复制整块再改两行。脚本幂等、会自动备份。

生成 443 块的脚本（换证书后一般用不到，除非要重建）：

```bash
bash /tmp/enable_https.sh /etc/nginx/ssl/bpmdb.info.pem /etc/nginx/ssl/bpmdb.info.key
```

强制跳转的脚本（`deploy/force_https_syri.py`）：

- 只在「含 `listen 80` 的 server 块」内替换两个 location，**不会误改 443 块**
  （443 块里必须保留 `proxy_pass`，整文件 sed 会把它改坏）
- `nginx -t` 失败自动还原备份
- 幂等，重复执行会打印 `ALREADY_FORCED`

**回滚跳转**：

```bash
cp /etc/nginx/sites-available/bpmdb.info.bak_before_force_https.<时间戳> \
   /etc/nginx/sites-available/bpmdb.info
nginx -t && systemctl reload nginx
```

---

## 关键配置要点（改的时候别删）

```nginx
location /syri/ {
    auth_basic "SYRI Suite";
    auth_basic_user_file /etc/nginx/.htpasswd_syri;

    proxy_pass http://127.0.0.1:3839/;
    proxy_http_version 1.1;
    proxy_set_header Upgrade $http_upgrade;      # ← Shiny 的 WebSocket 靠这两行
    proxy_set_header Connection "upgrade";       # ← 删了页面能开但按钮点了没反应
    proxy_set_header Host $host;
    proxy_set_header X-Forwarded-Proto $scheme;  # ← 删了后端不知道真实协议

    proxy_read_timeout 3600s;                    # Shiny 长连接
    proxy_buffering off;                         # 关缓冲，否则进度条不刷新
    client_max_body_size 600m;                   # 上传 .out 用
}

## ACME 续期验证路径，不能删（虽然现在用阿里云证书，留着以备换回 LE）
location /.well-known/acme-challenge/ {
    root /var/www/certbot;
}
```

---

## 排障速查

| 现象 | 排查 |
|---|---|
| 浏览器报证书错误 | `openssl s_client -connect 47.108.196.132:443 -servername bpmdb.info` 看 `notAfter` 是否过期、SAN 是否含域名 |
| 页面能开但按钮没反应 | 443 块的 `Upgrade` / `Connection` 两行被删了（Shiny 的 WebSocket 断了） |
| 502 | `systemctl status syri-suite`，看 `logs/app.log`，3839 没起来 |
| 401 一直进不去 | `htpasswd -Bbc /etc/nginx/.htpasswd_syri lab1003 'lab1003ssl'` 重设后 `systemctl reload nginx`（`-c` 会清空其他用户） |
| 改完配置 403 | `nginx -T \| grep -A3 syri` 确认 443 块没有重复的 `server_name` 抢路由 |
| 用 IP 访问报证书错误 | **正常**。证书只对 `bpmdb.info` / `www.bpmdb.info` 有效，IP 没有证书，必须用域名 |

---

## 附：为什么最后没用 Let's Encrypt

2026-10-30 实测记录，供以后想换回 LE 时参考：

| 项 | 结果 |
|---|---|
| certbot 0.40.0 + nginx/webroot 插件 | ✅ 已装 |
| `acme-v02.api.letsencrypt.org` 可达 | ✅ 200 |
| ACME 验证路径 `/.well-known/acme-challenge/` | ✅ 实测 200 |
| ufw 443 | ✅ 已放行 |
| 阿里云安全组 443 | ✅ 最终放行 |
| **certbot 签发** | ❌ `no valid A records found for bpmdb.info`（重试 2 次均失败） |

原因：域名的 NS 是 `dns19/dns20.hichina.com`，国内 DNS（223.5.5.5、119.29.29.29）
与权威 DNS 直查都能拿到 `A 47.108.196.132`，但 Let's Encrypt 的验证节点在海外，
拿不到结果。这是国内域名配 LE 的典型症状。

**以后想换回 Let's Encrypt**（好处：90 天自动续期，永不用手动管）：
先确认海外能解析——`curl 'https://dns.google/resolve?name=bpmdb.info&type=A'`
能返回 IP 就说明通了，然后：

```bash
certbot certonly --webroot -w /var/www/certbot -d bpmdb.info --agree-tos \
  --register-unsafely-without-email --non-interactive
# 成功后把 443 块的证书路径指到 /etc/letsencrypt/live/bpmdb.info/ 再 reload
```

certbot 装完自带 systemd timer，会自动续期（`systemctl list-timers | grep certbot`，
`certbot renew --dry-run` 可演练）。

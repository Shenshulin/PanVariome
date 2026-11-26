# syri_suite Web 部署（服务器 47.108.196.132）

> **⚠️ 2026-10-30：`https://bpmdb.info/syri/` 已永久下线，线上只保留 `https://bpmdb.info/PanVariome/`**（2026-11-26 前叫 `/online/`，现 301 跳转）。
> nginx 里 `/syri`、`/syri/` 两条 location 改成了 `return 410`，`syri-suite.service`
> 已 `disable --now`（unit 文件仍保留），`/home/share/syri_suite` 目录也还在（572 K）。
> 下文关于 `/syri/` 的端口、重启、部署步骤**仅作为恢复备份时的参考**，默认已不再适用。
> 恢复办法：把 nginx 配置换回 `/root/backup_del_syri_20261030/bpmdb.info`，
> 再 `systemctl enable --now syri-suite`。

## 现状

| 项 | 值 |
|---|---|
| 访问地址 | **`https://bpmdb.info/syri/`**（HTTP 访问会自动 301 跳转过来） |
| 备用地址 | `https://www.bpmdb.info/syri/`（同一张证书的 SAN 里有）；`http://47.108.196.132/syri/` 会跳转到域名 |
| 账号 / 密码 | `lab1003` / `lab1003ssl`（nginx basic auth，bcrypt 哈希，改法见下） |
| 应用目录 | `/home/share/syri_suite` |
| 本地端口 | `127.0.0.1:3839`（systemd 托管，unit 名 `syri-suite`） |
| 默认页签 | 泛基因组分析（服务器上没有 SYRI 数据，自动跳过两个 SYRI 模式） |
| 部署形态 | **轻量分发版**：只带 `data/pangenome` 三张示例表（36 KB），不含 .out（6.5 GB）与索引库（3.8 GB）——服务器磁盘只剩 8.7 GB，装不下 |

服务器的约束（阿里云 ECS，Ubuntu 20.04）：2 核 / 3.7 GB 内存 / 40 GB 盘（已用 29 GB），
`MemoryMax=1500M` 限死了 Shiny 进程，超限会被 systemd 重启。

**HTTPS 已启用**（2026-10-30）：阿里云 DigiCert 免费证书，
有效期到 **2027-01-27**，`/syri/` 已强制 301 跳转 HTTPS。
90 天到期不会自动续，换证书与续期步骤见 **`deploy/HTTPS.md`**。

## 日常管理

```bash
ssh bpmdb                          # ~/.ssh/config 里的别名
systemctl status syri-suite        # 看状态
systemctl restart syri-suite       # 重启（改了 R 代码后必须重启）
tail -f /home/share/syri_suite/logs/app.log
nginx -t && systemctl reload nginx # 改 nginx 后
```

改访问账号 / 密码：

```bash
# 改已有用户的密码（保留文件里其他用户）
htpasswd -B /etc/nginx/.htpasswd_syri <用户名>

# 新增一个用户
htpasswd -B /etc/nginx/.htpasswd_syri <新用户名>      # 交互式输入密码

# 整体重建：清空所有旧用户，只留这一个（当前 lab1003 就是这么设的）
htpasswd -Bbc /etc/nginx/.htpasswd_syri lab1003 'lab1003ssl'

chmod 640 /etc/nginx/.htpasswd_syri
chown root:www-data /etc/nginx/.htpasswd_syri
systemctl reload nginx
```

`-B` 是 bcrypt（推荐），不加默认是 APR1（MD5 变体，较弱）。
`-c` 会**清空整个文件**，只在整体重建时用，别拿它改密码。

## 更新应用代码

本地打包只传需要的部分（不要把 db/、tests/、docs/ 带上去）：

```bash
cd D:/syri/syri_suite
tar czf /tmp/syri_suite.tar.gz R www data config global.R ui.R server.R run_app.R
scp /tmp/syri_suite.tar.gz bpmdb:/tmp/
ssh bpmdb 'tar xzf /tmp/syri_suite.tar.gz -C /home/share/syri_suite \
  && sed -i "s#http://47.108.196.132/ortho#http://127.0.0.1/ortho#" \
       /home/share/syri_suite/config/orthofinder.json \
  && systemctl restart syri-suite'
```

`sed` 那行是把 og 客户端指回本机的 orthofinder API（nginx `/ortho/`，无鉴权，
只监听本机回环可达）——每次覆盖 config 后都要重打一遍。

## 服务器环境（已装好）

- R 4.5.2（`/usr/bin/Rscript`），所需包装在 `/usr/local/lib/R/site-library`
  （本次补装了 `shinyFiles`、`ggiraph`，其余 460 个包原有）
- locale 必须用 `C.UTF-8`（写在 unit 文件里）。**不要写 zh_CN.UTF-8**——
  系统没装这个 locale，setlocale 会静默退回 C，R 随后无法解析含中文的
  .R 文件，报一堆毫无关联的 "Possible missing comma"。
- nginx `location /syri/` → `127.0.0.1:3839/`。Shiny 1.10 输出的是相对
  资源路径，所以只要访问地址带尾斜杠就能正确挂在子路径下；
  `location = /syri` 单独 301 补尾斜杠。
- OrthoFinder 在线计算服务（`og-api.service`，127.0.0.1:8099）见
  `deploy/og_api/README.md`，与本应用同一台机器。

## 以后要补 SYRI 数据怎么办

磁盘先扩容（阿里云控制台，40G → 100G+），然后：

```bash
# .out 文件压缩后传（fread 能直接读 .gz，只是首次读取慢几秒）
cd D:/syri && gzip -k -9 syri_out/*.out
scp syri_out/*.out.gz bpmdb:/home/share/syri_suite/syri_out/
scp syri_out/Bna_ZS11.gff3 bpmdb:/home/share/syri_suite/syri_out/
# 索引库直接传
scp db/gene_browser.db bpmdb:/home/share/syri_suite/db/
# 然后在 unit 里把 GB_DATA_DIR/GB_DB_PATH 指到真实路径（已预置好），重启
```

传完重启服务，两个 SYRI 页签会自动出现（`global.R` 末尾的
`GB_HAS_DB / GB_HAS_OUT / GB_HAS_SYRI` 检测，`ui.R` 用它选默认页签）。

## 相关文件

- `deploy/syri-suite.service` — systemd unit（本目录 → `/etc/systemd/system/`）
- `/etc/nginx/sites-available/bpmdb.info` — `/syri/` 与 `/ortho/` 两个
  location 都在里面；每次改动前先备份（本目录不含它的副本）

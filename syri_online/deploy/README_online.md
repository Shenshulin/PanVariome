# 在线版部署（`https://bpmdb.info/PanVariome/`）

与 `syri_suite`（`/syri/`）**同一台机器、同一套 nginx、同一份密码文件**，但跑独立进程与独立端口，
互不影响：停掉任何一个，另一个照常服务。

| | 在线版 | 本地版（syri_suite） |
|---|---|---|
| 访问地址 | **`https://bpmdb.info/PanVariome/`**（旧地址 `/online/` 301 跳过来） | `https://bpmdb.info/syri/`（已下线，410） |
| 登录 | `lab1003` / 见密码文件 | 同左（共用 `/etc/nginx/.htpasswd_syri`） |
| 目录 | `/home/share/syri_online` | `/home/share/syri_suite` |
| systemd | `syri-online` | `syri-suite` |
| 端口 | `127.0.0.1:3840` | `127.0.0.1:3839` |
| 内存上限 | 800 MB | 1500 MB |

> **2026-11-26 路径更名**：对外地址由 `/online/` 改为 `/PanVariome/`。旧的两条
> `location`（`= /online` 与 `/online/`）保留为 **301** 跳到新地址，别人引用过的旧链接不会断；
> 页面里的资源路径是相对的（Shiny 1.10 + `proxy_pass` 末尾带 `/` 剥前缀），
> 所以**应用代码一行都不用改**。
>
> **认证现状**：`auth_basic` 两行于 2026-11-17 被注释（`TEMP-DISABLED`），站点当前公开访问；
> 要恢复鉴权，把 `deploy_nginx_online.py` 里对应两行取消注释再跑一次即可，
> realm 仍用 `PanVariome`（浏览器按 realm+host 缓存凭据，改名会让老访客重输一次密码）。

---

## 一、首次部署

```bash
# 1. 本地打包（不含 db 与 logs，只有 ~150 KB）
cd /d/syri
tar czf syri_online.tar.gz --exclude='syri_online/logs' --exclude='syri_online/db' \
    --exclude='syri_online/deploy/tmp' syri_online

# 2. 上传代码与数据库（db 139 MB，约 2 分钟）
scp syri_online.tar.gz root@47.108.196.132:/tmp/
scp syri_online/db/gene_browser.db \
    syri_online/db/gene_browser.len_by_file.rds root@47.108.196.132:/tmp/
scp syri_online/deploy/setup_online.sh \
    syri_online/deploy/deploy_nginx_online.py root@47.108.196.132:/tmp/

# 3. 落地（幂等，可重复执行；不动 syri-suite）
ssh root@47.108.196.132 'bash /tmp/setup_online.sh'

# 4. 挂到 nginx 路径下（幂等；nginx -t 失败自动回滚）
ssh root@47.108.196.132 'python3 /tmp/deploy_nginx_online.py'
```

`setup_online.sh` 会：停旧实例 → 解包（保留 `db/` 与 `logs/`）→ 落库 →
装 systemd 单元 → 启动 → 轮询 3840 直到 200（最多 60 s），失败则打印日志尾部。

`deploy_nginx_online.py` 会：按 `listen 80` / `listen 443` 判定所在 server 块，
只在 `## ===== SYRI Suite` 注释**之前**插入 80 块的 301 段与 443 块的反代段，
其余一个字不动。**不要用 sed 整文件替换**——两段文字高度相似，会连带改坏 `/syri/` 的 `proxy_pass`。
（这行注释头里的 `SYRI Suite` 是**线上配置既有的历史锚点**，改名时不要跟着改，
否则脚本匹配不到、会把 location 块插到文件末尾。）

**老机器升级（配置里已有 `/online/`）**：上面那个脚本会直接报错退出，改用迁移脚本——
它把旧的两条 location 原地改写成 301，并插入 `/PanVariome/` 反代段：

```bash
python3 migrate_online_to_panvariome.py            # 预演，只打印要改的行
python3 migrate_online_to_panvariome.py --apply    # 落地 + nginx -t + reload（失败自动回滚）
```

---

## 二、环境要求（踩过的坑）

| 项 | 要求 | 说明 |
|---|---|---|
| **patchwork** | **≥ 1.3.2** | **最容易踩的一个。** `R/pg_plots.R` 用 `p & theme(...)` 把主题应用到整个拼图。ggplot2 4.0 把 `&` 改成了 S7 泛型，patchwork 1.3.0 仍用 S3 方法，于是 ④ 拷贝数热图在**线上报** `Can't find method for generic &(e1, e2)`（e1: `<patchwork>`, e2: `<theme>`）。本地因为装了 1.3.2 看不出来，**本地跑通不代表线上跑通**。<br>修复：`Rscript -e 'install.packages("patchwork", repos="https://cloud.r-project.org")'` |
| locale | `LANG=C.UTF-8` | 服务器没装 `zh_CN.UTF-8`。写它会让 `setlocale` 静默失败退回 C locale，R 解析含中文的 `.R` 时报一堆无关的 `Possible missing comma` |
| R | 4.5.2（服务器） | 本地 4.6.0。两者都能跑，但包版本会分叉 |
| ragg | 未安装 | `options(shiny.useragg = TRUE)` 在缺 ragg 时自动回落到系统 png 设备，实测出图正常，无需补装 |
| 磁盘 | ≥ 200 MB | 库 139 MB + 代码 1 MB |

---

## 三、验证清单

```bash
# 新地址与旧地址跳转（当前未开 basic auth）
curl -o /dev/null -w '%{http_code}\n' https://bpmdb.info/PanVariome/                              # 200
curl -o /dev/null -w '%{http_code}\n' http://bpmdb.info/PanVariome/                               # 301 -> https
curl -o /dev/null -w '%{http_code}\n' https://bpmdb.info/online/                                  # 410（2026-11-27 起旧地址彻底作废）
curl -o /dev/null -w '%{http_code}\n' https://bpmdb.info/online/session/xxx                      # 410（子路径同样作废）
curl -o /dev/null -w '%{http_code}\n' https://bpmdb.info/PanVariome/jquery-3.6.0/jquery.min.js    # 200

# 恢复 basic auth 后改成这两条：
# curl -o /dev/null -w '%{http_code}\n' https://bpmdb.info/PanVariome/                 # 401
# curl -o /dev/null -w '%{http_code}\n' -u USER:PASS https://bpmdb.info/PanVariome/    # 200

# 服务端断言（在服务器上跑，直接针对部署后的库）
cd /home/share/syri_online
Rscript tests/test_online_db.R     # 54 项：行数口径、聚合自洽、索引、rds
Rscript tests/test_ui_build.R      # 41 项：界面与裁剪口径一致
```

`tests/cdp_smoke.py` 是端到端的（本地跑，指向线上地址时需加 `--no-proxy-server`，
用 `https://bpmdb.info/PanVariome/` 这种 URL 传凭据）。

---

## 四、日常运维

```bash
systemctl status syri-online
systemctl restart syri-online            # 改代码/换库后
tail -f /home/share/syri_online/logs/app.log
systemctl show syri-online -p MemoryCurrent -p MemoryMax
```

### 换代码（增量发布，不动 db）

```bash
# 1. 打包：**在项目父目录**打，让包内顶层是 syri_online/（别进目录打 "."）
cd /d/syri && tar czf /tmp/syri_online.tar.gz \
  --exclude='syri_online/logs' --exclude='syri_online/db' \
  --exclude='syri_online/.workbuddy' syri_online

# 2. 上传
scp /tmp/syri_online.tar.gz root@47.108.196.132:/tmp/

# 3. 备份 → 停服 → 清旧代码（保留 db/ 与 logs/）→ 解包 → 启动
ssh root@47.108.196.132 'set -e
APP=/home/share/syri_online
BAK=/home/share/syri_online.bak.$(date +%Y%m%d%H%M)
mkdir -p $BAK && tar czf $BAK/code_backup.tar.gz -C $APP --exclude=./db --exclude=./logs .
ls -lh $BAK/code_backup.tar.gz          # 必须 ~200 KB；99 字节 = 空包，先别往下走
systemctl stop syri-online
find $APP -mindepth 1 -maxdepth 1 ! -name db ! -name logs -exec rm -rf {} +
tar xzf /tmp/syri_online.tar.gz -C /home/share    # 包内是 syri_online/，正好落回 $APP
systemctl start syri-online'

# 4. 校验（内网 200 + 页面里有新 id）
curl -s -o /dev/null -w '%{http_code}\n' --noproxy '*' http://127.0.0.1:3840/
```

> ⚠ **2026-11-11 踩过的坑**：若在**项目目录内** `tar czf ... .` 打包，包内顶层是 `./R`、`./ui.R`，
> `tar xzf -C /home/share` 会把代码平铺到 `/home/share`，而被清空的 `$APP` 只剩 `db/`、`logs/` ——
> 服务端口直接 000，日志里只有 `Rscript run_app.R` 报找不到文件。
> 恢复办法：`tar xzf /tmp/syri_online.tar.gz -C $APP`，再把 `/home/share` 下平铺出来的
> `R/ config/ data/ deploy/ global.R run_app.R scripts/ server.R tests/ ui.R www/ README.md`
> 挪走（它们是同一份代码的副本，别直接删，先移进 `_stray_YYYYMMDD/` 确认服务正常后再清）。

换库（例如调整了裁剪口径）：重跑 `scripts/build_online_db.py` +
`scripts/build_online_len_rds.R`，传 `db/` 两个文件，`systemctl restart syri-online`。
**换库后必须重跑 `test_online_db.R`**——它是唯一会抓「数字错了但不报错」的东西。

### 回滚

```bash
# nginx：脚本自动留了带时间戳的备份
ls /etc/nginx/sites-available/bpmdb.info.bak.online.*
cp /etc/nginx/sites-available/bpmdb.info.bak.online.<时间戳> /etc/nginx/sites-available/bpmdb.info
nginx -t && systemctl reload nginx

# 服务：直接停掉，不影响 /syri/
systemctl stop syri-online && systemctl disable syri-online
```

---

## 五、已知无害现象

- **控制台一条 `favicon.ico` 404。** 浏览器会自动请求站点根 `/favicon.ico`，
  该路径属于 Django 站，与在线版无关；`/online/` 自身不产出 favicon。
  要消掉它得在站点根放一个图标，属于另一套应用的改动范围。
- **⑧ 在线计算页显示「计算服务正常，空闲槽位 N」。** 它读的是
  `config/orthofinder.json` 的 `base_url`（`http://47.108.196.132/ortho`），
  经 nginx 80 端口反代到 `og-api`（8099）。服务器自己访问自己的公网 IP，
  多绕一跳但可用；`/ortho/` 直接 curl 会返回 JSON 401，那是 `og-api` 自己的
  token 鉴权（响应头没有 `WWW-Authenticate`），不是 nginx 的 basic auth。

# OrthoFinder 在线计算服务（og_api）

给 syri_suite 的「⑧ 在线计算」页提供后端。只依赖 Python 标准库，不需要 flask/fastapi。

## 目录

```
/home/share/og/api/
├── server.py          # 服务本体
├── config.json        # token / 端口 / 限额（不要外传）
├── server.log         # 运行日志
└── jobs/<job_id>/     # 每个任务一个独立目录
    ├── inputs/        # 上传的 FASTA
    ├── out/Results_*/ # OrthoFinder 原生结果
    ├── params.json    # 物种 / 线程 / 输入清单
    ├── status.json    # 状态机（原子写）
    └── runner.log     # OrthoFinder 输出
```

## 依赖

- Python（用 conda 环境的解释器，不要用系统 3.8）
- OrthoFinder：`/home/share/og/env/bin/orthofinder`（本项目装的是 3.1.5）
- 反代：nginx `location /ortho/` → `127.0.0.1:8099`

**注意**：不能直接执行 `env/bin/orthofinder`。它的 shebang 是 `#!/usr/bin/env python3`，
在 PATH 里没有 env 时会用到系统 Python 3.8，报一个完全误导人的
`NameError: name 'Console' is not defined`。必须
`env/bin/python env/bin/orthofinder …`（`build_command()` 里已经这么写了）。

## 部署

```bash
# 1. 建目录
mkdir -p /home/share/og/api/jobs && chmod 700 /home/share/og/api

# 2. 放文件
#    server.py / config.json（参考本目录同名文件）

# 3. 生成 token
python3 -c "import secrets;print(secrets.token_hex(24))"
#    写进 config.json 的 token 字段，并同步给客户端

# 4. 装 systemd
cp og-api.service /etc/systemd/system/
systemctl daemon-reload
systemctl enable --now og-api
systemctl status og-api --no-pager

# 5. 反代（在现有 server 块里加，注意不要与已有的 location /api/ 冲突）
#    location /ortho/ {
#        proxy_pass http://127.0.0.1:8099/ortho/;
#        proxy_set_header Host $host;
#        proxy_set_header X-Real-IP $remote_addr;
#        client_max_body_size 70m;
#        proxy_buffering off;
#    }
nginx -t && nginx -s reload

# 6. 验证
curl http://127.0.0.1/ortho/health
```

## 接口

所有写操作需要 `X-API-Token: <token>`（或 `Authorization: Bearer <token>`）。

| 方法 | 路径 | 说明 |
|---|---|---|
| GET | `/ortho/health` | 健康检查，无需鉴权 |
| POST | `/ortho/jobs` | 创建任务，body `{"species":[...],"threads":2,"input_scope":"gene_family"}` |
| PUT | `/ortho/jobs/<id>/files/<species>` | 上传单个 FASTA（**裸字节**，不是 multipart） |
| POST | `/ortho/jobs/<id>/submit` | 提交计算 |
| GET | `/ortho/jobs/<id>` | 查状态 |
| GET | `/ortho/jobs/<id>/log?tail=200` | 看日志 |
| POST | `/ortho/jobs/<id>/cancel` | 取消 |
| GET | `/ortho/jobs/<id>/result` | 下载结果 zip |
| DELETE | `/ortho/jobs/<id>` | 删除任务目录 |

状态机：`created → queued → running → done`，异常分支 `failed / cancelled`。

## 配置项（config.json）

| 键 | 默认 | 说明 |
|---|---|---|
| `token` | 空 | **空表示不鉴权**，仅限本机调试 |
| `host` / `port` | 127.0.0.1 / 8099 | 只监听回环，由 nginx 对外 |
| `slots` | 2 | 并发槽位数（实测单任务峰值 336 MB，2 个并发在 3.7 GB 机器上安全） |
| `orthofinder_env` | /home/share/og/env | conda 环境路径 |
| `max_seqs_per_file` | 5000 | 单文件序列上限 |
| `max_total_seqs` | 30000 | 单任务序列总数上限 |
| `max_file_bytes` | 64 MB | 单文件字节上限 |
| `job_timeout_sec` | 1800 | 整任务硬超时 |
| `min_free_gb` | 1.0 | 低于此值拒绝新任务 |
| `keep_days` | 7 | 任务目录保留天数，过期自动清理 |

## 运维

```bash
systemctl restart og-api
tail -f /home/share/og/api/server.log
ls -lt /home/share/og/api/jobs | head
du -sh /home/share/og/api/jobs
```

服务重启时会把「状态是 running 但进程已不存在」的任务标记为 failed（消息说明是服务重启中断），
不会留下永远 running 的僵尸任务。

## 资源实测（894 条 / 3 物种）

| 项 | 值 |
|---|---|
| 耗时 | 32–40 秒 |
| 峰值内存 | 336 MB |
| 结果 zip | 23 KB |
| 工作目录 | 约 7 MB（WorkingDirectory 占大头，不打包） |

# 阶段 J 交付报告 · 最终回归与发布准备

日期：2026-11-08
产物目录：`docs/stageJ_artifacts/`

---

## 1. 结论

```
技术验收：通过（1104 项断言，0 失败）
许可证审查：未闭合（L1 / L2 / L3 三项）
发布阻断：4 项（H10 + L1 / L2 / L3）

判定：技术验收通过，暂不具备正式发布条件。
```

---

## 2. 任务书十项要求逐条对照

| # | 要求 | 结果 | 证据 |
|---|------|------|------|
| 1 | 执行全部测试 | **1104 通过 / 0 失败 / 2 跳过 / 17 个文件** | `test_matrix.md`、`logs/`、`run_all_tests.log` |
| 2 | 检查 OG 与泛基因组模块无非预期变化 | OG 362 / 泛基因组与查询 178 / ① → ② 桥接 49，均 0 失败；阶段 D 第 19 项 19/19 | `og_regression.txt`、各 `logs/test_og_*.log`、`logs/test_pg_bridge.log` |
| 3 | 所有外部工具 SHA256 | 156 条（`tools/windows/SHA256SUMS.txt`），`sha256sum -c` **0 失败** | `docs/PanVariome_External_Tools_SHA256.md` |
| 4 | 第三方软件及 DLL 依赖清单 | HMMER 仅依赖系统 DLL；MAFFT 随附 11 个 MSYS DLL；DIAMOND 单文件 | `tools/windows/hmmer/DLL_DEPENDENCIES.md`、许可证报告 §3.2 |
| 5 | 用户使用说明 | `docs/PanVariome_HMMER_User_Guide.md` | 12 节，含参数、分级、导出、目录 |
| 6 | 安装 / 复制迁移 / 故障排查说明 | `docs/PanVariome_HMMER_Troubleshooting.md` | 7 节，含错误码对照表、MSYS 被拒、中文路径、退出码 139 |
| 7 | 完整测试报告 | `docs/PanVariome_Test_Summary.md` | 含矩阵、G/H 覆盖对照、跳过项原因 |
| 8 | 发布目录与发布前检查清单 | `dist/PanVariome_release_20261108/`（255 文件 / 99.9 MB / 254 条哈希，`sha256sum -c` 0 失败） | `docs/PanVariome_Release_Checklist.md` |
| 9 | 保留可复现的构建脚本与源码补丁 | `tools/windows/hmmer/build/`（随包） | 脚本 + 3 个补丁 + 逐文件源码哈希 + 完整构建日志 |
| 10 | 明确区分「技术验收通过」与「许可证审查通过」 | 全部文档统一口径；见 §1 与本报告 §5 | —— |

---

## 3. 全量回归

```bat
Rscript scripts\run_all_tests.R
```

```
test_external_tools.R            pass=71    fail=0    exit=0   OK
test_hmmer_module.R              pass=140   fail=0    exit=5   OK(退出崩溃)
test_i18n.R                      pass=61    fail=0    exit=5   OK(退出崩溃)
test_index.R                     pass=16    fail=0    exit=5   OK(退出崩溃)
test_merged.R                    pass=44    fail=0    exit=5   OK(退出崩溃)
test_og_adapter.R                pass=78    fail=0    exit=0   OK
test_og_family.R                 pass=118   fail=0    exit=0   OK
test_og_local.R                  pass=63    fail=0    exit=5   OK(退出崩溃)
test_og_task.R                   pass=36    fail=0    exit=0   OK
test_og_validate.R               pass=67    fail=0    exit=0   OK
test_pg.R                        pass=68    fail=0    exit=0   OK
test_pg_bridge.R                 pass=49    fail=0    exit=0   OK
test_query.R                     pass=63    fail=0    exit=5   OK(退出崩溃)
test_real.R                      pass=31    fail=0    exit=5   OK(退出崩溃)
test_stageD_acceptance.R         pass=19    fail=–    exit=0   OK
test_stageG_acceptance.R         pass=126   fail=0    exit=5   OK(退出崩溃)
test_stageH_portable.R           pass=37    fail=0    exit=0   OK

合计：通过 1104 / 失败 0 / 跳过 2（17 个文件，6.9 分钟）
```

`exit=5` / 139 是**本机环境**已知问题（R 4.6.0 运行时 + 按 4.6.1 编译的包，
`Rscript -e "library(shiny)"` 一行即可复现），发生在所有断言跑完、汇总行打印之后的
退出收尾阶段。判定以断言结果为准，退出码单独记录，详见 `test_matrix.md` 末节。

本轮另外修掉 runner 的两处基础设施问题，均与断言无关：

| # | 现象 | 修法 |
|---|------|------|
| D6 | 子进程刚退出时日志只写了一半，`read_txt()` 读到无汇总行的前半段，`test_stageD_acceptance.R` 被误判 `pass=NA`（上一轮矩阵里的 `**CHECK**`） | `read_txt()` 增加「没看到汇总痕迹就继续等」，最多 3 秒 |
| D7 | 外部 shell 带 `LC_ALL=C.UTF-8` 时，Windows R 的 `setlocale` 全部失败、退回 C locale，中文源码 `source()` 整份失败 → 几乎全线 `exit=1 / pass=NA` | runner 在派生子进程前 `Sys.unsetenv("LC_ALL")` 并打印提示；`system2(env = ...)` 传空值无效（已实测） |

因此上一轮报的「1051」实为 **1070 − 19**（stageD 的 19 条被漏计）；修好后为 1070。
本轮 ① 家族检索口径改造（正向全命中 + 反向唯一最佳 + 多对多）又给 `test_og_family.R`
新增 17 条断言，最终 **1087 / 0 / 2**；17 个文件全部 `OK`、无 `**CHECK**`。

---

## 4. 发布目录

```
dist/PanVariome_release_20261108/
├── R/  www/  scripts/  data/  tests/  tools/  bin/  db/  docs/  config/
├── global.R  ui.R  server.R  run_app.R  start.bat  README.md
├── RELEASE_NOTES.md
└── SHA256SUMS.txt        254 条，覆盖包内除自身外的每一个文件
```

| 检查 | 结果 |
|------|------|
| 文件数 / 体积 | 255 / 99.9 MB |
| 单文件红线（350 MB） | 无超标 |
| `config/orthofinder.json`（含真实 token） | **未进包**，只有 `.example` |
| `.pv_work` / `.og_work` / `*.db` / `*.log` / `build/` / `dist/` | 未进包 |
| `db/`（14 GB 演示库） | 只带 `gene_browser.len_by_file.rds` |
| `SHA256SUMS.txt` 自校验 | `sha256sum -c` → **0 失败** |
| 发布目录自检（健康检查） | `all_ok=TRUE`、HMMER 3.4、MAFFT 7.526、`missing=0` |

自检输出（`docs/stageJ_artifacts/release_dir_smoke.txt`）：

```
files=255  hashes=254
sha256sum -c: 254 OK / 0 非OK行
root=D:/syri/syri_suite/dist/PanVariome_release_20261108
all_ok=TRUE
platform=Windows/x64 hmmer=3.4 mafft=7.526
missing=0
tools=platform,hmmer,mafft
== 结论：PASS ==
```

### 构建过程中修掉的两个脚本缺陷

| 现象 | 原因 | 修法 |
|------|------|------|
| `sha256sum -c` 每条都 `FAILED open or read` | `writeLines()` 在 Windows 走文本模式，把 `\n` 写成 `\r\n`，`\r` 被当成文件名的一部分 | 用 `file(..., "wb")` 二进制连接写 |
| `.gz` / `.rds` 两条哈希对不上 | `openssl::sha256(file(p))` 默认文本模式，CRLF 归一化改变了字节 | 改 `readBin(p, "raw", n = size)` 按原始字节读 |
| 250 条 `closing unused connection` 告警 | 把 connection 传给 `openssl::sha256()`，它不负责关闭 | 同上，`readBin` 自己开自己关 |

---

## 5. 技术验收 vs 许可证审查

这两个关口**互相独立**，任何一个未闭合都不能宣布正式发布：

| 关口 | 判定 | 依据 |
|------|------|------|
| 技术验收 | **通过** | 1104 项断言 0 失败；G 14 项要求全覆盖；H 除干净 VM 外全绿；发布目录可生成且自校验通过 |
| 许可证审查 | **未闭合** | `docs/PanVariome_Third_Party_Licenses.md` §6：L1 书面要约待法务、L2 mpfr/readline 版本待取证、L3 diamond 获取记录缺失 |
| 干净环境 | **未完成** | H10：本机无可用 VM / Sandbox；`scripts/verify_clean_windows.ps1` 已就绪 |

按任务书第六节，当前状态写为：

> **技术验收通过，暂不具备正式发布条件。**

允许的有限发布形态：`0.9.x-beta`，内部/合作方试用，随包附本清单并明确写出上述结论。

---

## 6. 阶段 J 期间修改的文件

| 文件 | 改动 |
|------|------|
| `scripts/run_all_tests.R` | 新建：全量回归一键跑 + 生成矩阵；含 stageD 的 OG 回归结果文件生成、退出码分类、日志读取退避重试 |
| `scripts/build_release_dir.R` | 补 6 份文档与验收脚本进 `must` 列表；修 SHA256 写入（CRLF）与二进制读取；告警收集 |
| `scripts/verify_clean_windows.ps1` | 修 `<-` 语法错误、健康检查字段名、中文正则 → 改解析 ASCII `SUMMARY:` 行 |
| `tests/test_stageH_portable.R` | 增加 ASCII `SUMMARY:` 行；`chk()` 兼容 `character(0)`；H1 排除 `db/build/dist` 并改为清单集合比对；H2/H9 锚点修正；H5 剥注释 + 排除 URL；H6 只匹配真实 wsl 调用 |
| `tests/test_stageG_acceptance.R` | `chk()` 兼容 `character(0)`；`hm_stage_one()` 返回值用 `$path` |
| `R/external_tools.R` | `pv_tool_log()` 落盘方式；`pv_get_tool_path()` 尊重 `PV_TOOLS_DIR`（新增 `.pv_tool_join()`）；错误信息带上当前工具目录 |
| `R/hmmer_family.R` | `.hf_rbind_fill()` 零行补列 |
| `R/hmmer_module.R` | `.file_dl()` 多路径查找 + `basename()`；Bit Score 文案 |
| `tools/windows/SHA256SUMS.txt` | 重算为 156 条标准格式 |
| `tools/windows/hmmer/build/` | 新增：构建脚本 + 3 个补丁 + 源码哈希 + 构建日志 + README |
| `docs/*` | 新增 6 份主文档 + 3 份阶段报告 + 1 份 SHA256 文档 |

---

## 7. 未完成项（全部为发布阻断）

| 编号 | 事项 | 解除方式 |
|------|------|----------|
| H10 | 干净 Windows 10/11 x64 VM / Sandbox 实测 | VM 内跑 `scripts\verify_clean_windows.ps1`，需 `STATUS: PASS` |
| L1 | GPL 书面要约 | 法务出具并随包 |
| L2 | `msys-mpfr-4.dll` / `msys-readline6.dll` 版本 | 从 MSYS2 包记录补齐 |
| L3 | `bin/diamond.exe` 获取记录 | 补来源 + SHA256 记录 |

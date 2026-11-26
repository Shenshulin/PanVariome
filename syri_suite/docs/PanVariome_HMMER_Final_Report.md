# PanVariome · HMMER 基因家族鉴定 · 最终交付报告

版本：PanVariome 0.9.x（内置 HMMER 3.4 / MAFFT 7.526，Windows x64 便携）
周期：2026-11-07（阶段 F → 阶段 J）
文档版本：2026-11-07

---

## 1. 结论

**技术验收：通过。**
**许可证审查：未闭合。**
**正式发布条件：暂不具备（4 项阻断，见 §9）。**

按任务书第六节的判定口径，当前状态应标记为
**「技术验收通过，暂不具备正式发布条件」**，可以按 `0.9.x-beta` 作为内部/合作方试用版分发。

不满足的 4 项全部是**外部条件**，不是代码问题：

| 编号 | 阻断项 | 性质 |
|------|--------|------|
| H10 | 干净 Windows 10/11 x64 VM / Sandbox 实测未完成 | 本机无可用虚拟化环境，已提供可复现脚本 |
| L1 | GPL 书面要约需法务书面确认 | 法律流程 |
| L2 | mpfr / readline 精确版本无内嵌版本串可证 | 取证 |
| L3 | `diamond.exe` 获取记录缺失 | 取证 |

---

## 2. 交付范围

阶段 A–E（工具链可行性、外部工具统一管理、核心业务逻辑）此前已完成。本轮从阶段 F 起
连续推进到阶段 J，不再逐阶段等待确认：

| 阶段 | 内容 | 结果 |
|------|------|------|
| F | Shiny UI 集成（第三种模式、子模式 A/B、进度/日志/取消、结果区、导出） | 完成 |
| G | 功能与交互验收（14 项） | 126 通过 / 0 失败 |
| H | 端到端 + 可移植 / 类干净环境 | 37 通过 / 0 失败 / **1 阻断** |
| I | 许可证审查 | 材料齐备，**3 项未闭合** |
| J | 最终回归与发布准备 | 见 §5–§8 |

---

## 3. 架构：HMMER 是怎么接进来的

### 3.1 三层复用，不新造轮子

```
R/external_tools.R   阶段 D：工具定位 / 运行 / 日志 / 取消 / 工作根      （1261 行）
      ↑
R/hmmer_family.R     阶段 E：HMMER 业务（参数、校验、运行链、分级、导出）（1510 行）
      ↑
R/hmmer_task.R       阶段 F：任务化（提交 / 轮询 / 取消 / 报告 / ZIP /   （800 行）
                              worker 生命周期）
      ↑
R/hmmer_module.R     阶段 F：Shiny UI + server                        （940 行）
scripts/hmmer_worker.R       后台 worker（独立进程）
```

- **外部程序只经 `R/external_tools.R`**。`R/` 目录里没有一处 `system2()` 直接调 hmm\* 或 mafft
  （阶段 H 静态断言：直接拼 `tools/windows` 的调用 0 处）。
- **不依赖用户 PATH**：PATH 缩到 `C:\Windows\System32;C:\Windows` 仍能跑通全链路。
- **不要求安装** WSL / Ubuntu / Conda / MSYS2 / HMMER / MAFFT：全部在 `tools/windows/` 里。

### 3.2 两级目录（会话隔离 + 任务隔离）

| 目录 | 位置 | 内容 |
|------|------|------|
| 进程控制目录 | `%TEMP%\hmmer_jobs\<会话令牌>\<任务号>\` | `task.json` / `status.json` / `report.json` / `cancel` / `worker.pid` / `worker.log` / `input/` |
| 计算目录 | `<PV_WORK_ROOT>\.pv_work\<任务号>\` | `work/`（中间文件、原始输出、`tool_log.jsonl`）、`results/`（交付结果） |

会话令牌不同 → 两个人同时用同一台机器互不干扰（阶段 G 用同名上传文件验证过）。

### 3.3 后台 worker 与进程级取消

- 主进程 `system2(Rscript, wait = FALSE)` 起 `scripts/hmmer_worker.R`，立刻返回。
- worker 自己 `sink()` 日志（父进程不持有句柄，避免 Windows 上文件句柄泄漏）。
- 取消：写 `cancel` 文件 → 父进程取消检查闭包 → `pv_run_external(cancel_poll_ms=)` 轮询 →
  `taskkill /F /T` 杀进程树 → `process_killed = TRUE`。**不是只停进度条。**

### 3.4 结果与 OG 的隔离边界（硬约束，2026-11-08 收窄）

- HMMER 结果**不写** `GeneCount.tsv`、**不生成** Orthogroups 文件、**不直接写** `rv$gc` / `rv$og` / `rv$gc_file`。
- 允许的只有一条通道：完成后把「结果目录 + 摘要」挂到共享 `rv$hmmer_last`，由 ② 数据页
  调 `pg_bridge_hmmer()` 转成「模型 × 物种」矩阵（带 `source` 标记）后才进入 ③–⑧。
- 阶段 G 用 `.og_work` 目录 mtime 不变 + 结果目录里无 `GeneCount`/`Orthogroups` + 模块源码里
  没有 `rv$gc`/`rv$og` 三重证据固定这一条。
- 背景：原约束是「完全不进 ②–⑧」。产品决定（2026-11-08）改为「可以进，但必须显式载入、
  且行是模型/家族成员而不是 OG」。转化逻辑集中在 `R/pg_bridge.R`，`tests/test_pg_bridge.R` 覆盖。

### 3.5 零外部依赖的 ZIP

ZIP 由 base R 手写（stored 不压缩 + CRC32 查表 + UTF-8 文件名标志 `0x0800`），
不引入任何 R 包。单个 ZIP 上限 4 GB。

---

## 4. 用户看到的东西

- 左栏「同源推断模式」变成三选一，第三项是「基因家族鉴定（HMMER）」。
- 子模式 A（已有 HMM）与 B（参考蛋白现场建模型）各有自己的输入区与提示。
- 参数四项：Full E-value / Domain E-value / 最低 HMM Coverage / 最低 Bit Score（可选）+ CPU。
- 进度条显示当前阶段与百分比，右栏实时日志每秒刷新，「取消」是真杀进程。
- 结果区：摘要卡 → 下载区 → HMM Coverage / Bit Score 直方图 → 每物种候选数 →
  序列级命中表（可筛选/排序/分页，点行看蛋白详情与 domain 明细）→ Domain 表 → METHODS。
- 导出：完整 ZIP + 9 个分文件 + 「当前表格视图 CSV」；模式 B 另可下载
  MAFFT 比对 / Stockholm / 构建的 HMM。

详见 `docs/PanVariome_HMMER_User_Guide.md`。

---

## 5. 测试与证据

### 5.1 阶段 G（功能与交互）

`tests/test_stageG_acceptance.R` → **126 通过 / 0 失败 / 0 跳过**
日志：`docs/stageG_artifacts/stageG_final_126_0_0.log`

| 小节 | PASS |
|------|------|
| G1 三种模式切换 | 16 |
| G2 原两模式回归（真实执行 5 个 OG 测试脚本） | 6 |
| G3 模式 A（2 模型 × 2 物种） | 7 |
| G4 模式 B（MAFFT → hmmbuild → hmmsearch） | 6 |
| G5 多模型 × 多物种（2 × 3） | 6 |
| G6 参数落命令行（`-E 10 --domE 10 --cpu 2`） | 10 |
| G7 命中 / 无命中 / 工具失败 三态 | 10 |
| G8 表格筛选排序分页（真实 DT） | 11 |
| G9 CSV 与 ZIP 逐字节比对 | 14 |
| G10 中间文件导出（aln / sto / hmm） | 8 |
| G11 多会话隔离 | 8 |
| G12 与 OG 隔离 | 6 |
| G13 中文 + 空格路径 | 7 |
| G14 上传校验九类 | 11 |

### 5.2 阶段 H（端到端 + 可移植）

`tests/test_stageH_portable.R` → **37 通过 / 0 失败 / 0 跳过 / 1 阻断**
日志：`docs/stageH_artifacts/stageH_final_37_0_0_1.log`

关键结论：

- 副本在 `D:/syri/_pvtest/H_clean/中文 目录/PanVariome 副本`，文件清单与源**完全一致**（缺失 0 / 多余 0）。
- PATH 缩到 System32 后：`health.all_ok=TRUE`、HMMER 3.4、MAFFT 7.526、14 个受管工具路径全部落在副本内。
- 副本里真实跑模式 B：`state=done`、2 条命中、9 个阶段全跑、中文物种名原样保留。
- `tools/` 146 个文件：PE 105 / **ELF 0** / 其他 29 / 空 12。
- 5 个 HMMER exe 的导入表只有 `KERNEL32` + `api-ms-win-crt-*`，**无 msys / libgcc / libwinpthread**。
- `PV_TOOLS_DIR` 指向空目录时立即 `[TOOL_MISSING]`，**绝不回落到 PATH**。

### 5.3 阶段 J（全量回归）

一键脚本：`scripts/run_all_tests.R` → `docs/stageJ_artifacts/test_matrix.md`

```
合计：通过 1015 / 失败 0 / 跳过 2，共 16 个测试文件，用时 6.9 分钟
```

> 以上是阶段 J 首次执行时的**历史快照**，保留原值备查。当前口径与数字见
> `docs/PanVariome_Test_Summary.md`（1087 通过 / 0 失败 / 2 跳过 / 17 文件）与
> `docs/stageJ_artifacts/test_matrix.md`。其中 `test_og_family.R` 已因 ① 家族检索
> 「正向全命中 + 反向唯一最佳 + 多对多」口径改造由 101 条增至 118 条。

| 测试文件 | 通过 | 失败 | 跳过 | 结论 |
|----------|------|------|------|------|
| `test_external_tools.R` | 71 | 0 | 1 | PASS |
| `test_hmmer_module.R` | 134 | 0 | 0 | PASS |
| `test_i18n.R` | 61 | 0 | – | PASS |
| `test_index.R` | 16 | 0 | – | PASS |
| `test_merged.R` | 44 | 0 | – | PASS |
| `test_og_adapter.R` | 78 | 0 | – | PASS |
| `test_og_family.R` | 101 | 0 | 0 | PASS |
| `test_og_local.R` | 63 | 0 | 1 | PASS |
| `test_og_task.R` | 36 | 0 | 0 | PASS |
| `test_og_validate.R` | 67 | 0 | – | PASS |
| `test_pg.R` | 68 | 0 | – | PASS |
| `test_query.R` | 63 | 0 | – | PASS |
| `test_real.R` | 31 | 0 | – | PASS |
| `test_stageD_acceptance.R` | 19 | – | – | PASS（19/19） |
| `test_stageG_acceptance.R` | 126 | 0 | 0 | PASS |
| `test_stageH_portable.R` | 37 | 0 | – | PASS（1 阻断项，见 §9） |

两点必须说明，不能含糊过去：

1. **退出码 139 / 5 ≠ 测试失败。** 本机 R 是 4.6.0，而 shiny / bslib / DT / ggplot2 /
   data.table / RSQLite 是按 4.6.1 编译的。凡是 `library(shiny)` 过的 Rscript 进程，
   在**所有断言跑完、汇总行已打印之后**的退出收尾阶段会崩。最小复现：

   ```bat
   Rscript -e "library(shiny)"    :: 退出码 139
   Rscript -e "cat('hi\n')"       :: 退出码 0
   ```

   不含本项目任何代码即可复现，因此判定以「断言结果 + 汇总行 + `[FAIL]` 行数」为准，
   退出码单独记录。日志里每一条都留着完整的 PASS 行。

2. **2 个跳过都是「本机构造不出该反例」，不是失败被藏起来**：
   - `test_external_tools.R`：`[SKIP] 自动换根（本机所有候选根均允许 MSYS 建目录）` ——
     换根逻辑本身在阶段 H 的 H9 里用真实反例（`C:/Windows/System32` 被拒）验证过；
   - `test_og_local.R`：`[SKIP] 库路径缺失时点名 jsonlite（本机系统库里就有 jsonlite，构造不出来）`。
   - 另：`test_og_task.R` 的在线部分依赖远端服务，本次可达，36 项全跑；服务不可达时会
     按设计跳过在线段并打印 `服务不可达，跳过在线部分`（阶段 G 曾观察到该分支，5 项 + 1 跳过）。

---

## 5.4 阶段 J 的其他产出一览

| 产出 | 文件 |
|------|------|
| 外部工具 SHA256 清单 | `docs/PanVariome_External_Tools_SHA256.md` + `tools/windows/SHA256SUMS.txt`（155 条） |
| DLL 依赖清单 | `tools/windows/hmmer/DLL_DEPENDENCIES.md` + 本文 §7 |
| 发布目录 | `dist/PanVariome_release_<日期>/` + 全目录 `SHA256SUMS.txt` |
| 发布说明 | 发布目录内 `RELEASE_NOTES.md` |
| 干净机器验收脚本 | `scripts/verify_clean_windows.ps1`（纯 ASCII，PowerShell 5.1 语法解析通过） |

---

## 6. 本轮修掉的真实缺陷

全部是用户会真实碰到的，不是测试调整。

| # | 位置 | 问题 | 影响 |
|---|------|------|------|
| D1 | `R/external_tools.R` `pv_tool_log()` | `cat(..., useBytes = TRUE)` —— `cat()` 没有这个参数，`TRUE` 被当成第三个待打印对象 | 每行日志末尾多 `TRUE`、下一行开头变成 `TRUE{...}`，整份 `tool_log.jsonl` 不是合法 JSONL |
| D2 | `R/hmmer_family.R` `.hf_rbind_fill()` | 对 0 行 data.frame 用标量 `NA` 补列 | 多模型 × 多物种时，任一「模型 × 物种」零命中就让**整个任务失败**——把「无命中」错判成「分析失败」，正是任务书禁止的行为 |
| D3 | `R/hmmer_module.R` `.file_dl()` | 只在 `results/` 根找文件；`.hmm` 直接把 `models/family.hmm` 拼进下载文件名 | 模式 B 的「MAFFT 比对」「Stockholm」下载恒为 77 字节占位文本；「构建的 HMM」下载报 `cannot open file .../models/...` |
| D4 | `R/external_tools.R` `pv_get_tool_path()` | 算了 `.pv_tools_dir()` 却从不使用 | `PV_TOOLS_DIR` 被静默忽略；`pv_tools_layout()` 报的目录与实际解析的文件不一致；指向空目录时偷偷拿到项目内旧路径，掩盖工具缺失 |
| D5 | `scripts/verify_clean_windows.ps1` | ① `$miss <- @()`（R 语法混进 PowerShell）② 用中文正则解析汇总行 ③ 健康检查读 `t$ok` / `$hmmer$version`（真实字段是 `attr(all_ok)` / `$detected_version`） | 脚本**语法错误直接跑不起来**；即使跑起来健康检查也恒为 FALSE |

修复后都有对应用例固定：D1→G6、D2→G5、D3→G10、D4→H6、D5→PowerShell 语法解析通过。

---

## 7. 构建与复现

### 7.1 HMMER 3.4（从官方源码重建）

| 项 | 值 |
|----|-----|
| 源码 | `hmmer.tar.gz`（HMMER 3.4, Aug 2023） |
| 源码 SHA256 | `ca70d94fd0cf271bd7063423aabb116d42de533117343a9b27a65c17ff06fbf3` |
| 工具链 | Rtools45 MSYS2 + MinGW-w64 GCC 14.3.0，`--host=x86_64-w64-mingw32`，`-O2 -static` |
| 补丁 1 | `01_llp64_uintptr.patch` —— LLP64 指针截断（4 个文件 24 行，`unsigned long` → `uintptr_t`）。不打这个补丁 `hmmbuild` 直接 `0xC0000005` |
| 补丁 2 | `02_drop_daemon_targets.py` —— 关掉 Windows 上不需要的守护进程目标 |
| 补丁 3 | `03_ssi_binary_mode.patch` —— SSI 文件以二进制模式打开，避免 CRLF 破坏索引 |
| 构建材料 | `tools/windows/hmmer/build/`（**随包分发**，含脚本、补丁、逐文件源码哈希、完整构建日志） |
| 一键重建 | `/c/rtools45/usr/bin/bash.exe tools/windows/hmmer/build/build_windows.sh` |

> 必须用 Rtools 自带 bash 启动：Git Bash 会混用两套 MSYS 运行时，`expr` 的 BRE 参数被改写，
> configure 报 `invalid variable name: '0'`。脚本里有守卫会检测并明确提示。

### 7.2 MAFFT 7.526（官方 Windows 包，零修改）

- 官方文件全部原样保留，**一个字节都没改**。
- 仅新增 `usr/bin/pv_mafft`（本项目入口脚本，用 `env -i` 起干净环境再 exec 官方脚本）。
- 随附 11 个 MSYS DLL 全部保留。

### 7.3 可复现的构建前提

| 需求 | 说明 |
|------|------|
| `TMPDIR` / `TMP` / `TEMP` 指向可写本地盘 | gcc 在部分机器上写不进系统 `%TEMP%` |
| 用 Rtools 的 bash | 见上 |
| 不需要 HMMER/MAFFT 预装 | 补丁从 pristine tarball 应用 |

源码级一致性用 `tools/windows/hmmer/build/SOURCE_HASHES.txt` 逐文件校验；二进制一致性用
`tools/windows/SHA256SUMS.txt` 校验。

---

## 8. 许可证审查状态

完整报告：`docs/PanVariome_Third_Party_Licenses.md`
随包许可证文本：`tools/windows/mafft/LICENSES/`、`tools/windows/hmmer/LICENSE/`

| 组件 | 许可证 | 结论 |
|------|--------|------|
| HMMER 3.4 / Easel | BSD-3-Clause | 义务已履行（版权声明 + 许可证全文 + 修改说明 + 源码） |
| MAFFT 7.526 | BSD-3-Clause（官方 license.txt 原文已收录） | 义务已履行，零修改 |
| 11 个 MSYS DLL | GPL-3.0 / LGPL-3.0 / LGPL-2.1 / BSD 混合，**逐个确认** | 已提供 GPL/LGPL 全文、源码获取途径、书面要约渠道 |
| GCC runtime 例外 | GCC Runtime Library Exception | 已收录 |
| DIAMOND 2.2.8 | GPL-3.0 | 已声明，但**获取记录缺失**（L3） |

审查方法上坚持了任务书的要求：**不靠 MAFFT 官方网页一句许可证声明推断整个 ZIP**，而是
对每个 DLL 用 VersionInfo 与内嵌字符串取证（如 `msys-2.0.dll` = 2.6.0 + 内嵌 `GCC: (GNU) 5.3.0`、
`gmp` 6.1.0、`iconv` 1.14、`intl` 0.19.7、`z` 1.2.8、`ncursesw6` 6.0.20161001、
`pcre` 8.38、`magic` 5.28）。

**未闭合的 3 项**：

| 编号 | 内容 | 为什么没闭合 |
|------|------|-------------|
| L1 | GPL 书面要约（written offer）需法务出具 | 属法律文件，不能由工程侧代签 |
| L2 | `msys-mpfr-4.dll` / `msys-readline6.dll` 无内嵌版本串 | 只能推定 3.1.x / 6.3，取证不足 |
| L3 | `bin/diamond.exe` 的获取渠道无记录 | 缺下载来源与校验记录 |

三项都不影响「源码已提供、许可证全文已随包、版权声明齐备」这一事实，但按任务书要求
**不得据此宣布许可证审查通过**。

---

## 9. 发布阻断项

| 编号 | 阻断项 | 复现 / 解除方式 |
|------|--------|-----------------|
| H10 | 干净 Windows x64 VM / Sandbox 实测 | 在 VM 里执行 `powershell -ExecutionPolicy Bypass -File scripts\verify_clean_windows.ps1`，需输出 `STATUS: PASS` 并附完整日志 |
| L1 | GPL 书面要约 | 法务出具并随包 |
| L2 | mpfr / readline 版本 | 从 MSYS2 包数据库或 `pacman -Q` 记录补齐 |
| L3 | diamond 获取记录 | 补下载来源 + SHA256 记录 |

---

## 10. 交付物清单

### 六份主文档（`docs/`）

| 文件 | 内容 |
|------|------|
| `PanVariome_HMMER_Final_Report.md` | 本文件 |
| `PanVariome_HMMER_User_Guide.md` | 用户使用说明（安装、两种子模式、参数、结果解读、导出） |
| `PanVariome_HMMER_Troubleshooting.md` | 故障排查（错误码对照、中文路径、MSYS 被拒、退出码 139） |
| `PanVariome_Third_Party_Licenses.md` | 第三方依赖许可证清单表（逐组件、逐 DLL） |
| `PanVariome_Release_Checklist.md` | 发布前检查清单（技术/许可证/交付物/发布包四组） |
| `PanVariome_Test_Summary.md` | 测试总结（全量矩阵 + 各阶段结论） |

### 阶段报告（`docs/`）

`stageF_delivery_report.md`、`stageG_delivery_report.md`、`stageH_delivery_report.md`、
`PanVariome_External_Tools_SHA256.md`，以及 `stageE_*`、`stageD_*` 历史报告。

### 原始测试日志（`docs/*_artifacts/`）

`stageG_artifacts/`、`stageH_artifacts/`、`stageJ_artifacts/logs/`（每个测试一份完整输出）。

### 脚本

| 文件 | 用途 |
|------|------|
| `scripts/run_all_tests.R` | 全量回归一键跑 + 生成测试矩阵 |
| `scripts/verify_clean_windows.ps1` | 干净机器验收（纯 ASCII，PowerShell 5.1 兼容） |
| `scripts/build_release_dir.R` | 生成发布目录 + 全目录 SHA256 + RELEASE_NOTES |
| `scripts/hmmer_worker.R` | HMMER 后台 worker |

---

## 11. 明显没做、也不打算做的事

| 事项 | 原因 |
|------|------|
| 把 HMMER 结果写进 GeneCount / OG 矩阵 | 任务书明确禁止；结果是「家族成员鉴定」不是同源群 |
| 在结果页加「一键送进 ②–⑧」 | 同上，会诱导用户把两类证据混用 |
| 引入 testthat 作为发行依赖 | 任务书要求用项目原生测试框架 |
| 用 mock 代替真实 HMMER/MAFFT 跑验收 | 任务书明确禁止 |
| 把 `db/`（14 GB 演示库）打进发布包 | 发布包只带 `db/gene_browser.len_by_file.rds` |
| 在干净 VM 未实测的情况下标 PASS | 任务书明确禁止；已标 BLOCKED 并给可复现脚本 |

---

## 12. 一句话总结

HMMER 已经作为**第三种独立的同源推断模式**完整接进 PanVariome：UI、后台任务、进度与
进程级取消、结果解读、筛选排序分页、CSV 与 ZIP 导出、模式 B 的 MAFFT/Stockholm/HMM
中间产物全部可用；与 OG 工作流严格隔离，原两种模式零回归；中文与空格路径、清空 PATH、
整包复制都能跑通。技术上可以交付；许可证与干净 VM 这两道关还没走完，所以**不标正式发布**。

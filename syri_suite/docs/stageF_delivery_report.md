# PanVariome 阶段 F 交付报告

**阶段**：F — HMMER 基因家族鉴定的 Shiny UI 集成
**完成时间**：2026-11-07
**范围**：把阶段 E 的 HMMER 业务逻辑接进「泛基因组分析 → ① 同源推断」页，作为**第三种独立模式**；原有「全对全比对」「参考家族检索」两个模式行为不变。
**结论**：功能与验收项全部完成，0 失败；阶段 G 未启动（按要求停在本阶段）。

---

## 1. 交付清单（对应任务书第九节 9 项）

| # | 交付物 | 位置 | 状态 |
|---|---|---|---|
| 1 | 修改后的 `og_module.R`（三模式接入） | `R/og_module.R` | 完成 |
| 2 | UI/server 辅助代码 | `R/hmmer_module.R`、`R/hmmer_task.R`、`scripts/hmmer_worker.R`、`www/pg.css`、`global.R` | 完成 |
| 3 | 新增测试 | `tests/test_hmmer_module.R`（原生框架，134 项断言） | 完成 |
| 4 | 三种模式切换运行记录 | `docs/stageF_artifacts/mode_switch_log.txt`、`ui_smoke_log.txt` | 完成 |
| 5 | HMMER 模式真实运行结果 | `docs/stageF_artifacts/run_log.txt` + `modeA/` + `modeB/` | 完成 |
| 6 | ZIP 下载验证 | `docs/stageF_artifacts/zip_verify_log.txt` + 两个 `.zip` | 完成 |
| 7 | 原有 OG 功能回归报告 | `docs/stageF_artifacts/og_regression_log.txt` | 完成（989 通过 / 0 失败） |
| 8 | 多会话隔离测试报告 | `docs/stageF_artifacts/session_isolation_log.txt` | 完成（25 通过 / 0 失败） |
| 9 | 尚未解决的问题 | 本文第 7 节 | 完成 |

### 代码改动一览

| 文件 | 性质 | 说明 |
|---|---|---|
| `R/hmmer_module.R` | 新增 ~810 行 | ①页 HMMER 模式的 UI（左栏/右栏/结果区）+ server；会话结束处理 |
| `R/hmmer_task.R` | 新增 ~770 行 | 任务层：校验、暂存、提交、轮询、取消、读结果、打包 ZIP、清理 |
| `scripts/hmmer_worker.R` | 新增 | 后台进程：自己写 `worker.log`、把 cancel 文件包成 `cancel_check` 交给 `hf_run()` |
| `R/og_module.R` | 修改 | `og_mode` 加第三项；原两模式的左栏/右栏/结果区整段包进 `conditionalPanel`；`og_submit` 在 HMMER 模式下直接返回；末尾挂 `hmmer_server()` |
| `R/hmmer_family.R` | 微调 | hmmsearch 阶段内细粒度进度事件（只发事件，不写 `ctx$stages`，业务逻辑零改动） |
| `global.R` | 修改 | 新增 `source("R/hmmer_task.R")`、`source("R/hmmer_module.R")` |
| `www/pg.css` | 追加 | `.hm-adv` 折叠参数、`.hm-steps` 进度步骤、`.hm-result` / `.hm-kv` / `.hm-detail-tbl` / `.hm-seq`、`.hm-dl` 下载按钮行 |

---

## 2. 三模式结构（任务书第二、三节）

`og_mode` 现在是三选一：`all_vs_all`（默认）/ `family` / `hmmer`。切换靠 `conditionalPanel`，**没有任何一个模式的输入、参数、结果被搬进共享的 `rv`**，所以：

- 切走再切回来，HMMER 已上传的文件、物种名、检查结果都还在（见 `mode_switch_log.txt` 第 3 段）；
- 切到 HMMER 不会触发 OG 的计算，OG 状态栏保持原本文案；
- 切到 OG 模式时 HMMER 的 `state` 仍是 `idle`，不会被动启动；
- `og_submit` 在 HMMER 模式下直接 `return()`，两条链路互不干扰。

五区域布局：①子模式（A 已有 HMM / B 参考蛋白建模型）②输入文件（物种名可编辑）③参数（Full/Domain E-value、HMM Coverage、Bit Score 可选、CPU；高级参数默认折叠在 `<details class="hm-adv">`）④运行状态（5 步 / 8 步进度、当前模型×物种、日志、取消）⑤结果展示（摘要、每物种计数、High/Partial/Low、Coverage 与 Bit Score 分布图、序列级表、蛋白详情、Domain 表、下载区）。

整页渲染冒烟（`ui_smoke_log.txt`）：`source(global.R)` 后直接渲染 `og_ui()`，HTML 37,133 字符；三个模式标签齐全，原有两模式的 `og_files` / `og_ref` / `og_min_identity` / `og_scope` / `og_submit` 全都还在，HMMER 的 11 个控件也都在位，`og_mode` 分流在 HTML 里体现为 3 个 `data-display-if` 条件面板。

**HMM Coverage 的分母是模型长度**（`hmm_to - hmm_from + 1` 除以 `qlen`），不是蛋白质长度 —— 结果页 METHODS 与参数说明都写明了这一点；`run_log.txt` 里有复算校验：modeA 10 行、modeB 7 行，全部一致。

---

## 3. 真实运行结果（交付第 5 项）

工具：HMMER 3.4 / MAFFT 7.526（阶段 D 统一管理）。

### 模式 A（已有 HMM，2 模型 × 2 物种）

- 输入：`proteome_A.faa`（6 条，Species_A）、`proteome_B.faa`（3 条，Species_B）、`modelA.hmm`、`modelB.hmm`
- 结果：序列级命中 **7**，Domain **10**，high=6 / partial=1 / low=0，耗时 7.0 s
- 产物：9 个必需文件 + `raw_hmmer/`（4 组 tblout/domtblout/stdout/stderr + 2 个 hmmstat）+ `models/`（2 个 HMM）
- ZIP：30 条目，132.1 KB

### 模式 B（参考蛋白建 HMM，1 参考家族 × 2 物种）

- 流程：MAFFT 比对（约 4.8 s）→ Stockholm 校验 → hmmbuild → hmmstat → hmmsearch
- 结果：序列级命中 **5**，Domain **7**，high=4 / partial=1 / low=0，耗时 10.6 s
- 产物：9 个必需文件 + `raw_hmmer/`（含 `reference.aln.faa`、`reference.sto`）+ `models/family.hmm`
- ZIP：23 条目，119.2 KB

**分档验证**：`A_partial` 那条命中的 HMM Coverage ≈ 0.4118（< 0.5）判为 `partial_domain`，同时它的**蛋白覆盖率 ≈ 1** —— 两条覆盖率分母不同，正好证明了「Coverage 衡量命中区覆盖模型的程度，而不是蛋白质整体长度」。

**无命中不是失败**：单独构造的无命中用例 `state = done`、计数全 0、9 个文件照样产出（见测试 D 段）。

---

## 4. ZIP 下载验证（交付第 6 项）

`zip_verify_log.txt`，用系统 `unzip` 独立校验，不复用业务代码：

- 结构合法（能正常解析，条目数 30 / 23）
- 顶层目录就是任务号（`hm_pv_20261107_160626_6215ede7_10768` / `hm_pv_20261107_160633_5ffbc575_10768`）
- 条目集合与源结果目录**完全一致**（不多不少）
- **逐文件 md5 全等**（30/30、23/23）
- 阶段 E 的 9 个必需文件齐全；模式 B 额外提供 `reference.aln.faa`、`reference.sto`、`family.hmm`

ZIP 由 base R 手写（stored 不压缩 + CRC32 查表 + UTF-8 文件名标志 0x0800），打包源就是 `report.json` 里回传的本次任务 `results` 目录，不重新计算、不补造内容。

---

## 5. 与 OG 流程隔离（任务书第五节）

- HMMER 全程**不写** `GeneCount.tsv`、不生成 OG 矩阵、不载入②数据页、不参与③–⑧；
- 没有「一键送入 ②–⑧」按钮；
- 原有全对全/参考家族检索流程、`strict` / `family` / `forward_only` 语义零改动；
- `hmmer_server(input, output, session)` **不接收 `rv`**，物理上没有写全局数据的通道（测试 E 段有一条断言专门守这个）；
- 演示脚本在提交 HMMER 任务后检查 `rv$gc`、`rv$og` 仍为 `NULL`（`mode_switch_log.txt` 第 5 段）。

---

## 6. 测试与回归（交付第 3、7、8 项）

### 6.1 新增模块测试 `tests/test_hmmer_module.R`

原生 `chk()/skip()/sect()` 框架（**没有**为测试引入 testthat 发行依赖）。**134 项断言，0 失败**，覆盖任务书第八节要求的 16 项：

| 段 | 内容 |
|---|---|
| A | 页面结构、三模式共存、隔离静态断言（含「本文件不写 `rv$gc` / GeneCount」——先剥注释再断言，避免命中注释里的说明文字） |
| B | 任务层纯函数：步骤表、参数归一、独立 ID 落盘、校验器各类错误 |
| C | 真实运行：双模型×双物种、9 个必需文件、ZIP 逐字节、模式 B 全链路 |
| D | 无命中 / 运行失败 / 用户取消 / 取消后无残留进程 |
| E | `shiny::testServer` 驱动模块：提交后校验 `task.json` 里的物种名与参数与界面一致 |

### 6.2 全量回归（`og_regression_log.txt`）

```
tests/test_external_tools.R                  71 / 0
tests/test_hmmer_module.R                   134 / 0
tests/test_i18n.R                            61 / 0
tests/test_index.R                           16 / 0
tests/test_merged.R                          44 / 0
tests/test_og_adapter.R                      78 / 0
tests/test_og_family.R                      101 / 0
tests/test_og_local.R                        64 / 0
tests/test_og_task.R                         36 / 0
tests/test_og_validate.R                     67 / 0
tests/test_pg.R                              68 / 0
tests/test_query.R                           63 / 0
tests/test_real.R                            31 / 0
tests/test_stageD_acceptance.R               19 / 0
tests/testthat/test_hmmer_family.R          136 / 0
---------------------------------------------
TOTAL pass=989 fail=0 files_with_problem=0
```

结论：原有 OG 全部测试与阶段 D/E 的验收测试**全绿**，无回归。

### 6.3 多会话隔离（`session_isolation_log.txt`，25 / 0）

两个会话（token `3f7c1a9e5b2d4c60` / `b81d04f6a2e37c95`）并发提交，输入文件名刻意取得一样（都叫 `proteome_A.faa`），只有物种名不同：

- 控制目录 `tempdir()/hmmer_jobs/<token>/<job_id>/` 分开；任务号、计算目录（`.pv_work/<task_id>/results`）分开；
- 结果内容各自只含自己的物种（`Sp_Alpha` / `Sp_Beta`），互不串；
- 会话 A 取消自己的第二个任务，A 的第一个任务与会话 B 的任务状态都不受影响；
- 清理只影响本会话。

---

## 7. 尚未解决的问题 / 已知限制

1. **没有浏览器截图**。本机没有可用的浏览器自动化/截图工具，任务书第 4 项要求的「截图**或**运行记录」交的是运行记录（`mode_switch_log.txt`），由 `shiny::testServer` 真实驱动 `og_server` + `hmmer_server` 产出，内容是各场景下的状态栏文案与 `rv` 检查结果，不是手写。
2. **R 4.6.0 运行时 + 4.6.1 编译包**：本机 R 进程退出时会 segfault（退出码 139），但输出与汇总行都正常。所有回归一律以 stdout 汇总行为准，不看退出码。这是环境混装问题，与代码无关。
3. **i18n 未覆盖 HMMER 新文案**。`tests/test_i18n.R` 61 项全过，但它覆盖的是既有词条；HMMER 模式的中文文案目前是模块内直接写死的，没有进词典。当前应用以中文为主，不影响使用；若要做双语，需要补一轮词条。
4. **会话结束的清理是尽力而为**。关页面时若任务仍在跑，只写 cancel 标记、不同步等 worker 退出（Shiny 单线程，阻塞会拖住其他会话），控制目录留给系统临时目录回收。已在运行中的任务会被真正终止（进程级取消），不会留 orphan 计算。
5. **控制目录删除有约 4 s 的句柄窗口**。实测任务进入 `cancelled` 后，worker 进程还要约 3.7–3.8 s 才放开 `worker.log`，所以 `hm_cleanup_job()` 默认重试 16×250 ms。超窗口仍删不掉会返回 `ok = FALSE`，不假装成功。
6. **规模未压测**。物种数上限 30、模型数上限 30 是配置值（`.HM_CFG$max_proteomes/max_models`），只在 2×2、1×2 的小样例上跑通；真实大蛋白组（上万条序列 × 多模型）的耗时与内存没有实测数据。
7. **家族矩阵走独立格式（未来）**。按任务书要求，HMMER 结果不生成 OG 矩阵；将来若要接入下游，必须用独立格式，本阶段没有实现，也没有预留「一键送入」入口。

### 本阶段顺手修掉的三个 Windows 缺陷（都影响阶段 F 的行为，记录在此）

1. **`worker.log` 句柄泄漏**：原来用 `system2(wait = FALSE, stdout = <job_dir 里的文件>)` 重定向 worker 输出，Windows 上父进程会一直持有该文件句柄 —— 每提交一个任务泄漏一个句柄，且任务控制目录永远删不掉。改为 worker 自己 `sink()` 到 `worker.log`，主进程把子进程输出丢到 `NUL`。
2. **`hm_worker_alive()` 恒为 FALSE**：用 `taskkill /FI "PID eq <pid>"` 判断存活，而 `system2` 不会给带空格的参数加引号，taskkill 报 `Invalid argument/option - 'eq'`，匹配永远失败。改为读 `tasklist /FO CSV /NH` 的 PID 列表。
3. **`hm_cleanup_job()` 静默失败**：Windows 上 `unlink(recursive = TRUE)` 遇锁返回 0 但仍失败，函数却总返回 `TRUE`。改为重试 + 如实返回 `ok`。

> 附带影响：测试里原来用 `mafft.exe` 计数做的「取消后无残留进程」检查，其实也一直是 `0 -> 0` 的空转（MAFFT 在本机是经 bash 脚本包起来的，进程表里没有这个镜像名）。现在改为盯 `pv_run_external` 的异步 helper（`Rscript`/`Rterm`）进程数，且取消时机改为「进度到 MAFFT **且** helper 进程数真的涨上去了」才发取消请求 —— 这样 `process_killed = TRUE` 才是真的杀到了进程树。

---

## 8. 复现方式

```bash
export PATH="/c/Program Files/R/R-4.6.0/bin:/c/Program Files/R/R-4.6.0/bin/x64:$PATH"
export R_LIBS="C:/Users/Shenshulin/AppData/Local/R/win-library/4.6;C:/Program Files/R/R-4.6.0/library"
export LC_ALL=en_US.UTF-8                       # 必须：C locale 下 source() 含中文的文件会整份失败
export TMPDIR=/d/syri/_pvtest/tmp TMP=/d/syri/_pvtest/tmp TEMP=/d/syri/_pvtest/tmp
cd /d/syri/syri_suite

Rscript tests/test_hmmer_module.R               # 模块测试 134 项
Rscript /d/syri/_pvtest/stageF_demo.R           # 重新生成 modeA/modeB 与两个 ZIP
bash    /d/syri/_pvtest/zip_verify.sh           # ZIP 逐字节校验
Rscript /d/syri/_pvtest/probe_f_switch.R        # 三模式切换运行记录
Rscript /d/syri/_pvtest/probe_f_isolation.R     # 多会话隔离
bash    /d/syri/_pvtest/run_regression_f.sh     # 全量回归
```

**本阶段到此停止，不进入阶段 G。**

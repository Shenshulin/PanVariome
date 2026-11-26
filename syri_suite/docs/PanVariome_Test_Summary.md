# PanVariome · HMMER 交付 · 测试总结

日期：2026-11-08
测试框架：项目原生 R 脚本（不引入 testthat 作为发行依赖）
一键入口：`scripts/run_all_tests.R`
机器可读矩阵：`docs/stageJ_artifacts/test_matrix.md`
原始日志：`docs/stageJ_artifacts/logs/`、`docs/stageG_artifacts/`、`docs/stageH_artifacts/`

---

## 1. 总览

```
17 个测试文件   通过 1104   失败 0   跳过 2   用时 6.9 分钟
```

| 层次 | 文件 | 结果 |
|------|------|------|
| 单元/模块 | `test_external_tools.R`、`test_hmmer_module.R` | 211 通过 / 0 失败 |
| 界面与 i18n | `test_i18n.R`、`test_merged.R` | 105 通过 / 0 失败 |
| 原有 OG 流程 | `test_og_adapter/family/local/task/validate.R` | 362 通过 / 0 失败 |
| 泛基因组与查询 | `test_pg.R`、`test_query.R`、`test_real.R`、`test_index.R` | 195 通过 / 0 失败 |
| ① → ② 桥接 | `test_pg_bridge.R` | 49 通过 / 0 失败 |
| 阶段 D 验收 | `test_stageD_acceptance.R` | 19/19 通过 |
| 阶段 G 验收 | `test_stageG_acceptance.R` | 126 通过 / 0 失败 |
| 阶段 H 验收 | `test_stageH_portable.R` | 37 通过 / 0 失败 / 1 阻断 |

> 阶段 F 的模块测试在阶段 G 的 G1–G5 与 `test_hmmer_module.R` 里重复覆盖，没有单独再列一份。
> 相对上一版（1070）的 +17 全部来自 `test_og_family.R` 新增的「正向全命中 + 反向最佳 +
> 多对多」断言（101 → 118）；退出时崩溃的文件与跳过 2 项口径未变。

---

## 2. 每个测试文件的结论

| 测试文件 | 通过 | 失败 | 跳过 | 结论 | 备注 |
|----------|------|------|------|------|------|
| `test_external_tools.R` | 71 | 0 | 1 | PASS | 跳过项：本机构造不出「MSYS 全部被拒」场景 |
| `test_hmmer_module.R` | 140 | 0 | 0 | PASS | 退出码 5（环境，见 §4）；含 6 条新布局断言 |
| `test_i18n.R` | 61 | 0 | – | PASS | 退出码 5（环境） |
| `test_index.R` | 16 | 0 | – | PASS | 退出码 5（环境） |
| `test_merged.R` | 44 | 0 | – | PASS | 退出码 5（环境） |
| `test_og_adapter.R` | 78 | 0 | – | PASS | |
| `test_og_family.R` | 118 | 0 | 0 | PASS | 新增 17 条：多对多关系、重复 (gene, ref) 去重、宽松阈值、n_hit/n_pair、源码接线 |
| `test_og_local.R` | 63 | 0 | 1 | PASS | 跳过项：本机系统库有 jsonlite，构造不出缺失场景 |
| `test_og_task.R` | 36 | 0 | 0 | PASS | 在线部分本次可达 |
| `test_og_validate.R` | 67 | 0 | – | PASS | |
| `test_pg.R` | 68 | 0 | – | PASS | |
| `test_pg_bridge.R` | 49 | 0 | – | PASS | 本轮新增：family 转置 / HMMER 计数 / 失败分支 / ③ 分类衔接 / 按钮状态 |
| `test_query.R` | 80 | 0 | – | PASS | 退出码 5（环境）；本轮 +17 条分面可读性断言 |
| `test_real.R` | 31 | 0 | – | PASS | 真实库 15 样本 / 902,841 SV |
| `test_stageD_acceptance.R` | 19 | – | – | PASS | 19/19；第 19 项读本轮 OG 回归结果文件 |
| `test_stageG_acceptance.R` | 126 | 0 | 0 | PASS | 14 项要求全覆盖 |
| `test_stageH_portable.R` | 37 | 0 | – | PASS | 1 项 BLOCKED＝干净 VM（发布阻断 H10） |

---

## 3. 阶段 G / H 的覆盖对照

### 阶段 G（14 项要求 → 126 条断言）

| 任务书要求 | 用例 | PASS |
|-----------|------|------|
| 1 三种同源推断模式切换 | G1 | 16 |
| 2 原有两种模式功能回归 | G2 | 6 |
| 3 HMMER 模式 A | G3 | 7 |
| 4 HMMER 模式 B | G4 | 6 |
| 5 多 HMM 多物种 | G5 | 6 |
| 6 参数正确传至实际命令 | G6 | 10 |
| 7 正常命中 / 无命中 / 工具失败 | G7 | 10 |
| 8 表格筛选排序分页 | G8 | 11 |
| 9 CSV 与 ZIP 导出 | G9 | 14 |
| 10 自定义 HMM 中间文件导出 | G10 | 8 |
| 11 多用户会话隔离 | G11 | 8 |
| 12 与 OG 工作流隔离 | G12 | 6 |
| 13 中文与空格路径 | G13 | 7 |
| 14 上传文件校验 | G14 | 11 |

### 阶段 H（10 项要求 → 37 通过 + 1 阻断）

| 要求 | 结论 |
|------|------|
| H1 独立测试副本 | PASS（副本与源文件清单一致，缺失 0 / 多余 0） |
| H2 清空 PATH 后调用全部外部程序 | PASS（14 个工具路径全在副本内） |
| H3 中文目录 + 空格目录 | PASS |
| H4 整个文件夹复制到另一个目录 | PASS（真实跑模式 B，`state=done`） |
| H5 工具路径全为项目相对路径 | PASS（无写死盘符） |
| H6 不调用系统 HMMER / MAFFT / WSL | PASS（空工具目录必报 TOOL_MISSING） |
| H7 无 Linux ELF | PASS（146 文件，ELF 0） |
| H8 外部 DLL 依赖 | PASS（HMMER 仅系统 DLL；MAFFT 11 个 MSYS DLL 随包） |
| H9 MSYS 被拒必须显式报错 | PASS |
| H10 干净 Windows x64 VM / Sandbox | **BLOCKED（发布阻断）** |

---

## 4. 「退出码 139 / 5」到底是什么

**不是测试失败，也不是产品缺陷。** 本机环境：R 4.6.0 运行时 + 按 4.6.1 编译的包。

最小复现（不含本项目任何代码）：

```bat
Rscript -e "library(shiny)"
:: 进程在所有语句执行完之后崩溃，退出码 139

Rscript -e "cat('hi\n')"
:: 退出码 0
```

即：只要加载过 shiny，Rscript 在**退出收尾**阶段就会触发访问违规。测试脚本此时早已
跑完全部断言并打印了汇总行。

处理方式（`scripts/run_all_tests.R` 已内置）：
判定以「汇总行 + `[FAIL]` 行数 + 失败计数」为准，退出码单独记录并在矩阵里标注
`PASS（退出时崩溃，环境）`。**没有把任何失败改成跳过，也没有放宽断言。**

潜在影响与建议：
- 不影响数据正确性（结果早已落盘）；
- 用户按 `Ctrl+C` 关闭程序时可能看到一行 `Segmentation fault`，已在
  `docs/PanVariome_HMMER_Troubleshooting.md` 第 4 节写明自检方法与处理办法；
- 把 R 升到与包一致的小版本（4.6.1）或重装这些包后现象消失。

---

## 5. 测试过程中修掉的真实缺陷

| # | 缺陷 | 由哪个用例暴露 |
|---|------|---------------|
| D1 | `pv_tool_log()` 写出的 JSONL 每行混入 `TRUE`，整份不是合法 JSON | G6（要从日志取命令行） |
| D2 | `.hf_rbind_fill()` 对 0 行 data.frame 用标量补列 → 某「模型 × 物种」零命中让整个任务失败 | G5 |
| D3 | 模式 B 的 MAFFT / Stockholm 下载恒为 77 字节占位文本；`.hmm` 下载路径含子目录 | G10 |
| D4 | `pv_get_tool_path()` 忽略 `PV_TOOLS_DIR`，与 `pv_tools_layout()` 不一致 | H6 |
| D5 | `verify_clean_windows.ps1` 语法错误（`<-` 赋值）+ 中文正则 + 健康检查字段读错 | PowerShell 语法解析 |
| D6 | 全量 runner 在子进程刚退出时读到「只写了一半」的日志 → `pass=NA`，把 `test_stageD_acceptance.R` 的 19 条误判成需人工核对 | 上一轮全量矩阵 `**CHECK**` |
| D7 | 外部 shell 带 `LC_ALL=C.UTF-8` 时，所有子进程退回 C locale，中文源码 `source()` 失败 → 全线 `exit=1 / pass=NA` | 本轮一次误报的全量运行 |
| D8 | 基因查询「按基因分面」的三张图用「总高封顶 → 分面均分」，基因一多每分面只剩几十像素；区域分布图与 SV 矩阵的容器高度还写死在 430 / 400px，把按需长高的图又压回去 | 用户在油菜数据上一次查 20–50 个基因 |

D6 的修法是在 `read_txt()` 里等汇总痕迹出现（最多 3 秒），D7 的修法是在派生子进程前
`Sys.unsetenv("LC_ALL")`；`system2(env = c(LC_ALL = ""))` 无效，因为 R 会丢掉空值（已实测）。
这两项都属于**测试基础设施**，不是产品缺陷，也没有改动任何断言。

> 关于总数的跳变：最初版本是 **1021 / 16 文件** → 加 `test_pg_bridge.R` 的 49 条 =
> **1070 / 17 文件** → 本轮 ① 口径改造给 `test_og_family.R` 加了 17 条 =
> **1087 / 17 文件** → 本轮修基因查询「分面过多」bug 给 `test_query.R` 加了 17 条 =
> **1104 / 17 文件**。中间一次全量报「1051」是因为 D6 让 `test_stageD_acceptance.R`
> 的 19 条被算成 `pass=NA`，即 **1070 = 1051 + 19**。各步增量没有重复计数。

### 基因查询「分面过多」的修复覆盖（D8）

**现象**：在「已有油菜数据 → 基因查询」里一次查几十个基因，下面几张图会糊成一片 ——
柱子被压成一条线、y 轴刻度叠成 `0 0 0`、矩阵热图缩成密集条带。

**两个根因**（都得修，只修一个不够）：

1. **高度算法方向反了**。旧式子是 `min(1600, 基因数 × 250 + 90)`：先给一个总高上限，
   再让所有分面均分。50 个基因时每分面只剩 32px，扣掉 strip 与刻度就装不下柱子。
2. **容器高度写死**。区域分布图的 `plotOutput` 固定 `430px`、SV 矩阵用默认 `400px`，
   而 `renderPlot(height = ...)` 算出来的上千像素被 CSS 压回固定盒子 —— 基因越多压得越狠。
   这两处 `height` 没有设成 `"auto"`，服务端长高的意图根本没传到页面上。

**改法**：先在 `R/gb_util.R` 定「每个分面最少多少像素」，再乘分面上限得总高；
超过上限就**截断基因并在副标题写明省略数量**，而不是继续压缩。三处 `plotOutput`
统一改成 `height = "auto"`，SV 矩阵另按「总行数预算」截断（一个基因里 300 条 SV 也会糊）。

| 常量 | 值 | 作用 |
|------|----|------|
| `GB_FACET_MIN_PX` | 170 | 每个基因分面的最低可读高度 |
| `GB_FACET_MAX_GENES` | 12 | 一张图最多分面多少个基因 |
| `GB_FACET_MAX_PX` | 2400 | 单张图高度硬上限 |
| `GB_MATRIX_ROW_PX` | 16 | 矩阵图每行 SV 的高度 |
| `GB_MATRIX_MAX_ROWS` | 120 | 矩阵图最多画多少行（超出按基因预算截断） |

**验证**（`test_query.R` 新增 17 条 + 真实库实测）：

| 基因数 | 修复前每分面 | 修复后每分面 | 图高 | 副标题 |
|--------|--------------|--------------|------|--------|
| 1 | 320px | 320px | 320 | — |
| 5 | 268px | 188px | 940 | — |
| 20 | 80px | 178px | 2130 | showing the first 12 of 20 (8 omitted) |
| 50 | **32px** | 178px | 2130 | showing the first 12 of 50 (38 omitted) |

服务端 `testServer` 复核过 `output$plot_gene_sample$height = 2130`、`region = 2370`、
`matrix = 2090`，页面 HTML 里三处 `plotOutput` 均为 `height:auto`。

### ① 家族检索口径变更的验证覆盖

用户指出「双向比对取最优时，一个参考成员应该能对应多个被鉴定基因」后，正向由
`DIAMOND_BH`（按 query 分组每组只留 1 行）改为 DIAMOND 原始全命中（只按 `E ≤ 1e-5`），
反向仍按候选基因取唯一最佳参考；同时允许同一基因归入多个参考成员。`identity` / `qcov`
降级为可选附加过滤（默认 0）。这是**方法学口径变更**，不是放宽判定标准，因此：

- `tests/test_og_family.R` 101 → 118：多对多保留多行、重复 (gene, ref) 对去重、
  `many_to_many=FALSE` 旧行为仍可测、宽松阈值下低 identity 命中保留但仍标 forward_only、
  `n_hit`（唯一基因数）与 `n_pair`（关系数）分离、matrix 各列可重叠、源码接线静态断言；
- 真实 DIAMOND 端到端（`ref_familyA` × `proteome_A/B`）：正向 20 / 5 条全命中 →
  `A_dual` 不再漏、`n_hit_total=5` 而 `n_pair_total=25`、`matrix.tsv` 出现多拷贝、
  `pg_bridge_family()` 转置逐格一致；
- ② 页「从 ① 的结果载入」、③ 分类、i18n 英文模板全部随口径同步，全量回归 0 失败。

另外修了 12 处**测试脚本自身**的问题（锚点前缀、字段名、注释误判、URL 误判、
`character(0)` 触发 `if` 报错、文件数统计口径不一致、testServer 下载临时文件消失等），
逐条记录在阶段 G / H 报告的「测试脚本问题」小节。这些修改都**只让断言更准确**，
没有降低任何判定标准。

---

## 6. 复现方式

```bat
set LOCALAPPDATA=%USERPROFILE%\AppData\Local
set TMP=D:\pv_tmp
set TEMP=D:\pv_tmp
set TMPDIR=D:\pv_tmp
rem 不要把 LC_ALL 设成 C / POSIX / C.UTF-8：Windows R 没有这些 locale，
rem 会退回 C locale 导致 source() 读中文源码整份失败。留空即可（runner 也会自动 unset）。

Rscript scripts\run_all_tests.R
```

单个测试直接跑：

```bat
Rscript tests\test_stageG_acceptance.R
Rscript tests\test_stageH_portable.R
```

环境变量不设的后果：

| 变量 | 不设的后果 |
|------|-----------|
| `LOCALAPPDATA` | R 找不到用户库，`shiny/bslib/DT` 缺失，界面类测试整体 SKIP |
| `TMP`/`TEMP`/`TMPDIR` | DIAMOND 写不进 C 盘 `%TEMP%`，`test_og_local.R` 端到端失败（会被误当成回归） |
| `LC_ALL` | 设成 `C` / `POSIX` / `C.UTF-8` 时 Windows R 的 `setlocale` 全部失败、退回 C locale，`source()` 含中文的 R 文件整份失败。症状是几乎所有测试 `exit=1 / pass=NA`，看着像全线回归，实际是环境问题。`scripts/run_all_tests.R` 已在派生子进程前自动 `Sys.unsetenv("LC_ALL")` 并打印提示 |

---

## 7. 没有覆盖到的

| 项 | 状态 |
|----|------|
| 干净 Windows VM / Sandbox 实测 | **BLOCKED**（发布阻断 H10）。已给 `scripts/verify_clean_windows.ps1` 与操作步骤 |
| 许可证义务的实际履行确认 | 不属测试范围，见 `docs/PanVariome_Third_Party_Licenses.md` |

其余任务书要求项**全部有对应用例且通过**。

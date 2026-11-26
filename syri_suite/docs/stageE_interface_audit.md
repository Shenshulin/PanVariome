# 阶段 E · 阶段 D 交付物与接口审计（开发前置检查）

**日期**：2026-11-07
**范围**：只读检查 + 真实进程探针；**未改动任何 OG/PG 业务代码，未开发 Shiny UI**。
**结论**：阶段 D 的 `pv_run_external()` 接口可直接承载阶段 E 的全部 HMMER / MAFFT 调用，
未发现需要绕过管理模块的阻断性问题。发现 5 项需要在阶段 E 中「在管理模块内扩展 /
在业务层按契约使用」的事项，见 §3。

---

## 1. 逐项检查清单

| # | 交付物 | 状态 | 实读结论 |
|---|---|---|---|
| 1 | `R/external_tools.R` | 已通读（1027 行） | 纯 base R，只用项目相对路径定位 exe；不 `Sys.which` / 不 WSL / 不改用户 PATH |
| 2 | `docs/stageD_delivery_report.md` | 已通读 | 19/19 验收、全量回归 669/0、放行阶段 E；许可证仍为发布阻断 |
| 3 | `docs/stageD_tool_checks.md` | 已通读 | HMMER 3.4 / MAFFT 7.526，`all_ok=TRUE`，工作根 MSYS 探针 TRUE |
| 4 | `docs/external_tools.md` | 已通读 | API 契约、MAFFT 四条固化规则、错误码、能力边界已文档化 |
| 5 | `tests/test_stageD_acceptance.R` | 已通读 | 19 项真实跑进程；确认 `hmmsearch --domtblout` 在中文+空格 / 空 PATH 下可用 |
| 6 | HMMER 补丁 | 已核对 | `01_llp64_uintptr.patch`、`02_drop_daemon_targets.py`、`03_ssi_binary_mode.patch`；`build_windows.sh` 已加「必须 Rtools bash」守卫 |
| 7 | `tools/windows/SHA256SUMS.txt` | 已核对 | 138 条，逐条校验 0 问题（阶段 D 已验证） |
| 8 | 真实输出格式探针 | **本阶段新增实跑** | `D:/syri/_pvtest/probe_e_formats.R`，见 §2 |

---

## 2. 真实返回结构与 HMMER 输出格式（实跑确认，非推断）

### 2.1 `pv_run_external()` 返回结构

结构化 list，字段（源码 821–831 行 + 判定段）：

```
ok, error, message, tool, tool_version, task_id, executable, command, args, wd,
started, finished, elapsed_sec, status, stdout_file, stderr_file, stdout, stderr,
output_files, staged_files, timed_out, cancelled, log_file
```

- 成功：`ok=TRUE`, `error=NULL`, `status=0`, `message="OK"`。
- 失败：`ok=FALSE` + `error ∈ {TOOL_MISSING, DIR_NOT_WRITABLE, INPUT_MISSING,
  INVALID_FASTA, START_FAILED, NONZERO_EXIT, TIMEOUT, CANCELLED, EMPTY_OUTPUT,
  MAFFT_PATH_UNSAFE, MSYS_TMP_BLOCKED}`，`message` 带 `[CODE]` 前缀与诊断。
- **无命中是 `status=0` 的有效结果**，与工具失败严格区分 —— 阶段 E 据此把
  「0 行 domtblout」判为合法空结果，把任何 `ok=FALSE` 判为任务失败并保留诊断文件。
- `pv_tool_log()` 追加写 `tool_log.jsonl`，含 16+ 字段。

### 2.2 HMMER 3.4 真实输出列（本项目 PE 实跑）

`hmmsearch --tblout <f> --domtblout <f>`：

- **domtblout**：数据行 = 22 个固定字段 + 自由文本 description（实跑 23 字段）
  1. `target_name` 2. `target_acc` 3. `tlen` 4. `query_name` 5. `query_acc` 6. `qlen`
  7. `full_Evalue` 8. `full_score` 9. `full_bias` 10. `dom_index` 11. `dom_of`
  12. `dom_c_Evalue` 13. `dom_i_Evalue` 14. `dom_score` 15. `dom_bias`
  16. `hmm_from` 17. `hmm_to` 18. `ali_from` 19. `ali_to`
  20. `env_from` 21. `env_to` 22. `acc` 23+ `description`
- **tblout**：数据行 = 18 个固定字段 + description（实跑 19 字段）
  1. `target_name` 2. `target_acc` 3. `query_name` 4. `query_acc`
  5. `full_Evalue` 6. `full_score` 7. `full_bias`
  8. `best_dom_Evalue` 9. `best_dom_score` 10. `best_dom_bias`
  11–18. `exp / reg / clu / ov / env / dom / rep / inc` 19+ `description`
- **`qlen` = HMM 模型长度，`tlen` = 蛋白质长度**，两者不同；实跑样例中
  `p2` 为 30 aa 截短蛋白、模型 65 aa，`hmm_from..hmm_to = 1..30`
  → HMM Coverage = 30/65 ≈ 0.462，而 Protein Coverage = 30/30 = 1.0。
  这正是「不能用蛋白质长度代替 HMM 模型长度」和 Partial-domain 用例的真实依据。
- **同一蛋白可报多个 domain，且 HMM 区间可重叠**：实跑 `p4` 两个 domain 的
  HMM 区间为 `37..65` 与 `25..56`，直接相加会重复计数 → 阶段 E 用区间并集计算
  聚合 Coverage。
- HMM 文件头：`HMMER3/f [3.4 | Aug 2023]` / `NAME` / `LENG <n>` / `ALPH` /
  `NSEQ` / … / `//`；`hmmstat` 输出含 `M`（模型长度）列，可用于交叉校验。
- HMMER 会把自身 exe 完整路径写进输出头（中文目录按 GBK 编码），解析时统一走
  阶段 D 的 `.pv_safe_text()` 净化，且跳过所有 `#` 行。

### 2.3 调用契约（阶段 E 必须遵守）

- HMMER：`tool = "hmmbuild"|"hmmsearch"|"hmmstat"|"hmmpress"|"hmmfetch"`，
  **输出文件必须是相对 `wd` 的纯文件名**（`out_file` 按 basename 在 `wd` 下检查）。
- MAFFT：`tool="mafft"`；`out_file` 自动转 `--out <name>` 并插到输入之前；
  输入必须是最后一个参数且为纯文件名；绝对路径会被自动 stage 到 `wd`。
- **所有调用都用 `wd = <task_dir>/work` 与显式纯文件名**，不拼绝对路径，
  不直接调用 exe，不自己实现路径管理。

---

## 3. 发现的 5 项接口事项（均不绕过管理模块）

| # | 事项 | 性质 | 阶段 E 处置 |
|---|---|---|---|
| 1 | `pv_run_external(validate_fasta=)` 内部固定用 `min_seqs = 1L` | 契约细节 | 模式 B 参考家族要求 ≥2 条（建议 ≥3），业务层**额外显式调用** `pv_validate_fasta(min_seqs=2)` 再交给统一接口；不绕过 |
| 2 | 同一 `task_id` 下对同一工具多次调用会覆盖 `<tid>_<tool>.stdout/.stderr` | 契约细节 | 每个物种的 `hmmsearch` 显式传不同 `stdout_file`/`stderr_file`，原始输出逐个保留 |
| 3 | `out_file` 只能校验 1 个产物 | 契约细节 | `hmmsearch` 用 `out_file="hits.domtblout"` 走接口校验；`hits.tblout` 与 stdout 由业务层补查 |
| 4 | `pv_cleanup_task_tmpdir(keep_logs=TRUE)` 会删除 `.faa/.hmm/.csv/.domtblout` | **接口限制** | 结果放在独立的 `results/` 目录，不把结果目录交给该函数；业务层实现 `hf_cleanup_intermediates()` 只清理白名单外的临时文件。阶段 E 在管理模块内**新增可选 `keep_patterns` 参数**（向后兼容），不改动默认行为 |
| 5 | 取消只有「步骤级」：`system2(wait=TRUE)` 阻塞，R 4.6/Windows 的 `system2(wait=FALSE)` 只返回 0，**拿不到子进程 PID** | **能力缺口** | 阶段 E 在 `R/external_tools.R` **内部**新增可选 `cancel_poll_ms`：把工具放进带 PID 记录的 R 子进程，父进程轮询 `cancel` 标记，命中后用 Windows `taskkill /F /T /PID` 杀整棵进程树。默认 `NULL`（同步路径完全不变，阶段 D 19 项不受影响）。**若验证不可靠，则在 `run_report.txt` 明确写 `process_level_cancel=FALSE` 并报告技术限制，不假装成功** |

实测探针：`D:/syri/_pvtest/probe_cancel_pid.R`
（`system2(wait=FALSE)` 返回 `0L`；`tools::pskill` 存在；`taskkill.exe` 可用）。

---

## 4. 测试框架现状（需向用户报告的偏差）

项目既有 12 个测试文件全部使用**自研 `chk()` 框架**（`tests/*.R`，
`Rscript tests/xxx.R` 直接跑，由 `_pvtest/run_regression.py` 汇总「N 通过 / 0 失败」）。
本机 `requireNamespace("testthat")` = **FALSE**（R 4.6.0，未安装 testthat），
且阶段 D 明确要求最终用户零额外依赖。

阶段 E 的处置（不引入新依赖、不破坏既有回归）：

- 按要求把正式测试文件放在 **`tests/testthat/test_hmmer_family.R`**；
- 该文件内嵌一个 **testthat 兼容层**：装了 testthat 时直接用其
  `test_that()/expect_*()`；未装时用同名的最小 shim 提供等价断言与计数；
- 另加 `tests/test_hmmer_family.R` 作为 runner，打印既有回归驱动可解析的
  「N 通过 / 0 失败」，并加入 `run_regression.py` 列表；
- 测试数据为**真实运行**的小型蛋白 FASTA 与真实 MAFFT+hmmbuild 产出的 HMM 模型
  （`tests/fixtures/hmmer/`），只有解析边界用例（重叠 domain、极端 E-value）
  使用合成表格补点，不是全 mock。

---

## 5. 阶段 D 未解决、阶段 E 继承的限制

- MAFFT 许可证补齐（阶段 I）仍为**对外发布阻断项**。
- 部分主机安全策略禁止随包 MSYS 进程在系统盘建目录；模块已自动换根 +
  `MSYS_TMP_BLOCKED` 明确报错，不静默。
- 干净虚拟机验证留到阶段 H。
- 官方 `mafft.bat` 保留但不作为正式运行入口。

**审计结论：阶段 D 接口可用，允许进入阶段 E 开发；所有 HMMER / MAFFT 调用统一走
`pv_run_external()`，上表 4/5 两项在 `R/external_tools.R` 内部扩展，不另起一套路径管理。**

---

## 6. 实施后回填（阶段 E 完成时对账，2026-11-07）

本节是**开发完成后**的回填，用来核对上面 §3 / §4 的预判是否兑现；
与原文冲突时以本节为准。

| §3 事项 | 预判处置 | 实际落地 | 差异 |
|---|---|---|---|
| 1 `validate_fasta` 固定 `min_seqs=1` | 业务层再显式调 `pv_validate_fasta(min_seqs=2)` | 已按此实现：`hf_validate_reference()` + MAFFT 前二次硬校验（`hf_run` 阶段 `mafft` 内） | 无 |
| 2 同一 task_id 多次调用覆盖 stdout/stderr | 每个物种显式传不同文件名 | 已实现：`s<模型序号>_<物种>.{tblout,domtblout,stdout,stderr}` | 无 |
| 3 `out_file` 只能校验 1 个产物 | 用 domtblout 走接口，其余业务层补查 | 已实现；导出前用 `.HF_CFG$required_outputs` 统一核对 9 个必需产物 | 无 |
| 4 `pv_cleanup_task_tmpdir` 会删结果文件 | 在管理模块内新增可选 `keep_patterns` | **未实现 `keep_patterns`**；改为业务层完全不调用该函数，自己实现 `hf_cleanup_intermediates()`（只删白名单外文件，保留 `.faa/.hmm/.sto/.tblout/.stdout/.stderr/.jsonl`）。结果目录 `results/` 与 `work/` 分离，清理只作用于 `work/` | 是（更保守：不动阶段 D 的公开函数签名） |
| 5 取消只有步骤级 | 在模块内新增 `cancel_poll_ms` | 已实现并**实测被杀**：子进程写 pid 文件 + 父进程轮询 + `taskkill /F /T`；`process_killed` 只在真的杀了才为 TRUE | 无 |

### 6.1 测试框架的最终偏差（覆盖 §4）

原文 §4 设想「内嵌 testthat 兼容层 + 另加 `tests/test_hmmer_family.R` runner」。
实际落地更简单，因为兼容层没有收益：

- 本机 `requireNamespace("testthat")` = FALSE，项目其它 12 个测试也都不用 testthat；
- 正式测试文件按用户要求放在 **`tests/testthat/test_hmmer_family.R`**，
  直接使用项目既有的 `chk()/skip()` 脚手架，`Rscript` 可独立运行；
- **没有**再拆一个 runner（重复文件会带来两处维护），而是把该路径直接加进
  `_pvtest/run_regression.py` 的测试列表，输出格式与其它测试一致
  （`==== 通过 N / 失败 M / 跳过 K ====`），回归驱动无需特殊处理。

### 6.2 阶段 E 期间发现并修掉的 6 个真实缺陷

1. `.hf_stage()` 把内层错误码拍平成 `STAGE_ERROR` → 工具失败无法与阶段内错区分。
   改为从 `[CODE]` 前缀还原（`TOOL_FAILED` / `CANCELLED` / `INVALID_HMM` …）。
2. 0 行 `data.frame` 上赋标量列（`hits$species <- species` 等 4 处、导出 3 处、
   `.hf_execute` 里 2 处 `$task_id <-`）→ 无命中时抛
   `replacement has 1 row, data has 0`，把「没有命中」变成任务失败。全部改成
   按 `nrow()` 复制。
3. `hf_run()$seq_hits` 缺 `protein_id`（只在导出时临时补）→ 序列级与 domain 级
   结果无法按 `(protein_id, model_name)` 关联，违反「结果可追溯」。改为在
   `hf_build_hits()` 内补。
4. `hf_run()` 开头无条件 `unlink(cancel)` → 提交后立刻取消会丢标记；反过来旧
   标记又会误伤同名 `task_id` 的新任务。改为按 `mtime` 判定「本轮提交之后」。
5. `.hf_run_tool()` 没把上层 `cancel_check` 接进管理模块的轮询 → 只有 cancel
   文件能取消，回调无法杀进程。改为统一走 `.hf_cancel_hit()`。
6. 阶段 D 的「模块内不得出现开发机绝对路径」断言被阶段 E 新增的注释触发 ——
   断言是对的，改注释。

# 阶段 E 交付报告 · HMMER 基因家族鉴定业务逻辑

**日期**：2026-11-07
**范围**：只新增 `R/hmmer_family.R` + 正式测试；在 `R/external_tools.R` 内部扩展进程级取消；
`global.R` 加一行 `source()`。**未修改 `ui.R` / `server.R` / `og_module.R` /
`og_local.R` / `og_family.R` / `og_task.R` / `og_validate.R` / `pg_module.R` /
`scripts/og_local_worker.R`，未注册任何 Shiny UI。**
**结论**：阶段 E 的开发目标全部完成并通过真实运行验证，**可以进入阶段 F**（仍需你确认）。

---

## 1. 一句话结论

新增 1 个 1493 行的独立业务模块（25 个公开函数 / 18 个内部函数），
把「已有 HMM 模型检索」与「参考家族 → MAFFT → hmmbuild → 检索」两条链路
完整实现在 Windows 原生环境下；**所有外部程序调用 100% 走阶段 D 的
`pv_run_external()`，业务模块内 0 处 exe 路径拼接、0 处 `system2()`**。
测试 136 项全绿（全部真实进程），全量回归 **805 项 / 0 失败**，
两种模式各跑出完整结果，Coverage 12/12 逐行复算一致。

---

## 2. 交付物清单（对应任务书第十一节 10 项）

| # | 要求 | 交付物 | 状态 |
|---|---|---|---|
| 1 | `R/hmmer_family.R` | `R/hmmer_family.R`（1493 行） | ✅ |
| 2 | 全部辅助 R 函数 | 同文件内 18 个 `.hf_*` 内部函数（参数/IO/解析/Coverage/导出/编排） | ✅ |
| 3 | 独立测试数据 | `tests/fixtures/hmmer/`（2 个真实 HMM 模型、5 个蛋白组、2 个参考家族、7 个非法输入、2 个真实 HMMER 输出片段）+ `make_models.R`（可重建模型） | ✅ |
| 4 | 测试脚本 | `tests/testthat/test_hmmer_family.R`（648 行，136 项断言，全真实进程） | ✅ |
| 5 | 真实运行日志 | `docs/stageE_artifacts/run_log.txt` + 各任务 `run_report.txt` + `work/tool_log.jsonl` | ✅ |
| 6 | HMMER 原始输出 | `docs/stageE_artifacts/modeA/raw_hmmer/`（4 次 hmmsearch 的 tblout/domtblout/stdout/stderr + 2 次 hmmstat）、`modeB/raw_hmmer/`（另含 `reference.aln.faa`/`reference.sto`/`family.hmm`） | ✅ |
| 7 | 两种模式完整结果 | `docs/stageE_artifacts/modeA/`、`modeB/`（各 9 个 CSV/FAA + METHODS + run_report + models/） | ✅ |
| 8 | Domain 与 Coverage 验证报告 | `docs/stageE_artifacts/coverage_check.csv`（12 行，`recomputed == reported` 全部一致）+ 本报告 §5 | ✅ |
| 9 | METHODS 示例 | `docs/stageE_artifacts/modeA/METHODS.txt`、`modeB/METHODS.txt` | ✅ |
| 10 | 尚未解决的问题 | 本报告 §9 | ✅ |

前置审计：`docs/stageE_interface_audit.md`（阶段 D 接口逐项核查 + 实施后回填）。

---

## 3. 模块结构

### 3.1 分层（避免"一个超长函数"）

| 层 | 函数 | 职责 |
|---|---|---|
| 参数 | `hf_default_params()` / `hf_normalize_params()` | 全部筛选阈值参数化 + 逐项校验（负 E-value、覆盖度 > 1、cpu 越界均拒） |
| FASTA | `hf_read_fasta()` / `hf_write_fasta()` / `hf_validate_proteome()` / `hf_validate_reference()` | 读取、回写、蛋白组与参考家族校验（无 `>`、空序列、非法字符、重复 ID、条数不足、重复 ID、疑似核酸/U、极短序列） |
| HMM | `hf_parse_hmm_file()` / `hf_validate_hmm()` / `hf_merge_hmm()` / `hf_parse_hmmstat()` | 头部解析（`HMMER3/f`/`NAME`/`LENG`/`ALPH`/`NSEQ`）、真实 `hmmstat` 交叉校验、可选合并 |
| 比对 | `hf_validate_alignment()` / `hf_fasta_to_stockholm()` | 比对合法性（等宽、非空列、字符集）+ 生成合法 Stockholm 1.0（含 `#=GC RF`） |
| 解析 | `hf_parse_domtblout()` / `hf_parse_tblout()` | 22+desc / 18+desc 固定列，坐标非法行丢弃并计数 |
| 统计 | `hf_interval_union()` / `hf_add_domain_coverage()` / `hf_classify()` / `hf_build_hits()` | 闭区间并集、HMM/Protein Coverage、三档分级、序列级↔domain 级组装 |
| 导出 | `hf_export_results()` / `hf_write_methods()` / `hf_write_run_report()` | 9 个必需产物 + FASTA + METHODS + run_report |
| 编排 | `hf_run()` / `.hf_execute()` / `.hf_stage()` / `.hf_run_tool()` | 阶段化执行、进度、取消、工具调用、错误码 |
| 任务 | `hf_cleanup_intermediates()` / `hf_cancel()` / `hf_results_dir()` | 中间文件清理、取消、结果目录定位 |

### 3.2 与阶段 D 的边界

- 业务模块**没有**任何 `tools/windows/...`、`hmmsearch.exe`、`mafft.bat` 字样，
  也**没有** `system2()`/`system()` 调用 —— 已固化为测试断言（S0）。
- 工具定位、环境隔离、MAFFT 纯文件名规避、`--out` 位置、timeout、进程级取消
  全部由 `pv_run_external()` 负责。

---

## 4. 两种分析模式

### 模式 A：已有 HMM 模型（`mode = "hmm"`）

```
校验 HMM（文本格式 + NAME/LENG/ALPH）→ 校验各物种 FASTA
  → 逐个 HMM 用 hmmstat 真实校验模型长度
  → 逐（模型 × 物种）hmmsearch --tblout --domtblout
  → 解析 → 组装 → 分级 → 导出（原始输出全留）
```

多模型**不强制合并**：每个 `.hmm` 独立检索，`model_name` 取 HMM 的 `NAME`，
`model_file` 记录来源路径 —— 这样"一个蛋白命中多个模型"天然是两行，
不会因合并丢失模型身份。`hf_merge_hmm()` 保留给需要单库检索的场景。

### 模式 B：自定义基因家族（`mode = "family"`）

```
校验参考 FASTA（≥2 条，建议 ≥3）→ stage 进任务目录（纯文件名）
  → MAFFT（--auto --quiet，输入为纯文件名，out_file 自动成 --out 且前置）
  → 校验比对（等宽、≥2 条、无非空列）
  → Stockholm 1.0（含 #=GC RF）
  → hmmbuild --amino -n PanVariomeFamily
  → hmmstat 校验模型
  → 与模式 A 相同的 hmmsearch / 解析 / 分级 / 导出
```

关键点：FASTA 在进入 MAFFT **之前**已由 `pv_validate_fasta()` 硬校验，
**不依赖 MAFFT 退出码**（官方脚本对无效 FASTA 静默 `exit=0`）。

---

## 5. Coverage 与分级（核心科学口径）

### 5.1 定义（闭区间，各自用自己的长度）

```
单 domain： HMM Coverage     = (hmm_to   - hmm_from   + 1) / qlen
            Protein Coverage = (ali_to   - ali_from   + 1) / tlen
聚合（同一蛋白 × 同一模型多个 domain）：
            HMM Coverage     = |∪[hmm_from, hmm_to]| / qlen
            Protein Coverage = |∪[ali_from, ali_to]| / tlen
```

- `qlen` 来自 domtblout 第 6 列（= `hmmstat` 的 `M`），**绝不用 `tlen` 代替**；
  不同模型长度逐行分别计算。
- 重叠 domain 用**区间并集**，不重复计数（`A_dual` 两个 `1-85` domain 的
  并集仍是 85，Coverage = 1.000，而不是 2.0）。

### 5.2 三档证据

| 等级 | 规则 |
|---|---|
| `high_confidence` | 显著（`full_evalue ≤ full_evalue` 且 `best_dom_evalue ≤ dom_evalue` 且 protein coverage 达标 [且可选 bitscore 达标]）**且** `hmm_coverage ≥ min_hmm_coverage` |
| `partial_domain` | 显著、至少 1 个显著 domain（`best_dom_evalue ≤ partial_dom_evalue`），但 `hmm_coverage < min_hmm_coverage` |
| `low_confidence` | 其余被 HMMER 报告的行（`-E 10 --domE 10` 故意放宽，保留供人工看） |

- 规则全部参数化，`METHODS.txt` 逐项写出本轮实际取值。
- `METHODS.txt` 明确写：`'high_confidence' is COMPUTATIONAL HMM EVIDENCE ONLY;
  it does NOT mean the gene function has been experimentally validated.`
  并写明「有局部 domain 命中 ≠ 完整家族成员」。

### 5.3 真实核验（`coverage_check.csv`，12 行）

`recomputed_hmm_cov` 用 domtblout 的 `hmm_from/hmm_to` 重新并按 `qlen` 复算，
与模块写出的 `reported_hmm_cov` **12/12 完全一致**（阈值 0.005）。

| run | species | protein | model | domains | 并集 span | qlen | 复算 | 报告 | 等级 |
|---|---|---|---|---|---|---|---|---|---|
| A | Bna_demo | A_full | FamilyA | 1 | 85 | 85 | 1.0000 | 1.0000 | high |
| A | Bna_demo | A_partial | FamilyA | 1 | 35 | 85 | **0.4118** | **0.4118** | **partial_domain** |
| A | Bna_demo | A_dual | FamilyA | 2 | 85 | 85 | 1.0000 | 1.0000 | high |
| A | Bna_demo | A_both | FamilyA | 2 | 85 | 85 | 1.0000 | 1.0000 | high |
| A | Bna_demo | A_both | FamilyB | 2 | 78 | 78 | 1.0000 | 1.0000 | high |
| A | Ath_demo | B_full | FamilyA | 1 | 85 | 85 | 1.0000 | 1.0000 | high |
| A | Ath_demo | B_onlyB | FamilyB | 1 | 78 | 78 | 1.0000 | 1.0000 | high |
| B | Bna_demo | A_full | PanVariomeFamily | 1 | 85 | 85 | 1.0000 | 1.0000 | high |
| B | Bna_demo | A_partial | PanVariomeFamily | 1 | 35 | 85 | **0.4118** | **0.4118** | **partial_domain** |
| B | Bna_demo | A_dual | PanVariomeFamily | 2 | 85 | 85 | 1.0000 | 1.0000 | high |
| B | Bna_demo | A_both | PanVariomeFamily | 2 | 85 | 85 | 1.0000 | 1.0000 | high |
| B | Ath_demo | B_full | PanVariomeFamily | 1 | 85 | 85 | 1.0000 | 1.0000 | high |

对应真实数字（`modeA/run_report.txt`）：

```
sequence_hits = 7   domain_hits = 10
high_confidence = 6  partial_domain = 1  low_confidence = 0
elapsed = 7.81 s（4 次 hmmsearch，cpu=4）
```

`modeB`：`5 / 7 / 4 / 1 / 0`，`elapsed = 12.3 s`（MAFFT 5.9 s + hmmbuild 0.2 s + 2 次 hmmsearch）。

---

## 6. 特殊情况处理矩阵（任务书第五节要求逐项）

| 情况 | 处理方式 | 证据 |
|---|---|---|
| 一个蛋白命中多个 HMM | 每个模型独立一行，`model_name`/`model_file` 区分 | `A_both` 在 modeA 出现 2 行（FamilyA + FamilyB） |
| 一个蛋白含多个 Domain | `domain_hits.csv` 一行一个 domain，位置与得分全留 | `A_dual` / `A_both` n_domains=2，domain 行 10 条 |
| 多个非重叠 Domain | 并集相加，不重复计数 | `hf_interval_union(c(30,71), c(70,90)) = 61` |
| 多个重叠 Domain | 并集去重 | `c(1,40)-(60,85) = 85` |
| 多个参考模型 | 逐模型分别检索 + 分别算 Coverage | 两模型 `qlen = 85 / 78` 分别正确 |
| 无命中 | **任务成功**，9 个文件仍生成（仅表头），`counts=0` | S7；曾因 0 行赋值缺陷崩过，已修（§8-2） |
| 只有部分结构域命中 | `partial_domain`，HMM Coverage 不足，protein coverage 可满 | `A_partial`：HMM 0.4118 / Protein 1.0000 |
| 极短蛋白质 | 不特殊处理；由 HMMER 自然判否；校验阶段给 warning | `A_short`（6 aa）不产生假阳性；`run_report` 写 "有 1 条短于 10 aa 的序列" |
| 极端 E-value | `signif(..., 3)` 记录，CSV 原值保真；不参与排序假设 | `1.8e-120`、`6.6e-26` |
| HMM 模型构建失败 | 阶段 `hmmbuild` 报 `TOOL_FAILED` + 保留 stderr，任务失败而非 0 命中 | S10：`hmmbuild ... 退出码 6; stderr 尾部: Alignment...` |
| 不同模型长度 | 逐行 `qlen` 分别计算；`hmmstat` 交叉校验 | S2、S6 |
| 一个 domain 的 HMM 区间跨模型边界（异常） | 解析阶段丢弃坐标非法行并计数 + 写 warning | `hf_parse_domtblout()` 的 `skipped`/`errors` |

---

## 7. 任务管理与取消

- **唯一 task_id**：复用阶段 D `pv_get_task_tmpdir()`；未给则「时间戳+PID+随机」。
  目录名安全字符化（不含空格/中文），父目录可含中文空格。
- **结果目录与工作目录分离**：`<task>/results/`（交付）与 `<task>/work/`（中间件）。
- **进度**：`progress(step, pct, message)` 回调，实跑 5 个阶段 × 2 条事件
  （`validate_inputs` 5% → `stage_inputs` 10% → `mafft` 20% → … → `export` 92%）。
- **日志**：`work/tool_log.jsonl`（每次工具调用 + 每个阶段一条），
  `run_report.txt` 汇总阶段/计数/警告/诊断路径。
- **失败保留诊断**：失败时**不做任何清理**，`run_report.txt` 明写
  "任务失败：中间文件与日志全部保留供排查"。
- **成功清理**：`hf_cleanup_intermediates()` 只删白名单外的临时文件，保留
  `.faa/.hmm/.sto/.tblout/.domtblout/.stdout/.stderr/.jsonl/.txt/.log`。
  **刻意不调用** `pv_cleanup_task_tmpdir()`（阶段 D 该函数会删结果类文件）。

### 取消：真正的进程级，且不假装成功

阶段 D 只能做「步骤级取消」（启动前检查标记）。阶段 E 在管理模块内部补齐：

```
pv_run_external(cancel_poll_ms = 300)
  → 工具放进记录自身 PID 的 R 子进程
  → 父进程每 300 ms 轮询 cancel 标记 / cancel_check() / 超时
  → 命中：taskkill /F /T /PID <pid> 杀整棵进程树
  → 返回 cancelled=TRUE, process_killed=TRUE, killed_pid=<pid>
```

实测（S11）：MAFFT 自然耗时 5.9 s，1.2 s 处取消 → **1.9 s 返回**，
`process_killed=TRUE`，残留 `aln.faa` 不足 6 条序列，`Get-CimInstance` 复核
**无残留 `bash.exe` / `mafft.exe`**。

同时修掉两个标记语义问题：
- 提交后立刻取消曾会被 `unlink(cancel)` 抹掉 → 改为按 `mtime` 判定「本轮提交之后」；
- 同名 `task_id` 的旧标记曾会误伤新任务 → 同上，旧标记（> 1 s）自动忽略。

`process_killed` **只有真的执行了 taskkill 才为 TRUE**；拿不到 PID 或 taskkill
失败时如实置 FALSE 并保留 `NONZERO_EXIT` 诊断。

---

## 8. 测试

### 8.1 覆盖任务书第九节 18 项（全部真实进程，非 mock）

| # | 要求 | 用例段 | 关键断言 |
|---|---|---|---|
| 1 | 模式 A 单 HMM 单物种 | S4 | ok、4 行命中、9 文件齐、原始输出留存 |
| 2 | 模式 A 多 HMM 多物种 | S6 | 2 模型 × 2 物种、`family_summary` 4 行 |
| 3 | 模式 B 全链路 | S9 | aln/sto/hmm 三件产物 + 自建模型检出 A_full |
| 4 | HMM Coverage | S2/S5 | 85/85=1、35/85=0.4118、不用 tlen 代替 |
| 5 | Protein Coverage | S2/S5 | 35/170、35/35=1 |
| 6 | 多 Domain 解析 | S3/S6 | 一行一 domain、坐标/得分/`domain_index` 保留 |
| 7 | 多模型命中 | S6 | `A_both` 2 行、两模型长度分别算 |
| 8 | 无命中 | S7 | 任务成功、0 行、9 文件仍生成 |
| 9 | 部分 Domain | S5 | `A_partial` → `partial_domain` |
| 10 | 无效 FASTA | S8 | 非法字符/重复 ID/空序列/无表头 4 例均 `INVALID_FASTA` |
| 11 | 无效 HMM | S8 | `INVALID_HMM` |
| 12 | MAFFT 失败 | S10 | `TOOL_FAILED`、点名 mafft、保留 stderr、不生成 high_confidence |
| 13 | hmmbuild 失败 | S10 | 抛 `TOOL_FAILED`（退出码 6） |
| 14 | hmmsearch 失败 | S10 | 抛 `TOOL_FAILED`，不是空结果 |
| 15 | 中文和空格路径 | S12 | 中文工作根 + `物种 甲` 全链路成功，坐标/物种名正确 |
| 16 | 任务临时目录隔离 | S13 | 目录不同、产物全部落在各自 task 目录内、模型 md5 不同 |
| 17 | 输出文件完整性 | S4/S7 | 9 个必需文件 + run_report，空结果仍有表头 |
| 18 | 结果可重复性 | S14 | 两次独立运行 `all_hits` / `domain_hits` 逐列 `identical()` |

**重点用例**（任务书要求）：`A_partial` 是 `BASE_A` 的前 35 aa（模型 85 aa），
实测 `hmm_from..hmm_to = 1..35`、HMM Coverage 0.4118 < 0.70、
`evidence_level = partial_domain`、**不在** `high_confidence.csv` 里；
把 `min_hmm_coverage` 调到 0.30 后同一蛋白升为 `high_confidence`
（证明分级规则确实参数化）。

### 8.2 结果

```
tests/testthat/test_hmmer_family.R ：通过 136 / 失败 0 / 跳过 0   （约 70 s）
```

### 8.3 全量回归（13 个测试文件）

```
test_merged.R             44    test_index.R      16    test_query.R      63
test_real.R               31    test_pg.R         68    test_og_validate.R 67
test_og_adapter.R         78    test_og_task.R     5    test_i18n.R       61
test_og_local.R           64    test_og_family.R 101    test_external_tools.R 71
testthat/test_hmmer_family.R 136
--------------------------------------------------------------
合计 805 项 / 0 失败
```

（`test_og_task.R` 的在线部分在沙箱拦截远端服务时按设计降级；本次跑通 5 项。）

### 8.4 应用启动验证

用备用端口 7899 真实启动 `run_app.R`（不打断既有实例）：

```
HTTP_OK = True   BODY_LEN = 235067
CONTAINS PanVariome=True  泛基因组=True  同源推断=True
```

说明 `global.R` 新增的 `source("R/hmmer_family.R")` 不影响 Shiny 启动与现有页面。

### 8.5 开发期间发现并修掉的 6 个真实缺陷

| # | 缺陷 | 影响 | 修法 |
|---|---|---|---|
| 1 | `.hf_stage()` 把所有内层错误拍平成 `STAGE_ERROR` | 工具失败与阶段内错无法区分，违反"不得把工具失败伪装" | 从 `[CODE]` 前缀还原错误码 |
| 2 | 0 行 `data.frame` 上赋标量列（9 处） | **"无命中"直接抛 `replacement has 1 row, data has 0`，任务失败** | 全部按 `nrow()` 复制 |
| 3 | `hf_run()$seq_hits` 缺 `protein_id` | 序列级与 domain 级无法关联，破坏可追溯性 | 在 `hf_build_hits()` 内补 |
| 4 | 开头无条件 `unlink(cancel)` | 提交后立即取消会丢标记 | 改按 `mtime` 判定本轮 |
| 5 | 上层 `cancel_check` 未接进轮询 | 回调取消无法杀进程 | 统一走 `.hf_cancel_hit()` |
| 6 | 新增注释含开发机绝对路径 | 触发阶段 D 的"无硬编码路径"断言 | 改注释（不放宽断言） |

---

## 9. 尚未解决的问题 / 明确限制

1. **没有 UI**（本阶段禁止）。`hf_run()` 已具备 `progress` / `cancel_check` /
   `task_id` 接口，阶段 F 可直接挂在 ① 页；但**尚未做**：Shiny 进度条、结果页签、
   下载按钮、i18n 词条、把结果送入 ②–⑧ 页（本阶段明确不接）。
2. **testthat 未安装**（`requireNamespace("testthat") == FALSE`）。测试文件按用户
   要求的路径 `tests/testthat/test_hmmer_family.R` 放置，但使用项目既有的
   `chk()/skip()` 脚手架而不是 `expect_*()`。理由见
   `docs/stageE_interface_audit.md` §6.1（不引入新依赖、与其它 12 个测试一致）。
   若阶段 F 之后要统一到 testthat，需要先决定是否把 testthat 打进发行包。
3. **`low_confidence` 在本次 fixture 上为 0 行**。这是数据特性（同源家族
   E-value 低到 1e-26~1e-120），不是逻辑缺失：`-E 10 --domE 10` 已放宽报告阈值，
   代码路径 `low_confidence.csv` 与 `family_summary.n_low_confidence` 均已实现并有
   静态/计数断言覆盖。
4. **只支持蛋白 alphabet**。`hmmbuild` 固定 `--amino`；核酸家族（DNA/RNA HMM）
   未支持，也未经真实运行验证。
5. **不支持 gzip 压缩 FASTA**（`.faa.gz`）。需要先解压。
6. **模型合并**（`hf_merge_hmm()`）已实现但 `hf_run()` 默认不使用 —— 逐模型检索
   信息量更大。若将来要单库检索（如 `hmmscan`），需要额外接入 `hmmpress`。
7. **一个蛋白在同一模型下被报为两条序列级记录**（如不同 accession 同名）时，
   以 `(protein_id, model_name)` 为键合并 —— 若用户蛋白组存在同名不同序列，
   上游 FASTA 校验会因重复 ID 拒绝，不会静默合并。
8. **`n_proteins_in_proteome`** 仅在 species 名与 proteomes 名一致时回填；
   跨任务汇总表里会出现空值（单任务内始终有值）。
9. **进度粒度是阶段级**（5%→92%）。`hmmsearch` 内部进度不可得（HMMER 不提供
   机器可读进度），大规模蛋白组时该阶段会长时间停在 70%。
10. **取消的残留产物**：被杀进程可能留下不完整输出文件，上层必须依赖
    `cancelled/process_killed` 判定，不能只看文件是否存在（文档已写明）。
11. **MAFFT 许可证仍是发布阻断**（阶段 D 遗留，阶段 I 处理）。
12. **干净虚拟机验证**（阶段 H）未做；本阶段仍在开发机上运行。

---

## 10. 架构隔离证据

- 7 个 OG 业务文件 + `ui.R`/`server.R`/`pg_module.R`/`og_local_worker.R` 的
  mtime 全部 ≤ 2026-11-06，**本阶段 0 次修改**。
- `global.R` 只增加 1 行 `source("R/hmmer_family.R")`（另加 2 行注释）。
- 业务模块代码行内**不含** `orthologr` / `DIAMOND` / `GeneCount` /
  `forward_only` / `og_*` / `pg_*` / `rv$`（测试 S15 逐项断言，且已排除注释行）。
- **不写 GeneCount.tsv、不写 `rv$gc`/`rv$og`、不进入 ②–⑧ 页**。

---

## 11. 放行建议

阶段 E 的开发与验证目标已全部达成，建议允许进入阶段 F（① 页 HMMER 模式 UI）。
进入阶段 F 前需要你确认的两件事：

1. 是否接受 `tests/testthat/test_hmmer_family.R` 使用项目原生 `chk()` 脚手架
   （而非 testthat）——这是本机无 testthat 且不引入新依赖的唯一选择。
2. 阶段 F 的 UI 交互口径：是否与现有「参考基因家族检索」并列成第三种模式，
   以及结果是否需要「一键送入 ②–⑧ 页」（本阶段明确未接）。

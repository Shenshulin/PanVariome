# 本地版新增功能方案：参考基因家族锚定的 RBH 同源基因鉴定

> 状态：**已按推荐项批准并实现**（2026-11-05 出方案 → 同日批准并实现 → 2026-11-06 收尾）
> 适用范围：`D:\syri\syri_suite`（本地版 / 离线版）；在线版 ① 页是远端任务模型，另排期
> 本文保留当时的接口设计与决策依据；实现若与设计有出入，以代码为准。
>
> **2026-11-08 口径已变更（本文 §5 与 D4 不再是当前实现）**：
> ① 正向改为取 DIAMOND 的**全部**显著命中（只按 `E ≤ 1e-5`），不再「每个参考蛋白取一个最佳命中」，
> 因此一个参考成员可对应多个被鉴定基因；特异性改由**反向按候选基因取唯一最佳参考蛋白**保证。
> 同时**允许同一基因归入多个参考成员**（多对多），`hits.tsv` 一行是一条「基因 × 参考成员」关系，
> `summary.tsv` 用 `n_hit`（唯一基因数）与 `n_pair`（关系数）区分。
> 另外 ① 的结果现可经 ② 页「从 ① 的结果载入」显式进入 ③–⑧，D4 的隔离约束已解除。
> 当前口径以 `R/og_family.R`、`R/pg_bridge.R` 与 `docs/PanVariome_Pangenome_User_Guide.md` 为准。
>
> **D1–D4 已定稿**：D1 只收蛋白 FASTA ／ D2 家族级默认 + `strict` 双标签 ／
> D3 ① 页内模式切换 ／ D4 只给 TSV + 序列下载，不接 ③–⑧ 页。
> 落地文件：`R/og_family.R`（核心）、`R/og_local.R`（`og_local_submit()` 加
> `mode/ref_path/params`）、`scripts/og_local_worker.R`（按 `task$mode` 分派）、
> `R/og_module.R`（UI + server）、`tests/test_og_family.R`（96 项）、
> `_i18n/og_local_i18n.json` → `www/i18n.en.js`、`ui.R` 缓存 `?v=5`。
> 详见文末「13. 实现对照」。

---

## 1. 需求与边界

用户一次提交两类文件：

- **N 个「基因组序列文件」**：每个文件对应一个基因组，彼此独立。
- **1 个参考基因家族蛋白文件**：单个 multi-FASTA，每条序列是该家族一个已知成员
  （可只有 1 条，也可几十条）。

期望输出：**每个输入基因组中属于该家族的同源基因清单**，并附带可复核的比对证据
（identity / e-value / bit score / coverage / 是否双向最佳），而不只是一个"有/没有"。

---

## 2. 与现有 ① 页的区别（为什么不是加个上传框就完事）

现有 ① 同源推断页（`R/og_local.R:181` 的 `og_local_rbh()`）：

- 输入是 N 个**对等**的物种 FASTA，互为 query / subject，**没有参考、没有锚点**；
- 展开成 N×(N−1)/2 对物种，每对跑一次双向最佳命中（RBH）；
- 用并查集把基因对连成**同源群**，写成 OrthoFinder 同构的 `Orthogroups.tsv` /
  `Orthogroups.GeneCount.tsv`，供 ③–⑧ 页做泛基因组统计。

新增功能要回答的是另一个问题：

| | 现有 ① 页 | 本次新增 |
|---|---|---|
| 科学问题 | 这些物种之间哪些基因互为同源 | 这个参考家族在每个基因组里有哪些成员 |
| 比对结构 | N² 物种对，全对全 | 1 个参考集 × N 个基因组，共 N 组 |
| 参考/锚点 | 无 | 有，且是唯一锚点 |
| 主产物 | OG 矩阵 / GeneCount | 命中清单 + 证据值 + 拷贝数汇总 |
| 下游 | ②数据 → ③–⑧ 泛基因组分析 | 独立结果表 + 序列下载 |

一句话：新增的是**基因家族检索 / 成员鉴定**，不是全对全聚类。两者的比对拓扑、
结果结构、UI 语义都不同，硬塞进现有 `og_local_rbh()` 会产出错误的结果形状。

---

## 3. 现有可复用资产盘点

以下都已在本机跑通，新功能应当**站在这些上面**，不另起一套。

| 资产 | 位置 | 复用方式 |
|---|---|---|
| 引擎就绪检测 | `R/og_local.R:47` `.og_diamond_find()`、`:90` `og_local_status()` | 直接复用；两种模式共用同一处版本提示与缺失报错 |
| DIAMOND2 2.2.8 | `bin/diamond.exe` | 已有，无需新增依赖 |
| orthologr 0.4.3 | 用户库 | `orthologs(..., ortho_detection = "DIAMOND_BH")` 双向各跑一次；`DIAMOND_RBH` 做交叉验证 |
| 后台进程框架 | `R/og_local.R:501` `og_local_submit()` | `task.json` 增加 `mode` / `ref_path` / `params`；**`R_LIBS` 传递、专属 TMPDIR、worker.log 重定向全部沿用，不要另起进程** |
| worker | `scripts/og_local_worker.R:135` | 在调用 `og_local_compute()` 处按 `task$mode` 分派，约 10 行 |
| 轮询 / 取消 / 失败落盘 | `R/og_local.R:572` `og_local_poll()`、`:600` `og_local_cancel()`；worker `:109` `fail_early()` | 100% 复用，状态机、进度条、取消文件、日志限频都不用改 |
| FASTA 校验 | `R/og_validate.R:88` `og_validate_fasta()`、`:328` `og_species_from_filename()` | 复用（末尾缺换行、ID 唯一性、非法字符、物种名推导） |
| FASTA ID 读取 | `R/og_local.R:141` `og_fasta_ids()` | 复用；新增一个按 ID 抽序列子集的辅助函数 |
| UI 组件 / 样式 | `R/ui_kit.R`、`www/pg.css` | 卡片、网格、按钮、`.pg_hint` 复用 |
| i18n 生成器 | `D:\syri\_i18n\build_suite_i18n.py` | 必须两处都改（生成器 + 词表），否则重跑打回 |

**明确不能复用的**：`og_local_rbh()` 在 `R/og_local.R:237` 只取 `tb[[1]]` / `tb[[2]]`
两列，把 e-value、identity、coverage、bit score 全丢了；而且它按物种对展开。
新功能需要保留 orthologr 输出的完整 21 列，且按基因组展开，因此要写新的计算函数，
只复用它调用的 orthologr 接口与 `.og_diamond_find()` 的路径解析。

---

## 4. 输入规格（**D1，需拍板**）

先说一条从 orthologr 0.4.3 源码里读出来的硬约束：
`diamond()` 的 `diamond_algorithm` **只允许 `"blastp"`**；`orthologs(seq_type = "cds")`
会先用 `cds2aa()` 把 CDS 翻译成蛋白再 blastp。DIAMOND 本身支持 blastx，但
orthologr 没暴露，且 DIAMOND **没有 tblastn**——核酸目标无法做对称的反向比对。

| 档 | 输入 | 可行性 | 代价 |
|---|---|---|---|
| **P0（推荐）** | 每个基因组的**预测蛋白 FASTA**（`.faa` / `.pep`） | 零新依赖，严格 RBH 定义成立 | 用户需自备已注释的蛋白集 |
| P1（可选，二期） | 每个基因组的 **CDS 核酸 FASTA** | `seq_type = "cds"` 内部翻译 | 要求读框正确、无移码、长度为 3 的倍数；`cds2aa` 有额外失败点；翻译后 ID 必须保持一致 |
| 首版不支持 | 完整基因组 DNA / scaffold | 需基因预测（Prodigal / AUGUSTUS）或六框翻译，且标准 RBH 无法对称定义 | 属于另一个项目，不应混进本次 |

**建议 P0 只收蛋白 FASTA**，并在校验里加一条：检测到明显是核酸（T/U 占比高）就明确报错，
而不是让用户传完 DNA 后静默得到一张空表。UI 文案直接写「每个基因组一个蛋白 FASTA」。

参考文件：单个 multi-FASTA，ID 取 header 第一个空白前的字段（与 `og_fasta_ids()` 一致），
文件内 ID 唯一。只有 1 条参考序列时，「严格」与「家族级」两种判定等价。

命名：基因组名沿用文件名推导；参考序列 ID 与基因组基因 ID 即使重名也不影响
（分别在不同的库里），但输出表必须用不同列标清来源。

---

## 5. 算法：参考锚定的双向最佳命中

### 5.1 流程（每个基因组独立、串行）

```
参考蛋白集 R（m 条）                基因组 G_i 全蛋白集（n_i 条）
      │                                    │
      │ ① 正向 BH：R  →  G_i               │
      │   blastp，outfmt 6 共 21 列        │
      │   每个 r 取一个最佳命中 g           │
      │                                    │
      │ ② 反向 BH：候选 g  →  R            │
      │   query 只用 ① 命中的 g（子集）     │
      │   每个 g 取一个最佳命中 r'          │
      │                                    │
      └──────── ③ 判定与汇总 ───────────────┘
              r' == r        → strict（标准 RBH）
              r' ∈ R         → family（家族级 RBH）
              反向无命中       → forward_only（列出供复核，不计入）
```

三个设计点：

1. **正向用 `DIAMOND_BH` 而不是 `DIAMOND_RBH`**：要自己保留完整证据列并做两级判定；
   `DIAMOND_RBH`（即 `diamond_rec()`）可作为交叉验证/可切换选项。
2. **反向 query 只用候选子集**（通常几十到几百条），比对到 m 条参考库 → 极快；
   参考库 `.dmnd` 整个任务只建一次并缓存到 `job_dir/tmp`，N 个基因组共用。
3. **复杂度 2N 次 blastp，不是 N²**。进度按「已完成基因组 i/N」推进，
   取消点放在基因组之间（与现有"物种对之间"同构）。

「最佳命中」沿用 orthologr `filter_best_hits()` 的既有定义：
**e-value 最小 → 并列时 alignment length 最大 → 仍并列取第一条**。
这个定义必须写进方法说明，因为 RBH 结果依赖它。

### 5.2 关键科学风险：家族级 vs 严格 RBH（**D2，需拍板**）

`orthologr::diamond_rec()` 是用 `semi_join(query_id, subject_id)` **精确配对**取互为最佳，
即要求 `r' == r`。但参考基因家族内部往往有多个旁系同源成员：

> 参考蛋白 `r1` 在 G 中的最佳命中是 `g`；而 `g` 在整个 R 里的最佳命中是 `r2`
> （序列更相似的另一个家族成员）→ `r1–g` 这一对被丢掉。

**结果就是：参考文件成员越多，严格 RBH 漏检越严重**，而且看起来像"这个基因组没有这个家族"，
是科学性问题而非程序 bug。因此每条命中同时打两级标签：

| 标签 | 判定 | 用途 |
|---|---|---|
| `strict` | `r' == r` | 标准 RBH，写进论文方法学最稳妥、最保守 |
| `family` | `r' ∈ R` | **建议默认**，回答"该基因组有没有这个家族的成员、有几个" |
| `forward_only` | 反向无命中 | 单独列出，不计入同源基因集，供人工复核 |

去重：多个 `r` 命中同一个 `g` 时按 bit score 取最优一条，保留 `n_ref_hits` 列说明有几条参考命中了它。

### 5.3 参数（UI 暴露，默认沿用现有 ① 页口径）

| 参数 | 默认 | 说明 |
|---|---|---|
| `--evalue` | `1E-5` | 与现有 ① 页一致 |
| 最小 identity | 30% | 可关；远缘家族调低 |
| 最小 query coverage | 50% | 防短片段/单结构域假阳性，DIAMOND 输出 `qcovhsp` |
| `--max-target-seqs` | 10000 | **显式传**，orthologr 默认值；过小会截断候选、改变"最佳命中" |
| sensitivity | `fast` | 远缘可选 `very-sensitive`，耗时换灵敏度 |
| 判定口径 | 家族级（同时给 strict 标签） | 见 D2 |
| 线程数 | 2 | 沿用 `og_threads` |

### 5.4 结果校验（防止静默出错）

- 正向命中数、反向命中数、最终命中数、被过滤的单向量，全部写进 `run_report.json`；
- **N 个基因组全部失败时必须报错退出**（不产出"成功但 0 命中"的空结果）——
  现有 `og_local_rbh()` 曾因 `!length(acc)` 恒假踩过这个坑（`R/og_local.R:246-256`）；
- 部分基因组失败时继续，但在报告与 UI 里显式提示"结果只包含成功的那些基因组"。

---

## 6. 输出产物（`job_dir/Results_family/`）

| 文件 | 内容 |
|---|---|
| `hits.tsv` | 长表，每命中一行：`genome, gene_id, ref_id, best_ref_id, rbh_class, pident, evalue, bitscore, qcov, qcovhsp, alig_length, n_ref_hits` |
| `summary.tsv` | 每基因组一行：`genome, n_gene_total, n_hit, n_strict, n_family, n_forward_only, best_bitscore, family_present` |
| `matrix.tsv` | 基因组 × 参考蛋白 的命中数矩阵（拷贝数视图） |
| `forward_only.tsv` | 仅正向命中的清单，供人工复核 |
| `hits/<genome>.faa` | 每个基因组命中基因的蛋白序列（按 ID 从输入 FASTA 抽取，不重新翻译） |
| `run_report.json` | 参数、orthologr / DIAMOND 版本、每基因组耗时、各步骤计数、警告 |
| `METHODS.txt` | 一段可直接抄进论文方法部分的描述（含阈值与"最佳命中"定义） |

UI 上给一张可排序/筛选的 DT 表 + 下载按钮（TSV / 序列 FASTA / 报告）。

**建议不接入 ③–⑧ 页**：那些页是"全基因组尺度的 Core/Pan、拷贝数、关联"统计，
把单个家族的结果塞进去会让人误以为是全基因组结论（对应 D4）。

---

## 7. UI 位置（**D3，需拍板**）

**推荐：① 页内加「模式」切换**，共用状态机：

- A `全对全同源群`（现有流程，行为完全不动）
- B `参考家族检索`（新增）

切到 B 时，文件输入区变成两组：`参考家族蛋白文件（单个）` + `各基因组 FASTA（可多选）`；
参数区多出 identity / coverage / 判定口径三个输入。进度条、运行日志、转换报告、
取消按钮、清空任务目录全部复用，改动集中在 `og_ui()` / `og_server()` 与 `task.json`。

**备选：新开独立页签**。语义更清晰，但会复制一套状态机，且 `pg_module.R` 里
①–⑧ 的页签编号要全改、`i18n` 词条要跟着动，成本高、回归面大。

---

## 8. 工程实现清单（**仅列改动点，本次不实现**）

| 文件 | 动作 | 量级 |
|---|---|---|
| 新建 `R/og_family.R` | 核心：双向 BH 调用、两级判定、去重、汇总、落盘、抽序列 | 新增 ~300 行 |
| `R/og_local.R` | `og_local_submit()` 的 `task.json` 增加 `mode` / `ref_path` / `params`；不动现有逻辑 | ~5 行 |
| `scripts/og_local_worker.R` | 按 `task$mode` 分派到新计算函数；失败仍走 `fail_early()` 落盘 | ~10 行 |
| `R/og_module.R` | UI 模式切换 + 参考文件输入 + 阈值 + 结果表/下载；server 加分支 | 中等 |
| `R/og_validate.R` | 复用 `og_validate_fasta()`；新增「参考文件必须是蛋白、≥1 条、ID 唯一」检查 | 小 |
| 新建 `tests/test_og_family.R` | fixture 小 FASTA 验证三分类、去重、阈值、空结果、全失败报错 | 新增 ~40 项 |
| `tests/test_og_adapter.R` | 加静态断言，确保新分支不碰现有 `load_og_matrix`（历史回归点） | ~2 项 |
| `_i18n/build_suite_i18n.py` + `www/i18n.en.js` | 新词条；`ui.R` 的 `?v=4` → `?v=5` 破缓存 | 小 |
| `README.md` | 新增一节：输入要求、口径、与 ① 页的区别 | 小 |

测试基线：当前全量 **492** 项通过，新增后目标约 **530** 项。

---

## 9. 风险与已踩过的坑（实现时必须守住）

1. **家族级 vs 严格 RBH**（§5.2）：最容易出科学性问题，不是程序 bug；必须双标签。
2. **`--max-target-seqs` 截断**会改变"最佳命中"，显式设 10000。
3. **输入类型硬约束**（§4）：不要让用户传全基因组 DNA 后静默得到空表 → 校验 + 明确报错。
4. **worker 环境**：`R_LIBS` 传递、专属 `TMPDIR`、`normalizePath(winslash = "/")`
   必须沿用 `og_local_submit()`（`R/og_local.R:534-551`），否则重现
   "task.json 读不到"与 "diamond makedb Permission denied"。
5. **全失败不要报成功**：用「成功基因组数 = 0 且失败数 = N」判定，别用 `!length(acc)`。
6. **`clean_folders = TRUE`** 会删中间文件；若要留正向/反向原始表供审计，需显式落盘。
7. **worker.log 占用**：复用 `og_local_log_tail()` 的静默 + 限频读取（`R/og_local.R:610`）。
8. **不要在 worker 里 `requireNamespace("shiny")`**：会拉 rlang，R 4.6.0 退出时段错误 139。
9. **测试环境 TEMP 只读**：跑测试先设 `TMPDIR=D:/syri/_tmpxxx`。
10. **中文路径 / locale**：启动继续用 `env -u LC_ALL -u LC_CTYPE`。
11. **并发**：N 个基因组理论可并行，但 DIAMOND 已吃满线程；建议串行，避免内存峰值。
12. **大基因组**：全蛋白组 3–5 万条，建库 + 比对分钟级；UI 要给预估时间与取消。

---

## 10. 里程碑

| 阶段 | 内容 | 产出 | 状态 |
|---|---|---|---|
| M0 | 方案确认 | 本文 + 4 个决策项拍板 | 已完成（2026-11-05） |
| M1 | 核心算法 + 单测，不接 UI | `R/og_family.R`、`tests/test_og_family.R` | 已完成 |
| M2 | worker 分派 + 端到端跑通（3 个基因组 fixture） | 产物齐全、`run_report.json` 正确、失败路径落盘 | 已完成，family 8 s / all_vs_all 回归 10 个 OG |
| M3 | UI + 结果表 + 下载 | ① 页内可完整操作 | 已完成（UI/server 构建与注册验证通过） |
| M4 | i18n / README / 全量回归 / 修复 | 全量测试全绿 | 已完成（629 项全绿，2026-11-06；含「不限制序列数」行为修正与「DIAMOND 无法在系统 Temp 建库」修复，见第 15 节） |
| M5（可选） | 接入 ② 数据页、命中序列的 MSA / 树 | 另议 | 未做 |

---

## 11. 决策项（已拍板，保留原文备查）

> 用户 2026-11-05 回复「按推荐来」，四项全部取推荐值：
> **D1 只收蛋白 FASTA ／ D2 家族级默认 + strict 双标签 ／ D3 ① 页内模式切换 ／
> D4 只给 TSV + 序列下载，不接 ③–⑧ 页。**

- **D1 输入类型**：蛋白 FASTA（推荐 P0，已采用）／ 同时支持 CDS（P1）／ 必须支持完整基因组 DNA（需另立项目）
- **D2 判定口径**：家族级为默认 + 同时给 `strict` 标签（推荐，已采用）／ 只做严格 RBH ／ 两者由用户切换
- **D3 UI 位置**：① 页内模式切换（推荐，已采用）／ 新开独立页签
- **D4 结果去向**：只给 TSV + 序列下载（推荐，已采用）／ 额外生成 GeneCount 接入 ② 数据页

---

## 12. 首版明确不做

- 基因预测、六框翻译、HMM/profile 搜索（HMMER 等）
- 多序列比对、系统发育树、选择压力分析
- 默认开启远缘超敏感模式（只作为可选项）
- 在线版同步（其 ① 页是远端任务模型，另排期）
- 改变现有 ① 页全对全流程的任何行为（回归基线必须保持 492 全绿）

---

## 13. 实现对照（2026-11-06 收尾）

| 设计项 | 实际落地 |
|---|---|
| 核心算法 | `R/og_family.R`：`.og_fa_read()` / `og_fasta_subset()` / `og_fasta_is_protein()` / `og_family_validate_ref()` / `og_family_bh()` / `og_family_classify()` / `og_family_summary()` / `og_family_matrix()` / `.og_family_methods()` / `og_family_write()` / `og_family_compute()` / `og_family_read_results()` |
| 后台接入 | `R/og_local.R::og_local_submit()` 增 `mode` / `ref_path` / `params`；`out_dir` 按模式取 `Results_family` / `Results_local`；`scripts/og_local_worker.R` 按 `task$mode` 分派；`global.R` 在 `og_local.R` 之后 source `og_family.R` |
| UI / server | `R/og_module.R`：`og_mode` 模式切换、参考文件输入、identity / qcov / 判定口径、`st$mode` 快照、`.finish_family()` 只读结果、7 个 `downloadButton`、3 张 DT 表、METHODS 全文 |
| D4 落地 | family 完成时不调 `og_convert_result()`、不写 `rv$gc/rv$og`、不显示「载入分析页」按钮；family 分支改用 `.OG_FAMILY_LIMITS`（见第 14 节），不再复用 `.OG_LIMITS` |
| 模式限制 | family 只在本机引擎可用，远端模式直接报错 |
| 产物 | `Results_family/`：`hits.tsv` / `summary.tsv` / `matrix.tsv` / `forward_only.tsv` / `hits_all.faa` / `hits/<genome>.faa` / `METHODS.txt` / `run_report.json` |
| 测试 | `tests/test_og_family.R` 101 项（校验 / 蛋白判定 / 抽序列 / 分类 / 汇总矩阵 / 写盘读回 / task.json / 源码静态断言，含 `.OG_FAMILY_LIMITS` 接线断言）；`tests/test_og_validate.R` 67 项（含 5100×6 全蛋白组 fixture）；`tests/test_i18n.R` 增 family 词表与 `<pre>` 豁免断言 |
| i18n | `_i18n/og_local_i18n.json` 补 family 词条 → `www/i18n.en.js`（词表 735 / 模板 99）；`ui.R` 引用升 `?v=6`。METHODS.txt 全文、运行日志、转换报告走 `verbatimTextOutput` 生成 `<pre>`，引擎 `SKIP_TAG` 含 `PRE: 1`，**有意不翻译**；`_pvtest/i18n_gap.py` 按「必须覆盖 / 已豁免」分类复查（待补 0 / 豁免 34） |
| 文档 | `README.md` 增「①-bis 参考基因家族检索（R×N）」；本文状态头与里程碑同步 |

设计里两处按实测调整：

1. **反向 BH 的 query 是「正向命中的候选基因」子集**，不是全蛋白组 —— 设计已如此，
   实现用 `og_fasta_subset()` 抽子集再比对，2N 次 blastp 里反向那 N 次极快。
2. **去重口径**：设计按「bit score 更高」，实现改为「是否计入命中集 →
   `rbh_class` 等级（strict > family > forward_only）→ bit score」，因为一个 strict
   命中即使分数略低，也比 family 命中更该保留（`test_og_family.R` 里有断言守着）。

仍未做（M5 可选）：接入 ② 数据页、命中序列的 MSA / 系统树、在线版同步。

---

## 14. 行为修正：family 模式不限制蛋白序列数 / 文件大小（2026-11-06）

**触发**：用户实机上传 6 个全蛋白组 FASTA（每文件 99481–118369 条、合计 644653 条），
被 `序列数过多：… 单文件上限 5000 条` / `序列总数过多：… 单任务上限 30000 条` 拦下，
反馈「从整个基因组中鉴定同源基因的时候，不需要设置蛋白序列数量的上线」。

**为什么该放开**：全对全是 N×(N−1)/2 对双向比对，每条序列都参与每一对，
`5000 / 30000 / 64 MB` 是必要的产品边界；family 是 1 个参考蛋白集 R × N 个基因组，
每个基因组只跑 2 次 blastp（正向 query 只有几十条参考蛋白、反向 query 是命中候选子集），
**不按 N² 展开**，耗时主要取决于基因组数而非总序列数。基因组文件本来就该是
整个预测蛋白组（常见每文件 5–15 万条、几十 MB），套用全对全阈值会误伤正常输入。

| 改动 | 内容 |
|---|---|
| `R/og_validate.R` | 新增 `.OG_FAMILY_LIMITS = modifyList(.OG_LIMITS, list(max_seqs_per_file=Inf, max_total_seqs=Inf, max_bytes_file=Inf, min_species=1L))`；`og_validate_inputs()` 增 `estimate = TRUE` 参数，仅 `isTRUE(estimate)` 时走 `.og_estimate_seconds()` |
| `R/og_module.R` | family 分支 `limits <- if (is_fam) .OG_FAMILY_LIMITS else .OG_LIMITS`，并传 `estimate = !is_fam`；UI 通过提示与说明第 10 节写明不限制序列数与文件大小 |
| i18n | `_i18n/og_local_i18n.json` +2 条；`www/i18n.en.js` 词表 735 / 模板 99；`ui.R` 升 `?v=6` |
| 测试 | `test_og_validate.R` +13（含 5100×6=30600 条 fixture：all_vs_all 仍拦、family 放行、`estimate=FALSE` 无耗时外推）、`test_og_family.R` +5（替换失效的 `min_species = 1L` 断言） |

**保留的保护**：header 粘连、文件内重复 ID、非法字符集、物种名合法性/重名、
物种数上限（50）、每文件至少 1 条、参考蛋白文件核酸拦截 —— 两种模式都保留。
`readBin(..., n = min(bytes, limits$max_bytes_file))` 只在 `readLines` 编码失败时兜底，
`Inf` 时读全文反而让粘连检测覆盖全文件，属有益行为，未改。

**回归**：`i18n_gap.py` 待补 0 / 豁免 34；全量回归 **629 项 / 0 失败**
（44/16/63/31/68/67/78/36/61/64/101；第 15 节的建库目录修复再 +8）。

---

## 15. 运行稳定性修正：DIAMOND 无法在系统 Temp 下建库（2026-11-06）

**触发**：用户两次反馈「查看一下运行日志，报错了」/「继续看日志，还是失败了」。

| 时间 | 任务 | 输入 | 结果 |
|---|---|---|---|
| 18:54 | `local_20261106_185417`、`...185418`（相差 1 秒） | 6 个 Bna 全蛋白组 + `tair10.fa` | 6 个正向比对全失败 |
| 23:45 | `local_20261106_234548`（**仅 1 个任务**） | 8 个 Bna 全蛋白组 + `tair10_bahd.fa` | 8 个正向比对全失败 |

两次报错完全相同：

```text
Error: Error opening file diamonddb_g001.faa_protein.fasta.dmnd. Permission denied
失败（正向）：diamond makedb exited with non-zero status: 1
全部 N 个基因组比对都失败了
```

### 第一次误判（保留记录）

最初看到 18:54 有两个几乎同时启动的任务、且都把第一个基因组复制成同名
`g001.faa`，判断为「两个 worker 继承同一 cwd，`diamond makedb` 用相对路径写
同名 `.dmnd` 造成并发冲突」。据此做了三处防御性改动（见下「仍保留的改动」），
并用 `_pvtest/repro_concurrent.R` 并发两个任务验证通过。

**这个判断是错的**：23:45 只提交了 1 个任务，同样报 `Permission denied`；
且 dump `orthologr:::set_diamond`（`_pvtest/set_diamond_dump.txt`）后确认，
`set_diamond(makedb = TRUE)` **自己会 `setwd(file.path(tempdir(), "_blast_db"))`**
再执行 `diamond makedb --in <dbname> --db <dbname> --threads N`，
`.dmnd` 本来就写在 `tempdir()/_blast_db`，与 worker 的 cwd 无关。
之前复现脚本之所以「通过」，是因为它的 job_dir 在 **D 盘**，而真实 app 的
job_dir 在系统 **C 盘 Temp** 下——差别在磁盘，不在并发。

### 真实根因

本机安全策略 / 杀软禁止 DIAMOND 在 `%LOCALAPPDATA%\Temp` 下创建 `.dmnd`
二进制数据库。对照实验（`_pvtest/probe_makedb.R`、`probe_makedb2.R`，
用同一个 36 MB 真实 FASTA、同一条命令、同一个 `bin/diamond.exe`）：

| 输出目录 | 结果 |
|---|---|
| `D:/syri/_pvtest/dmnd_probe/A_same`（同名 `--db`） | **成功**，37.5 MB `.dmnd` |
| `D:/syri/_pvtest/dmnd_probe/B_diff`（换输出名） | **成功** |
| `D:/syri/_pvtest/dmnd_probe/D_deep/a/b/c`（深层路径） | **成功** |
| `C:/Users/.../AppData/Local/Temp/pv_dmnd_plain`（新目录） | `Permission denied` |
| `.../workbuddy-update-x64-workbuddy/pv_dmnd_new`（同根新目录） | `Permission denied` |
| 失败任务的 `_blast_db` 目录（换 `--db` 名） | `Permission denied` |

C 盘 Temp 下**任何**目录都失败，D 盘任何路径都成功；换输出名、换线程数、
换目录都不影响；磁盘还有 27 GB，不是空间问题。R 用 `seqinr::write.fasta`
写 36 MB 的 `.fasta` 正常，只有 DIAMOND 写二进制 `.dmnd` 被拦——所以
`file.access(dir, 2)` 也返回「可写」，不能作为判据。

`og_local_submit()` 原本把 `TMPDIR/TMP/TEMP` 设成 `job_dir/tmp`，而 `job_dir`
由 `og_module.R` 用 `file.path(tempdir(), "og_local", job_id)` 构造，正落在
系统 Temp 下；worker 的 `tempdir()/_blast_db` 因此也在 C 盘 Temp，必然失败。

### 修复

`R/og_local.R` 新增 `.og_tmp_root(app_dir, job_dir)`：按
`OG_WORK_ROOT` → `app_dir/.og_work` → `USERPROFILE/.PanVariome/og_work` →
`job_dir/tmp` 依次尝试，**每个候选都真的用 DIAMOND 建一个 2 条序列的迷你库**，
以 `.dmnd` 能否落盘为准（而不是「目录可写」），选第一个通过的目录。
`og_local_submit()` 把 `TMPDIR/TMP/TEMP` 指到该目录（`tempdir()` 在 R 启动时
由这三个变量决定，改不了当前会话，但子进程会继承），worker 的 `_blast_db`
随之落到可用磁盘。可用 `OG_WORK_ROOT` 环境变量覆盖默认位置。

### 仍保留的防御性改动（上一轮，非本报错根因，但无害且有价值）

| 文件 | 改动 |
|---|---|
| `scripts/og_local_worker.R` | 每个任务切入专属 `job_dir/wd`，`OG_APP_DIR` 保留 app 绝对路径 |
| `R/og_local.R` | `.og_diamond_find()` 增 `OG_APP_DIR/bin/diamond.exe` 绝对路径候选 |
| `R/og_module.R` | `og_submit` 阻止同会话重复提交 |

### 验证

- `tests/test_og_local.R` 新增 A9 段 8 条断言（`.og_tmp_root` 存在 / 真调 makedb /
  以 `.dmnd` 落盘为准 / 候选含 app_dir/.og_work / 支持 OG_WORK_ROOT / submit 不再
  用 job_dir/tmp / 动态探针返回可用目录 / 探针跳过不可用候选并回退）：56 → 64 项。
- 全量回归 **629 项 / 0 失败**（44/16/63/31/68/67/78/36/61/64/101）。
- **真实数据端到端**（`_pvtest/repro_real_bna.R`）：脚本自身不设 TMPDIR，
  job_dir 故意留在系统 Temp，完全复现真实 app 路径；8 个 Bna 全蛋白组
  （合计 352 MB / 约 86 万条）+ `tair10_bahd.fa`（64 条参考蛋白），
  2 分 1 秒完成，8 个基因组全部 `ok=true`，`Permission denied` **0** 次，
  358 个 strict 命中，`Results_family/` 产物齐全。结论 **PASS**。
- `R/*.R` 模块改动必须重启 7800 实例才实机生效。

# OrthoFinder 在线分析 · 第一阶段审查与接口设计

> 范围：`global.R`、`ui.R`、`server.R`、`R/pg_utils.R`、`R/pg_plots.R`、`R/pg_module.R`，
> 以及 `data/pangenome/` 示例数据、`www/pg.css`、`tests/`。
> 方式：逐行读代码 + 对示例数据做统计核对 + 对 `pg_utils.R` 做异常输入探针（脚本见
> `.tmp_img/probe_pg.R`、`.tmp_img/probe_pg2.R`）+ 核对 OrthoFinder 官方输出文档。
> **本阶段未修改任何生产文件**，也未改动泛基因组 7 页的任何 ID 或统计口径。

---

## 0. 结论摘要

1. 现有三张表并不是 OrthoFinder 的三种原始输出，而是**两份派生矩阵**：
   `GeneCount` 是 OrthoFinder 原生文件（17 个物种），`og.txt` 是它的**列投影**（8 个物种，
   其中一个列名被改过），`trait.txt` 与 `og.txt` 同集合、纯人工维护。
2. 因此适配层可以做到"零统计代码改动"：OrthoFinder 的
   `Orthogroups/Orthogroups.GeneCount.tsv` **本身就是现有表 A 的同格式文件**，
   表 B 只需按列裁剪，表 C 无法从计算结果得到，必须由用户提供（或下载模板填写）。
3. 现有读表函数在异常输入下有**三类静默行为**（非数值→0、缺失值→被划成 Shell、
   重名列自动改名），在线计算接入后会放大这些问题，需在适配层前置校验并显式报告。
4. 现有 ⑤⑥⑦ 三页**只读 `og.txt` + `trait.txt`**，不看 `GeneCount`；这意味着
   "只上传 GeneCount" 时关联分析不可用。适配层必须同时产出两份矩阵。
5. 建议：新增 4 个 R 文件 + 2 个脚本 + 1 个子页签，现有 7 页 ID、统计函数、绘图函数
   **一行不改**；后台任务用"独立 R 监督进程 + 文件状态机"实现，Shiny 只轮询 JSON。

---

## 1. 审查方法与证据等级

本文每个字段结论都标注来源，分三级：

| 标记 | 含义 |
|---|---|
| **【代码】** | 直接读 `R/*.R` 得出，附文件:行号 |
| **【实测】** | 对 `data/pangenome/` 或构造输入跑脚本得到，附数字 |
| **【官方】** | OrthoFinder 官方文档原文（GitHub README） |
| **【探测】** | 运行时探测 + 交叉校验，不预设格式（用于无法从文档确定的字段，如 `SpeciesIDs.txt`） |

凡无法给出上述任一等级依据的含义，本文一律写"未知/需用户确认"，不做推测。

---

## 2. 现有架构与数据流

### 2.1 三个入口

```
bslib::page_navbar(id = "main_nav")                       # ui.R:697
├── ① 已有油菜数据      → server.R 里的 SYRI 反应链（db/gene_browser.db）
├── ② 上传自有数据      → R/upload_index.R::gb_build_index() → 临时同构库
└── ③ 泛基因组分析      → ui.R:648 .mode_pg → pg_ui() / server.R:1072 pg_server()
        └── 8 个子页（①..⑦ + 说明），全部 ID 为全局 ID，无命名空间
```

泛基因组页签与 SYRI 侧完全解耦：`ui.R:674` 的 JS 在切到 `pangenome` 时给 `<body>`
加 `pg-mode` 类，由 `www/pg.css` 收起全局侧栏。**新增子页不会影响这条逻辑**，因为子页
是 `pg_ui()` 内部的 `navset_underline(id = "pg_nav")`。

### 2.2 泛基因组的完整数据流

```
fileInput("gc_upload") ─┐
fileInput("og_upload") ─┼→ load_gene_count() / load_og_matrix() / load_trait_table()   【R/pg_utils.R:59/73/86】
fileInput("tp_upload") ─┘        │
actionButton("load_demo") ───────┤ 读 data/pangenome/ 三文件
                                 ↓
                     rv$gc / rv$og / rv$trait（R/pg_module.R:345）  + rv$version 计数器
                                 ↓  observeEvent(rv$version)  刷新 pan_genomes / assoc_* / og_pick
        ┌────────────────────────┼─────────────────────────────┐
        ↓                        ↓                             ↓
   pan_mat()（:501）        og_mat()（:644）              single_df()（:789）
   ②③④ 组成/曲线/热图      ⑤⑥ 关联统计                  ⑦ 单 OG 检索
        │                        │                             │
   pan_classification()    multi_state_spearman()        plot_single_og()
   class_summary()         two_state_ttest()
   pan_accumulation()      two_state_plot_data()
        └────────────→ plot_*()（R/pg_plots.R）←──────────────┘
```

关键事实（**代码**）：

- `pan_mat_raw()`（`R/pg_module.R:495`）按 `pan_source` 在 `rv$gc$mat` / `rv$og$mat` 之间切换，
  默认 `"gc"`；`og_mat()`（`:644`）**只取 `rv$og$mat`**，与 `traits` 取交集列。
- `rv$version` 是"数据已换"的唯一信号，所有输入选项都挂在它上面刷新；**新模块只要
  改完 `rv$gc/og/trait` 再 `bump_version()`，7 页会自动跟随**，无需改动任何页面代码。
- 数据状态文案（`output$data_status`，`:452`）与基因组匹配提示（`output$data_notes`，`:463`）
  已经会显示"两表基因组名不完全一致，将只使用交集"——这是一个现成的差异上报位。

---

## 3. 三张表的数据结构说明

### 3.1 实测规模

【实测】`data/pangenome/`：

| 文件 | 行 × 列 | 列构成 | 值域 | 缺失 |
|---|---|---|---|---|
| `Orthogroups.GeneCount.tsv` | 351 OG × 19 列 | `Orthogroup` + 17 物种 + `Total` | 0–5 的整数 | 0 个空单元格 |
| `og.txt` | 351 OG × 9 列 | `Orthogroup` + 8 物种 | 0–5 的整数 | 0 个空单元格 |
| `trait.txt` | 10 性状 × 9 列 | `ID` + 8 物种 | 连续数值 | 0 个空单元格 |

- 物种名统一带 `pro-` 前缀（`pro-Damor`…`pro-gangan`），共 17 个；
  `og.txt` 取其中 7 个 + 一个 **`pro-ZS4-2`**（`GeneCount` 里叫 `pro-ZS4`）。
- 性状名：`OC, PC, GLS, C18:1, C22:1, C18:2, C18:3, C16:0, C18:0, SC`（10 个）。
- OG ID 为 `OG0000000` 连续编号，两表无重复 ID（**实测**：重复 0 条）。

### 3.2 字段语义与必需性

| 表 | 列 | 必需 | 类型 | 语义 | 证据 |
|---|---|---|---|---|---|
| A GeneCount | `Orthogroup` | 是 | chr | OG 标识；缺失时**首列被强制改名** | 【代码】`pg_utils.R:61` |
| | 每物种一列 | 是（≥2） | int ≥0 | 该物种在该 OG 的**基因数** | 【官方】"counts of the number of genes for each species in each orthogroup" |
| | `Total` | 否 | int | 行和；**读入时被丢弃**，需要时重算 | 【代码】`pg_utils.R:62`；【实测】351/351 行等于 rowSums |
| B og.txt | `Orthogroup` | 是 | chr | 同 A | 【代码】`pg_utils.R:75` |
| | 每物种一列 | 是（≥2） | num | **拷贝数矩阵**（不是成员列表） | 【实测】见 3.4 |
| C trait.txt | `ID` | 是（首列） | chr | 性状名 | 【代码】`pg_utils.R:87` |
| | 每物种一列 | 是（≥2） | num | 该物种该性状的观测值 | 【代码】`pg_utils.R:90-91` 全部转 numeric |

### 3.3 三表之间的关联关系（**这是设计适配层最关键的一条**）

```
A (17 物种, 351 OG)  ──列投影 + 1 个列改名(pro-ZS4→pro-ZS4-2)──▶  B (8 物种, 351 OG)
                                                                    │
                                                                    │ 列名字符串完全相同
                                                                    ▼
                                                                  C (10 性状 × 8 物种)
```

【实测】证据：

- A 与 B 的共有 OG 集合完全相同（B 中缺失 0 个）。
- 共有 7 列的 2457 个单元格（= 351 × 7）**逐一相等**（`identical()` 为 TRUE）。
- C 的物种列集合与 B **完全相等**（双向差集为空），无单侧物种。
- 结论：**B 是 A 的子集投影**；C 是人工表型，与 B 一一对齐。B 中 `pro-ZS4-2` 的改名说明
  这张投影表是**人工生成**的，且改名发生在生成之后（A 中该物种的数值仍与 B 一致）。

### 3.4 现有示例数据的生成逻辑

**没有生成脚本留在仓库里**（`scripts/` 只有 `index_build.R`）。可确证的部分：

| 事实 | 证据 |
|---|---|
| `GeneCount` 是 OrthoFinder 原生类文件（列名 = 物种名，末列 `Total` = 行和） | 【官方】+【实测】351/351 |
| `og.txt` 不是 OrthoFinder 的 `Orthogroups.txt`（后者是 `OG: gene gene …` 成员列表） | 【官方】+【实测】内容为数值矩阵 |
| `og.txt` 的数值与 `GeneCount` 同源（7 列逐格相等） | 【实测】2457/2457 |
| `og.txt` 的物种名 `pro-ZS4-2` 与 `trait.txt` 一致，故关联分析在 8 物种上运行 | 【实测】 |
| 351 个 OG、17 物种的规模远小于真实油菜泛基因组（通常 3–6 万 OG），应为**筛选/抽样后的演示子集** | 【实测】规模；筛选规则**未知，需用户确认** |
| 每个 OG 的列名顺序与 `trait` 表不同（A: Damor…gangan 字母序；B/C: GH06,J9709,…） | 【实测】 |

> **待确认**：示例数据是如何从完整 OrthoFinder 结果裁剪出 351 个 OG 的（是否只保留了
> 有性状关联的 OG？是否只保留含 ZS11 的 OG？）。这直接影响"回归基线"的定义，
> 但**不影响**适配层的正确性判定（适配层只保证"同输入同输出"）。

### 3.5 默认参数下的示例基线（可作为回归黄金值）

`softcore = TRUE, shell_min = 3, n = 17`（**实测**）：

| 类别 | OG 数 | 计数依据 |
|---|---|---|
| Core (occ = 17) | 24 | occupancy 表 |
| Soft-core (occ = 16) | 53 | 同上 |
| Shell (3 ≤ occ ≤ 15) | 249 | 同上 |
| Cloud (occ = 2) | 19 | 同上 |
| Private (occ = 1) | 6 | 同上 |
| 合计 | 351 | — |

occupancy 全分布：`1:6, 2:19, 3:18, 4:11, 5:4, 6:16, 7:9, 8:9, 9:17, 10:18, 11:20,
12:26, 13:35, 14:28, 15:38, 16:53, 17:24`。

---

## 4. OG 拷贝数是怎么算出来的

### 4.1 代码层

- **不做任何重算**：`df_to_matrix()`（`R/pg_utils.R:45`）只是把单元格转 numeric，
  `load_gene_count()` 额外做 `na_to_zero = TRUE`（`:65`），`load_og_matrix()` **不做**（`:79`）。
- 因此"拷贝数"= **文件里写的数**。它是否等于"基因数"，取决于**上游怎么生成这个文件**：
  - 若来自 OrthoFinder 的 `Orthogroups.GeneCount.tsv`，则是"该物种在该 OG 中的基因数"
    （【官方】原文），每个物种列是该物种基因 ID 的计数。
  - 若是自行按 `Orthogroups.tsv` 的成员列表数逗号个数得到的，则等于"序列 ID 个数"，
    **若 FASTA 中含同一基因的多个转录本/异构体，会把 1 个基因数成 n 个拷贝**。
  - 本库 `og.txt` 与 `GeneCount` 逐格相等，故其口径等同 OrthoFinder 计数（【实测】）。
- 汇总口径（`pan_classification`，`:132`）：
  - `Occupancy = rowSums(mat > 0)` → 出现在几个物种
  - `TotalCN = rowSums(mat)` → 所有物种拷贝数之和
  - 注意 `mat > 0` 与 `rowSums` 都**没有 `na.rm`**（见 5.2）

### 4.2 重复转录本 / 重复基因 ID / 未匹配物种

| 风险 | 现状 | 结论 |
|---|---|---|
| 重复转录本（同一基因多 isoform） | 代码层无法识别；OrthoFinder 按**输入序列条数**计数 | 拷贝数会**高估**。适配层必须在任务页明示"输入应为每基因一条蛋白序列"，并在转换报告中记录每个物种的序列数 |
| 重复基因 ID（同一文件内） | 现有读表函数**不检查**（只读数字） | 需在 FASTA 校验阶段**拒绝**同文件内重复 ID（见 8.2） |
| 跨文件相同 ID | OrthoFinder 默认给基因 ID 加物种前缀（`-X` 可关） | 不影响计数；适配层记录命令中是否含 `-X` |
| 未匹配物种 | `intersect(colnames(mat), names(trait))`（`:242`、`:307`、`:636`）**静默丢弃** | 适配层必须把"仅在 OG 中/仅在性状中"的物种清单**显式写进报告并上屏** |
| 未分配基因 | OrthoFinder 把未进任何 OG 的基因放在 `Orthogroups_UnassignedGenes.tsv`，**不在 GeneCount 里** | 泛基因组统计只覆盖已分配基因；Private 会被**低估**。需在转换报告中给出未分配数（来自 `Statistics_PerSpecies.tsv`） |

> 一句话：**OG 拷贝数 ≠ 直系同源拷贝数**。OG 是"同源群"，成员含旁系同源与异源同源；
> 严格直系同源要看 `Orthologues/` 或 `Comparative_Genomics_Statistics/OrthologuesStats_one-to-one.tsv`。
> 现有 ⑤⑥⑦ 三页做的是 **OG 拷贝数 × 性状**关联，不是直系同源关联，UI 文案必须保持这个表述。

---

## 5. 现有代码审查发现（按影响排序）

### 5.1 非数值单元格被静默当成 0（GeneCount 路径）【实测】

```
输入: OG1  A=1  B="N/A2"
实际: mat = 1, 0      ← 非法值变成"该物种不含该基因"
```
原因：`to_numeric()` 得到 NA，`na_to_zero = TRUE` 把 NA 变 0（`pg_utils.R:52`）。
**后果**：一个手误、一个占位符、一个 `-`，都会让该 OG 从 Core/Soft-core 掉到 Private 附近，
且没有任何提示。在线计算结果若混入 `NaN` 会同样被吞掉。

### 5.2 缺失值在 og 路径被划成 Shell（不是 NA，也不是 Private）【实测】

```
输入: OG2  A=1  B=(空)  C=1
实际: Occupancy = NA → Class = "Shell"
```
原因：`rowSums(mat > 0)` 遇 NA 传染（`:133`），`classify_occupancy` 末尾
`cls[is.na(cls)] <- "Shell"`（`:126`）把 NA 兜底成 Shell。连带 `per_genome_class_counts`
（`:154`）里该 OG 在每个物种上都**不计入任何一类**（B 列显示 Shell 0），导致
"各基因组五类 OG 数"之和 ≠ 该物种的 OG 数。

### 5.3 重复列名被自动改名，且两表可能改得不一样【实测】

```
输入表头: Orthogroup  A  A  B
读入后  : genomes = A, A.1, B      ← 无任何警告
```
`fread` + `check.names = FALSE` 仍会做去重改名（实测得到 `A.1`）。如果 `trait.txt` 里
两列重名被改成不同后缀，`intersect` 就会**静默少一列**。在线计算中"两个 FASTA 用了同一
物种名"是高频错误，必须在入口拦住（见 8.2）。

### 5.4 `min_states` 过滤与 `States` 上报的样本不一致【实测】

`multi_state_spearman` 先按**全行**（含 NA 行）判定状态数（`:248-250`），再逐性状剔除
NA 样本。于是可能留下"过滤时 3 种状态、实际参与计算只有 2 种"的 OG，结果表里
`States` 列显示 2 —— 与"只对 ≥3 状态 OG 做 Spearman"的方法说明**字面矛盾**。
（实测：OG3 被纳入，`States` 打印 2，N = 3，P = 0.333。）

### 5.5 `n = 2` 时 Private 永远为空【实测/推演】

`classify_occupancy` 在 `n = 2, softcore = TRUE` 时：`occ = 1` 先被划成 Soft-core
（`:115-117`），Private 分支（`:124`）再也拿不到值。`n = 1` 时全部 Core。
这不是 bug，但**在线计算允许用户只传 2 个物种**，UI 需要提示这个口径退化。

### 5.6 `Total` 列按列名丢弃，物种名为 `Total` 会丢数据【代码】

`load_gene_count`（`:62`）无条件 `df[["Total"]] <- NULL`。若某物种恰好叫 `Total`，
该物种整列消失。适配层应**拒绝**把物种命名为保留字（`Total`、`Orthogroup`、`ID`）。

### 5.7 泛基因组模块无自动化测试【实测】

`tests/test_merged.R` 只覆盖 SYRI 两模式（39 项断言），**没有任何 `pg_` 断言**；
`test_real.R` / `test_index.R` / `test_query.R` 亦不涉及。新增模块必须自带测试，
并顺带补一份 `tests/test_pg.R` 覆盖 7 页（见 11.4）。

### 5.8 累积曲线在主线程跑【代码】

`pan_accumulation`（`:174`）是 O(n_perm × n × n_OG) 的 R 循环，被 `eventReactive`
直接调用（`pg_module.R:565`）。演示数据 351 × 17 × 100 很快，但真实数据
（4 万 OG × 30 物种 × 200 次）会**明显阻塞**。本次不改（属既有行为），
但在线计算功能会让真实数据规模首次成为常态，建议列入第二阶段可选项。

---

## 6. 性状数据如何与物种/材料名对应

【代码】结论：**只靠列名字符串精确相等**，没有任何映射表。

| 环节 | 实现 | 行为 |
|---|---|---|
| 载入 | `load_trait_table`：首列改名 `ID`，其余列全部 `as.numeric` | 非数值 → NA（不报错） |
| 对齐 | `intersect(colnames(mat), names(trait$df))`（`:242` `:307` `:636`） | 只保留交集，**差集静默丢弃** |
| 前端的提示 | `output$data_notes`（`pg_module.R:463`） | 只在 **og 矩阵 vs 性状表** 之间提示差异，且只在 ① 数据页可见 |
| 单 OG 页 | `single_df()`（`:789`）用 `assoc_genomes()`，继承同一交集 | 同上 |

风险点：

1. `pro-ZS4` 与 `pro-ZS4-2` 这种"看起来一样"的差异，代码眼里是**两个不同物种**，
   结果是该材料**静默退出**关联分析（本例中因 `og.txt` 已改名而不触发，但用户自建数据极易踩到）。
2. 性状表里多出来的列（例如备注列 `Note`）会被 `as.numeric` 变成全 NA，
   然后被 `intersect` 丢掉；如果该列名恰好与某物种同名，则**整列数值变 NA 但不报错**。
3. 大小写、空格、全角字符差异不做归一化。

**适配层对策**：产出 `species_map.tsv`（原始文件名 → 最终物种名 → 性状表列名 → 匹配状态），
并在新页与 ① 数据页同时上屏三类清单：完全匹配 / 仅 OG / 仅性状。

---

## 7. OrthoFinder 原始输出 ↔ 现有三张表的字段映射

### 7.1 OrthoFinder 侧的事实（【官方】，原文核对）

| 文件 | 官方描述 | 对本项目的意义 |
|---|---|---|
| `Orthogroups/Orthogroups.GeneCount.tsv` | "identical in format to Orthogroups.csv but contains **counts of the number of genes for each species** in each orthogroup" | **与现有表 A 同格式**，可直接作为表 A |
| `Phylogenetic_Hierarchical_Orthogroups/N0.tsv` | "Each row contains the genes belonging to a single orthogroup… organized into columns, one per species. Additional columns give the **HOG ID** and the **node in the gene tree**" | 官方推荐的 OG 来源（比 `Orthogroups.tsv` 准确 12–20%）；成员级信息在此 |
| `Orthogroups/Orthogroups.tsv` | 同布局，但由 MCL 得到，官方标注 **deprecated** | 次选来源 |
| `Orthogroups/Orthogroups.txt` | "legacy format… using the OrthoMCL output format" | **与现有 `og.txt` 同名不同义**，切勿混用 |
| `Orthogroups/Orthogroups_UnassignedGenes.tsv` | 未进入任何 OG 的基因 | 泛基因组统计的盲区，需在报告里计数 |
| `Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv` | 每物种的 OG 数、基因数、未分配基因比例等 | 交叉校验（尤其"未分配基因"） |
| `Comparative_Genomics_Statistics/OrthologuesStats_one-to-one.tsv` | 每对物种的一对一直系同源数 | 区分"OG 拷贝数"与"严格直系同源"的唯一依据 |
| `WorkingDirectory/SpeciesIDs.txt` | 记录本次分析的物种清单，`#` 注释可移除物种 | 物种名的一致性校验来源；**行格式未验证**（本机未安装 OrthoFinder），解析失败即回退到用户填写的名称，不阻断流程 |

版本相关（【官方】）：v3 起推荐 `--core` / `--assign` 两段式；`-b` 可从
`WorkingDirectory/` 续跑。设计上必须记录版本，因为 `-b` 续跑与 `--assign` 的行为随版本变化。

### 7.2 映射表

> **【第二阶段修正】** 本表最初按官方文档写「主表取 `Phylogenetic_Hierarchical_Orthogroups/N0.tsv`」。
> 实机跑完后改为 **`Orthogroups/Orthogroups.tsv`**，两条硬证据见 §4 与 `remote_compute_plan.md`：
> ① 3 物种运行根本没有 `N0.tsv`，只有 `N1.tsv`；
> ② HOG 是层级拆分结果，成员数与 OG 不同（`N1.HOG0000000` 只有 3 个成员，而 `OG0000000` 有 19 个）。
> 下表第 1–4 行因此由 HOG 改为 OG 层级，其余不变。HOG 文件降级为旁路信息，只记录不参与主表。

| # | OrthoFinder 原始字段 | 现有表 / 列 | 转换规则 | 证据 | 是否无损 |
|---|---|---|---|---|---|
| 1 | **`Orthogroups.tsv` 第 1 列**（OG ID，形如 `OG0000001`） | 表 A/B 的 `Orthogroup` | 原样写入，保留 OrthoFinder 原始编号 | 【实测】与 `GeneCount.tsv` 行集合一致 | ✔ |
| 2 | `Orthogroups.tsv` 中"表头 == 本次运行物种名"的列 | 表 A 的物种列 | 单元格内逗号分隔的基因 ID **计数**（空单元格 = 0） | 【官方】+【实测】537 个单元格与官方 GeneCount 逐格相等 | ✔（计数层面） |
| 3 | 同上 | 表 B 的物种列 | 同 #2 的计数，全部物种输出（不裁列） | 【实测】表 B ≡ 表 A 去掉 `Total` | ✔ |
| 4 | `Phylogenetic_Hierarchical_Orthogroups/<根>.tsv` | 不进表 | 记入 `conversion_report.json`（文件名、层级、选择原因），不丢 | 【实测】层级拆分，成员与 OG 不同 | ✔（旁路保存） |
| 5 | `Orthogroups.GeneCount.tsv` 的 `Total` | 表 A 的 `Total` | **重算** `rowSums`，并与原值逐行比对；不一致则阻断转换 | 【实测】537/537 单元格相等 | ✔（硬阻断校验） |
| 6 | `Orthogroups_UnassignedGenes.tsv` | 不进表 | 统计每物种未分配基因数 → `conversion_report.json` + UI 提示；文件原样保留在结果目录 | 【官方】 | ✘ **无法进表**（表结构没有承载位）——必须报告 |
| 7 | `Statistics_PerSpecies.tsv` | 不进表 | 交叉校验：Σ(每物种 OG 数) 是否等于 A 的非零单元格数 | 【官方】 | ✔（校验用） |
| 8 | `Orthologues/`、`OrthologuesStats_one-to-one.tsv` | 不进表 | 只作为"严格直系同源"参考，页面上**不参与**任何统计 | 【官方】 | ✔（明确不混用） |
| 9 | `SpeciesIDs.txt` | 物种名来源 | 解析后与用户填写的名称做**一致性校验** | 【探测】 | ✔ |
| 10 | —（OrthoFinder 无对应物） | 表 C `trait.txt` | **不能生成**；输出 `trait_template.txt`（列名 = 本次物种名，值全空）供下载填写 | 【代码】性状表为人工表型 | ✘ **必须用户提供** |
| 11 | OrthoFinder 版本、完整命令行 | 不进表 | 写入 `params.json` 与 `conversion_report.json` | 需求 4.6 | ✔ |

### 7.3 无法无损转换、必须显式报告的差异（需求 4.4）

| 差异 | 影响 | 处置 |
|---|---|---|
| OG **成员列表**（基因 ID）在表 A/B 里不存在 | 无法回溯某个 OG 有哪些基因 | `conversion_report.json` 记录来源文件路径；页面上提供"下载成员表（OG × 物种 → 基因 ID 列表）" |
| `UnassignedGenes` 无承载位 | Private / singleton 计数偏低 | 转换报告给出计数 + 上屏警告 |
| HOG ID 体系替换 OG ID 体系 | 与历史结果不可直接按 ID join | 同时保留 `original_id` 列于成员表；表 A/B 用原始 HOG ID，不做重编号 |
| 每个物种的**序列条数 ≠ 基因数**（isoform） | 拷贝数高估 | 输入页强制提示；报告记录每物种序列数 |
| 物种重命名（`pro-ZS4` → `pro-ZS4-2`） | 与性状表对不上 | `species_map.tsv` 显式记录映射，不接受隐式改名 |
| 性状值缺失 | 关联样本量下降 | 保留 NA，不插补；报告给出每性状有效样本数 |

---

## 8. 在线计算模块设计

### 8.1 页面位置

在 `pg_ui()` 的 `navset_underline(id = "pg_nav")` 中**追加**一个子页签：

```
① 数据  ② 组成  ③ 曲线  ④ 热图  ⑤ 多状态  ⑥ 双状态  ⑦ 单 OG 检索
⑧ OrthoFinder 在线计算   ← 新增，放在 ⑦ 之后、说明之前
说明
```

理由：不改 ①–⑦ 的 `value` 与所有 input/output ID（回归测试零改动），
也不动顶层导航与 `pg-mode` 侧栏收起逻辑。

### 8.2 FASTA 校验规则（运行前，全部在 Shiny 进程内完成，只读文件头与逐行扫描）

| 规则 | 判定 | 提示 |
|---|---|---|
| 扩展名 | 接受 `.fa .faa .fasta .fas .pep`（`.gz` 先解压到任务目录再校验） | 其他扩展名直接拒绝 |
| 空文件 | 字节数 = 0 或没有任何 `>` 记录 | 拒绝 |
| 非 FASTA | 首行不是 `>` | 拒绝并指出行号 |
| 序列 ID | 取 `>` 后第一个空白前的 token；空、含空白以外非法字符（`|`、`,`、`;`、制表符）→ 拒绝 | 拒绝 |
| 文件内重复 ID | 计数重复，列出前 10 个及行号 | 拒绝（可勾选"忽略重复并继续"？**不提供**，避免口径漂移） |
| 物种名 | 去首尾空白；只允许 `[A-Za-z0-9._-]`；不允许 `Total` / `Orthogroup` / `ID`；≤ 40 字符；不区分大小写去重 | 拒绝 |
| 物种重名 | 两个文件解析出同一名称 | 拒绝（明确指出是哪两个文件） |
| 序列字符 | 允许 `ACDEFGHIKLMNPQRSTVWY` 及 `*`、`X`、`-`、小写；其他字符统计并警告 | 警告 + 可选清洗（见下方 ⑨） |
| **⑨ header 粘连** | 文件内 `>` 的总出现次数 ≠ 行首 `>` 的行数 | **拒绝**（见下方说明，会导致 diamond 静默卡死） |
| **⑩ 序列区出现 `>`** | 非行首位置出现 `>`、`\|`、数字、空格 | **拒绝**，判定为 header 未独占一行 |
| 物种数 | ≥ 2（OrthoFinder 本身可跑 2，但见 5.5 口径退化） | < 2 拒绝 |
| 总规模 | 序列总数、总字节数上屏；单文件 > 5,000 条或单任务 > 30,000 条时提示/拒绝（**按服务器能力设硬限**） | 提示 / 拒绝 |
| 线程 | 1 ≤ t ≤ 远端 `nproc` | 超限拒绝 |

**⑨ 为什么必须拒绝而不是警告**（第二阶段标定实测）：

多个 FASTA 用 `cat` 拼接时，若上游文件末尾缺换行符，下一条的 `>` 会粘到上一条序列尾部：

```
...MKAVLQRT>sp|Q9I4C3|...
```

后果有三层，一层比一层隐蔽：

1. `grep -c "^>"` 少算条数（实测 345 vs 实际 346），用户看到的序列数是错的；
2. 常见的宽松解析器（samtools 类）能容忍，让人误以为文件没问题；
3. **`diamond makedb` 会停在 `Loading sequences...` 不动** —— CPU 0%、`futex_wait`、`.dmnd` 恒为 0 字节、**不报错不退出**。同一环境下正常 FASTA 只需 0.04 秒建库。

在 Shiny 里表现为"任务一直 running"，用户只会认为服务器坏了。因此这条必须是**硬拒绝**，
并且任务层还要给每个阶段设超时（见 8.3）作为第二道防线。

校验器同时产出"输入清单"：文件名、字节数、**sha256**（`digest`，本机可用）、
序列数、平均长度、max 长度、非法字符数——写入 `params.json`，满足需求 4.6。

### 8.3 任务目录与状态机

```
tasks/
└── 20261029_132500_a1b2/                 # 时间戳 + 4 位随机
    ├── inputs/                           # FASTA 快照（不改名，物种名在 map 里）
    │   ├── 01_BnaA.faa
    │   └── 02_BnaC.faa
    ├── species_map.tsv                   # 原始文件名 → 最终物种名
    ├── params.json                       # 版本 / 参数 / 命令 / 输入哈希
    ├── status.json                       # 状态机（原子写）
    ├── task.log                          # 监督进程与 orthofinder 的合并输出
    ├── orthofinder/                      # -o 目录
    │   └── Results_Oct29/…               # OrthoFinder 原生结果
    └── converted/
        ├── Orthogroups.GeneCount.tsv     # 表 A（可被 load_gene_count 读）
        ├── og.txt                        # 表 B（可被 load_og_matrix 读）
        ├── trait_template.txt            # 表 C 模板（空值）
        ├── orthogroup_members.tsv        # 成员表（旁路，无损承载）
        └── conversion_report.json        # 差异与校验结果
```

状态机（`status.json.state`）：

```
queued → preparing → running → converting → done
                    ↘ failed（含 exit_code + 末尾 200 行日志）
        ↘ cancelled
        ↘ stalled（应用重启后发现"状态为 running 但 pid 已不存在"）
```

- 每次写 `status.json` 用"写 `.tmp` → `file.rename`"原子替换，避免 UI 读到半个 JSON。
- `updated_at` 每 10 秒由监督进程刷新；UI 超过 60 秒无更新且 pid 不存在 → 显示 `stalled`。
- `phase_progress` 字段由监督进程从 `orthofinder` 输出里捕获**仅用于展示**的粗粒度
  阶段（不解析内部日志格式，避免与版本耦合）。
- **分阶段硬超时（按第二阶段实测标定）**：单家族任务正常 32 秒完成，因此超时值可以设得很紧：

| 阶段 | 正常耗时（实测） | 超时 | 超时后处置 |
|---|---|---|---|
| 单个 `diamond makedb` 预检 | 0.04 秒 | **10 秒** | 判"输入不可用"，直接失败并指向 8.2 ⑨ |
| 整任务 | 32 秒（894 条）/ 2 分 22 秒（10,228 条） | **30 分钟** | kill 进程组，`failed` + 末尾日志 |
| 无进展心跳 | `updated_at` 每 10 秒刷新 | **3 分钟**无刷新 | 判 `stalled`，UI 提供"取消并清理" |

> 没有超时的后台任务，在用户看来就是"服务器坏了"。这条与 8.2 ⑨ 是同一问题的两道防线。

### 8.4 进程模型（需求：不阻塞 Shiny 主线程）

```
Shiny 进程
  │ 1. 校验 + 落盘 + 写 status.json(queued)
  │ 2. processx::process$new("Rscript", c("scripts/og_run.R", task_dir),
  │        stdout = task.log, stderr = "2>&1", cleanup = FALSE)   ← 立即返回
  │ 3. observe({ invalidateLater(2000); 读 status.json })         ← 只读文件
  ▼
监督进程 scripts/og_run.R（独立 R 会话，阻塞只发生在它自己身上）
  ├─ 写 running，执行 orthofinder -h 探测版本（解析失败记 unknown，不阻断）
  ├─ system2(orthofinder, args, stdout = task.log, stderr = task.log)
  ├─ 写 converting → source("R/og_adapter.R") 做转换 → 写 done / failed
  └─ 写 ended_at + exit_code
```

关键点：

- `cleanup = FALSE`：Shiny 关闭时子进程**不被杀掉**，长任务可继续（重启后靠
  `status.json` 接管展示）。
- Shiny 侧**没有任何 `system2(wait = TRUE)`**；转换（可能几十秒）同样在监督进程里做。
- 并发：**同时只允许 1 个 running**；其余进 `queued` 队列，由页面按序启动（避免内存被打满）。
- 取消：本会话保留 `processx` 句柄 → `p$kill_tree()`；句柄丢失（重启后）→
  Windows 用 `taskkill /PID <pid> /T /F`，先写 `cancelled` 再杀。
- 运行环境：`OG_ORTHOFINDER_CMD`（默认 `orthofinder`，可填 `wsl -e orthofinder`
  或 conda 绝对路径）。**本机当前 PATH 中没有 orthofinder（实测）**，因此：
  - 页面必须"先探测、再允许启动"，探测失败时给出安装指引，而不是让任务失败；
  - 若命令是 `wsl ...`，任务目录需落在 `/mnt/` 下可访问的位置 → 设计里留
    `OG_TASK_DIR` 可配置，并在探测阶段做一次"路径可见性"自检。
- 失败提示：`failed` 时把 `task.log` 末尾 200 行渲染到页面（`<pre>`），并提供
  "复制诊断信息"按钮（含版本、命令、输入哈希）。
- 结果下载：`converted/` 打 zip（`zip` 包可用，实测）+ 三个表单独下载 + 原始
  `orthofinder/` 结果目录 zip（可能很大，加体积提示）。

### 8.5 转换后如何进入现有 7 页（零重写）

`pg_server()` 内新增**一个调用点**（约 8 行）：

```r
  og_server(input, output, session,
            task_root = GB_OG_TASK_DIR,
            on_result = function(res) {          # res 来自适配层
              rv$gc     <- res$gc;    rv$gc_file <- res$file_gc
              rv$og     <- res$og;    rv$og_file <- res$file_og
              if (!is.null(res$trait)) { rv$trait <- res$trait; rv$tp_file <- res$file_tp }
              rv$origin <- "orthofinder"
              bump_version()                     # 7 页自动跟随
            })
```

`bump_version()` 已存在（`R/pg_module.R:355`），刷新逻辑已存在（`:426`），
因此 ②–⑦ 页**不需要任何修改**。适配层返回的对象**必须是 `load_*()` 的返回值**
（`list(mat, genomes, raw, file)`），这样 7 页拿到的数据结构与上传路径完全一致。

### 8.6 适配层接口（`R/og_adapter.R`）

```r
# 主入口：把一次 OrthoFinder 运行结果转成现有三表
og_convert(task_dir,
           species       = NULL,        # NULL = 用 species_map.tsv
           source        = "auto",      # auto | N0 | Orthogroups | GeneCount
           trait_path    = NULL,        # 用户另行上传的性状表（可空）
           overwrite     = FALSE) -> list(
  ok       = TRUE/FALSE,
  files    = list(gc=, og=, trait=, template=, members=, report=),
  gc       = load_gene_count(...),     # 直接复用现有校验/解析器
  og       = load_og_matrix(...),
  trait    = load_trait_table(...) 或 NULL,
  report   = list(source_file=, version=, params=, n_og=, n_species=,
                  total_check=, unassigned=, species_match=,
                  dropped_columns=, warnings=, diffs=)
)

# 单项能力（便于单测）
og_find_source(task_dir)                  # 按优先级定位原始文件
og_count_members(path, species)           # 成员列表 → 计数矩阵
og_verify_gene_count(matrix, path)        # 自算矩阵 vs 官方 GeneCount 逐格比对
og_write_tables(...)                      # 写三表 + 成员表 + 报告
og_species_map(species, trait_names)      # 产出匹配状态表
```

`og_verify_gene_count()` 是需求 4.4 的落点：**自算计数与官方 `GeneCount.tsv`
不一致时，不静默采用任何一方**，而是把差异写进 `report$diffs` 并在页面上标红，
同时提供"以官方为准 / 以自算为准"的显式选择（默认阻断转换）。

---

## 9. 建议新增 / 修改的文件清单

### 9.1 新增（全部为独立文件，不复用即不生效）

| 文件 | 职责 | 依赖 |
|---|---|---|
| `R/og_validate.R` | FASTA 扫描、物种名规范化、输入清单（sha256/序列数）、校验错误结构化 | 无（base + digest） |
| `R/og_adapter.R` | 输出定位、成员计数、GeneCount 交叉校验、三表落盘、`conversion_report.json` | `pg_utils.R` 的 `load_*` |
| `R/og_task.R` | 任务目录、`status.json` 原子读写、`processx` 启动/轮询/取消、启动时扫描恢复 | processx、jsonlite |
| `R/og_module.R` | 子页 ⑧ 的 UI + server（`og_ui()` / `og_server()`），含上传、改名、线程、状态、日志、下载 | 上述三者 + `ui_kit.R` |
| `scripts/og_run.R` | 监督进程：写状态 → 调 orthofinder → 调适配层 → 收尾 | `og_adapter.R` |
| `scripts/og_convert.R` | 命令行重转（对已有结果目录补转，不重跑计算） | `og_adapter.R` |
| `tests/test_og_validate.R` | 校验器单测（12 例） | — |
| `tests/test_og_adapter.R` | 适配层 golden / round-trip / 差异上报 | — |
| `tests/test_og_task.R` | 状态机与失败/取消（用 mock 命令） | — |
| `tests/test_pg.R` | **补测**现有 7 页（当前完全无覆盖） | — |
| `tests/fixtures/orthofinder_min/` | 4 物种 × 30 基因的最小 OrthoFinder 结果树（含 N0.tsv / GeneCount / Unassigned） | — |
| `docs/orthofinder_review.md` | 本文件 | — |

### 9.2 修改（全部为"追加"，不改既有逻辑）

| 文件 | 改动 | 风险 |
|---|---|---|
| `global.R` | 追加 `source()` 4 个新文件（顺序：`pg_utils` → `og_validate` → `og_adapter` → `og_task` → `og_module`）；追加 `GB_OG_TASK_DIR`、`GB_OG_CMD`、`GB_OG_MAX_THREADS` 三个配置 | 低 |
| `R/pg_module.R` | ① `navset_underline` 内追加 ⑧ 页签；② `pg_server()` 末尾追加 8 行 `og_server(..., on_result=)`；③ `rv` 增加 `origin` 字段 | 低（不动 ①–⑦） |
| `www/pg.css` | 追加 `.og-*` 样式（状态徽章、物种表、日志块）；仍挂在 `.pg-wrap` 下 | 低 |
| `README.md` | 新增"九、OrthoFinder 在线计算"章节 + 文件清单 + 测试命令 | 无 |
| `.gitignore` | 追加 `tasks/` | 无 |
| `tests/test_merged.R` | 追加 2 条断言：⑧ 页在未安装 orthofinder 时能正常渲染"不可用"提示 | 低 |

**明确不改**：`R/pg_utils.R`、`R/pg_plots.R`（统计与绘图一行不动）、
`R/query.R`、`R/gb_*`、`R/upload_index.R`、`ui.R`、`server.R`（除 `pg_server` 的传参）。

---

## 10. 数据转换与兼容性测试方案

### 10.1 单元测试（`tests/test_og_validate.R`）

| 用例 | 期望 |
|---|---|
| 正常 2 文件 FASTA | 通过；序列数、sha256 正确 |
| 0 字节文件 | 拒绝，`code = "empty_file"` |
| 首行非 `>` | 拒绝，带行号 |
| 文件内重复 ID | 拒绝，列出前 10 个 + 行号 |
| ID 含 `|` | 拒绝 |
| 两文件同名物种 | 拒绝，指出两个文件 |
| 物种名含空格/斜杠/中文 | 拒绝或规范化（**按规则表**，不静默） |
| 物种名 = `Total` | 拒绝（避免 5.6 的丢列） |
| 小于 2 个物种 | 拒绝 |
| 非蛋白字符 | 通过 + 警告计数 |
| 线程 0 / 999 | 拒绝 |
| `.gz` 输入 | 解压后通过，报告原始字节数 |

### 10.2 适配层测试（`tests/test_og_adapter.R`）

1. **golden**：`tests/fixtures/orthofinder_min/` → 转换 → 三人表与期望文件**逐字节**比对
   （列序、行序、浮点格式固定）。
2. **round-trip（关键）**：以 `data/pangenome/Orthogroups.GeneCount.tsv` 为真值，
   反造一份"成员列表"式 `N0.tsv`（把计数展开成 `G1,G2,…` 基因 ID）→ 跑适配层 →
   期望生成的 GeneCount **与原文件逐格相等（351 × 17）**，`Total` 一致。
   *这一条同时证明了"适配层的计数定义 == OrthoFinder 的计数定义"。*
3. **差异上报**：故意改坏 `N0.tsv` 一个单元格 → 期望 `ok = FALSE`，
   `report$diffs` 命中该 OG/物种，**且不写三表**（阻断而非静默）。
4. **未分配基因**：fixture 带 `Orthogroups_UnassignedGenes.tsv` → 期望报告里
   每个物种的未分配数正确，且三表**不含**这些基因。
5. **列裁剪**：17 → 8 物种投影，期望与 `data/pangenome/og.txt` 的生成规则一致
   （用 `pro-ZS4` 子集比对）。
6. **复用现有解析器**：转换产物必须能被 `load_gene_count()` / `load_og_matrix()` /
   `load_trait_table()` 无警告读入，且 `dim`、`rownames` 与期望一致。
7. **性状表对齐**：提供含 `pro-ZS4`（而结果里是 `pro-ZS4-2`）的性状表 →
   期望 `species_match` 报告"仅 OG: pro-ZS4-2 / 仅性状: pro-ZS4"，
   **不是**静默取交集。

### 10.3 任务状态机测试（`tests/test_og_task.R`）

用 `OG_ORTHOFINDER_CMD` 指向 mock 脚本（`tests/fixtures/mock_orthofinder.R`）模拟：
成功（拷贝 fixture 结果）/ 非零退出 / 长时间运行后被杀。
断言：`queued → running → converting → done|failed|cancelled` 的每次 `status.json`
可解析、`ended_at` 非空、`task.log` 非空、失败时 `exit_code != 0` 且日志末尾入 `status.json`；
应用"重启"（新建 `og_task_scan()`）时，遗留 `running` 且 pid 不存在 → `stalled`。

### 10.4 现有功能回归（必须全绿）

| 测试 | 现状 | 目标 |
|---|---|---|
| `tests/test_merged.R` | 39/39 | 39/39 + 新增 2 条（⑧ 页渲染） |
| `tests/test_real.R` | 25/25 | 25/25 |
| `tests/test_index.R` | 16/16 | 16/16 |
| `tests/test_query.R` | 63/63 | 63/63 |
| `tests/test_pg.R` | **不存在** | 新增，覆盖 7 页关键 output + 第 3.5 节的黄金值（Core 24 / Soft-core 53 / Shell 249 / Cloud 19 / Private 6） |

`tests/test_pg.R` 的最小断言集（用 `shiny::testServer`，与 `test_merged.R` 同风格）：

1. `output$data_status` 含三张表名与维度；
2. 分类表黄金值（3.5 节）；
3. `p_donut / p_occ / p_stack / p_curve / p_heat` 均非 NULL；
4. `multi_res()` / `two_res()` 在示例数据上非空，且行数、最小 P 值与固定 seed 下可复现；
5. `single_df()` 对 `og_pick = OG0000000` 返回 8 行；
6. `pan_source` 从 `gc` 切到 `og` 后，分类表合计仍为 351。

### 10.5 兼容性验收（需求 4.1–4.3 的对应关系）

| 需求 | 验收方式 |
|---|---|
| 4.1 保留三表上传与示例 | `test_pg.R` 分别用"载入示例"和"上传三个文件副本"两条路径跑同一组断言，结果一致 |
| 4.2 保留 7 页统计口径 | 3.5 节黄金值 + 10.4 的回归；适配层不触碰 `pg_utils.R` |
| 4.3 不复制绘图/统计代码 | 代码评审：`R/og_*.R` 中不得出现 `ggplot(` / `cor.test` / `t.test` / `pan_classification` 的重新实现（可用 `grep` 作为 CI 检查） |
| 4.4 不静默丢数据 | 10.2 第 3、4、7 条 |
| 4.5 OG vs 直系同源 | UI 文案审查 + 说明页新增一节；`Orthologues/` 不参与统计 |
| 4.6 记录版本/参数/输入 | `status.json` 与 `report.json` 必含 `version`、`argv`、`inputs[].sha256`，`test_og_task.R` 断言非空 |

### 10.6 手工验收（截图）

⑧ 页在执行中/成功/失败三种状态下各截一张；转换完成后切到 ②–⑦ 各截一张，
确认数据来源徽章显示"来自 OrthoFinder 任务 #id"且图表与上传同一份表时一致。

---

## 11. 风险与需要你拍板的问题

| # | 问题 | 影响 | 我的建议 |
|---|---|---|---|
| 1 | **本机 PATH 里没有 orthofinder**（实测）。实际运行环境是原生 Windows、conda 还是 WSL？ | 决定 `OG_ORTHOFINDER_CMD` 形态与任务目录位置 | 做成可配置 + 启动自检；默认探测 `orthofinder`，其次 `wsl -e orthofinder` |
| 2 | 示例数据的 351 个 OG 是按什么规则裁剪的？ | 决定"回归基线"能否用于真实规模 | 若无法追溯，则基线只用于"同输入同输出"，不宣称覆盖真实规模 |
| 3 | OG ID 用 `N0.HOG*` 还是沿用 `OG*` | 影响与历史结果的可比性 | 用原始 HOG ID 不重编号（可追溯优先） |
| 4 | 性状表：是否允许"用示例 trait.txt 覆盖到新物种" | 有静默错配风险 | **不允许**；只提供空模板下载 |
| 5 | 是否允许"只传 GeneCount、不做关联分析"的轻量模式 | 影响页面可用性子集 | 允许，⑤⑥⑦ 显示"需 og + trait"的明确空状态 |

---

## 12. 下一步

按你的要求，**本阶段只交付审查与设计，不动代码**。确认后进入第二阶段，顺序建议：

1. `R/og_validate.R` + 单测（无依赖，最快闭环）
2. `R/og_adapter.R` + `tests/fixtures/orthofinder_min/` + round-trip 测试
3. `scripts/og_run.R` + `R/og_task.R` + 状态机测试（用 mock 命令，不依赖真实 OrthoFinder）
4. `R/og_module.R` 子页 ⑧ + `pg_server()` 的 8 行接入
5. `tests/test_pg.R` 补测 + 全量回归 + 截图验收

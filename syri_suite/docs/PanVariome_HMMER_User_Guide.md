# PanVariome · HMMER 基因家族鉴定 · 用户使用说明

适用版本：PanVariome 0.9.x（内置 HMMER 3.4 / MAFFT 7.x Windows 便携版）
适用平台：Windows 10 / 11 x64
文档版本：2026-11-07

---

## 1. 这个功能做什么

PanVariome 的「基因家族鉴定（HMMER）」用 profile HMM 在若干物种的蛋白质组里找出某个基因家族的成员。它和原来的两条路是**并列的第三条路**，不是替代关系：

| 模式 | 位置 | 输入 | 输出 | 能否进 ③–⑧ |
|------|------|------|------|-------------|
| 全对全同源群（N×N） | **②数据** 页「从 FASTA 现算」 | 各物种蛋白组 | Orthogroups / GeneCount | 能，就是 OG 矩阵（自动填入 ②） |
| 参考基因家族检索（R×N） | ①同源推断 页 | 参考家族 + 各物种 | 家族成员表 `matrix.tsv` | 能，**显式载入** ②（行 = 参考成员） |
| **基因家族鉴定（HMMER）** | ①同源推断 页 | HMM 模型 *或* 参考家族蛋白 + 各物种 | **家族成员鉴定结果（本页）** | 能，**显式载入** ②（行 = profile 模型） |

> 「显式载入」指 ② 数据页「从 ① 的结果载入」里点按钮：家族检索把 `matrix.tsv` 转置，HMMER 按
> 「模型 × 物种」计数（默认只收 high_confidence + partial_domain）。载入后的矩阵**行不是 OG**，
> ③ 的 Core/Pan 只表示家族内部成员层面的分布，不能当全基因组的 Core/Pan 用。

> 2026-11-07 起，「全对全」从 ① 同源推断页搬到 **②数据** 页，因为它产出的是**数据**（OG 矩阵），不是家族成员检索结果。① 页只保留「找某个家族有哪些成员」的两条路。

**必须理解的边界**（写论文时同样适用）：

- HMMER 模式的输出是「**哪条蛋白是某家族的成员**」，**不是**同源群（OG）。它不产生 Orthogroups.tsv，不产生 GeneCount.tsv。
- HMMER 的结果**不会**自动流入 ②–⑧ 号功能页（共线性、Ka/Ks、基因结构、复制事件等），也不会被写进泛基因组矩阵。想继续做下游分析，请把 `identified_sequences.faa` 或 `all_hits.csv` 当作**外部输入**自己接。
- 三档分级（High-confidence / Partial-domain / Low-confidence）**只是计算证据的强弱**，不等于功能已经实验验证。原文里请写「computational HMM evidence only」。

---

## 2. 启动

1. 把整个 PanVariome 目录放在任意位置（**允许中文目录、允许空格**，例如 `D:\我的分析\PanVariome 1.0\`）。
2. 双击目录里的 `start.bat`。
3. 浏览器打开 `http://127.0.0.1:7800`。

启动后按 `Ctrl+C` 或直接关闭那个黑色命令行窗口即停止服务。

> 不需要安装 HMMER、MAFFT、WSL、Ubuntu、Conda、MSYS2。所需的可执行文件与 DLL 全部在 `tools\windows\` 里，随目录一起复制、一起带走。
> 需要本机装有 R（4.2 以上）。`start.bat` 会自动找 `Rscript.exe`；找不到会提示去 CRAN 安装。

---

## 3. 界面总览

**①同源推断** 页左栏顶部是二选一（全对全已移到 ②数据 页）：

```
○ 参考基因家族检索（R×N）
○ 基因家族鉴定（HMMER）      ← 本功能
```

选中第二项后，左栏换成 HMMER 自己的输入区，右栏换成 HMMER 自己的「运行日志 / 运行报告 / 说明」，页面下方出现 HMMER 自己的结果区。**它与 OG 的输入清单、转换报告、结果区完全分开**，两边的文件、进度、日志互不影响。

HMMER 输入区分四段：

1. **分析方式**（子模式 A / B）
2. **输入文件**（模型或参考蛋白 + 各物种蛋白组）
3. **分析参数**（默认折叠，点开才显示）
4. **运行状态**（检查输入 / 开始分析 / 取消 / 进度 / 实时日志）

---

## 4. 子模式 A：使用已有 HMM 模型

适用：你已经有 `.hmm` 文件（Pfam、InterPro、自建模型都行）。

1. 分析方式选「使用已有 HMM 模型」。
2. **HMM 模型文件**：可多选。每个模型**分别**检索、**分别**计数，不会把不同模型的命中合并成一条。
3. **各物种蛋白质 FASTA**：可多选，一个文件 = 一个物种的完整预测蛋白组。
4. 文件选完后，下方会出现每个蛋白组对应的**物种名输入框**，默认取文件名。**物种名以你填的为准**，与文件名无关；两个文件同名也不会串味（内部用独立 ID 区分，同名会给出提示）。
5. 点「检查输入」→ 看提示是否通过 → 点「开始分析」。

进度条会走 5 步：输入校验 → 复制输入 → 模型检查（hmmstat）→ hmmsearch 检索 → 结果导出。

---

## 5. 子模式 B：用参考蛋白现场建模型

适用：你只有一组「这个家族的已知成员」蛋白序列，没有现成 HMM。

1. 分析方式选「用参考蛋白构建自定义 HMM」。
2. **参考家族蛋白 FASTA**：单选，**至少 2 条序列**（MAFFT 与 hmmbuild 都需要）。文件里每条序列视为该家族的一个成员，含旁系同源也可以。
3. **各物种蛋白质 FASTA** + 物种名（同模式 A）。
4. 「检查输入」→「开始分析」。

进度条会走 8 步（内部 9 个阶段）：

```
1. 输入校验
2. MAFFT 比对            ← 多序列比对
3. Stockholm 文件生成     ← 转成合法 Stockholm 1.0
4. hmmbuild 模型构建
5. HMM 模型检查           ← hmmstat 校验，坏模型当场报错
6. hmmsearch 检索
7. 结果解析
8. 结果导出
```

**模式 B 的中间产物全部保留**，可以下载：MAFFT 比对（`reference.aln.faa`）、Stockholm（`reference.sto`）、构建出的 HMM（`family.hmm`）。这样别人能用你这一版模型复现，也能直接拿去 Pfam 提交。

> 提示：参考序列少于 2 条、比对有效列过少、hmmbuild 拒绝构建时，任务会**明确失败**并给出原因，不会静默产出一个空模型。

---

## 6. 参数详解

点开「分析参数（点击展开；默认值适用于大多数情况）」：

| 参数 | 默认 | 作用 | 怎么调 |
|------|------|------|--------|
| **Full E-value 上限** | 1e-5 | 整条序列的显著性阈值。超过它 → 只算 low-confidence | 想放宽召回就调到 1e-3；想做严格集就调到 1e-10 |
| **Domain E-value 上限** | 1e-5 | 单个结构域的条件 E-value（i-Evalue）阈值 | 家族成员常有多个结构域时保持默认；只关心单个 domain 可收紧 |
| **最低 HMM Coverage** | 0.70 | `(HMM_End − HMM_Start + 1) ÷ 模型长度`（闭区间）。低于它 → 判为 partial-domain | 家族蛋白较短、模型较长时可降到 0.5；找「只含一个亚结构域」的成员时可降到 0.3 |
| **最低 Bit Score** | 不启用 | 启用后整条序列 bit score 低于阈值 → low-confidence（**不丢弃**，仍留在表里） | 已知同源对但 E-value 边缘时，用 bit score 做第二道闸 |
| **CPU 线程数** | 2 | 原样传给 `hmmsearch --cpu` | 单任务提速可加到 4–8；多物种/多人同时跑时不要占满 |

### HMM Coverage 到底算什么

```
HMM Coverage = (HMM_End − HMM_Start + 1) ÷ HMM 模型长度
```

它衡量**命中区域覆盖模型本身的程度**，与蛋白质总长无关：

- 模型 100 aa、命中覆盖 41 aa → Coverage = 0.41，**即使这条蛋白有 800 aa 也一样**。
- 一条很短的蛋白只要能完整覆盖模型，Coverage 仍接近 1。

另有 `protein_coverage` = 命中覆盖的蛋白区间 ÷ 蛋白全长，衡量的是「这条蛋白有多少比例被这个家族的结构域占住」，两者**不要混用**。

### 三档分级规则

| 分级 | 判据 | 含义 |
|------|------|------|
| `high_confidence` | full E-value 达标 **且** HMM Coverage ≥ 阈值 | 完整命中，可直接当家族成员 |
| `partial_domain` | 显著命中，但 HMM Coverage < 阈值 | 只命中了模型的一部分（片段、结构域缺失、或假阳性） |
| `low_confidence` | HMMER 报告了但上面两条都不满足（例如 bit score 不够） | **保留不丢弃**，供人工复核 |

> 三档都会出现在结果表里，`low_confidence` 不会被删掉。想只保留高置信集，用下载的 `high_confidence.csv`。

---

## 7. 运行、进度与取消

- 点「开始分析」后**立刻返回**，后台 worker 独立跑；页面右上状态栏显示：任务号、当前阶段、进度百分比、已用时间。
- 右栏「运行日志」是实时日志（每 1 秒刷新一次），「运行报告」是完成后的阶段表与计数。
- 运行中可以**继续用页面其它功能**（包括切回 OG 模式跑别的分析），HMMER 任务不会被打断。
- 点「取消」是**进程级取消**：会真的杀掉正在跑的 `hmmsearch` / `mafft` 进程（含子进程树），不是只停进度条。取消后该任务不会再写任何结果，状态显示「已取消」。
- 关掉浏览器**不会**杀掉任务；重新打开页面后任务仍在后台跑完（但界面上的进度需要重新进入该任务查看）。

### 无命中不是失败

某个物种确实没有该家族成员时，任务状态仍然是「**已完成**」，结果表为空、计数为 0，摘要里明确写「无命中」。

**只有**这几种情况才显示「失败」：输入非法、工具非零退出、模型损坏、进程被杀、磁盘写不进去。

---

## 8. 结果怎么读

结果区自上而下：

1. **摘要卡**：任务号、模式、物种数、模型数、序列级命中数、domain 数、三档各自数量、耗时。无命中时这里写明「无命中」。
2. **下载区**：ZIP + 各分文件（见第 9 节）。
3. **HMM Coverage 分布** / **Bit Score 分布**：两张直方图，用来看这批命中是「整齐地贴在高分区」还是「一堆边缘值」。
4. **每物种候选数**表：每个「模型 × 物种」的 reported / high / partial / low / domain 数。
5. **序列级命中**表：一行 = 一条蛋白 × 一个模型，列含 物种、Protein_ID、HMM 模型、模型长度、蛋白长度、Full E-value、Bit Score、Domain 数、HMM Coverage、蛋白 Coverage、分级、描述。
   - 表头有**逐列筛选框**，支持正则（`search.regex`），可排序，每页 15 行。
   - **点任意一行**，下方展开「蛋白详情」。
6. **蛋白详情**：该蛋白的模型、分级、Full E-value、Bit Score、Coverage、蛋白长度，加上**逐 domain 明细**（Domain 序号、HMM 起止、蛋白起止、i-Evalue、Bit Score、两种 Coverage），最后是该蛋白的**完整序列**。
7. **Domain 命中详情**表：全部 domain 行，可筛选排序。
8. **方法学（METHODS.txt）**：参数、公式、分级规则、实际执行的命令、科学边界，全部逐项列在这里。**写论文的 Methods 直接抄这段**。

---

## 9. 下载内容

| 按钮 | 文件 | 内容 |
|------|------|------|
| 下载完整结果 ZIP | `<任务号>_hmmer_results.zip` | 下述全部 + `raw_hmmer/` 原始输出 |
| all_hits.csv | 全部序列级命中（含三档） | 22 列，最全 |
| high_confidence.csv | 只含 high-confidence | |
| partial_domain.csv | 只含 partial-domain | |
| low_confidence.csv | 只含 low-confidence | |
| family_summary.csv | 每「模型 × 物种」一行 | 计数、最小 E-value、最大 bit score |
| domain_hits.csv | 全部 domain 行 | 每条蛋白可多行 |
| identified_sequences.faa | 被报告蛋白的序列 | 直接拿去下游 |
| all_protein_sequences.faa | 全部输入蛋白序列 | 便于核对 |
| METHODS.txt | 方法学 | 参数 + 公式 + 命令 + 边界 |
| run_report.txt | 运行报告 | 阶段表、计数、警告、诊断路径 |
| 当前表格视图 CSV | `<任务号>_hits_view.csv` | 你筛选/排序后的那一屏，列名与界面一致 |
| MAFFT 比对（仅模式 B） | `reference.aln.faa` | 多序列比对结果 |
| Stockholm（仅模式 B） | `reference.sto` | 合法 Stockholm 1.0 |
| 构建的 HMM（仅模式 B） | `family.hmm` | hmmbuild 产物，HMMER3/f |

ZIP 内部只有一个顶层目录（任务号），结构：

```
<任务号>/
├── all_hits.csv  high_confidence.csv  partial_domain.csv  low_confidence.csv
├── family_summary.csv  domain_hits.csv
├── identified_sequences.faa  all_protein_sequences.faa
├── METHODS.txt  run_report.txt
├── models/family.hmm                     （模式 B）
└── raw_hmmer/
    ├── reference.aln.faa  reference.sto  （模式 B）
    ├── <模型>.hmm
    ├── s01_<物种>.domtblout / .tblout / .stdout / .stderr
    └── hmmstat_01.stdout
```

---

## 10. 文件都写在哪

| 内容 | 位置 |
|------|------|
| 结果（可长期保留） | `<项目目录>\.pv_work\<任务号>\results\` |
| 中间文件、原始输出、tool_log | `<项目目录>\.pv_work\<任务号>\work\` |
| 进程控制（状态、取消标记） | `%TEMP%\hmmer_jobs\<会话令牌>\<任务号>\` |

- 全部在本机，**不上传任何位置**。
- 结果目录不会被自动删除。要清理请手动删 `.pv_work\<任务号>`。
- 同一台机器上多个浏览器/多个用户同时使用时，控制目录按会话令牌隔离，互不干扰。

---

## 11. 输入文件要求

| 类型 | 要求 |
|------|------|
| HMM 模型 `.hmm` | HMMER3/f 文本模型；含 `NAME`、`LENG`、`//` 结束标记；二进制或 HMMER2 旧格式需先转换 |
| 参考家族 FASTA | `.fa/.faa/.fasta/.fas/.pep`；≥ 2 条序列；每条 ≥ 10 aa 更稳妥 |
| 蛋白质组 FASTA | 同上扩展名；以 `>` 开头；只允许标准氨基酸与 `*`/`-`；不能为空文件 |
| 物种名 | 不能为空、不能重名；可以中文；允许与文件名不同 |

以下情况会在「检查输入」阶段直接拒绝（不会白跑一遍）：非 FASTA 扩展名、空文件、无 `>` 头、含非法字符、损坏的 HMM、物种名重复。

同名上传文件（例如两个物种都叫 `proteome.faa`）**允许**，会用独立 ID 区分并给出警告。

---

## 12. 复现与引用

- `METHODS.txt` 里有完整参数与**实际执行的命令行**（含 `-E`、`--domE`、`--cpu`、`--domtblout` 等）。
- `raw_hmmer/*.domtblout` 是 HMMER 原始输出，任何人可以拿它重跑 `hmmsearch` 校验。
- 模式 B 保留 `reference.aln.faa` + `reference.sto` + `family.hmm`，模型本身可完全复现。
- 结果 CSV 里有 `raw_hmmer_output` 列，指回产生该行的原始文件。

引用建议：

```
HMMER: Eddy SR. Accelerated Profile HMM Searches. PLoS Comput Biol (2011).
MAFFT: Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7.
       Mol Biol Evol (2013).
PanVariome: <按你的项目主页填写>
```

第三方组件许可证见 `docs/PanVariome_Third_Party_Licenses.md`。

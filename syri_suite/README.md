# PanVariome · 结构变异 / 泛基因组

> **名称**：*Pan*（泛基因组）+ *Variome*（变异组，一个类群全部变异的总和）。
> 一个平台两件事——**结构变异分析**看「基因组之间哪里不一样」（SYRI 比对 → INS/DEL/INV/DUP/TRANS + 基因查询），
> **泛基因组分析**看「基因内容哪里不一样」（OrthoFinder OG 矩阵 → Core/Pan、拷贝数、关联）。
> 原名 **SYRI Suite**（2026-11-03 更名）：SYRI 只是第一层用到的第三方比对工具，
> 第二个页签与它无关，旧名压不住平台定位。目录名、环境变量、库文件名**仍沿用 `syri_*`**，未随更名变动。

两个页签，打开即用。**结构变异分析**页默认带一份本机示例数据，点一下就能浏览所有页；
要换成自己的数据，在上传卡片里选文件即可。

| 页签 | 功能 | 数据从哪来 |
|---|---|---|
| **结构变异分析** | 文件与扫描 / **数据总看板** / 类型统计 / 可视化 / **基因查询**（含 INS-DEL 轨道、结构对比、SV 矩阵）/ 结构变异明细 / 基因注释 | ① 本机示例（油菜 15 个基因组 + 预建索引库，一键载入，秒开）；② 上传 `.out`（+ 可选 GFF3），看板与基因查询需先「构建分析索引」 |
| **泛基因组分析** | ① 在线计算 / ② 数据 / ③ 泛基因组组成 / ④ Core-Pan 曲线 / ⑤ 拷贝数热图 / ⑥ 多状态关联 / ⑦ 双状态关联 / ⑧ 单 OG 检索 / 说明 | OrthoFinder 的 GeneCount + `trait.txt`（OG 矩阵由 GeneCount 派生，不再单独上传）；默认载入 `data/pangenome/` 示例，也可上传替换 |

> 「示例」与「上传」两条路的**页面与图表是同一份实现**（`R/gb_shared.R`），
> 差别只有数据从哪来。示例数据自带索引库，不用建索引；上传数据要先建一次临时索引。

> 原 `D:\syri\app` 与 `D:\syri\gene_browser` 已**冻结**，仅作参考。

## 一、启动

```bat
双击 start.bat
```

或：

```bat
cd /d D:\syri\syri_suite
Rscript run_app.R
```

默认 http://127.0.0.1:7800，自动开浏览器。

**界面支持中英切换**：导航栏右上角「中文 | EN」。默认中文；切换只影响界面文字，
**所有图（PNG / ggiraph SVG）里的文字一律保持英文**。选择记在 `localStorage`，
也可用 `?lang=en` 直达英文界面。详见 `www/i18n.js` 头部说明。

> **服务器版已下线（2026-10-30）**：`https://bpmdb.info/syri/` 永久下线，nginx 里
> `/syri`、`/syri/` 两条 location 已改成 `return 410`，`syri-suite.service` 已停用。
> 线上只保留 `https://bpmdb.info/PanVariome/`（另一套独立实现，英文界面；
> 2026-11-26 由 `/online/` 更名而来，旧地址 301 跳转）。
> 本目录继续作为**单机版**维护；`deploy/` 下的文件仅作历史参考，见 `deploy/README_web.md`。

**依赖**（都在本目录内，分发包共约 289 MB，zip 后约 86 MB）：
- `db/gene_browser.db`：SQLite 示例索引库（**约 268 MB**）。全量库有 3.8 GB，
  打包版按在线版同一口径裁过（5 类结构变异 + 长度 ≥ 10 bp → 902,841 条），
  裁剪脚本见 `scripts/build_demo_db.py`；全量库在本机留作对照，文件名 `gene_browser.full.db`
- `db/gene_browser.len_by_file.rds`：长度向量（0.12 MB，密度曲线秒开）
- `data/demo/Bna_ZS11.gff3.gz`：参考注释（11.6 MB 压缩，解压 120 MB，`fread` 直接读 gz）
- `R/`：去重后的共享模块
  - 解析与绘图：`syri_io / syri_gff / syri_plot`
  - 查询与出图：`gb_util / query / gb_plot`
  - 上传数据索引：`upload_index`（`gb_build_index()`，与命令行共用）
  - 示例数据：`demo_data`（`gb_demo_scan()` 从聚合表合成「扫描结果」、
    `gb_demo_positions()` 从 `sv` 表合成位置表供注释用、`gb_demo_files()` 读库内文件清单）
  - 两模式共用的页面：`gb_shared`（看板 / 基因查询）、`ui_kit`（卡片与下载按钮）
  - 泛基因组：`pg_utils`（读表 / 派生 OG 矩阵 / 分类 / 累积曲线 / 关联统计）、
    `pg_plots`（各类图）、`pg_module`（`pg_ui()` + `pg_server()`）
  - 同源推断：`og_local`（本机引擎，见「① 同源推断」一节）、`og_family`（参考家族检索，见「①-bis」）、`og_adapter`（结果转换）
- `bin/diamond.exe`：DIAMOND2（8 MB，GPL-3），本机同源推断用的比对程序，已随包分发；
  换平台时跑 `Rscript scripts/install_orthologr.R` 重新下
- R 包 orthologr：**唯一需要额外安装的 R 包**（CRAN 上没有），
  装法 `Rscript scripts/install_orthologr.R`（约 2 分钟，需要 Rtools）
- 上传自有数据时的默认浏览目录：`D:\syri\syri_out`（可用 `GB_DATA_DIR` 指别处）；
  **示例数据不依赖它**，示例数据自带的东西全在包内
- 泛基因组示例数据：`data/pangenome/`（`Orthogroups.GeneCount.tsv` / `trait.txt`），
  可用环境变量 `PG_DATA_DIR` 指向别处
- 样式：`www/pg.css`（只作用于泛基因组页签，挂在 `.pg-wrap` 之下，不影响其余页面）
- 语言：`www/i18n.en.js`（中文 → 英文词表，由 `D:/syri/_i18n/build_suite_i18n.py` 生成）、
  `www/i18n.js`（切换引擎）

## 二、结构变异分析

### 数据源 ① 示例数据（随包自带，一键载入）

页面顶部第一张卡就是「示例数据」：15 个基因组的 SYRI 结果，配预建索引库与参考注释。

**打包用的示例数据是裁剪过的**，口径与在线版完全一致（`scripts/build_demo_db.py`）：

| 表 | 保留规则 | 行数 |
|---|---|---|
| `sv` | `type IN (DEL, INS, DUP, INV, TRANS)` 且 `len >= 10` | 902,841（全量 32,471,912） |
| `sv_detail` | SR 类 + AL 比对块 + NOTAL（只剔 CPG/CPL/TDM） | 1,578,598（**全量保留**） |
| `gene/cds/utr5/utr3` | 全量 | 100,919 / 526,075 / 29,204 / 26,304 |

> **为什么两表的行数口径不同**：`sv` 是「变异记录」，被裁到 5 类之后 AL / NOTAL 就没行了，
> 所以看板的「AL 比对块 / NOTAL 区」KPI 显示 **0**（四个类别相加恰好等于记录数，账是平的）；
> `sv_detail` 是「比对块与未比对区」，本地版保留「基因结构跨基因组对比」就必须全留，
> 明细页与结构对比图读的是它。页面上的口径说明也写了这一点，免得看着像坏账。

- 点 **「载入示例数据（油菜 15 个基因组）」** → 约 1 s 出结果，下面所有页签立刻可用
  （其中约 0.5 s 是首次打开 268 MB 库）
- 载入时**不读任何 `.out`**（包里也没有）：`R/demo_data.R::gb_demo_scan()` 直接把索引库里的聚合表
  （`agg_sample*`）合成成与 `syri_scan_file()` **同构**的记录，`by_chr` 里
  `chr IS NULL` 的那些行按差值补回，实测与真扫描逐格、逐行一致（`tests/test_merged.R` 守着）
- 文件名 / 大小 / 修改时间从库里的 `demo_file` 表读（建库时从源机器扫一次存进去）
- 密度曲线走 `db/gene_browser.len_by_file.rds`（0.12 MB，与裁剪口径同步）
- 「结构变异明细」与「基因注释」改读索引库（`sv_detail` / `sv` 表），不再解析 `.out`；
  `sv_detail` 是全量保留的，所以**明细里的 AL 比对块与 NOTAL 都在，结构对比图照常能画**
- 示例自带索引 → 「分析索引」卡显示「无需构建」，「构建分析索引」按钮会拦住并提示；
  索引库以**只读**方式打开，不会改动
- 点 **「清除示例数据」** 回到空白状态

> **注意窗口尺度**：裁掉 96% 的小变异后，SV 密度只有全量的约 1/36，基因查询的
> 默认 ±2 kb 窗口经常一条都命中不了。所以载入示例数据时会**自动把侧翼窗口放宽到 20 kb**，
> 「清除示例数据」时恢复默认 2 kb。要回到全量口径，用本机的 `db/gene_browser.full.db`
> （`GB_DB_PATH` 指过去）并重建长度向量。

载入后可用：**数据总看板**（15 个样本的 SV 全貌）、**基因查询**、**类型统计**、
**可视化**、**结构变异明细**、**基因注释**。

基因查询里的「INS / DEL 真实比例轨道（IGV 风格）」按基因组坐标 1:1 画事件宽度：
DEL 是真实跨度的横条、INS 是插入刻度，长度直接标在图上（DEL 记 `-N bp`、INS 记 `+N bp`），
默认最小长度 50 bp（只看 SV 级事件），可调到 0 查看 1–2 bp 的小 indel。
同页的「基因结构跨基因组对比」把 ZS11 的外显子经各材料的比对块**线性投影**到对方坐标系，
画成「一行一个基因组 + 同源梯形」的基因模型对比图：灰带倾斜/收窄即长度变化，
灰虚线框 = 对方没有对应序列，琥珀虚线 = 易位到别的染色体，琥珀色带 = 倒位。
默认自动挑差异最大的 3 个材料，可多选或一键选「全部」，最多 16 个基因组同图（ZS11 + 15 个材料）。

> 为「彻底秒开」，建库时额外预计算了：`sv_detail` 表（SR/AL/NOTAL 完整列）与
> `gene_browser.len_by_file.rds`（每个样本的类型→长度向量）。密度曲线直接复用
> `syri_length_density_data()`；`tests/test_real.R` 守着「RDS 各类型向量数 == 库里 sv 表」。

### 数据源 ② 上传自有数据

1. **上传 .out 文件**（可多选）→ 自动解析，进入文件扫描 / 类型统计 / 可视化 / 明细
2. **上传 GFF3/GTF**（可选；**基因注释**与**基因查询**需要它）
3. 点 **「构建分析索引」** → 在本会话的临时目录里建一个与 `db/gene_browser.db`
   **同构**的库（`R/upload_index.R::gb_build_index()`，命令行用的是同一个函数）
4. 之后「数据总看板」「基因查询」与示例数据完全一致：KPI、类型构成、染色体热图、
   长度分布、共享 SV、基因窗口计数、INS/DEL 真实比例轨道、基因结构跨基因组对比、
   SV 存在/缺失矩阵、窗口明细，导出的 SVG/CSV 也一样

> 上传会**替换掉当前的示例数据**（`demo_on()` 置回 FALSE，旧索引自动作废）。

> **索引的代价**：每个 `.out` 约 10–15 s、占磁盘 60–110 MB（实测 3.19 M 行 / 284 MB →
> 14 s / 107 MB，其中 2.31 M 条 SNP 已被排除）。
> 索引只存在于本次会话（服务关闭即删除）；**重新上传文件会让旧索引自动作废**，需要重建。
> 没有索引时，扫描 / 类型统计 / 可视化 / 明细 / 基因注释照常可用，只有看板与基因查询会给出提示。
>
> GFF3 只在「基因注释 / 基因查询」时必需；扫描、统计、可视化不需要。
> 上传模式的结构对比图里，参考行标签取你上传的 GFF 文件名（示例数据是 `ZS11`）。

## 三、统一侧栏

> 只管「结构变异分析」。"泛基因组分析"页签不使用这条侧栏，切换过去时会自动收起
> （`body.pg-mode`，见 `www/pg.css` 与 `ui.R` 里的 `GB_HEAD`）。

- **① 变异类型**：勾选类型（全部/结构变异/默认5类/清空），同时决定看板、基因查询与可视化
- **② 长度过滤**：上下限（不过滤/≥50/≥1kb/≥10kb）
- **③ 绘图选项**：柱状图模式、密度曲线带宽等

> 看板类型/长度改完后点「应用过滤到看板」重算；类型统计、可视化与基因查询即时生效。

## 三之二、泛基因组分析

由 `D:\TYS\PEP-UGT\OrthoFinder\PanGenomeShiny` 整体并入，内部再分 8 个子页：

| 子页 | 内容 | 数据 |
|---|---|---|
| ① 同源推断 | 上传各物种目标基因家族的蛋白 FASTA，在本机用 orthologr + DIAMOND2 推断同源群，结果自动转成 ② 页需要的表并载入 | 用户上传 FASTA |
| ② 数据 | 上传 / 一键载入示例，预览 GeneCount 与性状表，检查基因组名是否对齐 | GeneCount、`trait.txt` |
| ③ 泛基因组组成 | 环形图 + occupancy 分布 + 各基因组五类堆叠；Core/Soft-core/Shell/Cloud/Private 阈值可调 | GeneCount / 派生 OG 矩阵 |
| ④ Core-Pan 曲线 | 置换 N 次估计均值与 95% 区间（区间带 / 误差棒可切） | 同上 |
| ⑤ 拷贝数热图 | 基因组 × OG 热图，顶部类别条 + 右侧五类计数柱，行逐行对齐 | 同上 |
| ⑥ 多状态 OG 关联 | ≥3 种拷贝数状态 → Spearman，火山图按性状分面 | 派生 OG 矩阵 + 性状表 |
| ⑦ 双状态 OG 关联 | 仅 2 种状态 → Welch t 检验，按性状做 BH-FDR，出显著 OG 箱线图矩阵 | 同上 |
| ⑧ 单 OG 检索 | 任选 OG × 性状，即时出图并给 P 值与方法 | 同上 |
| 说明 | 分类口径、累积曲线、两种关联检验的定义与数据格式 | — |

**OG 拷贝数矩阵不再是单独一张表**：它由 GeneCount 按性状表里的基因组名**派生**——
列 = 两张表共有的基因组，行 = 在这批基因组里至少有一个拷贝的 OG（全 0 行剔除，
否则会被计进 Shell）。GeneCount 里有、性状表里没有的基因组只参与 ③–⑤，
不参与 ⑥–⑦。派生逻辑在 `R/pg_utils.R::derive_og_matrix()`，② 页的
「当前数据」会写明保留了几个基因组、剔掉几个 OG。

- 统计口径与原分析脚本（`an.R` / `fig123.R`）一致；每个图下方都有宽/高/dpi 与 PNG/PDF 导出。
- **导出尺寸与屏显联动**（2026-11-04）：改宽度/高度后预览按同一长宽比重画，输入框右侧实时显示
  英寸与像素（例如 `12.0 × 7.0 in · 3,600 × 2,100 px @ 300 dpi`），不必先下载再判断尺寸是否合适。
- 计算与绘图在 `R/pg_utils.R` / `R/pg_plots.R`，界面与服务端在 `R/pg_module.R`；
  所有 input/output ID 与独立版逐字一致，因此两边行为等价。
- 热图用纯 ggplot2 + patchwork 拼图实现（不依赖 ComplexHeatmap 的 `grid.grabExpr`），
  屏显与导出尺寸一致。

### ① 同源推断（本机 orthologr，原「在线计算」）

**本地版默认在本机算，不再依赖远端 OrthoFinder 服务。** 引擎用 R 包
[orthologr](https://github.com/drostlab/orthologr) + DIAMOND2：
逐物种对做双向最佳命中（RBH），再用连通分量把互为最佳命中的基因连成同源群，
最后写出与 OrthoFinder **同构**的结果目录，交给 `R/og_adapter.R` 原样转换。
数据不出本机。

想改回远端：环境变量 `OG_ENGINE=remote`（默认 `auto`：本机可用就用本机）。

| 文件 | 职责 |
|---|---|
| `R/og_validate.R` | 上传前校验：header 粘连、字符集、重复 ID、物种名、规模上限 |
| `R/og_task.R` | 远端 HTTP 客户端（仅 `OG_ENGINE=remote` 时用）：创建 / 上传 / 提交 / 轮询 / 下载 / 取消 |
| `R/og_local.R` | 本机引擎：DIAMOND 定位、逐对 RBH、连通分量、写 OrthoFinder 同构目录、后台进程收发 |
| `scripts/og_local_worker.R` | 后台计算进程（独立 Rscript，不占 Shiny 事件循环） |
| `R/og_adapter.R` | OrthoFinder 输出 → GeneCount + 性状表空模板，含逐格交叉校验 |
| `R/og_module.R` | ① 页 UI 与 server，算完写 `rv$gc` 后派生 `rv$og` 并 `bump_version()` |

**装引擎（一条命令）**：

```bat
Rscript scripts/install_orthologr.R
```

它会装 orthologr 及缺失依赖、下载 DIAMOND2 到 `bin/`（约 8 MB，随包分发时已自带）。
脚本里绕开了本机上的三个坑，注释都写在文件开头：RLang 与 R 4.6.0 的组合会让 R
在**退出时** segfault（见下）、`github.com` 直连不通（走 codeload / API）、
Bioconductor 依赖要连装三个包。

> 已知环境问题：这台机器是 R 4.6.0，而 rlang（1.2.0 / 1.3.0 二进制与源码重建都试过）
> 加载后必然让 R 进程在退出时 segfault（exit 139）。shiny → lifecycle → rlang，
> 所以连应用本身退出时也会 139。运行期间一切正常，只是退出码非 0；
> 真正干净的做法是把 R 升到 4.6.1。orthologr 装包前已去掉 `importFrom(rlang,.data)`
> （只有 `retrieve_core_orthologs()` 用，我们不用），后台计算进程因此不受牵连。

与远程 OrthoFinder 的结果差异（页面上也照实写了）：

- OrthoFinder 用 MCL 聚类全对全相似度图；本机是**成对 RBH + 连通分量**。
  RBH 只保留互为最佳命中，所以同源群更小更碎、未分配基因更多，但直系同源判定更保守。
- 交叉校验的意义变了：本机 GeneCount 由同一份成员表写出，这道校验验证的是
  「落盘 → 解析」一致，而不是两套独立统计互验。

几个要点：

- **客户端与服务端都不做统计**（远端路径）。远端只跑 OrthoFinder 并回传原始文件，
  转换在本地完成，这样版本不会漂移，转换失败也能本地重转。
- **后台进程是独立 Rscript**。DIAMOND 是分钟级到小时级的活，跑在 Shiny 事件循环里
  会把界面整个卡死；主进程只轮询 `job_dir/status.json`。
- **每个任务有专属临时目录**。orthologr 内部固定写 `file.path(tempdir(), "_blast_db")`，
  两个任务同时跑会互相覆盖，所以提交任务时会先把 `TMPDIR` 指到 `job_dir/tmp`。
- **库路径要显式传给后台进程**。worker 是裸 `Rscript` 起的，不像 `run_app.R` 有
  `LOCALAPPDATA` 兜底：应用若从精简环境启动（Git Bash 里 `LOCALAPPDATA` 为空就是），
  子进程 `.libPaths()` 只剩系统库，`jsonlite` 看不见，读 `task.json` 直接失败。
  现在 `og_local_submit()` 用 `R_LIBS` 把主进程的库路径传下去，worker 自身也按
  `LOCALAPPDATA` → `USERPROFILE` 再兜一层，并且**读不到任务时自己写
  `status.json=failed`**，不再让界面永远停在「排队」。
- **全部物种对失败必须报错**。以前会「成功」产出一份 0 个同源群的空表（DIAMOND
  写不了临时目录时就是这样），用户拿到空表还以为真的没有同源；现在
  `og_local_rbh()` 在所有对都失败时直接返回错误，只失败一部分则在日志和转换报告里
  逐对列出。主进程也会从 `worker.log` 认出猝死的 worker，不会一直转圈。
- **「载入分析页」只认 GeneCount**。转换目录里早已不产 `og.txt`，所以这里必须用
  `derive_og_matrix(gc)` 派生矩阵；若还去读 `og.txt`，`fread` 会直接抛错，
  前端停在 `recalculating`（`.recalculating { opacity: .3 }`），整页发灰。
  `test_og_adapter.R` 里有静态断言盯着这一行，别改回去。
- **GeneCount 由 `Orthogroups.tsv` 计数生成，不用 HOG 文件**。实测同一份运行里
  `OG0000000` 有 732 个成员，而 `N1.HOG0000000` 只有 3 个——HOG 是层级拆分的，
  用它计数会让 GeneCount 系统性偏小。HOG 只作为旁路信息记录。
- **交叉校验是硬阻断**：自算计数与 OrthoFinder 自带的 GeneCount 逐格比对，
  不一致就拒绝转换并列出差异（`block_on_mismatch = FALSE` 可降级为警告）。
- **未分配基因不静默丢弃**：数量写进转换报告，文件原样保留。
- **性状表只能给空模板**。OrthoFinder 不产出表型数据，拿示例数据硬套等于伪造。
- **转换结果只有两张表**（GeneCount + 空性状模板）。历史上还会额外写一个 `og.txt`，
  现在不写了：载入后 `derive_og_matrix()` 立刻能算出同样的矩阵，多一个文件只会有
  两份数据对不上的风险。`load_og_matrix()` 保留，仅用于读早先留下的 `og.txt`。
- 配置文件：`config/orthofinder.json`（模板见 `config/orthofinder.example.json`），
  也可用环境变量 `OG_API_BASE` / `OG_API_TOKEN` 覆盖。

> 输入是单个基因家族时，OG 表示家族内部的同源亚群，不是全基因组直系同源群。
> ③ / ④ 页的措辞按此理解；⑤ 拷贝数热图不受影响，正是这个场景最有价值的一页。

### ①-bis 参考基因家族检索（R×N，2026-11-05 新增）

同一页把「分析模式」切到**参考基因家族检索**，回答的是另一个问题：
给一个已知基因家族的蛋白 FASTA，找出每个输入基因组里属于该家族的同源基因。
它不是全对全聚类，也不是 `og_local_rbh()` 的变体——比对拓扑和结果形状都不同，
所以单独走 `R/og_family.R`。

| | 全对全（默认） | 参考基因家族检索 |
|---|---|---|
| 输入 | N（≥2）个对等物种蛋白 FASTA | 1 个参考家族蛋白 FASTA + N（≥1）个基因组蛋白 FASTA |
| 比对 | N×(N−1)/2 对双向 RBH | 每个基因组 2 次 `DIAMOND_BH`（正向 R→G、反向候选→R），共 2N 次 |
| 判定 | 互为最佳命中 → 连通分量 → OG | `strict` / `family` / `forward_only` 三级标签 |
| 主产物 | GeneCount + 空性状模板 → 载入 ② 页 | 命中清单 + 证据 + 拷贝数矩阵 + 命中序列 |
| 下游 | ③–⑧ 页泛基因组分析 | **只给下载，不接 ③–⑧ 页** |

**只收预测蛋白 FASTA**。核酸文件会在提交前被拦下（blastp 喂核酸会静默给出空结果）。
参考家族可含多个旁系同源成员；此时标准 RBH（`r' == r`）会因「最佳命中落在另一成员」
而漏检，所以**默认用家族级口径**（`strict + family`），同时保留 `strict` 列供保守判定。
可在「判定口径」里切到「仅标准 RBH（strict）」；identity 与 query HSP coverage 阈值可调，
过滤发生在「先取最佳命中」之后，不回溯次佳命中。

**基因组文件直接给整个基因组的预测蛋白 FASTA**，常见每文件 5–15 万条、几十 MB 都正常：
本模式**不限制单文件序列数、总序列数与文件大小**，也不套用全对全口径的耗时外推
（2N 次 blastp 的耗时主要取决于基因组数）。校验层用 `R/og_validate.R` 的
`.OG_FAMILY_LIMITS`（三项规模上限为 `Inf`、`min_species = 1`）；全对全模式仍保留
`5000 / 30000 / 64 MB` 上限。header 粘连、重复 ID、字符集、物种名、物种数上限等
保护在两种模式下都保留 —— 序列数上限只作用于「全对全」。

跑完在右侧「家族检索结果」页签给三张表（每基因组汇总 / 逐命中证据 / 拷贝数矩阵）、
METHODS.txt 全文和 7 个下载按钮：

| 文件 | 内容 |
|---|---|
| `hits.tsv` | 逐命中证据：基因 ID、参考蛋白、最佳反向命中、三级标签、identity / e-value / bit score / qcov |
| `summary.tsv` | 每基因组一行的正反向命中数、命中数、耗时与错误 |
| `matrix.tsv` | 基因组 × 参考蛋白 的命中数矩阵 |
| `forward_only.tsv` | 只有正向命中、供人工复核的条目 |
| `hits_all.faa` / `hits/<genome>.faa` | 命中基因的蛋白序列 |
| `METHODS.txt` | 可直接用于论文 Methods 的方法学描述（含版本、参数、判定口径、局限） |
| `run_report.json` | 运行参数与逐基因组统计 |

后台仍是那个独立 Rscript worker：`og_local_submit()` 多带 `mode/ref_path/params`，
worker 按 `task$mode` 分派到 `og_family_compute()`，结果写在 `Results_family/`
（与全对全的 `Results_local/` 分开，互不覆盖）。不影响全对全模式的任何行为。

> **建库目录**：DIAMOND 的 `.dmnd` 由 orthologr 写进 `tempdir()/_blast_db`。
> 本机安全策略禁止在系统 `%TEMP%` 下创建这类二进制文件（2026-11-06 实机：C 盘
> Temp 下任何目录都报 `Permission denied`，D 盘正常），而真实任务的 `job_dir`
> 正落在系统 Temp 下。`og_local_submit()` 因此用 `.og_tmp_root()` 的迷你库探针
> 挑一个 DIAMOND 真能写 `.dmnd` 的目录，再把 `TMPDIR/TMP/TEMP` 指过去；
> 可用 `OG_WORK_ROOT` 环境变量覆盖。worker 另有专属 `job_dir/wd` 与同会话
> 防重复提交作防御性保护。详见 `docs/gene_family_rbh_plan.md` 第 15 节。

> **语言切换的例外**：METHODS.txt 全文、运行日志、转换报告都用 `verbatimTextOutput`
> 渲染成 `<pre>`，而翻译引擎的 `SKIP_TAG` 里 `PRE: 1` —— 这三块在英文界面下保持中文。
> 这是有意的：METHODS.txt 是下载给用户写论文的纯文本产物，日志是排查用原始输出；
> 界面上的其余文案（模式切换、校验提示、表头、下载说明）全部由 `www/i18n.en.js` 翻译。
> `_pvtest/i18n_gap.py` 会把源码里的中文串按「必须覆盖 / 已豁免」分类，别为了把统计刷成 0
> 去给 `<pre>` 内容硬塞词条。

实现与决策依据见 `docs/gene_family_rbh_plan.md`；纯函数与写盘回归见 `tests/test_og_family.R`。

## 四、数据与索引

- 全量数据：`D:\syri\syri_out` 下 15 个 `.out`（同一参考 ZS11，19 条染色体）+ `Bna_ZS11.gff3`
  —— 只在开发机上保留，**不进分发包**
- 全量索引库 `db/gene_browser.full.db`（3.8 GB）由 `scripts/index_build.R` 一次性构建
  （约 7 分钟）。数据变了需要重跑：`Rscript scripts/index_build.R`
- **打包用的示例库** `db/gene_browser.db`（268 MB）由全量库裁剪而来：

```bat
python scripts/build_demo_db.py db/gene_browser.full.db db/gene_browser.db
Rscript scripts/build_demo_len_rds.R db/gene_browser.db
```

  裁剪口径与在线版 `syri_online/scripts/build_online_db.py` 完全一致
  （`sv` 只留 5 类结构变异且 `len >= 10`），差别只有一处：**`sv_detail` 整表保留**，
  因为本地版保留了「基因结构跨基因组对比」，它要读 AL 比对块与 NOTAL
  （在线版把 AL 剔了，所以那边这张卡下线）。
  聚合表（`agg_sample*` / `sv_shared` / `sharing_hist`）与 `meta` 全部重算，
  并把原始 `.out` 的文件名 / 大小 / 时间记进 `demo_file` 表 —— 目标机器没有 `.out` 也能正确显示。
- 打包分发：`python scripts/pack_release.py`（白名单打包，产物 `dist/syri_suite_<日期>.zip`，约 83 MB）。
  脚本会拒绝 GB 级文件进包，并检查四件事：禁用文件、必需文件、zip 内路径分隔符、
  `config/` 里没有真实 token。`--check` 只体检不打包。
- **包里没有访问统计与备案号**：页脚的访客地球图 / 访问计数 / ICP 备案号由 `GB_ONLINE`
  控制，默认 0（离线），所以本地版页面底部不放这些东西——本地没有 `/stats/map.js` 服务，
  地球图只会空着，而备案号对应的是已备案域名，挂在 127.0.0.1 上没有意义。
  在线部署在 `deploy/syri-suite.service` 里写了 `Environment=GB_ONLINE=1`，整块照旧显示。
- 共享 SV 定义：`染色体 + StartA + EndA + 长度 + 类型` 一致视为同一条，统计出现样本数

### SNP 不纳入分析范围（`GB_DROP_SNP`，默认开启）

SNP 是单碱基置换，长度恒为 1 bp，在 `.out` 里一条一行。本库 15 个样本共 77,374,742 条记录，
其中 **ShV 短变异 75,796,144 条，而 SNP 就有 44,902,830 条**（58%）——它们在区间查询、
共享 SV、基因窗口、外显子投影里全都用不上，却撑出了 9.6 GB 的库文件。所以默认排除：

| | 旧口径 | 现口径 |
|---|---|---|
| `sv` 表行数 | 77,374,742 | 32,471,912 |
| ShV | 75,796,144 | 30,893,314（INS/DEL/CPG/CPL/TDM） |
| SR / AL / NOTAL | 470,637 / 784,207 / 323,754 | **逐字不变** |
| 库文件 | 9187 MB | **3828 MB（−58%）** |
| 上传单文件索引（284 MB 的 `.out`） | 172 MB / 22 s | **107 MB / 14 s** |

排除的是「行」不是「信息」：每个样本的 SNP 条数仍记在 `agg_sample.n_SNP` 与 `meta.n_snp`，
看板顶部会写「已排除 SNP N 条」，文件扫描页另有一个「SNP 已排除」计数块与每文件的 SNP 列。
因此全站（扫描 / 类型统计 / 可视化 / 看板 / 基因查询 / 明细）都是同一口径，不会出现两处数字对不上。

需要回到旧口径核对历史数据时：`GB_DROP_SNP=0 Rscript scripts/index_build.R`。

## 五、配置（环境变量）

| 变量 | 默认 | 说明 |
|---|---|---|
| `GB_PORT` | 7800 | 端口 |
| `GB_HOST` | 127.0.0.1 | 监听地址；上服务器改 `0.0.0.0` |
| `GB_DB_PATH` | db/gene_browser.db | 索引库路径 |
| `GB_DROP_SNP` | true | 是否把 SNP 排除在分析范围外；=0 回到旧口径 |
| `GB_NO_BROWSER` | 空 | =1 不自动开浏览器 |
| `GB_ONLINE` | 0 | =1 才渲染页脚的访客地球图 / 访问计数 / ICP 备案号；离线打包版保持 0（`deploy/syri-suite.service` 里已打开） |

## 六、测试

```bat
Rscript tests/test_merged.R       # 端到端冒烟：示例数据一键载入 + 上传→建索引→同款看板/查询
Rscript tests/test_index.R        # 索引正确性
Rscript tests/test_query.R        # 查询层（过滤/共享/标注）
Rscript tests/test_real.R         # 真实示例库冒烟（含裁剪账目、RDS 与库逐类型对账）
Rscript tests/test_pg.R           # 泛基因组 8 页统计口径（派生矩阵黄金值 + 在线结果）
Rscript tests/test_og_validate.R  # FASTA 校验（含 header 粘连）
Rscript tests/test_og_adapter.R   # OrthoFinder 结果 → GeneCount + 性状模板（含交叉校验、不再产 og.txt）
Rscript tests/test_og_task.R      # 远端计算端到端（需要网络与 token，连不上会标 SKIP）
Rscript tests/test_i18n.R         # 中英切换：界面接线 + 词典结构 + 引擎规则
Rscript tests/test_og_local.R     # 本机同源推断引擎（纯函数必过；端到端段没装 orthologr 会 SKIP）
Rscript tests/test_og_family.R    # 参考家族 RBH：校验 / 分类 / 写盘 / task.json / 源码断言
```

当前基线：44 / 16 / 63 / 31 / 68 / 67 / 78 / 36 / 61 / 64 / 101，共 **629** 项
（参考家族检索 `test_og_family.R` +101、中英切换 `test_i18n.R` +5、D4 接线断言 +4；
2026-11-06 为「family 模式不限制序列数/文件大小」补 `test_og_validate.R` +13、
`test_og_family.R` +5，从 597 升到 615；同日「并发 `.dmnd` 冲突」修复补 6 条断言到 621，
最终定位真实根因为「DIAMOND 无法在系统 Temp 下建库」，`.og_tmp_root()` 探针修复再补
8 条断言到 629）。

`test_og_task.R` 需要能连到计算服务；没配置或不可达时整段标 SKIP 而不是 FAIL：

```bat
set OG_API_BASE=http://<服务器>/ortho
set OG_API_TOKEN=<token>
Rscript tests/test_og_task.R
```

界面语言的**实际渲染效果**不在 R 测试里（语言切换是浏览器端的事），另有三个无头浏览器脚本
（需要先起 app，默认 7812 端口）：

```bat
python D:/syri/_i18n/check_en.py       # 切到 EN 后还剩多少中文（期望：只剩语言按钮自身的「Language / 语言」）
python D:/syri/_i18n/check_roundtrip.py # 中→英→中 逐字还原、二次切 EN 幂等、?lang=en 直达
python D:/syri/_i18n/check_layout.py   # 逐页比对中英横向溢出（期望：英文不新增溢出）
python D:/syri/_i18n/chk_footer_live.py # 页脚（访客地球图 / 访问计数 / ICP）只在在线版出现
```

改完界面文案后，词典要重新生成（词表来源：`t1..t4.json` 反查 + 按代码行结构对齐 +
`build_suite_i18n.py` 里的手工条目）：

```bat
python D:/syri/_i18n/build_suite_i18n.py    # -> www/i18n.en.js（当前词表 735 条 + 模板 99 条）
```

## 七、整合要点（技术备忘）

- 模块去重：`syri_io/syri_gff/syri_plot` 两项目原本各有一份，整合后只保留一份
- 反应式命名冲突已解决：`sv_types`/`len_min`/`len_max`（统一为共享过滤）、
  `gene_note`/`tbl_gene_detail`（原「指定基因集」相关输出改名为 `geneset_*`）
- 两套数据访问并存：看板/查询走 SQLite（毫秒级），上传数据实时解析 `.out`（按需）
- **两个数据源共用一份页面实现**：`R/gb_shared.R` 里的 `gb_dashboard_ui/_server`、
  `gb_gene_query_ui/_server` 用一个前缀参数生成控件 id（`p=""` / `p="b_"`），
  查询层只认一个连接。「示例数据」走的就是原来「已有油菜数据」那一套，
  只是数据记录改由 `gb_demo_scan()` 从索引库聚合表合成，不再重扫 6.6 GB `.out`
  （15 个样本从 ~33 s 降到 0.2 s，`by_type`/`by_class`/`len_summary` 与真扫描逐格相同）
- **上传数据的索引**：`gb_build_index()`（`R/upload_index.R`）是唯一的建库实现，
  命令行 `scripts/index_build.R` 与 App 的「构建分析索引」都调它 —— 表结构、索引、
  共享 SV 口径只有一处，两个模式算出来的数字才不会打架（已交叉核对：同一批 `.out`
  在临时库与 `gene_browser.db` 里的看板数字逐字相同）
- UI 小组件（`.plot_card`/`.tbl_card`/`.card_head`）从 `ui.R` 移到 `R/ui_kit.R`：
  Shiny 把 `ui.R` 的产物放进 global 的**子环境**，`R/` 下的函数在 globalenv 查找，
  留在 `ui.R` 会报 `could not find function ".plot_card"`
- **性能坑（已修）**：「勾选全部类型」必须等于「不过滤」。否则默认全选会误触发 7700 万行的
  全表扫描，看板首屏从 <1 s 变成 60 s+。`gb_filter_active()` 里用 `setequal(types, SYRI_TYPE_DISPLAY_ORDER)`
  判定「全集 = 不过滤」，有回归测试守着
- **图内文字统一英文 + Arial**，界面可中英切换 —— 这两条是配套的：图由服务端画好，
  语言切换只动 DOM，因此切到 EN 时图本来就是英文，切回中文图也不用重画
- **翻译引擎的「不碰」清单**：`<svg>` / `<canvas>` / `<script>` / `<style>` / `<textarea>` /
  `<pre>` / `<code>`、带 `.no-i18n` 或 `data-i18n-keep` 的元素（语言按钮自己就是）
- **不要给中文文案加手写英文**：界面文字一律写中文，英文由 `www/i18n.en.js` 提供；
  新增文案后跑一次 `build_suite_i18n.py`，再补 `check_en.py` 看有没有漏
- **在线计算对现有页面的侵入只有两处**：`R/pg_module.R` 里一行 `og_ui()`、
  末尾一行 `og_server(...)`。统计与绘图（`pg_utils.R` / `pg_plots.R`）**一行未改**，
  `tests/test_pg.R` 用黄金值守着这个承诺（60 项）

## 八、视觉规范（改样式前先看这里）

样式分三处，**改一处就够，别在别处硬写颜色**：

| 位置 | 管什么 |
|---|---|
| `ui.R` 的 `GB_CSS` | 全站视觉层（导航、侧栏、卡片、KPI、表格、表单、空状态） |
| `www/pg.css` | 只作用于`泛基因组分析`页签，挂在 `.pg-wrap` 之下 |
| `R/syri_plot.R::.syri_theme()` | 结构变异侧所有 ggplot 的统一主题 |
| `R/pg_plots.R::theme_pub()` | 泛基因组侧所有 ggplot 的统一主题 |

设计约定：

- **颜色只做标识，不做背景**：主色 `#2471A3` 只出现在左侧色条、图标、选中态上；
  页面底色 `#F1F5FA`，内容一律白卡。KPI 用 `value_box(theme=)` 只是给色条和图标选色，
  背景由 `GB_CSS` 统一压成白色（原生 `bg-primary` 的整块彩底已覆盖掉）
- **令牌**：`--syri-accent / --syri-ink / --syri-muted / --syri-line / --syri-tint`
  定义在 `:root`，新写的规则请复用，不要再出现裸十六进制色
- **提示条**：`.syri-note` + `.syri-note-info|warn|ok|err`，正文里不要再用裸 `text-muted` 段落
- **空状态**：`shiny::validate(need(...))` 的消息由 `GB_CSS` 居中美化；
  ggplot 空图走 `.syri_empty()` / `empty_plot()`（对称坐标系，文字才居中）
- **深色防御**：`GB_HEAD`（meta + JS）与 `GB_CSS` 末尾的 `[data-bs-theme="dark"]` 双保险，
  本设计系统只支持浅色，不需要另做深色主题

改完的验证方式（不要只靠肉眼看代码）：

```bat
cd .tmp_img\shot
node shot.js http://127.0.0.1:7800/ out.png existing "数据总看板" 1600 1400
```

`shot.js` 用 puppeteer-core 驱动本机 Chrome，会等 KPI 数字与图表真正渲染后再截图
（直接用 `chrome --screenshot` 常常抓到 Shiny 还没推数据回去的空页面）。


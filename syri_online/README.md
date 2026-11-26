# PanVariome · 在线版（已有油菜数据 + 泛基因组分析）

> **名称**：*Pan*（泛基因组）+ *Variome*（变异组）。原名 **SYRI Suite**（2026-11-03 更名），
> 本地版 `D:\syri\syri_suite` 同步改为此名。目录名、环境变量、库文件名仍沿用 `syri_*`。
>
> **本目录是在线版**，部署于公网，供浏览器直接访问。
> 本地版在 `D:\syri\syri_suite`（保留「上传自有数据」模式）。
> 两版目录**互不引用**；公共逻辑（`pg_*` / `og_*` / `gb_*`）改动需同步。
>
> **界面语言：英文**（2026-10-31 全量翻译）。所有面向用户的文案（页签、卡片标题、
> 图内标题与图例、表头、提示与报错、下载按钮、方法说明）都已改成英文；
> R 代码里的中文只保留在**注释**中，方便阅读维护。唯一例外是页脚的
> 备案号 `蜀ICP备2025156243号-1`——那是法定编号，必须原样显示。
> 页脚访客统计那句由 `/stats/map.js` 渲染，靠挂载容器的 `data-lang="en"` 切英文，
> 根站（Django 中文页）不带该属性，所以那边仍是中文。

| 页签 | 功能 | 数据来源 |
|---|---|---|
| 已有油菜数据 | 数据总看板 / 类型统计（含堆叠图与长度密度曲线）/ **基因查询**（含 INS-DEL 轨道、SV 矩阵；结构对比需本地版）/ 结构变异明细（仅 SR） | 裁剪版 SQLite 索引库（15 样本 + ZS11） |
| 泛基因组分析 | **① 在线计算** / 泛基因组组成 / Core-Pan 曲线 / 拷贝数热图 / **OG × 性状关联** / 单 OG 检索 | GeneCount / `trait.txt`（OG 矩阵由 GeneCount 派生）；默认载入 `data/pangenome/` 示例；① 页走远程 OrthoFinder 服务 |

**不含**：本地版的「上传自有数据」模式（无上传入口、无 `R/upload_index.R`、
无 `shinyFiles` 依赖）。

## ⚠️ 数据口径（必须在页面上向用户交代）

在线版的索引库是**裁剪版**，不是全量：

```
保留 type IN (DUP, INS, DEL, INV, TRANS) 且 len >= 10
```

| 表 | 行数 |
|---|---|
| `sv` | 902 841 |
| `sv_detail` | 74 430 |
| `sv_shared` | 135 391 |
| `gene` / `cds` / `utr5` / `utr3` | 682 502（全量） |

被剔除的记录数记在 `meta.n_dropped_sv`（约 31 569 071）。剔除的主要是
1–9 bp 的微 indel（占全库 92%），它们在现有图表里本来就被
`GB_INSDEL_LEN_MIN`（50 bp）过滤掉了，因此**不影响任何图表效果**。

库体约 100 MB（原库 3.74 GB）。重建脚本：`scripts/build_online_db.py`。

> 原 `D:\syri\app` 与 `D:\syri\gene_browser` 已**冻结**，仅作参考。

### 界面口径必须与库一致（阶段 3 的裁剪）

库裁了，界面上的控件也得跟着收 —— 否则用户勾了一个库里没有的选项、看到一片空白，
会以为页面坏了。三处一起改：

| 位置 | 处理 |
|---|---|
| 侧栏「变异类型」 | 只列本版收录的五类（`GB_KEEP_TYPES`，见 `R/gb_util.R`），不再列 20 类 |
| 明细页「包含大类」 | 勾选框**删除**：只剩 SR 一个选项的勾选框等于没有控件，口径写成一行说明 |
| 看板顶部 | 按 `meta$edition` 显示「源库多少条 / 保留多少条 / 剔除多少条」，并注明「不是丢数据」 |

> 「全部类型」= 本版五类（`GB_ALL_TYPES`），`gb_filter_active()` 据此判定「未过滤」，
> 默认视图仍然走预聚合表（否则会白扫一遍 `sv` 表，首屏从毫秒变几秒）。

## 一、启动

```bat
cd /d D:\syri\syri_online
Rscript run_app.R
```

默认 http://127.0.0.1:7800，自动开浏览器。环境变量 `GB_PORT` 可改端口。

**依赖**（都在本目录内）：
- `db/gene_browser.db`：裁剪版 SQLite 索引库（约 100 MB）
- `db/gene_browser.len_by_file.rds`：长度向量缓存，**必须与 db 同步重建**
- `R/`：共享模块
  - 解析与绘图：`syri_io / syri_gff / syri_plot`
  - 查询与出图：`gb_util / query / gb_plot`
  - 共用页面：`gb_shared`（看板 / 基因查询）、`ui_kit`（卡片与下载按钮）
  - 泛基因组：`pg_utils`（读表 / 分类 / 累积曲线 / 关联统计）、`pg_plots`（各类图）、
    `pg_module`（`pg_ui()` + `pg_server()`）
  - OrthoFinder 在线计算：`og_validate` / `og_adapter` / `og_task` / `og_module`
- 泛基因组示例数据：`data/pangenome/`（`Orthogroups.GeneCount.tsv` 204 OG × 16 基因组 /
  `trait.txt` 9 性状 × 7 基因组，共约 10 KB；`og.txt` 已不再使用），
  可用环境变量 `PG_DATA_DIR` 指向别处
- 样式：`www/pg.css`（只作用于泛基因组页签，挂在 `.pg-wrap` 之下，不影响其余页面）

## 二、入口与页面

> 本版只有「已有油菜数据」一个数据入口（另有一个独立的「泛基因组分析」顶级页签）。
> 上传自有 `.out` 的「模式②」属于本地版，本版已整段移除。

### 已有油菜数据（查询预建索引，全部秒开）

- **数据总看板** —— 15 个样本的 SV 全貌（总数/类型构成/染色体密度/长度分布/跨样本共享分布 + 共享 SV 列表）
- **基因查询** —— 输入基因 ID，看基因体 ± 侧翼窗口内 SV 分布（含 N样本标注、只看共享）
  查询后先在「基因信息」卡上方给一行**搜索汇总**：查询基因数 / 未查到几个（并列出是哪些）/
  有多少个基因窗口内有 SV / 一共多少条 SV 记录，数字与下面三张图、两张表**同一口径**
  （受左侧类型/长度过滤与「≥N 样本」过滤约束）。「基因信息」表按 **每页 5 行**分页，
  可点表头按染色体 / 坐标 / 长度排序。
  其中「窗口内 SV 计数」卡有两个页签：**全部基因汇总**（每个样本一根柱，柱高 = 该样本在
  所有查询基因窗口里的 SV 数之和）与 **基因 × 基因组热图**（一行一个基因、一列一个基因组，
  格子里的数字 = 这个基因在这个基因组窗口内的 SV 条数；0 = 当前过滤条件下没有 SV。
  行按提交顺序、列按 SV 数从多到少（按**当前所选类型**的数排序，一条都没有的基因组排到右边），
  最多 60 行 × 40 列，超了在副标题写明省略多少）。
  热图上方有 **SV 类型**下拉（全部类型 / 单选某一类，选项来自左栏已勾选的类型），只影响这张图；
  卡片头的 **Download CSV** 跟着页签走：热图导出基因 × 基因组矩阵（含 Total 列、**不按行/列上限截断**，
  文件名带类型口径），汇总页签导出 基因组 / 类型 / 条数 三列。
  最后是 **逐基因视图**（一张卡）：顶部一个 **基因**下拉（**只列当前过滤条件下窗口里真有 SV 的基因**，
  按提交顺序），下面三个页签 —— **按区域**（基因体 / 5'UTR / 3'UTR / 内含子 / 侧翼各多少）、
  **各样本计数**（该基因窗口内每个基因组的 SV 数，按类型堆叠）、
  **INS / DEL 轨道**。切换基因，三个页签一起重画；三个页签的图都没有分面条，
  基因名写在图的副标题里（导出 SVG 也能看清是哪个基因）。
  卡片头只有一对下载按钮，**跟着当前页签**导出对应的 SVG / CSV
  （区域 → 区域计数表，样本计数 → 基因组 × 类型计数表，轨道 → 事件明细表）。
  其中 **INS / DEL 真实比例轨道（IGV 风格）** 按基因组坐标 1:1 画事件宽度：
  DEL 是真实跨度的横条、INS 是插入刻度，长度直接标在图上（DEL 记 `-N bp`、INS 记 `+N bp`），
  默认最小长度 50 bp（只看 SV 级事件），可调到 0 查看 1–2 bp 的小 indel。
  再往下是 **SV 存在/缺失矩阵（跨样本合并）**：窗口内的 SV 先按「同染色体 + 同类型 +
  起止位置差与长度差都在容差内」合并成一条（两个容差可调，默认 100 bp），再画成
  **行 = 一条 SV、列 = 一个基因组**的 0/1 热图，深蓝 = 该样本携带这条 SV。卡片里有两个页签：
  **全部 SV 合并**（默认页，**所有**基因的 SV 池成一张图，不分面、不按基因截断；行按「携带样本数」
  从多到少排 —— 最共享的 SV 在最上面、只有一两个样本才有的沉到下面，一眼看出核心 / 私有结构；
  多基因时行标签带基因名。池化视图封顶 120 行，超了保留最共享的那些并写明省略多少）、
  **按基因**（页签里有一个**基因下拉**，只列当前窗口内真有 SV 的基因，一次画一个基因、
  不分面；单基因行数同样封顶 120 行，按坐标保留靠前的位点并写明省略数）。
  卡片头的 **Download SVG** 跟着页签走（合并视图的文件名带 `merged_`）；
  **Download CSV** 也跟页签走（合并视图 = 全部基因，按基因 = 当前选中的那个基因，
  文件名带基因名），都是完整宽表（基因 + SV + 每个基因组一列 **0 / 1**，1 = 该样本携带这条 SV，
  0 = 不携带，求和即携带样本数），不受绘图行数上限截断。
  > **本版不提供「基因结构跨基因组对比（外显子投影 + 同源梯形）」，2026-10-30 已整卡移除。**
  > 那张图要把参考外显子按比对块（`SYNAL` / `INVAL` / `TRANSAL` / `NOTAL`）线性投影到
  > 其他材料的坐标系，而按五类口径裁剪后 `sv_detail` 里一条比对块都没有，图永远画不出来。
  > 卡片此前只显示一句「本版画不出来」的说明，属于噪音，现已从 UI 与服务端一并删掉
  > （`global.R` 里的 `GB_HAS_AL` 探针也随之删除）。
  > 需要外显子跨材料投影请用本地版；基因信息、外显子数量、INS / DEL 轨道、
  > SV 存在/缺失矩阵都不受影响。
- **类型统计** —— 各样本类型计数矩阵（读 SQLite 聚合）；同页还有堆叠柱状图与
  勾选类型的长度密度曲线（密度曲线读预存的长度向量 RDS，复用精确 KDE）
- **结构变异明细** —— 按样本看 **SR** 明细（TRANS / DUP / INV，读 `sv_detail` 表）；
  裁剪后 AL 与 NOTAL 一条不剩，所以这一页不再有大类勾选框

> 为「彻底秒开」，索引时额外预计算了：`sv_detail` 表（SR 完整列）与
> `gene_browser.len_by_file.rds`（每个样本的类型→长度向量）。密度曲线直接复用
> `syri_length_density_data()`，结果与实时读 `.out` 完全一致（测试里有断言）。

<!-- 「上传自有数据」模式属于本地版（D:\syri\syri_suite），本版已整段移除 -->

## 三、统一侧栏

> 只管「已有油菜数据」页签。「泛基因组分析」页签不使用这条侧栏，切换过去时会自动收起
> （`body.pg-mode`，见 `www/pg.css` 与 `ui.R` 里的 `GB_HEAD`）。

- **① 变异类型**：勾选类型（全部/结构变异/默认5类/清空），同时决定看板、基因查询与可视化；
  只列本版收录的五类 DUP / INS / DEL / INV / TRANS
- **② 长度过滤**：上下限（不过滤/≥50/≥1kb/≥10kb）；库内最小长度已是 10 bp
- **③ 绘图选项**：柱状图模式、密度曲线带宽等

> 看板类型/长度改完后点「应用过滤到看板」重算；类型统计、可视化与基因查询即时生效。

## 三之二、泛基因组分析

由 `D:\TYS\PEP-UGT\OrthoFinder\PanGenomeShiny` 整体并入，内部再分 8 个子页：

| 子页 | 内容 | 数据 |
|---|---|---|
| ① 在线计算 | 上传各物种目标基因家族的 FASTA，在服务器跑 OrthoFinder，结果自动转成数据表并载入 | 用户上传 FASTA |
| ② 数据 | 上传 / 一键载入示例，预览 GeneCount、派生 OG 矩阵与性状表 | GeneCount、`trait.txt` |
| ③ 泛基因组组成 | 环形图 + occupancy 分布 + 各基因组五类堆叠；Core/Soft-core/Shell/Cloud/Private 阈值可调 | 同上 |
| ④ Core-Pan 曲线 | 置换 N 次估计均值与 95% 区间（区间带 / 误差棒可切） | GeneCount 或派生 OG 矩阵 |
| ⑤ 拷贝数热图 | 基因组 × OG 热图，顶部类别条 + 右侧五类计数柱，行逐行对齐 | 同上 |
| ⑥ 多状态 OG 关联 | ≥3 种拷贝数状态 → Spearman，火山图按性状分面 | OG 矩阵 + 性状表 |
| ⑦ 双状态 OG 关联 | 仅 2 种状态 → Welch t 检验，按性状做 BH-FDR，出显著 OG 箱线图矩阵 | 同上 |
| ⑧ 单 OG 检索 | 任选 OG × 性状，即时出图并给 P 值与方法 | 同上 |
| 说明 | 分类口径、累积曲线、两种关联检验的定义与数据格式 | — |

- **OG 拷贝数矩阵不再需要上传**：`og.txt` 与 `Orthogroups.GeneCount.tsv` 是同一份矩阵
  （只多一个 Total 列），现在由 `derive_og_matrix()` 从 GeneCount 按 `trait.txt` 的基因组名
  派生，列自动收窄到「有性状记录的基因组」（示例数据：16 → 7），行同时剔掉在这批基因组里
  一个拷贝都没有的 OG（示例数据 204 → 193，否则 occupancy = 0 的 OG 会被归进 Shell）。
  GeneCount 里有、性状表里没有的基因组，以及被剔掉的 OG 条数，都在数据页给出提示。
- 统计口径与原分析脚本（`an.R` / `fig123.R`）一致；每个图下方都有宽/高/dpi 与 PNG/PDF 导出。
- **导出尺寸与屏显联动**（2026-11-04）：改宽度/高度后预览按同一长宽比重画，输入框右侧实时显示
  英寸与像素（例如 `12.0 × 7.0 in · 3,600 × 2,100 px @ 300 dpi`），不必先下载再判断尺寸是否合适。
- 计算与绘图在 `R/pg_utils.R` / `R/pg_plots.R`，界面与服务端在 `R/pg_module.R`；
  所有 input/output ID 与独立版逐字一致，因此两边行为等价。
- 热图用纯 ggplot2 + patchwork 拼图实现（不依赖 ComplexHeatmap 的 `grid.grabExpr`），
  屏显与导出尺寸一致。

### ① 在线计算（远程 OrthoFinder）

代码在 `R/og_*.R`，服务端在 `deploy/og_api/`（部署说明见该目录 README）。

| 文件 | 职责 |
|---|---|
| `R/og_validate.R` | 上传前校验：header 粘连、字符集、重复 ID、物种名、规模上限 |
| `R/og_task.R` | HTTP 客户端：创建 / 上传 / 提交 / 轮询 / 下载 / 取消 |
| `R/og_adapter.R` | OrthoFinder 输出 → GeneCount / trait 模板（+ 成员表），含逐格交叉校验 |
| `R/og_module.R` | ① 页 UI 与 server，算完写 `rv$gc` / `rv$og` 后 `bump_version()` |

几个要点：

- **客户端与服务端都不做统计**。远端只跑 OrthoFinder 并回传原始文件，转换在本地完成，
  这样版本不会漂移，转换失败也能本地重转。
- **GeneCount 由 `Orthogroups.tsv` 计数生成，不用 HOG 文件**。实测同一份运行里
  `OG0000000` 有 732 个成员，而 `N1.HOG0000000` 只有 3 个——HOG 是层级拆分的，
  用它计数会让 GeneCount 系统性偏小。HOG 只作为旁路信息记录。
- **交叉校验是硬阻断**：自算计数与 OrthoFinder 自带的 GeneCount 逐格比对，
  不一致就拒绝转换并列出差异（`block_on_mismatch = FALSE` 可降级为警告）。
- **未分配基因不静默丢弃**：数量写进转换报告，文件原样保留。
- **两张 OG 矩阵可直接下载**：跑完在 ① 页出现两个按钮，输出同一形状（行 = OG，列 = 物种，
  列序即提交顺序）的两份 TSV：`OG_counts_matrix.tsv`（每格是该物种在该 OG 的基因数，即去掉 Total 列的
  GeneCount）与 `OG_gene_ids_matrix.tsv`（每格是成员基因 ID，逗号分隔，空格子表示无基因）。
- **性状表只能给空模板**。OrthoFinder 不产出表型数据，拿示例数据硬套等于伪造。
- 配置文件：`config/orthofinder.json`（模板见 `config/orthofinder.example.json`），
  也可用环境变量 `OG_API_BASE` / `OG_API_TOKEN` 覆盖。

> 输入是单个基因家族时，OG 表示家族内部的同源亚群，不是全基因组直系同源群。
> ② / ③ 页的措辞按此理解；④ 拷贝数热图不受影响，正是这个场景最有价值的一页。

## 四、数据与索引

- 数据：`D:\syri\syri_out` 下 15 个 `.out`（同一参考 ZS11，19 条染色体）+ `Bna_ZS11.gff3`
- 索引库 `db/gene_browser.db` 由 `scripts/build_online_db.py` 从全量库裁剪而来（约 1 分钟，138 MB），
  长度缓存由 `scripts/build_online_len_rds.R` 重建（1.3 s）。两者必须**成对重建**：
  ```bat
  python scripts/build_online_db.py
  Rscript scripts/build_online_len_rds.R
  ```
- 共享 SV 定义：`染色体 + StartA + EndA + 长度 + 类型` 一致视为同一条，统计出现样本数

### SNP 不纳入分析范围（`GB_DROP_SNP`，默认开启；本版继承自全量库）

SNP 是单碱基置换，长度恒为 1 bp，在 `.out` 里一条一行。全量库 15 个样本共 77,374,742 条记录，
其中 **ShV 短变异 75,796,144 条，而 SNP 就有 44,902,830 条**（58%）——它们在区间查询、
共享 SV、基因窗口、外显子投影里全都用不上，却撑出了 9.6 GB 的库文件。所以默认排除：

| | 旧口径 | 现口径 |
|---|---|---|
| `sv` 表行数 | 77,374,742 | 32,471,912 |
| ShV | 75,796,144 | 30,893,314（INS/DEL/CPG/CPL/TDM） |
| SR / AL / NOTAL | 470,637 / 784,207 / 323,754 | **逐字不变** |
| 库文件 | 9187 MB | **3828 MB（−58%）** |
| 本地版上传单文件索引（284 MB 的 `.out`） | 172 MB / 22 s | **107 MB / 14 s** |

排除的是「行」不是「信息」：每个样本的 SNP 条数仍记在 `agg_sample.n_SNP` 与 `meta.n_snp`，
看板顶部的口径说明会一并交代（在线版写「另有 SNP 44,902,830 条，本版一律不纳入」）。
因此全站（类型统计 / 可视化 / 看板 / 基因查询 / 明细）都是同一口径，不会出现两处数字对不上。

> 文件扫描页与「上传单文件索引」只存在于本地版（要读 `.out` 才有意义），
> 在线版没有这两个入口，相关数字改成从 `meta` 直读。

### 在线版的二次裁剪（`type` + `len`）

在线版在「已排除 SNP」的库之上再做一层裁剪，参数写在 `scripts/build_online_db.py` 顶部：

```python
KEEP    = ('DUP','INS','DEL','INV','TRANS')
MIN_LEN = 10
```

实测效果（`sv` 表）：

| type | 不限长度 | `len >= 10` |
|---|---|---|
| DEL | 19 799 288 | 470 175 |
| INS | 10 907 526 | 358 236 |
| TRANS | 48 998 | 48 998（全部 ≥10） |
| DUP | 18 699 | 18 699（全部 ≥10） |
| INV | 6 733 | 6 733（全部 ≥10） |
| **合计** | 30 781 244 | **902 841** |

`TRANS/DUP/INV` 行数分毫未动 —— 长度条件**只作用于 DEL 与 INS**，
被删的 2987 万条全是 1–9 bp 的微 indel，它们在图表里本来就被
`GB_INSDEL_LEN_MIN`（50 bp）过滤掉了。剔除总数记在 `meta.n_dropped_sv`。

## 五、配置（环境变量）

| 变量 | 默认 | 说明 |
|---|---|---|
| `GB_PORT` | 7800 | 端口 |
| `GB_HOST` | 127.0.0.1 | 监听地址；上服务器改 `0.0.0.0` |
| `GB_DB_PATH` | db/gene_browser.db | 索引库路径 |
| `GB_DROP_SNP` | true | 是否把 SNP 排除在分析范围外；=0 回到旧口径 |
| `GB_NO_BROWSER` | 空 | =1 不自动开浏览器 |

## 六、测试

在线版自带三项：

```bat
Rscript tests/test_online_db.R    # 裁剪口径与聚合一致性（54 项）
Rscript tests/test_ui_build.R     # 界面与裁剪口径一致（41 项）
python tests/cdp_smoke.py         # 真浏览器逐页点击（阶段 4 验收，21 个视图）
```

`test_online_db.R` 验的是「不会报错但数字会错」的那类问题：行数与口径闸门、五类/长度双条件、
结构重排三类未被长度条件误伤、5 张聚合表与明细自洽、`sv_shared.n_samples`
抽查、`meta` 各项记账、长度缓存与库一致、8 个索引存在、以及用 App 自己的
查询函数做冒烟。改裁剪参数后**必须重跑**。

`test_ui_build.R` 验的是「不报错但会误导用户」的那类问题：`source(global.R)` / `ui.R`
能构建 ui 对象、页面里不再出现模式②的任何控件 id、类型勾选只有五类、
明细页不再有「包含大类」勾选框、看板口径说明按 `meta$edition` 走 online 分支并报出
「剔除 31 569 071 条」、缺比对块时「结构对比」给说明而不是空图。改 `ui.R` /
`server.R` / `gb_shared.R` 后跑一次。

`cdp_smoke.py` 是端到端的：起无头 Chrome、逐个点页签（含需要点按钮才出数的
基因查询 / 明细 / ⑤⑥⑦）、**把每个下载链接真的 fetch 一遍**看字节数，
再汇总控制台 error 与失败请求。默认连 `http://127.0.0.1:7802/`，
可传 URL 与 `--shots 目录` 存截图。它只依赖标准库（本机装不上 playwright，
所以手写了一个极简 CDP 客户端）。

其余测试属于公共逻辑，本版未复制，仍在本地版目录里跑：

```bat
cd /d D:\syri\syri_suite
Rscript tests/test_merged.R     # 双模式冒烟（本版没有模式②，此项只在本地版有效）
Rscript tests/test_query.R      # 查询层（过滤/共享/标注）
Rscript tests/test_pg.R         # 泛基因组 7 页统计口径
Rscript tests/test_og_validate.R / test_og_adapter.R / test_og_task.R
```

当前基线：在线版 95 项（54 + 41）+ 浏览器 21 个视图；本地版 363 项。

`test_og_task.R` 需要能连到计算服务；没配置或不可达时整段标 SKIP 而不是 FAIL：

```bat
set OG_API_BASE=http://<服务器>/ortho
set OG_API_TOKEN=<token>
Rscript tests/test_og_task.R
```

## 七、整合要点（技术备忘）

- 模块去重：`syri_io/syri_gff/syri_plot` 两项目原本各有一份，整合后只保留一份
- 反应式命名冲突已解决：`sv_types`/`len_min`/`len_max`（统一为共享过滤）、
  `gene_note`/`tbl_gene_detail`（原「指定基因集」相关输出改名为 `geneset_*`）
- 数据访问统一走 SQLite（毫秒级）；**本版不读取 `.out` 原始文件**
- **两个模式曾共用一份页面实现**：`R/gb_shared.R` 里的 `gb_dashboard_ui/_server`、
  `gb_gene_query_ui/_server` 用一个前缀参数生成控件 id（`p=""` 预建库、`p="b_"` 上传现场建库），
  查询层只认一个连接。在线版只留 `p=""` 这一路，但**签名里的 `p` 保留**，
  这样这一份代码在两个版本之间可以逐字互拷
- UI 小组件（`.plot_card`/`.tbl_card`/`.card_head`）从 `ui.R` 移到 `R/ui_kit.R`：
  Shiny 把 `ui.R` 的产物放进 global 的**子环境**，`R/` 下的函数在 globalenv 查找，
  留在 `ui.R` 会报 `could not find function ".plot_card"`
- **性能坑（已修）**：「勾选全部类型」必须等于「不过滤」。否则默认全选会误扫一遍 `sv` 表，
  看板首屏从毫秒变几秒。`gb_filter_active()` 里用 `setequal(types, GB_ALL_TYPES)`
  判定「全集 = 不过滤」——注意比的是 `GB_ALL_TYPES`（本版 = 五类），不是
  `SYRI_TYPE_DISPLAY_ORDER`（20 类），否则本版默认五类会被误判成「过滤中」。
  `tests/test_ui_build.R` 有断言守着
- 图内文字统一英文 + Arial，界面中文
- **在线计算对现有页面的侵入只有两处**：`R/pg_module.R` 里一行 `og_ui()`、
  末尾一行 `og_server(...)`。统计与绘图（`pg_utils.R` / `pg_plots.R`）**一行未改**，
  `tests/test_pg.R` 用黄金值守着这个承诺（60 项）

## 八、界面语言（中文 / English）

导航栏最右侧有 `中文 / EN` 切换。**界面文字可中可英，图里的文字永远是英文**。

| 文件 | 作用 |
|---|---|
| `www/i18n.js` | 引擎：遍历 DOM 文本节点做替换，跳过 `<svg>` / `<canvas>` / `<img>` / `.no-i18n` |
| `www/i18n.zh.js` | 词典：英文原文 → 中文（含由 sprintf 模板自动转出的正则） |
| `ui.R` 的 `GB_HEAD` | 引两个脚本（带 `?v=` 版本号）+ 切换按钮的 CSS |
| `ui.R` 的 `page_navbar` 末尾 | `nav_spacer()` + `nav_item()` 放按钮 |

为什么在浏览器端做：

- 界面是启动时一次性构建的静态 HTML，服务端没有「按语言重建 UI」的入口，
  在 R 里做要改 500 多处字符串，风险远大于收益；
- **图必须保持英文**：PNG 是服务端画好的，ggiraph 的 SVG 是内联的，翻译时跳过
  `<svg>` 就天然满足「界面中文、图里英文」，比在绘图函数里再接一套语言判断可靠。

行为约定：

- 语言优先级：`?lang=zh|en` > `localStorage['syri.lang']` > 浏览器语言（`zh*` 用中文）；
- 切回英文是**从原文还原**（原文存在 WeakMap 里），不是再翻一次，所以不会来回漂移；
- `MutationObserver` 盯着 Shiny 后渲染的内容（DT 表格、通知、结果卡），
  动态文案（`Showing 1 to 15 of 15 entries` 之类）由 `PATTERNS` 正则处理；
- 页脚访客统计：切换时会把 `#syri-visit` 的 `data-lang` 一起改掉，`/stats/map.js` 按它选文案。

改词条：编辑 `D:/syri/_i18n/build_i18n.py`（基础词表来自英文化时的 `t1..t4.json`，
人工覆盖写在 `CUR` 里），跑 `python build_i18n.py` 重新生成 `www/i18n.zh.js`；
改完记得把 `ui.R` 里两处 `?v=1` 的版本号 +1，否则浏览器还用旧缓存。

## 八之二、视觉规范（改样式前先看这里）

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
python tests/cdp_smoke.py http://127.0.0.1:7802/ --shots logs/shots
```

`cdp_smoke.py` 只用标准库（本机装不上 playwright，所以手写了一个极简 CDP 客户端），
会起无头 Chrome、逐个点页签、把每个下载链接真的 fetch 一遍看字节数，
并等 KPI 数字与图表**真正渲染稳定**后再取证（直接用 `chrome --screenshot`
常常抓到 Shiny 还没推数据回去的空页面）。

## 九、部署

线上地址 **`https://bpmdb.info/PanVariome/`**（旧地址 `/online/` 301 跳到这里）。
2026-11-17 起 `auth_basic` 被临时注释，站点目前公开访问；要恢复登录见 `deploy/README_online.md`。

完整的打包 / 上传 / 落地 / 验证 / 回滚流程、以及**环境版本要求**（其中
`patchwork >= 1.3.2` 是硬性条件，1.3.0 会让 ④ 拷贝数热图在线上报错而本地正常），
见 [`deploy/README_online.md`](deploy/README_online.md)。

一句话版本：

```bash
cd /d/syri && tar czf syri_online.tar.gz --exclude='syri_online/logs' \
  --exclude='syri_online/db' --exclude='syri_online/deploy/tmp' syri_online
scp syri_online.tar.gz syri_online/db/* root@47.108.196.132:/tmp/
ssh root@47.108.196.132 'bash /tmp/setup_online.sh'                  # 幂等
ssh root@47.108.196.132 'python3 /tmp/deploy_nginx_online.py'        # 幂等，失败自动回滚
```


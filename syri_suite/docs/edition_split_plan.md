# syri_suite 版本拆分计划 —— 在线版先行

> 制定时间：2026-10-30
> 目标：把现有单体 Shiny 应用拆成**在线版**（部署到 47.108.196.132，公网访问）与
> 本地版（本机使用）两个独立目录。本计划覆盖拆分框架 + **在线版的完整实施方案**，
> 本地版在本计划最后一节给出框架，另行展开。

---

## 0. 决策摘要（已与你确认）

| 决策项 | 选择 |
|---|---|
| SV 裁剪口径 | **字面五类** `DUP` / `INS` / `DEL` / `INV` / `TRANS`，**且 `len >= 10`** |
| 基因查询 | **保留**（带 `gene` / `cds` / `utr5` / `utr3` 表） |
| 明细与共享表 | **按同样口径裁剪**（`sv_detail` 只有类型条件，无 `len` 列） |
| 代码组织 | **拆两个独立目录**（不做单仓库开关） |

> **口径变更记录**：初版只定「五类」，实测 3078 万行 / 约 3.5 GB，只比原库小 12%。
> 追加 `len >= 10` 后实测降至 **902 841 行 / 79.6 MB**，缩减约 40 倍。
> 变更依据见第 3 节，效果 CLAIM 均由真实建库测量得到，非比例推算。

---

## 1. 范围定义

### 1.1 在线版（本次开发）

| 项 | 内容 |
|---|---|
| 页面 | ① **已有油菜数据**（4 个子页）+ ⑦ **泛基因组分析**（8 个子页，含 ⑧ 在线计算） |
| 数据 | 裁剪后的 SQLite 只读库（**约 100 MB**，五类 + len≥10）+ 泛基因组示例三表（36 KB） |
| 不含 | ②「上传自有数据」模式（含 .out 文件上传、现场建索引） |
| 部署 | 服务器 `/home/share/syri_online`，端口待定，nginx 反代 |

### 1.2 本地版（后续）

保留 ②「上传自有数据」+ ⑦「泛基因组分析」，⑧ 页 OrthoFinder 走远程服务器。
不含 ①「已有油菜数据」，也不再携带 3.7 GB 数据库。

### 1.3 不在本次范围

- 服务器扩容、HTTPS 证书（已在跑，无需动）
- 泛基因组示例数据内容与统计算法（**一行不改**）

---

## 2. 现状盘点

### 2.1 代码规模

```
ui.R        751 行      server.R    1073 行      global.R   118 行
R/syri_io.R       467   R/syri_gff.R     396   R/syri_plot.R   551
R/gb_util.R        76   R/query.R        732   R/upload_index.R 318
R/gb_plot.R       842   R/gb_shared.R    749   R/ui_kit.R       45
R/pg_utils.R      450   R/pg_plots.R     410   R/pg_module.R   860
R/og_*.R       1795（4 个文件：validate / adapter / task / module）
```

代码总计约 9 600 行。

### 2.2 数据表与体量（源库 3.74 GB）

| 表 | 行数 | 用途 | 被引用 |
|---|---|---|---|
| `sv` | 32 471 912 | 主 SV 表 | gb_shared / gb_util / query / syri_gff |
| `sv_shared` | 2 873 839 | 共享 SV 矩阵 | query |
| `sv_detail` | 1 578 598 | 结构变异明细（10 列） | query / server |
| `cds` | 526 075 | CDS 注释 | query / syri_gff |
| `gene` | 100 919 | 基因注释 | 7 个文件（含 pg_plots） |
| `utr5` / `utr3` | 29 204 / 26 304 | UTR 注释 | query / syri_gff |
| `agg_sample` | 15 | 每样本总数 | query |
| `agg_sample_type_chr` | 5 415 | 类型×染色体计数 | query |
| `agg_sample_type_len` | 285 | 类型长度分位 | query |
| `agg_sample_len` | 15 | 样本长度分位 | query |
| `sharing_hist` | 15 | 共享度直方图 | gb_plot / gb_shared |
| `meta` | 11 | 构建元信息 | gb_shared / query / ui |

### 2.3 运行时依赖（重要）

- `server.R` / `query.R` **不读取 `.out` 原始文件**，全部查询走 SQLite。
- 因此在线版**不需要那 6.5 GB 的 `.out`**，只需数据库。
- `.out` 相关代码只作用于本地版模式②，以及 `global.R` 的 `GB_HAS_OUT` 探测。

---

## 3. 实测数据：裁剪口径与体量

> 本节数字全部来自**真实查询 + 真实建库测量**（在 `db/` 下建探针库量体积后删除），
> 不是按行数的比例推算——主表与注释表的行宽差异极大，比例估算会严重失真。

### 3.1 源库 `sv` 表全量 32 471 912 行的类型分布

| type | 行数 | 占比 | 是否保留 |
|---|---|---|---|
| DEL | 19 799 288 | 61.0% | ✅（限 len≥10） |
| INS | 10 907 526 | 33.6% | ✅（限 len≥10） |
| SYNAL | 569 442 | 1.8% | ❌ |
| NOTAL | 323 754 | 1.0% | ❌ |
| HDR | 212 023 | 0.7% | ❌ |
| SYN | 126 003 | 0.4% | ❌ |
| 其余各类（CPG/TRANSAL/CPL/INVTRAL/INVAL/DUPAL/INVDPAL/INVDP/TDM 等） + TRANS/DUP/INV | 共 534 876 | 1.6% | TRANS/DUP/INV 保留 |

### 3.2 长度过滤的效果（`len >= 10`）

对五类分别统计，**结果关键**：

| type | 不限长度 | `len >= 10` | 变化 |
|---|---|---|---|
| DEL | 19 799 288 | **470 175** | −97.6% |
| INS | 10 907 526 | **358 236** | −96.7% |
| TRANS | 48 998 | **48 998** | **0（全部 ≥10）** |
| DUP | 18 699 | **18 699** | **0（全部 ≥10）** |
| INV | 6 733 | **6 733** | **0（全部 ≥10）** |
| **合计** | 30 781 244 | **902 841** | **−97.1%** |

**两项必要的事实核查**（决定了 `len>=10` 是安全的）：

1. 五类里 **`len` 为 NULL 的行数 = 0**，不存在被 `len >= 10` 静默判否而误删的记录。
2. `TRANS` / `DUP` / `INV` 三类**本来就全部 ≥ 10 bp**，加长度过滤后行数分毫未动。
   也就是说长度条件**只作用于 DEL 与 INS**，不会牵连真正的结构重排。

被删掉的 2 987 万条全是 1–9 bp 的微 indel。这与代码里已有的判断一致：

```r
## global.R: GB_INSDEL_LEN_MIN <- 50L
## 低于 50 bp 的绝大多数是 1–2 bp 的小 indel（全库 99%+），
## 在基因窗口尺度上不足 1 px —— 它们在现有图表里本来就被过滤掉了
```

`len >= 10` 比代码自己的默认阈值 50 还宽松，因此**不影响任何已有图表的显示效果**。

### 3.3 最终体量（探针库实测）

探针范围：`sv`（五类+len≥10）、`sv_detail`（五类）、`sv_shared`（五类+len≥10）、
`gene` / `cds` / `utr5` / `utr3`（全量），`VACUUM` 后测得：

```
db/_size_probe.db  →  79.6 MB   （已删除）
```

| 产物的差异 | 说明 |
|---|---|
| 探针库 79.6 MB | `CREATE TABLE AS SELECT` 不复制主键与大部分索引 |
| **正式库实测 138.4 MB** | 含 8 个索引 + 5 张聚合表 + 完整 DDL 约束 |

对比汇总：

| 口径 | sv 行数 | 体积 |
|---|---|---|
| 原库（全类型全长度） | 32 471 912 | 3 740 MB |
| 仅五类（初版方案） | 30 781 244 | ~3 500 MB |
| **五类 + len≥10（已采用并建成）** | **902 841** | **138.4 MB（实测）** |
| 五类 + len≥50（备选） | 222 042 | ~50 MB |

**压缩约 27 倍。** 建库耗时 59 秒（含 VACUUM），长度缓存 rds 1.3 秒。

> 实测比估算的 90~110 MB 高，原因是探针库没建索引、也没带 `meta` 的
> PRIMARY KEY 约束。138.4 MB 仍在可接受范围（计划阈值 150 MB）。

### 3.4 ⚠️ 两个仍然必须先讲清楚的事实

**① 明细页会缩水到原来的 4.7%。**

`sv_detail` 设计上只装 SR / AL / NOTAL 明细（注释见 `upload_index.R:62`），
**里面一条 INS/DEL 都没有**；而且该表**没有 `len` 列**，无法按长度筛。
五类过滤后只剩 `TRANS` 48 998 + `DUP` 18 699 + `INV` 6 733 = **74 430 行**（原 158 万）。
页面上「包含大类 SR / AL / NOTAL」的勾选框需要相应处理（见 6.2）。

**② 聚合表必须重算，否则看板数字对不上。**

`agg_sample` / `agg_sample_type_chr` / `agg_sample_type_len` / `agg_sample_len` /
`sharing_hist` 这 5 张表是从**全量** `sv` / `sv_shared` 预聚合出来的。
若只裁明细不重算聚合，页面会出现「总览显示 3 200 万条，明细只能查出 90 万条」的错账。

同理 `db/gene_browser.len_by_file.rds`（`global.R:58` 的 `GB_LEN_RDS`）是长度向量的
缓存，密度曲线靠它秒开，**裁剪后必须重算**，否则密度图读的是旧数据。

**③ 基因查询页会有约 9% 的基因查不到 SV（已实测，可接受）。**

抽样 401 个基因（每 252 个取 1 个），统计 ±2 kb 窗口内「至少 1 条命中」的比例：

| 口径 | 有命中的基因 | 命中总数 |
|---|---|---|
| **五类 + len≥10（采用）** | **91.0%** | 3 808 |
| 仅五类（不限长度） | 96.0% | 67 131 |
| 全部 SR 结构重排（7 类） | 96.0% | 6 963 |
| 全部记录（含微 indel） | 96.0% | 82 200 |

即 **5% 的基因会显示「该窗口内没有命中任何 SV」**，其余 91% 正常。
页面不会报错，只是这部分基因的结果页为空。

抽查的那条 `BnaA01G0000100ZS` 正好落在被清空的 5% 里：源库 96 条命中中，
51 条是 1–3 bp 的微 indel（被 `len>=10` 滤掉），45 条是
`NOTAL` / `INVTR` / `INVDP` / `INVTRAL` / `INVDPAL`（被五类类型条件滤掉）。

> **值得注意**：真正的结构重排里，倒位易位 `INVTR`、倒位重复 `INVDP` 恰恰**不在**
> DUP/INS/DEL/INV/TRANS 这五个码值里，它们归类为 AL。若日后希望基因查询页更完整，
> 把 `INVTR` / `INVDP` 并入保留清单只需要改脚本一行（增量约 2 万行，体积影响很小），
> 命中率可回到 96%。**本次按约定口径执行，不擅自扩大。**

---

## 4. 在线版设计

### 4.1 目录结构

```
D:/syri/
├── syri_suite/              ← 现有仓库（后续改造成本地版，本轮先不动）
├── syri_online/             ← 新建：在线版（从 syri_suite 复制后裁剪）
│   ├── global.R  ui.R  server.R  run_app.R
│   ├── R/        （删 upload_index.R / syri_io.R 的部分模式②路径）
│   ├── www/      （pg.css）
│   ├── data/pangenome/      （3 个示例表，36 KB）
│   ├── config/orthofinder.json
│   ├── db/gene_browser.db   （裁剪后产物，实测 138.4 MB，不进 git）
│   │   └── gene_browser.len_by_file.rds   （0.1 MB，xz 压缩）
│   └── scripts/build_online_db.py          （建库，Python）
│       scripts/build_online_len_rds.R      （长度缓存，必须用 R 写）
│       tests/test_online_db.R              （54 项验收断言）
```

两个目录**互不引用**，各自能独立运行。

### 4.2 页面结构（在线版）

```
page_navbar
├── 已有油菜数据 (existing)
│   ├── 数据总看板    ← gb_dashboard_ui(p="")
│   ├── 类型统计      ← 计数矩阵 + 堆叠柱状图 + 长度密度曲线
│   ├── 基因查询      ← gb_gene_query_ui(p="")
│   └── 结构变异明细  ← 样本选择 + SR/AL/NOTAL 勾选 + DT + CSV 下载
└── 泛基因组分析 (pangenome)   ← 原样保留，含 ⑧ 在线计算
```

### 4.3 环境变量

沿用现有机制，并新增：

| 变量 | 默认 | 说明 |
|---|---|---|
| `GB_DB_PATH` | `db/gene_browser.db` | 指向裁剪后的库 |
| `GB_PORT` | `7800` | 服务器部署时覆盖 |
| `OG_API_BASE` | `config/orthofinder.json` | 服务器上改为 `http://127.0.0.1/ortho` |

---

## 5. 数据裁剪方案

### 5.1 保留规则

```sql
-- 有 len 列的两张表（sv / sv_shared）
type IN ('DUP','INS','DEL','INV','TRANS') AND len >= 10

-- sv_detail 没有 len 列，只能用类型条件
type IN ('DUP','INS','DEL','INV','TRANS')
```

应用到三张表：`sv`、`sv_detail`、`sv_shared`。
`gene` / `cds` / `utr5` / `utr3` 全量保留（注释数据，与 SV 类型无关）。

**两条硬约束**（写脚本时不能省）：

1. 长度条件**只能**加在有 `len` 列的表上。`sv_detail` 无此列，加了会直接报错。
2. 不用 `len IS NULL OR len >= 10` 这种宽松写法。虽然本次实测 NULL = 0，
   但宽松写法会把「将来混入的无长度记录」静默放进在线库，
   与「≥10bp」的对外口径不符——**宁可让它报错被发现**。

预期行数：

| 表 | 保留后行数 |
|---|---|
| `sv` | 902 841 |
| `sv_detail` | 74 430 |
| `sv_shared` | 135 391 |
| `gene` / `cds` / `utr5` / `utr3` | 682 502（全量） |

### 5.2 必须同步重算的六项（**关键，容易漏**）

| 产物 | 来源 | 说明 |
|---|---|---|
| `agg_sample` | 裁剪后 `sv` GROUP BY sample | 含 `n_total` / `n_SR` / `n_AL` / `n_ShV` / `n_NOTAL` / `n_SNP` |
| `agg_sample_type_chr` | 裁剪后 `sv` | sample × class × type × chr |
| `agg_sample_type_len` | 裁剪后 `sv` | 每样本每类型长度分位数 |
| `agg_sample_len` | 裁剪后 `sv` | 每样本长度分位数 |
| `sharing_hist` | 裁剪后 `sv_shared` | 共享度直方图（15 行） |
| `meta` | 手工重算 | `n_total_sv` / `n_shared_sv` / `n_distinct_sv` / `build_time` 必须更新 |
| `gene_browser.len_by_file.rds` | 裁剪后 `sv.len` | **`GB_LEN_RDS` 缓存，不改则密度曲线错** |

另：`meta` 里增加四项，便于将来追溯：

- `edition` = `online`
- `keep_types` = `DUP,INS,DEL,INV,TRANS`
- `min_len` = `10`
- `n_dropped_sv` = 被剔除的行数（参照现有 `drop_snp` / `n_snp` 的记账方式，
  让页面能显示「已剔除 X 条非目标类型或 <10bp 的记录」，而不是让用户以为数据丢了）

> `n_dropped_sv` 本次约为 **31 569 071**（= 32 471 912 − 902 841）。
> 这个数字要在 UI 上明写，否则用户看到「90 万条」会误判数据不全。

### 5.3 实现路径（推荐 Python，比 R 省内存）

```python
# scripts/build_online_db.py 核心流程
src = sqlite3.connect('file:源库?mode=ro', uri=True)   # 只读，绝不污染源库
dst = sqlite3.connect(目标库)
KEEP = "('DUP','INS','DEL','INV','TRANS')"
MINLEN = 10

# 1) 有 len 列的表：类型 + 长度双条件
for t in ['sv', 'sv_shared']:
    dst.execute(f"INSERT INTO {t} SELECT * FROM src.{t} "
                f"WHERE type IN {KEEP} AND len >= {MINLEN}")

# 2) sv_detail：无 len 列，仅类型条件
dst.execute(f"INSERT INTO sv_detail SELECT * FROM src.sv_detail "
            f"WHERE type IN {KEEP}")

# 3) 注释表全量复制：gene / cds / utr5 / utr3
# 4) 重算 5 张聚合表 + sharing_hist + meta
# 5) VACUUM; 建索引 idx_sv_len / idx_sv_sample / idx_sv_chr
```

> 为什么不用 R：源库 3.7 GB 全表 `fread`/`dbGetQuery` 容易撑爆会话内存；
> Python 的 `sqlite3` 走 `ATTACH` + `INSERT ... SELECT`，过滤在 SQLite 引擎内完成，
> Python 进程内存几乎不增长。若坚持用 R，必须分批读入（每批 100 万行）。
>
> 实测耗时：`sv` 过滤约 1–2 分钟，`VACUUM` 约 1 分钟，全流程 < 5 分钟。

### 5.4 产出验证（建库后立即执行）

```sql
-- 行数必须等于预期
SELECT COUNT(*) FROM sv;                -- 期望   902 841
SELECT COUNT(*) FROM sv_detail;         -- 期望    74 430
SELECT COUNT(*) FROM sv_shared;         -- 期望   135 391

-- 类型与长度双闸门（都必须返回 0，这是本次裁剪的核心断言）
SELECT COUNT(*) FROM sv        WHERE type NOT IN ('DUP','INS','DEL','INV','TRANS');  -- 0
SELECT COUNT(*) FROM sv        WHERE len < 10;                                       -- 0
SELECT COUNT(*) FROM sv_shared WHERE type NOT IN ('DUP','INS','DEL','INV','TRANS');  -- 0
SELECT COUNT(*) FROM sv_shared WHERE len < 10;                                       -- 0

-- 结构重排三类必须完整保留（数量与不限长度时一致，验证长度条件没误伤）
SELECT COUNT(*) FROM sv WHERE type='TRANS';   -- 48 998
SELECT COUNT(*) FROM sv WHERE type='DUP';     --  18 699
SELECT COUNT(*) FROM sv WHERE type='INV';     --   6 733

-- 一致性：聚合表必须等于从明细重算的结果，否则说明重算有漏
SELECT SUM(n_total) FROM agg_sample;    -- 必须 = sv 的 COUNT(*)
```

最后一项最容易被跳过，但它才是「数字对不对」的唯一护栏。

---

## 6. 代码裁剪清单（在线版）

### 6.1 删除的文件

| 文件 | 理由 |
|---|---|
| `R/upload_index.R`（318 行） | 模式②「上传 .out → 现场建索引」专用；在线版没有上传入口 |

### 6.2 `ui.R` 修改

| 位置 | 动作 | 说明 |
|---|---|---|
| L431–466 `.mode_a` | **保留** | 在线版的核心页面 |
| L476–~646 `.mode_b` | **整段删除** | 上传自有数据模式 |
| L697 `page_navbar` | 去掉 `.mode_b` | 只剩两个 nav_panel |
| `.mode_a` 明细页 L457–458 | 勾选框 `choices = c("SR","AL","NOTAL")` → **改为 `SR`** | 裁剪后 detail 里只有 SR 类（TRANS/DUP/INV），AL 与 NOTAL 勾了也是空表 |
| `GB_DEFAULT_TAB` 逻辑 | **保留但通常恒为 NULL** | 在线版有库，所以默认进 ①；无需修改代码 |

> 明细页勾选框这条容易被忽略：不改的话用户勾了 AL 会看到空表格，
> 看起来像 bug。同时把 card 标题从「…/比对块/未比对区明细」改成与实际数据一致的表述。

### 6.3 `server.R` 修改

删除所有模式②相关的 output/input 区块。清单（按 id 定位，共 12 个 id、21 处引用待清理）：

```
输出到 UI：db_status 之外的 *_b 系列
  tbl_counts_b / plot_stack_b / plot_density_b / tbl_detail_b / dl_detail_b
  detail_sample_b / detail_classes_b / detail_load_b / detail_note_b
  （具体 id 以 grep '_b"' 结果为准，实施时逐个确认）

服务端块：
  · 「构建分析索引」及其进度回调
  · 「清除索引」按钮（server.R:318 的 unlink 清理临时索引目录）
  · shinyFiles 的 shinyFileChoose / shinyDirChoose 服务端绑定
```

### 6.4 `global.R` 修改

| 位置 | 动作 |
|---|---|
| L30 `source("R/upload_index.R")` | **删除** |
| L14 `library(shinyFiles)` | **删除**（在线版无目录选择器；⑧ 页用的是 shiny 原生 `fileInput`） |
| L15–16 `DBI` / `RSQLite` | **保留**（读 SQLite 必需） |
| L53–56 `GB_DATA_DIR` | **保留**但语义退化为「可选的数据目录探测」；在线版无 `.out`，`GB_HAS_OUT` 恒 FALSE 不影响功能 |
| L78–79 `GB_UPLOAD_INDEX_DIR` | **删除** |
| L26–27 `shiny.maxRequestSize` | **保留**（⑧ 页上传 FASTA 仍需；可从 2 GB 下调） |
| L114–118 `GB_HAS_*` 检测 | **保留**，逻辑天然正确 |

### 6.5 `www/pg.css`

原样保留，无需改动。

---

## 7. 实施步骤（每步可验证）

### 阶段 1：脚手架（改动最小，先做）

1. 复制 `syri_suite` → `syri_online`（排除 `db/`、`.git`、`logs/`、`.workbuddy/`）
2. 按 6.1 / 6.4 删 `upload_index.R` 与相关 source/library
3. **验证**：`Rscript -e 'source("global.R")'` 不报错

### 阶段 2：数据裁剪（已完成 ✅）

4. `scripts/build_online_db.py`（建库）+ `scripts/build_online_len_rds.R`（长度缓存）
5. 执行，产出 `db/gene_browser.db`（138.4 MB）+ `.len_by_file.rds`（0.1 MB）
6. **验证**：`Rscript tests/test_online_db.R` → **54/54 通过**

> 长度缓存必须用 R 写（`saveRDS`），Python 无法生成合法的 RDS 序列。
> 两个脚本都不修改源库：建库脚本先以 `mode=ro` 预检写入被拒，才继续。

### 阶段 3：UI / server 裁剪（已完成 ✅）

7. 按 6.2 / 6.3 删除模式②，调整明细页勾选框与文案
8. **验证**：`source("global.R"); source("ui.R")` 能构建 ui 对象

实际执行结果（与上面 6.2 / 6.3 的差异均已落地）：

| 项 | 实际做法 |
|---|---|
| `ui.R` | `.mode_b` 整段删除（173 行）；`page_navbar` 只剩 `.mode_a` / `.mode_pg`；侧栏「看板（两个模式）」等措辞同步改掉 |
| `server.R` | 删除 301–1067 行（上传扫描、类型统计、可视化、明细、基因组注释、指定基因集、现场建索引、`b_` 看板与基因查询）；`analysis_samples` 不再分模式；`len_note` 改读 `len_by_file_a()`；`db_status` 的旧提示（`scripts/index_build.R`）改为「索引库随发行包提供」；文件由 1074 行 → 306 行 |
| 明细页勾选框 | **不是「只留 SR」而是整块删除**：只剩一个选项的勾选框等于没有控件，反倒让用户以为能切到别的大类。口径改成按钮行里一行说明 + card 标题「仅 SR：TRANS / DUP / INV」；`gb_detail()` 固定取 `"SR"` |
| 侧栏类型勾选 | **收窄到五类**（`GB_KEEP_TYPES`，`R/gb_util.R`）。库里没有 CPG / SNP，勾了只会得到空表 —— 与明细页勾选框是同一类问题 |
| `gb_filter_active()` | 判「全集 = 不过滤」的比较对象由 `SYRI_TYPE_DISPLAY_ORDER`（20 类）改为 `GB_ALL_TYPES`（本版五类）。**不改这条，默认五类会被误判成「过滤中」**，每次进看板都白扫一遍 `sv` 表，预聚合快路径失效 |
| 看板口径说明 | `gb_shared.R` 的 `kpi_note` 抽成顶层函数 `.gb_meta_note()`，按 `meta$edition` 分支：online → 「源库 32,471,912 条、保留 902,841 条、剔除 31,569,071 条、另有 SNP 44,902,830 条不纳入」；其它 → 原来的「已排除 SNP」文案 |
| 新增测试 | `tests/test_ui_build.R`（35 项）：ui 能构建、无模式②控件 id、类型只有五类、明细页无勾选框、口径说明按 edition 渲染 |

> 验证：`Rscript tests/test_ui_build.R` → **35/35**；`Rscript tests/test_online_db.R` → **54/54**
> （阶段 2 的 54 项未被这次改动影响）；`GB_PORT=7851` 起真服务，抓首页 174 KB HTML：
> 顶级页签只有 `existing` / `pangenome`、`sv_types` 选项 5 个、无 `detail_classes_a`、
> 无任何模式②控件 id。另用 `shiny::testServer()` 跑了一遍 `server()` 初始化，
> 看板/类型统计/明细/共享 SV 等主要 output 全部正常渲染。

### 阶段 4：本地跑通（✅ 已完成 2026-10-30）

9. `GB_PORT=7802` 启动，逐页点击 ① 的四个子页 + ⑦ 的八个子页
10. **验证**：无报错、tables 有数据、图能出来、下载 CSV 非空

实现方式：`tests/cdp_smoke.py`（新增，纯标准库）用 CDP 驱动无头 Chrome，
逐页点击、逐页取证，并**真的去 fetch 每个下载链接**看字节数与首行——
只看按钮在不在是不够的，内容函数抛错时按钮照样在。

结果：**21 个视图全部通过**，控制台零 error、零失败请求。

| 视图 | 证据 |
|---|---|
| ① 数据总看板 | 4 张 KPI（15 / 902,841 / 74,430 / 828,411）+ 5 张图，SVG 下载 107 KB–246 KB，CSV 535 B |
| ① 类型统计 | 矩阵 + 2 图（堆叠 / 长度密度 1.36 MB SVG），CSV 688 B |
| ① 基因查询 | 11 张表 53 行，9 个下载：SVG 14–157 KB、CSV 830 B / 847 B |
| ① 结构变异明细 | 13 表 68 行，明细 CSV **713 KB** |
| ⑦ ①–④ | 组成图 / 曲线 / 热图，PNG 91–170 KB、PDF 22–60 KB、CSV 0.7–16 KB |
| ⑦ ⑤⑥⑦ | 点「运行关联分析 / 运行差异检验 / 选 OG」后出图出表，CSV 42 KB / 297 KB / 202 B |
| ⑦ ⑧ | 未上传文件时为空白入口（预期），连通性留到阶段 5 验 |

顺带修掉三处「不报错但会误导」的问题：

1. **「基因结构跨基因组对比」永远画不出来**。这张图要把参考外显子按比对块投影到
   其他材料，靠的是 `sv_detail` 里的 `SYNAL/INVAL/TRANSAL/NOTAL` 行；按五类裁剪后
   `sv_detail` 只剩 `TRANS/DUP/INV`，一条比对块都没有。原来的表现是画一张空图 +
   下载一份写着「当前基因没有可投影的外显子」的 CSV —— 用户会以为这个基因没外显子。
   现在启动时探一次 `GB_HAS_AL`（`global.R`），探不到就换成说明：
   「本版索引库不含比对块（AL / NOTAL）明细…需要跨材料的外显子投影请用本地版」，
   同时收起对比基因 / 显示材料 / 标注长度差这组控件与读图说明。
2. **看板柱状图图例多出 AL / NOTAL**（`gb_plot.R:41` 的 `drop = FALSE`），
   在线版这两类恒为 0，图例里挂两个永远空的色块像丢数据。改为默认 `drop`
   （只列出现过的类）。
3. 明细页 CSV 的占位文案与上面第 1 条同步，避免两处说法不一致。

### 阶段 5：部署上线 ✅（2026-10-30 完成）

11. `syri_online.tar.gz` 打包上传（不含 db）→ **147 KB**
12. 单独传 db → **139 MB，scp 用时 1 分 58 秒**，两端 md5 一致
13. systemd unit `syri-online`（端口 **3840**，`MemoryMax=800M`，`GB_DATA_DIR` 指向不存在路径以关掉 `.out` 扫描）
14. nginx 新增 `location /online/`（80 块 301 + 443 块反代），沿用 `.htpasswd_syri`
15. **验证**：全部通过，见下表

**落地结果**

| 项 | 结果 |
|---|---|
| `https://bpmdb.info/online/` 无认证 | **401** |
| （2026-11-26 追加）路径更名为 `/PanVariome/`，旧 `/online/` 301 跳转；下表为当时验收记录，保留原样 | — |
| 带认证 | **200**，171 KB |
| `http://…/online/` 与 `/online`（无尾斜杠） | 均 **301** → `https://bpmdb.info/online/` |
| 静态资源（28 个，jquery/bootstrap/bslib/DT/selectize…） | **28/28 = 200** |
| WebSocket `/online/websocket/` | **101 Switching Protocols**（与 `/syri/` 一致） |
| 真浏览器（Chrome + CDP，绕代理） | Shiny 已连接、两个顶级页签、KPI 15/902,841/74,430/828,411、口径说明完整、5 张图全部绘制 |
| 子页签（公网点击） | 类型统计 6 表 35 行、基因查询 11 表 53 行、明细 13 表 68 行 |
| 泛基因组 8 个子页 | ①②③④⑤ 出图出表；⑧ 显示「计算服务正常，空闲槽位 2」 |
| 内存占用 | **258 MB**（空载）/ **320 MB**（跑过测试后），上限 800 MB |
| 回归：`/syri/`、站点根 `/`、`syri-suite` | 401 / 200 / 200，**active，未受影响** |
| nginx diff | 只新增两段，**零行改动**（有带时间戳备份） |

**部署时发现的真实问题（本地跑通、线上失败）**

`④ 拷贝数热图` 线上报 `Can't find method for generic &(e1, e2)`（e1: `<patchwork>`, e2: `<theme>`）。

- 根因：`R/pg_plots.R` 用 `p & theme(...)` 把主题应用到整个拼图。**ggplot2 4.0 把 `&` 改成 S7 泛型**，
  而 patchwork **1.3.0** 仍用 S3 方法 → 匹配不上。本地 patchwork 是 **1.3.2**（已修此问题），所以看不出来。
- 修复：服务器 `install.packages("patchwork")` 升到 **1.3.2**（先备份旧包到 `/tmp/patchwork-bak-1.3.0`）。
  这是官方 bugfix 版本，`syri_suite` 同样只用这两处 `&`，升级对它是修复而非破坏。
- 教训：**本地跑通 ≠ 线上跑通**。R 4.6.0/patchwork 1.3.2/bslib 0.12 与服务器的 R 4.5.2/patchwork 1.3.0/bslib 0.9
  存在分叉，环境要求已写入 `syri_online/deploy/README_online.md`。

其余差异（`ragg` 未安装 → `shiny.useragg` 自动回落系统 png 设备）实测出图正常，无需补装。

### 阶段 6：回归 ✅（2026-10-30 完成）

16. 在线版**没有复制**本地版那 363 项测试（公共逻辑两侧会各自演化），改为**在服务器上直接跑在线版自带的两套**：
    `test_online_db.R` **54/54**、`test_ui_build.R` **41/41**，针对的是**部署后**的那份库与代码
17. 「已剔除类型」的断言已在阶段 2 建库时就固化在 `test_online_db.R` 里
    （`type NOT IN (五类)` = 0、`len < 10` = 0、TRANS/DUP/INV 三类未被长度条件误伤）

---

## 8. 测试清单

| # | 检查项 | 期望 |
|---|---|---|
| 1 | `sv` 行数 | = **902 841** |
| 2 | `sv_detail` 行数 | = **74 430** |
| 3 | `sv_shared` 行数 | = **135 391** |
| 4 | `COUNT(*) FROM sv WHERE type NOT IN (五类)` | = **0** |
| 5 | `COUNT(*) FROM sv WHERE len < 10` | = **0**（长度闸门） |
| 6 | `TRANS` / `DUP` / `INV` 行数 | = **48 998 / 18 699 / 6 733**（长度条件未误伤） |
| 7 | `SUM(agg_sample.n_total)` vs `COUNT(*) FROM sv` | 相等 |
| 8 | `sharing_hist` 由裁剪后 `sv_shared` 重算 | 与页面直方图一致 |
| 9 | `meta.n_total_sv` | = **902 841** |
| 10 | `meta.min_len` / `meta.keep_types` / `meta.n_dropped_sv` | = `10` / 五类 / `31 569 071` |
| 11 | `.len_by_file.rds` 长度总和 | 与 `SUM(sv.len)` 一致 |
| 12 | 库文件体积 | ≤ 150 MB |
| 13 | ① 数据总看板 | 数字有值且自洽，显示「已剔除 N 条」口径说明 |
| 14 | ① 类型统计 | 只出现五类，堆叠图正常 |
| 15 | ① 基因查询 | 能按基因名查出 SV |
| 12 | ① 结构变异明细 | 有数据，AL 选项已移除不报错 |
| 13 | ⑦ 泛基因组 8 个子页 | 全部正常（原功能未受影响） |
| 14 | ⑧ 在线计算（服务器上） | 能连通 `/ortho/`，任务跑通 |
| 15 | 既有 363 项单测 | 全绿 |
| 16 | 页面加载耗时（服务器上） | 看板 < 3 s、计数矩阵 < 5 s、密度曲线秒开 |

---

## 9. 风险与缓解

| 风险 | 影响 | 缓解 |
|---|---|---|
| **长度条件误伤结构重排** | TRANS/DUP/INV 消失，等于白裁 | 已实测：三类全部 ≥10bp 且无 NULL；仍保留测试 #6 做回归断言 |
| **UI 未交代裁剪口径** | 用户看到「90 万条」以为数据不全 | 页面显式标注「在线版仅收录 DUP/INS/DEL/INV/TRANS 且 ≥10bp」，并显示 `meta.n_dropped_sv` |
| **明细页数据缩水 95%** | 用户觉得"数据丢了" | 同上；勾选框改为只剩 SR，card 标题同步改文案 |
| **聚合表与明细不一致** | 看板数字错账 | 阶段 2 的一致性 SQL 必查（测试 #7） |
| **`GB_LEN_RDS` 没重算** | 密度曲线读旧数据 | 明确列为必做项（测试 #11） |
| **索引漏建** | 数据量虽小但查询仍慢 | 建库后校验 `idx_sv_len`/`idx_sv_sample`/`idx_sv_chr` 存在（测试 #16 兜底） |
| **`.mode_b` 删除不干净** | 启动报 `object not found` | 阶段 1 后立刻 smoke test；按 id 清单逐个 grep 确认零残留 |
| **拆两个目录后各自演化** | 公共逻辑重复维护 | 接受（你已选择）；约定：**两侧共用的 `pg_*` / `og_*` 改动需同步**，在两边 README 写明 |

---

## 10. 可选增强（本次不做，供决策）

`len >= 10` 已经让库降到 ~100 MB，**剩下的瘦身空间收益有限**，列在这里备用：

| 追加措施 | 效果 |
|---|---|
| INS/DEL 只留 `len >= 50` | 主表降到 222 042 行，库约 **30 MB**（科学上更严谨，但丢掉 10–49 bp 变异） |
| 只留 SR 类（彻底不含 INS/DEL） | 约 47 万行，**~54 MB** |
| 去掉 `cds` 表（现为最大单表，52.6 万行） | 再省几十 MB，代价是丢掉 CDS 级查询 |
| 用 DuckDB / Parquet 替代 SQLite | 列式查询更快，但查询层要重写 |

这些都是「改一行 WHERE 条件 + 重跑脚本」的量级。建议先按当前口径上线实测，
确认服务器上的真实响应速度后再决定是否追加。

> 反向操作同样便宜：若日后发现 10–49 bp 的变异确实需要，把 `MIN_LEN` 改回 1
> 就回到五类全量的 3 078 万行（代价是重新部署一个 3.5 GB 的库）。

---

## 11. 附：本地版框架（下一轮展开）

**目录**：`D:/syri/syri_suite`（原地改造）

**保留**：② 上传自有数据（含 `R/upload_index.R`、`shinyFiles`）+ ⑦ 泛基因组
**删除**：① 已有油菜数据（`.mode_a` 全部、12 个 `_a` 系列 id）
**调整**：
- 不再携带 3.7 GB 数据库；原来依赖 `gb_db_exists()` 的逻辑全部走上传索引
- `GB_DEFAULT_TAB` 改为 `"pangenome"`（无库时默认落泛基因组），与本轮一致
- ⑧ 页 OrthoFinder 固定走远程（现有 `config/orthofinder.json` 机制，无需改）
- `data/pangenome/` 示例三表保留

**待确认**：本地版是否还需要 .gff3 基因注释文件（影响基因查询是否可用）。

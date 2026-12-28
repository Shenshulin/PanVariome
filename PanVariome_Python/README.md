# PanVariome（Python 版）

结构变异（SV）与泛基因组分析工具。本仓库是 **R/Shiny 本地版（`D:\syri\syri_suite`）的
Python 重构工程**，与 R 版并存、互不修改。

> 当前状态：**Phase 5（图形与自检）**。可用命令：`version` / `scan` / `db-info` /
> `gff-info` / `build-db` / `query-gene` / `matrix` / `plot {dashboard,gene,insdel,density}` /
> `doctor`。
> 已与 R 版**逐值/逐行对齐**：15 样本全量库 32,471,912 条 SV、12 张表整行 md5 全等；
> 314 万条 SV 的区域注释 md5 全等；查询与矩阵（命中明细 / 区域构成 / 每样本计数 /
> 容差合并簇 / 0/1 宽表）在全量库上 **1,791 条命中、403 个簇逐行 md5 全等**；
> 绘图侧的分面预算、标签取舍、INS/DEL 轨道几何（2,059 bp 的真实宽度、1 px 渲染下限）、
> 矩阵逐格 0/1 与长度密度曲线同样与 R 版逐值对齐。
> 图形渲染本身不做逐像素比对（R 用 ggplot2、这里用 matplotlib，字体度量不同），
> 比对的是「图背后每个看得见的数字」。未完成的模块只有文档字符串与
> `TODO(Phase N)` 标记，**没有用占位实现冒充完成**。

## 安装

```bash
cd D:\syri\PanVariome_Python
python -m pip install -e ".[dev]" --index-url https://pypi.org/simple
```

要求 Python ≥ 3.12。开发机上有多个解释器，**建议显式用 3.12**：

```bash
py -3.12 -m pip install -e ".[dev]" --index-url https://pypi.org/simple
py -3.12 -m panvariome.cli version
```

> 本机默认的 pip 源（清华镜像）当前返回 403，需加 `--index-url https://pypi.org/simple`。

## 使用（当前可用）

```bash
panvariome --help
panvariome version

# 扫描单个 .out（或整个目录）：类型构成、长度分位、SNP 排除条数
panvariome scan "D:/syri/syri_out/zs_HTR001syri.out"
panvariome scan "D:/syri/syri_out" --top 8

# 只读检查既有库：表/索引/行数/关键 meta + 结构兼容性
panvariome db-info "D:/syri/syri_suite/db/gene_browser.db"

# 参考注释体检：能不能解析、各层多少条、启动子能不能算出来
panvariome gff-info "D:/syri/syri_out/Bna_ZS11.gff3"

# 基因窗口查询：命中明细 / 区域构成 / 各样本计数（多基因用逗号分隔）
panvariome query-gene "BnaC03G0029800ZS" --db db/gene_browser.full.db --flank 5000
panvariome query-gene "GENE1,GENE2" --db db/gene_browser.full.db --top 20 --csv hits.csv

# 存在/缺失矩阵：merged = 全部 SV 合并（按携带样本数降序）；gene = 按基因
panvariome matrix "GENE1,GENE2" --db db/gene_browser.full.db --csv sv_matrix.csv
panvariome matrix "GENE1,GENE2" --view gene --gene GENE1 --csv sv_matrix_gene.csv

# 图：看板五图 / 基因窗口三图 / INS·DEL 真实比例轨道 / 长度密度
panvariome plot dashboard --db db/gene_browser.full.db --out plots --format svg
panvariome plot gene "GENE1,GENE2" --db db/gene_browser.full.db --out plots --csv matrix.csv
panvariome plot insdel "GENE1" --db db/gene_browser.full.db --flank 2000 --csv events.csv
panvariome plot density --db db/gene_browser.full.db --types DUP,INS,DEL,INV,TRANS

# 环境自检：依赖 / 库结构 / 注释 / 外部工具 / 字体 / 输出目录
panvariome doctor --db db/gene_browser.full.db

# 建索引库（SNP 默认不入库；目标库已存在时默认拒绝覆盖，加 --force 才覆盖）
panvariome build-db "D:/syri/syri_out" --db "db/gene_browser.full.db" \
    --gff "D:/syri/syri_out/Bna_ZS11.gff3"
panvariome build-db "D:/syri/syri_out" --edition online --db "db/online.db"
panvariome build-db "D:/syri/syri_out" --keep-snp --db "db/with_snp.db"
```

`build-db` 的分块读入由 `--chunk-rows` 控制（默认 40 万行），峰值内存与样本数无关；
`--no-gff` 可只建 SV 部分（此时基因查询不可用，其余功能照常）。

配置走环境变量（优先级从高到低）：`PANVAR_DATA_DIR` / `PANVAR_DB_PATH` / `PANVAR_GFF_PATH`，
兼容旧名 `GB_DATA_DIR` / `GB_DB_PATH`。`PANVAR_DROP_SNP=0` 可回到「包含 SNP」的旧口径。

## 路线图

| 阶段 | 内容 | 状态 |
|---|---|---|
| P1 | 项目审计、R→Python 映射、工程骨架 | ✅ 完成 |
| P2 | 基础层（配置/日志/模型/只读数据库）+ SYRI 解析 + 过滤口径 + `scan`/`db-info` | ✅ 完成 |
| P3 | GFF3 解析、区域注释、索引构建（`build-db`） | ✅ 完成 |
| P4 | 基因查询、区域查询、SV 矩阵（含 0/1 导出） | ✅ 完成 |
| P5 | CLI 全命令、图形导出、`doctor` | ✅ 完成 |
| P6 | 基因结构投影、泛基因组、HMMER | ⬜ 未开始 |

## 文档

| 文档 | 内容 |
|---|---|
| [`docs/MIGRATION_AUDIT.md`](docs/MIGRATION_AUDIT.md) | 原项目模块清单、函数输入输出、SQLite schema、依赖图、测试覆盖、迁移难度与顺序、待决问题（Q1–Q10） |
| [`docs/R_TO_PYTHON_MAPPING.md`](docs/R_TO_PYTHON_MAPPING.md) | 逐个 R 函数 → Python 模块/函数/阶段 的映射，附 10 条黄金断言 |
| [`docs/DECISIONS.md`](docs/DECISIONS.md) | Q1–Q10 口径决策（转录本层级、库口径、性能目标、黄金数据来源等） |

## 测试与黄金值

```bash
py -3.12 -m pytest -q                    # 全量：267 项，约 2 分 40 秒（含真实大文件黄金比对）
py -3.12 -m pytest -q -m "not slow"      # 快速回归：只跑小样本，约 5 秒
py -3.12 -m pytest -q -m golden          # 只跑与 R 版逐值比对的黄金用例
```

| 黄金用例 | 输入 | 比对方式 |
|---|---|---|
| `test_scan_golden` | 268 MB `.out` | 19 类计数、362 个 chr×type 分组、长度分位 |
| `test_gff_golden` | 120 MB `Bna_ZS11.gff3` | genes/cds/utr5/utr3/启动子 五表逐行 md5 |
| `test_annot_golden` | 314 万条 SV + 注释 | Region/Gene/TSS距离 逐行 md5 |
| `test_index_golden` | 2 个真实样本 + 注释 | 12 张表逐行 md5 + meta 11 键 |
| `test_query_golden`（demo） | 分发库 + 5 个基因（含零命中与不存在） | 命中/汇总/区域 + 33 簇矩阵 + 轨道数据逐行 md5 |
| `test_query_golden`（full，slow） | 全量库 15 样本 + 3 个基因 | 1,791 条命中、403 簇、按基因宽表逐行 md5 |
| `test_plot_golden`（demo / full） | 分发库 + 全量库，2–3 个基因 | 分面预算、标签取舍、`fmt_num`/`nice_len`、轨道几何（21 / 724 事件）、矩阵逐格 0/1（495 / 1,860 格，md5）、密度曲线（相对容差） |

### 全量库对全量库

黄金用例用的是 2 个样本（跑得快）；正式验收用 15 样本全量库与 R 版库逐表比对：

```bash
# 建 Python 全量库（约 7.5 分钟 / 3.83 GB）
py -3.12 -m panvariome.cli build-db "D:/syri/syri_out" --db "db/gene_browser.full.db" \
    --gff "D:/syri/syri_out/Bna_ZS11.gff3"

# 与 R 版全量库逐表比对（12 张表，整行 md5；约 4 分钟）
py -3.12 scripts/compare_db.py "D:/syri/syri_suite/db/gene_browser.full.db" "db/gene_browser.full.db"
```

2026-11-18 实测：12/12 张表完全一致，含 `sv` 32,471,912 行、`sv_detail` 1,578,598 行、
`sv_shared` 2,873,839 行。脚本对差异返回码 1，可直接接进 CI。

黄金值由 **R 版原始实现**生成，Python 只做比对；源文件大小或 mtime 变化时测试会直接失败：

```bash
Rscript tests/golden/make_golden_scan.R   "D:/syri/syri_out/zs_HTR001syri.out" \
        tests/golden/zs_HTR001.scan.json
Rscript tests/golden/make_golden_gff.R    "D:/syri/syri_out/Bna_ZS11.gff3" \
        tests/golden/Bna_ZS11.gff.json
Rscript tests/golden/make_golden_annot.R  "D:/syri/syri_out/zs_HTR001syri.out" \
        "D:/syri/syri_out/Bna_ZS11.gff3" tests/golden/zs_HTR001.annot.json
Rscript tests/golden/make_golden_index.R  tests/golden/index_2samples.json \
        "D:/syri/syri_out/Bna_ZS11.gff3" "D:/syri/syri_out/zs_HTR001syri.out" \
        "D:/syri/syri_out/zs_EXpress617syri.out"

# 查询/矩阵（P4）与绘图（P5）：第 3 个参数是基因列表，第 4 个是 flank
Rscript tests/golden/make_golden_query.R  tests/golden/query_demo.json \
        "D:/syri/syri_suite/db/gene_browser.db" "G1,G2,G3" 2000
Rscript tests/golden/make_golden_plot.R   tests/golden/plot_demo.json \
        "D:/syri/syri_suite/db/gene_browser.db" "BnaC03G0029800ZS,BnaC03G0009600ZS,BnaC03G0001300ZS" 2000
Rscript tests/golden/make_golden_plot.R   tests/golden/plot_full.json \
        "D:/syri/syri_suite/db/gene_browser.full.db" "BnaC03G0029800ZS,BnaC03G0009600ZS,BnaC03G0001300ZS" 5000
```

> `make_golden_plot.R` 会把 `LC_CTYPE` / `LC_COLLATE` 钉到 `en_US.UTF-8` 再用显式 UTF-8
> 解析源码：R 在 `C` locale 下 `source(encoding="UTF-8")` 会在中文处解析失败，而
> `sort()` / `order()` 又受 locale 影响 —— 两者都会让黄金值与 Python 侧对不上。

> Windows 上跑 Rscript 前先 `unset LC_ALL LANG LC_CTYPE LC_NUMERIC` 并 `export LOCALAPPDATA=...`，
> 否则 R 起不来；`fwrite` 必须显式 `eol = "\n"`，否则 CRLF 会让 md5 与 Python 侧不同。

> 禁止为了让测试通过而修改 `tests/golden/*.json`；口径变更先改 `docs/DECISIONS.md`，
> 再重新生成黄金值并在 CHANGELOG 记录原因。

## 目录结构

```
src/panvariome/
├── cli.py                # Typer 入口（只做编排）
├── config.py             # 运行配置
├── logging.py            # 日志
├── core/                 # 模型、只读数据库、项目上下文、异常
├── sv/                   # parser / filter / index / query / matrix
├── pangenome/            # fasta / diamond / rbh / og / orthofinder / association
├── integrations/         # probe（可执行文件探测）+ syri / diamond / hmmer / mafft / orthofinder
└── visualization/        # layout / genome / heatmap / stats / export
```

## 开发约束（来自任务书）

1. 不修改原 R 项目、不修改线上服务器；
2. 不删除既有文件与数据库；新库只写独立目录；
3. 不根据函数名推测算法，必须读源码；无法确认的口径记录并暂停；
4. CLI 与未来 GUI 调用同一套 Core，不重复实现算法；
5. 关键算法必须有测试；黄金结果不得为通过测试而修改。

## 数据来源

- R 版源码：`D:\syri\syri_suite`（只读参照）
- 示例库：`D:\syri\syri_suite\db\gene_browser.db`（268 MB，只读打开，不复制）
- 全量库（R 版）：`D:\syri\syri_suite\db\gene_browser.full.db`（3.8 GB，15 样本，全量比对基准）
- 全量库（Python 版）：`db/gene_browser.full.db`（3.8 GB，`build-db` 生成，与上者同口径）
- SYRI 输出：`D:\syri\syri_out\*.out`（15 个样本，6.6 GB，只读）
- 参考注释：`D:\syri\syri_out\Bna_ZS11.gff3`（120 MB）

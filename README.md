# PanVariome

**泛基因组 × 结构变异的一体化分析平台**

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![Shiny](https://img.shields.io/badge/Shiny-bslib-447099?logo=rstudio&logoColor=white)
![SQLite](https://img.shields.io/badge/index-SQLite-003B57?logo=sqlite&logoColor=white)
![i18n](https://img.shields.io/badge/UI-%E4%B8%AD%E6%96%87%20%7C%20English-2ea44f)

*Pan*（泛基因组）+ *Variome*（变异组）——同一个平台回答两个问题：

- **基因组之间哪里不一样？** SYRI 比对结果 → INS / DEL / INV / DUP / TRANS，配套看板、类型统计、基因查询、结构对比；
- **基因内容哪里不一样？** OrthoFinder 的 OG 矩阵 → Core-Pan 曲线、拷贝数热图、OG × 性状关联、单 OG 检索。

原名 SYRI Suite，2026-11 更名；目录名与环境变量仍沿用 `syri_*`。

![总览](syri_suite/docs/figures/Fig1_syri_suite_overview.png)

## 两个模块

| 模块 | 输入 | 产出 | 交互视图 |
|---|---|---|---|
| **结构变异** | SYRI 的 `.out`（+ 可选 GFF3 注释） | SQLite 索引库 → 类型统计、长度分布、共有 SV、基因窗口计数 | 7 个（文件与扫描 / 总看板 / 类型统计 / 可视化 / 基因查询 / 变异明细 / 基因注释） |
| **泛基因组** | OrthoFinder 的 GeneCount + `trait.txt`（+ 可选蛋白 FASTA） | OG 矩阵 → 占据率分类、累积曲线、拷贝数、关联检验 | 8 个（同源推断 / 数据 / 组成 / Core-Pan / 拷贝数 / 多状态关联 / 双状态关联 / 单 OG 检索） |

所有图都能导出 PNG / PDF / SVG / CSV。

## 两个版本

两版**同一套业务代码、用途不同**，目录互不引用：

| | [`syri_online/`](syri_online/) 在线版 | [`syri_suite/`](syri_suite/) 本地版 |
|---|---|---|
| 访问方式 | 浏览器，无需安装 | 本机，可离线 |
| 数据 | 自带 15 个油菜基因组的预建索引 | 相同数据，随包分发 |
| 用户自己的 SV 数据 | ✗（4 个只读视图） | ✓ 上传 `.out` 即建临时索引（7 个视图，含基因组间基因模型对比） |
| 同源推断 | 远程 OrthoFinder 服务 | 本机 orthologr + DIAMOND2 |
| 界面语言 | English | 中文 / English 可切换 |
| 计算位置 | 服务器 | 全部在本机 |

在线版已经部署好，可以直接打开：**<https://bpmdb.info/PanVariome/>**
（2026-11-26 起由 `/online/` 更名，旧地址会自动 301 跳转过去；当前未开登录验证。）

![本地版界面](docs/screenshots/local-landing.png)

<sub>本地版首页：左边筛变异类型与长度，右边「载入示例数据 / 上传自有数据 / 分析索引」三张卡片。</sub>

## 快速开始

```r
install.packages(c("shiny", "bslib", "DT", "ggplot2", "ggiraph", "patchwork",
                   "scales", "data.table", "DBI", "RSQLite", "shinyFiles"))
```

```bat
:: Windows：双击即可，脚本会自己找 Rscript
syri_suite\start.bat
```

```bash
# 或命令行（两版相同，默认 7800 端口）
cd syri_suite && Rscript run_app.R        # 本地版
cd syri_online && Rscript run_app.R       # 在线版（依赖少一个 shinyFiles）
```

打开 <http://127.0.0.1:7800>，点「载入示例数据（油菜 15 个基因组）」，约 1 秒后所有页签可用。

> 首次运行若报 `invalid input found on input connection`，是 R 的 locale 不是 UTF-8：源码里的中文注释需要 UTF-8 读取。设置 `LANG=en_US.UTF-8`（Linux/macOS）或直接用 `start.bat`（走 cmd，locale 正常）即可。

## 数据口径

索引库是**裁剪版**，页面上也会如实交代：

```
保留 type IN (DEL, INS, DUP, INV, TRANS) 且 len >= 10
```

| 表 | 行数 |
|---|---|
| `sv` | 902,841（全量 32,471,912，剔除约 31,569,071） |
| `sv_detail` | 1,578,598（全量保留，结构对比要用） |
| `gene` / `cds` / `utr5` / `utr3` | 100,919 / 526,075 / 29,204 / 26,304 |

因为剔掉了 96% 的小变异，示例数据的 SV 密度只有全量约 1/36，所以载入示例时基因查询的侧翼窗口会**自动放宽到 20 kb**。要全量口径就用自己建的库。

## ⚠️ 数据库不入库

`db/` 没有随仓库分发——索引库远超 GitHub 单文件 100MB 上限（本地裁剪库 268 MB，全量 3.8 GB；在线版 139 MB）。缺了它页面能开，但「已有数据」相关视图是空的。

两种补法：

```bash
# 1) 用自己的数据建库：把 SYRI 的 .out 与 GFF3 放到 syri_out/，然后
Rscript syri_suite/scripts/index_build.R

# 2) 重建示例库（口径与在线版一致）
python syri_suite/scripts/build_demo_db.py
```

只做泛基因组分析的话不用管：`data/pangenome/` 里的示例 GeneCount 与性状表已随仓库提供，开箱可用。

## 仓库结构

```
.
├── syri_suite/                 本地版
│   ├── global.R                配置与路径解析（GB_* 环境变量）
│   ├── ui.R / server.R         界面与服务端
│   ├── R/
│   │   ├── syri_io.R, syri_gff.R, syri_plot.R     解析与绘图
│   │   ├── gb_util.R, query.R, gb_plot.R, gb_shared.R   结构变异视图
│   │   ├── pg_utils.R, pg_plots.R, pg_module.R    泛基因组
│   │   └── og_local.R, og_family.R, og_adapter.R  同源推断
│   ├── data/                   示例数据（基因矩阵、性状表、参考注释）
│   ├── docs/                   设计文档、用户手册、外部工具清单、总览图
│   ├── scripts/                建库、测试、打包
│   └── tests/                  testthat + 端到端脚本
├── syri_online/                在线版（同构，无 upload_index.R）
└── docs/screenshots/           README 用图
```

## 环境变量

| 变量 | 默认 | 说明 |
|---|---|---|
| `GB_PORT` / `GB_HOST` | `7800` / `127.0.0.1` | 监听地址 |
| `GB_NO_BROWSER` | 空 | 置 1 则不自动开浏览器 |
| `GB_DB_PATH` | `db/gene_browser.db` | 索引库位置 |
| `GB_DATA_DIR` | `../syri_out` | 上传数据时的默认浏览目录 |
| `PG_DATA_DIR` | `data/pangenome` | 泛基因组示例数据目录 |

## 外部工具

SYRI、OrthoFinder、DIAMOND、HMMER、MAFFT 等**不随仓库分发**（可执行文件已在 `.gitignore` 里排除）。前两者需要单独安装；HMMER 3.4 与 MAFFT 7.526 的 Windows 打包方案见 `docs/`。版本要求与 SHA256 见
[`docs/external_tools.md`](syri_suite/docs/external_tools.md) 与
[`docs/PanVariome_External_Tools_SHA256.md`](syri_suite/docs/PanVariome_External_Tools_SHA256.md)。

R 侧唯一的额外依赖是 `orthologr`（CRAN 上没有）：

```bash
Rscript syri_suite/scripts/install_orthologr.R
```

## 开发与测试

```bash
Rscript syri_suite/scripts/run_all_tests.R              # 单元 + 端到端
python syri_online/tests/cdp_smoke.py http://127.0.0.1:7800/ --shots shots/   # 无头浏览器逐页取证
```

`cdp_smoke.py` 只依赖标准库（自己实现了极简 WebSocket 客户端），会对每个页签检查表格行数、SVG 数量、图片是否解码成功，并汇总 console error。

## 配置与密钥

`config/orthofinder.json`、`deploy/og_api/config.json` 含服务器地址与访问令牌，**不入库**。仓库只保留 `*.example.json` 模板，使用时复制改名再填值。

## 许可

尚未附许可证文件，默认保留所有权利。要开源分发需先确定条款（MIT / Apache-2.0 / GPL-3.0 差异较大）。

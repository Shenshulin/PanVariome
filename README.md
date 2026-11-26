# PanVariome

*Pan*（泛基因组）+ *Variome*（变异组）——一个 R Shiny 平台，做两件事：

- **结构变异分析**：SYRI 基因组比对结果 → INS / DEL / INV / DUP / TRANS，配套数据总看板、类型统计、基因查询、结构对比；
- **泛基因组分析**：OrthoFinder 的 OG 矩阵 → Core-Pan 曲线、拷贝数热图、OG × 性状关联、单 OG 检索。

本仓库收录该平台的两个发行版本，**源码级一致、用途不同**：

| 目录 | 版本 | 定位 | 界面语言 | 上传自有数据 |
|---|---|---|---|---|
| [`syri_suite/`](syri_suite/) | 本地版 | 单机运行，面向自己的数据 | 中文 / English 可切换 | 支持 |
| [`syri_online/`](syri_online/) | 在线版 | 公网部署，浏览器直接访问 | English | 不支持（只读索引） |

两版目录**互不引用**；公共逻辑（`pg_*` / `og_*` / `gb_*` 三个前缀的 R 文件）改动需要两边同步。

## 快速开始（本地版）

需要 R 4.x（开发与测试环境为 R 4.6.0），并装好下列包：

```r
install.packages(c("shiny", "bslib", "DT", "ggplot2", "ggiraph", "patchwork",
                   "scales", "data.table", "DBI", "RSQLite", "shinyFiles"))
```

然后：

```bat
:: Windows
双击 syri_suite\start.bat
```

```bash
# 或用命令行
cd syri_suite && Rscript run_app.R     # 默认 http://127.0.0.1:7800
```

在线版同理，只是依赖少一个 `shinyFiles`，且没有上传入口：

```bash
cd syri_online && Rscript run_app.R
```

## ⚠️ 数据库不随仓库分发

`db/` 目录**没有**入库，因为索引库远超 GitHub 单文件 100MB 上限（本地版全量 268MB，含备份共 14GB；在线版裁剪库 139MB）。缺了它页面能打开，但「已有数据」相关的看板会是空的。

两条路补上：

1. **自己构建**（推荐）：把 SYRI 的 `.out` 与 GFF3 放到 `syri_out/`，执行
   `Rscript scripts/index_build.R`；示例库可用 `python scripts/build_demo_db.py` 生成。
2. **只跑泛基因组分析**：`data/pangenome/` 里的示例 GeneCount 与 `trait.txt` 已随仓库提供，两个页签中的泛基因组部分开箱可用。

`syri_suite/data/demo/Bna_ZS11.gff3.gz`（12MB，参考注释）随仓库提供，本地版的示例模式靠它。

## 仓库结构

```
.
├── syri_suite/                 本地版
│   ├── global.R                配置与路径解析（GB_* 环境变量）
│   ├── ui.R / server.R         界面与服务端
│   ├── R/                      公共逻辑：gb_*（结构变异）、pg_*（泛基因组）、og_*（OG）
│   ├── data/                   示例数据（泛基因组矩阵 + 参考注释）
│   ├── docs/                   设计文档、用户手册、外部工具清单
│   ├── scripts/                索引构建、测试、打包
│   └── tests/                  testthat + 端到端脚本
└── syri_online/                在线版（结构相同，无 upload_index.R）
```

## 外部工具

SYRI、OrthoFinder、DIAMOND、HMMER、TBtools 等第三方程序**不随仓库分发**（可执行文件已在 `.gitignore` 中排除）。版本要求与校验值见 [`syri_suite/docs/external_tools.md`](syri_suite/docs/external_tools.md) 与 [`PanVariome_External_Tools_SHA256.md`](syri_suite/docs/PanVariome_External_Tools_SHA256.md)。

## 配置与密钥

`config/orthofinder.json`、`deploy/og_api/config.json` 含服务器地址与访问令牌，**不入库**；仓库里只保留 `*.example.json` 模板，使用时复制改名再填值。

## 许可

仓库尚未附许可证文件。在补充之前，默认保留所有权利；如需以开源方式分发，请先确定许可条款（如 MIT / Apache-2.0 / GPL-3.0）。

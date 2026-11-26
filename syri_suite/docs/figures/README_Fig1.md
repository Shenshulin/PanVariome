# Figure 1 · PanVariome overview

## Figure caption (English, for submission)

**Figure 1. Overview of PanVariome, an integrated framework for structural
variation and pangenome analysis.** (**a**) Analysis workflow. Two independent
modules share one interactive front end. The structural variation (SV) module
takes SYRI whole-genome alignment output (`.out`) together with a GFF3
annotation, filters it to five SV classes of at least 10 bp, and builds a
compact SQLite index that is queried at run time; the pangenome module takes an
OrthoFinder `Orthogroups.GeneCount.tsv` table with a trait table, or the protein
FASTA of a gene family that is clustered de novo into orthologous groups (OGs)
by reciprocal best hits. Both modules end in interactive views whose figures and
tables are exportable as PNG, PDF, SVG or CSV. (**b**) The seven SV views and
the eight pangenome views, matching the tab layout of the interface.
(**c**) The two editions of the same code base. The online edition runs in a
browser against a pre-built index of 15 *Brassica napus* genomes and performs
homology inference on a remote OrthoFinder server; the standalone edition adds
upload of user SV data and gene-model projection, and runs all computation,
including homology inference with orthologr and DIAMOND2, on the local machine.
RBH, reciprocal best hit; OG, orthologous group; SV, structural variant; CI,
confidence interval. † Standalone edition only.

## 图注（中文对照，供正文引用时参考）

图 1　PanVariome 总体框架。(a) 分析流程：结构变异模块与泛基因组模块共用同一套交互界面；
前者以 SYRI 比对结果与 GFF3 注释为输入，筛选五类 ≥10 bp 的结构变异并建立 SQLite 索引，
后者以 GeneCount + 性状表或基因家族蛋白序列为输入，用双向最佳命中推断同源群；两条流程
最终都汇聚到可导出 PNG/PDF/SVG/CSV 的交互视图。(b) 两个模块共 15 个分析视图，与界面
页签一一对应。(c) 同一份代码的两种发行形态：在线版面向浏览器、使用预建索引与远端
OrthoFinder；本地版增加自有数据上传与基因结构投影，全部计算（含 orthologr + DIAMOND2
同源推断）在本机完成。

## 文件

| 文件 | 用途 |
|---|---|
| `Fig1_syri_suite_overview.svg` | 矢量源文件，可在 Illustrator / Inkscape 里改字改色 |
| `Fig1_syri_suite_overview.pdf` | 投稿用矢量图，183 × 182 mm，字体以子集内嵌 |
| `Fig1_syri_suite_overview.png` | 600 dpi 预览 / 投稿系统的位图通道 |
| `_fig1_print.html` | PDF 与 PNG 的渲染载体（`@page` 定死 183 × 182 mm） |

## 重新生成

```bat
python scripts\make_fig1_overview.py          :: 只重写 SVG + HTML
:: 然后用 Chrome 导出（两条命令，路径按需改）
"C:\Program Files\Google\Chrome\Application\chrome.exe" --headless=new --no-pdf-header-footer ^
  --print-to-pdf="docs\figures\Fig1_syri_suite_overview.pdf" ^
  "file:///D:/syri/syri_suite/docs/figures/_fig1_print.html"

"C:\Program Files\Google\Chrome\Application\chrome.exe" --headless=new --hide-scrollbars ^
  --force-device-scale-factor=6.25 --window-size=692,688 ^
  --screenshot="docs\figures\Fig1_syri_suite_overview.png" ^
  "file:///D:/syri/syri_suite/docs/figures/_fig1_print.html"
```

坐标全部以毫米为单位、原点在左上角，改位置直接改脚本里的数字即可。
文字不会自动换行，改标签后请看一眼 PNG，确认没有溢出方框。

示意图全部是脚本里的矢量线条（没有位图），可在 Illustrator 里直接改色改线宽：
- 四个阶段图标：`ic_align`（两条基因组比对，下方带缺失）、`ic_filter_index`（漏斗+数据库）、
  `ic_chrom_sv`（带 G 显带的染色体 + 缺失刻度/插入箭头）、`ic_dashboard`（应用窗口）、
  `ic_table`、`ic_network`（RBH 图）、`ic_heatmap`、`ic_curve`。
- 视图清单的小图标集中在 `m_*` 一组，统一 3 mm 尺寸、同一线宽。
- **SVG 的 y 轴向下**：画箭头/柱子时 `cy + n` 是往下，`cy - n` 是往上，初版上传图标就画反过。

## 与代码的一致性

- 结构变异模块的 7 个视图对应 `ui.R` 里 `.mode_b` 的 7 个 `nav_panel`；
  在线版只有其中 4 个（Dashboard / Type statistics / Gene query / SV details）。
- 泛基因组模块的 8 个视图对应 `R/pg_module.R` 里的 8 个 `nav_panel`，两版一致。
- 同源推断引擎：本地 `orthologr + DIAMOND2`（`R/og_local.R`），在线远端 OrthoFinder
  （`R/og_task.R`，`OG_ENGINE=remote`）。
- 索引口径：`type IN (DEL, INS, DUP, INV, TRANS)` 且 `len >= 10`，见
  `scripts/build_demo_db.py` 与 `syri_online/scripts/build_online_db.py`。

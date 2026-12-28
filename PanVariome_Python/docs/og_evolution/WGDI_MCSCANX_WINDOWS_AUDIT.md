# WGDI + MCScanX Windows 原生集成可行性审计

> 范围：只审计 WGDI 与 MCScanX；未修改任何源码、GUI、Runtime、B1/B2、R/Shiny 与在线版；未安装、未下载任何软件；未删除/移动/重命名文件。
> 审计日期：2026-12-06　项目：`D:/syri/PanVariome_Python`
> 结论标注：**[实测]** = 本机真实编译/运行验证；**[源码]** = 阅读官方源码/文档推断；**[未验证]** = 当前无法验证。

---

## 1. WGDI 版本与官方来源

| 项 | 内容 | 依据 |
| --- | --- | --- |
| 名称 | WGDI (Whole-Genome Duplication Integrated analysis) | [源码] |
| 版本 | **0.75**（`setup.py` 中 `version="0.75"`；`run.py` 中 `-v` 输出版本 0.75） | [源码] |
| 仓库 | `https://github.com/SunPengChuan/WGDI`（文档另指向小写 `wgdi`） | [源码] |
| 文档 | `https://wgdi.readthedocs.io/en/latest/` | [源码] |
| 许可 | BSD | [源码] |
| 发布渠道 | PyPI `pip install wgdi` / Bioconda / GitHub | [源码] |
| 引用 | Sun P. et al. (2022) Mol. Plant 15(12):1841-1851 | [源码] |

本机状态：`pip show wgdi` → **未安装**；`D:/` 下未找到 WGDI 源码目录。因此 **WGDI 没有任何真实运行结果**，本报告关于其行为均为源码/文档推断。

## 2. WGDI Windows 兼容性

| 检查项 | 结论 | 依据 |
| --- | --- | --- |
| 官方声明支持 Windows | **是**（Installation 页明确 “can be deployed in Windows, Linux, and Mac OS”；conf.ini 示例给出 `C:/bio/mafft-win/mafft.bat`、`yn00.exe` 等 Windows 路径） | [源码] |
| Python 3.12.10 | **官方已适配**：CHANGELOG 0.7.1 “compatible with version 3.12”；本地解释器为 3.12.10 | [源码] |
| Linux 专用命令/路径 | 未发现硬编码 `/usr/bin` 之外的依赖；`main()` 用 `os.path` 处理路径；外部工具路径全部来自 `conf.ini` | [源码] |
| 其他 Windows 风险 | ① `-icl` 的 `process` 参数使用多进程，Windows 为 spawn 模式，打包后必须 `freeze_support()` 或走独立子进程；② `wgdi` 的 `run.py` 直接 `parse_args()` 读取 `sys.argv`，不能直接在 GUI 进程内调用（会与 GUI 参数冲突） | [源码][未验证] |

## 3. WGDI 依赖清单

**Python 包（setup.py `install_requires`）**：

```
pandas>=1.1.0, numpy, biopython, matplotlib, scipy, tabulate
```

本机 Python 3.12.10 现有：`numpy 2.4.4`、`pandas 3.0.2`、`matplotlib 3.10.8`；**缺少 `scipy`、`biopython`、`tabulate`**。
注意：pandas 3.0 是否兼容 wgdi 0.75 **未验证**（wgdi 只声明 `>=1.1.0`，其代码是否使用已移除 API 未逐行审计）。

**外部程序（按功能按需）**：

| 外部工具 | 用途 | 本机状态 |
| --- | --- | --- |
| MAFFT 或 MUSCLE | `-ks` 蛋白比对 | 未安装 |
| PAL2NAL (`pal2nal.pl`) | 蛋白比对转密码子比对（Perl 脚本） | 未安装；本机有 Cygwin Perl 5.42 |
| PAML `yn00` | Ka/Ks 计算 | 未安装 |
| IQ-TREE | `-at alignmenttrees`（可选） | 未安装 |
| BLAST+/DIAMOND | 生成 `.blast`（m8 格式） | **DIAMOND 2.1.8 已随成品打包** |

## 4. WGDI 调用方式

- **官方 CLI**：`wgdi -icl collinearity.conf`、`wgdi -bi blockinfo.conf`、`wgdi -ks ks.conf`、`wgdi -pc polyploidy_classification.conf` 等。`run.py` 用 `argparse` 解析 `sys.argv`，并检查 conf 路径是否存在（不存在直接退出 0）。
- **Python API（源码可调用）**：每个子功能是一个类，`wgdi.base.load_conf(conf, name)` 读取配置后 `类(options).run()` 执行，例如 `wgdi.run_colliearity.mycollinearity`、`wgdi.block_info.block_info`、`wgdi.ks.ks`、`wgdi.polyploidy_classification.polyploidy_classification`。
- **与 GUI 集成建议**：不要在主进程直接调 `wgdi.run.main()`（会解析 GUI 参数）；在 `TaskRunner` 提交的任务函数内，通过 `subprocess` 调用一个 **专用 wgdi 子进程入口**（PyInstaller 单独 EXE），或直接 import 上述类并传入 options dict（需自行处理 `cwd` 与多进程）。
- 输出路径：所有 conf 中的 `savefile`/相对路径均相对**当前工作目录**，任务函数必须 `cwd=运行目录`。

## 5. MCScanX 版本与官方来源

| 项 | 内容 | 依据 |
| --- | --- | --- |
| 本地源码 | `D:/BAHD_gene_family/MCScanX-1.0.0`（含 `.cc/.h`、`makefile`、`data/` 样例） | [实测] 目录检查 |
| 版本 | 目录名 1.0.0；README 未写版本号，官方仓库为 `wyp1125/MCScanX` | [源码] |
| 许可 | BSD | [源码] README |
| 官方平台 | README 明确 “All programs are executed using command line options on **Linux systems or Mac OS**”，**未声明 Windows** | [源码] |
| 已有真实产物 | `D:/pan_genome/DupGen_input/Bna_ZS11/` 内已有 `Bna_ZS11.{gff,blast,collinearity,tandem,gene_type,html}`，说明此前在 Linux/WSL 已跑通同一套数据 | [实测] 文件检查 |

## 6. MCScanX Windows 编译可行性（实测）

编译环境：`C:/rtools45/x86_64-w64-mingw32.static.posix/bin/g++.exe`（GCC 14.3.0，MinGW-w64）。本机 PATH 中没有 g++/gcc，需显式加入该目录（其 `as` 汇编器也在该目录）。

| 程序 | 原样编译 | 结论 |
| --- | --- | --- |
| `duplicate_gene_classifier` | **成功**，无修改 | [实测] 生成 `duplicate_gene_classifier.exe`（3,283,379 B） |
| `MCScanX`（主程序） | **失败 1 处**：`msa.cc:292 mkdir(html_fn,S_IRWXU\|S_IRGRP\|S_IXGRP)`，MinGW 的 `mkdir` 只接受 1 个参数 | [实测] |
| `MCScanX`（临时副本改 `mkdir(html_fn);` 后） | **成功**，生成 `MCScanX.exe`（3,299,313 B） | [实测] |

> 说明：补丁只打在 `%TEMP%` 的临时副本中，**没有修改** `D:/BAHD_gene_family/MCScanX-1.0.0`。正式集成需在构建脚本中对源码副本打同一行补丁。

**真实运行（官方 `data/at.gff` + `at.blast`，At 5 条染色体）**：

```
54980 matches imported (40847 discarded)
15 pairwise comparisons
201 alignments generated
Pairwise collinear blocks written to at.collinearity
Tandem pairs written to at.tandem
Writing multiple syntenic blocks to HTML files
...
Done!
```

产物：`at.collinearity` 172,577 B；`at.tandem` 43,659 B；`at.html/`（5 个 html）。
`duplicate_gene_classifier at` 输出 `at.gene_type`，stdout 统计：

```
Singleton 5298；Dispersed 10519；Proximal 1046；Tandem 3011；WGD or segmental 7295
```

以上均为 **[实测]**（Windows 原生，非 WSL）。

## 7. MCScanX 依赖清单

- **构建**：仅需 C++ 编译器（MinGW-w64 即可）+ 标准库；无第三方 C/C++ 库。
- **运行**：无外部依赖；不调用 BLAST/DIAMOND（只读 `.blast` 文件）。
- **下游脚本**（`downstream_analyses/`）含 Perl/Java 工具（`mkCircosInputs.pl`、`dot_plotter.java` 等），本审计未验证；主流程（区块识别 + 重复类型分类）不需要它们。
- Windows 路径：程序以 `prefix` 派生输出文件名，建议 `cwd=任务目录`、prefix 用纯文件名，避免在 prefix 中塞绝对路径（未验证绝对路径前缀行为）。

## 8. MCScanX 调用方式

```bat
MCScanX.exe <prefix> [-k MATCH_SCORE] [-g GAP_PENALTY] [-s MATCH_SIZE] [-e E_VALUE] [-m OVERLAP_WINDOW] [-w OVERLAP_WINDOW] [-b 0|1]
duplicate_gene_classifier.exe <prefix>
```

- 输入：`<prefix>.gff` + `<prefix>.blast`（同目录，prefix 不带扩展名）。
- 输出：`<prefix>.collinearity`、`<prefix>.tandem`、`<prefix>.html/`、`<prefix>.gene_type`。
- 独立调用、无交互；返回码 0 表示成功。

## 9. 两者的输入输出格式

### 9.1 MCScanX（已实测）

| 文件 | 格式 | 样例 |
| --- | --- | --- |
| `<prefix>.gff` | 4 列：`chr  gene  start  end`（也接受 6 列带 strand/order） | `scaffold0020  Bnascaffold0020T0000100ZS  2401  2763` |
| `<prefix>.blast` | BLAST m8 **12 列**（DIAMOND `--outfmt 6` 同列可直出） | `q s 100 257 0 0 1 257 1 257 4.53e-195 533` |
| `.collinearity` | 头部参数 + `## Alignment` 区块，每行 `score,evalue` 与基因对 | 实测 172 KB / 201 区块 |
| `.tandem` | 每行一个串联基因对 | `AT1G01580,AT1G01590` |
| `.gene_type` | `gene<TAB>code`（0 Singleton/1 Dispersed/2 Proximal/3 Tandem/4 WGD） | 实测 5 类计数 |

### 9.2 WGDI（源码/文档）

| 功能 | 输入 | 输出 |
| --- | --- | --- |
| `-d` dotplot | gff1/gff2、lens1/lens2、blast | 点图（png/pdf） |
| `-icl` improved collinearity | gff1/gff2、lens1/lens2、blast（m8，DIAMOND 可用） | `savefile`（collinearity） |
| `-bi` blockinfo | blast、gff1/gff2、lens1/lens2、collinearity、可选 ks | blockinfo CSV（WGD 判定基础） |
| `-ks` | `cds_file`、`pep_file`、`pairs_file`（来自 collinearity）、`align_software=muscle/mafft` | `ks_file`（Ka/Ks 明细） |
| `-bk` BlockKs | lens、blockinfo、ks | Ks 点图 |
| `-pc` polyploid classification | blockinfo、`ancestor_left/top`、`diff`、`classid` | 亚基因组分类 CSV |
| `-k/-ak/-akr/-km` karyotype | ancestor 文件、gff/lens、collinearity | 祖先核型/映射图表 |
| `-p` p-index / `-r` retain | collinearity、blockinfo | 亚基因组分化/保留率结果 |

WGDI 的 `gff` 为 **7 列**：`Chr  Id  Start  End  Direction  Order  Original`；`lens` 为 `Chr  Length  Number`；`blast` 为 m8（文档明确支持 DIAMOND 输出）。

## 10. 与现有 OG 数据结构的衔接

| 现有数据 | 位置/结构 | 对两个工具的用途 |
| --- | --- | --- |
| OG 矩阵 | `panvariome.pangenome.io.OgMatrix`（`mat` = OG × 基因组拷贝数，`genomes` 列表）；`OGDataStore.gene_count` | 仅提供"物种/基因组名"和 OG 层面结果；**两个工具都需要基因级坐标与同源对**，不能只用 OG 矩阵 |
| 蛋白 FASTA | B1 prepared：`genomes/<gid>/prepared/proteins.fasta`（`homology/core/store.py:PREPARED_FILES` 含 `proteins.fasta`、`gene_protein_map.tsv`、`transcript_mapping.tsv`） | 生成 DIAMOND `.blast`；WGDI `pep_file`、`-ks` 输入 |
| GFF3 | `GenomeInput.gff3`（project.json 中每个 genome 的输入路径） | 转换为 MCScanX 4 列 `.gff` 与 WGDI 7 列 `gff` + `lens` |
| CDS | `GenomeInput.dna_fasta`（可选，未提供时 B1 不保存 CDS） | WGDI `-ks` 的 `cds_file`；缺失时 Ks 无法计算 |
| 同源对 | B1 结果 `sequence_hits.tsv` 仅"家族参考 vs 基因组"，非全基因组 all-vs-all | 需另行生成 genome×genome DIAMOND 结果（标准 OG 前置步骤已有能力） |

结论：衔接点是"**基因组级蛋白 + GFF3 + 可选 CDS + DIAMOND all-vs-all**"，OG 矩阵只用于页面展示与基因组名单，不参与两个引擎计算。

## 11. DIAMOND 复用方案

- 成品自带 `PanVariome/external_tools/diamond/diamond.exe`，实测 `diamond version` → **2.1.8**（[实测]）。
- MCScanX 需要 **12 列 m8**；现有脚本 `D:/pan_genome/blast_method/diamond.sh` 只输出 6 列（`qseqid sseqid pident length evalue bitscore`），**不能直接给 MCScanX 用**。需要改为：

```bat
diamond blastp -d target.dmnd -q query.fa --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore -e 1e-5 -k 5 -p N -o prefix.blast
```

- WGDI 的 `blast` 只要 m8，DIAMOND 6 列或 12 列均可（WGDI 默认读前若干列）。
- 复用方式：沿用 `core/toolconfig.bundled_tool_path("diamond")` 的定位逻辑（`external_tools/diamond/diamond.exe`），**不重复打包第二个 DIAMOND**。

## 12. PyInstaller 打包方案

| 组件 | 方案 |
| --- | --- |
| MCScanX | 将 MinGW 编译的 `MCScanX.exe`、`duplicate_gene_classifier.exe` 放到 `PanVariome/external_tools/mcscanx/`；spec 的 COLLECT 后复制步骤照搬 diamond/hmmer；运行时用 `toolconfig`（`TOOL_NAMES` 已含 `"mcscanx"`）定位，`TaskRunner.submit` 内部 `subprocess` 调用 |
| WGDI | ① 作为 Python 包打进 EXE（`collect_all("wgdi")` 收集 `*.conf/*.ini/*.csv` package_data；`hiddenimports` 增加 `scipy`、`biopython`、`tabulate`）；② 因 `wgdi.run.main()` 读 `sys.argv` 且 `-icl` 用多进程，**推荐单独构建一个 `WGDI Runner` EXE**（console，`multiprocessing.freeze_support()`），GUI 用 `subprocess` 调用；③ `conf.ini` 里的 `mafft_path/pal2nal_path/yn00_path` 指向随包工具 |
| 外置工具 | MAFFT（约 50–100 MB）、PAL2NAL（Perl 脚本）、PAML `yn00.exe`（Linux 版由作者提供 Windows 编译版无官方保证）；**已实测缺失**，需单独确认可再分发版本 |
| 资源定位 | 沿用 `core/apppaths.py`：`app_dir()` 放 `external_tools/`，`resource_root()` 取 `_MEIPASS`；不新建第二套目录约定 |
| 任务调度 | 复用 `TaskRunner.submit(fn, **kwargs)` + `signals.progress/message/failed/finished`，不新建调度器 |
| 日志/异常 | 任务函数抛 `PanVariomeError`；GUI 侧沿用 `_on_task_failed` 写 `panvariome_task_errors.log` |

> 注意：本次清理已删除 `PanVariome_Python/build/`，原 spec `build/windows/panvariome_phase1_2_preview_final.spec` 不在本机（已全盘搜索 `*.spec`，无结果）。再打包前必须先恢复 spec；release 内 `dev/orthofinder_windows/runtime` 与 `external_tools/{diamond,hmmer}` 仍在，可作为复制源。

## 13. 优缺点

| | WGDI | MCScanX |
| --- | --- | --- |
| 语言/形态 | 纯 Python 包（CLI + 可 import 类） | C++ 原生 EXE |
| Windows | 官方声明支持；需 Python 依赖 + 外部比对/Ks 工具 | 官方不声明；实测 MinGW 编译（需 1 行 `mkdir` 补丁）后可原生运行 |
| 功能覆盖 | 共线性、Ks 分布、WGD、亚基因组分类、祖先核型（最全） | 共线性区块、串联/片段/近端/分散重复分类（WGD 分类经典工具） |
| 集成成本 | 高：Python 依赖（scipy/biopython/tabulate）、PAML/MAFFT/PAL2NAL、多进程与 argv 处理 | 低：两个 EXE + 输入格式转换；无 Python 依赖 |
| 速度 | 共线性算法比 MCScanX/JCVI 慢（官方 0.5.9 注记） | 快（C++） |
| 输出 | 原生图片/CSV/KS 表，需再解析 | `.collinearity`/`.gene_type` 文本，易解析 |
| 可重复性 | 配置驱动，易复现 | 参数少，易复现 |

## 14. 推荐的集成架构

1. **数据准备层**（纯 Python，复用现有代码）：
   - 从 `project.json` 的 GenomeInput 取 GFF3/蛋白/CDS；
   - 解析 GFF3 → MCScanX `<prefix>.gff`（4 列）+ WGDI `gff`（7 列）+ `lens`；
   - 用 bundled DIAMOND 2.1.8 做 all-vs-all `--outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore`，合并为 `<prefix>.blast`（MCScanX 与 WGDI 共用）。
2. **执行层**：
   - `run_mcscanx_task(ctx, ...)`：`subprocess` 调 `external_tools/mcscanx/MCScanX.exe` + `duplicate_gene_classifier.exe`，解析 `.collinearity/.tandem/.gene_type`；
   - `run_wgdi_task(ctx, ...)`：`subprocess` 调专用 `WGDI Runner`（或 in-process 类调用），依次 `-icl → -bi → -ks → -pc`，解析 CSV/TSV。
   - 两者都通过现有 `TaskRunner.submit` 调度，进度用 `ctx.step`，取消用 `ctx.check`，不新建调度器。
3. **结果层**：
   - 新页签（OG Analysis → "Genome Evolution"）显示：区块表、Ks 分布图、重复类型计数、亚基因组分类表；
   - 结果目录 `<项目>/runs/<run_id>/evolution/`，与 B1/B2 输出分离；
   - 不写入既有 OG 矩阵（只读引用）。
4. **打包层**：`external_tools/mcscanx/` + 可选 `wgdi/` 子 EXE；spec 复制步骤与 diamond/hmmer 一致。

## 15. 真实测试结果与未验证事项

### 15.1 真实验证（本机已执行）

| 项 | 结果 |
| --- | --- |
| MinGW-w64 编译 `duplicate_gene_classifier` | 成功（GCC 14.3.0），生成 3.28 MB Windows EXE |
| MinGW-w64 编译 `MCScanX` | 原样失败于 `msa.cc:292 mkdir`；临时副本改 `mkdir(html_fn);` 后成功（3.30 MB） |
| MCScanX 真实运行（At 样例） | 201 个共线性区块；`at.collinearity` 172,577 B；`at.tandem` 43,659 B；`at.html/` 5 个 |
| `duplicate_gene_classifier` 真实运行 | 输出 `at.gene_type`；Singleton 5298 / Dispersed 10519 / Proximal 1046 / Tandem 3011 / WGD 7295 |
| 既有 Bna 数据产物 | `D:/pan_genome/DupGen_input/Bna_ZS11/` 已有 `.gff/.blast/.collinearity/.tandem/.gene_type/.html`，`.blast` 12 列、`.gff` 4 列 |
| DIAMOND 版本 | `diamond version 2.1.8`（成品自带） |
| 输入数据可用性 | `D:/pan_genome/mcscan_gff` 16 个 4 列 GFF；`gff/`、`pep/`、`cds/`、`all_Bna.cds`、`tair10` 均在 |

### 15.2 未验证（受限）

| 项 | 原因 |
| --- | --- |
| WGDI 任何真实运行 | 本机未安装 wgdi；`scipy/biopython/tabulate` 缺失；按任务约束不安装/不下载 |
| WGDI `-ks`（Ka/Ks） | 缺 MAFFT/MUSCLE、PAL2NAL、PAML `yn00` |
| WGDI 多进程在 PyInstaller 下的行为 | 无法构建验证 |
| pandas 3.0.2 与 wgdi 0.75 兼容性 | 未运行；仅源码依赖声明 `>=1.1.0` |
| `MCScanX` 绝对路径 prefix / 中文路径 / 长路径 | 仅用相对 prefix 验证 |
| `downstream_analyses` 的 Perl/Java 工具 | 未编译/未运行（主流程不需要） |
| spec 重新打包 | `build/windows/*.spec` 已在清理中删除，需先恢复 |

### 15.3 建议的小型测试数据集（设计，未落盘）

- 2 个物种 × 2 条染色体（chr1/chr2），每染色体 20 个蛋白编码基因；
- 每个物种：`sp1.gff3`（标准 GFF3）、`sp1.pep`、`sp1.cds`；
- 转换产物：`sp1.gff`（4 列，MCScanX）、`sp1.wgdi.gff`（7 列）+ `sp1.lens`（WGDI）；
- 同源关系：`sp1.blast`/`sp2.blast` 含自比对与跨物种（12 列 m8）；
- 人工构造：chr1 上 gene05/gene06 为串联重复；gene01–gene10 与另一物种 chr1 gene01–gene10 构成共线区块；chr2 留一段分散重复；
- 命令：
  ```bat
  :: MCScanX（Windows）
  MCScanX.exe demo
  duplicate_gene_classifier.exe demo

  :: WGDI（有安装时）
  wgdi -icl collinearity.conf
  wgdi -bi blockinfo.conf
  wgdi -ks ks.conf
  wgdi -pc polyploidy_classification.conf
  ```
- 验收：MCScanX 应输出 1 个含 gene01–gene10 的区块 + 1 对 tandem（gene05/06）；WGDI blockinfo 应识别同一区块，`-ks` 产出基因对 Ka/Ks 表。

---

## 附：本次审计实际执行的命令（摘要）

```bat
:: 环境
where wgdi / pip show wgdi        -> 未安装
g++ --version                     -> 系统 PATH 无；C:/rtools45/.../g++.exe (GCC 14.3.0) 可用
diamond version                   -> 2.1.8

:: MCScanX（临时目录，未改源码目录）
g++ -O2 struct.cc mcscan.cc read_data.cc out_utils.cc dagchainer.cc msa.cc permutation.cc -o MCScanX.exe
  -> msa.cc:292 mkdir 参数错误
sed 's/mkdir(html_fn,S_IRWXU|S_IRGRP|S_IXGRP);/mkdir(html_fn);/' msa.cc
g++ ... -o MCScanX.exe            -> 成功
./MCScanX.exe at                  -> 201 alignments / at.collinearity / at.tandem
g++ ... duplicate_gene_classifier  -> 成功
./duplicate_gene_classifier.exe at -> at.gene_type（5 类计数）
```

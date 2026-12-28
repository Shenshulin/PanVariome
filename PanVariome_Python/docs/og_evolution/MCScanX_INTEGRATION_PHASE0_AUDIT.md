# MCScanX Integration Phase 0 — 只读审计与恢复方案

> 审计对象：`D:/syri/PanVariome_Python`（未修改任何源码/EXE/Runtime/B1/B2；未安装依赖；未下载软件；未删除/移动/重命名文件）。
> 本阶段仅生成报告，不进入 Phase 1。
> 标注：**[实测]** 本机执行过；**[源码]** 读代码/文档推断；**[未验证]** 当前无法验证。

---

## 1. 当前架构（事实）

### 1.1 代码与分层

| 层 | 位置 | 与 MCScanX 相关的点 |
| --- | --- | --- |
| CLI | `src/panvariome/cli.py`（Typer） | 已有 `b1`、`og`、`homology` 子命令；`panvariome` 入口 |
| GUI 页面 | `src/panvariome/gui/pages/og_analysis.py` | OG 8 个页签：`homology, data, composition, core_pan, heatmap, multi_assoc, two_assoc, single_og` |
| OG 任务面板基类 | `src/panvariome/gui/pages/og_analysis_panel.py` | `OGPageBase`：`_safe_run()` 包 `run()`，异常只进状态栏 |
| OG 同源推理 | `src/panvariome/gui/pages/og_homology_panel.py` | 手工 FASTA / B1 filtered 导入 / OrthoFinder 运行 |
| 任务调度 | `src/panvariome/gui/workers.py` | `TaskRunner(QObject)`：`submit(fn, **kwargs)`，单任务；信号 `busy_changed`、`Task.signals.{progress,message,failed,cancelled,finished}` |
| 工具定位 | `src/panvariome/core/toolconfig.py` | `TOOL_NAMES` 已含 `"mcscanx"`、`"mafft"`；`configured_tool_path`（`%APPDATA%/PanVariome/tools.json`，`PANVAR_CONFIG_DIR` 可覆盖） |
| 随包工具定位 | 同上 `bundled_tool_path()` | **硬编码仅 `diamond`、`hmmsearch`**；`external_tools/<subdir>/<exe>` |
| 资源目录 | `src/panvariome/core/apppaths.py` | `app_dir()`（冻结 = EXE 目录）、`resource_root()`（冻结 = `_MEIPASS`） |
| 外部工具封装 | `src/panvariome/integrations/{diamond,blast,orthofinder*}.py` | DIAMOND 命令、列定义、解析 |
| OG 会话数据 | `src/panvariome/gui/services_og.py` | `OGDataStore`（`gene_count/trait/orthofinder/fasta_inputs/reports` 等），**不落盘** |
| OG 矩阵 | `src/panvariome/pangenome/io.py` | `OgMatrix(mat, genomes, raw, file)`，OG × 基因组拷贝数 |

### 1.2 成品运行时结构（r15）

```
PanVariome_Release/
├── PanVariome/            PanVariome.exe + VERSION.txt
│   ├── _internal/         PyInstaller 6 ONEDIR 依赖
│   ├── dev/orthofinder_windows/runtime/   OrthoFinder Runtime（bin/licenses/logs + 若干 of_runtime_*）
│   └── external_tools/{diamond,hmmer}/
├── PanVariomeCLI/         PanVariomeCLI.exe（无 PySide6）
├── VERSION.txt / README.md / SHA256SUMS.txt / BUILD_MANIFEST.json
```

- DIAMOND：`external_tools/diamond/diamond.exe`，**2.1.8** [实测]。
- HMMER：`external_tools/hmmer/hmmsearch.exe`。
- `runtime` 目录下存在多个 `of_runtime_*` 残留子目录（运行期临时目录被一起复制），属打包清洁度问题，不影响本方案。

### 1.3 任务隔离现状

- B1 每次运行有独立目录：`ProjectPaths.run_root(run_id)`（`runs/B1Batch_*` / `B1Run_*`），内部按 `families/<Family>/<Genome>/` 隔离。
- OG 页面目前**没有 run 目录概念**：结果只在 `OGDataStore`（内存），`og_inputs/` 由 B1 输出目录派生。
- `TaskRunner` 每页面单实例、同一时刻只允许一个任务，避免并发写同一目录。

---

## 2. spec 恢复调查

### 2.1 结论

**无法从 Git 恢复，也无法从回收站恢复；spec 与入口脚本均已永久丢失。**

| 检查 | 结果 |
| --- | --- |
| `git ls-files | grep *.spec` | 无 |
| `git log --all --name-only | grep *.spec` | 无（`D:/syri` 仓库不跟踪 `PanVariome_Python`） |
| 全盘 `find /d/syri -name "*.spec"` | 仅 `dev/orthofinder_windows_poc/.../libgomp.spec`（工具链自带） |
| 回收站 `$I*` 索引解析 | 0 条匹配 `.spec` / `entry_` / `build`（且系统项目录不可读） |
| `release/*.spec` | 成品不含 spec（PyInstaller 不打包构建配置） |
| `BUILD_MANIFEST.json` | 记录 `spec` 路径、`spec_sha256 = de3e8e5e...`、`build_command`、`build_log`（日志已删） |

`entry_gui.py` / `entry_cli.py` / `entry_phase1_2_e2e.py` 也已不在工程根目录。结合 spec 中原脚本相对路径写法，三者原本位于 `build/windows/`，随 `build/` 一并删除。

### 2.2 重建 spec 所需信息（清单，供后续阶段重建；本阶段不重建）

1. **3 个入口脚本**（必须重写）：
   - `entry_gui.py`：调用 `panvariome.gui.app.main()`；带 `multiprocessing.freeze_support()`。
   - `entry_cli.py`：调用 `panvariome.cli.app`。
   - `entry_phase1_2_e2e.py`：内部自检 harness（可不再随分发）。
2. **三个 `Analysis`**（GUI / CLI / E2E）：
   - 共享 `pathex=[src]`、`datas=[(data/examples/module_b, "data/examples/module_b")]`；
   - GUI hiddenimports（从 `BUILD_MANIFEST` 与历史构建推断）：`panvariome.cli`、`panvariome.gui.app`、`matplotlib.backends.backend_agg`、`backend_qtagg`、`plotly*`、OG 页面/服务、B1 charts/services/pages、`integrations.orthofinder_*`、`gui.services_og_windows`；
   - CLI：headless 服务（`services_project_b1*`、`services_og_inputs`、`b1_charts`、`charts`、`backend_agg`），排除 `PySide6` 与 GUI UI 模块；
   - excludes：pytest/IPython/jupyter/sqlalchemy/polars、`PySide6.QtWebEngine*` 等重模块（原 spec 有明确清单）。
3. **COLLECT 之后的复制步骤**：OrthoFinder Runtime → `PanVariome/dev/orthofinder_windows/runtime`；DIAMOND+LICENSE → `PanVariome/external_tools/diamond/`；HMMER+LICENSE → `PanVariome/external_tools/hmmer/`；`VERSION.txt`（根 + `PanVariome/`）。
4. **EXE 选项**：GUI 为 windowed（无控制台），CLI/E2E 为 console；图标/版本资源（若原 spec 有）。
5. **校验依据**：重写后 spec 的 SHA256 应等于 `de3e8e5ef82cb370ca0e68ea6d9e2de1ffa7f15973fed190f4eb27876754b659`，否则说明与原构建不一致（可行但不保证字节级一致）。
6. **运行时资源来源**：`dev/orthofinder_windows/runtime` 仍在工程内；`external_tools/{diamond,hmmer}` 在 `release/B1_MultiFamily_Release/PanVariome/` 下，可作复制源。

> 注：`D:/syri/tools/windows/hmmer` 与原 spec 中引用的 `dist_phase4_4_final/.../diamond.exe` 已在清理中删除；重建 spec 时应改为复制 release 内的副本，避免恢复旧路径。

---

## 3. MCScanX Runtime 方案

### 3.1 源码与实测结论（`D:/BAHD_gene_family/MCScanX-1.0.0`）

| 项 | 结果 |
| --- | --- |
| 许可/来源 | BSD，官方 `wyp1125/MCScanX`；本地源码 1.0.0 |
| 现有二进制 | `MCScanX`、`MCScanX_h`、`duplicate_gene_classifier` 均为 **Linux ELF**（首 4 字节 `7f 45 4c 46`），Windows 不可执行 [实测] |
| MinGW-w64 编译器 | `C:/rtools45/x86_64-w64-mingw32.static.posix/bin/g++.exe`（GCC 14.3.0）；运行时需把该目录加入 PATH（含 `as.exe`） |
| `duplicate_gene_classifier` | **原样编译成功**（3,283,379 B）[实测] |
| `MCScanX` | 原样失败：`msa.cc:292: mkdir(html_fn,S_IRWXU\|S_IRGRP\|S_IXGRP)` 与 MinGW 单参数 `mkdir` 冲突；改 `mkdir(html_fn);` 后编译成功（3,299,313 B）[实测] |
| 依赖 | 仅 Windows 系统 DLL（KERNEL32 + UCRT `api-ms-win-crt-*`），**静态链接 libstdc++/libgcc**；`env -i` 干净环境可直接运行 [实测] |
| 真实运行（At 样例） | 201 个共线性区块；`at.collinearity` 172,577 B、`at.tandem` 43,659 B、`at.html/`；分类器输出 `at.gene_type`（Singleton 5298/Dispersed 10519/Proximal 1046/Tandem 3011/WGD 7295）[实测] |

### 3.2 最小补丁（唯一改动）

文件：`msa.cc`，第 292 行（1.0.0）。

```diff
-        mkdir(html_fn,S_IRWXU|S_IRGRP|S_IXGRP);
+        mkdir(html_fn);
```

- 该函数只创建 HTML 输出目录，权限位在 Windows 无意义。
- **原始归档副本不得修改**：构建脚本应把 `MCScanX-1.0.0/` 源码复制到临时 workdir，打补丁后编译，源码目录保持 2024-12-20 原样。
- `duplicate_gene_classifier` 不包含 `msa.cc`，无需补丁。

### 3.3 正式构建方案

```bat
rem 1) 复制源码到构建 workdir（不触碰原目录）
xcopy /E /I D:/BAHD_gene_family/MCScanX-1.0.0 build\mcscanx_src

rem 2) 打补丁（脚本内字符串替换，幂等）
rem    msa.cc: mkdir(html_fn,S_IRWXU|S_IRGRP|S_IXGRP); -> mkdir(html_fn);

rem 3) 编译（PATH 预先加入 Rtools mingw bin）
set PATH=C:/rtools45/x86_64-w64-mingw32.static.posix/bin;%PATH%
g++ -O2 struct.cc mcscan.cc read_data.cc out_utils.cc dagchainer.cc msa.cc permutation.cc -o MCScanX.exe
g++ -O2 struct.cc dup_classifier.cc read_data.cc out_utils.cc dagchainer.cc cls.cc permutation.cc -o duplicate_gene_classifier.exe

rem 4) 归档到发布树
copy MCScanX.exe, duplicate_gene_classifier.exe -> PanVariome\external_tools\mcscanx\
```

- 产物：两个独立 Windows EXE；无需 DLL 附带（UCRT 为系统组件，Win10/11 自带）。
- 可选：`detect_collinear_tandem_arrays`（下游，本次未验证）不纳入 Phase 1 最小集。

### 3.4 toolconfig 接入

现状（`core/toolconfig.py`）：

- `TOOL_NAMES` **已包含 `"mcscanx"`**，`configured_tool_path("mcscanx")` 可通过 `tools.json` 或 `PANVAR_CONFIG_DIR` 配置；
- `bundled_tool_path()` 的 `bundled` 字典只有 `diamond`、`hmmsearch`，**需要新增一项**：

```python
"mcscanx": ("mcscanx", "MCScanX.exe"),
"duplicate_gene_classifier": ("mcscanx", "duplicate_gene_classifier.exe"),
```

（Phase 1 改动点，本阶段不改。）

- 调用顺序建议：`process.resolve_tool("mcscanx")`（用户配置优先）→ `bundled_tool_path("mcscanx")` → PATH。
- 不新增第二套工具目录约定：统一 `external_tools/mcscanx/`。

---

## 4. DIAMOND 复用方案

### 4.1 现有实现

`src/panvariome/integrations/diamond.py`：

```python
DIAMOND_COLS = (qseqid, sseqid, pident, length, qlen, slen, qcovhsp, evalue, bitscore)
OUTFMT6 = "6 " + " ".join(DIAMOND_COLS)      # 9 列
```

`src/panvariome/integrations/blast.py`：

```python
BLAST_COLS = (qseqid, sseqid, pident, length, qlen, slen, qcovs, qcovhsp, evalue, bitscore)  # 10 列
```

`diamond.read_table()` 对列数做**严格断言**（`len(parts) != len(DIAMOND_COLS)` 抛 `ParseError`）；`to_blast_table()` 再把 9 列映射为 10 列 BLAST 口径。

消费方（不可改默认行为）：

- `homology/family/sequence_search.py`（B1 正/反向搜索，`diamond.read_table` + `to_blast_table`）
- `homology/evidence/diamond_adapter.py`、`diamond_rbh.py`（P6 证据链）
- `homology/family/family_report.py`（报告中的 `blast_columns` 元数据）

### 4.2 MCScanX 所需 12 列

MCScanX 只认 BLAST m8 **12 列**：

```
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
```

`D:/pan_genome/DupGen_input/Bna_ZS11/Bna_ZS11.blast` 实测正是 12 列（[实测] 文件检查），可直接作为格式参照。

### 4.3 兼容式新增（不改 B1/B2）

建议：

1. 在 `integrations/diamond.py` 增加常量与可选参数：

```python
MCSCANX_OUTFMT = ("6 qseqid sseqid pident length mismatch gapopen "
                  "qstart qend sstart send evalue bitscore")

def run_blastp(..., outfmt: str | None = None, out_columns: Sequence[str] | None = None):
    # outfmt=None -> 保持 OUTFMT6（9 列），行为完全不变
```

2. 新增独立读取函数 `read_mcscanx_table(path)`（12 列，不经过 `read_table` 的 9 列断言），避免影响现有 9/10 列解析。
3. 新增 `blast12`/`run_mcscanx_blastp()` 包装（calls `run_blastp(outfmt=MCSCANX_OUTFMT)` + `read_mcscanx_table`）。
4. 现有脚本 `D:/pan_genome/blast_method/diamond.sh` 输出 6 列，**不能**直接给 MCScanX；Phase 2 需按 12 列重跑（或对已有结果补列，但需重新比对以获得坐标列）。

---

## 5. GFF / FASTA / ID 映射方案

### 5.1 现有数据

| 数据 | 事实 |
| --- | --- |
| `genomes/<gid>/prepared/proteins.fasta` | `PREPARED_FILES` 之一（`homology/core/store.py:33`） |
| `gene_protein_map.tsv` | 17 列 = 12 列契约（`Species, Gene_ID, Transcript_ID, Protein_ID, ...`）+ `Genome_ID, Assembly, Subgenome, Annotation_Source, Chromosome` |
| `GenomeInput.gff3` | project.json 中每个基因组的注释路径；`GenomeInput.dna_fasta` 可选 |
| GFF 解析 | `homology/models.py:GffIndex`；`Gene(gene_id, chr, start, end, strand)`、`Transcript(transcript_id, ...)` 可直接产出 4 列坐标 |
| 蛋白 FASTA 头 | `>BnaA01T0000900ZS  locus=...`（**转录本/蛋白 ID `T...`**）[实测] |
| 参考 GFF3 | gene `...G...`，mRNA `...T...`（`Parent=G`）[实测] |
| `D:/pan_genome/mcscan_gff/*.gff` | 16 个 **4 列** GFF，但首列使用 **gene ID `G...`** [实测] |
| `DupGen_input\Bna_ZS11\Bna_ZS11.gff` | 4 列，使用 **transcript ID `T...`**，与同名 `.blast` 的 `qseqid`（`T...`）一致 [实测] |

### 5.2 关键结论（必须遵守）

1. **MCScanX 的 GFF 基因名必须与 `.blast` 的 `qseqid`/`sseqid` 完全一致**；现有可用样例统一用 **Protein/Transcript ID（T…）**；`mcscan_gff` 用的 G… 版本若配 T… 的 blast 会全部失配。
2. 蛋白 FASTA 来自 `prepared/proteins.fasta`，其 ID 即 Protein_ID；DIAMOND 输出的 `qseqid` 即该 ID。因此 **GFF 应用 Protein_ID/Transcript_ID 作为第 4 列**，坐标取对应 gene 的 `chr/start/end`。
3. 不同基因组可能同名（如通用 `AT1G01010`），**合并多基因组时必须加前缀**：`<Genome_ID>|<Protein_ID>`（或 `__`）。实现顺序：
   - 先在合并 FASTA 中改写 header；
   - 用改写后的 FASTA 跑 DIAMOND 12 列；
   - 同步用同一前缀写 4 列 GFF；
   - 输出再按映射表还原（可选）。
4. 染色体名/坐标：直接用 GFF 的 `chr`、`start/end`（1-based closed，MCScanX 接受）；**方向列** MCScanX 4 列格式不使用，若用 6 列格式可写 `strand` + 基因序号；Phase 1 按 4 列实现即可。
5. 校验与报错（建议规则）：
   - `prepared/proteins.fasta` 缺失 → `PanVariomeError("未找到 prepared 蛋白 FASTA：<gid>")`；
   - `gene_protein_map.tsv` 缺失或 `Protein_ID` 重复 → 报错并列出前 5 个冲突；
   - GFF 中找不到某 Protein_ID 的坐标 → 汇总缺失数量，>0 时失败并写 `missing_ids.txt`（不静默丢弃）；
   - 同一 Genome 内 gene 重名 → 失败；
   - 跨 Genome ID 冲突 → 自动前缀，不报错，但写入 `id_map.tsv` 记录。

### 5.3 CDS

`GenomeInput.dna_fasta` 仅在用户提供时存在；B1 prepared 不保存 CDS。WGDI/Ks 属后续阶段，本阶段不实现。

---

## 6. GUI 与 TaskRunner 集成方案

### 6.1 现状

- OG 页 8 个 tab（`TAB_KEYS/TAB_LABELS`），结果存 `OGDataStore`（内存），无 run 目录。
- `TaskRunner.submit(fn, **kwargs)` 返回 `Task`，信号：`progress(done,total,text)`、`message(str)`、`failed(message,trace)`、`cancelled()`、`finished(result)`；同一页面同一时刻只跑一个任务。
- 失败 traceback 写 `<用户日志目录>/panvariome_task_errors.log`（各页面 `_on_failed`）。
- 工具定位：`toolconfig` + `apppaths`；打包资源在 `external_tools/`。

### 6.2 接入建议（Phase 4 实现，本阶段定方案）

1. **新页签**：`TAB_KEYS` 追加 `"evolution"`，标签 `"⑨ Genome Evolution (MCScanX)"`，面板类 `OGEvolutionPanel`（`pages/og_evolution_panel.py`）。
2. **输入**：不依赖 `OGDataStore.gene_count` 的物种名；提供"选择项目/基因组目录"或"从当前 OG FASTA 输入"两种入口，最终都需要 GFF3 + 蛋白 FASTA（+可选 CDS）。
3. **执行**：`TaskRunner.submit(run_mcscanx_task, ...)`；任务函数内部：
   - 建 `<输出根>/<run_id>/mcscanx/`（staging → 原子改名）；
   - 拼 `.gff` + 12 列 `.blast`；
   - `subprocess` 调 `MCScanX.exe`、`duplicate_gene_classifier.exe`（`cwd=run_dir`，捕获 stdout/stderr 写 `logs/`）；
   - `ctx.progress/check` 逐步上报；
   - 解析 `.collinearity/.tandem/.gene_type` 为 DataFrame，写 `summary.json`。
4. **结果**：`OGDataStore.evolution = {"run_id", "dir", "tables", "counts"}`；GUI 展示区块表、串联对、重复类型统计与图；`open outputs` 打开 run 目录。
5. **隔离**：每个任务独立 `run_id`（时间戳+随机后缀）；`TaskRunner` 单任务 + run 目录唯一，保证不并发写同一目录；不新建第二套调度器。
6. **CLI 对齐（可选）**：`panvariome og mcscanx --gff ... --pep ... --out ...`，复用同一任务函数。

---

## 7. 分阶段实施计划

### Phase 1：MCScanX Runtime 与构建配置恢复

| 项 | 内容 |
| --- | --- |
| 修改文件 | `core/toolconfig.py`（`bundled` 增加 mcscanx 两项）；`build/windows/*.spec`（重建） |
| 新增文件 | `build/windows/entry_gui.py`、`entry_cli.py`、`entry_phase1_2_e2e.py`（重建）；`build/windows/mcscanx_build.ps1`（复制源码→补丁→编译→归档） |
| 测试用例 | `tests/test_core/test_toolconfig_mcscanx.py`（bundled 路径解析、缺失返回 None） |
| 验收标准 | `bundled_tool_path("mcscanx")` 指向 `external_tools/mcscanx/MCScanX.exe`；两 EXE 在干净环境可打印 usage；源码归档目录哈希不变 |
| 回滚 | 删除 `external_tools/mcscanx/`、还原 `toolconfig.py`（git 无跟踪，需先备份）；spec 改动可丢弃 |

### Phase 2：全基因组 GFF 与 DIAMOND 12 列 m8

| 项 | 内容 |
| --- | --- |
| 修改文件 | `integrations/diamond.py`（新增 `MCSCANX_OUTFMT`、可选 `outfmt` 参数、`read_mcscanx_table`） |
| 新增文件 | `homology/evolution/inputs.py`（GFF3→4 列、ID 前缀、映射校验）；`tests/test_homology/test_evolution_inputs.py`、`tests/test_integrations/test_diamond_mcscanx_outfmt.py` |
| 测试用例 | ① 2 基因组同名 ID 自动前缀；② GFF 缺 ID 报错并列出；③ 12 列输出列数/顺序断言；④ 现有 9/10 列路径回归（B1 测试全绿） |
| 验收标准 | 用 `D:/pan_genome` 的 2 个 Bna 基因组生成 `.gff/.blast`，行数与 ID 一致；B1 全量测试无回归 |
| 回滚 | 新函数为增量；删除新模块即可；`run_blastp` 默认参数不变 |

### Phase 3：MCScanX 任务执行与结果解析

| 项 | 内容 |
| --- | --- |
| 修改文件 | 无（新增模块） |
| 新增文件 | `gui/services_og_evolution.py`（`run_mcscanx_task(ctx,...)`、`parse_collinearity/parse_gene_type`）；`tests/test_gui/test_og_evolution_service.py` |
| 测试用例 | ① 用仓库 `data/at.*` 样例跑真实 EXE（标记为集成测试，可跳过）；② 解析 201 区块/5 类计数；③ 失败返回码→`PanVariomeError`；④ 中断/取消清理 staging |
| 验收标准 | 在临时目录跑出 `.collinearity/.tandem/.gene_type`；`result` 结构与 `summary.json` 字段固定 |
| 回滚 | 删除 `services_og_evolution.py` 与测试；不影响现有 OG 页 |

### Phase 4：GUI 展示、统计图与报告

| 项 | 内容 |
| --- | --- |
| 修改文件 | `pages/og_analysis.py`（TAB_KEYS/LABELS/builders）；`gui/services_og.py`（`OGDataStore.evolution`） |
| 新增文件 | `pages/og_evolution_panel.py`；`tests/test_gui/test_og_evolution_panel.py` |
| 测试用例 | ① 9 个 tab 存在；② 任务成功后面板显示计数；③ 失败显示错误且不崩；④ run 目录包含 `summary.json` |
| 验收标准 | 手工：选 2 基因组→运行→看到区块表/重复分类；`Open Outputs` 打开 run 目录；其它 8 页不受影响 |
| 回滚 | 移除第 9 个 tab 与面板文件，`TAB_KEYS` 还原 |

### Phase 5：PyInstaller 打包与真实 EXE 验证

| 项 | 内容 |
| --- | --- |
| 修改文件 | `build/windows/*.spec`（复制 `external_tools/mcscanx/`） |
| 新增文件 | 构建验证脚本 `scripts/verify_mcscanx_release.py` |
| 测试用例 | 冻结 EXE 冒烟：运行 `PanVariomeCLI.exe`（含新子命令）与 GUI 启动；真实 2 基因组任务 |
| 验收标准 | 新 release 中 `external_tools/mcscanx/` 两 EXE 可执行；任务在冻结环境跑通；`SHA256SUMS` 覆盖新文件 |
| 回滚 | 保留上一版 release 目录；新 EXE 不替换正式目录直到验收通过 |

---

## 8. 风险与未验证项目

| 项 | 说明 |
| --- | --- |
| spec 与入口脚本重建 | 无 Git/回收站副本；重建后 `spec_sha256` 不会等于 `de3e8e5e...`（除非逐字还原），只能保证行为一致 |
| `runtime` 内 `of_runtime_*` 残留 | 打包会带入运行期临时目录，建议打包前清理（不在本阶段处理） |
| MCScanX 绝对路径 prefix | 仅验证相对 prefix；集成时统一 `cwd=run_dir` 规避 |
| MCScanX 中文/长路径 | 未验证；Windows 路径长度与编码风险仍在 |
| `detect_collinear_tandem_arrays` | 未编译/未验证（不在一期范围） |
| 12 列 DIAMOND 输出对现有消费者影响 | 已设计为新增函数，不改默认；需 Phase 2 回归测试证明 |
| 多基因组 ID 前缀 | 会改变输出中的基因名（带前缀），下游展示/导出需同步；未实现 |
| OG 页无 run 目录 | 需新增约定的 run 目录；与现有 `runs/B1*` 命名空间分开，避免混淆 |
| 未运行 Phase 1 | 本阶段按任务要求停止 |

---

## 附：本次审计实际执行的只读命令（摘要）

```bat
:: spec / 入口
git ls-files | grep ".spec"                     -> 空
git log --all --name-only | grep ".spec"        -> 空
find /d/syri -name "*.spec"                     -> 仅 toolchain/libgomp.spec
ls entry_*.py                                   -> 不存在
cat release/.../BUILD_MANIFEST.json             -> spec 路径/sha/build_command
:: 回收站（$I 解析）                              -> 0 条匹配
:: MCScanX
head -c4 MCScanX                                -> 7f45 4c46 (ELF)
g++ (rtools45 14.3.0) 编译                       -> classifier OK；MCScanX 需 mkdir 补丁
./MCScanX.exe at / duplicate_gene_classifier at  -> 201 区块 / 5 类计数
objdump -p MCScanX.exe | grep "DLL Name"         -> 仅 KERNEL32 + UCRT
env -i ./MCScanX.exe                             -> 正常运行
:: 数据/ID
head Bna_ZS11.pep / gff3 / mcscan_gff / DupGen gff/blast
```

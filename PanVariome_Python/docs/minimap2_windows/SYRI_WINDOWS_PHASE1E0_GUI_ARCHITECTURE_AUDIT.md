# SyRI Phase 1E-0：Minimap2 + SyRI GUI 集成前只读架构审计

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
范围：只读审计。未修改源码、GUI、Controller、Worker、Runtime、spec、EXE、测试或任何历史产物。  
仅新增本报告与 `SYRI_WINDOWS_PHASE1E0_FILE_INVENTORY.md`。

## 0. 基线与证据边界

| 项 | 值 |
| --- | --- |
| Git branch | `main` |
| Git status | 仅存在用户原有的删除记录 `../docs/screenshots/local-landing.png`；本阶段未触碰 |
| 当前项目版本 | `0.17.0a1`（`pyproject.toml` / VERSION） |
| SyRI 后端 SHA256 | `130875d16e07421b31d61a19ce04ce307f09197e48132f0925ceba1f7dea8003` |
| minimap2 后端 SHA256 | `d32fa16873757351fa33f1b23e215e308de83d03c8d88685c11467df3ebe1d6d` |
| SyRI 专项测试 SHA256 | `95f9794e1836960eb2d23dae23fda1810af90abc9b5551eabc95158840b28d18` |
| Phase 1C v2 GUI EXE | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` |
| Phase 1C v2 CLI EXE | `b810b4406000005496e7b19d182ab07381b88bcde525034ff70aeec305bfe4eb` |
| 正式 r29 GUI EXE | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` |

结论均基于源码检查、静态检查和已有真实运行报告；本阶段未启动新的 GUI/Runtime 运行。无法静态确认的项标记为 `NOT VERIFIED`。

## 1. GUI 导航架构

### 1.1 入口

- `src/panvariome/gui/app.py:build_app()`：创建 `QApplication` + `MainWindow`；
- `src/panvariome/gui/app.py:main()`：支持 `--screenshot` / `--page`；
- `src/panvariome/gui/main_window.py:MainWindow`：中央 `QStackedWidget` + 左侧导航树。

### 1.2 导航注册

`src/panvariome/gui/main_window.py:43-71`：

- `NAV_GROUPS` 定义分组和导航项；
- `NAV` 从分组展开为顺序列表；
- `PROJECT_KEYS`（73-76）决定是否在没有项目时禁用导航项。

当前分组：

| 分组 | 页面 |
| --- | --- |
| Project | Project Overview / Genome Management / Genome Preparation |
| Homology Identification | B1 Sequence / B2 Pfam HMM / Unified Homology Results |
| OG Analysis | OG Analysis |
| Genome Evolution | MCScanX Analysis |
| System | Settings / Run Logs |
| Legacy | 概览 / 结构变异 |

回答审计问题：

1. **SV Analysis、OG Analysis、MCScanX 是否同级？**  
   它们是同一 `NAV` 注册体系中的一级导航项，并都放在 `self.pages` 字典中；但分属不同分组：SV 在 `Legacy`（标签“结构变异”），OG 在 `OG Analysis`，MCScanX 在 `Genome Evolution`。`sv` 不在 `PROJECT_KEYS`，`mcscanx` 在，`og_analysis` 不在。

2. **新增页面需要修改哪些导航注册文件？**  
   至少 `src/panvariome/gui/main_window.py`：
   - `NAV_GROUPS` 增加 SyRI 页面项；
   - `self.pages` 增加页面实例；
   - 如页面需要统一退出等待，可在 `self.runners` 增加对应 `TaskRunner`。  
   `NAV` 自动从 `NAV_GROUPS` 展开，无需单独改。

3. **是否可以只新增独立页面而不改现有分析页面？**  
   可以。新增独立页面 + Service/测试即可；不需要修改 SV/OG/MCScanX/B1/B2。

### 1.3 页面注册与生命周期

`src/panvariome/gui/main_window.py:116-127`：

```python
self.pages = {
  "home": HomePage(...), "sv": SvPage(...),
  "og_analysis": OGAnalysisPage(self),
  "mcscanx": MCScanXPage(overview.controller, self),
  "project": overview, **project_pages, "logs": logs_page,
}
for key, _label in NAV:
    self.stack.addWidget(self.pages[key])
```

- `goto()`（281-286）设置当前导航项并调用 `_show_page()`；
- `_show_page()`（288-298）只切换 `QStackedWidget` 索引，更新标签/导航状态；
- `_on_project_changed()`（307-314）目前只主动刷新 `mcscanx`；
- `MCScanXPage.showEvent()` 会在切回页面时刷新项目基因组列表。

新 SyRI 页面应自行处理“项目打开后刷新基因组列表”，可参照 `MCScanXPage.refresh()`/`showEvent()`。

### 1.4 Worker / TaskRunner

`src/panvariome/gui/workers.py:1-150`：

- `TaskContext`：`step(done,total,text)` 进度、`note()` 日志、`check()` + `cancelled` 协作式取消；
- `TaskSignals`：`finished/failed/cancelled/progress/message`；
- `Task`：`QRunnable`，运行 `fn(ctx, **kwargs)`，异常分类上报；
- `TaskRunner`：页面级单任务队列，同一时刻只允许一个任务；`submit()` 延迟一拍启动以便信号先连接；`cancel()` 只设置协作式取消标志；`wait()` 退出前等待线程池。

回答：

4. **长时间阻塞任务**：支持，必须走 `TaskRunner`，不能在主线程跑 minimap2/SyRI。  
5. **进度/日志/错误回调**：支持，见 `TaskContext.progress/message` 与 `TaskSignals.failed(...)`。  
6. **页面切换后任务是否继续**：继续。页面只是 `QStackedWidget` 子页，切换不销毁任务；`NOT VERIFIED`：窗口关闭时 page-local runner 是否完整等待（MCScanX 自建 runner，未在 `MainWindow.runners` 字典中）。  
7. **取消机制**：只有协作式 `ctx.cancelled`；对外部进程没有真正 kill，除非任务函数主动检查并清理。SyRI 后端有自己的 timeout 进程树清理，但 GUI Cancel 尚未接入。  
8. **并行两个 SyRI 任务**：不建议。每个 `TaskRunner` 单任务；若不同页面各自 runner 仍可并行。后端 staging 使用 UUID 临时目录并在提交前复查冲突，不同输出目录可并行，同输出目录会拒绝覆盖。  
9. **统一任务状态/结果目录**：没有 SyRI 专用项目级任务历史和 run_id 注册表；MCScanX/B1 有各自运行目录。SyRI 当前由调用方指定 `out_dir`，结果写入其中。新页面需要自己维护任务状态和结果路径。

## 2. Genome Collection 原始 DNA FASTA 数据模型

### 2.1 持久化

`src/panvariome/homology/core/models.py:70-105`：

- `GenomeInput.dna_fasta` 字段存在；
- `to_dict()` 保存 `str(self.dna_fasta)`；
- 批量导入时 `services_project.py:_batch_paths()` 使用 `Path.resolve()`，因此保存的是**绝对路径**；
- `genome_id` 唯一，可通过 `GenomeCollection.get()`（159-168）定位。

`src/panvariome/gui/services_project.py:201-215`：

- `open_project()` 检查 `gff3/dna_fasta/protein_fasta` 路径是否存在；
- 缺失时抛 `PanVariomeError("项目输入文件引用无法解析...")`；
- 注意：**不检查 `cds_fasta`**。

`src/panvariome/gui/services_project.py:530-552`：

- `project_snapshot()` 只返回 `dna_fasta` 的 `FILE_EXISTS/FILE_MISSING` 状态，不返回真实路径。

回答 B1：

| 问题 | 结论 |
| --- | --- |
| 原始 DNA 路径是否保存 | 是，`GenomeInput.dna_fasta` |
| 绝对/相对 | 绝对路径（批量导入时 resolve） |
| 重开项目后恢复 | 是，`open_project()` 读取 `project.json` |
| 源文件移动/重命名 | `open_project()` 报明确错误；`project_snapshot()` 显示 `FILE_MISSING` |
| 按 Genome_ID 定位 | 可以，模型 `GenomeCollection.get()`；Controller 没有专用 getter，但 `controller.open_project()["project"]["genomes"]` 可取完整列表 |

### 2.2 获取接口现状

现有能力：

- `ProjectController.open_project()`（controller.py:40-44）：返回完整 project dict，含 `dna_fasta` 路径；
- `ProjectController.snapshot()`（53-56）：只返回状态 VM；
- `services_project.validate_genome()`（254+）：校验单个 genome 输入；
- `validator.validate_genome_input()`（127-181）：检查文件存在、非空、FASTA 重复 ID 等。

没有现成接口：

- 按 Genome_ID 直接返回原始 DNA 路径；
- 批量返回“可用于 SyRI 的 DNA FASTA 列表”；
- 原始 FASTA 的 SHA256 / 文件大小；
- 把这些封装成 GUI 下拉数据源。

建议新增 Service 层适配（不改 Genome 模型）：

```
list_project_dna_fastas(controller) -> [{genome_id, path, exists, bytes, sha256?, status}]
```

### 2.3 与 Preparation 的关系

Genome Collection 原始输入：

```
DNA FASTA / Protein FASTA / GFF3 / CDS FASTA(optional)
```

Preparation 产物：

```
proteins.fasta / gene_protein_map.tsv / transcript_mapping.tsv /
input_validation.json / preparation_report.json / cds.fasta(optional)
```

`src/panvariome/integrations/syri.py:502+` 的 `run_syri_from_fasta()` 直接接收 reference/query FASTA，不读取 preparation 产物。  
因此 **SyRI 可以直接读取 Genome Collection 原始 DNA FASTA，完全绕过 Preparation**。不依赖 proteins.fasta、CDS、GFF3、gene_protein_map.tsv。

### 2.4 项目外部 FASTA

现状：

- 项目内 B1/MCScanX 页面已有 `PathPicker` / `QFileDialog` 使用先例；
- 没有 SyRI 页面，也没有项目外部 FASTA 的持久注册表；
- 外部 FASTA 不应写入 Genome Collection；
- 若需要项目重开后恢复任务，应保存任务级输入配置（路径 + SHA + 状态），而非创建假的 Genome 记录。

建议：外部 FASTA 作为本次任务输入，不写入 Genome Collection；任务历史保存输入快照元数据。

## 3. SyRI 后端真实调用链

源码：`src/panvariome/integrations/syri.py`（Phase 1D-2 加固版）。

### 3.1 实际接口

| 函数 | 行号 | 签名/返回 |
| --- | --- | --- |
| `locate_syri_runtime` | 76 | `(runtime_root=None) -> SyriRuntimeInfo` |
| `verify_syri_runtime` | 117 | `(runtime_root=None) -> dict`（锁/全文件 SHA/版本） |
| `check_syri_runtime` | 165 | `(runtime_root=None, minimap2=None) -> dict` |
| `get_syri_version` | 187 | `(runtime_root=None) -> str` |
| `validate_syri_outputs` | 271 | `(out_dir, prefix="sample") -> dict` |
| `run_syri_paf` | 440 | `(paf, reference, query, out_dir, *, prefix="sample", log_name="syri.log", runtime_root=None, timeout=None, overwrite=False) -> dict` |
| `run_syri_from_fasta` | 502 | `(reference, query, out_dir, *, preset="asm5", threads=1, prefix="sample", runtime_root=None, minimap2=None, timeout=None, overwrite=False) -> dict` |

`minimap2_runtime.py`：

- `locate_minimap2()`（57）
- `verify_minimap2()`（67）
- `build_minimap2_command()`（105）
- `run_minimap2_version_check()`（148）

### 3.2 参数与返回

默认值：

- `preset="asm5"`；
- `threads=1`（GUI 应显式给用户设置，建议默认 4，与已验证 chr4 一致；但后端默认值未改，避免影响算法/参数基线）；
- `--eqx`、`--cs=long` 固定写入 minimap2 命令；
- SyRI 固定 `-F P`；
- `overwrite=False`。

返回对象关键字段：

```
status, command(s), started_at, finished_at, stage_timings,
returncodes, stdout, stderr, outputs, validation,
diagnostics, failure_reasons, warnings, log_files,
reference, query, paf, out_dir, prefix, runtime,
diagnostic_file
```

状态实现（43 行 `RunStatus`）：`SUCCESS / WARNING / FAILED / VALIDATION_FAILED / TIMEOUT`。

FATAL/WARNING 分类：54-59 行 `_FATAL_RE` / `_WARN_RE`，196-199 行 `_classify_stderr()`。

### 3.3 执行与保护

- staging：440+ 的 `run_syri_paf()` 与 502+ 的 `run_syri_from_fasta()` 都创建 UUID 临时目录，成功后 `_commit_files()`（379）原子提交；
- 验证：271 行 `validate_syri_outputs()` 检查 `.out` 字段数、VCF 头/版本、summary 表头；允许零 SV；
- 诊断：失败写 `.syri_diagnostics/*.json`（370）；
- 进程清理：312 行 `_run_process_tree()`，Windows `CREATE_NEW_PROCESS_GROUP`，超时先 `CTRL_BREAK_EVENT`，再用 `taskkill /PID ... /T /F`（339-352）；按 PID 不按进程名；
- 冲突保护：默认拒绝覆盖已有结果；提交前再次检查。

### 3.4 GUI 调用适配

- GUI 可以直接调用后端，但后端是**同步函数**，无 progress callback；只能通过 `TaskRunner` 包裹获得“开始/结束/失败”；
- 建议新增适配层 `services_syri.py`：
  - `list_project_dna_fastas(controller)`；
  - `validate_syri_inputs(reference, query, out_dir)`；
  - `submit_syri_task(runner, ...)`：调用 `run_syri_from_fasta`，进度用粗粒度阶段（minimap2/SyRI/验证/提交）；
  - `result_to_view(result)`：把结构化结果转成表格/摘要数据。

## 4. 输入方案：采用 C 方案

### 4.1 设计

**Reference / Query 各自独立选择来源：**

- `Project Genome`：从 Genome Collection 中筛选 `dna_fasta` 存在的项目基因组；
- `External FASTA`：通过文件选择器选择项目外 `.fa/.fasta/.fa.gz`。

允许：

- Project Genome + Project Genome；
- Project Genome + External FASTA；
- External FASTA + External FASTA。

禁止：

- 自动推断方向；
- Reference/Query 指向同一文件；
- 未经用户确认自动改写 FASTA 标题。

### 4.2 输入校验

建议校验顺序：

1. 路径存在、是文件、可读；
2. 扩展名 `.fa/.fasta/.fa.gz`；
3. 文件非空；
4. 解析 FASTA 头部，至少 1 条记录；
5. 计算大小与 SHA256；
6. `chromosome_matching_diagnostics()` 检查命名对应关系；
7. 纯数字染色体名 → 阻止运行或明确警告（SyRI 会拒绝）；
8. Reference/Query 不让指向同一路径；
9. 输出目录不与输入文件冲突。

### 4.3 回答问题

- **是否需要扩展 Genome 模型？** 不需要。  
- **能否通过现有接口获取 DNA FASTA？** 可以，用 `controller.open_project()` 的 project dict；建议 Service 封装。  
- **外部 FASTA 是否写入 Genome Collection？** 不写入。  
- **项目重开后任务能否恢复？** 当前没有 SyRI 任务历史，不能恢复；需新任务配置/历史机制。  
- **是否保存输入快照？** 建议保存路径、SHA256、大小、染色体摘要；不复制原始 FASTA，除非用户要求。

推荐：**项目内 Genome 只读引用，外部 FASTA 作为独立任务输入，不强行写入 Genome Collection。**

## 5. 独立一级页面设计

建议页名：`Minimap2 + SyRI Analysis`。

区块：

1. **Input Genomes**
   - Reference / Query 来源切换（Project / External）；
   - 下拉或文件选择；
   - 路径、状态、序列数、SHA256；
   - 染色体匹配诊断。

2. **Alignment Parameters**
   - preset：`asm5/asm10/asm20`，默认 asm5；
   - Threads；
   - `--eqx`、`--cs=long` 固定，不在 UI 中关闭；
   - 输出 PAF 路径由输出目录派生。

3. **SyRI Parameters**
   - PAF 输入；
   - `-F P` 固定；
   - Reference/Query FASTA；
   - 输出目录；
   - prefix；
   - timeout。

4. **Run Status**
   - minimap2 / PAF / SyRI / 验证 / 提交；
   - 结构化状态与日志；
   - timeout / fatal 诊断。

5. **Results**
   - `alignment.paf`；
   - `.out/.vcf/.summary`；
   - 日志文件；
   - 诊断 JSON；
   - 简单统计表。

第一版不做复杂可视化、不做批量两两比较。

可行性：**可行**。不需要改 SV/OG/MCScanX/B1/B2。

## 6. Worker 集成建议

- 新建 `TaskRunner`（或加入 `MainWindow.runners`），避免主线程阻塞；
- 任务函数签名 `fn(ctx, **kwargs)`，封装 `run_syri_from_fasta()`；
- `ctx.note()` 上报“minimap2 start / PAF done / SyRI start / validating / committing”；
- `ctx.step()` 粗粒度进度；没有细粒度百分比，不要把不确定进度伪装成精确百分比；
- GUI Cancel 调用 `TaskRunner.cancel()`；但 SyRI 后端没有从 GUI 传入的 cancel 回调，当前只能协作式停止任务函数外的检查；真正进程树终止依赖 backend timeout，不承诺 Cancel 立即杀进程。

## 7. 风险分级

| 等级 | 风险 | 当前是否处理 | 证据/备注 | 建议阶段 |
| --- | --- | --- | --- | --- |
| P0 | 项目重开后 DNA 路径无法恢复 | 部分处理 | `GenomeInput.to_dict()` 保存绝对路径；`open_project()` 检查缺失 | Phase 1E Service 层显示状态 |
| P0 | Reference/Query 方向错误 | 未处理 | 当前无页面；后端只接收参数 | 页面必须显式选择、禁止默认方向 |
| P0 | 冻结态 Runtime 定位错误 | 已处理 | `locate_syri_runtime()` 冻结态仅 external_tools；锁校验 | 保持 |
| P0 | 失败任务覆盖历史结果 | 已处理 | staging + 默认拒绝覆盖 + 提交前复查 | 保持 |
| P1 | 纯数字染色体名 | 部分处理 | `chromosome_matching_diagnostics()` 记录；SyRI FATAL 被捕获 | 页面预检查并阻止 |
| P1 | 输入文件运行中移动 | 未处理 | 无快照机制 | Phase 1E 记录 SHA/大小，必要时快照 |
| P1 | 两个任务同输出目录 | 部分处理 | UUID 临时目录 + 提交前复查；无跨任务全局锁 | Service 层任务锁 |
| P1 | 并发资源竞争 | 部分处理 | TaskRunner 单任务；多个 runner 可并行 | 限制全局单 SyRI 任务 |
| P1 | GUI 关闭/切换页面 | 部分处理 | stack 页面不销毁；page-local runner 退出等待未验证 | runner 纳入 MainWindow.runners |
| P1 | 日志/进度刷新 | 部分支持 | TaskRunner 有信号；后端无 progress callback | 粗粒度阶段进度 |
| P1 | 中文/空格路径 | 后端已验证 | Phase 1D-1 真实验证 | 页面/测试继续覆盖 |
| P2 | 任务历史展示 | 未实现 | 无 SyRI run registry | 后续 |
| P2 | 结果可视化 | 未实现 | 第一版表格即可 | 后续 |
| P2 | 批量全基因组两两比较 | 未实现 | 第一版单 Reference + 单 Query | 后续 |

## 8. Phase 1E 实施建议

推荐最小集合：

- 新增独立页面 `syri.py`；
- 新增 Service `services_syri.py`；
- `main_window.py` 增加导航项、页面实例、可选 runner；
- 新增 GUI/Service 测试；
- 不改 Genome Collection 模型；
- 不改 SV/OG/MCScanX/B1/B2；
- 不改 SyRI/minimap2 后端，只通过 Service 适配。

页面应先实现 C 方案、结果表与日志；任务取消语义留给后续明确设计。

## 9. 未验证事项

- `NOT VERIFIED`：冻结 EXE 中新增页面与导航的真实运行（本阶段不构建、不改源码）；
- `NOT VERIFIED`：page-local `TaskRunner` 在窗口关闭时是否完整等待（MCScanX 现有模式）；
- `NOT VERIFIED`：两个 SyRI 任务并发的真实压力测试；
- `NOT VERIFIED`：项目重开后 SyRI 任务历史恢复（当前未实现）；
- `NOT VERIFIED`：外部 FASTA 输入在 GUI 中的持久化（当前无页面）。

本审计完成后停止，等待批准。

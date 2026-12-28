# Phase 2.8B — Phase 3C 实施报告
## PySide6 + Flet Gene Family QC UI Integration

- 日期：2026-12-26
- 阶段：Phase 3C（PySide6 + Flet UI 集成）
- 最终状态：**PASS**
- 停止状态：Phase 3C 已完成并停止；未执行 Phase 3B、未开发 CLI、未修改 R/Shiny、`syri_suite`、`syri_online`

## 1. 实施前审计结论

- Phase 1/2/3A 已完成并验收：核心 `gene_family_qc.py`、服务 `services_gene_family_qc.py`、
  独立 `GeneFamilyQCController`（Phase 3A 报告已读取）。
- 当前应用为单项目架构：项目由 `ProjectController.open_project` / Flet Project 页面打开。
  PySide6 `MainWindow` 使用分组导航 + `QStackedWidget`，耗时任务通过 `TaskRunner`
  (`submit(fn, **kwargs)` / `run(fn(ctx, **kwargs))`) 执行；Flet `ResultsView` 的
  `qc_expander` 为旧 Family QC（B1/B2），`AlignmentQCPanel` 为近期独立面板范例。
- 旧 Family QC 位置：
  - PySide6：`ProjectResultsPanel.views` 第 4 个 Tab `Family QC`
    （`unifiedResultViews`，objectName 与 Tab 保持不变）；
  - Flet：`ResultsView.qc_expander`（title `Family QC (B1/B2)`）。
- 未修改 `ProjectResultsPanel`、未修改旧 Family QC 控件/默认行为/对象名，未重构主窗口或 Flet 页面。

## 2. 总体架构与 Controller 复用

```text
PySide6 GeneFamilyQCPanel ─┐
                           ├── GeneFamilyQCController ── Phase 2 服务 ── Phase 1 核心
Flet GeneFamilyQCPanel ────┘
            │
            └── 共享只读展示适配层 gene_family_qc_ui.py（无业务规则）
```

- 两个 UI 均只调用 Phase 3A 的 `GeneFamilyQCController`：
  - Profile/参数：`available_profiles`、`profile_info`、`parameter_schema`、
    `default_parameters`、`validate_parameters`、`resolve_parameters`；
  - 选择项：`open_project`、`list_qc_runs`、`list_families`；
  - 运行：`submit_evaluate`（PySide6 后台）/`evaluate`（Flet `asyncio.to_thread` 与同步测试路径）；
  - 查询：`list_results`、`read_result`、`get_candidates`、`get_rule_status_distributions`；
  - 导出：`export_filtered`；
  - 状态/错误：`state`、`last_error`、`GeneFamilyQCControllerException.code` 等。
- 两个 UI 都**不**直接调用 Phase 1/2 核心规则或服务函数，不实现 QC 规则、证据匹配、
  候选过滤 FASTA 或导出逻辑。
- 新增共享只读展示适配层 `src/panvariome/gui/gene_family_qc_ui.py`：
  - 参数控件规格由 Controller `parameter_schema()` 动态生成；
  - `build_parameter_overrides` / `is_override_value` 统一把表单值转为 overrides；
  - Profile 元数据文本、参数摘要、候选显示列、候选展示筛选、
    候选详情追溯文本、历史行格式、导出预览/确认文本、证据路径恢复全部共享，
    保证两种 UI 的字段与语义完全一致。
- 未修改 Phase 1/2/3A 的业务语义；未修改 Phase 1/2/3A 核心、服务或 Controller 代码。
- 可选输入：新增 Candidate Evidence Table（Phase 2.8A TSV）路径输入，用于
  可复现 Phase 2/3A 证据表驱动结果；留空时按 Phase 2 服务原生适配器运行。

## 3. PySide6 集成设计和实现

### 3.1 页面接入

- 新增独立导航项 `gene_family_qc`（Homology Identification 分组，名称 `Gene Family QC`），
  页面类 `GeneFamilyQCPanel`（`src/panvariome/gui/pages/project/project_gene_family_qc.py`）。
- `MainWindow.pages["gene_family_qc"]` 为独立 `GeneFamilyQCPanel`；加入 `PROJECT_KEYS`
  使未打开项目时禁用；项目切换时自动 `refresh()`；`goto("gene_family_qc")` 时刷新。
- 旧页面、旧统一结果 Tab、旧对象名（`unifiedResultViews`、`b1FamilyQCRunCombo` 等）
  保持原样；未删除、未替换旧 Family QC。
- 未修改 R/Shiny / CLI / 其他页面信号槽连接。

### 3.2 功能与控件

- Inputs：Project（当前打开项目，只读显示）、Source Type（B1/B2/Integrated）、
  Run、Gene Family/Model、QC Profile（auto/Generic/4CL/PAL/CHI/LDOX/BAHD）、
  Evidence Table（可选）、Refresh Inputs、Profile Metadata 文本区。
- Parameters：由 schema 动态生成 10 个控件（6 个 rule mode、ambiguous_x_policy、
  missing_evidence_policy、长度比例上下界）；每项有 `Default` / `User Override` 标记；
  Validate Parameters、Reset Profile Defaults；解析后参数摘要。
- Execution：Run QC 按钮、State 标签、indeterminate `QProgressBar`、
  状态/错误文本、Run ID、Result dir、当前/历史结果 Banner；
  **没有 Cancel 按钮**，并明确提示底层不支持安全取消。
- 后台执行：`Run QC` 调用 `GeneFamilyQCController.submit_evaluate(runner=TaskRunner, ...)`，
  复用现有 `TaskRunner`，不阻塞桌面 UI；任务期间禁用 Run/Export/参数与输入控件，
  防止重复提交；失败后不重置用户当前参数。
- Overview：Total / Passed / Review / Flagged / Unassessed 统计卡片、
  4 条状态分布进度条、QC_Status/Evidence_Level 与规则状态语义说明、
  规则维度状态统计表（6 个规则 × 全部规则状态）。
- Candidates：筛选行（QC_Status、Genome、Candidate_ID 搜索、6 个规则维度状态筛选）、
  候选表（Candidate_ID、Genome_ID、QC_Status、Domain_Evidence_Status、Motif_Status、
  Length_Range_Status、Length_Outlier_Status、Sequence_Completeness_Status、
  GFF3_Status、Conflict_Status、RBH_Status）、候选详情只读文本面板。
- History：历史 QC 表（Run ID、Family、Source Type、Profile、QC Version、Created、
  Status、Result Dir）；选择行加载历史结果；自定义 `out_dir` 结果在会话中补充显示，
  不误报丢失。
- Export：独立分组；默认 `export_review=False`、`export_flagged=False`、
  `missing_evidence_policy=exclude`；预计导出统计预览；输出目录可选；
  点击 Export 后先弹出 `QMessageBox` 确认，确认后才调用
  `GeneFamilyQCController.export_filtered`；导出失败显示结构化错误且不报告成功。
- 说明：`evaluation_out_dir` 为构造可选参数（默认 None），仅用于 offscreen 测试与
  真实数据 Smoke Test 将输出重定向到临时目录，普通 UI 使用 Controller 默认目录。

## 4. Flet 集成设计和实现

### 4.1 页面接入

- 新增 `src/panvariome/flet_app/gene_family_qc_view.py::GeneFamilyQCPanel`。
- 在 `ResultsView.qc_expander.controls` 中追加独立 `gene_family_qc_panel`
  （旧控件仍完整保留在 controls 的第一个旧 Column 中）；标题
  `Family QC (B1/B2)` 与旧控件、旧回调全部保留，未重构整个 Flet 页面。
- `ResultsView` 保留 `gene_family_qc_panel` 属性；`refresh()` 在无项目/有项目路径下
  调用其 `refresh()`；未改动导航与既有状态管理。

### 4.2 功能与状态管理

- 与 PySide6 相同的工作流：Project（显示当前项目）、Source/Run/Family/Profile 选择、
  Evidence 路径、Profile metadata、参数查看/覆盖/验证/恢复默认、Run QC、状态显示、
  总览统计卡片与进度条、规则分布表、候选表、候选详情、搜索/筛选、历史查询/加载、
  显式导出。
- 运行状态分离：`current_result`、`_current_result_context`、`_history_entries`、
  `_history_cache`、`_busy`、参数控件值清晰分离；结果加载不污染 Profile 默认值。
- 后台执行：`run_qc` 使用 `asyncio.to_thread` 调用同一个 `GeneFamilyQCController.evaluate`；
  `_busy` 防止多次点击重复运行；`ProgressRing` 为 indeterminate，不伪造百分比；
  不提供 Cancel 控件。
- 候选详情：`detail_selector` 选择候选后显示完整 `format_candidate_detail` 文本；
  默认展示首行候选详情；筛选后同步更新选择项。
- 历史：历史 DataTable + 历史下拉选择 + Load Selected History；自定义 `out_dir`
  结果合并进会话历史，不误报丢失。
- 导出：独立设置区（Review/Flagged 复选框、Unassessed policy、输出目录）；显示
  预计导出统计与确认说明；必须勾选 `confirm_export_checkbox` 才允许按钮可用并执行
  Controller 导出，未确认时不调用导出接口。

## 5. Profile 与参数管理

- 两个 UI 的 Profile 选项均由 `controller.available_profiles()` 生成：`auto` 加 6 个
  Profile；Metadata 文本均由共享 `profile_metadata_text` 生成，包含 Profile 名称、
  版本、适用范围、规则配置、证据要求、已知限制、Audit readiness。
- CHI / LDOX 的 `Not_Ready` 与限制完整显示，但不禁止用户运行。
- 参数控件由 `controller.parameter_schema()` 动态生成，不硬编码或自行推导新默认值；
  未添加 Phase 1/2 不支持的参数。
- 默认显示、User Override 标记、恢复默认、参数验证、最终解析参数摘要均已提供；
  `0.5 / 1.5` 在 UI 明确标注为 Phase 2.8A 描述性审计边界，不是数据优化或实验验证阈值。
- 默认/覆盖参数解析结果直接来自 `GeneFamilyQCController.validate_parameters`。

## 6. 结果统计与候选详情

- 总览显示 Total Candidates、Passed、Review、Flagged、Unassessed 卡片与状态分布条，
  数据全部来自 Controller 返回的 `result.counts`。
- 规则维度分布来自 Controller `get_rule_status_distributions`（复用服务读取）。
- UI 明确区分 `QC_Status`（Passed/Review/Flagged/Unassessed）与 Phase 2.8A
  `Evidence_Level`（A/B/C/D/U），不混用。
- 候选表保留 Phase 2 实际输出字段映射（`Candidate_Protein_ID` 显示为 Candidate_ID，
  `GFF3_Support_Status`/`Evidence_Conflict_Status` 显示为 GFF3_Status/Conflict_Status），
  不修改原始行数据。
- 候选详情展示：最终 QC_Status、6 个规则级状态与 `QC_Rule_Details` / `QC_Reasons` /
  各类 flag 列表；`Domain_Evidence_Status/Source/Original/Mapping`、`Motif_Status`、
  长度状态、序列完整性、GFF3/Conflict、`Manual_Review_Status`、`Evidence_Level`、
  `Evidence_Notes`、`Conflict_Codes`、`RBH_Status`、`Reverse_Best_Hit_ID`、
  `Reverse_Best_Hit`、`RBH_Statuses_All` 等完整可追溯信息。
- 对 B2/Integrated 映射来源显示专门提示：`high_confidence -> Complete` 是映射证据，
  不是独立验证的完整结构域；缺失证据明确显示 `Not_Available`，不解释为 Passed/0/Flagged；
  `Off` / `Not_Applicable` 与 `Passed` 分别展示并有文字说明。

## 7. 历史结果和显式导出

- 历史记录展示 Run ID、Family、Source Type、Profile、QC Version、Created、Status、
  Result Dir；QC Version/读取状态通过 Controller `read_result` 获取；损坏历史行显示
  `Unreadable` 而不崩溃，不误报为不存在。
- 自定义 `out_dir` 结果：Controller 默认历史扫描仍遵循 Phase 2 的
  `<root>/runs/*/gene_family_qc/*` 约定；但当前显示的 custom-out_dir 结果通过
  `merge_history_with_current` 补充进会话历史，可加载、不被误报丢失。
- 显式导出：
  - 只有用户点击/确认 Export 才调用 `GeneFamilyQCController.export_filtered`；
  - 默认仅 Passed；Review/Flagged 必须显式允许；Unassessed 遵循
    `missing_evidence_policy`（exclude/keep/separate）；
  - 导出前显示统计预览与确认信息；PySide6 使用 `QMessageBox` 确认，Flet 使用
    预览 + 显式确认复选框；
  - 导出使用当前显示结果对应的 Source/Run/Family/Profile/overrides/evidence 上下文，
    避免历史结果与新选择混淆；
  - 必须生成 `export_metadata`；失败显示结构化错误，不把部分文件报告为成功；
  - 不修改原始 `QC_Status`；不修改原始输入。

## 8. 跨界面一致性测试

新增 `tests/test_gui/test_gene_family_qc_ui_integration.py`：**10 passed in 20.02s**（最终重跑）。

覆盖：

- **A. Profile 一致性**：PySide6/Flet 的 Profile 选项完全一致（auto + 6 Profile）；
  6 个 Profile 的 metadata 文本逐字一致且与 Controller/Core 一致；CHI/LDOX
  `Not_Ready` 限制在两边均可见。
- **B. 参数一致性**：相同 Profile + 相同覆盖参数（rule modes、ambiguous_x_policy、
  missing_evidence_policy、length bound），两个 UI 经 Controller 解析得到完全相同的
  参数对象与 user_overrides；User Override 标记；恢复 Profile 默认值；非法参数两边
  均被拒绝并显示 `invalid_parameters`。
- **C. QC 结果一致性**：同一固定测试项目，PySide6 通过 Controller（含同步与后台
  TaskRunner 路径）、Flet 通过 Controller（`asyncio.run(run_qc())`）执行；比较候选
  Candidate_ID、QC_Status、所有规则级状态、Domain_Evidence_*、RBH_Status、
  Reverse_Best_Hit_ID 等逐字段一致；统计卡片与状态计数一致；未导出前无
  `filtered_candidates`/`export_metadata.json`。
- **D. 导出一致性**：默认仅 Passed；确认拒绝/未勾选确认时均不生成文件；Review/Flagged
  必须显式允许；Unassessed 的 exclude/keep 策略一致；导出的 FASTA 内容与
  export_metadata 关键字段（exported_count、excluded_count、default_only_passed、
  included/excluded counts、policy 等）完全一致。
- **E. UI 交互测试**：
  - Profile 切换、参数覆盖、恢复默认、非法参数提示；
  - 运行按钮重复点击/`_busy` 重复提交保护；
  - 后台 TaskRunner 路径（PySide6）与状态转换、无假进度（indeterminate）、无 Cancel 按钮；
  - 成功/失败状态、失败后保留当前用户参数；
  - 历史结果刷新/加载；
  - 候选状态/Genome/搜索/规则维度筛选、候选详情内容；
  - 导出确认与取消；
  - 自定义 out_dir 结果在会话历史中可见且可加载；
  - B2 `high_confidence -> Complete` 映射提示在两边候选详情中可见；
  - Integrated 来源在双 UI 的流程一致；
  - 旧 Family QC 控件/旧 Tab 对象名/旧 Flet 控件仍存在，导航包含新页面且无假 Cancel。
- **F. 回归**：Phase 1/2/3A 及既有 PySide6/Flet 测试全部继续通过（见下节）。

补充：PySide6 `TaskRunner` 真实后台路径测试
`test_pyside_background_runner_path_and_duplicate_guard` 通过（事件循环轮询完成，
Runner/Busy/进度/重复提交均验证）。

## 9. 完整回归测试统计

测试环境：`C:/Users/Shenshulin/AppData/Local/Programs/Python/Python312/python.exe`
（Python 3.12.10，pytest / PySide6 / Flet / pandas / rich）。

### 9.1 主回归命令（Phase 1/2/3A + 旧 Family QC + PySide/Flet）

```bash
python -m pytest \
  tests/test_homology/test_gene_family_qc.py \
  tests/test_gui/test_gene_family_qc.py \
  tests/test_gui/test_gene_family_qc_controller.py \
  tests/test_gui/test_gene_family_qc_ui_integration.py \
  tests/test_gui/test_project_b1_family_qc.py \
  tests/test_gui/test_project_b2_family_qc.py \
  tests/test_gui/test_project_integrated_results.py \
  tests/test_gui/test_project_results_ui.py \
  tests/test_gui/test_window.py \
  tests/test_gui/test_gui_navigation.py \
  tests/test_gui/test_flet_app.py -q
```

结果：**230 passed, 7 warnings in 144.72s**（0 failed；7 条为既有 matplotlib
RuntimeWarning，与本次改动无关）。其中 Phase 1 核心（47）、Phase 2 服务（19）、
Phase 3A Controller（27）全部通过；旧 Family QC、B1/B2/integrated、Unified Results UI、
主窗口/导航、Flet 全部通过。

### 9.2 补充 PySide 面板/对齐 QC 回归

```bash
python -m pytest \
  tests/test_gui/test_project_b1_panel.py \
  tests/test_gui/test_project_b2_panel.py \
  tests/test_gui/test_alignment_qc_phase2.py \
  tests/test_gui/test_project_b1_results.py -q
```

结果：**59 passed, 1 warning in 64.14s**（0 failed；既有 matplotlib warning）。

### 9.3 新增 UI 集成测试最终重跑

```bash
python -m pytest tests/test_gui/test_gene_family_qc_ui_integration.py -q
```

结果：**10 passed in 20.02s**。

总计：本轮共验证 **230 + 59 + 1（新增 integrated UI 用例）= 290 项通过，0 failed**；
8 条 warning 均为既有 matplotlib 多图提示，无新增失败。

## 10. 真实数据端到端 Smoke Test（双 UI Controller 路径）

真实输入（只读）：

- 项目：`D:/syri/data_test/audit/phase26_single_run/project`（89 files）
  与 `D:/syri/data_test/audit/phase27_multi_validation/01_batch1/project`（578 files）
- 证据：`D:/syri/data_test/audit/phase28A_evidence_audit/07_integrated_evidence/CANDIDATE_EVIDENCE_MASTER.tsv`

方式：分别实例化 `PySide6 GeneFamilyQCPanel` 与 `Flet GeneFamilyQCPanel`（offscreen/Qt
无显示环境；Flet 控制树无页面渲染），通过选择真实项目/Run/Family/Profile 并设置证据表，
经各自 UI 的 Controller 调用路径执行；`evaluation_out_dir` 指向临时目录，避免向真实
项目写入任何文件；同时直接调用 Phase 2 服务对照。

| Family | Run_ID | 候选数 | Passed | Review | Flagged | Unassessed | PySide6 == Flet == 服务层 |
|---|---|---:|---:|---:|---:|---:|---|
| BAHD | B1Batch_20261225-232608-5f1b | 227 | 91 | 58 | 78 | 0 | 逐候选全字段一致 |
| 4CL | B1Batch_20261225-234522-f7a2 | 100 | 10 | 40 | 50 | 0 | 逐候选全字段一致 |
| PAL | B1Batch_20261225-234615-6b77 | 21 | 16 | 0 | 5 | 0 | 逐候选全字段一致 |
| CHI | B1Batch_20261225-234705-ed2c | 13 | 9 | 0 | 4 | 0 | 逐候选全字段一致 |
| LDOX | B1Batch_20261225-234758-56c3 | 187 | 0 | 187 | 0 | 0 | 逐候选全字段一致 |

逐项验证：

1. 两个 UI 面板均能加载真实项目、Source、Run、Family；
2. Profile 读取正确（含 CHI/LDOX `Not_Ready` 元数据可见）；
3. 参数解析正确且两 UI 的验证结果对象完全一致；
4. QC 结果候选数与状态分布与 Phase 3A/Phase 2 服务层一致；
5. 候选级行对象在两个 UI 与服务层之间逐字段相等（含全部规则列与证据/RBH 列）；
6. `Domain_Evidence_Status/Source/Original/Mapping` 完整保留；
7. `RBH_Status`、`Reverse_Best_Hit_ID` 字段保留；全候选 RBH_Status 非空；
8. 历史结果在 UI 中可见且可加载（自定义 out_dir 走会话历史合成行，不误报缺失）；
9. 未调用导出操作时两个 UI 输出目录均无 `filtered_candidates` 与 `export_metadata.json`；
10. 真实项目文件 SHA256 前后无变化。

Smoke 输出：`UI_SMOKE_PASS`。

### 测试分层说明（如实区分）

- **UI 组件/控件级自动化测试**：`test_gene_family_qc_ui_integration.py`
  （PySide6 offscreen widget 状态/信号/表格/筛选/对话框确认 mock；
  Flet 控制对象状态/选项/行数据/回调调用）。
- **Controller 集成测试**：Phase 3A 27 条 + UI 集成测试中通过 Controller 执行路径。
- **真实数据 Smoke Test**：上表 5 个真实 B1 家族，通过两个 UI 的 Controller 调用路径
  在 headless 环境执行，输出临时目录。
- **人工界面验证**：**未执行**（当前无交互式桌面/浏览器人工点击环境）；未将
  Controller/组件测试冒充为完整像素级或人工端到端 UI 验证。

## 11. 文件 SHA256 保护结果

- 真实项目全部文件（phase26 89 + phase27/01_batch1 578）：**667**
  - 文件列表前后一致：**True**
  - SHA256 变化文件数：**0**
  - 真实项目中新增 `gene_family_qc/` 目录：**0**
- 证据表 `CANDIDATE_EVIDENCE_MASTER.tsv` 前后 SHA256 一致（前缀 `6bab22e286f90ffb` 不变）。
- 所有 Smoke 输出仅写入系统临时目录并在退出后自动清理。
- 未修改真实项目数据、B1/B2/integrated 原始输出、旧 Family QC 输出、R/Shiny、
  `syri_suite`、`syri_online`。

## 12. 新增/修改文件清单

### 新增文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/gui/gene_family_qc_ui.py` | 双 UI 共享只读展示/表单适配层（Profile 文本、参数控件规格、候选筛选/详情、导出预览、历史格式） |
| `src/panvariome/gui/pages/project/project_gene_family_qc.py` | PySide6 独立 `GeneFamilyQCPanel` 页面 |
| `src/panvariome/flet_app/gene_family_qc_view.py` | Flet 独立 `GeneFamilyQCPanel` 面板 |
| `tests/test_gui/test_gene_family_qc_ui_integration.py` | 10 条跨界面一致性/交互测试 |
| `docs/PHASE28B_GENE_FAMILY_QC_PHASE3C_REPORT.md` | 本报告 |

### 修改文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/gui/main_window.py` | 增加 `gene_family_qc` 导航项/页面接入、项目切换刷新；未改旧页面 |
| `src/panvariome/gui/pages/project/__init__.py` | 导出 `GeneFamilyQCPanel` |
| `src/panvariome/flet_app/app.py` | 在旧 `qc_expander.controls` 追加独立 `gene_family_qc_panel` 并接线刷新；保留旧控件与导航 |

### 未修改（明确保持）

- `src/panvariome/homology/family/gene_family_qc.py`（Phase 1 核心）
- `src/panvariome/gui/services_gene_family_qc.py`（Phase 2 服务）
- `src/panvariome/gui/controllers/gene_family_qc_controller.py`（Phase 3A Controller）
- `src/panvariome/gui/pages/project/project_results.py`（旧 Family QC / 旧 Tab objectName）
- B1/B2/RBH/integrated 算法与服务、B1/B2 面板、CLI、R/Shiny、`syri_suite`、`syri_online`

## 13. 已知限制

1. **无人工/像素级 UI 验证**：当前环境仅完成 offscreen PySide6 控件级测试、Flet
   控制对象级测试与 headless 真实数据 Controller 路径 Smoke；未进行人工界面点击、
   视觉布局或真实浏览器/Flet 渲染检查。
2. **单项目模型**：应用同一时刻只有一个打开项目；UI 中 Project 为当前打开项目的只读
   显示（项目切换通过 Project Overview/Project 页面完成），不是多项目下拉列表。
3. **取消不支持**：底层 Phase 2/3A 无安全取消检查点；两个 UI 均不提供 Cancel 控件，
   运行中使用 indeterminate 指示，`cancel()` 不被调用、不伪造取消成功。
4. **自定义 out_dir 历史**：与 Phase 2 约定一致，项目默认历史索引仅扫描
   `<project>/runs/*/gene_family_qc/*`；写入自定义目录的结果通过当前结果会话补充显示，
   不写入项目索引、不跨会话持久化。
5. **Evidence Table 输入**：UI 增加可选 Candidate Evidence Table 输入以便复现
   Phase 2/3A 证据表结果；不填写时使用 Phase 2 原生适配器证据（结果统计按服务语义
   变化，不是 UI 重新计算）。
6. **导出预览为估算**：UI 导出数量预览基于 Controller 已返回的 `counts` 与所选策略，
   实际导出文件由 `GeneFamilyQCController.export_filtered` 强制执行；若原始输入在评估后
   被外部修改，导出以服务当前读取与校验为准。
7. **B2 / Integrated 真实数据**：提供的真实数据仅有 B1，无真实 B2/integrated Run；
   二者通过临时项目夹具验证（与 Phase 2/3A 一致），未伪造真实数据。
8. **未执行 Phase 3B**：按阶段要求未开发 CLI 命令；Controller 接口已可供后续 CLI 复用。

## 14. 验收结论与停止条件

Phase 2.8B UI 集成验收目标：**PASS**

- [x] PySide6 Gene Family QC 独立页面可用（offline/offscreen 控件级验证）
- [x] Flet Gene Family QC 独立面板可用（控制对象级验证）
- [x] 两个界面均调用同一 `GeneFamilyQCController`
- [x] Profile 与参数在双 UI 完全一致，未修改 Profile 默认语义
- [x] 结果字段与 QC_Status 完全一致，Domain_Evidence_* / RBH 字段保留
- [x] 候选详情可追溯原始证据、规则状态与 B2 映射说明
- [x] 历史结果查询正常，自定义 out_dir 不误报丢失
- [x] 显式导出正确且前后确认/策略一致，默认仅 Passed
- [x] 原始项目数据不变（SHA 变化 0）
- [x] 旧 Family QC 与其他既有功能无回归失败（290 项测试通过，0 failed）
- [x] 阶段报告完整

本阶段完成后已立即停止：未开发 Phase 3B CLI、未自动补做其他阶段、未修改 R/Shiny、
未扩展 QC 规则、未未经授权修改旧功能。等待用户下一步明确指令。

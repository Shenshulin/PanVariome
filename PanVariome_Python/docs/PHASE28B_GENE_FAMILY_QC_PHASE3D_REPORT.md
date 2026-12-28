# Phase 2.8B — Phase 3D 实施报告
## Windows EXE Build & Release Verification

- 日期：2026-12-26
- 项目：`D:\syri\PanVariome_Python`
- 目标：构建包含 Gene Family QC 的新版 **PySide6 桌面 EXE**（`PanVariome.exe`），并完成独立运行、功能、回归、数据保护与发布验收
- 最终判断：**PARTIAL（核心构建、独立运行、Gene Family QC EXE 功能、原始数据保护、发布交付均 PASS；下列未执行项按阶段规则标记 PARTIAL，未写成 PASS）**
  - 未在 EXE 中重新执行完整 B2 HMMER 全流程（本环境无真实 B2 Run/HMM 数据库；已验证 HMMER 随包定位、HMM 校验与 hmmsearch 实际执行）
  - 未在 EXE 中重新执行完整 SyRI 端到端计算（已验证 SyRI Runtime 定位/自检 PASS、minimap2 版本、SyriPage 运行时检查）
  - PySide6 桌面版无独立 Integrated Results UI Tab；EXE 已验证 Integrated Controller/Service API 可调用，完整 Integrated UI 流程位于独立 Flet 入口（本阶段未重建 Flet）
  - 未执行人工鼠标/像素级界面验收；使用冻结 EXE 内自动脚本化 UI 测试与真实桌面窗口启动存活验证

## 1. 构建环境

| 项 | 值 |
|---|---|
| 平台 | Windows-11-10.0.26300-SP0 |
| Python | 3.12.10 (tags/v3.12.10:0cc8128, Apr 8 2025) [MSC v.1943 64 bit (AMD64)] |
| Python 可执行文件 | `C:\Users\Shenshulin\AppData\Local\Programs\Python\Python312\python.exe` |
| PySide6 | 6.8.3 |
| PyInstaller | 6.20.0（contrib hooks 2026.5） |
| pandas | 3.0.2 |
| numpy | 2.4.4 |
| matplotlib | 3.10.8 |
| flet | 1.1.4（仅存在于独立 Flet 入口；本阶段未构建/修改 Flet EXE） |
| scipy / scikit-learn / biopython | 宿主主 Python 未安装（SyRI/OrthoFinder Runtime 自带独立环境；既有行为） |

完整基线：`build/phase3d/baseline_audit.json`。

## 2. 源代码版本

- Git 仓库根：`D:/syri`，分支 `main`，HEAD `fc67113ed9956a3fbc2f1960df712acb78a7cd5e`（2026-11-27）。
- 既有无关工作区变更：`D ../docs/screenshots/local-landing.png`（保留未动）。
- `git ls-files PanVariome_Python` 返回空：`PanVariome_Python` 源文件未被该仓库跟踪，因此无法提供源码提交哈希；以关键文件 SHA256 记录基线。
- 软件版本：`0.17.0a1`（`src/panvariome/__init__.py`、`pyproject.toml` 未修改）。
- Phase 3C 新增/修改源码全部存在（SHA256 见 `build/phase3d/baseline_audit.json`）：
  - `src/panvariome/homology/family/gene_family_qc.py`
  - `src/panvariome/gui/services_gene_family_qc.py`
  - `src/panvariome/gui/controllers/gene_family_qc_controller.py`
  - `src/panvariome/gui/gene_family_qc_ui.py`
  - `src/panvariome/gui/pages/project/project_gene_family_qc.py`
  - `src/panvariome/flet_app/gene_family_qc_view.py`
  - `src/panvariome/gui/main_window.py`
  - `src/panvariome/gui/pages/project/__init__.py`
- 本阶段未修改任何业务源码（Phase 1/2/3A/3C 核心、Controller、服务、B1/B2/RBH/integrated/SyRI、旧 Family QC 均未改）。

### 桌面 EXE 实际入口与功能边界

- 桌面 EXE 正式入口链：
  `build/windows/entry_gui.py` → `panvariome.gui.app.main` → `MainWindow`（PySide6）
- 旧正式桌面打包配置：`build/windows/panvariome_phase1_2_preview_final.spec`
  - 基线 SHA256：`418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00`
  - 产物：`PanVariome/PanVariome.exe`（GUI，onedir）与 `PanVariomeCLI/PanVariomeCLI.exe`
- Flet 是独立入口：`flet_entry.py` / `PanVariomeFlet.spec` → `PanVariomeFlet.exe`。
  已有正式 Flet 发布目录 `Flet_F4_2_88/89/90` 保留未动；本阶段未把 Flet 作为桌面 EXE 目标、未修改 Flet EXE。
- 本阶段未修改 `build/windows/panvariome_phase1_2_preview_final.spec` 与 `build/windows/entry_gui.py`；原始文件已备份到 `build/phase3d/panvariome_phase1_2_preview_final.spec.orig` 与 `build/phase3d/entry_gui.py.orig`。

## 3. PyInstaller 配置审计与必要增量修复

### 3.1 基线保护

- 构建前记录 spec/entry/关键源码 SHA256、旧版 EXE SHA256（见第 15 节与 `baseline_audit.json`）。
- 旧版发布目录 `release/Flet_F4_2_88_MCScanXDownloads`、`Flet_F4_2_89_MCScanXGeneQuery`、`Flet_F4_2_90_SyriUploadOut` 全部保留；构建前后所有旧 EXE SHA256 与大小均未变化。

### 3.2 审计发现的问题（仅打包配置，非业务源码）

正式 spec 的资源路径基于更早的 `release/B1_MultiFamily_Release/...` 布局，该目录已不存在；且项目现有 `external_tools` 已升级为统一布局：

1. `ASSETS = release/B1_MultiFamily_Release/PanVariome/external_tools` 不存在；实际工具位于项目 `external_tools/`。
2. HMMER 已变为 `external_tools/hmmer/bin/hmmsearch.exe`（原 spec 检查 `hmmer/hmmsearch.exe`）。
3. OrthoFinder 运行时实际路径为 `external_tools/orthofinder/runtime`（原 spec 复制到旧 `dev/orthofinder_windows/runtime`，冻结态新定位逻辑优先读取 `app_dir()/external_tools/orthofinder/runtime`）。
4. 需要在 GUI hiddenimports 中明确列出新增 Gene Family QC 模块以便发布审计（静态分析本可发现，显式列出保证可追溯）。
5. 需要一个仅用于发布验证、默认启动路径完全不变的冻结 EXE 自检入口。

### 3.3 Phase 3D 派生 spec 与最小修改

新增 `build/phase3d/panvariome_phase3d.spec`（由正式 spec 派生，保留其 GUI+CLI 双 Analysis、excludes、datas、OneDir 模式与既有 hiddenimports）：

- `ASSETS = PROJECT_ROOT / "external_tools"`
- 资源存在性检查更新为当前真实布局：
  `orthofinder/runtime/runtime_manifest.json`、`orthofinder/runtime/python/python.exe`、
  `diamond/diamond.exe`、`hmmer/bin/hmmsearch.exe`、`mcscanx/MCScanX.exe`、
  `minimap2/bin/minimap2.exe`、`syri/runtime/python/python.exe`、`data/examples/module_b`。
- 复制布局修正：
  - `external_tools/orthofinder/runtime` → `PanVariome/external_tools/orthofinder/runtime`
  - `diamond/` → `PanVariome/external_tools/diamond`
  - `hmmer/` → `PanVariome/external_tools/hmmer`（含 `bin/`）
  - `mcscanx/` → `PanVariome/external_tools/mcscanx`
  - `minimap2/` → `PanVariome/external_tools/minimap2`
  - `syri/runtime` → `PanVariome/external_tools/syri/runtime`
- GUI hiddenimports 增补：
  `panvariome.homology.family.gene_family_qc`、
  `panvariome.gui.services_gene_family_qc`、
  `panvariome.gui.controllers.gene_family_qc_controller`、
  `panvariome.gui.gene_family_qc_ui`、
  `panvariome.gui.pages.project.project_gene_family_qc`。
- GUI 入口改为 `build/phase3d/entry_gui_phase3d.py`（正常启动路径逐字等价于原 `entry_gui.py`；新增仅由环境变量 `PANVAR_PHASE3D_SELFTEST=1` 触发的冻结自检钩子；普通启动不读取该变量）。
- 未使用 `collect-all`，未无差别收集环境；excludes 列表保持原有范围。
- 完整 diff 保存：`build/phase3d/spec_diff.txt`。

## 4. 新增模块打包验证

构建产物最终位于 `release/phase3d/`。审计依据：`PYZ-00.pyz`、`PYZ-01.pyz`、`Analysis-*.toc`、`COLLECT` 结果、warnings 文件及冻结 EXE 实际导入执行（`module_collection_audit.json`）。

### 4.1 GUI `PYZ-00.pyz`（4,644 modules）

全部存在：

- `panvariome.gui.pages.project.project_gene_family_qc` ✅
- `panvariome.gui.gene_family_qc_ui` ✅
- `panvariome.gui.controllers.gene_family_qc_controller` ✅
- `panvariome.gui.services_gene_family_qc` ✅
- `panvariome.homology.family.gene_family_qc` ✅
- `phase3d_selftest` ✅（仅发布验证钩子）
- 既有 `panvariome.gui.main_window`、`project_b1`、`project_b2`、`project_results`、`pages.syri`、`integrations.syri/minimap2_runtime/hmmer/orthofinder_runtime` 均存在 ✅

### 4.2 CLI `PYZ-01.pyz`（2,947 modules）

- `panvariome.cli`、`panvariome.gui.services_project_b1`、`panvariome.integrations.syri` 存在 ✅
- 本阶段未开发 CLI 命令；CLI 只由既有正式 spec 一并构建，未新增 Gene Family QC CLI 入口。

### 4.3 Qt / 资源 / 外部工具

- Qt platform plugins：
  - `_internal/PySide6/plugins/platforms/qwindows.dll` 存在
  - `_internal/PySide6/plugins/platforms/qoffscreen.dll` 存在
- 示例资源：
  - `_internal/data/examples/module_b/reference/Pkinase.hmm`
  - `_internal/data/examples/module_b/example.proteins.fasta`
  均在发布目录，冻结 EXE `apppaths.resource_path(...)` 可访问。
- 随包外部工具目录（`PanVariome/external_tools/`）：
  `diamond/`、`hmmer/bin/`、`mcscanx/`、`minimap2/bin/`、`orthofinder/runtime/`、`syri/runtime/` 全部存在。

### 4.4 Warnings 摘要（`PYINSTALLER_WARNINGS.txt`，401 行，381 条 missing module 记录）

相关条目仅 4 条，均为既有/可选或独立入口条件导入：

- `panvariome.gui.pages.og_analysis_panel` — 由 `panvariome.flet_app.og_page`（delayed conditional）导入；Flet 延后导入路径，不属于桌面 PySide 主界面。
- `Bio` / `Bio.Seq` / `Bio.Align` — 由 `panvariome.gui.services_mcscanx`（delayed optional）导入；可选依赖，宿主未安装，既有行为。

无 Gene Family QC、PySide6 QtCore/QtGui/QtWidgets、pandas/numpy/matplotlib 关键模块缺失记录。

## 5. 构建命令

最终成功构建命令：

```powershell
python -m PyInstaller --noconfirm ^
  --distpath release/phase3d ^
  --workpath build/phase3d_work ^
  build/phase3d/panvariome_phase3d.spec ^
  > build/phase3d/build_log.txt 2>&1
```

- 构建模式：ONEDIR（保持原有模式，未改 onefile）。
- 构建结果：**成功（exit 0）**。
- 构建日志：`build/phase3d/build_log.txt`（完整复制到 `release/phase3d/BUILD_LOG.txt`）。
- 第一次构建（`build_log_build1_attempt.log`）在重跑自检脚本修复时试图覆盖自有 `release/phase3d`，被环境安全删除机制拦截；未删除用户旧版发布包，原第一次构建产物已改名留存到 `build/phase3d/superseded_release_build1`，最终发布目录由第二次构建全新生成。

## 6. 构建日志摘要

最终日志关键行：

```text
PyInstaller: 6.20.0, contrib hooks: 2026.5
Python: 3.12.10
...
Building COLLECT COLLECT-00.toc completed successfully.
Building COLLECT COLLECT-01.toc completed successfully.
Build complete! The results are available in: D:\syri\PanVariome_Python\release\phase3d
[build] runtime -> ...\release\phase3d\PanVariome\external_tools\orthofinder\runtime
[build] diamond -> ...\release\phase3d\PanVariome\external_tools\diamond
[build] hmmer -> ...\release\phase3d\PanVariome\external_tools\hmmer
[build] mcscanx -> ...\release\phase3d\PanVariome\external_tools\mcscanx
[build] minimap2 -> ...\release\phase3d\PanVariome\external_tools\minimap2
[build] runtime -> ...\release\phase3d\PanVariome\external_tools\syri\runtime
[build] done
PYINSTALLER_EXIT=0
```

## 7. 独立启动结果

验证位置：将最终发布目录 `release/phase3d/PanVariome` 复制到项目源码树以外的独立临时目录：

```text
C:\Users\Shenshulin\AppData\Local\Temp\phase3d_standalone_final\PanVariome\PanVariome.exe
```

使用独立工作目录 `phase3d_standalone_final\workdir`、隔离用户目录：

```text
PANVAR_CONFIG_DIR = D:\syri\PanVariome_Python\build\phase3d\live\normal_runtime_cfg
PANVAR_DATA_HOME  = D:\syri\PanVariome_Python\build\phase3d\live\normal_runtime_data
PATH = C:\Windows\System32;C:\Windows
```

结果：

| 检查 | 结果 |
|---|---|
| 正常启动（非自检模式）进程存活 10s | **PASS** |
| 可见窗口标题 | `PanVariome 2.0`（Win32 EnumWindows 实测） |
| 缺少 DLL / ModuleNotFoundError / Qt platform plugin error | 无 |
| 启动后立即退出 / 崩溃 | 无 |
| EXE 目录新增/修改文件 | **0 / 0** |
| 用户目录写入 | 仅 `normal_runtime_data\logs\panvariome-20261226.log`（正常日志）；`db_path` 不可用 warning 属隔离全新用户目录正常提示 |
| 冻结环境检查 | `frozen=yes`、`onefile=no`（ONEDIR）、`app_dir`=EXE 父目录、`resource_root`=`_internal` |
| 依赖开发机源码目录/Python 环境 | 未依赖（独立目录 + 最小 PATH + `PYTHONPATH/PYTHONHOME` 清除） |

## 8. Gene Family QC EXE 功能测试

验证方式：在最终独立 EXE 内通过环境变量触发的发布自检钩子（`PANVAR_PHASE3D_SELFTEST=1`、`PANVAR_PHASE3D_CONFIG=build/phase3d/selftest_config.json`）执行真实打包后的 PySide6 控件、Controller 与服务层；输出全部写入 `build/phase3d/live/exe_selftest/` 临时测试目录，不写入 EXE 目录或真实项目。

最终报告：`build/phase3d/live/exe_selftest/selftest_report.json`（已复制为 `release/phase3d/PHASE3D_SELFTEST_REPORT.json`）

- 总检查项：**10,100**，失败：**0**，总状态：**PASS**（退出码 0）

### 8.1 页面、导航与兼容 UI

- `gene_family_qc` 导航页存在，页面类 `GeneFamilyQCPanel`，objectName 正确。
- 旧 Unified Homology Results 4 个 Tab 保持原样：
  `Run Overview / Hit Details / Protein QC / Family QC`，objectName `unifiedResultViews` 不变。
- 旧 Family QC 控件按 objectName 全部存在：`b1FamilyQCRunCombo`、`b1FamilyQCCombo`、
  `b1FamilyQCMinLength`、`b1FamilyQCMaxLength`、`btnB1FamilyQCApply`、
  `btnB1FamilyQCExport`、`b1FamilyQCTable`、`FamilyQCView`。
- 新 Gene Family QC 页面无伪 Cancel 按钮（仅提示底层不支持安全取消）。

### 8.2 Profile / 参数测试

- Profile 选项顺序：`auto / Generic / 4CL / PAL / CHI / LDOX / BAHD`，全部可解析。
- 6 个显式 Profile 的规则配置与 Phase 1 `GQC.PROFILES` 完全一致；`auto` 对 `BAHD` family 解析为 `BAHD`（无 family 时回退 `Generic`）。
- CHI / LDOX Metadata 中 `Audit readiness: Not_Ready` 与 `NOT_READY` 限制文本均显示，不阻止运行。
- 用户参数覆盖测试（6 个规则模式 + ambiguous_x_policy + missing_evidence_policy + length bound 0.6）：
  User Override 标记正确、解析规则正确；Reset 恢复 Profile 默认值；切换/覆盖后 `GQC.PROFILES` 默认值未污染（前后快照相等）。

### 8.3 真实 B1 QC 运行（EXE 内后台 TaskRunner 路径）

真实输入：

- 项目：`D:/syri/data_test/audit/phase26_single_run/project`、
  `D:/syri/data_test/audit/phase27_multi_validation/01_batch1/project`（只读使用）
- 证据：`D:/syri/data_test/audit/phase28A_evidence_audit/07_integrated_evidence/CANDIDATE_EVIDENCE_MASTER.tsv`（只读）

| Family | Run_ID | Candidates | Passed | Review | Flagged | Unassessed | 结果 |
|---|---|---:|---:|---:|---:|---:|---|
| BAHD | B1Batch_20261225-232608-5f1b | 227 | 91 | 58 | 78 | 0 | 与基线一致 |
| 4CL | B1Batch_20261225-234522-f7a2 | 100 | 10 | 40 | 50 | 0 | 与基线一致 |
| PAL | B1Batch_20261225-234615-6b77 | 21 | 16 | 0 | 5 | 0 | 与基线一致 |
| CHI | B1Batch_20261225-234705-ed2c | 13 | 9 | 0 | 4 | 0 | 与基线一致 |
| LDOX | B1Batch_20261225-234758-56c3 | 187 | 0 | 187 | 0 | 0 | 与基线一致 |

每种 Family 验证：

- 项目打开/Refresh、Source/Run/Family/Profile 选择、证据表加载、参数验证正常；
- `Run QC` 走真实后台 `TaskRunner` + `Controller.submit_evaluate` 路径，运行期间 UI 事件循环正常、indeterminate 进度（无假百分比），重复提交被阻止（`duplicate_blocked=True`），任务完成后结果正常加载；
- 结果目录位于临时测试目录，未调用导出时无 `filtered_candidates/` 与 `export_metadata.json`；
- `result_counts` 与 Phase 2/3A 基线完全一致；`profile_id=family`；`qc_version=gene-family-qc/1`；
- 在 EXE 内直接调用 Phase 2 服务对照：候选级逐行字典完全相等（全部字段，含规则列与证据/RBH 列）；逐字段差异为 0；
- 候选详情文本包含 `Domain_Evidence_Source/Original/Mapping`、`Reverse_Best_Hit_ID`、规则级状态、`QC_Rule_Details`；`Domain_Evidence_*`、`Motif_Status`、`Length_Range_Status`、`Length_Outlier_Status`、`Sequence_Completeness_Status`、`GFF3_Support_Status`、`Evidence_Conflict_Status`、`RBH_Status`、`Reverse_Best_Hit_ID` 等字段全部存在；
- 历史区域（`Refresh History`）可列出并加载自定义 out_dir 结果（QC Version/状态/结果目录正确，不误报结果丢失）；
- 失败提示路径由源测试覆盖（结构化错误）；本次真实数据成功路径全部通过。

### 8.4 显式过滤导出（EXE UI 操作）

在 EXE 内对 BAHD 结果通过 UI 控件操作导出（确认对话框回调验证）：

| 场景 | 结果 |
|---|---|
| 未调用导出前 | 无 `filtered_candidates`、无 `export_metadata.json` |
| 点击确认但选择取消（`_confirm_export -> False`） | 无任何导出文件，状态显示取消 |
| 默认导出（Review/Flagged 未允许、policy=exclude） | exported_count=**91**，excluded_count=**136**，FASTA 记录数=**91**，`default_only_passed=true`，`export_review=false`，`export_flagged=false`，`export_metadata` 存在，QC_Status 分布不变，inputs_unchanged=true |
| 显式允许 Review | exported_count=**149**，Flagged 导出数 0 |
| 显式允许 Flagged | exported_count=**227** |
| 临时证据副本构造 1 个 Unassessed（原始证据不改） | counts: Passed 90 / Review 58 / Flagged 78 / Unassessed 1 |
| ├ policy=exclude | exported_count=**90**，separate=0 |
| ├ policy=keep | exported_count=**91**，included Unassessed=1 |
| └ policy=separate | exported_count=**90**，separate_unassessed_count=**1**，separate_files 非空 |

所有导出输出均位于 `build/phase3d/live/exe_selftest/...` 临时目录；原始证据 SHA256 不变。

## 9. B1 回归结果

- 统一结果页可列出真实镜像项目 B1 任务运行（`B1Batch_20261225-232608-5f1b`），选中后成功加载 B1 结果表（`len(_tables) >= 1`），家族列表 `['BAHD']`。
- B1 候选序列长度/FASTA 读取正常（旧 Family QC 表 `原始 226 条 · 保留 226 条 · 剔除 0 条`，226 为旧 Family QC 最终候选子集口径，与新 Gene Family QC 的 227 全 Candidate-level 观察口径不同，属既有设计）。
- 随包 DIAMOND 实际执行：`external_tools/diamond/diamond.exe version` → `diamond version 2.1.8`；`diamond makedb` 与 `diamond blastp` 对临时蛋白 FASTA 执行 rc=0，命中 1 条。
- 说明：未在 EXE 中从零重新运行完整 B1 UI 任务（参考蛋白加载→DIAMOND→RBH 全流程）；已验证 B1 结果读取、旧 Family QC、随包 DIAMOND 可执行；完整 B1 计算在源测试中已验证，按阶段规则该未执行项计入 PARTIAL 说明。

## 10. B2 回归结果

- 随包 `hmmsearch.exe` 定位成功：
  `...\PanVariome\external_tools\hmmer\bin\hmmsearch.exe`
- `hmmsearch_status`：found=True，version=`3.4 (Aug 2023)`，路径位于随包目录（非系统 PATH/非开发机固定路径）。
- 示例 HMM `_internal/data/examples/module_b/reference/Pkinase.hmm` 存在；`validate_b2_hmm` 校验 ok=true，n_models=1。
- 随包 `hmmsearch --tblout ... --noali Pkinase.hmm example.proteins.fasta` 执行 rc=0 并生成输出。
- B2 面板在镜像项目上 `refresh()` 正常无异常。
- **未执行**：完整 B2 HMMER 全流程（配置 HMM 数据库→运行多模型搜索→生成 B2 Run→读取结果）；当前真实数据无 B2 Run/HMM 数据库，按任务书允许采用工具/读取验证并明确标记未完成实际计算测试 → **PARTIAL（该子项）**。

## 11. Integrated Results 回归结果

- PySide6 桌面 EXE 中 Integrated 后端/Controller API 存在且可调用：
  `ProjectController.integrate_b1_b2_results`、`integrated_run_output_dir`、`delete_integrated_run`。
- `services_integrated_results.list_integrated_runs` 在镜像项目上可调用（返回 0 个已有 integrated Run）。
- 旧 Unified Results 4 个 Tab 保持不变，新 Gene Family QC 页面未影响既有页面/结果页。
- **重要说明**：当前 PySide6 桌面统一结果页没有独立的 Integrated Results Tab/候选 UI；完整 Integrated UI 流程位于独立 Flet 入口（Phase 3C 已实现并测试，本阶段未重建 Flet EXE）。因此 "Integrated 候选列表/证据字段展示/原有筛选导出 UI" 在桌面 EXE 中无可执行 UI 路径，**该子项标记 PARTIAL**，需要时应在 Flet 发布流程或后续 UI 阶段单独验证/补足。

## 12. SyRI 回归结果

- SyRI Runtime 定位成功（冻结态）：`...\PanVariome\external_tools\syri\runtime`。
- `services_syri.check_syri_runtime()`：overall=**PASS**（运行锁、SHA256SUMS、版本/Python/NumPy/pandas/SciPy/igraph 校验通过）。
- `SyriPage` 存在（objectName `SyriPage`），`check_runtime()` 后标签显示 `Runtime PASS；SyRI 1.8.2`。
- minimap2 随包路径定位成功，版本 `2.31-r1302`。
- 未改变原有 SyRI/minimap2 计算逻辑，未切换 WSL/Windows 方案。
- **未执行**：通过 EXE 界面从输入 FASTA 运行完整 minimap2→SyRI 计算并展示结构变异图；已验证运行时自检与路径/页面，**完整计算子项标记 PARTIAL**。

## 13. 旧 Family QC 回归结果

使用独立测试镜像项目 `build/phase3d/live/project_mirror`（由真实 phase26 项目复制，原始项目保持只读）：

- 打开镜像项目后 Unified Results 的旧 Family QC Tab 启用；
- 旧 Family QC 控件完整、读取 B1 运行与 `BAHD` 家族成功；
- 旧 Family QC 长度过滤表生成：`BAHD · 原始 226 条 · 保留 226 条 · 剔除 0 条`；
- 旧 Family QC 导出成功：`已导出 BAHD 过滤结果（保留 226 条）：...\project_mirror\B1_results\B1Batch_...\filtered_candidates\BAHD`，过滤 FASTA/摘要文件实际生成于镜像目录；
- 新 Gene Family QC 未替换、未覆盖、未改变旧 Family QC 默认行为；原始真实项目未写入（见第 14 节与意外写入事件说明）。

## 14. 原始文件 SHA256 对比与意外写入事件

### 14.1 最终保护结果

基线快照：`build/phase3d/real_data_sha_before.json`（3 个真实项目合计 **1245** 个文件 + 证据表）。

| 项目 | 文件数（前/后） | 新增 | 删除 | SHA 变化 |
|---|---:|---:|---:|---:|
| `phase26_single_run/project` | 89 / 89 | 0 | 0 | 0 |
| `phase27_multi_validation/01_batch1/project` | 578 / 578 | 0 | 0 | 0 |
| `phase27_multi_validation/02_batch2/project` | 578 / 578 | 0 | 0 | 0 |
| **合计** | **1245 / 1245** | **0** | **0** | **0** |

- 证据表 `CANDIDATE_EVIDENCE_MASTER.tsv`：
  before/after SHA256 均为 `6bab22e286f90ffb8ca2432fde287cf7e15bcaeb6107a98515bbb40b2e8746bc`，**未变化**。
- 旧版发布 EXE（Flet_F4_2_88/89/90）SHA/大小前后完全一致。
- 关键源码文件 SHA 与构建前基线一致（`source_key_files_changed=[]`）。

### 14.2 意外写入事件（如实记录）

首次 EXE 自检脚本存在测试脚本缺陷：导出测试未显式设置 `export_dir_picker`，导致调用 `export_filtered` 时使用真实项目默认输出目录；同时测试镜像 `b1_output.json` 中保留了指向真实项目的绝对路径，导致旧 Family QC 导出测试写向真实项目。事件共在真实 `phase26_single_run/project` 新增 **12 个文件**（并使 5 个新建空目录残留），未修改/删除任何原有 1245 个文件。

处理与恢复：

- 已逐文件记录相对路径、大小、SHA256 → `build/phase3d/accidental_write_incident.json`；
- 12 个文件已整体移入隔离区 `build/phase3d/live/quarantine_accidental_write/`（保留目录结构，未直接丢弃证据）；
- 删除 5 个仅由该事件产生的空目录；
- 已修复自检脚本（导出输出目录固定至临时测试目录）与测试镜像配置（`project.json root`、`b1_output.json` 改为镜像路径）；
- 修复后重新构建最终 EXE 并重跑全部自检；最终 SHA 对比：真实项目 **新增 0 / 删除 0 / 变化 0**，原始树已恢复；本事件在报告中明确披露，未隐藏在清理过程中。

相关记录：

- `build/phase3d/accidental_write_incident.json`
- `build/phase3d/sha256_protection_result.json`

## 15. 发布文件清单与 EXE SHA256

发布目录：`D:\syri\PanVariome_Python\release\phase3d\`

```text
release/phase3d/
├── PanVariome/
│   ├── PanVariome.exe
│   ├── _internal/
│   └── external_tools/{diamond,hmmer,mcscanx,minimap2,orthofinder,syri}
├── PanVariomeCLI/
│   ├── PanVariomeCLI.exe
│   └── _internal/
├── BUILD_INFO.json
├── BUILD_LOG.txt
├── DEPENDENCY_MANIFEST.txt
├── MODULE_COLLECTION_AUDIT.json
├── PHASE3D_TEST_REPORT.md
├── PHASE3D_SELFTEST_REPORT.json
├── PYINSTALLER_WARNINGS.txt
└── SHA256SUMS.txt
```

### 最终 EXE SHA256

| 文件 | 大小（bytes） | SHA256 |
|---|---:|---|
| `release/phase3d/PanVariome/PanVariome.exe` | 28,868,131 | `4d4762792d7b41bc04f9b9b561ddac732a3c6bff78441b7aa4c815bd5471623f` |
| `release/phase3d/PanVariomeCLI/PanVariomeCLI.exe` | 22,356,162 | `294543ded4d0d26c0c5a253c43908e59df80c615df96c8c7693b5171f0a726f0` |

- `SHA256SUMS.txt` 覆盖发布目录内除自身外的全部文件；见发布目录。
- 旧版发布 SHA256 基线（未改动）：
  - `Flet_F4_2_88_MCScanXDownloads/PanVariomeFlet/PanVariomeFlet.exe`：`50d9c19a1ef53164...`（完整值见 `baseline_audit.json`）
  - `Flet_F4_2_89_MCScanXGeneQuery/...`：`9a639de2c8bb905a...`
  - `Flet_F4_2_90_SyriUploadOut/...`：`abe5fecbde2a5651...`

## 16. 新增/修改文件清单

### 新增（不覆盖旧发布）

| 文件 | 说明 |
|---|---|
| `build/phase3d/panvariome_phase3d.spec` | 由正式桌面 spec 派生的 Phase 3D ONEDIR spec（路径/布局最小修复 + 新 QC hiddenimports + Phase 3D 入口） |
| `build/phase3d/entry_gui_phase3d.py` | Phase 3D GUI 入口（正常路径同原 entry_gui；环境变量守卫的冻结自检钩子） |
| `build/phase3d/phase3d_selftest.py` | 冻结 EXE 自动验证脚本（非产品 CLI） |
| `build/phase3d/selftest_config.json` | 自检真实数据路径/基线配置 |
| `build/phase3d/baseline_audit.json`、`real_data_sha_before.json`、`sha256_protection_result.json`、`module_collection_audit.json`、`accidental_write_incident.json`、`spec_diff.txt` | 审计/保护/事件记录 |
| `build/phase3d/panvariome_phase1_2_preview_final.spec.orig`、`entry_gui.py.orig` | 正式配置基线备份（未改原文件） |
| `build/phase3d/build_log.txt`、`build_log_build1_attempt.log`、`selftest_process.log`、`normal_startup.log`、`PYINSTALLER_WARNINGS.txt` | 构建/测试日志 |
| `build/phase3d/live/...` | 测试镜像、临时测试输出、隔离区（意外写入证据） |
| `release/phase3d/` | 最终独立 ONEDIR 发布目录及构建/依赖/校验元数据 |
| `docs/PHASE28B_GENE_FAMILY_QC_PHASE3D_REPORT.md` | 本报告 |

### 修改

- 无业务源码修改。
- 未修改 `PanVariomeFlet.spec`、`flet_entry.py`、`build/windows/entry_gui.py`、`build/windows/panvariome_phase1_2_preview_final.spec`（原文件保持基线 SHA）。
- 未修改 Phase 1/2/3A/3C 核心、服务、Controller、UI 源码。
- 未修改 R/Shiny、`syri_suite`、`syri_online`、B1/B2/RBH/integrated/SyRI 算法，未开发新 CLI，未优化阈值/删除候选/自动导出。

## 17. 源代码回归测试

构建后重新运行源回归（与 Phase 3C 同一命令，新增 UI 集成测试最终为 10 条）：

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

结果：**231 passed, 7 warnings in 85.50s**（0 failed；warning 均为既有 matplotlib 多图提示）。
Phase 3C 补充 PySide 面板/对齐 QC 回归（59 passed, 1 warning）在本阶段未改源码，保持通过。

## 18. 已知限制与最终判断

### 已知限制 / 未执行项（PARTIAL 原因）

1. **B2 完整 HMMER 全流程**未在 EXE 中重跑（无真实 B2 Run/HMM 数据库）；已完成随包 hmmsearch 定位/版本/实际执行、示例 HMM 校验、B2 面板刷新。
2. **SyRI 完整端到端计算**未在 EXE 界面中重跑；已完成随包 Runtime 定位/SHA锁定校验/check_runtime PASS、minimap2 定位与版本、SyriPage 运行检查。未改变 SyRI 逻辑。
3. **Integrated Results 在 PySide 桌面版没有独立 UI Tab**；仅验证 Controller/Service API 与旧 4 Tab 未受影响。完整 Integrated UI 流程属于独立 Flet 入口（未在本阶段重建 Flet EXE）。
4. **人工鼠标/像素级交互验收未执行**；采用冻结 EXE 内脚本化 PySide6 控件/Controller 测试（真实 EXE 模块与 Qt）和真实桌面窗口启动存活验证。`--screenshot` 冻结态未使用（原入口不接受参数）。
5. **自检钩子**：最终 EXE 包含 `entry_gui_phase3d.py` 的环境变量守卫自检模块（`PANVAR_PHASE3D_SELFTEST=1` 才执行）；正常启动路径完全不读取该变量、无 UI/CLI 行为变化。若正式发布不需要测试钩子，可在下一版本移除后重新构建。
6. **意外写入事件**：已完整记录 12 个新增文件并隔离，修复后真实项目树恢复 0 变化；详情见第 14.2 节，未隐藏。
7. **Flet EXE 未重建**：Flet UI 属于独立入口，Phase 3C 源码已含新 Gene Family QC，但当前 `Flet_F4_2_90` 仍为 Phase 3C 前构建；本阶段按任务边界只构建桌面 PySide6 EXE，未覆盖任何 Flet 发布包。

### 最终判断

- 构建（A）：**PASS**（PyInstaller 成功、全部新模块/依赖/Qt 插件/外部工具进入最终 EXE）
- 独立运行（B）：**PASS**（独立临时目录启动存活、窗口可见、无 DLL/模块/Qt 插件错误、不写 EXE 目录/不依赖源码环境）
- Gene Family QC EXE 功能（C）：**PASS**（7 Profile/参数覆盖/CHI-LDOX 限制/真实 5 Family 基线一致/后台执行/重复提交阻断/候选字段与追溯/历史/显式导出含 Unassessed 策略）
- 原有功能（D）：**PARTIAL**（B1 读取与随包 DIAMOND/旧 Family QC 导出 PASS；B2 工具与 HMM 校验 PASS；SyRI Runtime 与 minimap2 PASS；Integrated PySide 无独立 UI；B2/SyRI 完整计算与人工 UI 交互未执行）
- 数据保护（E）：**PASS（含已披露并恢复的测试脚本意外写入事件）**
- 发布（F）：**PASS**（独立 ONEDIR 发布目录、EXE/CLI、BUILD_INFO、BUILD_LOG、PYINSTALLER_WARNINGS、DEPENDENCY_MANIFEST、MODULE_COLLECTION_AUDIT、SELFTEST_REPORT、PHASE3D_TEST_REPORT、SHA256SUMS 完整）

**整体：PARTIAL**（核心构建、独立启动、Gene Family QC 与发布验收全部通过；上述旧功能完整计算/人工交互/独立 Flet Integrated UI 未执行项未标称为 PASS）。

本阶段完成后停止：未创建安装程序、未发布到网络、未覆盖旧版软件、未修改软件版本号、未进入其他开发阶段。等待用户下一步明确指令。

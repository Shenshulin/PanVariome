# SyRI Windows Phase 1E：GUI 实施报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
基线：`docs/minimap2_windows/SYRI_WINDOWS_PHASE1E0_GUI_ARCHITECTURE_AUDIT.md`  
范围：Minimap2 + SyRI Analysis 一级页面；未开发任务管理界面以外的功能；未构建正式 EXE；未覆盖正式 r29 或 Phase 1C v2。

## 0. 结论

Phase 1E GUI 已实现并通过测试：

- 新增一级导航 `Minimap2 + SyRI Analysis`；
- Genome Collection 优先，支持外部 FASTA，二者可混用；
- Reference / Query 必须显式选择，禁止同文件；
- 不依赖 Preparation、proteins.fasta、CDS、GFF3、gene_protein_map.tsv；
- 不修改 SyRI/minimap2 后端、Runtime、spec、Genome 模型或其它分析模块；
- SyRI 专项 11 passed；相关 GUI/导航 26 passed；全量 1883 passed / 2 known failed / 1 skipped。

**具备进入 Phase 1E 实际 GUI 运行验证的条件**，但本阶段未做真实 GUI 端到端运行（仅 mock 单元测试 + 后端既有真实验证）。

## 1. 修改文件清单

| 文件 | SHA256 | 类型 | 理由 |
| --- | --- | --- | --- |
| `src/panvariome/gui/pages/syri.py` | `59f705e98177f8…f70deaf` | 新增 | SyRI 独立页面 |
| `src/panvariome/gui/services_syri.py` | `adca66205e6bda3…2bd0422bd` | 新增 | GUI 与后端适配、输入校验、任务封装 |
| `src/panvariome/gui/main_window.py` | `72a8f378ba1c48…b06d22857` | 修改 | 导航项、页面注册 |
| `tests/test_gui/test_syri_page.py` | `84c54d194795ce…5d70d3` | 新增 | 页面测试 |
| `tests/test_gui/test_syri_services.py` | `6384d6f604867b…dd383f3` | 新增 | Service 测试 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1E_GUI_IMPLEMENTATION.md` | 本报告 | 新增 | 实施记录 |

Git 状态：仅有用户原有的 `docs/screenshots/local-landing.png` 删除记录；本阶段未触碰。

保护文件未变：

| 文件 | SHA256 |
| --- | --- |
| SyRI 后端 | `130875d16e07421b31d61a19ce04ce307f09197e48132f0925ceba1f7dea8003` |
| minimap2 后端 | `d32fa16873757351fa33f1b23e215e308de83d03c8d88685c11467df3ebe1d6d` |
| PyInstaller spec | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` |
| Phase 1C v2 GUI | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` |
| 正式 r29 GUI | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` |

## 2. 页面结构

`SyriPage` 位于 `src/panvariome/gui/pages/syri.py`。

一级导航：

- `main_window.py:NAV_GROUPS` 的 `Genome Evolution` 增加：
  `("syri", "Minimap2 + SyRI Analysis", "SP_DirLinkIcon")`
- `self.pages` 注册 `SyriPage(overview.controller, self)`；
- **未加入 `PROJECT_KEYS`**，无项目时仍可用外部 FASTA。

页面区块：

1. **Genome Input**
   - Reference / Query 各有来源下拉：`Project Genome` / `External FASTA`；
   - 项目 Genome 下拉显示 Genome_ID 与 OK/MISSING；
   - 外部 FASTA 用 `PathPicker`；
   - 来源切换时只启用对应控件。

2. **Analysis Parameters**
   - preset：asm5 / asm10 / asm20，默认 asm5；
   - threads：默认 4；
   - output prefix：默认 sample；
   - output directory：`PathPicker(mode="dir")`；
   - `Check Runtime` 按钮和 Runtime 状态标签。

3. **Task Execution**
   - Run Analysis / Cancel；
   - 4 阶段进度条：输入检查 → minimap2+SyRI → 验证提交 → 完成；
   - 实时日志；
   - 最终状态标签。

4. **Results & Diagnostics**
   - 结果表：状态、Reference、Query、PAF、输出目录、Runtime、失败原因、警告、输出文件；
   - 诊断文本：后端 `format_syri_result()` 输出。

## 3. Service 调用链

`src/panvariome/gui/services_syri.py`：

```
SyriPage.run_analysis()
  → validate_syri_inputs()
  → submit_syri_task(runner, ...)
      → TaskRunner.submit(run_syri_task, ...)
          → run_syri_task(ctx, ...)
              → validate_syri_inputs()
              → syri_backend.run_syri_from_fasta(...)
              → result["input_snapshot"] = ...
      → TaskSignals.finished/failed/cancelled
  → SyriPage._on_finished()
      → result_to_rows()
      → run_result_summary()
```

Service 能力：

- `project_dna_fastas(controller)`：从 `controller.open_project()` 的完整 project dict 读取 `dna_fasta`；
- `describe_input(path)`：路径、可读性、大小、SHA256、序列数、染色体名、纯数字染色体名；
- `validate_syri_inputs(...)`：同文件、扩展名、存在性、非空、染色体诊断、输出冲突；
- `check_output_conflict(...)`：防止覆盖 `alignment.paf` 与 `<prefix>syri.*`；
- `check_syri_runtime(...)`：包装后端自检；
- `run_syri_task(...)`：TaskRunner 任务函数，阶段进度与日志；
- `result_to_rows()/run_result_summary()`：GUI 结果展示。

未重新实现 minimap2 或 SyRI 命令，所有实际执行走 `syri_backend.run_syri_from_fasta()`。

## 4. Genome Collection 输入实现

- 通过 `controller.open_project()` 获取完整 project dict；
- 遍历 `project["genomes"]`，筛选 `dna_fasta` 非空项；
- 生成只读列表：`genome_id / path / exists / bytes`；
- `project_snapshot()` 不用于取路径（只返回状态）；
- 不复制、不移动、不修改原始 FASTA；
- 项目关闭/重开后页面 `showEvent → refresh()` 重新读取项目数据；
- 不使用 Preparation 产物。

## 5. External FASTA 输入实现

- 每个 Reference/Query 都可切换为 `External FASTA`；
- 外部路径只作为本任务输入，不写入 Genome Collection；
- 支持 `.fa/.fasta/.fna` 及 `.gz`；
- 记录 SHA256、大小、染色体名与序列数；
- 无项目时页面仍可使用两个外部 FASTA。

## 6. Worker 生命周期

- 页面自建 `TaskRunner(self)`（与 MCScanX 页面模式一致）；
- `TaskContext` 提供进度/日志/取消；
- 任务在 `QThreadPool` 后台运行，页面切换不中断；
- `closeEvent()` 调用 `runner.cancel()` + `runner.wait(2000)`；
- 页面级 `TaskRunner` 同一时刻只允许一个任务；
- Cancel 只设置协作式取消标志；后端外部进程不会被 GUI 即时杀死，状态文案明确说明，不假装已终止。

## 7. 安全保护

- Reference/Query 不能指向同一文件；
- 输入必须存在、可读、非空、可解析；
- 纯数字染色体名直接阻止运行（SyRI 已知会拒绝）；
- 染色体无交集/部分匹配只警告，不自动改名或推断方向；
- 输出目录冲突默认拒绝；
- 后端仍使用 Phase 1D-2 的 staging + 原子提交 + 失败诊断；
- 结果目录冲突由 Service 前置检查与后端提交前复查双重保护。

## 8. 测试结果

| 测试 | 结果 |
| --- | --- |
| `tests/test_gui/test_syri_page.py` | 5 passed |
| `tests/test_gui/test_syri_services.py` | 6 passed |
| 新 SyRI GUI 测试合计 | **11 passed** |
| 相关 GUI/导航/MCScanX 回归 | **26 passed** |
| 全量回归 | **1883 passed / 2 failed / 1 skipped** |

2 个全量失败仍为已知 OrthoFinder golden 文件缺失，与本阶段无关。日志：`build/full_syri_phase1e.log`。

## 9. 未解决问题

1. 本阶段未做真实 GUI 端到端运行验证（仅单元测试 mock + 后端既有真实数据验证）；
2. 任务进度为粗粒度阶段，不是外部工具精确百分比；
3. GUI Cancel 不能立即终止外部进程，只标记请求；
4. 任务运行期间输入文件被移动/修改未做持续监控；
5. 外部 FASTA 任务配置尚未持久化，项目重开后不能恢复任务历史；
6. 未新增任务历史/结果浏览页面；
7. 未构建新 EXE，正式 r29 与 Phase 1C v2 未更新。

## 10. 进入 Phase 1E 实际运行验证的条件

**具备条件。**

下一步应：

- 用真实 GUI 打开 `Minimap2 + SyRI Analysis`；
- 在项目 Genome 与 External FASTA 两种来源下运行；
- 验证 Reference/Query 显式选择、进度/日志、结果表、诊断和输出目录保护；
- 再决定是否重新打包或切换正式版。

本阶段完成即停止，不自动打包、不发布、不覆盖任何历史产物。

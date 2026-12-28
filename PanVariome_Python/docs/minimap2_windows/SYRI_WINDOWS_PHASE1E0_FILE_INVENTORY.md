# SyRI Phase 1E-0：检查文件清单与 Phase 1E 文件计划

日期：2026-12-08  
范围：只读审计。本文件与架构审计报告是本阶段唯一新增文件。

## 1. 已检查文件

| 文件 | 关键类/函数 | 行号/范围 | 作用 |
| --- | --- | --- | --- |
| `pyproject.toml` | project.version | 项目元数据 | 当前 0.17.0a1 |
| `src/panvariome/gui/app.py` | `build_app()`, `main()` | 55-100 | GUI 入口，创建 MainWindow |
| `src/panvariome/gui/main_window.py` | `NAV_GROUPS`, `NAV`, `PROJECT_KEYS` | 43-76 | 导航注册 |
| 同上 | `MainWindow.__init__` / `self.pages` | 116-127 | 页面实例化与 QStackedWidget 注册 |
| 同上 | `goto()`, `_show_page()` | 281-298 | 页面切换 |
| 同上 | `_on_project_changed()` | 307-314 | 项目变更刷新 |
| `src/panvariome/gui/workers.py` | `TaskContext`, `TaskSignals`, `Task`, `TaskRunner` | 1-150 | 后台任务、进度、日志、错误、协作式取消 |
| `src/panvariome/gui/controllers/project_controller.py` | `open_project()`, `snapshot()` | 40-56 | 项目数据与快照 |
| `src/panvariome/gui/services_project.py` | `_file_state()` | 118-121 | 文件状态枚举 |
| 同上 | `open_project()` | 201-215 | 打开项目并验证输入引用 |
| 同上 | `validate_genome()` | 254+ | 单基因组校验 |
| 同上 | `project_snapshot()` | 530-552 | 项目概览快照 |
| `src/panvariome/homology/core/models.py` | `GenomeInput` | 70-105 | DNA/Protein/CDS/GFF 字段与序列化 |
| 同上 | `GenomeCollection.get()` / `genome_ids()` | 159-168 | 按 Genome_ID 查询 |
| `src/panvariome/homology/inputs/validator.py` | `validate_genome_input()` | 127-181 | FASTA/GFF 校验，CDS 重复 ID 策略 |
| `src/panvariome/gui/pages/project/project_overview.py` | batch pickers | 193-216 | Genome Collection 输入 |
| `src/panvariome/gui/pages/project/project_workspace.py` | `build_project_pages()` | 315-337 | 项目子页面拆分 |
| `src/panvariome/gui/pages/mcscanx.py` | `MCScanXPage` | 47+ | 独立一级页面范例 |
| `src/panvariome/gui/pages/og_analysis.py` | `OGAnalysisPage.__init__` | 47-50 | OG 页面范例 |
| `src/panvariome/gui/pages/sv.py` | `SvPage.__init__` | 161-164 | 结构变异页面范例 |
| `src/panvariome/integrations/minimap2_runtime.py` | `locate_minimap2`, `build_minimap2_command` | 57,105 | minimap2 定位与命令构造 |
| `src/panvariome/integrations/syri.py` | 全部后端接口 | 43,76,117,165,187,271,312,440,502 | Phase 1D-2 后端 |
| `tests/test_integrations/test_syri_backend.py` | 11 个测试 | 全文件 | Phase 1D-2 可靠性测试 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1D1_DEPLOYMENT.md` | 真实 chr4 验证报告 | 全文件 | GUI 前基线 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1D2_RELIABILITY.md` | 后端可靠性报告 | 全文件 | GUI 前后端状态 |

## 2. Phase 1E 预计新增/修改文件

| 路径 | 当前作用 | 预计变更 | 必要性 | 风险 | 是否影响其他模块 |
| --- | --- | --- | --- | --- | --- |
| `src/panvariome/gui/pages/syri.py` | 不存在 | 新增 `SyriPage`：输入、参数、状态、结果 | 必须 | 中 | 否 |
| `src/panvariome/gui/services_syri.py` | 不存在 | 新增 Service：项目 DNA 列表、输入校验、任务函数、结果转换 | 必须 | 中 | 否 |
| `src/panvariome/gui/main_window.py` | 导航/页面注册 | 增加 nav item、pages 实例、可选 runner | 必须 | 中 | 仅导航注册，不改现有页面逻辑 |
| `src/panvariome/gui/pages/__init__.py` | 页面导出 | 如需导出 `SyriPage` 则修改 | 可选 | 低 | 否 |
| `tests/test_gui/test_syri_page.py` | 不存在 | 页面初始化、输入选择、按钮/结果表测试 | 必须 | 低 | 否 |
| `tests/test_gui/test_syri_services.py` | 不存在 | 项目 DNA 列表、外部 FASTA、冲突保护、结果转换 | 必须 | 低 | 否 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1E_GUI.md` | 不存在 | Phase 1E 实施报告 | 必须 | 低 | 否 |
| `build/windows/panvariome_phase1_2_preview_final.spec` | 打包 spec | **预计不改**；`panvariome.integrations.syri` 已在 hiddenimports，新页面由 main_window 静态导入 | 否 | — | 否 |

## 3. 明确不必修改的文件

| 路径 | 理由 |
| --- | --- |
| `src/panvariome/homology/core/models.py` | C 方案只读引用 Genome；外部 FASTA 不写回 Genome Collection |
| `src/panvariome/gui/controllers/project_controller.py` | `open_project()` 已可返回完整 project dict；Service 层封装即可 |
| `src/panvariome/integrations/syri.py` | Phase 1D-2 已验证，不修改 |
| `src/panvariome/integrations/minimap2_runtime.py` | 已验证，不修改 |
| `src/panvariome/gui/pages/project/project_overview.py` | 不改 Genome Collection UI |
| `src/panvariome/gui/pages/sv.py` | 不改 SV Analysis |
| `src/panvariome/gui/pages/og_analysis.py` | 不改 OG Analysis |
| `src/panvariome/gui/pages/mcscanx.py` | 不改 MCScanX Analysis |
| `src/panvariome/gui/services_project_b1.py` | 不改 B1 |
| `src/panvariome/gui/services_project_b2.py` | 不改 B2 |
| R/Shiny 项目 | 禁止修改 |

## 4. 保护文件状态

| 项 | 审计时 SHA256 |
| --- | --- |
| SyRI 后端 | `130875d16e07421b31d61a19ce04ce307f09197e48132f0925ceba1f7dea8003` |
| minimap2 后端 | `d32fa16873757351fa33f1b23e215e308de83d03c8d88685c11467df3ebe1d6d` |
| SyRI 测试 | `95f9794e1836960eb2d23dae23fda1810af90abc9b5551eabc95158840b28d18` |
| Phase 1C v2 GUI | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` |
| Phase 1C v2 CLI | `b810b4406000005496e7b19d182ab07381b88bcde525034ff70aeec305bfe4eb` |
| 正式 r29 | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` |

本审计未修改上述文件。

## 5. 结论

最小实现路径为“新增页面 + 新增 Service + 修改 main_window 导航注册 + 新增测试”，不需要扩展 Genome 模型，不需要修改任何现有分析页面或后端 Runtime。主要风险集中在项目 DNA 路径只读引用、Reference/Query 方向明确选择、输出目录保护和 GUI 任务取消语义。

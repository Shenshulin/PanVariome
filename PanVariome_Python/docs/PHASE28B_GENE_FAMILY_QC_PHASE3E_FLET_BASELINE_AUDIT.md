# Phase 2.8B — Phase 3E Flet 基线审计
## Flet GUI Final Release Cleanup — Baseline Audit

- 日期：2026-12-26
- 目标：Flet GUI（`PanVariomeFlet.exe`）正式发布清理、构建与人工验收
- PySide6 边界：已弃用；本阶段不改 PySide6 源码、不构建 PySide6 EXE、不将 PySide6 作为人工验收目标
- 审计性质：只读，未修改源码/配置/发布包

## 1. 当前 Flet 正式版本与入口

### 1.1 Flet 源码与入口

| 项 | 值 |
|---|---|
| Flet 入口文件 | `flet_entry.py`（`ft.run(panvariome.flet_app.app.main)`；`ROOT/src` 仅开发态加入） |
| 主应用模块 | `src/panvariome/flet_app/app.py`（`main(page)`；左侧 rail 导航按钮 + 页面实例切换） |
| 新增 Gene Family QC 面板 | `src/panvariome/flet_app/gene_family_qc_view.py` |
| 共享展示适配层 | `src/panvariome/gui/gene_family_qc_ui.py` |
| QC Controller | `src/panvariome/gui/controllers/gene_family_qc_controller.py` |
| Phase 2 QC Service | `src/panvariome/gui/services_gene_family_qc.py` |
| Phase 1 QC Core | `src/panvariome/homology/family/gene_family_qc.py` |
| 正式 Flet spec | `PanVariomeFlet.spec`（入口 `flet_entry.py`；`pathex=src`；`datas=[external_tools]`；hiddenimports: `panvariome.flet_app.app` + matplotlib svg/pdf/agg；ONEDIR，console=False） |
| 构建/版本资源 | `build/fletpack49_tmp/5b45342e-e914-4272-ab95-98f69c8feb92`（spec 的 EXE version 文件） |
| 构建环境 | Python 3.12.10；Flet 1.1.4；PyInstaller 6.20.0 |

### 1.2 Flet 导航与结果页结构

- `main(page)` 注册视图：`project / genome / preparation / b1 / b2 / results / og / syri / mcscanx / settings / logs`。
- 新 Gene Family QC 区域位于 `ResultsView`：
  - `self.gene_family_qc_panel = GeneFamilyQCPanel(controller, notify)`；
  - 追加到旧 `qc_expander`（title `Family QC (B1/B2)`）的 controls 中，旧控件/旧回调保留为第一个 control；
  - `ResultsView.refresh()` 调用 `gene_family_qc_panel.refresh()`。
- 旧 Flet 功能位置：ProjectView / GenomeView / PreparationView / B1View / B2View / OGView / SyriView / McscanxView / SettingsView / LogsView 均在 `flet_app/`；Integrated Results 位于 `ResultsView.integrated_history_expander` / `integrate_expander`。

## 2. 历史 Flet 发布版本比较（保护目标）

| 发布目录 | 文件数 | 总大小 (bytes) | EXE 大小 (bytes) | EXE SHA256 | EXE mtime |
|---|---:|---:|---:|---|---|
| `release/Flet_F4_2_88_MCScanXDownloads` | 23,486 | 995,094,228 | 33,621,357 | `50d9c19a1ef53164b791b136e377f3c4720261dc8a87eeb4a7045d58a04dd7e7` | 2026-12-25 11:01:12 |
| `release/Flet_F4_2_89_MCScanXGeneQuery` | 23,486 | 995,132,615 | 33,635,735 | `9a639de2c8bb905af9e70882caa87271677f00c4506ae5d988489d61b0d306ae` | 2026-12-25 11:24:32 |
| `release/Flet_F4_2_90_SyriUploadOut` | 23,486 | 995,111,129 | 33,638,258 | `abe5fecbde2a56517f03b378d8e0f9f48b84bfb031d56c3bdae91af3f5e90c2c` | 2026-12-25 20:24:58 |

共同资源：

- `PanVariomeFlet/_internal/flet_desktop/app/flet-windows.zip`：44,627,392 bytes，SHA256 `08cd93a8d03c7460814cf2dfc0a055091ef7e8289245e3f29cf10b8ca73b143b`（三个版本一致）。
- `PanVariomeFlet/external_tools/`：diamond / hmmer / mcscanx / minimap2 / orthofinder / syri 六类工具。
- 历史构建配置：`PanVariomeFlet.spec`，PyInstaller ONEDIR。
- 历史 build logs：`build/pyi88_build.log`、`build/pyi89_build.log`、`build/pyi90_build.log`（均 PyInstaller 6.20.0 / Python 3.12.10）。
- 历史构建后处理：COLLECT 后 `_internal/external_tools` 被移至 `PanVariomeFlet/external_tools`；`_internal/flet_desktop/app/flet-windows.zip` 保留在 `_internal`（Flet 桌面客户端资源）。

### 2.1 历史 EXE 是否包含 Gene Family QC

检查 `build/pyi88_work/PanVariomeFlet/PYZ-00.pyz`、`pyi89_work...`、`pyi90_work...`（每个 5,443 modules）：

| 模块 | pyi88 | pyi89 | pyi90 |
|---|---|---|---|
| `panvariome.flet_app.app` | 存在 | 存在 | 存在 |
| `panvariome.flet_app.gene_family_qc_view` | **缺失** | **缺失** | **缺失** |
| `panvariome.gui.gene_family_qc_ui` | **缺失** | **缺失** | **缺失** |
| `panvariome.gui.controllers.gene_family_qc_controller` | **缺失** | **缺失** | **缺失** |
| `panvariome.gui.services_gene_family_qc` | **缺失** | **缺失** | **缺失** |
| `panvariome.homology.family.gene_family_qc` | **缺失** | **缺失** | **缺失** |

结论：`Flet_F4_2_88/89/90` 均构建于 Phase 3C Flet Gene Family QC 集成（2026-12-26）之前，**不包含**新 Gene Family QC 功能；因此必须以当前 Phase 3C 源码重新构建新版 Flet EXE，不能沿用旧版作为 QC 验收对象。三者均为受保护历史版本，不覆盖、不删除。

## 3. Flet 发布自检钩子审计

检查范围：

- `flet_entry.py`
- `PanVariomeFlet.spec`
- `src/panvariome/flet_app/*`
- 共享 QC 适配层/Controller/Service/Core
- 搜索关键词：`PANVAR_PHASE3D`、`PANVAR_PHASE3E`、`SELFTEST`、`selftest`、`phase3d_selftest`、测试专用启动分支/路径覆盖/页面入口

结果：

- Flet 入口/应用/spec 中**未发现** Phase 3D 发布自检环境变量、自检脚本或测试专用页面/启动分支。
- Phase 3D 自检钩子仅存在于 PySide6 专用文件 `build/phase3d/entry_gui_phase3d.py` 与 `build/phase3d/phase3d_selftest.py`，未被 Flet 构建引用。
- 正常业务功能：
  - `PANVAR_CONFIG_DIR` / `PANVAR_DATA_HOME` / `PANVAR_RESOURCE_DIR` 为项目既有用户配置/资源路径规则（正常业务配置，不是自检钩子，保留）；
  - `logging` / `notify` 为正常诊断与错误提示；
  - `SettingsView` 当前工具探测属于正常运行时检查；
  - `PanVariomeFlet.spec` 与 `flet_entry.py` 无测试分支。
- **自检钩子清理结论：NOT_APPLICABLE**（历史 Flet 版本与当前 Flet 源码均无 Phase 3D 测试自检钩子；不为形式统一而修改无关代码）。

## 4. Flet Gene Family QC 架构审计

调用链：

```text
Flet ResultsView
  └─ GeneFamilyQCPanel (src/panvariome/flet_app/gene_family_qc_view.py, ft.Container/ExpansionTile)
       └─ GeneFamilyQCController (src/panvariome/gui/controllers/gene_family_qc_controller.py)
            └─ services_gene_family_qc (Phase 2)
                 └─ homology/family/gene_family_qc (Phase 1)
```

### 4.1 Flet 页面检查

- 独立区域已注册到旧 `qc_expander.controls`，旧 `Family QC (B1/B2)` 控件保留。
- 页面为 `ft.Container`/Flet 控件，不是 PySide6 QWidget；无 PySide6/Qt/TaskRunner 依赖。
- 未复制 QC 规则/证据匹配/FASTA 过滤：评估、导出均调用 `GeneFamilyQCController` 方法；候选筛选调用共享 `gene_family_qc_ui.filter_candidates` 仅做展示筛选，导出始终由 `controller.export_filtered` 执行。
- 运行使用 `asyncio.to_thread` 调用同一个 Controller；也有 `run_qc_sync` 仅用于无事件循环测试/诊断路径。
- 历史加载/读取/JC 参数验证/恢复默认/Profile metadata 均调用共享 Controller/UI 适配层。

### 4.2 共享适配层 / Controller / Service / Core 检查

- `gene_family_qc_ui.py`：Profile 元数据、参数 schema 规格、参数 overrides/恢复默认、候选展示筛选与详情、导出预览/确认文本、历史行格式、证据路径恢复均可用。
- `gene_family_qc_controller.py`：`open_project`、`list_qc_runs`、`list_families`、`available_profiles`、`profile_info`、`parameter_schema`、`default_parameters`、`validate_parameters`、`resolve_parameters`、`evaluate`、`export_filtered`、`read_result`、`list_results`、`get_candidates`、`get_rule_status_distributions` 均支持；异常为结构化 `GeneFamilyQCControllerException`；重复提交锁定；自定义 `out_dir` 读取通过显式 out_dir 支持。
- `services_gene_family_qc.py` / `gene_family_qc.py`：Flet 所需 B1/B2/integrated 证据组装、评估、输出、显式导出全部具备。
- 用只读检索确认共享链中未导入 `PySide6` / Qt 控件；`gene_family_qc_controller.py` 中的 `submit_evaluate` 仅是按现有 Controller 约定接收 duck-typed `TaskRunner` 的接口，Flet 运行路径使用 `asyncio.to_thread`，不依赖 Qt。

### 4.3 禁止项检查

- Flet 页面不调用 PySide6 QWidget：确认。
- Flet 页面不依赖 Qt 信号/Qt TaskRunner：确认。
- Flet 与 PySide6 使用同一 Controller/Service/Core 规则：确认（共享同一实现）。
- Flet 不通过修改原始项目文件展示结果：确认（评估/导出仅写 Controller 指定输出/项目运行目录；测试使用镜像与隔离 output）。

## 5. 构建基线决策

- 使用当前 Phase 3C 源码 + 既有正式 `PanVariomeFlet.spec`（ONEDIR）构建新版本。
- 新发布目录固定为 `release/phase3e_flet/`；不覆盖 `Flet_F4_2_88/89/90`、`release/phase3d/`、`release/phase3e/`。
- 沿用既有 Flet 后处理：构建后把 `PanVariomeFlet/_internal/external_tools` 移至 `PanVariomeFlet/external_tools`；`flet-windows.zip` 由 PyInstaller Flet hook 生成到 `_internal/flet_desktop/app/`。
- 不修改软件版本号（`0.17.0a1`），不重建/修改 PySide6 EXE，不修改 Phase 1/2/3A/3C 业务规则。
- 人工验收使用独立隔离环境 `build/phase3e_flet/isolated_test/`（app 副本、独立 user_config/user_data/projects/output/logs），并对真实项目镜像做写入路径审计。

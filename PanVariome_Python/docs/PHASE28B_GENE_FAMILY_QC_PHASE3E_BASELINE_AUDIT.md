# Phase 2.8B — Phase 3E 发布基线审计
## Phase 3D Release Baseline Audit

- 日期：2026-12-26
- 阶段：Phase 3E — Final Release Cleanup & Manual GUI Acceptance
- 审计性质：只读审计，未修改源码/配置/发布包
- 审计对象：Phase 3D 最终发布包 `release/phase3d/` 与相关源码/打包配置

## 1. 审计依据

已核对：

- `docs/PHASE28B_GENE_FAMILY_QC_PHASE3D_REPORT.md`
- `release/phase3d/BUILD_INFO.json`
- `release/phase3d/PHASE3D_TEST_REPORT.md`
- `release/phase3d/MODULE_COLLECTION_AUDIT.json`
- `release/phase3d/PHASE3D_SELFTEST_REPORT.json`
- `release/phase3d/SHA256SUMS.txt`
- `build/phase3d/accidental_write_incident.json`
- `release/phase3d/PanVariome/PanVariome.exe` 实际文件哈希

## 2. 源码与配置基线

### 2.1 软件/仓库基线

| 项 | 值 |
|---|---|
| 项目根目录 | `D:\syri\PanVariome_Python` |
| 软件版本 | `0.17.0a1`（未修改） |
| Git 仓库根 | `D:/syri`，分支 `main`，HEAD `fc67113ed9956a3fbc2f1960df712acb78a7cd5e` |
| 工作区既有无关变更 | `D ../docs/screenshots/local-landing.png`（保留未动） |
| 源码跟踪状态 | `git ls-files PanVariome_Python` 为空，源码未被父仓库跟踪；以文件 SHA256 记录基线 |
| Python / PySide6 / PyInstaller | 3.12.10 / 6.8.3 / 6.20.0 |

### 2.2 关键文件 SHA256 基线（Phase 3D 构建时）

| 文件 | SHA256 |
|---|---|
| `build/phase3d/entry_gui_phase3d.py` | `0992e1b878003be4b393c90f58db738f9ef8cade881037e3afa765c6eb0fa495` |
| `build/phase3d/phase3d_selftest.py` | `a97105dbc8e04090327d15a09f1cfb47e6a573c479d93a9ef3822ee387b1e439` |
| `build/phase3d/panvariome_phase3d.spec` | `bf7b6d541971c9f106abfc3b3c91a5e0b19964538c80ecc364efdcf05500c81a` |
| `build/windows/entry_gui.py`（正式原始入口，未改） | `38cfd8e1edbd86f324624ec3b5fecae5c07c9d4142132c73de383c423acaf7ad` |
| `build/windows/panvariome_phase1_2_preview_final.spec`（正式原始 spec，未改） | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` |
| `src/panvariome/gui/main_window.py` | `cbe0293a5864528177caa35bb2a1600ef991e56facf7db302382dd841540065a` |
| `src/panvariome/gui/pages/project/project_gene_family_qc.py` | `e96eecc59bfe17a6658597e602188885016a3d252d5f0356503bc36aff61cb06` |
| `src/panvariome/gui/controllers/gene_family_qc_controller.py` | `4290ed1df8f2d200ccad6b5ca658b926de5a72fd5958e1a7dc411890df5dc4b0` |
| `src/panvariome/gui/services_gene_family_qc.py` | `9998f3a807a49fddf79730fba4f07690bdc50f1d9df588890e990ec4cf8576c6` |
| `src/panvariome/homology/family/gene_family_qc.py` | `48b533737e595e78f6b271459324970b25f5e954ed26cdf9c0faf20ccc5e507d` |

## 3. Phase 3D 最终 EXE 基线

| 项 | 值 |
|---|---|
| 发布目录 | `release/phase3d/` |
| GUI EXE | `release/phase3d/PanVariome/PanVariome.exe` |
| GUI EXE 大小 | 28,868,131 bytes |
| GUI EXE SHA256 | `4d4762792d7b41bc04f9b9b561ddac732a3c6bff78441b7aa4c815bd5471623f` |
| CLI EXE | `release/phase3d/PanVariomeCLI/PanVariomeCLI.exe` |
| CLI EXE 大小 | 22,356,162 bytes |
| CLI EXE SHA256 | `294543ded4d0d26c0c5a253c43908e59df80c615df96c8c7693b5171f0a726f0` |
| 构建 spec | `build/phase3d/panvariome_phase3d.spec` |
| GUI 入口 | `build/phase3d/entry_gui_phase3d.py` |
| 发布模式 | ONEDIR |
| 发布文件数 / 总大小 | 18,007 / 约 1.087 GB |
| `SHA256SUMS.txt` 条目 | 18,006（不含自身），Phase 3D 全量二次校验 0 不匹配 |
| `PYZ-00.pyz` | 4,644 modules，含 5 个新 Gene Family QC 模块与 `phase3d_selftest` |
| Phase 3D 自检状态 | PASS（10,100 checks / 0 failed） |
| Phase 3D 数据保护事件 | 测试脚本导致真实 phase26 项目新增 12 文件，已隔离到 `build/phase3d/live/quarantine_accidental_write/` 并恢复原始树；记录于 `build/phase3d/accidental_write_incident.json` |

## 4. 发布自检钩子位置与调用关系

### 4.1 具体源码位置

1. **入口触发代码**：`build/phase3d/entry_gui_phase3d.py`
   - `main()` 中：
     ```python
     multiprocessing.freeze_support()
     if os.environ.get("PANVAR_PHASE3D_SELFTEST") == "1":
         import phase3d_selftest
         return int(phase3d_selftest.run_selftest())
     from panvariome.gui.app import main as gui_main
     return int(gui_main([]))
     ```
2. **自检实现模块**：`build/phase3d/phase3d_selftest.py`
   - 读取环境变量 `PANVAR_PHASE3D_CONFIG` 指向的 JSON；
   - 驱动 PySide6 `MainWindow` / `GeneFamilyQCPanel` / Controller / 服务并写 `selftest_report.json`；
   - 包含 9 个自检 section（runtime_paths、main_window_and_navigation、profiles_and_parameters、real_qc_cases、explicit_export、b1_and_legacy_family_qc、b2_regression、syri_regression、integrated_regression）。
3. **打包配置引用**：
   - `build/phase3d/panvariome_phase3d.spec`：
     - GUI `Analysis([str(SPEC_DIR / "entry_gui_phase3d.py")], pathex=[str(SRC), str(SPEC_DIR)], ...)`；
     - `pathex` 包含 `build/phase3d`，使 `import phase3d_selftest` 可解析并进入 `PYZ-00.pyz`；
     - 未将 `phase3d_selftest` 放入 hiddenimports，但它通过入口模块内的静态 `import phase3d_selftest` 被 PyInstaller 收集。

### 4.2 调用入口与触发条件

- 触发条件：进程环境变量 `PANVAR_PHASE3D_SELFTEST=1`。
- 配套变量：`PANVAR_PHASE3D_CONFIG=<selftest_config.json 路径>`。
- 调用链：
  `PanVariome.exe` → `entry_gui_phase3d.main()` →
  `os.environ.get("PANVAR_PHASE3D_SELFTEST") == "1"` → `import phase3d_selftest` →
  `phase3d_selftest.run_selftest()` → 写 `selftest_report.json` 并退出。
- 正常启动路径：若未设置该变量（或值不是 `"1"`），跳过自检，调用
  `panvariome.gui.app.main([])`，与原 `build/windows/entry_gui.py` 的正常路径一致。

### 4.3 对正常运行的影响

- 正常启动不受影响：Phase 3D 已验证正常窗口启动存活、窗口标题 `PanVariome 2.0`、无自检执行。
- 但该钩子存在于最终 EXE 中：
  - `PYZ-00.pyz` 包含 `phase3d_selftest` 模块；
  - 任意能够设置进程环境变量的调用方可用 `PANVAR_PHASE3D_SELFTEST=1` 触发内部测试流程（不属于产品 CLI/UI 功能）；
  - 属于 Phase 3D 发布验证专用代码，不应保留在可交付正式 EXE 中。
- 未与正常业务逻辑耦合：入口钩子仅位于打包入口文件，不影响 `panvariome.gui.app`、`MainWindow`、Gene Family QC Controller/Service/UI 模块。

### 4.4 是否有独立测试用途

- 是。`build/phase3d/phase3d_selftest.py` 是 Phase 3D 冻结 EXE 自动验证脚本，属于构建验证工具；Phase 3E 移除后保留在 `build/phase3d/` 作为历史构建验证材料，不再包含在 phase3e EXE 或打包入口依赖链中。
- `build/phase3d/phase3d_selftest.py` 与 `build/phase3d/entry_gui_phase3d.py` 为 Phase 3D 专用文件，**不删除**，作为 Phase 3D 可追溯基线保留。

## 5. 计划移除的具体代码范围（Phase 3E）

原则：只移除冻结 EXE 验证钩子，不改业务源码，不做大规模重构。

1. 新建清理后的打包入口 `build/phase3e/entry_gui_phase3e.py`：
   - 内容与正式 `build/windows/entry_gui.py` 等价：
     ```python
     import multiprocessing

     def main() -> int:
         multiprocessing.freeze_support()
         from panvariome.gui.app import main as gui_main
         return int(gui_main([]))

     if __name__ == "__main__":
         raise SystemExit(main())
     ```
   - 不包含 `PANVAR_PHASE3D_SELFTEST` / `PANVAR_PHASE3D_CONFIG` 读取，
   - 不 import `phase3d_selftest`，不引用 `build/phase3d`。
2. 新建清理后的打包 spec `build/phase3e/panvariome_phase3e.spec`：
   - 以 `build/phase3d/panvariome_phase3d.spec` 为基础（其来源为正式 spec + Phase 3D 资源路径/布局修复 + 新 QC hiddenimports）；
   - GUI script 改为 `build/phase3e/entry_gui_phase3e.py`；
   - `pathex` 移除 `str(SPEC_DIR)`（不再需要解析 `phase3d_selftest`），仅保留 `str(SRC)`；
   - 不包含 `phase3d_selftest`（不添加 hiddenimport，不提供其所在目录）；
   - 输出 fallback 改为 `release/phase3e`；
   - 保留 onedir、GUI+CLI 双 Analysis、datas、excludes、既有 hiddenimports、新 QC hiddenimports、外部工具复制布局不变。
3. 验证：`PYZ-00.pyz` 中不存在 `phase3d_selftest`；入口字符串/二进制中不再包含 `PANVAR_PHASE3D_SELFTEST`、`PANVAR_PHASE3D_CONFIG`；`release/phase3e` 构建成功。
4. Phase 3D 原有文件（`release/phase3d/`、`build/phase3d/entry_gui_phase3d.py`、`build/phase3d/phase3d_selftest.py`、`build/phase3d/panvariome_phase3d.spec`）全部保留不动。

## 6. 是否存在其他测试专用逻辑

审计结果：

1. **存在于业务入口但不可由冻结 EXE 触发的参数**：
   - `src/panvariome/gui/app.py` 的 `main(argv)` 保留 `--screenshot`、`--page` 参数（源码级 GUI 冒烟/截图辅助）；
   - 冻结入口 `entry_gui.py` / Phase 3E 新入口固定调用 `gui_main([])`，不传递命令行参数，因此 `--screenshot`/`--page` 在正式 EXE 中不可触发；
   - 属于既有开发/测试辅助接口，不属于 Phase 3D 新增发布自检钩子，本阶段按“不得修改无关业务源码”原则保留不动。
2. **`build/phase3d/phase3d_selftest.py` / `entry_gui_phase3d.py`**：
   - 唯一 Phase 3D 新增的发布自检钩子，Phase 3E 将其从正式 EXE 依赖链/打包入口移除，仅保留在 `build/phase3d/` 作为历史验证材料。
3. **其他测试文件**：`tests/` 下测试代码不进入打包入口/依赖链（spec 排除 `pytest` 等，且未导入 tests）；既有测试目录保留。
4. **`probe*.spec` / `build/flet*` 等其他历史构建配置**：不在 Phase 3D/3E 正式桌面 EXE 构建链中，未修改。
5. **业务模块（Gene Family QC Controller/Service/UI/Core、B1/B2/SyRI、旧 Family QC）**：
   - 未发现任何 Phase 3D 测试钩子或测试专用环境变量分支；
   - `PANVAR_CONFIG_DIR` / `PANVAR_DATA_HOME` 属于项目既有用户目录配置（正常运行配置，不是自检钩子）；
   - 本阶段不移除、不修改这些正常配置与日志/错误处理逻辑。

## 7. 审计结论

- Phase 3D 基线清晰可追溯，发布包/旧版本/软件版本号完整。
- 发布自检钩子位置明确、与业务逻辑无耦合，可按计划在 Phase 3E 从正式 EXE 打包入口中移除。
- 无其他 Phase 3D 新增测试专用代码进入正式业务模块；`--screenshot`/`--page` 为既有源码级辅助参数且冻结入口固定传空 argv，不可从正式 EXE 触发。
- 下一步进入 Phase 3E：创建清理入口与 spec、回归测试、构建 `release/phase3e/`、建立严格隔离的人工 GUI 验收环境并执行最终人工验收。

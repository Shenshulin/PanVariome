# SyRI Windows Phase 1C：隔离正式打包集成

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
构建目录：`release\SyRI_Phase1C_Test`（首版）与 `release\SyRI_Phase1C_Test_v2`（含最新修复的推荐版）  
范围：隔离测试包；未覆盖正式 r29，未发布，未开发 GUI/任务管理。

## 0. 结论

Phase 1C **通过隔离打包验证**，满足进入 Phase 1D 的技术条件：

- SyRI Runtime 已正式部署到 `external_tools/syri/runtime`；
- PyInstaller spec 已能复制完整 Runtime 并保留目录结构；
- 冻结态 Runtime 自检、SHA/版本硬校验、端到端 PAF→SyRI 全部通过；
- 中文/空格路径、移动安装目录、最小 PATH 均通过；
- 全量回归 1866 passed / 2 known failed / 1 skipped；
- 正式 EXE 目录未覆盖。

不得据此直接发布；Phase 1D 仍需单独批准。

## 1. 基线保护

| 项 | 值 |
| --- | --- |
| 正式 EXE | `release/B1_MultiFamily_Release/PanVariome/PanVariome.exe` SHA256 `1f0175e2520b0145…` |
| 正式目录 | 未覆盖、未移动 |
| 历史测试包 | 未删除、未覆盖 |
| 新构建目录 | `release/SyRI_Phase1C_Test` 与 `..._v2`（新建） |
| 基线文件 | `build/syri_phase1c_baseline.txt` |

## 2. 修改文件清单

| 文件 | 变更 |
| --- | --- |
| `src/panvariome/integrations/syri.py` | 冻结态禁止 dev 回退；Runtime 锁/SHA/版本硬校验；输入/输出路径绝对路径解析 |
| `tests/test_integrations/test_syri_backend.py` | 新增冻结态定位、锁/版本失败测试 |
| `build/windows/panvariome_phase1_2_preview_final.spec` | 新增 `SYRI_RUNTIME_DIR` 存在性检查、hiddenimports、`_copy_tree` 到 `external_tools/syri/runtime` |
| `external_tools/syri/runtime/` | 从 Phase 1A Runtime 复制，新增/更新 `BUILD_INFO.json`、`runtime-lock.json`、`SHA256SUMS`、`LICENSE.txt` |
| 本报告 | 新增 |

未修改：GUI、任务管理、正式 EXE/发布目录、minimap2 Runtime、B1/B2/OG/SV/MCScanX/OrthoFinder、R/Shiny。

## 3. Runtime 部署结构

```
release/SyRI_Phase1C_Test_v2/PanVariome/external_tools/syri/runtime/
├── python/                       # Python 3.12.10 embeddable
├── syri_src/syri/                # SyRI v1.8.2 + 6 个 .pyd
├── bin/run_syri.py
├── bin/check_runtime.py
├── syri_api.py
└── metadata/
    ├── BUILD_INFO.json
    ├── BUILD_INFO.txt
    ├── runtime-lock.json
    ├── SHA256SUMS
    ├── LICENSE.txt / SYRI_LICENSE.txt / PYTHON_LICENSE.txt
    └── requirements-lock.txt
```

- 复制前后均为 10,353 文件、约 368 MB；
- 校验清单覆盖 **6,384 个必要文件**（排除运行时会变化的 `__pycache__`）；
- `runtime-lock.json` SHA256：`37de72018ab1f543609736b0c547f411388a75326312c2e8c0d4b1f08a4476c6`；
- 该锁哈希已写入主程序 `syri.py` 常量 `EXPECTED_RUNTIME_LOCK_SHA256`，运行时不匹配即拒绝启动。

版本锁定：

| 组件 | 版本 |
| --- | --- |
| Python | 3.12.10 |
| SyRI | 1.8.2 / commit `acf72ccf47beffaaeade849fd258827ef24bedf4` |
| NumPy | 2.5.5 |
| pandas | 3.1.2 |
| SciPy | 1.18.1 |
| igraph | 1.0.0 |
| minimap2 | 2.31-r1302，SHA256 `637bbc4b…` |

## 4. spec 修改

- `SYRI_RUNTIME_DIR = PROJECT_ROOT / "external_tools" / "syri" / "runtime"`；
- 构建前检查 `python.exe` 存在；
- GUI hiddenimports 增加 `panvariome.integrations.syri`；
- CLI hiddenimports 同步增加；
- `_copy_tree(SYRI_RUNTIME_DIR, GUI_DIR/"external_tools"/"syri"/"runtime")`；
- 未改 DIAMOND/HMMER/MCScanX/minimap2/OrthoFinder 复制逻辑；
- 未把 Embedded Python 内容合并到 EXE 根目录。

## 5. 冻结态路径定位

- `app_dir()` 冻结态 = EXE 目录；
- `locate_syri_runtime()` 冻结态候选：显式路径 → `PANVAR_SYRI_RUNTIME` → `app_dir()/external_tools/syri/runtime`；
- 开发目录回退仅在 `not apppaths.is_frozen()` 时启用；
- 单元测试覆盖：
  - 非冻结态仅 dev 目录存在 → 使用 dev；
  - 冻结态仅 dev 目录存在 → 抛 `未找到 SyRI`；
  - 冻结态 external_tools 存在 → 使用 external_tools；
- v2 冻结布局真实验证：`locate` 命中 `release/SyRI_Phase1C_Test_v2/PanVariome/external_tools/syri/runtime`，校验 6,384 文件通过。

## 6. Runtime 依赖隔离

- 子进程环境仅 `SystemRoot`、系统 PATH、`PYTHONNOUSERSITE=1`；
- `sys.path` 仅 Runtime 内部：`python312.zip`、`python/`、`Lib/site-packages`、`syri_src`；
- 不依赖系统 Python、主程序 site-packages、编译器、MSYS2/RTools、网络；
- DLL：`python312.dll`、`VCRUNTIME140.dll`、Windows UCRT、KERNEL32，均由 Runtime 或 Windows 提供；
- 未发现开发目录绝对路径或私有 DLL 依赖。

## 7. 测试结果

### 7.1 构建产物

| 项 | v1 | v2 |
| --- | --- | --- |
| 路径 | `release/SyRI_Phase1C_Test` | `release/SyRI_Phase1C_Test_v2` |
| 体积 | 1.1 GB | 1.1 GB |
| 文件数 | 18,011 | 18,012 |
| GUI SHA256 | `46b81cab…85c998` | `c17ed06a…305ec7a9` |
| CLI SHA256 | `bdee200f…65c9980` | `b810b440…4fe4eb` |
| Runtime 自检 | PASS | PASS |
| 推荐 | 否（缺少最终路径修复） | **是** |

### 7.2 冻结态验证（v2）

| 测试 | 结果 |
| --- | --- |
| GUI 启动 | 存活 |
| Runtime 自检 | PASS（825 ms 量级） |
| Python/SyRI/依赖版本 | PASS |
| 6 个 Cython 扩展 | 全部可导入 |
| SHA256 / 版本硬校验 | PASS，6,384 文件 |
| minimap2 定位/版本 | PASS |
| 最小 PATH | PASS |
| 中文/空格安装路径 | GUI 存活、Runtime 自检 PASS |
| 移动安装目录 | v1 复制到中文空格路径后 GUI/自检 PASS |
| PAF→SyRI 端到端 | rc=0，输出与 Phase 0E 基线逐字节一致 |
| 重复运行 | `.out/.summary/.vcf` 一致 |

### 7.3 后端测试

`tests/test_integrations/test_syri_backend.py`：5 passed。

覆盖：定位/自检/版本、PAF 基线与覆盖拒绝、FASTA→minimap2→SyRI、冻结态无 dev 回退、锁/版本不匹配拒绝。

### 7.4 全量回归

```
1866 passed, 2 failed, 1 skipped
```

2 个失败仍是已知 OrthoFinder golden 缺失：

- `test_sequence_id_mapping_from_golden`
- `test_golden_conversion_gene_integrity_and_og_pipeline`

缺失文件示例：`docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/WorkingDirectory/SpeciesIDs.txt`，调用链 `orthofinder_result.py:parse_species_ids()`。与本次修改文件无直接关系，未计入通过。

## 8. 异常与进程清理

- 超时：`run_syri_paf(timeout=0.5)` 抛 `PanVariomeError: SyRI 超时：0.5s`；
- 超时后检查：未发现 SyRI / multiprocessing 子进程残留；
- 测试期间启动的 GUI 进程已停止；
- 未实现完整取消语义或进程树强杀；不能把 timeout 描述为完整任务取消。

## 9. 输出一致性

冻结 Runtime 生成的 `synsyri.out`、`synsyri.summary`、`synsyri.vcf` 与 Phase 0E 基线 **逐字节一致**。重复运行结果一致。

## 10. 发布包体积与性能

| 项 | 值 |
| --- | --- |
| 当前正式 EXE 目录 | 约 731 MB |
| SyRI Runtime | 约 368 MB |
| minimap2 | 1.5 MB |
| 测试包 v2 | 约 1.1 GB / 18,012 文件 |
| Runtime 自检 | <1 s |
| 小型合成数据端到端 | 约 2.7 s |

不代表大型油菜基因组性能。

## 11. 未解决风险

1. pysam/BAM/SAM 不包含；PAF 第一版；
2. Linux 未验证；
3. 源码归档 SHA256 与 conda recipe 声明不一致（commit 已固定）；
4. 标量 `long` / `cpp_map[long]` 未改，坐标 >2^31 未验证；
5. 无完整取消/进程树清理；
6. 未开发 GUI、任务管理；
7. 正式发布目录未更新，当前测试包不能直接发布；
8. SHA 校验每次运行需要遍历 6,384 文件，有启动开销。

## 12. Phase 1D 条件

**满足进入 Phase 1D 的技术条件**：隔离打包与冻结态端到端已通过，v2 推荐作为后续基线。

进入 Phase 1D 前仍需：

- 明确 GUI/任务管理范围与取消语义；
- 决定是否纳入 pysam/BAM/SAM；
- 安排大型基因组性能测试；
- 不要覆盖正式 EXE，直到单独批准发布。

本阶段到此停止，等待批准。

# SyRI Windows Phase 1B.1：正式打包前审计

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
范围：只读审计；未修改源码、spec、EXE、Runtime、GUI、任务管理。  
结论：**有条件进入 Phase 1C**。当前实现可作为打包基础，但必须先修正 3 个阻断项（见第 9 节），不能直接发布。

## 1. 审计文件

| 文件/目录 | 用途 |
| --- | --- |
| `src/panvariome/integrations/syri.py` | Phase 1B 后端实现 |
| `tests/test_integrations/test_syri_backend.py` | 后端测试 |
| `dev/syri_windows_phase1a/runtime/` | Phase 1A 独立 Runtime |
| `external_tools/minimap2/` | 已验证 minimap2 |
| `build/windows/panvariome_phase1_2_preview_final.spec` | 当前打包 spec |
| `src/panvariome/core/apppaths.py` | `app_dir()` 与冻结态路径 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1A_RUNTIME.md` | Phase 1A 报告 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1B_BACKEND.md` | Phase 1B 报告 |
| `dev/syri_windows_phase1b/` | **不存在**（无额外 Phase 1B 目录） |

证据类型：源码检查、静态检查、本机真实运行（Runtime 自检/端到端/路径定位模拟）；未进行正式打包或冻结 EXE 测试。

## 2. 当前 Runtime 结构

```
dev/syri_windows_phase1a/runtime/
├── python/                      345 MB
│   ├── python.exe
│   ├── python312.dll / vcruntime140*.dll / python3.dll
│   ├── python312.zip             # 标准库
│   └── Lib/site-packages/        # numpy/scipy/pandas/igraph/psutil...
├── syri_src/syri/               21 MB  # SyRI v1.8.2 + 6 个 .pyd
├── bin/run_syri.py
├── bin/check_runtime.py
├── syri_api.py
└── metadata/                    BUILD_INFO, requirements-lock, LICENSE, SHA256SUMS
```

- Runtime 体积：**366 MB**
- 文件数：**10,350**
- 当前正式 EXE 目录：**731 MB / 7,657 文件**
- minimap2：**1.5 MB**
- 预计打包后总大小：约 **1.10 GB**（731 MB + 366 MB，未压缩）

## 3. 正式部署目录设计（建议）

```
PanVariome/
├── PanVariome.exe
├── _internal/                         # 主程序 Python/PySide6
└── external_tools/
    ├── diamond/  hmmer/  mcscanx/  minimap2/
    └── syri/
        └── runtime/
            ├── python/                # 嵌入式 Python，完整目录
            ├── syri_src/              # SyRI + .pyd
            ├── bin/                   # run_syri.py / check_runtime.py
            ├── syri_api.py
            └── metadata/              # BUILD_INFO / lock / LICENSE / SHA256SUMS
```

必须整目录复制，不能只挑 `.exe/.pyd`：

- `python312.zip`（标准库）
- `python312.dll`、`vcruntime140.dll`、`vcruntime140_1.dll`、`python3.dll`
- `Lib/site-packages`（numpy/scipy/pandas/igraph/psutil 等）
- `syri_src/syri` 下 6 个 `.pyd`
- `bin/`、`metadata/`、许可证

依赖检查见第 5 节；不能按文件名猜测完整性。

## 4. 路径定位审计

### 4.1 源码检查

`locate_syri_runtime()` 顺序：

1. 显式 `runtime_root`
2. `PANVAR_SYRI_RUNTIME`
3. `app_dir()/external_tools/syri/runtime`
4. `app_dir()/dev/syri_windows_phase1a/runtime`（开发回退）

`app_dir()`：

- 开发态：工程根；
- 冻结态：`Path(sys.executable).parent`（EXE 所在目录）。

### 4.2 静态检查结论

- 正式布局下，第 3 项会命中 `PanVariome/external_tools/syri/runtime`，**不需要**第 4 项；
- 第 4 项是**无条件**的：如果 EXE 旁边存在 `dev/syri_windows_phase1a/runtime`，冻结态也会使用它；如果 `external_tools/syri/runtime` 缺失但 dev 目录存在，会静默回退，掩盖打包遗漏；
- 正式冻结态不应依赖 `dev/`；这是 Phase 1C 的**阻断项 1**。

### 4.3 真实运行验证（模拟 app_dir）

用假目录 + monkeypatch `_app_dir()` 测试：

| 场景 | 结果 |
| --- | --- |
| `external_tools` 与 `dev` 同时存在 | 选择 `external_tools`（正确） |
| 只有 `dev` 存在 | 选择 `dev`（说明回退会被触发） |
| 路径含空格 | 正常定位 |
| 路径含中文 | 正常定位 |
| 显式 `runtime_root` | 优先使用 |
| `PANVAR_SYRI_RUNTIME` | 代码支持（未单独跑，逻辑与显式一致） |

未做：冻结 EXE、安装目录移动、真实中文/空格安装路径。原因：本阶段禁止打包；这些必须在 Phase 1C 冻结包中补测。

## 5. 依赖完整性

### 5.1 Python 依赖

Runtime 自带：

- Python 3.12.10 embeddable
- numpy 2.5.5
- pandas 3.1.2
- scipy 1.18.1
- igraph 1.0.0
- psutil 7.2.2
- Cython 仅构建时需要；运行不需要
- pysam **不包含**（PAF 第一版）

`requirements-lock.txt` 已存在。`sys.path` 实测只包含 Runtime 内部路径：

```
runtime/python/python312.zip
runtime/python
runtime/python/Lib/site-packages
runtime/syri_src
```

### 5.2 DLL 检查

`objdump -p`：

- `python.exe`：`python312.dll`、`VCRUNTIME140.dll`、Windows UCRT `api-ms-win-crt-*`、`KERNEL32.dll`
- 6 个 `.pyd`：`python312.dll`、Windows UCRT、`KERNEL32.dll`

Runtime 的 `python/` 目录已包含：
`python312.dll`、`python3.dll`、`vcruntime140.dll`、`vcruntime140_1.dll`、`libcrypto-3.dll`、`libssl-3.dll`、`libffi-8.dll`、`sqlite3.dll`。

未发现：
- MSYS2 / RTools DLL
- 开发目录私有 DLL
- system Python / system site-packages 依赖
- 网络依赖

### 5.3 路径引用

扫描 Runtime 的 `.pth/.json/.cfg/.txt`：未发现 `D:/syri/PanVariome_Python` 绝对路径。`distutils-precedence.pth` 为相对导入。

## 6. PyInstaller 集成设计（不修改 spec）

建议：

1. **不要**把 Embedded Python 放进 `datas` 或 `binaries`；PyInstaller 会扫描/合并 DLL，破坏 Embedded Runtime 结构。
2. 在 `COLLECT` 后使用 `_copy_tree(SYRI_RUNTIME_SRC, GUI_DIR/"external_tools"/"syri"/"runtime")`，与 DIAMOND/HMMER/MCScanX 同一模式。
3. `SYRI_RUNTIME_SRC` 建议：构建期 `dev/syri_windows_phase1a/runtime`；或先把 Runtime 正式放到 `external_tools/syri/runtime` 再复制。
4. GUI hiddenimports 增加 `panvariome.integrations.syri`（若 GUI 后续调用）；后端模块本身很轻。
5. 主程序与 SyRI Runtime 完全隔离：主程序只通过 `subprocess` 调用 Runtime 内 `python.exe`，不 import SyRI。
6. 冻结态定位依赖 `app_dir()`；Runtime 必须在 `PanVariome/external_tools/syri/runtime`。
7. 运行前校验：`metadata/SHA256SUMS` + `BUILD_INFO` 版本，目前后端**未实现** SHA 校验（阻断项 2）。
8. 不改变现有 DIAMOND/HMMER/MCScanX/OrthoFinder 复制方式。

## 7. PyInstaller 冲突与 DLL 加载

- Embedded Runtime 自带的 `python312.dll` 位于子目录，不会被主程序 `_internal` 使用；只要不把 Runtime 内容合并到根目录即可。
- `.pyd` 与 Runtime Python 同目录树；加载时由 Runtime 的 `python.exe` 负责，不依赖主程序。
- 调用时环境仅包含 `SystemRoot`、系统 PATH、`PYTHONNOUSERSITE=1`；不把 `_internal` 加入 PATH。
- 风险：若将来把 Runtime 的 `python312.dll` 或 `.pyd` 复制到 EXE 根目录，会与主程序冲突；必须保持子目录。

## 8. minimap2 与 SyRI 接口审计

源码检查：

- `run_syri_from_fasta` 命令包含 `-cx <preset> --eqx --cs=long -t N -o alignment.paf`；
- `run_syri_paf` 固定 `-F P`；
- PAF 必须含 `cg:Z:`；SyRI 自己会拒绝 `M` 并提示 `--eqx`；
- 参数列表调用，无 shell 拼接；
- 输入/输出/日志显式；
- 默认拒绝覆盖 `<prefix>syri.out/.vcf/.summary`。

风险：

| 项 | 状态 |
| --- | --- |
| 超时终止 | 使用 `subprocess.run(timeout)`，只保证直接子进程结束；SyRI 内部 `multiprocessing.Pool` 子进程可能残留 |
| 取消语义 | **未实现**；不能把 timeout 描述为完整取消 |
| 临时文件 | SyRI 中间文件/部分 PAF 可能保留；无自动清理 |
| 失败日志 | `stderr` 返回；SyRI 自身日志在 `<prefix><log_name>` |
| 不支持的 CIGAR | 依赖 SyRI 解析器拒绝；无前置 PAF 校验 |

## 9. 体积与性能

| 项 | 数值 |
| --- | --- |
| 当前正式 EXE 目录 | 731 MB / 7,657 文件 |
| SyRI Runtime | 366 MB / 10,350 文件 |
| minimap2 | 1.5 MB |
| 预计总大小 | 约 1.10 GB |
| Runtime 自检耗时 | **825 ms** |
| 小型合成数据端到端 | **2,696 ms** |

小型数据不代表油菜基因组性能。大型 PAF/SyRI 运行时间与内存未测。

## 10. 风险清单

| 风险 | 等级 | 说明 |
| --- | --- | --- |
| 开发目录回退 | **高** | 冻结态可能使用 `dev/syri_windows_phase1a/runtime`，掩盖打包缺失 |
| 无 SHA/版本硬校验 | **高** | `check_syri_runtime` 只查导入/版本，不校验 Runtime 文件 SHA |
| Runtime 未进入 spec | 高 | 当前只是审计；正式包没有 SyRI |
| 超时仅杀直接子进程 | 中高 | SyRI multiprocessing 子进程可能残留 |
| 无取消语义 | 中 | 尚无任务管理 |
| 体积 1.1 GB | 中 | one-folder 无压缩 |
| pysam/BAM/SAM 缺失 | 中 | 仅 PAF 第一版 |
| 冻结态中文/空格未实测 | 中 | 仅模拟路径；需 Phase 1C 实测 |
| Linux 未验证 | 中 | 不得宣称跨平台 |
| Runtime 归档 SHA 与 conda 差异 | 低 | 已固定 commit；来源说明未闭合 |

## 11. Phase 1C 结论

**可以有条件进入 Phase 1C（正式打包实施），但不能直接发布。**

进入 Phase 1C 前必须先完成：

1. **阻断项 1**：`locate_syri_runtime()` 的开发目录回退仅在非冻结态启用（或用明确的 dev 开关），冻结态只允许 `external_tools/syri/runtime`。
2. **阻断项 2**：运行前校验 `metadata/SHA256SUMS` 与 `BUILD_INFO` 版本；校验失败拒绝运行。
3. **阻断项 3**：spec 增加 SyRI Runtime 的 `_copy_tree` 与 `panvariome.integrations.syri` hiddenimport；不合并 Runtime 到主程序根目录。

Phase 1C 还需补测：

- 冻结 EXE 在空格/中文安装路径；
- 移动安装目录；
- 无开发目录的干净目录；
- timeout 后子进程树清理；
- 大型 PAF 性能（另行安排）。

未满足上述条件前，不进入正式发布。

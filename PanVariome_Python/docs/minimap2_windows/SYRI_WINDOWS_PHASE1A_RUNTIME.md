# SyRI Windows Phase 1A：独立 Runtime 部署验证

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
隔离目录：`dev\syri_windows_phase1a\`  
固定版本：SyRI v1.8.2 (`acf72ccf47beffaaeade849fd258827ef24bedf4`)、Python 3.12.10、NumPy 2.5.5、Cython 3.3.2、minimap2 2.31-r1302

## 0. 结论

Phase 1A 通过 Windows 独立 Runtime 部署验证的 **PAF+CIGAR 第一版**：

- Runtime 不依赖主程序 Python、开发机 Python、编译器、MSYS2 或 PATH 中的第三方 DLL；
- 可整体复制到新目录并自检通过；
- PAF → SyRI 端到端成功，输出与 Phase 0E 基线逐字节一致；
- 中文、空格、最小 PATH、不同工作目录均通过；
- 重复运行输出一致。

未包含 pysam/BAM/SAM；Linux 未验证；源码归档 SHA256 差异仍未完全解释。

## 1. 隔离与保护

- Phase 0B/0C/0D/0E 原始目录、日志、补丁、报告保留；
- Phase 1A 所有产物位于 `dev\syri_windows_phase1a\`；
- 未修改 PanVariome 正式源码、正式 EXE、PyInstaller spec、r30 测试包、minimap2 Runtime、B1/B2/OG/SV、MCScanX、OrthoFinder、R/Shiny；
- 未开发 GUI 或任务管理。

## 2. A1：源码与补丁可复现

| 项 | 值 |
| --- | --- |
| SyRI tag | `v1.8.2` |
| commit | `acf72ccf47beffaaeade849fd258827ef24bedf4` |
| 源码归档 | `https://github.com/schneebergerlab/syri/archive/refs/tags/v1.8.2.tar.gz` |
| 本机归档 SHA256 | `ef3fb80df7a0b331c934603f8471aee8f78c2c28c8ba8b9a22cc7a96d8786ac1` |
| conda recipe 声明 | `d36f700264e0636d722c783d15e5722792c460235fccb748fbe73c2910a949c8`（仍未复现） |

补丁（顺序应用）：

| 补丁 | SHA256 |
| --- | --- |
| `0001-windows-cython-module-name.patch` | `192a94d8…0ccd` |
| `0002-windows-log-file-lifecycle.patch` | `c95a4413…cbb2` |
| `0004-int64-apply_TS.patch` | `e2d42785…23d0` |
| `0005-int64-inversions.patch` | `00df9122…81b9` |
| `0006-int64-tdfunc.patch` | `1156f3c3…41cd` |
| `0007-int64-function.pxd.patch` | `ee7d8846…7438` |

最终源码 diff：

- `manifests/source_final_diff.patch`，SHA256 `16a7d6e6…2cf4`
- 最终 6 个关键文件哈希：`manifests/source_final_sha256.txt`
- 与 Phase 0E 实际通过源码对比：除 `setup.py` 外，`syri/scripts/syri.py` 与 5 个 pyx/pxd 全部一致；Runtime 只携带 `syri/` 包，不需要 setup.py。

### 2.1 归档差异

- `archive/refs/tags/v1.8.2.tar.gz` 与 `archive/v1.8.2.tar.gz` 字节一致（ef3f…）；
- API tarball 哈希不同（6e4c…），但解压后与 tag 归档 `diff` 为空；
- conda recipe 的 `d36f7002…` 无法复现，标记未解决；未改变固定 commit。

## 3. A2：Runtime 方案比较

| 方案 | 体积 | 需要用户装 Python | 需要编译器 | 联网 | 优点 | 缺点 | 结论 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A. venv | site-packages 约 300MB + 依赖外部 Python | **是** | 否 | 构建时需要 | 简单 | 不是可分发 Runtime；依赖开发机 Python | 不采用 |
| B. 嵌入式 Python | 366MB | **否** | 否 | 否 | 自包含、可重定位、无需安装 | 需自己组装依赖 | **采用** |
| C. conda env / conda-pack | 通常 >1GB | 否 | 否 | 构建时需要 | 依赖完整 | 体积大、打包复杂、运行时更重 | 不采用 |

最终选择 **B：Python 3.12.10 embeddable** + 复制已验证 site-packages + 已编译 SyRI 扩展。

## 4. Runtime 结构

```
dev/syri_windows_phase1a/runtime/
├── python/                     # Python 3.12.10 embeddable
│   ├── python.exe
│   ├── python312.dll
│   ├── python312.zip
│   └── Lib/site-packages/      # numpy/scipy/pandas/igraph/psutil...
├── syri_src/syri/              # SyRI v1.8.2 + 6 个 .pyd
├── bin/run_syri.py             # 入口包装
├── bin/check_runtime.py        # 自检
├── syri_api.py                 # 最小调用接口
└── metadata/
    ├── BUILD_INFO.txt
    ├── requirements-lock.txt
    ├── SHA256SUMS
    ├── PYTHON_LICENSE.txt
    └── SYRI_LICENSE.txt
```

体积：**366 MB**（10,350 个文件）。

## 5. 依赖与版本

| 项 | 值 |
| --- | --- |
| Python | 3.12.10 |
| SyRI | 1.8.2 |
| NumPy | 2.5.5 |
| pandas | 3.1.2 |
| SciPy | 1.18.1 |
| igraph | 1.0.0 |
| psutil | 7.2.2 |
| Cython（构建时） | 3.3.2 |
| pysam | **不包含**（PAF 第一版不需要） |

`requirements-lock.txt` 由 Phase 0E venv 的 `pip freeze` 生成。

## 6. DLL 依赖

`objdump -p`：

- `python.exe`：`python312.dll`、`VCRUNTIME140.dll`、Windows UCRT `api-ms-win-crt-*`、`KERNEL32.dll`；
- SyRI `.pyd`：Windows UCRT `api-ms-win-crt-*`、`KERNEL32.dll`；
- 未发现 zlib1.dll、libwinpthread-1.dll、MSYS2 DLL 或开发机私有 DLL。

`python312.dll`、`VCRUNTIME140.dll` 已随 Runtime 的 `python/` 目录提供；Windows 10/11 自带 UCRT。

## 7. A4：自检结果

`logs/selfcheck.json`：**overall PASS**。

检查项：

- Python 3.12.10；
- SyRI 1.8.2；
- NumPy/pandas/SciPy/igraph；
- 6 个 Cython 扩展导入；
- `apply_TS` int64 最小测试（3 blocks）；
- SyRI CLI 入口可用；
- minimap2 路径存在；
- 返回码 0。

重定位测试：

- 整体复制到 `dev/syri_windows_phase1a/relocated_runtime/`；
- 自检仍 **PASS**；
- `syri.__file__` 指向 relocated Runtime 内部，不依赖原目录。

## 8. A5：隔离环境运行

| 测试 | 结果 |
| --- | --- |
| 最小 PATH（仅 System32/Windows） | rc=0 |
| 不同工作目录 + `--dir` | rc=0 |
| 含空格路径 | rc=0 |
| 中文路径 | rc=0 |
| 不安装主程序依赖 | 通过（Runtime 内自带） |
| 不调用开发目录 `.pyd` | 通过（`sys.path` 指向 Runtime） |
| 不调用开发目录 DLL | 通过（最小 PATH） |
| 临时目录/日志目录 | 显式 `--dir` + `--lf`；默认日志也已验证 |

无法构造真正“无任何 Python/编译器”的裸机环境；本机通过最小 PATH、Runtime 内部路径和重定位测试证明不依赖开发机环境，但仍在同一 Windows 用户下执行。

## 9. A6：端到端与基线对比

- minimap2：现有 `external_tools/minimap2/bin/minimap2.exe`，未修改；
- 输入：Phase 0E 合成数据（5 条 8 kb 染色体，含 DEL/INS/INV）；
- SyRI：独立 Runtime 执行 PAF。

结果：

| 文件 | 与 Phase 0E 基线 |
| --- | --- |
| `synsyri.out` | 逐字节一致 |
| `synsyri.summary` | 逐字节一致 |
| `synsyri.vcf` | 逐字节一致 |

重复运行两次：三个文件均逐字节一致。

## 10. A7：Runtime 接口

`runtime/syri_api.py` 已实现：

- `check_runtime(minimap2=None)` → 结构化自检结果；
- `get_syri_version()` → `1.8.2`；
- `run_syri_paf(paf, ref, qry, out_dir, prefix, log_name, timeout, overwrite=False)`；
- `validate_syri_outputs(out_dir, prefix)`。

接口特征：

- 参数列表调用，无 shell 拼接；
- 输入/输出/日志路径显式；
- 使用 Runtime 内 Python 与 `run_syri.py`，不调用系统 `syri`；
- 默认拒绝覆盖已有 `prefixsyri.out/.vcf/.summary`；
- 可获取退出码、stdout、stderr；
- 不依赖 GUI。

API 实际测试：`check_runtime=PASS`、`run=0`、`api_out` 三个输出文件均存在（2221/5600/469 bytes）。

## 11. 已知限制

1. pysam/BAM/SAM 不包含；第一版仅 PAF+CIGAR；
2. Linux 未验证；不得宣称跨平台已通过；
3. 源码归档 SHA256 与 conda recipe 不一致仍未解决；
4. 标量 `long` / `cpp_map[long]` 未改，坐标 >2^31 的极端情况未验证；
5. Runtime 体积 366 MB；
6. 尚未与正式 EXE、GUI、任务管理集成；
7. 当前测试在同一 Windows 用户下，未做独立虚拟机/裸机验证。

## 12. 验收状态

| 条件 | 结果 |
| --- | --- |
| 源码和补丁可复现 | 通过（SHA256 记录，归档差异已说明） |
| Runtime 依赖完整且锁定 | 通过 |
| 无需主程序 Python | 通过 |
| 不依赖开发机编译器 | 通过 |
| Cython 扩展正常加载 | 通过 |
| Runtime 自检 | PASS |
| minimap2 PAF → SyRI | 通过 |
| DEL/INS/INV 与 Phase 0E 一致 | 通过 |
| 中文及空格路径 | 通过 |
| 重复运行一致 | 通过 |

Windows 独立 Runtime 的 PAF 第一版验收通过；不进入 GUI/正式发布集成，等待下一步批准。

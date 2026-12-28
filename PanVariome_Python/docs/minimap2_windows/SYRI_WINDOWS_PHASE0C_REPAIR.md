# SyRI Windows Phase 0C：兼容性最小修复验证

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
隔离目录：`dev\syri_windows_phase0c\`  
固定版本：SyRI v1.8.2 (`acf72ccf47beffaaeade849fd258827ef24bedf4`)、Python 3.12.10、minimap2 2.31-r1302  
结论：**C1 通过、C3 通过、C2 部分完成、C4 未通过；不能进入正式 Runtime 集成。**

## 0. 保护与隔离

- 原始 Phase 0B 源码、日志、报告、失败产物保留未动；
- Phase 0C 使用独立副本：`dev/syri_windows_phase0c/source/syri-1.8.2`；
- 所有补丁只在该副本，diff 保存在 `dev/syri_windows_phase0c/patches/`；
- 未修改 PanVariome 源码、EXE、PyInstaller spec、r30 测试包、minimap2 Runtime、B1/B2/OG/SV、MCScanX、OrthoFinder、R/Shiny；
- 未关闭安全检查、未修改系统权限或全局环境变量来掩盖问题。

## 1. 源码副本与哈希

| 项 | 值 |
| --- | --- |
| SyRI 源码包 | `dev/syri_windows_phase0b/reports/syri-v1.8.2.tar.gz` |
| 本机 SHA256 | `ef3fb80df7a0b331c934603f8471aee8f78c2c28c8ba8b9a22cc7a96d8786ac1` |
| conda recipe 声明 SHA256 | `d36f700264e0636d722c783d15e5722792c460235fccb748fbe73c2910a949c8` |
| 解压后版本 | `syri/__init__.py` → `__version__ = "1.8.2"` |

**SHA256 不一致未解释**：可能来自 GitHub tarball 重新生成/镜像差异，但没有证据，仍标记为未解决。未因此改用其他版本。

## 2. C1：Cython 扩展模块名修复

### 2.1 原始问题

Phase 0B 失败：

```
syri\pyxFiles\findshv.pyx:1:0: 'syri.pyxFiles\findshv' is not a valid module name
```

根因：`setup.py` 使用：

```python
glob.iglob('syri/pyxFiles/*.pyx')
Extension(f"syri.{name.split('/')[-1].split('.')[0]}", [name])
```

Windows 下 glob 返回 `syri/pyxFiles\findshv.pyx`，`split('/')` 不能去掉反斜杠路径，模块名变成 `syri.pyxFiles\findshv`。

### 2.2 最小补丁

`patches/0001-windows-cython-module-name.patch`：

```diff
-      ext_modules=cythonize([Extension(f"syri.{name.split('/')[-1].split('.')[0]}", [name])
+      ext_modules=cythonize([Extension(f"syri.{Path(name).stem}", [name])
           for name in glob.iglob('syri/pyxFiles/*.pyx')]),
```

并新增 `from pathlib import Path`。只改模块名生成，不改变源文件路径、包路径、算法或输出逻辑；Linux 行为不受影响（`Path(name).stem` 同样正确）。

### 2.3 构建结果

使用 RTools45 g++ 14.3.0、Cython 3.3.2、numpy 2.5.5：

```
python setup.py build_ext --inplace --compiler=mingw32
```

- 退出码：0
- 日志：`logs/build_ext.log`
- 生成 6 个 `.pyd`：

```
syri/findshv.cp312-win_amd64.pyd
syri/findsv.cp312-win_amd64.pyd
syri/inversions.cp312-win_amd64.pyd
syri/synsearchFunctions.cp312-win_amd64.pyd
syri/tdfunc.cp312-win_amd64.pyd
syri/writeout.cp312-win_amd64.pyd
```

### 2.4 导入结果

`logs/import_extensions.log`：

```
syri.synsearchFunctions OK
syri.findshv OK
syri.findsv OK
syri.inversions OK
syri.tdfunc OK
syri.writeout OK
```

C1 验收通过：6 个扩展均构建、逐一导入成功，Python 导入路径未变。

## 3. C2：pysam 调查与验证

### 3.1 可用性调查

| 渠道 | 结果 |
| --- | --- |
| PyPI | pysam 最新 0.24.1；查询 PyPI JSON，`win_amd64` + `cp312` 文件数为 **0** |
| conda-forge | `pysam` 不在 conda-forge win-64 通道（conda 搜索 PackagesNotFound） |
| bioconda | `conda search -c bioconda --platform win-64 pysam` 无匹配包 |
| 源码构建 | Phase 0B 尝试 sdist；因本机临时目录清理权限错误（WinError 5）未完成 |

没有采用来源不明的 Windows 二进制。

### 3.2 PAF 工作流是否硬依赖 pysam

**源码调用链（v1.8.2）**：

- `syri/scripts/syri.py` → `readCoords(...)`；
- `readCoords` 的 `P` 分支直接调用 `readPAF()`；
- `readPAF()` 内部不 import pysam；
- `pysam` 只出现在 `readSAMBAM()` 的 BAM 分支和函数入口，PAF 分支不经过该函数。

**实际运行证据**：

- 当前隔离 venv **没有 pysam**（`import pysam` → `ModuleNotFoundError`）；
- PAF 端到端运行已进入 `readCoords`，日志明确输出：
  ```
  Reading input from PAF file
  Filtering low-quality alignments ...
  Chromosomes IDs do not match. Matching them automatically.
  ```
- 没有出现 pysam 导入错误；随后失败在 `startSyri` 的 dtype 问题（见 C4）。

结论：**pysam 是 SyRI 安装元数据中的硬依赖，但不是当前 PAF 代码路径的运行时依赖**。BAM/SAM 仍需要 pysam；PAF 第一版可在无 pysam 情况下解析。

## 4. C3：默认日志自锁修复

### 4.1 原始问题

Phase 0B 实测：

```
PermissionError: [WinError 32] 另一个程序正在使用此文件，进程无法访问。: 'syri.log'
```

原因：

- `--lf` 默认值是 `argparse.FileType("w")` 的 `syri.log`，参数解析时文件已打开；
- `syri()` 随后执行 `os.remove("syri.log")`，Windows 拒绝删除已打开句柄；
- 且硬编码 `syri.log` 与显式 `--lf` 不一致。

### 4.2 最小补丁

`patches/0002-windows-log-file-lifecycle.patch`：

```diff
     logger = logging.getLogger("Running SyRI")
+    # Windows: argparse already opened the log file; close it before removing.
+    # Use the actual --lf path instead of hard-coded "syri.log".
     try:
-        os.remove("syri.log")
+        args.log_fin.close()
+    except Exception:
+        pass
+    try:
+        os.remove(args.log_fin.name)
     except FileNotFoundError:
         pass
```

只调整日志文件生命周期；日志内容、参数含义、Linux 行为不变（默认仍是 syri.log；显式 --lf 不再误删 syri.log）。

### 4.3 验证

在补丁后运行 PAF（`--nosv --nosnp` 跳过后续算法）：

| 场景 | 结果 |
| --- | --- |
| 默认 `--lf` | 无 WinError 32；生成 `samplesyri.log`；日志内容正常 |
| 显式 `--lf run.log` | 无 WinError 32；生成 `samplerun.log` |
| 已存在 `syri.log` | 无 WinError 32；旧文件被安全替换/重建 |
| 日志不存在 | 正常创建 |
| 程序异常退出（dtype 失败） | 日志保留，含 PAF 解析与失败上下文 |

日志：`logs/log_default.stderr`、`logs/log2_explicit.stderr`、`logs/log2_existing.stderr`。

C3 验收通过。

## 5. C4：端到端验证（未通过）

### 5.1 PAF 生成

```bash
minimap2 -cx asm10 --eqx --cs=long -t 4 ref.fa query.fa -o alignment.paf
```

- 退出码 0，PAF 2,616 B，含 `cg:Z:`、`=`/`X`，无 `M`。
- 日志：`logs/patched_minimap2.stderr`。

使用 asm10 是因为 asm5 对官方小样本无记录（Phase 0D 已知）。

### 5.2 SyRI 执行

```bash
syri -c alignment.paf -F P -r ref.fa -q query.fa --prefix sample --lf run.log
```

实际结果：

- PAF 成功解析（`Reading input from PAF file`）；
- 失败于 `startSyri`：

```
ValueError: Buffer dtype mismatch, expected 'long' but got 'long long'
```

即使追加 Windows-only 补丁 `patches/0003-windows-int32-coords.patch`，将坐标列转 int32，仍在 Cython `startSyri` 的多进程路径中出现 `expected 'long' but got 'long long'`。

说明还有其它 `long`/`long long` ABI 不匹配（可能位于 `uniChromo` 或其它传入 Cython 的数组），不是单点坐标转换可解决。

### 5.3 未执行的测试

因 C4 阻塞，以下全部未执行：

- 完全一致序列；
- 已知长度插入；
- 已知长度缺失；
- 已知方向倒位；
- 多种差异组合；
- DEL/INS/INV 坐标与长度核对；
- 中文/空格/长路径完整流程；
- 重复运行一致性；
- `.out/.vcf/.summary` 输出完整性。

不能把 C1/C2/C3 的局部通过当作 C4 通过。

## 6. 补丁清单与回滚

| 补丁 | 文件 | 回滚 |
| --- | --- | --- |
| `0001-windows-cython-module-name.patch` | `setup.py` | 用 `patches/setup.py.orig` 覆盖 |
| `0002-windows-log-file-lifecycle.patch` | `syri/scripts/syri.py` | 用 `patches/syri.py.orig` 覆盖 |
| `0003-windows-int32-coords.patch` | `syri/scripts/syri.py` | 用 `patches/syri.py.before_c4` 覆盖 |

所有补丁只作用于 Phase 0C 副本。

## 7. 结果分级

| 项 | 结论 |
| --- | --- |
| A. Cython 扩展构建 | **通过**：6 个 `.pyd` 构建并导入成功 |
| B. pysam 可用性 | **部分完成**：Windows/Python 3.12 无 wheel、conda 无 win-64；PAF 路径运行时不依赖 pysam，BAM/SAM 仍需要 |
| C. 日志 bug | **通过**：默认/显式/已有日志均无 WinError 32 |
| D. PAF 被 SyRI 解析 | **部分通过**：已进入 PAF parser，但未完成算法 |
| E. 模拟结构变异识别 | **未执行**：C4 阻塞 |
| F. 中文/空格路径 | **未执行**：C4 阻塞 |
| G. 是否可进入正式 Runtime 集成 | **否**：C4 未通过，另有 `long`/`long long` ABI 阻塞 |

## 8. 未解决问题与建议

1. **Windows Cython ABI 问题**：`long`/`long long` 不匹配不是单点坐标问题，需要进一步定位具体数组/签名；不能在未验证情况下改算法。
2. **pysam**：PAF 第一版可绕过，但 SyRI 安装元数据仍要求；正式 Runtime 需明确采用“PAF-only + pysam 可选”还是解决 pysam Windows 安装。
3. **源码 SHA256 不一致**：仍未解释。
4. **C4 全流程、模拟事件、路径测试**：未完成，不得宣称通过。

## 9. 下一步建议

- 继续在 Phase 0C 副本定位 `long`/`long long` 的具体 Cython 签名，提出最小 ABI 补丁；
- 修复后重跑完整 C4（包括模拟 DEL/INS/INV）；
- 再评估独立 Runtime；
- 在 C4 通过前不进入 Phase 1B。

按任务约束，报告完成后停止，等待批准。

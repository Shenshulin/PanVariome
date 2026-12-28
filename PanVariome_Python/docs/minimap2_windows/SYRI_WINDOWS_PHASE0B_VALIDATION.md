# SyRI Windows Phase 0B：独立 Runtime 实际验证报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
隔离目录：`dev\syri_windows_phase0b\`  
结论：**部分通过；Windows 原生验证未通过**。关键阻塞发生在依赖安装与 SyRI Cython 扩展构建阶段；端到端 PAF → SyRI 未成功。

## 0. 固定版本

| 项 | 值 |
| --- | --- |
| SyRI tag | `v1.8.2` |
| SyRI commit | `acf72ccf47beffaaeade849fd258827ef24bedf4` |
| 源码 URL | `https://github.com/schneebergerlab/syri/archive/refs/tags/v1.8.2.tar.gz` |
| 本机源码包 SHA256 | `ef3fb80df7a0b331c934603f8471aee8f78c2c28c8ba8b9a22cc7a96d8786ac1` |
| conda recipe 声明 SHA256 | `d36f700264e0636d722c783d15e5722792c460235fccb748fbe73c2910a949c8` |
| Python | 3.12.10 |
| minimap2 | 2.31-r1302 |
| minimap2 EXE SHA256 | `637bbc4b788cb4432f81ccc76573e990a3983f5eb8c4fb1cb7f29bd028a1c961` |

**警告**：本机下载源码包 SHA256 与 conda recipe 中声明值不一致。二者可能来自 GitHub tarball 重新生成或镜像差异，但在未进一步确认前不能忽略。已固定使用 tag + commit，并以解压后 `syri/__init__.py` 中 `__version__ = "1.8.2"` 交叉确认。

## 1. 环境

| 项 | 值 |
| --- | --- |
| OS | Windows（本机） |
| Python | `C:/Users/Shenshulin/AppData/Local/Programs/Python/Python312/python.exe`，3.12.10 |
| venv | `dev\syri_windows_phase0b\runtime` |
| pip | 25.0.1 |
| C++ 编译器 | RTools45 `g++.exe` (GCC 14.3.0) |
| make | RTools45 `make.exe` (GNU Make 4.4.1) |
| 隔离措施 | 独立 venv、独立 TMP/cache，未安装到主环境 |

venv 初次创建时 `ensurepip` 因沙箱临时目录清理权限报错退出，但 venv 内 pip 25.0.1 已存在且后续可用。该问题已记录，不作为 SyRI 兼容性判断。

## 2. Phase 0B-A：Runtime 安装

### 2.1 已安装依赖（实际版本）

来自隔离 venv 的 `pip list` / 安装日志：

| 包 | 版本 |
| --- | --- |
| Cython | 3.3.2 |
| igraph | 1.0.0 |
| longestrunsubsequence | 1.0.1 |
| numpy | 2.5.5 |
| pandas | 3.1.2 |
| psutil | 7.2.2 |
| PuLP | 4.3.1 |
| scipy | 1.18.1 |
| pysam | **未安装成功** |

安装日志：

- `dev/syri_windows_phase0b/logs/install_deps.log`
- `dev/syri_windows_phase0b/logs/install_deps2.log`
- `dev/syri_windows_phase0b/logs/install_deps_no_pysam.log`
- `dev/syri_windows_phase0b/logs/install_pysam.log`
- `dev/syri_windows_phase0b/logs/install_syri_source.log`

### 2.2 依赖安装问题

1. 默认 pip 源为清华镜像，下载 wheel 返回 HTTP 403；改用 `https://pypi.org/simple` 后其余依赖可安装。
2. `pysam>=0.16.0.1` 在 PyPI 没有 Windows x86_64 / Python 3.12 wheel（查询 PyPI JSON，匹配 `win_amd64` + `cp312` 的文件数为 0），pip 转向 sdist 源码构建。
3. 源码构建尝试加入 RTools make/gcc 后，`Getting requirements to build wheel` 通过，但最终安装被临时目录删除权限错误阻断：
   ```
   ERROR: Could not install packages due to an OSError: [WinError 5] 拒绝访问。
   '...dev\syri_windows_phase0b\logs\tmp\tmph_065xu7'
   ```
   这是本机沙箱/临时目录清理限制；**不能据此断言 pysam 源码在普通 Windows 上一定不能编译**，但本阶段没有 pysam 运行证据。

### 2.3 SyRI Cython 扩展构建失败

从固定源码执行上游正式安装方式：

```
python -m pip install --no-deps --no-build-isolation <source>
```

失败日志：`logs/install_syri_source.log`

关键错误：

```
Error compiling Cython file:
syri\pyxFiles\findshv.pyx:1:0: 'syri.pyxFiles\findshv' is not a valid module name
Cython.Compiler.Errors.CompileError: syri/pyxFiles\findshv.pyx
```

这是 Windows 路径分隔符导致的真实源码级构建问题：`setup.py` 的 `glob.iglob('syri/pyxFiles/*.pyx')` 在 Windows 返回混合分隔符路径 `syri/pyxFiles\findshv.pyx`，Cython 不能将其作为合法模块名。

结果：**6 个 Cython/C++ 扩展均未构建成功**，SyRI 安装包不可用。

### 2.4 导入检查

实际执行结果（`logs/cli_checks.log`）：

| 模块 | 结果 |
| --- | --- |
| `syri` | OK（源码目录在 PYTHONPATH 中，仅纯 Python 包入口） |
| `pysam` | `ModuleNotFoundError: No module named 'pysam'` |
| `igraph` | OK |
| `scipy` | OK |
| `numpy` | OK |
| `pandas` | OK |

逐一 import Cython 扩展未通过：扩展未生成，`syri.synsearchFunctions` 不存在。

## 3. Phase 0B-B：CLI 验证

由于 SyRI 未安装，测试使用**源码目录 + 真实入口函数**：

```bash
python -c "from syri.scripts.syri import main; main()" --version
python -c "from syri.scripts.syri import main; main()" --help
```

| 项 | 结果 |
| --- | --- |
| `--version` | 输出 `1.8.2`，退出码 0 |
| `--help` | 正常输出参数表，退出码 0 |
| 参数确认 | `-c`, `-F {T,S,B,P}`, `-r`, `-q`, `--prefix`, `--cigar`, `--lf` 均存在 |
| 安装后 CLI `syri --version` | **未验证**（安装失败） |

日志：`logs/cli_entry.log`、`logs/cli_entry.log.version`、`logs/cli_entry.log.help`。

注意：`python -m syri.scripts.syri` 没有执行 `main()`，因为该模块没有 `if __name__ == '__main__'` 守卫；真实入口来自 console script `syri.scripts.syri:main`。

## 4. Phase 0B-C/D：端到端与路径测试

### 4.1 minimap2 侧

使用随包 minimap2 2.31-r1302：

```bash
minimap2 -cx asm10 --eqx --cs=long -t 4 ref.fa query.fa -o alignment.paf
```

| 项 | 结果 |
| --- | --- |
| 退出码 | 0 |
| PAF 大小 | 2,616 bytes |
| CIGAR | 含 `cg:Z:`，`=` / `X`，无 `M` |
| 日志 | `logs/e2e_minimap2.stderr` |

asm5 对官方小样本无比对结果（Phase 0-D 已知），因此端到端使用 asm10。

### 4.2 SyRI 默认日志行为（实际运行证据）

第一次端到端命令使用默认 `--lf`：

```bash
... -c alignment.paf -F P -r ref.fa -q query.fa --prefix sample
```

实际失败：

```
PermissionError: [WinError 32] 另一个程序正在使用此文件，进程无法访问。: 'syri.log'
```

发生在 `syri/scripts/syri.py` 的：

```python
os.remove("syri.log")
```

原因：`--lf` 默认值是 `argparse.FileType("w")` 的 `syri.log`，参数解析时已打开该文件；随后 `syri()` 试图删除同一文件，Windows 拒绝删除已打开句柄。**这是 v1.8.2 的 Windows 实测缺陷**，日志：`logs/e2e_syri.stderr`。

### 4.3 使用已确认参数 `--lf run.log` 后

第二次尝试：

```bash
... --prefix sample --lf run.log
```

实际失败：

```
ModuleNotFoundError: No module named 'syri.synsearchFunctions'
```

日志：`logs/e2e2_syri.stderr`。

原因：Cython 扩展未构建。PAF 文件已成功生成，但 SyRI 无法进入 `readCoords()` 解析阶段。

### 4.4 未执行的测试

由于 SyRI 无法加载扩展，以下均**未执行**，不能判定通过：

- 完全一致 / INS / DEL / INV / 多差异组合的模拟结构变异；
- ASCII / 空格 / 中文 / 长路径完整 PAF→SyRI 流程；
- 不同工作目录启动；
- 最小 PATH 环境；
- 重复运行一致性；
- 输出文件（`.out/.vcf/.summary` 等）完整性；
- SyRI 输出坐标与预期事件比对。

## 5. 输出文件清单

实际生成的 SyRI 相关文件：

```
dev/syri_windows_phase0b/results/e2e/syri.log       0 bytes
dev/syri_windows_phase0b/results/e2e2/run.log       0 bytes
dev/syri_windows_phase0b/results/e2e2/samplerun.log 0 bytes
```

没有生成任何 SyRI `.out` / `.vcf` / `.summary` 结果文件。

## 6. 失败案例汇总

| 失败 | 类型 | 证据 |
| --- | --- | --- |
| 源码 tarball SHA256 与 conda recipe 不一致 | 证据不一致 | 本报告第 0 节 |
| pip 清华源 403 | 环境问题 | `logs/install_deps.log` |
| pysam 无 cp312 win_amd64 wheel | 依赖问题 | PyPI JSON 查询 |
| pysam 源码构建被临时目录清理权限阻断 | 本机沙箱限制 | `logs/install_pysam.log` |
| SyRI Cython 编译失败（Windows 路径分隔符） | **上游源码问题** | `logs/install_syri_source.log` |
| 默认 `--lf syri.log` 被自身删除导致 WinError 32 | **上游 Windows bug** | `logs/e2e_syri.stderr` |
| `syri.synsearchFunctions` 无法导入 | 扩展未构建 | `logs/e2e2_syri.stderr` |

## 7. 独立 Runtime vs PyInstaller 评估（理论）

本阶段未能安装 SyRI，因此以下为**理论推断**，不是运行证据：

| 项 | 独立 Python Runtime | 主程序 PyInstaller |
| --- | --- | --- |
| 依赖隔离 | 强，可锁定版本 | 弱，易与主程序冲突 |
| Cython/C++ 扩展 | 仍需解决 Windows 构建路径问题 | 还需 hiddenimports/hook |
| pysam/htslib | Runtime 内独立管理 | PyInstaller 收集复杂 |
| igraph C 核心 | Runtime 内独立管理 | 需动态库收集 |
| DLL 搜索路径 | 可限于 Runtime 目录 | 与主程序 DLL 混用风险 |
| multiprocessing | 常规 Python 环境 | frozen 需 `freeze_support()` |
| 日志/临时文件 | 可约定工作目录 | 相对路径更易冲突 |
| 推荐度 | 推荐 | 不推荐，风险过高 |

## 8. 当前可确认结论

1. SyRI v1.8.2 源码 CLI 入口函数可在 Python 3.12.10 下输出 `--version` / `--help`；
2. minimap2 2.31-r1302 可生成合规 PAF+CIGAR；
3. **SyRI v1.8.2 在本机 Windows 原生环境中未能安装成功**；
4. 上游 `setup.py` 在 Windows 上存在 Cython 模块名路径分隔符问题；
5. 默认 `--lf syri.log` 在 Windows 上会触发 `WinError 32`；
6. 因此 **Phase 0B 验收标准未满足**，不能判定 SyRI Windows 原生验证通过。

## 9. 下一阶段建议

1. **不要进入 Phase 1B**；
2. 最小修复（需在独立隔离副本中验证，不得改主项目）：
   - 修正 `setup.py` 生成的模块名，将 `syri/pyxFiles\findshv.pyx` 统一为 `syri.pyxFiles.findshv`；
   - 解决 pysam Windows Python 3.12 安装方案（可信 wheel 或隔离构建）；
   - 调用 SyRI 时显式传 `--lf` 指向非默认日志文件；
3. 修复后在隔离环境重跑 Phase 0B-A/B/C/D/E；
4. 全部通过后，再评估 Phase 1B GUI / SyRI 集成。

按任务约束，报告完成后立即停止，等待批准。

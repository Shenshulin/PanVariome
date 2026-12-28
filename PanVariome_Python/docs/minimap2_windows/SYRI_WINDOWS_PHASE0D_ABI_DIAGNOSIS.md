# SyRI Windows Phase 0D：Cython/NumPy long-long ABI 根因诊断

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
隔离目录：`dev\syri_windows_phase0d\`（诊断日志/复现）  
诊断代码副本：`dev\syri_windows_phase0c\source\syri-1.8.2`（按 Phase 0C 要求保留）  
固定版本：SyRI v1.8.2 (`acf72ccf47beffaaeade849fd258827ef24bedf4`)、Python 3.12.10、NumPy 2.5.5、Cython 3.3.2、RTools g++ 14.3.0

## 0. 结论

已定位：错误来自 `syri.synsearchFunctions.apply_TS()` 的 typed memoryview 声明：

```cython
cpdef apply_TS(const long[:] astart, const long[:] aend,
               const long[:] bstart, const long[:] bend, ...)
```

Windows 是 LLP64：C `long` 为 **32 位**；NumPy/pandas 传入的是 **int64**。Cython buffer 检查期望 `long`（format `l`，4 字节），实际得到 `long long`（format `q`，8 字节），于是抛出：

```
ValueError: Buffer dtype mismatch, expected 'long' but got 'long long'
```

这是 **类型宽度/ABI 问题**，不是 Cython 版本或 NumPy 头文件版本错误；Linux（LP64）下 C `long` 为 64 位，所以同一代码在 Linux 不触发。

## 1. D1：完整错误调用链

来自 `dev/syri_windows_phase0d/logs/full_traceback.txt`（Phase 0C 打补丁后实际运行）：

```
File "...\syri\scripts\syri.py", line 226, in syri
    startSyri(args, coords[[...]])
File "syri/pyxFiles/synsearchFunctions.pyx", line 509, in syri.synsearchFunctions.startSyri
    with Pool(processes = nCores) as pool:
File "syri/pyxFiles/synsearchFunctions.pyx", line 510, in syri.synsearchFunctions.startSyri
    p = pool.map(partial(syri, ...), uniChromo)
File "...\multiprocessing\pool.py", line 774, in get
    raise self._value
ValueError: Buffer dtype mismatch, expected 'long' but got 'long long'
```

### 1.1 实际出错函数

`apply_TS` 在 `syri/pyxFiles/synsearchFunctions.pyx:869`：

```cython
cpdef apply_TS(const long[:] astart, const long[:] aend,
               const long[:] bstart, const long[:] bend,
               int threshold, int mxgap = 100_000_000_000):
```

调用点在 `synsearchFunctions.pyx:536`：

```python
df = apply_TS(coordsData.aStart.values,
              coordsData.aEnd.values,
              coordsData.bStart.values,
              coordsData.bEnd.values,
              threshold)
```

`coordsData` 来自 pandas DataFrame；`aStart/aEnd/bStart/bEnd` 在 PAF 解析后是 **int64**，而 `apply_TS` 的 memoryview 是 C `long`（Windows 4 字节）。

### 1.2 触发路径

PAF 解析（`readPAF`）→ 构建 pandas coords（int64）→ `startSyri()` → `Pool.map` 子进程 → `syri()` → `apply_TS()` → Cython buffer 检查失败。

## 2. D2：相关 Cython 类型声明

`long[:]` 在多个模块出现，`apply_TS` 是首个触发点；后续 `getmeblocks`、`inversions`、`tdfunc` 也有同类风险。

| 文件 | 函数 | Cython 声明 | 实际 NumPy dtype | 是否匹配 |
| --- | --- | --- | --- | --- |
| `synsearchFunctions.pyx` | `apply_TS` | `const long[:]` ×4 | int64 (`q`, 8B) | **否**（Windows long=4B） |
| `function.pxd` | `getmeblocks` | `long[:]` ×多个 | 取决于调用方，通常 int64/int | 风险 |
| `inversions.pyx` | `invPath` / `getProfitable` | `long[:]` / `long[:,:]` | int64/int | 风险 |
| `tdfunc.pyx` | `makeBlocksTree` / `getProfitableTrans` / greedy 系列 | `long[:]`、`unsigned long[:]` | int64/int | 风险 |
| `function.pxd` | `getOverlapWithSynBlocks` | `np.ndarray[np.int64_t]`、`np.int64_t` | int64 | 明确 64 位，较安全 |

### 2.1 类型层级区分

1. **C/C++ 原生类型**：`long` 在 Windows/LLP64 为 32 位，Linux/LP64 为 64 位；
2. **NumPy dtype**：`np.dtype('l')` 在 Windows 是 int32，`np.dtype('q')` 是 int64；
3. **Cython typed memoryview**：`long[:]` 使用 C long 的 buffer format（Windows `l`，4B）；
4. **Cython buffer format**：错误消息中的 `expected 'long'` 即 format `l`；
5. **Python 层对象**：pandas `.values` 默认 int64。

不能把 `long` 与 `int64` 当作跨平台等价类型。

## 3. D3：编译环境

| 项 | 值 |
| --- | --- |
| Python | 3.12.10（隔离 venv） |
| NumPy | 2.5.5 |
| Cython | 3.3.2 |
| SciPy | 1.18.1 |
| pandas | 3.1.2 |
| 编译器 | RTools45 g++ (GCC) 14.3.0 |
| Make | GNU Make 4.4.1 |
| 构建命令 | `python setup.py build_ext --inplace --compiler=mingw32` |
| 构建时间 | 2026-12-08 10:30–10:31 |
| 构建日志 | `dev/syri_windows_phase0c/logs/build_ext.log` |

### 3.1 扩展哈希

`dev/syri_windows_phase0d/logs/pyd_sha256.txt`：

```
58028494ca187f23f9468dcb0b415352bba26dbaac3695273102e29e5fced052  findshv
c48f447112e19bbc6c27de000b3b4310c6218c2527675cb42879b5b213c19e2e  findsv
08b9b8f3d74361a0cd34ff1e0973f5a982258001a6a968152c08385663f69c72  inversions
c8a5f27ec969494f2b8b2bf0d26c56b3430230e64793fd55929780f09e8fc21e  synsearchFunctions
158a64059ff257da729838e2382a0eae4332e6f61ee373827c933367b2fa9cb1  tdfunc
1b6b1e610619915bda9b42fcdb5ebe31cbc8fce8a57056f56ff2ca56522c17e1  writeout
```

构建时 NumPy 头文件来自隔离 venv 的 `numpy/_core/include`（见 build 日志的 `-I...site-packages\numpy\_core\include`），与运行时 NumPy 2.5.5 一致。

结论：不是“编译时 NumPy 与运行时 NumPy 版本不一致”导致；是 C `long` 宽度与 NumPy int64 的 ABI 差异。

## 4. D4：最小复现

`dev/syri_windows_phase0d/logs/abi_minimal.log`：

```
numpy 2.5.5
<class 'numpy.int32'> 4 l
<class 'numpy.int64'> 8 q
int32 4 l
int64 8 q
<class 'numpy.int64'> 8 q

int32 OK <class 'dict'> 3
int64 FAIL ValueError Buffer dtype mismatch, expected 'const long' but got 'long long'
int32 OK <class 'dict'> 3
int64 FAIL ValueError Buffer dtype mismatch, expected 'const long' but got 'long long'
```

最小代码（已实际执行）：

```python
import numpy as np
from syri.synsearchFunctions import apply_TS
a=np.array([1,50,100], dtype=np.int64)
b=np.array([10,60,110], dtype=np.int64)
apply_TS(a,b,a,b,50)
# ValueError: Buffer dtype mismatch, expected 'const long' but got 'long long'
```

同数据 `dtype=np.int32` 成功返回 dict。

这证明 `apply_TS` 的四个 memoryview 是具体不匹配点，且不是数据内容问题。

## 5. D5：候选修复方案（未实施）

### 方案 A（推荐）：Cython 使用明确 64 位类型并结合 NumPy int64

将 `apply_TS`（以及同类 `long[:]` 声明）改为明确宽度：

```cython
cpdef apply_TS(const int64_t[:] astart, ...)
```

并确保 Python 层数组为 `np.int64`。

- 跨平台：Windows/Linux 都是 8 字节；
- 算法：不改变任何 SV 判定逻辑，只改变 ABI 类型；
- 溢出：64 位坐标可覆盖 >2.1 Gb 基因组，优于 int32；
- 需要重新编译涉及模块（至少 `synsearchFunctions`；`tdfunc`/`inversions` 有同类声明，建议一起处理）；
- Linux：现有 int64 输入仍兼容；
- Python 3.12：与 Cython 3.3.2 兼容。

### 方案 B（最小但有限）：Windows 专用 int32 转换

在调用 `apply_TS` 前把四个数组转 `np.int32`。

- 不重新编译；
- 只在 Windows 生效；
- **坐标上限 2,147,483,647**，对超大染色体/装配有溢出风险；
- 不能解决后续 `getmeblocks`/`tdfunc` 的同类 `long[:]` 问题；
- 不推荐作为正式方案。

### 方案 C：固定 Cython/NumPy 版本

不能解决问题。类型宽度来自平台 ABI，不是 Cython/NumPy 版本漂移。

### 方案 D：`-mlong-double-64` 或编译器选项

不适用；Windows LLP64 的 `long` 固定 32 位，不能通过该选项变成 64 位。

## 6. 源码 SHA256 差异调查

| 归档 | SHA256 |
| --- | --- |
| `https://github.com/.../archive/refs/tags/v1.8.2.tar.gz` | `ef3fb80d…786ac1` |
| `https://github.com/.../archive/v1.8.2.tar.gz` | `ef3fb80d…786ac1` |
| `https://api.github.com/repos/.../tarball/v1.8.2` | `6e4c22ce…d3f8` |
| conda recipe 声明 | `d36f7002…a949c8` |

比较结果：

- `archive/refs/tags` 与 `archive/v1.8.2` 字节一致；
- API tarball 解压后目录名为 `schneebergerlab-syri-acf72cc`，与 tag 归档目录 `syri-1.8.2` 内容 **diff 为空**；
- 因此 `ef3f` 与 `6e4c` 差异来自归档封装，不是源码内容；
- **conda recipe 的 `d36f7002…` 仍未复现**，可能来自 conda-build 重新打包/镜像；标记为未解决。

Git commit 已固定为 `acf72ccf47beffaaeade849fd258827ef24bedf4`，未修改。

## 7. 剩余证据缺口

1. 尚未实施方案 A，未验证 6 个扩展改类型后是否全部编译/运行；
2. 尚未重跑 C4（PAF → SyRI 完整流程）；
3. 后续 `getmeblocks`/`tdfunc`/`inversions` 的 `long[:]` 是否会继续触发，需要方案 A 后实测；
4. pysam 的 Windows 安装方案仍未解决；
5. 模拟 DEL/INS/INV、中文/空格路径仍未执行。

## 8. 结论

- 错误函数：`syri.synsearchFunctions.apply_TS`
- 不匹配 buffer：`aStart/aEnd/bStart/bEnd` 的 int64 (`q`) vs `const long[:]` (`l`)
- Windows 原因：LLP64 下 C `long` 为 32 位
- 最小复现：已有，`int64` 失败、`int32` 成功
- 跨平台最小修复：方案 A（`int64_t`），但需要修改 Cython 声明并重新编译，需批准后再做

本阶段只完成根因定位与最小复现，**未修改 SyRI 核心代码，未进入 Phase 0E / Phase 1B**。

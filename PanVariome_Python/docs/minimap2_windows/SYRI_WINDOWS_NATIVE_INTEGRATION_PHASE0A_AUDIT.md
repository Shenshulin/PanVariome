# SyRI Windows Native Integration — Phase 0A 审计报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
范围：只读审计；未安装 SyRI、未编译 SyRI、未修改主 Python 环境、未修改 minimap2 Runtime、未修改 r30 测试包、未修改正式 EXE、未修改 B1/B2/OG/SV、未修改 OrthoFinder、未修改 R/Shiny、未开始 Phase 1B。

## 0. 证据分级

本文所有结论按以下标签区分：

- **【源码证据】**：固定到 v1.8.2 tag 的实际代码，来自 raw.githubusercontent.com；
- **【文档证据】**：README / release notes / 元数据；
- **【理论推断】**：基于源码结构的分析，未在本机运行验证；
- **【运行证据】**：本机实际执行得到；本次 SyRI **没有任何运行证据**；
- **【本机状态】**：本机环境检查结果，不等同于 SyRI 兼容性验证。

## 1. 固定版本

**本次审计只针对 SyRI v1.8.2。**

| 项 | 值 | 证据类型 |
| --- | --- | --- |
| 仓库 | `https://github.com/schneebergerlab/syri` | 文档 |
| 最新稳定 tag | `v1.8.2` | 文档 / GitHub API |
| commit | `acf72ccf47beffaaeade849fd258827ef24bedf4` | 文档 / tags API |
| 发布日期 | 2026-07-01 | 文档 / releases API |
| `__version__` | `"1.8.2"` | 源码：`syri/__init__.py` |
| release 说明 | “Fixes inconsistent output ordering in certain scenarios.” | 文档 |

v1.8.0 说明支持新版 Python 与 pandas 2.x；v1.8.1 修 msyd 边界情形；v1.8.2 修输出顺序。不能把旧版本（如 v1.6）的文档结论直接套到 v1.8.2，所以这里固定版本后再审计。

## 2. CLI 真实入口与参数

### 2.1 入口

**【源码证据】** `pyproject.toml`：

```toml
[project.scripts]
syri = "syri.scripts.syri:main"
chroder = "syri.scripts.chroder:main"
```

`setup.py` 的 `entry_points` 相同。安装后 CLI 实际调用 `syri.scripts.syri:main()`。

**【源码证据】** `syri/scripts/syri.py` 中 `def main():` **不接受 argv**，内部 `args = parser.parse_args()` 读取 `sys.argv`。

仓库中的 `bin/syri` 有：

```python
from syri.scripts.syri import main
main(sys.argv[1:])
```

这与 `main()` 无参签名不一致。**【理论推断】** pip 安装的 console script 不触发该问题，但直接运行仓库内 `bin/syri` 会抛 `TypeError`。不能把 `bin/syri` 当作 authoritative CLI。

### 2.2 真实参数（v1.8.2 argparse）

**【源码证据】** `syri/scripts/syri.py`：

| 参数 | dest | 作用 |
| --- | --- | --- |
| `-c` | `infile` | 比对坐标文件，`argparse.FileType('r')`，required |
| `-r` | `ref` | Genome A / reference FASTA |
| `-q` | `qry` | Genome B / query FASTA |
| `-d` | `delta` | MUMmer delta；无 CIGAR 时做 SNP/indel |
| `-F` | `ftype` | `T/S/B/P`，默认 `T` |
| `-f` | `f` | store_false，关闭默认过滤 |
| `-k` | `keep` | 保留中间文件 |
| `--dir` | `dir` | 工作目录 |
| `--prefix` | `prefix` | 输出前缀 |
| `--nc` | `nCores` | 并行核心数 |
| `--cigar` | `cigar` | 使用 CIGAR 找 SNP/indel |
| `-s` | `sspath` | `show-snps` 路径，默认 `show-snps` |
| `--nosv` / `--nosnp` | — | 跳过 SV / SNP 流程 |
| `--lf` | `log_fin` | 日志文件名，`FileType("w")`，默认 `syri.log` |
| `--version` | — | 输出 `__version__` |

`--eqx` **不是 SyRI 参数**；它是 minimap2 参数，只在 SyRI 错误信息中作为提示文本出现。

## 3. 输入解析路线：SAM / BAM / PAF

### 3.1 分派入口

**【源码证据】** `syri/pyxFiles/synsearchFunctions.pyx::readCoords()`：

```cython
if args.ftype == 'T':      coords = pd.read_table(coordsfin, header=None)
elif args.ftype == 'S':    coords = readSAMBAM(coordsfin, type='S')
elif args.ftype == 'B':    coords = readSAMBAM(coordsfin, type='B')
elif args.ftype == 'P':    coords = readPAF(coordsfin)
else: ... sys.exit(1)
```

四个分支都是真实可达代码，不只是存在 parser 文件。

### 3.2 PAF 路线 `-F P`

**【源码证据】** `readPAF(paf)`：

- `achr = line[5]`，`bchr = line[0]`；
- `astart = int(line[7]) + 1`，`aend = int(line[8])`；
- `bstart/bend` 来自 `line[2]/line[3]`，按 `line[4]` 链方向调整；
- CIGAR 从 `line[12:]` 中以 `cg` 前缀查找：

```python
cg = [i.split(":")[-1] for i in line[12:] if i[:2] == 'cg']
if len(cg) != 1:
    logger.error("CIGAR string is not present in PAF at line ... Exiting.")
    sys.exit(1)
```

- CIGAR 只允许 `I/D/H/S/X/=`，`M` 被拒绝；错误提示要求 minimap2 使用 `--eqx`；
- H/S 只允许两端；
- identity 只按 `=` 计匹配。

**【文档证据】** README：v1.6 起 “Added reader for PAF files and can be used using `-F P`”。

**【源码证据 + CI 文档证据】** `.github/workflows/python-package.yml` 真实执行：

```bash
syri -c out.paf -F P -r tair10_chr4.fa.gz -q ler_chr4.fa.gz --prefix test_paf
file test_pafsyri.out test_pafsyri.vcf test_pafsyri.summary
```

因此不能说“只是有 parser”；但本机未运行，**无运行证据**。

### 3.3 BAM 路线 `-F B`

**【源码证据】** `readSAMBAM(fin, type='B')`：

```python
import pysam
findata = pysam.AlignmentFile(fin, 'rb')
```

用 `aln.cigartuples`、`aln.reference_start`、`aln.query_alignment_length` 解析；CIGAR tuple code 只允许 `1,2,4,5,7,8`（I/D/H/S/=/X），`M` 被拒绝。

**【源码证据 + CI 文档证据】** CI 同样执行 `-F B` 冒烟。

结论：BAM 是 CI 覆盖的可靠路线，但依赖 pysam C 扩展与 htslib，Windows 构建/打包风险高。

### 3.4 SAM 路线 `-F S`

**【源码证据】** `readSAMBAM(fin, type='S')` 直接 `return samtocoords(fin)`，不用 pysam 迭代器，而是纯文本解析：

- 读 `@SQ` 获取染色体长度；
- 只取前 6 列；
- 手写解析 CIGAR；
- `M` 被拒绝并提示 `--eqx`；
- flag 第 8 位判断反向；
- 自行计算坐标与 identity。

**关键风险**：`readSAMBAM()` 函数开头仍是 `import pysam`，所以即使 `-F S` 走 `samtocoords()`，SyRI 安装包仍必须有 pysam。

**【源码证据】** `samtocoords()` 的错误分支中引用了未定义的 `aln.cigarstring`（函数中并无 `aln` 变量）。**【理论推断】** 该分支若被触发会二次异常；正常输入可能不触发，但这是 SAM 路线质量风险。

**【文档证据 / CI 缺口】** CI 只测 `-F P` 与 `-F B`，**没有 `-F S` 回归测试**。因此 SAM 路线是“代码支持但 CI 未覆盖”。

### 3.5 路线选择

用户特别要求确认 SAM 是否适合作为第一版接口。结论：

- **不建议把 SAM 作为第一版接口**；
- 推荐第一版使用 **PAF+CIGAR（`-F P`）**，因为它有 CI 冒烟覆盖、文本输入、与 minimap2 `-c --eqx` 输出直接对应；
- BAM 有 CI 覆盖，但依赖 pysam C 库，Windows 打包风险更高；
- SAM 可作为第二路线，在 SyRI 实际运行验证通过后再纳入。

## 4. minimap2 输出如何传入 SyRI

推荐链路（源码与文档共同支持）：

```bash
minimap2 -cx asm5 --eqx --cs=long -t 4 ref.fa qry.fa -o alignment.paf
syri -c alignment.paf -F P -r ref.fa -q qry.fa --prefix sample
```

要点：

1. minimap2 必须加 `-c`，PAF 才有 `cg:Z:`；
2. 必须加 `--eqx`，CIGAR 才用 `=`/`X` 而不是 `M`；
3. `--cs=long` 生成 cs 标签，SyRI v1.8.2 的 PAF 解析器不依赖 cs，但保留有助于审计和调试；
4. SyRI 用 `-c` 接收比对文件，`-F P` 指定 PAF；
5. `-r/-q` 传参考/查询 FASTA，用于 SV 与 CIGAR 路径的 SNP/indel 解析；
6. 染色体 ID 不能是纯数字，例如 `>1` 会被拒绝，`>Chr1` 合法（源码证据）。

项目现有 `src/panvariome/integrations/syri.py` 是空壳注释，明确说明“未实现”，不能作为现有调用链依据。

## 5. `--cigar` 与 `--eqx` 的实际作用

### `--cigar`（SyRI 参数）

**【源码证据】** `syri/scripts/syri.py`：

```python
if args.ftype in ['S', 'B', 'P']:
    args.cigar = True
```

所以 `-F S/B/P` 时 `--cigar` 被强制为 True，用户传不传都一样；只有 `-F T` 时由用户决定。

**【源码证据】** `findshv.pyx::getshv()`：

- `not args.cigar` → `Popen([sspath + " -HrTS " + delta], shell=True)`，调用 MUMmer `show-snps`；
- `args.cigar=True` → 读 FASTA，按 CIGAR 逐碱基展开 SNP/indel，只允许 `X/=/I/D`。

因此 `-F P` 路线不需要 `show-snps`。

### `--eqx`（minimap2 参数）

不是 SyRI 参数；SyRI 只在错误提示中要求使用 minimap2 `--eqx` 生成 `=`/`X` CIGAR。

## 6. Cython 扩展与 Windows 编译要求

**【源码证据】** `setup.py` 用 `cythonize()` 编译 `syri/pyxFiles/*.pyx`。v1.8.2 中实际有 6 个扩展模块：

| 模块 | 文件 |
| --- | --- |
| `syri.synsearchFunctions` | `synsearchFunctions.pyx`（含 input parser） |
| `syri.tdfunc` | `tdfunc.pyx` |
| `syri.findsv` | `findsv.pyx` |
| `syri.findshv` | `findshv.pyx`（含 `--cigar` 路径） |
| `syri.inversions` | `inversions.pyx` |
| `syri.writeout` | `writeout.pyx` |

`function.pxd` 使用 `libcpp.map/deque/vector`，`synsearchFunctions.pyx` 与 `findshv.pyx` 标记 `# distutils: language = c++`。Windows 构建需要：**C++ 编译器（如 MinGW-w64 g++）、Cython、NumPy headers**。

`pyproject.toml [build-system] requires = ["setuptools", "numpy", "Cython"]`。

`multisr.pyx.not_WORKING` 后缀不是 `.pyx`，不被 glob 编译。

## 7. Python 3.12.10 兼容性

| 证据 | 结论 |
| --- | --- |
| `pyproject.toml` | `requires-python >= 3.9` |
| 代码断言 `syri.py` | Python 3 且 minor >= 8（源码与元数据不一致） |
| CI matrix | 明确包含 Python 3.12、3.13 |
| Bioconda | 1.8.2 只构建 py310/py311，Python 3.12 环境拿不到预编译 conda 包 |
| PyPI | `https://pypi.org/pypi/syri/json` 返回 404；没有 `pip install syri` |

**【本机状态】** 本机 Python 3.12.10；无 syri CLI、无 syri Python 包；pysam/igraph/scipy/Cython 均未安装。

结论：**Python 3.12 源码安装在上游 CI 已覆盖**，但 Windows 本机没有运行证据；Bioconda 路线不适合 3.12。

## 8. 依赖清单

**【源码证据】** `pyproject.toml dependencies`：

```
Cython, numpy, pandas, scipy, psutil, igraph, longestrunsubsequence, pysam
```

**【源码证据】** `conda.recipe/meta.yaml run` 额外列出：

```
python>=3.9, numpy>=2.0, pandas>=1.3, scipy>=1.6.2, psutil>=5.8,
igraph>=0.9.1, pysam>=0.16.0.1, longestrunsubsequence, pulp
```

差异与风险：

- `pulp` 只在 conda recipe 出现，pip 安装可能缺少（longestrunsubsequence 的上游依赖风险）；
- README 提到 `matplotlib>=3.3.4`，但两个打包文件未声明，疑似过期文档；
- `pysam` 是硬依赖，即使走 SAM 文本路线也会在 `readSAMBAM()` 入口被 import；
- `igraph` 从 v1.7.1 起包名为 `igraph`，但 Bioconda 元数据仍写 `python-igraph`，conda-forge 已重命名，实际提供同一模块；pip 路线应使用 `igraph`；
- SciPy 在 Cython pxd 中从 `scipy.stats` 导入。

## 9. 两种部署方式比较

### A. 独立 Python Runtime（推荐方向）

类似 OrthoFinder Windows Native Runtime：随 EXE 携带一个隔离 Python + SyRI + 依赖，主程序通过绝对参数列表调用。

优点：

- 不污染主程序 Python 环境和 PyInstaller 包体；
- 可独立锁定 SyRI v1.8.2、Python 版本、pysam/igraph 版本；
- 便于单独替换/升级 SyRI；
- 与现有 OrthoFinder Runtime 模式一致。

缺点：

- 需要在 Windows 上构建 SyRI Cython/C++ 扩展；
- 需准备 pysam/igraph 依赖；
- 独立 Runtime 体积较大；
- 仍需解决 `show-snps`（仅在 `-F T` 非 cigar 路线需要）。

### B. 打包进主程序 Python 环境

把 SyRI 及依赖直接纳入 PyInstaller。

优点：

- 单一 EXE 目录，少一个 Runtime；
- 启动链短。

缺点：

- 6 个 Cython/C++ 扩展需 hiddenimports / hook；
- pysam 携带 htslib 动态库，PyInstaller hook 复杂；
- igraph 有 C 核心库；
- `multiprocessing.Pool` 在 frozen 环境需 `freeze_support()`，而 SyRI `main()` 没有；
- `--lf` 默认 `argparse.FileType("w")` 在参数解析时就尝试写 `syri.log`，冻结后相对工作目录可能不可写；
- 主程序 Python 环境一旦升级，SyRI 依赖链容易冲突。

结论：**优先独立 Python Runtime**。不要把 SyRI 塞进主程序 Python 环境。

## 10. PyInstaller 打包风险评估

**【理论推断】** 高风险项：

1. Cython 扩展模块需显式收集；
2. pysam / htslib 动态库收集；
3. igraph 动态库收集；
4. `multiprocessing.freeze_support()` 缺失；
5. `show-snps` 外部二进制不在包内（`-F T` 非 cigar 路线）；
6. `--lf` 默认写 `syri.log`，解析参数阶段即打开；
7. 日志路径与 `--dir/--prefix` 混合使用，硬编码相对路径；
8. Python 3.12 + numpy 2.x 的 PyInstaller hook 需实测。

没有找到 SyRI 官方 PyInstaller 支持文档；以上均明确为推断，不作为 SyRI 项目方结论。

## 11. 尚未解决的问题 / 必须补测

| 项 | 状态 | 说明 |
| --- | --- | --- |
| SyRI v1.8.2 Windows 实际安装 | 未执行 | 禁止安装 |
| SyRI CLI 实际运行 | 未执行 | 无运行证据 |
| SAM 路线实跑 | 未执行 | CI 未覆盖，且源码有潜在 bug |
| PAF 路线实跑 | 未执行 | 代码 + CI 支持，但本机未验证 |
| minimap2 PAF → SyRI 端到端 | 未执行 | Phase 1A 只生成过 PAF，未解析 |
| Windows 独立 Runtime 构建 | 未执行 | 需后续批准 |
| PyInstaller 打包 SyRI | 未执行 | 高风险，需单独验证 |
| 中文/空格路径下的 SyRI | 未执行 | 未验证 |
| `show-snps` 依赖 | 未验证 | PAF+CIGAR 路线理论可绕过 |

## 12. 最终建议

1. **固定 SyRI v1.8.2**，不要用“最新版”这种模糊表述；
2. **第一版接口优先 PAF+CIGAR（`-F P`）**，不优先 SAM；
3. minimap2 输出必须使用 `-c --eqx`，推荐 `--cs=long`，使用 `-o` 写文件；
4. 部署采用**独立 Python Runtime**，不把 SyRI 打包进主程序 Python；
5. 先做 SyRI 独立运行验证（安装/编译后），确认 PAF 路线在本机可跑；
6. 再评估 SAM 路线；SAM 只作为第二接口；
7. PyInstaller 打包 SyRI 单独作为高风险专题，不与普通工具打包混在一起；
8. 继续暂停 minimap2 Phase 1B，等待用户批准。

## 13. 关键 URL

- Releases API: `https://api.github.com/repos/schneebergerlab/syri/releases`
- Tags API: `https://api.github.com/repos/schneebergerlab/syri/tags`
- v1.8.2 版本: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/syri/__init__.py`
- CLI: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/syri/scripts/syri.py`
- 输入解析: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/syri/pyxFiles/synsearchFunctions.pyx`
- CIGAR/SNP: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/syri/pyxFiles/findshv.pyx`
- 构建配置: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/pyproject.toml`
- CI: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/.github/workflows/python-package.yml`
- conda recipe: `https://raw.githubusercontent.com/schneebergerlab/syri/v1.8.2/conda.recipe/meta.yaml`

按任务约束，报告完成后停止，等待批准。

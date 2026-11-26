# PanVariome · HMMER 基因家族鉴定 · 故障排查

适用版本：PanVariome 0.9.x（内置 HMMER 3.4 / MAFFT 7.x Windows 便携版）
平台：Windows 10 / 11 x64

排查原则：**先看错误码，再看日志文件，最后才动环境。**
每个任务都有自己的目录，里面保留了完整证据，不要在排查前删除。

---

## 0. 出问题先做这三步

1. 记下任务号（结果区摘要卡 / 状态栏都能看到，形如 `hm_pv_20261107_164819_81687cec_50172`）。
2. 打开 `<项目目录>\.pv_work\<任务号>\results\run_report.txt` —— 里面直接写了**在哪一步失败、错误码、错误原文**。
3. 打开 `<项目目录>\.pv_work\<任务号>\work\tool_log.jsonl` —— 每一行是一次外部命令调用（工具、参数、退出码、耗时、stdout/stderr 路径）。

HMMER 出错时页面会直接显示错误码，形如：

```
[TOOL_FAILED] hmmsearch NONZERO_EXIT：程序异常退出：退出码 1；...
[TOOL_MISSING] 找不到 ...\tools\windows\hmmer\bin\hmmsearch.exe
[MSYS_TMP_BLOCKED] 任务目录 ... 不允许随包 MSYS 进程建立临时目录
[INVALID_FASTA] ...
[DIR_NOT_WRITABLE] 任务目录不可写：...
```

按下面的错误码表对照处理。

---

## 1. 启动相关

### 双击 start.bat 闪一下就没了 / 提示找不到 Rscript.exe

**原因**：本机没装 R，或 R 装在非默认位置且没进 PATH。

**处理**：
1. 装 R（4.2 以上）：<https://cran.r-project.org/bin/windows/base/>
2. 安装时勾选「Add R to PATH」，或直接装在 `C:\Program Files\R\R-4.x.x\`（默认路径能被自动发现）。
3. 已装但路径特殊时，在命令行里手动指定：
   ```
   set GB_PORT=7800
   "D:\R\R-4.6.0\bin\Rscript.exe" run_app.R
   ```

### 页面能开，但 HMMER 输入区顶部报「工具未就绪」

**原因**：`tools\windows\` 被裁掉、被杀毒软件隔离、或整个包复制时漏了子目录。

**处理**：
1. 确认这些文件存在（模式 A 用前 5 个，模式 B 全要）：
   ```
   tools\windows\hmmer\bin\hmmsearch.exe
   tools\windows\hmmer\bin\hmmbuild.exe
   tools\windows\hmmer\bin\hmmstat.exe
   tools\windows\hmmer\bin\hmmalign.exe
   tools\windows\hmmer\bin\hmmfetch.exe
   tools\windows\mafft\usr\bin\bash.exe
   tools\windows\mafft\usr\bin\pv_mafft
   tools\windows\mafft\usr\bin\msys-2.0.dll  （以及同目录其它 10 个 DLL）
   ```
2. 杀毒软件（尤其 360 / 火绒 / 企业 EDR）常把 `msys-2.0.dll`、`bash.exe` 判为可疑。把整个项目目录加入白名单后重新解压。
3. 页面上的「工具状态」卡片会给出**逐个工具的实测结果**（存在性 + 版本），以它为准，不要凭文件名猜。

### 端口 7800 被占用

```
set GB_PORT=7810
start.bat
```
（`start.bat` 里也可以直接改 `GB_PORT`。）

---

## 2. 输入校验被拒

| 提示 | 原因 | 处理 |
|------|------|------|
| `xxx 不是 FASTA 文件（.fa/.faa/.fasta/.fas/.pep）` | 扩展名不对 | 改扩展名或换文件；不做内容嗅探是故意的，避免误判 |
| `xxx：S1 没有以 > 开头的序列头，不是 FASTA` | 文件其实是表格/文本 | 用文本编辑器确认第一行 |
| `xxx：S1 第 N 条序列含非法字符（不是蛋白 FASTA）` | 混进了核酸、数字、空格、`\r` 之外的怪字符 | 清理序列；不要用 Word 编辑 FASTA |
| `空蛋白组文件被拒绝` | 0 字节 | 重新导出 |
| `xxx 不是 HMMER3/f 文本模型（首行：...）` | 下的是 HMMER2 老模型，或下错了文件 | `hmmconvert` 转换，或从 Pfam 下 HMMER3 版本 |
| `xxx 缺少 '//' 模型结束标记` | 文件被截断（下载不完整） | 重新下载，核对文件大小 |
| `xxx 存在非法 LENG（模型长度）` | 文件损坏 | 同上 |
| `重复的物种名被拒绝` | 两个蛋白组填了同一个物种名 | 改成不同名字 |
| `有 N 个文件同名（xxx.faa）。本次已用独立 ID 区分…` | 只是警告，不是错误 | 可以继续；物种名以你填的为准 |

前提条件：**参考家族 FASTA 至少 2 条序列**（MAFFT + hmmbuild 的硬要求），点「检查输入」时就会告诉你。

---

## 3. 运行中失败

### `[TOOL_MISSING]` 找不到某个 exe

- 先看错误里的完整路径，确认那个文件在不在。
- 注意：**程序不会回落到系统 PATH**。即使你机器上装了 HMMER，只要 `tools\windows\` 里缺文件就会报这个错。这是故意的（保证可复现、避免版本漂移）。
- 恢复办法：从原始发布包重新复制 `tools\windows\`，不要把不同版本的 exe 混进去。

### `[DIR_NOT_WRITABLE]` 任务目录不可写

任务目录默认在项目目录下的 `.pv_work\`。若项目被放在只读位置（光盘、只读共享盘、受控的公司盘）：

```
set PV_WORK_ROOT=D:\pv_tmp
start.bat
```

`PV_WORK_ROOT` 指向一个**本地可写目录**（不要指向网络盘）。程序会优先用它。

### `[MSYS_TMP_BLOCKED]` 随包 MSYS 建不了临时目录

**症状**：模式 B 一进 MAFFT 就失败，错误里带「不允许随包 MSYS 进程建立临时目录」。

**原因**：MAFFT 的官方脚本要调 `mktemp -dt`，随包的 MSYS `bash.exe` 必须在目标目录里**真的建一个临时目录**。某些环境会拒绝：

- 目录在 `%TEMP%` 且被组策略限制执行
- 目录在只读/受限的共享盘
- AppLocker / 软件限制策略只放行签名程序
- 某些沙箱把 `%TEMP%` 重定向到不可执行的卷

**处理**：
1. 错误信息里会**逐个列出**已尝试的候选目录，以及每个目录的 `native_writable` / `msys_can_create` 结果，先看是哪个环节被拒。
2. 换一个本地可写目录：
   ```
   set PV_WORK_ROOT=D:\pv_tmp
   set TMP=D:\pv_tmp
   set TEMP=D:\pv_tmp
   start.bat
   ```
3. 若所有候选都 `msys_can_create = false`，是执行策略层面的封锁，需要 IT 放行 `tools\windows\mafft\usr\bin\` 下的程序，否则**模式 B 无法运行**（模式 A 只用 HMMER，不受影响）。

> 设计上这里**不会静默降级**：宁可明确报错，也不让任务在半路产出半截结果。

### `[TOOL_FAILED] hmmsearch NONZERO_EXIT：退出码 1`

按顺序看：

1. `work\raw_hmmer\s01_<物种>.stderr` —— HMMER 自己的报错原文，最直接。
2. `work\tool_log.jsonl` —— 确认实际命令行与参数。
3. 常见原因：
   - 蛋白组里有 `*` 之外的怪字符 → 已被前置校验挡住，若出现说明文件在检查后被改过
   - CPU 线程数填得比机器核数大很多 → 降到 4
   - 模型与序列类型不匹配（核酸模型搜蛋白）→ 换模型
   - 磁盘写满 → 换 `PV_WORK_ROOT`

### hmmbuild 失败（模式 B）

多半是比对质量不够。看 `work\raw_hmmer\hmmbuild.stderr`：

- `Failed to build profile` + 有效列过少 → 参考序列差异过大或含太多碎片，先自己清理参考集
- `Sequence ... is too short` → 参考里混进了很短的片段
- Stockholm 转换失败（`STOCKHOLM_FAILED`）→ 检查参考 FASTA 是否含重复序列名

### 任务一直「运行中」不动

1. 看右栏「运行日志」是否还在追加新行。
2. 长任务（几千条蛋白 × 多个模型）确实会跑很久；先看 `work\tool_log.jsonl` 有没有新条目。
3. 确认 worker 进程还在：任务管理器里应有 `Rscript.exe`。若已消失而状态还是 running，点「取消」再重跑。
4. 机器休眠会让后台任务卡住，跑之前请关掉休眠。

---

## 4. 结果相关

### 结果表是空的，但状态显示「已完成」

**这是正常情况，不是故障。** 说明这个物种确实没有该家族成员（在当前参数下）。摘要卡会明确写「无命中」，各计数为 0。

想放宽召回：把 Full E-value 调到 `1e-3`，最低 HMM Coverage 调到 `0.3`，再跑一次。若仍然全空，检查模型是否用错（比如把细菌模型搜真核蛋白组）。

### 明明应该有命中，却全是 low_confidence

- 你启用了「最低 Bit Score」且阈值过高 → 关掉或降低。
- Full E-value 设得太严（`1e-10`）→ 放宽到 `1e-5`。
- 模型与物种亲缘太远 → 换更贴近的模型（模式 B 用自己的参考集建模型往往更敏感）。

### Partial-domain 特别多

HMM Coverage 阈值（默认 0.70）对你的家族偏严 —— 很多家族成员本来就只含部分结构域。把阈值降到 0.4–0.5，或直接看 `partial_domain.csv` 人工复核。

### 下载按钮点下去得到一个只有一句话的文件

内容形如「（xxx 不存在：本次任务可能没有产出该文件）」。说明该文件本次任务确实没生成（例如模式 A 不会有 `reference.aln.faa`）。请改用 ZIP 或对应分文件。

若模式 B 的 MAFFT / Stockholm 下载也出现这句，是 0.9.0 已修复的缺陷（下载路径没找 `raw_hmmer/` 子目录），请升级到当前版本。

### ZIP 下载下来打不开 / 大小异常

ZIP 是程序自己按 stored（不压缩）方式写的，最大 4 GB。若打不开：

1. 核对 ZIP 文件大小与结果目录总大小是否接近。
2. 用 7-Zip 打开看是否报 CRC 错误；报错说明下载被截断（浏览器/代理问题），重新下载。
3. 结果特别大时改用分文件下载。

---

### 关掉程序时看到「Segmentation fault」/ 退出码 139

**现象**：按 `Ctrl+C` 或用完关掉程序，命令行窗口最后冒出一行
`Segmentation fault` 或退出码 139。

**原因**：不是程序算错了，是 R 运行时的**退出收尾**阶段崩了。常见的成因是 R 主程序与
已安装包的编译版本不一致（例如 R 4.6.0 运行按 4.6.1 编译的 shiny/bslib/DT）。

**自检（一行命令，不含本项目任何代码）**：

```
Rscript -e "library(shiny)"
echo %errorlevel%
```

如果这条也报 139，就是环境问题：

- 结果已经全部写盘（结果目录、CSV、ZIP 都在），**不影响数据正确性**；
- 想让提示消失：把 R 升到与包一致的小版本（如 4.6.1），或用
  `install.packages(c("shiny","bslib","DT","ggplot2"))` 在当前 R 下重装一遍。

---

## 5. 中文、空格与迁移

### 目录名里有中文或空格

**支持**。已在 `D:\...\中文 路径\PanVariome 副本\` 这种路径下真实跑通三种模式。

若仍出问题，检查：
- 是否用了很老的解压工具（会把 UTF-8 文件名解成乱码）→ 用 7-Zip 或 Windows 自带解压
- 路径总长度是否超过 260 字符 → 把项目目录挪到更浅的位置

### 整包复制到另一台电脑后不能用

1. **必须整包复制**，包括 `tools\` 整个目录和里面所有 DLL。
2. 不要用「只复制 exe」的方式。
3. 复制后第一次启动会重新探测工具，属正常。
4. 目标机需要 R（4.2+）。HMMER / MAFFT 不需要单独安装。

### 结果里能看到一堆 `D:\syri\...` 之类别的机器上的路径

`family_summary.csv` / `all_hits.csv` 的 `source_fasta` 列记录的是**产生该结果时**的输入路径，属于审计信息，不影响数据正确性。迁移后新跑的任务会记录新路径。

---

## 6. 与 OG 功能的相互影响

### 切到 HMMER 模式后，OG 的结果不见了

不会。两边是独立的面板与独立的状态。切换模式只是换显示，OG 的 `rv` 状态没被动过（阶段 G 已做「切走再切回输入不丢」的自动化验证）。

若真的丢了，是浏览器刷新导致的（Shiny 会话重置），不是模块冲突。

### HMMER 的结果能不能直接做下游共线性/Ka-Ks

**能进泛基因组分析，但不能当 OG 用。** 2026-11-08 起，HMMER 结果可以到 **② 数据页 → 「从 ① 的结果载入」→「载入 HMMER 结果」**，按「模型 × 物种」计数成矩阵，交给 ③–⑧：
③ 的 Core/Pan 在这份数据上表示「该模型的成员是不是所有物种都有」，不是全基因组的 Core/Pan 比例。默认只计入 `high_confidence` 与 `partial_domain`，`low_confidence` 不计入。

共线性 / Ka-Ks 这类需要**基因层面坐标与序列**的下游，仍不在本应用范围内：用 `identified_sequences.faa` 或 `all_hits.csv` 另行处理。

### 多个人同时用一台机器会不会串

不会。控制目录按会话令牌隔离，计算目录按任务号隔离；同名上传文件也不会串味（阶段 G 已用两个并发会话 + 同名文件验证）。

---

## 7. 需要提交问题时的最小信息包

请打包以下内容（**不要**只发一张截图）：

1. 任务号
2. `<任务号>\results\run_report.txt`
3. `<任务号>\work\tool_log.jsonl`
4. `<任务号>\work\raw_hmmer\*.stderr` 与 `*.stdout`
5. 页面上的完整错误文本（含错误码）
6. 本机 R 版本（`Rscript -e 'R.version.string'`）与 Windows 版本
7. 触发问题时用的参数（E-value、Coverage、bit score、CPU、模型数、物种数、蛋白组大致条数）

如果涉及工具缺失或 MSYS 被拒，再加：

8. `<项目目录>\tools\` 的完整文件列表（`dir /s /b tools > tools_list.txt`）
9. 错误里那段 `work_root_report` 候选目录列表

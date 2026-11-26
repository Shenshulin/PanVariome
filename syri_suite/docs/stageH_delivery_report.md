# 阶段 H 交付报告 · 端到端 + 可移植 / 类干净环境验证

日期：2026-11-07
测试脚本：`tests/test_stageH_portable.R`
原始日志：`docs/stageH_artifacts/stageH_final_37_0_0_1.log`（md5 `fe0ca706847507074b8132624350cf81`）
干净机器验收脚本：`scripts/verify_clean_windows.ps1`

---

## 1. 结论

```
通过 37 / 失败 0 / 跳过 0 / 阻断 1（退出码 0）
```

**本机能做的全部做完且全绿**；唯一做不到的是「干净 Windows VM / Sandbox 上启动 Shiny 实测」——按任务书要求**标记为 BLOCKED，不伪造 PASS**，这一项在阶段 J 里作为**发布阻断项 H10**登记。

---

## 2. 用例分布

| 小节 | 要求 | 结果 |
|------|------|------|
| H1 独立测试副本（中文 + 空格路径） | 不在正式目录做破坏性测试 | 5 PASS |
| H2 清空 PATH 后调用全部外部程序 | 不依赖用户 PATH | 5 PASS |
| H3/H4 中文 + 空格路径真实端到端（整包复制后） | 复制到另一目录后运行 | 6 PASS |
| H5 工具路径全为项目相对路径 | 无写死盘符 | 3 PASS |
| H6 不调用系统 HMMER / MAFFT / WSL | 无隐式回落 | 5 PASS |
| H7 无 Linux ELF | 纯 Windows x64 包 | 2 PASS |
| H8 外部 DLL 依赖 | 依赖清单在案 | 8 PASS |
| H9 MSYS 临时目录被拒必须显式报错 | 不静默失败 | 4 PASS |
| H10 干净 Windows x64 VM / Sandbox | —— | **1 BLOCKED** |

---

## 3. 关键证据

### H1 独立测试副本

- 位置：`D:/syri/_pvtest/H_clean/中文 目录/PanVariome 副本`（**故意同时含中文与空格**）。
- 排除项与发布包一致：`.pv_work` / `.og_work` / `.tmp_img` / `logs` / `.git` / `build` / `dist` / **`db`**。
  - `db/` 在本机实测 **14 GB**（gene_browser 的 bigwig 与索引）。正式发布目录只带 `db/gene_browser.len_by_file.rds` 一个文件，所以副本也必须排除它——否则「整包复制」会在本机只剩 23 GB 的情况下把磁盘写满，验证的也不是用户真正拿到的那个包。
- 断言「副本文件清单与源**完全一致**（没有搬漏，也没有多带）」：按相对路径集合比对，`缺失 0 / 多余 0`。
- 断言副本里确实**没有** `db` / `build` / `dist`。

### H2 清空 PATH

PATH 被缩到 `C:\Windows\System32;C:\Windows` 后（子进程实测 PATH 只剩这三段），仍然：

```
root       = D:/syri/_pvtest/H_clean/中文 目录/PanVariome 副本
tools_dir  = .../tools/windows
health.ok  = TRUE
health.hmmer = 3.4      health.mafft = 7.526
health.missing = 0
health.msg.hmmer = PE 可启动，版本符合预期
health.msg.mafft = MSYS 脚本可启动，版本符合预期
health.work_root = .../中文 目录/PanVariome 副本/.pv_work   msys_ok = TRUE
```

全部 14 个受管工具路径（9 个 HMMER exe + mafft / mafft_bash / mafft_root / mafft_lib / mafft_wrapper）**都落在副本目录内**，越界 0 个。

> 顺带修掉了这里暴露的一个**真实产品缺陷**：`pv_get_tool_path()` 原来忽略 `PV_TOOLS_DIR`（`pv_tools_layout()` 却认它），导致「报告的目录」与「实际解析到的文件」不一致，覆盖到空目录时还会静默拿到项目内的旧路径。详见 §5 的 D4。

### H3/H4 复制后真实跑端到端

在副本里真实跑模式 B（参考蛋白 → MAFFT → Stockholm → hmmbuild → hmmstat → hmmsearch）：

```
submit.ok = TRUE
state     = done
hits      = 2      domains = 2
species   = 甲物种,乙物种
stages    = validate_inputs,stage_inputs,mafft,validate_alignment,stockholm,
            hmmbuild,validate_models,hmmsearch,export
results_dir = .../中文 目录/PanVariome 副本/.pv_work/hm_pv_.../results
mafft 用的也是副本内的工具（.../副本/tools/windows/mafft/usr/bin）
```

中文物种名原样进入结果；结果目录没有回落到系统盘根。

### H5 / H6 静态约束

- `R/` 代码里**没有**写死盘符路径（注释与 URL 不算 —— 见 §5 的测试修正）。
- `R/` 里没有直接拼 `tools/windows` 的调用（0 处），全部经 `pv_get_tool_path()`。
- `hmmer_task.R` 用 `R.home("bin")` 定位 `Rscript`，不依赖 PATH。
- 没有 `Sys.which("hmm...")` / `Sys.which("mafft...")`。
- 没有真的去调 `wsl.exe` / `bash -c`。
- **把 `PV_TOOLS_DIR` 指向一个空目录后**：查询工具立即抛
  `[TOOL_MISSING] 工具文件缺失：.../empty_tools/hmmer/bin/hmmsearch.exe`，
  健康检查 `health.ok=FALSE`、`missing=21`，错误信息明确指出是文件缺失而不是笼统报错。即**绝不回落**到系统 PATH 里的同名程序。

### H7 无 Linux ELF

```
tools/ 共 146 个文件：PE 105 / ELF 0 / 其他 29 / 空 12
bin/（DIAMOND 等）也无 ELF
```

（146 = 阶段 I 补齐 `LICENSES/` 后的最新计数；阶段 I 报告里记的 139 是补齐前的快照，两者差异全部是新增的许可证文本。）

### H8 DLL 依赖

用 `C:/rtools45/.../objdump.exe` 逐 exe 解析导入表：

| 可执行 | 依赖 | 结论 |
|--------|------|------|
| `hmmbuild.exe` | KERNEL32 + `api-ms-win-crt-*` 11 个 | 纯系统 DLL，无 msys / libgcc / libwinpthread |
| `hmmsearch.exe` | 同上 | 同上，且**无 `msys-2.0.dll`** |
| `hmmpress.exe` | 同上 | 同上 |
| `hmmstat.exe` | 同上 | 同上 |
| `hmmfetch.exe` | 同上 | 同上 |

`hmmsearch.exe` 实测为 `PE32+ x86-64`（`file format pei-x86-64, architecture i386:x86-64`）。

MAFFT 侧相反：它**必须**带 11 个 MSYS DLL（`msys-2.0.dll` 等），全部随包，见 `tools/windows/mafft/LICENSES/MSYS-COMPONENTS.md`。

### H9 MSYS 被拒时不静默

- 真实反例：`C:/Windows/System32/.pv_probe_msys` 对本机 MSYS **不可创建**（`msys_can_create=FALSE`），且 R 原生也写不进去（`native_writable=FALSE`），所以不会被误选。
- 工作根挑选过程**逐条留痕**：`cand=.../中文 目录/PanVariome 副本/.pv_work native=TRUE msys=TRUE`，最终选中的工作根在副本内，没有落到被拒的系统盘目录。
- 生产路径上，真正被拒时会抛 `[MSYS_TMP_BLOCKED]`（阶段 D 已实现，错误里列出所有候选目录与各自判定），并在 `docs/PanVariome_HMMER_Troubleshooting.md` 第 3 节给出 `PV_WORK_ROOT` 的处理办法。

### H10 干净 Windows VM / Sandbox —— BLOCKED

本机没有可用的干净 Windows x64 虚拟机或 Windows Sandbox，也没有虚拟化授权。**不伪造结果。**

已在包里提供可复现脚本 `scripts/verify_clean_windows.ps1`，它做的是：

1. 结构检查（必需文件、目录）
2. 全目录 ELF 扫描
3. `SHA256SUMS.txt` 逐文件核对
4. R 与依赖包检查
5. PATH 缩到 `C:\Windows\System32;C:\Windows` 后跑健康检查
6. 跑 `test_stageH_portable.R`
7. 输出 PASS / FAIL / SKIP 与末行 `STATUS:`，并提醒许可证是独立关口

复现步骤见 `docs/PanVariome_HMMER_Troubleshooting.md` 与 `docs/PanVariome_Release_Checklist.md`。

---

## 4. 阶段 H 与阶段 G 的分工

| 项目 | 阶段 G | 阶段 H |
|------|--------|--------|
| 中文 + 空格路径 | 复制到 `中文 路径/` 跑模式 B（9 项断言） | 复制到 `中文 目录/` 并**清空 PATH**、跑完整链路 + 健康检查 |
| 工具定位 | 只验证「能跑」 | 逐条验证路径都落在副本内、无越界 |
| 环境 | 正常 PATH | PATH = System32 + Windows |
| 静态 | —— | 写死盘符、ELF、DLL 导入表、WSL 调用 |

两者互补，不重复。

---

## 5. 本阶段修掉的问题

### 产品缺陷

**D4 `PV_TOOLS_DIR` 被 `pv_get_tool_path()` 完全忽略**

```r
pv_get_tool_path <- function(tool, must_exist = TRUE, root = pv_get_root()) {
  td <- .pv_tools_dir(root)          # 算了
  ...
  p <- file.path(root, cfg$hmmer_bin_rel, ...)   # 但从来不用 td
```

后果：
- `pv_tools_layout()$tools_dir` 报的是覆盖目录，实际解析到的是项目内目录 —— 两处说法不一致；
- 把 `PV_TOOLS_DIR` 指向一个空目录做「必须报 TOOL_MISSING」的验证时，会**静默拿到项目内的工具**，看起来像回退，掩盖了工具目录真的缺失的情形。

修法：新增 `.pv_tool_join(root, rel, extra)`，按 `PV_TOOLS_DIR` 把「相对项目根」的路径重定位；`pv_get_tool_path()` / `pv_tools_layout()`（含 DLL 清单）/ 健康检查里的官方脚本存在性检查全部走它。默认路径（不设该变量）行为**完全不变**（实测 `all_ok=TRUE`、`hmmsearch=.../tools/windows/hmmer/bin/hmmsearch.exe`）。

修复后：
```
PV_TOOLS_DIR=<空目录>
  hmmsearch -> [TOOL_MISSING] 工具文件缺失：<空目录>/hmmer/bin/hmmsearch.exe（当前工具目录 = <空目录>）
  health.all_ok = FALSE，missing = 21
```

### 测试脚本问题（非产品）

| # | 问题 | 后果 | 修法 |
|---|------|------|------|
| 1 | 探针读 `t$ok` / `t$error` / `t$hmmer$version` | 这三个字段都不存在（真名是 `attr(all_ok)` / `attr(missing_files)` / `$detected_version`），于是 H2 的 3 条恒为 FAIL | 探针改读真实字段，并额外输出 `missing` 计数与每行 `message` |
| 2 | `grep("^    \\| tool\\.")`、`grep("^    \\| cand=")` | 探针输出本身没有 `    | ` 前缀（那是打印器加的），锚点错误导致解析到 0 条 | 改成 `^tool\\.` / `^cand=` |
| 3 | H5 扫盘符时直接对全文正则，不排除注释与 URL | `http://47.108.196.132/...`、注释里的 `D:\TYS\...` 被当成写死路径 | 先剥注释再扫，并用负向后顾 `(?<![A-Za-z])` 排除 URL |
| 4 | H6 用 `grepl("wsl\\.exe|wsl ")` 判「有没有调用 WSL」 | 代码注释「不调用 wsl.exe」「避免被误读为 WSL 依赖」全被当成调用 | 改为只匹配真实调用形态（`system2("wsl"`、`"wsl.exe"` 作参数、`bash -c`） |
| 5 | H1 文件数用 `all.files=FALSE` 数副本、源侧却含点文件 | 凭空多出 15 个「差异」 | 两侧都取 `all.files=TRUE` 的相对路径集合做差集，断言 `缺失 0 / 多余 0` |
| 6 | `chk()` 的 `extra` 可能是 `character(0)` | `if (nzchar(character(0)))` 抛 `argument is of length zero`，打断整个脚本 | 先 `paste(..., collapse=" ")` 归一 |

---

## 6. 复现命令

```bat
set LOCALAPPDATA=%USERPROFILE%\AppData\Local
set TMP=D:\pv_tmp
set TEMP=D:\pv_tmp
set TMPDIR=D:\pv_tmp
set LC_ALL=en_US.UTF-8
Rscript tests\test_stageH_portable.R
```

- 副本位置可用 `PV_H_TEST_ROOT` 覆盖（默认 `D:/syri/_pvtest/H_clean`）。
- 不设 `TMP` 到 D 盘时，DIAMOND 相关用例会因 C 盘 `%TEMP%` 权限失败（见阶段 G 报告 §6）。
- 不设 `LOCALAPPDATA` 时 R 找不到用户库，`shiny/bslib/DT` 缺失。

---

## 7. 未完成项（移交阶段 J）

| 编号 | 事项 | 性质 |
|------|------|------|
| H10 | 干净 Windows 10/11 x64 VM / Sandbox 实测 | **发布阻断项**（本机无环境，已提供可复现脚本） |

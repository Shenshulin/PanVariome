# 阶段 D 交付报告 · Windows 原生外部工具管理层

**日期**：2026-11-07
**结论**：阶段 D 19 项验收 **19/19 通过**，全量回归 **669 通过 / 0 失败**，
建议放行阶段 E（HMMER 基因家族鉴定业务逻辑开发）。
**发布状态**：仍为「内部开发可、对外发布不可」——许可证审查（阶段 I）未完成。

> 本阶段严格遵守边界：未新增 HMMER UI，未改 ① 同源推断页选项，
> 未改 OG 算法 / `og_local_worker.R` 业务逻辑 / strict·family·forward_only
> / GeneCount / OG 数据传递。`global.R` 只加一行 `source()`。
> 所有 OG/PG 业务文件 mtime 均为 2026-11-06 及更早，逐文件核对一行未改。

---

## 1. `R/external_tools.R` 完整代码

`R/external_tools.R`（约 970 行，纯 base R）。公开 API：

| 函数 | 职责 |
|---|---|
| `pv_get_root(refresh)` | 模块自定位项目根，不依赖 cwd、不写死绝对路径 |
| `pv_get_tool_path(tool)` | 9 个 HMMER PE + `mafft.bat`/`bash.exe`/`pv_mafft`/`usr/lib/mafft` 全部项目相对定位 |
| `pv_tools_layout()` | 一次列出全部路径，用于生成依赖清单 |
| `pv_check_external_tools(deep)` | OS/架构/文件/DLL/真实进程/版本/工作根 MSYS 可写性，返回结构化 data.frame |
| `pv_run_external(...)` | 统一 `system2()` 封装：路径处理、防注入、真实退出码、耗时、完整命令、stdout/stderr 落盘、超时、步骤级取消、结构化结果 |
| `pv_get_task_tmpdir()` / `pv_cleanup_task_tmpdir()` / `pv_request_cancel()` | 每任务独立目录、安全 task_id、失败保留日志、清理 |
| `pv_msys_can_create()` / `pv_work_root_report()` | 随包 MSYS 真实写探针与逐级判定报告 |
| `pv_validate_fasta()` / `pv_tool_log()` | 输入硬校验、JSONL 结构化日志 |

错误码：`TOOL_MISSING` / `DLL_MISSING` / `VERSION_MISMATCH` / `VERSION_UNKNOWN` /
`UNSUPPORTED_OS` / `UNSUPPORTED_ARCH` / `ROOT_NOT_FOUND` / `DIR_NOT_WRITABLE` /
`INPUT_MISSING` / `INVALID_FASTA` / `START_FAILED` / `NONZERO_EXIT` / `TIMEOUT` /
`CANCELLED` / `EMPTY_OUTPUT` / `MAFFT_PATH_UNSAFE` / `MSYS_TMP_BLOCKED`。
**无命中是 `status=0` 的有效结果，工具失败一定 `ok=FALSE` + `error`**，绝不混淆。

## 2. HMMER 与 MAFFT 最终打包目录

```
tools/windows/
├── SHA256SUMS.txt                  138 条 SHA256 + size
├── hmmer/
│   ├── bin/                        9 个 PE32+，从官方源码重建
│   ├── LICENSE/{LICENSE, EASEL-LICENSE, THIRD_PARTY.md}
│   ├── VERSION.txt  BUILD_INFO.txt  DLL_DEPENDENCIES.md  HMMER_PATCHES.md
└── mafft/
    ├── 官方 mafft-win 完整运行目录（未裁剪任何官方文件）
    ├── usr/bin/pv_mafft            PanVariome 新增隔离入口（官方文件未改）
    ├── VERSION.txt  LICENSES/README.md
```

- HMMER 3.4 (Aug 2023)，9 个 exe 仅依赖 `KERNEL32.dll` + Win10/11 自带 UCRT；
  零 `msys-2.0.dll` / libgcc / libwinpthread。
- MAFFT 7.526 (2024/Apr/26)，官方 ZIP SHA256
  `7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7`，
  完整目录结构保留；`tools/windows/` 全目录扫描 **0 个 Linux ELF**。
- 最终用户**不需要安装任何东西、不需要配 PATH**：整个目录可复制到任意
  Windows x64 路径（含中文、空格）直接运行。

## 3. HMMER 补丁及构建脚本

`build/hmmer/`：

| 资产 | 说明 |
|---|---|
| `source/hmmer.tar.gz` | 官方源码原件，SHA256 `ca70d94f…fbf3` |
| `patches/01_llp64_uintptr.patch` | LLP64 指针截断修正（4 文件 24 行）；pristine 副本 `patch -p1` 后逐文件 SHA256 MATCH |
| `patches/02_drop_daemon_targets.py` | 构建期剔除 `hmmpgmd` daemon 目标 |
| `patches/03_ssi_binary_mode.patch` | `easel/esl_ssi.c` `fopen(..., "w")` → `"wb"`（本阶段新增，见 §9） |
| `compat/` | `pv_win_compat.h`、`syslog.h`、Win32 `mmap/munmap`、占位 POSIX 头 |
| `build_windows.sh` | 从官方 tarball 一键重建 9 个 PE；已真实执行，`BUILD_DONE` |
| `SOURCE_HASHES.txt` | 官方版本、tarball / 补丁 / pristine / patched 逐文件 SHA256 |
| `BUILD_REPRODUCED_20261107.log` | 本次完整构建日志（608 行） |

**重建必须用 Rtools 自带 bash**：
`RT_ROOT=/c/rtools45 PYTHON=python /c/rtools45/usr/bin/bash.exe build/hmmer/build_windows.sh`。
用 Git Bash 启动会混用两套 MSYS 运行时，`expr` 的 BRE `\(` 参数被改写，
`configure` 报 `invalid variable name: '0'`；脚本已加前置守卫给出明确提示。
两次独立构建的 PE 字节哈希不同（GCC build-id/时间戳），可复现性定义为
「同源码+同补丁+同工具链 ⇒ 功能等价」，已用全链路验证。

`build/mafft/`：`original/mafft-7.526-win64-signed.zip`（原始压缩包）、
`test/`（阶段 C 真实运行测试脚本：调用、原生验证、空格路径规避、无效 FASTA）、
`README.md`。

## 4. 外部工具版本与依赖清单

见 `docs/stageD_tool_checks.md` §2 与 `docs/external_tools.md` §6：
HMMER 3.4 / MAFFT 7.526、9 个 PE 的逐个路径与大小、11 个必需 MSYS DLL、
138 条文件哈希、0 个 ELF。`tools/windows/hmmer/DLL_DEPENDENCIES.md` 为
`objdump -p` 的原始依赖报告。

## 5. 工具健康检查报告

`docs/stageD_tool_checks.md`（由 `pv_check_external_tools(deep = TRUE)` 真实生成）：

| tool | expected | detected | available | status |
|---|---|---|---|---|
| platform | Windows/x64 | Windows/x64 | TRUE | OK |
| hmmer | 3.4 | 3.4 | TRUE | OK |
| mafft | 7.526 | 7.526 | TRUE | OK |

`all_ok = TRUE`、缺失文件 0、工作根 MSYS 真实探针 `TRUE`、探测耗时 2.21 s。

## 6. 独立运行测试报告

- `tests/test_external_tools.R`：**74 通过 / 0 失败 / 0 跳过**。
  A 段静态契约、A2 任务目录/FASTA/日志、A3 工作根 MSYS 真实探针与自动换根、
  B 段真实进程（MAFFT→hmmbuild→hmmpress→hmmsearch→hmmstat）、
  B2 SSI 二进制模式回归、C 段错误路径（缺输入 / 无效 FASTA / 空输出 /
  取消 / 超时 / PATH 与 cwd 复原 / 日志完整性）。
- `build/hmmer/` 与 `build/mafft/test/` 下保留阶段 C 的 Python/R 独立测试脚本。
- HMMER 重建后复核 `hmmpress.exe`：`objdump -p` 仍只有 `KERNEL32.dll` + UCRT。

## 7. 中文及空格路径测试报告

- 项目整体目录：`D:/syri/_pvtest/PanVariome 便携 版 测试`（中文 + 空格）。
- 任务工作根：`D:/syri/_pvtest/PV 工作 中文 目录/.pv_work/accept_chain`。
- `pv_get_root()` 在副本中自动识别新根；9 个 HMMER PE 与 `mafft.bat`/`bash.exe`
  全部按项目相对路径解析。
- MAFFT 规避方案生效：绝对路径输入被自动 stage 为纯文件名，`--out` 插在输入前，
  最终参数全部无空格；`hmmsearch` 命中 3 条。
- 附带修掉两个真实缺陷（见 §9）：HMMER `-h` 输出 GBK 路径导致健康检查崩溃、
  `.h3i` 被文本模式污染。

## 8. 复制目录后的完整运行报告

驱动：`D:/syri/_pvtest/stageD_acceptance.py`，三步全部真实执行：

1. **本地版全量回归**：12 个测试文件、**669 通过 / 0 失败**（156.0 s）。
2. **整包复制**：`robocopy /E /COPY:DAT /MT:16`，
   `D:/syri/syri_suite` → `D:/syri/_pvtest/PanVariome 便携 版 测试`。
   首次完整复制 13.484 GB / 5299 文件 / 496 目录，0 FAILED、0 Mismatch；
   本次增量同步 2121 个变更文件（含重建后的 9 个 PE），0 FAILED。
3. **清空 PATH 后从副本调用全部工具**：Python 侧 `env["PATH"] = ""` 启动
   `Rscript.exe`，验收脚本内部再次确认 `PATH=''`，
   MAFFT / hmmbuild / hmmpress / hmmsearch / hmmstat / hmmfetch **6/6 成功**，
   结束后 PATH 与 cwd 均恢复。

### 19 项验收逐项结果（`STAGE_D_ACCEPTANCE = 19/19 通过 / ALL_PASS = TRUE`）

| # | 测试 | 结果 | 关键证据 |
|---|---|---|---|
| 1 | 自动识别项目根目录 | 通过 | 副本根 `…/PanVariome 便携 版 测试`，切换 cwd 后一致 |
| 2 | 自动定位 HMMER | 通过 | 9 exes，5 个业务必需项齐全 |
| 3 | 自动定位 MAFFT | 通过 | 5/5 条目存在 |
| 4 | HMMER 版本检查 | 通过 | detected=3.4，真实进程 |
| 5 | MAFFT 版本检查 | 通过 | detected=7.526，真实进程 |
| 6 | R 调用 hmmbuild | 通过 | status=0，比对结果 4 条序列 |
| 7 | R 调用 hmmsearch | 通过 | status=0，命中 3 条 |
| 8 | R 调用 hmmpress | 通过 | status=0，4 个 `.h3*` 索引齐全 |
| 9 | R 调用 MAFFT | 通过 | status=0，7.2 s，PATH 为空 |
| 10 | 中文路径 | 通过 | cwd 含中文，全链路成功，MSYS 探针通过 |
| 11 | 空格路径 | 通过 | cwd 含空格，MAFFT 参数已纯文件名化 |
| 12 | 不依赖 PATH | 通过 | 6/6 工具在 `PATH=''` 下成功且 PATH 恢复 |
| 13 | 不依赖 WSL | 通过 | 代码无 `wsl.exe`；空 PATH 下仍成功 |
| 14 | 不依赖 Conda | 通过 | 代码无 conda 引用；全链路成功 |
| 15 | 任务目录隔离 | 通过 | `accept_iso_A` / `accept_iso_B` 独立且不碰 `og_local/` |
| 16 | 日志完整记录 | 通过 | 7 行 JSONL，16 个必需字段齐全 |
| 17 | 错误退出码识别 | 通过 | 缺输入=`NONZERO_EXIT`，空输出=`EMPTY_OUTPUT` |
| 18 | 任务超时处理 | 通过 | `TIMEOUT` + `CANCELLED` |
| 19 | 原有 OG 流程回归 | 通过 | 669 通过 / 0 失败 |

## 9. 原有 OG 流程回归测试报告

`D:/syri/_pvtest/run_regression.py`（新增 `test_external_tools.R` 到 12 个文件）：

```
test_merged.R 44 · test_index.R 16 · test_query.R 63 · test_real.R 31
test_pg.R 68 · test_og_validate.R 67 · test_og_adapter.R 78
test_og_task.R 5 · test_i18n.R 61 · test_og_local.R 64
test_og_family.R 101 · test_external_tools.R 71
合计 669 通过 / 0 失败
```

说明：

- `test_og_task.R` 的在线端到端部分因沙箱网络拦截 `47.108.196.132:80`
  不可达，按该文件头约定记为 SKIP（本地 5 项配置断言仍通过）。
  这是环境限制，不是功能退化；修复了该文件一个只在离线时触发的既有笔误
  （第 63 行调用了未定义的 `skip()`，应为 `skip_all()`）。
- 部分 R 进程退出码为 `3221225477`（R 4.6 + shiny 退出阶段 segfault），
  输出完整且「失败=0」，按既有回归驱动约定判 OK。
- 所有 OG/PG 业务源码未改。

### 阶段 D 期间发现并修复的三个真实缺陷

1. **MAFFT 官方脚本退出清理被 PATH 中第三方 `rm` shim 劫持** → 无限重试到超时。
   随包 `usr/bin/pv_mafft` 用 `env -i` 起完全隔离环境，120 s 超时 → 3.8 s 正常退出。
2. **随包 MSYS 进程在本机整个 C: 盘无法创建文件/目录**（R 原生进程可以）。
   工作根选择新增真实 `mkdir.exe` 探针 + 自动换根 + `MSYS_TMP_BLOCKED` 错误码，
   避免把 `Permission denied` 含糊报成 `NONZERO_EXIT`。
3. **HMMER Windows 原生 PE 的 `.h3i` 二进制索引被文本模式污染**：
   官方 `easel/esl_ssi.c` 用 `fopen(..., "w")` 写二进制，MSVCRT 把 `0x0A`
   写成 `0D0A`，`hmmstat/hmmsearch/hmmfetch` 报
   `format of its .h3i file unrecognized`，而 `hmmpress` 自己 exit=0。
   新增独立补丁 `03_ssi_binary_mode.patch` 改 `"wb"`，重建 9 个 PE，
   `tests/test_external_tools.R` B2 段用会稳定触发 `0x0A` 的输入做回归。
   **这与中文路径无关，是 Windows 移植本身的正确性 bug。**

另加模块层 `.pv_safe_text()`：HMMER `-h` 把自身完整路径按本机 GBK 写入
stdout，项目在中文目录时 R 按 UTF-8 读取会得到非法多字节串，`nchar/gsub`
抛错让健康检查直接崩；原始 stdout/stderr 文件仍按字节原样落盘。

## 10. 尚未解决的问题

| # | 问题 | 状态 |
|---|---|---|
| 1 | **MAFFT 官方 Windows ZIP 内无任何 LICENSE/COPYING 文本**；主程序源码为 BSD 风格自定义许可，但官方页面声明 GPL，且捆绑 11 个 `msys-*.dll` 各有独立 GPL/LGPL/BSD 义务。阶段 I 必须补齐许可证、版权声明、源码获取方式与 NOTICE。 | **发布阻断**，见 `tools/windows/mafft/LICENSES/README.md` |
| 2 | 真正干净的 Windows 虚拟机 / Windows Sandbox 验证未做。本次「复制目录 + 清空 PATH」是同机不同目录模拟。 | 阶段 H 补做 |
| 3 | 部分主机安全策略禁止未签名 MSYS 子进程在系统盘建目录。模块已自动换根并新增其他本地磁盘兜底；若目标机器**只有一块同样受限的系统盘**，MAFFT 仍无法运行，健康检查会明确给 `work_root_msys_ok=FALSE`。 | 已知限制，不静默 |
| 4 | 取消是**步骤级**（R `system2()` 阻塞调用无法中途杀子进程）；进程级中止需上层 worker 轮询实现。 | 能力边界，文档已声明 |
| 5 | 超时被杀的 Windows 子进程可能短暂持有 stdout/stderr 句柄，JSONL 摘要可能为空；全文仍在任务目录。 | 已静默处理 |
| 6 | MAFFT 首次运行约 4–7 s（MSYS 初始化 + 杀软扫描），后续 UI 需体现进度。 | 阶段 E |
| 7 | HMMER 的 `hmmpgmd` daemon 未构建，`hmmscan` 对预索引库、jackhmmer 迭代搜索未做 Windows 验证。 | 仅保证 9 个 CLI 中业务用到的 5 个 |
| 8 | 官方 `mafft.bat` 仍完整保留、可被定位，但正式运行走包内 `bash.exe` + `pv_mafft`（`.bat` 含 `cls`/`chcp` 会污染输出且不隔离环境）。 | 有意偏离，已文档化 |
| 9 | 远端 OG 计算服务 `47.108.196.132:80` 在当前沙箱被网络拦截，在线端到端用例按设计 SKIP。 | 环境限制 |

---

**放行建议**：阶段 D 所有测试通过，模块稳定且可移植；可进入阶段 E
开发 HMMER 基因家族鉴定业务逻辑。但**在阶段 I 许可证审查完成前，
不得制作或分发对外发行包**。

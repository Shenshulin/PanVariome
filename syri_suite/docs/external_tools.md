# PanVariome Windows 原生外部工具管理层（阶段 D）

**日期**：2026-11-07
**相关交付物**：`docs/stageD_tool_checks.md`（健康检查 + 版本/依赖清单，真实生成）、
`docs/stageD_delivery_report.md`（10 项交付 + 19 项验收逐项结果 + 未解决问题）、
`tests/test_stageD_acceptance.R`（19 项验收脚本）。
**范围**：只新增独立模块 `R/external_tools.R`、`tools/windows/`、`build/` 与文档；
在 `global.R` 只加一行 `source()`。**未改动任何 OG 算法、worker 业务、
strict/family/forward_only 定义、GeneCount 输出、① 页选项或 ②–⑧ 页。**

---

## 1. 目标与边界

为 HMMER 3.4、MAFFT 7.526 及未来可能加入的外部程序提供统一接口：
根目录识别 → 相对路径定位 → 健康检查 → 统一调用 → 结构化日志与错误处理。

硬性约束（阶段 B/C 已验证，本模块不得违反）：

- 只使用项目内 `tools/windows/` 的 **Windows 原生 PE**，零 Linux ELF。
- 不调用 `Sys.which()` 找系统版本、不依赖用户 PATH、不调用 `wsl.exe`、
  不回退 Linux、不依赖 Conda/MSYS2 安装、不联网下载。
- 不修改用户的系统 PATH（只在必要时临时改 R 进程环境并 `on.exit` 恢复；
  MAFFT 分支**完全不改** R 侧环境变量）。
- 工具失败绝不伪装成「无命中」。
- 本模块只用 base R，不依赖 `og_*` / `pg_*` 任何模块，也不调用 `.og_tmp_root()`。

---

## 2. 目录结构

```
syri_suite/
├── R/external_tools.R                    ← 统一管理层（本阶段核心）
├── global.R                              ← 仅加一行 source()
├── tools/windows/
│   ├── SHA256SUMS.txt                    ← 118 个文件的 SHA256
│   ├── hmmer/
│   │   ├── bin/                          ← 9 个 PE32+（从官方源码重建）
│   │   ├── LICENSE/{LICENSE,EASEL-LICENSE,THIRD_PARTY.md}
│   │   ├── VERSION.txt  BUILD_INFO.txt  DLL_DEPENDENCIES.md  HMMER_PATCHES.md
│   └── mafft/
│       ├── <官方 mafft-win/ 完整内容，106 文件，未裁剪>
│       ├── usr/bin/pv_mafft             ← PanVariome 新增的隔离入口（官方文件未改）
│       ├── VERSION.txt
│       └── LICENSES/README.md           ← 许可证状态（发布阻断项）
└── build/
    ├── hmmer/{source,patches,compat,build_windows.sh,SOURCE_HASHES.txt,BUILD_INFO.txt,...}
    └── mafft/{original,test,README.md}
```

---

## 3. 安装与配置（最终用户）

**不需要安装任何东西，也不需要配置。** 只要拿到完整的 PanVariome 目录并在
Windows x64 上启动软件即可：

- 无需 HMMER、MAFFT、MSYS2、Cygwin、Rtools、WSL、Ubuntu、Conda；
- 无需设置 PATH 或任何环境变量；
- 整个目录可以复制到任意路径（含中文、空格）后直接运行；
- HMMER 的 9 个 exe 只依赖 `KERNEL32.dll` + Windows 10/11 自带 UCRT；
- MAFFT 用到的 MSYS DLL 已完整放在包内 `usr/bin/`，按相对路径解析。

系统要求：Windows 10/11 x64（PE32+ + UCRT）。

### 开发期可选覆盖（普通用户无需设置）

| 环境变量 | 作用 | 默认值 |
|---|---|---|
| `PV_ROOT` | 显式指定项目根 | 自动探测 |
| `PV_TOOLS_DIR` | 覆盖 `tools/windows` 位置 | `<项目根>/tools/windows` |
| `PV_WORK_ROOT` | 任务工作目录根 | 按下方「真实探针」自动挑选 |
| `RT_ROOT` / `PYTHON` | **仅构建脚本**用：MinGW 工具链根 / python | `/c/rtools45` / `python` |

后台 worker 里若需要指定可写磁盘，设 `PV_WORK_ROOT` 即可。注意该覆盖也要通过
MAFFT 的 MSYS 真实写探针；若被拒，模块会自动换到可用根并留下判定报告，
不会「尊重环境变量却跑出一个必定失败的目录」。

---

## 4. API 参考

### 4.1 `pv_get_root(refresh = FALSE)`

按以下优先级定位项目根，**不依赖当前工作目录、不写死绝对路径**：

1. `PV_ROOT` 环境变量（开发期显式覆盖）；
2. **模块自身文件路径**（`source()` 期间捕获的 `.PV_MODULE_FILE`）向上探测；
3. `getwd()` 向上探测（兜底）。

判据是目录内同时有 `global.R` 与 `R/`。锚点在模块加载时即固化为绝对路径，
因此 `pv_run_external()` 内部临时 `setwd()` 也不会影响它；项目整体移动后
重启进程会自动识别新位置。

### 4.2 `pv_get_tool_path(tool, must_exist = TRUE, root = pv_get_root())`

`tool` 可为：9 个 HMMER 逻辑名（`hmmbuild`/`hmmsearch`/`hmmpress`/`hmmstat`/
`hmmfetch`/`hmmscan`/`hmmalign`/`hmmconvert`/`hmmemit`）、`mafft`（官方
`mafft.bat`）、`mafft_bash`（包内 `bash.exe`）、`mafft_wrapper`（`pv_mafft`）、
`mafft_root`、`mafft_lib`、`hmmer_root`。

全部按项目相对路径拼装。文件缺失即报 `TOOL_MISSING`，**绝不静默回退**到
PATH 里的其他版本。`pv_tools_layout()` 可一次列出全部路径用于生成清单。

### 4.3 `pv_check_external_tools(deep = TRUE, root = pv_get_root())`

返回 `data.frame`（类 `pv_tools_check`）：
`tool / expected_version / detected_version / available / status / message / executable_path`。

检查项：OS=Windows、x64 架构、9 个 HMMER exe + `mafft.bat` + `bash.exe` +
官方脚本 + `pv_mafft` + `usr/lib/mafft`、11 个必需 MSYS DLL、`deep=TRUE` 时
**真实启动进程**取版本（`hmmbuild -h` 的 stdout、`pv_mafft --version` 的 stderr）。

附带属性：`os / arch / root / missing_files / deep / work_root /
work_root_msys_ok / work_root_report / elapsed_sec / all_ok`。
`deep=FALSE` 只做文件与架构检查，适合 Shiny 启动时快速调用（真实进程探测
会让 MAFFT 初始化几秒）。`deep=TRUE` 额外用随包 `mkdir.exe` 真跑一次工作根
探针，若该根不允许 MSYS 进程建目录，`all_ok` 直接为 FALSE。

### 4.4 `pv_get_task_tmpdir(task_id = NULL, create = TRUE, root = pv_get_root())`

每任务独立目录。候选根依次用**两级真实写探针**挑选：
`PV_WORK_ROOT` → `<项目根>/.pv_work` → `USERPROFILE/.PanVariome/pv_work` →
`tempdir()/.pv_work` → 其他本地磁盘的 `PanVariome/pv_work`（最后兜底）。
`task_id` 未给则生成「时间戳+随机+PID」唯一 ID，并做安全字符化（目录名本身
不含空格/中文，父目录可以含）。

**为什么需要第二级探针（阶段 D 实测新增）**：MAFFT 官方脚本用
`mktemp -dt mafft.XXXXXXXXXX` 建临时目录，执行者是随包的 MSYS PE；R 是
Win32 原生进程，**R 能写 ≠ MSYS 能写**。本机安全策略禁止随包 MSYS 进程在
整个系统盘（C:）创建任何文件/目录，而 R 在同样位置写入完全正常。若只看 R 的
`file.access()` / `writeLines()` 探针，工作根会被判为可用，MAFFT 随后报一长串
`mktemp ... Permission denied`、`pre: Permission denied`，看起来像工具坏了。

因此 `.pv_work_root()` 对每个候选都：
1. 用 R 写一个探针文件（原生可写性）；
2. 再让 `tools/windows/mafft/usr/bin/mkdir.exe` 亲自建一个子目录，
   **以目录是否真的落盘为准**（`pv_msys_can_create()`，`pv_work_root_report()`
   可查看逐步判定）。

全部候选都失败时返回最优先候选，由调用方报 `DIR_NOT_WRITABLE` /
`MSYS_TMP_BLOCKED`，绝不静默挑一个跑不通的目录。探测结果按候选清单缓存，
不会每建一个任务目录就启动一次 MSYS 进程。

- 与 OG 的 `og_local/` 完全分离，不冲突；
- 不改动、不调用 `.og_tmp_root()`；
- `pv_cleanup_task_tmpdir(task_id, keep_logs=TRUE)` 清理时保留日志与
  stdout/stderr，便于失败任务排查；
- `pv_request_cancel(task_id)` 写 `cancel` 标记（上层轮询后真实杀进程，见 4.5）。

### 4.5 `pv_run_external(...)`

统一运行接口，返回结构化 list：

```
ok / error / message / tool / tool_version / task_id / executable / command /
args / wd / started / finished / elapsed_sec / status / stdout_file /
stderr_file / stdout / stderr / output_files / staged_files /
timed_out / cancelled / log_file
```

主要参数：`tool, args, wd, stdout_file, stderr_file, timeout, task_id,
out_file, input_files, expect_output, cancel_file, cancel_check, validate_fasta,
cancel_poll_ms`。

实现要点：

- **参数逐项传给 `system2(command, args)`，不拼命令行字符串** → 避免 shell 注入；
  `res$command` 只用于日志展示。
- `system2` 无 `wd` 参数 → 用 `setwd(wd)` + `on.exit` 恢复；
  R 的 `system2(env=)` 在 Windows 会把 `NAME=value` 插进命令行，**不可用于
  设置环境变量**，需要用 `Sys.setenv` + `on.exit` 恢复（HMMER 分支不需要）。
- 真实退出码、耗时、完整命令、stdout/stderr 全文落盘，日志记路径 + 尾部摘要。
- `timeout` 用 `system2(timeout=)`；R 4.6 在 Windows 上超时并不总抛 warning，
  因此同时用「耗时接近 timeout」判定，结果里 `timed_out=TRUE` / `error=TIMEOUT`。
- **取消（阶段 E 升级为真正的进程级）**：
  - 默认 `cancel_poll_ms = NULL` → 阶段 D 的同步路径，行为完全不变，只做
    「步骤级取消」（启动前检查 `cancel` 标记 / `cancel_check()` 回调）。
  - 传入 `cancel_poll_ms > 0` → 工具被放进一个**记录自身 PID 的 R 子进程**执行，
    父进程每 `cancel_poll_ms` 毫秒轮询 `cancel` 标记 / `cancel_check()` / 超时；
    命中后执行 `taskkill /F /T /PID <pid>` 杀**整棵进程树**（MAFFT 是
    bash.exe → mafft → 求解器三层），并把 `process_killed=TRUE`、
    `killed_pid=<pid>`、`error=CANCELLED` 写进返回值与日志。
  - 只有**确实执行了 taskkill** 才置 `process_killed=TRUE`；拿不到 PID 或
    taskkill 失败时如实置 `FALSE` 并保留 `NONZERO_EXIT` 诊断，**不假装取消成功**。
  - 实测：MAFFT 自然耗时 5.9 s，1.2 s 处取消后 1.9 s 返回，
    `process_killed=TRUE`，无残留 `bash.exe/mafft.exe`，且不产出完整比对。
  - `system2(wait=FALSE)` 在 R 4.6/Windows 只返回 `0L`、拿不到 PID，所以不能
    用它实现取消 —— 这是走「子进程 + pid 文件」的原因。

### 4.6 `pv_validate_fasta(path, min_seqs = 2, ...)` / `pv_tool_log(record, task_dir)`

FASTA 校验硬错误：无 `>` 头、序列数不足、空序列、非法字符、重复 ID、文件缺失；
警告：疑似核酸、含 U、极短序列。**不能依赖 MAFFT 的返回码**判断输入是否有效
（官方脚本对无效 FASTA 静默 `exit=0`）。

日志为 JSONL（`<任务目录>/tool_log.jsonl`），每条记录含：时间、task_id、
工具、版本、exe 路径、输入文件、完整命令与参数、cwd、耗时、退出码、
stdout/stderr 文件与摘要、输出文件、错误信息。

---

## 5. MAFFT 调用契约（阶段 C/D 实测，必须固化）

统一入口是随包的 `usr/bin/pv_mafft`，由 R 用包内 `bash.exe` 显式执行：

```
<mafft>/usr/bin/bash.exe  /usr/bin/pv_mafft  --out aln.faa --auto --quiet ref.faa
```

`pv_mafft` 用 **`env -i`** 启动一个完全空的进程环境，再显式填入
`PATH=/usr/bin`、`MAFFT_BINARIES=/usr/lib/mafft`、`LANG=C`、
`TMPDIR/TMP/TEMP/MAFFT_TMPDIR=<任务目录>`，然后 `exec /usr/bin/mafft "$@"`。

**为什么必须用 `env -i`**（阶段 D 实测，最重要的坑）：
MAFFT 官方脚本退出时用 `rm -rf "$TMPFILE"` 清理临时目录，且带 `while true`
重试循环。若 PATH 里混入第三方注入的 `rm` shim（本机 WorkBuddy 的
`safe-bin/rm` 就是一例），删除失败 → 无限 `Retrying to remove ...` →
进程永不退出直到超时。实测 **R 侧 `Sys.setenv(PATH=...)` 与脚本内
`export PATH=...` 都不足以隔离**（MSYS bash 会吸收宿主环境的 PATH 项），
只有 `env -i` 起全新空环境才可靠：加它之后 MAFFT 从 120 秒超时变为
**3.8 秒正常退出**、零 shim、零重试。

四条已固化的规则（由 `pv_run_external()` 自动执行）：

1. **cwd = 任务目录 + 输入纯文件名**。官方脚本对参数未加引号，含空格的
   绝对路径必失败。`pv_run_external` 会把 args 中「存在的绝对路径」自动
   复制到任务目录并替换为纯文件名；最终参数一律禁止含空格
   （`MAFFT_PATH_UNSAFE`）。
2. **`--out` 必须放在输入之前**。官方脚本用 `while [ $# -gt 1 ]` 把最后一个
   参数当输入，追加到末尾会报 `Unknown option: <输入>`。
3. **输出优先用 `--out`**（`out_file` 参数自动转换），不依赖 shell 重定向。
4. **不修改官方包任何文件**；只新增 `pv_mafft`。

关于 `.bat`：官方 `mafft.bat` 仍完整保留并可通过 `pv_get_tool_path("mafft")`
定位，但**正式运行不走它**——它含 `cls`/`chcp` 会污染输出，且不隔离环境。
`R/external_tools.R` 采用阶段 C/D 已验证的「包内 `bash.exe` 直接执行
MSYS 脚本」方式，避免未测试的引号拼接。

---

## 6. 版本与依赖清单

| 工具 | 版本 | 位置 | 关键依赖 |
|---|---|---|---|
| HMMER | 3.4 (Aug 2023) | `tools/windows/hmmer/bin/`（9 exe） | 仅 `KERNEL32.dll` + Win10/11 UCRT；零 `msys-2.0.dll`/libgcc/libwinpthread |
| MAFFT | 7.526 (2024/Apr/26) | `tools/windows/mafft/`（完整官方包 + `pv_mafft`） | 核心求解器仅 KERNEL32+msvcrt；辅助工具用**包内** 11 个 `msys-*.dll` |
| ELF 扫描 | — | `tools/windows/` 全目录 | **0 个 Linux ELF**，105 个 PE |

逐文件 SHA256：`tools/windows/SHA256SUMS.txt`（118 条）。
源码/补丁哈希：`build/hmmer/SOURCE_HASHES.txt`。
DLL 依赖报告：`tools/windows/hmmer/DLL_DEPENDENCIES.md`。

---

## 7. 错误类型（结构化，不伪装成功）

`TOOL_MISSING` / `DLL_MISSING` / `VERSION_MISMATCH` / `VERSION_UNKNOWN` /
`UNSUPPORTED_OS` / `UNSUPPORTED_ARCH` / `ROOT_NOT_FOUND` / `DIR_NOT_WRITABLE` /
`INPUT_MISSING` / `INVALID_FASTA` / `START_FAILED` / `NONZERO_EXIT` /
`TIMEOUT` / `CANCELLED` / `EMPTY_OUTPUT` / `MAFFT_PATH_UNSAFE` /
`MSYS_TMP_BLOCKED`。

`MSYS_TMP_BLOCKED` 专门对应「工作根不允许 MAFFT 的 MSYS 运行时建临时目录」。
`pv_run_external("mafft", ...)` 在启动进程前先做真实探针，命中即在结果和
JSONL 日志里给出候选根列表、各根的探针结论以及 `PV_WORK_ROOT` 处置建议，
而不是等到一堆 `Permission denied` 之后含糊地报 `NONZERO_EXIT`。

`pv_check_external_tools()` 与 `pv_run_external()` 都返回结构化结果而不是
直接 `stop()`，便于上层 UI 展示明确提示。特别地：
**无命中是 `status=0` 的有效结果，而工具失败一定 `ok=FALSE` + `error`**，
两者绝不混淆。

---

## 8. 与现有 PanVariome 架构的关系

`global.R` 只增加一行 `source("R/external_tools.R", encoding="UTF-8")`。
本模块不注册任何 Shiny UI、不写 `rv$gc/rv$og/rv$trait`、不触碰
`og_local_submit()` 或 `scripts/og_local_worker.R`，也不改变
strict / family / forward_only 三级标签。后续阶段 E 的 HMMER 业务功能会
调用本模块，但**阶段 D 没有任何 ① 页改动**。

---

## 8.1 阶段 D 验收期间发现并修复的两个真实缺陷

「把整个目录复制到中文+空格路径、清空 PATH 后跑全链路」这一步抓到两个
只在真实环境里才暴露的问题，都已修进正式代码/二进制并留了回归断言：

1. **HMMER 原生 PE 的二进制 SSI 索引被文本模式污染**
   `hmmpress` 生成的 `.h3i` 里出现 `0D 0A`（原本应是 `0A`），随后
   `hmmstat`/`hmmsearch`/`hmmfetch` 报
   `format of its .h3i file unrecognized`，而 `hmmpress` 自己仍返回 0。
   根因是官方 `easel/esl_ssi.c` 用 `fopen(..., "w")` 写二进制文件。
   已新增独立补丁 `build/hmmer/patches/03_ssi_binary_mode.patch` 改为 `"wb"`，
   从官方源码重建全部 9 个 PE；`tests/test_external_tools.R` B2 段用会稳定
   触发 `0x0A` 的输入做回归。详见 `tools/windows/hmmer/HMMER_PATCHES.md`。
   这个缺陷与路径是否含中文无关，是 Windows 移植本身的正确性 bug。

2. **项目装在中文目录时健康检查崩溃**
   HMMER 的 `-h` 会把自身 exe 的完整路径写进 stdout 首行，按本机 ANSI
   代码页（GBK）输出；R 以 UTF-8 读取得到非法多字节串，`nchar()`/`gsub()`
   抛错 → `pv_check_external_tools(deep=TRUE)` 直接 `Execution halted`。
   已在模块里加 `.pv_safe_text()`，统一净化所有日志/摘要文本；原始
   stdout/stderr 文件仍按字节原样落盘。

另外，工作根选择新增了**随包 MSYS `mkdir.exe` 真实探针**（见 4.4 节），
解决的是第三类环境限制：R 能写 ≠ MAFFT 的 MSYS 进程能写。

---

## 9. 已知问题 / 未完成

1. **许可证（发布阻断）**：MAFFT 官方 ZIP 无 LICENSE 文本，11 个 MSYS DLL 各有
   GPL/LGPL/BSD 义务。阶段 I 必须补齐，见 `tools/windows/mafft/LICENSES/README.md`。
2. **真正干净虚拟机 / Windows Sandbox 验证**未做（阶段 H）；阶段 D 的
   「复制目录 + 清空 PATH」是同机不同目录模拟。
3. **取消已是进程级（阶段 E 起）**：传 `cancel_poll_ms > 0` 时父进程会
   `taskkill /F /T` 杀掉整棵进程树；默认 `NULL` 仍走同步路径（仅步骤级）。
   注意：被杀进程可能留下**不完整的输出文件**，上层必须用返回的
   `cancelled / process_killed` 判定，不能只看"文件是否存在"。
4. **超时后 Windows 子进程可能短暂持有 stdout/stderr 句柄**，日志摘要可能为空；
   全文文件仍在任务目录，模块已静默处理该 warning。
5. **MAFFT 首次运行约 4–7 秒**（MSYS 初始化 + 杀软扫描），UI 进度提示需体现。
6. HMMER 的 `hmmpgmd` daemon、`hmmscan` 对预索引库的行为、jackhmmer 迭代搜索
   未做 Windows 验证；本次只保证 9 个 CLI 中业务用到的 5 个。
7. 两次独立构建的 PE **字节哈希不同**（GCC build-id / configure 绝对路径 / 时间戳），
   可复现性指「同源码+同补丁+同工具链 ⇒ 功能等价」，已用全链路验证，
   不是字节级可复现。
8. MAFFT 官方脚本 stderr 里的 WSL 宣传文字只是提示，运行时不调用 `wsl.exe`；
   日志中会标注，避免误判为 WSL 依赖。
9. **部分 Windows 主机的安全策略会禁止「未签名的 MSYS 子进程」在系统盘建目录**
   （本机实测为整个 C: 盘，D: 盘正常；R 原生进程不受影响）。模块已用真实探针
   自动换根，并新增其他本地磁盘兜底；但若目标机器**只有一块系统盘且同样受限**，
   MAFFT 仍无法运行——此时健康检查会明确给出 `work_root_msys_ok=FALSE`，
   需由用户手动指定一块允许写入的磁盘或调整安全策略。此限制与阶段 B/C 的
   HMMER 无关（HMMER 是纯 Win32 PE，不受影响），干净虚拟机验证留到阶段 H。

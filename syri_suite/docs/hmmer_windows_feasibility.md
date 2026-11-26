# PanVariome：Windows 原生 HMMER / MAFFT 技术可行性报告

**日期**：2026-11-07
**范围**：仅阶段 A（项目状态）、B（HMMER 3.4 Windows 原生编译）、C（MAFFT 官方 Windows 包验证）
**结论**：**HMMER 与 MAFFT 的 Windows 原生方案均已通过真实验证，可以进入正式功能开发（阶段 D–I）。**
**本次未修改任何正式 UI / OG 业务代码**（`ui.R`、`pg_module.R`、`og_module.R`、`og_local.R`、`og_task.R`、`og_validate.R`、`og_local_worker.R` 一行未动）。

---

## 0. 与上一轮路线的关系（重要）

上一轮曾尝试在 WSL Ubuntu 内用 `apt-get download` + `dpkg-deb -x` 部署 Linux 版 HMMER/MAFFT。该路线**已被本任务明确否决**（禁止 WSL/Linux ELF/Conda）。

本轮全部重新验证，采用 Windows 原生 PE 路线。**上一轮没有在项目内留下任何 HMMER/MAFFT/WSL 代码**：

- 项目 `R/`、`scripts/`、`config/`、`global.R`、`ui.R`、`server.R` 中检索 `hmmer|hmmsearch|hmmbuild|mafft|wsl.exe|/mnt/|external_tools` → **0 命中**。
- 项目内没有 `tools/`、`R/hmmer*`、`docs/hmmer*`、外部工具配置文件。
- 上一轮残留全部在**项目外**的 `D:/syri/_pvtest/`：`wsl_probe.sh`、`wsl_install_user.sh`、`wsl_verify.sh`（3 个诊断脚本），以及 WSL 用户目录 `~/pvtools/` 内的 Linux 二进制。按「不擅自删除现有文件」要求，**均未删除**，仅在报告中标注为废弃、不得进入发行包。
- `docs/orthofinder_packaging_plan.md`、`remote_compute_plan.md`、`orthofinder_review.md` 里出现的 WSL/MAFFT 字样，是**另一个功能（OrthoFinder 远端计算）的历史规划文档**，与 HMMER 无关，也未被执行。

---

## 1. 阶段 A：当前项目状态

### 1.1 目录与文件

| 项 | 现状 |
|---|---|
| 项目根 | `D:/syri/syri_suite` |
| `bin/` | 已有 `diamond.exe`（8.5 MB，Windows 原生，已随包分发） |
| `config/` | 仅 `orthofinder.json` / `orthofinder.example.json`（远端计算配置） |
| `R/` | 19 个模块；`pg_module.R` / `og_module.R` / `og_local.R` / `og_task.R` / `og_validate.R` / `og_family.R` 等 |
| `scripts/` | `og_local_worker.R` 等；无 HMMER worker |
| `docs/` | 8 份既有文档；本轮新增本文件 |
| `tools/` | **不存在**（阶段 D 新建） |
| 关键文件 mtime | 最新为 `R/og_local.R`、`scripts/og_local_worker.R`（2026-11-06 23:58，即上一轮 DIAMOND `.dmnd` 修复），本轮之前未再改动 |

### 1.2 ① 页 UI / Server 结构（阶段 F 的挂载点）

- `ui.R:637` `.mode_pg <- bslib::nav_panel(...)` → `pg_ui()`；`ui.R:447` `.mode_b` 为另一顶层页签。
- `R/pg_module.R:176` 调用 `og_ui()` 挂载 ① 页，其后 `nav_panel` 依次是 ②–⑧ 页与说明页。
- `R/og_module.R:73` `radioButtons("og_mode", "分析模式", ...)` 现有 **2 个选项**：`all_vs_all`（全对全同源群）、`family`（参考家族检索）。阶段 F 在此增加第 3 个 `hmmer`，并用 `conditionalPanel` 隔离参数区。
- 状态机 `st$mode` 在提交时快照（`:506`），避免运行中切换模式污染结果；新增模式沿用此约定。
- `og_local_submit()` 已按 `mode` 分派 `Results_family` / `Results_local`；`scripts/og_local_worker.R` 按 `task$mode` 分派。阶段 D/E 可复用，新增 `mode="hmmer"` 分支即可。

### 1.3 可复用的既有机制

| 机制 | 位置 | 复用方式 |
|---|---|---|
| `.og_tmp_root(app_dir, job_dir)` | `R/og_local.R` | 依次尝试 `OG_WORK_ROOT` → `app_dir/.og_work` → `USERPROFILE/.PanVariome/og_work` → `job_dir/tmp`，**用真实 DIAMOND 迷你库探针**挑可写目录。HMMER/MAFFT 的 TMPDIR 应指向它 |
| `.og_diamond_find()` | `R/og_local.R` | 路径探测范式（PATH → 缓存 → 项目内 `bin/` → `OG_APP_DIR/bin/`），可作为 `external_tools.R` 的模板 |
| 后台任务框架 | `scripts/og_local_worker.R` | `task.json` / `status.json`（state, phase, progress, message）/ `report.json` / `cancel` 文件 / `worker.log`；`say_progress()` 与 `is_cancelled()` 回调已具备，可直接用于进度条与中止 |
| `og_validate_inputs()` | `R/og_validate.R` | FASTA 校验、物种名推导、输入清单；HMMER 参考序列校验可复用其风格（但**必须自己实现**，不能依赖 MAFFT 报错，见 §6.2） |
| 预览/导出尺寸联动 | `R/pg_module.R` 的 `PG_EXPORT_SIZE` / `pg_export_label()` / `pg_preview_h()` | 阶段 G 的 5 张图沿用 |
| i18n | `www/i18n.en.js`（中→英词典）+ `_i18n/build_suite_i18n.py` | 新增词条后重生成并升 `?v=N` |

---

## 2. 阶段 B：HMMER 3.4 Windows 原生编译

### 2.1 官方立场

`hmmer.org/installation.html` 明确：官方**不提供预编译 Windows 二进制**（"I no longer distribute precompiled executables"），只声明「任何 POSIX 兼容系统 + ANSI C 编译器 + SSE2/NEON/Altivec」可自行编译。因此必须由源码编译。

### 2.2 编译工具链（开发期，不随包分发）

本机已有 **Rtools45**（`C:\rtools45`，含 MSYS2 与 MinGW-w64），无需额外安装：

| 组件 | 路径 / 版本 |
|---|---|
| 编译器 | `C:\rtools45\x86_64-w64-mingw32.static.posix\bin\gcc.exe` = **GCC 14.3.0**，target `x86_64-w64-mingw32.static.posix` |
| 归档/链接 | 同目录 `ar.exe` / `ranlib.exe` / `as.exe` / `ld.exe` / `dlltool.exe` / `windres.exe` |
| PE 依赖检查 | 同目录 `objdump.exe` |
| 构建 shell | `C:\rtools45\usr\bin\bash.exe` + `make.exe` + `sed/awk/grep/perl/expr/uname/find/diff/cmp` 全套 |

> MSYS2 仅作为**开发期构建环境**。产物是 MinGW-w64 生成的 PE，不链接 `msys-2.0.dll`。

### 2.3 构建命令与必需修正

```bash
# 关键环境变量
export PATH="$MINGW:$RT/usr/bin:$PATH"
export TMPDIR=TMP=TEMP=D:/syri/_pvtest/_buildtmp   # 系统 %TEMP% 禁止 gcc 建中间文件
export CC="$MINGW/gcc.exe"

CPPFLAGS="-I<compat> -include <compat>/pv_win_compat.h" \
./configure --prefix=<out> --host=x86_64-w64-mingw32 \
    CFLAGS="-O2 -static" LDFLAGS="-static"
make
```

`configure` 结果：`host = x86_64-w64-mingw32`、`DP implementation = sse`、静态链接。

**必需的 4 类修正**（全部在 `D:/syri/_pvtest/hmmer_compat/` 与构建脚本中，源码补丁为 `patch_hmmer_llp64.py`）：

1. **`src/impl` 链接**：`AC_CONFIG_LINKS` 在 MSYS2 下自动降级为 `cp -pR`，只要不预先创建 `src/impl` 即可成功；复制 `impl_sse` 而非 symlink。
2. **最小 POSIX 兼容层**（`-include pv_win_compat.h` 注入，纯 Win32/C99，静态链接）：
   - `syslog.h`：Easel 无条件 include，daemon 分支才用 `vsyslog()`。提供输出到 stderr 的实现；`getppid()` 返回非 1，保证 CLI 永远走可见的 stderr 路径。
   - `getuid/geteuid/getgid/getegid`：Windows 无 UID/GID。`esl_tmpfile()` 仅用它们判断是否信任 `$TMPDIR`，映射为同一常数使该分支为真 → HMMER 正确遵守 `TMPDIR/TMP`，与 `.og_tmp_root()` 一致。
   - `mmap/munmap`：**真实的 Win32 实现**（`_get_osfhandle` + `CreateFileMappingA` + `MapViewOfFile` + `UnmapViewOfFile`），不是假 stub。`esl_buffer.c` 的函数体无条件编译但 include 在 `_POSIX_VERSION` 块内，因此必须注入声明。
   - `ctime_r`：miniapps 用，以标准 C `ctime()` + 拷贝实现（单线程 CLI 等价）。
   - `sys/mman.h`、`sys/times.h`、`sys/socket.h`、`netinet/in.h`、`arpa/inet.h` 占位头（对应代码要么被 `_POSIX_VERSION`/`HAVE_TIMES` 条件排除，要么属于被剔除的 daemon）。
   - `windows.h` 的 `#define ERROR 0` 会撞上 Easel 的 `ERROR:` goto 标签，需在包含后 `#undef ERROR`。
   - `HAVE_TIMES` 必须保持 **未定义**（`#ifdef` 判定，定义成 `0` 反而会启用 POSIX `times()` 分支）。
3. **剔除 `hmmpgmd` 守护进程目标**（社区 MinGW 移植也明确其不可用：Windows 无 POSIX socket/signal）。构建期从 `src/Makefile` 的 `PROGS`/`OBJS` 移除 `hmmpgmd`、`hmmpgmd_shard`、`hmmc2`、`hmmerfm-exactmatch` 及 `hmmdmstr*` / `hmmdwrkr*` / `hmmdutils.o` 等 9 个 daemon 对象。**业务不需要它们**。
4. **⚠ LLP64 指针截断修正（最关键，决定是否可用）**：官方 SSE 代码用 `(unsigned long int)` 做 16 字节指针对齐，在 Linux（LP64）正确，在 Windows（LLP64，`unsigned long` 仅 32 位）会把 64 位指针截断 → 野指针 → `0xC0000005` 访问违规。
   - 首次编译成功后 `-h` 正常，但 `hmmbuild` 实跑直接崩溃，退出码 `3221225477`。
   - 修正：44 行对齐表达式改为 `(uintptr_t)` + 掩码 `~(uintptr_t)0xf`（`src/impl_sse/p7_omx.c` 8 行、`p7_oprofile.c` 12 行、`impl/` 同样 20 行、`fm_general.c` 1 行、`fm_sse.c` 3 行）。修正后编译日志中 `cast from/to pointer of different size` 警告从 40+ 条降为 **0**。
   - 这是**真实的功能性修正**，不是掩盖：使用 C99 `<stdint.h>` 的指针宽度整数，属于标准可移植写法。

### 2.4 产出的 PE 文件

| 文件 | 大小 | 用途 |
|---|---|---|
| `hmmbuild.exe` | 1,225,307 B | 从多序列比对构建 profile HMM |
| `hmmsearch.exe` | 1,261,544 B | 用 HMM 搜索蛋白组，`--domtblout` 输出 |
| `hmmpress.exe` | 688,070 B | 生成 `.h3f/.h3i/.h3m/.h3p` 索引 |
| 另产出 | `hmmstat.exe`、`hmmscan.exe`、`hmmfetch.exe`、`hmmalign.exe`、`hmmconvert.exe`、`hmmemit.exe` | 备用 |

`objdump -p` 核验：全部 **PE32+ (Magic 020b)**，`Machine = x86-64`。

### 2.5 DLL 依赖（免安装的关键）

三个核心程序的**全部** DLL 依赖：

```
KERNEL32.dll
api-ms-win-crt-{convert,environment,filesystem,heap,math,private,runtime,stdio,string,time,utility}-l1-1-0.dll
```

- ✅ **不依赖 `msys-2.0.dll`**
- ✅ 不依赖 `libgcc_s`、`libwinpthread`、`libgomp`、`libstdc++`、`zlib1` 等任何开发期 DLL
- ✅ UCRT (`api-ms-win-crt-*`) 是 Windows 10 / 11 系统自带组件，无需分发
- ✅ 清空 PATH 至只剩 `SystemRoot` 后仍能运行（测试 T5 / P2–P4）

---

## 3. 阶段 C：MAFFT 官方 Windows 包验证

### 3.1 包内容

- 来源：`https://mafft.ddbj.nig.ac.jp/alignment/software/mafft-7.526-win64-signed.zip`（**v7.526, 2024/May**，官方 "All-in-one package for Windows"）
- 大小 27 MB，ZIP 内 **114 条目**，CRC 校验 `testzip()=None`
- 解压后目录 `mafft-win/`，共 **85 个 `.exe` + 11 个 `.dll`**，约 70 MB
- 关键文件：`mafft.bat`、`mafft-signed.ps1`（大阪大学签名）、`usr/bin/mafft`（bash 脚本）、`usr/bin/bash.exe`、`usr/bin/msys-2.0.dll` + 10 个 `msys-*.dll`、`usr/lib/mafft/*.exe`（`tbfast.exe`/`dndfast7.exe` 等真正计算程序）、`usr/share/misc/magic`
- **包内未附任何 LICENSE / COPYING 文本**（阶段 I 必须补齐，见 §7）

### 3.2 PE 与原生性核验

| 检查 | 结果 |
|---|---|
| ELF 文件（魔数 `7F 45 4C 46`） | **0 个** |
| PE 文件（魔数 `MZ`） | **96 个** |
| 核心计算程序 `tbfast.exe` / `dndfast7.exe` / `mafft-distance.exe` | PE32+，仅依赖 `KERNEL32.dll` + `msvcrt.dll`（Windows 自带） |
| 辅助工具 `bash.exe` / `awk.exe` | PE32+，依赖**包内** `msys-2.0.dll` 等 |
| WSL / Linux 二进制 / Cygwin 安装要求 | **无** |

> 说明：官方包自带「部分 MSYS」（页面原文 "A part of MSYS is included"）。这些 MSYS 组件是 **Windows PE DLL**，随包放在 `usr/bin/`，通过相对路径解析，最终用户无需安装 MSYS2 或 Cygwin。它们不是 Linux ELF，不违反「禁止 Linux 可执行文件」。但**它们有独立的许可证义务**（§7）。

### 3.3 调用方式

`mafft.bat` 的等价逻辑（阶段 D 的 `external_tools.R` 据此实现）：

```
PATH = <包>/usr/bin ; <原 PATH>
MAFFT_BINARIES = /usr/lib/mafft
TMPDIR = MAFFT_TMPDIR = <任务目录>
cwd = <任务目录>
<包>/usr/bin/bash.exe  /usr/bin/mafft  --auto --quiet  <纯文件名>
```

官方页面也明确 "call" 或 `cmd.exe /C` 可调用 `mafft.bat`，GUI 程序可调用。

### 3.4 两个官方包缺陷及已验证的规避方案

| 缺陷 | 实测现象 | 规避方案（已验证） |
|---|---|---|
| **输入文件路径含空格** | `exit=1`，`/usr/bin/mafft: Cannot open "D:\...\路径 带空格\in.faa".`，随后 `[: too many arguments` 连锁报错 | 把输入放到任务目录，`cwd` = 任务目录，**只传纯文件名**。实测「输入目录含空格 / 中文」×「包放在 `PanVariome tools` 含空格目录」4 种组合 **全部 exit=0 且比对正确**。注意 MSYS 风格 `/d/...` 与 `../..` 相对路径同样失败；Windows 正/反斜杠绝对路径可成功，但含空格时仍失败，故纯文件名最稳 |
| **无效 FASTA 不报错** | 传入非 FASTA 文本，`exit=0`、静默输出空 | **在 R 模块层自行校验**（≥2 条序列、每条非空、合法氨基酸字符、ID 唯一）。原型已验证：有效参考 ok、`无 > 头` 拒绝、`仅 1 条` 拒绝。不能依赖 MAFFT 返回码 |

> 另：官方脚本 stderr 里印有「考虑 Windows 10 更快的 WSL 版本」的**提示文字和链接**。这只是宣传文本，运行时**不调用 WSL**，已实测 WSL 无关环境下全链路 PASS。阶段 D 的日志过滤需注意不要把它误判为 WSL 依赖。

### 3.5 实测结果

| 测试 | 结果 |
|---|---|
| CMD/批处理式调用 `mafft.bat` 等价环境 | PASS（`exit=0`，4 序列比对含 gap） |
| **R `system2()` 调用** | PASS（`R_SYSTEM2_STATUS= 0`，产物 4 条序列） |
| 基线运行 / 中文路径 / 长路径 | PASS |
| 空格路径（用 §3.4 规避方案） | PASS |
| 复制整个包到 `PanVariome tools` 新目录后运行 | PASS |
| 清空 PATH（无 MSYS2/Conda/WSL） | PASS |
| 0 个 ELF | PASS |
| 无效 FASTA（用模块层校验） | PASS |

---

## 4. 独立功能测试结果（真实进程，非静态检查）

### 4.1 HMMER 全链路（`test_hmmer_native.py`）

| 项 | 结果 |
|---|---|
| T0 MAFFT 比对（hmmbuild 要求等长对齐输入） | PASS，332 B |
| T1 `hmmbuild --amino -n TestFam` | PASS，生成 31,919 B HMM，`4 seq / alen 67 / mlen 66` |
| T2 `hmmstat`（读取 HMM 长度 M=66） | PASS |
| T3 `hmmsearch --domtblout --notextw --cpu 2` | PASS，5 条 domain 记录；完整命中 E=1.4e-55、部分结构域 `sp1_partial` 仅 36/66 覆盖 |
| T4 `hmmpress -f` | PASS，生成 `.h3f/.h3i/.h3m/.h3p` 四个索引 |
| T5 清空 PATH（仅 SystemRoot） | PASS |
| T6 空格 / 中文 / 超长路径 | 3/3 PASS |
| T7 无命中（全无关序列） | PASS，`exit=0` 且 0 数据行，需业务层正确提示「未检出」 |
| **汇总** | **ALL_PASS = True** |

补充：R `system2()` 调 `hmmsearch.exe`（清空 PATH）PASS；把 exe 复制到 `PanVariome 工具/中文 目录/bin` 后运行 PASS。

### 4.2 最终发行形态（`test_packaged_layout.py`）

把 HMMER exe 与 MAFFT 包按拟议 `tools/windows/{hmmer/bin, mafft}` 组装到全新目录 `D:/syri/_pvtest/PanVariome portable 中文/`，任务目录含中文+空格，**清空 PATH**（无 MSYS2 / Rtools / WSL / Conda，PATH 仅 `SystemRoot` + 包内 `usr/bin`），跑完整链路：

```
P1 MAFFT --auto      exit=0  4 序列对齐      PASS
P2 hmmbuild          exit=0  HMM 27,235 B   PASS
P3 hmmsearch --cpu 4 exit=0  3 命中行        PASS  (s3 = 36/56 部分结构域)
P4 hmmpress          exit=0  4 索引          PASS
PACKAGED_ALL_PASS = True
```

---

## 5. 许可证与再分发义务

### 5.1 HMMER 3.4 / Easel

| 组件 | 许可证 | 关键义务 |
|---|---|---|
| HMMER 3.4 | **BSD 3-Clause**（`hmmer-3.4/LICENSE` 原文确认） | 二进制分发必须**在文档/随附材料中复现版权声明、条件列表与免责声明**；不得用版权方名义背书 |
| Easel 库 | **BSD（2-Clause）**（`easel/LICENSE` 原文确认） | 同上，须单独附带其 LICENSE |
| 内嵌第三方代码 | `libdivsufsort-lite`（Yuta Mori）、Apple、FSF、IBM、X Consortium 等 | LICENSE 已列名，需保留声明 |
| **SIMD 专利技术** | LICENSE 明确：来自 Michael Farrar 遗产的「patent-pending SIMD technology」按**非独占许可**授权，使用者被 sublicensed **specifically for the use, modification, and redistribution of HMMER** | 需在发行说明中保留该声明；若未来作 HMMER 之外的用途需另行评估 |

> HMMER 是 BSD 而非 GPL，**不要求开源 PanVariome 自身代码**，也不要求提供 HMMER 源码，但建议提供源码获取地址。我们修改过的 44 行 LLP64 补丁属于 "with modification"，建议在发行包内附 `HMMER_PATCHES.md` + 补丁文件，说明改动原因。

### 5.2 MAFFT 7.526 Windows 包

| 组件 | 许可证 | 关键义务 |
|---|---|---|
| MAFFT 源码（`license.txt` 原文） | **BSD 风格自定义许可**（Copyright (c) 2006 Kazutaka Katoh；3 条：源码保留声明、二进制在文档复现声明、不得用作者名义背书） | 二进制分发必须随附版权+条件+免责声明 |
| 官方 Windows 页面声明 | 页面明确写 **"License is GPL. The sources are available here. A part of MSYS is included."** | 与源码 `license.txt` 的 BSD 表述**不一致**：应理解为「**整个 Windows 一体化包因捆绑 MSYS 组件而受 GPL 约束**」，MAFFT 本体按其 `license.txt` |
| 随附 MSYS 组件 | `msys-2.0.dll`（MSYS2 runtime，GPL）、`msys-gcc_s-seh-1.dll`（GCC runtime，GPL + Runtime Exception）、`msys-gmp-10.dll`（GMP，LGPL/GPL 双许可）、`msys-mpfr-4.dll`（MPFR，LGPL）、`msys-iconv-2.dll` / `msys-intl-8.dll`（libiconv/gettext，LGPL/GPL）、`msys-z.dll`（zlib）、`msys-readline6.dll`（readline，GPL）、`msys-pcre-1.dll`（PCRE，BSD）、`msys-ncursesw6.dll`（ncurses，MIT 风格）、`msys-magic-1.dll`（file/libmagic，BSD 风格） | **需逐项核对并随包附对应许可证文本、版权声明与源码获取方式**；GPL/LGPL 组件尤其要求提供源码或书面要约 |
| `with-extensions` 源码（`license66.txt`） | Vienna RNA / MXSCARNA / ProbConsRNA 各自不同许可（部分**限制商业产品**需联系作者） | 本次 Windows 一体化包**不支持 X-INS-i / Q-INS-i 结构比对**，未包含这些扩展；无需处理，但发行说明应注明该限制 |

**⚠ 最大合规风险**：官方 `mafft-7.526-win64-signed.zip` 内**没有任何 LICENSE / COPYING 文件**。若直接随 PanVariome 分发，会缺失 BSD 声明与 GPL/LGPL 源码提供义务。阶段 I 必须补齐 `tools/windows/mafft/LICENSES/`（含 MAFFT `license.txt` 全文、MSYS2 runtime 及各 DLL 的许可证与源码获取链接、版权声明）。

### 5.3 结论

许可上**可以合法随包分发**（BSD + GPL/LGPL 均允许二进制再分发），但**必须在发行包内补齐许可证文本、版权声明和源码获取方式**，并把 HMMER 的 44 行修改与 SIMD sublicense 声明写进发行说明。这件事必须在阶段 I 完成，不能只复制 exe。

---

## 6. 是否满足「最终用户免安装、免配置」

| 要求 | 结论 | 依据 |
|---|---|---|
| 只允许 Windows 原生可执行程序 | ✅ | HMMER 3 个核心 exe 为 PE32+；MAFFT 96 个 PE，0 个 ELF |
| 禁止 WSL / Ubuntu / `wsl.exe` | ✅ | 全链路在清空 PATH 的纯 Windows 环境跑通；未调用 `wsl.exe` |
| 禁止 Linux ELF | ✅ | MAFFT 包 ELF 计数 0；HMMER 为 MinGW 生成的 PE |
| 禁止 Conda | ✅ | 无 |
| 禁止要求用户装外部依赖 | ✅ | HMMER 零额外 DLL；MAFFT 自带全部 MSYS DLL |
| 禁止依赖用户 PATH | ✅ | T5 / C5 / P1–P4 均在清空 PATH 下通过 |
| 禁止自动回退 WSL/Linux | ✅ | 未实现任何回退分支；功能开发时也不得加入 |
| 依赖放在项目目录内、相对路径调用 | ✅（设计上） | 拟议 `tools/windows/{hmmer,mafft}`；已按该结构模拟验证通过 |
| 复制整个目录到另一台 Windows 电脑可运行 | ✅（本机不同路径模拟） | 复制到 `PanVariome portable 中文` 与 `PanVariome tools` 后全链路 PASS |

**总体判定：达成。** 但需注意两点边界：

1. 上述「另一台电脑」是**同一台物理机的不同目录模拟**，尚未在真正的干净 Windows Sandbox / 无 Rtools 的虚拟机上验证（阶段 H 要求补做）。
2. MAFFT 包约 70 MB、HMMER 三个 exe 约 3.2 MB，发行包体积会明显增加；且 MAFFT 首次运行约 5–7 秒（MSYS 初始化 + 杀软扫描），需在 UI 进度提示中体现。

---

## 7. 后续实施方案（阶段 D–I）与潜在风险

### 7.1 建议的发行目录

```
syri_suite/
├── tools/windows/
│   ├── hmmer/
│   │   ├── bin/{hmmbuild,hmmsearch,hmmpress,hmmstat,hmmfetch}.exe
│   │   ├── LICENSE, easel-LICENSE, HMMER_PATCHES.md, VERSION.txt
│   │   └── THIRD_PARTY.md   (SIMD sublicense / libdivsufsort 等)
│   └── mafft/
│       ├── <官方 mafft-win 完整内容，不裁剪>
│       └── LICENSES/        (MAFFT license.txt + 各 MSYS DLL 许可与源码链接)
├── config/external_tools.R  (可选：开发期覆盖路径；默认免配置)
└── R/external_tools.R       (统一探测/版本/调用/日志)
```

### 7.2 `R/external_tools.R` 职责（阶段 D）

自动识别项目根 → 相对路径定位 `tools/windows/` → 检查 OS/架构 → 检查 exe 与必要 DLL 存在 → 检查版本 → 统一 `system2()` 封装（记录命令行、耗时、退出码、stderr 日志）→ 正确处理中文/空格路径 → **不修改用户 PATH、不联网下载**。MAFFT 调用统一采用「任务目录作 cwd + 纯文件名」规避方案；TMPDIR 复用 `.og_tmp_root()` 选出的目录。

### 7.3 阶段 E–G 要点

- HMMER 作为 ① 页的独立模式，独立结果目录，**不写 `rv$gc/rv$og`**。
  > 2026-11-08 变更：产品决定允许 HMMER / 家族检索结果**显式载入** ② 页供 ③–⑧ 分析（`R/pg_bridge.R`）。
  > 隔离红线相应收窄为「不直接写数据状态、不生成 GeneCount」；本文档其余部分描述的是当时的约束。
- 模式 B 流程：参考 FASTA 校验（≥2 条）→ MAFFT 比对 → 转 Stockholm 或直接对齐 FASTA（已实测 `hmmbuild` 接受 MAFFT 的对齐 FASTA，无需额外转换）→ `hmmbuild` → `hmmsearch --domtblout`。
- HMM 长度从 `hmmstat` 或 HMM 文件 `LENG` 行取得，`HMM_Coverage = (HMM_End - HMM_Start + 1) / HMM_Length`；多 domain 保留独立记录并做区间合并去重。
- 覆盖度阈值可配置，不写死 50%；E-value 与 Domain E-value 分别筛选；保留原始 domtblout。
- 5 张图沿用 `PG_EXPORT_SIZE` / `pg_export_label()` / `pg_preview_h()` 的导出风格。

### 7.4 风险清单

| 风险 | 等级 | 缓解 |
|---|---|---|
| **许可证文本缺失**（官方 MAFFT 包无 LICENSE） | **高** | 阶段 I 补齐；未完成不得发布 |
| HMMER LLP64 补丁需长期维护 | 中 | 补丁脚本 + `HMMER_PATCHES.md` 纳入仓库；升级 HMMER 版本必须重新验证（新版可能已修或引入新 POSIX 依赖） |
| `hmmpgmd` / jackhmmer 迭代搜索 / `hmmscan` 对预索引库的依赖未验证 | 中 | 本次只验证 `hmmbuild/hmmsearch/hmmpress/hmmstat`；若业务需要 `hmmscan` 或 `jackhmmer`，需单独验证其 Windows 行为 |
| MAFFT 路径含空格缺陷 | 中 | 已验证规避方案，阶段 D 必须固化为统一调用封装，禁止各处拼路径 |
| MAFFT 无效输入静默成功 | 中 | 模块层校验 + 检查输出是否为空，双重判定 |
| 官方 MAFFT 脚本 stderr 印 WSL 提示文字 | 低 | 日志过滤，避免误判 |
| 中文路径下 R 读取 domtblout 注释行的编码 warning | 低 | 日志/注释行用 `useBytes=TRUE` 或按字节过滤；业务数据行是 ASCII，不受影响 |
| 杀软实时扫描拖慢 MAFFT（首次 5–7 秒） | 低 | 进度提示 + 允许关闭扫描的引导文案 |
| 未做真正干净虚拟机 / Sandbox 验证 | 中 | 阶段 H 补做；本报告为同机不同目录模拟 |
| 发行包体积 +70 MB | 低 | 评估是否裁剪未用的 easel miniapps 与 MAFFT 冗余工具（但裁剪前须重测依赖） |

---

## 8. 阶段 A/B/C 交付物清单

**项目内新增（仅文档，未改业务代码）**

- `docs/hmmer_windows_feasibility.md`（本文件）

**项目外验证资产（`D:/syri/_pvtest/`，不进入发行包）**

| 文件 | 作用 |
|---|---|
| `vendor/hmmer.tar.gz` | HMMER 3.4 官方源码（19 MB，gzip 校验通过） |
| `vendor/mafft-7.526-win64-signed.zip` | MAFFT 官方 Windows 包（27 MB，CRC 全通过） |
| `hmmer_compat/*` | Windows 兼容层（syslog / pv_win_compat.h / 占位头） |
| `patch_hmmer_llp64.py` | LLP64 指针截断补丁（44 行） |
| `build_hmmer2.sh`、`build_hmmer2.log` | 可复现编译脚本与日志 |
| `hmmer_build/hmmer-3.4/src/*.exe` | 编译产物（9 个业务 PE） |
| `test_hmmer_native.py` | HMMER 全链路 + 路径/干净环境测试 |
| `test_mafft_native.py` | MAFFT 官方包完整测试 |
| `test_mafft_workaround.py`、`_probe_paths.py`、`_probe_final.py` | 路径缺陷诊断与规避方案验证 |
| `test_hmmer_r_and_copy.R` | R `system2()` 调用 + 复制目录可移植性 |
| `test_packaged_layout.py` | 模拟最终发行包的端到端全链路 |
| `PanVariome portable 中文/` | 模拟发行目录（含 HMMER + MAFFT + 任务结果） |
| `wsl_*.sh` | **上一轮废弃的 WSL 脚本，保留但不使用，禁止进入发行包** |

---

## 9. 放行结论

> **阶段 A、B、C 全部通过。HMMER 3.4 已成功编译为免安装、免配置、零额外 DLL 的 Windows 原生 PE；MAFFT 官方 Windows 一体化包已验证可由 R / 批处理调用、可整体复制、不依赖 PATH/WSL/Conda。两者组合已在模拟最终发行目录、清空 PATH 的条件下跑通 MAFFT→hmmbuild→hmmsearch→hmmpress 全链路。**
>
> 建议**允许进入阶段 D（external_tools.R）**，但把「§5 许可证文本补齐」作为阶段 I 的**发布阻断项**，并把「阶段 H 干净虚拟机验证」作为上线前必做项。

**尚未完成 / 明确未完成**：阶段 D–I 全部（外部工具模块、业务功能、UI、可视化、完整 Windows 环境测试、发行包）；本轮按指令只做 A/B/C，未改正式 UI 与 OG 业务代码。

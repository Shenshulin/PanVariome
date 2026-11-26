# 阶段 D · 外部工具健康检查报告与版本/依赖清单

生成时间：2026-11-07 10:38:11
生成方式：`pv_check_external_tools(deep = TRUE)` + `pv_tools_layout()`，真实启动进程，非静态推断。

## 1. 健康检查（真实进程）

| tool | expected | detected | available | status | message | executable_path |
|---|---|---|---|---|---|---|
| platform | Windows/x64 | Windows/x64 | TRUE | OK | Windows x64 原生环境 |  |
| hmmer | 3.4 | 3.4 | TRUE | OK | PE 可启动，版本符合预期 | D:/syri/syri_suite/tools/windows/hmmer/bin/hmmbuild.exe |
| mafft | 7.526 | 7.526 | TRUE | OK | MSYS 脚本可启动，版本符合预期 | D:/syri/syri_suite/tools/windows/mafft/mafft.bat |

- OS = Windows；arch = x64；all_ok = TRUE
- 缺失文件数 = 0
- 工作根 = D:/syri/syri_suite/.pv_work；MSYS 真实探针 = TRUE
- 探测耗时 = 2.21 秒

### 工作根候选逐级判定
- `D:/syri/syri_suite/.pv_work` : native_writable=TRUE, msys_can_create=TRUE

## 2. 版本 / 依赖清单（项目相对路径）

- 项目根：`D:/syri/syri_suite`
- 工具目录：`D:/syri/syri_suite/tools/windows`

| 逻辑名 | 路径 | 存在 |
|---|---|---|
| hmmbuild | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmbuild.exe` | TRUE |
| hmmsearch | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmsearch.exe` | TRUE |
| hmmpress | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmpress.exe` | TRUE |
| hmmstat | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmstat.exe` | TRUE |
| hmmfetch | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmfetch.exe` | TRUE |
| hmmscan | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmscan.exe` | TRUE |
| hmmalign | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmalign.exe` | TRUE |
| hmmconvert | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmconvert.exe` | TRUE |
| hmmemit | `D:/syri/syri_suite/tools/windows/hmmer/bin/hmmemit.exe` | TRUE |
| mafft | `D:/syri/syri_suite/tools/windows/mafft/mafft.bat` | TRUE |
| mafft_bash | `D:/syri/syri_suite/tools/windows/mafft/usr/bin/bash.exe` | TRUE |
| mafft_root | `D:/syri/syri_suite/tools/windows/mafft` | TRUE |
| mafft_lib | `D:/syri/syri_suite/tools/windows/mafft/usr/lib/mafft` | TRUE |
| mafft_wrapper | `D:/syri/syri_suite/tools/windows/mafft/usr/bin/pv_mafft` | TRUE |

MAFFT 必需 MSYS DLL（11 个）：
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-2.0.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-gcc_s-seh-1.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-gmp-10.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-mpfr-4.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-iconv-2.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-intl-8.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-z.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-readline6.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-pcre-1.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-ncursesw6.dll` — 存在
- `D:/syri/syri_suite/tools/windows/mafft/usr/bin/msys-magic-1.dll` — 存在

## 3. 二进制完整性
- `tools/windows/SHA256SUMS.txt`：138 条 SHA256 + size 记录
- HMMER PE：9 个；hmmalign.exe (1071.5 KB), hmmbuild.exe (1196.6 KB), hmmconvert.exe (659.5 KB), hmmemit.exe (1072.0 KB), hmmfetch.exe (662.6 KB), hmmpress.exe (671.9 KB), hmmscan.exe (1230.0 KB), hmmsearch.exe (1232.0 KB), hmmstat.exe (654.2 KB)
- `tools/windows/` 全目录 Linux ELF 数 = 0（必须为 0）

## 4. 结论

**全部通过**：OS/架构、文件、DLL、真实进程启动、版本、工作根 MSYS 可写性均符合预期。

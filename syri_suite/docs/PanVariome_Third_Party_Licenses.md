# PanVariome 第三方软件与许可证清单（阶段 I）

生成日期：2026-11-07
审查范围：`tools/windows/`（HMMER 与 MAFFT）、`bin/`（DIAMOND）、以及 PanVariome 自身对
这些程序的调用方式。
审查依据：**实际二进制 + 实际源码/补丁 + 上游许可证原文**，不依据网页上的一句概括。

> 结论先说：
> **技术验收可以通过；许可证审查尚未全部闭合。**
> 未闭合项见第 6 节「发布阻断项」，共 3 条，均不影响代码正确性，但影响「正式发布」判定。

---

## 1. 总清单

| 组件 | 版本 | 许可证 | 修改情况 | 再分发要求 | 当前结论 |
|---|---|---|---|---|---|
| HMMER（hmmbuild / hmmsearch / hmmpress / hmmstat / hmmfetch / hmmscan / hmmalign / hmmconvert / hmmemit） | 3.4 (Aug 2023) | BSD-3-Clause | **有修改**：LLP64 指针截断修正 24 行；构建期剔除 hmmpgmd daemon；`esl_ssi.c` 文本模式改二进制模式。补丁与一键重建脚本随仓库保留 | 复现版权声明、条件与免责声明；不得用版权方名义背书；**不要求开源 PanVariome**。SIMD 专利 sublicense 声明必须保留 | ✅ **可再分发**（义务已履行） |
| Easel（HMMER 内嵌库） | 随 HMMER 3.4 | BSD-2-Clause | 未单独修改（随 HMMER 源码） | 同上（BSD-2 更宽松） | ✅ 可再分发 |
| MAFFT | v7.526 (2024/Apr/26) | BSD 风格自定义许可（Copyright (c) 2006 Kazutaka Katoh） | **未修改任何官方文件**；新增 `usr/bin/pv_mafft` 入口脚本 | 保留版权声明与三条条件；不得用作者名义背书 | ✅ 可再分发（`LICENSES/MAFFT-LICENSE.txt` 已补） |
| MSYS 运行库 ×11（msys-2.0 / gcc_s-seh / gmp-10 / mpfr-4 / iconv-2 / intl-8 / z / readline6 / ncursesw6 / pcre-1 / magic-1） | 见 §3 逐项表 | GPL-3.0 / LGPL-3.0 / LGPL-2.1 / Zlib / X11 / BSD-2 / BSD-3（逐项不同） | 未修改，官方 ZIP 原样 | GPL/LGPL 需许可证全文 + 源码获取方式；BSD/MIT/Zlib 需复现版权声明 | ⚠️ **文本与来源已补齐，法务确认待做** |
| DIAMOND | 2.2.8 | **GPL-3.0** | 未修改 | 许可证全文 + 源码获取方式 | ⚠️ **许可证可确认；但获取记录缺失**（无下载脚本/无上游哈希比对） |
| R 运行时（R 4.6.x） | 4.6.x | GPL-2 / GPL-3 | 未修改 | **不随包分发**，要求用户自行安装 | ✅ 不产生分发义务 |
| R 包（shiny / bslib / DT / ggplot2 / jsonlite / data.table / readr / dplyr 等） | 见 `README.md` 依赖表 | 各自 MIT / GPL-2 / GPL-3 / Apache-2.0 等 | 未修改 | **不随包分发**（用户环境安装） | ✅ 不产生分发义务 |
| `bin/diamond.exe` 的 Windows 运行时 | — | 静态链接，仅依赖系统 UCRT | — | 无需分发额外 DLL | ✅ |

---

## 2. HMMER 3.4：逐项核实

### 2.1 来源与可复现性

| 项 | 值 |
|---|---|
| 官方源码 | <http://eddylab.org/software/hmmer/hmmer.tar.gz> |
| tarball SHA256 | `ca70d94fd0cf271bd7063423aabb116d42de533117343a9b27a65c17ff06fbf3`（19669667 字节） |
| 本地留存 | `build/hmmer/source/hmmer.tar.gz` |
| 补丁 | `build/hmmer/patches/01_llp64_uintptr.patch`（SHA256 `32c749…5231`）、`03_ssi_binary_mode.patch`（SHA256 `f0cc52…628a`） |
| 构建脚本 | `build/hmmer/build_windows.sh`（一条命令从官方 tarball 重建） |
| 构建日志 | `build/hmmer/BUILD_REPRODUCED_20261107.log` |
| 修改明细 | `tools/windows/hmmer/HMMER_PATCHES.md` |
| 逐文件修改前后哈希 | `build/hmmer/SOURCE_HASHES.txt` |

### 2.2 修改内容（BSD 允许 "with modification"）

1. `01_llp64_uintptr.patch`：Windows LLP64 下 `unsigned long` 是 32 位，原代码用它承载
   指针导致截断。24 行改为 `uintptr_t`，跨 4 个官方文件。
2. `02_drop_daemon_targets.py`：从 configure 生成的 Makefile 里删掉 `hmmpgmd` 守护进程
   目标（依赖 POSIX socket/signal，MinGW 不支持）。**不改变任何被分发的可执行文件行为**。
3. `03_ssi_binary_mode.patch`：`easel/esl_ssi.c` 的 `fopen(ssifile, "w")` → `"wb"`。
   Windows 文本模式会把二进制 SSI 索引里的 0x0A 改写成 CRLF，导致 `hmmstat` /
   `hmmsearch` / `hmmfetch` 拒绝已 press 的 HMM。

> BSD-3 只要求保留版权与免责声明，不要求公开修改。我们**主动**提供了补丁与重建脚本，
> 属于超出义务的透明度。

### 2.3 许可证义务履行

- 全文：`tools/windows/hmmer/LICENSE/LICENSE`（BSD-3-Clause，Copyright © 2023 HHMI）
- Easel：`tools/windows/hmmer/LICENSE/EASEL-LICENSE`（BSD-2-Clause）
- 第三方内嵌代码（libdivsufsort-lite、Apple、FSF、IBM、X Consortium）声明：已随
  `LICENSE` 原文保留，未删改。
- SIMD 专利 sublicense 声明：`tools/windows/hmmer/LICENSE/THIRD_PARTY.md` 已复现，
  并在发行说明中保留。

### 2.4 DLL 依赖（决定「免安装」成立与否）

`objdump -p` 实测：`hmmbuild.exe` / `hmmsearch.exe` / `hmmpress.exe` 的导入表只有
`KERNEL32.dll` + 12 个 `api-ms-win-crt-*.dll`（均为 Windows 10/11 自带 UCRT）。
**0 个** `msys-2.0.dll` / `libgcc_s` / `libwinpthread` / `zlib1`。
详见 `tools/windows/hmmer/DLL_DEPENDENCIES.md`。

因此 HMMER 部分不传导 GCC/MSYS2 的许可证义务。

---

## 3. MAFFT 7.526 与随附 MSYS 组件

### 3.1 MAFFT 本体

| 项 | 值 |
|---|---|
| 官方包 | `mafft-7.526-win64-signed.zip` |
| SHA256 | `7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7` |
| 本地留存 | `build/mafft/original/`（未裁剪） |
| 许可证 | BSD 风格自定义许可，Copyright (c) 2006 Kazutaka Katoh |
| 全文 | `tools/windows/mafft/LICENSES/MAFFT-LICENSE.txt` |
| 修改 | **未修改官方任何文件**；新增 `usr/bin/pv_mafft`（见 `LICENSES/NOTICE.md`） |

> 官方下载页写的是 "License is GPL. The sources are available here. A part of MSYS is
> included."。这句话**不是**说 MAFFT 本体变成 GPL，而是说**整个 Windows 一体化包**
> 因捆绑 MSYS 组件而需要履行 GPL 义务。两者并不矛盾：MAFFT 源码按其 `license.txt`
> （BSD 风格），随附 MSYS 组件按各自 GPL/LGPL/BSD 条款。本清单按这个理解逐项处理。

### 3.2 11 个 MSYS 组件（逐项）

| # | 文件 | 版本（证据） | 许可证 | 义务 | 状态 |
|---|---|---|---|---|---|
| 1 | msys-2.0.dll | 2.6.0（PE VersionInfo） | GPL-3.0-or-later | 全文 + 源码要约 | ✅ 文本已补 / ⚠️ 要约需法务确认 |
| 2 | msys-gcc_s-seh-1.dll | GCC 5.3.0（内嵌 `GCC: (GNU) 5.3.0`） | GPL-3.0 WITH GCC Runtime Exception | 全文 + 例外条款 | ✅ 已补 |
| 3 | msys-gmp-10.dll | 6.1.0（内嵌串） | LGPL-3.0+ 或 GPL-2.0+（双许可） | 全文 + 可替换 | ✅ 按 LGPL-3.0 履行 |
| 4 | msys-mpfr-4.dll | 3.1.x（**推定**，无内嵌版本串） | LGPL-3.0+ | 全文 + 可替换 | ⚠️ 版本待确认 |
| 5 | msys-iconv-2.dll | 1.14（PE VersionInfo） | LGPL-2.1+ | 全文 + 可替换 | ✅ |
| 6 | msys-intl-8.dll | 0.19.7（PE VersionInfo） | LGPL-2.1+ | 全文 + 可替换 | ✅ |
| 7 | msys-z.dll | 1.2.8（内嵌 copyright 串） | Zlib | 复现声明 | ✅ |
| 8 | msys-readline6.dll | 6.x（**推定** 6.3） | GPL-3.0+ | 全文 + 源码要约 | ⚠️ 版本待确认 |
| 9 | msys-ncursesw6.dll | 6.0.20161001（内嵌串） | X11/MIT | 复现声明 | ✅ |
| 10 | msys-pcre-1.dll | 8.38 2015-11-23（内嵌串） | BSD-3-Clause | 复现声明 | ✅ |
| 11 | msys-magic-1.dll | 5.28（内嵌串） | BSD-2-Clause | 复现声明 | ✅ |

逐项的上游地址、源码包名、版权行与许可证全文见
`tools/windows/mafft/LICENSES/MSYS-COMPONENTS.md`（含附录 A–D 的 BSD/MIT/Zlib 原文）。

### 3.3 为什么不会「传染」PanVariome

- `msys-2.0.dll` 只被 MAFFT 随包的 `bash.exe` / `awk.exe` 等辅助程序加载；
- PanVariome 是 R/Shiny 进程，**从不链接也不加载**这些 DLL；
- 两者在同一目录里各自独立运行，属于「聚合分发（mere aggregation）」，
  不构成衍生作品，因此 PanVariome 自身代码不必按 GPL 开源。

---

## 4. DIAMOND 2.2.8

| 项 | 值 |
|---|---|
| 文件 | `bin/diamond.exe`（8504832 字节） |
| 版本 | 2.2.8（实测 `diamond.exe version`） |
| SHA256 | `c8bd6efa915af1a09b13c7de53aec6b75e96196da6df0509646d8f83e9605eb1` |
| 许可证 | GPL-3.0（上游 LICENSE 为 GPL-3.0 全文） |
| 修改 | 未修改 |
| 用法 | 仅 ① 页「全对全同源群」本地引擎；HMMER 流程不使用 |
| 义务 | 全文 + 源码获取方式；不得附加限制 |
| 全文 | 复用 `tools/windows/mafft/LICENSES/GPL-3.0.txt` |

**追溯缺口**：仓库里没有这个 exe 的获取记录（无下载脚本、无与上游 release 的哈希比对）。
见 `bin/DEPENDENCIES.md` 与第 6 节。

---

## 5. 不随包分发、因此不产生义务的部分

| 组件 | 说明 |
|---|---|
| R 4.6.x | 用户自行安装（README 有安装步骤）。R 本体 GPL-2/GPL-3，我们不分发其二进制 |
| CRAN 包 | 用户环境安装；`README.md` 列出最小依赖集 |
| Rtools45 / MinGW-w64 | **仅构建机使用**，不随包分发；HMMER 为静态链接，产物不含 GCC DLL |
| MSYS2 / Cygwin / WSL / Conda | 完全不需要，也未随包分发 |

---

## 6. 发布阻断项（未闭合）

| # | 事项 | 影响 | 建议动作 | 阻断级别 |
|---|---|---|---|---|
| L1 | **GPL-3.0「书面要约」是否满足 §6 的解释需法务确认**（msys-2.0、readline、DIAMOND） | 若法务认为必须随包附源码镜像，则当前「上游链接 + 书面要约」不足 | 由法务确认；若需，改为随包附带 `msys2-runtime` 与 DIAMOND 源码 tarball（约 +40 MB） | 🔴 阻断「正式发布」 |
| L2 | `msys-mpfr-4.dll` / `msys-readline6.dll` 精确版本无法从二进制确认 | 版本无法逐项对齐源码包 | 从官方 ZIP 的构建时间（2016-12）反查 MSYS2 包快照，或直接向 MAFFT 作者确认 | 🟡 阻断「所有依赖可追溯」 |
| L3 | `bin/diamond.exe` 无获取记录 | 无法证明该二进制就是上游 v2.2.8 官方构建 | 在联网构建机重取官方 release，记录 ZIP/exe SHA256；不一致则替换并重跑 `tests/test_og_local.R` | 🟡 阻断「所有依赖可追溯」 |

> 按任务书要求，这 3 项**不擅自绕过**（不删依赖、不改口称功能完整），
> 一律记录在案并进入发布检查清单。

---

## 7. 结论

- **HMMER**：BSD-3 + Easel BSD-2，修改合规，义务已履行 → 可再分发。
- **MAFFT**：本体 BSD 风格许可，官方文件零修改 → 可再分发。
- **MSYS 11 个 DLL**：许可证文本、版权声明、源码来源已逐项补齐 → **文本层面合规**，
  但 GPL 源码要约形式待法务确认（L1），两个版本号待定（L2）。
- **DIAMOND**：GPL-3 可确认，但获取记录缺失（L3）。
- 综上：**技术验收通过；许可证审查未闭合，暂不具备「正式发布」条件。**

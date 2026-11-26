# bin/diamond.exe —— 来源、许可证与核对方式

| 项 | 值 |
|---|---|
| 程序 | DIAMOND（Double Index AlignMENT） |
| 版本 | 2.2.8（`diamond.exe version` 实测输出） |
| 文件 | `bin/diamond.exe`，8504832 字节 |
| SHA256 | `c8bd6efa915af1a09b13c7de53aec6b75e96196da6df0509646d8f83e9605eb1` |
| 平台 | Windows x64 原生 PE（非 WSL / 非 Linux） |
| 许可证 | **GPL-3.0**（上游仓库 <https://github.com/bbuchfink/diamond> 的 LICENSE 即 GPL-3.0 全文） |
| 上游发布 | <https://github.com/bbuchfink/diamond/releases> |
| 用途 | ① 同源推断页「全对全同源群」模式的本地引擎（`R/og_local.R`） |
| 是否被 HMMER 流程使用 | **否**。HMMER 模式只用 tools/windows/hmmer 与 tools/windows/mafft |

## 义务

GPL-3.0 二进制再分发要求：

1. 随包提供 GPL-3.0 全文 —— 见 `tools/windows/mafft/LICENSES/GPL-3.0.txt`；
2. 提供对应源码的获取方式 —— 上游仓库 <https://github.com/bbuchfink/diamond>（tag `v2.2.8`）；
3. 不得附加额外限制。

PanVariome 未修改 DIAMOND，也未把它静态链接进自身代码；两者是**聚合分发**，
PanVariome 自身代码不因此受 GPL 约束。

## 已知的追溯缺口（阶段 I 记录，需在正式发布前补齐）

- 本仓库**没有留下这个 `diamond.exe` 的获取记录**（没有下载脚本、没有与上游
  release 比对的哈希）。当前只有本机实测的版本号与上表 SHA256。
- 建议的补齐动作（已写入 `docs/PanVariome_Release_Checklist.md`）：
  在可联网的构建机上从官方 release 重新获取 `diamond-windows-x86_64.zip`
  （v2.2.8），记录 ZIP 与解压后 exe 的 SHA256，若与上表一致则无需替换；
  不一致则替换并重跑 `tests/test_og_local.R` 回归。

> 这不是「功能不可用」问题，而是「所有外部依赖可追溯」这一发布条件的缺口。

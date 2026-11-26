# PanVariome 发布前检查清单

版本：0.9.x（含 HMMER 基因家族鉴定）
编制日期：2026-11-08

> 本清单区分两类结论：
> **技术验收通过** = 功能、回归、端到端、可移植性测试全部通过。
> **许可证审查通过** = 第三方组件许可证义务已逐项确认并履行。
> 两者都通过才能标「正式发布就绪」。

---

## A. 代码与功能（技术面）

| # | 检查项 | 判定方法 | 状态 |
|---|--------|----------|------|
| A1 | 三种同源推断模式都在，原两种行为未变 | `tests/test_stageG_acceptance.R` G1 + G2 | 通过 |
| A2 | HMMER 结果不写 GeneCount、不直接写 `rv$gc/rv$og`；进下游只能经 ② 页显式载入（`pg_bridge_hmmer`，带 source 标记） | G12 + `test_pg_bridge.R` | 通过 |
| A3 | OG 算法 / OG 矩阵 / strict-family-forward_only 未被改动 | `git diff` + G2 回归 5 个测试文件 | 通过 |
| A4 | 全部外部程序经 `R/external_tools.R` 统一调用 | 静态扫描 R/ 无 `system2(` 直调工具 | 通过 |
| A5 | 不依赖用户 PATH（PATH 缩到 System32 仍可用） | `tests/test_stageH_portable.R` H2 | 通过 |
| A6 | 取消是进程级，取消后无残留进程 | G7 + 阶段 D 取消用例 | 通过 |
| A7 | 无命中显示为「已完成 / 空结果」，不是失败 | G7 | 通过 |
| A8 | 多会话隔离（同名文件不串味） | G11 | 通过 |
| A9 | 中文目录 + 空格路径真实可跑 | G13 + H3/H4 | 通过 |
| A10 | 上传校验（格式/空/损坏/重复）九类齐备 | G14 | 通过 |
| A11 | ① 家族检索改「正向全命中 + 反向唯一最佳 + 多对多」后结果可追溯 | `test_og_family.R` 118 条 + 真实 DIAMOND 端到端；`METHODS.txt` 明确列可重叠 | 通过 |

## B. 测试与回归

| # | 检查项 | 判定方法 | 状态 |
|---|--------|----------|------|
| B1 | 全量测试执行完毕、记录原始日志 | `tests/` 全量 + `docs/stage*_artifacts/` | **1104 通过 / 0 失败 / 2 跳过**（17 文件；`test_pg_bridge.R` 49 条 + `test_og_family.R` 17 条 + `test_query.R` 17 条） |
| B2 | 无 FAIL 被改成 SKIP、无断言被放宽、无测试被删 | `git diff tests/` 逐条复核 | 通过 |
| B3 | 新增测试用项目原生框架（未引入 testthat 依赖） | 发行依赖清单里无 testthat | 通过 |
| B4 | 真实外部程序（非 mock）参与所有验收用例 | 每个用例都核对 `tool_log.jsonl` 与真实产物 | 通过 |

## C. 可移植性与干净环境

| # | 检查项 | 判定方法 | 状态 |
|---|--------|----------|------|
| C1 | 独立测试副本（不在正式目录做破坏性测试） | `D:\syri\_pvtest\H_clean\...` | 通过 |
| C2 | 整包复制到另一目录后仍可运行 | G13 + H1 | 通过 |
| C3 | 工具路径全部为项目相对路径 | H2 越界检查 + H5 静态扫描 | 通过 |
| C4 | 不调用系统 HMMER / MAFFT / WSL / Ubuntu | H6 | 通过 |
| C5 | `tools/` 下无 Linux ELF | H7（139 文件，ELF = 0） | 通过 |
| C6 | 每个 exe 的 DLL 依赖清单在案 | H8（objdump 逐 exe） | 通过 |
| C7 | **干净 Windows x64 VM/Sandbox 上真实跑通** | `scripts/verify_clean_windows.ps1` | **未完成（阻断项 H10）** |
| C8 | MSYS 临时目录被拒时明确报错、不静默失败 | H9 + 本机已验证 `MSYS_TMP_BLOCKED` | 通过 |

## D. 许可证（法律面）

| # | 检查项 | 判定方法 | 状态 |
|---|--------|----------|------|
| D1 | HMMER 源码与补丁的许可证义务已确认 | `docs/PanVariome_Third_Party_Licenses.md` §2 | 通过 |
| D2 | MAFFT 主程序与随附脚本已确认 | 同上 §3 | 通过 |
| D3 | MAFFT 随附 11 个 MSYS DLL 逐个确认（不靠官方一句话推断） | 同上 §3.2 逐项表 | 通过 |
| D4 | 其他随包 DLL / 可执行 / 运行库已确认 | 同上 §4 | 通过 |
| D5 | 源码提供、版权声明、许可证文本、修改说明、再分发条件齐备 | `tools/windows/mafft/LICENSES/` 6 个文件 | 通过 |
| D6 | 第三方依赖许可证清单表已建立 | 同上 §1 总表 | 通过 |
| D7 | **GPL 书面要约（written offer）经法务确认** | 待法务 | **未完成（阻断项 L1）** |
| D8 | **mpfr / readline 精确版本待定** | 待取证 | **未完成（阻断项 L2）** |
| D9 | **diamond.exe 获取记录缺失** | 待补 | **未完成（阻断项 L3）** |

## E. 交付物

| # | 文件 | 位置 | 状态 |
|---|------|------|------|
| E1 | 最终报告 | `docs/PanVariome_HMMER_Final_Report.md` | 已生成 |
| E2 | 用户使用说明 | `docs/PanVariome_HMMER_User_Guide.md` | 已生成 |
| E3 | 故障排查 | `docs/PanVariome_HMMER_Troubleshooting.md` | 已生成 |
| E4 | 第三方许可证清单 | `docs/PanVariome_Third_Party_Licenses.md` | 已生成 |
| E5 | 发布前检查清单（本文件） | `docs/PanVariome_Release_Checklist.md` | 已生成 |
| E6 | 测试总结 | `docs/PanVariome_Test_Summary.md` | 已生成 |
| E7 | 阶段 F–J 独立报告 | `docs/stageF_*` ~ `docs/stageJ_*` | 已生成 |
| E8 | 原始测试日志 | `docs/stageG_artifacts/`、`stageH_artifacts/` 等 | 已归档 |
| E9 | HMMER/MAFFT 构建脚本与源码补丁 | `_pvtest/build_hmmer*.sh`、补丁记录 | 见 Final Report §7 |

## F. 发布包结构

| # | 检查项 | 判定方法 | 状态 |
|---|--------|----------|------|
| F1 | 发布目录可一键生成 | `Rscript scripts/build_release_dir.R` | 通过（255 文件 / 99.9 MB） |
| F2 | 单文件不超 350 MB 红线 | 构建脚本内置体检 | 通过 |
| F3 | `config/orthofinder.json`（含真实 token）**不**进包 | 黑名单 | 通过（只有 `.example`） |
| F4 | `.pv_work` / `.og_work` / `*.db` / `*.log` / `build` / `dist` 不进包 | 黑名单 | 通过 |
| F5 | `SHA256SUMS.txt` 覆盖包内每个文件 | 构建脚本生成 | 通过（254/255 条，唯余清单自身；`sha256sum -c` 254 OK / 0 失败） |
| F6 | 干净机器验收脚本随包 | `scripts/verify_clean_windows.ps1` | 通过（纯 ASCII，PS 5.1 语法解析通过） |
| F7 | 发布目录自检（工具健康） | 从发布目录跑 `pv_check_external_tools(deep=TRUE)` | 通过（`all_ok=TRUE`，HMMER 3.4 / MAFFT 7.526） |

---

## G. 发布判定

### 当前状态

```
技术验收：通过（1104 项断言 / 0 失败；唯一未完成项是干净 Windows 虚拟机实测）
许可证审查：未闭合（3 项阻断）
```

### 结论

**技术验收通过，暂不具备正式发布条件。**

必须同时满足以下 4 条才能改标「正式发布就绪」：

1. 在干净 Windows 10/11 x64 VM 或 Windows Sandbox 上，按 `scripts/verify_clean_windows.ps1` 跑出 `STATUS: PASS`，并附截图与完整输出日志。
2. 阻断项 L1（GPL 书面要约）经法务书面确认。
3. 阻断项 L2（mpfr / readline 版本）补齐证据。
4. 阻断项 L3（diamond.exe 获取记录）补齐。

### 允许的有限发布形态

在上述 4 条未完成前，**可以作为内部/合作方试用版发布**，但必须：

- 版本号标注 `0.9.x-beta`，不标 `1.0`；
- 随包附本清单，并明确写出「技术验收通过 / 许可证审查未闭合」；
- 不对外做无保留的分发承诺；
- 保留 `tools/windows/mafft/LICENSES/NOTICE.md` 里的书面要约渠道。

---

## H. 每次发版都要重跑的命令

```bat
rem 0) 一次性把环境准备好（不设会误判成回归失败）
set LOCALAPPDATA=%USERPROFILE%\AppData\Local
set TMP=D:\pv_tmp
set TEMP=D:\pv_tmp
set TMPDIR=D:\pv_tmp

rem 1) 全量回归（一键，含阶段 G/H，约 7 分钟；生成 test_matrix.md）
Rscript scripts\run_all_tests.R

rem 2) 单独跑阶段 G（约 3 分钟）
Rscript tests\test_stageG_acceptance.R

rem 3) 单独跑阶段 H（约 1 分钟）
Rscript tests\test_stageH_portable.R

rem 4) 生成发布目录 + 全目录 SHA256
Rscript scripts\build_release_dir.R

rem 5) 干净机器验收（在 VM 里跑）
powershell -ExecutionPolicy Bypass -File scripts\verify_clean_windows.ps1
```

> 注意：直接调 `Rscript` 时若 shell 里没有 `LOCALAPPDATA`，R 的用户库会找不到，
> 表现为「缺少 shiny/bslib/DT」。此时先 `set LOCALAPPDATA=%USERPROFILE%\AppData\Local`。

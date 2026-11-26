# 阶段 G 交付报告 · HMMER 功能与交互验收

日期：2026-11-07
测试脚本：`tests/test_stageG_acceptance.R`
原始日志：`docs/stageG_artifacts/stageG_final_126_0_0.log`（md5 `12ad59f6db2cf1a428bbe022cc0b81c6`）

---

## 1. 结论

```
通过 126 / 失败 0 / 跳过 0      退出码 0
```

任务书阶段 G 要求的 14 项全部有对应的真实执行用例，**没有 SKIP，没有 mock 外部程序**。所有涉及 HMMER / MAFFT 的用例都真实拉起 `tools/windows/` 下的可执行文件，并用 `tool_log.jsonl`、原始 `.domtblout`、结果目录里的实际文件做交叉核对。

---

## 2. 用例分布

| 小节 | 覆盖要求 | PASS | FAIL |
|------|----------|------|------|
| G1 三种同源推断模式切换 | ① | 16 | 0 |
| G2 原有两种模式的功能回归 | ② | 6 | 0 |
| G3 HMMER 模式 A（已有 HMM，2 模型 × 2 物种） | ③ | 7 | 0 |
| G4 HMMER 模式 B（参考蛋白 → MAFFT → hmmbuild → hmmsearch） | ④ | 6 | 0 |
| G5 多 HMM 模型 × 多物种（2 模型 × 3 蛋白组） | ⑤ | 6 | 0 |
| G6 参数确实传到了 hmmsearch 命令行 | ⑥ | 10 | 0 |
| G7 正常命中 / 无命中 / 工具失败 三态严格区分 | ⑦ | 10 | 0 |
| G8 结果表格的筛选 / 排序 / 分页（真实 DT 输出） | ⑧ | 11 | 0 |
| G9 CSV 与完整 ZIP 导出（与结果目录逐字节比对） | ⑨ | 14 | 0 |
| G10 自定义 HMM 中间文件导出 | ⑩ | 8 | 0 |
| G11 多用户会话任务隔离（并发两个任务） | ⑪ | 8 | 0 |
| G12 HMMER 结果与 OG 工作流完全隔离 | ⑫ | 6 | 0 |
| G13 中文路径与空格路径 | ⑬ | 7 | 0 |
| G14 上传文件格式 / 空文件 / 损坏文件 / 重复 | ⑭ | 11 | 0 |
| **合计** | | **126** | **0** |

---

## 3. 关键证据摘要

### G1 模式切换（16 项）

- `og_mode` 仍是三选一，默认仍是「全对全同源群」。
- 切到 HMMER 再切回 OG：OG 的输入没有被清空（「切回 HMMER：物种名输入行仍在」「上次的输入检查结果仍在」「切回子模式 A 后 HMM 模型文件仍在」）。
- HMMER 模式下点 OG 的「开始」**不触发** OG 计算；整个过程 `rv$gc` / `rv$og` 始终为 `NULL`。
- `.og_work` 目录 mtime 在切换前后完全一致（`1793980737.48255 -> 1793980737.48255`），证明没有隐式写 OG 工作目录。

### G2 原模块回归（6 项）

真实 `source()` 5 个 OG 测试脚本并解析汇总：

| 脚本 | 结果 |
|------|------|
| `test_og_validate.R` | 67 通过 / 0 失败 |
| `test_og_adapter.R` | 78 通过 / 0 失败 |
| `test_og_task.R` | 36 通过 / 0 失败 |
| `test_og_family.R` | 101 通过 / 0 失败 |
| `test_og_local.R` | 63 通过 / 0 失败 / 1 跳过 |

另有静态断言：`strict` / `family` / `forward_only` 三个模式串仍然保留在 OG 页面代码里。

### G3 / G4 / G5 真实运行

| 用例 | 规模 | 结果 |
|------|------|------|
| G3 模式 A | 2 个 HMM × 2 个物种 | `done`，8.5–9.1 s，7 条序列级命中 / 10 条 domain，两个物种两个模型都在结果里，9 个必需文件齐全 |
| G4 模式 B | 5 条参考序列 → 85 列比对 | `done`，5 条命中，产出 `models/family.hmm`、`raw_hmmer/reference.aln.faa`、`raw_hmmer/reference.sto`，8 步进度全部有记录 |
| G5 多模型多物种 | 2 模型 × 3 蛋白组 | 全部 `done`，某一「模型 × 物种」零命中时整体仍成功（见下方缺陷 D2） |

### G6 参数落到命令行（10 项）

从 `work/tool_log.jsonl` 里取实际命令行原文：

```
--tblout s01_SpA.tblout --domtblout s01_SpA.domtblout --notextw -E 10 --domE 10 --cpu 2 model_01.hmm proteome_SpA.faa
```

`task.json` 记录 `cpu = 2`，命令里也确实出现 `--cpu 2`、`-E 10`、`--domE 10`。

Bit Score 参数的语义也做了实测：把最低 Bit Score 设成 5000（远超实际得分）后，任务**不报错**、正常 `done`，`high_confidence` 归零（0），而全部 4 条命中**仍然保留为 `low_confidence`**（low=4 / all=4）——即该参数只降级、不丢行。

### G7 三态区分（10 项）

| 场景 | 期望 | 实测 |
|------|------|------|
| 正常命中 | `done` + 有行 | `done` |
| 无命中 | `done` + 计数全 0 + 9 个文件齐全 | `done`，计数全 0，文件齐 |
| 损坏 HMM | `failed` + 无 `all_hits.csv` | `failed`，错误 `[TOOL_FAILED] hmmstat NONZERO_EXIT：退出码 1`，**没有**产出 `all_hits.csv` |

任务书明确要求的「无命中必须显示为正常完成的空结果，不能显示为分析失败」——已由第 2 行用例直接验证。

### G8 / G9 表格与导出

- 真实 DT 输出：`filter = "top"`、`pageLength = 15`、`search.regex = TRUE`、`filterHTML` 存在、默认排序 `desc` 可设；列类型（数值列可排序）从「当前表格视图 CSV」核对。
- 所有分文件下载内容与结果目录里的同名文件**逐字节 identical**（`readBin` 比较）。
- ZIP：只有一个顶层目录（任务号），含 9 个必需文件与 `raw_hmmer/*.domtblout`，ZIP 内 `all_hits.csv` 与结果目录版本逐字节一致。
- 模式 B 专项：ZIP 里同时含 MAFFT 比对、Stockholm、构建的 HMM 与搜索结果。

### G10 中间文件导出（8 项）

| 文件 | 大小 | 断言 |
|------|------|------|
| `reference.aln.faa` | 490 B | FASTA，≥ 2 条序列 |
| `reference.sto` | 694 B | 含 `STOCKHOLM` 与 `//` 结束标记 |
| `family.hmm` | 40 820 B | 首行 `HMMER3/f` |

并验证模式 A 的结果目录里**没有**这些模式 B 专有文件（不串味）。

### G11 多会话隔离（8 项）

两个并发会话提交同名上传文件（都叫 `proteome_A.faa`）：

- 两个任务的计算目录不同；
- 会话 A 的结果目录只含 `SessionA`，会话 B 只含 `SessionB`；
- 同名文件没有让物种串味。

### G12 与 OG 隔离（6 项）

- 结果目录里没有任何 `GeneCount` / `Orthogroups` 文件；
- 结果目录不在 `.og_work` 下；
- `hmmer_module.R` 里没有任何 `rv$` 写入；
- `og_module.R` 调用 `hmmer_server()` 时不传 `rv`；
- `hmmer_server` 保留 `rv` 形参但全程不读不写；
- 结果区没有「一键送入 ②–⑧」的按钮。

### G13 中文 + 空格路径（7 项）

整包复制到 `D:/syri/_pvtest/中文 路径/PanVariome 副本`，在该路径下真实跑模式 B：

```
root       = D:/syri/_pvtest/中文 路径/PanVariome 副本
hmmsearch  = D:/syri/_pvtest/中文 路径/PanVariome 副本/tools/windows/hmmer/bin/hmmsearch.exe
state      = done
results_dir= D:/syri/_pvtest/中文 路径/PanVariome 副本/.pv_work/hm_pv_.../results
hits       = 2      species = 甲物种,乙物种      files = 19
```

中文物种名原样保留，结果目录落在中文路径下（没有回落到 C 盘根）。

### G14 上传校验（11 项）

| 输入 | 结果 |
|------|------|
| `not_fasta.txt` | 拒绝：扩展名不对 |
| 空文件 | 拒绝 |
| `no_header.faa` | 拒绝：`S1 没有以 > 开头的序列头` |
| `bad_chars.faa` | 拒绝：`含非法字符（不是蛋白 FASTA）` |
| `invalid_hmm.hmm` | 拒绝：4 条具体原因（非 HMMER3/f、缺 `//`、缺 NAME、非法 LENG） |
| 重复物种名 | 拒绝：`物种名重复` |
| 同名上传文件 | 允许 + 警告「本次已用独立 ID 区分」 |
| 落盘文件名 | 带独立 ID 前缀（`sp01__proteome.faa` / `sp02__proteome.faa`） |
| 31 个物种 | 拒绝：`一次最多 30 个物种蛋白组（当前 31 个）` |
| 空提交 | 两条可读提示 |

---

## 4. 本阶段修掉的真实缺陷

验收过程中改的不是断言，而是产品代码。全部是用户会真实碰到的：

### D1 `pv_tool_log()` 写出的 JSONL 不是合法 JSON

`R/external_tools.R`：

```r
cat(line, "\n", sep = "", file = p, append = TRUE, useBytes = TRUE)   # 改前
```

`cat()` 没有 `useBytes` 参数，那个 `TRUE` 被当成**第三个要打印的对象**，于是每行末尾多出一个 `TRUE`、下一行开头变成 `TRUE{...}`。后果：`tool_log.jsonl` 整份不是合法 JSONL，任何按行解析审计日志的工具都会失败。

改为 `writeLines(line, con, useBytes = TRUE)`（显式 `file()` 连接 + `on.exit(close)`）。修复后 G6 才能从日志里正确取出 hmmsearch 命令行（12 条记录）。

### D2 多模型 × 多物种时，某个「模型 × 物种」零命中会让整个任务失败

`R/hmmer_family.R` 的 `.hf_rbind_fill()`：

```r
for (n in setdiff(cols, names(d))) d[[n]] <- NA     # 改前：标量 NA
```

对 **0 行** 的 data.frame 赋一个标量，R 抛 `replacement has 1 row, data has 0`。表现：只要有一个物种对某个模型确实没有成员，整个任务就 `failed`——恰好把「无命中」错判成「分析失败」，正是任务书明令禁止的行为。

改为按目标行数补 `rep(NA, nr)`，并把列顺序统一到 `cols`。G5 直接断言了这一回归。

### D3 模式 B 的「MAFFT 比对」「Stockholm」下载按钮永远给出占位文本

`R/hmmer_module.R` 的 `.file_dl()` 只在 `results/` 根目录找文件，而 MAFFT / Stockholm 实际落在 `results/raw_hmmer/`（`ctx$raw`）。用户点下载拿到的是一个 77 字节的「（xxx 不存在…）」文本文件。

同时修掉：`.hmm` 的下载文件名直接拼 `models/family.hmm` 会让服务端去写一个不存在的子目录（`cannot open file .../models/...`），改用 `basename()`。

修复方式：按 `results/<fname>` → `results/raw_hmmer/<name>` → `results/models/<name>` 顺序找，找到第一个存在的就发。G10 现在拿到 490 B 的真实比对与 694 B 的 Stockholm。

---

## 5. 测试脚本自身的问题（非产品）

如实记录，避免下次重犯：

1. `chk(label, cond, extra)` 里 `extra` 可能是 `character(0)`，`nzchar(character(0))` 返回 `logical(0)`，`if` 直接抛 `argument is of length zero` 并把整个脚本打断 → 先 `paste(..., collapse=" ")` 归一。
2. `hm_stage_one()` 返回 `list(ok, path, ...)`，测试里直接 `basename(a)` 对 list 调 `basename` → 改为 `a$path`。这个 bug 让前几轮跑完 G14 后**静默截断**，没有打印汇总行，差点被当成「跑完了」。
3. DT 0.34 的 `testServer` 输出里 `output$hm_tbl_hits` 的 JSON **不含 data**（`x$data` 为 NULL）。改为核对 `filter` / `filterHTML` / `options` / `search$regex`，行数与数值类型从「当前表格视图 CSV」核对。
4. `isFALSE(j$x$options$serverSide)` 恒为假但字段被省略 → 删掉该断言（不是放宽，是该字段本就不存在）。
5. `jc$x$options$order[[1]][[2]]` subscript out of bounds → 改为 `jsonlite::toJSON()` 后 `grepl("desc")`。
6. testServer 会话结束后下载临时文件消失 → `grab()` 在 testServer 块**内部**立即把产物复制到稳定目录再返回路径。

---

## 6. 环境注意（复现本报告必须一致）

| 变量 | 值 | 不设的后果 |
|------|-----|-----------|
| `LOCALAPPDATA` | `C:/Users/<用户>/AppData/Local` | R 找不到用户库，`shiny/bslib/DT` 全部缺失，G1 整体 SKIP |
| `TMP` / `TEMP` / `TMPDIR` | D 盘可写目录（如 `D:/syri/_pvtest/tmp`） | DIAMOND 写不进 C 盘 `%TEMP%`，`test_og_local.R` 端到端失败（`Permission denied ... .dmnd`），G2 被记成回归失败 |
| `LC_ALL` | `en_US.UTF-8`（或测试内 `Sys.setlocale`） | C locale 下 `source()` 含中文的文件整份失败 |

> 上面第 2 条是本机踩过的真实坑：第 8 轮 G2 报 `test_og_local.R pass=55 fail=1`，实际是环境问题而不是回归。把 `TMP` 指向 D 盘后独立复跑为 `63 通过 / 0 失败 / 1 跳过`，随后 G2 全绿。

---

## 7. 未覆盖项

无。阶段 G 的 14 项要求全部有对应用例并全部通过。

需要在阶段 H 继续的（不属于阶段 G）：

- 干净 Windows VM / Sandbox 实测（H10，发布阻断项）；
- PATH 清空后的工具定位（H2）；
- ELF / DLL 依赖静态核查（H7 / H8）。

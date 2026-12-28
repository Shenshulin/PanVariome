# SyRI Windows Phase 1E-3：最终验收报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
验收状态：**PASS WITH KNOWN BASELINE FAILURES**

## 1. 验收范围

本次只做 Phase 1E-3 最终验收，不扩展功能、不修改源码后重跑（除生成报告外）。

核验内容：

- Phase 1E-3 修复内容；
- 全量回归日志与当前源码时间关系；
- 已知失败与新增失败区分；
- 四组真实 GUI 输入组合与输出；
- 两种取消场景；
- Runtime、r29、Phase 1C v2、Phase 1D-1 基线完整性；
- 当前遗留问题。

## 2. Phase 1E-3 修改内容

修复：

1. `services_syri.project_dna_fastas()` 改为 `controller.open_project(controller.root)`；
2. `services_syri.run_syri_task()` 向后端传递 `cancel=lambda: ctx.cancelled`；
3. 后端 `RunStatus` 增加 `CANCEL_REQUESTED` / `CANCELLED`；
4. 后端 `_run_process_tree(..., cancel=None)` 轮询取消信号并复用 `_terminate_tree()`；
5. 取消时状态为 `CANCELLED`，不提交结果，只写诊断 JSON；
6. 新增真实 Controller、取消、进程树与状态测试。

当前修复后关键源码 SHA256：

| 文件 | SHA256 |
| --- | --- |
| `src/panvariome/integrations/syri.py` | `5c9f9d25f073e25d165fecca3ecddbcbbbba871c2374d6af50da165dbaa5ac76` |
| `src/panvariome/gui/services_syri.py` | `cb75bcba221e4ba298b1b5570b42766ea24eed53598a636e71074ab5f4aced1b` |
| `src/panvariome/gui/pages/syri.py` | `59f705e98177f8e01d3bba05f612e3d172421d73d3645983449352cffc70deaf` |

## 3. 全量回归测试

日志：`build/full_syri_phase1e3.log`

```
2 failed, 1886 passed, 1 skipped, 14 warnings in 695.49s (0:11:35)
exit=1
```

时间关系：

- 源码最后一次修改：2026-12-08 21:49–21:50；
- 全量日志生成：2026-12-08 22:16；

因此日志对应当前最新源码，不需要重复运行。

### 3.1 失败明细

| 测试 | 状态 | 原因 | 与本次关系 |
| --- | --- | --- | --- |
| `test_sequence_id_mapping_from_golden` | 历史已知失败 | OrthoFinder golden 文件缺失 | 无关 |
| `test_golden_conversion_gene_integrity_and_og_pipeline` | 历史已知失败 | 同上 | 无关 |

缺失文件示例：

```
docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/WorkingDirectory/SpeciesIDs.txt
```

调用链：`orthofinder_result.parse_species_ids()`。

**新增失败：0。**

## 4. 四组真实 GUI 验证

证据：

- `dev/syri_phase1e2/four_cases_r2.json`
- `dev/syri_phase1e2/gui_driver_r2.log`

| 组合 | Reference 来源 | Query 来源 | 状态 | 输出校验 |
| --- | --- | --- | --- | --- |
| A | Project Genome | Project Genome | WARNING | ok=True |
| B | External FASTA | External FASTA | WARNING | ok=True |
| C | Project Genome | External FASTA | WARNING | ok=True |
| D | External FASTA | Project Genome | WARNING | ok=True |

四组均：

- 显式指定 Reference / Query；
- Runtime 检查 PASS；
- 记录输入路径与 SHA256；
- 真实 minimap2 + SyRI 执行；
- 进度 4/4；
- GUI 日志与结果表正常；
- 未将 WARNING 误标为 FAILED。

WARNING 原因：TAIR10 与 Ler 染色体名不一致，SyRI 自动匹配并生成 mapids 文件；属于 SyRI 正常诊断，不是失败。

## 5. 输出基线一致性

四组输出与 Phase 1D-1 基线逐字节一致：

| 文件 | A | B | C | D |
| --- | --- | --- | --- | --- |
| `alignment.paf` | 一致 | 一致 | 一致 | 一致 |
| `.out` | 一致 | 一致 | 一致 | 一致 |
| `.vcf` | 一致 | 一致 | 一致 | 一致 |
| `.summary` | 一致 | 一致 | 一致 | 一致 |

B 组与 Phase 1D-1 基线 SHA256 对照：

| 文件 | Phase 1D-1 | Phase 1E-3 B 组 |
| --- | --- | --- |
| PAF | `e46fdf86…a040` | `e46fdf86…a040` |
| `.out` | `37de6e87…3cd67b9` | `37de6e87…3cd67b9` |
| `.vcf` | `8ec00807…d32a` | `8ec00807…d32a` |
| `.summary` | `87f14d49…2e9` | `87f14d49…2e9` |

Phase 1D-1 基线目录本阶段未写入。历史 SHA 记录未在早期报告中保存，无法用历史 SHA 证明其未被修改；但 Phase 1E-2/1E-3 的逐字节 diff 与四组一致性复核均通过。

## 6. 取消场景复核

### 6.1 minimap2 阶段取消

证据：

- `dev/syri_phase1e2/boundary_results_r2.json`
- `dev/syri_phase1e2/results_r2/boundary_cancel/.syri_diagnostics/*.json`

结果：

- GUI 状态：`任务结束：CANCELLED`；
- 后端状态：`CANCELLED`；
- minimap2 退出码：`3221225786`（0xC000013A）；
- 诊断原因：`用户取消：minimap2 进程树已终止`；
- 输出目录仅有诊断 JSON，无 `.out/.vcf/.summary`。

### 6.2 SyRI 阶段取消

证据：`dev/syri_phase1e2/syri_cancel_stage.json`

结果：

- 状态：`CANCELLED`；
- SyRI 退出码：`3221225786`；
- 失败原因包含：`用户取消：进程树已终止`；
- 无 `.out/.vcf/.summary` 提交；
- 诊断 JSON 保留。

### 6.3 历史结果保护

证据：`boundary_results_r2.json`

- 同文件：阻止；
- 缺失文件：阻止；
- 纯数字染色体名：阻止；
- 已有结果目录：阻止，历史结果未被覆盖。

## 7. SHA256 完整性核查

| 项 | 当前 SHA256 | 与记录一致 |
| --- | --- | --- |
| Phase 1C v2 GUI EXE | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` | 是 |
| 正式 r29 GUI EXE | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` | 是 |
| PyInstaller spec | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` | 是 |
| Runtime `runtime-lock.json` | `37de72018ab1f543609736b0c547f411388a75326312c2e8c0d4b1f08a4476c6` | 是 |
| Runtime `SHA256SUMS` | `f0c50afb6f7bbbdef1c939499f6ce123c1e36c6237ae20595f906a2f2c33f380` | 是 |

Git 状态：仅存在用户原有的 `docs/screenshots/local-landing.png` 删除记录；本阶段未触碰。

## 8. 遗留问题

| 项 | 状态 |
| --- | --- |
| 人工鼠标点击 GUI 验证 | NOT VERIFIED（本阶段用 offscreen 程序化控件 + 真实后端） |
| GUI 单独显示 `CANCEL_REQUESTED` 中间态 | 未实现；当前以 `ctx.cancelled` 表示请求，结果为 `CANCELLED` |
| GUI timeout 参数 | 未暴露；后端 timeout 仍有效 |
| 任务历史/结果浏览页面 | 未实现 |
| 更大规模植物基因组 | 未测试 |
| EXE 打包与正式发布 | 未执行，需单独批准 |

## 9. 最终结论

**PASS WITH KNOWN BASELINE FAILURES**

理由：

- Phase 1E-3 全部修复项通过；
- 四组真实 GUI 验证通过；
- 输出与 Phase 1D-1 基线一致；
- 两种取消场景通过，进程树确认终止；
- 历史结果保护通过；
- 全量回归无新增失败，仅有已确认的历史基线失败。

**满足进入 Phase 1E-4 的条件**（EXE 打包/部署阶段），但仍需单独批准；本验收报告生成后立即停止。

# SyRI Windows Phase 1D-2：后端可靠性加固报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
基线：`release\SyRI_Phase1C_Test_v2\`  
范围：仅后端可靠性加固与自动化测试；未开发 GUI；未构建正式 EXE；未覆盖正式 r29。

## 0. 结论

Phase 1D-2 **完成**。Phase 1D-1 发现的后端可靠性问题已加固并通过验证：

- `rc=0` 但实际失败可被识别；
- stderr FATAL/WARNING/INFO 分类；
- 内容级输出验证，合法零 SV 不误判；
- 临时目录运行 + 成功后原子提交，失败不覆盖历史结果；
- 超时按 PID 清理本任务进程树；
- 染色体匹配诊断与结构化日志可供 GUI 使用；
- SyRI 专项 11 passed；全量 1872 passed / 2 known failed / 1 skipped；
- 真实 chr4 结果与 Phase 1D-1 逐字节一致。

**具备进入 Phase 1E GUI 开发的条件**，但需保留本报告中的限制项（无完整取消接口、磁盘空间不足未测等）。

## 1. 修改文件

| 文件 | 修改前 SHA256 | 修改后 SHA256 | 理由 |
| --- | --- | --- | --- |
| `src/panvariome/integrations/syri.py` | `91a6a673…f890` | `130875d1…a8003` | 统一状态、结果验证、staging、进程树清理、诊断、日志 |
| `tests/test_integrations/test_syri_backend.py` | `91126345…d2747a` | `95f9794e…840b28` | 可靠性测试矩阵 |

Git 审计：本仓库未跟踪这些源码文件，`git diff` 不可用；以修改前后 SHA256 为证据。工作区仅存在用户原有的 `docs/screenshots/local-landing.png` 删除记录，本阶段未触碰。

## 2. 未修改范围

| 项 | 证据 |
| --- | --- |
| 正式 r29 EXE | `1f0175e2520b0145…` |
| Phase 1C v2 Runtime lock | `37de72018ab1f…` |
| PyInstaller spec | `418c6d462bb3…` |
| Phase 1A `syri_api.py` | `23c8ba40518f…` |

未修改 minimap2 / SyRI 核心算法和默认参数，未修改 B1/B2/OG/SV/MCScanX/OrthoFinder、R/Shiny、正式发布目录或 Phase 1A/1B/1C 历史产物。

## 3. 后端调用链变化

原链路：

```
run_syri_from_fasta → minimap2(直接写 out/alignment.paf) → run_syri_paf(直接写 out) → 简单文件存在检查
```

新链路：

```
run_syri_from_fasta
  → 输入校验 + 染色体匹配诊断
  → out/.syri_run_tmp_<uuid>/
      → minimap2 → alignment.paf
      → run_syri_paf
          → out/.syri_run_tmp_<uuid>/.syri_tmp_<uuid>/
          → SyRI
          → 内容验证
      → 结果验收
  → 全部通过后原子提交到 out/
失败 → .syri_diagnostics/*.json + 清理临时目录，不提交结果
```

## 4. 统一结果状态

`RunStatus`：

| 状态 | 语义 |
| --- | --- |
| `SUCCESS` | rc=0，无 FATAL，输出验证通过，无警告 |
| `WARNING` | rc=0，无 FATAL，验证通过，但有警告（如染色体名自动匹配） |
| `FAILED` | 进程 rc!=0 或输入/阶段失败 |
| `VALIDATION_FAILED` | rc=0 但 stderr 含 FATAL 或输出内容不合法 |
| `TIMEOUT` | 超时并已清理任务进程树 |

判定输入：minimap2 rc、SyRI rc、stdout/stderr、PAF 存在/非空、`.out/.vcf/.summary` 存在及内容、命令与阶段耗时。

## 5. stderr 分类

- FATAL：`Traceback`、`ERROR -`、`Exiting.`、`not a valid folder`、`Numerical chromosome id`、`Incorrect CIGAR`、`Cannot open`、`No such file`、`failed to write` 等；
- WARNING：`WARNING`、`do not align`、`automatically` 等；
- minimap2 的 `[M::...]` INFO 不视为失败。

`rc=0 + FATAL` 被判定为 `VALIDATION_FAILED`，不再误报成功。

## 6. 输出验证

| 文件 | 检查 |
| --- | --- |
| PAF | 存在、非空 |
| `.out` | 存在；记录字段数必须为 12；允许 0 条记录 |
| `.vcf` | `##fileformat=VCF...` 头；版本；记录字段数 >= 8；允许 0 条记录 |
| `.summary` | 存在且含 `#Variation_type` 表头；允许全 0 计数 |

合法零 SV 结果可验证通过（单元测试覆盖）。

## 7. 输出目录保护

- 默认拒绝覆盖已有 `alignment.paf`、`<prefix>syri.out/.vcf/.summary`、日志与 mapids；
- 运行只在唯一临时目录内写文件；
- 成功后逐文件 `Path.replace` 提交；提交失败时回滚本次已移动文件；
- 失败时写 `.syri_diagnostics/*.json`，不把临时文件混入正式结果；
- 多次运行使用 UUID 临时目录，避免互相覆盖。

## 8. 进程树清理

`_run_process_tree()`：

- Windows 使用 `CREATE_NEW_PROCESS_GROUP`；
- 超时先发 `CTRL_BREAK_EVENT`；
- 仍未退出则按 **PID** 调用 `C:/Windows/System32/taskkill.exe /PID ... /T /F`；
- 不做进程名全局杀；
- 保留 rc、异常类型、stdout/stderr、清理错误。

专项测试确认：超时状态为 `TIMEOUT`，无本任务遗留 python/minimap2 进程。

限制：尚无用户主动取消接口；本阶段未扩展任务管理或 GUI 取消。

## 9. 结构化日志与染色体诊断

结果字典包含：

- `status`、`failure_reasons`、`warnings`；
- `command`、`commands`、`returncodes`、`stage_timings`；
- `stdout`、`stderr`、`log`、`log_files`；
- `outputs`、`validation`、`diagnostics`；
- `started_at`、`finished_at`；
- `diagnostic_file`（失败时）。

染色体诊断分类：

| 类别 | 含义 |
| --- | --- |
| `EXACT` | 名称完全一致 |
| `PARTIAL` | 部分匹配，提示检查 mapids |
| `NONE` | 无交集，提示检查 FASTA 标题 |
| `INVALID_INPUT` | 空或无法解析 |
| 附加 | 纯数字染色体名、重复名称、数量异常 |

不修改 FASTA 标题，不自动建立未经验证的对应关系。

## 10. 测试结果

### 10.1 SyRI 专项

```
11 passed
```

覆盖：

- 正常 PAF、正常 FASTA 全链路；
- Phase 0E 基线逐字节一致；
- 零 SV 合法结果；
- rc 非零、rc=0 FATAL、缺输出、格式损坏；
- 中文/空格工作区、不存在输入、非法输出路径、已有结果保护；
- minimap2/SyRI 超时、进程残留检查；
- 数字染色体名真实错误被判为 `VALIDATION_FAILED`；
- 锁哈希/版本不匹配拒绝。

### 10.2 全量回归

```
1872 passed, 2 failed, 1 skipped
```

2 个失败仍为已知 OrthoFinder golden 文件缺失：

- `test_sequence_id_mapping_from_golden`
- `test_golden_conversion_gene_integrity_and_og_pipeline`

缺失示例：`docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/WorkingDirectory/SpeciesIDs.txt`；调用链 `orthofinder_result.parse_species_ids()`；与本阶段修改文件无关，未计入通过。日志：`build/full_syri_phase1d2.log`。

### 10.3 真实 chr4 基线一致性

使用 Phase 1D-1 的 TAIR10 chr4 / Ler chr4 数据：

| 项 | 结果 |
| --- | --- |
| 状态 | `WARNING`（染色体名不一致，SyRI 自动匹配） |
| minimap2 | 93.67 s |
| SyRI | 13.01 s |
| `.out` | 与 Phase 1D-1 逐字节一致 |
| `.summary` | 与 Phase 1D-1 逐字节一致 |
| `.vcf` | 与 Phase 1D-1 逐字节一致 |

日志：`dev/syri_windows_phase1d2/chr4_regression_final.log`。

## 11. 异常路径

| 场景 | 结果 |
| --- | --- |
| FASTA 不存在/为空 | 明确错误；不提交结果 |
| 损坏 FASTA | minimap2 空索引 → `FAILED`；写诊断 |
| 数字染色体名 | `VALIDATION_FAILED`，不再误判成功 |
| 输出路径为文件 | 明确错误 |
| 输出已有结果 | 默认拒绝覆盖，历史字节不变 |
| rc=0 但输出不完整 | `VALIDATION_FAILED` |
| 超时 | `TIMEOUT`，进程树清理，无残留 |
| 磁盘空间不足 | **未执行**（未安全模拟） |
| 手动中断 | **未实现**（无 GUI/任务接口） |
| Runtime 文件损坏 | Phase 1C 已验证锁/版本不匹配拒绝；本阶段未重复破坏 v2 基线 |

## 12. 未解决问题

1. 无完整用户取消语义；
2. 磁盘空间不足、手动中断未测；
3. 同一目录并发任务仅在代码上用唯一临时目录与提交前复查保护，未做真实并发压力测试；
4. 无 BAM/SAM 支持；
5. Linux 未验证；
6. 更大的植物基因组未测；
7. GUI 尚未开发。

## 13. Phase 1E 条件

**具备进入 Phase 1E GUI 开发的条件**：

- 后端状态语义明确；
- 错误不会误报成功；
- 结果原子提交与历史保护完成；
- 超时进程树清理有真实验证；
- 结构化日志与染色体诊断可供 GUI 展示；
- 真实 chr4 结果保持一致。

进入 Phase 1E 前仍需用户批准；本阶段到此停止，不进入 GUI、不构建正式 EXE、不切换正式发布目录。

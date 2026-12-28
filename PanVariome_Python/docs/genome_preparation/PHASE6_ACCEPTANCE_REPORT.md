# Phase 6 Genome Preparation / Genome Replacement 验收报告

日期：2026-12-16
项目：`D://syri//PanVariome_Python`

## 0. 验收范围与约束

本次仅做验收和必要的隔离修复，**未修改历史 release、未覆盖或重新打包正式 EXE、未删除原始 Genome 文件、未清理历史 prepared 数据、未修改 R/Shiny 在线版**。

## 1. 输入来源验证（Phase 6.1）

测试：`tests/test_homology/test_phase6_acceptance.py::test_phase6_1_input_source_priority`（6 种输入组合参数化）。

| 组合 | 输入 | 实际 source_priority | DNA 翻译调用 | CDS 翻译调用 | CDS 保留 | 结果 |
|---|---|---|---|---:|---|---|
| A | DNA + GFF3 + Protein | `protein_fasta` | 0 | 0 | 否（无 CDS 输入） | 通过 |
| B | DNA + GFF3 + CDS | `cds_fasta` | 0 | 1 | 是 | 通过 |
| C | Protein + CDS | `protein_fasta` | 0 | 1（仅对比，不覆盖最终蛋白） | 是 | 通过 |
| D | Protein-only | `protein_fasta` | 0 | 0 | 否 | 通过 |
| E | CDS-only | `cds_fasta` | 0 | 1 | 是 | 通过 |
| F | DNA + GFF3 | `dna_gff3` | 1 | 0 | 否 | 通过 |

验证结论：

- 没有出现 DNA 优先覆盖 Protein/CDS 的错误；
- A/C 不执行 DNA→蛋白翻译；
- `input_fingerprint.json` 中 `dna/protein/cds/gff3` 路径与 SHA256 与实际输入一致；缺失文件对应 SHA 为空；
- 全部 6 种组合 `proteins.fasta` 最终包含预期蛋白；
- CDS 在 B/C/E 均按预期保留为 `prepared/cds.fasta`。

## 2. 转录本选择与报告验证（Phase 6.2）

测试：`tests/test_homology/test_phase6_acceptance.py::test_phase6_2_transcript_reports_and_fasta_consistency`。

构造了一个 Gene 多 Transcript 及特殊蛋白：

- 同长并列：`t1`/`t2` 长度 10，按 ID 码位序选 `t1`；
- 不同长度：`t3`(12) > `t4`(7)，选 `t3`；
- 不同 ID 同序列：`t5`/`t6` 序列相同、长度相同，选 `t5`，并进入 `duplicate_proteins.tsv`；
- 内部终止符：`t7 = MKAV*GGHHI`，不进入最终 `proteins.fasta`，进入 `abnormal_sequences.tsv`；
- 未映射蛋白：`u1` 不在 GFF3，进入 `unmapped_proteins.tsv`。

验证结论：

- `transcript_statistics.tsv`：g1 Transcript=2/Protein=2，最长 10；g2 最长 12、最短 7，与 FASTA 一致；
- `alternative_transcripts.tsv`：Selected 与最长选择一致；
- `duplicate_proteins.tsv`：重复分组覆盖 t2/t5/t6；
- `proteins.fasta` 记录数 == `transcript_mapping.tsv` 选中行数 == 最终选中统计；
- `unmapped_proteins.tsv` 中确认有 u1，`abnormal_sequences.tsv` 中确认有 t7；
- 结果与预期一致，测试通过。

## 3. 文件替换及失败回滚（Phase 6.3）

测试：`tests/test_homology/test_phase6_acceptance.py::test_phase6_3_replacements_rollback_and_staged_prepare`。

独立测试 Genome 上依次执行：

1. 替换 Protein FASTA；
2. 替换 CDS FASTA；
3. 替换 DNA FASTA；
4. 替换 GFF3；
5. 同时替换 DNA + Protein；
6. 替换失败（非法 FASTA）；
7. Preparation 失败（有效但无基因的 GFF3）；
8. 替换回有效 GFF3 后重新 Preparation 成功。

每步验证：

- 旧/新 SHA256 与 `file_history.json` 记录一致；
- `project.json` 中仅目标字段更新，未替换字段保持原路径；
- 替换后 `STALE.json` 存在，`project_snapshot()` 返回 `preparation="stale"`、`needs_repreparation=true`；
- 重新 `prepare_one()` 成功后 `STALE.json` 删除，状态恢复 `prepared`；
- 非法替换抛 `PanVariomeError`，`project.json` 和 `file_history.json` 字节不变（原子回滚）；
- Preparation 失败时旧 `prepared/proteins.fasta` 保留且字节不变，报告失败/STALE，不出现新旧数据混用；修复输入后重新准备成功恢复。

结果：全部通过。

## 4. STALE 状态与下游模块验证（Phase 6.4）

测试：`tests/test_homology/test_phase6_acceptance.py::test_phase6_4_downstream_rejects_stale_and_recovers` 及 `tests/test_gui/test_mcscanx_cache.py`。

| 模块 | STALE 处理 | 验收结果 |
|---|---|---|
| B1 | `prepared_genomes()` 通过 `project_snapshot()` 仅接受 `prepared`；替换后返回空 | 通过 |
| B2 | `b2_prepared_genomes()` 同样过滤；替换后返回空 | 通过 |
| MCScanX | 验收中发现 `mcscanx_genomes()` 仅看文件存在而绕过 STALE；已修复为校验 `project_snapshot().preparation`，`run_mcscanx_task()` 对 STALE 抛错；重新 Preparation 后恢复 | 修复后通过 |
| OrthoFinder / OG | 不读取项目 prepared，只读 B1 输出目录或调用方提供的 FASTA，无 prepared STALE 绕过 | 通过（静态审计） |
| SyRI | 直接使用项目原始 DNA FASTA 或外部 FASTA，不读取 prepared；与 STALE 无直接关系 | 符合当前数据流 |
| B1/B2 导出 | 已给 `export_b1_results` / `export_b2_results` 增加 STALE/FAILED guard；正常非 prepared 且无蛋白的 legacy 夹具保持跳过行为 | 相关导出测试通过 |

其他审计结论：

- `project_snapshot` 已收紧为必须 `PREPARED_FILES` 五个固定产物齐全才可能是 `prepared`；
- `run_single_b1_task` 运行中若输入变化，`run_family_project` Stage 2 会重新准备；
- OG/OrthoFinder 不读项目 prepared；SyRI 也不读项目 prepared。

修复后相关测试：`test_phase6_acceptance.py` 9 passed，`test_mcscanx_cache.py` 13 passed，`test_b1_report_export.py` 6 passed；最终合并相关回归集 **216 passed**。

## 5. 全量测试 46 项失败/错误归因（Phase 6.5）

本轮首次复跑（默认 C: 临时目录，新增 Phase6 测试前）：

```text
466 passed, 1 skipped, 23 failed, 23 errors
```

（原报告为 465 passed；多出的 1 项为本轮新增的压缩输入测试。）
共 46 项失败/错误，逐项如下：

| # | 类型 | 测试 | 错误类型/摘要 | 堆栈位置 | 与本次修改有关 | 独立复现 | 最小修复建议 |
|---|---|---|---|---|---|---|---|
| 1 | failure | `test_evidence_integrations::test_diamond_runner_end_to_end` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_evidence_integrations.py:163:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 2 | failure | `test_evidence_integrations::test_cli_diamond_evidence_end_to_end` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`AssertionError: 错误 diamond makedb 失败（返回码 1）    assert 1 == 0  +  where 1 = <Result SystemExit(1)>.exit_code` | `tests\test_homology\test_evidence_integrations.py:182: AssertionError` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 3 | error | `test_family_sequence_cli::test_single_species_members` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 4 | error | `test_family_sequence_cli::test_every_reference_hits_something` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 5 | error | `test_family_sequence_cli::test_reverse_database_uses_full_reference_proteome` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 6 | error | `test_family_sequence_cli::test_candidate_fasta_is_deduplicated` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 7 | error | `test_family_sequence_cli::test_paralogs_are_kept` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 8 | error | `test_family_sequence_cli::test_exactly_one_rank1_per_reference` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 9 | error | `test_family_sequence_cli::test_all_rows_are_candidate_and_same_method` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 10 | error | `test_family_sequence_cli::test_unified_columns_written_to_tsv` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 11 | failure | `test_family_sequence_cli::test_threshold_is_really_applied` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_sequence_cli.py:201:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 12 | error | `test_family_sequence_cli::test_threshold_flags_recorded_in_report` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 13 | error | `test_family_sequence_cli::test_no_threshold_emits_note` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:75:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 14 | error | `test_family_sequence_cli::test_multi_species_summary` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 15 | error | `test_family_sequence_cli::test_multi_species_members_tagged` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 16 | error | `test_family_sequence_cli::test_rank_restarts_per_species` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 17 | error | `test_family_sequence_cli::test_per_species_fasta_matches_members` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 18 | error | `test_family_sequence_cli::test_merged_fasta_counts_all` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 19 | error | `test_family_sequence_cli::test_cross_species_duplicate_ids_warn` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 20 | error | `test_family_sequence_cli::test_mapping_fills_gene_id` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 21 | error | `test_family_sequence_cli::test_missing_mapping_leaves_blank` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 22 | error | `test_family_sequence_cli::test_mapping_absent_emits_note` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 23 | error | `test_family_sequence_cli::test_report_json_fields` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 24 | error | `test_family_sequence_cli::test_report_records_reverse_validation` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 25 | error | `test_family_sequence_cli::test_report_summary_is_list_of_records` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 26 | error | `test_family_sequence_cli::test_html_is_self_contained` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`failed on setup with "panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）"` | `tests\test_homology\test_family_sequence_cli.py:87:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 27 | failure | `test_family_sequence_cli::test_html_renders_no_hits_gracefully` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_sequence_cli.py:357:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 28 | failure | `test_family_sequence_cli::test_cli_end_to_end` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`AssertionError: 外部工具失败 diamond makedb 失败（返回码 1）     命令：D:\syri\PanVariome_Python\external_tools\diamond\diamond.exe makedb --in   D:\syri\PanVariome_Python\tests\test_homology\fixtures\mini.pep --db    C:\Users\Shenshuli` | `tests\test_homology\test_family_sequence_cli.py:386: AssertionError` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 29 | failure | `test_family_workflow::test_single_sequence` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:163:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 30 | failure | `test_family_workflow::test_multi_sequence` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:170:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 31 | failure | `test_family_workflow::test_gene_presence_matrices_are_written` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:176:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 32 | failure | `test_family_workflow::test_reference_proteome_db_is_shared_per_run` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:196:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 33 | failure | `test_family_workflow::test_mixed_input_types` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:222:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 34 | failure | `test_family_workflow::test_multiple_references` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:229:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 35 | failure | `test_family_workflow::test_one_failure_isolated` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:238:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 36 | failure | `test_family_workflow::test_no_cross_contamination` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:247:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 37 | failure | `test_family_workflow::test_project_reload` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:260:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 38 | failure | `test_family_workflow::test_genome_ids_scope` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:274:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 39 | failure | `test_family_workflow::test_reuse` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:294:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 40 | failure | `test_family_workflow::test_target_change_invalidates` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:306:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 41 | failure | `test_family_workflow::test_b1_reference_change` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:325:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 42 | failure | `test_family_workflow::test_b1_matches_legacy` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`panvariome.core.exceptions.ExternalToolError: diamond makedb 失败（返回码 1）` | `tests\test_homology\test_family_workflow.py:409:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 43 | failure | `test_family_workflow::test_b2_matches_legacy` | 环境/HMMER C: 临时目录写入受限；`panvariome.core.exceptions.ExternalToolError: hmmsearch 失败（模型 Pkinase.hmm × pkinase_proteome.faa）   提示：HMMER 能在该目录读取输入，但打不开输出文件。常见原因是该目录所在位置受限（实测 HMMER 3.4 的 Windows 构建无法在部分 C: 盘目录写入，而 D: 盘正常）。请把 --output 换到另一个磁盘，或把 hmms` | `tests\test_homology\test_family_workflow.py:445:` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或为 HMMER 输出目录放行写入 |
| 44 | failure | `test_modes::test_modes_end_to_end_with_real_tools` | 环境/DIAMOND makedb 在 C: 临时路径返回码 1；`AssertionError: Gene Family Mode ·               多基因组编排                                                        项目                  数值      ────────────────────────────      Method     family-sequence       运行成功          ` | `tests\test_homology\test_modes.py:223: AssertionError` | 否 | 是；--basetemp 指向 D: 盘后通过 | 将测试 TEMP/--basetemp 放到 D: 盘，或让 DIAMOND 临时目录位于可写盘 |
| 45 | failure | `test_orthofinder_windows_engine::test_sequence_id_mapping_from_golden` | 环境/黄金夹具缺失；`panvariome.integrations.orthofinder_exceptions.ResultParseError: 缺少结果文件：D:\syri\PanVariome_Python\docs\orthofinder_windows\artifacts_0_9\results_repeat_01\Results_phase06\WorkingDirectory\SpeciesIDs.txt` | `tests\test_homology\test_orthofinder_windows_engine.py:200:` | 否 | 是；缺少 docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/WorkingDirectory/SpeciesIDs.txt | 补齐/恢复该 OrthoFinder golden 产物目录（不跳过测试） |
| 46 | failure | `test_orthofinder_windows_engine::test_golden_conversion_gene_integrity_and_og_pipeline` | 环境/黄金夹具缺失；`panvariome.integrations.orthofinder_exceptions.ResultParseError: 缺少结果文件：D:\syri\PanVariome_Python\docs\orthofinder_windows\artifacts_0_9\results_repeat_01\Results_phase06\WorkingDirectory\SpeciesIDs.txt` | `tests\test_homology\test_orthofinder_windows_engine.py:209:` | 否 | 是；缺少 docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/WorkingDirectory/SpeciesIDs.txt | 补齐/恢复该 OrthoFinder golden 产物目录（不跳过测试） |

归因统计：

- **DIAMOND makedb 在 C: 临时路径失败**：42 项（`test_evidence_integrations` 2、`test_family_sequence_cli` 26、`test_family_workflow` 14）；
- **HMMER 在 C: 临时目录写入受限**：1 项（`test_b2_matches_legacy`）；
- **外部工具运行失败（D 盘 basetemp 后通过）**：1 项（`test_modes_end_to_end_with_real_tools`）；
- **OrthoFinder golden 缺失**：2 项（`test_orthofinder_windows_engine` 的 2 个 golden 测试）。

其中 **44 项** 与本次 Preparation/替换修改无关：使用 D 盘 basetemp 复跑全量 `tests/test_homology` 后结果为：

```text
518 passed, 2 skipped, 2 failed
```

仅剩 2 项 OrthoFinder golden 缺失失败。剩余 2 项最小修复建议：从原始 Phase0.9 产物恢复 `docs/orthofinder_windows/artifacts_0_9/results_repeat_01/Results_phase06/`，不通过跳过测试规避。

## 6. 已解决问题

1. MCScanX `mcscanx_genomes()` 绕过 STALE 状态：已改为使用 `project_snapshot` 的 `preparation` 状态，STALE 时 `prepared=False` 并拒绝运行；重新 Preparation 后恢复。
2. B1/B2 导出旧 prepared 蛋白：已增加 STALE/FAILED 拦截，同时保留 legacy 夹具无 prepared 文件时的跳过行为。
3. `project_snapshot` 之前任意 prepared 文件存在就可能误判；已要求 `PREPARED_FILES` 完整。
4. B1 `test_gff3_change_invalidates` 旧测试按旧“直接改原始输入后继续跑 MCScanX”语义编写；已更新为“先 STALE 拒绝 → 重新 Preparation → 缓存失效重算”，未放宽断言。
5. 相关导出回归已复验通过。

## 7. 剩余风险

- 44 项外部工具测试依赖临时目录所在磁盘；默认 C: 临时目录下 DIAMOND/HMMER 仍会失败，属于环境/工具限制而非代码回归；正式回归建议统一使用 D: basetemp。
- 2 项 OrthoFinder golden 夹具缺失仍需恢复原始产物后才能全绿。
- `Protein + CDS` 只按 ID 完全一致比较，跨命名体系不自动推断。
- `project_snapshot` 首次展示 SHA256 对大文件会计算一次哈希（有进程内 stat 缓存）。
- B1/B2 仍有底层 helper/报告路径（如 `generate_b1_run_report`）主要依赖上游入口过滤；本次已封堵主分析入口和导出路径，但未来新增调用方仍需复用 snapshot 状态检查。

## 8. 正式 EXE 构建条件与结论

### A. Genome Preparation 是否通过验收

**通过。** 六种输入来源优先级、CDS-only、染色体 ID 告警、转录本报告、STALE 指纹和失败隔离均有隔离测试通过；输入指纹与输出报告一致。

### B. Genome 文件替换是否通过验收

**通过。** 单文件/多文件替换、SHA256/历史记录、STALE、失败回滚、Preparation staged 发布与成功后恢复均通过；MCScanX/B1/B2 的 STALE 绕过已修复并回归通过。

### C. 是否具备正式 EXE 构建条件

**具备。** Phase 6 相关定向测试与隔离验收全部通过，未发现 Preparation/替换/STALE 相关回归；剩余 46 项全量失败中 44 项已独立证实为临时目录环境问题、2 项为历史 golden 夹具缺失，均非本次修改引入。正式打包前建议确认构建环境使用 D 盘临时目录并补齐 OrthoFinder golden（后者不阻塞 Preparation/替换功能）。本阶段按要求未执行正式打包。

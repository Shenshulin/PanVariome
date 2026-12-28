# Phase 2.8B — Phase 2 实施报告

- 日期：2026-12-26
- 阶段：Phase 2A–2E（Evidence Import、B1/B2/integrated Adapter、QC Service）
- 最终状态：**PASS**
- 停止状态：Phase 2 已完成并停止；未开始 Controller、CLI、PySide6、Flet 集成

## 1. 范围与约束

- 仅在 `D:/syri/PanVariome_Python` 官方项目目录内实施，未修改 R/Shiny、`syri_suite`、`syri_online` 或 `D:/syri/data_test` 原始数据。
- 未修改 B1/B2/RBH/integrated 原始算法，未修改旧 Family QC 服务签名、默认行为或输出路径。
- 未重新运行 Pfam/motif/HMMER/DIAMOND 扫描，未下载数据库，未进行阈值优化。
- 新 Gene Family QC 默认只评估并写出 QC 报告，不生成过滤 FASTA；只有显式调用导出函数才生成过滤 FASTA。

## 2. 新增与修改文件

### 新增文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/gui/services_gene_family_qc.py` | Phase 2 服务层：证据导入、匹配报告、B1/B2/integrated 适配、输出与导出 |
| `tests/test_gui/test_gene_family_qc.py` | 19 条 Phase 2 服务/证据/适配/导出测试 |
| `docs/PHASE28B_GENE_FAMILY_QC_PHASE2_REPORT.md` | 本报告 |

### 修改文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/homology/family/gene_family_qc.py` | 仅修复一个边界：当 `Sequence_Completeness_Status` 列存在但值为空/Not_Available 时，不再回退使用候选原生计数，而是按 Not_Available 处理（Phase 1 核心规则不变；47 条 Phase 1 测试全部继续通过） |
| `pyproject.toml` | pytest 增加 `--import-mode=importlib` 与测试子目录 `pythonpath`，解决任务要求的 `tests/test_homology/test_gene_family_qc.py` 与 `tests/test_gui/test_gene_family_qc.py` 同名模块冲突；既有相关测试均通过 |

未修改 Controller、CLI、PySide6、Flet、B1/B2/integrated 服务、旧 Family QC 服务。

## 3. 三类 Run 的证据适配

### 3.1 Phase 2A：Phase 2.8A 证据表导入

实现于 `services_gene_family_qc.import_candidate_evidence`（兼容别名 `load_candidate_evidence` / `load_phase28a_evidence` / `read_phase28a_evidence`）：

- 支持 `CANDIDATE_EVIDENCE_MASTER.tsv` 或 schema 兼容 TSV（必需 16 列：4 复合键列 + 12 个特殊字段），保留全部原始列。
- 表头重复、缺必需列（未知/不兼容 schema）、无数据行、空复合键、重复复合键均明确抛出 `PanVariomeError`。
- 空键检查覆盖 `Run_ID / Family_ID / Genome_ID / Candidate_Protein_ID`，不静默去重、不做模糊匹配。
- 匹配报告 `qc_evidence_match_report.json` 及返回 payload 记录：总证据行、目标 Run/Family 范围行、范围外行（按 Run/Family 分类）、候选数、匹配数、缺失候选键、多余证据键、一致性状态。
- 目标 Run/Family 没有任何证据行时明确报错；缺失候选键和多余证据键不被静默忽略：缺失候选保留并因证据 Not_Available 不会静默 Passed，多余证据不 join 到候选并在报告/警告中列出。
- 保留特殊字段（`Target_Domain_Status`、`Motif_Status`、`Length_Range_Status`、`Length_Outlier_Status`、`Length_Ratio_To_Median`、`Sequence_Completeness_Status`、`GFF3_Support_Status`、`Evidence_Conflict_Status`、`Manual_Review_Status`、`Evidence_Level`、`Catalytic_Residue_Status`、`Evidence_Notes`）及其他所有原始字段；碰撞字段以 `Evidence_<原列>` 保留而不覆盖原始 RBH。

### 3.2 Phase 2B：B1 候选适配

`build_b1_candidate_rows`：

- 使用 B1 batch 元数据、`b1_outputs` 服务路径解析、原始 B1 任务 `family_members.tsv` / `family_members.fasta` 与参考 FASTA。
- **候选范围**：使用 B1 原始 Candidate-level 观察全集（含 `Non_RBH_NonFamily`），与 Phase 2.8A 的 1406 条 Candidate-level 证据口径一致；旧 Family QC 的最终候选子集行为未改动。
- 输出字段：`Candidate_Protein_ID`、`Genome_ID`、`Candidate_Sequence`、`Raw_Sequence_Length`、`Effective_Sequence_Length`、`Effective_AA_Length`、`Reference_Length_Min/Median/Max`、`Length_Ratio_To_Median`、`Length_Range_Status`、`Length_Outlier_Status`、`Sequence_Completeness_Status`。
- 序列检查：空序列、内部终止符、末尾终止符、X/非标准残基、raw/effective 长度差异；末尾终止符不被当成内部截短。
- 长度参考：复用 B1 batch `reference_fasta` / 项目 reference_dataset；无可用参考 FASTA 时所有参考长度/比例/状态标记 `Not_Available`，并记录 warning。
- 可选 GFF3：仅 exact `ID` / `Parent` 属性值匹配（不做前缀/子串），`CDS Parent` 单独支持；无 GFF3 标记 `Not_Available`。
- 保留原始 B1 `RBH_Status`、`RBH_Statuses_All`、`Reverse_Best_Hit_ID`、`Reverse_Best_Hit`（由 B1 `family_members.tsv` 原始值汇总，不重算）。

### 3.3 Phase 2C：B2 证据适配

`build_b2_candidate_rows`：

- 读取 `pfam_hits.tsv` 与 `domain_evidence.tsv`，不运行 HMMER。
- 明确映射并同时记录四个追溯字段：
  - `high_confidence → Complete`（`Domain_Evidence_Source=B2_pfam_search`；映射显式声明 **not an independently validated complete domain**）
  - `partial_domain → Partial`
  - `low_confidence → Weak`
- 保留 `Domain_Evidence_Original` 与 `Domain_Evidence_Mapping`；无法提供的 motif / conflict 证据为 `Not_Available`；无参考 FASTA 长度参考证据为 `Not_Available`。
- 对 domain row 缺失但 hit row 存在的候选（如 fixture p2）保留候选，不静默删除；`domain_evidence.tsv` 还作为 Evidence_Level 缺失时的回退来源。

### 3.4 Phase 2D：Integrated 证据适配

`build_integrated_candidate_rows`：

- 读取 integrated run 的 `candidates.tsv`、`candidate_genes/<family_key>/<family_key>_<Genome>.fa`、`summary.json`。
- 从 `B2_Evidence_Levels` 使用同一 B2 映射生成 `Domain_Evidence_Status`，记录 Source / Original / Mapping；无 `B2_Evidence_Levels` 的 B1-only 候选为 `Domain_Evidence_Status=Not_Available`。
- 长度/序列来自 integrated 候选记录与候选 FASTA；保留原始 `In_B1`、`In_B2`、`B1_Families`、`B2_Models`、`Source_B1_Run`、`Source_B2_Run`、`Length_B1`、`Length_B2`、`Warnings` 等字段。
- Family 使用 integrated virtual family key（`integrated`）；不覆盖 integrated 原始文件；motif/conflict 为 `Not_Available`。

## 4. 统一 QC 服务与输出

`src/panvariome/gui/services_gene_family_qc.py` 提供：

```text
gene_family_qc_methods()
gene_family_qc_profiles()
gene_family_qc_parameter_schema()
evaluate_gene_family_qc(root, method, run_id, family, evidence=None, profile="auto", parameters=None, out_dir=None)
export_gene_family_qc_filtered(...)
read_gene_family_qc_result(root, run_id, family, out_dir=None)
list_gene_family_qc_results(root, run_id=None, method=None)
```

- 所有适配器最终把 Candidate-level 行交给 Phase 1 `gene_family_qc.py` 的 `evaluate_gene_family_qc` 核心引擎；服务层不重复实现综合 QC 分类逻辑。
- 默认输出目录：`<project>/runs/<run_id>/gene_family_qc/<safe_tag(family)>/`；支持 `out_dir`。
- 输出文件（全部原子写）：
  - `qc_results.tsv`（Candidate-level；每行含原始证据与规则状态、综合 `QC_Status`、`QC_Reasons`）
  - `qc_summary.tsv`（Genome 级 Passed/Review/Flagged/Unassessed 计数）
  - `qc_review_candidates.tsv`（Review + Flagged）
  - `qc_unassessed.tsv`（Unassessed）
  - `qc_parameters.json`（版本、profile、规则、参数、每运行追溯字段）
  - `qc_manifest.json`（输入前后 SHA、输出 SHA、计数、warnings、input_stability）
  - `qc_evidence_match_report.json`（证据键匹配/缺失/多余/范围报告）
- 显式导出额外输出：`filtered_candidates/<family>_<Genome>.fa`、`filter_summary.tsv`、`export_metadata.json`。
- 默认只导出 `Passed`；`Review` / `Flagged` 默认不导出，需显式 `export_review=True` / `export_flagged=True`；`Unassessed` 默认不导出，`missing_evidence_policy` 支持 `exclude`（默认）/ `keep` / `separate`；`missing_evidence_policy` 不改变任何 `QC_Status`。
- 运行参数元数据包含 `qc_version`、`parameter_schema`、`profile_id`、`profile_version`、`parameter_source`、`evidence_source`、`user_overrides`、`rbh_display_only=true`、`automatic_threshold_optimization=false`、`automatic_candidate_deletion=false`。
- 输入 SHA-256 在写输出前记录、输出后复核；任一输入变化写入 manifest 的 `input_stability=CHANGED` 与 warnings。

## 5. Phase 2.8A 正式证据键匹配统计（真实数据 Smoke Test）

真实性数据：只读使用 `phase26_single_run/project`、`phase27_multi_validation/01_batch1/project`、`02_batch2/project`；证据为 `CANDIDATE_EVIDENCE_MASTER.tsv`（1406 行、149 列、17 Runs、5 Families）；所有输出仅写入临时目录，测试后自动清理。

### 5.1 汇总

| 指标 | 结果 |
|---|---:|
| Phase 2.8A 证据记录 | 1406 |
| 证据 Run 数 | 17 |
| 目标 Run/Family 证据范围合计 | 1406 |
| 实际 Candidate-level 候选匹配 | **1406 / 1406** |
| 缺失候选键 | **0** |
| 多余证据键 | **0** |
| 特殊证据字段与 2.8A 原始值不一致 | **0** |
| RBH_Status / Reverse_Best_Hit_ID 不一致 | **0** |
| 每个运行 manifest inputs unchanged | **True（17/17）** |
| 真实项目文件变化（1245 个文件 SHA 前后） | **0** |
| 证据文件 SHA 变化 | **0** |

注：完整证据表包含 17 个 Run；对每个目标 Run/Family 评估时，其他 Run/Family 的证据行作为 `out_of_scope_rows` 被明确统计（不参与 join），目标范围缺失/多余均为 0。

### 5.2 逐 Run 结果

| Family | Run_ID | 候选 / 匹配 | 缺失 | 多余 | out_of_scope | Passed | Review | Flagged | Unassessed |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BAHD | B1Batch_20261225-232608-5f1b | 227 / 227 | 0 | 0 | 1179 | 91 | 58 | 78 | 0 |
| 4CL | B1Batch_20261225-234522-f7a2 | 100 / 100 | 0 | 0 | 1306 | 10 | 40 | 50 | 0 |
| 4CL | B1Batch_20261225-234549-2f1e | 80 / 80 | 0 | 0 | 1326 | 8 | 30 | 42 | 0 |
| PAL | B1Batch_20261225-234615-6b77 | 21 / 21 | 0 | 0 | 1385 | 16 | 0 | 5 | 0 |
| PAL | B1Batch_20261225-234641-c4e2 | 15 / 15 | 0 | 0 | 1391 | 11 | 0 | 4 | 0 |
| CHI | B1Batch_20261225-234705-ed2c | 13 / 13 | 0 | 0 | 1393 | 9 | 0 | 4 | 0 |
| CHI | B1Batch_20261225-234730-2efe | 11 / 11 | 0 | 0 | 1395 | 8 | 0 | 3 | 0 |
| LDOX | B1Batch_20261225-234758-56c3 | 187 / 187 | 0 | 0 | 1219 | 0 | 187 | 0 | 0 |
| LDOX | B1Batch_20261225-234823-ef5f | 130 / 130 | 0 | 0 | 1276 | 0 | 126 | 4 | 0 |
| 4CL | B1Batch_20261225-235159-5061 | 100 / 100 | 0 | 0 | 1306 | 10 | 37 | 53 | 0 |
| 4CL | B1Batch_20261225-235227-cc79 | 103 / 103 | 0 | 0 | 1303 | 12 | 33 | 58 | 0 |
| PAL | B1Batch_20261225-235253-4579 | 15 / 15 | 0 | 0 | 1391 | 7 | 0 | 8 | 0 |
| PAL | B1Batch_20261225-235319-d252 | 18 / 18 | 0 | 0 | 1388 | 12 | 1 | 5 | 0 |
| CHI | B1Batch_20261225-235345-0644 | 12 / 12 | 0 | 0 | 1394 | 8 | 0 | 4 | 0 |
| CHI | B1Batch_20261225-235409-b49d | 9 / 9 | 0 | 0 | 1397 | 9 | 0 | 0 | 0 |
| LDOX | B1Batch_20261225-235434-ccbd | 177 / 177 | 0 | 0 | 1229 | 0 | 177 | 0 | 0 |
| LDOX | B1Batch_20261225-235459-7337 | 188 / 188 | 0 | 0 | 1218 | 0 | 188 | 0 | 0 |

### 5.3 各类 QC 状态计数（按家族汇总）

| Family | Candidates | Passed | Review | Flagged | Unassessed |
|---|---:|---:|---:|---:|---:|
| BAHD | 227 | 91 | 58 | 78 | 0 |
| 4CL | 383 | 40 | 140 | 203 | 0 |
| PAL | 69 | 46 | 1 | 22 | 0 |
| CHI | 45 | 34 | 0 | 11 | 0 |
| LDOX | 682 | 0 | 678 | 4 | 0 |
| **Total** | **1406** | **211** | **877** | **318** | **0** |

与 Phase 2.8A 的 Evidence_Level（A 177 / B 837 / C 392 / D 0 / U 0）不是同一量纲，**不要求也不应完全相同**：Phase 2.8A `Evidence_Level` 是审计聚合分级，而本服务 `QC_Status` 是当前 profile 中 required/advisory 规则严重度的确定性投影（例如 4CL domain required / motif advisory、PAL domain+motif required、CHI motif off 不按 0 计、LDOX domain/motif 均 advisory）。输入证据字段逐项核对 0 差异、RBH/Reverse_Best_Hit 0 差异；上述状态差异完全来自规则严重度与 profile 设计，不是数据匹配错误。

## 6. B2 / Integrated Smoke Test

Phase 2.7/2.6 提供的数据中没有真实 B2/integrated Run，因此按任务允许的“临时项目/只读副本”方式使用现有测试夹具在临时目录验证：

- **B2**（`test_project_b2_family_qc._b2_qc_project`）：5 个 candidate observations；映射 `high_confidence -> Complete (2)`、`partial_domain -> Partial (2)`、`low_confidence -> Weak (1)`；motif/conflict 为 `Not_Available`；QC 状态 Review 5；`pfam_hits.tsv` / `domain_evidence.tsv` SHA 未变，manifest inputs unchanged。
- **Integrated**（`test_project_integrated_results._integration_fixture` + `B2_Evidence_Levels=high_confidence`）：4 个 candidates；映射 `high_confidence -> Complete (2)`、无 B2 证据的 B1-only 候选 `Not_Available (2)`；Family=`integrated`；原始 `candidates.tsv` SHA 未变；QC 状态 Review 4（Generic profile 下 motif/length(参考范围)/conflict 无证据均为 Not_Available/advisory Review，未伪造证据）。
- 真实 B1 显式导出 smoke：对 BAHD 基准运行执行显式导出（临时目录），默认只导出 Passed **91** 条，`default_only_passed=true`，未修改原项目文件。

## 7. 输出文件说明

默认目录：`<project>/runs/<run_id>/gene_family_qc/<safe_tag(family)>/`

| 文件 | 内容 |
|---|---|
| `qc_results.tsv` | 全量 Candidate-level 结果（原始证据 + 每规则状态 + 综合 QC_Status/原因） |
| `qc_summary.tsv` | Genome 级各 QC 状态计数 |
| `qc_review_candidates.tsv` | Review + Flagged 清单 |
| `qc_unassessed.tsv` | Unassessed 清单 |
| `qc_parameters.json` | 参数版本、profile、规则配置、证据来源、导出设置、计数 |
| `qc_manifest.json` | 输入前后 SHA、输出 SHA、input_stability、warnings、计数 |
| `qc_evidence_match_report.json` | 证据表与目标 Run/Family 的键匹配/缺失/多余/范围外报告 |
| `filtered_candidates/*.fa` | 仅显式导出时产生；默认只包含 Passed |
| `filter_summary.tsv` | 仅显式导出时产生；按 Genome 汇总导出/排除/单独 Unassessed |
| `export_metadata.json` | 仅显式导出时产生；记录参数、缺失策略、各状态计数、排除数、文件路径 |

- 写文件使用同目录临时文件 + `os.replace` 原子替换；不写旧 B1/B2/integrated 或旧 Family QC 目录。
- 导出目录清理仅限新建 QC 输出目录下的 `filtered_candidates/`，不触碰旧输出。

## 8. 测试命令与结果

```text
cd D:/syri/PanVariome_Python
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider \
  tests/test_homology/test_gene_family_qc.py \
  tests/test_gui/test_gene_family_qc.py \
  tests/test_gui/test_project_b1_family_qc.py \
  tests/test_gui/test_project_b2_family_qc.py \
  tests/test_gui/test_project_integrated_results.py \
  tests/test_homology/test_alignment_qc.py -ra
```

结果：**110 passed, 0 failed, 0 warnings**（37.83 s）。

- 其中 Phase 1 核心测试：47 passed（继续通过）。
- 新增 Phase 2 测试：`tests/test_gui/test_gene_family_qc.py` 19 passed。
- 既有相关回归：44 passed（旧 Family QC / B1 / B2 / integrated / Alignment QC 全部通过）。
- 另运行既有 UI/CLI 扩展回归（Flet / B1 CLI / B1 outputs / B1 project）147 passed，1 个既有 matplotlib 警告，无失败。

覆盖的 Phase 2 验收点：证据正常导入、重复键报错、空键报错、未知 schema 报错、缺失候选键报告、多余证据键报告、错误 Run/Family 报错、B1 无证据 Not_Available 且不静默 Passed、B1 参考缺失 Not_Available、序列终止符/X/内部终止符、GFF3 exact ID/Parent、B2 三种 Evidence_Level 映射与追溯字段、integrated 证据映射与源字段保留、输入 SHA 前后不变、原始 FASTA/RBH/旧 QC 输出不变、输出结构完整、默认不产生过滤 FASTA、显式导出与 missing_evidence_policy 一致。

## 9. SHA256 与只读保护验证

- 每份 QC 输出 manifest 记录每个输入的 `sha256_before`、`sha256_after`、`unchanged`；真实 17 个 B1 Run 评估的 `inputs_unchanged` 均为 True。
- 真实 smoke 在评估前后对 phase26/phase27 三个真实项目的 **1245** 个文件计算 SHA256：**0 changed**。
- Phase 2.8A 证据 `CANDIDATE_EVIDENCE_MASTER.tsv` 前后 SHA 一致；没有写入原始项目目录或旧输出目录。
- B2/integrated fixture smoke 的原始 `pfam_hits.tsv`、`domain_evidence.tsv`、`candidates.tsv` 前后 SHA 一致，manifest inputs unchanged。
- 所有临时输出均位于临时目录并已清理；未修改原始数据、旧 Family QC 输出、B1/B2/integrated 原始结果。

## 10. 已知限制

- 真实 B2/integrated 正式 Run 未包含在提供的 Phase 2.6/2.7 `data_test` 项目中；两类适配通过现有测试夹具的临时项目 smoke 验证，未伪造真实数据。
- B2/integrated 无 motif/conflict 证据，统一记为 `Not_Available`；B2 的 domain 证据来自 `Evidence_Level` 映射，已显式记录来源/原值/映射并声明不是独立验证的完整结构域；不得将其解释为独立实验验证。
- B1 Gene Family QC 使用 B1 原始 Candidate-level 观察全集（含 `Non_RBH_NonFamily`），与 Phase 2.8A 1406 条口径一致；因此其候选数可能大于旧 Family QC 的最终候选 FASTA 子集（旧 Family QC 默认策略不变）。B1 native 长度按原始序列长度（含末尾终止符）计算，与 2.8A 长度口径兼容。
- 对于证据表缺失候选键/多余证据键，服务按报告与 warning 明确呈现且绝不 join 多余记录；当前不自动把非空 mismatch 当作致命错误（Run/Family 完全无匹配时致命报错）。调用方如需要强制零差异，应检查 `qc_evidence_match_report.json` 的 `missing_count/extra_count`。
- Phase 1 核心仅有一处边界修复（空/NA 的 `Sequence_Completeness_Status` 不回退到原生计数）；未改变规则语义或旧测试期望。
- 本阶段不包含 Controller、CLI、PySide6、Flet 集成，也未进行正式阈值/过滤参数设计；这些留待下一阶段明确指令。

## 11. 阶段结论与放行

- **Phase 2 状态：PASS**。
- 验收结论：核心服务测试全部通过；Phase 2.8A 正式 1406 条 Candidate-level 证据在 17 个真实 B1 Run 上 **1406/1406 精确匹配**，缺失 0、多余 0、特殊证据字段差异 0、RBH/Reverse_Best_Hit 差异 0；输入只读保护有效；B1/B2/integrated 三类 Run 适配和统一服务完成；默认不导出过滤 FASTA，显式导出与缺失策略一致。
- **本阶段已停止，未启动 Controller、CLI、PySide6 或 Flet；等待下一步明确指令。**

# Phase 2.8B — Phase 1 实施报告

- 日期：2026-12-26
- 阶段：Phase 1 — 核心参数和规则引擎
- 状态：**PASS**
- 下一阶段：Phase 2 可启动；本阶段已停止，未修改 Phase 2 范围文件

## 1. 已有代码检查

阅读并确认了现有调用链与测试夹具：

- B1 输出与候选服务：`src/panvariome/gui/services_project_b1_outputs.py`、`services_project_b1.py`
- B2 与 integrated 服务：`src/panvariome/gui/services_project_b2.py`、`services_integrated_results.py`
- 既有 Family QC / Alignment QC 模式：`src/panvariome/gui/pages/project/project_results.py`、`src/panvariome/flet_app/app.py`、`src/panvariome/gui/services_alignment_qc.py`、`src/panvariome/homology/family/alignment_qc.py`
- CLI 入口：`src/panvariome/cli_extended.py`
- 现有测试夹具：`tests/test_gui/test_project_b1_family_qc.py`、`test_project_b2_family_qc.py`、`test_project_integrated_results.py`、`test_flet_app.py`

本阶段未修改任何既有 B1/B2/integrated/Family QC 逻辑。

## 2. 本阶段实现

新增 `src/panvariome/homology/family/gene_family_qc.py`，纯函数、无文件 I/O：

- 统一版本和状态常量：`gene-family-qc/1`、`gene-family-qc-parameters/1`、
  `gene-family-qc-results/1`、`gene-family-qc-export-selection/1`。
- 单一规则状态：`Passed / Flagged / Not_Available / Not_Applicable / Off`。
- 综合 QC 状态及优先级：`Flagged > Unassessed > Review > Passed`。
  - `Flagged`：至少一个 required 规则失败；
  - `Unassessed`：无 required 失败，但至少一个 required 规则缺证据；
  - `Review`：required 均通过，但存在 advisory 问题（失败或 advisory 缺证据）；
  - `Passed`：启用的 required 规则通过且无 advisory 问题。
- 参数模型 `GeneFamilyQCParameters`：profile 选择、六类规则严重度覆盖、`ambiguous_x_policy`、
  `length_strong_outlier_low/high`、`missing_evidence_policy`、`export_review`、
  `export_flagged`；严格字段/取值校验、`from_dict` 未知键报错、JSON round-trip。
- 六个内置 Profile：`Generic`、`4CL`、`PAL`、`CHI`、`LDOX`、`BAHD`；
  每个 Profile 均含 `profile_id`、`profile_version`、`family_scope`、`rule_config`、
  `evidence_requirements`、`audit_readiness`、`limitations`。保留 Phase 2.8A 对
  CHI/LDOX 的 `Not_Ready`、BAHD 的 `Ready_For_Exploratory_Study`、4CL/PAL 的
  `Ready_With_Limitations`。
- 规则评估：
  - Domain：支持标准化 `Domain_Evidence_Status` 及兼容别名 `Target_Domain_Status`；
  - Motif：`Not_Established` 返回 `Not_Applicable`，缺证据返回 `Not_Available`；
  - Length：严格区分 `Length_Range_Status` 与 `Length_Outlier_Status`，默认
    `strong_outlier_only`；0.5/1.5 仅作为 Phase 2.8A 描述性边界，不作运行期自动优化；
  - Sequence：length-consistent、internal stop、length mismatch、empty、ambiguous X、
    非 X 非标准残基；
  - GFF3、Conflict/Manual Review 规则；
  - `evaluate_rule`、`evaluate_qc_row`、`evaluate_gene_family_qc` 均为纯函数，保留输入行
    原始字段（含 `RBH_Status`、`Reverse_Best_Hit_ID`、`Domain_Evidence_*` 追溯字段）。
- 参数/运行元数据：`ResolvedGeneFamilyQCParameters.metadata()` 包含
  `qc_version`、`parameter_schema`、`profile_id`、`profile_version`、`parameter_source`、
  `evidence_source`、`user_overrides`、`rbh_display_only=True`、
  `automatic_threshold_optimization=False`、`automatic_candidate_deletion=False`。
- 导出选择 `select_qc_export_rows`：默认只选择 `Passed`；`Review`/`Flagged` 需显式设置
  `export_review`/`export_flagged`；`Unassessed` 由 `missing_evidence_policy`
  (`exclude`/`keep`/`separate`) 控制；导出选择不修改任何原始 QC_Status。
- 汇总 `summarize_gene_family_qc`：按 Genome/任意分组统计 Passed/Review/Flagged/Unassessed。

## 3. 文件清单

### 新增文件
- `src/panvariome/homology/family/gene_family_qc.py`
- `tests/test_homology/test_gene_family_qc.py`
- `docs/PHASE28B_GENE_FAMILY_QC_PHASE1_REPORT.md`

### 修改文件
- 无（本阶段未修改既有源码/测试/服务接口）

## 4. 测试结果

命令（Python 3.12.10，禁用 bytecode 与 pytest cache）：

```text
cd D:/syri/PanVariome_Python
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider tests/test_homology/test_gene_family_qc.py -ra
```

结果：**47 passed, 0 failed, 0 warnings**（约 2.0 s）。

覆盖：Profile 元数据与规则默认值、Profile 解析、参数校验/round-trip/schema、
解析参数与 user_overrides、全部六类规则状态、长度字段区分与描述性边界、
ambiguous X 策略、综合状态优先级、CHI Not_Established、导出默认/显式策略、
导出不改变 QC_Status、元数据追溯字段、无输入变异、原始字段保留、空输入安全。

## 5. 已知限制（本阶段）

- 本阶段仅实现核心参数和规则引擎；尚未实现 Phase 2 的 Phase 2.8A 证据表读取/键校验、
  B1/B2/integrated 证据适配、服务层输出/`export_metadata.json`、`qc_manifest.json`。
- 尚未接入 Controller、CLI、PySide6、Flet；尚未执行真实数据 Smoke Test（Phase 6）。
- 不包含任何自动阈值优化、自动候选删除、Pfam/motif 重新扫描。
- 未改旧 Family QC 输出、B1/B2/integrated 算法或数据。

## 6. 阶段状态与放行条件

- 当前阶段状态：**PASS**
- 下一阶段 Phase 2：**允许启动，但需等待用户明确指令；本阶段未自动跨阶段。**

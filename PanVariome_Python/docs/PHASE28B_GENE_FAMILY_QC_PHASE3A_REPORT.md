# Phase 2.8B — Phase 3A 实施报告
## Gene Family QC Controller Integration

- 日期：2026-12-26
- 阶段：Phase 3A（仅 Controller 层）
- 最终状态：**PASS**
- 停止状态：Phase 3A 已完成并停止；未开始 Phase 3B/3C，未修改 CLI、PySide6、Flet UI

## 1. Controller 架构设计

### 1.1 接入位置与独立性

新增独立 Controller `GeneFamilyQCController`，位于现有 Controller 包：

- `src/panvariome/gui/controllers/gene_family_qc_controller.py`
- 通过 `src/panvariome/gui/controllers/__init__.py` 导出

设计原则：

- 不修改 `ProjectController` 的构造参数、公共方法、信号或生命周期；未对既有 Controller 做重构。
- 复用现有 Controller 约定：可脱离 Qt/QApplication 单测；`open_project` 管理项目；
  同步方法直接返回结构化对象；后台入口沿用 `runner.submit(fn, ctx, **kwargs)` 的
  `TaskRunner` 调用方式（可在测试中用 duck-typed runner 替代）。
- 所有 QC 规则、证据适配、证据匹配、候选评估、结果文件读写、过滤导出逻辑都在
  Phase 1 核心与 Phase 2 服务层内；Controller 不复制任何算法或文件处理逻辑。
- 未修改 B1/B2/RBH/integrated 原始算法、旧 Family QC 服务与默认行为、R/Shiny、
  `syri_suite`、`syri_online`，未重新运行 Pfam/HMMER/motif 扫描，未重算 RBH，
  未自动优化阈值或删除候选。

### 1.2 与 Phase 2 服务层的调用关系

Controller 直接调用已验收的 Phase 2 公共接口：

| 功能 | 调用的 Phase 2 服务接口 |
|---|---|
| 评估 | `services_gene_family_qc.evaluate_gene_family_qc` |
| 显式导出 | `services_gene_family_qc.export_gene_family_qc_filtered` |
| 读取指定结果 | `services_gene_family_qc.read_gene_family_qc_result` |
| 历史结果列表 | `services_gene_family_qc.list_gene_family_qc_results` |
| 方法/Profile/Schema | `gene_family_qc_methods` / `gene_family_qc_profiles` / `gene_family_qc_parameter_schema` |
| 证据前置校验 | `import_candidate_evidence`（只做 schema/复合键校验，不复制校验逻辑） |
| 参数模型 | Phase 1 `GeneFamilyQCParameters`、`resolve_parameters`、`resolve_profile`、`parameter_schema` |
| Run/Family 枚举 | 复用既有 `services_project_b1*`、`services_project_b2`、`services_integrated_results` 的只读查询 |

参数默认值、规则语义、Profile 限制、版本信息全部来自 Phase 1/2，Controller 不修改
内置 Profile 默认规则。

### 1.3 返回数据结构

新增独立 dataclass：

- `GeneFamilyQCControllerState`（枚举常量：`IDLE / VALIDATING / RUNNING / SUCCEEDED / FAILED / CANCELLED`）
- `GeneFamilyQCControllerResult`
- `GeneFamilyQCControllerError`
- `GeneFamilyQCControllerException`（继承 `PanVariomeError`，携带结构化 `error`）
- `GeneFamilyQCControllerProgress`
- `GeneFamilyQCErrorCode`（结构化错误码常量）

`GeneFamilyQCControllerResult` 包含：

- `ok`, `status`, `run_id`, `project_root`, `project_id`, `source_type`, `family_id`
- `profile_id`, `profile_version`, `qc_version`, `result_dir`
- `summary`（含 `counts` / `total_candidates` / `by_genome` / `rule_distributions`（读取结果时）等）
- `error_message`, `error`
- `counts`（Passed/Review/Flagged/Unassessed）、`summary_rows`
- `parameter_summary`, `parameter_source`
- `evidence_match_report`, `warnings`, `files`
- `exported`, `export_info`
- `result_count`, `inputs_unchanged`, `created_at`, `duration_ms`, `context`
- 支持 `to_dict()` 序列化，便于后续 CLI/UI 直接使用

候选级结果不丢字段：`get_candidates()` 返回 Phase 2 `qc_results.tsv` 的原始行字典，
保留实际 schema 的全部列，包括：

`Candidate_Protein_ID`（实际 schema 的候选 ID）、`QC_Status`、
`Domain_Evidence_Status` / `Domain_Evidence_Source` / `Domain_Evidence_Original` /
`Domain_Evidence_Mapping`、`Motif_Status`、`Length_Range_Status`、
`Length_Outlier_Status`、`Sequence_Completeness_Status`、`GFF3_Support_Status`、
`Evidence_Conflict_Status`、`RBH_Status`、`Reverse_Best_Hit_ID`，以及
6 个规则输出列（`Domain_QC_Status`、`Motif_QC_Status`、`Length_QC_Status`、
`Sequence_QC_Status`、`GFF3_QC_Status`、`Conflict_QC_Status`）、`QC_Reasons`、`QC_Rule_Details`。

注：Phase 2 实际输出使用 `Candidate_Protein_ID`、`GFF3_Support_Status`、
`Evidence_Conflict_Status`，Controller 按阶段要求“以 Phase 2 实际输出 schema 为准”，
不重命名、不删减字段。

## 2. 新增与修改文件清单

### 新增文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/gui/controllers/gene_family_qc_controller.py` | 独立 Gene Family QC Controller（参数、运行管理、状态/错误、查询、显式导出） |
| `tests/test_gui/test_gene_family_qc_controller.py` | 27 条 Controller 测试（A–F 覆盖） |
| `docs/PHASE28B_GENE_FAMILY_QC_PHASE3A_REPORT.md` | 本报告 |

### 修改文件

| 文件 | 说明 |
|---|---|
| `src/panvariome/gui/controllers/__init__.py` | 导出 `GeneFamilyQCController` 及相关数据结构；`ProjectController` 导出保持不变 |

未修改 CLI、PySide6、Flet、B1/B2/integrated 算法、旧 Family QC 服务、Phase 1/2 核心与服务、
R/Shiny、`syri_suite`、`syri_online`、真实数据或数据库。

## 3. Controller 公共接口及调用示例

### 3.1 接口清单（供后续 CLI / PySide6 / Flet 复用）

```text
# 项目与发现
GeneFamilyQCController(root=None, *, on_progress=None)
open_project(root) -> dict
set_project(root) -> dict
state -> GeneFamilyQCControllerState
state_value -> str
is_busy -> bool
state_snapshot() -> dict
last_result / last_error / last_progress / last_run_context
supports_cancellation -> False
can_cancel() -> False

# 参数 / Profile / Schema
available_sources() -> list[str]                       # ["b1","b2","integrated"]
normalize_source_type(source_type) -> str
available_profiles() -> list[dict]                     # 6 个 Profile：版本、规则、限制、readiness
profile_info(profile="auto", *, family_id=None) -> dict
parameter_schema() -> dict
default_parameters(profile="auto", *, family_id=None) -> dict
resolve_parameters(profile="auto", overrides=None, *, family_id=None, parameters=None) -> dict
validate_parameters(profile="auto", overrides=None, *, family_id=None, parameters=None) -> dict

# 选择项查询（只读）
list_qc_runs(source_type="all") -> list[dict]
list_families(source_type, run_id) -> list[dict]

# QC 运行
evaluate(source_type, run_id, family_id, *, profile="auto", overrides=None,
         parameters=None, evidence=None, out_dir=None) -> GeneFamilyQCControllerResult
submit_evaluate(runner, source_type, run_id, family_id, *, profile="auto",
                overrides=None, parameters=None, evidence=None, out_dir=None) -> task

# 结果查询（全部复用 Phase 2 服务）
list_results(*, run_id=None, source_type=None) -> list[dict]
list_history(*, run_id=None, source_type=None) -> list[dict]
get_latest_result(*, source_type=None) -> GeneFamilyQCControllerResult | None
get_result_by_run_id(run_id, family_id=None, *, source_type=None, out_dir=None)
read_result(run_id, family_id, *, out_dir=None, source_type=None)
get_status_counts(run_id, family_id, *, out_dir=None, source_type=None) -> dict[str, int]
get_rule_status_distributions(run_id, family_id, *, out_dir=None, source_type=None) -> dict
get_candidates(run_id, family_id, *, out_dir=None, source_type=None) -> list[dict]
get_review_candidates(...) -> list[dict]               # QC_Status == Review
get_flagged_candidates(...) -> list[dict]              # QC_Status == Flagged
get_review_and_flagged_candidates(...) -> list[dict]   # 服务 qc_review_candidates.tsv 原样
get_unassessed_candidates(...) -> list[dict]

# 显式导出
export_filtered(source_type, run_id, family_id, *, profile="auto", overrides=None,
                parameters=None, evidence=None, out_dir=None,
                missing_evidence_policy=None, export_review=None,
                export_flagged=None) -> GeneFamilyQCControllerResult

# 取消
cancel() -> NoReturn                                   # 明确抛 cancel_not_supported
```

### 3.2 调用示例

```python
from panvariome.gui.controllers import GeneFamilyQCController

controller = GeneFamilyQCController("D:/path/to/project")

# Profile 与参数
profiles = controller.available_profiles()
defaults = controller.default_parameters("4CL")
resolved = controller.validate_parameters(
    "4CL", {"motif_rule": "required"}, family_id="4CL")

# 评估（默认只评估与写 QC 报告，不生成过滤 FASTA）
result = controller.evaluate(
    "b1", "B1Batch_xxx", "F3H",
    evidence="path/to/CANDIDATE_EVIDENCE_MASTER.tsv",
    profile="4CL",
)
print(result.status, result.counts, result.result_dir)

# 结果查询
counts = controller.get_status_counts(result.run_id, result.family_id)
dist = controller.get_rule_status_distributions(result.run_id, result.family_id)
candidates = controller.get_candidates(result.run_id, result.family_id)
review = controller.get_review_candidates(result.run_id, result.family_id)
unassessed = controller.get_unassessed_candidates(result.run_id, result.family_id)

# 显式导出（只有此处才生成过滤 FASTA）
exported = controller.export_filtered(
    "b1", "B1Batch_xxx", "F3H",
    evidence="path/to/CANDIDATE_EVIDENCE_MASTER.tsv",
    profile="4CL",
    export_review=False,
    export_flagged=False,
    missing_evidence_policy="exclude",
)

# 后台执行（复用现有 TaskRunner）
# controller.submit_evaluate(task_runner, "b1", "B1Batch_xxx", "F3H", profile="4CL")
```

## 4. 状态管理与异常处理机制

### 4.1 状态转换

正常流程：

```text
IDLE -> VALIDATING -> RUNNING -> SUCCEEDED
                  \-> FAILED（校验失败/服务失败/导出失败）
```

- 每次 `evaluate` / `export_filtered` / `submit_evaluate` 由 `_begin_operation` 在锁内
  设置活动标记与 `VALIDATING`；若已有操作进行，立即抛出结构化
  `duplicate_run_request`，不并发写同一输出目录、不改变当前活动操作状态。
- 同步操作在校验与参数解析期间保持 `VALIDATING`，调用 Phase 2 服务前转 `RUNNING`；
  成功转 `SUCCEEDED`，异常转 `FAILED`。
- `submit_evaluate` 提交前同步校验并置 `VALIDATING`；后台任务启动后置 `RUNNING`，
  完成后置 `SUCCEEDED`/`FAILED`，在 `finally` 中释放活动标记。
- `on_progress` 回调接收 `GeneFamilyQCControllerProgress(state, stage, message, current, total, at)`；
  阶段为 `VALIDATING / RUNNING / COMPLETED / FAILED`，不伪造服务层不存在的细粒度进度。
- 每次成功运行结果保存到 `last_result` 与 `last_run_context`；失败保存 `last_error`。
  运行上下文同时由 Phase 2 服务写入 `qc_parameters.json` / `qc_manifest.json`（不另造重复文件）。

取消：

- 底层 Phase 2 服务是原子同步调用，没有安全取消检查点，因此不伪造取消能力：
  `supports_cancellation = False`、`can_cancel() == False`；`cancel()` 明确抛出
  `cancel_not_supported`，不改变当前状态，不发出 `CANCELLED`。
- `CANCELLED` 仅作为协议常量出现在状态枚举中，实际不会被 Controller 置入。

### 4.2 结构化错误

`GeneFamilyQCControllerException` 继承 `PanVariomeError`，携带：

```text
code              结构化错误码
message           可读错误信息
detail            原始异常 traceback/上下文
exception_type    原始异常类型
context           project/run/family/source/out_dir 等排查上下文
original_exception 原始异常对象
to_dict()         可序列化字典
```

已覆盖的错误码/场景：

| 错误码 | 场景 |
|---|---|
| `project_not_set` | 未打开项目 |
| `project_not_found` | 项目目录/project.json 不存在 |
| `project_invalid` | project.json 损坏或无法加载 |
| `invalid_source_type` | 来源不是 b1/b2/integrated（含别名规范化） |
| `invalid_arguments` | run_id/family_id/runner 等参数缺失 |
| `run_not_found` | B1/B2/integrated Run 不存在 |
| `family_not_found` | B1 Family / B2 Model / integrated Family 不存在 |
| `input_file_not_found` | 证据文件或适配器输入文件不存在 |
| `input_schema_incompatible` | 证据表 schema/表头/缺列/空表不兼容 |
| `composite_key_invalid` | 证据表空复合键或重复复合键 |
| `input_read_error` | 输入读取/解析失败 |
| `unknown_profile` | Profile 不存在 |
| `invalid_parameters` | 参数非法、字段未知、规则全关、profile 选择冲突、缺失证据策略非法 |
| `invalid_out_dir` | 评估输出路径不可用 |
| `duplicate_run_request` | Controller 正在运行 / TaskRunner 忙，拒绝重复提交 |
| `cancel_not_supported` | 调用不支持的取消 |
| `qc_run_failed` | Phase 2 QC 服务运行异常（含原始异常上下文） |
| `result_not_found` | 指定 Run/Family 结果不存在 |
| `result_corrupted` | 结果文件缺失/截断/JSON 损坏/缺少 QC_Status 或规则列 |
| `export_path_not_writable` | 导出路径不可写/非目录/PermissionError |
| `export_failed` | 导出服务失败或未生成 `export_metadata.json` |
| `input_modified` | 导出前后检测到原始输入 SHA 变化 |

不静默忽略错误：失败会记录 `last_error`、写日志并抛出结构化异常；读取查询失败记录
`last_error` 但不更改运行状态；`export_filtered` 失败绝不返回成功结果。

## 5. 测试命令与完整测试结果

测试环境：`C:/Users/Shenshulin/AppData/Local/Programs/Python/Python312/python.exe`
（Python 3.12.10，含 pytest / pandas / rich）。

### 5.1 Phase 3A 新增测试 + Phase 1/2 + 相关回归

```bash
python -m pytest \
  tests/test_homology/test_gene_family_qc.py \
  tests/test_gui/test_gene_family_qc.py \
  tests/test_gui/test_gene_family_qc_controller.py \
  tests/test_gui/test_project_b1_family_qc.py \
  tests/test_gui/test_project_b2_family_qc.py \
  tests/test_gui/test_project_integrated_results.py \
  tests/test_homology/test_alignment_qc.py \
  tests/test_gui/test_project_controller.py -q
```

结果：**154 passed in 80.48s**（0 failed, 0 warnings）

其中：

- Phase 3A 新增 `tests/test_gui/test_gene_family_qc_controller.py`：**27 passed**（单独运行 23.99s）
  - A. 基础初始化：Controller 初始化、默认状态、Profile 列表、默认参数、Parameter schema、项目打开
  - B. 参数管理：6 种 Profile 解析、auto 解析、用户覆盖与来源追溯、非法参数/未知 Profile 拒绝、CHI/LDOX `Not_Ready` 限制保留
  - C. QC 运行：B1 / B2 / integrated 评估成功、Domain_Evidence_* 溯源字段、RBH/Reverse 字段保留、重复并发提交控制、服务异常结构化传递、状态转换、进度事件、TaskRunner 后台提交与重复保护
  - D. 结果读取：最新结果、按 Run ID 查询、历史列表、Summary/状态计数、规则维度分布、候选字段完整性、Review/Flagged/Unassessed 列表、损坏结果报错
  - E. 导出：默认仅 Passed、不调用导出不生成过滤 FASTA、显式 Review/Flagged 权限、Unassessed missing_evidence_policy（exclude/keep/separate）、导出不改变 QC_Status、导出失败结构化错误且不报告部分成功、导出前后输入 SHA 校验
  - 其他：项目/Run/Family/证据 schema/复合键/输出路径错误、取消不支持且状态保持
- Phase 1 核心测试：`tests/test_homology/test_gene_family_qc.py` 全部通过
- Phase 2 服务测试：`tests/test_gui/test_gene_family_qc.py` 全部通过
- 既有 B1/B2/integrated Family QC 与 Alignment QC 回归：全部通过

### 5.2 Flet 回归（确认 Controller 包导出未影响既有入口）

```bash
python -m pytest tests/test_gui/test_flet_app.py -q
```

结果：**77 passed, 1 warning**（既有 matplotlib 多图 warning，无失败；未修改 Flet 代码）

## 6. 真实数据 Smoke Test 结果

只读使用以下真实 Phase 2.8A/26/27 B1 测试输入：

- 项目：`D:/syri/data_test/audit/phase26_single_run/project`（89 files）、
  `D:/syri/data_test/audit/phase27_multi_validation/01_batch1/project`（578 files）
- 证据表：`D:/syri/data_test/audit/phase28A_evidence_audit/07_integrated_evidence/CANDIDATE_EVIDENCE_MASTER.tsv`

为不向真实项目写入任何文件，评估输出写入临时镜像目录，再使用临时镜像根（复制
`project.json`）通过 Controller 验证历史列表/读取/按 Run 查询；临时目录测试后自动删除。

| Family | Run_ID | 候选数 | Passed | Review | Flagged | Unassessed | 与服务层差异 | 历史读取 | 未调用导出无 FASTA |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| BAHD | B1Batch_20261225-232608-5f1b | 227 | 91 | 58 | 78 | 0 | 0 | OK | OK |
| 4CL | B1Batch_20261225-234522-f7a2 | 100 | 10 | 40 | 50 | 0 | 0 | OK | OK |
| PAL | B1Batch_20261225-234615-6b77 | 21 | 16 | 0 | 5 | 0 | 0 | OK | OK |
| CHI | B1Batch_20261225-234705-ed2c | 13 | 9 | 0 | 4 | 0 | 0 | OK | OK |
| LDOX | B1Batch_20261225-234758-56c3 | 187 | 0 | 187 | 0 | 0 | 0 | OK | OK |

逐项验证结果：

1. Controller 正确解析项目、Run 和 Family（含 profile 与 family 匹配）。
2. Controller 正确调用 Phase 2 `evaluate_gene_family_qc`（直接服务对照结果存在）。
3. 结果候选数量与服务层一致（5/5 完全一致）。
4. QC_Status 分布与服务层及 Phase 2 基线一致（5/5 完全一致）。
5. `Domain_Evidence_Status/Source/Original/Mapping` 四个字段完整保留（字段缺失 0）。
6. `RBH_Status`、`Reverse_Best_Hit_ID` 不丢失；与服务层逐候选字段差异 **0**。
7. 历史结果可由 Controller 正确列出、读取、按 Run ID 查询（镜像 root 验证通过）。
8. 未调用 `export_filtered` 时输出目录无 `filtered_candidates/` 与 `export_metadata.json`，
   真实项目中也未创建 `gene_family_qc/` 目录。
9. 真实输入文件 SHA256 前后对比（见下节）变化 0。

Smoke 输出摘要：`SMOKE_PASS`。

## 7. SHA256 保护验证

- 对真实项目全部文件计算前后 SHA256：
  - 真实文件总数：**667**（phase26 项目 89 + phase27/01_batch1 项目 578）
  - 文件列表前后一致：**True**
  - SHA256 变化文件数：**0**
  - 真实项目中新增 `gene_family_qc` 目录：**0**
- `CANDIDATE_EVIDENCE_MASTER.tsv` 前后 SHA256 一致（`6bab22e286f90ffb...` 未变化）。
- 单元测试中导出前后也校验了证据、project.json、B1 任务输入文件 SHA 不变，
  manifest `inputs_unchanged=true` / `input_stability=UNCHANGED`。
- 测试与 Smoke 均未修改任何真实原始数据、B1/B2/integrated 原始输出、旧 Family QC 输出。

## 8. 已知限制

1. **取消能力不支持（未伪造）**：Phase 2 服务为原子同步执行，无安全取消检查点；
   `cancel()` 明确抛 `cancel_not_supported`，`supports_cancellation=False`。
   后台任务可被 `TaskRunner` 提交，但任务内部不能中途安全中止。
2. **自定义 out_dir 的历史发现限制**：`list_gene_family_qc_results` 按 Phase 2 约定只扫描
   `<project>/runs/*/gene_family_qc/*`；若调用方用 `out_dir` 写到项目外/非标准位置，
   该结果不会出现在 `list_results/get_latest_result/get_result_by_run_id` 的默认索引中，
   需显式调用 `read_result(..., out_dir=...)`。这是 Phase 2 服务既有行为，Controller 未修改。
3. **导出部分文件残留**：若服务在写出多个文件的中途发生 I/O 失败，已原子写出的
   个别文件可能仍留在磁盘；Controller 会明确失败（抛结构化异常、不入成功状态、
   `last_result` 不更新为导出成功），但未做跨文件回滚。
4. **参数来源语义**：Controller 的 `parameter_source` 沿用 Phase 1 核心元数据语义
   （显式选择 Profile 或覆盖规则记为 `profile_plus_user_overrides`，纯 `auto`+无覆盖记为
   `profile_default`）；同时保留 Phase 2 服务的 `service_parameter_source`
   （`phase28b_service:profile_default` / `phase28b_service:caller_parameters`）。
5. **真实数据覆盖范围**：提供的真实数据中只有 B1 Run，没有真实 B2/integrated Run；
   B2 与 integrated 的 Controller 集成按 Phase 2 同样方式，使用现有测试夹具的临时项目
   完整验证，未伪造真实数据。
6. **评估返回体不内联候选列表**：`evaluate()` 返回统计/摘要/文件路径；候选级明细通过
   `get_candidates()` / `read_result()` 复用 Phase 2 服务读取，避免在运行结果中重复大表。
7. **UI/CLI 接口未暴露**：按阶段范围未新增 CLI 命令、PySide6/Flet 页面或控件；
   后续 Phase 3B/3C 可直接复用本节 Controller 接口清单。

## 9. 是否满足进入 Phase 3B 的条件

**满足。** Phase 3A 验收项逐项结果：

- [x] 新 Controller 独立实现并可调用
- [x] B1 / B2 / integrated 三种来源均可接入
- [x] Profile 与参数管理正确（6 Profile、auto、默认值、覆盖、校验、来源、限制）
- [x] QC 运行、结果读取和显式导出正确
- [x] 状态管理和异常处理完整（IDLE/VALIDATING/RUNNING/SUCCEEDED/FAILED；取消明确不支持）
- [x] Phase 1/2 全部测试通过
- [x] 新增 Controller 测试全部通过（27/27）
- [x] 真实 B1 Smoke Test 通过（5 个代表 Family）
- [x] 原始输入 SHA256 不变（667 真实文件变化 0；证据文件不变）
- [x] 旧功能回归无失败（154 passed；Flet 77 passed）
- [x] 阶段报告完整

建议下一步进入 **Phase 3B（CLI 集成）**，但按停止条件本阶段已完成并立即停止，
不启动 Phase 3B/3C，不修改 CLI、PySide6 或 Flet，等待用户下一步明确指令。

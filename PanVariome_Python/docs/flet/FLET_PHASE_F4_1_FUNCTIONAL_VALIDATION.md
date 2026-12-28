# Flet v2 Phase F4.1：功能闭环与交互修复

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
基线：`docs/flet/FLET_V2_FUNCTIONAL_AUDIT_AND_REPAIR.md`  
范围：修复现有 Flet 页面；未开始 F5；未打包 EXE。

## 0. 结论

本阶段修复 **B1/B2 必须手动 Save 才能 Run** 的问题，并补充配置缺失/失败状态处理。

- B1/B2 Run 现在先自动保存当前页面配置，保存失败不提交任务；
- 运行前检查 B1 必需的 Reference Proteome；
- Run 运行期间禁用按钮，阻止重复提交；
- 任务失败显示 `reported_errors`，不再显示“完成”；
- 真实 Service 验证：Preparation、B1、B2 小任务可执行；MCScanX 因测试 Genome 只有 1 个基因而失败（数据限制，不是页面逻辑错误）；
- GUI 鼠标交互仍 **NOT VERIFIED**，原因是没有可用的 Flet GUI 自动化驱动/人工桌面操作环境。

**当前仍不满足“重新打包并宣称 Flet 功能完成”的条件。**

## 1. B1/B2 UX 修复

### B1

`B1View`：

- `Run B1` 先调用 `_save_config()`；
- 自动保存 Family FASTA、Reference Proteome；
- 没有 Family FASTA → 明确错误；
- 没有 Reference Proteome → 明确错误，不提交任务；
- 保存失败 → 不提交任务；
- 运行中 `_busy=True`，Run/Save 按钮禁用；
- 完成后按 `result["ok"]` 显示“完成”或“失败 + reported_errors”；
- 页面刷新时读取项目已有 B1 配置，避免“明明配置过却还要重新选”。

### B2

`B2View`：

- `Run B2` 先自动保存 HMM 配置；
- 没有 HMM → 明确错误；
- 保存失败 → 不提交；
- 运行中禁用按钮，阻止重复提交；
- 完成/失败按 `result["ok"]` 显示；
- 页面刷新时读取项目已有 B2 配置。

## 2. 统一任务调度检查

现状：

| 页面 | 任务方式 | 取消 | 进度 |
| --- | --- | --- | --- |
| B1/B2 | `asyncio.to_thread` | 无 | 无 |
| Preparation | `asyncio.to_thread` | 无 | 无 |
| SyRI | `asyncio.to_thread` + `cancel` event | 有 | 粗粒度 |
| MCScanX | `asyncio.to_thread` + Ctx | 无 | 无 |
| OG | 导入同步操作 | 无 | 无 |

结论：

- 页面级任务都能在后台线程执行，不阻塞 Flet；
- B1/B2/Preparation/MCScanX 没有统一 Task Adapter，也没有取消；
- 这是 P2 架构问题，本阶段未大规模重写；
- 已确认不会与 PySide6 TaskRunner 混用，Flet 不依赖 Qt 信号。

## 3. 真实功能测试

测试项目：`dev/flet_f4_1/project_prep`（TAIR10Chr4 prepared）。

### Genome Preparation

```python
controller.prepare(["TAIR10Chr4"], force=True)
```

结果：`ok=True`，生成 prepared 产物。

状态：**PASS（Service 级）**；Flet 按钮点击 NOT VERIFIED。

### B1

使用清洗后的 Family FASTA + 同源 Reference Proteome：

```python
controller.save_b1_config(...)
services_project_b1.run_b1_task(ctx, root, genome_ids=["TAIR10Chr4"])
```

结果：

- B1Run 创建；
- 缓存发布；
- `success=1, failed=0`；
- `ok=True, status=succeeded`。

状态：**PASS（Service 级）**；Flet 自动保存/点击 NOT VERIFIED。

### B2

```python
controller.save_b2_config("Pkinase.hmm", family_label="Pkinase")
services_project_b2.run_b2_task(ctx, root, genome_ids=["TAIR10Chr4"])
```

结果：

- 配置保存成功；
- 任务返回 `ok=True, status=partial`；
- 报错 `LerChr4: DNA→蛋白翻译失败`，是测试输入本身只有部分 Genome 有效，非页面调用错误。

状态：**PASS（Service 级，partial）**；Flet 点击 NOT VERIFIED。

### MCScanX

对 `TAIR10Chr4` 运行：

```text
PanVariomeError: TAIR10Chr4 可用基因少于 2 个，无法分类
```

原因：测试 Genome 只有 1 个基因，不满足 MCScanX 最低输入要求。  
状态：**FAIL（测试数据限制）**；Flet 错误提示路径存在，但未做鼠标验证。

### SyRI

Phase 1E-3 真实四组与取消测试通过；Flet `SyriView` 仍使用相同后端，但 Flet 控件点击 NOT VERIFIED。

## 4. 页面功能状态

| 页面 | 状态 |
| --- | --- |
| Project Overview | NOT VERIFIED（Service 可读，Flet 点击未验证） |
| Genome Collection | NOT VERIFIED（Controller 测试通过，Flet 文件选择未验证） |
| Genome Preparation | PASS（Service）/ NOT VERIFIED（Flet UI） |
| Unified Results | NOT VERIFIED |
| Settings | NOT IMPLEMENTED（只读展示） |
| Run Logs | NOT VERIFIED |
| B1 Sequence | PASS（Service）/ NOT VERIFIED（Flet UI） |
| B2 Pfam HMM | PASS（Service partial）/ NOT VERIFIED（Flet UI） |
| OG Analysis | NOT VERIFIED；高级面板 NOT IMPLEMENTED |
| Minimap2 + SyRI | 后端 PASS / Flet UI NOT VERIFIED |
| MCScanX | FAIL（测试数据不足）/ Flet UI NOT VERIFIED |

## 5. 修改文件

| 文件 | 修改 |
| --- | --- |
| `src/panvariome/flet_app/app.py` | B1/B2 自动保存、必需输入检查、防重复提交、失败状态、已有配置回填 |
| `tests/test_gui/test_flet_app.py` | Flet 页面构造 smoke tests（12 项） |

未修改 Controller/Service 核心计算、SyRI/minimap2 后端、Runtime、spec、正式 EXE、历史包。

## 6. 测试结果

```bash
py -3.12 -m pytest tests/test_gui/test_flet_app.py tests/test_gui/test_project_overview.py tests/test_gui/test_project_batch_import.py tests/test_gui/test_gui_navigation.py tests/test_gui/test_window.py tests/test_gui/test_syri_page.py -q
```

**64 passed。**

Flet Web：

```bash
flet run --web -p 8559 flet_entry.py
```

HTTP 200；不代表控件交互通过。

## 7. 未实现 / 未验证

- Flet 真实鼠标点击：NOT VERIFIED；
- FilePicker 真实弹窗与返回：NOT VERIFIED；
- B1/B2 Flet 自动保存流程：代码已改，UI 未点击验证；
- B1/B2/Preparation/MCScanX 取消：未实现；
- OG 高级面板：NOT IMPLEMENTED；
- SV Analysis：NOT IMPLEMENTED（F5）；
- Settings 编辑保存：NOT IMPLEMENTED；
- 统一 Flet Task Adapter：未完成，当前为页面级 `asyncio.to_thread`；
- 打包新 EXE：未执行。

## 8. 是否达到重新构建条件

**尚未达到。**

需要先：

1. 在可交互 Windows 桌面完成 B1/B2 自动保存 + Run 的鼠标验证；
2. 验证 FilePicker、Genome 导入、Preparation、Unified Results、Logs；
3. 完成 OG/SV 或明确暂不纳入；
4. 再决定统一 Task Adapter 和取消能力。

本阶段到此停止，等待批准。

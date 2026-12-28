# SyRI Phase 1E-3：缺陷修复前只读审计

日期：2026-12-08  
依据：`docs/minimap2_windows/SYRI_WINDOWS_PHASE1E2_REAL_GUI_VALIDATION.md`  
范围：审计两个已确认缺陷的最小修复面；本文件生成时尚未实施修复。

## 1. 缺陷 A：ProjectController 接口不匹配

### 1.1 根因

当前源码：

- `src/panvariome/gui/controllers/project_controller.py:40`
  ```python
  def open_project(self, root: str | Path) -> dict[str, Any]:
  ```
- `src/panvariome/gui/services_syri.py:47`
  ```python
  payload = controller.open_project()
  ```

真实 Controller 要求 `root`，Service 无参调用，导致 Phase 1E-2 中真实 `SyriPage.refresh()` 初始化失败：

```
TypeError: ProjectController.open_project() missing 1 required positional argument: 'root'
```

GUI 单元测试此前使用 FakeController 的无参 `open_project()`，掩盖了该问题。

### 1.2 可用状态

- `ProjectController.root: Path | None`，打开项目时由 `open_project(root)` 设置；
- `has_project()` 检查 `root/project.json`；
- `open_project(self.root)` 返回 `{"ok": True, "root": ..., "project": project_dict}`；
- `project["genomes"][i]["dna_fasta"]` 为原始 DNA FASTA 路径；
- `GenomeInput` 模型无需修改；
- 项目 Genome 只读引用，不复制、不移动、不修改原始 FASTA。

### 1.3 最小修复

仅修改 `src/panvariome/gui/services_syri.py`：

```python
if controller.root is None:
    return []
payload = controller.open_project(controller.root)
```

若 `root` 为 `None` 或项目无 `genomes`，返回空列表。不使用 FakeController 签名作为依据。

## 2. 缺陷 B：Cancel 未终止外部进程

### 2.1 现状

- `src/panvariome/gui/workers.py:TaskRunner.cancel()` 只设置 `TaskContext._cancelled=True`；
- `TaskContext.check()` 只在任务函数主动调用时抛 `Cancelled`；
- `SyriPage` 的 Cancel 按钮连接到 `runner.cancel()`；
- `services_syri.run_syri_task()` 当前没有把 `ctx.cancelled` 传给后端；
- `src/panvariome/integrations/syri.py:_run_process_tree()` 持有真实子进程句柄：
  - Windows `CREATE_NEW_PROCESS_GROUP`；
  - timeout 时 `CTRL_BREAK_EVENT`，再 `taskkill /PID <pid> /T /F`；
  - 但这套逻辑只在 timeout 时触发，cancel 无法触达。

Phase 1E-2 实测：Cancel 后任务仍跑到 `WARNING`，并追加警告“已收到取消请求；未声称已终止外部进程”。

### 2.2 最小修复原则

不能在 GUI 里另起一套进程管理；必须复用后端 `_run_process_tree()` / `_terminate_tree()` 的 PID 进程树清理机制。

允许对 `src/panvariome/integrations/syri.py` 做最小扩展：

1. `RunStatus` 增加 `CANCEL_REQUESTED` 与 `CANCELLED`；
2. `_run_process_tree(..., cancel=None)`：
   - 轮询等待子进程；
   - `cancel()` 返回 True 时调用现有 `_terminate_tree(proc)`；
   - 返回 `cancelled=True`；
3. `run_syri_paf(..., cancel=None)` 与 `run_syri_from_fasta(..., cancel=None)` 传递 cancel；
4. 任一阶段取消：
   - 状态设为 `CANCELLED`；
   - 不提交结果；
   - 写诊断 JSON；
   - 清理临时目录；
   - 不覆盖历史结果。

### 2.3 Service / GUI 适配

`services_syri.run_syri_task(ctx, ...)` 调用后端时传：

```python
cancel=lambda: ctx.cancelled
```

后端返回 `CANCELLED` 后，GUI 结果表显示该状态。`TaskRunner` / `TaskContext` 不需要修改。

页面关闭沿用 `runner.cancel()` + `wait()`，现在会通过后端回调终止本任务进程树。

## 3. 允许修改文件清单

| 文件 | 理由 | 风险 |
| --- | --- | --- |
| `src/panvariome/gui/services_syri.py` | 修复 `open_project(root)`；传递 cancel 回调 | 低 |
| `src/panvariome/integrations/syri.py` | 最小增加 cancel-aware 进程等待与 CANCELLED 状态 | 中 |
| `tests/test_gui/test_syri_services.py` | 真实 Controller 签名、取消状态测试 | 低 |
| `tests/test_gui/test_syri_page.py` | 页面关闭/取消状态测试 | 低 |
| `tests/test_integrations/test_syri_backend.py` | 后端取消、进程树、状态测试 | 低 |
| `docs/minimap2_windows/SYRI_WINDOWS_PHASE1E3_REPAIR_REPORT.md` | 交付报告 | 低 |

明确不修改：

- `GenomeInput` 模型；
- `ProjectController`；
- `TaskRunner` / `workers.py`；
- SyRI GUI 页面结构（除非 CANCELLED 显示需要极小适配，当前不需要）；
- OG/SV/MCScanX/B1/B2、R/Shiny、spec、Runtime、正式 EXE、Phase 1C v2。

## 4. 验收标准

修复后必须：

1. 真实 `ProjectController` 下 A/C/D 页面初始化成功；
2. Project Genome 与 External FASTA 混合输入正常；
3. Cancel 触发后 minimap2 / SyRI 进程树真正退出；
4. 状态为 `CANCELLED`，不返回 `SUCCESS`；
5. 不提交不完整结果，不覆盖历史结果；
6. B 组输出仍与 Phase 1D-1 基线逐行一致；
7. 专项与全量测试通过。

本审计完成后按最小集合实施，不扩大范围。

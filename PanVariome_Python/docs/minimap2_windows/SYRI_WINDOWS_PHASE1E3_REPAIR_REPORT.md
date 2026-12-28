# SyRI Windows Phase 1E-3：缺陷修复报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
依据：`docs/minimap2_windows/SYRI_WINDOWS_PHASE1E2_REAL_GUI_VALIDATION.md`  
审计：`docs/minimap2_windows/SYRI_WINDOWS_PHASE1E3_REPAIR_AUDIT.md`

## 0. 结论

Phase 1E-3 两个缺陷均已修复并通过真实验证：

- Project Genome 读取接口修复，A/B/C/D 四组真实 GUI 验证全部完成；
- Cancel 能触发后端进程树清理，minimap2 与 SyRI 阶段取消均返回 `CANCELLED`、无结果提交；
- 四组输出与 Phase 1D-1 基线逐字节一致；
- 专项测试 25 passed；全量 1886 passed / 2 known failed / 1 skipped。

**具备进入 EXE 打包阶段的条件**，但本阶段未打包、未切换正式 release、未覆盖 r29 或 Phase 1C v2。

## 1. 缺陷根因

### A. ProjectController 接口不匹配

- 真实签名：`ProjectController.open_project(self, root)`；
- 原 Service：`controller.open_project()` 无参调用；
- 结果：`SyriPage.refresh()` 在项目打开时抛
  `TypeError: ProjectController.open_project() missing 1 required positional argument: 'root'`；
- 单元测试中 FakeController 的无参签名掩盖了该问题。

### B. Cancel 未终止外部进程

- `TaskRunner.cancel()` 只设置 `ctx.cancelled`；
- Service 没有把取消状态传给后端；
- 后端 `_run_process_tree()` 的进程树清理只在 timeout 时触发；
- GUI Cancel 后任务继续运行到正常结束。

## 2. 修改文件

| 文件 | 修复前 SHA256 | 修复后 SHA256 | 理由 |
| --- | --- | --- | --- |
| `src/panvariome/gui/services_syri.py` | `adca6620…42bd0422bd` | `cb75bcba…74ab5f4aced1b` | `open_project(root)`；传递 cancel 回调 |
| `src/panvariome/integrations/syri.py` | `130875d1…a8003` | `5c9f9d25…bba5ac76` | cancel-aware 进程等待；`CANCELLED` 状态；取消后不提交 |
| `tests/test_gui/test_syri_services.py` | `6384d6f6…dd383f3` | `643393fe…483d72684` | 真实 Controller 签名、取消回调测试 |
| `tests/test_integrations/test_syri_backend.py` | `95f9794e…840b28` | `35788f94…81c4c2c` | 取消进程树与 CANCELLED 测试 |

未修改：

- `src/panvariome/gui/pages/syri.py`（SHA 仍为 `59f705e98177f8…f70deaf`）；
- `GenomeInput` 模型；
- OG/SV/MCScanX/B1/B2、R/Shiny；
- PyInstaller spec（仍为 `418c6d462bb3…`）；
- Phase 1C v2 GUI EXE（仍为 `c17ed06a0a7ca…305ec7a9`）；
- 正式 r29（仍为 `1f0175e2520b0145…`）。

## 3. ProjectController 接口修复

`services_syri.project_dna_fastas()` 现在：

```python
root = getattr(controller, "root", None)
if root is None:
    return []
payload = controller.open_project(root)
```

- 使用真实 Controller.root；
- 返回完整 project dict；
- 从 `project["genomes"][i]["dna_fasta"]` 读取原始 DNA FASTA；
- Genome Collection 仍为只读引用，不复制、不移动、不修改原始文件；
- 项目关闭/重开后，页面 `refresh()` 重新读取。

## 4. Cancel 状态机

`RunStatus` 增加：`CANCEL_REQUESTED`、`CANCELLED`。

实际语义：

| 层 | 状态/信号 | 含义 |
| --- | --- | --- |
| GUI / TaskContext | `ctx.cancelled=True` | 用户已请求取消（CANCEL_REQUESTED） |
| 后端 `_run_process_tree` | `cancelled=True` | 已调用进程树清理并确认退出 |
| 后端结果 | `CANCELLED` | 任务因取消结束，不提交结果 |
| 其它 | `SUCCESS/WARNING/FAILED/TIMEOUT` | 维持原语义 |

取消后结果不会返回 SUCCESS，不会提交 `.out/.vcf/.summary`，只写诊断 JSON。

## 5. 进程树清理实现

后端 `_run_process_tree(..., cancel=None)`：

1. `subprocess.Popen` 启动进程（Windows `CREATE_NEW_PROCESS_GROUP`）；
2. 以 0.2 s 间隔轮询；
3. `cancel()` 返回 True → 调用既有 `_terminate_tree(proc)`：
   - 先 `CTRL_BREAK_EVENT`；
   - 必要时 `taskkill /PID <pid> /T /F`；
   - 只按本任务 PID，不按进程名全局杀；
4. 返回 `cancelled=True` 与实际退出码；
5. `run_syri_from_fasta` / `run_syri_paf` 取消时不提交结果，写诊断。

## 6. 新增测试

- 真实 `ProjectController` 签名与 DNA FASTA 读取测试；
- 项目关闭/重开后读取（页面重新 refresh）；
- Project → Project / Project → External / External → Project；
- Cancel 回调传递；
- minimap2 阶段取消；
- SyRI 阶段取消；
- 取消后结果状态；
- 历史结果保护；
- 页面关闭仍 cancel + wait。

专项结果：

```
25 passed
```

## 7. 真实 GUI A/B/C/D 结果

| 组合 | 结果 |
| --- | --- |
| A：Project → Project | WARNING，输出完整 |
| B：External → External | WARNING，输出完整 |
| C：Project → External | WARNING，输出完整 |
| D：External → Project | WARNING，输出完整 |

状态均为 `WARNING`，原因是 TAIR10/Ler 染色体名不一致，SyRI 自动匹配并生成 `samplemapids.txt`；不是失败。

每组均完成：

- Runtime 检查；
- 显式 Reference/Query；
- 文件 SHA256 记录；
- 真实 minimap2；
- 真实 SyRI；
- 阶段进度 4/4；
- 结果表填充；
- 输出校验 `ok=True`。

日志：`dev/syri_phase1e2/gui_driver_r2.log`；结构化结果：`dev/syri_phase1e2/four_cases_r2.json`。

## 8. 输出基线比较

四组输出与 Phase 1D-1 基线：

| 文件 | 结果 |
| --- | --- |
| `alignment.paf` | 逐字节一致 |
| `.out` | 逐字节一致 |
| `.vcf` | 逐字节一致 |
| `.summary` | 逐字节一致 |

日志：`dev/syri_phase1e2/four_cases_r2.json` 与 `dev/syri_phase1d1_clean/work/realsyri.*`。

## 9. 取消实测

### 9.1 GUI minimap2 阶段取消

- 点击 Cancel 后状态：`任务结束：CANCELLED`；
- minimap2 退出码：`3221225786`（0xC000013A，控制终止）；
- 诊断记录：`用户取消：minimap2 进程树已终止`；
- 输出目录仅有 `.syri_diagnostics/*.json`，无结果文件。

证据：`dev/syri_phase1e2/boundary_results_r2.json`、`results_r2/boundary_cancel/.syri_diagnostics/`。

### 9.2 SyRI 阶段取消

- 状态：`CANCELLED`；
- SyRI 退出码：`3221225786`；
- 无 `.out/.vcf/.summary` 提交；
- 仅保留诊断 JSON。

证据：`dev/syri_phase1e2/syri_cancel_stage.json`。

## 10. 全量回归

```
1886 passed, 2 failed, 1 skipped
```

2 个失败仍是已知 OrthoFinder golden 文件缺失，与本轮修改无关。日志：`build/full_syri_phase1e3.log`。

## 11. 未解决问题

1. GUI Cancel 的 `CANCEL_REQUESTED` 是 `ctx.cancelled` 标志，最终结果显示 `CANCELLED`；没有单独的中间 UI 状态；
2. GUI 未暴露 timeout 参数；后端 timeout 清理仍有效；
3. 真实验证使用 offscreen 程序化控件，不是人工鼠标点击；
4. 未重新构建 EXE；正式 r29 与 Phase 1C v2 未更新；
5. 大规模植物基因组未在本阶段测试；
6. 任务历史与结果浏览页面仍未实现。

## 12. 是否允许进入 EXE 打包阶段

**允许进入 EXE 打包阶段。**

理由：

- 两个已确认缺陷已修复；
- A/B/C/D 真实 GUI 验证全部通过；
- 输出与既有基线一致；
- Cancel 能终止本任务进程树且不提交结果；
- 专项与全量回归通过。

进入打包前仍需单独批准；本阶段完成即停止。

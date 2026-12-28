# SyRI Windows Phase 1E-2：真实 GUI 运行验证报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
基线：`release\SyRI_Phase1C_Test_v2\`  
范围：只验证，不修复、不重构、不修改后端/GUI/spec/Runtime。

## 0. 结论

**Phase 1E-2 未整体通过，不允许进入 EXE 打包阶段。**

- B 组（External FASTA → External FASTA）通过：真实 Runtime、真实 minimap2、真实 SyRI 完成，输出与 Phase 1D-1 基线一致；
- A / C / D（涉及项目 Genome）**未通过**：真实 `ProjectController.open_project(root)` 需要 `root` 参数，而 `services_syri.project_dna_fastas()` 无参调用，页面初始化即抛 `TypeError`；
- 取消测试**未通过**：GUI Cancel 仅设置协作式标志，任务仍跑到正常结束；结果中明确写明“未声称已终止外部进程”；
- 未发现真正的本任务遗留 minimap2/SyRI 进程，但进程采样受 shell 命令误匹配影响，精确子进程树跟踪 `NOT VERIFIED`。

本阶段发现的 P0 缺陷只记录，未修复。

## 1. 测试环境

| 项 | 值 |
| --- | --- |
| OS | Windows（同一开发机） |
| GUI 模式 | PySide6 **offscreen**，程序化设置真实 `SyriPage` 控件并进入 Qt 事件循环；非人工鼠标点击 |
| Runtime | 项目 `external_tools/syri/runtime`（Phase 1C v2 已验证版本） |
| minimap2 | `external_tools/minimap2/bin/minimap2.exe`（2.31-r1302） |
| 项目数据 | `dev/syri_phase1e2/project2/project.json`（测试用 Genome Collection） |
| 外部 FASTA | 中文路径与空格路径下的真实 Arabidopsis chr4 FASTA |
| 驱动脚本 | `dev/syri_phase1e2/gui_driver.py`、`external_driver.py`、`boundary_driver.py` |
| 日志 | `dev/syri_phase1e2/gui_driver.log`、`external_driver.log`、`boundary_driver.log` |

说明：这是“离屏真实 GUI 控件 + 真实后端”验证，不等同于人工图形界面点击验证。

## 2. 输入 Genome 清单

### 2.1 测试项目 Genome Collection

`dev/syri_phase1e2/project2/project.json`：

| Genome_ID | 原始 DNA FASTA | 大小 |
| --- | --- | --- |
| TAIR10Chr4 | `dev/syri_phase1e2/external 中文 路径/拟南芥_参考.fa` | 18,894,813 B |
| LerChr4 | `dev/syri_phase1e2/external path with spaces/ler chr4.fa` | 23,079,082 B |

数据来自 Phase 1D-1 已验证的真实 TAIR10 chr4 / Ler chr4，仅解压为未压缩 FASTA 以便 Genome Collection 录入。

### 2.2 外部 FASTA

| 路径 | 用途 | SHA256 |
| --- | --- | --- |
| `external 中文 路径/拟南芥_参考.fa` | Reference | 见 `external_case.json` |
| `external path with spaces/ler chr4.fa` | Query | 见 `external_case.json` |

## 3. 四组输入组合

| 组 | Reference 来源 | Query 来源 | 结果 |
| --- | --- | --- | --- |
| A | Project Genome | Project Genome | **未通过**：页面初始化失败 |
| B | External FASTA | External FASTA | 通过（WARNING） |
| C | Project Genome | External FASTA | **未通过**：页面初始化失败 |
| D | External FASTA | Project Genome | **未通过**：页面初始化失败 |

### 3.1 A/C/D 失败证据

复现：用真实 `ProjectController(project2)` 构造 `SyriPage`，页面 `refresh()` 调用 `services_syri.project_dna_fastas(controller)`。

错误：

```
File ".../services_syri.py", line 47, in project_dna_fastas
    payload = controller.open_project()
TypeError: ProjectController.open_project() missing 1 required positional argument: 'root'
```

- 真实签名：`ProjectController.open_project(self, root)`；
- GUI 单元测试使用 FakeController 的无参 `open_project()`，掩盖了该问题；
- 本阶段规则要求不修复，只记录。

## 4. B 组真实运行结果

| 项 | 结果 |
| --- | --- |
| Runtime 检查 | `Runtime PASS；SyRI 1.8.2` |
| Reference | 中文路径 FASTA |
| Query | 空格路径 FASTA |
| 最终状态 | `WARNING` |
| 进度 | 4/4 |
| 警告 | 染色体名不一致，SyRI 自动匹配，生成 `samplemapids.txt` |
| PAF | 20.2 MB |
| `.out` | 6,842,829 B，86,610 条，字段数 12 |
| `.vcf` | 11,688,691 B，86,498 条，`VCFv4.3` |
| `.summary` | 567 B，Variation_type 表头有效 |
| 输出验证 | `ok=True` |

输出文件：

```
alignment.paf
samplesyri.out
samplesyri.vcf
samplesyri.summary
samplesyri.log
samplemapids.txt
```

与 Phase 1D-1 基线逐行 `diff` 结果为空：PAF、`.out`、`.vcf`、`.summary` 均一致。

## 5. GUI 进度与日志

B 组运行期间：

- `Run Analysis` 后 `TaskRunner.busy=True`；
- 进度条到 4/4；
- 日志包含 Reference / Query 路径、染色体匹配警告、任务结束状态；
- `SyriPage._on_finished()` 正确填充结果表与诊断文本；
- 状态栏显示 `任务结束：WARNING`。

## 6. 异常与边界测试

| 场景 | 结果 |
| --- | --- |
| Reference 与 Query 同文件 | 阻止运行：`Reference 与 Query 不能指向同一个文件` |
| 输入文件不存在 | 阻止运行：`Reference FASTA 不存在` |
| 纯数字染色体名 | 阻止运行：`含纯数字染色体名（1）；SyRI 会拒绝` |
| 中文路径 | B 组 Reference 通过 |
| 空格路径 | B 组 Query 通过 |
| 输出目录已存在 | 允许空目录；若已有结果则阻止 |
| 历史结果保护 | 对 B 组输出目录再次运行，阻止：`输出目录已有结果` |
| 页面切换 | 取消测试期间 hide/show，无崩溃 |
| 页面关闭 | 无任务时 close 正常 |
| 重新打开页面 | 新页面可初始化；无项目时 Genome 数为 0 |
| 项目 Genome 相关边界 | `NOT VERIFIED`（P0 缺陷阻断） |

## 7. 取消与进程清理

测试：真实 chr4 任务启动 2 秒后点击 GUI Cancel，随后 hide/show 页面，等待任务结束。

结果：

- 任务没有进入 `Cancelled`，最终状态仍为 `WARNING`；
- 结果警告明确记录：`用户取消请求已在任务执行后收到；未声称已终止外部进程`；
- 输出仍完整提交；
- GUI Cancel **未终止** minimap2 / SyRI 外部进程，只是协作式标志被设置；
- 进程采样中捕获到的 PID 实为 shell 误匹配，没有证据显示存在真实遗留 minimap2/SyRI 进程；
- 精确子进程树跟踪：`NOT VERIFIED`。

判定：取消语义 **未通过**。Phase 1D-2 的后端 timeout 进程树清理仍有效，但 GUI 没有 timeout 输入也未接入强制清理。

## 8. 输出与结果验证

B 组输出与 Phase 1D-1 基线一致：

| 文件 | 结论 |
| --- | --- |
| `alignment.paf` | 逐行 diff 为空 |
| `samplesyri.out` vs `realsyri.out` | 逐行 diff 为空 |
| `samplesyri.vcf` vs `realsyri.vcf` | 逐行 diff 为空 |
| `samplesyri.summary` vs `realsyri.summary` | 逐行 diff 为空 |

GUI 结果表显示的内容来自 `result_to_rows()`，包括状态、路径、警告、输出文件；诊断文本来自 `format_syri_result()`。

## 9. SHA256 基线对比

审计前后关键文件 SHA256 未变化：

| 文件 | SHA256 |
| --- | --- |
| SyRI 后端 | `130875d16e07421b31d61a19ce04ce307f09197e48132f0925ceba1f7dea8003` |
| minimap2 后端 | `d32fa16873757351fa33f1b23e215e308de83d03c8d88685c11467df3ebe1d6d` |
| GUI Service | `adca66205e6bda3f38818a8314be3c047d070ab490331441c38b7b572d0422bd` |
| GUI 页面 | `59f705e98177f8e01d3bba05f612e3d172421d73d3645983449352cffc70deaf` |
| spec | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` |
| Phase 1C v2 GUI | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` |
| 正式 r29 | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` |

日志：`dev/syri_phase1e2/baseline_hashes.txt`、`final_hashes.txt`。

## 10. 未通过项目

| 项目 | 状态 | 原因 |
| --- | --- | --- |
| A/C/D 组合 | 未通过 | `open_project(root)` 签名不匹配 |
| 项目 Genome 边界测试 | NOT VERIFIED | 同一 P0 缺陷阻断 |
| Cancel 终止外部进程 | 未通过 | 只设置协作标志，未杀进程 |
| 精确进程树跟踪 | NOT VERIFIED | 进程采样误匹配 |
| 人工 GUI 鼠标操作 | NOT VERIFIED | 使用离屏程序化控件验证 |
| 任务历史恢复 | NOT VERIFIED | 未实现 |

## 11. 是否允许进入 EXE 打包阶段

**不允许。**

进入打包前必须至少解决：

1. `services_syri.project_dna_fastas()` 使用 `controller.open_project(self.root)` 或通过 Controller 提供只读路径 API；
2. 补充真实 Project Genome 的 GUI 测试，覆盖 A/C/D；
3. 明确并修正 GUI Cancel 语义：要么接入真正进程树终止，要么在 UI 上明确“仅请求停止，不保证立即终止”并单独验收；
4. 重新执行 Phase 1E-2 全部四组与边界测试。

本阶段完成即停止，等待批准和修复后再验证。

# Flet v2 Phase F4.2：真实 Windows 桌面验收

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
测试 EXE：`release\PanVariomeFlet_Test_v2\PanVariomeFlet\PanVariomeFlet.exe`  
状态：**BLOCKED（桌面交互验收未完成）**

## 0. 结论

本阶段无法完成“真实鼠标桌面验收”，原因不是页面代码本身，而是：

1. 当前环境没有可用的 GUI 自动化驱动，且安全策略阻止 GUI 自动化/屏幕捕获；
2. 测试 EXE 是 **F4.1 修改前**的构建（`63ac2f8f…`），不包含 B1/B2 自动保存与防重复提交修复；
3. 未进行人工鼠标操作，不能把页面构造、HTTP 200 或 Service 测试当作桌面通过。

已完成可自动验证的部分：

- Flet EXE 可启动并存活；
- Preparation、B1、B2、MCScanX 的 Service 级真实任务验证；
- MCScanX 使用新的 2 基因有效数据集通过；
- 记录 EXE/环境/测试数据/日志。

## 1. 测试基线

| 项 | 值 |
| --- | --- |
| EXE SHA256 | `63ac2f8fdf32dc683d0c7c2bd21eeeb2795fbf6b172a35ebdbe7adf8949ac1bc` |
| EXE 大小 | 31,803,650 B |
| 包大小 | 约 668 MB |
| 构建时间 | 2026-12-09 14:49 |
| Git 状态 | 仅用户原有 `docs/screenshots/local-landing.png` 删除记录 |
| 参考报告 | `docs/flet/FLET_PHASE_F4_1_FUNCTIONAL_VALIDATION.md` |

**关键差异**：F4.1 的 B1/B2 自动保存代码修改发生在该 EXE 构建之后。当前 EXE **不包含**这些修复。

## 2. 测试环境

| 项 | 值 |
| --- | --- |
| OS | Windows（同一开发机） |
| Flet | 1.1.4 |
| 显示 | 无可用 GUI 自动化/截图环境；`Add-Type` 屏幕捕获被安全策略阻止 |
| 运行方式 | 启动 EXE，进程存活；无法鼠标操作 |
| 测试项目 | `dev/flet_f42/project_mcscanx`（2 基因）、`dev/flet_f4_1/project_prep`（TAIR10Chr4） |
| Flet 缓存 | `build/flet_home`（避免用户目录写入限制） |

## 3. 页面测试结果

| 页面/功能 | 状态 | 说明 |
| --- | --- | --- |
| Flet EXE 启动 | PASS（启动存活） | 未做鼠标交互 |
| 导航/页面切换 | NOT VERIFIED | 无法鼠标点击 |
| B1 打开页面 | NOT VERIFIED | 无法鼠标 |
| B1 选择 Family/Proteome | NOT VERIFIED | 无法操作文件选择器 |
| B1 Run 自动保存 | BLOCKED | 当前 EXE 不包含 F4.1 代码 |
| B1 配置回填 | BLOCKED | 同上 |
| B1 缺少 Proteome 报错 | NOT VERIFIED | 无法 UI 操作；Service 可报错 |
| B1 运行中防重复 | BLOCKED | 当前 EXE 不包含 F4.1 代码 |
| B1 状态/日志/结果 | NOT VERIFIED | 无法 UI 操作 |
| B2 选择 HMM | NOT VERIFIED | 无法操作 |
| B2 Run 自动保存 | BLOCKED | 当前 EXE 不包含 F4.1 代码 |
| B2 缺少 HMM 报错 | NOT VERIFIED | Service 可报错 |
| B2 partial 展示 | NOT VERIFIED | 无法 UI 操作 |
| Preparation 文件选择/运行 | NOT VERIFIED | Service 通过，UI 未操作 |
| MCScanX 文件/参数/Run | NOT VERIFIED | Service 通过，UI 未操作 |
| MCScanX 输出/结果读取 | PASS（Service） | 2 基因数据集：`n_genes=2, n_blocks=0` |
| SyRI 项目/外部输入 | NOT VERIFIED | 无法 UI 操作 |
| SyRI Run/Cancel/日志 | NOT VERIFIED | 后端此前通过，Flet UI 未验证 |
| Unified Results | NOT VERIFIED | 无法 UI 操作 |
| Run Logs | NOT VERIFIED | 无法 UI 操作 |
| 文件选择器打开/取消 | NOT VERIFIED | 无法操作 |
| 页面崩溃/无响应 | NOT VERIFIED | 无人工操作 |

## 4. 可自动验证的真实任务

### 4.1 Preparation

测试项目：`dev/flet_f4_1/project_prep`。

```python
controller.prepare(["TAIR10Chr4"], force=True)
```

结果：`ok=True`，生成 prepared 目录与文件。

状态：**PASS（Service 级）**。

### 4.2 B1

使用清洗后的 Family FASTA + Reference Proteome：

```python
controller.save_b1_config(...)
services_project_b1.run_b1_task(ctx, root, genome_ids=["TAIR10Chr4"])
```

结果：`ok=True, status=succeeded`，`success=1, failed=0`。

状态：**PASS（Service 级）**。

### 4.3 B2

```python
controller.save_b2_config("Pkinase.hmm", family_label="Pkinase")
services_project_b2.run_b2_task(ctx, root, genome_ids=["TAIR10Chr4"])
```

结果：`ok=True, status=partial`；`LerChr4` 因 DNA→蛋白翻译失败被报告为失败项。  
状态：**PASS（Service partial）**。

### 4.4 MCScanX

新数据集：`dev/flet_f42/project_mcscanx`，2 个基因、有效坐标与蛋白序列。

```python
services_mcscanx.run_mcscanx_task(ctx, root=..., genome_ids=["Chr1"])
```

结果：`ok=True, n_genes=2, n_blocks=0`；分类结果 `Singleton=2`。  
状态：**PASS（Service 级）**。  
说明：0 个区块是数据规模所致，不是算法失败。

### 4.5 SyRI

Phase 1E-3 已用真实 TAIR10/Ler chr4 验证四组输入、取消和输出基线；本阶段未重新执行 Flet UI 操作。  
状态：后端 **PASS**；Flet UI **NOT VERIFIED**。

## 5. 关键问题

### P0：测试 EXE 与源码不一致

- 当前 EXE 构建于 2026-12-09 14:49；
- F4.1 的 B1/B2 自动保存与防重复提交在之后修改；
- 因此无法用当前 EXE 验证 F4.1 修复。

处理：不修改 EXE、不重新打包（本阶段禁止）；记录为 BLOCKED。

### P1：无 GUI 自动化/人工鼠标

- 安全策略阻止运行期 .NET 屏幕捕获/GUI 自动化；
- 无 Playwright/Selenium 等已安装驱动；
- 无法完成真实鼠标验收。

不得把 Service 级 PASS 写成桌面 PASS。

## 6. 任务调度架构审计

| 页面 | 任务方式 | 取消 | 重复提交保护 |
| --- | --- | --- | --- |
| B1 | `asyncio.to_thread` | 无 | F4.1 源码已加，EXE 未包含 |
| B2 | `asyncio.to_thread` | 无 | F4.1 源码已加，EXE 未包含 |
| Preparation | `asyncio.to_thread` | 无 | 无 |
| MCScanX | `asyncio.to_thread` | 无 | 无 |
| SyRI | `asyncio.to_thread` + cancel event | 有 | 无显式防重复 |
| OG | 同步导入 | 无 | 无 |

建议统一 Task Adapter（只设计，不实施）：

- 统一 `TaskState`（idle/running/success/failed/cancelled）；
- 订阅式日志/进度；
- 页面切换后保留任务句柄；
- 取消回调传给支持的后端；
- 所有页面共享防重复提交保护。

## 7. 未修复 / BLOCKED

1. F4.1 修复未进入当前 EXE；
2. 无法进行鼠标操作；
3. 无屏幕截图（安全策略阻止 `Add-Type`）；
4. B1/B2/Preparation/MCScanX 的 Flet UI 状态与日志未验证；
5. Unified Results / Run Logs 未验证；
6. SyRI Flet UI 未验证；
7. 统一 Task Adapter 未实施。

## 8. 是否达到 F4.3 条件

**未达到。**

必须满足：

- 重新构建包含 F4.1 修复的 Flet 测试 EXE（本阶段禁止）；
- 在真实 Windows 桌面完成鼠标验收；
- 至少完成 B1/B2 自动保存、Preparation、MCScanX、SyRI 四类真实操作；
- 提供截图或操作日志证据。

## 9. 是否具备重新打包条件

**当前不具备直接验收条件**，但源码层面可以准备打包：

- 当前 EXE 不包含 F4.1 修复；
- 需先批准重新打包；
- 打包后仍需人工鼠标验收，不能直接判定发布。

本阶段完成即停止，未构建 EXE，未修改源码或历史包。

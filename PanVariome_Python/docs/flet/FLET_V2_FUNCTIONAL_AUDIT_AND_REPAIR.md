# Flet v2 全页面功能巡检与缺陷修复

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
基线：`release\PanVariomeFlet_Test_v2\`  
范围：仅巡检和修复现有 Flet 页面；不启动 F5，不构建 EXE，不修改后端。

## 0. 结论

已巡检 **11 个页面 / 47 项功能点**，发现 **2 个 Flet 适配问题**并修复：

- P1：导航按钮使用 `TextButton.bgcolor`，Flet 1.1 的 `TextButton` 没有该属性，切换页面会抛 `AttributeError`；
- P2：`FilePicker` 注册前做 `fp not in page.services` 判断，部分 Flet 版本服务列表不支持该判断，改为每次显式 append。

当前仍有大量功能 **NOT VERIFIED**，因为环境没有可用的 GUI 自动化驱动；HTTP 200 和页面构造成功不作为功能通过依据。

**当前不满足“重新构建 Flet 测试 EXE 并宣称功能完成”的条件。**

## 1. 页面与功能清单

| 页面 | 功能项 | 结果 |
| --- | --- | --- |
| Project Overview | 打开项目、创建项目、快照表、项目切换 | NOT VERIFIED |
| Genome Collection | 项目 Genome 列表、批量导入、补录、文件选择、冲突提示 | NOT VERIFIED |
| Genome Preparation | Genome 列表、force、运行、日志 | NOT VERIFIED |
| Unified Results | 汇总读取、动态表格、空结果 | NOT VERIFIED |
| Settings | 路径/版本读取 | NOT VERIFIED |
| Run Logs | 日志列表、读取、切换 | NOT VERIFIED |
| B1 Sequence | Family FASTA、Proteome、配置保存、Genome 选择、运行 | NOT VERIFIED |
| B2 Pfam HMM | HMM 选择、配置保存、Genome 选择、运行 | NOT VERIFIED |
| OG Analysis | GeneCount 导入、Trait 导入、矩阵概览 | NOT VERIFIED |
| Minimap2 + SyRI | 来源切换、文件选择、Runtime、Run/Cancel、结果 | 后端 PASS；Flet 控件 NOT VERIFIED |
| MCScanX | Genome 列表、参数、运行、summary | NOT VERIFIED |

## 2. 实际执行的检查

### 2.1 页面构造

命令：

```bash
py -3.12 -m pytest tests/test_gui/test_flet_app.py -q
```

结果：**12 passed**。

覆盖 11 个 Flet 页面构造与 `main` 可调用性；不覆盖控件点击。

相关 PySide6/Flet 回归：

```bash
py -3.12 -m pytest tests/test_gui/test_gui_navigation.py tests/test_gui/test_window.py tests/test_gui/test_project_overview.py tests/test_gui/test_project_batch_import.py tests/test_gui/test_syri_page.py tests/test_gui/test_flet_app.py -q
```

结果：**64 passed**。

### 2.2 Web 启动

```bash
flet run --web -p 8558 flet_entry.py
```

结果：HTTP 200。  
但这只能证明服务器返回页面壳，不能证明页面交互、按钮、文件选择器或任务真正工作。

### 2.3 后端/服务接口

- `ProjectController` 真实项目打开、Genome DNA 读取、补录在 Phase 1E-3/F2 测试中通过；
- SyRI 后端真实 chr4 四组验证通过；
- 本轮未对 B1/B2/OG 进行真实计算，因为缺少可直接使用的 prepared 测试数据/运行环境。

## 3. 缺陷清单

### P1-1：导航按钮样式属性不兼容

| 字段 | 内容 |
| --- | --- |
| 页面 | 所有页面（导航） |
| 功能 | 点击左侧导航切换页面 |
| 复现步骤 | 打开 Flet v2，点击任意导航项 |
| 错误 | `AttributeError: 'TextButton' object has no attribute 'bgcolor'` |
| 根本原因 | Flet 1.1 `TextButton` 没有 `bgcolor` 字段；代码把它当 FilledButton 使用 |
| 影响范围 | P0 级导航不可用 |
| 修复 | 改为 `btn.style = ft.ButtonStyle(bgcolor=...)` |
| 验证 | 代码检查 + Flet 控件属性检查；尚未做鼠标点击 |

### P2-1：FilePicker 服务注册判断

| 字段 | 内容 |
| --- | --- |
| 页面 | Genome / SyRI / OG / B1 / B2 |
| 功能 | 打开文件选择器 |
| 复现步骤 | 点击选择文件按钮 |
| 风险 | `fp not in page.services` 在部分 Flet 版本不可靠，可能重复注册或跳过注册 |
| 修复 | 统一 `self.page.services.append(fp)` |
| 验证 | 代码检查；未做真实文件选择 |

### P1-2：B1/B2 “Run” 前不自动保存配置

| 字段 | 内容 |
| --- | --- |
| 页面 | B1/B2 |
| 功能 | 直接点击 Run |
| 行为 | 后端报“配置无效/未保存” |
| 原因 | Flet 页面要求用户先点 `Save B1/B2 Config`，不是自动保存 |
| 处理 | 保留显式保存，但这是 UX 风险；未修改 |
| 状态 | NOT VERIFIED / 未修复 |

## 4. 修改文件

| 文件 | 修改 |
| --- | --- |
| `src/panvariome/flet_app/app.py` | 修复导航样式属性；统一 FilePicker 注册 |
| `tests/test_gui/test_flet_app.py` | 新增 12 个 Flet 页面构造测试 |

未修改后端、Controller/Service、SyRI/minimap2 Runtime、spec、正式 EXE、Phase 1C v2 或历史包。

## 5. 未修复 / 未验证

| 项 | 状态 |
| --- | --- |
| Flet 按钮真实点击 | NOT VERIFIED |
| 文件选择器真实弹窗/返回值 | NOT VERIFIED |
| Project create/open 真实点击 | NOT VERIFIED |
| Genome 批量导入/补录真实点击 | NOT VERIFIED |
| Preparation 真实运行 | NOT VERIFIED |
| B1/B2 真实运行 | NOT VERIFIED |
| OG 导入真实文件 | NOT VERIFIED |
| MCScanX 真实运行 | NOT VERIFIED |
| Flet 页面切换后的任务生命周期 | NOT VERIFIED |
| B1/B2 配置自动保存 UX | 未修复 |
| SV Analysis | NOT IMPLEMENTED（F5） |
| OG 高级分析面板 | NOT IMPLEMENTED（仅导入/概览） |

## 6. 尚未实现的功能

- SV Analysis；
- OG Composition / Core-Pan / Heatmap / Associations / Single OG；
- B1/B2 Family QC、历史筛选、导出细节；
- Settings 编辑（当前只读）；
- Flet 任务取消/进程树能力与稳定版 parity；
- 人工鼠标验收。

## 7. 是否达到重新构建 Flet 测试 EXE 的条件

**尚未达到。**

条件不足：

1. 页面导航 P1 已修复，但未在真实 Flet 会话中点击验证；
2. 文件选择器、批量导入、Preparation、B1/B2/OG/MCScanX 均未完成真实操作验证；
3. SV 与 OG 高级面板未迁移；
4. 没有 Flet UI 自动化或人工鼠标验收证据。

建议下一阶段：

- 先在可交互 Windows 桌面完成人工点击验收；
- 修复实际暴露的页面/服务适配问题；
- 再决定重新打包 Flet EXE。

本阶段完成即停止，未构建 EXE。

# PanVariome Flet 迁移 Phase 1：独立入口与核心页面

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
状态：核心页面原型完成；PySide6 稳定版保留。

## 0. 当前结果

新增独立 Flet 入口 `PanVariomeFlet`，已覆盖三个核心页面：

- Genome Collection
- Minimap2 + SyRI
- MCScanX

未替换现有 PySide6 入口，未修改正式 r29、Phase 1C v2、SyRI/minimap2 Runtime、spec 或后端。

Flet 桌面测试包：

```
release\PanVariomeFlet_Test\PanVariomeFlet\PanVariomeFlet.exe
```

| 项 | 值 |
| --- | --- |
| Flet 版本 | 1.1.4 |
| GUI SHA256 | `073a406234394228c8f0a5e9cc8f98e869ebbed7ebe63d8ae2c97f33f4f0eb33` |
| 包大小 | 约 668 MB（含 external_tools） |
| 外部工具 | `PanVariomeFlet\external_tools\` |
| Web 冒烟 | HTTP 200 |
| 桌面启动 | 进程存活 |

## 1. 新增文件

| 文件 | 作用 |
| --- | --- |
| `flet_entry.py` | Flet 独立入口（开发用） |
| `src/panvariome/flet_app/__init__.py` | Flet 包 |
| `src/panvariome/flet_app/app.py` | Flet 应用与三个核心页面 |
| `dev/flet_pack_app/flet_entry.py` | 隔离打包入口 |

未修改 PySide6 GUI 文件。

## 2. 已实现功能

### Genome Collection

- 打开项目目录；
- 批量选择 DNA / Protein / GFF3 / CDS；
- Scan Pairs 预览；
- 导入新 Genome；
- 已有 Genome 文件补录（只填空、拒绝覆盖）；
- Genome 状态表。

### Minimap2 + SyRI

- Project Genome / External FASTA 来源切换；
- Reference / Query 显式选择；
- preset / threads / prefix / 输出目录；
- Runtime 检查；
- Run / Cancel；
- 结果表、日志、状态；
- 复用已验证 `run_syri_from_fasta` 与 cancel 回调。

### MCScanX

- 已准备 Genome 列表；
- Min block / Threads / 跨基因组开关；
- Run；
- Summary 表；
- 复用 `run_mcscanx_task`。

## 3. 未实现 / 未验证

- 未迁移 SV、OG、B1/B2、Unified Results、Settings、Run Logs；
- 无完整表格编辑、历史任务浏览、细粒度进度；
- 未做 Flet UI 自动化测试；
- 未进行人工鼠标点击验收；
- Flet 首次启动需要解压 Flet 桌面客户端到 `~/.flet`；
- Flet 包内的 `external_tools` 是复制部署，尚未纳入正式发布 spec；
- 尚未替换默认入口。

## 4. 结论

Flet 独立入口与核心页面原型已可启动；当前不能视为完整替代 PySide6。建议继续做页面 parity，验收后再切换默认入口。

本阶段未修改正式发布版、Runtime 或历史测试包。

---

# F2/F3/F4 扩展（2026-12-09）

## F2：项目/Preparation/结果/设置/日志

新增 Flet 页面：

- Project Overview：打开/创建项目、项目快照、Genome 状态表；
- Genome Preparation：选择可准备 Genome、Force 开关、运行 Preparation、状态/日志；
- Unified Results：读取 B1/B2 汇总；
- Settings：只读展示 App/Config/Logs/Cache、minimap2、SyRI 版本；
- Run Logs：读取日志目录最近文件。

## F3：B1/B2

- B1 Sequence：选择 Family FASTA / Reference Proteome、保存 B1 配置、选择 prepared Genome、运行；
- B2 Pfam HMM：选择 HMM、保存 B2 配置、选择 prepared Genome、运行；
- 复用 `services_project_b1` / `services_project_b2`。

## F4：OG

- OG Analysis 页面当前提供 GeneCount / Trait 导入与矩阵概览；
- Composition/Core-Pan/Heatmap/Associations/Single OG 复杂面板尚未迁移。

## 当前 Flet 导航

Project Overview / Genome Collection / Genome Preparation / B1 / B2 /
Unified Results / OG Analysis / Minimap2 + SyRI / MCScanX / Settings / Run Logs。

## 仍未迁移

- SV Analysis（F5）；
- OG 的高级分析面板；
- B1/B2 的 Family QC、历史筛选、导出细节；
- Project/Preparation 的完整状态刷新和错误诊断细节。

## 验收边界

F2/F3/F4 目前为功能原型，Web 启动 HTTP 200；未做 Flet UI 自动化或人工鼠标验收。
`SV Analysis` 仍未迁移，因此不能宣称“所有界面内容已完成 Flet 化”。

# Flet Phase F4.2.2：ProjectView 独立验收 EXE 构建

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
输出：`release\Flet_F4_2_2_ProjectView_Test\PanVariomeFlet\PanVariomeFlet.exe`

## 0. 结论

| 项 | 状态 |
| --- | --- |
| 源码回归（9 列修复） | **PASS** |
| EXE 构建 | **PASS** |
| EXE 启动冒烟 | **PASS（进程存活）** |
| DataTable 列数异常 | 启动日志中未出现 |
| 人工鼠标验收 | **NOT VERIFIED** |
| ProjectView 实际桌面显示 | **NOT VERIFIED** |

当前 EXE 包含 ProjectView 9 列修复，可用于用户下一步人工验收。未覆盖旧 v2、正式 r29 或任何历史 release。

## 1. 构建前核查

| 项 | 结果 |
| --- | --- |
| Git | 仅用户原有 `docs/screenshots/local-landing.png` 删除记录 |
| ProjectView 列数 | 9（`Genome_ID / Input kind / DNA / Protein / CDS / GFF3 / Validation / Preparation / Error`） |
| `GenomeRowVM.table_row()` | 9 字段 |
| Flet 版本 | 1.1.4，未升级 |
| PyInstaller spec | 未修改 |
| 旧 v2 EXE SHA256 | `63ac2f8fdf32dc683d0c7c2bd21eeeb2795fbf6b172a35ebdbe7adf8949ac1bc` |
| 新输出目录 | 构建前不存在 |

## 2. 构建命令

```bash
cd dev/flet_pack_app
flet pack flet_entry.py -n PanVariomeFlet -D -y \
  --distpath "D:/syri/PanVariome_Python/release/Flet_F4_2_2_ProjectView_Test" \
  --add-data "D:/syri/PanVariome_Python/external_tools;external_tools" \
  -- --paths "D:/syri/PanVariome_Python/src" \
     --hidden-import panvariome.flet_app.app
```

构建日志：`build/flet_f422_build.log`  
退出码：**0**

## 3. 产物

| 项 | 值 |
| --- | --- |
| EXE 路径 | `release\Flet_F4_2_2_ProjectView_Test\PanVariomeFlet\PanVariomeFlet.exe` |
| EXE SHA256 | `08471e1c4cb8a737e36db82bf41bdaa6a85f682a5b9975f9f052de80bacaa9b2` |
| EXE 大小 | 31,805,248 B |
| 包大小 | 约 668 MB |
| external_tools | 已复制到 EXE 同级目录 |
| SyRI Runtime | `external_tools\syri\runtime\python\python.exe` 存在 |
| minimap2 | `external_tools\minimap2\bin\minimap2.exe` 存在 |

## 4. 启动验证

以工作区 Flet 缓存目录启动：

```bash
USERPROFILE=D:/syri/PanVariome_Python/build/flet_home
PanVariomeFlet.exe
```

结果：

- 进程启动并保持存活 12 秒；
- 启动日志为空；
- 未出现 `each visible DataRow must contain exactly as many visible DataCells...`；
- 已手动停止测试进程。

**注意**：进程存活不等于桌面功能通过。本次未点击“打开项目”。

## 5. 源码回归

```bash
py -3.12 -m pytest tests/test_gui/test_flet_app.py -q
```

**14 passed。**

```bash
py -3.12 -m pytest tests/test_gui/test_gui_navigation.py tests/test_gui/test_window.py \
  tests/test_gui/test_project_overview.py tests/test_gui/test_project_batch_import.py \
  tests/test_gui/test_syri_page.py tests/test_gui/test_flet_app.py -q
```

**66 passed。**

## 6. 人工验收项目

以下项目未修改，供手动打开：

| 项目 | 路径 | Genome 数 |
| --- | --- | ---: |
| panthway | `D:/pan_genome/panthway` | 5 |
| project2 | `D:/syri/PanVariome_Python/dev/syri_phase1e2/project2` | 2 |
| project_prep | `D:/syri/PanVariome_Python/dev/flet_f4_1/project_prep` | 2 |
| empty | `D:/syri/PanVariome_Python/dev/flet_f42/project_empty` | 0 |

## 7. 异常处理边界（未重构）

当前 `ProjectView._open()`：

- `refresh()` 的异常会被 `except` 捕获并显示为“打开失败”，可能误报项目文件损坏；
- 第一次 `refresh()` 内 `page.update()` 失败后，异常处理再次 `page.update()`，可能产生二次异常；
- 本次不重构，只记录，作为后续独立任务。

## 8. 未验证项

- 人工鼠标打开项目；
- ProjectView 9 列实际桌面显示；
- 空项目/多 Genome 项目连续切换；
- 启动后点击按钮、文件选择器；
- 其他页面。

## 9. 结论

- 源码修复：**PASS**
- 新 EXE 构建：**PASS**
- 新 EXE 启动：**PASS（仅进程存活）**
- 人工验收：**NOT VERIFIED**

请使用新 EXE 进行人工验收；不要使用旧 `PanVariomeFlet_Test_v2` 验证本修复。本阶段未构建其他 EXE、未修改源码或历史包。

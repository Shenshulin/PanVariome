# Flet Phase F4.2.1：ProjectView 表格修复回归验证

日期：2026-12-09  
项目：`D:/syri/PanVariome_Python`  
状态：**源码级 PASS；桌面鼠标验证 NOT VERIFIED**

## 0. 结论

`ProjectView` 的 9 列修复已完成源码级验证：

- DataTable 列数：9；
- `GenomeRowVM.table_row()` 字段数：9；
- 空项目、正常项目、多 Genome 项目、信息不完整项目的行长度均为 9（空项目为 0 行）；
- `table.before_update()` 不再抛 `each visible DataRow...`；
- 页面切换/重复打开项目的数据读取正常。

未重新构建 EXE，未修改 Controller/Service；真实桌面鼠标打开项目仍 **NOT VERIFIED**。

## 1. 修改文件

| 文件 | 修改 |
| --- | --- |
| `src/panvariome/flet_app/app.py` | `ProjectView.table` 从 6 列改为 9 列，与 `table_rows()` 对齐 |
| `tests/test_gui/test_flet_app.py` | 新增列/行一致性、空表校验测试 |

## 2. 列数对照

| 项 | 修改前 | 修改后 |
| --- | ---: | ---: |
| DataTable 列数 | 6 | **9** |
| `GenomeRowVM.table_row()` | 9 | 9 |
| 空项目行数 | 0 | 0 |
| 正常项目每行单元格数 | 9（放入 6 列 → 报错） | 9（匹配） |

当前列：

```
Genome_ID / Input kind / DNA / Protein / CDS / GFF3 /
Validation / Preparation / Error
```

## 3. 测试项目

| 项目 | Genome 数 | 行长度 |
| --- | ---: | ---: |
| `D:/pan_genome/panthway` | 5 | 9 |
| `dev\syri_phase1e2\project2` | 2 | 9 |
| `dev\flet_f4_1\project_prep` | 2 | 9 |
| 新建空项目 `dev\flet_f42\project_empty` | 0 | 无行 |

连续重新打开上述项目：

```
panthway 5
project2 2
project_prep 2
```

均正常读取 snapshot。

## 4. 自动化测试

```bash
py -3.12 -m pytest tests/test_gui/test_flet_app.py -q
```

**14 passed。**

新增覆盖：

- ProjectView 列数 = 9；
- 单行字段数 = 9；
- `DataTable.before_update()` 通过；
- 空表 `before_update()` 通过。

相关 Flet/PySide6 回归：

```bash
py -3.12 -m pytest tests/test_gui/test_gui_navigation.py tests/test_gui/test_window.py tests/test_gui/test_project_overview.py tests/test_gui/test_project_batch_import.py tests/test_gui/test_syri_page.py tests/test_gui/test_flet_app.py -q
```

**66 passed。**

## 5. 异常处理审计

当前 `ProjectView._open()`：

```python
try:
    self.controller.open_project(path)
    self.message.value = "已打开"
    self.refresh()
except Exception as exc:
    self.message.value = f"打开失败：{exc}"
    self.page.update()
```

问题：

- `refresh()` 的表格渲染异常也被标记为“打开失败”，会误报为项目文件损坏；
- 第一次 `refresh` 内的 `page.update()` 失败后，异常处理再次 `page.update()`，可能产生二次刷新异常（此前日志中的二次 traceback 就是如此）；
- 当前表格修复后，这一具体触发已消除，但异常边界仍不够清晰。

建议（未实施）：

```python
try:
    self.controller.open_project(path)
except Exception as exc:
    show("项目打开失败...")
else:
    try:
        self.refresh()
    except Exception as exc:
        show("页面刷新失败...")
```

## 6. 桌面运行验证

当前环境没有 Flet GUI 自动化驱动，且安全策略阻止屏幕捕获/鼠标自动化。

因此：

- 源码/构造级验证：PASS；
- Web 启动 HTTP 200：仅页面壳；
- 真实点击“打开项目”：**NOT VERIFIED**；
- 当前 `PanVariomeFlet_Test_v2` 仍是修复前 EXE，不能用于验证本修复。

## 7. 是否可以进入 F4.2 后续验收

**可以进入 F4.2 后续验收，但必须先重新构建包含本修复的 Flet 测试 EXE。**

在此之前：

- 不得用当前 v2 EXE 判断“打开项目已修复”；
- 需要重新打包后再做桌面鼠标验收；
- 本阶段未执行打包。

## 8. 未解决

- 真正桌面点击验证；
- 异常处理边界优化（仅建议，未改）；
- 当前 EXE 与源码不同步；
- 其他页面仍为 NOT VERIFIED / NOT IMPLEMENTED（SV、OG 高级面板等）。

本阶段完成即停止，未构建 EXE。

# Flet 打开项目报错分析与修复

日期：2026-12-09  
日志：`build/flet_f42_launch.log`  
用户操作：Flet 版本中点击“打开项目”

## 错误

```
Unhandled error in 'on_click' handler
...
File "src/panvariome/flet_app/app.py", line 478, in _open
    self.refresh()
...
ValueError: each visible DataRow must contain exactly as many visible DataCells
as there are visible DataColumns (6)
```

随后 `_open` 的异常处理再次调用 `page.update()`，出现同一错误，导致“打开失败”也无法正常显示。

## 根本原因

`ProjectView` 的 DataTable 只有 6 列：

```
Genome_ID / DNA / Protein / CDS / GFF3 / Preparation
```

但 `ProjectViewModel.table_rows()` 返回 9 列：

```
Genome_ID / input_kind / DNA / Protein / CDS / GFF3 /
Validation / Preparation / Error
```

打开项目后 `refresh()` 把 9 个 DataCell 放进 6 列 DataTable，Flet 在 `before_update` 校验时抛错。因此这不是项目文件损坏，而是 **Flet 表格列数与行单元格数不匹配**。

## 修复

`src/panvariome/flet_app/app.py:ProjectView` 的 DataTable 改为 9 列，与 `table_rows()` 对齐：

```
Genome_ID / Input kind / DNA / Protein / CDS / GFF3 /
Validation / Preparation / Error
```

## 状态

- 源码已修复；
- 当前测试包 `PanVariomeFlet_Test_v2` **未包含**该修复（构建早于修复）；
- 需重新打包 Flet 测试版后才能用 EXE 验证；
- 本阶段未重新构建 EXE。

## 验证

- Flet 页面构造测试：12 passed；
- 因无 Flet GUI 自动化/桌面鼠标环境，修复后的“打开项目”鼠标点击仍应在新包中人工复验。

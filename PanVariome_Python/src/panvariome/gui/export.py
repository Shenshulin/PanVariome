"""统一导出组件（不含 Qt）。

为什么单独一层：五个工作流 + 结构变异页都要导出「表 + 图 + 文件」，如果每页各写
一遍 `to_csv`，很快就会在「编码/覆盖/非法文件名」上各踩一次坑。这里把这几件事
一次做对：

* **编码**：表一律 `utf-8-sig`（Excel 双击不乱码），FASTA 用 `utf-8`；
* **不静默覆盖**：默认 `rename` 策略，同名自动加 `_1`；
* **Windows 合法文件名**：去掉 `<>:"/\\|?*` 与控制字符、保留名（CON/PRN…）、
  结尾的点与空格；
* **大表**：`to_csv` 直接落盘，不构造大字符串。

界面层（`widgets.ExportDialog`）只负责收集选择，写文件全部走这里。
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

import pandas as pd

from panvariome.visualization.export import save_figure

#: Windows 保留设备名（带扩展名也不行，如 `CON.csv`）
_RESERVED = {
    "CON", "PRN", "AUX", "NUL",
    *(f"COM{i}" for i in range(1, 10)),
    *(f"LPT{i}" for i in range(1, 10)),
}
_ILLEGAL = re.compile(r'[<>:"/\\|?*\x00-\x1f]')

TABLE_FORMATS = ("csv", "tsv")
FIGURE_FORMATS = ("png", "svg")
FILE_FORMATS = ("copy",)   # 原样复制


# =============================================================================
# 文件名
# =============================================================================
def safe_filename(name: str, *, fallback: str = "export", max_len: int = 120) -> str:
    """把任意字符串变成 Windows 合法文件名（不含目录分隔符）。"""
    s = _ILLEGAL.sub("_", str(name)).strip()
    # 去掉结尾的点与空格：Windows 上 `a.` 实际不可创建
    s = s.rstrip(" .")
    s = re.sub(r"_{2,}", "_", s)
    if not s:
        s = fallback
    # 保留名加前缀
    stem = s.split(".")[0].upper()
    if stem in _RESERVED:
        s = f"_{s}"
    if len(s) > max_len:
        stem, dot, ext = s.rpartition(".")
        if dot and len(ext) <= 8:
            keep = max_len - len(ext) - 1
            s = f"{stem[:keep]}.{ext}"
        else:
            s = s[:max_len]
    return s


def unique_path(path: Path, *, policy: str = "rename") -> Path | None:
    """按策略处理已存在的文件。

    * `rename`（默认）：自动加 `_1`、`_2`…，返回新路径
    * `skip`：已存在则返回 None
    * `overwrite`：直接覆盖（只应在用户明确确认后使用）
    """
    if not path.exists():
        return path
    if policy == "overwrite":
        return path
    if policy == "skip":
        return None
    stem, suffix = path.stem, path.suffix
    for i in range(1, 1000):
        cand = path.with_name(f"{stem}_{i}{suffix}")
        if not cand.exists():
            return cand
    raise OSError(f"同名文件过多，无法自动改名：{path}")


# =============================================================================
# 导出项
# =============================================================================
@dataclass(slots=True)
class ExportItem:
    """一个可导出的对象。

    `kind` 决定处理方式：
    * `table`  → `data` 是 DataFrame
    * `figure` → `data` 是 matplotlib Figure
    * `file`   → `data` 是已存在的 Path（原样复制，保真）
    """

    key: str
    label: str
    kind: str
    data: Any
    formats: tuple[str, ...] = ()
    default_on: bool = True
    note: str = ""

    def effective_formats(self) -> tuple[str, ...]:
        if self.formats:
            return self.formats
        if self.kind == "table":
            return TABLE_FORMATS
        if self.kind == "figure":
            return FIGURE_FORMATS
        return FILE_FORMATS

    def default_name(self) -> str:
        if self.kind == "file" and isinstance(self.data, (str, Path)):
            return Path(self.data).name
        return self.key


@dataclass(slots=True)
class ExportPlan:
    """一次导出的完整计划（界面确认后交给 `run_export`）。"""

    out_dir: Path
    prefix: str = ""
    items: list[ExportItem] = field(default_factory=list)
    #: 每项选择的格式：{key: format}
    choices: dict[str, str] = field(default_factory=dict)
    overwrite: str = "rename"


def collect_from_result(result: dict[str, Any], *, prefix: str = "",
                        figure: Any = None, figure_name: str = "chart") -> list[ExportItem]:
    """从 Module B 的统一结果字典里收集可导出项。

    `figure` 传入当前显示的那张图（matplotlib Figure），会作为可导出项之一。
    """
    items: list[ExportItem] = []

    if figure is not None:
        items.append(ExportItem(key=figure_name, label="当前图（PNG/SVG）",
                                kind="figure", data=figure))

    rows = result.get("rows")
    if isinstance(rows, pd.DataFrame) and len(rows):
        items.append(ExportItem(key="preview", label=f"预览表（{len(rows)} 行）",
                                kind="table", data=rows))

    for name, path in (result.get("files") or {}).items():
        p = Path(path)
        if not p.is_file():
            continue
        if p.suffix.lower() in (".csv", ".tsv", ".txt", ".fasta", ".fa", ".faa"):
            items.append(ExportItem(key=p.name, label=p.name, kind="file", data=p))
        elif p.suffix.lower() in (".html", ".json"):
            items.append(ExportItem(key=p.name, label=p.name, kind="file", data=p,
                                    default_on=False))
    return items


# =============================================================================
# 执行导出
# =============================================================================
def _write_table(df: pd.DataFrame, path: Path, fmt: str) -> Path:
    sep = "," if fmt == "csv" else "\t"
    # utf-8-sig：Excel 直接双击打开不乱码；tsv 同理
    df.to_csv(path, sep=sep, index=False, encoding="utf-8-sig")
    return path


def _write_figure(fig: Any, path: Path) -> Path:
    # close=False：批量导出里的 Figure 常常就是界面上正在显示的那一张，
    # 关掉它会让对应 FigureView 白屏（对话里「保存后图没了」的根因）。
    save_figure(fig, path, dpi=300, close=False)
    return path


def _write_file(src: Path, dst: Path) -> Path:
    dst.write_bytes(src.read_bytes())
    return dst


def run_export(plan: ExportPlan) -> list[Path]:
    """按计划写出文件，返回实际写出的路径列表。

    失败会抛 `OSError` / `ValueError`，由界面显示原因；**不吞异常**。
    """
    out = Path(plan.out_dir)
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise OSError(f"输出目录不可创建：{out}（{exc}）") from exc
    if not os.access(out, os.W_OK):
        raise OSError(f"输出目录不可写：{out}")

    written: list[Path] = []
    for item in plan.items:
        fmt = plan.choices.get(item.key) or item.effective_formats()[0]
        if item.kind == "table" and fmt not in TABLE_FORMATS:
            raise ValueError(f"{item.label}：表格不支持 {fmt} 格式")
        if item.kind == "figure" and fmt not in FIGURE_FORMATS:
            raise ValueError(f"{item.label}：图不支持 {fmt} 格式")

        base = f"{plan.prefix}_{item.default_name()}" if plan.prefix else item.default_name()
        if item.kind == "file":
            dst_name = safe_filename(base)
        else:
            stem = safe_filename(Path(base).stem if Path(base).suffix else base,
                                 fallback=item.key)
            dst_name = f"{stem}.{fmt}"

        dst = unique_path(out / dst_name, policy=plan.overwrite)
        if dst is None:              # skip 策略
            continue

        if item.kind == "table":
            written.append(_write_table(item.data, dst, fmt))
        elif item.kind == "figure":
            written.append(_write_figure(item.data, dst))
        else:
            written.append(_write_file(Path(item.data), dst))
    return written


def describe(items: Iterable[ExportItem]) -> dict[str, int]:
    """统计各类导出项数量（界面显示用）。"""
    out = {"table": 0, "figure": 0, "file": 0}
    for it in items:
        out[it.kind] = out.get(it.kind, 0) + 1
    return out

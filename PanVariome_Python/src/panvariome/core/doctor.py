"""环境自检的服务层（CLI 与 GUI 共用）。

为什么单独抽出来：同一套检查既要在 `panvariome doctor` 里打印成 Rich 表格，
也要在 GUI 首页显示成卡片列表。放在 CLI 里会导致 GUI 要么重复实现一遍、
要么去解析 CLI 的终端文本 —— 两者都是坑。

这里只产出**结构化结果**（`Check` 列表），渲染交给调用方。
"""

from __future__ import annotations

import importlib
import importlib.metadata
import platform
import sqlite3
import sys
from dataclasses import dataclass
from pathlib import Path

from panvariome import config as cfg
from panvariome.core import database as sv_database
from panvariome.core.exceptions import PanVariomeError

OK = "OK"
WARN = "WARN"
FAIL = "FAIL"


@dataclass(slots=True)
class Check:
    """一条自检结果。`status` ∈ {OK, WARN, FAIL}。"""

    name: str
    status: str
    detail: str
    #: 该项属于哪一组，GUI 据此分区显示
    group: str = "其他"


#: 外部工具清单：(名称, 用途说明, 提供 status() 的集成模块或 None)
#: 有集成模块的必须复用其 status()，否则 doctor 与实际 runner 会用两套探测顺序
#: （典型症状：doctor 只查 PATH 报缺失，homology doctor 从 TBtools 目录找到了）。
OPTIONAL_TOOLS: tuple[tuple[str, str, str | None], ...] = (
    ("syri", "生成 .out 的上游步骤", None),
    ("diamond", "泛基因组 RBH（P6）", "diamond"),
    ("mafft", "多序列比对（基因树前置步骤）", "mafft"),
    ("famsa", "可选：多序列比对（基因树前置步骤）", "famsa"),
    ("iqtree", "IQ-TREE 基因树（runner 优先找 iqtree2）", "iqtree"),
    ("iqtree2", "IQ-TREE2 基因树", "iqtree"),
    ("mcscanx", "MCScanX 共线性（synteny 证据）", "mcscanx"),
    ("hmmsearch", "HMMER hmmsearch（B2 Pfam 必需）", "hmmer"),
    ("hmmbuild", "HMMER hmmbuild（B2 可选）", "hmmer"),
    ("blastp", "BLAST+ blastp（MCScanX 自比对等）", "blast"),
    ("makeblastdb", "BLAST+ makeblastdb（同上）", "blast"),
    ("orthofinder", "OrthoFinder（WSL2，OG Analysis）", "orthofinder"),
)


def _module_status(module_name: str) -> dict[str, dict]:
    """取一个集成模块的 status() 结果，按工具名索引；失败返回空字典，永不抛。"""
    try:
        mod = importlib.import_module(f"panvariome.integrations.{module_name}")
        fn = getattr(mod, "status", None)
        if fn is None:
            return {}
        rows = fn()
        # 两种返回形态：单工具模块返回一条 {name, found, ...}；
        # blast / hmmer 返回 {工具名: {name, found, ...}}。
        if isinstance(rows, dict) and "name" in rows:
            rows = [rows]
        iterable = rows.values() if isinstance(rows, dict) else rows
        out: dict[str, dict] = {}
        for row in iterable:
            if isinstance(row, dict) and row.get("name"):
                out[str(row["name"])] = row
        return out
    except Exception:  # noqa: BLE001 - 自检不能因为某个模块导入失败而崩
        return {}


def _tool_check(name: str, why: str, module_name: str | None) -> Check:
    """单工具的检查结果；优先复用 runner 自己的 status()。"""
    if module_name:
        rows = _module_status(module_name)
        key = name
        # iqtree2 与 iqtree 共用一个 runner：runner 按 iqtree2 → iqtree 顺序找，
        # 找到旧版时两行都如实显示同一路径，并在版本里注明实际是哪一版。
        row = rows.get(key) or (rows.get("iqtree") if name.startswith("iqtree") else None)
        if row is not None:
            if row.get("found"):
                exe = str(row.get("path") or "")
                ver = str(row.get("version") or "")
                if not ver:
                    ver = str(row.get("version_note") or "版本未知")
                if name == "iqtree2" and exe and not Path(exe).name.lower().startswith("iqtree2"):
                    ver = f"{ver}（runner 找到的是旧版 iqtree）"
                return Check(f"工具 {name}", OK, f"{exe} · {ver}", "外部工具")
            return Check(f"工具 {name}", WARN,
                         f"未找到（{why}；runner 同样找不到）", "外部工具")

    # 没有集成模块的工具（syri / orthofinder 只读结果导入）：保留通用探测
    from panvariome.integrations import probe

    exe = probe.locate(name)
    if exe is None:
        return Check(f"工具 {name}", WARN, f"未找到（{why}）", "外部工具")
    ver = probe.version(exe) or "版本未知"
    return Check(f"工具 {name}", OK, f"{exe} · {ver}", "外部工具")


def _fmt_int(value: object) -> str:
    try:
        return f"{int(value):,}"
    except (TypeError, ValueError):
        return str(value)


def run_checks(
    db_path: Path | None = None,
    gff_path: Path | None = None,
    out_dir: Path | None = None,
    *,
    probe_tools: bool = True,
) -> list[Check]:
    """跑全部检查项，返回结果列表（不抛异常，失败也变成一条 FAIL）。"""
    checks: list[Check] = []

    # ---- 运行时 --------------------------------------------------------------
    py = platform.python_version()
    ok_py = sys.version_info >= (3, 11)
    checks.append(Check("Python", OK if ok_py else FAIL, f"{py}（需要 ≥ 3.11）", "运行时"))

    missing = []
    for mod in ("pandas", "numpy", "typer", "rich"):
        try:
            __import__(mod)
        except ModuleNotFoundError:
            missing.append(mod)
    checks.append(Check("核心依赖", OK if not missing else FAIL,
                        "pandas / numpy / typer / rich 齐全" if not missing
                        else f"缺少 {', '.join(missing)}", "运行时"))

    try:
        import matplotlib

        checks.append(Check("绘图依赖", OK, f"matplotlib {matplotlib.__version__}", "运行时"))
    except ModuleNotFoundError:
        checks.append(Check("绘图依赖", WARN, "未安装 matplotlib：出图不可用", "运行时"))

    try:
        import flet  # noqa: F401

        try:
            flet_ver = importlib.metadata.version("flet")
        except importlib.metadata.PackageNotFoundError:
            flet_ver = "未知版本"
        checks.append(Check("GUI 依赖", OK, f"flet {flet_ver}", "运行时"))
    except ModuleNotFoundError:
        checks.append(Check("GUI 依赖", WARN, "未安装 flet：GUI 不可用", "运行时"))

    checks.append(Check("SQLite", OK, sqlite3.sqlite_version, "运行时"))

    # ---- 数据库 --------------------------------------------------------------
    settings = cfg.Settings.load()
    dbp = Path(db_path) if db_path is not None else Path(settings.db_path)
    if not dbp.exists():
        cands = sorted(dbp.parent.glob("gene_browser*.db")) if dbp.parent.is_dir() else []
        if cands:
            names = "、".join(c.name for c in cands[:4])
            hint = f"db/ 下有 {len(cands)} 个候选（{names}），请指定其中一个"
        else:
            hint = "先 build-db，或指定 --db"
        checks.append(Check("数据库", FAIL, f"不存在：{dbp}（{hint}）", "数据"))
    else:
        try:
            info = sv_database.db_summary(dbp)
            counts = info.get("counts") or {}
            problems = list(info.get("problems") or [])
            size_gb = float(info.get("size_mb") or 0) / 1024
            meta = info.get("meta") or {}
            detail = (f"{dbp.name} · {size_gb:.2f} GB"
                      f" · {len(info.get('tables') or [])} 张表"
                      f" · SV {_fmt_int((counts or {}).get('sv', 0))}"
                      f" · 样本 {_fmt_int(meta.get('n_samples', 0))}")
            if problems:
                checks.append(Check("数据库", FAIL, f"{detail}；{problems[0]}", "数据"))
            else:
                checks.append(Check("数据库", OK, detail, "数据"))
        except (sqlite3.Error, PanVariomeError, KeyError) as exc:
            checks.append(Check("数据库", FAIL, f"{dbp.name} 读不了：{exc}", "数据"))

    # ---- 注释 ----------------------------------------------------------------
    gff = Path(gff_path) if gff_path is not None else (
        Path(settings.gff_path) if settings.gff_path else None)
    if gff is None:
        checks.append(Check("参考注释", WARN, "未配置 GFF/GTF（可选，基因查询与结构图需要）", "数据"))
    elif not gff.exists():
        checks.append(Check("参考注释", FAIL, f"不存在：{gff}", "数据"))
    else:
        checks.append(Check("参考注释", OK, f"{gff.name} · {gff.stat().st_size / 1024 ** 2:.1f} MB", "数据"))

    # ---- 数据目录 ------------------------------------------------------------
    data_dir = Path(settings.data_dir)
    if data_dir.is_dir():
        n_out = len(list(data_dir.glob("*.out")))
        checks.append(Check("SYRI 数据目录", OK if n_out else WARN,
                            f"{data_dir}（{n_out} 个 .out）", "数据"))
    else:
        checks.append(Check("SYRI 数据目录", WARN, f"不存在：{data_dir}", "数据"))

    # ---- 外部工具 ------------------------------------------------------------
    if probe_tools:
        for name, why, module_name in OPTIONAL_TOOLS:
            checks.append(_tool_check(name, why, module_name))

    # ---- 字体与输出目录 ------------------------------------------------------
    try:
        from matplotlib import font_manager

        try:
            font_manager.findfont("Arial", fallback_to_default=False)
            checks.append(Check("字体 Arial", OK, "图内文字按 R 版用 Arial", "运行时"))
        except ValueError:
            checks.append(Check("字体 Arial", WARN,
                                "未安装 Arial，图形回落 DejaVu Sans（不影响数据）", "运行时"))
    except ModuleNotFoundError:
        pass

    target = Path(out_dir) if out_dir is not None else Path.cwd() / "panvariome-plots"
    try:
        target.mkdir(parents=True, exist_ok=True)
        probe_file = target / ".doctor-probe"
        probe_file.write_text("ok", encoding="utf-8")
        probe_file.unlink()
        checks.append(Check("输出目录", OK, str(target), "运行时"))
    except OSError as exc:
        checks.append(Check("输出目录", FAIL, f"{target} 不可写：{exc}", "运行时"))

    return checks


def summarize(checks: list[Check]) -> tuple[int, int, int]:
    """返回 (OK 数, WARN 数, FAIL 数)。"""
    n_ok = sum(1 for c in checks if c.status == OK)
    n_warn = sum(1 for c in checks if c.status == WARN)
    n_fail = sum(1 for c in checks if c.status == FAIL)
    return n_ok, n_warn, n_fail

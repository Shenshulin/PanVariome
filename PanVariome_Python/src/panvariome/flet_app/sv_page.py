"""Flet 结构变异四页签: Dashboard / Type statistics / Gene query / SV details。

页面口径与在线版 `bpmdb.info/PanVariome` 和现有 Qt 版
`panvariome/gui/pages/sv.py` 逐页对齐, 这里只做 **Flet 版的摆位与导出**: 

* 统计逻辑AllReused `panvariome.gui.services`, `panvariome.sv.*` 与
  `panvariome.gui.charts`, 本文件不重新实现任何计数/筛选; 
* 图内文字一律英文/ASCII (matplotlib 默认字体没有汉字); 
* 所有建库, 查询, 作图都走 `asyncio.to_thread`, 避免阻塞 Flet 事件循环; 
* 下载统一走一个 `ft.FilePicker.save_file(..., src_bytes=...)`, 写盘后检查
  文件大小, 绝不留下 0 字节文件。

入口: 
* `build_batch_index()` -- SyRI 批次 → SQLite (显式样本名, online 口径); 
* `collect_batch_entries()` -- 从 SyriView 结果行挑「有 <out>/<prefix>syri.out」的
  SUCCESS / WARNING; 
* `discover_batch_entries()` -- 给已有Output directory反查 `*syri.out`; 
* `SVResultView` -- 四页签视图。
"""

from __future__ import annotations

import asyncio
import base64
import hashlib
import io
import sqlite3
from dataclasses import replace
from pathlib import Path
from typing import Any, Iterable, Sequence

import flet as ft
import pandas as pd

from panvariome.core import apppaths
from panvariome.gui import charts, services
from panvariome.sv import filter as sv_filter
from panvariome.sv import gff as sv_gff
from panvariome.sv import index as sv_index
from panvariome.sv import matrix as sv_matrix

__all__ = [
    "SVResultView", "build_batch_index", "collect_batch_entries",
    "discover_batch_entries", "entry_out_path",
    "project_sv_index_path", "user_sv_index_dir",
    "user_sv_index_path", "project_backup_sv_index_path", "app_sv_index_path",
    "sv_index_candidates", "discover_sv_index", "sv_index_location_label",
    "SV_TYPES", "ALL_TYPES", "DEFAULT_TYPES", "STRUCTURAL_TYPES",
]

SV_INDEX_DIRNAME = "_panvariome"
DEFAULT_SV_INDEX_DB = "sv_index.sqlite"

#: 只有在“Project directoryNone法准备/打开索引库”时才回退, 数据解析错误不重复执行。
_DB_PATH_ERROR_MARKERS = (
    "Could not prepare index database path", "Could not open index database",
    "unable to open database file", "database is locked",
    "permission denied", "Access denied", "no space left", "disk full",
    "Insufficient disk space",
)


def _is_db_path_error(message: str) -> bool:
    text = str(message or "").lower()
    return any(marker.lower() in text for marker in _DB_PATH_ERROR_MARKERS)


def project_sv_index_path(out_root: str | Path,
                          db_name: str = DEFAULT_SV_INDEX_DB) -> Path:
    """Project directory中的 SV 索引库 (保持原有路径口径)。"""
    return Path(out_root).expanduser() / SV_INDEX_DIRNAME / db_name


def user_sv_index_dir(out_root: str | Path) -> Path:
    """User cache中的项目专属 SV 索引目录, 避免项目间串库。"""
    raw = Path(out_root).expanduser()
    try:
        key_source = str(raw.resolve())
    except OSError:
        key_source = str(raw.absolute())
    key = hashlib.sha256(key_source.encode("utf-8")).hexdigest()[:12]
    return apppaths.cache_dir() / "sv_index" / key


def user_sv_index_path(out_root: str | Path,
                       db_name: str = DEFAULT_SV_INDEX_DB) -> Path:
    return user_sv_index_dir(out_root) / db_name


def _project_key(out_root: str | Path) -> str:
    raw = Path(out_root).expanduser()
    try:
        source = str(raw.resolve())
    except OSError:
        source = str(raw.absolute())
    return hashlib.sha256(source.encode("utf-8")).hexdigest()[:12]


def project_backup_sv_index_path(out_root: str | Path,
                                 db_name: str = DEFAULT_SV_INDEX_DB) -> Path:
    """项目根目录下的备用索引, 避开 sv_results 上继承的 ACL。"""
    raw = Path(out_root).expanduser()
    try:
        parent = raw.resolve().parent
    except OSError:
        parent = raw.absolute().parent
    return parent / "_sv_index" / _project_key(out_root) / db_name


def app_sv_index_path(out_root: str | Path,
                      db_name: str = DEFAULT_SV_INDEX_DB) -> Path:
    """App directory下的最后兜底索引。"""
    return apppaths.app_dir() / "_sv_index" / _project_key(out_root) / db_name


def sv_index_candidates(out_root: str | Path,
                        db_name: str = DEFAULT_SV_INDEX_DB
                        ) -> list[tuple[Path, str]]:
    """按优先级返回 (索引路径, UI 标签)。"""
    candidates = [
        (project_sv_index_path(out_root, db_name), "Project directory"),
        (user_sv_index_path(out_root, db_name), "User cache"),
        (project_backup_sv_index_path(out_root, db_name), "Project backup directory"),
        (app_sv_index_path(out_root, db_name), "App directory"),
    ]
    seen: set[Path] = set()
    result: list[tuple[Path, str]] = []
    for path, label in candidates:
        if path in seen:
            continue
        seen.add(path)
        result.append((path, label))
    return result


def _valid_sqlite_file(path: Path) -> bool:
    try:
        if not path.is_file() or path.stat().st_size <= 0:
            return False
        conn = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True)
        try:
            conn.execute("SELECT name FROM sqlite_master LIMIT 1").fetchone()
        finally:
            conn.close()
        return True
    except (OSError, sqlite3.Error):
        return False


def discover_sv_index(out_root: str | Path,
                      db_name: str = DEFAULT_SV_INDEX_DB) -> Path | None:
    """按Project directory → User cache → Project backup directory → App directory发现已有索引。

    同时兼容 `_build_sv_index` 的时间戳兜底库 `sv_index_HHMMSS.sqlite`, 
    并跳过 0 字节/损坏的 SQLite 文件。
    """
    candidates = sv_index_candidates(out_root, db_name)
    for path, _label in candidates:
        if _valid_sqlite_file(path):
            return path
    dirs = list(dict.fromkeys(path.parent for path, _l in candidates))
    for directory in dirs:
        try:
            fallbacks = sorted(directory.glob("sv_index_*.sqlite"),
                               key=lambda p: p.stat().st_mtime, reverse=True)
        except OSError:
            fallbacks = []
        for path in fallbacks:
            if _valid_sqlite_file(path):
                return path
    return None


def sv_index_location_label(out_root: str | Path, db_path: str | Path) -> str:
    """给 UI 显示可读的索引来源和完整路径。"""
    db = Path(db_path)
    for path, label in sv_index_candidates(out_root, db.name):
        if db.parent == path.parent:
            return f"{label}: {db}"
    return str(db)

#: 20 类 (顺序直接取 Core 的显示顺序: SR → ShV → AL → NOTAL)
ALL_TYPES: tuple[str, ...] = tuple(sv_filter.TYPE_DISPLAY_ORDER)
STRUCTURAL_TYPES: tuple[str, ...] = tuple(t for t in ALL_TYPES if t != "SNP")
DEFAULT_TYPES: tuple[str, ...] = tuple(sv_filter.DEFAULT_TYPES)
SV_TYPES: tuple[tuple[str, str], ...] = tuple(
    (t, sv_filter.class_of(t)) for t in ALL_TYPES
)

#: 1x1 透明 GIF: ft.Image 在 1.1.x 要求 src 非空, 未出图时先放它并隐藏
EMPTY_IMAGE_SRC = ("data:image/gif;base64,"
                   "R0lGODlhAQABAIAAAAAAAP///yH5BAEAAAAALAAAAAABAAEAAAIBRAA7")

#: 界面里最多渲染多少行 (CSV 永远导出全量)
TABLE_LIMIT = 500
DETAIL_LIMIT = 500

BAR_MODES: tuple[tuple[str, str], ...] = (
    ("Absolute (stacked)", "stack"),
    ("Percent (stacked)", "percent"),
    ("Absolute (grouped, log10)", "dodge_log"),
)

#: 密度曲线Optional类型 (默认就是在线版的 DUP / INS / DEL / INV / TRANS)
DENSITY_TYPES: tuple[str, ...] = ("DUP", "INS", "DEL", "INV", "TRANS", "INVTR", "CPG", "CPL")

#: 命中表显示列序 (Region 提前, 便于判断 SV 是否落在Gene里)
HIT_DISPLAY_ORDER: tuple[str, ...] = (
    "gene", "sample", "chr", "start", "end", "type", "class", "region",
    "length", "id", "n samples",
)


def entry_out_path(entry: dict[str, Any]) -> Path:
    """Resolve an SV index entry to its .out file path.

    Prefer an explicit ``path`` (for user-uploaded arbitrary ``*.out``); otherwise
    keep the legacy ``out + prefix + 'syri.out'`` convention.
    """
    raw = str(entry.get("path") or "").strip()
    if raw:
        return Path(raw).expanduser()
    out_dir = str(entry.get("out") or "").strip()
    prefix = str(entry.get("prefix") or "sample")
    return Path(out_dir) / f"{prefix}syri.out"


# =============================================================================
# 批次 → 索引
# =============================================================================
def collect_batch_entries(rows: Sequence[dict[str, Any]] | None) -> list[dict[str, str]]:
    """从 SyriView 的结果行里挑可建库的 Query。

    hits件与计划一致: `status in {SUCCESS, WARNING}` 且
    `<out>/<prefix>syri.out` 真实存在。失败 / 取消的 Query 不进索引。
    """
    out: list[dict[str, str]] = []
    for row in rows or ():
        status = str(row.get("status") or "").upper()
        if status not in ("SUCCESS", "WARNING"):
            continue
        out_dir = str(row.get("out") or "")
        prefix = str(row.get("prefix") or "sample")
        label = str(row.get("label") or Path(out_dir).name or "sample")
        if not out_dir:
            continue
        # Note: SyriView result rows use `path` for the query FASTA, not the .out
        # output. Build the conventional output path explicitly here.
        path = Path(out_dir) / f"{prefix}syri.out"
        if not path.is_file():
            continue
        out.append({"label": label, "out": out_dir, "prefix": prefix,
                    "path": str(path), "status": status})
    return out


def discover_batch_entries(root: str | Path) -> list[dict[str, str]]:
    """给「已有Output directory」反查批次: `<root>/<query>/*syri.out`。

    每个 Query 一个子目录; 兼容旧版把单 Query 结果直接写在用户选中的根目录。
    标签优先用 Query 目录名 (与运行时结果表一致), 重名时补 `_2`, `_3`。
    """
    base = Path(root)
    if not base.is_dir():
        return []
    files = sorted(base.glob("syri.out")) + sorted(base.glob("*syri.out"))
    files += sorted(base.glob("*/*syri.out"))
    seen: dict[str, int] = {}
    entries: list[dict[str, str]] = []
    for path in dict.fromkeys(files):
        name = path.name
        prefix = name[: -len("syri.out")] or "sample"
        label = path.parent.name if path.parent != base else base.name
        label = label or "sample"
        seen[label] = seen.get(label, 0) + 1
        if seen[label] > 1:
            label = f"{label}_{seen[label]}"
        entries.append({"label": label, "out": str(path.parent), "prefix": prefix,
                        "path": str(path), "status": "SUCCESS"})
    return entries


def _read_gff(path: str | Path | None) -> sv_gff.GffAnnotation | None:
    if not path:
        return None
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return None
    try:
        ann = sv_gff.read_gff(p)
    except Exception:  # noqa: BLE001 - GFF 坏了不影响 Dashboard / 明细
        return None
    return ann if getattr(ann, "ok", False) else None


def build_batch_index(
    entries: Sequence[dict[str, Any]],
    out_root: str | Path,
    *,
    gff_path: str | Path | None = None,
    overwrite: bool = False,
    db_name: str = "sv_index.sqlite",
    progress: Any = None,
) -> sv_index.IndexBuildResult:
    """把一批 SyRI Query 建成 SV 索引。

    优先写 `<out_root>/_panvariome/<db_name>`; 仅在数据库路径/权限/空间错误时
    回退到User cache目录, 数据解析错误不重试。

    * `samples=` 必须显式传: 所有 Query in `samplesyri.out` 同名, 靠文件名推导
      会得到 `sample` / `sample.1`; 
    * `edition="online"`: 明细只写 SR / NOTAL, 与在线版一致; 
    * GFF 缺失/解析失败时仍然建库, 只是 Gene query 不可用。
    """
    paths: list[str] = []
    samples: list[str] = []
    for entry in entries or ():
        status = str(entry.get("status") or "").upper()
        if status and status not in ("SUCCESS", "WARNING"):
            continue                      # FAILED / CANCELLED / SKIPPED 不进索引
        out_dir = str(entry.get("out") or "")
        label = str(entry.get("label") or Path(out_dir).name or "sample")
        path = entry_out_path(entry)
        if not path.is_file():
            continue
        paths.append(str(path))
        samples.append(label)
    if not paths:
        return sv_index.IndexBuildResult(
            ok=False, message="No .out files available for indexing "
                              "(successful query outputs are missing)")

    ann = _read_gff(gff_path)
    kwargs: dict[str, Any] = {
        "paths": paths, "samples": samples, "gff": ann,
        "gff_path": str(gff_path) if gff_path else None,
        "edition": "online", "overwrite": overwrite, "progress": progress,
    }
    failures: list[str] = []
    for path, label in sv_index_candidates(out_root, db_name):
        result = sv_index.build_index(db_path=path, **kwargs)
        if result.ok:
            if failures:
                return replace(
                    result,
                    message=f"Fell back to {label}: " + "; ".join(failures))
            return result
        if not _is_db_path_error(result.message):
            return result
        failures.append(f"{label}: {result.message}")
    return replace(
        result,
        message="; ".join(failures) or "All SV index candidate paths are unavailable")


# =============================================================================
# 小工具 (纯函数, 测试可直接调用)
# =============================================================================
class _Ctx:
    """服务层要的最小上下文 (进度/提示都吞掉)。"""

    cancelled = False

    def note(self, _text: str) -> None:
        pass

    def step(self, *_a, **_k) -> None:
        pass

    def check(self) -> None:
        pass


def _figure_bytes(fig: Any, fmt: str) -> bytes:
    """把 figure 渲染成 SVG / PDF 字节 (保留可编辑文字)。"""
    import matplotlib

    fmt = "pdf" if fmt.lower() == "pdf" else "svg"
    buf = io.BytesIO()
    with matplotlib.rc_context({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }):
        fig.savefig(buf, format=fmt, bbox_inches="tight", facecolor="white")
    data = buf.getvalue()
    if not data:
        raise RuntimeError(f"{fmt.upper()} render result is empty")
    return data


def _png_src(fig: Any) -> str:
    """figure → Flet 可直接显示的 data URI (PNG, 100 dpi)。"""
    import matplotlib

    buf = io.BytesIO()
    with matplotlib.rc_context({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "figure.facecolor": "white",
    }):
        fig.savefig(buf, format="png", dpi=100, bbox_inches="tight")
    data = buf.getvalue()
    if not data:
        raise RuntimeError("PNG render result is empty")
    return "data:image/png;base64," + base64.b64encode(data).decode("ascii")


def _csv_bytes(df: pd.DataFrame | None) -> bytes:
    """DataFrame → UTF-8 BOM CSV (Excel 直接打开不乱码)。"""
    if df is None:
        df = pd.DataFrame()
    data = df.to_csv(index=False).encode("utf-8-sig")
    return data


_EN_COLUMNS = {
    "类别": "Class", "类型": "Type", "说明": "Description",
    "基因": "Gene", "染色体": "Chr", "起点": "Start", "终点": "End",
    "链": "Strand", "长度 (bp)": "Length (bp)", "长度": "Length",
    "样本数": "N samples",
}

_EN_VALUES = {
    "其他": "Other", "内含子": "Intron", "启动子": "Promoter", "基因间": "Intergenic",
    "全部": "All", "(B侧未比对)": "(B unaligned)",
    "SYN 共线性区": "SYN syntenic region",
    "INV 倒位": "INV inversion",
    "TRANS 易位": "TRANS translocation",
    "INVTR 倒位易位": "INVTR inverted translocation",
    "DUP 重复": "DUP duplication",
    "INVDP 倒位重复": "INVDP inverted duplication",
    "HDR 高分化区": "HDR highly diverged region",
    "SYNAL 共线性比对": "SYNAL syntenic alignment",
    "INVAL 倒位比对": "INVAL inverted alignment",
    "TRANSAL 易位比对": "TRANSAL translocation alignment",
    "INVTRAL 倒位易位比对": "INVTRAL inverted translocation alignment",
    "DUPAL 重复比对": "DUPAL duplication alignment",
    "INVDPAL 倒位重复比对": "INVDPAL inverted duplication alignment",
    "SNP 单碱基变异": "SNP single nucleotide variant",
    "INS 插入": "INS insertion",
    "DEL 缺失": "DEL deletion",
    "CPG 拷贝增加": "CPG copy gain",
    "CPL 拷贝丢失": "CPL copy loss",
    "TDM 串联重复": "TDM tandem duplication",
    "NOTAL 未比对区": "NOTAL unaligned region",
}


def _localize_df(df: pd.DataFrame | None) -> pd.DataFrame | None:
    if df is None or not isinstance(df, pd.DataFrame):
        return df
    out = df.rename(columns=_EN_COLUMNS)
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].map(
                lambda v: _EN_VALUES.get(v, v) if isinstance(v, str) else v)
    return out


def _localize_payload(payload: dict[str, Any] | None) -> dict[str, Any] | None:
    if not isinstance(payload, dict):
        return payload
    out = dict(payload)
    for key, val in list(out.items()):
        if isinstance(val, pd.DataFrame):
            out[key] = _localize_df(val)
    return out


def _filter_types(df: pd.DataFrame | None, types: Sequence[str] | None) -> pd.DataFrame | None:
    if df is None or len(df) == 0 or not types:
        return df
    col = "type" if "type" in df.columns else ("Type" if "Type" in df.columns else None)
    if col is None:
        return df
    return df[df[col].astype(str).isin({str(t) for t in types})]


def _len_range(lo_text: str, hi_text: str) -> tuple[float | None, float | None]:
    def parse(text: str, label: str) -> float | None:
        t = (text or "").strip()
        if not t:
            return None
        try:
            v = float(t)
        except ValueError as exc:
            raise ValueError(f"{label}Not a number: {t}") from exc
        if v < 0:
            raise ValueError(f"{label}Cannot be negative: {t}")
        return v

    lo = parse(lo_text, "Min length")
    hi = parse(hi_text, "Max length")
    if lo is not None and hi is not None and lo > hi:
        raise ValueError(f"Min length ({lo:g}) is greater than max length ({hi:g})")
    return lo, hi


def _hits_for_display(df: pd.DataFrame | None) -> pd.DataFrame | None:
    if df is None or len(df) == 0:
        return df
    head = [c for c in df.columns if str(c).lower() in HIT_DISPLAY_ORDER]
    head.sort(key=lambda c: HIT_DISPLAY_ORDER.index(str(c).lower()))
    tail = [c for c in df.columns if c not in head]
    return df.loc[:, head + tail]


def _subset_matrix(m: sv_matrix.MatrixResult | None, gene: str | None):
    """把存在矩阵裁到单个Gene (画图用; 不改动原始对象)。"""
    if m is None or not gene:
        return m
    svs = m.svs[m.svs["Gene"].astype(str) == str(gene)].reset_index(drop=True)
    if svs.empty:
        return None
    mat = m.mat[m.mat["Gene"].astype(str) == str(gene)].reset_index(drop=True)
    return sv_matrix.MatrixResult(mat=mat, svs=svs, n_sv=len(svs),
                                  all_samples=list(m.all_samples))


# =============================================================================
# 四页签视图
# =============================================================================
class SVResultView(ft.Container):
    """SyRI 批次的四页签分析视图 (对齐在线版)。"""

    TABS: tuple[str, ...] = (
        "Dashboard", "Type statistics", "Gene query", "Structural variant details",
    )

    def __init__(
        self,
        *,
        db_path: str | Path,
        entries: Sequence[dict[str, Any]] | None = None,
        gff_path: str | Path | None = "",
        notify: Any = None,
        picker: ft.FilePicker | None = None,
        title: str = "SV analysis",
        download_dir: str | Path | None = None,
    ) -> None:
        super().__init__(expand=True, padding=8)
        self.db_path = str(db_path)
        self.entries = list(entries or [])
        self.gff_path = str(gff_path or "")
        self.download_dir = str(download_dir or "")
        self.notify = notify or (lambda *a, **k: None)
        self._shared_picker = picker
        self._pickers: list[ft.FilePicker] = []
        self._payload: dict[str, Any] | None = None
        self._gene: dict[str, Any] | None = None
        self._shared_raw: pd.DataFrame | None = None
        self._figs: dict[str, dict[str, Any]] = {}
        self._type_boxes: dict[str, ft.Checkbox] = {}
        self._content_ready = False
        self._busy = False
        self._db_has_annotation = self._db_gene_count() > 0
        self._gene_available = self._probe_gene_source()

        self.status = ft.Text("Ready", size=11, color=ft.Colors.GREY_700)
        self.title_text = ft.Text(title, size=20, weight=ft.FontWeight.BOLD)
        self._build_ui()
        self._content_ready = True

    # ------------------------------------------------------------------
    # 构造
    # ------------------------------------------------------------------
    def _db_gene_count(self) -> int:
        p = Path(self.db_path)
        if not p.is_file():
            return 0
        try:
            conn = sqlite3.connect(f"file:{p.as_posix()}?mode=ro", uri=True)
            try:
                return int(conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0])
            finally:
                conn.close()
        except Exception:  # noqa: BLE001 - 老库/被占用都按不可用处理
            return 0

    def _effective_gff_path(self) -> str:
        """库内已嵌入 GFF 时优先用 SQLite 注释; 仅None内嵌注释才走外部 GFF。"""
        return "" if self._db_has_annotation else self.gff_path

    def _probe_gene_source(self) -> bool:
        """Gene query 可用判据: 库内 gene 表非空, 或外部 GFF 可解析出Gene。"""
        if self._db_has_annotation:
            return True
        if self.gff_path and Path(self.gff_path).is_file():
            try:
                ann = sv_gff.read_gff(self.gff_path, use_cache=True)
                return bool(ann.ok and ann.n_genes > 0)
            except Exception:  # noqa: BLE001
                return False
        return False

    def _build_ui(self) -> None:
        filters = self._build_filter_bar()
        dash = self._build_dashboard()
        types = self._build_type_tab()
        gene = self._build_gene_tab()
        detail = self._build_detail_tab()
        self.tabs = ft.Tabs(
            length=len(self.TABS),
            expand=True,
            content=ft.Column([
                ft.TabBar(tabs=[ft.Tab(label=label) for label in self.TABS]),
                ft.TabBarView(controls=[dash, types, gene, detail], expand=True),
            ], expand=True, spacing=0),
        )
        self.content = ft.Column([
            ft.Row([self.title_text, self.status],
                   alignment=ft.MainAxisAlignment.SPACE_BETWEEN),
            filters,
            self.tabs,
        ], expand=True, spacing=4)

    def _build_filter_bar(self) -> ft.Control:
        """全局筛选: SV 类型 (20 类)+ 长度区间 (只作用于查询与共享表)。"""
        boxes: list[ft.Control] = []
        for t in ALL_TYPES:
            box = ft.Checkbox(label=t, value=t in DEFAULT_TYPES)
            self._type_boxes[t] = box
            # 多列网格: 宽屏约 6 /行, 窄屏自动减少列数, 避免筛选区占满整屏。
            boxes.append(ft.Container(
                content=box,
                col={"xs": 4, "sm": 3, "md": 2, "lg": 2},
                padding=0,
            ))
        presets = ft.Row([
            ft.TextButton("All", on_click=lambda _e: self._on_type_preset(_e, ALL_TYPES)),
            ft.TextButton("Structural",
                          on_click=lambda _e: self._on_type_preset(_e, STRUCTURAL_TYPES)),
            ft.TextButton("Default 5",
                          on_click=lambda _e: self._on_type_preset(_e, DEFAULT_TYPES)),
            ft.TextButton("Clear", on_click=lambda _e: self._on_type_preset(_e, ())),
        ], spacing=2, wrap=True)
        len_presets = ft.Row([
            ft.TextButton("Len: No filter", on_click=lambda _e: self._on_len_preset(_e, None, None)),
            ft.TextButton(">=50", on_click=lambda _e: self._on_len_preset(_e, 50, None)),
            ft.TextButton(">=1kb", on_click=lambda _e: self._on_len_preset(_e, 1000, None)),
            ft.TextButton(">=10kb", on_click=lambda _e: self._on_len_preset(_e, 10000, None)),
        ], spacing=2, wrap=True)
        self.len_min = ft.TextField(label="Len min (bp)", width=140)
        self.len_max = ft.TextField(label="Len max (bp)", width=140)
        self.filter_hint = ft.Text("", size=10, color=ft.Colors.RED_700)
        return ft.Container(
            padding=8, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Row([ft.Text("SV types:", size=11), presets], wrap=True),
                ft.ResponsiveRow(boxes, spacing=2, run_spacing=0),
                ft.Row([self.len_min, self.len_max,
                        ft.TextButton("Apply filters", on_click=self._apply_filters),
                        *len_presets.controls], wrap=True, spacing=8),
                self.filter_hint,
            ], spacing=4),
        )

    async def _on_type_preset(self, _e: Any, preset: Sequence[str]) -> None:
        keep = {str(t) for t in preset}
        for name, box in self._type_boxes.items():
            box.value = name in keep
        await self._apply_filters()

    async def _on_len_preset(self, _e: Any, lo: Any, hi: Any) -> None:
        self.len_min.value = "" if lo is None else str(lo)
        self.len_max.value = "" if hi is None else str(hi)
        await self._apply_filters()

    async def _apply_filters(self, _e: Any = None) -> None:
        self.filter_hint.value = ""
        try:
            _len_range(self.len_min.value, self.len_max.value)
        except ValueError as exc:
            self.filter_hint.value = str(exc)
            self._update()
            return
        if self._payload is None:
            self._update()
            return
        await self._render_dashboard_figures()
        await self._on_bar_mode(None)
        await self._render_density(None)
        await self._reload_sharing()
        self._update()

    def _attached_page(self):
        try:
            return self.page
        except RuntimeError:
            return None

    def _update(self) -> None:
        page = self._attached_page()
        if page is not None:
            page.update()

    def _picker(self) -> ft.FilePicker:
        """单例 FilePicker: 整个视图只注册一个 (所有导出共用)。"""
        if self._shared_picker is not None:
            page = self._attached_page()
            if page is not None and self._shared_picker not in page.services:
                page.services.append(self._shared_picker)
            return self._shared_picker
        if not self._pickers:
            fp = ft.FilePicker()
            self._pickers.append(fp)
            page = self._attached_page()
            if page is not None and fp not in page.services:
                page.services.append(fp)
        return self._pickers[0]

    # ---- 通用卡片 ------------------------------------------------------
    def _kpi_row(self, specs: Iterable[tuple[str, str, str]]) -> dict[str, ft.Text]:
        values: dict[str, ft.Text] = {}
        cards: list[ft.Control] = []
        for key, title, hint in specs:
            value = ft.Text("-", size=22, weight=ft.FontWeight.BOLD)
            values[key] = value
            cards.append(ft.Container(
                expand=True, padding=10, border_radius=6,
                bgcolor=ft.Colors.BLUE_GREY_50,
                content=ft.Column([
                    ft.Text(title, size=11, color=ft.Colors.GREY_700),
                    value,
                    ft.Text(hint, size=10, color=ft.Colors.GREY_600),
                ], spacing=0),
            ))
        return values

    def _figure_card(self, key: str, title: str, hint: str = "",
                     height: int = 360) -> ft.Container:
        image = ft.Image(src=EMPTY_IMAGE_SRC, visible=False, height=height,
                         fit=ft.BoxFit.CONTAIN)
        self._figs[key] = {"image": image, "fig": None, "data": None, "title": title}
        return ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Text(title, size=13, weight=ft.FontWeight.BOLD),
                ft.Text(hint, size=10, color=ft.Colors.GREY_600) if hint else ft.Text(""),
                image,
                ft.Row([
                    ft.TextButton("Download SVG",
                                  on_click=lambda _e, k=key: self.export_figure(k, "svg")),
                    ft.TextButton("Download PDF",
                                  on_click=lambda _e, k=key: self.export_figure(k, "pdf")),
                    ft.TextButton("Download CSV",
                                  on_click=lambda _e, k=key: self.export_figure_data(k)),
                ], spacing=2, wrap=True),
            ], spacing=4),
        )

    def _table_box(self, height: int = 280) -> tuple[ft.Container, ft.Column]:
        body = ft.Column([ft.Text("No data", size=11, color=ft.Colors.GREY_600)],
                         scroll=ft.ScrollMode.AUTO, spacing=0)
        box = ft.Container(height=height, content=body)
        return box, body

    @staticmethod
    def _fill_table(body: ft.Column, df: pd.DataFrame | None, *,
                    limit: int = TABLE_LIMIT) -> None:
        if df is None or len(df) == 0:
            body.controls = [ft.Text("No data", size=11, color=ft.Colors.GREY_600)]
            return
        shown = df.head(limit)
        cols = [str(c) for c in shown.columns]
        table = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(c)) for c in cols],
            rows=[ft.DataRow(cells=[ft.DataCell(ft.Text(str(row[c])))
                                    for c in shown.columns])
                  for _, row in shown.iterrows()],
            column_spacing=14,
        )
        body.controls = [ft.Row([table], scroll=ft.ScrollMode.AUTO)]

    # ------------------------------------------------------------------
    # 页签 1: Dashboard
    # ------------------------------------------------------------------
    def _build_dashboard(self) -> ft.Control:
        self.kpi = self._kpi_row((
            ("samples", "Samples", "SyRI queries in this batch"),
            ("total", "SV records (no SNP)", "Records in analysis scope"),
            ("sr", "Structural rearrangements (SR)", "SYN / INV / TRANS / DUP …"),
            ("shv", "Short variants (ShV, no SNP)", "INS / DEL / CPG / CPL / TDM"),
        ))
        self.dash_note = ft.Text("Waiting for batch data...", size=10, color=ft.Colors.GREY_600)

        self._dash_class = self._figure_card(
            "dash_class", "SV total per sample (by class)",
            "Stacked bars; samples sorted by total. SR = structural rearrangement, ShV = short variant.",
            360)
        self._dash_stack = self._figure_card(
            "dash_stack", "SV type composition per sample",
            "Same data split by type; y-axis mode is controlled on the Type statistics tab.",
            380)
        self._dash_chr = self._figure_card(
            "dash_chr", "Chromosome x sample SV density",
            "Color = log10(N+1); one row per chromosome, one column per sample.", 380)
        self._dash_len = self._figure_card(
            "dash_len", "SV length distribution per sample (no SNP)",
            "Box = Q1-Q3, whiskers = P10-P90, x = min / max.", 360)
        self._dash_share = self._figure_card(
            "dash_share", "Cross-sample sharing of SV",
            "Shared = identical position + length + type across samples.", 340)

        self.shared_min = ft.TextField(label="Min samples", value="2", width=120)
        self.btn_shared = ft.TextButton("Load shared SV", on_click=self._reload_sharing)
        self.shared_hint = ft.Text("Shared table is loaded from the index.", size=10,
                                   color=ft.Colors.GREY_600)
        self.shared_box, self.shared_body = self._table_box(240)
        shared_card = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Text("Shared SV (position + length + type identical)", size=13,
                        weight=ft.FontWeight.BOLD),
                ft.Row([self.shared_min, self.btn_shared,
                        ft.TextButton("Download CSV",
                                      on_click=self._export_shared_csv)], wrap=True),
                self.shared_hint, self.shared_box,
            ], spacing=4),
        )

        self.type_matrix_box, self.type_matrix_body = self._table_box(300)
        matrix_card = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Text("Sample x type count matrix", size=13, weight=ft.FontWeight.BOLD),
                ft.Row([ft.TextButton(
                    "Download CSV",
                    on_click=lambda _e: self.export_table(
                        self._payload.get("type_wide") if self._payload else None,
                        "sample_type_matrix"))]),
                self.type_matrix_box,
            ], spacing=4),
        )

        return ft.Column([
            ft.Row(list(self.kpi.values()), wrap=True, spacing=8),
            self.dash_note,
            self._dash_class, self._dash_stack, self._dash_chr,
            self._dash_len, self._dash_share,
            shared_card, matrix_card,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=10)

    # ------------------------------------------------------------------
    # 页签 2: Type statistics
    # ------------------------------------------------------------------
    def _build_type_tab(self) -> ft.Control:
        self.type_wide_box, self.type_wide_body = self._table_box(280)
        wide_card = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Text("SV type count matrix per sample", size=13,
                        weight=ft.FontWeight.BOLD),
                ft.Row([ft.TextButton(
                    "Download CSV",
                    on_click=lambda _e: self.export_table(
                        self._payload.get("type_wide") if self._payload else None,
                        "type_count_matrix"))]),
                self.type_wide_box,
            ], spacing=4),
        )

        self._type_sample_checks: list[tuple[str, ft.Checkbox]] = []
        self.type_sample_hint = ft.Text("Plot samples: all", size=10, color=ft.Colors.GREY_600)
        self.type_sample_row = ft.Row([], wrap=True, spacing=2, run_spacing=2)
        self.bar_mode = ft.Dropdown(
            label="Stacked bar mode", value="stack", width=260,
            options=[ft.DropdownOption(key=key, text=label) for label, key in BAR_MODES],
            on_select=self._on_bar_mode,
        )
        self.stack_card = self._figure_card(
            "type_stack", "Type composition per sample",
            "Stacked or grouped bars; labels only on segments >= 2%.", 400)

        self.density_boxes: dict[str, ft.Checkbox] = {}
        for t in DENSITY_TYPES:
            self.density_boxes[t] = ft.Checkbox(label=t, value=t in DEFAULT_TYPES)
        self.density_adjust = ft.TextField(label="Bandwidth", value="1.0", width=120)
        self.density_facet = ft.Checkbox(label="Facet by sample", value=True)
        self.btn_density = ft.TextButton("Refresh density", on_click=self._render_density)
        self.density_card = self._figure_card(
            "type_density", "Length density of selected types",
            "KDE on log10(length), area normalized to 1. CSV columns: Sample, Type, Len, Dens.",
            420)

        controls = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Row([self.bar_mode], wrap=True),
                ft.Row([
                    ft.Text("Plot samples (Type stats):", size=11),
                    ft.TextButton("All", on_click=lambda _e: self._all_type_samples(True)),
                    ft.TextButton("Clear", on_click=lambda _e: self._all_type_samples(False)),
                    self.type_sample_hint,
                ], wrap=True, spacing=4),
                self.type_sample_row,
                ft.Row([ft.Text("Density types:", size=11), *self.density_boxes.values()],
                       wrap=True),
                ft.Row([self.density_adjust, self.density_facet, self.btn_density],
                       wrap=True),
            ], spacing=6),
        )
        return ft.Column([
            wide_card, self.stack_card, controls, self.density_card,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=10)

    # ------------------------------------------------------------------
    # 页签 3: Gene query
    # ------------------------------------------------------------------
    def _build_gene_tab(self) -> ft.Control:
        self.gene_input = ft.TextField(
            label="Gene IDs (comma / space / newline separated)", multiline=True,
            min_lines=2, max_lines=5, width=520)
        self.flank = ft.TextField(label="Flank (bp)", value="2000", width=140)
        self.shared_min_gene = ft.TextField(label="Min shared samples", value="1", width=170)
        self.btn_query = ft.TextButton("Query", on_click=self._run_gene_query,
                                       disabled=not self._gene_available)
        self.gene_hint = ft.Text(
            "Annotation available: reference GFF3 or gene table in the index database." if self._gene_available
            else "Reference GFF3 is missing; gene query is unavailable. Dashboard / Type statistics / "
                 "Structural variant details are still available.",
            size=10, color=ft.Colors.GREY_700,
        )

        query_card = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Row([self.gene_input], wrap=True),
                ft.Row([self.flank, self.shared_min_gene, self.btn_query], wrap=True),
                self.gene_hint,
            ], spacing=6),
        )

        self.gkpi = self._kpi_row((
            ("genes", "Queried genes", "Submitted"),
            ("missing", "Not found", "Not in annotation"),
            ("with_hits", "Genes with SV", ">= 1 hit in window"),
            ("hits", "SV records", "In these windows"),
        ))

        # 1) Gene信息
        self.genes_box, self.genes_body = self._table_box(320)

        # 2) 窗口内计数: AllGene汇总 + Gene x 样本热图
        self._gene_pooled = self._figure_card(
            "gene_pooled", "SV counts per sample (all genes)",
            "Pooled over all queried genes.", 400)
        self._gene_heat = self._figure_card(
            "gene_heat", "Gene x sample heatmap",
            "Color = log10(count+1); numbers are counts.", 380)
        window_tab = ft.Column([self._gene_pooled, self._gene_heat],
                               scroll=ft.ScrollMode.AUTO, expand=True, spacing=8)

        # 3) 逐Gene视图
        self.gene_focus = ft.Dropdown(label="Gene", width=280,
                                      on_select=self._on_focus_gene)
        self.insdel_min = ft.TextField(label="INS/DEL >= (bp)", value="50", width=160)
        self.btn_insdel = ft.TextButton("Draw INS/DEL track", on_click=self._run_insdel)
        self._gene_region = self._figure_card(
            "gene_region", "SV region composition (selected gene)",
            "Counts by Region from the gene annotation.", 340)
        self._gene_counts = self._figure_card(
            "gene_counts", "SV counts per sample (selected gene)",
            "One bar per sample.", 340)
        self._gene_insdel = self._figure_card(
            "gene_insdel", "INS / DEL track (selected gene)",
            "Only INS/DEL; uses its own min length, not the global filter.", 360)
        focus_tab = ft.Column([
            ft.Row([self.gene_focus, self.insdel_min, self.btn_insdel], wrap=True),
            self._gene_region, self._gene_counts, self._gene_insdel,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=8)

        # 4) 存在/缺失矩阵
        self.matrix_mode = ft.Dropdown(
            label="Matrix view", value="merged", width=220,
            options=[ft.DropdownOption(key="merged", text="All SV (merged)"),
                     ft.DropdownOption(key="gene", text="By gene")],
            on_select=self._on_matrix_mode)
        self.matrix_gene = ft.Dropdown(label="Gene", width=260,
                                       on_select=self._on_matrix_gene)
        self.pos_tol = ft.TextField(label="Position tol (bp)", value="100", width=170)
        self.len_tol = ft.TextField(label="Length tol (bp)", value="100", width=160)
        self.btn_matrix = ft.TextButton("Rebuild matrix", on_click=self._rebuild_matrix)
        self._gene_matrix = self._figure_card(
            "gene_matrix", "SV presence / absence matrix",
            "1 = sample carries this SV cluster, 0 = absent. Tolerances: 100 bp position/length.",
            380)
        self.matrix_box, self.matrix_body = self._table_box(260)
        matrix_tab = ft.Column([
            ft.Row([self.matrix_mode, self.matrix_gene], wrap=True),
            ft.Row([self.pos_tol, self.len_tol, self.btn_matrix,
                    ft.TextButton("Download CSV",
                                  on_click=lambda _e: self.export_table(
                                      self._matrix_wide_cache, "gene_presence_matrix"))],
                   wrap=True),
            self._gene_matrix, self.matrix_box,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=8)

        self.gene_tabs = ft.Tabs(
            length=4, expand=True,
            content=ft.Column([
                ft.TabBar(tabs=[ft.Tab(label=x) for x in
                                ("Gene info", "Window SV", "Per-gene", "Presence matrix")]),
                ft.TabBarView(controls=[
                    ft.Column([self.genes_box], scroll=ft.ScrollMode.AUTO, expand=True),
                    window_tab, focus_tab, matrix_tab,
                ], expand=True),
            ], expand=True),
        )

        # 命中明细
        self.hits_box, self.hits_body = self._table_box(300)
        hits_card = ft.Container(
            padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
            content=ft.Column([
                ft.Row([ft.Text("SV hits in the query windows", size=13,
                                weight=ft.FontWeight.BOLD),
                        ft.TextButton("Download CSV",
                                      on_click=lambda _e: self.export_table(
                                          self._gene.get("hits") if self._gene else None,
                                          "gene_window_hits"))]),
                self.hits_box,
            ], spacing=4),
        )
        self._matrix_wide_cache: pd.DataFrame | None = None

        controls = ft.Column([
            query_card,
            ft.Row(list(self.gkpi.values()), wrap=True, spacing=8),
            self.gene_tabs,
            hits_card,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=10)
        if not self._gene_available:
            for control in (self.gene_input, self.flank, self.shared_min_gene,
                            self.btn_insdel):
                control.disabled = True
        return controls

    # ------------------------------------------------------------------
    # 页签 4: SV details
    # ------------------------------------------------------------------
    def _build_detail_tab(self) -> ft.Control:
        self.detail_sample = ft.Dropdown(label="Sample", width=280,
                                         on_select=self._on_detail_sample)
        self.btn_detail = ft.TextButton("Load SR details", on_click=self._load_detail)
        self.detail_hint = ft.Text(
            "Default view: SR blocks (TRANS / DUP / INV …).", size=10,
            color=ft.Colors.GREY_600)
        self.detail_box, self.detail_body = self._table_box(520)
        self._detail_cache: pd.DataFrame | None = None
        return ft.Column([
            ft.Container(
                padding=10, border=ft.Border.all(1, ft.Colors.GREY_300), border_radius=6,
                content=ft.Column([
                    ft.Row([self.detail_sample, self.btn_detail,
                            ft.TextButton("Download CSV",
                                          on_click=self._export_detail_csv)],
                           wrap=True),
                    self.detail_hint,
                ], spacing=6),
            ),
            self.detail_box,
        ], scroll=ft.ScrollMode.AUTO, expand=True, spacing=10)

    # ==================================================================
    # 载入: 扫描批次 + 看板 + 共享 + 明细样本
    # ==================================================================
    def _scan_batch(self) -> dict[str, Any] | None:
        pairs: list[tuple[str, str]] = []
        for entry in self.entries:
            path = entry_out_path(entry)
            if path.is_file():
                label = str(entry.get("label") or path.parent.name)
                pairs.append((label, str(path)))
        if not pairs:
            return None
        samples = [label for label, _path in pairs]
        files = [path for _label, path in pairs]
        return services.scan_files(_Ctx(), files=files, samples=samples, use_cache=True)

    async def load(self) -> None:
        """后台扫描批次并把看板 / 类型统计 / 明细样本填好。"""
        if self._payload is not None:
            return
        self.status.value = "Scanning batch outputs and building charts..."
        self._update()
        try:
            payload = await asyncio.to_thread(self._scan_batch)
        except Exception as exc:  # noqa: BLE001 - 只提示, 不破坏运行结果
            self.status.value = f"Scan failed: {exc}"
            self._update()
            return
        payload = _localize_payload(payload)
        self._payload = payload
        if payload is not None:
            self._fill_kpis(payload)
            self._fill_type_tables(payload)
            self._sync_type_samples(payload)
            await self._render_dashboard_figures()
            await self._on_bar_mode(None)
            await self._render_density(None)
            await self._reload_sharing()
        else:
            self.dash_note.value = "No scannable *syri.out files; Gene query and SV details are still available."
        self._sync_detail_samples(payload)
        await self._load_detail()
        self.status.value = "Ready"
        self._update()

    def _fill_kpis(self, payload: dict[str, Any]) -> None:
        totals = payload.get("totals") or {}
        self.kpi["samples"].value = f"{int(totals.get('n_files', 0)):,}"
        self.kpi["total"].value = f"{int(totals.get('n_records', 0)):,}"
        self.kpi["sr"].value = f"{int(totals.get('SR', 0)):,}"
        self.kpi["shv"].value = f"{int(totals.get('ShV', 0)):,}"
        n_snp = int(totals.get("n_snp", 0))
        self.dash_note.value = (
            f"SNP records excluded from all charts and queries: {n_snp:,}. "
            f"AL {int(totals.get('AL', 0)):,} · NOTAL {int(totals.get('NOTAL', 0)):,}.")

    def _fill_type_tables(self, payload: dict[str, Any]) -> None:
        wide = payload.get("type_wide")
        self._fill_table(self.type_matrix_body, wide, limit=TABLE_LIMIT)
        self._fill_table(self.type_wide_body, wide, limit=TABLE_LIMIT)

    def _selected_types(self) -> list[str] | None:
        sel = [t for t, box in self._type_boxes.items() if box.value]
        if not sel or len(sel) == len(self._type_boxes):
            return None
        return sel

    async def _make_figure(self, key: str, fn: Any, *args: Any,
                           data: pd.DataFrame | None = None,
                           **kwargs: Any) -> None:
        try:
            fig = await asyncio.to_thread(fn, *args, **kwargs)
            src = await asyncio.to_thread(_png_src, fig)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Plot failed ({key}): {exc}"
            self._update()
            return
        self._set_figure(key, fig, src, data)

    def _set_figure(self, key: str, fig: Any, src: str,
                    data: pd.DataFrame | None = None) -> None:
        info = self._figs.get(key)
        if info is None:
            return
        old = info.get("fig")
        if old is not None and old is not fig:
            try:  # 换图时释放上一张, 长时间调参不会越攒越多
                import matplotlib.pyplot as plt

                plt.close(old)
            except Exception:  # noqa: BLE001
                pass
        info["fig"] = fig
        info["data"] = data
        info["image"].src = src
        info["image"].visible = True

    async def _render_dashboard_figures(self) -> None:
        if self._payload is None:
            return
        p = self._payload
        types = self._selected_types()
        await self._make_figure("dash_class", charts.sample_class_figure,
                                p.get("sample_class"), data=p.get("sample_class"))
        await self._make_figure("dash_chr", charts.chr_heatmap_figure,
                                _filter_types(p.get("chr_long"), types),
                                data=_filter_types(p.get("chr_long"), types))
        await self._make_figure("dash_len", charts.length_box_figure,
                                p.get("sample_len"), data=p.get("sample_len"))

    async def _render_dashboard_stack(self) -> None:
        if self._payload is None:
            return
        p = self._payload
        types = self._selected_types() or list(ALL_TYPES)
        df = _filter_types(p.get("type_long"), types)
        mode = self._current_bar_mode()
        await self._make_figure("dash_stack", charts.type_stack_figure, df,
                                mode=mode, show_labels=True, types=types,
                                width=10.0, height=5.0, data=df)

    def _current_bar_mode(self) -> str:
        value = str(self.bar_mode.value or "stack")
        return value if value in ("stack", "percent", "dodge_log") else "stack"

    # ==================================================================
    # 类型统计
    # ==================================================================
    def _sync_type_samples(self, payload: dict[str, Any] | None) -> None:
        names: list[str] = []
        if payload:
            cls = payload.get("sample_class")
            if cls is not None and len(cls) and "sample" in cls.columns:
                names = [str(x) for x in cls["sample"]]
        if not names and Path(self.db_path).is_file():
            try:
                conn = sqlite3.connect(f"file:{Path(self.db_path).as_posix()}?mode=ro", uri=True)
                try:
                    names = [str(r[0]) for r in conn.execute(
                        "SELECT sample FROM agg_sample ORDER BY rowid").fetchall()]
                finally:
                    conn.close()
            except Exception:  # noqa: BLE001
                names = []
        if not names:
            names = [str(e.get("label") or "") for e in self.entries]
        names = [n for n in dict.fromkeys(names) if n]
        self._type_sample_checks = [
            (n, ft.Checkbox(label=n, value=True,
                            on_change=lambda _e: self._on_type_samples_changed()))
            for n in names
        ]
        self.type_sample_row.controls = [cb for _n, cb in self._type_sample_checks]
        self._on_type_samples_changed()

    def _selected_type_samples(self) -> set[str] | None:
        names = [n for n, cb in self._type_sample_checks if cb.value]
        total = len(self._type_sample_checks)
        if not names or len(names) == total:
            return None
        return set(names)

    def _on_type_samples_changed(self) -> None:
        names = [n for n, cb in self._type_sample_checks if cb.value]
        total = len(self._type_sample_checks)
        self.type_sample_hint.value = (
            "Plot samples: all" if not names or len(names) == total
            else f"Plot samples: {len(names)}/{total}")
        self._update()

    def _all_type_samples(self, value: bool) -> None:
        for _n, cb in self._type_sample_checks:
            cb.value = value
        self._on_type_samples_changed()

    async def _on_bar_mode(self, _e: Any) -> None:
        if self._payload is None:
            return
        types = self._selected_types() or list(ALL_TYPES)
        df = _filter_types(self._payload.get("type_long"), types)
        picked = self._selected_type_samples()
        if picked is not None and df is not None and "sample" in df.columns:
            df = df[df["sample"].astype(str).isin(picked)].reset_index(drop=True)
        mode = self._current_bar_mode()
        await self._make_figure("type_stack", charts.type_stack_figure, df,
                                mode=mode, show_labels=True, types=types,
                                width=10.0, height=5.2, data=df)
        await self._render_dashboard_stack()
        self._update()

    def _density_types(self) -> list[str]:
        picked = [t for t, box in self.density_boxes.items() if box.value]
        return picked or list(DEFAULT_TYPES)

    async def _render_density(self, _e: Any = None) -> None:
        if self._payload is None:
            self._update()
            return
        types = self._density_types()
        len_samples = self._payload.get("len_samples") or {}
        picked = self._selected_type_samples()
        if picked is not None:
            len_samples = {k: v for k, v in len_samples.items() if str(k) in picked}
        try:
            adjust = max(0.1, float(str(self.density_adjust.value or "1.0")))
        except ValueError:
            adjust = 1.0
        facet = bool(self.density_facet.value)

        def render():
            from panvariome.visualization import stats as viz_stats

            res = viz_stats.length_density_data(len_samples, types, adjust=adjust)
            fig = charts.length_density_figure(
                len_samples, types, adjust=adjust, facet=facet, width=11.0)
            return fig, res.get("data")

        try:
            fig, data = await asyncio.to_thread(render)
            src = await asyncio.to_thread(_png_src, fig)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Density plot failed: {exc}"
            self._update()
            return
        self._set_figure("type_density", fig, src,
                         data if isinstance(data, pd.DataFrame) else None)
        self._update()

    # ==================================================================
    # 共享表
    # ==================================================================
    async def _reload_sharing(self, _e: Any = None) -> None:
        if not Path(self.db_path).is_file():
            self.shared_hint.value = "No index database; cannot read sharing statistics."
            self._update()
            return
        try:
            min_n = max(2, int(str(self.shared_min.value or "2")))
        except ValueError:
            min_n = 2
        types = self._selected_types()
        try:
            lo, hi = _len_range(self.len_min.value, self.len_max.value)
        except ValueError:
            lo = hi = None
        try:
            payload = await asyncio.to_thread(
                services.sharing, _Ctx(), db_path=self.db_path, min_samples=min_n,
                types=",".join(types) if types else None, len_min=lo, len_max=hi)
        except Exception as exc:  # noqa: BLE001
            self.shared_hint.value = f"Failed to read sharing table: {exc}"
            self._update()
            return
        table = _localize_df(payload.get("table"))
        self._shared_raw = table
        self._fill_table(self.shared_body, table, limit=TABLE_LIMIT)
        n = 0 if table is None else len(table)
        total = int(payload.get("n_total", n))
        self.shared_hint.value = (
            f"SV shared by >= {min_n} samples: {total:,} matching rows"
            + (f" (showing {min(n, TABLE_LIMIT):,}; table capped at {TABLE_LIMIT}, CSV exports all)"
               if total > TABLE_LIMIT else f" (showing {n:,})"))
        hist = payload.get("hist")
        await self._make_figure("dash_share", charts.sharing_figure, hist, data=hist)
        self._update()

    # ==================================================================
    # Gene查询
    # ==================================================================
    def _gene_ids(self) -> list[str]:
        raw = str(self.gene_input.value or "")
        for sep in (", ", ", ", ";", "; ", "\n", "\t", " "):
            raw = raw.replace(sep, ",")
        return [g for g in (x.strip() for x in raw.split(",")) if g]

    async def _run_gene_query(self, _e: Any = None) -> None:
        if not self._gene_available:
            self.gene_hint.value = "Reference GFF3 is missing; gene query is unavailable."
            self._update()
            return
        genes = self._gene_ids()
        if not genes:
            self.gene_hint.value = "Enter at least one gene ID."
            self._update()
            return
        try:
            lo, hi = _len_range(self.len_min.value, self.len_max.value)
            flank = max(0, int(str(self.flank.value or "2000")))
            shared_min = max(1, int(str(self.shared_min_gene.value or "1")))
        except ValueError as exc:
            self.gene_hint.value = str(exc)
            self._update()
            return
        types = self._selected_types()
        self.btn_query.disabled = True
        self.status.value = f"Querying {len(genes)} genes..."
        self._update()
        try:
            payload = await asyncio.to_thread(
                services.query_genes, _Ctx(), db_path=self.db_path, genes=genes,
                flank=flank, types=",".join(types) if types else None,
                len_min=lo, len_max=hi, gff_path=self._effective_gff_path(),
                shared_min=shared_min)
        except Exception as exc:  # noqa: BLE001
            self.gene_hint.value = f"Query failed: {exc}"
            self.status.value = "Gene query failed"
            self.btn_query.disabled = False
            self._update()
            return
        payload = _localize_payload(payload)
        self._gene = payload
        self._fill_gene_payload(payload)
        await self._render_gene_pooled(payload)
        await self._render_gene_focus()
        await self._render_matrix()
        self.btn_query.disabled = False
        self.status.value = f"Query complete: {int((payload.get('stats') or {}).get('n_hits', 0)):,} hits"
        self._update()

    def _fill_gene_payload(self, payload: dict[str, Any]) -> None:
        st = payload.get("stats") or {}
        self.gkpi["genes"].value = f"{int(st.get('n_genes', 0)):,}"
        self.gkpi["missing"].value = f"{int(st.get('n_not_found', 0)):,}"
        self.gkpi["with_hits"].value = f"{int(st.get('n_genes_with_hits', 0)):,}"
        self.gkpi["hits"].value = f"{int(st.get('n_hits', 0)):,}"
        self._fill_table(self.genes_body, payload.get("genes"))
        self._fill_table(self.hits_body, _hits_for_display(payload.get("hits")))

        # 逐Gene/矩阵下拉只列出“本次查询确有命中”的Gene (与在线版一致)。
        choices: list[str] = []
        hits = payload.get("hits")
        if hits is not None and len(hits) and "Gene" in hits.columns:
            for g in hits["Gene"].astype(str):
                if g not in choices:
                    choices.append(g)
        self.gene_focus.options = [ft.DropdownOption(key=g, text=g) for g in choices[:500]]
        self.gene_focus.value = choices[0] if choices else None

        self.matrix_gene.options = [ft.DropdownOption(key=g, text=g) for g in choices[:500]]
        if choices and str(self.matrix_gene.value or "") not in choices:
            self.matrix_gene.value = choices[0]
        elif not choices:
            self.matrix_gene.value = None

    async def _render_gene_pooled(self, payload: dict[str, Any]) -> None:
        summary = payload.get("summary")
        if summary is not None and len(summary):
            if "Gene" in summary.columns:
                pooled = summary.groupby(["sample", "type"], as_index=False)["n"].sum()
            else:
                pooled = summary
            await self._make_figure("gene_pooled", charts.gene_counts_figure, pooled,
                                    pooled_genes=int(payload.get("n_found") or 0),
                                    data=pooled)
            await self._make_figure("gene_heat", charts.gene_heatmap_figure, summary,
                                    data=summary)
        else:
            await self._make_figure("gene_pooled", charts.gene_counts_figure, None)
            await self._make_figure("gene_heat", charts.gene_heatmap_figure, None)

    def _clear_figure(self, key: str) -> None:
        info = self._figs.get(key)
        if not info:
            return
        old = info.get("fig")
        if old is not None:
            try:
                import matplotlib.pyplot as plt

                plt.close(old)
            except Exception:  # noqa: BLE001
                pass
        info["fig"] = None
        info["data"] = None
        info["image"].visible = False

    async def _on_focus_gene(self, _e: Any = None) -> None:
        await self._render_gene_focus()
        self._update()

    async def _render_gene_focus(self) -> None:
        payload = self._gene
        gene = str(self.gene_focus.value or "")
        hits = payload.get("hits") if payload else None
        if (not payload or not gene or hits is None or len(hits) == 0):
            for key in ("gene_region", "gene_counts", "gene_insdel"):
                self._clear_figure(key)
            return
        try:
            tabs = await asyncio.to_thread(services.focus_tables, hits, gene)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Per-gene statistics failed: {exc}"
            return
        tabs = {k: _localize_df(v) if isinstance(v, pd.DataFrame) else v
                for k, v in tabs.items()}
        await self._make_figure("gene_region", charts.region_figure,
                                tabs.get("region"), data=tabs.get("region"))
        await self._make_figure("gene_counts", charts.gene_counts_figure,
                                tabs.get("counts"), focus_gene=gene,
                                data=tabs.get("counts"))
        self._figs["gene_insdel"]["image"].visible = False

    async def _run_insdel(self, _e: Any = None) -> None:
        gene = str(self.gene_focus.value or "")
        if not gene:
            self.gene_hint.value = "Run a query and select a gene first."
            self._update()
            return
        try:
            len_min = max(0.0, float(str(self.insdel_min.value or "50")))
            flank = max(0, int(str(self.flank.value or "2000")))
        except ValueError:
            len_min, flank = 50.0, 2000
        try:
            payload = await asyncio.to_thread(
                services.gene_focus_insdel, _Ctx(), db_path=self.db_path, gene=gene,
                flank=flank, len_min=len_min, gff_path=self._effective_gff_path())
        except Exception as exc:  # noqa: BLE001
            self.gene_hint.value = f"INS/DEL track failed: {exc}"
            self._update()
            return
        data = payload.get("data") or {}
        events = data.get("events")
        if isinstance(events, pd.DataFrame):
            events = _localize_df(events)
            data["events"] = events
        await self._make_figure(
            "gene_insdel", charts.gene_insdel_figure, data, len_min=len_min,
            data=events if isinstance(events, pd.DataFrame) else None)
        self._update()

    # ---- 存在/缺失矩阵 -------------------------------------------------
    def _matrix_view(self) -> str:
        return "gene" if str(self.matrix_mode.value or "merged") == "gene" else "merged"

    async def _on_matrix_mode(self, _e: Any = None) -> None:
        await self._render_matrix()
        self._update()

    async def _on_matrix_gene(self, _e: Any = None) -> None:
        await self._render_matrix()
        self._update()

    async def _rebuild_matrix(self, _e: Any = None) -> None:
        """按用户给的容差重建存在/缺失矩阵 (只重算合并, 不改查询命中)。"""
        payload = self._gene
        if not payload:
            return
        hits = payload.get("hits")
        if hits is None or len(hits) == 0:
            self.gene_hint.value = "No hits available; cannot rebuild matrix."
            self._update()
            return
        try:
            pos_tol = max(0, int(str(self.pos_tol.value or "100")))
            len_tol = max(0, int(str(self.len_tol.value or "100")))
        except ValueError:
            pos_tol, len_tol = 100, 100
        raw = hits.rename(columns={
            "Sample": "sample", "Chr": "chr", "Start": "start",
            "End": "end", "Type": "type", "Length": "len",
        })
        gene = None
        genes = payload.get("genes")
        if genes is not None and len(genes):
            col = "Gene" if "Gene" in genes.columns else str(genes.columns[0])
            vals = genes[col].astype(str).unique().tolist()
            gene = vals[0] if len(vals) == 1 else None
        m0 = payload.get("matrix")
        all_samples = list(m0.all_samples) if m0 is not None else None
        try:
            m = await asyncio.to_thread(
                sv_matrix.build_presence_matrix, raw, pos_tol, len_tol,
                all_samples=all_samples, gene=gene)
        except Exception as exc:  # noqa: BLE001
            self.gene_hint.value = f"Matrix rebuild failed: {exc}"
            self._update()
            return
        payload["matrix"] = m
        self.status.value = (
            f"Matrix rebuilt with {pos_tol} bp position / {len_tol} bp length tolerance: "
            f"{0 if m is None else m.n_sv:,} SVs")
        await self._render_matrix()
        self._update()

    async def _render_matrix(self) -> None:
        payload = self._gene
        if not payload:
            return
        m = payload.get("matrix")
        mode = self._matrix_view()
        gene = str(self.matrix_gene.value or "") if mode == "gene" else None
        try:
            wide = await asyncio.to_thread(
                sv_matrix.matrix_wide, m, merged=(mode == "merged"), gene=gene)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Presence/absence matrix failed: {exc}"
            return
        self._matrix_wide_cache = wide
        self._fill_table(self.matrix_body, wide)
        sub = _subset_matrix(m, gene) if gene else m
        await self._make_figure("gene_matrix", charts.presence_matrix_figure, sub,
                                all_samples=list(m.all_samples) if m else None,
                                data=wide)

    # ==================================================================
    # SV 明细
    # ==================================================================
    def _sync_detail_samples(self, payload: dict[str, Any] | None) -> None:
        names: list[str] = []
        if payload:
            cls = payload.get("sample_class")
            if cls is not None and len(cls) and "sample" in cls.columns:
                names = [str(s) for s in cls["sample"]]
        if not names:
            names = [str(e.get("label") or "") for e in self.entries]
        names = [n for n in dict.fromkeys(names) if n]
        self.detail_sample.options = [ft.DropdownOption(key=n, text=n) for n in names]
        if names and not self.detail_sample.value:
            self.detail_sample.value = names[0]

    async def _on_detail_sample(self, _e: Any = None) -> None:
        await self._load_detail()
        self._update()

    async def _load_detail(self, _e: Any = None) -> None:
        sample = str(self.detail_sample.value or "")
        if not sample:
            self.detail_hint.value = "No sample available."
            return
        if not Path(self.db_path).is_file():
            self.detail_hint.value = "No index database; cannot browse details."
            return
        try:
            payload = await asyncio.to_thread(
                services.detail_rows, _Ctx(), db_path=self.db_path, sample=sample,
                classes=["SR"], limit=DETAIL_LIMIT)
        except Exception as exc:  # noqa: BLE001
            self.detail_hint.value = f"Failed to read details: {exc}"
            return
        rows = payload.get("rows")
        self._detail_cache = rows
        self._fill_table(self.detail_body, rows, limit=DETAIL_LIMIT)
        self.detail_hint.value = (
            f"{sample}: {int(payload.get('n_total', 0)):,} SR records "
            f"(showing {0 if rows is None else len(rows):,}).")

    # ==================================================================
    # 导出 (统一 FilePicker + src_bytes)
    # ==================================================================
    async def export_figure(self, key: str, fmt: str) -> None:
        info = self._figs.get(key) or {}
        fig = info.get("fig")
        if fig is None:
            self.status.value = "This figure has no data to export."
            self._update()
            return
        try:
            data = await asyncio.to_thread(_figure_bytes, fig, fmt)
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            self.status.value = f"Export failed: {exc}"
            self._update()
            return
        await self._save_bytes(f"{key}.{fmt}", data, fmt)

    async def export_figure_data(self, key: str) -> None:
        info = self._figs.get(key) or {}
        df = info.get("data")
        await self.export_table(df, f"{key}_data")

    async def export_table(self, df: pd.DataFrame | None, name: str) -> None:
        if df is None or len(df) == 0:
            self.status.value = "This table has no data to export."
            self._update()
            return
        data = await asyncio.to_thread(_csv_bytes, df)
        await self._save_bytes(f"{name}.csv", data, "csv")

    async def _export_shared_csv(self, _e: Any = None) -> None:
        """共享 SV CSV 导出当前筛选下的全量行 (不按表格 1000/500 行截断)。"""
        try:
            min_n = max(2, int(str(self.shared_min.value or "2")))
        except ValueError:
            min_n = 2
        types = self._selected_types()
        try:
            lo, hi = _len_range(self.len_min.value, self.len_max.value)
        except ValueError as exc:
            self.status.value = str(exc)
            self._update()
            return
        try:
            payload = await asyncio.to_thread(
                services.sharing, _Ctx(), db_path=self.db_path, min_samples=min_n,
                types=",".join(types) if types else None,
                len_min=lo, len_max=hi, limit=None)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Sharing table export failed: {exc}"
            self._update()
            return
        await self.export_table(_localize_df(payload.get("table")), "shared_sv")

    async def _export_detail_csv(self, _e: Any = None) -> None:
        """明细 CSV 导出该样本All SR 行, 不受表格 500 行显示上限影响。"""
        sample = str(self.detail_sample.value or "")
        if not sample:
            self.status.value = "No sample available to export."
            self._update()
            return
        try:
            payload = await asyncio.to_thread(
                services.detail_rows, _Ctx(), db_path=self.db_path, sample=sample,
                classes=["SR"], limit=None)
        except Exception as exc:  # noqa: BLE001
            self.status.value = f"Details export failed: {exc}"
            self._update()
            return
        await self.export_table(payload.get("rows"), f"sv_details_SR_{sample}")

    async def _save_bytes(self, filename: str, data: bytes, ext: str) -> None:
        if not data:
            self.notify("Export failed: content is empty", error=True)
            return
        kwargs: dict[str, Any] = {
            "dialog_title": f"Save {filename}",
            "file_name": filename,
            "file_type": ft.FilePickerFileType.CUSTOM,
            "allowed_extensions": [ext],
            "src_bytes": data,
        }
        if self.download_dir and Path(self.download_dir).is_dir():
            kwargs["initial_directory"] = self.download_dir
        try:
            path = await self._picker().save_file(**kwargs)
        except Exception as exc:  # noqa: BLE001
            # 文件选择器不可用时, 至少把导出文件落到Project directory, 避免按钮完全None响应。
            if self.download_dir and Path(self.download_dir).is_dir():
                target = Path(self.download_dir) / filename
                try:
                    target.write_bytes(data)
                    self.status.value = f"Saved to project directory: {target}"
                    self.notify(f"Exported: {target.name}")
                    self._update()
                    return
                except OSError:
                    pass
            self.notify(f"Export failed: {exc}", error=True)
            self.status.value = f"Export failed: {exc}"
            self._update()
            return
        if not path:
            return
        target = Path(path)
        try:
            if target.exists() and target.stat().st_size == 0:
                target.write_bytes(data)
            if not target.is_file():
                raise OSError(f"Exported file was not created: {target}")
            size = target.stat().st_size
            if size <= 0:
                raise OSError("Exported file is still 0 bytes")
        except Exception as exc:  # noqa: BLE001
            self.notify(f"Export failed: {exc}", error=True)
            self.status.value = f"Export failed: {exc}"
            self._update()
            return
        self.status.value = f"Exported {target.name} ({size:,} bytes)"
        self.notify(f"Exported {target.name}")
        self._update()

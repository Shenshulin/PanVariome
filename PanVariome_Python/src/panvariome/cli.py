"""PanVariome 命令行入口。

设计原则
--------
* CLI 只做参数解析与结果渲染，所有算法都在 `panvariome.core` / `sv` / `pangenome`；
* 命令按阶段逐个接入，**尚未实现的命令不出现在 `--help` 里**，避免「看起来能用」；
* 错误统一走 `PanVariomeError`，渲染成一行可读信息，不向用户抛 traceback。

已接入
------
Phase 1  `version`
Phase 2  `scan`（扫描 .out）、`db-info`（只读检查既有库）
Phase 3  `gff-info`（注释体检）、`build-db`（建索引库）
Phase 4  `query-gene`（基因窗口查询）、`matrix`（存在/缺失矩阵 + 0/1 导出）
待接入  `plot-*`（P5）、`doctor`（P5）
"""

from __future__ import annotations

import json
import platform
import sqlite3
import sys
import time
from pathlib import Path

import typer
from rich.console import Console
from rich.progress import BarColumn, Progress, TaskProgressColumn, TextColumn, TimeElapsedColumn
from rich.table import Table

from rich import box as rich_box

from panvariome import __version__
from panvariome.config import Settings, load_settings
from panvariome.core import doctor
from panvariome.core import database as sv_database
from panvariome.core import io as sv_io
from panvariome.core.database import db_summary
from panvariome.core.exceptions import PanVariomeError
from panvariome.core.models import ScanResult
from panvariome.core.project import Project, find_gff
from panvariome.logging import setup_logging
from panvariome.sv import gff as sv_gff
from panvariome.sv import index as sv_index
from panvariome.sv import matrix as sv_matrix
from panvariome.sv import parser as sv_parser
from panvariome.sv import filter as sv_filter
from panvariome.sv import query as sv_query

console = Console(legacy_windows=False)  # 走 VT 渲染：Git Bash/管道下 win32 控制台写入会抛 OSError

#: 全局开关（Typer 的 callback 与子命令之间没有共享状态，用模块级 dict 传递）
_state: dict[str, bool] = {"verbose": False, "quiet": False}

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="PanVariome —— 结构变异（SV）与泛基因组分析工具。",
)


# -----------------------------------------------------------------------------
# 公共工具
# -----------------------------------------------------------------------------

def _out(*args: object, **kwargs: object) -> None:
    """渲染输出的唯一入口。

    管道被提前关闭时（`panvariome scan ... | head`），Windows 上 rich 的
    `file.flush()` 抛的是 `OSError(EINVAL)` 而不是 `BrokenPipeError`，
    会打出一整屏 traceback。这里统一吞掉并按正常结束处理。
    """
    try:
        console.print(*args, **kwargs)
    except OSError:
        # 管道已关闭：先关掉 stdout，避免解释器退出时再 flush 一次又报
        # `Exception ignored in: <_io.TextIOWrapper ...>`。
        try:
            sys.stdout.close()
        except OSError:
            pass
        raise typer.Exit(code=0) from None


def _out_json(payload: object) -> None:
    """机器可读输出：直接写 stdout，避免 rich 折行破坏 JSON。"""
    text = json.dumps(payload, ensure_ascii=False, indent=2, default=str)
    try:
        sys.stdout.write(text + "\n")
        sys.stdout.flush()
    except OSError:
        raise typer.Exit(code=0) from None


def _fmt_int(value: object) -> str:
    try:
        return f"{int(value):,}"
    except (TypeError, ValueError):
        return str(value)


def _fmt_len(value: object) -> str:
    """长度按量级缩写（bp / kb / Mb / Gb），避免宽表在 80 列终端里被截断成 `10,377…`。"""
    try:
        x = float(value)
    except (TypeError, ValueError):
        return str(value)
    if x != x:  # NaN
        return "-"
    if abs(x) >= 1e9:
        return f"{x / 1e9:.2f} Gb"
    if abs(x) >= 1e6:
        return f"{x / 1e6:.2f} Mb"
    if abs(x) >= 1e3:
        return f"{x / 1e3:.1f} kb"
    return f"{x:g}"


def _read_frame(conn: sqlite3.Connection, sql: str):
    """一条 SQL -> DataFrame（绘图命令里大量「整表读出来」的小查询）。"""
    import pandas as pd

    return pd.read_sql_query(sql, conn)


def _fail(exc: Exception) -> None:
    """统一的错误渲染：一行红字 + 退出码 1（不打印 traceback）。"""
    _out(f"[red]错误[/red] {exc}")
    raise typer.Exit(code=1)


def _split_pair(raw: str) -> tuple[str, str]:
    """`REF=CAND` → 候选对；供基因树证据显式指定叶节点。"""
    text = str(raw or "").strip()
    if "=" not in text:
        raise PanVariomeError(f"候选对格式应为 REF=CAND：{text}")
    ref, cand = (x.strip() for x in text.split("=", 1))
    if not ref or not cand:
        raise PanVariomeError(f"候选对的 REF / CAND 都不能为空：{text}")
    return ref, cand


def _settings(verbose: bool, quiet: bool) -> Settings:
    st = load_settings()
    setup_logging(st.log_level, log_file=None, verbose=verbose, quiet=quiet)
    return st


@app.callback()
def _root(
    verbose: bool = typer.Option(False, "--verbose", "-v", help="输出调试日志。"),
    quiet: bool = typer.Option(False, "--quiet", "-q", help="只输出错误。"),
) -> None:
    """PanVariome —— 结构变异（SV）与泛基因组分析工具。

    显式声明 callback，否则 Typer 在只有单个命令时会把它提升为根命令，
    导致 `panvariome version` 变成「多余的参数」。
    """
    # 具体配置在各命令里做（version 不需要日志），这里只记录开关供后续使用
    _state["verbose"] = verbose
    _state["quiet"] = quiet


# -----------------------------------------------------------------------------
# version
# -----------------------------------------------------------------------------

@app.command()
def version() -> None:
    """打印版本与运行环境信息。"""
    _out(f"PanVariome [bold cyan]{__version__}[/bold cyan]")
    _out(f"Python      {platform.python_version()} ({sys.executable})")
    _out(f"SQLite      {sqlite3.sqlite_version}")
    _out(f"Platform    {platform.platform()}")


# -----------------------------------------------------------------------------
# scan
# -----------------------------------------------------------------------------

@app.command()
def scan(
    target: Path | None = typer.Argument(None, help=".out 文件或包含 .out 的目录；默认取配置里的数据目录。"),
    pattern: str = typer.Option(r"\.out$", "--pattern", "-p", help="目录扫描时的文件名正则。"),
    recursive: bool = typer.Option(False, "--recursive", "-r", help="递归扫描子目录。"),
    no_cache: bool = typer.Option(False, "--no-cache", help="绕过进程内缓存重新读取。"),
    top: int = typer.Option(20, "--top", help="单文件明细里最多列多少种类型。"),
) -> None:
    """扫描 SYRI .out，输出类型构成、长度分位与总数。

    SNP 默认不计入分析口径（只留条数），与建库、看板一致；需要旧口径时设
    `GB_DROP_SNP=0`。
    """
    st = _settings(_state["verbose"], _state["quiet"])
    path = Path(target) if target is not None else st.data_dir

    try:
        if path.is_dir():
            files = sv_parser.find_out_files(path, pattern, recursive)
            if not files:
                _out(f"[yellow]目录里没有匹配 {pattern} 的非空文件：[/yellow]{path}")
                return
            results = sv_parser.scan_files(files, use_cache=not no_cache)
            _render_batch(results)
        elif path.is_file():
            res = sv_parser.scan_file(path, use_cache=not no_cache)
            if not res.ok:
                _fail(PanVariomeError(res.message or "扫描失败"))
            _render_single(res, top)
        else:
            _fail(PanVariomeError(f"路径不存在：{path}"))
    except PanVariomeError as exc:
        _fail(exc)


def _render_single(res: object, top: int) -> None:
    """单个文件的完整视图：概况 + 类型/长度表。"""
    assert isinstance(res, ScanResult)
    _out(
        f"[bold]{res.sample}[/bold]  {res.file}  "
        f"{res.size_mb} MB  记录 {_fmt_int(res.n_raw)} → 分析 {_fmt_int(res.n_records)}"
        f"（SNP {_fmt_int(res.n_snp)} 已排除）"
    )

    by_type = res.by_type
    len_summary = res.len_summary

    # 注意：不能写 `len_summary or []` —— DataFrame 的真值判断会直接抛 ValueError
    if by_type is None or len(by_type) == 0:
        _out("[yellow]没有可统计的记录。[/yellow]")
        return

    n_of = dict(zip(by_type["Type"], by_type["N"]))
    cls_total: dict[str, int] = {}
    for cls, n in zip(by_type["Class"], by_type["N"]):
        cls_total[cls] = cls_total.get(cls, 0) + int(n)
    head = "  ".join(f"{k} {_fmt_int(cls_total[k])}" for k in ("SR", "AL", "ShV", "NOTAL") if k in cls_total)
    _out(f"大类：{head}")

    if len_summary is None or len(len_summary) == 0:
        _out("[yellow]没有带有效长度的记录（全部为 B 侧未比对区？）。[/yellow]")
        return

    table = Table(title="类型 / 长度", header_style="bold", title_justify="left")
    # 终端里只放「一眼要看的」四列分位：Min / Median / Max / 合计。
    # Q1/Q3 需要精确值时走导出（后续 P5 的 CSV），不在这里挤宽度。
    for col, just in (("Class", "left"), ("Type", "left"), ("N", "right"),
                      ("Min", "right"), ("Median", "right"),
                      ("Max", "right"), ("TotalBp", "right")):
        table.add_column(col, justify=just, no_wrap=True)  # type: ignore[arg-type]

    rows = len_summary.sort_values("N", ascending=False, kind="mergesort").head(top)
    for r in rows.itertuples(index=False):
        table.add_row(
            str(r.Class), str(r.Type), _fmt_int(r.N),
            _fmt_len(r.Min), _fmt_len(r.Median),
            _fmt_len(r.Max), _fmt_len(r.TotalBp),
        )
    _out(table)

    # 有记录但没有长度的类型（例如 NOTAL 的一部分）单独提示，避免「表里少了几行」的疑惑
    with_len = set(len_summary["Type"])
    missing = [(t, n) for t, n in n_of.items() if t not in with_len]
    if missing:
        detail = "、".join(f"{t} {_fmt_int(n)}" for t, n in missing)
        _out(f"[dim]无有效长度、未进入长度统计：{detail}[/dim]")


def _render_batch(results: list) -> None:
    """多文件摘要：每个样本一行 + 全样本总计。"""
    table = Table(title="扫描结果", header_style="bold", title_justify="left")
    for col in ("Sample", "File", "MB", "记录", "SR", "AL", "ShV", "NOTAL", "SNP"):
        table.add_column(col, justify="right" if col not in ("Sample", "File") else "left")

    for res in results:
        if not res.ok:
            table.add_row(res.sample, res.file, f"{res.size_mb}", "[red]失败[/red]",
                          "", "", "", "", "")
            continue
        counts = dict(zip(res.by_class["Class"], res.by_class["N"])) if res.by_class is not None else {}
        table.add_row(
            res.sample, res.file, f"{res.size_mb}", _fmt_int(res.n_records),
            _fmt_int(counts.get("SR", 0)), _fmt_int(counts.get("AL", 0)),
            _fmt_int(counts.get("ShV", 0)), _fmt_int(counts.get("NOTAL", 0)),
            _fmt_int(res.n_snp),
        )

    totals = sv_parser.grand_totals(results)
    _out(table)
    _out(
        f"合计 {totals['n_files']} 个文件（失败 {totals['n_failed']}）"
        f"｜分析记录 {_fmt_int(totals['n_records'])}"
        f"｜SR {_fmt_int(totals['SR'])} AL {_fmt_int(totals['AL'])}"
        f" ShV {_fmt_int(totals['ShV'])} NOTAL {_fmt_int(totals['NOTAL'])}"
        f"｜SNP {_fmt_int(totals['n_snp'])} 已排除"
    )


# -----------------------------------------------------------------------------
# db-info
# -----------------------------------------------------------------------------

@app.command("db-info")
def db_info(
    db_path: Path | None = typer.Argument(None, help="SQLite 库路径；默认取配置里的 db_path。"),
) -> None:
    """只读检查既有库：表/索引/行数/关键 meta，并列出结构不兼容项。"""
    st = _settings(_state["verbose"], _state["quiet"])
    path = Path(db_path) if db_path is not None else st.db_path

    try:
        info = db_summary(path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    meta = info["meta"]
    _out(f"[bold]{info['path']}[/bold]  {info['size_mb']} MB")
    _out(
        f"样本 {meta.get('n_samples', '?')}｜基因 {_fmt_int(meta.get('n_genes', '?'))}"
        f"｜SV {_fmt_int(meta.get('n_total_sv', '?'))}"
        f"｜共享 SV {_fmt_int(meta.get('n_shared_sv', '?'))}"
        f"｜建库 {meta.get('build_time', '?')}"
    )

    counts = info.get("counts") or {}
    if counts:
        table = Table(title="表行数", header_style="bold", title_justify="left")
        table.add_column("表")
        table.add_column("行数", justify="right")
        for name, n in counts.items():
            table.add_row(name, _fmt_int(n))
        _out(table)

    problems = info.get("problems") or []
    if problems:
        _out("[yellow]结构提示：[/yellow]")
        for p in problems:
            _out(f"  · {p}")
    else:
        n_tab = len(info.get("tables") or [])
        n_idx = len(info.get("indexes") or [])
        _out(f"[green]结构与 PanVariome 预期一致（{n_tab} 表 / {n_idx} 索引）。[/green]")


# -----------------------------------------------------------------------------
# gff-info
# -----------------------------------------------------------------------------

@app.command("gff-info")
def gff_info(
    gff_path: Path | None = typer.Argument(
        None, help="GFF/GTF 路径；默认取配置/数据目录里唯一的注释文件。"
    ),
    data_dir: Path | None = typer.Option(
        None, "--data-dir", help="在该目录里找注释（不给 --gff 时用）。"
    ),
) -> None:
    """检查参考注释：能不能解析、各层多少条、启动子能不能算出来。"""
    st = _settings(_state["verbose"], _state["quiet"])
    try:
        path = Path(gff_path) if gff_path is not None else (st.gff_path or find_gff(data_dir or st.data_dir))
    except ValueError as exc:
        _fail(PanVariomeError(str(exc)))
        return
    if path is None:
        _fail(PanVariomeError("没有指定注释，目录里也没找到唯一的 GFF/GTF"))
        return

    ann = sv_gff.read_gff(path, use_cache=False)
    if not ann.ok:
        _fail(PanVariomeError(f"解析失败：{ann.msg}"))
        return

    s = ann.summary()
    _out(
        f"[bold]{path.name}[/bold]  {path.stat().st_size / 1024 ** 2:.1f} MB  "
        f"特征行 {_fmt_int(s['n_rows'])}  chr {_fmt_int(s['n_chr'])}"
    )
    _out(
        f"基因 {_fmt_int(s['n_genes'])}｜CDS {_fmt_int(s['n_cds'])}"
        f"｜5'UTR {_fmt_int(s['n_utr5'])}｜3'UTR {_fmt_int(s['n_utr3'])}"
        + ("｜[yellow]只有泛化 UTR，已按链拆分[/yellow]" if ann.has_generic_utr else "")
    )

    prom = sv_gff.promoter_intervals(ann.genes)
    if prom is None:
        _out("[yellow]没有可用启动子：基因缺链方向（strand 不是 +/-）或全部起点为 1。[/yellow]")
    else:
        _out(f"启动子（默认 {sv_gff.PROMOTER_DEFAULT} bp）{_fmt_int(len(prom))} 段"
             f"｜因起点为 1 无法计算 {_fmt_int(s['n_genes'] - len(prom))} 个基因")

    if ann.counts is not None and len(ann.counts):
        table = Table(title="特征构成", header_style="bold", title_justify="left")
        table.add_column("type")
        table.add_column("N", justify="right")
        table.add_column("占比", justify="right")
        total = int(ann.counts["N"].sum())
        for r in ann.counts.head(15).itertuples(index=False):
            table.add_row(str(r.type), _fmt_int(r.N), f"{100 * r.N / total:.1f}%")
        _out(table)


# -----------------------------------------------------------------------------
# build-db
# -----------------------------------------------------------------------------

@app.command("build-db")
def build_db(
    data_dir: Path | None = typer.Argument(None, help=".out 所在目录；默认取配置里的数据目录。"),
    gff_path: Path | None = typer.Option(None, "--gff", help="参考注释；默认在数据目录里自动找。"),
    db_path: Path | None = typer.Option(None, "--db", help="输出库路径；默认取配置里的 db_path。"),
    edition: str = typer.Option("local", "--edition", help="local（含 AL，默认）或 online（无 AL）。"),
    keep_snp: bool = typer.Option(False, "--keep-snp", help="保留 SNP 行（默认丢弃，只留计数）。"),
    no_gff: bool = typer.Option(False, "--no-gff", help="不写注释表，只建 SV 部分。"),
    force: bool = typer.Option(False, "--force", help="目标库已存在时覆盖。"),
    chunk_rows: int = typer.Option(400_000, "--chunk-rows", help="每次读入的行数（内存下限）。"),
) -> None:
    """建索引库：逐样本写 `sv`/`sv_detail`/聚合表，最后算共享 SV。

    SNP 默认不入库（只留条数），与 R 版 `GB_DROP_SNP` 一致；`--keep-snp` 可回到旧口径。
    目标库存在时默认**拒绝覆盖**（R 版会静默删除重建）。
    """
    st = _settings(_state["verbose"], _state["quiet"])
    src = Path(data_dir) if data_dir is not None else st.data_dir
    if not src.is_dir():
        _fail(PanVariomeError(f"数据目录不存在：{src}"))
        return

    files = sv_parser.find_out_files(src)
    if not files:
        _fail(PanVariomeError(f"目录里没有非空的 .out：{src}"))
        return

    try:
        gff_file = Path(gff_path) if gff_path is not None else (st.gff_path or find_gff(src))
    except ValueError as exc:
        _fail(PanVariomeError(str(exc)))
        return

    ann = None
    if not no_gff:
        if gff_file is None:
            _out("[yellow]没找到注释文件，本次只建 SV 部分（基因查询不可用）。[/yellow]")
        else:
            ann = sv_gff.read_gff(gff_file, use_cache=False)
            if not ann.ok:
                _fail(PanVariomeError(f"注释解析失败：{ann.msg}"))
                return
            s = ann.summary()
            _out(f"注释 {gff_file.name}：基因 {_fmt_int(s['n_genes'])}"
                 f"｜CDS {_fmt_int(s['n_cds'])}"
                 f"｜UTR {_fmt_int(s['n_utr5'])}/{_fmt_int(s['n_utr3'])}")

    _out(f"样本 {len(files)} 个｜口径 SNP {'保留' if keep_snp else '排除'}｜edition {edition}")

    quiet = _state["quiet"]
    res: sv_index.IndexBuildResult
    if quiet:
        res = sv_index.build_index(
            files, Path(db_path) if db_path else st.db_path, gff=ann, gff_path=gff_file,
            drop_snp=not keep_snp, edition=edition, overwrite=force, chunk_rows=chunk_rows,
        )
    else:
        with Progress(
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            TimeElapsedColumn(),
            console=console,
            transient=False,
        ) as prog:
            task = prog.add_task("准备", total=len(files))

            def cb(frac: float, detail: str = "") -> None:
                prog.update(task, completed=frac * len(files), description=detail or "建库")

            res = sv_index.build_index(
                files, Path(db_path) if db_path else st.db_path, gff=ann, gff_path=gff_file,
                progress=cb, drop_snp=not keep_snp, edition=edition, overwrite=force,
                chunk_rows=chunk_rows,
            )

    if not res.ok:
        _fail(PanVariomeError(res.message or "建库失败"))
        return

    table = Table(title="建库完成", header_style="bold", title_justify="left")
    table.add_column("项")
    table.add_column("值", justify="right")
    for label, value in (
        ("样本", _fmt_int(res.n_samples)),
        ("SV 行数（不含 SNP）", _fmt_int(res.n_total)),
        ("SNP 排除", _fmt_int(res.n_snp)),
        ("基因", _fmt_int(res.n_genes)),
        ("明细行数", _fmt_int(res.n_detail)),
        ("共享 SV（≥2 样本）", _fmt_int(res.n_shared)),
        ("不同 SV", _fmt_int(res.n_distinct)),
        ("耗时", f"{res.elapsed:.1f} s"),
        ("库大小", f"{res.db_path.stat().st_size / 1024 ** 2:.1f} MB" if res.db_path else "-"),
    ):
        table.add_row(label, value)
    _out(table)
    _out(f"[green]已写入[/green] {res.db_path}")


# -----------------------------------------------------------------------------
# query-gene
# -----------------------------------------------------------------------------

def _split_ids(raw: str) -> list[str]:
    """基因 ID 串按逗号/空白拆开（去空、保序去重）。"""
    out: list[str] = []
    for part in raw.replace(",", " ").split():
        s = part.strip()
        if s and s not in out:
            out.append(s)
    return out


def _open_for_query(db_path: Path | None) -> tuple[object, Path]:
    """解析并打开查询用的库；库不存在时给出可读错误。"""
    st = _settings(_state["verbose"], _state["quiet"])
    path = Path(db_path) if db_path is not None else Path(st.db_path)
    if not path.exists():
        raise PanVariomeError(f"数据库不存在：{path}（先用 build-db 建库，或加 --db 指定）")
    return sv_database.open_db(path), path


@app.command("query-gene")
def query_gene_cmd(
    genes: str = typer.Argument(..., help="基因 ID，逗号或空格分隔。"),
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    flank: int = typer.Option(2000, "--flank", help="侧翼窗口（bp）。"),
    types: str | None = typer.Option(None, "--types", help="逗号分隔的 SV 类型；默认全部。"),
    len_min: float | None = typer.Option(None, "--len-min", help="最小长度（bp）。"),
    len_max: float | None = typer.Option(None, "--len-max", help="最大长度（bp）。"),
    top: int = typer.Option(10, "--top", help="每张表最多显示多少行。"),
    csv_path: Path | None = typer.Option(None, "--csv", help="把命中明细导出为 CSV。"),
) -> None:
    """基因窗口查询：命中明细、区域构成、各样本计数。"""
    ids = _split_ids(genes)
    if not ids:
        _fail(PanVariomeError("请至少给一个基因 ID。"))
        return
    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    t0 = time.time()
    with cm as conn:
        res = sv_query.query_genes(
            conn, ids, flank=flank, types=types, len_min=len_min, len_max=len_max
        )
        elapsed = time.time() - t0

    multi_gene = len(ids) > 1
    _out(f"[bold]{path}[/bold]")
    _out(f"flank ±{_fmt_int(flank)} bp · 基因 {len(ids)}（找到 {res.n_found}）"
         f" · 用时 {elapsed:.2f} s")
    if res.not_found:
        _out(f"[yellow]未找到[/yellow] {', '.join(res.not_found)}")
    if res.message:
        _out(f"[yellow]{res.message}[/yellow]")

    if res.genes is not None and len(res.genes):
        if not multi_gene:
            # 单个基因用一行摘要：表格 7 列在 80 列终端里会把基因 ID 和坐标都截掉
            g = next(res.genes.itertuples(index=False))
            strand = "" if g.strand is None or str(g.strand) == "None" else f" ({g.strand})"
            _out(
                f"[bold cyan]{g.gene}[/bold cyan]  {g.chr}:{_fmt_int(g.start)}–{_fmt_int(g.end)}"
                f"{strand}  长度 {_fmt_len(g.length)}  "
                f"CDS {_fmt_int(g.n_cds)} / 5'UTR {_fmt_int(g.n_utr5)} / 3'UTR {_fmt_int(g.n_utr3)}"
            )
        else:
            table = Table(title="基因", header_style="bold", title_justify="left")
            for col, just in (("基因", "left"), ("染色体", "left"), ("起点", "right"),
                              ("终点", "right"), ("长度", "right"), ("CDS", "right")):
                table.add_column(col, justify=just)  # type: ignore[arg-type]
            for r in res.genes.itertuples(index=False):
                table.add_row(
                    str(r.gene), str(r.chr), _fmt_int(r.start), _fmt_int(r.end),
                    _fmt_len(r.length), _fmt_int(r.n_cds),
                )
            _out(table)

    if res.region_summary is not None and len(res.region_summary):
        table = Table(title="区域构成", header_style="bold", title_justify="left")
        if multi_gene:
            table.add_column("基因")
        table.add_column("区域")
        table.add_column("条数", justify="right")
        table.add_column("占比", justify="right")
        # 多基因时占比按「该基因自己的命中数」算，否则一个基因的分母会混进另一个基因
        if multi_gene:
            per_gene = res.region_summary.groupby("Gene")["n"].sum().to_dict()
        else:
            per_gene = {"": int(res.region_summary["n"].sum())}
        shown = res.region_summary.head(top)
        for r in shown.itertuples(index=False):
            denom = per_gene.get(str(r.Gene), 0) if multi_gene else per_gene[""]
            pct = f"{100 * int(r.n) / denom:.1f}%" if denom else "-"
            row = [str(r.region), _fmt_int(r.n), pct]
            table.add_row(*( [str(r.Gene)] + row if multi_gene else row ))
        _out(table)

    if res.summary is not None and len(res.summary):
        table = Table(title="各样本计数（前 %d 行）" % top, header_style="bold", title_justify="left")
        if multi_gene:
            table.add_column("基因")
        table.add_column("样本")
        table.add_column("类型")
        table.add_column("条数", justify="right")
        for r in res.summary.head(top).itertuples(index=False):
            row = [str(r.sample), str(r.type), _fmt_int(r.n)]
            table.add_row(*( [str(r.Gene)] + row if multi_gene else row ))
        _out(table)

    if res.hits is not None and len(res.hits):
        table = Table(title="命中明细（前 %d 行）" % top, header_style="bold", title_justify="left")
        if multi_gene:
            table.add_column("基因", no_wrap=True)
        for col in ("样本", "类型", "长度", "区域", "起点", "终点", "N", "ID"):
            table.add_column(col, no_wrap=True)
        for r in res.hits.head(top).itertuples(index=False):
            row = [
                str(r.sample), str(r.type), _fmt_len(r.len), str(r.region),
                str(int(r.start)), str(int(r.end)), _fmt_int(r.n_samples), str(r.id),
            ]
            table.add_row(*( [str(r.Gene)] + row if multi_gene else row ))
        _out(table)
        _out(f"[dim]命中合计 {_fmt_int(len(res.hits))} 条；表里只显示前 {top} 行。[/dim]")

    if csv_path is not None and res.hits is not None and len(res.hits):
        detail = res.hits.rename(columns={
            "Gene": "Gene", "sample": "Sample", "type": "Type", "len": "Length",
            "region": "Region", "chr": "Chr", "start": "Start", "end": "End",
            "id": "ID", "n_samples": "N samples",
        })
        cols = [c for c in ("Gene", "Sample", "Type", "Length", "Region", "Chr",
                            "Start", "End", "ID", "N samples") if c in detail.columns]
        detail = detail.loc[:, cols].sort_values(
            ["Gene", "N samples", "Sample", "Start", "End"],
            ascending=[True, False, True, True, True], kind="mergesort",
        )
        written = sv_io.write_csv(detail, csv_path)
        _out(f"[green]已导出[/green] {written}（{_fmt_int(len(detail))} 行）")


# -----------------------------------------------------------------------------
# matrix
# -----------------------------------------------------------------------------

@app.command("matrix")
def matrix_cmd(
    genes: str = typer.Argument(..., help="基因 ID，逗号或空格分隔。"),
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    flank: int = typer.Option(2000, "--flank", help="侧翼窗口（bp）。"),
    types: str | None = typer.Option(None, "--types", help="逗号分隔的 SV 类型；默认全部。"),
    len_min: float | None = typer.Option(None, "--len-min", help="最小长度（bp）。"),
    len_max: float | None = typer.Option(None, "--len-max", help="最大长度（bp）。"),
    view: str = typer.Option("merged", "--view", help="merged = 全部 SV 合并；gene = 按基因。"),
    gene: str | None = typer.Option(None, "--gene", help="按基因视图选哪个基因（默认第一个）。"),
    pos_tol: int = typer.Option(100, "--pos-tol", help="合并的起点/终点容差（bp）。"),
    len_tol: int = typer.Option(100, "--len-tol", help="合并的长度容差（bp）。"),
    top: int = typer.Option(12, "--top", help="屏幕上最多显示多少行。"),
    grid: bool = typer.Option(False, "--grid", help="额外打印逐格 0/1 网格（样本多时会折行）。"),
    csv_path: Path | None = typer.Option(None, "--csv", help="导出完整 0/1 矩阵 CSV。"),
) -> None:
    """SV 存在/缺失矩阵（簇 × 样本，0/1）；导出的是完整矩阵，不按屏幕行数截断。"""
    ids = _split_ids(genes)
    if not ids:
        _fail(PanVariomeError("请至少给一个基因 ID。"))
        return
    mode = (view or "merged").strip().lower()
    if mode not in ("merged", "gene"):
        _fail(PanVariomeError("--view 只能是 merged 或 gene。"))
        return

    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        samples = sv_query.sample_names(conn)
        res = sv_query.query_genes(
            conn, ids, flank=flank, types=types, len_min=len_min, len_max=len_max
        )
        if res.hits is None or len(res.hits) == 0:
            _out(f"[yellow]{res.message or '窗口内没有命中任何 SV'}[/yellow]")
            return
        m = sv_matrix.build_presence_matrix(res.hits, pos_tol, len_tol, samples)
        if m is None:
            _out("[yellow]没有可合并的 SV。[/yellow]")
            return
        sel = sv_matrix.focus_gene(m, gene) if mode == "gene" else None
        wide = sv_matrix.matrix_wide(m, merged=(mode == "merged"), gene=sel)

    _out(f"[bold]{path}[/bold]  簇 {_fmt_int(m.n_sv)} × 样本 {len(m.all_samples)}"
         f"（容差 {pos_tol}/{len_tol} bp）")
    if mode == "gene":
        _out(f"按基因视图：{sel}（基因下拉共 {m.svs['Gene'].nunique()} 个选项）")
    else:
        _out("[dim]全部 SV 合并：按携带样本数降序；屏幕只显示前若干行，导出为完整矩阵。[/dim]")

    # 携带度分布：一眼看出「有多少条 SV 只在 1 个样本里出现」
    carr = m.carriers()
    hist = (
        carr.groupby("n_carrier").size().reset_index(name="n_sv")
        .sort_values("n_carrier", ascending=False)
    )
    table = Table(title="携带样本数分布", header_style="bold", title_justify="left")
    table.add_column("携带样本数", justify="right")
    table.add_column("SV 簇数", justify="right")
    for r in hist.itertuples(index=False):
        table.add_row(_fmt_int(r.n_carrier), _fmt_int(r.n_sv))
    _out(table)

    if wide is not None and len(wide):
        # 16 个样本列在 80 列终端里连表头都会被压成 0 宽度，所以屏幕默认给「行 + 携带样本」
        # 的紧凑视图；真要逐格看 0/1，加 --grid（列多时 rich 会自己折行，仍可读）。
        rows = m.carriers()
        carry = (
            m.mat.groupby(["Gene", "sv_ord"], sort=False)["sample"]
            .agg(lambda x: list(dict.fromkeys(str(v) for v in x)))
            .rename("carriers").reset_index()
        )
        rows = rows.merge(carry, on=["Gene", "sv_ord"], how="left")
        sort_cols = ["n_carrier", "Gene", "sv_ord"] if mode == "merged" else ["Gene", "sv_ord"]
        asc = [False, True, True] if mode == "merged" else [True, True]
        rows = rows.sort_values(sort_cols, ascending=asc, kind="mergesort")
        if sel is not None:
            rows = rows.loc[rows["Gene"].astype(str) == sel]
        show = rows.head(top)

        table = Table(title=f"SV 行（前 {len(show)} / 共 {len(rows)}；导出为完整 0/1 矩阵）",
                      header_style="bold", title_justify="left")
        table.add_column("Gene", no_wrap=True, min_width=16)
        table.add_column("SV", no_wrap=True, min_width=18)
        table.add_column("N", justify="right", min_width=2)
        table.add_column("携带样本")
        for r in show.itertuples(index=False):
            names = [] if r.carriers is None else sv_query.sort_sample_names(
                str(v) for v in r.carriers
            )
            shown = ", ".join(names[:4]) + (f" …+{len(names) - 4}" if len(names) > 4 else "")
            table.add_row(str(r.Gene), str(r.label), _fmt_int(r.n_carrier), shown)
        _out(table)

        if grid:
            head = wide.head(top)
            g = Table(title=f"0/1 矩阵（前 {len(head)} 行）", header_style="bold",
                      title_justify="left")
            g.add_column("Gene", no_wrap=True)
            g.add_column("SV", no_wrap=True)
            for sname in m.all_samples:
                g.add_column(str(sname), justify="right")
            for r in head.itertuples(index=False):
                g.add_row(str(r.Gene), str(getattr(r, "SV")),
                          *[_fmt_int(getattr(r, sname)) for sname in m.all_samples])
            _out(g)

    if csv_path is not None and wide is not None and len(wide):
        written = sv_io.write_csv(wide, csv_path)
        _out(f"[green]已导出[/green] {written}（{_fmt_int(len(wide))} 行 × "
             f"{len(wide.columns)} 列，0/1 整数）")


# -----------------------------------------------------------------------------
# plot（P5）
# -----------------------------------------------------------------------------

plot_app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="输出图（SVG/PNG/PDF）与图背后的数据表。图内文字统一英文，与 R 版一致。",
)
app.add_typer(plot_app, name="plot")

#: 图片格式 -> 后缀（`--format` 的取值）
FIG_FORMATS: dict[str, str] = {"svg": ".svg", "png": ".png", "pdf": ".pdf"}


def _check_format(fmt: str) -> str:
    """校验 `--format`；不合法时按 CLI 统一格式报错并以 1 退出。"""
    f = (fmt or "svg").strip().lower().lstrip(".")
    if f not in FIG_FORMATS:
        _fail(PanVariomeError(f"--format 只能是 {' / '.join(FIG_FORMATS)}。"))
        raise typer.Exit(code=1)
    return f


def _fig_target(out: Path, name: str, fmt: str) -> Path:
    """`--out` 是目录就拼文件名，是文件（带后缀）就用它。"""
    p = Path(out)
    if p.suffix.lower() in FIG_FORMATS.values():
        return p
    return p / f"{name}{FIG_FORMATS[fmt]}"


def _save(fig, path: Path, dpi: int) -> Path:
    """统一出口：失败时把 matplotlib 的异常翻成一句可读的话。"""
    from panvariome.visualization import export as viz_export

    try:
        return viz_export.save_figure(fig, path, dpi=dpi)
    except RuntimeError as exc:
        raise PanVariomeError(str(exc)) from exc


def _need_pyplot() -> None:
    from panvariome.visualization.layout import require_pyplot

    try:
        require_pyplot()
    except RuntimeError as exc:
        raise PanVariomeError(str(exc)) from exc


@plot_app.command("dashboard")
def plot_dashboard(
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    out: Path = typer.Option(Path("panvariome-plots"), "--out", help="输出目录（或单个 .svg/.png/.pdf 文件）。"),
    fmt: str = typer.Option("svg", "--format", help="svg / png / pdf。"),
    width: float = typer.Option(10.0, "--width", help="画布宽度（英寸）。"),
    height: float = typer.Option(6.0, "--height", help="画布高度（英寸）。"),
    dpi: int = typer.Option(300, "--dpi", help="位图 DPI（矢量格式忽略）。"),
) -> None:
    """看板五图：共享分布、大类构成、类型构成、染色体热图、长度分布。"""
    fmt = _check_format(fmt)
    _need_pyplot()
    from panvariome.visualization import genome as viz_genome

    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        sharing = _read_frame(conn, "SELECT n_samples, n_distinct FROM sharing_hist")
        cls = _read_frame(conn, "SELECT * FROM agg_sample")
        type_chr = _read_frame(
            conn,
            "SELECT sample, type, chr, SUM(n) AS n FROM agg_sample_type_chr "
            "GROUP BY sample, type, chr",
        )
        slen = _read_frame(conn, "SELECT * FROM agg_sample_len")

    jobs = [
        ("sharing", "共享分布", lambda: viz_genome.plot_sharing(sharing, width=width, height=height)),
        ("sample-class", "大类构成", lambda: viz_genome.plot_sample_class(cls, width=width, height=height)),
        ("sample-type", "类型构成", lambda: viz_genome.plot_sample_type(type_chr, width=width, height=height)),
        ("chr-heatmap", "染色体热图", lambda: viz_genome.plot_chr_heatmap(type_chr, width=width, height=height)),
        ("length-box", "长度分布", lambda: viz_genome.plot_length_box(slen, width=width, height=height)),
    ]
    table = Table(title=f"看板图 · {path.name}", header_style="bold", title_justify="left")
    table.add_column("图形")
    table.add_column("文件")
    n_ok = 0
    for key, label, fn in jobs:
        target = _fig_target(out, key, fmt)
        try:
            written = _save(fn(), target, dpi)
        except PanVariomeError as exc:
            _fail(exc)
            return
        table.add_row(label, str(written))
        n_ok += 1
    _out(table)
    _out(f"[green]已写出 {n_ok} 张图[/green]（{fmt.upper()}）")


@plot_app.command("gene")
def plot_gene(
    genes: str = typer.Argument(..., help="基因 ID，逗号或空格分隔。"),
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    out: Path = typer.Option(Path("panvariome-plots"), "--out", help="输出目录（或单个 .svg/.png/.pdf 文件）。"),
    what: str = typer.Option("all", "--what", help="all / counts / region / matrix。"),
    flank: int = typer.Option(2000, "--flank", help="侧翼窗口（bp）。"),
    types: str | None = typer.Option(None, "--types", help="逗号分隔的 SV 类型；默认全部。"),
    len_min: float | None = typer.Option(None, "--len-min", help="最小长度（bp）。"),
    len_max: float | None = typer.Option(None, "--len-max", help="最大长度（bp）。"),
    pos_tol: int = typer.Option(100, "--pos-tol", help="矩阵合并的起点/终点容差（bp）。"),
    len_tol: int = typer.Option(100, "--len-tol", help="矩阵合并的长度容差（bp）。"),
    fmt: str = typer.Option("svg", "--format", help="svg / png / pdf。"),
    width: float = typer.Option(10.0, "--width", help="画布宽度（英寸）。"),
    dpi: int = typer.Option(300, "--dpi", help="位图 DPI。"),
    csv_path: Path | None = typer.Option(None, "--csv", help="把矩阵的 0/1 长表导出为 CSV。"),
) -> None:
    """基因窗口三图：每样本计数、区域分布、存在/缺失矩阵。"""
    fmt = _check_format(fmt)
    mode = (what or "all").strip().lower()
    if mode not in ("all", "counts", "region", "matrix"):
        _fail(PanVariomeError("--what 只能是 all / counts / region / matrix。"))
        return
    ids = _split_ids(genes)
    if not ids:
        _fail(PanVariomeError("请至少给一个基因 ID。"))
        return
    _need_pyplot()
    from panvariome.visualization import genome as viz_genome
    from panvariome.visualization import heatmap as viz_heatmap

    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        samples = sv_query.sample_names(conn)
        res = sv_query.query_genes(
            conn, ids, flank=flank, types=types, len_min=len_min, len_max=len_max
        )
        if res.hits is None or len(res.hits) == 0:
            if res.not_found:
                _out(f"[yellow]未找到[/yellow] {', '.join(res.not_found)}")
            _out(f"[yellow]{res.message or '窗口内没有命中任何 SV'}[/yellow]")
            return
        m = sv_matrix.build_presence_matrix(res.hits, pos_tol, len_tol, samples)

    if res.not_found:
        _out(f"[yellow]未找到[/yellow] {', '.join(res.not_found)}")
    _out(f"[bold]{path}[/bold]  基因 {len(ids)}（找到 {res.n_found}）"
         f" · 命中 {_fmt_int(len(res.hits))} 条 · flank ±{_fmt_int(flank)} bp")

    table = Table(title="基因窗口图", header_style="bold", title_justify="left")
    table.add_column("图形")
    table.add_column("文件")
    written_any = 0
    if mode in ("all", "counts"):
        fig = viz_genome.plot_gene_counts(res.summary, width=width, lane_height=3.0)
        table.add_row("每样本计数", str(_save(fig, _fig_target(out, "gene-counts", fmt), dpi)))
        written_any += 1
    if mode in ("all", "region"):
        fig = viz_genome.plot_region(res.region_summary, width=width, lane_height=3.0)
        table.add_row("区域分布", str(_save(fig, _fig_target(out, "gene-region", fmt), dpi)))
        written_any += 1
    if mode in ("all", "matrix"):
        if m is None:
            _out("[yellow]没有可合并的 SV，跳过矩阵图。[/yellow]")
        else:
            fig = viz_heatmap.plot_presence_matrix(m, all_samples=samples, width=9.0)
            table.add_row("存在/缺失矩阵",
                          str(_save(fig, _fig_target(out, "gene-matrix", fmt), dpi)))
            written_any += 1
            if csv_path is not None:
                info = viz_heatmap.matrix_grid(m, all_samples=samples)
                grid = info["grid"] if info else None
                if grid is not None:
                    cols = [c for c in ("Gene", "label", "sample", "present") if c in grid.columns]
                    written = sv_io.write_csv(grid.loc[:, cols], csv_path)
                    _out(f"[green]已导出[/green] {written}（{_fmt_int(len(grid))} 行）")
    if written_any:
        _out(table)


@plot_app.command("insdel")
def plot_insdel_cmd(
    gene: str = typer.Argument(..., help="基因 ID。"),
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    out: Path = typer.Option(Path("panvariome-plots"), "--out", help="输出目录（或单个 .svg/.png/.pdf 文件）。"),
    flank: int = typer.Option(2000, "--flank", help="侧翼窗口（bp）。"),
    len_min: float = typer.Option(0, "--len-min", help="只画 ≥ 该长度的 INS/DEL（0 = 全含）。"),
    order_by: str = typer.Option("n", "--order-by", help="泳道排序：n = 事件数降序；name = 样本名。"),
    only_event: bool = typer.Option(False, "--only-event", help="只保留窗口内有事件的样本泳道。"),
    fmt: str = typer.Option("svg", "--format", help="svg / png / pdf。"),
    width: float = typer.Option(10.0, "--width", help="画布宽度（英寸）。"),
    dpi: int = typer.Option(300, "--dpi", help="位图 DPI。"),
    csv_path: Path | None = typer.Option(None, "--csv", help="把每个事件的真实坐标与宽度导出为 CSV。"),
) -> None:
    """INS/DEL 真实比例轨道：条有多宽就是多少 bp，长度直接标在图上。"""
    fmt = _check_format(fmt)
    _need_pyplot()
    from panvariome.visualization import genome as viz_genome

    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        info = sv_query.gene_info(conn, gene)
        if info is None:
            _out(f"[yellow]库里没有基因 {gene}。[/yellow]")
            return
        samples = sv_query.sample_names(conn)
        data = sv_query.gene_insdel(conn, [info], flank=flank, len_min=len_min,
                                    all_samples=samples)
    if data is None:
        _out("[yellow]窗口内没有 INS/DEL 事件。[/yellow]")
        return

    geo = viz_genome.insdel_geometry(data, order_by=order_by, only_event=only_event,
                                     len_min=len_min, ref_name="ZS11")
    n_ev = 0 if geo is None else len(geo["events"])  # type: ignore[arg-type]
    n_lane = viz_genome.insdel_lanes(data, only_event=only_event)
    _out(f"[bold]{info.gene}[/bold]  {info.chr}:{_fmt_int(info.start)}–{_fmt_int(info.end)}"
         f"  · 泳道 {n_lane} · 事件 {_fmt_int(n_ev)}"
         f"（{_fmt_int(len_min) if len_min > 0 else '全含'}）")

    fig = viz_genome.plot_insdel_track(data, order_by=order_by, only_event=only_event,
                                       len_min=len_min, width=width)
    written = _save(fig, _fig_target(out, f"insdel-{info.gene}", fmt), dpi)
    _out(f"[green]已写出[/green] {written}")

    if csv_path is not None and geo is not None:
        ev = geo["events"]
        cols = [c for c in ("Gene", "sample", "type", "start", "end", "len", "region",
                            "x1", "x2", "w_px", "lab", "show_lab", "tip") if c in ev.columns]
        if cols:
            out_csv = sv_io.write_csv(ev.loc[:, cols], csv_path)
            _out(f"[green]已导出[/green] {out_csv}（{_fmt_int(len(ev))} 行）")


@plot_app.command("density")
def plot_density_cmd(
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    out: Path = typer.Option(Path("panvariome-plots"), "--out", help="输出目录（或单个 .svg/.png/.pdf 文件）。"),
    types: str | None = typer.Option(None, "--types", help="逗号分隔的 SV 类型；默认 DUP,INS,DEL,INV,TRANS。"),
    samples: str | None = typer.Option(None, "--samples", help="只画这些样本（逗号分隔）；默认全部。"),
    len_min: float = typer.Option(1, "--len-min", help="长度下限（bp）。"),
    len_max: float = typer.Option(float("inf"), "--len-max", help="长度上限（bp）。"),
    max_per_type: int = typer.Option(200000, "--max-per-type",
                                     help="每个 样本×类型 最多取多少条长度（0 = 全取）。"),
    facet: bool = typer.Option(False, "--facet", help="按样本分面。"),
    fmt: str = typer.Option("svg", "--format", help="svg / png / pdf。"),
    width: float = typer.Option(10.0, "--width", help="画布宽度（英寸）。"),
    dpi: int = typer.Option(300, "--dpi", help="位图 DPI。"),
    csv_path: Path | None = typer.Option(None, "--csv", help="把密度曲线导出为 CSV（与图上同一份数据）。"),
) -> None:
    """长度核密度曲线（log10 长度域上估计，各曲线下面积为 1）。"""
    fmt = _check_format(fmt)
    _need_pyplot()
    from panvariome.visualization import stats as viz_stats

    want = [t for t in (types.split(",") if types else list(sv_filter.DEFAULT_TYPES))]
    want = [t.strip() for t in want if t.strip()]
    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        all_samples = sv_query.sample_names(conn)
        pick = ([s.strip() for s in samples.split(",")] if samples else all_samples)
        pick = [s for s in pick if s in set(all_samples)]
        if not pick:
            _out("[yellow]没有匹配的样本。[/yellow]")
            return
        len_by_file: dict[str, dict[str, list[float]]] = {}
        for s in pick:
            per: dict[str, list[float]] = {}
            for t in want:
                sql = ("SELECT len FROM sv WHERE sample = ? AND type = ? AND len >= ? AND len <= ?"
                       + (" LIMIT ?" if max_per_type > 0 else ""))
                params: list[object] = [s, t, len_min, len_max]
                if max_per_type > 0:
                    params.append(int(max_per_type))
                rows = conn.execute(sql, params).fetchall()
                per[t] = [float(r[0]) for r in rows]
            len_by_file[s] = per

    res = viz_stats.length_density_data(len_by_file, want, lo=len_min, hi=len_max)
    if res["data"] is None:
        _out(f"[yellow]{res['msg']}[/yellow]")
        return
    fig = viz_stats.plot_density(res, facet=facet, width=width)
    written = _save(fig, _fig_target(out, "length-density", fmt), dpi)
    n_rows = len(res["data"])  # type: ignore[arg-type]
    _out(f"[green]已写出[/green] {written}（{len(want)} 类 × {len(pick)} 样本，"
         f"{_fmt_int(n_rows)} 个曲线点）")
    if res["skipped"]:
        _out(f"[dim]跳过 {len(res['skipped'])} 组（样本量不足或长度恒定）："
             f"{', '.join(list(res['skipped'])[:6])}…[/dim]")
    if csv_path is not None:
        written_csv = sv_io.write_csv(res["data"], csv_path)  # type: ignore[arg-type]
        _out(f"[green]已导出[/green] {written_csv}")


@plot_app.command("structure")
def plot_structure_cmd(
    gene: str = typer.Argument(..., help="基因 ID（Zs11 注释里的名字）。"),
    db_path: Path | None = typer.Option(None, "--db", help="SQLite 库路径；默认取配置里的 db_path。"),
    flank: int = typer.Option(2000, "--flank", help="侧翼窗口（bp），只影响画布留白。"),
    samples: str | None = typer.Option(
        None, "--samples", help="只画这些材料（逗号分隔）；默认自动挑差异最大的 3 个。"),
    ref_name: str = typer.Option("ZS11", "--ref-name", help="参考行显示名。"),
    diff_min: float = typer.Option(50, "--diff-min", help="外显子长度差达到多少 bp 才标注。"),
    max_rows: int = typer.Option(16, "--max-rows", help="最多显示几行（含参考行）。"),
    empty_msg: str = typer.Option("No gene structure to draw", "--empty-msg",
                                  help="无内容时的占位文字。"),
    fmt: str = typer.Option("svg", "--format", help="svg / png / pdf。"),
    out: Path = typer.Option(Path("panvariome-plots"), "--out",
                             help="输出目录（或单个 .svg/.png/.pdf 文件）。"),
    width: float = typer.Option(10.0, "--width", help="画布宽度（英寸）。"),
    dpi: int = typer.Option(300, "--dpi", help="位图 DPI。"),
    csv_dir: Path | None = typer.Option(None, "--csv-dir",
                                       help="把投影片段与每材料统计导出到这个目录。"),
) -> None:
    """基因结构跨材料对比：参考外显子经各材料比对块仿射投影成梯形图。

    投影是「块内线性」的近似，一个块里套着小 indel 时外显子边界会有几十 bp 偏差；
    `NOTAL` 区间没有 query 侧坐标，只能表达为「该段不共线」。图注里写明了这一点。
    """
    fmt = _check_format(fmt)
    _need_pyplot()
    import dataclasses

    from panvariome.visualization import genome as viz_genome

    try:
        cm, path = _open_for_query(db_path)
    except PanVariomeError as exc:
        _fail(exc)
        return

    with cm as conn:
        info = sv_query.gene_info(conn, gene)
        if info is None:
            _fail(PanVariomeError(f"未找到基因 {gene}（检查拼写，或用 query-gene --like 搜索）。"))
            return
        st = sv_query.gene_structure(conn, info, flank=flank)
        if st is None:
            _fail(PanVariomeError(f"基因 {gene} 无法生成结构数据。"))
            return
        data = dataclasses.asdict(st)
        pick = [s.strip() for s in samples.split(",") if s.strip()] if samples else None
        geo = viz_genome.structure_geometry(
            data, samples=pick, diff_min=diff_min, max_rows=max_rows, ref_name=ref_name)

    if geo is None:
        _out(f"[yellow]{empty_msg}[/yellow]")
        return

    if st.exons is None:
        _out(f"[yellow]{gene} 没有 CDS / UTR 注释，画不出结构。[黄色]（{info.chr}:"
             f"{info.start}\u2013{info.end}）[/yellow]")
        return

    n_row = int(geo["n_row"])  # type: ignore[arg-type]
    sel = list(geo["sel"])  # type: ignore[arg-type]
    if n_row == 1:
        _out(f"[yellow]{gene} 窗口内没有任何比对块，只画参考行。"
             f"（侧翼 {flank} bp 可以再放宽）[/yellow]")

    fig = viz_genome.plot_gene_structure(
        data, samples=pick, diff_min=diff_min, empty_msg=empty_msg,
        max_rows=max_rows, ref_name=ref_name, width=width)
    fig.set_size_inches(width, max(3.4, (n_row * viz_genome.GB_STRUCT_ROW_PX + 190) / 100.0))
    written = _save(fig, _fig_target(out, f"structure-{gene}", fmt), dpi)

    n_mark = 0 if geo["mark"] is None else len(geo["mark"])  # type: ignore[arg-type]
    n_rev = 0 if geo["rail"] is None else len(geo["rail"])  # type: ignore[arg-type]
    _out(f"[green]已写出[/green] {written}")
    _out(f"  {gene}  {info.chr}:{_fmt_int(info.start)}\u2013{_fmt_int(info.end)}  "
         f"{_fmt_int(info.end - info.start + 1)} bp  ·  "
         f"{len(st.exons)} 个外显子  ·  {n_row} 行")
    _out(f"  对比材料：{', '.join(sel) if sel else '（无）'}"
         f"{f'  ·  {n_mark} 个缺失/易位标记' if n_mark else ''}"
         f"{f'  ·  {n_rev} 条倒位带' if n_rev else ''}")

    if csv_dir is not None:
        made: list[Path] = []
        if st.pieces is not None and len(st.pieces):
            made.append(sv_io.write_csv(st.pieces, csv_dir / f"{gene}-exon-pieces.csv"))
        if st.absent is not None and len(st.absent):
            made.append(sv_io.write_csv(st.absent, csv_dir / f"{gene}-exon-absent.csv"))
        if st.stats is not None and len(st.stats):
            made.append(sv_io.write_csv(st.stats, csv_dir / f"{gene}-materials.csv"))
        for m in made:
            _out(f"[green]已导出[/green] {m}")


# -----------------------------------------------------------------------------
# doctor
# -----------------------------------------------------------------------------
@app.command("doctor")
def doctor_cmd(
    db_path: Path | None = typer.Option(None, "--db", help="要体检的库；默认取配置里的 db_path。"),
    gff_path: Path | None = typer.Option(None, "--gff", help="要体检的注释文件；默认取配置里的 gff_path。"),
) -> None:
    """环境自检：依赖、库结构、注释、外部工具、字体、输出目录。"""
    # 检查逻辑在 core.doctor 里（GUI 首页复用同一套），这里只负责渲染
    checks = doctor.run_checks(db_path=db_path, gff_path=gff_path)

    table = Table(title="PanVariome 环境自检", header_style="bold", title_justify="left")
    table.add_column("检查项")
    table.add_column("状态")
    table.add_column("说明")
    style = {doctor.OK: "green", doctor.WARN: "yellow", doctor.FAIL: "red"}
    for c in checks:
        table.add_row(c.name, f"[{style[c.status]}]{c.status}[/{style[c.status]}]", c.detail)
    _out(table)

    n_ok, n_warn, n_fail = doctor.summarize(checks)
    n_tools = sum(1 for c in checks if c.group == "外部工具" and c.status == doctor.OK)
    n_tool_all = sum(1 for c in checks if c.group == "外部工具")
    tail = f"（外部工具 {n_tools}/{n_tool_all} 个可用）"
    if n_fail:
        _out(f"[red]{n_fail} 项不通过[/red]，{n_warn} 项提醒{tail}")
        raise typer.Exit(code=1)
    _out(f"[green]全部通过[/green]，{n_warn} 项提醒{tail}")


# -----------------------------------------------------------------------------
# homology（Module B · 同源基因鉴定）
# -----------------------------------------------------------------------------

homology_app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="同源基因鉴定（Module B）：蛋白数据清洗、通路同源、基因家族鉴定。",
)
app.add_typer(homology_app, name="homology")


@homology_app.command("clean")
def homology_clean_cmd(
    pep: Path = typer.Option(..., "--pep", exists=True, dir_okay=False,
                             help="蛋白序列 FASTA（.fa/.faa/.pep，支持 .gz）。"),
    gff: Path = typer.Option(..., "--gff", exists=True, dir_okay=False,
                             help="与上面对应的 GFF3/GTF 注释。"),
    output: Path = typer.Option(Path("clean"), "--output", "-o",
                                help="输出目录（不存在会自动创建）。"),
    species: str | None = typer.Option(None, "--species",
                                       help="物种名；默认从 PEP 文件名推断。"),
    keep_internal_stop: bool = typer.Option(
        False, "--keep-internal-stop",
        help="保留含内部终止符的序列（默认剔除并记为异常，报告中始终标记）。"),
    fasta_width: int = typer.Option(60, "--fasta-width",
                                    help="输出 FASTA 折行宽度；<=0 表示不折行。"),
    annotation_manifest: Path | None = typer.Option(
        None, "--annotation-manifest", exists=True, dir_okay=False,
        help="可选：多基因组清单（TSV/JSON）；传入时并行输出统一注释模型与扩展 ID 映射表。"),
    genome_id: str | None = typer.Option(
        None, "--genome-id",
        help="清单含多个基因组时，指定本次清洗对应的 Genome_ID。"),
) -> None:
    """数据清洗：每个基因只保留最长蛋白转录本，输出标准化蛋白组与对账表。"""
    from panvariome.homology.workflow import CleanConfig, run_clean

    cfg = CleanConfig(pep=pep, gff=gff, out_dir=output, species=species,
                      keep_internal=keep_internal_stop, fasta_width=fasta_width,
                      annotation_manifest=annotation_manifest,
                      annotation_genome_id=genome_id)
    try:
        res = run_clean(cfg)
    except (OSError, ValueError) as exc:
        _fail(PanVariomeError(str(exc)))
        return

    rep = res.report or {}
    ann = rep.get("annotation") or {}
    pro = rep.get("proteins") or {}
    mat = rep.get("matching") or {}
    sel = rep.get("selection") or {}

    if not res.ok:
        _fail(PanVariomeError(str(res.error)))

    table = Table(title="数据清洗（Stage 1）", box=rich_box.SIMPLE, title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("物种", str(rep.get("species", "")))
    table.add_row("注释", f"{_fmt_int(ann.get('n_genes', 0))} 基因 / "
                          f"{_fmt_int(ann.get('n_transcripts', 0))} 转录本")
    table.add_row("蛋白", f"{_fmt_int(pro.get('n_records', 0))} 条 / "
                          f"{_fmt_int(pro.get('total_residues', 0))} aa")
    table.add_row("ID 匹配", f"{mat.get('mode', '')}（命中 {_fmt_int(mat.get('n_matched', 0))}）")
    table.add_row("选出", f"{_fmt_int(sel.get('n_selected', 0))} 条（每基因 1 条）")
    table.add_row("落选转录本", _fmt_int(sel.get("n_removed", 0)))
    if sel.get("n_tie_broken"):
        table.add_row("长度并列", f"{_fmt_int(sel.get('n_tie_broken'))} 个基因"
                                  f"（{sel.get('tie_break', '')}）")
    table.add_row("未映射蛋白", _fmt_int(sel.get("n_unmapped", 0)))
    table.add_row("异常序列", _fmt_int(sel.get("n_abnormal", 0)))
    _out(table)

    issues = rep.get("issues") or {}
    if issues.get("by_code"):
        _out("[yellow]需要人工确认[/yellow] " +
             "、".join(f"{k}×{v}" for k, v in list(issues["by_code"].items())[:6]))

    files = res.files
    _out(f"[green]已输出[/green] {res.out_dir}")
    for key in ("proteins", "mapping", "removed", "unmapped", "abnormal"):
        if key in files:
            _out(f"  {files[key].name}")
    for key in ("annotation_json", "extended_mapping"):
        if key in files:
            _out(f"  {files[key].name}")
    if "report_html" in files:
        _out(f"  报告：{files['report_html']}")

    if int(sel.get("n_unmapped", 0) or 0) > 0:
        _out(f"[yellow]提示[/yellow] 有 {sel.get('n_unmapped')} 条蛋白未映射，"
             "见 unmapped_proteins.tsv；下游分析不会包含它们。")


def _split_named(item: str) -> tuple[str, str]:
    """解析 `名称=路径` 形式的参数；没有 `=` 就用文件名 stem 当名称。

    用 `split("=", 1)` 而不是最后一个 `=`：Windows 路径里几乎不会有 `=`，
    但万一有，只切第一个能保证右侧完整。
    """
    if "=" in item:
        left, right = item.split("=", 1)
        if left and right:
            return left, right
    p = Path(item)
    return p.stem, item


@homology_app.command("family-sequence")
def homology_family_sequence_cmd(
    reference: Path = typer.Option(..., "--reference", "--ref", exists=True,
                                   dir_okay=False,
                                   help="参考家族蛋白 FASTA（拟南芥该家族成员）。"),
    reference_proteome: Path = typer.Option(
        ..., "--reference-proteome", exists=True, dir_okay=False,
        help="参考物种完整蛋白组 FASTA；第二轮反向 DIAMOND 搜索的唯一数据库。"),
    target: list[str] = typer.Option(
        ..., "--target", "-T",
        help="目标物种蛋白组；可重复。用 `名称=路径` 指定名称，否则取文件名。"),
    output: Path = typer.Option(Path("family_sequence"), "--output", "-o",
                                help="输出目录（不存在会自动创建）。"),
    mapping: list[str] = typer.Option(
        [], "--mapping", "-m",
        help="Gene/Transcript 映射表（clean 产物）；可重复，用 `名称=路径` 对应物种。"),
    family_name: str = typer.Option("family", "--family-name",
                                    help="家族名（写进汇总与报告）。"),
    evalue: float = typer.Option(
        1e-10, "--evalue", help="DIAMOND 显著性阈值（默认 1e-10）。"),
    max_target_seqs: int = typer.Option(
        10, "--max-target-seqs",
        help="保留的结果条目数：四个条件满足后每个参考序列保留 Bit_Score 前 N 条，"
             "不足 N 条全部保留（默认 10）。"),
    min_identity: float = typer.Option(
        50.0, "--min-identity",
        help="Identity (%) 阈值，0 表示关闭（默认 50）。"),
    min_qcov: float = typer.Option(
        50.0, "--min-qcov",
        help="Query Coverage (%) 阈值，0 表示关闭（默认 50）。"),
    min_scov: float = typer.Option(
        50.0, "--min-scov",
        help="Subject Coverage (%) 阈值，0 表示关闭（默认 50）。"),
    threads: int = typer.Option(2, "--threads", "-t", help="DIAMOND 线程数。"),
    timeout: float = typer.Option(3600.0, "--timeout",
                                  help="单次 DIAMOND 调用的超时秒数。"),
) -> None:
    """基于序列的基因家族鉴定（B1）：正向家族搜索 + 全蛋白组反向搜索 + Strict RBH 分类。"""
    from panvariome.core.exceptions import ExternalToolError
    from panvariome.homology.family import (
        FamilySearchConfig, FamilySearchParams, TargetProteome, run_sequence_search,
    )

    maps: dict[str, Path] = {}
    for item in mapping:
        name, path = _split_named(item)
        maps[name] = Path(path)

    targets: list[TargetProteome] = []
    used: set[str] = set()
    for item in target:
        name, path = _split_named(item)
        if name in used:
            _fail(PanVariomeError(
                f"目标物种名重复：{name}。多物种请用 `--target 名称=路径` 区分。"))
            return
        used.add(name)
        targets.append(TargetProteome(name, Path(path), maps.get(name)))

    unknown = set(maps) - used
    if unknown:
        _fail(PanVariomeError(
            f"--mapping 指定的物种名在 --target 里不存在：{'、'.join(sorted(unknown))}。"
            f"可用名称：{'、'.join(sorted(used))}"))
        return

    cfg = FamilySearchConfig(
        reference=reference, targets=targets, out_dir=output,
        reference_proteome=reference_proteome,
        params=FamilySearchParams(
            evalue=evalue, max_target_seqs=max_target_seqs,
            min_identity=min_identity, min_qcov=min_qcov, min_scov=min_scov,
            threads=threads, timeout=timeout, family_name=family_name,
        ),
    )
    try:
        res = run_sequence_search(cfg)
    except ExternalToolError as exc:
        _out(f"[red]外部工具失败[/red] {exc.detail()}")
        raise typer.Exit(code=1) from None
    except PanVariomeError as exc:
        _fail(exc)
        return

    rep = res.report or {}
    tot = rep.get("totals") or {}
    tools = rep.get("tools") or {}

    table = Table(title=f"基因家族鉴定 · {family_name}",
                  box=rich_box.SIMPLE, title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("参考蛋白", _fmt_int(tot.get("n_reference", 0)))
    table.add_row("目标物种", _fmt_int(tot.get("n_species", 0)))
    table.add_row("原始命中", _fmt_int(tot.get("n_raw_hits", 0)))
    table.add_row("阈值筛掉", _fmt_int(tot.get("n_filtered_by_threshold", 0)))
    table.add_row("[green]家族成员关系[/green]", _fmt_int(tot.get("n_members", 0)))
    table.add_row("唯一成员蛋白", _fmt_int(tot.get("n_unique_proteins", 0)))
    table.add_row("耗时", f"{rep.get('elapsed_seconds', 0):.1f} s")
    _out(table)

    for row in (rep.get("summary") or []):
        _out(f"  {row.get('Species')}：{row.get('N_Unique_Proteins')} 个成员"
             f"（{row.get('N_Members')} 条关系，"
             f"命中参考 {row.get('N_Reference_Hit')}/{row.get('N_Reference_Total')}）")

    for w in (rep.get("warnings") or []):
        _out(f"[yellow]提示[/yellow] {w}")

    _out(f"[green]已输出[/green] {output}")
    for key in ("members", "summary", "fasta", "report_html"):
        if key in res.files:
            _out(f"  {res.files[key].name}")
    if tools.get("diamond"):
        _out(f"  工具：{tools.get('diamond')}")


@homology_app.command("family-pfam")
def homology_family_pfam_cmd(
    model: list[Path] = typer.Option(
        ..., "--model", "-M", exists=True, dir_okay=False,
        help="Pfam / HMMER3 模型文件（.hmm）；可重复。一个文件里可以含多个模型。"),
    target: list[str] = typer.Option(
        ..., "--target", "-T",
        help="目标物种蛋白组；可重复。用 `名称=路径` 指定名称，否则取文件名。"),
    output: Path = typer.Option(Path("family_pfam"), "--output", "-o",
                                help="输出目录（不存在会自动创建）。"),
    mapping: list[str] = typer.Option(
        [], "--mapping", "-m",
        help="Gene/Transcript 映射表（clean 产物）；可重复，用 `名称=路径` 对应物种。"),
    family_name: str = typer.Option("pfam_family", "--family-name",
                                    help="家族名（写进汇总与报告）。"),
    ga_policy: str = typer.Option(
        "auto", "--ga-policy",
        help="GA 阈值策略：auto=模型全带 GA 就用 --cut_ga；require=必须有 GA；"
             "ignore=强制用 E-value。"),
    full_evalue: float = typer.Option(1e-5, "--full-evalue",
                                      help="序列级 E-value 上限（显著性判据）。"),
    dom_evalue: float = typer.Option(1e-5, "--dom-evalue",
                                     help="domain i-Evalue 上限（显著性判据）。"),
    partial_dom_evalue: float | None = typer.Option(
        None, "--partial-dom-evalue",
        help="partial_domain 的 domain 显著性；默认与 --dom-evalue 相同。"),
    min_hmm_coverage: float = typer.Option(
        0.70, "--min-hmm-coverage",
        help="high_confidence 需要的 HMM 覆盖度（0-1，多 domain 并集/模型长度）。"),
    min_protein_coverage: float = typer.Option(
        0.0, "--min-protein-coverage",
        help="蛋白质覆盖度下限（0-1）；0 表示不启用。"),
    min_bit_score: float | None = typer.Option(
        None, "--min-bit-score", help="序列级 bit score 下限；不填表示不启用。"),
    min_dom_bit_score: float | None = typer.Option(
        None, "--min-dom-bit-score", help="domain bit score 下限；不填表示不启用。"),
    report_evalue: float = typer.Option(
        10.0, "--report-evalue",
        help="HMMER 报告阈值 -E（故意放宽，保留 low_confidence）。"),
    report_dom_evalue: float = typer.Option(
        10.0, "--report-dom-evalue",
        help="HMMER 报告阈值 --domE（故意放宽，保留 low_confidence）。"),
    threads: int = typer.Option(2, "--threads", "-t", help="hmmsearch --cpu。"),
    timeout: float = typer.Option(3600.0, "--timeout",
                                  help="单次 hmmsearch 的超时秒数。"),
) -> None:
    """基于 Pfam HMM 的基因家族鉴定（B2）：hmmsearch + GA/覆盖度分级。

    与 B1 是两套算法，结果表用 Method 列区分（pfam_hmm / blastp_family），不可混算。
    """
    from panvariome.core.exceptions import ExternalToolError
    from panvariome.homology.family import (
        PfamParams, PfamSearchConfig, TargetProteome, run_pfam_search,
    )

    maps: dict[str, Path] = {}
    for item in mapping:
        name, path = _split_named(item)
        maps[name] = Path(path)

    targets: list[TargetProteome] = []
    used: set[str] = set()
    for item in target:
        name, path = _split_named(item)
        if name in used:
            _fail(PanVariomeError(
                f"目标物种名重复：{name}。多物种请用 `--target 名称=路径` 区分。"))
            return
        used.add(name)
        targets.append(TargetProteome(name, Path(path), maps.get(name)))

    unknown = set(maps) - used
    if unknown:
        _fail(PanVariomeError(
            f"--mapping 指定的物种名在 --target 里不存在：{'、'.join(sorted(unknown))}。"
            f"可用名称：{'、'.join(sorted(used))}"))
        return

    try:
        params = PfamParams(
            full_evalue=full_evalue, dom_evalue=dom_evalue,
            partial_dom_evalue=partial_dom_evalue,
            min_bit_score=min_bit_score, min_dom_bit_score=min_dom_bit_score,
            min_hmm_coverage=min_hmm_coverage,
            min_protein_coverage=min_protein_coverage,
            report_evalue=report_evalue, report_dom_evalue=report_dom_evalue,
            threads=threads, timeout=timeout, ga_policy=ga_policy,
            family_name=family_name,
        )
        cfg = PfamSearchConfig(
            models=list(model), targets=targets, out_dir=output, params=params)
        res = run_pfam_search(cfg)
    except ExternalToolError as exc:
        _out(f"[red]外部工具失败[/red] {exc.detail()}")
        raise typer.Exit(code=1) from None
    except PanVariomeError as exc:
        _fail(exc)
        return

    rep = res.report or {}
    tot = rep.get("totals") or {}
    tools = rep.get("tools") or {}
    ga = rep.get("ga") or {}

    table = Table(title=f"Pfam 家族鉴定 · {family_name}",
                  box=rich_box.SIMPLE, title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("模型", _fmt_int(tot.get("n_models", 0)))
    table.add_row("带 GA 的模型",
                  f"{_fmt_int(tot.get('n_models_with_ga', 0))} / "
                  f"{_fmt_int(tot.get('n_models', 0))}")
    table.add_row("目标物种", _fmt_int(tot.get("n_species", 0)))
    table.add_row("序列级命中", _fmt_int(tot.get("n_seq_hits", 0)))
    table.add_row("domain 行", _fmt_int(tot.get("n_dom_hits", 0)))
    table.add_row("[green]high_confidence[/green]",
                  _fmt_int(tot.get("n_high_confidence", 0)))
    table.add_row("[yellow]partial_domain[/yellow]",
                  _fmt_int(tot.get("n_partial_domain", 0)))
    table.add_row("low_confidence", _fmt_int(tot.get("n_low_confidence", 0)))
    table.add_row("耗时", f"{rep.get('elapsed_seconds', 0):.1f} s")
    _out(table)

    if ga.get("applied_files"):
        _out(f"  GA 阈值生效：{'、'.join(Path(x).name for x in ga['applied_files'])}")
    else:
        _out("  GA 阈值未生效（全部走 -E/--domE）")

    for w in (rep.get("warnings") or []):
        _out(f"[yellow]提示[/yellow] {w}")

    _out(f"[green]已输出[/green] {output}")
    for key in ("members", "domains", "summary", "fasta", "report_html"):
        if key in res.files:
            _out(f"  {res.files[key].name}")
    if tools.get("hmmsearch"):
        _out(f"  工具：hmmsearch {tools.get('hmmsearch')}")


@homology_app.command("summarize")
def homology_summarize_cmd(
    run: list[str] = typer.Option(
        [], "--run", "-r",
        help="一次运行的输出目录（必需，至少一次）；可重复。用 `名称=路径` 指定运行名，"
             "否则取目录名。按报告文件自动识别 family-sequence / family-pfam。"),
    species: list[str] = typer.Option(
        [], "--species", "-s",
        help="显式指定物种名，必须用 `运行名=物种名`；可重复。"),
    mapping: list[str] = typer.Option(
        [], "--mapping", "-m",
        help="Gene/Transcript 映射表（clean 产物），必须用 `运行名=路径`；可重复。"),
    output: Path = typer.Option(Path("homology_summary"), "--output", "-o",
                                help="输出目录（不存在会自动创建）。"),
    family_name: str = typer.Option("", "--family-name",
                                    help="家族名；留空则取各运行报告里的值。"),
) -> None:
    """结果汇总 + OG 衔接（Phase 7）：只读 B1/B2 既有产物，不重跑外部工具。"""
    from panvariome.homology.workflow import (
        SourceSpec, SummaryConfig, run_summary,
    )

    def pair(item: str, flag: str) -> tuple[str, str]:
        if "=" not in item:
            raise PanVariomeError(
                f"{flag} 必须用 `名称=值` 形式，收到 {item!r}。"
                "名称要能对上某个 --run 的运行名。")
        k, v = item.split("=", 1)
        if not k or not v:
            raise PanVariomeError(f"{flag} 的名称或值为空：{item!r}")
        return k, v

    try:
        if not run:
            raise PanVariomeError("请至少用 --run 指定一个运行目录。")
        species_map = dict(pair(x, "--species") for x in species)
        mapping_map = {k: Path(v) for k, v in
                       (pair(x, "--mapping") for x in mapping)}
        specs: list[SourceSpec] = []
        for item in run:
            name, path = _split_named(item)
            specs.append(SourceSpec(
                name=name, path=Path(path),
                species=species_map.get(name, ""),
                mapping=mapping_map.get(name),
            ))
        names = {s.name for s in specs}
        unknown = (set(species_map) | set(mapping_map)) - names
        if unknown:
            raise PanVariomeError(
                f"--species / --mapping 指定的运行名不存在：{'、'.join(sorted(unknown))}。"
                f"可用运行名：{'、'.join(sorted(names))}。")

        cfg = SummaryConfig(
            runs=specs, out_dir=output,
            family_name=family_name.strip() or None,
        )
        res = run_summary(cfg)
    except PanVariomeError as exc:
        _fail(exc)
        return

    rep = res.report
    tot = rep.get("totals") or {}
    ogb = rep.get("og_bridge") or {}

    table = Table(title=f"同源鉴定汇总 · {rep.get('family_name')}",
                  box=rich_box.SIMPLE, title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("运行次数", _fmt_int(tot.get("n_runs", 0)))
    table.add_row("统一表行数", _fmt_int(tot.get("n_rows", 0)))
    table.add_row("物种数", _fmt_int(tot.get("n_species", 0)))
    table.add_row("唯一蛋白", _fmt_int(tot.get("n_unique_proteins", 0)))
    table.add_row("家族矩阵行", _fmt_int(tot.get("n_families", 0)))
    table.add_row("OG 输入成员", _fmt_int(ogb.get("n_members", 0)))
    _out(table)

    by_mode = tot.get("n_by_mode") or {}
    if by_mode:
        _out("  分模式：" + "、".join(
            f"{k} {_fmt_int(v)} 行" for k, v in sorted(by_mode.items())))
    _out(f"  OG 契约：{ogb.get('schema_version')}；"
         f"排除模式 {'、'.join(ogb.get('excluded_modes') or []) or '无'}")

    for w in (rep.get("warnings") or []):
        _out(f"[yellow]提示[/yellow] {w}")

    _out(f"[green]已输出[/green] {output}")
    for key in ("unified", "count_summary", "gene_id_map", "matrix",
                "og_input:manifest", "report_html"):
        if key in res.files:
            _out(f"  {res.files[key].name}")
    _out("  by_mode/ · by_species/ · og_input/")


# -----------------------------------------------------------------------------
# Phase 3：两个编排主入口（旧子命令全部保留）
# -----------------------------------------------------------------------------


def _mode_targets(target: list[str], targets_file: Path | None) -> list:
    """构造编排层目标列表；清单与 --target 可同时给（先清单，后追加）。"""
    from panvariome.homology.modes import load_targets, parse_target

    out: list = []
    if targets_file is not None:
        out.extend(load_targets(targets_file))
    for item in target or ():
        out.append(parse_target(item))
    if not out:
        raise PanVariomeError("至少指定一个目标：--target Genome_ID=蛋白FASTA 或 --targets-file")
    return out


@homology_app.command("family-mode")
def homology_family_mode_cmd(
    method: str = typer.Option("sequence", "--method", "-m",
                               help="sequence（参考 FASTA）或 pfam（HMM 模型）。"),
    reference: list[Path] = typer.Option(
        [], "--reference", "--ref",
        help="家族参考 FASTA；可重复，每个文件一个家族（sequence 模式）。"),
    model: list[Path] = typer.Option(
        [], "--model", "-M", help="HMM 模型文件；可重复（pfam 模式）。"),
    reference_proteome: Path | None = typer.Option(
        None, "--reference-proteome", exists=True, dir_okay=False,
        help="sequence 模式必填：参考物种完整蛋白组，作为反向 BLAST 数据库。"),
    target: list[str] = typer.Option(
        [], "--target", "-T", help="目标基因组，写法 Genome_ID=蛋白FASTA；可重复。"),
    targets_file: Path | None = typer.Option(
        None, "--targets-file", exists=True, dir_okay=False,
        help="目标基因组清单（TSV/JSON）。"),
    output: Path = typer.Option(Path("family_mode"), "--output", "-o",
                                help="输出目录。"),
    family_name: list[str] = typer.Option(
        [], "--family-name", help="家族名；可重复，与 --ref 一一对应。"),
    evalue: float | None = typer.Option(
        None, "--evalue",
        help="显著性阈值（sequence 模式默认 1e-10；pfam 模式默认 1e-5）。"),
    max_target_seqs: int = typer.Option(
        10, "--max-target-seqs",
        help="sequence 模式：四个条件满足后每个参考保留 Bit_Score 前 N 条"
             "（默认 10，不足 N 条全部保留）。"),
    min_identity: float = typer.Option(
        50.0, "--min-identity",
        help="sequence 模式 Identity (%) 阈值，0 表示关闭（默认 50）。"),
    min_qcov: float = typer.Option(
        50.0, "--min-qcov",
        help="sequence 模式 Query Coverage (%) 阈值，0 表示关闭（默认 50）。"),
    min_scov: float = typer.Option(
        50.0, "--min-scov",
        help="sequence 模式 Subject Coverage (%) 阈值，0 表示关闭（默认 50）。"),
    threads: int = typer.Option(2, "--threads", "-t", help="线程数。"),
    ga_policy: str = typer.Option("auto", "--ga-policy",
                                  help="pfam：auto / require / ignore。"),
    min_hmm_coverage: float = typer.Option(0.7, "--min-hmm-coverage",
                                           help="pfam：high_confidence 的 HMM 覆盖度。"),
    timeout: float = typer.Option(3600.0, "--timeout", help="单次外部工具超时（秒）。"),
) -> None:
    """Gene Family 主入口：家族参考 × 多基因组，输出成员、A/C 分布与矩阵。"""
    from panvariome.homology.family.domain_filter import PfamParams
    from panvariome.homology.family.sequence_search import FamilySearchParams
    from panvariome.homology.modes import FamilyModeConfig, run_family_mode

    method = method.strip().lower()
    refs = [Path(p) for p in reference] if method == "sequence" else [Path(p) for p in model]
    try:
        targets = _mode_targets(target, targets_file)
        if method == "sequence":
            params = FamilySearchParams(
                evalue=1e-10 if evalue is None else evalue,
                max_target_seqs=max_target_seqs,
                min_identity=min_identity, min_qcov=min_qcov, min_scov=min_scov,
                threads=threads, timeout=timeout,
            )
        elif method == "pfam":
            params = PfamParams(
                full_evalue=1e-5 if evalue is None else evalue,
                dom_evalue=1e-5 if evalue is None else evalue, threads=threads,
                min_hmm_coverage=min_hmm_coverage, ga_policy=ga_policy,
                timeout=timeout,
            )
        else:
            raise PanVariomeError(f"不支持的 Method：{method}（可用 sequence / pfam）")
        res = run_family_mode(FamilyModeConfig(
            method=method, references=refs, targets=targets, out_dir=output,
            reference_proteome=reference_proteome,
            family_names=list(family_name), params=params,
        ))
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return

    rep = res.report or {}
    stats = rep.get("stats") or {}
    table = Table(title="Gene Family Mode · 多基因组编排", box=rich_box.SIMPLE,
                  title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("Method", str(rep.get("source_mode", "")))
    table.add_row("运行成功", _fmt_int(stats.get("n_runs_ok", 0)) +
                  f" / {_fmt_int(stats.get('n_runs', 0))}")
    table.add_row("家族数", _fmt_int(stats.get("n_families", 0)))
    table.add_row("候选成员", _fmt_int(stats.get("n_members", 0)))
    _out(table)

    for err in (rep.get("errors") or []):
        _out(f"[yellow]失败[/yellow] {err}")
    if not res.ok:
        _fail(PanVariomeError(res.error or "所有运行都失败"))
        return

    _out(f"[green]已输出[/green] {output}")
    for key in ("members", "distribution", "matrix_long", "matrix_wide",
                "summary", "report"):
        if key in res.files:
            _out(f"  {res.files[key].name}")


@homology_app.command("evidence")
def homology_evidence_cmd(
    family_run: list[Path] = typer.Option(
        [], "--family-run", "-F",
        help="Gene Family sequence 模式的运行目录；可重复（pfam 暂不接）。"),
    orthofinder_run: list[Path] = typer.Option(
        [], "--orthofinder-run", "-O",
        help="OrthoFinder 结果目录（Results_* 或其父目录）；可重复，只读不执行。"),
    diamond_run: list[Path] = typer.Option(
        [], "--diamond-run", "-D",
        help="DIAMOND 证据运行目录（含 diamond_hits.tsv）；可重复。"),
    gene_tree_run: list[Path] = typer.Option(
        [], "--gene-tree-run", "-T",
        help="IQ-TREE 运行目录（含 .treefile）；只补 gene_tree，可重复。"),
    mcscanx_run: list[Path] = typer.Option(
        [], "--mcscanx-run", "-M",
        help="MCScanX 运行目录（含 .collinearity）；只补 synteny，可重复，只读不执行。"),
    pair: list[str] = typer.Option(
        [], "--pair", help="REF=CAND；为没有上游产物的候选对补树/共线性证据，可重复。"),
    max_pairs_per_og: int = typer.Option(
        500, "--max-pairs-per-og", help="每个 OrthoFinder OG 最多展开多少基因对；0=不限。"),
    output: Path = typer.Option(Path("evidence"), "--output", "-o",
                                help="证据产物输出目录。"),
) -> None:
    """证据层：把已有 Sequence / OrthoFinder / DIAMOND / 树 / 共线性结果整理为证据表。"""
    from panvariome.homology.evidence import (
        EVIDENCE_KINDS, STATUS_NOT_RUN, STATUS_PRESENT, collect_evidence, write_bundle,
    )

    all_runs = [*family_run, *orthofinder_run, *diamond_run,
                *gene_tree_run, *mcscanx_run]
    if not all_runs:
        _fail(PanVariomeError("至少给一个运行目录（--family-run / "
                              "--orthofinder-run / --diamond-run / --gene-tree-run / "
                              "--mcscanx-run）"))
        return
    for p in all_runs:
        if not p.is_dir():
            _fail(PanVariomeError(f"运行目录不存在：{p}"))
            return
    try:
        tree_pairs = [_split_pair(x) for x in pair]
    except PanVariomeError as exc:
        _fail(exc)
        return

    try:
        bundle = collect_evidence(
            family_run, orthofinder_run, diamond_run,
            gene_tree_runs=gene_tree_run, tree_pairs=tree_pairs,
            mcscanx_runs=mcscanx_run, max_pairs_per_og=max_pairs_per_og)
        files = write_bundle(bundle, output)
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return

    counts = bundle.status_counts()
    table = Table(title="Homology Evidence · 证据层", box=rich_box.SIMPLE,
                  title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("候选关系", _fmt_int(len(bundle.pairs)))
    for kind in EVIDENCE_KINDS:
        c = counts[kind]
        n_present = c[STATUS_PRESENT]
        mark = "" if n_present else " [dim](未接入)[/dim]"
        table.add_row(kind, _fmt_int(n_present) + mark)
    _out(table)

    not_run = [k for k in EVIDENCE_KINDS if counts[k][STATUS_NOT_RUN] == len(bundle.pairs)]
    if not_run:
        _out("[yellow]未接入证据[/yellow]（not_run，不代表阴性）："
             + "、".join(not_run))
    _out("[yellow]注意[/yellow] candidate 不等于确认同源；不做加权，无统一置信度。")
    _out(f"[green]已输出[/green] {output}")
    for key in ("pairs", "items", "report"):
        _out(f"  {files[key].name}")


@homology_app.command("diamond-evidence")
def homology_diamond_evidence_cmd(
    query: Path = typer.Option(..., "--query", "-q", exists=True, dir_okay=False,
                               help="参考蛋白 FASTA（正向比对 query）。"),
    subject: Path = typer.Option(..., "--subject", "-s", exists=True, dir_okay=False,
                                 help="目标蛋白 FASTA（建库并作为反向 query）。"),
    output: Path = typer.Option(Path("diamond_evidence"), "--output", "-o",
                                help="输出目录。"),
    name: str = typer.Option("", "--name", help="目标基因组名，写入 Genome_ID。"),
    evalue: float = typer.Option(1e-5, "--evalue", help="显著性阈值。"),
    threads: int = typer.Option(2, "--threads", "-t", help="线程数。"),
    max_target_seqs: int = typer.Option(0, "--max-target-seqs", "-k",
                                        help="每 query 命中数；0=全部，不截断。"),
    timeout: float = typer.Option(3600.0, "--timeout", help="单次外部工具超时（秒）。"),
) -> None:
    """DIAMOND 主入口：双向比对 + 复用 RBH 判定 → 独立证据表。"""
    from panvariome.homology.evidence import run_diamond_evidence, write_bundle

    try:
        outcome = run_diamond_evidence(
            query, subject, output, name=name, evalue=evalue, threads=threads,
            max_target_seqs=max_target_seqs, timeout=timeout)
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return

    stats = outcome.report.get("stats") or {}
    table = Table(title="DIAMOND Evidence", box=rich_box.SIMPLE, title_justify="left")
    table.add_column("项目", style="cyan", no_wrap=True)
    table.add_column("数值", justify="right")
    table.add_row("候选关系", _fmt_int(stats.get("n_hits", 0)))
    table.add_row("strict", _fmt_int(stats.get("n_strict", 0)))
    table.add_row("candidate", _fmt_int(stats.get("n_candidate", 0)))
    table.add_row("unresolved", _fmt_int(stats.get("n_unresolved", 0)))
    _out(table)
    _out("[yellow]注意[/yellow] DIAMOND 证据与 blastp_rbh 分开存放；candidate 不等于确认同源。")
    evidence_dir = output / "evidence"
    files = write_bundle(outcome.bundle, evidence_dir)
    _out(f"[green]已输出[/green] {output}")
    for p in [*outcome.files.values(), *files.values()]:
        _out(f"  {Path(p).name}")


@homology_app.command("align")
def homology_align_cmd(
    fasta: Path = typer.Option(..., "--fasta", "-f", exists=True, dir_okay=False,
                               help="待比对的蛋白 FASTA。"),
    output: Path = typer.Option(..., "--output", "-o", dir_okay=False,
                                help="比对结果 FASTA 路径。"),
    aligner: str = typer.Option("mafft", "--aligner", help="mafft 或 famsa。"),
    strategy: str = typer.Option("auto", "--strategy", help="MAFFT 策略（auto/fft/linsi/...）。"),
    threads: int = typer.Option(0, "--threads", "-t", help="线程数；0=工具默认。"),
    timeout: float = typer.Option(3600.0, "--timeout", help="单次外部工具超时（秒）。"),
) -> None:
    """多序列比对：MAFFT / FAMSA → 比对 FASTA（不是独立证据）。"""
    from panvariome.integrations import famsa, mafft

    tool = aligner.strip().lower()
    try:
        if tool == "mafft":
            run = mafft.run_alignment(
                fasta, output, strategy=strategy, threads=threads, timeout=timeout)
            version_line = mafft.version()
        elif tool == "famsa":
            run = famsa.run_alignment(
                fasta, output, threads=threads, timeout=timeout)
            version_line = famsa.version()
        else:
            raise PanVariomeError(f"未知比对器：{aligner}（可选 mafft / famsa）")
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return
    report = {
        "version": __version__, "tool": tool, "tool_version": version_line or "",
        "params": dict(run.params), "inputs": {"fasta": str(fasta)},
        "output": str(run.out_path), "n_sequences": run.n_sequences,
        "seconds": round(run.seconds, 3),
    }
    rp = output.parent / "align_report.json"
    rp.parent.mkdir(parents=True, exist_ok=True)
    rp.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    _out(f"[green]比对完成[/green] {run.n_sequences} 条序列 → {output}")
    _out(f"[green]报告[/green] {rp}")


@homology_app.command("gene-tree")
def homology_gene_tree_cmd(
    msa: Path = typer.Option(..., "--msa", exists=True, dir_okay=False,
                             help="比对 FASTA（homology align 的输出或自备 MSA）。"),
    output: Path = typer.Option(Path("gene_tree"), "--output", "-o",
                                help="建树运行目录。"),
    model: str = typer.Option("MFP", "--model", help="IQ-TREE 替换模型；MFP=自动选择。"),
    bootstrap: int = typer.Option(1000, "--bootstrap", "-B",
                                  help="bootstrap 次数；0=不做 bootstrap。"),
    threads: int = typer.Option(2, "--threads", "-T", help="线程数。"),
    aligner: str = typer.Option("", "--aligner",
                                help="比对器来源；留空时尝试读 MSA 旁的 align_report.json。"),
    timeout: float = typer.Option(3600.0, "--timeout", help="单次外部工具超时（秒）。"),
) -> None:
    """IQ-TREE 建树：MSA → .treefile + 可核对的报告（gene_tree 证据来源）。"""
    from panvariome.integrations import iqtree

    if not aligner:
        ap = msa.parent / "align_report.json"
        if ap.is_file():
            try:
                aligner = str(json.loads(ap.read_text(encoding="utf-8")).get("tool") or "")
            except (OSError, json.JSONDecodeError):
                aligner = ""
    try:
        run = iqtree.run_tree(
            msa, output / "tree", model=model, bootstrap=bootstrap,
            threads=threads, timeout=timeout)
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return
    report = {
        "version": __version__,
        "tool": run.params.get("program", ""),
        "tool_version": iqtree.version() or "",
        "params": dict(run.params),
        "inputs": {"msa": str(msa), "aligner": aligner},
        "tree_file": str(run.tree_file), "n_leaves": len(run.tree.leaves),
        "n_clades": len(run.tree.clades), "seconds": round(run.seconds, 3),
    }
    rp = output / "gene_tree_report.json"
    rp.parent.mkdir(parents=True, exist_ok=True)
    rp.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    _out(f"[green]建树完成[/green] {len(run.tree.leaves)} 个叶节点 → {run.tree_file}")
    _out(f"[green]报告[/green] {rp}")
    _out("[yellow]注意[/yellow] 树证据不自动升级 ortholog / paralog / homeolog 标签。")


@homology_app.command("gene-tree-evidence")
def homology_gene_tree_evidence_cmd(
    gene_tree_run: list[Path] = typer.Option(
        [], "--gene-tree-run", "-T",
        help="IQ-TREE 运行目录（含 .treefile / gene_tree_report.json）；可重复。"),
    evidence_report: Path | None = typer.Option(
        None, "--evidence-report", "-E", dir_okay=False,
        help="已有 evidence_report.json；在其候选对上补 gene_tree 证据。"),
    pair: list[str] = typer.Option(
        [], "--pair", help="REF=CAND；树证据要附加的候选对，可重复。"),
    output: Path = typer.Option(Path("tree_evidence"), "--output", "-o",
                                help="证据产物输出目录。"),
) -> None:
    """把 IQ-TREE 结果合并到证据表；只补 gene_tree，不重跑判定。"""
    from panvariome.homology.evidence import (
        STATUS_PRESENT, EvidenceBundle, collect_evidence, read_bundle, write_bundle,
    )

    if not gene_tree_run:
        _fail(PanVariomeError("至少给一个 --gene-tree-run"))
        return
    for p in gene_tree_run:
        if not p.is_dir():
            _fail(PanVariomeError(f"运行目录不存在：{p}"))
            return
    try:
        tree_pairs = [_split_pair(x) for x in pair]
        if evidence_report is not None:
            bundle = read_bundle(evidence_report)
        else:
            bundle = collect_evidence(
                gene_tree_runs=gene_tree_run, tree_pairs=tree_pairs)
        if evidence_report is not None:
            # 外部报告里的 pair_id 前缀可能不同，按 (ref, candidate) 合并树证据。
            from panvariome.homology.evidence import (
                from_iqtree_run, merge_tree_pairs,
            )
            for i, run in enumerate(gene_tree_run):
                name = run.name or str(run)
                if i:
                    name = f"{name}#{i + 1}"
                merge_tree_pairs(bundle, from_iqtree_run(
                    run, source_run=name, pairs=tree_pairs, bundle=bundle))
            bundle.validate()
        files = write_bundle(bundle, output)
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return
    n_tree = sum(1 for p in bundle.pairs
                 if p.item("gene_tree").status == STATUS_PRESENT)
    _out(f"[green]基因树证据[/green] {n_tree}/{len(bundle.pairs)} 对已有 gene_tree")
    _out("[yellow]注意[/yellow] 不做加权、无统一置信度；候选对不自动升级关系标签。")
    for p in files.values():
        _out(f"  {Path(p).name}")


@homology_app.command("mcscanx-evidence")
def homology_mcscanx_evidence_cmd(
    gff: Path = typer.Option(..., "--gff", "-G", exists=True, dir_okay=False,
                             help="基因注释：MCScanX 4 列 gff，或直接给 GFF3（自动抽 gene 行）。"),
    pep: Path | None = typer.Option(
        None, "--pep", "-q", dir_okay=False,
        help="蛋白 FASTA；不给 --blast 时用它做自比对生成 MCScanX 输入。"),
    blast_table: Path | None = typer.Option(
        None, "--blast", "-B", dir_okay=False,
        help="已有的 12 列制表符 BLAST 自比对表（基因名与 gff 一致）。"),
    name: str = typer.Option("synteny", "--name", "-n", help="运行名（也是产物前缀）。"),
    pair: list[str] = typer.Option(
        [], "--pair", "-p", help="REF=CAND；要把共线性证据附加到的候选对，可重复。"),
    evidence_report: Path | None = typer.Option(
        None, "--evidence-report", "-E", dir_okay=False,
        help="已有 evidence_report.json；在其候选对上加 synteny 证据。"),
    match_size: int = typer.Option(5, "--match-size", help="至少多少个基因才算共线性块（-s）。"),
    match_score: int = typer.Option(50, "--match-score", help="锚点评分（-k）。"),
    evalue: float = typer.Option(1e-5, "--evalue", help="显著性阈值（-e，也用于自比对）。"),
    max_gaps: int = typer.Option(25, "--max-gaps", help="块内最大间隔基因数（-m）。"),
    overlap_window: int = typer.Option(5, "--overlap-window", help="合并重复命中的窗口（-w）。"),
    threads: int = typer.Option(2, "--threads", help="自比对线程数。"),
    timeout: float | None = typer.Option(None, "--timeout", help="单步超时秒数。"),
    output: Path = typer.Option(Path("synteny_evidence"), "--output", "-o",
                                help="证据产物输出目录。"),
) -> None:
    """跑 MCScanX 共线性并产出 synteny 证据；不重跑同源判定、不升级关系标签。"""
    from panvariome.homology.evidence import (
        STATUS_PRESENT, EvidenceBundle, merge_synteny_pairs, read_bundle,
        run_mcscanx_evidence, write_bundle,
    )

    if blast_table is None and pep is None:
        _fail(PanVariomeError("需要 --pep（自比对）或 --blast（已有 12 列表）之一"))
        return
    if blast_table is not None and not blast_table.is_file():
        _fail(PanVariomeError(f"BLAST 表不存在：{blast_table}"))
        return
    if blast_table is None and (pep is None or not pep.is_file()):
        _fail(PanVariomeError(f"蛋白 FASTA 不存在：{pep}"))
        return
    try:
        pairs = [_split_pair(x) for x in pair]
        base = read_bundle(evidence_report) if evidence_report is not None else None
        asked = list(pairs) + ([(p.ref_id, p.candidate_id) for p in base.pairs]
                               if base is not None else [])
        result = run_mcscanx_evidence(
            gff, output, pep=pep, blast_table=blast_table, name=name,
            pairs=asked, bundle=base, match_size=match_size,
            match_score=match_score, e_value=evalue, max_gaps=max_gaps,
            overlap_window=overlap_window, threads=threads, timeout=timeout)
        if base is not None:
            merge_synteny_pairs(base, result.bundle.pairs)
            base.validate()
            bundle = base
        else:
            bundle = result.bundle
        for msg in result.report.get("param_warnings") or []:
            _out(f"[yellow]参数警告[/yellow] {msg}")
        files = write_bundle(bundle, output)
    except (OSError, ValueError, PanVariomeError) as exc:
        _fail(PanVariomeError(str(exc)))
        return

    stats = result.report.get("stats") or {}
    n_syn = sum(1 for p in bundle.pairs
                if p.item("synteny").status == STATUS_PRESENT)
    _out(f"[green]共线性证据[/green] {n_syn}/{len(bundle.pairs)} 对落在共线性块中")
    _out(f"  块数 {stats.get('n_blocks', 0)}，锚点对 {stats.get('n_collinear_pairs', 0)}，"
         f"基因 {stats.get('n_collinear_genes') or 0}/{stats.get('n_all_genes') or 0}")
    _out("[yellow]注意[/yellow] 不在块中记为 missing（阴性结果）；不自动升级关系标签。")
    for key in ("pairs", "items", "report"):
        _out(f"  {files[key].name}")


@homology_app.command("doctor")
def homology_doctor_cmd() -> None:
    """检查 Module B 依赖的外部工具（BLAST+ / DIAMOND / HMMER）。"""
    from panvariome.integrations import blast as blast_mod
    from panvariome.integrations import diamond as diamond_mod
    from panvariome.integrations import famsa as famsa_mod
    from panvariome.integrations import hmmer as hmmer_mod
    from panvariome.integrations import iqtree as iqtree_mod
    from panvariome.integrations import mafft as mafft_mod
    from panvariome.integrations import mcscanx as mcscanx_mod

    # 必须复用各集成模块的 status()，而不是自己写一套探测顺序 ——
    # 否则会出现「doctor 报 3.2.1、实际跑的是 3.4」这种自相矛盾：
    # probe_all 只查 PATH，而 resolve_tool 还会查 DEFAULT_SEARCH_DIRS 且按序优先。
    # 不传额外目录：各模块的 status() 必须按它们运行时自己的默认顺序解析，
    # 否则 doctor 与真实执行会对不上（例如 doctor 报 TBtools 的 3.2.1，
    # 实际跑的是 DEFAULT_SEARCH_DIRS 里优先的 3.4）。
    found: dict[str, dict] = {}
    found.update(blast_mod.status())       # blastp / makeblastdb
    found.update(hmmer_mod.status())       # hmmsearch / hmmpress / hmmbuild / hmmstat
    # DIAMOND / MAFFT / FAMSA / IQ-TREE：复用集成模块的 status()，
    # 避免 doctor 与实际 runner 的版本参数、候选目录解析顺序不一致。
    found["diamond"] = diamond_mod.status()
    found["mafft"] = mafft_mod.status()
    found["famsa"] = famsa_mod.status()
    found["iqtree"] = iqtree_mod.status()
    # MCScanX 不提供版本号，status() 里 version 恒为 None，界面显示 "-" 是正常的
    found["mcscanx"] = mcscanx_mod.status()

    order = ["blastp", "makeblastdb", "diamond", "mafft", "famsa", "iqtree",
             "mcscanx", "hmmsearch", "hmmpress", "hmmbuild", "hmmstat"]
    rows = [found[n] for n in order if n in found]

    table = Table(title="Module B 外部工具", box=rich_box.SIMPLE, title_justify="left")
    table.add_column("工具", style="cyan", no_wrap=True)
    table.add_column("状态", no_wrap=True)
    table.add_column("版本")
    table.add_column("路径", overflow="fold")
    for row in rows:
        ok = bool(row["found"])
        table.add_row(
            str(row["name"]),
            "[green]可用[/green]" if ok else "[red]缺失[/red]",
            str(row["version"] or "-"),
            str(row["path"] or "-"),
        )
    _out(table)

    need = {"diamond"}
    missing = {str(r["name"]) for r in rows if not r["found"]}
    if need <= missing:
        _out("[red]缺少 DIAMOND[/red] `homology family-sequence`（B1）无法运行。"
             "安装后用 PANVAR_DIAMOND 指定完整路径。")
    elif missing:
        _out(f"[yellow]缺少[/yellow] {', '.join(sorted(missing))} —— "
             "对应功能不可用，其余功能不受影响。")
    else:
        _out("[green]DIAMOND 就绪[/green]，`homology family-sequence`（B1）可以运行。")
    if "hmmsearch" in missing:
        _out("[red]缺少 hmmsearch[/red] `homology family-pfam`（B2）无法运行。"
             "安装 HMMER 后用 PANVAR_HMMSEARCH 指定完整路径。")
    else:
        _out("[green]HMMER 就绪[/green]，`homology family-pfam` 可以运行。")
    if "mafft" in missing and "famsa" in missing:
        _out("[yellow]缺少比对器[/yellow] `homology align` 需要 MAFFT 或 FAMSA 之一。")
    if "iqtree" in missing:
        _out("[yellow]缺少 IQ-TREE[/yellow] `homology gene-tree` 无法运行；"
             "已有 .treefile 仍可用 `homology gene-tree-evidence` 只读导入。")
    if "mcscanx" in missing:
        _out("[yellow]缺少 MCScanX[/yellow] `homology mcscanx-evidence` 无法运行；"
             "已有 .collinearity 仍可用 `homology evidence --mcscanx-run` 只读导入。")


# -----------------------------------------------------------------------------
# b1（Family x Genome 运行 / 报告 / 交付目录 / QC）
# -----------------------------------------------------------------------------

b1_app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="B1 家族鉴定：一次运行 = 一个 B1Batch + 一份候选报告 + 一个交付目录。",
)
app.add_typer(b1_app, name="b1")

og_app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="OG 分析：从 B1 过滤结果生成 OrthoFinder 输入 FASTA。",
)
app.add_typer(og_app, name="og")


class _CliCtx:
    """把 GUI 的 ctx（note/check/step）适配成命令行输出。"""

    def __init__(self, verbose: bool = False) -> None:
        self.verbose = bool(verbose)
        self.cancelled = False

    def note(self, text: str) -> None:
        if self.verbose:
            _out(f"[dim]{text}[/dim]")

    def check(self) -> None:
        return None

    def step(self, done: int, total: int, text: str) -> None:
        if self.verbose:
            _out(f"[dim]{int(done)}/{int(total)}  {text}[/dim]")


def _project_dir(project: Path) -> Path:
    root = Path(project).expanduser().resolve()
    if not (root / "project.json").is_file():
        raise PanVariomeError(f"不是 PanVariome 项目目录（缺少 project.json）：{root}")
    return root


@b1_app.command("run")
def b1_run_cmd(
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    family: list[str] = typer.Option([], "--family", "-f",
                                     help="基因家族；可重复。留空=全部已配置家族。"),
    genome: list[str] = typer.Option([], "--genome", "-g",
                                     help="Genome；可重复。留空=全部已准备 Genome。"),
    force: bool = typer.Option(False, "--force", help="忽略缓存，强制重跑。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
    verbose: bool = typer.Option(False, "--verbose", "-v",
                                 help="打印每个任务的进度。"),
) -> None:
    """一次运行：所选 Family × Genome → 一个 B1Batch + 报告 + 交付目录。"""
    from panvariome.gui import services_project_b1 as b1_services

    try:
        root = _project_dir(project)
        result = b1_services.run_b1_family_genome_batch(
            _CliCtx(verbose), root,
            list(family) or None, list(genome) or None,
            force=bool(force))
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        payload = {key: result.get(key) for key in
                   ("ok", "run_id", "summary", "report", "outputs")}
        outputs = dict(result.get("outputs") or {})
        report = dict(result.get("report") or {})
        strategy = (outputs.get("candidate_strategy")
                    or report.get("candidate_strategy") or "")
        payload["candidate_strategy"] = strategy
        payload["candidate_strategy_label"] = (
            b1_services.b1_candidate_strategy_label(strategy) if strategy else "")
        _out_json(payload)
        return

    run_id = str(result.get("run_id") or "")
    summary = dict(result.get("summary") or {})
    table = Table(title=f"B1 运行 {run_id}", box=rich_box.SIMPLE_HEAVY)
    table.add_column("状态", style="cyan")
    table.add_column("任务数", justify="right")
    for key in ("pending", "running", "success", "cached", "failed", "cancelled"):
        table.add_row(key, _fmt_int(summary.get(key, 0)))
    table.add_row("total", _fmt_int(summary.get("total", 0)))
    _out(table)

    report = dict(result.get("report") or {})
    outputs = dict(result.get("outputs") or {})
    strategy = (outputs.get("candidate_strategy")
                or report.get("candidate_strategy") or "")
    if strategy:
        _out(f"候选策略：{b1_services.b1_candidate_strategy_label(strategy)}")
    if report.get("ok"):
        _out(f"[green]候选报告[/green] {report.get('report_html')}")
    else:
        _out(f"[yellow]候选报告未生成[/yellow] {report.get('error', '-')}")
    if outputs.get("ok"):
        _out(f"[green]结果目录[/green] {outputs.get('output_dir')}")
        counts = outputs.get("counts") or []
        if counts:
            frame = Table(box=rich_box.SIMPLE)
            for column in ("Family", "Genome", "Forward_Entries",
                           "Reverse_Entries", "Final_Candidate_Genes"):
                frame.add_column(column)
            for row in counts:
                frame.add_row(*[str(row.get(column, "-")) for column in
                                ("Family", "Genome", "Forward_Entries",
                                 "Reverse_Entries", "Final_Candidate_Genes")])
            _out(frame)
    else:
        _out(f"[yellow]结果目录未生成[/yellow] {outputs.get('error', '-')}")
    _out("[green]完成[/green]" if result.get("ok") else "[yellow]部分任务失败[/yellow]")


@b1_app.command("runs")
def b1_runs_cmd(
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """列出所有已有输出目录的 B1 运行（最新在前）。"""
    from panvariome.gui import services_project_b1_outputs as out_services

    try:
        root = _project_dir(project)
        rows = out_services.list_b1_output_runs(root)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        _out_json(rows)
        return
    if not rows:
        _out("[yellow]没有带输出目录的 B1 运行[/yellow]")
        return
    _out(f"B1 运行（有输出目录）：{len(rows)} 个")
    for row in rows:
        families = ", ".join(row.get("families") or ()) or "-"
        _out(f"  {row.get('run_id')}  {str(row.get('created_at'))[:19]}  "
             f"{row.get('status')}  [{families}]")
        _out(f"    {row.get('output_dir')}")


@b1_app.command("report")
def b1_report_cmd(
    run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """重新生成某次运行的候选基因数量报告（HTML + TSV）。"""
    from panvariome.gui import services_project_b1_report as report_services

    try:
        root = _project_dir(project)
        info = report_services.generate_b1_candidate_report(root, run_id)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        _out_json(info)
        return
    if info.get("ok"):
        _out(f"[green]报告已生成[/green] {info.get('report_html')}")
        if info.get("candidate_strategy_label"):
            _out(f"候选策略：{info.get('candidate_strategy_label')}")
        _out(f"候选基因总数：{_fmt_int(info.get('candidate_gene_count', 0))}"
             f"（{info.get('family_count', 0)} 个家族 / "
             f"{info.get('genome_count', 0)} 个 Genome）")
    else:
        _fail(PanVariomeError(str(info.get("error") or "报告生成失败")))


@b1_app.command("outputs")
def b1_outputs_cmd(
    run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    out_dir: Path | None = typer.Option(None, "--out-dir", "-o",
                                        help="输出根目录；留空用项目设置/B1_results。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """重新生成交付目录：候选 FASTA / 筛选过程表 / 数量表。"""
    from panvariome.gui import services_project_b1_outputs as out_services

    try:
        root = _project_dir(project)
        info = out_services.export_b1_run_outputs(root, run_id,
                                                  str(out_dir) if out_dir else None)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        _out_json(info)
        return
    _out(f"[green]结果目录[/green] {info.get('output_dir')}")
    if info.get("candidate_strategy"):
        from panvariome.gui import services_project_b1 as _b1_services
        _out(f"候选策略：{_b1_services.b1_candidate_strategy_label(info['candidate_strategy'])}")
    counts = info.get("counts") or []
    if counts:
        table = Table(box=rich_box.SIMPLE)
        for column in ("Family", "Genome", "Forward_Entries",
                       "Reverse_Entries", "Final_Candidate_Genes"):
            table.add_column(column)
        for row in counts:
            table.add_row(*[str(row.get(column, "-")) for column in
                            ("Family", "Genome", "Forward_Entries",
                             "Reverse_Entries", "Final_Candidate_Genes")])
        _out(table)
    for warning in info.get("warnings") or ():
        _out(f"[yellow]提示[/yellow] {warning}")


@b1_app.command("qc")
def b1_qc_cmd(
    run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
    family: str = typer.Option(..., "--family", "-f", help="基因家族。"),
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """查看某家族候选序列的长度分布（每 Genome 一行）。"""
    import statistics

    from panvariome.gui import services_project_b1_outputs as out_services

    try:
        root = _project_dir(project)
        lengths = out_services.family_candidate_lengths(root, run_id, family)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if not lengths:
        _fail(PanVariomeError(f"没有找到 {family} 的候选 FASTA：{run_id}"))
        return
    rows = []
    for genome, values in sorted(lengths.items()):
        items = list(values.values())
        rows.append({
            "Genome": genome,
            "Count": len(items),
            "Min": min(items) if items else "-",
            "Median": round(statistics.median(items), 1) if items else "-",
            "Max": max(items) if items else "-",
            "Total_AA": sum(items),
        })
    if json_out:
        _out_json({"family": family, "genomes": rows})
        return
    table = Table(title=f"{family} 候选长度", box=rich_box.SIMPLE_HEAVY)
    for column in ("Genome", "Count", "Min", "Median", "Max", "Total_AA"):
        table.add_column(column, justify="right" if column != "Genome" else "left")
    for row in rows:
        table.add_row(str(row["Genome"]), _fmt_int(row["Count"]),
                      str(row["Min"]), str(row["Median"]), str(row["Max"]),
                      _fmt_int(row["Total_AA"]))
    _out(table)


@b1_app.command("filter")
def b1_filter_cmd(
    run_id: str = typer.Option(..., "--run", "-r", help="B1 运行号。"),
    family: str = typer.Option(..., "--family", "-f", help="基因家族。"),
    min_length: int = typer.Option(..., "--min", help="最小长度（闭区间）。"),
    max_length: int = typer.Option(..., "--max", help="最大长度（闭区间）。"),
    project: Path = typer.Option(Path("."), "--project", "-p",
                                 help="项目目录（含 project.json）。"),
    out_dir: Path | None = typer.Option(None, "--out-dir", "-o",
                                        help="输出目录；留空写 filtered_candidates/<family>。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """按长度过滤某家族候选序列，生成过滤目录与 filter_summary.tsv。"""
    from panvariome.gui import services_project_b1_outputs as out_services

    try:
        root = _project_dir(project)
        info = out_services.filter_b1_family_candidates(
            root, run_id, family, int(min_length), int(max_length),
            str(out_dir) if out_dir else None)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        _out_json(info)
        return
    _out(f"[green]过滤完成[/green] 保留 {_fmt_int(info['retained'])} 条，"
         f"剔除 {_fmt_int(info['removed'])} 条")
    _out(f"输出目录：{info['out_dir']}")
    _out(f"汇总表：{info['summary_path']}")


@og_app.command("inputs")
def og_inputs_cmd(
    filtered_dir: Path = typer.Option(..., "--filtered-dir",
                                      exists=True, file_okay=False,
                                      help="filtered_candidates 目录。"),
    family: list[str] = typer.Option([], "--family", "-f",
                                     help="基因家族；可重复。留空=目录下全部家族。"),
    no_merge: bool = typer.Option(False, "--no-merge",
                                  help="不合并同一 Genome 的多个家族。"),
    dest: Path | None = typer.Option(None, "--dest", "-d",
                                     help="输出目录；留空写 <run>/og_inputs/<tag>。"),
    json_out: bool = typer.Option(False, "--json", help="以 JSON 输出结果。"),
) -> None:
    """从 filtered_candidates 生成 OrthoFinder 输入 FASTA（可选按 Genome 合并）。"""
    from panvariome.gui import services_og_inputs as og_inputs

    try:
        folder = Path(filtered_dir).expanduser().resolve()
        families = list(family) or og_inputs.families_in_filtered_dir(folder)
        info = og_inputs.build_og_fastas_from_dir(
            folder, families,
            merge_per_genome=not bool(no_merge),
            dest_dir=str(dest) if dest else None)
    except PanVariomeError as exc:
        _fail(exc)
        return
    if json_out:
        _out_json(info)
        return
    mode = "按 Genome 合并" if info["merged"] else (
        "单家族不合并" if len(families) == 1 else "按家族拆分")
    _out(f"[green]已生成 {len(info['species'])} 个输入[/green]（{mode}）")
    _out(f"目录：{info['dir']}")
    table = Table(box=rich_box.SIMPLE)
    table.add_column("Species")
    table.add_column("File")
    for species, path in info["files"].items():
        table.add_row(str(species), str(path))
    _out(table)
    for warning in info.get("warnings") or ():
        _out(f"[yellow]提示[/yellow] {warning}")


# -----------------------------------------------------------------------------
# extended GUI-parity command groups
# -----------------------------------------------------------------------------

from panvariome import cli_extended as _cli_extended  # noqa: E402

_cli_extended.register(
    app, b1_app, og_app,
    _out, _out_json, _fail, _project_dir, _CliCtx,
)


# -----------------------------------------------------------------------------
# gui（Flet 桌面端）
# -----------------------------------------------------------------------------

@app.command("gui")
def gui_cmd() -> None:
    """启动图形界面（需要安装可选依赖 flet）。"""
    try:
        import flet as ft
        from panvariome.flet_app.app import main as flet_main
    except ModuleNotFoundError as exc:
        if "flet" in str(exc):
            _out("[red]缺少 GUI 依赖[/red] 请先安装：pip install \"flet>=1.1,<2\"")
            raise typer.Exit(code=1) from exc
        raise

    ft.run(flet_main)


def main() -> None:  # pragma: no cover - 入口包装
    app()

if __name__ == "__main__":  # pragma: no cover
    main()

"""GUI 的服务层：把「纯参数 → 纯数据」的调用集中在这里。

为什么不直接在页面里 import `sv_parser` 等模块：
1. 页面代码只关心「摆控件 + 连线」，不该出现 `sqlite3.connect` 这种细节；
2. 服务函数不依赖 Qt，可以在 pytest 里直接调（GUI 的回归测试成本才低）；
3. 所有「用户输入 → 业务参数」的校验集中一处，报错文案统一。

约定：服务函数**只接受可序列化的简单参数**（str/int/list），返回 pandas
或 dataclass，**绝不返回 QWidget**。
"""

from __future__ import annotations

import logging
import sqlite3
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd

from panvariome.core import doctor as doctor_mod
from panvariome.core.exceptions import PanVariomeError
from panvariome.sv import parser as sv_parser
from panvariome.sv import query as sv_query

logger = logging.getLogger(__name__)


# =============================================================================
# 环境检查
# =============================================================================
def health_check(ctx: Any, *, db_path: str | None = None, gff_path: str | None = None) -> list[doctor_mod.Check]:
    """跑环境自检。`probe_tools=True` 会去 PATH 和常见目录找外部工具，约 1–2 秒。"""
    ctx.note("开始环境自检…")
    checks = doctor_mod.run_checks(
        db_path=Path(db_path) if db_path else None,
        gff_path=Path(gff_path) if gff_path else None,
    )
    n_ok, n_warn, n_fail = doctor_mod.summarize(checks)
    ctx.note(f"自检完成：{n_ok} 项正常 / {n_warn} 项提醒 / {n_fail} 项不通过")
    return checks


# =============================================================================
# SYRI 扫描
# =============================================================================
def find_syri_files(
    ctx: Any,
    *,
    directory: str,
    pattern: str = r"\.out$",
    recursive: bool = False,
) -> list[str]:
    """只在目录里列文件名（不读内容），供 UI 先展示「将处理哪些文件」。"""
    d = Path(directory)
    if not d.is_dir():
        raise PanVariomeError(f"目录不存在：{d}")

    import re

    try:
        rx = re.compile(pattern)
    except re.error as exc:
        raise PanVariomeError(f"文件名正则无效：{pattern}（{exc}）") from exc

    it = d.rglob("*") if recursive else d.glob("*")
    files = sorted(str(p) for p in it if p.is_file() and rx.search(p.name))
    ctx.note(f"匹配到 {len(files)} 个文件")
    return files


def scan_files(ctx: Any, *, files: Sequence[str], use_cache: bool = True,
               samples: Sequence[str] | None = None) -> dict[str, Any]:
    """逐文件扫描并汇总。

    返回 `{"rows": DataFrame, "totals": dict, "failed": [..]}`。
    逐个上报进度，因为单文件可能就要 8 秒，用户需要看到「在动」。

    `samples` 给定时覆盖展示名（与 `files` 等长同序）。SyRI 批次里每个 Query 的
    产物都叫 `samplesyri.out`，靠文件名推导会得到一串 `sample` / `sample.1`，
    必须由调用方显式传入 Query label。
    """
    total = len(files)
    if total == 0:
        raise PanVariomeError("没有可扫描的文件。")
    labels = None if samples is None else [str(s) for s in samples]
    if labels is not None and len(labels) != total:
        raise PanVariomeError("samples 与 files 数量不一致")

    rows: list[dict[str, Any]] = []
    results = []
    type_rows: list[dict[str, Any]] = []
    chr_rows: list[dict[str, Any]] = []
    class_rows: list[dict[str, Any]] = []
    len_rows: list[dict[str, Any]] = []
    len_samples: dict[str, dict[str, Any]] = {}
    for i, path in enumerate(files, 1):
        ctx.check()
        name = Path(path).name
        ctx.step(i - 1, total, f"正在扫描 {name}")
        res = sv_parser.scan_file(path, use_cache=use_cache)
        results.append(res)
        # 展示名：去掉参考前缀（zs11_darmor -> darmor），与建库、R 版图表一致。
        # `res.sample` 保留原始名（ScanResult 的身份字段，缓存与日志用），
        # 只在这里换成展示名，否则界面上一半是 zs11_zs4、一半是 zs4。
        # 批次模式下由调用方给出 Query label（所有产物都叫 samplesyri.out）。
        disp = labels[i - 1] if labels is not None else sv_parser.gb_sample_name(path)

        if res.ok:
            counts = (dict(zip(res.by_class["Class"], res.by_class["N"]))
                      if res.by_class is not None else {})
            # 作图用长表（类型 / 染色体 两个维度），与表格共用同一次解析结果
            if res.by_type is not None and len(res.by_type):
                for t in res.by_type.itertuples(index=False):
                    type_rows.append({"sample": disp, "type": str(t.Type),
                                      "n": int(t.N)})
            if res.by_chr is not None and len(res.by_chr):
                for t in res.by_chr.itertuples(index=False):
                    chr_rows.append({"sample": disp, "chr": str(t.ChrA),
                                     "type": str(t.Type), "n": int(t.N)})
            # 看板：每样本按大类（堆叠柱）与长度分位（箱线）
            class_rows.append({
                "sample": disp,
                "n_total": int(res.n_records),
                "n_SR": int(counts.get("SR", 0)),
                "n_AL": int(counts.get("AL", 0)),
                "n_ShV": int(counts.get("ShV", 0)),
                "n_NOTAL": int(counts.get("NOTAL", 0)),
            })
            extra = res.extra or {}
            pct = extra.get("len_pct")
            if pct:
                len_rows.append({"sample": disp, **pct})
            per_type = extra.get("len_samples") or {}
            if per_type:
                len_samples[disp] = dict(per_type)
            rows.append({
                "Sample": disp,
                "File": res.file,
                "MB": round(res.size_mb, 1),
                "记录": res.n_records,
                "SR": counts.get("SR", 0),
                "AL": counts.get("AL", 0),
                "ShV": counts.get("ShV", 0),
                "NOTAL": counts.get("NOTAL", 0),
                "SNP(排除)": res.n_snp,
                "状态": "OK" if not res.from_cache else "OK(缓存)",
            })
        else:
            rows.append({
                "Sample": disp, "File": res.file, "MB": round(res.size_mb, 1),
                "记录": 0, "SR": 0, "AL": 0, "ShV": 0, "NOTAL": 0, "SNP(排除)": 0,
                "状态": f"失败：{res.message}",
            })
        ctx.step(i, total, f"已完成 {i}/{total}")

    totals = sv_parser.grand_totals(results)
    failed = [r.file for r in results if not r.ok]
    if failed:
        ctx.note(f"有 {len(failed)} 个文件读取失败，已跳过：{', '.join(failed[:5])}")
    ctx.note(f"扫描完成：{totals['n_records']:,} 条分析记录")

    return {
        "rows": pd.DataFrame(rows),
        "totals": totals,
        "failed": failed,
        # 图用长表（可能为空 DataFrame，作图函数会显示占位图）
        "type_long": pd.DataFrame(type_rows, columns=["sample", "type", "n"]),
        "chr_long": pd.DataFrame(chr_rows, columns=["sample", "chr", "type", "n"]),
        # 看板：按大类的每样本计数 + 每样本长度分位（箱线）+ 每样本各类型长度样本（密度）
        "sample_class": pd.DataFrame(class_rows,
                                     columns=["sample", "n_total", "n_SR", "n_AL",
                                              "n_ShV", "n_NOTAL"]),
        "sample_len": pd.DataFrame(len_rows),
        "len_samples": len_samples,
        # 样本 × 类型 计数矩阵（宽表），「类型统计」页的表格直接用
        "type_wide": _type_wide(pd.DataFrame(type_rows, columns=["sample", "type", "n"])),
    }


def _type_wide(type_long: pd.DataFrame) -> pd.DataFrame:
    """长表 → 「类别 / 类型 / 各样本」宽表（列序 = 样本出现顺序）。

    与在线版 `各样本的变异类型计数矩阵` 同形：第一列写大类，第二列写类型，
    其余每列一个样本，格子是该样本该类型的记录数（缺失记 0）。
    """
    if type_long is None or len(type_long) == 0:
        return pd.DataFrame()
    # 与在线 R dcast 一致：样本列按名称稳定排序。
    order = sorted({str(s) for s in type_long["sample"].astype(str)})
    wide = (type_long.pivot_table(index="type", columns="sample", values="n",
                                  aggfunc="sum", fill_value=0)
            .reindex(columns=order, fill_value=0))
    total = wide.sum(axis=1)
    wide = wide.loc[total.sort_values(ascending=False, kind="mergesort").index]
    wide = wide.reset_index().rename(columns={"type": "类型"})
    from panvariome.sv.filter import TYPE_LABEL

    wide.insert(0, "类别", [sv_parser.class_vector([t])[0] for t in wide["类型"]])
    # 说明列 = 类型的中文全称（与在线版表格同列），表头三列都固定在前
    wide.insert(2, "说明", [TYPE_LABEL.get(str(t), str(t)) for t in wide["类型"]])
    row_total = wide[order].sum(axis=1) if order else 0
    grand = float(row_total.sum()) if order else 0.0
    wide["Total"] = row_total.astype("int64")
    wide["Pct"] = (round(100.0 * row_total / grand, 4) if grand > 0 else 0.0)
    return wide


# =============================================================================
# 基因查询
# =============================================================================
def _connect(db_path: str) -> sqlite3.Connection:
    p = Path(db_path)
    if not p.exists():
        raise PanVariomeError(f"数据库不存在：{p}")
    try:
        return sqlite3.connect(f"file:{p}?mode=ro", uri=True)
    except sqlite3.Error as exc:
        raise PanVariomeError(f"打不开数据库：{exc}") from exc


#: 命中表的展示列名。
#: `sv_query.query_genes()` 返回的是库里的原始列名（小写），而 CLI 导出 CSV 时
#: 用的是这套大写列名。GUI 跟随 CLI，保证「屏幕上看到的」和「导出的表头」一致。
HIT_DISPLAY_COLUMNS: dict[str, str] = {
    "gene": "Gene",
    "sample": "Sample",
    "chr": "Chr",
    "start": "Start",
    "end": "End",
    "type": "Type",
    "class": "Class",
    "len": "Length",
    "id": "ID",
    "n_samples": "N samples",
    "region": "Region",
}


def _display(df: pd.DataFrame | None) -> pd.DataFrame | None:
    """按 `HIT_DISPLAY_COLUMNS` 改列名；未登记列原样保留。"""
    if df is None:
        return None
    return df.rename(columns={k: v for k, v in HIT_DISPLAY_COLUMNS.items() if k in df.columns})


def query_genes(
    ctx: Any,
    *,
    db_path: str,
    genes: Sequence[str],
    flank: int = 2000,
    types: str | None = None,
    len_min: float | None = None,
    len_max: float | None = None,
    gff_path: str = "",
    shared_min: int = 1,
) -> dict[str, Any]:
    """多基因窗口查询。返回结构直接来自 `sv_query.query_genes`。

    「一个都没找到」**不抛异常**：这是正常的输入结果（基因 ID 拼错、或该基因所在
    scaffold 没有 SV 覆盖），由调用方显示成提示。只有真正的故障才抛。
    """
    ids = [g.strip() for g in genes if g and g.strip()]
    if not ids:
        raise PanVariomeError("请输入至少一个基因 ID。")

    # 注释来源：给了 GFF 就用 GFF，否则用库里导入的那套
    source = None
    if gff_path:
        from panvariome.sv.gene_source import GffGeneSource

        try:
            source = GffGeneSource(gff_path)
        except PanVariomeError:
            raise
        except Exception as exc:  # noqa: BLE001
            raise PanVariomeError(f"注释文件读取失败：{exc}") from exc
        st = source.stats()
        ctx.note(f"注释来源：{Path(gff_path).name}"
                 f"（{st['genes']} 基因 / {st['transcripts']} 转录本）")
    else:
        ctx.note("注释来源：数据库内导入的注释")

    ctx.step(0, 1, "查询中…")
    conn = _connect(db_path)
    try:
        res = sv_query.query_genes(conn, ids, flank, types, len_min, len_max,
                                   source=source)
        try:
            all_samples = sv_query.sample_names(conn)
        except sqlite3.Error:
            all_samples = None
    finally:
        conn.close()
    ctx.step(1, 1, "查询完成")
    raw_hits = res.hits

    if not res.ok and res.n_found == 0 and res.not_found:
        # 全都查不到：当作「空结果」返回，不打断用户
        ctx.note(f"{len(res.not_found)} 个基因都没有找到")
        return {
            "genes": None, "hits": None, "summary": None, "region_summary": None,
            "not_found": res.not_found, "n_genes": res.n_genes, "n_found": 0,
            "matrix": None, "matrix_wide": None,
            "stats": query_stats(payload_genes=None, hits=None,
                                 n_genes=res.n_genes, not_found=res.not_found),
        }
    if not res.ok:
        raise PanVariomeError(res.message or "查询失败")

    # 「只看出现在 ≥ N 个样本的 SV」：`n_samples` 是 query_gene 在**窗口内**
    # 按「位置+长度+类型一致」算出来的携带样本数，所以这一层用后过滤即可，
    # 不必回库再拼一次共享表。
    hits = res.hits
    summary = res.summary
    region_summary = res.region_summary
    n_shared = int(shared_min or 1)
    if n_shared > 1 and hits is not None and len(hits) and "n_samples" in hits.columns:
        before = len(hits)
        hits = hits[hits["n_samples"] >= n_shared].reset_index(drop=True)
        ctx.note(f"只保留 ≥{n_shared} 个样本共享的 SV：{before:,} → {len(hits):,} 条")
        if len(hits):
            summary, region_summary = _regroup(hits)
        else:
            summary = region_summary = None

    n_hits = 0 if hits is None else len(hits)

    # 存在/缺失矩阵：与在线版一致，用未经 shared_min 过滤的原始 hits，
    # 并传入全部样本，窗口内 0 命中的样本也要保留整列 0。
    matrix = None
    matrix_wide = None
    if raw_hits is not None and len(raw_hits):
        from panvariome.sv import matrix as sv_matrix

        try:
            matrix = sv_matrix.build_presence_matrix(
                raw_hits, gene=ids[0] if len(ids) == 1 else None,
                all_samples=all_samples)
            if matrix is not None:
                matrix_wide = sv_matrix.matrix_wide(
                    matrix, merged=len(ids) > 1, gene=ids[0] if len(ids) == 1 else None)
        except Exception as exc:  # noqa: BLE001 - 矩阵失败不该让查询整体失败
            ctx.note(f"存在/缺失矩阵生成失败：{exc}")

    ctx.note(f"查询 {res.n_genes} 个基因，找到 {res.n_found} 个；命中 {n_hits} 条")
    if res.not_found:
        ctx.note(f"未找到：{', '.join(res.not_found[:10])}")
    return {
        "genes": _genes_display(res.genes),
        "hits": _display(hits),
        "summary": summary,
        "region_summary": region_summary,
        "not_found": res.not_found,
        "n_genes": res.n_genes,
        "n_found": res.n_found,
        "matrix": matrix,
        "matrix_wide": matrix_wide,
        "stats": query_stats(payload_genes=res.genes, hits=hits,
                             n_genes=res.n_genes, not_found=res.not_found),
    }


def _regroup(hits: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """按命中表重算「样本×类型」与「区域」两张汇总（排序与 Core 一致）。

    过滤（如 ≥N 个样本）之后必须重算：直接沿用过滤前的计数，图和表的数字
    会和明细对不上 —— 这是最容易被当成「统计错了」的一类缺陷。

    入参兼容两种列名（Core 的小写 `sample/type/region` 与展示用的大写
    `Sample/Type/Region`），汇总结果统一是小写，供 Core 的绘图函数吃。
    """
    d = pd.DataFrame(hits).rename(columns={"Sample": "sample", "Type": "type",
                                           "Region": "region"})
    keys = [c for c in ("Gene", "sample", "type") if c in d.columns]
    summary = (d.groupby(keys, sort=False).size().reset_index(name="n")
               .sort_values(["Gene", "sample", "n", "type"],
                            ascending=[True, True, False, True], kind="mergesort")
               .reset_index(drop=True))
    rkeys = [c for c in ("Gene", "region") if c in d.columns]
    region = (d.groupby(rkeys, sort=False).size().reset_index(name="n")
              .sort_values(["Gene", "n"], ascending=[True, False], kind="mergesort")
              .reset_index(drop=True))
    return summary, region


def _genes_display(df: pd.DataFrame | None) -> pd.DataFrame | None:
    """基因信息表的显示列（与在线版同名同序）。

    Core 返回的是库里的列名（gene/chr/start/end/strand/length/n_cds/…），
    界面上直接摊开会变成一屏英文缩写；这里翻成中文并把三段特征数并成一列，
    与在线版「CDS 5'UTR 3'UTR = 6 / 1 / 1」的写法一致。
    """
    if df is None or len(df) == 0:
        return df
    out = df.rename(columns={
        "gene": "基因", "chr": "染色体", "start": "起点", "end": "终点",
        "strand": "链", "length": "长度 (bp)",
    })
    if {"n_cds", "n_utr5", "n_utr3"} <= set(df.columns):
        out["CDS / 5'UTR / 3'UTR"] = [
            f"{int(a or 0)} / {int(b or 0)} / {int(c or 0)}"
            for a, b, c in zip(df["n_cds"], df["n_utr5"], df["n_utr3"])
        ]
        out = out.drop(columns=["n_cds", "n_utr5", "n_utr3"])
    order = [c for c in ("基因", "染色体", "起点", "终点", "链", "长度 (bp)",
                         "CDS / 5'UTR / 3'UTR") if c in out.columns]
    return out.loc[:, order + [c for c in out.columns if c not in order]]


def query_stats(*, payload_genes: pd.DataFrame | None, hits: pd.DataFrame | None,
                n_genes: int, not_found: Sequence[str]) -> dict[str, Any]:
    """基因查询的四个汇总数字（在线版那排 KPI 卡）。

    口径逐条对应：
      · 查询基因数 = 用户提交的 ID 个数（重复的按去重后算）
      · 未查到     = 注释里压根没有的 ID
      · 有 SV 的基因 = 当前过滤条件下窗口内至少有一条命中的基因
      · SV 记录数   = 命中行数，样本数 = 这些命中涉及多少个样本
    """
    n_hit = 0 if hits is None else len(hits)
    genes_with = 0
    n_samples = 0
    if hits is not None and len(hits):
        cols = {str(c).lower(): c for c in hits.columns}
        gcol = cols.get("gene")
        scol = cols.get("sample")
        if gcol:
            genes_with = int(hits[gcol].nunique())
        if scol:
            n_samples = int(hits[scol].nunique())
    return {
        "n_genes": int(n_genes),
        "n_found": int(0 if payload_genes is None else len(payload_genes)),
        "n_not_found": int(len(not_found or [])),
        "n_genes_with_hits": genes_with,
        "n_hits": int(n_hit),
        "n_samples": n_samples,
    }


def focus_tables(hits: pd.DataFrame | None, gene: str) -> dict[str, Any]:
    """逐基因视图的两张计数表（区域分布 / 各样本计数）。

    从**已经查回来的命中表**里切片，不再回库查一次：同一份数据在同一页上换三种
    看法，结果必须完全一致，重查一次就有再次对不上的风险。
    """
    out: dict[str, Any] = {"region": None, "counts": None, "n": 0}
    if hits is None or len(hits) == 0:
        return out
    df = pd.DataFrame(hits)
    gcol = "Gene" if "Gene" in df.columns else ("gene" if "gene" in df.columns else None)
    if gcol is None:
        return out
    sub = df[df[gcol].astype(str) == str(gene)].copy()
    out["n"] = int(len(sub))
    if sub.empty:
        return out
    rcol = "Region" if "Region" in sub.columns else ("region" if "region" in sub.columns else None)
    if rcol:
        out["region"] = (sub.groupby(rcol, as_index=False).size()
                         .rename(columns={rcol: "region", "size": "n"}))
    tcol = "Type" if "Type" in sub.columns else ("type" if "type" in sub.columns else None)
    scol = "Sample" if "Sample" in sub.columns else ("sample" if "sample" in sub.columns else None)
    if tcol and scol:
        out["counts"] = (sub.groupby([scol, tcol], as_index=False).size()
                         .rename(columns={scol: "sample", tcol: "type", "size": "n"}))
    return out


def gene_focus_insdel(ctx: Any, *, db_path: str, gene: str, flank: int = 2000,
                      len_min: float = 50.0, gff_path: str = "") -> dict[str, Any]:
    """逐基因视图的 INS/DEL 真实比例轨道（复用 `sv_query.gene_insdel`）。

    这张图固定只看 INS + DEL、只吃它自己的最小长度，不受左侧筛选影响 ——
    与在线版注释一致：左栏是全局过滤，这张卡回答的是「这个基因里插删多大」。
    """
    conn = _connect(db_path)
    try:
        gi = sv_query.gene_info(conn, str(gene))
        if gi is None and gff_path:
            from panvariome.sv.gene_source import GffGeneSource

            try:
                gi = GffGeneSource(gff_path).info(str(gene))
            except Exception as exc:  # noqa: BLE001
                raise PanVariomeError(f"注释文件读取失败：{exc}") from exc
        if gi is None:
            raise PanVariomeError(f"基因不存在：{gene}")
        # 在线版 server.R 把 samples_r()（agg_sample 的样本全集）传进来，
        # 窗口内没有 INS/DEL 的样本也要留一条空泳道；CLI 的 `plot insdel`
        # 同样传了 all_samples。这里漏传会让轨道只画有事件的样本，
        # 表现为「15 个样本只剩 8 条泳道」——补齐口径与两侧一致。
        all_samples = sv_query.sample_names(conn)
        res = sv_query.gene_insdel(conn, [gi], flank=int(flank),
                                   len_min=float(len_min),
                                   all_samples=all_samples)
    finally:
        conn.close()
    if res is None:
        raise PanVariomeError(f"基因 {gene} 没有可画的 INS/DEL 轨道")
    events = res.get("events")
    n_ev = 0 if events is None else len(events)
    ctx.note(f"{gene}：INS/DEL 事件 {n_ev:,} 条")
    return {"gene": str(gene), "data": res}


# =============================================================================
# 跨样本共享 / 明细浏览（与在线版「看板」「结构变异明细」同一口径）
# =============================================================================
def sharing(ctx: Any, *, db_path: str, min_samples: int = 2,
            types: Sequence[str] | str | None = None,
            len_min: float | None = None, len_max: float | None = None,
            limit: int | None = 1000) -> dict[str, Any]:
    """共享分布直方图 + 共享 SV 表。

    这两张图/表在在线版里由建库阶段算好的 `sharing_hist` / `sv_shared` 提供 ——
    「位置 + 长度 + 类型完全一致」才算同一条 SV，逐个样本临场归并的代价太高
    （15 × 200 万条），所以这里同样只读库，不重算。
    """
    conn = _connect(db_path)
    try:
        try:
            hist = sv_query.sharing_hist(conn)
        except Exception as exc:  # noqa: BLE001 - 老库可能没有这张表
            ctx.note(f"共享分布不可用（库里没有 sharing_hist 表）：{exc}")
            hist = None
        n_total = sv_query.shared_sv_count(
            conn, min_samples=min_samples, types=types,
            len_min=len_min, len_max=len_max)
        table = sv_query.shared_sv(conn, min_samples=min_samples, types=types,
                                   len_min=len_min, len_max=len_max, limit=limit)
    finally:
        conn.close()
    ctx.note(f"共享 SV：≥{min_samples} 个样本共 {n_total:,} 条"
             + (f"（显示 {len(table):,} 行）" if limit is not None and n_total > len(table) else ""))
    # 表头与在线版一致（中文），排序与内容不变
    table = table.rename(columns={"chr": "染色体", "start": "起点", "end": "终点",
                                  "type": "类型", "len": "长度", "n_samples": "样本数"})
    return {"hist": hist, "table": table, "n_total": n_total}


#: 明细页展示的列序（与库表列一致，`Type` 提到 `ID` 前）
DETAIL_COLUMNS: tuple[str, ...] = (
    "ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB", "Type", "ID", "Parent", "DupType",
)


def detail_rows(ctx: Any, *, db_path: str, sample: str, classes: Sequence[str] | None = None,
                limit: int | None = 20000) -> dict[str, Any]:
    """读 `sv_detail` 里某个样本的比对块明细（在线版「结构变异明细」页）。

    在线版固定只给 SR（裁剪后 AL / NOTAL 一条不剩）；本地库是全量口径，
    所以这里按大类过滤：`classes` 为空 = 全部。

    排序固定 `ChrA`（NULL 最后）+ `StartA`：直接 `ORDER BY ChrA` 会把
    「B 侧未比对区」（ChrA 为空）排在最前面，用户点开只看到一屏 NOTAL，
    看起来像明细里没有结构重排。
    """
    fam = {"SR": ("SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP", "HDR"),
           "AL": ("SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL"),
           "ShV": ("SNP", "INS", "DEL", "CPG", "CPL", "TDM")}
    cls_list = [str(c) for c in (classes or [])]
    kinds: list[str] = []
    for c in cls_list:
        kinds.extend(fam.get(c, ()))
    or_parts: list[str] = []
    where = "sample = ?"
    params: list[object] = [str(sample)]
    if kinds:
        or_parts.append("Type IN (" + ", ".join("?" for _ in kinds) + ")")
        params.extend(kinds)
    if "NOTAL" in cls_list:
        or_parts.append("Type = 'NOTAL'")
    if or_parts:
        where += " AND (" + " OR ".join(or_parts) + ")"

    conn = _connect(db_path)
    try:
        total = conn.execute(f"SELECT COUNT(*) FROM sv_detail WHERE {where}",
                             params).fetchone()[0]
        by_class = None
        try:
            counts = pd.read_sql_query(
                "SELECT Type, COUNT(*) AS n FROM sv_detail WHERE sample = ? "
                "GROUP BY Type", conn, params=[str(sample)])
            if len(counts):
                counts["class"] = sv_parser.class_vector(counts["Type"])
                by_class = (counts.groupby("class", as_index=False)["n"].sum()
                            .sort_values("n", ascending=False).reset_index(drop=True))
        except Exception:  # noqa: BLE001
            by_class = None
        cols = ", ".join(DETAIL_COLUMNS)
        sql = (f"SELECT {cols} FROM sv_detail WHERE {where} "
               "ORDER BY (ChrA IS NULL), ChrA, StartA")
        sql_params = list(params)
        if limit is not None:
            sql += " LIMIT ?"
            sql_params.append(int(limit))
        df = pd.read_sql_query(sql, conn, params=sql_params)
    finally:
        conn.close()
    ctx.note(f"{sample}：明细 {total:,} 条"
             + (f"，显示前 {len(df):,} 条" if total > len(df) else ""))
    return {"rows": df, "n_total": int(total), "by_class": by_class, "sample": sample}


def db_overview(ctx: Any, *, db_path: str) -> dict[str, Any]:
    """读库的 meta 与各表行数，供首页「当前数据」卡片使用。"""
    from panvariome.core import database as sv_database

    info = sv_database.db_summary(Path(db_path))
    meta = info.get("meta") or {}
    counts = info.get("counts") or {}
    return {
        "path": str(info.get("path", db_path)),
        "size_mb": info.get("size_mb"),
        "meta": meta,
        "counts": counts,
        "n_tables": len(info.get("tables") or []),
        "problems": list(info.get("problems") or []),
    }


# =============================================================================
# Module B（同源鉴定）工具状态
# =============================================================================
#: Module B 依赖的外部工具：(可执行名, 套件, 用途)
B_TOOLS: tuple[tuple[str, str, str], ...] = (
    ("blastp", "BLAST+", "通路 RBH、序列家族检索"),
    ("makeblastdb", "BLAST+", "建蛋白库"),
    ("diamond", "DIAMOND", "可选：更快的 RBH 实现"),
    ("hmmsearch", "HMMER", "Pfam 结构域检索"),
    ("hmmpress", "HMMER", "模型库打包（多模型时用）"),
    ("hmmbuild", "HMMER", "自建模型（二期）"),
    ("mafft", "MAFFT", "基因树前置：多序列比对"),
    ("famsa", "FAMSA", "基因树前置：多序列比对（可选）"),
    ("iqtree", "IQ-TREE", "基因树证据（优先 iqtree2）"),
    ("mcscanx", "MCScanX", "共线性证据（synteny）"),
)

#: 不在 PATH 上的常见安装目录（与 integrations/blast.py 的兜底目录保持一致）
_TOOL_EXTRA_DIRS: tuple[str, ...] = (
    r"C:/Program Files/TBtools/bin",
    r"D:/syri/tools/windows/hmmer/bin",
)


def b_tool_status(ctx: Any) -> pd.DataFrame:
    """探测 Module B 需要的外部工具。

    **必须复用 `blast.status()` / `hmmer.status()`**，不能自己用 `probe.locate`：
    后者只查 PATH 与环境变量，而这两个模块还有 TBtools 等兜底目录、且会带正确
    的版本参数（BLAST+ 认 `-version`、HMMER 认 `-h`，用 `--version` 只会拿到 USAGE /
    Failed to parse command line）。P9.1 联调时这两种假象都真实出现过。
    """
    from panvariome.integrations import (
        blast, diamond, famsa, hmmer, iqtree, mafft, mcscanx,
    )

    records: dict[str, dict[str, object]] = {}
    records.update(blast.status())
    records.update(hmmer.status())

    # 已接入 runner 的工具统一复用集成模块状态，避免 doctor / 实际执行口径分叉。
    records["diamond"] = diamond.status()
    records["mafft"] = mafft.status()
    records["famsa"] = famsa.status()
    records["iqtree"] = iqtree.status()
    records["mcscanx"] = mcscanx.status()

    rows = []
    for exe_name, group, purpose in B_TOOLS:
        rec = records.get(exe_name) or {}
        found = bool(rec.get("found"))
        # MCScanX 没有版本命令，status() 里带 version_note；这里如实显示，
        # 不让界面写一个「未知」误导成探测失败。
        version = rec.get("version") or rec.get("version_note") or "未知"
        rows.append({
            "工具": exe_name,
            "套件": group,
            "用途": purpose,
            "状态": "可用" if found else "未找到",
            "版本": str(version) if found else "",
            "路径": str(rec.get("path") or "") if found else "",
        })
    n_ok = sum(1 for r in rows if r["状态"] == "可用")
    ctx.note(f"Module B 工具：{n_ok}/{len(rows)} 可用")
    return pd.DataFrame(rows)




# =============================================================================
# 基因结构投影（Module A · B5）
# =============================================================================
def structure_figure(
    ctx: Any,
    *,
    db_path: str,
    gene: str,
    flank: int = 2000,
    samples: str = "",
    diff_min: float = 50.0,
    max_rows: int = 12,
    gff_path: str = "",
):
    """生成「基因结构跨材料投影」图。

    完全复用 Core：`sv_query.gene_structure()` 算投影几何，
    `visualization.genome.structure_geometry/plot_gene_structure` 作图。
    GUI 不参与任何坐标换算。
    """
    import dataclasses

    from panvariome.sv import query as sv_query
    from panvariome.visualization import genome as viz_genome

    gid = (gene or "").strip()
    if not gid:
        raise PanVariomeError("请先填写基因 ID。")

    # 有 GFF 就画「基因模型」：坐标与外显子全部来自用户注释，不需要库里有这套注释
    if gff_path:
        from panvariome.gui import charts
        from panvariome.sv.gene_source import GffGeneSource

        src = GffGeneSource(gff_path)
        model = src.model(gid)
        if model is None:
            tips = src.search(gid[:8], 3)
            hint = f"；相近的基因：{'、'.join(tips)}" if tips else ""
            raise PanVariomeError(f"GFF 里找不到基因：{gid}{hint}")
        ctx.step(0, 1, "绘制基因模型…")
        fig = charts.gene_model_figure(model)
        ctx.step(1, 1, "完成")
        return {"figure": fig, "gene": model["gene"], "n_row": len(model["transcripts"]),
                "mode": "model"}

    conn = _connect(db_path)
    try:
        info = sv_query.gene_info(conn, gid) if hasattr(sv_query, "gene_info") else None
        if info is None:
            hit = conn.execute(
                "SELECT gene, chr, start, end, strand FROM gene WHERE gene = ?",
                (gid,)).fetchone()
            if hit is None:
                raise PanVariomeError(f"基因不存在：{gid}")
            info = {"gene": hit[0], "chr": hit[1], "start": hit[2],
                    "end": hit[3], "strand": hit[4]}
        ctx.step(0, 1, "计算结构投影…")
        st = sv_query.gene_structure(conn, info, flank=flank)
    finally:
        conn.close()

    if st is None:
        raise PanVariomeError(f"基因 {gid} 无法生成结构数据")
    # Core 的作图函数吃 dict（CLI 里同样是 asdict 之后再传）
    data = dataclasses.asdict(st)
    pick = [s.strip() for s in samples.split(",") if s.strip()] or None
    geo = viz_genome.structure_geometry(
        data, samples=pick, ref_name="REF", diff_min=diff_min, max_rows=max_rows)
    if geo is None:
        raise PanVariomeError("该窗口内没有可投影的比对块（可放宽侧翼后重试）")
    fig = viz_genome.plot_gene_structure(
        data, samples=pick, diff_min=diff_min, max_rows=max_rows, ref_name="REF")
    ctx.step(1, 1, "完成")
    return {"figure": fig, "gene": gid, "n_row": int(geo.get("n_row", 1))}


# =============================================================================
# 注释文件探查（用户上传 GFF）
# =============================================================================
def describe_gff(ctx: Any, *, path: str) -> dict[str, Any]:
    """解析一份 GFF3/GTF 并返回概况。

    单独成一个后台任务：真实注释动辄上百 MB，在主线程解析会让界面卡住数秒，
    用户会以为程序死了。
    """
    from panvariome.sv.gene_source import GffGeneSource

    f = Path(str(path or ""))
    if not f.is_file():
        raise PanVariomeError(f"GFF 注释不存在：{f}")
    if f.stat().st_size == 0:
        raise PanVariomeError(f"GFF 注释是空文件：{f}")
    ctx.step(0, 1, f"解析 {f.name}…")
    src = GffGeneSource(f)
    st = src.stats()
    ctx.step(1, 1, "解析完成")
    genes = sorted(src.genes)
    return {
        "path": str(f),
        "stats": st,
        "sample": genes[:5],
        "chroms": sorted({g.chr for g in src.genes.values()})[:10],
    }

"""SV 容差合并与 0/1 presence–absence 矩阵。

R 源：
* `R/query.R::gb_sv_presence_matrix`（本地版）—— 合并规则；
* `D:/syri/syri_online/R/gb_shared.R::sv_matrix_wide` —— 宽表与 CSV（0/1、不截断）；
* `D:/syri/syri_online/R/gb_plot.R::gb_plot_sv_matrix` —— 两个页签的行序与截断。

合并判据（单链聚类 + 并查集）：同一 `Gene`、同一 `chr`、同一 `type`，且
`|起点差| ≤ pos_tol`、`|终点差| ≤ pos_tol`、`|长度差| ≤ len_tol` 三者同时满足。

**两套「共享」不是一回事**，不可混用：
* 本模块的簇 = 容差合并（允许几十 bp 偏差），是画图用的；
* `sv_shared` 表 = 位置/长度/类型**严格相等**，是统计「多少条 SV 被多个样本共享」用的。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd

from panvariome.core.models import CLUSTER_COLUMNS
from panvariome.sv.filter import MATRIX_MAX_ROWS
from panvariome.sv.query import sort_sample_names

#: 容差合并默认值（bp），与 UI 默认 `merge_pos_tol` / `merge_len_tol` 一致
DEFAULT_POS_TOL: int = 100
DEFAULT_LEN_TOL: int = 100

#: 矩阵长表列顺序（`gb_sv_presence_matrix` 的 mat）
MAT_COLUMNS: tuple[str, ...] = ("Gene", "cl", "sample", "sv_ord", "label")

#: 簇表列顺序（svs）
SVS_COLUMNS: tuple[str, ...] = CLUSTER_COLUMNS


@dataclass(slots=True)
class MatrixResult:
    """`gb_sv_presence_matrix()` 的返回结构。

    `mat` 只含「存在」的条目（Gene/cl/sample/sv_ord/label），`svs` 每个簇一行。
    """

    mat: pd.DataFrame
    svs: pd.DataFrame
    n_sv: int
    all_samples: list[str]

    def carriers(self) -> pd.DataFrame:
        """每个簇被多少样本携带（`gb_plot_sv_matrix(merged=TRUE)` 的排序依据）。"""
        out = self.svs.copy()
        if self.mat is None or self.mat.empty:
            out["n_carrier"] = 0
            return out
        cnt = (
            self.mat.groupby(["Gene", "sv_ord"], sort=False)["sample"]
            .nunique()
            .rename("n_carrier")
            .reset_index()
        )
        out = out.merge(cnt, on=["Gene", "sv_ord"], how="left")
        out["n_carrier"] = out["n_carrier"].fillna(0).astype(int)
        return out


def _fmt_int(value: float | int) -> str:
    """R `format(x, big.mark=",", trim=TRUE)` 的等价物（只用于行标签）。"""
    return f"{int(value):,}"


def build_presence_matrix(
    hits: pd.DataFrame | None,
    pos_tol: int = DEFAULT_POS_TOL,
    len_tol: int = DEFAULT_LEN_TOL,
    all_samples: Sequence[str] | None = None,
    gene: str | None = None,
) -> MatrixResult | None:
    """把窗口内的 SV 按容差合并成簇，返回簇 × 样本的 0/1 长表（`gb_sv_presence_matrix`）。

    扫描方式与 R 版 for/while 循环一致：先按 `(Gene, chr, type, start)` 排序，对每个 i
    只在 `start[j] - start[i] <= pos_tol` 的邻居里找可连边的 j（链式传递，但不会因为
    传递而跨过 `pos_tol` 的起点间隔）。

    `hits` 需要 `Gene` 列（多基因查询的结果自带）；单基因查询结果没有时用 `gene` 补。
    """
    if hits is None or len(hits) == 0:
        return None
    if "Gene" not in hits.columns:
        if gene is None:
            raise ValueError("build_presence_matrix: hits 缺 Gene 列，且未提供 gene 参数")
        hits = hits.copy()
        hits.insert(0, "Gene", str(gene))

    pos_tol = max(0, int(pos_tol))
    len_tol = max(0, int(len_tol))

    d = hits.copy()
    d["Gene"] = d["Gene"].astype(str)
    d["chr"] = d["chr"].astype(str)
    d["type"] = d["type"].astype(str)
    d["start"] = d["start"].astype("int64")
    d["end"] = d["end"].astype("int64")
    d["len"] = d["len"].astype("float64")
    d = d.sort_values(["Gene", "chr", "type", "start"], kind="mergesort").reset_index(drop=True)

    n = len(d)
    parent = list(range(n))
    rank = [0] * n

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]     # 路径减半，与 R 的 find 一致
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if rank[ra] < rank[rb]:
            parent[ra] = rb
        elif rank[ra] > rank[rb]:
            parent[rb] = ra
        else:
            parent[rb] = ra
            rank[ra] += 1

    starts_all = d["start"].to_numpy(dtype="int64")
    ends_all = d["end"].to_numpy(dtype="int64")
    lens_all = d["len"].to_numpy(dtype="float64")

    for _, idx in d.groupby(["Gene", "chr", "type"], sort=False).indices.items():
        pos = np.asarray(idx)
        st = starts_all[pos]
        en = ends_all[pos]
        ln = lens_all[pos]
        for i in range(len(pos)):
            hi = int(np.searchsorted(st, st[i] + pos_tol, side="right"))
            if hi <= i + 1:
                continue
            js = np.arange(i + 1, hi)
            ok = (np.abs(en[js] - en[i]) <= pos_tol) & (np.abs(ln[js] - ln[i]) <= len_tol)
            for j in js[ok]:
                union(int(pos[i]), int(pos[j]))

    d["cl"] = [find(i) + 1 for i in range(n)]

    # 簇代表坐标：中位数（`as.integer()` 向零截断），类型取簇内第一条
    reps = (
        d.groupby(["Gene", "chr", "cl"], sort=False)
        .agg(start=("start", "median"), end=("end", "median"), type=("type", "first"))
        .reset_index()
    )
    reps["start"] = reps["start"].map(lambda x: int(np.trunc(x)))
    reps["end"] = reps["end"].map(lambda x: int(np.trunc(x)))
    reps = reps.sort_values(["Gene", "chr", "start", "end", "type"], kind="mergesort")
    reps = reps.reset_index(drop=True)
    reps["sv_ord"] = reps.groupby("Gene", sort=False).cumcount() + 1
    reps["label"] = [
        f"{t} {_fmt_int(s)}\u2013{_fmt_int(e)}"
        for t, s, e in zip(reps["type"], reps["start"], reps["end"])
    ]
    svs = reps.loc[:, list(SVS_COLUMNS)]

    mat = d.loc[:, ["Gene", "cl", "sample"]].drop_duplicates()
    mat = mat.merge(svs[["Gene", "cl", "sv_ord", "label"]], on=["Gene", "cl"], how="left")
    mat = mat.sort_values(["Gene", "cl"], kind="mergesort").reset_index(drop=True)
    mat = mat.loc[:, list(MAT_COLUMNS)]

    if all_samples is None:
        # 与 UI 的样本全集同一套排序（大小写不敏感），否则默认列序会和传入全集时不同
        samples = sort_sample_names(mat["sample"].astype(str).tolist())
    else:
        samples = [str(s) for s in all_samples]

    return MatrixResult(mat=mat, svs=svs, n_sv=len(svs), all_samples=samples)


def matrix_wide(
    m: MatrixResult | None,
    *,
    merged: bool = True,
    gene: str | None = None,
) -> pd.DataFrame | None:
    """簇 × 样本的 0/1 宽表（`sv_matrix_wide`）：列 = `Gene, SV, <样本…>`。

    * `merged=True`：全部基因，按 `(Gene, sv_ord)` 排序（CSV 口径，**不截断**）；
    * `merged=False`：只保留 `gene` 指定的那个基因（未指定则保留全部）。

    0/1 而不是 Present/Absent：表格里一眼是数字矩阵，CSV 直接能 `rowSums`。
    """
    if m is None or m.svs is None or len(m.svs) == 0:
        return None
    samples = [str(s) for s in m.all_samples]

    base = m.svs.loc[:, ["Gene", "sv_ord", "label"]].reset_index(drop=True)
    if len(samples) == 0:
        grid = base.copy()
        grid["sample"] = ""
    else:
        grid = base.loc[base.index.repeat(len(samples))].reset_index(drop=True)
        grid["sample"] = np.tile(np.asarray(samples, dtype=object), len(base))

    present = m.mat.loc[:, ["Gene", "sv_ord", "sample"]].drop_duplicates()
    present["present"] = 1
    grid = grid.merge(present, on=["Gene", "sv_ord", "sample"], how="left")
    grid["present"] = grid["present"].fillna(0).astype(int)

    wide = grid.pivot_table(
        index=["Gene", "sv_ord", "label"], columns="sample", values="present",
        fill_value=0, aggfunc="max",
    )
    # 列顺序跟 R 版 `dcast()` 一致：**按字符码位排序**（`EXpress617` 在 `darmor` 之前）。
    # 注意这跟画图 x 轴的顺序（`all_samples`，大小写不敏感）不是一回事，R 版本身
    # 就是两套：图按 all_samples 排、表与 CSV 按 dcast 排，两边都有用户在依赖。
    wide = wide.reindex(columns=sorted({str(x) for x in samples}), fill_value=0)
    wide = wide.reset_index()
    wide = wide.sort_values(["Gene", "sv_ord"], kind="mergesort").reset_index(drop=True)
    wide = wide.drop(columns="sv_ord").rename(columns={"label": "SV"})

    if not merged and gene is not None:
        wide = wide.loc[wide["Gene"].astype(str) == str(gene)].reset_index(drop=True)

    for c in samples:
        wide[c] = wide[c].astype(int)
    return wide


def focus_gene(m: MatrixResult | None, selected: str | None) -> str | None:
    """「按基因」页签的下拉取值（`sv_matrix_gene_sel`）：选项来自矩阵里的基因。

    选中项在选项缩水（换过滤条件）后可能已不存在，此时退回第一个。
    """
    if m is None or m.svs is None or len(m.svs) == 0:
        return None
    choices = list(dict.fromkeys(m.svs["Gene"].astype(str)))
    if not choices:
        return None
    sel = "" if selected is None else str(selected)
    if not sel or sel not in choices:
        sel = choices[0]
    return sel


def view_rows(
    m: MatrixResult | None,
    *,
    merged: bool = True,
    gene: str | None = None,
    max_rows: int = MATRIX_MAX_ROWS,
) -> dict[str, object] | None:
    """画图用的行选取与网格（`gb_plot_sv_matrix` 的两个分支）。

    返回值：`svs`（已截断、带 `n_carrier` / `y_lab`）、`grid`（长表，present 0/1）、
    `dropped`（被省略的 SV 行数）、`n_all_sv`、`n_gene`、`gene`（单基因视图的选中基因）。

    与 R 版的对应关系：
    * `merged=True`：按携带样本数降序、再按 `(Gene, sv_ord)` 升序，封顶 `max_rows`；
    * `merged=False`：单基因视图先筛基因，再按 `sv_ord` 封顶 `max_rows`；
      多基因时按基因预算挑（`gb_facet_pick`），这里只做单基因分支 + 全基因分支。
    """
    if m is None or m.svs is None or len(m.svs) == 0:
        return None
    max_rows = max(1, int(max_rows))
    svs = m.svs.copy()
    mat = m.mat.copy()
    merged = bool(merged)

    gene_sel: str | None = None
    if not merged and gene is not None and str(gene) in set(svs["Gene"].astype(str)):
        gene_sel = str(gene)
        svs = svs.loc[svs["Gene"].astype(str) == gene_sel].reset_index(drop=True)
        mat = mat.loc[mat["Gene"].astype(str) == gene_sel].reset_index(drop=True)

    n_gene = int(svs["Gene"].nunique())
    n_all_sv = len(svs)
    dropped = 0

    if merged:
        carr = (
            mat.groupby(["Gene", "sv_ord"], sort=False)["sample"]
            .nunique().rename("n_carrier").reset_index()
        )
        svs = svs.merge(carr, on=["Gene", "sv_ord"], how="left")
        svs["n_carrier"] = svs["n_carrier"].fillna(0).astype(int)
        svs = svs.sort_values(
            ["n_carrier", "Gene", "sv_ord"], ascending=[False, True, True], kind="mergesort"
        ).reset_index(drop=True)
        if len(svs) > max_rows:
            dropped = len(svs) - max_rows
            svs = svs.iloc[:max_rows].reset_index(drop=True)
        mat = mat.merge(svs[["Gene", "sv_ord"]], on=["Gene", "sv_ord"], how="inner")
        svs["y_lab"] = (
            svs["Gene"].astype(str) + "  " + svs["label"].astype(str)
            if n_gene > 1 else svs["label"].astype(str)
        )
    else:
        if n_gene == 1 and len(svs) > max_rows:
            svs = svs.sort_values("sv_ord", kind="mergesort").reset_index(drop=True)
            dropped = len(svs) - max_rows
            svs = svs.iloc[:max_rows].reset_index(drop=True)
            mat = mat.merge(svs[["Gene", "sv_ord"]], on=["Gene", "sv_ord"], how="inner")
        svs["y_lab"] = svs["label"].astype(str)

    samples = [str(s) for s in m.all_samples]
    base = svs.loc[:, ["Gene", "sv_ord", "y_lab"]].reset_index(drop=True)
    if len(samples):
        grid = base.loc[base.index.repeat(len(samples))].reset_index(drop=True)
        grid["sample"] = np.tile(np.asarray(samples, dtype=object), len(base))
    else:
        grid = base.copy()
        grid["sample"] = ""
    pres = mat.loc[:, ["Gene", "sv_ord", "sample"]].drop_duplicates()
    pres["present"] = 1
    grid = grid.merge(pres, on=["Gene", "sv_ord", "sample"], how="left")
    grid["present"] = grid["present"].fillna(0).astype(int)

    return {
        "svs": svs, "grid": grid, "dropped": dropped, "n_all_sv": n_all_sv,
        "n_gene": n_gene, "gene": gene_sel, "max_rows": max_rows,
    }


__all__ = [
    "DEFAULT_POS_TOL", "DEFAULT_LEN_TOL", "MAT_COLUMNS", "SVS_COLUMNS",
    "MatrixResult", "build_presence_matrix", "matrix_wide", "focus_gene", "view_rows",
]

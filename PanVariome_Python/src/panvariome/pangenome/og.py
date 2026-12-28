"""泛基因组主线的确定性统计：五类划分、分类汇总、Core–Pan 累积曲线。

R 源：`R/pg_utils.R`（`classify_occupancy` / `pan_classification` / `class_summary` /
`per_genome_class_counts` / `pan_accumulation` / `summarise_curve` / `curve_to_long`）。

五类阈值的完整口径（照 R 版原文逐条对上，别自己重新定义）
----------------------------------------------------------
设 `n` = 基因组数，`occ` = 该 OG 出现在几个基因组里：

| 类 | 条件 |
|---|---|
| Core | `occ >= n` |
| Soft-core | `occ == n - 1`，且 `softcore=True` 且 `n >= 2` |
| Shell | `shell_min <= occ <= upper`，`upper = n-2`（开软核）或 `n-1`（关软核） |
| Cloud | `occ == 2` |
| Private | `occ == 1` |
| 兜底 | 以上都不满足 → 也归 Shell（例如 `shell_min` 取得很大时） |

判定是**自上而下、先到先得**的：`occ == 2` 且 `shell_min == 2` 的 OG 会落在 Shell
而不是 Cloud —— 顺序不能换。

随机性
------
`pan_accumulation()` 在 R 里用 `set.seed()+sample.int()` 抽基因组顺序，Python 用
`numpy.random.default_rng()`。**两边置换序列不同**，所以累积曲线只比结构性质
（Pan 单调不减、Core 单调不增、末点等于全矩阵的 Pan/Core），不比逐点数值。
`summarise_curve()` 是确定性的，可以逐值比。
"""

from __future__ import annotations

from typing import Callable, Sequence

import numpy as np
import pandas as pd

#: 五类名称与顺序（`CLASS_LEVELS`）
CLASS_LEVELS: tuple[str, ...] = ("Core", "Soft-core", "Shell", "Cloud", "Private")

#: 五类配色（`CLASS_COLORS`，与 R 版同一套色号）
CLASS_COLORS: dict[str, str] = {
    "Core": "#E64B35",
    "Soft-core": "#F39B7F",
    "Shell": "#4DBBD5",
    "Cloud": "#00A087",
    "Private": "#3C5488",
}

#: 累积曲线里两条线的显示名（`curve_to_long`）
CURVE_TYPES: tuple[str, str] = ("Pan genome", "Core genome")

#: 累积曲线分位区间
CURVE_PROBS: tuple[float, float] = (0.025, 0.975)


def _as_matrix(mat: pd.DataFrame | np.ndarray) -> pd.DataFrame:
    """接受 DataFrame 或 2D ndarray（后者列名取 0..n-1）。"""
    if isinstance(mat, pd.DataFrame):
        return mat
    arr = np.atleast_2d(np.asarray(mat, dtype="float64"))
    return pd.DataFrame(arr, columns=[str(i) for i in range(arr.shape[1])])


def classify_occupancy(
    occ: Sequence[float] | np.ndarray,
    n_genomes: int,
    softcore: bool = True,
    shell_min: int = 3,
) -> pd.Categorical:
    """occupancy（出现在几个基因组）-> Core / Soft-core / Shell / Cloud / Private。

    返回带固定类别顺序的 `Categorical`，这样 `value_counts()` 能列出 0 计数的类。

    `occ` 含 NaN 时（只在读历史 `og.txt` 且该格缺失时出现）不匹配任何规则，
    落到最后的兜底 Shell —— R 版遇到这种输入会因「下标赋值含 NA」直接报错，
    这里选择给一个确定的结果而不是崩掉。
    """
    o = np.atleast_1d(np.asarray(occ, dtype="float64"))
    n = float(n_genomes)
    upper = n - 2.0 if softcore else n - 1.0

    out = np.empty(o.size, dtype=object)
    out[:] = None
    taken = np.zeros(o.size, dtype=bool)

    def _put(mask: np.ndarray, label: str) -> None:
        m = mask & ~taken
        out[m] = label
        taken[m] = True

    _put(o >= n, "Core")
    if softcore and n >= 2:
        _put(o == n - 1.0, "Soft-core")
    if upper >= shell_min:
        _put((o >= float(shell_min)) & (o <= upper), "Shell")
    _put(o == 2.0, "Cloud")
    _put(o == 1.0, "Private")
    out[~taken] = "Shell"

    return pd.Categorical(out, categories=list(CLASS_LEVELS))


def pan_classification(
    mat: pd.DataFrame | np.ndarray,
    softcore: bool = True,
    shell_min: int = 3,
) -> pd.DataFrame:
    """主分类表：每行一个 OG 的 `Occupancy` / `Class` / `TotalCN`。

    `Occupancy` 用 `mat > 0` 数非零列，`TotalCN` 是拷贝数之和（缺失按 0 计）。
    """
    m = _as_matrix(mat)
    vals = m.to_numpy(dtype="float64")
    occ = (vals > 0).sum(axis=1).astype("float64")
    # R: rowSums(mat > 0) 遇到 NA 会给 NA（不像 na.rm=TRUE 那样忽略）
    if np.isnan(vals).any():
        occ[np.isnan(vals).any(axis=1)] = np.nan
    total = np.nansum(vals, axis=1)

    return pd.DataFrame({
        "Orthogroup": m.index.astype(str).to_numpy(),
        "Occupancy": pd.array(occ, dtype="Int64"),
        "Class": classify_occupancy(occ, m.shape[1], softcore, shell_min),
        "TotalCN": pd.array(np.rint(total).astype("int64"), dtype="Int64"),
    })


def class_summary(pan_df: pd.DataFrame) -> pd.DataFrame:
    """五类统计汇总（含百分比）。**恒为 5 行**，即使某类计数为 0。

    R 版 `table()` 作用在 factor 上会补齐所有 level；这条不能省 —— 堆叠柱状图
    与分类饼图都按这张表的行往下游走。
    """
    cls = pd.Categorical(pan_df["Class"].astype(object), categories=list(CLASS_LEVELS))
    counts = (pd.Series(cls).value_counts(sort=False)
              .reindex(list(CLASS_LEVELS), fill_value=0))
    n = counts.to_numpy(dtype="float64")
    tot = n.sum()
    return pd.DataFrame({
        "Class": pd.Categorical(list(CLASS_LEVELS), categories=list(CLASS_LEVELS)),
        "n": n.astype("int64"),
        "percentage": (n / tot * 100.0) if tot else np.zeros_like(n),
    })


def gene_summary(pan_df: pd.DataFrame) -> pd.DataFrame:
    """五类基因拷贝数汇总（按 TotalCN）。

    返回结构与 class_summary() 相同：Class / n / percentage。
    其中 n 表示该类所有 OG 的 TotalCN 之和，不是 OG 行数。
    """
    cls = pd.Categorical(pan_df["Class"].astype(object), categories=list(CLASS_LEVELS))
    total = pd.to_numeric(pan_df["TotalCN"], errors="coerce").fillna(0.0)
    counts = (
        total.groupby(cls, observed=False)
        .sum()
        .reindex(list(CLASS_LEVELS), fill_value=0.0)
    )
    n = counts.to_numpy(dtype="float64")
    grand = n.sum()
    return pd.DataFrame({
        "Class": pd.Categorical(list(CLASS_LEVELS), categories=list(CLASS_LEVELS)),
        "n": np.rint(n).astype("int64"),
        "percentage": (n / grand * 100.0) if grand else np.zeros_like(n),
    })


def per_genome_class_counts(
    mat: pd.DataFrame | np.ndarray, pan_df: pd.DataFrame
) -> pd.DataFrame:
    """每个基因组里各类 OG 的数量（堆叠柱状图用）。

    `pan_df` 的行必须与 `mat` 的行一一对应（R 版注释：「`pan_df$Class` 与 `mat`
    的行顺序一致」）。这里先按 `Orthogroup` 对齐、对不上再退回按位置，
    避免上游排过序时静默错位。
    """
    m = _as_matrix(mat)
    if "Orthogroup" in pan_df.columns:
        cls_s = pan_df.set_index(pan_df["Orthogroup"].astype(str))["Class"]
        cls_s = cls_s.reindex(m.index.astype(str))
        cls_vals = cls_s.to_numpy(dtype=object)
    else:
        cls_vals = pan_df["Class"].to_numpy(dtype=object)

    rows: list[dict[str, object]] = []
    for g in m.columns:
        col = m[g].to_numpy(dtype="float64")
        present = ~np.isnan(col) & (col > 0)
        for k in CLASS_LEVELS:
            mask = cls_vals == k
            rows.append({
                "Genome": g,
                "Class": k,
                "OG_number": int(np.sum(present & mask)),
                "Gene_number": int(np.rint(np.nansum(
                    np.where(present, col, 0.0)[mask]
                ))),
            })

    out = pd.DataFrame(rows)
    out["Class"] = pd.Categorical(out["Class"], categories=list(CLASS_LEVELS))
    return out


def heatmap_order(
    mat: pd.DataFrame | np.ndarray,
    pan_df: pd.DataFrame,
    max_og: int = 400,
) -> list[str]:
    """拷贝数热图的列顺序与抽样（R `plot_heatmap` 的 `ord` / `idx`）。

    R 原文：

    ```r
    ord <- order(pan_df$Class, -occ, pan_df$Orthogroup)
    if (length(idx) > max_og) idx <- idx[round(seq(1, length(idx), length.out = max_og))]
    ```

    即先按五类的层级顺序（Core → Soft-core → Shell → Cloud → Private）、
    同类内按 occupancy 降序、再按 OG ID 升序；超过 `max_og` 时**等间距抽样**，
    这样各类别的比例保持不变（不是截断前 N 行）。

    返回抽样后的 OG ID 列表（顺序即热图列顺序）。
    """
    m = _as_matrix(mat)
    ids = m.index.astype(str).to_numpy()
    n = len(ids)
    if n == 0:
        return []

    # 按 Orthogroup 对齐 pan_df；对不上的行给 NaN（排序时排在最后）
    aligned = pd.DataFrame({"Orthogroup": ids})
    cols = ["Occupancy", "Class"]
    if all(c in pan_df.columns for c in cols):
        aligned = aligned.merge(
            pan_df.loc[:, ["Orthogroup", *cols]].assign(
                Orthogroup=lambda d: d["Orthogroup"].astype(str)),
            on="Orthogroup", how="left")
    else:
        aligned["Occupancy"] = np.nan
        aligned["Class"] = None

    code = pd.Categorical(aligned["Class"].astype(object),
                          categories=list(CLASS_LEVELS)).codes
    code = np.where(code < 0, len(CLASS_LEVELS), code).astype("int64")
    occ = pd.to_numeric(aligned["Occupancy"], errors="coerce").to_numpy(dtype="float64")
    neg_occ = -np.where(np.isnan(occ), np.inf, occ)

    ord_idx = np.lexsort((ids, neg_occ, code))
    if len(ord_idx) > int(max_og) > 0:
        picks = np.round(np.linspace(0, len(ord_idx) - 1, int(max_og))).astype("int64")
        ord_idx = ord_idx[picks]
    return [str(x) for x in ids[ord_idx]]


def pan_accumulation(
    mat: pd.DataFrame | np.ndarray,
    n_perm: int = 100,
    seed: int = 123,
    progress: Callable[[float], None] | None = None,
) -> pd.DataFrame:
    """随机置换基因组加入顺序，重复 `n_perm` 次，记录 Pan / Core 随基因组数的变化。

    每个置换里 `Pan[i]` = 前 i 个基因组的并集大小，`Core[i]` = 前 i 个基因组**共有**
    的 OG 数（`run == i`）。R 版用 `set.seed()+sample.int()`，Python 用
    `default_rng()`，**置换序列不同**，所以只比结构不比逐点。
    """
    m = _as_matrix(mat)
    vals = m.to_numpy(dtype="float64")
    present = (vals > 0) & ~np.isnan(vals)
    n_row, n = present.shape
    if n == 0 or n_row == 0 or n_perm <= 0:
        return pd.DataFrame(columns=["Replicate", "n_genomes", "Pan", "Core"])

    rng = np.random.default_rng(seed)
    frames: list[pd.DataFrame] = []
    for r in range(1, int(n_perm) + 1):
        order = rng.permutation(n)
        run = np.zeros(n_row, dtype="int32")
        pan = np.zeros(n, dtype="int64")
        core = np.zeros(n, dtype="int64")
        for i in range(n):
            run += present[:, order[i]]
            pan[i] = int(np.count_nonzero(run > 0))
            core[i] = int(np.count_nonzero(run == i + 1))
        frames.append(pd.DataFrame({
            "Replicate": r,
            "n_genomes": np.arange(1, n + 1, dtype="int64"),
            "Pan": pan,
            "Core": core,
        }))
        if progress is not None:
            progress(r / float(n_perm))

    return pd.concat(frames, ignore_index=True)


def summarise_curve(curve_df: pd.DataFrame) -> pd.DataFrame:
    """累积曲线汇总成 mean + 95% 分位区间（R 的 `quantile()` 默认 type 7）。"""
    if curve_df is None or len(curve_df) == 0:
        return pd.DataFrame(columns=["n_genomes", "Pan_mean", "Pan_lo", "Pan_hi",
                                     "Core_mean", "Core_lo", "Core_hi"])
    lo_p, hi_p = CURVE_PROBS
    rows: list[dict[str, float]] = []
    for i in sorted(pd.unique(curve_df["n_genomes"]).tolist()):
        d = curve_df.loc[curve_df["n_genomes"] == i]
        pan = d["Pan"].to_numpy(dtype="float64")
        core = d["Core"].to_numpy(dtype="float64")
        rows.append({
            "n_genomes": int(i),
            "Pan_mean": float(pan.mean()),
            "Pan_lo": float(np.quantile(pan, lo_p, method="linear")),
            "Pan_hi": float(np.quantile(pan, hi_p, method="linear")),
            "Core_mean": float(core.mean()),
            "Core_lo": float(np.quantile(core, lo_p, method="linear")),
            "Core_hi": float(np.quantile(core, hi_p, method="linear")),
        })
    return pd.DataFrame(rows)


def curve_to_long(curve_sum: pd.DataFrame) -> pd.DataFrame:
    """汇总表 -> 长格式（供绘图使用）：先 Pan 后 Core。"""
    pan = pd.DataFrame({
        "n_genomes": curve_sum["n_genomes"].to_numpy(),
        "Type": CURVE_TYPES[0],
        "Mean": curve_sum["Pan_mean"].to_numpy(dtype="float64"),
        "Lower": curve_sum["Pan_lo"].to_numpy(dtype="float64"),
        "Upper": curve_sum["Pan_hi"].to_numpy(dtype="float64"),
    })
    core = pd.DataFrame({
        "n_genomes": curve_sum["n_genomes"].to_numpy(),
        "Type": CURVE_TYPES[1],
        "Mean": curve_sum["Core_mean"].to_numpy(dtype="float64"),
        "Lower": curve_sum["Core_lo"].to_numpy(dtype="float64"),
        "Upper": curve_sum["Core_hi"].to_numpy(dtype="float64"),
    })
    return pd.concat([pan, core], ignore_index=True)


__all__ = [
    "CLASS_LEVELS", "CLASS_COLORS", "CURVE_TYPES", "CURVE_PROBS",
    "classify_occupancy", "pan_classification", "class_summary", "gene_summary",
    "per_genome_class_counts", "heatmap_order",
    "pan_accumulation", "summarise_curve", "curve_to_long",
]

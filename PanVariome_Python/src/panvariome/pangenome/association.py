"""OG × 性状关联统计：Spearman（≥3 状态）与 Welch t（2 状态）。

R 源：`R/pg_utils.R`
  `multi_state_spearman` / `two_state_ttest` / `two_state_plot_data` / `single_og_table`

为什么要自己实现 t 分布
----------------------
项目只依赖 numpy / pandas / matplotlib，没有 scipy；而这里的 P 值必须与 R 对得上。
实测确认（`Rscript` 跑 `cor.test(..., exact=FALSE)`）：R 的 Spearman **非精确**分支
用的就是 t 近似

    t = r * sqrt((n-2) / (1 - r²)),   p = 2 * pt(-|t|, df = n-2)

所以两条路径需要的都只是 Student's t 的 CDF。这里用正则化不完全 Beta 函数
（Lentz 连分式）实现 `I_x(a, b)`，`P(|T| > t) = I_{df/(df+t²)}(df/2, 1/2)`。
这与 R 的 `pt()` 在双精度下一致（见 `tests/test_pangenome` 的逐值比对）。

几个不能想当然的口径
--------------------
* **Spearman 的秩用平均秩**（R 的 `rank()` 默认 `ties.method="average"`），
  不是 `argmin` 那种「先到先得」。
* **`two_state_ttest` 的 BH 按 `Trait` 分组做**（`ave(P, Trait, p.adjust)`），
  不是整张表一起校正；`multi_state_spearman` 才是整表一次。
* `Direction` 判的是 `mean2 > mean1` → `Positive`，相等算 `Negative`（R 的
  `ifelse(m2 > m1, "Positive", "Negative")` 就是如此）。
* `negLog10P = -log10(pmax(P_adj, .Machine$double.xmin))`，下限用机器最小正双精度，
  避免 log(0) 变成 `Inf`。
"""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np
import pandas as pd

from panvariome.pangenome.io import ID_TRAIT, TraitTable

#: 机器最小正双精度（`.Machine$double.xmin`）
DOUBLE_XMIN: float = 2.2250738585072014e-308

#: `multi_state_spearman` 的默认参数
MIN_N: int = 3
MIN_STATES: int = 3
#: `two_state_ttest` 每组最少样本数
MIN_GROUP: int = 2
#: `two_state_plot_data` 最多画几个分面
MAX_FACET: int = 48

#: 显著性标注阈值（`P < 0.001` 用小于号，其余写等号）
P_LABEL_TIGHT: float = 0.001


# =============================================================================
# Student's t 分布（不依赖 scipy）
# =============================================================================

def _betacf(a: float, b: float, x: float, max_iter: int = 400,
            eps: float = 3e-16) -> float:
    """不完全 Beta 函数的连分式（Lentz 算法，Numerical Recipes 6.4 betacf）。"""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """正则化不完全 Beta 函数 `I_x(a, b)`。"""
    if not (a > 0) or not (b > 0):
        return float("nan")
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
              + a * math.log(x) + b * math.log1p(-x))
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_two_sided_p(t: float, df: float) -> float:
    """双尾 P(|T| > |t|)（等价 R 的 `2 * min(pt(t, df), pt(t, df, lower.tail=FALSE))`）。"""
    if not math.isfinite(t) or not math.isfinite(df) or df <= 0:
        return float("nan")
    if t == 0.0:
        return 1.0
    return float(betainc(df / 2.0, 0.5, df / (df + t * t)))


def welch_ttest(g1: np.ndarray, g2: np.ndarray) -> dict[str, float]:
    """Welch 双样本 t 检验（`t.test(g1, g2, var.equal = FALSE)`）。

    返回 `dict(mean1, mean2, sd1, sd2, t, df, p)`；两组的方差都为 0 时
    `t = 0/0 = NaN`、`p = NaN`，与 R 一致（R 只是给 warning，不报错）。
    """
    n1, n2 = int(g1.size), int(g2.size)
    m1, m2 = float(g1.mean()), float(g2.mean())
    s1 = float(g1.std(ddof=1)) if n1 > 1 else float("nan")
    s2 = float(g2.std(ddof=1)) if n2 > 1 else float("nan")

    v1, v2 = s1 * s1 / n1, s2 * s2 / n2
    se = math.sqrt(v1 + v2)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (m1 - m2) / se if se > 0 else float("nan")
        denom = (v1 * v1) / (n1 - 1) + (v2 * v2) / (n2 - 1) if n1 > 1 and n2 > 1 \
            else float("nan")
        df = ((v1 + v2) ** 2) / denom if denom > 0 else float("nan")

    return {"mean1": m1, "mean2": m2, "sd1": s1, "sd2": s2,
            "t": t, "df": df, "p": t_two_sided_p(t, df)}


# =============================================================================
# 多重检验校正
# =============================================================================

def p_adjust_bh(p: Sequence[float] | np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg（`p.adjust(p, method="BH")`）。

    `n/i` 里的 **`n` 是「非 NA 个数」而不是总长度** —— R 的签名写的是
    `n = length(p)`，但那是**惰性默认参数**，真正被强制求值的时机在
    `stopifnot(n >= lp)`，此时 `p` 已经被 `p[nna]` 剔掉了 NA：

    ```r
    if (all(nna <- !is.na(p))) nna <- TRUE else p <- p[nna]
    lp <- length(p)
    stopifnot(n >= lp)          # <- n 在这里才求值 → length(剔 NA 后的 p)
    ```

    所以 6 个值里 1 个 NA 时，倍数是 `5/5, 5/4, 5/3, 5/2, 5/1`，
    不是 `6/5, 6/4, ...`。只有调用方显式传 `n=` 时两者才不同（本模块不传）。
    NA 位置上原样保留 NaN。
    """
    arr = np.asarray(p, dtype="float64")
    out = np.array(arr, dtype="float64", copy=True)
    ok = ~np.isnan(arr)                 # R 的 is.na()：NaN 算缺，Inf 不算
    vals = arr[ok]
    n = vals.size                       # 非 NA 个数（见 docstring 的惰性求值说明）
    if n <= 1:
        return out
    order = np.argsort(-vals, kind="mergesort")     # 降序（R 的 order(p, decreasing=TRUE)）
    ranked = vals[order]
    scaled = np.minimum(1.0, np.minimum.accumulate(n / np.arange(n, 0, -1) * ranked))
    adj = np.empty(n, dtype="float64")
    adj[order] = scaled
    out[ok] = adj
    return out


def _neg_log10_p(p: np.ndarray) -> np.ndarray:
    return -np.log10(np.maximum(p, DOUBLE_XMIN))


# =============================================================================
# 取数辅助
# =============================================================================

def _trait_matrix(trait: TraitTable | pd.DataFrame,
                  genomes: Sequence[str]) -> tuple[pd.DataFrame, np.ndarray]:
    """返回 (性状表, 性状 ID 数组)。"""
    df = trait.df if isinstance(trait, TraitTable) else trait
    if ID_TRAIT not in df.columns:
        df = df.rename(columns={df.columns[0]: ID_TRAIT})
    return df, df[ID_TRAIT].astype(str).to_numpy()


def _shared_genomes(mat: pd.DataFrame, trait_df: pd.DataFrame,
                    genomes: Sequence[str]) -> list[str]:
    """`intersect(genomes, intersect(colnames(mat), names(trait)))`，保持 genomes 顺序。"""
    have = set(mat.columns) & set(str(c) for c in trait_df.columns)
    seen: set[str] = set()
    out: list[str] = []
    for g in genomes:
        gs = str(g)
        if gs in have and gs not in seen:
            seen.add(gs)
            out.append(gs)
    return out


def _n_states(row: np.ndarray) -> int:
    vals = row[~np.isnan(row)]
    return int(np.unique(vals).size)


# =============================================================================
# Spearman（≥3 状态）
# =============================================================================

def spearman_multi(
    mat: pd.DataFrame,
    trait: TraitTable | pd.DataFrame,
    genomes: Sequence[str],
    min_n: int = MIN_N,
    min_states: int = MIN_STATES,
    adjust: str = "none",
) -> pd.DataFrame | None:
    """多状态 OG × 表型 Spearman 相关（`multi_state_spearman`）。

    只保留「至少在 `min_states` 个不同拷贝数状态上出现过」的 OG；每对 (OG, 性状)
    要求配对样本数 ≥ `min_n` 且 x 至少有两个不同取值，否则跳过。

    返回 `Orthogroup / Trait / N / States / EffectSize / P / P_adj / negLog10P`；
    `adjust="BH"` 时对**整张表**一次校正（与 `two_state_ttest` 的分组校正不同）。
    """
    if mat is None or len(mat) == 0:
        return None
    trait_df, trait_ids = _trait_matrix(trait, genomes)
    g = _shared_genomes(mat, trait_df, genomes)
    if len(g) < 3:
        return None

    m = mat.loc[:, g].to_numpy(dtype="float64")
    tv = trait_df.loc[:, g].to_numpy(dtype="float64")

    n_state = np.array([_n_states(r) for r in m])
    keep = np.flatnonzero(n_state >= int(min_states))
    if keep.size == 0:
        return None
    m = m[keep]
    og_ids = mat.index.astype(str).to_numpy()[keep]

    rows: list[dict[str, object]] = []
    for i in range(m.shape[0]):
        x_all = m[i]
        for j in range(tv.shape[0]):
            y_all = tv[j]
            pair = ~np.isnan(x_all) & ~np.isnan(y_all)
            x, y = x_all[pair], y_all[pair]
            if x.size < int(min_n):
                continue
            if np.unique(x).size < 2:
                continue

            rho = _spearman_rho(x, y)
            rows.append({
                "Orthogroup": og_ids[i],
                "Trait": trait_ids[j],
                "N": int(x.size),
                "States": int(np.unique(x).size),
                "EffectSize": rho,
                "P": _rho_to_p(rho, x.size),
            })

    if not rows:
        return None
    res = pd.DataFrame(rows)
    res["P_adj"] = (p_adjust_bh(res["P"].to_numpy(dtype="float64"))
                    if adjust == "BH" else res["P"].to_numpy(dtype="float64"))
    res["negLog10P"] = _neg_log10_p(res["P_adj"].to_numpy(dtype="float64"))
    return res


def _spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    """`cor(rank(x), rank(y))`：平均秩 + Pearson。任一向量恒定 → NaN（同 R）。"""
    rx = pd.Series(x).rank(method="average").to_numpy(dtype="float64")
    ry = pd.Series(y).rank(method="average").to_numpy(dtype="float64")
    if rx.std(ddof=1) == 0 or ry.std(ddof=1) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def _rho_to_p(rho: float, n: int) -> float:
    """`cor.test(method="spearman", exact=FALSE)` 的 P：t 近似。"""
    if not math.isfinite(rho) or n < 3:
        return float("nan")
    df = n - 2
    if abs(rho) >= 1.0:
        return 0.0
    t = math.sqrt(df * rho * rho / (1.0 - rho * rho))
    return t_two_sided_p(t, float(df))


# =============================================================================
# Welch t（2 状态）
# =============================================================================

def ttest_two(
    mat: pd.DataFrame,
    trait: TraitTable | pd.DataFrame,
    genomes: Sequence[str],
    min_group: int = MIN_GROUP,
    adjust: str = "BH",
) -> pd.DataFrame | None:
    """双状态 OG × 表型 Welch t 检验（`two_state_ttest`）。

    只保留「恰好 2 种拷贝数状态」的 OG，按状态把样本分成两组比较表型；
    每组至少 `min_group` 个样本。`adjust="BH"` 时**按 Trait 分组**校正
    （R 的 `ave(res$P, res$Trait, p.adjust)`）。
    """
    if mat is None or len(mat) == 0:
        return None
    trait_df, trait_ids = _trait_matrix(trait, genomes)
    g = _shared_genomes(mat, trait_df, genomes)
    if len(g) < 3:
        return None

    m = mat.loc[:, g].to_numpy(dtype="float64")
    tv = trait_df.loc[:, g].to_numpy(dtype="float64")

    n_state = np.array([_n_states(r) for r in m])
    keep = np.flatnonzero(n_state == 2)
    if keep.size == 0:
        return None
    m = m[keep]
    og_ids = mat.index.astype(str).to_numpy()[keep]

    rows: list[dict[str, object]] = []
    for i in range(m.shape[0]):
        x_all = m[i]
        states = np.sort(np.unique(x_all[~np.isnan(x_all)]))
        if states.size != 2:
            continue
        s1, s2 = float(states[0]), float(states[1])

        for j in range(tv.shape[0]):
            y_all = tv[j]
            pair = ~np.isnan(x_all) & ~np.isnan(y_all)
            x, y = x_all[pair], y_all[pair]
            g1 = y[x == s1]
            g2 = y[x == s2]
            if g1.size < int(min_group) or g2.size < int(min_group):
                continue

            r = welch_ttest(g1, g2)
            rows.append({
                "Orthogroup": og_ids[i],
                "Trait": trait_ids[j],
                "State1": s1,
                "State2": s2,
                "N1": int(g1.size),
                "N2": int(g2.size),
                "Mean1": r["mean1"],
                "Mean2": r["mean2"],
                "SD1": r["sd1"],
                "SD2": r["sd2"],
                "Difference": r["mean2"] - r["mean1"],
                "Direction": "Positive" if r["mean2"] > r["mean1"] else "Negative",
                "P": r["p"],
            })

    if not rows:
        return None
    res = pd.DataFrame(rows)

    if adjust == "BH":
        p = res["P"].to_numpy(dtype="float64")
        adj = np.array(p, dtype="float64", copy=True)
        for tr in pd.unique(res["Trait"]):
            sel = (res["Trait"] == tr).to_numpy()
            adj[sel] = p_adjust_bh(p[sel])
        res["P_adj"] = adj
    else:
        res["P_adj"] = res["P"].to_numpy(dtype="float64")
    res["negLog10P"] = _neg_log10_p(res["P_adj"].to_numpy(dtype="float64"))
    return res


# =============================================================================
# 出图数据
# =============================================================================

def _format_p(p: float) -> str:
    """`formatC(x, format="g", digits=2)`：两位有效数字。"""
    if not math.isfinite(p):
        return "NA"
    return f"{p:.2g}"


def _as_character_num(v: float) -> str:
    """`as.character(<double>)`：最多 15 位有效数字，**整数不带 `.0`**。

    `factor(cn)` 的 levels 是 `as.character(sort(unique(cn)))`，所以拷贝数 `1`
    的标签是 `"1"` 而不是 pandas 默认的 `"1.0"` —— 这一处直接决定出图数据的
    md5 对不对。
    """
    if not math.isfinite(v):
        return "NA"
    if v == int(v) and abs(v) < 1e15:
        return str(int(v))
    return f"{v:.15g}"


def _state_factor(cn: np.ndarray) -> pd.Categorical:
    """`factor(cn)`：levels = `sort(unique(cn))`（**数值升序**），标签走 `as.character()`。"""
    cats = np.unique(cn[~np.isnan(cn)])
    labels = [_as_character_num(float(v)) for v in cats]
    vals = [None if np.isnan(v) else _as_character_num(float(v)) for v in cn]
    return pd.Categorical(vals, categories=labels)


def two_state_plot_data(
    res_sig: pd.DataFrame | None,
    mat: pd.DataFrame,
    trait: TraitTable | pd.DataFrame,
    genomes: Sequence[str],
    max_facet: int = MAX_FACET,
) -> dict[str, pd.DataFrame] | None:
    """显著双状态 OG 的箱线图长数据 + P 值标注位置（`two_state_plot_data`）。

    返回 `dict(data, labels)`：
    * `data`：`Orthogroup/Trait/Genome/State/Value/P_adj/Facet`
    * `labels`：`Facet/y_max/y_min/P_adj/y_position/Label`
    """
    if res_sig is None or len(res_sig) == 0:
        return None
    trait_df, _ = _trait_matrix(trait, genomes)
    g = _shared_genomes(mat, trait_df, genomes)
    if not g:
        return None

    res = res_sig.sort_values(["Trait", "P_adj"], kind="mergesort")
    if len(res) > int(max_facet):
        res = res.iloc[:int(max_facet)]

    id_to_row = {str(v): k for k, v in enumerate(trait_df[ID_TRAIT].astype(str))}
    frames: list[pd.DataFrame] = []
    for r in res.itertuples(index=False):
        og, tr = str(r.Orthogroup), str(r.Trait)
        j = id_to_row.get(tr)
        if j is None:
            continue
        if og not in mat.index.astype(str).tolist():
            continue
        cn = mat.loc[og, g].to_numpy(dtype="float64")
        tv = trait_df.loc[j, g].to_numpy(dtype="float64")
        frames.append(pd.DataFrame({
            "Orthogroup": og, "Trait": tr, "Genome": g,
            "State": _state_factor(cn), "Value": tv, "P_adj": float(r.P_adj),
        }))

    if not frames:
        return None
    pd_all = pd.concat(frames, ignore_index=True)
    pd_all = pd_all.loc[pd_all["Value"].notna() & pd_all["State"].notna()]
    if len(pd_all) == 0:
        return None

    pd_all["Facet"] = pd_all["Trait"].astype(str) + " | " + pd_all["Orthogroup"].astype(str)
    levels = list(dict.fromkeys(
        res["Trait"].astype(str) + " | " + res["Orthogroup"].astype(str)))
    pd_all["Facet"] = pd.Categorical(pd_all["Facet"], categories=levels)

    agg = (pd_all.groupby("Facet", observed=True)["Value"]
           .agg(y_max="max", y_min="min").reset_index())
    span = agg["y_max"] - agg["y_min"]
    agg["y_position"] = agg["y_max"] + np.where(
        span > 0, span * 0.15, np.maximum(np.abs(agg["y_max"]) * 0.15, 0.1))
    pv = pd_all.loc[:, ["Facet", "P_adj"]].drop_duplicates()
    lab = agg.merge(pv, on="Facet", how="inner")
    lab["Label"] = [
        "P < 0.001" if p < P_LABEL_TIGHT else f"P = {_format_p(p)}"
        for p in lab["P_adj"].to_numpy(dtype="float64")
    ]
    return {"data": pd_all, "labels": lab}


def single_og_table(
    og: str,
    mat: pd.DataFrame,
    trait: TraitTable | pd.DataFrame,
    genomes: Sequence[str],
    traits_sel: Sequence[str],
) -> pd.DataFrame:
    """单个 OG 的明细（`single_og_table`）：拷贝数 + 选中的若干性状值。"""
    trait_df, _ = _trait_matrix(trait, genomes)
    g = _shared_genomes(mat, trait_df, genomes)
    if og not in mat.index.astype(str).tolist():
        return pd.DataFrame(columns=["Genome", "CopyNumber", *map(str, traits_sel)])
    out = pd.DataFrame({
        "Genome": g,
        "CopyNumber": mat.loc[og, g].to_numpy(dtype="float64"),
    })
    id_to_row = {str(v): k for k, v in enumerate(trait_df[ID_TRAIT].astype(str))}
    for tr in traits_sel:
        j = id_to_row.get(str(tr))
        out[str(tr)] = (trait_df.loc[j, g].to_numpy(dtype="float64")
                        if j is not None else np.full(len(g), np.nan))
    return out


def direction_column(res: pd.DataFrame | None, p_cut: float,
                     p_col: str = "P_adj") -> pd.Series | None:
    """火山图的分组列（R `multi_filtered`）：

    `P_adj < p_cut 且 EffectSize > 0` → Positive；`< 0` → Negative；其余 Not significant。
    """
    if res is None or len(res) == 0 or p_col not in res.columns:
        return None
    p = pd.to_numeric(res[p_col], errors="coerce")
    eff = pd.to_numeric(res.get("EffectSize"), errors="coerce")
    sig = p < float(p_cut)
    out = pd.Series("Not significant", index=res.index, dtype=object)
    out[sig & (eff > 0)] = "Positive"
    out[sig & (eff < 0)] = "Negative"
    return out


def single_og_test(cn: Sequence[float], value: Sequence[float]) -> dict[str, object]:
    """单 OG 的显著性检验（R `pg_module.R::single_test`）。

    规则照抄 R：

    * 有效配对（拷贝数、性状值都非 NA）后，若状态数 < 2 → 方法 `—`、P 为 NA；
    * 恰好 2 个状态**且每组样本数都 ≥ 2** → Welch t 检验；
    * 其余情况（含 3 个以上状态、或某组样本不足）→ Spearman 相关。

    返回 `dict(method, p)`，`method` 取 `"Welch t-test"` / `"Spearman"` / `"—"`。
    """
    x = np.asarray(cn, dtype="float64")
    y = np.asarray(value, dtype="float64")
    ok = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[ok], y[ok]

    states = np.unique(x)
    if states.size < 2:
        return {"method": "—", "p": float("nan")}

    if states.size == 2:
        g1 = y[x == states[0]]
        g2 = y[x == states[1]]
        if g1.size >= 2 and g2.size >= 2:
            return {"method": "Welch t-test", "p": welch_ttest(g1, g2)["p"]}

    if x.size < 3:
        return {"method": "—", "p": float("nan")}
    rho = _spearman_rho(x, y)
    return {"method": "Spearman", "p": _rho_to_p(rho, int(x.size))}


def single_og_detail(
    og: str,
    mat: pd.DataFrame,
    trait: TraitTable | pd.DataFrame,
    genomes: Sequence[str],
    trait_name: str,
) -> pd.DataFrame:
    """单个 OG × 单个性状的明细（`Genome / CopyNumber / Value`），供 ⑧ 页绘图与导出。"""
    trait_df, _ = _trait_matrix(trait, genomes)
    g = _shared_genomes(mat, trait_df, genomes)
    empty = pd.DataFrame({"Genome": [], "CopyNumber": [], "Value": []})
    if og not in mat.index.astype(str).tolist() or not g:
        return empty

    id_to_row = {str(v): k for k, v in enumerate(trait_df[ID_TRAIT].astype(str))}
    j = id_to_row.get(str(trait_name))
    if j is None:
        return empty
    return pd.DataFrame({
        "Genome": g,
        "CopyNumber": mat.loc[og, g].to_numpy(dtype="float64"),
        "Value": trait_df.loc[j, g].to_numpy(dtype="float64"),
    })


__all__ = [
    "DOUBLE_XMIN", "MIN_N", "MIN_STATES", "MIN_GROUP", "MAX_FACET", "P_LABEL_TIGHT",
    "betainc", "t_two_sided_p", "welch_ttest", "p_adjust_bh",
    "spearman_multi", "ttest_two", "two_state_plot_data", "single_og_table",
    "direction_column", "single_og_test", "single_og_detail",
]

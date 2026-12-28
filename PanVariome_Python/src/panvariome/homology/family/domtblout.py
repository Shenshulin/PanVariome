"""HMMER 的 `--domtblout` / `--tblout` 解析与 domain 聚合。

为什么要自己解析而不是读 HMMER 的 stdout
----------------------------------------
stdout 是给人看的（列宽随终端、千位分隔、科学计数法不统一），domtblout 是
给程序看的（固定 22 列、制表对齐、`#` 开头是注释）。B2 要落表、要跨版本
比对、要做黄金值逐字段核验，只能用后者。

两张表的分工
------------
| 文件 | 粒度 | 用来干什么 |
|---|---|---|
| `--tblout` | 一条蛋白 × 一个模型 | 序列级 E-value / score / bias |
| `--domtblout` | 一个 domain | 结构域坐标、domain E-value、coverage |

序列级以 tblout 为准，domtblout 只用来补 domain 聚合信息（个数、并集覆盖度）。
两者缺一不可：只有 domtblout 时拿不到 `best_dom_evalue` 的官方口径；只有
tblout 时算不出「覆盖了模型的多少」。

两个容易写错的坐标问题
----------------------
1. **区间是闭区间**。`hmm_from=30, hmm_to=50` 覆盖 21 个残基，不是 20。
   与 `sv/query.py` 里外显子矩形宽用 `end-start` 是两套口径（那里画的是
   矩形宽度，这里数的是模型位置），不要把两处的减法混用。
2. **分母各用各的长度**。HMM coverage 除以 `qlen`（**模型**长度），
   Protein coverage 除以 `tlen`（**蛋白**长度）。拿蛋白长度当 qlen 的分母
   会让覆盖率凭空缩小几倍 —— 这是这类代码最常见的错。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

#: `--domtblout` 的 22 个固定列（HMMER3 手册 §HMMER output formats）
DOMTBL_COLUMNS: tuple[str, ...] = (
    "target_name", "target_acc", "tlen", "query_name", "query_acc", "qlen",
    "full_evalue", "full_score", "full_bias", "dom_index", "dom_of",
    "dom_c_evalue", "dom_i_evalue", "dom_score", "dom_bias",
    "hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to",
    "dom_accuracy", "description",
)

#: `--tblout` 的 18 个固定列（第 19 列起是 description）
TBL_COLUMNS: tuple[str, ...] = (
    "target_name", "target_acc", "query_name", "query_acc",
    "full_evalue", "full_score", "full_bias",
    "best_dom_evalue", "best_dom_score", "best_dom_bias",
    "exp", "reg", "clu", "ov", "env", "dom", "rep", "inc", "description",
)

#: 需要转数值的列（其余保持字符串）
DOMTBL_NUMERIC: tuple[str, ...] = (
    "tlen", "qlen", "full_evalue", "full_score", "full_bias",
    "dom_index", "dom_of", "dom_c_evalue", "dom_i_evalue", "dom_score",
    "dom_bias", "hmm_from", "hmm_to", "ali_from", "ali_to",
    "env_from", "env_to", "dom_accuracy",
)

TBL_NUMERIC: tuple[str, ...] = (
    "full_evalue", "full_score", "full_bias",
    "best_dom_evalue", "best_dom_score", "best_dom_bias", "exp",
)


@dataclass(slots=True)
class ParseResult:
    """一次解析的结果。**不抛异常**：坏行记数、记原因，由上层决定要不要停。"""

    table: pd.DataFrame
    n_rows: int = 0
    skipped: int = 0
    errors: list[str] = field(default_factory=list)
    path: Path | None = None

    @property
    def ok(self) -> bool:
        return True

    def as_dict(self) -> dict[str, object]:
        return {
            "path": str(self.path) if self.path else "",
            "n_rows": int(self.n_rows),
            "skipped": int(self.skipped),
            "errors": list(self.errors),
        }


def _empty(columns: tuple[str, ...]) -> pd.DataFrame:
    return pd.DataFrame({c: pd.Series(dtype="float64") for c in columns},
                        columns=list(columns))


def _read(path: Path | str, columns: tuple[str, ...], numeric: tuple[str, ...],
          n_fixed: int) -> ParseResult:
    p = Path(path)
    if not p.is_file():
        return ParseResult(table=_empty(columns), path=p,
                           errors=[f"文件不存在：{p}"])

    rows: list[list[str]] = []
    skipped = 0
    with open(p, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split(None, n_fixed - 1)
            if len(f) < n_fixed:
                skipped += 1
                continue
            if len(f) == n_fixed:
                f = f + [""]  # description 为空时补一列，让列数恒定
            rows.append(f)

    if not rows:
        errs = ([f"{p.name} 有 {skipped} 行列数不足 {n_fixed}，已跳过"]
                if skipped else [])
        return ParseResult(table=_empty(columns), n_rows=0, skipped=skipped,
                           errors=errs, path=p)

    df = pd.DataFrame(rows, columns=list(columns))
    for c in numeric:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    errors: list[str] = []
    if skipped:
        errors.append(f"{p.name} 有 {skipped} 行列数不足 {n_fixed}，已跳过")

    # 坐标/长度非法：留着会算出一堆 inf / 负 span，破坏下游所有统计。
    # 与 R 的 hf_parse_domtblout 同口径：丢弃并告知数量。
    bad_mask = _bad_rows(df)
    if bad_mask.any():
        n_bad = int(bad_mask.sum())
        errors.append(f"{p.name} 有 {n_bad} 行坐标或长度非法（已丢弃）")
        df = df.loc[~bad_mask].reset_index(drop=True)

    return ParseResult(table=df, n_rows=int(len(df)), skipped=skipped + int(bad_mask.sum()),
                       errors=errors, path=p)


def _bad_rows(df: pd.DataFrame) -> pd.Series:
    """坐标/长度非法的行。tblout 没有坐标列，此时只看不到长度列 → 全 False。"""
    bad = pd.Series(False, index=df.index, dtype=bool)
    for c in ("tlen", "qlen"):
        if c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce")
            bad |= (v.isna() | (v <= 0)).to_numpy()
    for c in ("hmm_from", "hmm_to", "ali_from", "ali_to"):
        if c in df.columns:
            bad |= pd.to_numeric(df[c], errors="coerce").isna().to_numpy()
    return bad


def parse_domtblout(path: Path | str) -> ParseResult:
    """解析 `--domtblout`。零命中是合法结果（HMMER 会写出只有注释头的文件）。"""
    return _read(path, DOMTBL_COLUMNS, DOMTBL_NUMERIC, 22)


def parse_tblout(path: Path | str) -> ParseResult:
    """解析 `--tblout`。"""
    return _read(path, TBL_COLUMNS, TBL_NUMERIC, 18)


def interval_union(starts, ends) -> int:
    """闭区间并集长度（重叠/相接的区间只算一次）。

    相接要合并：`[1,50]` 与 `[51,100]` 是两段相邻的 domain，模型上覆盖
    1..100 共 100 个位置；不合并会算成 100（巧合相等）但 `[1,10]` 与
    `[11,20]` 也一样，真正的差别在 `[1,10]` 与 `[10,20]`（重叠 1 个），
    不合并会多算 1。
    """
    pairs: list[tuple[float, float]] = []
    for s, e in zip(starts, ends):
        try:
            fs, fe = float(s), float(e)
        except (TypeError, ValueError):
            continue
        if fs != fs or fe != fe:  # NaN
            continue
        if fs < 0 or fe < fs:
            continue
        pairs.append((fs, fe))
    if not pairs:
        return 0
    pairs.sort()
    total = 0
    cs, ce = pairs[0]
    for s, e in pairs[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += int(ce - cs + 1)
            cs, ce = s, e
    return total + int(ce - cs + 1)


def add_domain_coverage(dom: pd.DataFrame) -> pd.DataFrame:
    """给 domain 表补 span / coverage 四列。

    - `hmm_span` = `hmm_to - hmm_from + 1`，分母 `qlen`（模型长度）
    - `protein_span` = `ali_to - ali_from + 1`，分母 `tlen`（蛋白长度）
    - coverage 截到 `[0, 1]`：坐标异常时不让它变成 1.3 或负数
    """
    if len(dom) == 0:
        out = dom.copy()
        for c in ("hmm_span", "protein_span", "hmm_coverage", "protein_coverage"):
            out[c] = pd.Series(dtype="float64")
        return out

    out = dom.copy()
    out["hmm_span"] = pd.to_numeric(out["hmm_to"], errors="coerce") - \
        pd.to_numeric(out["hmm_from"], errors="coerce") + 1
    out["protein_span"] = pd.to_numeric(out["ali_to"], errors="coerce") - \
        pd.to_numeric(out["ali_from"], errors="coerce") + 1

    qlen = pd.to_numeric(out["qlen"], errors="coerce")
    tlen = pd.to_numeric(out["tlen"], errors="coerce")
    out["hmm_coverage"] = (out["hmm_span"] / qlen).clip(lower=0, upper=1)
    out["protein_coverage"] = (out["protein_span"] / tlen).clip(lower=0, upper=1)
    return out


def aggregate_domains(dom: pd.DataFrame) -> pd.DataFrame:
    """把 domain 行按 `(target_name, query_name)` 聚合成序列级附加信息。

    只产出「domtblout 才能给」的列；序列级 E-value/score 仍以 tblout 为准。
    """
    columns = (
        "target_name", "query_name", "model_length", "protein_length",
        "n_domains", "hmm_coverage", "protein_coverage",
        "hmm_coverage_max_domain", "protein_coverage_max_domain",
        "max_domain_bit_score", "min_dom_i_evalue",
        "full_evalue_dom", "full_score_dom", "full_bias_dom",
        "description_dom",
    )
    if len(dom) == 0:
        return pd.DataFrame({c: pd.Series(dtype="object") for c in columns},
                            columns=list(columns))

    d = add_domain_coverage(dom)
    rows: list[dict[str, object]] = []
    # 排序后再分组：pandas groupby 默认按 key 排序，但组内顺序取决于原表，
    # `description_dom` 取首行时会受影响 → 先按坐标定序，结果可复现。
    d = d.sort_values(["target_name", "query_name", "dom_index"],
                      kind="mergesort")
    for (tgt, qry), grp in d.groupby(["target_name", "query_name"], sort=True):
        qlen = _first_num(grp["qlen"])
        tlen = _first_num(grp["tlen"])
        hmm_cov = min(1.0, interval_union(grp["hmm_from"], grp["hmm_to"]) / qlen) \
            if qlen and qlen > 0 else 0.0
        prot_cov = min(1.0, interval_union(grp["ali_from"], grp["ali_to"]) / tlen) \
            if tlen and tlen > 0 else 0.0
        rows.append({
            "target_name": str(tgt),
            "query_name": str(qry),
            "model_length": qlen,
            "protein_length": tlen,
            "n_domains": int(len(grp)),
            "hmm_coverage": hmm_cov,
            "protein_coverage": prot_cov,
            "hmm_coverage_max_domain": _max_num(grp["hmm_coverage"]),
            "protein_coverage_max_domain": _max_num(grp["protein_coverage"]),
            "max_domain_bit_score": _max_num(grp["dom_score"]),
            "min_dom_i_evalue": _min_num(grp["dom_i_evalue"]),
            "full_evalue_dom": _min_num(grp["full_evalue"]),
            "full_score_dom": _max_num(grp["full_score"]),
            "full_bias_dom": _first_num(grp["full_bias"]),
            "description_dom": str(grp["description"].iat[0]) if "description" in grp else "",
        })
    return pd.DataFrame(rows, columns=list(columns))


def _first_num(s: pd.Series) -> float | None:
    v = pd.to_numeric(s, errors="coerce").dropna()
    return float(v.iat[0]) if len(v) else None


def _max_num(s: pd.Series) -> float | None:
    v = pd.to_numeric(s, errors="coerce").dropna()
    return float(v.max()) if len(v) else None


def _min_num(s: pd.Series) -> float | None:
    v = pd.to_numeric(s, errors="coerce").dropna()
    return float(v.min()) if len(v) else None


#: 序列级结果表的列（tblout + domain 聚合 + 兜底补全后的形态）
SEQUENCE_COLUMNS: tuple[str, ...] = (
    "target_name", "query_name", "protein_id",
    "full_evalue", "full_score", "full_bias",
    "best_dom_evalue", "best_dom_score", "best_dom_bias",
    "model_length", "protein_length", "n_domains",
    "hmm_coverage", "protein_coverage",
    "hmm_coverage_max_domain", "protein_coverage_max_domain",
    "max_domain_bit_score", "min_dom_i_evalue",
    "description",
)


def build_sequence_hits(
    tbl: pd.DataFrame,
    dom: pd.DataFrame,
    *,
    model_lengths: dict[str, int] | None = None,
) -> pd.DataFrame:
    """tblout（序列级）+ domtblout（domain 聚合）→ 一张序列级结果表。

    对齐 R 的 `hf_build_hits()`：

    - 序列级 E-value / score 以 **tblout** 为准
    - domtblout 补 `n_domains` / 两个 coverage / `max_domain_bit_score` /
      `min_dom_i_evalue`
    - tblout 缺列时用 domtblout 的聚合值兜底（`full_evalue_dom` 等）
    - 模型长度缺失时从 HMM 元数据补（零命中时 domtblout 没行，只能靠这个）

    返回表按 `(query_name, target_name)` 码位序排序 —— merge 的行序随输入
    变，不排序会让同一份数据在不同机器上落出不同的 TSV。
    """
    agg = aggregate_domains(dom)

    t2_cols = ["target_name", "query_name", "full_evalue", "full_score",
               "full_bias", "best_dom_evalue", "best_dom_score",
               "best_dom_bias", "description"]
    if len(tbl):
        t2 = tbl[[c for c in t2_cols if c in tbl.columns]].copy()
    else:
        t2 = pd.DataFrame({c: pd.Series(dtype="object") for c in t2_cols},
                          columns=t2_cols)

    if len(t2) and len(agg):
        hits = t2.merge(agg, on=["target_name", "query_name"], how="outer")
    elif len(t2):
        hits = t2.copy()
        for c in agg.columns:
            if c not in hits.columns:
                hits[c] = pd.Series(dtype="object")
    elif len(agg):
        hits = agg.copy()
        for c in t2_cols:
            if c not in hits.columns:
                hits[c] = pd.Series(dtype="object")
    else:
        hits = pd.DataFrame(columns=list(t2_cols) + list(agg.columns))

    hits = hits.reset_index(drop=True)
    n = len(hits)
    if n == 0:
        out = pd.DataFrame({c: pd.Series(dtype="object")
                            for c in SEQUENCE_COLUMNS},
                           columns=list(SEQUENCE_COLUMNS))
        return out

    # --- 兜底补全（与 R 逐条对应）---------------------------------------
    if "full_evalue" not in hits:
        hits["full_evalue"] = pd.NA
    if "full_score" not in hits:
        hits["full_score"] = pd.NA

    fe = pd.to_numeric(hits["full_evalue"], errors="coerce")
    fed = pd.to_numeric(hits.get("full_evalue_dom"), errors="coerce") \
        if "full_evalue_dom" in hits else pd.Series([pd.NA] * n)
    hits["full_evalue"] = fe.where(fe.notna(), fed)

    fs = pd.to_numeric(hits["full_score"], errors="coerce")
    fsd = pd.to_numeric(hits.get("full_score_dom"), errors="coerce") \
        if "full_score_dom" in hits else pd.Series([pd.NA] * n)
    hits["full_score"] = fs.where(fs.notna(), fsd)

    bde = pd.to_numeric(hits.get("best_dom_evalue"), errors="coerce") \
        if "best_dom_evalue" in hits else pd.Series([pd.NA] * n)
    min_i = pd.to_numeric(hits.get("min_dom_i_evalue"), errors="coerce") \
        if "min_dom_i_evalue" in hits else pd.Series([pd.NA] * n)
    hits["best_dom_evalue"] = bde.where(bde.notna(), min_i)

    # --- 数值列类型稳定 --------------------------------------------------
    for c in ("model_length", "protein_length"):
        if c not in hits:
            hits[c] = pd.NA
    if "n_domains" in hits:
        hits["n_domains"] = (pd.to_numeric(hits["n_domains"], errors="coerce")
                             .fillna(0).astype("int64"))
    else:
        hits["n_domains"] = pd.Series(0, index=hits.index, dtype="int64")
    for c in ("hmm_coverage", "protein_coverage",
              "hmm_coverage_max_domain", "protein_coverage_max_domain"):
        if c not in hits:
            hits[c] = 0.0
        hits[c] = pd.to_numeric(hits[c], errors="coerce").fillna(0.0)

    for c in ("full_evalue", "full_score", "full_bias", "best_dom_evalue",
              "best_dom_score", "best_dom_bias", "max_domain_bit_score",
              "min_dom_i_evalue", "model_length", "protein_length"):
        if c not in hits:
            hits[c] = pd.NA
        hits[c] = pd.to_numeric(hits[c], errors="coerce")

    # 模型长度：domtblout 没行时（零命中）从 HMM 元数据补
    if model_lengths:
        need = hits["model_length"].isna() | (hits["model_length"] <= 0)
        if need.any():
            hits.loc[need, "model_length"] = (
                hits.loc[need, "query_name"].map(model_lengths))

    if "description" not in hits:
        hits["description"] = ""
    hits["description"] = hits["description"].fillna("").astype(str)
    hits["protein_id"] = hits["target_name"].astype(str)

    out = hits[list(SEQUENCE_COLUMNS)].copy()
    out = out.sort_values(["query_name", "target_name"], kind="mergesort")
    return out.reset_index(drop=True)


__all__ = [
    "DOMTBL_COLUMNS", "TBL_COLUMNS", "SEQUENCE_COLUMNS", "ParseResult",
    "parse_domtblout", "parse_tblout", "interval_union",
    "add_domain_coverage", "aggregate_domains", "build_sequence_hits",
]

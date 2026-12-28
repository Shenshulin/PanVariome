"""参考基因家族锚定的 RBH 同源基因鉴定（OG 构建口径，`family` 模式）。

R 源：`R/og_family.R`（全部 20 个函数）。

**位置说明（2026-11-19，用户决策 4）**：本实现原在 `pangenome/family.py`。
Module B 完成后，家族检索的实现统一收拢到 `homology/family/`；
`panvariome.pangenome.family` 保留为**兼容薄封装**（只做 re-export），
P6 的 27 项 R 黄金值测试继续按原路径 `from panvariome.pangenome import family`
运行，行为逐字不变。

**与 Module B B1/B2 的区别（不可混用）**：

| | 本模块 | `homology.family.sequence_search` (B1) / `pfam_search` (B2) |
|---|---|---|
| 目的 | OG 构建：推断同源群 | 家族鉴定：列出候选成员 |
| 判定 | strict / family / forward_only | 恒 candidate（B1）/ 证据等级（B2） |
| 反向验证 | 有（RBH） | 无（B1 明确不做 RBH）/ HMM（B2） |
| 算法 | 逐对 RBH（比对器注入） | BLASTP 单向 / profile HMM |

`homology.summary.og_bridge` 才是 Module B → OG 的**新统一接口**；
本模块是 P6 遗留的 OG 侧实现，二者口径不同，不要直接拼接结果。

与 `diamond.run_rbh` 的区别（别混用）：

| | 输入 | 产物 |
|---|---|---|
| `run_rbh`（全对全） | N 个基因组，两两比对 | 连通分量 → OG 矩阵，**没有参考** |
| 本模块（family / R×N） | 1 个参考蛋白集 R + N 个基因组 | 逐 (基因, 参考成员) 关系表 |

链路（每个基因组独立）：
  ① **正向全命中**：R → G 的 DIAMOND 原始输出，只按 E 值收，**不按 query 只取最佳**
     —— 一个参考成员可以对应多个基因（旁系同源、家族扩增、多拷贝）；
  ② **反向唯一最佳**：只对 ① 命中的候选基因做 query，按候选基因取唯一最佳参考 r'；
  ③ **判定**：r' == r → `strict`；r' ∈ R → `family`；反向无命中 → `forward_only`。

为什么正向不用「每 query 只留最佳」（2026-11-08 口径变更）：正向的 query 是参考蛋白，
留最佳等于「每个参考成员最多 1 个基因」，扩增/旁系同源会被系统性砍掉，而且被砍掉的
基因连反向验证的机会都没有（候选集来自正向）。实测 ref_familyA × proteome_A：阈值内
15 条显著命中，BH 只留 5 条，A_dual 整个漏掉。

为什么保留 `family` 口径：家族内有多个成员时，基因 g 在整个 R 里的最佳命中常落到另一个
成员 r2，r1–g 就被丢了 —— 成员越多漏检越严重。所以默认 `family`，同时保留 `strict` 列。

**外部比对器**：R 版调 `orthologr`，Python 侧没有这个依赖，也不能把 RBH 重写一遍
（那是替换被移植的算法）。所以 `compute()` 要求注入 `Aligner`；未注入时明确抛
`FamilyUnavailableError`，不返回空表假装成功。纯逻辑部分（`classify` / `summary` /
`matrix` / `methods`）完全不碰外部工具，可直接单测与黄金比对。
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable, Protocol, Sequence

import numpy as np
import pandas as pd

from panvariome.pangenome import fasta as F

# =============================================================================
# 常量
# =============================================================================

#: DIAMOND 输出里需要的 8 列（`og_family_bh` / `og_family_hits` 都裁到这 8 列）。
BH_COLS = ("query_id", "subject_id", "perc_identity", "alig_length",
           "qcov", "qcovhsp", "evalue", "bit_score")

#: 判定等级（排序权重也按这个顺序：strict → family → forward_only）。
RBH_CLASSES = ("strict", "family", "forward_only")

#: `hits.tsv` 的列序（含 `genome`）。
HITS_COLUMNS = ("genome", "gene_id", "ref_id", "best_ref_id", "rbh_class", "in_set",
                "pident", "evalue", "bitscore", "qcov", "qcovhsp", "alig_length",
                "n_ref_hits")

#: `summary.tsv` 的列序。
SUMMARY_COLUMNS = ("genome", "n_gene_total", "n_forward_bh", "n_reverse_bh",
                   "n_filtered", "n_hit", "n_pair", "n_strict", "n_family",
                   "n_forward_only", "best_bitscore", "family_present", "seconds",
                   "ok", "error")

#: 默认参数（`.og_family_params`）。
DEFAULT_PARAMS: dict[str, object] = {
    "eval": "1E-5", "threads": 2, "min_identity": 0.0, "min_qcov": 0.0,
    "max_targets": 10000, "sensitivity": "fast", "rbh_mode": "family",
    "many_to_many": True,
}

#: 结果目录名（`og_family_read_results` 认这个）。
RESULTS_DIRNAME = "Results_family"


class FamilyUnavailableError(RuntimeError):
    """没有可用的比对器（未注入 `Aligner`，或外部工具没装）。"""


class Aligner(Protocol):
    """比对器接口：R 版对应 `og_family_hits`（全命中）与 `og_family_bh`（最佳命中）。"""

    def all_hits(self, query_file: str, subject_file: str,
                 params: dict[str, object]) -> pd.DataFrame: ...

    def best_hits(self, query_file: str, subject_file: str,
                  params: dict[str, object]) -> pd.DataFrame: ...


# =============================================================================
# 小工具
# =============================================================================

def fa_safe(x: object) -> str:
    """把基因组名压成 ASCII 安全文件名（`.og_fa_safe`）。"""
    s = "".join(c if (c.isascii() and (c.isalnum() or c in "._-")) else "_"
                for c in str(x))
    return s or "genome"


def empty_bh() -> pd.DataFrame:
    """空的 BH 表（`.og_family_empty_bh`）。"""
    return pd.DataFrame({c: pd.Series(dtype=object) for c in BH_COLS},
                        columns=list(BH_COLS))


def empty_hits() -> pd.DataFrame:
    """空的判定表（`.og_family_empty_hits`）。"""
    dtypes = {
        "gene_id": object, "ref_id": object, "best_ref_id": object,
        "rbh_class": object, "in_set": bool, "pident": "float64",
        "evalue": "float64", "bitscore": "float64", "qcov": "float64",
        "qcovhsp": "float64", "alig_length": "int64", "n_ref_hits": "int64",
    }
    return pd.DataFrame({k: pd.Series(dtype=v) for k, v in dtypes.items()},
                        columns=list(dtypes))


def _locale_first(s: str) -> tuple[str, str]:
    """R 的 `order()` 在 `en_US.UTF-8` 下的排序键（大小写不敏感）。"""
    return (s.lower(), s)


# =============================================================================
# 判定（纯函数，单测直接喂表）
# =============================================================================

def classify(fwd: pd.DataFrame | None, rev: pd.DataFrame | None, ref_ids,
             min_identity: float = 0.0, min_qcov: float = 0.0,
             rbh_mode: str = "family", many_to_many: bool = True
             ) -> tuple[pd.DataFrame, int]:
    """由「正向全命中表 + 反向最佳命中表」判定同源基因（`og_family_classify`）。

    一行 = 一个 (基因, 参考成员) 关系。返回 `(表, n_filtered)`。
    `n_filtered` 是被附加阈值（identity / qcov）挡掉的正向命中数 —— R 版挂在
    `attr(out, "n_filtered")` 上，Python 用显式返回值，少一个藏起来的副作用。
    """
    empty = empty_hits()
    if fwd is None or len(fwd) == 0:
        return empty, 0

    f = fwd.copy()
    # 附加阈值：默认 0/0 即不启用（正向只按 DIAMOND 的 E 值收）
    idv = _to_num(f["perc_identity"])
    cvv = _to_num(f["qcovhsp"])
    keep = (~np.isnan(idv)) & (~np.isnan(cvv)) & (idv >= min_identity) & (cvv >= min_qcov)
    n_filtered = int((~keep).sum())
    f = f.loc[keep].reset_index(drop=True)
    if len(f) == 0:
        return empty, n_filtered

    # 反向查表：gene_id → 最佳参考蛋白 r'（同名取第一条，与 `m[!duplicated(names(m))]` 一致）
    rev_map: dict[str, str] = {}
    if rev is not None and len(rev):
        for q, s in zip(rev["query_id"].astype(str), rev["subject_id"].astype(str)):
            if q not in rev_map:
                rev_map[q] = s
    sub = f["subject_id"].astype(str)
    best = [rev_map.get(g, "") for g in sub]
    qid = list(f["query_id"].astype(str))
    ref_set = {str(v) for v in ref_ids}

    strict = [b == q for b, q in zip(best, qid)]
    inref = [b in ref_set for b in best]
    cls = ["strict" if s else ("family" if i else "forward_only")
           for s, i in zip(strict, inref)]
    in_set = (list(strict) if rbh_mode == "strict"
              else [s or i for s, i in zip(strict, inref)])

    cnt: dict[str, int] = {}
    for g in sub:
        cnt[g] = cnt.get(g, 0) + 1

    out = pd.DataFrame({
        "gene_id": sub.to_numpy(),
        "ref_id": np.asarray(qid, dtype=object),
        "best_ref_id": np.asarray(best, dtype=object),
        "rbh_class": np.asarray(cls, dtype=object),
        "in_set": np.asarray(in_set, dtype=bool),
        "pident": _round(f["perc_identity"], 2),
        "evalue": _to_num(f["evalue"]),
        "bitscore": _round(f["bit_score"], 1),
        "qcov": _round(f["qcov"], 1),
        "qcovhsp": _round(f["qcovhsp"], 1),
        "alig_length": _to_num(f["alig_length"]).astype("int64"),
        "n_ref_hits": np.asarray([cnt[g] for g in sub], dtype="int64"),
    }, columns=list(empty.columns))

    # 排序 + 去重：计入命中集 → 等级 → bit score 降序
    rank = {c: k for k, c in enumerate(RBH_CLASSES)}
    order = sorted(range(len(out)),
                   key=lambda i: (not bool(out["in_set"].iat[i]),
                                  rank[str(out["rbh_class"].iat[i])],
                                  -float(out["bitscore"].iat[i])))
    out = out.iloc[order].reset_index(drop=True)
    out = out.loc[~out.duplicated(subset=["gene_id", "ref_id"])].reset_index(drop=True)

    if not many_to_many:
        out = out.loc[~out.duplicated(subset=["gene_id"])]
        out = out.sort_values("gene_id", key=lambda s: s.map(_locale_first))
    else:
        out = out.sort_values(["gene_id", "ref_id"],
                              key=lambda s: s.map(_locale_first))
    return out.reset_index(drop=True), n_filtered


def _to_num(v) -> np.ndarray:
    """`suppressWarnings(as.numeric(x))`：非数值变 NaN。"""
    if isinstance(v, np.ndarray) and v.dtype != object:
        return v.astype("float64")
    return pd.to_numeric(pd.Series(v), errors="coerce").to_numpy(dtype="float64")


def _round(v, digits: int) -> np.ndarray:
    a = _to_num(v)
    out = np.full(a.shape, np.nan)
    ok = ~np.isnan(a)
    out[ok] = np.round(a[ok], digits)        # numpy 的 round 与 R 一样是银行家舍入
    return out


# =============================================================================
# 汇总 / 矩阵
# =============================================================================

def summary(hits: pd.DataFrame | None, genomes: Sequence[str], per: Sequence[dict]):
    """把命中表汇总成「每个基因组一行」（`og_family_summary`）。

    多对多口径下 `hits` 一行是 (基因, 参考成员) 关系，所以：
      * `n_hit`  = 计入命中集的**唯一基因数**
      * `n_pair` = 计入命中集的**关系数**（≥ n_hit）
      * `n_strict` / `n_family` / `n_forward_only` 是**关系数**，不是基因数。
    """
    rows = []
    for i, gn in enumerate([str(g) for g in genomes]):
        h = None
        if hits is not None and len(hits):
            h = hits.loc[hits["genome"].astype(str) == gn]
            if len(h) == 0:
                h = None
        hs = None if h is None else h.loc[h["in_set"].astype(bool)]
        info = per[i] if i < len(per) else {}

        def g(key, default=0):
            v = info.get(key)
            return default if v is None else v

        rows.append({
            "genome": gn,
            "n_gene_total": int(g("n_gene_total")),
            "n_forward_bh": int(g("n_forward_bh")),
            "n_reverse_bh": int(g("n_reverse_bh")),
            "n_filtered": int(g("n_filtered")),
            "n_hit": len(set(hs["gene_id"].astype(str))) if hs is not None and len(hs) else 0,
            "n_pair": len(hs) if hs is not None else 0,
            "n_strict": int(((h["rbh_class"] == "strict") & h["in_set"].astype(bool)).sum())
                        if h is not None else 0,
            "n_family": int(((h["rbh_class"] == "family") & h["in_set"].astype(bool)).sum())
                        if h is not None else 0,
            "n_forward_only": int((h["rbh_class"] == "forward_only").sum())
                              if h is not None else 0,
            "best_bitscore": (float(hs["bitscore"].max())
                              if hs is not None and len(hs) else 0.0),
            "family_present": (len(set(hs["gene_id"].astype(str))) > 0)
                              if hs is not None and len(hs) else False,
            "seconds": float(g("seconds", 0.0)),
            "ok": bool(info.get("ok") is True),
            "error": str(g("error", "")),
        })
    return pd.DataFrame(rows, columns=list(SUMMARY_COLUMNS))


def matrix(hits: pd.DataFrame | None, genomes: Sequence[str], ref_ids):
    """基因组 × 参考蛋白 的命中数矩阵（`og_family_matrix`，只统计 `in_set`）。"""
    genomes = [str(g) for g in genomes]
    ref_ids = [str(r) for r in ref_ids]
    m = np.zeros((len(genomes), len(ref_ids)), dtype="int64")
    if hits is not None and len(hits):
        h = hits.loc[hits["in_set"].astype(bool)]
        gi = {g: k for k, g in enumerate(genomes)}
        ri = {r: k for k, r in enumerate(ref_ids)}
        for g, r in zip(h["genome"].astype(str), h["ref_id"].astype(str)):
            if g in gi and r in ri:
                m[gi[g], ri[r]] += 1
    # 参考蛋白 ID 万一叫 "genome" 会覆盖第一列 → make.unique
    cols = _make_unique(["genome"] + ref_ids)[1:]
    out = {"genome": genomes}
    for k, c in enumerate(cols):
        out[c] = m[:, k]
    return pd.DataFrame(out, columns=["genome", *cols])


def _make_unique(names: Sequence[str]) -> list[str]:
    """`make.unique()`：重名追加 `.1 .2 ...`（R 的分隔符是点，不是下划线）。"""
    out: list[str] = []
    seen: dict[str, int] = {}
    for n in names:
        if n not in out:
            out.append(n)
            continue
        k = seen.get(n, 0)
        cand = n
        while cand in out:
            k += 1
            cand = f"{n}.{k}"
        seen[n] = k
        out.append(cand)
    return out


# =============================================================================
# METHODS.txt
# =============================================================================

def methods(p: dict[str, object], st: dict[str, object], ref_n: int) -> list[str]:
    """生成 Methods 段落（`.og_family_methods`）—— 逐行照搬，方便直接贴进论文。"""
    return [
        "同源基因鉴定方法（可直接用于论文 Methods）",
        "",
        f"参考基因家族：{ref_n} 条已知蛋白序列（multi-FASTA）。",
        "每个输入基因组提供一份预测蛋白 FASTA（.faa / .pep），以 header 第一个字段为基因 ID。",
        f"工具：orthologr {st.get('orthologr') or '?'} 调用 DIAMOND2 "
        f"{st.get('diamond_version') or '?'}（blastp）。",
        "",
        "流程：对每个基因组 G 独立执行「正向全命中 + 反向唯一最佳命中」两步。",
        f"  正向：参考蛋白集 R 为 query，G 的全蛋白集为 subject（E ≤ {p['eval']}，"
        f"max-target-seqs = {int(p['max_targets'])}，sensitivity = {p['sensitivity']}）。",
        "         保留 DIAMOND 报告的全部显著命中，不按 query 只取最佳；",
        "         因此一个参考成员可以对应 G 里任意多个基因（旁系同源、基因家族扩增、多拷贝）。",
        "  反向：仅以正向命中的候选基因为 query、R 为 subject，用 DIAMOND_BH 按候选基因取唯一最佳参考蛋白 r'。",
        "        「最佳」沿用 orthologr::filter_best_hits：e-value 最小；并列时比对长度最大；仍并列取第一条。",
        "  特异性由反向唯一最佳命中保证：正向宽松只扩大候选集，不会放宽最终的归属判定。",
        "  附加过滤：identity / query HSP coverage 下限默认 0（不启用），由用户按需设置。",
        f"  本次设置：identity ≥ {float(p['min_identity']):.0f}%，"
        f"query HSP coverage ≥ {float(p['min_qcov']):.0f}%（0% = 不启用）。",
        "",
        "判定（一行 = 一个「基因 × 参考成员」关系）：",
        "  strict      ：反向最佳命中恰好是同一个参考蛋白（标准 reciprocal best hit, RBH）。",
        "  family      ：反向最佳命中落在参考家族内任一成员（允许家族内旁系同源互换）。",
        "  forward_only：反向没有显著命中，仅列作人工复核，不计入同源基因集。",
        "  本次计入命中集的口径：" + ("strict（仅标准 RBH）" if p.get("rbh_mode") == "strict"
                                    else "family（strict + family，默认）"),
        "  注意：参考家族含多个旁系同源成员时，标准 RBH 会因「最佳命中落在另一成员」而漏检，",
        "        故默认采用家族级口径，并保留 strict 列供需要保守判定者使用。",
        "",
        "关系口径：允许同一基因归入多个参考成员（多对多）。仅对重复的 (基因, 参考成员) 对去重。",
        "  同一基因相对其反向最佳参考是 strict，相对家族内其它成员是 family，二者可同时出现在 hits.tsv。",
        "  因此 hits.tsv 行数 ≥ 唯一基因数；summary.tsv 的 n_hit 是唯一基因数、n_pair 是关系数；",
        "  matrix.tsv 各列可能重叠，各列之和 ≥ 该基因组实际鉴定出的基因数。",
        "输出：hits.tsv（逐关系证据）、summary.tsv（每基因组汇总）、matrix.tsv（参考成员 × 基因组计数）、",
        "      forward_only.tsv（单向命中）、hits/<genome>.faa 与 hits_all.faa（命中序列，按基因去重）、run_report.json。",
        "",
        "局限：输入必须是预测蛋白集；未做基因预测、未做多序列比对或系统树；",
        "      qcov / qcovhsp 是正向比对（参考蛋白为 query）的覆盖度。",
        "      正向放宽会纳入更多弱同源命中；需要保守集合时请改用「仅标准 RBH（strict）」判定口径，",
        "      或对 hits.tsv 按 identity / bit score 二次筛选后再进入下游分析。",
    ]


# =============================================================================
# 写出
# =============================================================================

def _write_tsv(df: pd.DataFrame, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(str(c) for c in df.columns)]
    for row in df.itertuples(index=False, name=None):
        lines.append("\t".join("" if _isna(v) else _fmt(v) for v in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _isna(v) -> bool:
    return v is None or (isinstance(v, float) and v != v)


def _fmt(v) -> str:
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, (np.integer,)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return f"{float(v):.15g}"
    return str(v)


def write(hits: pd.DataFrame, summ: pd.DataFrame, mat: pd.DataFrame,
          forward_only: pd.DataFrame, per: Sequence[dict],
          p: dict[str, object], params_extra, ref_ids, st: dict[str, object],
          report: dict[str, object], out_dir: str | Path) -> str:
    """一次性写出 `Results_family/` 下的全部产物（`og_family_write`）。"""
    d = Path(str(out_dir))
    (d / "hits").mkdir(parents=True, exist_ok=True)

    _write_tsv(hits, d / "hits.tsv")
    _write_tsv(summ, d / "summary.tsv")
    _write_tsv(mat, d / "matrix.tsv")
    _write_tsv(forward_only, d / "forward_only.tsv")

    lines: list[str] = []
    for info in per:
        f = info.get("fasta")
        if not f or not Path(str(f)).is_file():
            continue
        ln = Path(str(f)).read_text(encoding="utf-8", errors="replace").splitlines()
        if not ln:
            continue
        gn = str(info.get("genome") or "")
        lines.extend(f">{gn}|{x[1:]}" if x.startswith(">") else x for x in ln)
    (d / "hits_all.faa").write_text(
        "\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")

    (d / "run_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    (d / "METHODS.txt").write_text(
        "\n".join(methods(p, st, len(ref_ids))) + "\n", encoding="utf-8")
    return str(d)


# =============================================================================
# 参数与读取
# =============================================================================

def params(params_in: dict[str, object] | None = None) -> dict[str, object]:
    """合并并规范化参数（`.og_family_params`）。"""
    p = dict(DEFAULT_PARAMS)
    if params_in:
        for k in p:
            if k in params_in and params_in[k] is not None:
                p[k] = params_in[k]
    p["threads"] = int(p["threads"])                     # type: ignore[arg-type]
    p["max_targets"] = int(p["max_targets"])             # type: ignore[arg-type]
    p["min_identity"] = float(p["min_identity"])         # type: ignore[arg-type]
    p["min_qcov"] = float(p["min_qcov"])                 # type: ignore[arg-type]
    p["many_to_many"] = bool(p["many_to_many"])
    if p["rbh_mode"] not in ("family", "strict"):
        p["rbh_mode"] = "family"
    return p


def read_results(job_dir: str | Path) -> dict[str, object] | None:
    """读取 `Results_family/` 的产物（`og_family_read_results`）。"""
    d = Path(str(job_dir)) / RESULTS_DIRNAME
    if not d.is_dir():
        return None

    def rd(name: str):
        f = d / name
        if not f.is_file():
            return None
        return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, na_values=[])

    m = d / "METHODS.txt"
    return {"dir": str(d), "hits": rd("hits.tsv"), "summary": rd("summary.tsv"),
            "matrix": rd("matrix.tsv"), "forward_only": rd("forward_only.tsv"),
            "fasta_all": str(d / "hits_all.faa"),
            "methods": (m.read_text(encoding="utf-8").rstrip("\n") if m.is_file() else "")}


# =============================================================================
# 一站式计算（需要注入比对器）
# =============================================================================

@dataclass
class FamilyResult:
    ok: bool
    results_dir: str | None = None
    report: dict[str, object] | None = None
    error: str | None = None
    cancelled: bool = False


def compute(ref_path: str | Path, genome_paths: Sequence[str | Path],
            genomes: Sequence[str], out_dir: str | Path,
            params_in: dict[str, object] | None = None,
            aligner: Aligner | None = None,
            status: dict[str, object] | None = None,
            log: Callable[[str], None] | None = None,
            progress: Callable[[float, int, str, str], None] | None = None,
            cancel: Callable[[], bool] | None = None) -> FamilyResult:
    """参考家族检索的一站式计算（`og_family_compute`）。

    与 R 版的差异只有一处，且是**必须**的：比对器由 `aligner` 注入。
    其余控制流逐条对齐 —— 输入复制到 ASCII 安全文件名、正向/反向两步、反向失败
    只降级不整体失败、全部失败必须报错、进度/取消时序。
    """
    st = status or {}
    p = params(params_in)
    say = (lambda *a: log("".join(str(v) for v in a))) if callable(log) else (lambda *a: None)

    genome_paths = [str(g) for g in genome_paths]
    genomes = [str(g) for g in genomes]
    N = len(genome_paths)
    if N < 1:
        return FamilyResult(ok=False, error="至少需要 1 个基因组 FASTA")
    if len(genomes) != N:
        genomes = [f"G{i:03d}" for i in range(1, N + 1)]

    out = Path(str(out_dir))
    work = out / "_work"
    inp = work / "input"
    inp.mkdir(parents=True, exist_ok=True)
    ref_work = inp / "ref.faa"
    try:
        ref_work.write_bytes(Path(str(ref_path)).read_bytes())
    except OSError:
        return FamilyResult(ok=False, error="参考文件无法复制到工作目录")
    g_work = [inp / f"g{i:03d}.faa" for i in range(1, N + 1)]
    for src, dst in zip(genome_paths, g_work):
        try:
            dst.write_bytes(Path(src).read_bytes())
        except OSError:
            return FamilyResult(ok=False, error="这些基因组文件无法复制："
                                + ", ".join(Path(s).name for s in genome_paths))

    ref_ids = list(F.read_fasta(ref_work).ids)
    if not ref_ids:
        return FamilyResult(ok=False, error="参考蛋白文件里没有读到任何序列")
    if len(set(ref_ids)) != len(ref_ids):
        return FamilyResult(ok=False, error="参考蛋白文件里有重复的序列 ID")

    (out / "hits").mkdir(parents=True, exist_ok=True)

    acc: list[pd.DataFrame | None] = []
    per: list[dict[str, object]] = []
    errs: dict[str, str] = {}

    for i in range(1, N + 1):
        if callable(cancel) and cancel():
            return FamilyResult(ok=False, cancelled=True, error="已取消")
        gn = genomes[i - 1]
        if callable(progress):
            progress((i - 1) / N, N, gn, f"第 {i}/{N} 个基因组")
        say(f"[{i}/{N}] {gn}")
        t0 = datetime.now()
        n_gene = len(F.fasta_ids(g_work[i - 1]))

        # ① 正向全命中
        try:
            if aligner is None:
                raise FamilyUnavailableError(
                    "未注入比对器：family 模式需要 orthologr（R）或外部 DIAMOND 驱动；"
                    "请传入 aligner=实现了 all_hits()/best_hits() 的对象")
            fwd = aligner.all_hits(str(ref_work), str(g_work[i - 1]), p)
        except Exception as exc:                       # noqa: BLE001
            errs[gn] = str(exc) or exc.__class__.__name__
            say("  失败（正向）：", errs[gn])
            per.append({"genome": gn, "ok": False, "error": errs[gn],
                        "n_gene_total": n_gene, "n_forward_bh": 0, "n_reverse_bh": 0,
                        "n_filtered": 0, "seconds": 0.0, "fasta": None})
            acc.append(None)
            continue

        # ② 候选子集 → ③ 反向最佳命中
        cand_ids = (list(dict.fromkeys(str(v) for v in fwd["subject_id"]))
                    if fwd is not None and len(fwd) else [])
        rev = empty_bh()
        if cand_ids:
            cand_fa = work / f"cand_{i:03d}.faa"
            sub = F.write_subset(g_work[i - 1], cand_ids, cand_fa)
            if sub["ok"] and int(sub["n_written"]) > 0:      # type: ignore[arg-type]
                try:
                    rev = aligner.best_hits(str(cand_fa), str(ref_work), p)
                except Exception as exc:                     # noqa: BLE001
                    # 反向失败不整体判失败：仍产出正向结果，但全部标为 forward_only
                    say("  反向比对失败（该基因组结果仅含正向命中）：", str(exc))
            cand_fa.unlink(missing_ok=True)

        # ④ 判定
        cls, n_filtered = classify(fwd, rev, ref_ids, p["min_identity"],  # type: ignore[arg-type]
                                   p["min_qcov"], str(p["rbh_mode"]),   # type: ignore[arg-type]
                                   bool(p["many_to_many"]))
        h = cls.copy()
        h.insert(0, "genome", [gn] * len(h))
        acc.append(h)

        # ⑤ 抽出命中序列
        hit_ids = [str(v) for v in h.loc[h["in_set"].astype(bool), "gene_id"]]
        fa_out = out / "hits" / f"{i:03d}_{fa_safe(gn)}.faa"
        F.write_subset(g_work[i - 1], hit_ids, fa_out)

        seconds = (datetime.now() - t0).total_seconds()
        per.append({"genome": gn, "ok": True, "error": "", "n_gene_total": n_gene,
                    "n_forward_bh": len(fwd) if fwd is not None else 0,
                    "n_reverse_bh": len(rev), "n_filtered": int(n_filtered),
                    "seconds": seconds, "fasta": str(fa_out)})
        n_hit = len(set(str(v) for v in h.loc[h["in_set"].astype(bool), "gene_id"]))
        n_pair = int(h["in_set"].astype(bool).sum())
        say(f"  正向 {len(fwd) if fwd is not None else 0} 条全命中 / 反向 {len(rev)} 条最佳命中"
            f" → {n_hit} 个基因、{n_pair} 条关系")

    n_ok = sum(1 for a in acc if a is not None)
    if n_ok == 0 and len(errs) >= N:
        first = next(iter(errs.values()))
        return FamilyResult(ok=False, error=f"全部 {N} 个基因组比对都失败了：{first}")

    frames = [a for a in acc if a is not None]
    hits = (pd.concat(frames, ignore_index=True) if frames
            else pd.concat([pd.DataFrame({"genome": pd.Series(dtype=object)}), empty_hits()],
                           axis=1))
    hits = hits.reset_index(drop=True)
    summ = summary(hits, genomes, per)
    mat = matrix(hits, genomes, ref_ids)
    forward_only = hits.loc[hits["rbh_class"] == "forward_only"]

    in_set_mask = hits["in_set"].astype(bool) if len(hits) else pd.Series(dtype=bool)
    report: dict[str, object] = {
        "engine": "orthologr",
        "engine_version": st.get("orthologr"),
        "diamond_version": st.get("diamond_version"),
        "mode": "family",
        "method": "DIAMOND all-hits forward (E-value only) + reverse best-hit, anchored RBH",
        "params": p,
        "n_genomes": N,
        "genomes": list(genomes),
        "n_ref": len(ref_ids),
        "ref_ids": list(ref_ids),
        "per_genome": per,
        "n_hit_total": len(set(str(v) for v in hits.loc[in_set_mask, "gene_id"])),
        "n_pair_total": int(in_set_mask.sum()),
        "n_strict_total": int(((hits["rbh_class"] == "strict") & in_set_mask).sum()),
        "n_family_total": int(((hits["rbh_class"] == "family") & in_set_mask).sum()),
        "n_forward_only_total": int((hits["rbh_class"] == "forward_only").sum()),
        "results_dir": str(out),
        "errors": dict(errs),
        "warnings": ([f"{len(errs)}/{N} 个基因组比对失败，结果只包含成功的部分"]
                     if errs else []),
    }

    write(hits, summ, mat, forward_only, per, p, params_in or {}, ref_ids, st, report, out)
    if callable(progress):
        progress(1.0, N, "完成", "")
    return FamilyResult(ok=True, results_dir=str(out), report=report)


__all__ = [
    "BH_COLS", "RBH_CLASSES", "HITS_COLUMNS", "SUMMARY_COLUMNS", "DEFAULT_PARAMS",
    "RESULTS_DIRNAME", "FamilyUnavailableError", "Aligner", "FamilyResult",
    "fa_safe", "empty_bh", "empty_hits", "classify", "summary", "matrix", "methods",
    "params", "read_results", "compute",
]

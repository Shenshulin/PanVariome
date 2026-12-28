"""双向比对（RBH）三分类判定。**纯函数，不碰外部工具。**

三分类的定义（写歪就错的地方）
------------------------------
一行 = 一个 `(参考蛋白 r, 目标基因 g)` 关系。三个等级：

| 等级 | 条件 |
|---|---|
| `strict` | `g` 在参考集里的最佳是 `r`，**且** `r` 在目标物种里的最佳是 `g` |
| `candidate` | 正向显著命中，但上述两个「最佳」至少有一个不成立 |
| `unresolved` | 参考蛋白 `r` 在目标物种里**完全没有任何显著命中** |

`candidate` 必须带 `candidate_reason`，因为「没通过严格 RBH」有很多种原因，
混成一句「候选」就等于把信息丢了（任务书第九节第 10 条：不确定要告警，
不许静默匹配）。

| `candidate_reason` | 含义 |
|---|---|
| `not_best_in_ref` | `g` 在参考集里的最佳是另一个成员 `r2`（家族内竞争） |
| `not_best_in_target` | `r` 在目标物种里的最佳是另一个基因 `g2`（旁系同源/多拷贝） |
| `not_best_both` | 两个方向都不是最佳 |
| `no_reverse_hit` | `r` 在反向比对里没有任何命中（可能超出阈值或未建库） |

### 适用范围

本模块只服务于 DIAMOND 证据运行：把双向 DIAMOND 命中转成可解释的三分类证据，
独立实现，不与 B1/B2 家族结果合并。

### tie-break：必须显式，不能靠 BLAST 的输出顺序

同分命中在真实数据里非常常见（旁系同源、重复基因、同一家族的串联拷贝）。
BLAST 对同分结果的输出顺序**不保证稳定**（与线程数、库的构建顺序有关），
所以「取第一行」会让同一份数据在不同机器上判定出不同结果。

这里的规则（`TIE_BREAK`）：

1. `bitscore` 降序
2. `evalue` 升序
3. 对方 ID 的**码位序**升序（不是 locale 序 —— 后者依赖系统语言环境）

三条走完仍完全相同才算真并列，此时取哪条都不影响结论（两条 ID 相同）。
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields
from typing import Iterable, Mapping, Sequence

import pandas as pd

from panvariome.integrations.blast import BLAST_COLS, empty_table

#: tie-break 口径标识（写进报告，便于跨版本比对）
TIE_BREAK = "bitscore-desc,evalue-asc,id-codepoint-asc"

#: 三分类（顺序即排序权重）
RBH_CLASSES: tuple[str, ...] = ("strict", "candidate", "unresolved")

#: `candidate` 的原因
CANDIDATE_REASONS: tuple[str, ...] = (
    "not_best_in_ref", "not_best_in_target", "not_best_both", "no_reverse_hit",
)

#: `unresolved` 的原因
UNRESOLVED_REASONS: tuple[str, ...] = ("no_forward_hit",)

#: 原因的中文释义（报告与 CLI 用）
REASON_LABEL: dict[str, str] = {
    "not_best_in_ref": "该基因在参考家族内的最佳是另一成员",
    "not_best_in_target": "该参考蛋白在目标物种内的最佳是另一基因",
    "not_best_both": "两个方向的最佳都不是彼此",
    "no_reverse_hit": "该参考蛋白反向比对无命中",
    "no_forward_hit": "该参考蛋白在目标物种中无显著命中",
}

#: `hits.tsv` 的列序
HITS_COLUMNS: tuple[str, ...] = (
    "ref_id", "gene_id", "rbh_class", "candidate_reason",
    "best_ref_id", "best_gene_id",
    "pident", "evalue", "bitscore", "qcovhsp", "alig_length",
    "n_ref_hits_of_gene",
)


def empty_hits() -> pd.DataFrame:
    """列齐、类型正确的空表（零命中时下游不必写特例）。"""
    dtypes: dict[str, object] = {
        "ref_id": object, "gene_id": object, "rbh_class": object,
        "candidate_reason": object, "best_ref_id": object, "best_gene_id": object,
        "pident": "float64", "evalue": "float64", "bitscore": "float64",
        "qcovhsp": "float64", "alig_length": "int64", "n_ref_hits_of_gene": "int64",
    }
    return pd.DataFrame({k: pd.Series(dtype=v) for k, v in dtypes.items()},
                        columns=list(HITS_COLUMNS))


@dataclass(slots=True)
class RbhParams:
    """判定的全部可调参数。**每个字段都要写进报告。**

    任务书第九节第 8 条：「阈值必须可配置，且必须写入报告」。只写 evalue 不够 ——
    同样是 1e-5，配上 `min_identity=30` 和不配，结果差一倍，事后无法复现。
    """

    evalue: float = 1e-5
    max_target_seqs: int = 5000
    #: 每个 query-subject 对保留几个 HSP。**必须是 1**：BLAST 默认 0 是不限制，
    #: 会让同一个基因对出现十几个 HSP（实测 5 倍膨胀），判定层再做去重是白做。
    max_hsps: int = 1
    threads: int = 2
    #: 附加阈值（0 表示不启用）
    min_identity: float = 0.0
    min_qcov: float = 0.0
    #: `-seg` 低复杂度屏蔽（BLAST 默认 yes）
    seg: str = "yes"
    #: 单次 BLAST 调用的超时秒数
    timeout: float | None = None
    #: 结果是否保留多对多（任务书 B1：保留全部候选）
    many_to_many: bool = True

    def as_dict(self) -> dict[str, object]:
        return {
            "evalue": self.evalue,
            "max_target_seqs": self.max_target_seqs,
            "max_hsps": self.max_hsps,
            "threads": self.threads,
            "min_identity": self.min_identity,
            "min_qcov": self.min_qcov,
            "seg": self.seg,
            "timeout": self.timeout,
            "many_to_many": self.many_to_many,
            "tie_break": TIE_BREAK,
        }


@dataclass(slots=True)
class RbhStats:
    """判定统计。字段稳定，测试直接断言。"""

    n_fwd_raw: int = 0
    n_fwd_dedup: int = 0
    n_fwd_kept: int = 0
    n_fwd_filtered: int = 0
    n_rev_raw: int = 0
    n_rev_dedup: int = 0
    n_relations: int = 0
    n_strict: int = 0
    n_candidate: int = 0
    n_unresolved: int = 0
    n_ref_total: int = 0
    n_ref_with_hit: int = 0
    n_ref_without_hit: int = 0
    n_gene_total: int = 0
    n_gene_hit: int = 0
    n_gene_strict: int = 0

    def as_dict(self) -> dict[str, int]:
        # 不能读 `__dict__`：`slots=True` 的 dataclass 没有实例字典
        return {f.name: int(getattr(self, f.name)) for f in fields(self)}


@dataclass(slots=True)
class RbhResult:
    """判定结果。"""

    hits: pd.DataFrame = field(default_factory=empty_hits)
    stats: RbhStats = field(default_factory=RbhStats)
    #: 参考蛋白里完全没有正向命中的那些（与 hits 里 unresolved 行一一对应）
    missing_refs: list[str] = field(default_factory=list)

    def by_class(self, cls: str) -> pd.DataFrame:
        return self.hits.loc[self.hits["rbh_class"] == cls].reset_index(drop=True)


# =============================================================================
# 最佳命中（tie-break 在这里落地）
# =============================================================================


def _best_of(df: pd.DataFrame, group_col: str, value_col: str
             ) -> dict[str, tuple[tuple[float, float, str], str]]:
    """按 `group_col` 分组，取 `value_col` 的「最佳」。

    最佳的定义就是 `TIE_BREAK`：bitscore 降序 → evalue 升序 → ID 码位序升序。
    返回 `{组: ((排序键...), 最佳值)}`，排序键保留下来便于诊断。
    """
    best: dict[str, tuple[tuple[float, float, str], str]] = {}
    if len(df) == 0:
        return best
    groups = df[group_col].astype(str).to_numpy()
    values = df[value_col].astype(str).to_numpy()
    bits = pd.to_numeric(df["bitscore"], errors="coerce").to_numpy(dtype="float64")
    evals = pd.to_numeric(df["evalue"], errors="coerce").to_numpy(dtype="float64")
    for g, v, b, e in zip(groups, values, bits, evals):
        # NaN 排在最后（真实数据里不该出现，但别让它变成「最小」）
        bb = -b if b == b else float("inf")
        ee = e if e == e else float("inf")
        key = (bb, ee, v)
        cur = best.get(g)
        if cur is None or key < cur[0]:
            best[g] = (key, v)
    return best


def _apply_thresholds(df: pd.DataFrame, params: RbhParams) -> tuple[pd.DataFrame, int]:
    """正向附加阈值（identity / qcov）。返回 `(保留的行, 被挡掉的行数)`。"""
    if len(df) == 0:
        return df, 0
    if params.min_identity <= 0 and params.min_qcov <= 0:
        return df, 0
    ident = pd.to_numeric(df["pident"], errors="coerce")
    cov = pd.to_numeric(df["qcovhsp"], errors="coerce")
    keep = (ident >= params.min_identity) & (cov >= params.min_qcov)
    keep = keep.fillna(False)
    return df.loc[keep].reset_index(drop=True), int((~keep).sum())


def _dedup_pairs(df: pd.DataFrame, qcol: str, scol: str,
                 params: RbhParams) -> pd.DataFrame:
    """同一 `(query, subject)` 只留最佳的一条（多 HSP 时的兜底）。

    `blastp` 默认 `-max_hsps 0` 已经是「每对只报最佳」，这一步是为了防止
    调用方传了别的参数导致同一个对出现多行 —— 出现的话按同一套 tie-break 收。
    """
    if len(df) <= 1:
        return df
    bits = pd.to_numeric(df["bitscore"], errors="coerce").fillna(float("-inf"))
    evals = pd.to_numeric(df["evalue"], errors="coerce").fillna(float("inf"))
    order = sorted(
        range(len(df)),
        key=lambda i: (-float(bits.iat[i]), float(evals.iat[i]),
                       str(df[scol].iat[i])),
    )
    seen: set[tuple[str, str]] = set()
    keep: list[int] = []
    for i in order:
        k = (str(df[qcol].iat[i]), str(df[scol].iat[i]))
        if k in seen:
            continue
        seen.add(k)
        keep.append(i)
    return df.iloc[keep].reset_index(drop=True)


# =============================================================================
# 主判定
# =============================================================================


def classify(
    fwd: pd.DataFrame | None,
    rev: pd.DataFrame | None,
    ref_ids: Sequence[str],
    params: RbhParams | None = None,
    *,
    gene_ids: Iterable[str] | None = None,
) -> RbhResult:
    """由正向全命中表与反向全命中表判定三分类。

    Parameters
    ----------
    fwd
        `R → G` 的 `-outfmt 6` 结果（`qseqid` 是参考蛋白，`sseqid` 是目标基因）。
    rev
        `G → R` 的结果（`qseqid` 是目标基因，`sseqid` 是参考蛋白）。
    ref_ids
        参考蛋白全集。**必须给全**：`unresolved` 是「参考蛋白在目标物种中
        无命中」，不给全集就算不出这一类（也不能从 `fwd` 反推）。
    params
        参数；`None` 用默认值。
    gene_ids
        目标物种基因全集（可选，只用于统计 `n_gene_total`）。

    Returns
    -------
    `RbhResult`：`hits` 表 + `stats` + `missing_refs`。

    Notes
    -----
    空输入（`fwd` 为 `None` 或零行）**不是错误**：参考集在这个物种里一条都没
    命中是合法结果（该通路整体缺失）。此时每一行都是 `unresolved`，
    `stats.n_strict == 0`，并由调用方决定是否告警。
    """
    p = params or RbhParams()
    stats = RbhStats(n_ref_total=len(ref_ids))
    out = empty_hits()

    fwd_df = fwd if fwd is not None else empty_table()
    rev_df = rev if rev is not None else empty_table()
    stats.n_fwd_raw = int(len(fwd_df))
    stats.n_rev_raw = int(len(rev_df))

    # --- 1. 附加阈值 + 去重 ------------------------------------------------
    # ⚠ 顺序很重要：「最佳命中」必须在**加附加阈值之前**算。
    #   `min_identity=40` 是「我只要 40% 以上的关系」，不是「我把 40% 以下的
    #   命中当没发生过」。若先用阈值过滤再取最佳，一个基因的最佳命中被挡掉后，
    #   次优的会顶上来被标成 strict —— 这是凭阈值伪造出的严格 RBH。
    fwd_n0, rev_n0 = len(fwd_df), len(rev_df)
    fwd_df = _dedup_pairs(fwd_df, "qseqid", "sseqid", p)
    rev_df = _dedup_pairs(rev_df, "qseqid", "sseqid", p)
    stats.n_fwd_dedup = fwd_n0 - len(fwd_df)
    stats.n_rev_dedup = rev_n0 - len(rev_df)
    kept, n_filtered = _apply_thresholds(fwd_df, p)
    stats.n_fwd_filtered = n_filtered
    stats.n_fwd_kept = int(len(kept))

    # --- 2. 双向「最佳」 ----------------------------------------------------
    # `fwd` = R→G：query 是参考蛋白，subject 是目标基因。
    # `rev` = G→R：query 是目标基因，subject 是参考蛋白。
    #
    # best_ref_of_gene[g] = 「g 在参考集里的最佳」→ 从 **rev** 按 query=g 取最佳 subject
    #   （不能用 fwd 的 subject 分组：那是「哪个参考命中了 g」，最佳参考要靠
    #    g 自己当 query 跑出来的评分，两个方向的评分不对称 —— 长度不同、SEG 屏蔽不同）
    # best_gene_of_ref[r] = 「r 在目标物种里的最佳」→ 从 **fwd** 按 query=r 取最佳 subject
    best_ref_of_gene = {k: v for k, (_, v) in
                        _best_of(rev_df, "qseqid", "sseqid").items()}
    best_gene_of_ref = {k: v for k, (_, v) in
                        _best_of(fwd_df, "qseqid", "sseqid").items()}
    # 反向比对里**出现过**的基因（即确实当过 query 且有命中）。
    # 用它区分「反向没跑/没命中」与「反向跑出了别的结果」—— 这两种在报告里
    # 是完全不同的问题（前者要查流程，后者是真实的旁系同源）。
    rev_genes = set(rev_df["qseqid"].astype(str)) if len(rev_df) else set()

    # --- 3. 逐关系判定 ------------------------------------------------------
    if len(kept):
        q = kept["qseqid"].astype(str).to_numpy()      # ref
        s = kept["sseqid"].astype(str).to_numpy()      # gene
        pident = pd.to_numeric(kept["pident"], errors="coerce").to_numpy("float64")
        evalue = pd.to_numeric(kept["evalue"], errors="coerce").to_numpy("float64")
        bits = pd.to_numeric(kept["bitscore"], errors="coerce").to_numpy("float64")
        qcov = pd.to_numeric(kept["qcovhsp"], errors="coerce").to_numpy("float64")
        alen = pd.to_numeric(kept["length"], errors="coerce").fillna(0).to_numpy("int64")

        cnt: dict[str, int] = {}
        for g in s:
            cnt[g] = cnt.get(g, 0) + 1

        rows: list[dict[str, object]] = []
        for i in range(len(q)):
            ref, gene = q[i], s[i]
            g_best = best_ref_of_gene.get(gene, "")
            r_best = best_gene_of_ref.get(ref, "")
            is_best_in_ref = g_best == ref
            is_best_in_target = r_best == gene

            if is_best_in_ref and is_best_in_target:
                cls, reason = "strict", ""
            else:
                cls = "candidate"
                # 优先级：反向缺失是最根本的原因，要先报。
                # 否则「反向根本没跑这个基因」会被归到 `not_best_both`
                # （因为 g_best 也是空的），用户看到的是「两个方向都不对」，
                # 而去查方向问题就查不到了。
                if gene not in rev_genes:
                    reason = "no_reverse_hit"
                elif not is_best_in_ref and not is_best_in_target:
                    reason = "not_best_both"
                elif not is_best_in_ref:
                    reason = "not_best_in_ref"
                else:
                    reason = "not_best_in_target"

            rows.append({
                "ref_id": ref, "gene_id": gene, "rbh_class": cls,
                "candidate_reason": reason,
                "best_ref_id": g_best, "best_gene_id": r_best,
                "pident": pident[i], "evalue": evalue[i], "bitscore": bits[i],
                "qcovhsp": qcov[i], "alig_length": int(alen[i]),
                "n_ref_hits_of_gene": cnt[gene],
            })
        out = pd.DataFrame(rows, columns=list(HITS_COLUMNS))

        stats.n_strict = int((out["rbh_class"] == "strict").sum())
        stats.n_candidate = int((out["rbh_class"] == "candidate").sum())

        # 非多对多：每个基因只留一条（strict 优先，其次 bitscore）
        if not p.many_to_many:
            rank = {c: k for k, c in enumerate(RBH_CLASSES)}
            order = sorted(range(len(out)),
                           key=lambda i: (str(out["gene_id"].iat[i]),
                                          rank[str(out["rbh_class"].iat[i])],
                                          -float(out["bitscore"].iat[i])))
            seen_g: set[str] = set()
            keep_idx: list[int] = []
            for i in order:
                g = str(out["gene_id"].iat[i])
                if g in seen_g:
                    continue
                seen_g.add(g)
                keep_idx.append(i)
            out = out.iloc[sorted(keep_idx)].reset_index(drop=True)

    # --- 4. 参考蛋白侧的无命中（unresolved） --------------------------------
    # `hit_refs` 取自**过滤后的正向表**，不是 `out` 的 ref_id：
    # `many_to_many=False` 会把同一基因的多条关系裁到一条，被裁掉的参考蛋白
    # 明明在正向表里有命中，不该被记成「无显著命中」。
    hit_refs = set(kept["qseqid"].astype(str)) if len(kept) else set()
    missing = [str(r) for r in ref_ids if str(r) not in hit_refs]
    if missing:
        unres = pd.DataFrame({
            "ref_id": missing,
            "gene_id": "",
            "rbh_class": "unresolved",
            "candidate_reason": "no_forward_hit",
            "best_ref_id": "",
            "best_gene_id": "",
            "pident": float("nan"),
            "evalue": float("nan"),
            "bitscore": float("nan"),
            "qcovhsp": float("nan"),
            "alig_length": 0,
            "n_ref_hits_of_gene": 0,
        }, columns=list(HITS_COLUMNS))
        out = pd.concat([out, unres], ignore_index=True)

    # --- 5. 排序（class 权重 → ref → gene，全部码位序） --------------------
    if len(out):
        rank = {c: k for k, c in enumerate(RBH_CLASSES)}
        order = sorted(range(len(out)),
                       key=lambda i: (rank[str(out["rbh_class"].iat[i])],
                                      str(out["ref_id"].iat[i]),
                                      str(out["gene_id"].iat[i])))
        out = out.iloc[order].reset_index(drop=True)
        for c in ("alig_length", "n_ref_hits_of_gene"):
            out[c] = out[c].astype("int64")

    stats.n_relations = int((out["rbh_class"] != "unresolved").sum()) if len(out) else 0
    stats.n_unresolved = int((out["rbh_class"] == "unresolved").sum()) if len(out) else 0
    stats.n_ref_with_hit = len(hit_refs)
    stats.n_ref_without_hit = max(0, stats.n_ref_total - stats.n_ref_with_hit)
    if gene_ids is not None:
        gset = {str(g) for g in gene_ids}
        stats.n_gene_total = len(gset)
        hit_genes = set(out.loc[out["rbh_class"] != "unresolved", "gene_id"].astype(str))
        stats.n_gene_hit = len(hit_genes & gset)
        strict_genes = set(out.loc[out["rbh_class"] == "strict", "gene_id"].astype(str))
        stats.n_gene_strict = len(strict_genes & gset)

    return RbhResult(hits=out, stats=stats, missing_refs=missing)


def relations_of_gene(hits: pd.DataFrame, gene_id: str) -> pd.DataFrame:
    """取某个基因的全部关系（按 class 权重，已排序，不需要再排）。"""
    if len(hits) == 0:
        return empty_hits()
    return hits.loc[hits["gene_id"].astype(str) == str(gene_id)].reset_index(drop=True)


def gene_level_summary(hits: pd.DataFrame) -> pd.DataFrame:
    """基因级汇总：每个基因一条，`gene_class` 取该基因关系里的最高等级。

    `strict > candidate`。一个基因没有任何关系时不会出现在这里 —— 「没命中」的
    基因是未知集合（目标物种可能有十万个基因，不能逐个列），统计上只在
    `stats.n_gene_total - n_gene_hit` 里体现。
    """
    if len(hits) == 0:
        return pd.DataFrame(columns=["gene_id", "gene_class", "n_relations",
                                     "best_ref_id", "best_bitscore"])
    rel = hits.loc[hits["rbh_class"] != "unresolved"]
    if len(rel) == 0:
        return pd.DataFrame(columns=["gene_id", "gene_class", "n_relations",
                                     "best_ref_id", "best_bitscore"])
    rank = {"strict": 0, "candidate": 1}
    rows: list[dict[str, object]] = []
    by_gene: dict[str, list[int]] = {}
    gcol = rel["gene_id"].astype(str).to_numpy()
    for i, g in enumerate(gcol):
        by_gene.setdefault(str(g), []).append(i)
    for g, idx in by_gene.items():
        idx_sorted = sorted(idx, key=lambda i: (rank[str(rel["rbh_class"].iat[i])],
                                                -float(rel["bitscore"].iat[i]),
                                                str(rel["ref_id"].iat[i])))
        top = idx_sorted[0]
        rows.append({
            "gene_id": g,
            "gene_class": str(rel["rbh_class"].iat[top]),
            "n_relations": len(idx),
            "best_ref_id": str(rel["ref_id"].iat[top]),
            "best_bitscore": float(rel["bitscore"].iat[top]),
        })
    df = pd.DataFrame(rows)
    order = sorted(range(len(df)),
                   key=lambda i: (rank[str(df["gene_class"].iat[i])],
                                  str(df["gene_id"].iat[i])))
    return df.iloc[order].reset_index(drop=True)


def reason_counts(hits: pd.DataFrame) -> dict[str, int]:
    """`candidate_reason` 的分布（报告要它，用来判断「为什么这么多候选」）。"""
    if len(hits) == 0:
        return {}
    sub = hits.loc[hits["candidate_reason"].astype(str) != ""]
    if len(sub) == 0:
        return {}
    counts: dict[str, int] = {}
    for r in sub["candidate_reason"].astype(str):
        counts[r] = counts.get(r, 0) + 1
    return {k: counts[k] for k in sorted(counts)}


def as_report(hits: pd.DataFrame, params: RbhParams | None = None,
              tools: Mapping[str, object] | None = None) -> dict[str, object]:
    """把结果整理成可写 JSON 的块（参数 + 版本 + 分布）。"""
    p = params or RbhParams()
    return {
        "params": p.as_dict(),
        "tie_break": TIE_BREAK,
        "classes": list(RBH_CLASSES),
        "reason_counts": reason_counts(hits),
        "reason_label": {k: REASON_LABEL.get(k, k) for k in REASON_LABEL},
        "tools": dict(tools or {}),
        "columns": list(HITS_COLUMNS),
        "blast_columns": list(BLAST_COLS),
    }


__all__ = [
    "TIE_BREAK", "RBH_CLASSES", "CANDIDATE_REASONS", "UNRESOLVED_REASONS",
    "REASON_LABEL", "HITS_COLUMNS",
    "RbhParams", "RbhStats", "RbhResult",
    "empty_hits", "classify", "relations_of_gene", "gene_level_summary",
    "reason_counts", "as_report",
]

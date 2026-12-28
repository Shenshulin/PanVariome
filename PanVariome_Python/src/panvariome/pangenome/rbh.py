"""RBH 基因对 → 连通分量（并查集）。

R 源：`R/og_local.R`（`.og_pair_index` / `og_pairs_cluster`）。

三个必须保留的口径：

1. **单成员组不计入 OG**（`clusters <- grp[sizes >= 2L]`），它们进 `unassigned`；
2. **组内排序**：先按物种的**首次出现顺序**，再按基因名（locale 序，大小写不敏感）；
3. **组间排序**：成员多的在前；同大小按**首元素**的 locale 序。

⚠ 顺序不是可有可无的细节：`OG%07d` 的编号就是按最终 `clusters` 顺序发的，
组间顺序一变，写出去的 Orthogroups.tsv 整张表都不同。
"""

from __future__ import annotations

from typing import Mapping, Sequence

import pandas as pd

#: 节点 key 的分隔符（`paste0(q_sp, "|", q_id)`）。
NODE_SEP = "|"


def _locale_key(s: str) -> tuple[str, str]:
    """R 的 `order()` 在 `en_US.UTF-8` 下的等价排序键：大小写不敏感，同键再按原样。"""
    return (s.lower(), s)


def pair_index(n: int) -> pd.DataFrame:
    """全部物种对（`.og_pair_index`，等价于 `utils::combn(n, 2L)`，1-based）。

    顺序与 combn 一致：**第一个下标变得最慢** → `(1,2) (1,3) (1,4) (2,3) ...`。
    """
    if n < 2:
        return pd.DataFrame({"i": pd.Series(dtype="int64"), "j": pd.Series(dtype="int64")})
    i_col: list[int] = []
    j_col: list[int] = []
    for i in range(1, n):
        for j in range(i + 1, n + 1):
            i_col.append(i)
            j_col.append(j)
    return pd.DataFrame({"i": i_col, "j": j_col})


def _node_key(sp: object, gene: object) -> str:
    return f"{sp}{NODE_SEP}{gene}"


def cluster_pairs(nodes: Mapping[str, str] | Sequence[str],
                  pairs: pd.DataFrame | None) -> dict[str, object]:
    """把 RBH 基因对聚成连通分量（`og_pairs_cluster`）。

    Parameters
    ----------
    nodes
        `{节点 key: 物种名}`，key 形如 `物种|基因`。**必须保持输入顺序** —— 它同时
        决定了物种排序权重与「同一物种内」的先后。也接受 `Sequence[str]`（此时
        物种取 key 里 `|` 之前的部分，等价于自己拼一份）。
    pairs
        `DataFrame(q_sp, q_id, s_sp, s_id)`；空表表示没有任何 RBH 边。

    Returns
    -------
    `{"clusters": [[key, ...], ...], "unassigned": [key, ...]}`
    """
    if isinstance(nodes, Mapping):
        key = [str(k) for k in nodes.keys()]
        sp_of = {str(k): str(v) for k, v in nodes.items()}
    else:
        key = [str(v) for v in nodes]
        sp_of = {k: k.split(NODE_SEP, 1)[0] if NODE_SEP in k else "" for k in key}
    if not key:
        return {"clusters": [], "unassigned": []}

    idx = {k: i for i, k in enumerate(key)}
    lab = list(range(len(key)))

    e1: list[int] = []
    e2: list[int] = []
    if pairs is not None and len(pairs):
        for row in pairs.itertuples(index=False):
            a = idx.get(_node_key(row.q_sp, row.q_id))
            b = idx.get(_node_key(row.s_sp, row.s_id))
            if a is None or b is None:
                continue
            e1.append(a)
            e2.append(b)

    if e1:
        # 迭代取最小标号直到不再变化（RBH 图直径小，几轮就收敛）。
        # 注意 R 版是「每轮用**当前** lab 算边两端最小值」，不是一次性建图，
        # 但两者收敛到同一个连通分量（每组的标号 = 组内最小下标）。
        while True:
            best: dict[int, int] = {}
            for a, b in zip(e1, e2):
                m = lab[a] if lab[a] < lab[b] else lab[b]
                for node in (a, b):
                    cur = best.get(node)
                    if cur is None or m < cur:
                        best[node] = m
            changed = [n for n, m in best.items() if m < lab[n]]
            if not changed:
                break
            for n in changed:
                lab[n] = best[n]

    groups: dict[int, list[str]] = {}
    for k, l in zip(key, lab):
        groups.setdefault(l, []).append(k)

    # 组顺序：标号升序（R 的 split(factor(numeric)) 按数值升序）
    ordered = [groups[l] for l in sorted(groups)]
    sp_rank: dict[str, int] = {}
    for k in key:
        sp = sp_of.get(k, "")
        sp_rank.setdefault(sp, len(sp_rank) + 1)

    clusters_raw: list[list[str]] = []
    unassigned: list[str] = []
    for grp in ordered:
        if len(grp) < 2:
            unassigned.extend(grp)
            continue
        clusters_raw.append(sorted(
            grp,
            key=lambda v: (sp_rank.get(sp_of.get(v, ""), 0),
                           _locale_key(_gene_part(v)))))

    # 组间：成员多的在前；同大小按首元素的 locale 序
    clusters = sorted(clusters_raw,
                      key=lambda v: (-len(v), _locale_key(v[0])))
    return {"clusters": clusters, "unassigned": unassigned}


def _gene_part(k: str) -> str:
    """`sub("^[^|]*\\\\|", "", v)`：去掉第一个 `|` 及之前的部分。"""
    i = k.find(NODE_SEP)
    return "" if i < 0 else k[i + 1:]


def species_part(k: str) -> str:
    """`sub("\\\\|.*$", "", v)`：取第一个 `|` 之前的物种名。"""
    i = k.find(NODE_SEP)
    return k if i < 0 else k[:i]


def gene_of(k: str) -> str:
    """基因 ID（`|` 之后的部分）；无分隔符时返回空串（与 R 的 `sub` 一致）。"""
    return _gene_part(k)


__all__ = ["NODE_SEP", "pair_index", "cluster_pairs", "species_part", "gene_of"]

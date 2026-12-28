"""OrthoFinder **结果导入** → 证据包（只读，不执行 OrthoFinder）。

复用 `pangenome/orthofinder.py` 的全部解析函数，不写第二份 TSV 解析。
输出口径：

* 同一 OG 内、不同物种间的基因对 → `candidate_homolog`；
  OG 成员本身**不**自动升级为 ortholog；
* Orthogroups / GeneCount 先做自算交叉校验，对不上就直接报错（不静默丢数）；
* 只有真的存在基因树文件时才填 `gene_tree` 证据；物种树只记 provenance；
* 每个 OG 的成对展开默认上限 500 对，截断必须写进 provenance（不偷偷截断）。
"""

from __future__ import annotations

from itertools import combinations
from pathlib import Path
from typing import Any

from panvariome.pangenome import orthofinder as of

from .models import (
    STATUS_NOT_RUN, STATUS_PRESENT, EvidenceError, EvidenceItem, HomologyEvidence,
)

DEFAULT_MAX_PAIRS_PER_OG = 500
GENE_TREE_DIRS = ("Gene_Trees", "Gene_Trees_rooted")
GENE_TREE_SUFFIXES = (".treefile", ".tre", ".nwk", ".newick")


def _gene_tree_file(results_dir: Path, og: str) -> Path | None:
    for d in GENE_TREE_DIRS:
        base = results_dir / d
        if not base.is_dir():
            continue
        for suffix in GENE_TREE_SUFFIXES:
            p = base / f"{og}{suffix}"
            if p.is_file() and p.stat().st_size:
                return p
    return None


def _provenance(results_dir: Path, source_run: str, *, og: str,
                species_a: str, species_b: str, n_total: int, n_kept: int,
                check: dict[str, Any], unassigned: dict[str, Any],
                hog: dict[str, Any], species_tree: Path | None) -> dict[str, Any]:
    prov: dict[str, Any] = {
        "Source_Run": source_run or results_dir.name,
        "Source_Mode": "orthofinder-import",
        "Method": "orthofinder_orthogroups",
        "Results_Dir": str(results_dir),
        "Orthogroup_ID": og,
        "Species_A": species_a,
        "Species_B": species_b,
        "N_Pair_Total": n_total,
        "N_Pair_Kept": n_kept,
        "GeneCount_Check": bool(check.get("ok")),
        "GeneCount_Available": bool(check.get("available")),
        "Unassigned_Genes": int(unassigned.get("n") or 0),
    }
    if 0 < n_kept < n_total:
        prov["Truncation_Note"] = (
            f"每个 OG 默认最多展开 {n_kept} 对；原始 {n_total} 对未全量导入")
    hog_file = hog.get("file")
    if hog_file:
        prov["HOG_File"] = str(hog_file)
        prov["HOG_Level"] = str(hog.get("level") or "")
    if species_tree is not None:
        prov["Species_Tree"] = str(species_tree)
    return prov


def from_orthofinder_run(
    path: Path | str,
    *,
    source_run: str = "",
    max_pairs_per_og: int = DEFAULT_MAX_PAIRS_PER_OG,
) -> list[HomologyEvidence]:
    """读一个 OrthoFinder 结果目录，返回逐基因对的候选证据。"""
    found = of.find_results_dir(path)
    if not found.get("ok"):
        raise EvidenceError(str(found.get("message") or "OrthoFinder 结果目录不可用"))
    results_dir = Path(str(found["dir"]))

    og_res = of.read_orthogroups(results_dir)
    if not og_res.get("ok"):
        raise EvidenceError(str(og_res.get("message") or "Orthogroups.tsv 解析失败"))
    og_ids = [str(x) for x in og_res["og"]]
    species = [str(x) for x in og_res["species"]]
    members: dict[str, list[list[str]]] = {
        str(k): [list(v) for v in values] for k, values in og_res["members"].items()
    }

    calc = of.count_matrix(og_ids, species, members)
    check = of.cross_check(calc, of.read_gene_count(results_dir))
    if not check.get("ok"):
        raise EvidenceError(
            "OrthoFinder GeneCount 交叉校验失败，拒绝导入：" + str(check.get("message")))
    unassigned = of.read_unassigned(results_dir)
    hog = of.find_hog_file(results_dir)
    species_tree = results_dir.joinpath(*of.TREE_REL)
    if not species_tree.is_file():
        species_tree = None

    out: list[HomologyEvidence] = []
    for i, og in enumerate(og_ids):
        combos: list[tuple[str, str, str, str]] = []
        for sp_a, sp_b in combinations(species, 2):
            for gene_a in members.get(sp_a, [[]])[i]:
                for gene_b in members.get(sp_b, [[]])[i]:
                    combos.append((sp_a, str(gene_a), sp_b, str(gene_b)))
        n_total = len(combos)
        kept = combos if max_pairs_per_og <= 0 else combos[:max_pairs_per_og]
        tree = _gene_tree_file(results_dir, og)
        for sp_a, gene_a, sp_b, gene_b in kept:
            pair = HomologyEvidence(
                pair_id=f"orthofinder|{og}|{sp_a}:{gene_a}|{sp_b}:{gene_b}",
                ref_id=gene_a, candidate_id=gene_b,
                genome_id=sp_b, subgenome=None, relation_label="candidate_homolog",
                provenance=_provenance(
                    results_dir, source_run, og=og, species_a=sp_a, species_b=sp_b,
                    n_total=n_total, n_kept=len(kept), check=check,
                    unassigned=unassigned, hog=hog, species_tree=species_tree),
            )
            if tree is None:
                pair.add(EvidenceItem(
                    kind="gene_tree", value=None,
                    source_run=pair.provenance["Source_Run"],
                    method="orthofinder_import", status=STATUS_NOT_RUN,
                    note="结果目录没有该 OG 的基因树文件；物种树不足以支撑关系判定"))
            else:
                pair.add(EvidenceItem(
                    kind="gene_tree",
                    value={"orthogroup": og, "tree_file": str(tree),
                           "format": "newick", "interpreted": False},
                    source_run=pair.provenance["Source_Run"],
                    method="orthofinder_import", status=STATUS_PRESENT,
                    note="基因树文件已导入但未解析 support；关系标签仍需明确规则或人工确认"))
            pair.validate()
            out.append(pair)
    return out


__all__ = ["DEFAULT_MAX_PAIRS_PER_OG", "from_orthofinder_run"]

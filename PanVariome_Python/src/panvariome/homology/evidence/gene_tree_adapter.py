"""IQ-TREE 产物 → `gene_tree` 证据（只读，不自动升级关系标签）。

输入是一个已经跑完的 IQ-TREE 目录（含 ``<prefix>.treefile``，可选
``gene_tree_report.json``）。证据值只记录树文件、模型、支持值、最小共同分支
等**拓扑事实**；`relation_label` 原样保留，绝不因为建了树就自动改成
putative_ortholog / paralog / putative_homeolog。
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

from panvariome.core.exceptions import ParseError
from panvariome.integrations.newick import TreeInfo, pair_topology, parse_newick

from .models import (
    STATUS_MISSING, STATUS_PRESENT, EvidenceBundle, EvidenceError, EvidenceItem,
    HomologyEvidence,
)

REPORT_NAMES = ("gene_tree_report.json", "iqtree_report.json")


def _read_report(run_dir: Path) -> tuple[dict[str, Any], Path | None]:
    for name in REPORT_NAMES:
        p = run_dir / name
        if p.is_file():
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise EvidenceError(f"基因树报告无法读取：{p}（{exc}）") from exc
            return (data if isinstance(data, dict) else {}), p
    return {}, None


def _tree_path(run_dir: Path, report: dict[str, Any]) -> Path:
    raw = str(report.get("tree_file") or "").strip()
    path = Path(raw) if raw else None
    if path is not None and not path.is_absolute():
        path = run_dir / path
    if path is not None and path.is_file():
        return path
    found = sorted(run_dir.glob("*.treefile"))
    if not found:
        found = sorted(run_dir.glob("*/*.treefile"))
    if not found:
        raise EvidenceError(f"在 {run_dir} 找不到 .treefile（无法产生 gene_tree 证据）")
    return found[0]


def _load_tree(path: Path) -> TreeInfo:
    try:
        tree = parse_newick(path.read_text(encoding="utf-8", errors="replace"))
    except (OSError, ParseError) as exc:
        raise EvidenceError(f"基因树文件无法解析：{path}（{exc}）") from exc
    return tree


def _tree_value(
    tree: TreeInfo, tree_path: Path, report: dict[str, Any],
    ref: str, candidate: str,
) -> dict[str, Any]:
    prov_tree = dict(report.get("params") or {})
    inputs = dict(report.get("inputs") or {})
    value: dict[str, Any] = {
        "tree_file": str(tree_path),
        "newick": tree.newick[:2000],
        "n_leaves": len(tree.leaves),
        "model": str(prov_tree.get("model") or ""),
        "bootstrap": prov_tree.get("bootstrap"),
        "tool": str(report.get("tool") or prov_tree.get("program") or ""),
        "tool_version": str(report.get("tool_version") or report.get("version") or ""),
        "aligner": str(inputs.get("aligner") or ""),
        "msa": str(inputs.get("msa") or inputs.get("alignment") or ""),
    }
    topology = pair_topology(tree, ref, candidate)
    if topology is not None:
        value.update(topology)
    return value


def from_iqtree_run(
    run_dir: Path | str,
    *,
    source_run: str = "",
    pairs: Iterable[tuple[str, str]] = (),
    bundle: EvidenceBundle | None = None,
) -> list[HomologyEvidence]:
    """把这个建树目录的证据附加到指定候选对。

    `pairs` 给 ``(ref_id, candidate_id)``；`bundle` 给已有证据包时，自动取其中
    所有候选对。两者同时给定时取并集。没有任何候选对时返回空列表 —— 不会
    凭一棵树凭空造出 `candidate_homolog`。
    """
    root = Path(run_dir)
    if not root.is_dir():
        raise EvidenceError(f"IQ-TREE 运行目录不存在：{root}")
    report, report_path = _read_report(root)
    tree_path = _tree_path(root, report)
    tree = _load_tree(tree_path)
    source = source_run or root.name

    wanted: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    raw_pairs: list[tuple[str, str]] = list(pairs)
    if bundle is not None:
        raw_pairs += [(p.ref_id, p.candidate_id) for p in bundle.pairs]
    for ref, cand in raw_pairs:
        ref, cand = str(ref).strip(), str(cand).strip()
        if not ref or not cand or (ref, cand) in seen:
            continue
        seen.add((ref, cand))
        wanted.append((ref, cand))

    out: list[HomologyEvidence] = []
    for ref, cand in wanted:
        value = _tree_value(tree, tree_path, report, ref, cand)
        topology = pair_topology(tree, ref, cand)
        present = topology is not None
        item = EvidenceItem(
            kind="gene_tree", value=value if present else None,
            source_run=source, method="iqtree",
            status=STATUS_PRESENT if present else STATUS_MISSING,
            note="" if present else "候选对中至少有一方不是该树的叶节点；未编造拓扑证据",
        )
        pair = HomologyEvidence(
            pair_id=f"tree|{ref}|{cand}|{source}",
            ref_id=ref, candidate_id=cand,
            relation_label="candidate_homolog",
            provenance={
                "Source_Run": source,
                "Source_Mode": "gene-tree",
                "Method": "iqtree",
                "Tool_Version": str(report.get("tool_version") or report.get("version") or ""),
                "Report": str(report_path) if report_path else "",
                "Params": dict(report.get("params") or {}),
                "Tree_File": str(tree_path),
            },
        )
        pair.add(item)
        pair.validate()
        out.append(pair)
    return out


def merge_tree_pairs(bundle: EvidenceBundle, tree_pairs: Sequence[HomologyEvidence]) -> int:
    """按 (ref_id, candidate_id) 把树证据并入已有候选对；返回新增对数。

    不同来源的 `pair_id` 前缀不同（`rbh|` / `famseq|` / `tree|`），所以不能按
    pair_id 合并；这里按实际生物实体匹配，且只补空缺字段与证据。
    """
    added = 0
    for tp in tree_pairs:
        targets = [p for p in bundle.pairs
                   if p.ref_id == tp.ref_id and p.candidate_id == tp.candidate_id]
        if not targets:
            bundle.add(tp)
            added += 1
            continue
        for pair in targets:
            pair.merge(tp)
            pair.validate()
    return added


__all__ = ["REPORT_NAMES", "from_iqtree_run", "merge_tree_pairs"]

"""把**已经存在**的 Phase 3 产物转成证据包（只读，不重跑算法）。

只接 B1 家族产物：

* `family-sequence` → `sequence`（B1 家族级反向验证，不做严格 RBH）。

`family-mode --method pfam` 尚未接入：这里直接报错，不把 domain 结果伪装成
sequence 证据。Ks 同理，未接就是 `not_run`；基因树通过 `--gene-tree-run` 合并
IQ-TREE 产物，共线性通过 `--mcscanx-run` 合并 MCScanX 产物，各自只补一项。
"""

from __future__ import annotations

import json
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from .models import (
    STATUS_MISSING, STATUS_NOT_RUN, STATUS_PRESENT, EvidenceBundle,
    EvidenceError, EvidenceItem, HomologyEvidence,
)

def _read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def _find(run_dir: Path, names: Iterable[str]) -> Path:
    for name in names:
        p = run_dir / name
        if p.is_file():
            return p
    for name in names:
        hits = sorted(run_dir.glob(name))
        if hits:
            return hits[0]
    raise EvidenceError(f"在 {run_dir} 找不到产物：{', '.join(names)}")


def _report(run_dir: Path, names: Iterable[str]) -> tuple[dict[str, Any], Path | None]:
    try:
        path = _find(run_dir, names)
    except EvidenceError:
        return {}, None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise EvidenceError(f"报告 JSON 无法读取：{path}（{exc}）") from exc
    return (data if isinstance(data, dict) else {}), path


def _provenance(run_dir: Path, report: dict[str, Any], report_path: Path | None,
                *, source_run: str, source_mode: str, method: str) -> dict[str, Any]:
    return {
        "Source_Run": source_run or run_dir.name,
        "Source_Mode": source_mode,
        "Method": method,
        "Tool_Version": str(report.get("version") or ""),
        "Report": str(report_path) if report_path else "",
        "Params": dict(report.get("params") or {}),
        "Inputs": dict(report.get("inputs") or {}),
    }


def _num(value: Any) -> float | None:
    try:
        if value is None or str(value).strip() == "":
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def _value(row: pd.Series, mapping: dict[str, str]) -> dict[str, Any]:
    """只保留原始数值与字符串标识，不计算任何统一分数。"""
    out: dict[str, Any] = {}
    for key, col in mapping.items():
        raw = row.get(col, "")
        if raw is None or str(raw).strip() == "":
            continue
        if key in {"pident", "evalue", "bitscore", "qcovhsp", "alig_length",
                   "identity", "e_value", "bit_score", "query_coverage",
                   "subject_coverage", "alignment_length"}:
            out[key] = _num(raw)
        else:
            out[key] = str(raw)
    return out


def from_family_sequence_run(run_dir: Path | str, *,
                             source_run: str = "") -> list[HomologyEvidence]:
    """B1 家族产物 → sequence 证据；RBH 明确标 `not_run`（单向比对）。"""
    root = Path(run_dir)
    if not root.is_dir():
        raise EvidenceError(f"Family 运行目录不存在：{root}")
    table_path = _find(root, ("family_mode_members.tsv", "family_members.tsv"))
    report, report_path = _report(root, ("family_mode_report.json", "report.json"))
    method = str(report.get("method") or report.get("source_mode") or "").lower()
    df = _read_tsv(table_path)
    if method in {"pfam", "family-pfam"} or "Pfam_ID" in df.columns:
        raise EvidenceError(
            "这是 Pfam/HMM 产物，尚未接入证据层；未伪造 sequence 证据项。")
    prov_common = _provenance(root, report, report_path, source_run=source_run,
                              source_mode="family-sequence", method="blastp_family")
    out: list[HomologyEvidence] = []
    for _, row in df.iterrows():
        row_method = str(row.get("Method") or "").strip()
        if row_method and row_method != "blastp_family":
            continue
        protein = str(row.get("Protein_ID") or "").strip()
        ref = str(row.get("Reference_ID") or "").strip()
        if not protein or not ref:
            continue
        genome = str(row.get("Genome_ID") or "").strip()
        family = str(row.get("Family") or "").strip()
        seq_value = _value(row, {
            "identity": "Identity", "alignment_length": "Alignment_Length",
            "query_coverage": "Query_Coverage", "subject_coverage": "Subject_Coverage",
            "e_value": "E_value", "bit_score": "Bit_Score",
            "reference_rank": "Reference_Rank",
        })
        pair = HomologyEvidence(
            pair_id=f"famseq|{family}|{ref}|{protein}|{genome}",
            ref_id=ref, candidate_id=protein, genome_id=genome or None,
            subgenome=str(row.get("Subgenome") or "").strip() or None,
            gene_id=str(row.get("Gene_ID") or "").strip() or None,
            family_id=family, relation_label="candidate_homolog",
            provenance={**prov_common,
                        "Homology_Class": str(row.get("Homology_Class") or ""),
                        "Chromosome": str(row.get("Chromosome") or ""),
                        "Transcript_ID": str(row.get("Transcript_ID") or ""),
                        "Species": str(row.get("Species") or ""),
                        "Members_TSV": str(table_path)},
        )
        pair.add(EvidenceItem(kind="sequence", value=seq_value,
                              source_run=prov_common["Source_Run"],
                              method="blastp_family",
                              status=STATUS_PRESENT if seq_value else STATUS_MISSING,
                              note="" if seq_value else "比对数值字段缺失"))
        pair.add(EvidenceItem(
            kind="rbh", value=None, source_run=prov_common["Source_Run"],
            method="blastp_family", status=STATUS_NOT_RUN,
            note="B1 为家族级反向验证，不做严格 RBH，不产生 RBH 证据"))
        pair.validate()
        out.append(pair)
    return out


def collect_evidence(
    family_sequence_runs: Iterable[Path | str] = (),
    orthofinder_runs: Iterable[Path | str] = (),
    diamond_runs: Iterable[Path | str] = (),
    gene_tree_runs: Iterable[Path | str] = (),
    tree_pairs: Iterable[tuple[str, str]] = (),
    mcscanx_runs: Iterable[Path | str] = (),
    max_pairs_per_og: int = 500,
) -> EvidenceBundle:
    """汇总多个已存在的运行目录；同名 run 自动加序号，避免溯源覆盖。

    OrthoFinder 只导入结果（不执行）；DIAMOND 只读已经跑完的 hits 表；
    基因树与共线性按 (ref_id, candidate_id) 并入已有候选对，`tree_pairs`
    可为没有上游产物的候选对单独指定。共线性放在最后，这样能复用前面所有
    适配器已经建立的候选对。
    """
    from .diamond_adapter import from_diamond_run
    from .gene_tree_adapter import from_iqtree_run, merge_tree_pairs
    from .orthofinder_adapter import from_orthofinder_run
    from .synteny_adapter import from_mcscanx_run, merge_synteny_pairs

    bundle = EvidenceBundle()
    sources = (
        (from_family_sequence_run, family_sequence_runs, {}),
        (from_orthofinder_run, orthofinder_runs,
         {"max_pairs_per_og": max_pairs_per_og}),
        (from_diamond_run, diamond_runs, {}),
    )
    for adapter, runs, extra in sources:
        used: set[str] = set()
        for raw in runs:
            run = Path(raw)
            name = run.name or str(run)
            if name in used:
                i = 2
                while f"{name}#{i}" in used:
                    i += 1
                name = f"{name}#{i}"
            used.add(name)
            for pair in adapter(run, source_run=name, **extra):
                bundle.add(pair)
    used: set[str] = set()
    for raw in gene_tree_runs:
        run = Path(raw)
        name = run.name or str(run)
        if name in used:
            i = 2
            while f"{name}#{i}" in used:
                i += 1
            name = f"{name}#{i}"
        used.add(name)
        tree_pairs_found = from_iqtree_run(
            run, source_run=name, pairs=tree_pairs, bundle=bundle)
        merge_tree_pairs(bundle, tree_pairs_found)
    used = set()
    for raw in mcscanx_runs:
        run = Path(raw)
        name = run.name or str(run)
        if name in used:
            i = 2
            while f"{name}#{i}" in used:
                i += 1
            name = f"{name}#{i}"
        used.add(name)
        # tree_pairs 在这里复用为「显式指定的候选对」：用户用 --pair 指定的对，
        # 即使没有上游产物，也应该能附加共线性证据。
        merge_synteny_pairs(bundle, from_mcscanx_run(
            run, source_run=name, pairs=tree_pairs, bundle=bundle))
    bundle.validate()
    return bundle


__all__ = ["from_family_sequence_run", "collect_evidence"]

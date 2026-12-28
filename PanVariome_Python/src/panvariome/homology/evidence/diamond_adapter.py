"""DIAMOND runner + 证据适配。

执行侧复用 `integrations/diamond.py` 的建库/比对，判定侧使用证据模块内的
`diamond_rbh.classify`；证据侧只把已有的 hits 表转成 `sequence + rbh`
两类证据，`method=diamond_rbh`。
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import pandas as pd

from panvariome import __version__
from panvariome.homology import fasta
from panvariome.integrations import diamond

from . import diamond_rbh as rbh
from .models import (
    STATUS_PRESENT, EvidenceBundle, EvidenceError, EvidenceItem, HomologyEvidence,
)

HITS_FILE = "diamond_hits.tsv"
REPORT_FILE = "diamond_report.json"
_LABEL = {"strict": "strict_rbh", "candidate": "candidate_homolog",
          "unresolved": "unresolved"}


@dataclass
class DiamondEvidenceOutput:
    ok: bool
    out_dir: Path
    files: dict[str, Path] = field(default_factory=dict)
    report: dict[str, Any] = field(default_factory=dict)
    bundle: EvidenceBundle = field(default_factory=EvidenceBundle)


def _num(value: Any) -> float | None:
    try:
        if value is None or str(value).strip() == "":
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def from_diamond_run(run_dir: Path | str, *, source_run: str = "") -> list[HomologyEvidence]:
    """读 DIAMOND 证据运行目录（hits + report）→ evidence pairs。"""
    root = Path(run_dir)
    if not root.is_dir():
        raise EvidenceError(f"DIAMOND 运行目录不存在：{root}")
    hits_path = root / HITS_FILE
    if not hits_path.is_file():
        raise EvidenceError(f"在 {root} 找不到 {HITS_FILE}")
    report_path = root / REPORT_FILE
    report: dict[str, Any] = {}
    if report_path.is_file():
        try:
            report = json.loads(report_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise EvidenceError(f"DIAMOND 报告 JSON 无法读取：{report_path}（{exc}）") from exc
    df = pd.read_csv(hits_path, sep="\t", dtype=str, keep_default_na=False)
    prov_common: dict[str, Any] = {
        "Source_Run": source_run or root.name,
        "Source_Mode": "diamond-evidence",
        "Method": "diamond_rbh",
        "Tool_Version": str(report.get("tool_version") or ""),
        "Report": str(report_path) if report_path.is_file() else "",
        "Params": dict(report.get("params") or {}),
        "Inputs": dict(report.get("inputs") or {}),
        "Qcovs_Note": "DIAMOND 无 qcovs；best-HSP-only 口径下以 qcovhsp 适配 RBH 列契约",
    }
    out: list[HomologyEvidence] = []
    for _, row in df.iterrows():
        ref = str(row.get("ref_id") or "").strip()
        candidate = str(row.get("gene_id") or row.get("sseqid") or "").strip()
        if not ref or not candidate:
            continue
        cls = str(row.get("rbh_class") or "unresolved").strip().lower()
        label = _LABEL.get(cls, "unresolved")
        genome = str(row.get("Genome_ID") or "").strip()
        seq_value = {
            k: v for k, v in {
                "pident": _num(row.get("pident")), "evalue": _num(row.get("evalue")),
                "bitscore": _num(row.get("bitscore")),
                "qcovhsp": _num(row.get("qcovhsp")),
                "alig_length": _num(row.get("alig_length") or row.get("length")),
            }.items() if v is not None
        }
        rbh_value = {
            k: str(row.get(k) or "") for k in (
                "candidate_reason", "best_ref_id", "best_gene_id",
                "n_ref_hits_of_gene") if str(row.get(k) or "")
        }
        rbh_value["rbh_class"] = cls if cls in _LABEL else "unresolved"
        pair = HomologyEvidence(
            pair_id=f"diamond|{ref}|{candidate}|{genome}",
            ref_id=ref, candidate_id=candidate, genome_id=genome or None,
            gene_id=str(row.get("Gene_ID") or "").strip() or None,
            relation_label=label,
            provenance={**prov_common, "Subgenome": str(row.get("Subgenome") or "")},
        )
        pair.add(EvidenceItem(
            kind="sequence", value=seq_value,
            source_run=prov_common["Source_Run"], method="diamond_rbh",
            status=STATUS_PRESENT if seq_value else "missing",
            note="" if seq_value else "比对数值字段缺失"))
        pair.add(EvidenceItem(
            kind="rbh", value=rbh_value, source_run=prov_common["Source_Run"],
            method="diamond_rbh", status=STATUS_PRESENT))
        pair.validate()
        out.append(pair)
    return out


def run_diamond_evidence(
    query: Path | str,
    subject: Path | str,
    out_dir: Path | str,
    *,
    name: str = "",
    evalue: float = 1e-5,
    threads: int = 2,
    max_target_seqs: int = 0,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> DiamondEvidenceOutput:
    """跑双向 DIAMOND → RBH 三分类 → 证据产物（不修改既有算法）。"""
    ref, tgt = Path(query), Path(subject)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)

    params = rbh.RbhParams(evalue=evalue, max_target_seqs=max_target_seqs or 5000,
                           max_hsps=1)
    version_info = diamond.version_info(extra=extra)
    ref_db = work / "ref_db"
    tgt_db = work / "target_db"
    diamond.make_db(ref, ref_db, log_path=work / "makedb_ref.log",
                    timeout=timeout, extra=extra)
    diamond.make_db(tgt, tgt_db, log_path=work / "makedb_target.log",
                    timeout=timeout, extra=extra)
    fwd_path = work / "fwd.tsv"
    rev_path = work / "rev.tsv"
    fwd_run = diamond.run_blastp(
        ref, tgt_db, fwd_path, evalue=evalue, max_target_seqs=max_target_seqs,
        threads=threads, log_path=work / "blastp_fwd.log", timeout=timeout, extra=extra)
    rev_run = diamond.run_blastp(
        tgt, ref_db, rev_path, evalue=evalue, max_target_seqs=max_target_seqs,
        threads=threads, log_path=work / "blastp_rev.log", timeout=timeout, extra=extra)

    fwd = diamond.to_blast_table(diamond.read_table(fwd_path))
    rev = diamond.to_blast_table(diamond.read_table(rev_path))
    ref_ids = fasta.fasta_ids(ref)
    gene_ids = fasta.fasta_ids(tgt)
    result = rbh.classify(fwd, rev, ref_ids, params=params, gene_ids=gene_ids)
    hits = result.hits.copy()
    hits.insert(len(hits.columns), "Genome_ID", name or tgt.stem)

    hits_path = out / HITS_FILE
    hits.to_csv(hits_path, sep="\t", index=False)
    report: dict[str, Any] = {
        "module": "homology.evidence.diamond",
        "version": __version__,
        "name": name or out.name,
        "tool_version": version_info.get("diamond"),
        "inputs": {"query": str(ref), "subject": str(tgt), "n_ref": len(ref_ids),
                   "n_subject": len(gene_ids)},
        "params": {**params.as_dict(), "runtime_threads": threads,
                   "diamond_max_target_seqs": max_target_seqs,
                   "outfmt": diamond.OUTFMT6,
                   "qcovs_note": "best-HSP-only：qcovs 记为 qcovhsp"},
        "stats": {"n_hits": len(hits), "n_fwd_raw": fwd_run.n_hits,
                  "n_rev_raw": rev_run.n_hits,
                  "n_strict": int((hits["rbh_class"] == "strict").sum()),
                  "n_candidate": int((hits["rbh_class"] == "candidate").sum()),
                  "n_unresolved": int((hits["rbh_class"] == "unresolved").sum())},
        "outputs": {"hits": str(hits_path), "fwd": str(fwd_path), "rev": str(rev_path)},
    }
    report_path = out / REPORT_FILE
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str),
                           encoding="utf-8")
    bundle = EvidenceBundle(from_diamond_run(out))
    return DiamondEvidenceOutput(
        ok=True, out_dir=out,
        files={"hits": hits_path, "report": report_path, "fwd": fwd_path, "rev": rev_path},
        report=report, bundle=bundle)


__all__ = ["HITS_FILE", "REPORT_FILE", "DiamondEvidenceOutput",
           "from_diamond_run", "run_diamond_evidence"]

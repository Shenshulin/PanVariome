"""证据层的落盘与读取：TSV 便于人看，JSON 可无损回读。

产物（与既有 Module B 列契约完全独立，不改动任何历史文件）：

* `evidence_pairs.tsv`  —— 一对候选一行，带关系标签与溯源；
* `evidence_items.tsv`  —— 一对 × 七种证据一行，未接入的明确写 `not_run`；
* `evidence_report.json` —— bundle 的无损快照 + 状态矩阵。
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd

from .models import EVIDENCE_KINDS, STATUS_NOT_RUN, EvidenceBundle, EvidenceItem

PAIR_COLUMNS: tuple[str, ...] = (
    "Pair_ID", "Ref_ID", "Candidate_ID", "Genome_ID", "Subgenome",
    "Gene_ID", "Family_ID", "Relation_Label", "Source_Run", "Source_Mode", "Method",
)
ITEM_COLUMNS: tuple[str, ...] = (
    "Pair_ID", "Evidence_Kind", "Status", "Source_Run", "Method", "Value_JSON", "Note",
)

REPORT_NOTES: tuple[str, ...] = (
    "证据独立存放，不做加权求和，不生成统一置信度分数。",
    "sequence / rbh / gene_tree / synteny 已接入；subgenome / ks / gene_structure 为 not_run。",
    "candidate 不等于确认同源；putative_ortholog / paralog / putative_homeolog "
    "必须有基因树或共线性证据，仅有亚基因组信息不得判定。",
    "missing 表示字段缺失（含「已跑但不在任何共线性块中」的阴性结果），"
    "not_run 表示未接入/未运行；两者都不是「没有同源性」的结论。",
)


def _json_value(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)


def bundle_frames(bundle: EvidenceBundle) -> tuple[pd.DataFrame, pd.DataFrame]:
    """转成两张宽表（供 CLI / GUI / 导出复用）。"""
    pair_rows: list[dict[str, Any]] = []
    item_rows: list[dict[str, Any]] = []
    for pair in bundle.pairs:
        prov = pair.provenance
        pair_rows.append({
            "Pair_ID": pair.pair_id, "Ref_ID": pair.ref_id,
            "Candidate_ID": pair.candidate_id, "Genome_ID": pair.genome_id or "",
            "Subgenome": pair.subgenome or "", "Gene_ID": pair.gene_id or "",
            "Family_ID": pair.family_id, "Relation_Label": pair.relation_label,
            "Source_Run": prov.get("Source_Run", ""),
            "Source_Mode": prov.get("Source_Mode", ""),
            "Method": prov.get("Method", ""),
        })
        for kind in EVIDENCE_KINDS:
            item: EvidenceItem | None = pair.evidence.get(kind)
            status = item.status if item else STATUS_NOT_RUN
            item_rows.append({
                "Pair_ID": pair.pair_id, "Evidence_Kind": kind,
                "Status": status,
                "Source_Run": item.source_run if item else "",
                "Method": item.method if item else "",
                "Value_JSON": _json_value(item.value) if item else "",
                "Note": item.note if item else "未接入或未运行；不代表阴性证据",
            })
    return (pd.DataFrame(pair_rows, columns=list(PAIR_COLUMNS)),
            pd.DataFrame(item_rows, columns=list(ITEM_COLUMNS)))


def write_bundle(bundle: EvidenceBundle, out_dir: Path | str) -> dict[str, Path]:
    """写三份证据产物，返回 `key -> Path`。"""
    from panvariome import __version__

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pairs_df, items_df = bundle_frames(bundle)
    paths = {
        "pairs": out / "evidence_pairs.tsv",
        "items": out / "evidence_items.tsv",
        "report": out / "evidence_report.json",
    }
    pairs_df.to_csv(paths["pairs"], sep="\t", index=False)
    items_df.to_csv(paths["items"], sep="\t", index=False)
    report = bundle.to_dict()
    report["generated_by"] = f"PanVariome {__version__}"
    report["notes"] = list(REPORT_NOTES)
    paths["report"].write_text(
        json.dumps(report, ensure_ascii=False, indent=2, default=str) + "\n",
        encoding="utf-8")
    return paths


def read_bundle(path: Path | str) -> EvidenceBundle:
    """从 JSON 快照无损回读（旧 TSV 产物不从这里读）。"""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return EvidenceBundle.from_dict(data)


__all__ = ["PAIR_COLUMNS", "ITEM_COLUMNS", "REPORT_NOTES",
           "bundle_frames", "write_bundle", "read_bundle"]

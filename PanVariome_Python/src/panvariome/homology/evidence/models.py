"""同源关系的**证据层数据结构**（Phase 4）。

设计边界（来自 `docs/HOMOLOGY_UPGRADE_PLAN.md` §4.3 / §4.5）：

* 证据项按 kind 独立存放；缺失就是没填，允许 `missing / not_run`，绝不伪造；
* **没有加权求和、没有统一置信度分数**；每个方法只报自己的原始数值；
* `relation_label` 只能由明确规则赋值：`strict_rbh` 必须有 RBH strict 证据，
  `putative_ortholog / paralog / putative_homeolog` 必须有基因树或共线性证据。
  仅有亚基因组 A/C 绝不足以判 homeolog；
* 本模块**不产生任何同源判定**，只承载别的流程已经算出来的结果。

本阶段接 `sequence` / `rbh` / `gene_tree` / `synteny`；其余 kind 在状态矩阵里
显示 `not_run`。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

#: 全部证据类型；未接入的类型的状态必须是 `not_run`。
EVIDENCE_KINDS: tuple[str, ...] = (
    "sequence", "rbh", "gene_tree", "synteny", "subgenome", "ks", "gene_structure",
)

STATUS_PRESENT = "present"
STATUS_MISSING = "missing"
STATUS_NOT_RUN = "not_run"
EVIDENCE_STATUSES: tuple[str, ...] = (STATUS_PRESENT, STATUS_MISSING, STATUS_NOT_RUN)

RELATION_LABELS: tuple[str, ...] = (
    "candidate_homolog", "strict_rbh", "putative_ortholog",
    "paralog", "putative_homeolog", "unresolved",
)

#: 这些标签声称了进化关系，必须有 gene_tree / synteny 支撑。
_EVOLUTIONARY_LABELS = frozenset({
    "putative_ortholog", "paralog", "putative_homeolog",
})
_EVOLUTIONARY_KINDS = frozenset({"gene_tree", "synteny"})

_STATUS_PRIORITY = {STATUS_NOT_RUN: 0, STATUS_MISSING: 1, STATUS_PRESENT: 2}


class EvidenceError(ValueError):
    """证据结构不合法（状态、标签或证据支撑不满足规则）。"""


@dataclass(slots=True)
class EvidenceItem:
    """一条独立证据；不同 kind 的 value 结构互不相同，不做混算。"""

    kind: str
    value: Any = None
    source_run: str = ""
    method: str = ""
    status: str = STATUS_PRESENT
    note: str = ""

    def __post_init__(self) -> None:
        self.validate()

    def validate(self) -> None:
        if self.kind not in EVIDENCE_KINDS:
            raise EvidenceError(f"未知证据类型：{self.kind}")
        if self.status not in EVIDENCE_STATUSES:
            raise EvidenceError(f"未知证据状态：{self.status}（{self.kind}）")
        if self.status == STATUS_PRESENT and self.value is None:
            raise EvidenceError(f"状态为 present 但 value 为空：{self.kind}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind, "value": self.value, "source_run": self.source_run,
            "method": self.method, "status": self.status, "note": self.note,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "EvidenceItem":
        return cls(
            kind=str(d.get("kind", "")), value=d.get("value"),
            source_run=str(d.get("source_run") or ""),
            method=str(d.get("method") or ""),
            status=str(d.get("status") or STATUS_PRESENT),
            note=str(d.get("note") or ""),
        )


def _not_run(kind: str) -> EvidenceItem:
    """只读占位项：用于状态矩阵展示，不写进 `evidence`（缺失即不填）。"""
    return EvidenceItem(kind=kind, status=STATUS_NOT_RUN,
                        note="未接入或未运行；不代表阴性证据")


@dataclass(slots=True)
class HomologyEvidence:
    """一对候选关系的证据包（不产生判定，只记录已有证据）。"""

    pair_id: str
    ref_id: str
    candidate_id: str
    genome_id: str | None = None
    subgenome: str | None = None
    relation_label: str = "candidate_homolog"
    evidence: dict[str, EvidenceItem] = field(default_factory=dict)
    provenance: dict[str, Any] = field(default_factory=dict)
    # 追加字段：由 Phase 2/3 的映射表回填，缺失留空、不推断。
    gene_id: str | None = None
    family_id: str = ""

    def __post_init__(self) -> None:
        if not self.pair_id:
            raise EvidenceError("pair_id 不能为空")
        if not self.ref_id or not self.candidate_id:
            raise EvidenceError("ref_id / candidate_id 不能为空")
        for kind, item in list(self.evidence.items()):
            if not isinstance(item, EvidenceItem):
                self.evidence[kind] = EvidenceItem.from_dict(dict(item))
            elif item.kind != kind:
                raise EvidenceError(f"证据键与 kind 不一致：{kind} / {item.kind}")

    def add(self, item: EvidenceItem) -> None:
        self.evidence[item.kind] = item

    def item(self, kind: str) -> EvidenceItem:
        """取证据；没有就返回 `not_run` 占位，不把它塞回 `evidence`。"""
        return self.evidence.get(kind) or _not_run(kind)

    def validate(self) -> None:
        if self.relation_label not in RELATION_LABELS:
            raise EvidenceError(f"未知关系标签：{self.relation_label}")
        for item in self.evidence.values():
            item.validate()
        if self.relation_label == "strict_rbh":
            rbh = self.evidence.get("rbh")
            if (rbh is None or rbh.status != STATUS_PRESENT
                    or str((rbh.value or {}).get("rbh_class")) != "strict"):
                raise EvidenceError("strict_rbh 必须有 RBH strict 直接证据")
        if self.relation_label in _EVOLUTIONARY_LABELS:
            if not any(k in _EVOLUTIONARY_KINDS
                       and it.status == STATUS_PRESENT
                       for k, it in self.evidence.items()):
                raise EvidenceError(
                    f"{self.relation_label} 必须有基因树或共线性证据；"
                    "仅有亚基因组信息不得判定")

    def merge(self, other: "HomologyEvidence") -> None:
        """同一 pair_id 的证据合并：只补充空字段与更高确定度的证据。"""
        for attr in ("ref_id", "candidate_id", "genome_id", "subgenome",
                     "gene_id", "family_id"):
            if not getattr(self, attr) and getattr(other, attr):
                setattr(self, attr, getattr(other, attr))
        for kind, item in other.evidence.items():
            old = self.evidence.get(kind)
            if old is None or (_STATUS_PRIORITY[item.status]
                               > _STATUS_PRIORITY[old.status]):
                self.evidence[kind] = item
        for key, value in other.provenance.items():
            self.provenance.setdefault(key, value)

    def to_dict(self) -> dict[str, Any]:
        self.validate()
        return {
            "pair_id": self.pair_id, "ref_id": self.ref_id,
            "candidate_id": self.candidate_id, "genome_id": self.genome_id,
            "subgenome": self.subgenome, "relation_label": self.relation_label,
            "gene_id": self.gene_id, "family_id": self.family_id,
            "evidence": {k: v.to_dict() for k, v in self.evidence.items()},
            "provenance": dict(self.provenance),
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "HomologyEvidence":
        return cls(
            pair_id=str(d.get("pair_id") or ""),
            ref_id=str(d.get("ref_id") or ""),
            candidate_id=str(d.get("candidate_id") or ""),
            genome_id=d.get("genome_id") or None,
            subgenome=d.get("subgenome") or None,
            relation_label=str(d.get("relation_label") or "candidate_homolog"),
            evidence={str(k): EvidenceItem.from_dict(dict(v))
                      for k, v in (d.get("evidence") or {}).items()},
            provenance=dict(d.get("provenance") or {}),
            gene_id=d.get("gene_id") or None,
            family_id=str(d.get("family_id") or ""),
        )


@dataclass(slots=True)
class EvidenceBundle:
    """一批候选关系的证据包；同 pair_id 可选择性合并。"""

    pairs: list[HomologyEvidence] = field(default_factory=list)

    def add(self, pair: HomologyEvidence, *, merge: bool = False) -> None:
        if merge:
            for old in self.pairs:
                if old.pair_id == pair.pair_id:
                    old.merge(pair)
                    return
        self.pairs.append(pair)

    def validate(self) -> None:
        for pair in self.pairs:
            pair.validate()

    def status_counts(self) -> dict[str, dict[str, int]]:
        """每个 kind 的 present/missing/not_run 计数（含未接入类型）。"""
        counts = {k: {s: 0 for s in EVIDENCE_STATUSES} for k in EVIDENCE_KINDS}
        for pair in self.pairs:
            for kind in EVIDENCE_KINDS:
                item = pair.evidence.get(kind)
                status = item.status if item else STATUS_NOT_RUN
                counts[kind][status] += 1
        return counts

    def to_dict(self) -> dict[str, Any]:
        self.validate()
        return {
            "schema_version": "1",
            "n_pairs": len(self.pairs),
            "status_counts": self.status_counts(),
            "pairs": [p.to_dict() for p in self.pairs],
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "EvidenceBundle":
        raw = d.get("pairs", []) if isinstance(d, dict) else d
        return cls([HomologyEvidence.from_dict(dict(x)) for x in raw])


__all__ = [
    "EVIDENCE_KINDS", "EVIDENCE_STATUSES", "RELATION_LABELS",
    "STATUS_PRESENT", "STATUS_MISSING", "STATUS_NOT_RUN", "EvidenceError",
    "EvidenceItem", "HomologyEvidence", "EvidenceBundle",
]

"""OG Analysis 独立工作区状态与项目结构（OG-3）。

与 Homology Identification 的 Run / 缓存 / 项目 schema 完全隔离。
"""

from __future__ import annotations

import json
import os
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

from panvariome.core import apppaths

__all__ = [
    "OG_SCHEMA_VERSION", "OG_DATA_KINDS", "data_kind_label", "OGProject",
    "OGStore", "EmptyState",
]

OG_SCHEMA_VERSION = "og-analysis/1"

#: 严格区分的数据类型（不允许互相伪装）
OG_DATA_KINDS = (
    "orthofinder_og",   # A: OrthoFinder 全基因组 OG 结果
    "genecount",        # B: 用户导入的 GeneCount 矩阵
    "trait",            # C: 用户导入的性状数据
    "reference_family", # D: R×N 参考家族检索结果（非 OG）
    "hmm_family",       # E: HMMER 参考模型鉴定结果（非 OG）
)

_KIND_LABELS = {
    "orthofinder_og": "OrthoFinder OG 结果",
    "genecount": "GeneCount 矩阵",
    "trait": "性状数据",
    "reference_family": "参考家族检索（非 OG）",
    "hmm_family": "HMMER 家族鉴定（非 OG）",
}


def data_kind_label(kind: str) -> str:
    return _KIND_LABELS.get(str(kind), str(kind))


@dataclass
class OGProject:
    """独立 OG 项目元数据。"""
    project_id: str = "og-untitled"
    root: Path = field(default_factory=lambda: Path(tempfile.gettempdir()) / "og_analysis")
    created_at: str = ""
    notes: str = ""
    datasets: dict[str, dict[str, Any]] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": OG_SCHEMA_VERSION,
            "project_id": self.project_id,
            "root": str(self.root),
            "created_at": self.created_at,
            "notes": self.notes,
            "datasets": self.datasets,
        }

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> "OGProject":
        schema = str(payload.get("schema") or "")
        if schema and schema != OG_SCHEMA_VERSION:
            raise ValueError(f"不支持的 OG 项目 schema：{schema}")
        return cls(
            project_id=str(payload.get("project_id") or "og-untitled"),
            root=Path(str(payload.get("root") or tempfile.gettempdir())),
            created_at=str(payload.get("created_at") or ""),
            notes=str(payload.get("notes") or ""),
            datasets=dict(payload.get("datasets") or {}),
        )


@dataclass(frozen=True)
class EmptyState:
    """首屏空状态文案。"""
    title: str = "尚未添加数据"
    lines: tuple[str, ...] = (
        "添加蛋白 FASTA 以运行 OrthoFinder。",
        "或导入已有的 Orthogroups.GeneCount.tsv。",
        "可额外导入性状表用于 OG 关联分析。",
        "参考家族检索 / HMMER 鉴定结果不会自动转成 OrthoFinder OG。",
    )


class OGStore:
    """OG 项目元数据持久化（独立目录，原子写）。"""

    def __init__(self, root: Path | str | None = None) -> None:
        self.root = Path(root) if root else apppaths.config_dir() / "og_analysis"
        self.root.mkdir(parents=True, exist_ok=True)
        self.path = self.root / "og_projects.json"

    def load(self) -> dict[str, Any]:
        if not self.path.is_file():
            return {"schema": OG_SCHEMA_VERSION, "projects": [], "active": ""}
        try:
            payload = json.loads(self.path.read_text(encoding="utf-8-sig"))
        except Exception:  # noqa: BLE001
            return {"schema": OG_SCHEMA_VERSION, "projects": [], "active": ""}
        if not isinstance(payload, dict):
            return {"schema": OG_SCHEMA_VERSION, "projects": [], "active": ""}
        payload.setdefault("schema", OG_SCHEMA_VERSION)
        payload.setdefault("projects", [])
        payload.setdefault("active", "")
        return payload

    def save(self, payload: Mapping[str, Any]) -> Path:
        self.root.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(prefix=".og_projects.", suffix=".tmp",
                                        dir=str(self.root))
        tmp = Path(tmp_name)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, ensure_ascii=False, indent=2)
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(tmp, self.path)
        except Exception:  # noqa: BLE001
            tmp.unlink(missing_ok=True)
            raise
        return self.path

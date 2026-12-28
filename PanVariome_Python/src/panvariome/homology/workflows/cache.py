"""通用 BLAST 数据库缓存 manifest。

只保留 B1/B2 共用的数据库缓存校验原语；算法结果指纹由
`workflows/family_cache.py` 自行维护。
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

DB_MANIFEST_NAME = "db_manifest.json"
FINGERPRINT_NAME = "workflow_fingerprint.json"


def write_fingerprint(out_dir: str | Path, payload: Mapping[str, Any]) -> Path:
    """把算法指纹写入结果目录（B1/B2 共用）。"""
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / FINGERPRINT_NAME
    path.write_text(json.dumps(dict(payload), ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    return path


def sha256_file(path: str | Path) -> str:
    """按真实字节计算 SHA256；文件不存在时抛 FileNotFoundError。"""
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass(slots=True)
class DbCacheManifest:
    source_fasta_sha256: str
    blast_version: str
    database_type: str
    build_parameters: dict[str, Any] = field(default_factory=dict)
    created_at: str = field(default_factory=_now)
    schema: str = "panhomo-blast-db-cache/1"
    tool: str = "blast"

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "source_fasta_sha256": self.source_fasta_sha256,
            "blast_version": self.blast_version,
            "database_type": self.database_type,
            "build_parameters": dict(self.build_parameters),
            "created_at": self.created_at,
            "tool": self.tool,
        }

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "DbCacheManifest":
        return cls(
            source_fasta_sha256=str(d.get("source_fasta_sha256") or ""),
            blast_version=str(d.get("blast_version") or ""),
            database_type=str(d.get("database_type") or ""),
            build_parameters=dict(d.get("build_parameters") or {}),
            created_at=str(d.get("created_at") or _now()),
            tool=str(d.get("tool") or "blast"),
        )


def db_files_exist(prefix: Path, dbtype: str = "prot", *, tool: str = "blast") -> bool:
    """检查数据库文件是否完整存在。BLAST 多后缀，DIAMOND 单一 `.dmnd`。"""
    if tool == "diamond":
        return Path(str(prefix) + ".dmnd").is_file()
    if dbtype == "prot":
        v5 = (".pdb", ".pot", ".ptf", ".pto", ".phr", ".pin", ".psq")
    else:
        v5 = (".ndb", ".not", ".ntf", ".nto", ".nhr", ".nin", ".nsq")
    return any(Path(str(prefix) + ext).is_file() for ext in v5)


def verify_or_reset_db(
    db_dir: Path,
    direction: str,
    source_fasta: Path,
    *,
    blast_version: str,
    database_type: str = "prot",
    build_parameters: Mapping[str, Any] | None = None,
    tool: str = "blast",
) -> bool:
    """校验单个数据库缓存；不一致则删除库文件强制重建。

    `tool="diamond"` 时检查 `.dmnd` 单文件并核对 manifest 的 `tool` 字段。
    """
    db_dir = Path(db_dir)
    prefix = db_dir / direction
    manifest_path = db_dir / f"{direction}.{DB_MANIFEST_NAME}"
    build_parameters = dict(build_parameters or {})
    expected = DbCacheManifest(
        source_fasta_sha256=sha256_file(source_fasta),
        blast_version=blast_version,
        database_type=database_type,
        build_parameters=build_parameters,
        tool=tool,
    )
    if manifest_path.is_file() and db_files_exist(prefix, database_type, tool=tool):
        try:
            actual = DbCacheManifest.from_dict(
                json.loads(manifest_path.read_text(encoding="utf-8")))
            if (actual.source_fasta_sha256 == expected.source_fasta_sha256
                    and actual.tool == expected.tool
                    and actual.blast_version == expected.blast_version
                    and actual.database_type == expected.database_type
                    and actual.build_parameters == expected.build_parameters):
                return True
        except (ValueError, OSError):
            pass

    if db_dir.is_dir():
        if tool == "diamond":
            Path(str(prefix) + ".dmnd").unlink(missing_ok=True)
        else:
            suffixes = ((".pdb", ".pot", ".ptf", ".pto", ".phr", ".pin", ".psq")
                        if database_type == "prot"
                        else (".ndb", ".not", ".ntf", ".nto", ".nhr", ".nin", ".nsq"))
            for p in db_dir.iterdir():
                if p.name.startswith(prefix.name + ".") and p.suffix in suffixes:
                    p.unlink(missing_ok=True)
    return False


def write_db_manifest(
    db_dir: Path,
    direction: str,
    source_fasta: Path,
    *,
    blast_version: str,
    database_type: str = "prot",
    build_parameters: Mapping[str, Any] | None = None,
    tool: str = "blast",
) -> Path:
    """建库成功后由 workflow 写 manifest。"""
    db_dir = Path(db_dir)
    db_dir.mkdir(parents=True, exist_ok=True)
    manifest = DbCacheManifest(
        source_fasta_sha256=sha256_file(source_fasta),
        blast_version=blast_version,
        database_type=database_type,
        build_parameters=dict(build_parameters or {}),
        tool=tool,
    )
    path = db_dir / f"{direction}.{DB_MANIFEST_NAME}"
    path.write_text(json.dumps(manifest.to_dict(), ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    return path


def read_db_manifest(db_dir: Path, direction: str) -> DbCacheManifest | None:
    path = Path(db_dir) / f"{direction}.{DB_MANIFEST_NAME}"
    if not path.is_file():
        return None
    try:
        return DbCacheManifest.from_dict(json.loads(path.read_text(encoding="utf-8")))
    except (ValueError, OSError):
        return None


__all__ = [
    "DB_MANIFEST_NAME", "FINGERPRINT_NAME", "write_fingerprint",
    "sha256_file", "DbCacheManifest", "db_files_exist",
    "verify_or_reset_db", "write_db_manifest", "read_db_manifest",
]

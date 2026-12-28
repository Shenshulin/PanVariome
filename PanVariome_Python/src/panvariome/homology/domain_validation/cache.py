"""Domain Validation 缓存：Analysis Fingerprint + Result Artifact + 原子写入。

严格遵循 docs/phase2_design_revision.md：

* **Analysis_Fingerprint** 只含 Sequence_SHA256、API/InterProScan 版本、分析参数；
  **不含输出格式**，同一蛋白不会因 json/tsv/xml 重复提交。
* Result Artifact（json/tsv/xml/parsed）作为同一分析的不同产物分别管理。
* 版本无法获取时标记 "unknown"，支持 force refresh。
* 所有元数据写入使用同目录临时文件 + os.replace 原子替换。
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

from panvariome.core.exceptions import PanVariomeError

__all__ = [
    "UNKNOWN_VERSION", "sequence_sha256", "analysis_fingerprint",
    "atomic_write_bytes", "atomic_write_text", "atomic_write_json",
    "ArtifactRecord", "CacheManifest", "DomainCache",
]

UNKNOWN_VERSION = "unknown"
ARTIFACT_FORMATS = ("json", "tsv", "xml", "parsed")
MANIFEST_NAME = "manifest.json"
CAPABILITY_FILE = "api_capability.json"


def atomic_write_bytes(path: Path | str, payload: bytes) -> Path:
    """同目录临时文件 + os.replace；失败时清理临时文件。"""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp",
                                    dir=str(target.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    except Exception:  # noqa: BLE001
        tmp.unlink(missing_ok=True)
        raise
    return target


def atomic_write_text(path: Path | str, text: str) -> Path:
    return atomic_write_bytes(path, text.encode("utf-8"))


def atomic_write_json(path: Path | str, payload: Mapping[str, Any] | list[Any]) -> Path:
    text = json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    return atomic_write_text(path, text)


def sequence_sha256(sequence: str) -> str:
    """序列指纹：去掉所有空白、大写后计算 SHA256。"""
    normalized = "".join(str(sequence or "").split()).upper()
    return hashlib.sha256(normalized.encode("ascii", "ignore")).hexdigest()


def _canonical(value: Any) -> str:
    if isinstance(value, Mapping):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def analysis_fingerprint(*, seq_sha256: str,
                         api_service_version: str = UNKNOWN_VERSION,
                         interproscan_version: str = UNKNOWN_VERSION,
                         analysis_params: Mapping[str, Any] | None = None) -> str:
    """计算 Analysis_Fingerprint（与输出格式无关）。

    版本不可获取时调用方应传 UNKNOWN_VERSION，manifest 会记录 version_source。
    """
    payload = "\n".join([
        "seq:" + str(seq_sha256),
        "api:" + str(api_service_version or UNKNOWN_VERSION),
        "iprscan:" + str(interproscan_version or UNKNOWN_VERSION),
        "params:" + _canonical(analysis_params or {}),
    ])
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


@dataclass(slots=True)
class ArtifactRecord:
    name: str
    path: str
    sha256: str
    size: int
    downloaded_at: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "path": self.path, "sha256": self.sha256,
                "size": self.size, "downloaded_at": self.downloaded_at}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "ArtifactRecord":
        return cls(name=str(data.get("name") or ""), path=str(data.get("path") or ""),
                   sha256=str(data.get("sha256") or ""), size=int(data.get("size") or 0),
                   downloaded_at=str(data.get("downloaded_at") or ""))


@dataclass(slots=True)
class CacheManifest:
    analysis_fingerprint: str
    sequence_sha256: str = ""
    sequence_type: str = ""
    api_service_version: str = UNKNOWN_VERSION
    interproscan_version: str = UNKNOWN_VERSION
    version_source: str = "unknown"
    analysis_params: dict[str, Any] = field(default_factory=dict)
    artifacts: dict[str, ArtifactRecord] = field(default_factory=dict)
    created_at: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))

    def to_dict(self) -> dict[str, Any]:
        return {
            "analysis_fingerprint": self.analysis_fingerprint,
            "sequence_sha256": self.sequence_sha256,
            "sequence_type": self.sequence_type,
            "api_service_version": self.api_service_version,
            "interproscan_version": self.interproscan_version,
            "version_source": self.version_source,
            "analysis_params": dict(self.analysis_params),
            "artifacts": {k: v.to_dict() for k, v in self.artifacts.items()},
            "created_at": self.created_at,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "CacheManifest":
        arts = {str(k): ArtifactRecord.from_dict(v)
                for k, v in (data.get("artifacts") or {}).items()}
        return cls(
            analysis_fingerprint=str(data.get("analysis_fingerprint") or ""),
            sequence_sha256=str(data.get("sequence_sha256") or ""),
            sequence_type=str(data.get("sequence_type") or ""),
            api_service_version=str(data.get("api_service_version") or UNKNOWN_VERSION),
            interproscan_version=str(data.get("interproscan_version") or UNKNOWN_VERSION),
            version_source=str(data.get("version_source") or "unknown"),
            analysis_params=dict(data.get("analysis_params") or {}),
            artifacts=arts,
            created_at=str(data.get("created_at") or ""),
        )


class DomainCache:
    """按 Analysis_Fingerprint 分目录管理原始结果与解析产物。"""

    def __init__(self, root: Path | str) -> None:
        self.root = Path(root).expanduser().resolve()

    def analysis_dir(self, fingerprint: str, *, sequence_type: str = "candidate") -> Path:
        return self.root / sequence_type / fingerprint

    def manifest_path(self, fingerprint: str, *, sequence_type: str = "candidate") -> Path:
        return self.analysis_dir(fingerprint, sequence_type=sequence_type) / MANIFEST_NAME

    def load_manifest(self, fingerprint: str, *,
                      sequence_type: str = "candidate") -> CacheManifest | None:
        path = self.manifest_path(fingerprint, sequence_type=sequence_type)
        if not path.is_file():
            return None
        try:
            return CacheManifest.from_dict(json.loads(path.read_text(encoding="utf-8")))
        except Exception:  # noqa: BLE001
            return None

    def has_artifact(self, fingerprint: str, fmt: str, *,
                     sequence_type: str = "candidate") -> bool:
        manifest = self.load_manifest(fingerprint, sequence_type=sequence_type)
        if manifest is None or fmt not in manifest.artifacts:
            return False
        record = manifest.artifacts[fmt]
        path = Path(record.path)
        return path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == record.sha256

    def has_analysis(self, fingerprint: str, *,
                     sequence_type: str = "candidate") -> bool:
        manifest = self.load_manifest(fingerprint, sequence_type=sequence_type)
        return bool(manifest and any(
            self.has_artifact(fingerprint, name, sequence_type=sequence_type)
            for name in ARTIFACT_FORMATS if name in manifest.artifacts))

    def put_artifact(self, fingerprint: str, fmt: str, payload: bytes, *,
                     sequence_type: str = "candidate",
                     seq_sha256: str = "",
                     api_service_version: str = UNKNOWN_VERSION,
                     interproscan_version: str = UNKNOWN_VERSION,
                     version_source: str = "unknown",
                     analysis_params: Mapping[str, Any] | None = None,
                     force_refresh: bool = False) -> Path:
        """写一个 artifact，原子更新 manifest。

        `force_refresh=True` 会先删除该 fingerprint 目录下全部 artifact 记录，
        用于版本标记 unknown 时用户主动强制刷新。
        """
        if fmt not in ARTIFACT_FORMATS:
            raise PanVariomeError(f"不支持的 artifact 类型：{fmt}")
        directory = self.analysis_dir(fingerprint, sequence_type=sequence_type)
        manifest = self.load_manifest(fingerprint, sequence_type=sequence_type)
        if force_refresh or manifest is None:
            manifest = CacheManifest(
                analysis_fingerprint=fingerprint,
                sequence_sha256=seq_sha256,
                sequence_type=sequence_type,
                api_service_version=api_service_version,
                interproscan_version=interproscan_version,
                version_source=version_source,
                analysis_params=dict(analysis_params or {}),
            )
        dest = directory / f"result.{fmt}"
        atomic_write_bytes(dest, payload)
        manifest.artifacts[fmt] = ArtifactRecord(
            name=fmt, path=str(dest), sha256=hashlib.sha256(payload).hexdigest(),
            size=len(payload))
        atomic_write_json(self.manifest_path(fingerprint, sequence_type=sequence_type),
                          manifest.to_dict())
        return dest

    def get_artifact(self, fingerprint: str, fmt: str, *,
                     sequence_type: str = "candidate") -> bytes | None:
        if not self.has_artifact(fingerprint, fmt, sequence_type=sequence_type):
            return None
        manifest = self.load_manifest(fingerprint, sequence_type=sequence_type)
        assert manifest is not None
        return Path(manifest.artifacts[fmt].path).read_bytes()

    def invalidate(self, fingerprint: str, *, sequence_type: str = "candidate") -> None:
        """删除该分析的全部 artifact 与 manifest（强制失效入口）。"""
        directory = self.analysis_dir(fingerprint, sequence_type=sequence_type)
        if not directory.is_dir():
            return
        manifest = self.load_manifest(fingerprint, sequence_type=sequence_type)
        if manifest:
            for record in manifest.artifacts.values():
                try:
                    Path(record.path).unlink(missing_ok=True)
                except OSError:  # noqa: BLE001
                    pass
        manifest_path = self.manifest_path(fingerprint, sequence_type=sequence_type)
        manifest_path.unlink(missing_ok=True)

    # ---- API capability ------------------------------------------------
    def capability_path(self) -> Path:
        return self.root / CAPABILITY_FILE

    def load_capability(self) -> dict[str, Any] | None:
        path = self.capability_path()
        if not path.is_file():
            return None
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            return None

    def save_capability(self, payload: Mapping[str, Any]) -> Path:
        return atomic_write_json(self.capability_path(), payload)

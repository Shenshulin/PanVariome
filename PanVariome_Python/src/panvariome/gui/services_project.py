"""GUI 项目级 Service 薄封装。

只把 GUI 输入转换为 Phase 2 数据模型，并委托现有 API；不复制项目模型、
不重写输入标准化、fingerprint、缓存、证据分类或报告逻辑。
"""

from __future__ import annotations

import json
import os
import re
from collections.abc import Mapping, Sequence
from datetime import datetime, timezone
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from typing import Any

from panvariome.core.exceptions import PanVariomeError

from ..homology.core.models import GenomeInput, MultiGenomeProject
from ..homology.core.store import (
    PREPARATION_JSON, PREPARED_FILES, ProjectPaths, genome_dir_name,
)
from ..homology.inputs.preparation import (
    INPUT_FINGERPRINT_NAME, STALE_MARKER_NAME, preparation_is_stale, prepare_genome,
)
from ..homology.inputs.validator import ERROR, validate_genome_input
from .services_cache import cached, paths_signature

STATUS_NOT_CHECKED = "not_checked"
STATUS_VALID = "valid"
STATUS_INVALID = "invalid"
STATUS_NOT_PREPARED = "not_prepared"
STATUS_PREPARING = "preparing"
STATUS_PREPARED = "prepared"
STATUS_STALE = "stale"
STATUS_FAILED = "failed"

FILE_EXISTS = "exists"
FILE_MISSING = "missing"
FILE_NOT_SET = "not_set"

BATCH_STATUS_PAIRED = "paired"
BATCH_STATUS_ERROR = "error"

_FASTA_SUFFIXES = (
    ".fasta", ".fas", ".faa", ".fna", ".fa", ".pep", ".dna", ".cds", ".genome",
)
_GFF_SUFFIXES = (".gff3", ".gff")
_ROLE_WORDS = (
    "genome", "protein", "dna", "pep", "cds", "fasta", "fas", "faa", "fna",
    "fa", "gff3", "gff",
)
_ROLE_SUFFIX_RE = re.compile(
    r"(?:[._-])(?:" + "|".join(_ROLE_WORDS) + r")$", re.IGNORECASE)


def _root(root: str | Path) -> Path:
    return Path(root).expanduser().resolve()


def _pair_display(path: str | Path) -> str:
    """去掉 FASTA/GFF 后缀与角色后缀，保留用户原始大小写作为默认 Genome_ID。"""
    name = Path(str(path)).name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    while True:
        for suffix in sorted(_FASTA_SUFFIXES + _GFF_SUFFIXES, key=len, reverse=True):
            if name.lower().endswith(suffix) and len(name) > len(suffix):
                name = name[:-len(suffix)]
                break
        else:
            break
    name = _ROLE_SUFFIX_RE.sub("", name)
    return name.strip("._-") or Path(str(path)).stem


def _pair_key(path: str | Path) -> str:
    """配对索引用小写；展示与 Genome_ID 用 `_pair_display()` 保留原样。"""
    return _pair_display(path).lower()


def _batch_paths(values: Sequence[str | Path] | None) -> list[Path]:
    return [Path(value).expanduser().resolve() for value in (values or ()) if value]


def _index_by_key(paths: Sequence[Path], *, kind: str,
                  issues: list[str]) -> dict[str, Path]:
    out: dict[str, Path] = {}
    for path in paths:
        key = _pair_key(path)
        if key in out:
            issues.append(f"{kind} 配对名重复：{key}（{out[key].name} / {path.name}）")
            continue
        out[key] = path
    return out


def _project(root: str | Path) -> tuple[MultiGenomeProject, ProjectPaths]:
    p_root = _root(root)
    paths = ProjectPaths(p_root)
    try:
        project = paths.load_project()
    except FileNotFoundError as exc:
        raise PanVariomeError(str(exc)) from exc
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise PanVariomeError(
            f"项目文件损坏或版本不兼容：{paths.project_json}\n{type(exc).__name__}: {exc}") from exc
    return project, paths


def _validation_payload(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def _prepared_files(paths: ProjectPaths, genome_id: str) -> list[str]:
    directory = paths.genome_prepared(genome_id)
    return [name for name in PREPARED_FILES if (directory / name).is_file()]


def _file_state(value: str | Path | None) -> str:
    if not value:
        return FILE_NOT_SET
    return FILE_EXISTS if Path(value).is_file() else FILE_MISSING


def _first_error(payload: Mapping[str, Any]) -> str:
    for issue in payload.get("issues") or ():
        if issue.get("level") == ERROR:
            return str(issue.get("message") or "")
    return ""


def _has_files(directory: Path) -> bool:
    return directory.is_dir() and any(p.is_file() for p in directory.rglob("*"))


def _contains_genome(path: Path, genome_id: str, safe: str) -> bool:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    return genome_id in text or safe in text


def _result_reasons(project: MultiGenomeProject, paths: ProjectPaths,
                    genome_id: str) -> list[str]:
    reasons: list[str] = []
    prepared = paths.genome_prepared(genome_id)
    # input_validation.json / preparation_report.json 是校验/失败元数据；
    # 失败 Genome 只有这些文件时允许直接删除并重新导入。
    # 真正的 prepared 产物、STALE 之外的残留文件仍视为已有结果。
    prepared_results = [
        p for p in prepared.rglob("*")
        if p.is_file() and p.name not in (
            "input_validation.json", "preparation_report.json", STALE_MARKER_NAME)
    ]
    if prepared_results:
        reasons.append("prepared 文件")
    for run in project.project_runs:
        for label, directory in (
            ("结果", paths.run_genome_results(run.run_id, genome_id)),
            ("证据", paths.run_genome_evidence(run.run_id, genome_id)),
            ("日志", paths.run_genome_logs(run.run_id, genome_id)),
        ):
            if _has_files(directory):
                reasons.append(f"{run.run_id} 的{label}")
    safe = genome_dir_name(genome_id)
    report_dir = paths.root / "project_reports"
    if report_dir.is_dir():
        for path in sorted(report_dir.rglob("*")):
            if path.is_file() and path.suffix.lower() in (".tsv", ".json", ".html"):
                if _contains_genome(path, genome_id, safe):
                    reasons.append("项目级证据/报告")
                    break
    return sorted(set(reasons))


def create_project(
    *,
    project_id: str,
    root: str | Path,
    project_name: str = "",
) -> dict[str, Any]:
    """创建新项目；目标目录非空时拒绝，避免覆盖已有项目或用户数据。"""
    project_id = str(project_id or "").strip()
    if not project_id:
        raise PanVariomeError("project_id 不能为空，必须由用户显式提供")
    p_root = _root(root)
    if p_root.exists():
        if not p_root.is_dir():
            raise PanVariomeError(f"项目路径不是目录：{p_root}")
        if any(p_root.iterdir()):
            raise PanVariomeError(
                f"目标目录非空，不能创建项目（避免覆盖已有数据）：{p_root}\n"
                "请选择空目录，或打开已有项目。")
    project = MultiGenomeProject(project_id=project_id, project_name=project_name,
                                 root=p_root)
    paths = ProjectPaths(p_root)
    try:
        paths.create_skeleton(project)
        paths.save_project(project)
    except OSError as exc:
        raise PanVariomeError(f"创建项目失败：{type(exc).__name__}: {exc}") from exc
    return {"ok": True, "root": str(p_root), "project": project.to_dict()}


def open_project(root: str | Path) -> dict[str, Any]:
    """打开项目并验证 Genome 输入路径引用。失败时不写任何文件。"""
    project, paths = _project(root)
    missing: list[str] = []
    for genome in project.genome_collection:
        for key in ("gff3", "dna_fasta", "protein_fasta"):
            value = getattr(genome, key)
            if value and not Path(value).is_file():
                missing.append(f"{genome.genome_id}.{key}: {value}")
    if missing:
        raise PanVariomeError("项目输入文件引用无法解析：\n" + "\n".join(missing))
    return {"ok": True, "root": str(paths.root), "project": project.to_dict()}


def save_project(root: str | Path, project: MultiGenomeProject | None = None) -> dict[str, Any]:
    """保存项目；project 未给定时从磁盘加载后再写回。"""
    paths = ProjectPaths(_root(root))
    if not paths.project_json.is_file():
        raise PanVariomeError(f"项目文件不存在：{paths.project_json}")
    if project is None:
        project, _ = _project(root)
    if project.root is not None and Path(project.root).resolve() != paths.root:
        raise PanVariomeError(
            f"项目 root 不一致：模型为 {project.root}，目标为 {paths.root}")
    try:
        saved = paths.save_project(project)
    except OSError as exc:
        raise PanVariomeError(f"保存项目失败：{type(exc).__name__}: {exc}") from exc
    return {"ok": True, "path": str(saved)}


def validate_genome_inputs(
    *,
    genome_id: str,
    gff3: str | Path,
    dna_fasta: str | Path | None = None,
    protein_fasta: str | Path | None = None,
    species: str = "",
    assembly: str = "",
    subgenome: str = "",
    annotation_source: str = "",
) -> dict[str, Any]:
    """用 Phase 2 校验器检查候选 Genome；不写文件。"""
    try:
        genome = GenomeInput(
            genome_id=genome_id, gff3=gff3, dna_fasta=dna_fasta,
            protein_fasta=protein_fasta, species=species, assembly=assembly,
            subgenome=subgenome, annotation_source=annotation_source)
    except ValueError as exc:
        raise PanVariomeError(str(exc)) from exc
    return validate_genome_input(genome).to_dict()


def validate_genome(root: str | Path, genome_id: str) -> dict[str, Any]:
    """校验项目中已声明的 Genome。"""
    project, _paths = _project(root)
    try:
        genome = project.genome_collection.get(genome_id)
    except KeyError as exc:
        raise PanVariomeError(str(exc)) from exc
    return validate_genome_input(genome).to_dict()


def add_genome(
    root: str | Path,
    *,
    genome_id: str,
    gff3: str | Path,
    dna_fasta: str | Path | None = None,
    protein_fasta: str | Path | None = None,
    cds_fasta: str | Path | None = None,
    species: str = "",
    assembly: str = "",
    subgenome: str = "",
    annotation_source: str = "",
) -> dict[str, Any]:
    """添加 Genome；重复 ID 与无效输入均拒绝，成功后保存项目。"""
    project, paths = _project(root)
    try:
        genome = GenomeInput(
            genome_id=genome_id, gff3=gff3, dna_fasta=dna_fasta,
            protein_fasta=protein_fasta, cds_fasta=cds_fasta,
            species=species, assembly=assembly, subgenome=subgenome,
            annotation_source=annotation_source)
    except ValueError as exc:
        raise PanVariomeError(str(exc)) from exc
    validation = validate_genome_input(genome)
    if not validation.ok:
        details = "; ".join(i.message for i in validation.issues if i.level == ERROR)
        raise PanVariomeError(f"基因组 {genome.genome_id} 输入校验失败：{details}")
    try:
        project.genome_collection.add(genome)
        paths.create_skeleton(project)
        paths.write_validation(genome.genome_id, validation.to_dict())
        paths.save_project(project)
    except (ValueError, OSError) as exc:
        raise PanVariomeError(str(exc)) from exc
    return {
        "ok": True,
        "genome_id": genome.genome_id,
        "validation": validation.to_dict(),
        "project": project.to_dict(),
    }


def update_genome_files(
    root: str | Path,
    genome_id: str,
    *,
    dna_fasta: str | Path | None = None,
    protein_fasta: str | Path | None = None,
    gff3: str | Path | None = None,
    cds_fasta: str | Path | None = None,
) -> dict[str, Any]:
    """给已存在 Genome 补齐/更新文件；只允许填空，不允许静默覆盖已有文件。"""
    project, paths = _project(root)
    try:
        old = project.genome_collection.get(genome_id)
    except KeyError as exc:
        raise PanVariomeError(str(exc)) from exc

    def merge(current: str | Path | None, incoming: str | Path | None,
              label: str):
        if not incoming:
            return current
        if current and Path(current).expanduser().resolve() != Path(incoming).expanduser().resolve():
            raise PanVariomeError(
                f"{genome_id} 已有 {label}，不能直接覆盖；请先移除/确认后再更新")
        return incoming

    merged = dict(
        genome_id=genome_id,
        gff3=merge(old.gff3, gff3, "GFF3") or old.gff3,
        dna_fasta=merge(old.dna_fasta, dna_fasta, "DNA FASTA"),
        protein_fasta=merge(old.protein_fasta, protein_fasta, "Protein FASTA"),
        cds_fasta=merge(old.cds_fasta, cds_fasta, "CDS FASTA"),
        species=old.species, assembly=old.assembly,
        subgenome=old.subgenome, annotation_source=old.annotation_source,
        manifest=old.manifest,
    )
    try:
        genome = GenomeInput(**merged)
    except ValueError as exc:
        raise PanVariomeError(str(exc)) from exc
    validation = validate_genome_input(genome)
    if not validation.ok:
        details = "; ".join(i.message for i in validation.issues if i.level == ERROR)
        raise PanVariomeError(f"基因组 {genome_id} 输入校验失败：{details}")
    try:
        project.genome_collection.inputs[genome_id] = genome
        paths.create_skeleton(project)
        paths.write_validation(genome_id, validation.to_dict())
        paths.save_project(project)
    except (ValueError, OSError) as exc:
        raise PanVariomeError(str(exc)) from exc
    return {"ok": True, "genome_id": genome_id,
            "validation": validation.to_dict(), "project": project.to_dict()}


def discover_batch_pairs(
    genome_files: Sequence[str | Path] | None = None,
    gff_files: Sequence[str | Path] | None = None,
    protein_files: Sequence[str | Path] | None = None,
    cds_files: Sequence[str | Path] | None = None,
) -> dict[str, Any]:
    """按文件名配对批量输入；只做配对预览，不写文件。

    用户约定同名：FASTA 与 GFF 去掉已知后缀后相同即配对；Genome_ID 默认使用
    这个配对名，GUI 允许在导入前修改。重复配对名会作为错误报告，不静默覆盖。
    """
    dna_paths = _batch_paths(genome_files)
    protein_paths = _batch_paths(protein_files)
    cds_paths = _batch_paths(cds_files)
    gff_paths = _batch_paths(gff_files)
    issues: list[str] = []
    if not dna_paths and not protein_paths:
        issues.append("未选择任何 genome FASTA")
    if not gff_paths:
        issues.append("未选择任何 GFF3")

    dna = _index_by_key(dna_paths, kind="genome FASTA", issues=issues)
    protein = _index_by_key(protein_paths, kind="protein FASTA", issues=issues)
    cds = _index_by_key(cds_paths, kind="CDS FASTA", issues=issues)
    gff = _index_by_key(gff_paths, kind="GFF3", issues=issues)
    keys = sorted(set(dna) | set(protein) | set(cds))

    rows: list[dict[str, Any]] = []
    for key in keys:
        gff_path = gff.get(key)
        primary = dna[key] if key in dna else protein[key]
        row = {
            "genome_id": _pair_display(primary),
            "dna_fasta": str(dna[key]) if key in dna else "",
            "protein_fasta": str(protein[key]) if key in protein else "",
            "gff3": str(gff_path) if gff_path else "",
            "cds_fasta": str(cds[key]) if key in cds else "",
            "status": BATCH_STATUS_PAIRED if gff_path else BATCH_STATUS_ERROR,
            "message": "同名配对" if gff_path else "找不到同名 GFF3",
        }
        rows.append(row)
    for key in sorted(set(gff) - set(keys)):
        issues.append(f"GFF3 没有对应的 genome FASTA：{gff[key].name}")

    ok = bool(rows) and not issues and all(
        row["status"] == BATCH_STATUS_PAIRED for row in rows)
    return {
        "ok": ok,
        "rows": rows,
        "issues": issues,
        "n_pairs": len(rows),
        "n_issues": len(issues) + sum(
            row["status"] == BATCH_STATUS_ERROR for row in rows),
    }


def add_genomes_batch(
    root: str | Path,
    rows: Sequence[Mapping[str, Any]],
    *,
    species: str = "",
    assembly: str = "",
    subgenome: str = "",
    annotation_source: str = "",
) -> dict[str, Any]:
    """批量添加 Genome；先全量校验，任一行失败则整批不写入。"""
    project, paths = _project(root)
    existing = set(project.genome_collection.genome_ids())
    seen: set[str] = set()
    errors: dict[str, str] = {}
    results: list[dict[str, Any]] = []
    candidates: list[tuple[GenomeInput, Any]] = []

    for index, row in enumerate(rows or (), 1):
        raw_id = str(row.get("genome_id") or "").strip()
        label = raw_id or f"第 {index} 行"
        result: dict[str, Any] = {
            "genome_id": label, "ok": False, "error": "", "validation": None,
        }
        results.append(result)
        if not raw_id:
            errors[label] = "Genome_ID 不能为空"
            result["error"] = errors[label]
            continue
        if raw_id in existing or raw_id in seen:
            errors[label] = f"Genome_ID 重复：{raw_id}"
            result["error"] = errors[label]
            continue
        dna = row.get("dna_fasta") or None
        protein = row.get("protein_fasta") or None
        cds_fasta = row.get("cds_fasta") or None
        gff3 = row.get("gff3") or ""
        if not dna and not protein:
            errors[label] = "必须提供 DNA FASTA 或 Protein FASTA"
            result["error"] = errors[label]
            continue
        if not gff3:
            errors[label] = "缺少 GFF3"
            result["error"] = errors[label]
            continue
        try:
            genome = GenomeInput(
                genome_id=raw_id, gff3=gff3, dna_fasta=dna, protein_fasta=protein,
                cds_fasta=cds_fasta,
                species=species, assembly=assembly, subgenome=subgenome,
                annotation_source=annotation_source)
        except ValueError as exc:
            errors[label] = str(exc)
            result["error"] = errors[label]
            continue
        validation = validate_genome_input(genome)
        if not validation.ok:
            details = "; ".join(i.message for i in validation.issues if i.level == ERROR)
            errors[label] = f"基因组 {raw_id} 输入校验失败：{details}"
            result["error"] = errors[label]
            continue
        seen.add(raw_id)
        candidates.append((genome, validation))
        result["ok"] = True
        result["validation"] = validation.to_dict()

    if not results:
        errors["_batch"] = "没有可导入的配对行"

    if errors:
        for result in results:
            if result["ok"]:
                result["ok"] = False
                result["error"] = "未导入：批次中其他行存在错误"
                result["validation"] = None
        return {
            "ok": False, "added": [], "results": results,
            "errors": errors, "project": project.to_dict(),
        }

    added: list[str] = []
    try:
        for genome, validation in candidates:
            project.genome_collection.add(genome)
            added.append(genome.genome_id)
        paths.create_skeleton(project)
        for genome, validation in candidates:
            paths.write_validation(genome.genome_id, validation.to_dict())
        paths.save_project(project)
    except (ValueError, OSError) as exc:
        raise PanVariomeError(str(exc)) from exc

    return {
        "ok": True, "added": added, "results": results,
        "errors": {}, "project": project.to_dict(),
    }


def remove_genome(root: str | Path, genome_id: str, *, force: bool = False) -> dict[str, Any]:
    """从项目删除 Genome 并清理项目内 genome 目录（归档保留），不删除用户原始文件。

    - 失败/未准备 Genome：没有真实 prepared 产物或分析结果，可直接删除；
    - 已有 prepared 或分析结果：默认拒绝，`force=True` 允许强制删除；
    - 删除后同一 Genome_ID 可以重新导入，旧目录已归档到 `removed_genomes/`。
    """
    project, paths = _project(root)
    try:
        old_genome = project.genome_collection.get(genome_id)
    except KeyError as exc:
        raise PanVariomeError(str(exc)) from exc
    reasons = _result_reasons(project, paths, genome_id)
    if reasons and not force:
        raise PanVariomeError(
            f"基因组 {genome_id} 已有 prepared 或分析结果，禁止删除：\n"
            + "\n".join(f"- {reason}" for reason in reasons)
            + "\n如确认删除项目内该 Genome 数据，请使用强制删除（force=True/二次确认）；"
              "用户原始输入文件不会被删除。")

    safe = genome_dir_name(genome_id)
    source_dir = paths.genome_root(genome_id)
    archive_root = paths.root / "removed_genomes"
    archive_dir: Path | None = None
    moved = False
    try:
        if source_dir.exists():
            archive_root.mkdir(parents=True, exist_ok=True)
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            archive_dir = archive_root / f"{safe}-{stamp}-{os.urandom(3).hex()}"
            os.replace(source_dir, archive_dir)
            moved = True
        project.genome_collection.remove(genome_id)
        paths.save_project(project)
    except Exception as exc:  # noqa: BLE001 - 回滚目录和项目状态
        if "old_genome" in locals():
            project.genome_collection.inputs[genome_id] = old_genome
        if moved and archive_dir is not None and archive_dir.exists() and not source_dir.exists():
            try:
                os.replace(archive_dir, source_dir)
            except OSError:
                pass
        if isinstance(exc, PanVariomeError):
            raise
        raise PanVariomeError(
            f"删除 Genome 失败，已回滚：{type(exc).__name__}: {exc}") from exc

    event = {
        "timestamp": _now_iso(), "action": "remove_genome",
        "genome_id": genome_id, "forced": bool(force),
        "reasons": reasons,
        "archived_dir": str(archive_dir) if archive_dir is not None else "",
        "original_files_untouched": True,
        "original_files": {
            key: str(getattr(old_genome, key))
            for key in ("gff3", "dna_fasta", "protein_fasta", "cds_fasta")
            if getattr(old_genome, key)
        },
    }
    try:
        hist_path = archive_root / "history.json"
        history = []
        if hist_path.is_file():
            try:
                history = list(json.loads(hist_path.read_text(encoding="utf-8")))
            except (OSError, ValueError):
                history = []
        history.append(event)
        _atomic_json(hist_path, history)
    except OSError:
        pass
    return {
        "ok": True, "genome_id": genome_id,
        "archived_dir": str(archive_dir) if archive_dir is not None else "",
        "original_files_untouched": True,
        "project": project.to_dict(),
    }


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _atomic_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{os.urandom(4).hex()}")
    try:
        tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                       encoding="utf-8", newline="\n")
        os.replace(tmp, path)
        return path
    finally:
        tmp.unlink(missing_ok=True)


@lru_cache(maxsize=512)
def _cached_sha256(path_text: str, size: int, mtime_ns: int) -> str:
    digest = sha256()
    with open(path_text, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def file_sha256(path: str | Path | None) -> str:
    if not path:
        return ""
    p = Path(path)
    try:
        st = p.stat()
    except OSError:
        return ""
    if not p.is_file():
        return ""
    try:
        return _cached_sha256(str(p), st.st_size, st.st_mtime_ns)
    except OSError:
        return ""


def file_info(path: str | Path | None) -> dict[str, Any]:
    if not path:
        return {"path": "", "exists": False, "size": 0, "sha256": ""}
    p = Path(path)
    try:
        st = p.stat()
        exists = p.is_file()
    except OSError:
        return {"path": str(p), "exists": False, "size": 0, "sha256": ""}
    return {"path": str(p), "exists": exists,
            "size": int(st.st_size) if exists else 0,
            "sha256": file_sha256(p) if exists else ""}


def _history_path(paths: ProjectPaths, genome_id: str) -> Path:
    return paths.genome_root(genome_id) / "file_history.json"


def _get_genome_file_history(paths: ProjectPaths,
                             genome_id: str) -> list[dict[str, Any]]:
    path = _history_path(paths, genome_id)
    if not path.is_file():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return list(data) if isinstance(data, list) else []


def get_genome_file_history(root: str | Path, genome_id: str) -> list[dict[str, Any]]:
    _project_obj, paths = _project(root)
    return _get_genome_file_history(paths, genome_id)


def replace_genome_files(
    root: str | Path,
    genome_id: str,
    *,
    dna_fasta: str | Path | None = None,
    protein_fasta: str | Path | None = None,
    cds_fasta: str | Path | None = None,
    gff3: str | Path | None = None,
    rerun_preparation: bool = False,
) -> dict[str, Any]:
    """替换已有 Genome 的一个或多个输入文件；原子提交，失败回滚。"""
    project, paths = _project(root)
    try:
        old = project.genome_collection.get(genome_id)
    except KeyError as exc:
        raise PanVariomeError(str(exc)) from exc
    incoming = {
        "dna_fasta": dna_fasta,
        "protein_fasta": protein_fasta,
        "cds_fasta": cds_fasta,
        "gff3": gff3,
    }
    if not any(v not in (None, "") for v in incoming.values()):
        raise PanVariomeError("至少提供一个要替换的文件")

    def norm(value: str | Path | None) -> Path | None:
        return Path(value).expanduser().resolve() if value not in (None, "") else None

    new_values: dict[str, Any] = {
        "genome_id": genome_id,
        "gff3": norm(gff3) or old.gff3,
        "dna_fasta": norm(dna_fasta) if dna_fasta not in (None, "") else old.dna_fasta,
        "protein_fasta": norm(protein_fasta) if protein_fasta not in (None, "") else old.protein_fasta,
        "cds_fasta": norm(cds_fasta) if cds_fasta not in (None, "") else old.cds_fasta,
        "species": old.species, "assembly": old.assembly,
        "subgenome": old.subgenome, "annotation_source": old.annotation_source,
        "manifest": old.manifest,
    }
    try:
        candidate = GenomeInput(**new_values)
    except ValueError as exc:
        raise PanVariomeError(str(exc)) from exc
    # 替换前检查存在性、大小、格式与基本内容。
    validation = validate_genome_input(candidate)
    if not validation.ok:
        details = "; ".join(i.message for i in validation.issues if i.level == ERROR)
        raise PanVariomeError(f"基因组 {genome_id} 替换后输入校验失败：{details}")

    replaced: dict[str, dict[str, str]] = {}
    for kind, value in incoming.items():
        if value in (None, ""):
            continue
        old_path = getattr(old, kind)
        new_path = norm(value)
        if str(old_path or "") == str(new_path or ""):
            continue
        replaced[kind] = {
            "old_path": str(old_path) if old_path else "",
            "new_path": str(new_path) if new_path else "",
            "old_sha256": file_sha256(old_path),
            "new_sha256": file_sha256(new_path),
        }
    if not replaced:
        raise PanVariomeError("新文件与当前 Genome 文件相同，没有可替换内容")

    prepared = paths.genome_prepared(genome_id)
    had_prepared = all((prepared / name).is_file() for name in PREPARED_FILES)
    old_validation_path = prepared / "input_validation.json"
    old_validation_bytes = (old_validation_path.read_bytes()
                            if old_validation_path.is_file() else None)
    old_marker = prepared / STALE_MARKER_NAME
    old_marker_bytes = old_marker.read_bytes() if old_marker.is_file() else None
    event = {
        "timestamp": _now_iso(), "action": "replace",
        "genome_id": genome_id, "replaced": replaced,
        "preparation_status": "stale" if had_prepared else "not_prepared",
        "rerun_preparation": bool(rerun_preparation),
    }
    history_path = _history_path(paths, genome_id)
    old_history_bytes = history_path.read_bytes() if history_path.is_file() else None
    try:
        project.genome_collection.inputs[genome_id] = candidate
        paths.write_validation(genome_id, validation.to_dict())
        if had_prepared:
            _atomic_json(old_marker, {
                "stale": True,
                "reason": "Genome input files replaced",
                "detected_at": event["timestamp"],
                "replaced": replaced,
            })
        paths.save_project(project)
        history = get_genome_file_history(root, genome_id)
        history.append(event)
        _atomic_json(history_path, history)
    except Exception as exc:  # noqa: BLE001 - 回滚项目/校验/标记
        project.genome_collection.inputs[genome_id] = old
        try:
            if old_validation_bytes is None:
                old_validation_path.unlink(missing_ok=True)
            else:
                old_validation_path.write_bytes(old_validation_bytes)
            if old_marker_bytes is None:
                old_marker.unlink(missing_ok=True)
            else:
                old_marker.write_bytes(old_marker_bytes)
            if old_history_bytes is None:
                history_path.unlink(missing_ok=True)
            else:
                history_path.write_bytes(old_history_bytes)
        except OSError:
            pass
        if isinstance(exc, PanVariomeError):
            raise
        raise PanVariomeError(f"替换提交失败，已回滚：{type(exc).__name__}: {exc}") from exc

    result: dict[str, Any] = {
        "ok": True, "genome_id": genome_id, "replaced": replaced,
        "validation": validation.to_dict(), "project": project.to_dict(),
        "stale": had_prepared,
        "needs_repreparation": bool(had_prepared),
        "history_file": str(history_path),
        "history": event,
    }
    if rerun_preparation:
        prep = prepare_one(root, genome_id, force=True)
        result["preparation"] = prep
        result["stale"] = not bool(prep.get("ok"))
        result["needs_repreparation"] = not bool(prep.get("ok"))
    return result


def prepare_one(root: str | Path, genome_id: str, *, force: bool = False) -> dict[str, Any]:
    """标准化一个 Genome；失败作为结构化结果返回，不抛出给其他 Genome。"""
    project, paths = _project(root)
    try:
        genome = project.genome_collection.get(genome_id)
    except KeyError as exc:
        raise PanVariomeError(str(exc)) from exc
    try:
        result = prepare_genome(genome, paths, force=force)
    except Exception as exc:  # noqa: BLE001 - 单 Genome 失败必须隔离
        return {
            "ok": False, "genome_id": genome_id,
            "error": f"{type(exc).__name__}: {exc}", "files": {},
        }
    payload = result.to_dict()
    actual = [name for name in PREPARED_FILES
              if (paths.genome_prepared(genome_id) / name).is_file()]
    payload["ok"] = bool(result.ok) and len(actual) == len(PREPARED_FILES)
    payload["prepared_files"] = actual
    if not payload["ok"] and not payload.get("error"):
        payload["error"] = "prepared 产物不完整，详见 preparation_report.json"
    return payload


def prepare_selected(
    root: str | Path,
    genome_ids: Sequence[str] | None = None,
    *,
    force: bool = False,
) -> dict[str, Any]:
    """逐 Genome 标准化；一个失败不影响其他 Genome。"""
    project, _paths = _project(root)
    all_ids = project.genome_collection.genome_ids()
    selected = list(genome_ids) if genome_ids is not None else all_ids
    unknown = [gid for gid in selected if gid not in all_ids]
    if unknown:
        raise PanVariomeError(f"未声明的 Genome_ID：{', '.join(unknown)}")
    results: dict[str, dict[str, Any]] = {}
    errors: dict[str, str] = {}
    for gid in selected:
        result = prepare_one(root, gid, force=force)
        results[gid] = result
        if not result.get("ok"):
            errors[gid] = str(result.get("error") or "preparation 失败")
    return {
        "ok": not errors,
        "results": results,
        "errors": errors,
        "snapshot": project_snapshot(root),
    }


def _project_snapshot_signature(
    paths: ProjectPaths, project: MultiGenomeProject,
) -> tuple[Any, ...]:
    parts: list[Any] = [paths_signature(paths.project_json)]
    for genome in project.genome_collection:
        gid = genome.genome_id
        prepared = paths.genome_prepared(gid)
        parts.append(paths_signature(
            genome.dna_fasta, genome.protein_fasta,
            genome.cds_fasta, genome.gff3,
            prepared / "input_validation.json",
            prepared / "preparation_report.json",
            prepared / INPUT_FINGERPRINT_NAME,
            prepared / STALE_MARKER_NAME,
            _history_path(paths, gid),
            *[prepared / name for name in PREPARED_FILES],
        ))
    return tuple(parts)


def _build_project_snapshot(
    project: MultiGenomeProject, paths: ProjectPaths,
) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    for genome in project.genome_collection:
        gid = genome.genome_id
        validation = _validation_payload(paths.genome_prepared(gid) / "input_validation.json")
        preparation = _validation_payload(paths.genome_prepared(gid) / "preparation_report.json")
        files = _prepared_files(paths, gid)
        error = str(preparation.get("error") or "") or _first_error(validation)
        if validation:
            validation_status = STATUS_VALID if validation.get("ok") else STATUS_INVALID
        else:
            validation_status = STATUS_NOT_CHECKED
        stale = False
        if preparation and files:
            stale = preparation_is_stale(genome, paths)
        complete = set(files) >= set(PREPARED_FILES)
        if preparation:
            if stale:
                preparation_status = STATUS_STALE
            else:
                preparation_status = (
                    STATUS_PREPARED
                    if preparation.get("ok") and complete else STATUS_FAILED)
        else:
            preparation_status = STATUS_NOT_PREPARED
        history = _get_genome_file_history(paths, gid)
        rows.append({
            "genome_id": gid,
            "input_kind": genome.input_kind,
            "dna_fasta": _file_state(genome.dna_fasta),
            "protein_fasta": _file_state(genome.protein_fasta),
            "cds_fasta": _file_state(genome.cds_fasta),
            "gff3": _file_state(genome.gff3),
            "files_info": {
                "dna_fasta": file_info(genome.dna_fasta),
                "protein_fasta": file_info(genome.protein_fasta),
                "cds_fasta": file_info(genome.cds_fasta),
                "gff3": file_info(genome.gff3),
            },
            "input_validation": validation_status,
            "preparation": preparation_status,
            "stale": stale,
            "needs_repreparation": bool(stale),
            "last_replaced_at": history[-1].get("timestamp", "") if history else "",
            "replacement_history": history,
            "error": error,
            "prepared_files": files,
            "prepared_dir": str(paths.genome_prepared(gid)),
        })
    return {
        "ok": True,
        "project_id": project.project_id,
        "project_name": project.project_name,
        "root": str(paths.root),
        "n_genomes": project.n_genomes,
        "created_at": project.created_at,
        "genomes": rows,
    }


def project_snapshot(root: str | Path) -> dict[str, Any]:
    """生成 Project Overview 所需的纯数据快照（按文件 stat 缓存）。"""
    project, paths = _project(root)
    signature = _project_snapshot_signature(paths, project)
    return cached(
        "project.snapshot",
        str(paths.root),
        signature,
        lambda: _build_project_snapshot(project, paths),
        max_entries=32,
    )


def run_preparation_task(ctx: Any, root: str | Path, *, genome_ids: Sequence[str] | None = None,
                         force: bool = False) -> dict[str, Any]:
    """TaskRunner 任务函数：只返回普通 Python 数据，不接触 Qt。"""
    note = getattr(ctx, "note", lambda _text: None)
    check = getattr(ctx, "check", lambda: None)
    step = getattr(ctx, "step", None)

    note("正在加载项目")
    project, _paths = _project(root)
    all_ids = project.genome_collection.genome_ids()
    selected = list(genome_ids) if genome_ids is not None else all_ids
    results: dict[str, dict[str, Any]] = {}
    errors: dict[str, str] = {}
    for index, gid in enumerate(selected, 1):
        check()
        if step is not None:
            step(index, max(len(selected), 1), f"正在准备 {gid}")
        else:
            note(f"正在准备 {gid} ({index}/{len(selected)})")
        result = prepare_one(root, gid, force=force)
        results[gid] = result
        if not result.get("ok"):
            errors[gid] = str(result.get("error") or "preparation 失败")
    note("正在刷新项目状态")
    return {
        "ok": not errors,
        "results": results,
        "errors": errors,
        "snapshot": project_snapshot(root),
    }


__all__ = [
    "STATUS_NOT_CHECKED", "STATUS_VALID", "STATUS_INVALID",
    "STATUS_NOT_PREPARED", "STATUS_PREPARING", "STATUS_PREPARED",
    "STATUS_STALE", "STATUS_FAILED",
    "FILE_EXISTS", "FILE_MISSING", "FILE_NOT_SET",
    "BATCH_STATUS_PAIRED", "BATCH_STATUS_ERROR",
    "create_project", "open_project", "save_project", "validate_genome_inputs",
    "validate_genome", "add_genome", "update_genome_files",
    "replace_genome_files", "get_genome_file_history", "file_info", "file_sha256",
    "discover_batch_pairs", "add_genomes_batch",
    "remove_genome", "prepare_one",
    "prepare_selected", "project_snapshot", "run_preparation_task",
]

"""Minimap2 + SyRI GUI 适配层（只读引用项目 Genome，不写 Genome Collection）。"""
from __future__ import annotations

import gzip
import hashlib
import os
import threading
from pathlib import Path
from typing import Any, Iterable

from panvariome.core.exceptions import PanVariomeError
from panvariome.integrations import syri as syri_backend

__all__ = [
    "project_dna_fastas", "describe_input", "validate_syri_inputs",
    "check_output_conflict", "check_syri_runtime", "run_syri_task",
    "submit_syri_task", "result_to_rows", "run_result_summary",
]

_FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz"}

# Large reference FASTA 会被每个 Query 的校验重复读取；按路径+mtime+size 缓存。
_DESCRIBE_CACHE: dict[tuple[str, int, int], dict[str, Any]] = {}
_HEADER_CACHE: dict[tuple[str, int, int], list[str]] = {}
_CACHE_LOCK = threading.Lock()


def _cache_key(path: Path) -> tuple[str, int, int] | None:
    try:
        st = path.stat()
    except OSError:
        return None
    return (str(path), int(st.st_mtime_ns), int(st.st_size))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _headers(path: Path) -> list[str]:
    key = _cache_key(path)
    if key is not None:
        with _CACHE_LOCK:
            cached = _HEADER_CACHE.get(key)
        if cached is not None:
            return list(cached)
    opener = gzip.open if path.suffix.lower() in (".gz", ".gzip") else open
    names: list[str] = []
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    names.append(line[1:].strip().split()[0] if line[1:].strip() else "")
    except (OSError, EOFError, UnicodeDecodeError):
        return []
    if key is not None:
        with _CACHE_LOCK:
            _HEADER_CACHE[key] = list(names)
    return names


def project_genome_rows(
    controller: Any,
) -> tuple[list[dict[str, Any]], dict[str, str]]:
    """一次 open_project 同时返回 DNA FASTA 行与 GFF3 映射。"""
    if controller is None or not getattr(controller, "has_project", lambda: False)():
        return [], {}
    root = getattr(controller, "root", None)
    if root is None:
        return [], {}
    payload = controller.open_project(root)
    project = dict(payload.get("project") or {})
    rows: list[dict[str, Any]] = []
    gff_map: dict[str, str] = {}
    for genome in project.get("genomes") or ():
        gid = str(genome.get("genome_id") or "")
        raw = str(genome.get("dna_fasta") or "")
        if gid and raw:
            path = Path(raw)
            rows.append({
                "genome_id": gid,
                "source": "Project Genome",
                "path": str(path),
                "exists": path.is_file(),
                "bytes": path.stat().st_size if path.is_file() else 0,
            })
        gff = str(genome.get("gff3") or "")
        if gid and gff:
            gff_map[gid] = gff
    return rows, gff_map


def project_dna_fastas(controller: Any) -> list[dict[str, Any]]:
    """从 controller.open_project() 的完整项目数据读取原始 DNA FASTA。"""
    rows, _gff_map = project_genome_rows(controller)
    return rows


def describe_input(path: str | Path) -> dict[str, Any]:
    p = Path(path).expanduser().resolve()
    key = _cache_key(p)
    if key is not None:
        with _CACHE_LOCK:
            cached = _DESCRIBE_CACHE.get(key)
        if cached is not None:
            return dict(cached)
    info: dict[str, Any] = {
        "path": str(p), "source": "External FASTA",
        "exists": p.is_file(), "is_file": p.is_file(),
        "readable": bool(p.is_file() and os.access(p, os.R_OK)),
        "bytes": p.stat().st_size if p.is_file() else 0,
        "suffix": p.suffix.lower(), "sha256": "",
        "sequence_count": 0, "numeric_chromosomes": [], "chromosome_names": [],
    }
    if not p.is_file():
        return info
    if p.suffix.lower() not in (".gz", ".gzip"):
        # 未压缩 FASTA：一次读取同时计算 SHA256 和序列头。
        digest = hashlib.sha256()
        names: list[str] = []
        with p.open("rb") as handle:
            for raw in handle:
                digest.update(raw)
                if raw.startswith(b">"):
                    text = raw[1:].decode("utf-8", errors="replace").strip()
                    names.append(text.split()[0] if text else "")
        info["sha256"] = digest.hexdigest()
        if key is not None:
            with _CACHE_LOCK:
                _HEADER_CACHE[key] = list(names)
    else:
        info["sha256"] = _sha256(p)
        names = _headers(p)
    info["sequence_count"] = len(names)
    info["chromosome_names"] = names[:20]
    info["numeric_chromosomes"] = sorted({n for n in names if n.isdigit()})
    if key is not None:
        with _CACHE_LOCK:
            _DESCRIBE_CACHE[key] = dict(info)
    return info


def check_output_conflict(out_dir: str | Path, prefix: str = "sample") -> list[str]:
    out = Path(out_dir).expanduser().resolve()
    names = ["alignment.paf", f"{prefix}syri.out", f"{prefix}syri.vcf",
             f"{prefix}syri.summary"]
    return [str(out / name) for name in names if (out / name).exists()]


def validate_syri_inputs(reference: str | Path, query: str | Path,
                         out_dir: str | Path, *, prefix: str = "sample") -> dict[str, Any]:
    ref = Path(reference).expanduser().resolve()
    qry = Path(query).expanduser().resolve()
    out = Path(out_dir).expanduser().resolve()
    errors: list[str] = []
    warnings: list[str] = []
    if ref == qry:
        errors.append("Reference 与 Query 不能指向同一个文件")
    if out.exists() and not out.is_dir():
        errors.append(f"输出路径不是目录：{out}")
    existing = check_output_conflict(out, prefix)
    if existing:
        errors.append("输出目录已有结果，请选择新目录：" + existing[0])

    info_ref = describe_input(ref)
    info_qry = describe_input(qry)
    for label, info in (("Reference", info_ref), ("Query", info_qry)):
        if not info["exists"]:
            errors.append(f"{label} FASTA 不存在：{info['path']}")
            continue
        if not info["readable"]:
            errors.append(f"{label} FASTA 不可读：{info['path']}")
        if info["bytes"] == 0:
            errors.append(f"{label} FASTA 为空：{info['path']}")
        if info["suffix"] not in _FASTA_SUFFIXES and not info["path"].lower().endswith((".fa.gz", ".fasta.gz", ".fna.gz")):
            warnings.append(f"{label} 扩展名不是常见 FASTA：{info['suffix']}")
        if info["sequence_count"] == 0:
            errors.append(f"{label} FASTA 没有可解析的序列记录：{info['path']}")
        if info["numeric_chromosomes"]:
            errors.append(
                f"{label} 含纯数字染色体名（{', '.join(info['numeric_chromosomes'][:5])}）；"
                "SyRI 会拒绝，请先改为 Chr1 等非纯数字名称")
    matching = syri_backend.chromosome_matching_diagnostics(
        ref, qry, reference_names=_headers(ref), query_names=_headers(qry))
    if matching["category"] in ("NONE", "PARTIAL"):
        warnings.append(matching["message"] or f"染色体匹配状态：{matching['category']}")
    return {"ok": not errors, "errors": errors, "warnings": warnings,
            "reference": info_ref, "query": info_qry,
            "chromosome_matching": matching, "out_dir": str(out)}


def check_syri_runtime(minimap2: str | Path | None = None) -> dict[str, Any]:
    return syri_backend.check_syri_runtime(minimap2=minimap2)


def run_syri_task(ctx: Any, *, reference: str | Path, query: str | Path,
                  out_dir: str | Path, preset: str = "asm5", threads: int = 4,
                  prefix: str = "sample", runtime_root: str | Path | None = None,
                  minimap2: str | Path | None = None,
                  timeout: float | None = None) -> dict[str, Any]:
    """TaskRunner 任务函数：只调用已验证后端，不做 GUI 操作。"""
    ctx.check()
    ctx.step(0, 4, "检查输入")
    validation = validate_syri_inputs(reference, query, out_dir, prefix=prefix)
    if not validation["ok"]:
        raise PanVariomeError("；".join(validation["errors"][:5]))
    for warning in validation["warnings"]:
        ctx.note("警告：" + warning)
    ctx.step(1, 4, "minimap2 + SyRI 运行中（后端阶段执行）")
    ctx.note(f"Reference: {validation['reference']['path']}")
    ctx.note(f"Query: {validation['query']['path']}")
    result = syri_backend.run_syri_from_fasta(
        reference, query, out_dir, preset=preset, threads=int(threads),
        prefix=prefix, runtime_root=runtime_root, minimap2=minimap2,
        timeout=timeout,
        cancel=lambda: bool(ctx.cancelled))
    ctx.step(3, 4, "结果验证与提交完成")
    result["input_snapshot"] = {
        "reference": validation["reference"],
        "query": validation["query"],
        "chromosome_matching": validation["chromosome_matching"],
    }
    if ctx.cancelled and result.get("status") != "CANCELLED":
        result["warnings"].append("用户取消请求已在任务完成后收到；未终止外部进程")
    ctx.step(4, 4, "完成")
    return result


def submit_syri_task(runner: Any, **kwargs: Any) -> Any:
    return runner.submit(run_syri_task, **kwargs)


def result_to_rows(result: dict[str, Any]) -> list[tuple[str, str]]:
    rows = [
        ("Status", str(result.get("status", ""))),
        ("Reference", str(result.get("reference", ""))),
        ("Query", str(result.get("query", ""))),
        ("PAF", str(result.get("paf", ""))),
        ("输出目录", str(result.get("out_dir", ""))),
        ("Runtime", str(result.get("runtime", ""))),
        ("失败原因", "；".join(result.get("failure_reasons", []) or [])),
        ("警告", "；".join(result.get("warnings", []) or [])),
        ("诊断文件", str(result.get("diagnostic_file", ""))),
    ]
    for suffix, item in (result.get("outputs") or {}).get("checks", {}).items():
        rows.append((f"输出.{suffix}",
                     f"{item.get('path', '')} ({item.get('bytes', 0)} bytes)"))
    return rows


def run_result_summary(result: dict[str, Any]) -> str:
    return syri_backend.format_syri_result(result)

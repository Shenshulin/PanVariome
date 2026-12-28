"""Phase 4：多基因组 Gene Family 自动化工作流（B1 sequence / B2 pfam）。

只编排生命周期，不实现也不复制任何 B1/B2 算法：

* B1 → `family.sequence_search.run_sequence_search`
  （正向 blastp + 全蛋白组反向搜索 + Strict RBH / Non-RBH 分类）
* B2 → `family.pfam_search.run_pfam_search`（HMMER，GA 优先）

方案 A：不改底层输出列；解析/判定原因等内部列只在 metadata 中记录，
不往 members/domains 里注入新列。
"""

from __future__ import annotations

import json
import logging
from copy import deepcopy
from dataclasses import dataclass, field
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import pandas as pd

from ... import __version__
from ...core.exceptions import PanVariomeError
from ...integrations import diamond
from ..core.models import (
    STATUS_FAILED, STATUS_PARTIAL, STATUS_PREPARED, STATUS_RUNNING,
    STATUS_SUCCEEDED, AnalysisConfig, AnalysisRun, MultiGenomeProject,
    ReferenceDataset,
)
from ..core.store import ProjectPaths
from ..family import (
    FamilySearchConfig, FamilySearchOutput, FamilySearchParams, PfamSearchConfig,
    PfamSearchOutput, ReverseSearchParams, TargetProteome,
)
from ..family.domain_filter import PfamParams
from ..family.hmm_model import validate_hmm
from ..family.pfam_search import DOMAIN_COLUMNS, run_pfam_search
from ..family.sequence_search import RBH_COLUMNS, UNIFIED_COLUMNS, run_sequence_search
from ..fasta import check_fasta, fasta_ids, safe_tag
from ..inputs.preparation import (
    genome_input_fingerprint, prepare_all, prepare_genome,
)
from ..modes.common import write_mode_df
from ..reporting import family_report as fr
from . import cache as _cache
from . import family_cache as _fcache

log = logging.getLogger(__name__)
PROGRESS = Callable[[str, str, str], None]

METHODS = ("sequence", "pfam")
B1_RESULT_FILES = ("sequence_hits.tsv", "family_summary.tsv",
                   "annotated_results.tsv", "run_metadata.json")
B2_RESULT_FILES = ("pfam_hits.tsv", "domain_evidence.tsv",
                   "annotated_results.tsv", "run_metadata.json")

B1_META_COLUMNS = ("Genome_ID", "Family", "Assembly", "Subgenome")
B2_META_COLUMNS = ("Genome_ID",)


@dataclass(slots=True)
class FamilyProjectOutput:
    ok: bool = False
    project_id: str = ""
    run_id: str = ""
    method: str = ""
    out_dir: Path | None = None
    run: AnalysisRun | None = None
    per_genome: dict[str, list[dict[str, Any]]] = field(default_factory=dict)
    reference_ids: list[str] = field(default_factory=list)
    report_paths: dict[str, Path] = field(default_factory=dict)
    errors: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {"ok": self.ok, "project_id": self.project_id, "run_id": self.run_id,
                "method": self.method, "status": self.run.status if self.run else "",
                "per_genome": self.per_genome, "reference_ids": self.reference_ids,
                "reports": {k: str(v) for k, v in self.report_paths.items()},
                "errors": self.errors}


def _progress(cb: PROGRESS | None, gid: str, stage: str, msg: str) -> None:
    if cb is not None:
        cb(gid, stage, msg)


def _sha_or_empty(p: Path | None) -> str:
    return _cache.sha256_file(p) if p is not None and Path(p).is_file() else ""


def _reference_proteome_db(
    project: MultiGenomeProject,
    run: AnalysisRun,
    config: AnalysisConfig,
    paths: ProjectPaths,
    refs: Sequence[tuple[str, Path]],
) -> dict[str, Any]:
    """为整个 Run 构建并复用唯一的 full_reference_proteome DIAMOND DB。"""
    raw = dict(config.params or {})
    source = Path(str(raw.get("reference_proteome") or "")).expanduser().resolve()
    if not str(source) or not source.is_file():
        raise PanVariomeError(
            "缺少 Reference Proteome FASTA；请先在 B1 配置中补充并保存")

    source_sha = _cache.sha256_file(source)
    protein_count = len(fasta_ids(source))
    check_fasta(source, label="Reference Proteome FASTA")

    proteome_ids = set(fasta_ids(source))
    matched: set[str] = set()
    unmatched: list[str] = []
    for _label, ref_path in refs:
        for ident in fasta_ids(ref_path):
            if ident in proteome_ids:
                matched.add(ident)
            else:
                unmatched.append(ident)
    if unmatched:
        preview = "、".join(sorted(set(unmatched))[:8])
        raise PanVariomeError(
            f"Family Reference 有 {len(set(unmatched))} 个蛋白 ID 不在"
            f" Reference Proteome 中：{preview}")

    mapping_digest = sha256("\n".join(sorted(matched)).encode("utf-8")).hexdigest()
    diamond_version = _fcache.diamond_version()
    root = paths.run_root(run.run_id) / "reference_proteome"
    source_dir = root / "source"
    work_dir = root / "work"
    db_dir = work_dir / "db"
    for directory in (root, source_dir, work_dir, db_dir):
        directory.mkdir(parents=True, exist_ok=True)
    copied = source_dir / "reference_proteome.fa"
    if not copied.is_file() or _cache.sha256_file(copied) != source_sha:
        copied.write_bytes(source.read_bytes())

    prefix = db_dir / "full_reference_proteome"
    metadata_path = root / "reference_proteome_metadata.json"
    expected_meta = {
        "database_type": "full_reference_proteome",
        "source_fasta": str(source),
        "source_sha256": source_sha,
        "protein_count": protein_count,
        "diamond_version": diamond_version,
        "db_prefix": str(prefix),
    }
    db_ready = diamond.db_file(prefix).is_file()
    meta_ready = False
    if metadata_path.is_file():
        try:
            meta_ready = all(json.loads(metadata_path.read_text(encoding="utf-8")).get(k) == v
                             for k, v in expected_meta.items())
        except (OSError, ValueError):
            meta_ready = False
    if not (db_ready and meta_ready):
        diamond.make_db(
            source, prefix, title="full_reference_proteome",
            log_path=work_dir / "makediamonddb.log", reuse=False)
        metadata_path.write_text(
            json.dumps({**expected_meta, "created_at": datetime.now(timezone.utc).isoformat()},
                       ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    return {
        "path": source, "sha256": source_sha, "protein_count": protein_count,
        "mapping_digest": mapping_digest, "n_mapped": len(matched),
        "db_prefix": prefix, "metadata_path": metadata_path,
        "diamond_version": diamond_version, "database_type": "full_reference_proteome",
    }


def _input_fingerprint(genome: Any) -> dict[str, Any]:
    """只依赖用户显式输入 + Preparation 参数（含 CDS 指纹）。"""
    return genome_input_fingerprint(genome)


def _params_from_config(method: str, config: AnalysisConfig) -> Any:
    values = dict(config.params or {})
    if method == "sequence":
        allowed = {k for k in FamilySearchParams.__dataclass_fields__}
        return FamilySearchParams(**{k: v for k, v in values.items() if k in allowed})
    allowed = {k for k in PfamParams.__dataclass_fields__}
    return PfamParams(**{k: v for k, v in values.items() if k in allowed})


def _params_dict(params: Any) -> dict[str, Any]:
    if hasattr(params, "as_dict"):
        return dict(params.as_dict())
    return {k: getattr(params, k) for k in type(params).__dataclass_fields__}


def _prepare_references(dataset: ReferenceDataset) -> list[tuple[str, Path]]:
    refs: list[tuple[str, Path]] = []
    for i, raw in enumerate(dataset.files):
        label = dataset.labels[i] if i < len(dataset.labels) else Path(raw).stem
        refs.append((str(label), Path(raw)))
    return refs


def _write_manifest(out_dir: Path, refs: Sequence[tuple[str, Path]],
                    dataset: ReferenceDataset, method: str) -> dict[str, Any]:
    rows = []
    for label, path in refs:
        if method == "sequence":
            n, dup = check_fasta(path, label=label)
            rows.append({"label": label, "path": str(path),
                         "sha256": _cache.sha256_file(path), "n_records": n,
                         "duplicate_ids": dup})
        else:
            ok, errors, warnings = validate_hmm(path)
            rows.append({"label": label, "path": str(path),
                         "sha256": _cache.sha256_file(path),
                         "valid": bool(ok), "errors": errors, "warnings": warnings})
    payload = {"kind": dataset.kind, "method": method,
               "n_references": len(rows), "references": rows,
               "note": "参考名称由用户提供，不从文件名推断"}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "reference_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return payload


def _prepare_inputs(project: MultiGenomeProject, paths: ProjectPaths,
                    run: AnalysisRun, out: FamilyProjectOutput) -> dict[str, Any]:
    """Stage 2：prepare_all + 原始输入变化强制重做 + 状态写入。"""
    prepared = prepare_all(project.genome_collection, paths)
    for gid in project.genome_collection.genome_ids():
        genome = project.genome_collection.get(gid)
        fp = _input_fingerprint(genome)
        stamp = paths.genome_prepared(gid) / "input_fingerprint.json"
        changed = True
        if stamp.is_file():
            try:
                changed = json.loads(stamp.read_text(encoding="utf-8")) != fp
            except (ValueError, OSError):
                changed = True
        if changed:
            prepared[gid] = prepare_genome(genome, paths, force=True)
            stamp.parent.mkdir(parents=True, exist_ok=True)
            stamp.write_text(json.dumps(fp, ensure_ascii=False, indent=2) + "\n",
                             encoding="utf-8")
    checks: dict[str, Any] = {}
    for gid, res in prepared.items():
        checks[gid] = res.validation.to_dict() if res.validation else {}
        gr = run.genome_runs[gid]
        if res.ok:
            gr.prepared_proteins = str(res.files.get("proteins.fasta", ""))
            gr.mark(STATUS_PREPARED, stage="stage2")
        else:
            gr.mark(STATUS_FAILED, error=res.error, stage="stage2")
            out.errors[gid] = res.error
    return {"prepared": prepared, "input_checks": checks}


def run_family_project(
    project: MultiGenomeProject,
    reference_dataset: ReferenceDataset | None = None,
    method: str = "sequence",
    config: AnalysisConfig | None = None,
    output_dir: str | Path | None = None,
    force: bool = False,
    genome_ids: Sequence[str] | None = None,
    progress_callback: PROGRESS | None = None,
    *,
    run_id: str | None = None,
    project_paths: ProjectPaths | None = None,
) -> FamilyProjectOutput:
    """运行多基因组 Gene Family 工作流（B1 sequence / B2 pfam）。"""
    method = str(method or "").strip().lower()
    if method not in METHODS:
        raise ValueError(f"method 只能是 {' / '.join(METHODS)}（当前 {method!r}）")
    dataset = reference_dataset or project.reference_dataset
    cfg = config or project.analysis_config
    out = FamilyProjectOutput(project_id=project.project_id, method=method)

    # ---- Stage 1：项目与参考集验证 ---------------------------------------
    if not project.project_id:
        raise ValueError("project_id 不能为空")
    ids = project.genome_collection.genome_ids()
    if len(set(ids)) != len(ids):
        raise ValueError("Genome_ID 重复，项目不允许有多个相同标识")
    expected_kind = "family_sequence" if method == "sequence" else "family_pfam"
    if dataset.kind and dataset.kind != expected_kind:
        raise ValueError(f"参考数据集类型 {dataset.kind!r} 与 method={method!r} 不一致")
    refs = _prepare_references(dataset)
    if not refs:
        raise ValueError("未提供任何参考文件")
    for _label, path in refs:
        if not path.is_file():
            raise FileNotFoundError(f"参考文件不存在：{path}")
        if method == "sequence":
            check_fasta(path, label="参考蛋白 FASTA")
        else:
            ok, errors, _warnings = validate_hmm(path, require_ga=False)
            if not ok:
                raise PanVariomeError("HMM 文件校验失败：" + "; ".join(errors))
    paths = project_paths or ProjectPaths(project.root or output_dir or ".")
    run = project.new_run(run_id=run_id, analysis_mode="family", reference=dataset)
    out.run, out.run_id = run, run.run_id
    base = Path(output_dir) if output_dir else paths.run_root(run.run_id)
    base.mkdir(parents=True, exist_ok=True)
    paths.save_project(project)
    paths.save_run(project, run.run_id)
    manifest = _write_manifest(base, refs, dataset, method)
    out.reference_ids = [label for label, _p in refs]
    b1_reference_db: dict[str, Any] | None = None
    if method == "sequence":
        b1_reference_db = _reference_proteome_db(project, run, cfg, paths, refs)
        _progress(progress_callback, "*", "stage1", "Reference Proteome DB 就绪")
    _progress(progress_callback, "*", "stage1", "项目检查完成")

    # ---- Stage 2：输入标准化 ---------------------------------------------
    prep = _prepare_inputs(project, paths, run, out)
    prepared, input_checks = prep["prepared"], prep["input_checks"]
    paths.save_run(project, run.run_id)

    scope = set(genome_ids) if genome_ids is not None else set(ids)
    unknown = scope - set(ids)
    if unknown:
        raise ValueError(f"未知的 Genome_ID：{sorted(unknown)}")

    params = _params_from_config(method, cfg)
    pdict = _params_dict(params)
    raw_params = dict(cfg.params or {})
    reverse_payload = ReverseSearchParams.from_mapping(raw_params).as_dict()
    per_genome: dict[str, pd.DataFrame] = dict()
    per_domain: dict[str, pd.DataFrame] = dict()
    per_result: dict[str, Any] = dict()
    genome_meta: dict[str, dict[str, str]] = dict()

    for gid in ids:
        gr = run.genome_runs[gid]
        if not prepared[gid].ok:
            continue
        genome = project.genome_collection.get(gid)
        gdir = paths.run_genome_dir(run.run_id, gid)
        results_dir = paths.run_genome_results(run.run_id, gid)
        for d in (gdir, results_dir, paths.run_genome_logs(run.run_id, gid),
                  paths.run_genome_evidence(run.run_id, gid)):
            d.mkdir(parents=True, exist_ok=True)
        proteins = paths.genome_prepared(gid) / "proteins.fasta"
        mapping = paths.genome_prepared(gid) / "gene_protein_map.tsv"
        if not proteins.is_file() or not mapping.is_file():
            gr.mark(STATUS_FAILED, error="缺少 prepared/proteins.fasta 或 gene_protein_map.tsv",
                    stage="stage2")
            out.errors[gid] = gr.error_message
            continue

        gr.mark(STATUS_RUNNING, stage="stage3")
        _progress(progress_callback, gid, "stage3", "参考数据集准备完成")
        paths.save_run(project, run.run_id)

        # ---- Stage 3：fingerprint / force / scope -------------------------
        if method == "sequence":
            expected = _fcache.sequence_fingerprint(
                project_id=project.project_id, run_id=run.run_id, genome_id=gid,
                proteins=proteins, mapping=mapping,
                input_fingerprint=_input_fingerprint(genome),
                references=refs, params={**pdict, **reverse_payload},
                reference_proteome=(b1_reference_db or {}).get("path"),
                reference_proteome_sha256=(b1_reference_db or {}).get("sha256", ""),
                reference_proteome_count=(b1_reference_db or {}).get("protein_count", 0),
                mapping_digest=(b1_reference_db or {}).get("mapping_digest", ""))
            tool_field, algo = "diamond_version", _fcache.B1_ALGORITHM_VERSION
        else:
            expected = _fcache.pfam_fingerprint(
                project_id=project.project_id, run_id=run.run_id, genome_id=gid,
                proteins=proteins, mapping=mapping,
                input_fingerprint=_input_fingerprint(genome),
                models=refs, params=pdict)
            tool_field, algo = "hmmsearch_version", _fcache.B2_ALGORITHM_VERSION

        files = B1_RESULT_FILES if method == "sequence" else B2_RESULT_FILES
        extra_required = (
            "reference_proteome", "reference_proteome_sha256",
            "reference_proteome_count", "mapping_digest",
        ) if method == "sequence" else ()
        if (_fcache.reusable(results_dir, expected, files,
                             algorithm_version=algo, tool_field=tool_field,
                             extra_required=extra_required)
                and (not force or gid not in scope)):
            hits_name = fr.B1_HITS if method == "sequence" else fr.B2_HITS
            hp = results_dir / hits_name
            per_genome[gid] = (pd.read_csv(hp, sep="\t", dtype=str,
                                           keep_default_na=False, encoding="utf-8-sig")
                               if hp.is_file() else pd.DataFrame())
            if method == "pfam":
                dp = results_dir / fr.B2_DOMAINS
                per_domain[gid] = (pd.read_csv(dp, sep="\t", dtype=str,
                                               keep_default_na=False, encoding="utf-8-sig")
                                   if dp.is_file() else pd.DataFrame())
            gr.mark(STATUS_SUCCEEDED, stage="stage4(reused)")
            _progress(progress_callback, gid, "stage4", "复用已有结果")
            paths.save_run(project, run.run_id)
            continue
        if gid not in scope:
            _progress(progress_callback, gid, "skip", "不在本次执行范围")
            continue

        # ---- Stage 4：调用原始算法 ---------------------------------------
        target = TargetProteome(species=gid, path=proteins, mapping=mapping)
        results: list[dict[str, Any]] = []
        failed = ""
        try:
            if method == "sequence":
                for label, ref_path in refs:
                    _progress(progress_callback, gid, "stage4", f"B1 参考 {label}")
                    ref_out = gdir / "references" / safe_tag(label)
                    ref_out.mkdir(parents=True, exist_ok=True)
                    _verify_b1_db(ref_out, proteins, expected.get("diamond_version", ""))
                    p = deepcopy(params)
                    p.family_name = label
                    rp_db = b1_reference_db or {}
                    res: FamilySearchOutput = run_sequence_search(FamilySearchConfig(
                        reference=ref_path, targets=[target], out_dir=ref_out, params=p,
                        reference_proteome=rp_db.get("path"),
                        reverse_params=ReverseSearchParams.from_mapping(raw_params),
                        reverse_db_prefix=rp_db.get("db_prefix"),
                        reverse_db_metadata={
                            "database_type": "full_reference_proteome",
                            "source_sha256": rp_db.get("sha256", ""),
                            "protein_count": rp_db.get("protein_count", 0),
                            "db_prefix": str(rp_db.get("db_prefix") or ""),
                        }))
                    _write_b1_db_manifest(ref_out, proteins, expected.get("diamond_version", ""))
                    members = res.members.copy()
                    _annotate_family(members, gid, genome, label, ref_out)
                    results.append({"family": label, "ref": str(ref_path),
                                    "n_members": int(len(members)),
                                    "files": {k: str(v) for k, v in res.files.items()},
                                    "report": res.report})
                    results[-1]["_members"] = members
            else:
                _progress(progress_callback, gid, "stage4", "B2 HMMER 搜索")
                pfam_out = gdir / "references" / "pfam"
                pfam_out.mkdir(parents=True, exist_ok=True)
                res2: PfamSearchOutput = run_pfam_search(PfamSearchConfig(
                    models=[p for _l, p in refs], targets=[target],
                    out_dir=pfam_out, params=deepcopy(params)))
                members = res2.members.copy()
                domains = res2.domains.copy()
                _annotate_family(members, gid, genome, "", pfam_out)
                if not domains.empty:
                    domains["Genome_ID"] = gid
                results.append({"family": "pfam", "n_members": int(len(members)),
                                "n_domains": int(len(domains)),
                                "files": {k: str(v) for k, v in res2.files.items()},
                                "report": res2.report,
                                "_members": members, "_domains": domains})
                per_domain[gid] = domains
        except (PanVariomeError, OSError, ValueError) as exc:
            failed = f"{type(exc).__name__}: {exc}"
        except Exception as exc:  # noqa: BLE001 - 单基因组失败隔离
            failed = f"{type(exc).__name__}: {exc}"

        if failed:
            out.errors[gid] = failed
            gr.mark(STATUS_FAILED, error=failed, stage="stage4")
            paths.save_run(project, run.run_id)
            continue

        # ---- Stage 5：落盘（不改算法原始列）-------------------------------
        from ..modes.common import write_mode_df

        if method == "sequence":
            frames = [r["_members"] for r in results if "_members" in r]
            combined = (pd.concat(frames, ignore_index=True) if frames
                        else pd.DataFrame(columns=list(UNIFIED_COLUMNS) + list(B1_META_COLUMNS)))
            annotated_cols = (list(UNIFIED_COLUMNS) + ["Reference_Rank"]
                              + list(RBH_COLUMNS) + list(B1_META_COLUMNS))
            for c in annotated_cols:
                if c not in combined:
                    combined[c] = ""
            combined = combined.loc[:, annotated_cols]
            write_mode_df(combined, results_dir / fr.B1_HITS)
            summary_frames = [pd.DataFrame(r["report"].get("summary", []))
                              for r in results if r.get("report") is not None]
            summary = (pd.concat(summary_frames, ignore_index=True) if summary_frames
                       else pd.DataFrame(columns=["Species", "Family", "N_Members"]))
            write_mode_df(summary, results_dir / "family_summary.tsv")
            write_mode_df(combined, results_dir / "annotated_results.tsv")
            per_genome[gid] = combined
        else:
            members = results[0]["_members"] if results else pd.DataFrame()
            b2_cols = list(UNIFIED_COLUMNS) + [
                "Pfam_ID", "Domain_Start", "Domain_End", "Domain_Evalue",
                "Domain_Coverage", "Evidence_Level", "Significant", "Genome_ID"]
            for c in b2_cols:
                if c not in members:
                    members[c] = ""
            members = members.loc[:, b2_cols]
            dframe = per_domain.get(gid, pd.DataFrame())
            for c in DOMAIN_COLUMNS:
                if c not in dframe:
                    dframe[c] = ""
            dframe = dframe.loc[:, list(DOMAIN_COLUMNS)]
            write_mode_df(members, results_dir / fr.B2_HITS)
            write_mode_df(dframe, results_dir / fr.B2_DOMAINS)
            write_mode_df(members, results_dir / "annotated_results.tsv")
            per_genome[gid] = members

        def _safe(value: Any) -> Any:
            if isinstance(value, pd.DataFrame):
                return {"columns": list(value.columns), "n_rows": int(len(value))}
            if isinstance(value, Path):
                return str(value)
            if isinstance(value, dict):
                return {k: _safe(v) for k, v in value.items()}
            if isinstance(value, (list, tuple)):
                return [_safe(v) for v in value]
            return value

        meta = {"genome_id": gid, "run_id": run.run_id, "method": method,
                "software_version": __version__, "params": pdict,
                "prepared_proteins": str(proteins), "gene_protein_map": str(mapping),
                "results": [_safe({k: v for k, v in r.items() if not k.startswith("_")})
                            for r in results],
                "status": "ok"}
        if method == "sequence":
            rp_db = b1_reference_db or {}
            meta.update({
                "reference_proteome": str(rp_db.get("path") or ""),
                "reference_proteome_sha256": str(rp_db.get("sha256") or ""),
                "reference_proteome_protein_count": int(rp_db.get("protein_count") or 0),
                "search_tool": "diamond blastp",
                "diamond_version": str(rp_db.get("diamond_version") or ""),
                "forward_database_type": "target_genome_proteome",
                "reverse_database_type": "full_reference_proteome",
                "reverse_db_prefix": str(rp_db.get("db_prefix") or ""),
                "algorithm_version": _fcache.B1_ALGORITHM_VERSION,
                "reverse_params": reverse_payload,
                "rbh_classification_rules": {
                    "Strict_RBH": (
                        "reverse best hit exactly equals the forward reference "
                        "(Reverse_Best_Hit == Forward_Reference_ID) and reverse quality "
                        "passed; one reference may match multiple candidates"),
                    "Non_RBH_Family": "quality passed, reverse best in current family but not equal to forward reference",
                    "Non_RBH_NonFamily": "quality passed, best hit outside current family",
                    "Reverse_Unresolved": "reverse search completed but no valid best hit",
                    "Reverse_Low_Quality": "best hit failed reverse quality thresholds; no fallback",
                    "Forward_Only": "reverse search did not complete",
                },
            })
        (results_dir / "run_metadata.json").write_text(
            json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        _fcache.write(results_dir, expected)
        genome_meta[gid] = {"n_proteins": str(
            sum(1 for line in proteins.open(encoding="utf-8") if line.startswith(">")))}
        per_result[gid] = _safe(results)
        out.per_genome[gid] = results
        gr.output_directory = str(results_dir)
        gr.mark(STATUS_SUCCEEDED, stage="stage5")
        _progress(progress_callback, gid, "stage5", "结果已写出")
        paths.save_run(project, run.run_id)

    # ---- Stage 6：项目级汇总 ---------------------------------------------
    summary_dir = paths.project_summary(run.run_id)
    if method == "sequence":
        out.report_paths = fr.write_sequence_report(
            project, run, out_dir=summary_dir, per_genome=per_genome,
            genome_ids=ids, genome_meta=genome_meta,
            reference_manifest=manifest, input_checks=input_checks,
            per_result=per_result)
    else:
        out.report_paths = fr.write_pfam_report(
            project, run, out_dir=summary_dir, members=per_genome,
            domains=per_domain, genome_ids=ids, genome_meta=genome_meta,
            reference_manifest=manifest, input_checks=input_checks,
            per_result=per_result)
    run.sync_status()
    paths.save_project(project)
    paths.save_run(project, run.run_id)
    out.ok = run.status in (STATUS_SUCCEEDED, STATUS_PARTIAL)
    return out


def _annotate_family(df: pd.DataFrame, gid: str, genome: Any,
                     family: str, out_dir: Path) -> None:
    """只加 workflow 自己的元数据列，不覆盖底层任何原始字段。"""
    df["Genome_ID"] = gid
    df["Family"] = family
    df["Assembly"] = genome.assembly
    df["Subgenome"] = genome.subgenome


def _verify_b1_db(ref_out: Path, proteins: Path, diamond_version: str) -> None:
    _cache.verify_or_reset_db(
        ref_out / "db", "fwd", proteins, blast_version=diamond_version,
        database_type="prot", build_parameters={"dbtype": "prot", "title": proteins.stem},
        tool="diamond")


def _write_b1_db_manifest(ref_out: Path, proteins: Path, diamond_version: str) -> None:
    _cache.write_db_manifest(
        ref_out / "db", "fwd", proteins, blast_version=diamond_version,
        database_type="prot", build_parameters={"dbtype": "prot", "title": proteins.stem},
        tool="diamond")


__all__ = ["FamilyProjectOutput", "run_family_project"]

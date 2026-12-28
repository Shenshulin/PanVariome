"""B1 运行结果输出目录（Phase 6.7）。

一次运行产出可直接交付的目录：

```
<output>/<run_id>/
├── candidate_genes/<Family>/<Genome>.candidates.fa
├── screening_process/<Family>/<Genome>.forward.tsv
│                                  /<Genome>.reverse.tsv
│                                  /<Genome>.candidates.tsv
└── candidate_counts.tsv
```

所有内容都从任务目录里已有的真实产物派生，不重算比对、不改任务状态、
不写历史文件；输出目录由项目根的 `b1_output.json` 记录（默认 `B1_results`）。
"""

from __future__ import annotations

import json
import os
import shutil
from pathlib import Path
from typing import Any, Mapping

import pandas as pd

from panvariome.homology.cleaning.id_mapper import write_fasta
from panvariome.pangenome.fasta import read_fasta

from panvariome.core.exceptions import PanVariomeError

from .services_project_b1 import (
    b1_candidate_strategy_from_payload,
    candidate_statuses_for_strategy,
    load_b1_batch,
    validate_protein_length_filter,
)
from .services_cache import cached, file_signature

DEFAULT_OUTPUT_DIRNAME = "B1_results"
SETTINGS_FILE = "b1_output.json"
OUTPUT_MARKER_FILE = "b1_output_dir.txt"
REVERSE_HEADER: tuple[str, ...] = (
    "qseqid", "sseqid", "pident", "length", "qlen", "slen",
    "qcovs", "evalue", "bitscore",
)
COUNT_COLUMNS: tuple[str, ...] = (
    "Family", "Genome",
    "Forward_Entries", "Forward_Unique_Genes",
    "Reverse_Entries", "Reverse_Unique_Targets",
    "Final_Candidate_Entries", "Final_Candidate_Genes",
)
_OK_STATUS = {"success", "cached"}
_MISSING = "-"


# -- 输出目录设置 ---------------------------------------------------------

def _settings_path(root: str | Path) -> Path:
    return Path(root) / SETTINGS_FILE


def load_b1_output_dir(root: str | Path) -> str:
    path = _settings_path(root)
    if not path.is_file():
        return ""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    if not isinstance(data, dict):
        return ""
    return str(data.get("output_dir") or "").strip()


def save_b1_output_dir(root: str | Path, output_dir: str | Path | None) -> str:
    text = str(output_dir or "").strip()
    path = _settings_path(root)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps({"output_dir": text}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return text


def _load_settings(root: str | Path) -> dict[str, Any]:
    path = _settings_path(root)
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def save_b1_last_run(root: str | Path, run_id: str,
                     output_dir: str | Path | None) -> dict[str, Any]:
    """把最近一次运行的 run_id 与输出目录写进 b1_output.json（供 Unified 定位）。"""
    data = _load_settings(root)
    data["last_run_id"] = str(run_id or "")
    data["last_output_dir"] = str(output_dir or "")
    path = _settings_path(root)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    return data


def load_b1_last_run(root: str | Path) -> dict[str, str]:
    data = _load_settings(root)
    return {
        "run_id": str(data.get("last_run_id") or ""),
        "output_dir": str(data.get("last_output_dir") or ""),
    }


def resolve_b1_output_root(root: str | Path, configured: str | Path | None = None) -> Path:
    base = str(configured or load_b1_output_dir(root)).strip()
    if base:
        return Path(base).expanduser().resolve()
    return (Path(root).expanduser().resolve() / DEFAULT_OUTPUT_DIRNAME)


def b1_run_output_dir(root: str | Path, run_id: str,
                      configured: str | Path | None = None) -> Path:
    return resolve_b1_output_root(root, configured) / str(run_id)


# -- 读取任务产物 ---------------------------------------------------------

def _read_tsv_uncached(path: Path) -> pd.DataFrame | None:
    if not path.is_file():
        return None
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                           encoding="utf-8-sig")
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return None


def _read_tsv(path: Path) -> pd.DataFrame | None:
    return cached(
        "b1.output_tsv", str(path), file_signature(path),
        lambda: _read_tsv_uncached(path), max_entries=128,
    )


def _read_fasta_cached(path: Path):
    return cached(
        "b1.output_fasta", str(path), file_signature(path),
        lambda: read_fasta(path), max_entries=128,
    )


def _refs_dir(task: Mapping[str, Any]) -> Path:
    result_dir = Path(str(task.get("result_dir") or ""))
    refs = result_dir.parent / "references"
    family = str(task.get("family_name") or task.get("family_id") or "")
    candidate = refs / family
    if candidate.is_dir():
        return candidate
    if refs.is_dir():
        subdirs = [p for p in refs.iterdir() if p.is_dir()]
        if subdirs:
            return subdirs[0]
    return candidate


def _write_candidates_fasta(members: pd.DataFrame, fasta_path: Path,
                            dest: Path) -> int:
    """只写最终候选基因的蛋白序列；返回写入条数（0 时不建空文件）。"""
    if members.empty or "Protein_ID" not in members:
        return 0
    sequences: dict[str, str] = {}
    if fasta_path.is_file():
        for ident, seq in read_fasta(fasta_path).items():
            key = str(ident).strip()
            if key and key not in sequences:
                sequences[key] = str(seq).strip()
    seen: set[str] = set()
    written = 0
    lines: list[str] = []
    for pid in members["Protein_ID"].astype(str):
        key = pid.strip()
        if not key or key in seen:
            continue
        seen.add(key)
        seq = sequences.get(key)
        if not seq:
            continue
        lines.append(f">{key}\n{seq}\n")
        written += 1
    if not lines:
        return 0
    dest.write_text("".join(lines), encoding="utf-8")
    return written


def _write_reverse_table(source: Path, dest: Path) -> int:
    """原始反向命中无表头，导出时补统一表头；返回数据行数。"""
    if not source.is_file():
        return -1
    try:
        lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return -1
    rows = [line for line in lines if line.strip()]
    dest.write_text("\t".join(REVERSE_HEADER) + "\n"
                    + ("\n".join(rows) + "\n" if rows else ""),
                    encoding="utf-8")
    return len(rows)


# -- 主流程 ---------------------------------------------------------------

def export_b1_run_outputs(
    root: str | Path,
    run_id: str,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """把一次运行的任务产物整理成可交付目录（先写 staging 再整体改名）。"""
    payload = load_b1_batch(root, run_id)
    candidate_strategy = b1_candidate_strategy_from_payload(payload)
    candidate_statuses = candidate_statuses_for_strategy(candidate_strategy)
    tasks = list(payload.get("tasks") or ())
    target = b1_run_output_dir(root, run_id, out_dir)
    staging = target.with_name(target.name + ".staging")
    if target.exists():
        shutil.rmtree(target)
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True, exist_ok=True)

    warnings: list[str] = []
    file_paths: dict[str, str] = {}
    counts: list[dict[str, Any]] = []
    skipped = 0

    for task in tasks:
        family = str(task.get("family_name") or task.get("family_id") or "Family")
        genome = str(task.get("genome_id") or "Genome")
        status = str(task.get("status") or "pending")
        result_dir = Path(str(task.get("result_dir") or ""))
        row = {"Family": family, "Genome": genome,
               "Forward_Entries": _MISSING, "Forward_Unique_Genes": _MISSING,
               "Reverse_Entries": _MISSING, "Reverse_Unique_Targets": _MISSING,
               "Final_Candidate_Entries": _MISSING,
               "Final_Candidate_Genes": _MISSING}
        usable = status in _OK_STATUS and result_dir.is_dir()
        if not usable:
            skipped += 1
            counts.append(row)
            continue

        refs = _refs_dir(task)
        family_dir = staging / "screening_process" / family
        genes_dir = staging / "candidate_genes" / family
        family_dir.mkdir(parents=True, exist_ok=True)
        genes_dir.mkdir(parents=True, exist_ok=True)

        # 1) 第一次比对
        forward = _read_tsv(result_dir / "sequence_hits.tsv")
        if forward is None:
            warnings.append(f"{family} × {genome}: 缺少 sequence_hits.tsv")
        else:
            dest = family_dir / f"{genome}.forward.tsv"
            forward.to_csv(dest, sep="\t", index=False, encoding="utf-8",
                           lineterminator="\n")
            file_paths[f"{family}/{genome}/forward"] = str(dest)
            row["Forward_Entries"] = int(len(forward))
            if "Gene_ID" in forward:
                row["Forward_Unique_Genes"] = int(forward["Gene_ID"].nunique())

        # 2) 反向比对（原始 DIAMOND 输出，补表头）
        reverse_src = refs / "work" / "blast" / f"{genome}.reverse.tsv"
        dest = family_dir / f"{genome}.reverse.tsv"
        reverse_rows = _write_reverse_table(reverse_src, dest)
        if reverse_rows < 0:
            warnings.append(f"{family} × {genome}: 缺少反向比对表 {reverse_src.name}")
        else:
            file_paths[f"{family}/{genome}/reverse"] = str(dest)
            row["Reverse_Entries"] = reverse_rows
            try:
                qseqids = [line.split("\t", 1)[0] for line in
                           reverse_src.read_text(encoding="utf-8",
                                                 errors="replace").splitlines()
                           if line.strip()]
                row["Reverse_Unique_Targets"] = len({q for q in qseqids if q})
            except OSError:
                pass

        # 3) 最终候选表 + 候选 FASTA
        members = _read_tsv(refs / "family_members.tsv")
        if members is None:
            warnings.append(f"{family} × {genome}: 缺少 family_members.tsv")
            counts.append(row)
            continue
        if "RBH_Status" in members:
            members = members[members["RBH_Status"].astype(str)
                              .isin(candidate_statuses)]
        members = members.reset_index(drop=True)
        dest_table = family_dir / f"{genome}.candidates.tsv"
        members.to_csv(dest_table, sep="\t", index=False, encoding="utf-8",
                       lineterminator="\n")
        fasta_count = _write_candidates_fasta(
            members, refs / "family_members.fasta",
            genes_dir / f"{family}_{genome}.fa")
        row["Final_Candidate_Entries"] = int(len(members))
        if "Gene_ID" in members and not members.empty:
            row["Final_Candidate_Genes"] = int(members["Gene_ID"].nunique())
        else:
            row["Final_Candidate_Genes"] = 0
        file_paths[f"{family}/{genome}/candidates"] = str(dest_table)
        if fasta_count:
            file_paths[f"{family}/{genome}/fasta"] = str(
                genes_dir / f"{family}_{genome}.fa")
        else:
            warnings.append(f"{family} × {genome}: 无候选基因，未生成 FASTA")

        counts.append(row)

    counts_frame = pd.DataFrame(counts, columns=COUNT_COLUMNS)
    if not counts_frame.empty:
        counts_frame = counts_frame.sort_values(
            ["Family", "Genome"], key=lambda s: s.str.casefold()
        ).reset_index(drop=True)
    counts_path = staging / "candidate_counts.tsv"
    counts_frame.to_csv(counts_path, sep="\t", index=False, encoding="utf-8",
                        lineterminator="\n")

    # staging → 正式目录（同盘原子改名）
    os.replace(staging, target)
    save_b1_output_dir(root, str(target.parent))
    save_b1_last_run(root, run_id, str(target))
    marker = _output_marker_path(root, run_id)
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text(str(target), encoding="utf-8")
    prefix = target
    return {
        "ok": True,
        "run_id": run_id,
        "output_dir": str(target),
        "candidate_strategy": candidate_strategy,
        "counts_path": str(prefix / "candidate_counts.tsv"),
        "files": {key: str(prefix / Path(value).relative_to(staging))
                  for key, value in file_paths.items()},
        "counts": counts_frame.to_dict("records"),
        "warnings": warnings,
        "skipped_tasks": skipped,
    }



# -- 家族级 QC ------------------------------------------------------------

def _candidate_fasta_path(out_run: Path, family: str, genome: str) -> Path:
    """新命名优先；旧输出 `<Genome>.candidates.fa` 兼容。"""
    folder = out_run / "candidate_genes" / family
    new = folder / f"{family}_{genome}.fa"
    if new.is_file():
        return new
    legacy = folder / f"{genome}.candidates.fa"
    return legacy if legacy.is_file() else new


def _family_genomes(out_run: Path, family: str) -> list[str]:
    folder = out_run / "candidate_genes" / family
    if not folder.is_dir():
        return []
    genomes: list[str] = []
    for path in sorted(folder.glob("*.fa")):
        stem = path.stem
        name = stem[len(family) + 1:] if stem.startswith(f"{family}_") else stem
        if name.endswith(".candidates"):
            name = name[: -len(".candidates")]
        if name and name not in genomes:
            genomes.append(name)
    return genomes


def _run_output_path(root: str | Path, run_id: str) -> Path:
    """优先配置目录；导出时用自定义目录的情况下回退 last_output_dir。"""
    path = b1_run_output_dir(root, run_id)
    if path.is_dir():
        return path
    last = load_b1_last_run(root).get("output_dir")
    if last and Path(last).is_dir() and Path(last).name == str(run_id):
        return Path(last)
    from .services_project_b1 import ProjectPaths

    run_root = ProjectPaths(root).run_root(str(run_id))
    if ((run_root / "filtered_candidates").is_dir()
            or (run_root / "candidate_genes").is_dir()):
        return run_root
    return path


def resolve_run_output_dir(root: str | Path, run_id: str) -> Path:
    """公开包装：解析某次 B1 运行的输出目录（含 last_output_dir 回退）。"""
    return _run_output_path(root, run_id)


def list_b1_run_families(root: str | Path, run_id: str) -> list[str]:
    out_run = _run_output_path(root, run_id)
    folder = out_run / "candidate_genes"
    families = [p.name for p in sorted(folder.iterdir()) if p.is_dir()] \
        if folder.is_dir() else []
    if not families:
        alt = out_run / "filtered_candidates"
        if alt.is_dir():
            families = [p.name for p in sorted(alt.iterdir()) if p.is_dir()]
    if families:
        return families
    try:
        payload = load_b1_batch(root, run_id)
    except Exception:  # noqa: BLE001
        return []
    labels: list[str] = []
    for fam in (payload.get("params_snapshot") or {}).get("families") or ():
        name = str(fam.get("family_name") or fam.get("family_id") or "")
        if name and name not in labels:
            labels.append(name)
    return labels


def _family_sequences_from_tasks(root: str | Path, run_id: str, family: str
                                 ) -> dict[str, list[tuple[str, str]]]:
    """没有导出目录时，直接从 B1 任务结果读 family_members（候选状态）。"""
    payload = load_b1_batch(root, run_id)
    candidate_statuses = candidate_statuses_for_strategy(
        b1_candidate_strategy_from_payload(payload))
    out: dict[str, list[tuple[str, str]]] = {}
    for task in payload.get("tasks") or ():
        if str(task.get("status") or "") not in _OK_STATUS:
            continue
        if str(task.get("family_name") or task.get("family_id") or "") != family:
            continue
        gid = str(task.get("genome_id") or "")
        result_dir = Path(str(task.get("result_dir") or ""))
        refs = result_dir.parent / "references" / family
        members = _read_tsv(refs / "family_members.tsv")
        fasta_path = refs / "family_members.fasta"
        if members is None or not fasta_path.is_file():
            continue
        if "RBH_Status" in members:
            members = members[members["RBH_Status"].astype(str)
                              .isin(candidate_statuses)]
        sequences = {}
        for ident, seq in _read_fasta_cached(fasta_path).items():
            sequences[str(ident).strip()] = str(seq).strip()
        pairs: list[tuple[str, str]] = []
        seen: set[str] = set()
        for pid in members.get("Protein_ID", []):
            key = str(pid).strip()
            if not key or key in seen or key not in sequences:
                continue
            seen.add(key)
            pairs.append((key, sequences[key]))
        out[gid] = pairs
    return out


def _family_sequences(root: str | Path, run_id: str, family: str
                      ) -> dict[str, list[tuple[str, str]]]:
    out_run = _run_output_path(root, run_id)
    result: dict[str, list[tuple[str, str]]] = {}
    for genome in _family_genomes(out_run, family):
        path = _candidate_fasta_path(out_run, family, genome)
        pairs: list[tuple[str, str]] = []
        if path.is_file():
            seen: set[str] = set()
            for ident, seq in _read_fasta_cached(path).items():
                key = str(ident).strip()
                if not key or key in seen:
                    continue
                seen.add(key)
                pairs.append((key, str(seq).strip()))
        result[genome] = pairs
    if not result or not any(result.values()):
        task_seqs = _family_sequences_from_tasks(root, run_id, family)
        if task_seqs:
            return task_seqs
    return result


def b1_family_candidate_sequences(
    root: str | Path, run_id: str, family: str,
) -> dict[str, dict[str, str]]:
    """按 Genome 返回 B1 某 Family 的候选序列 `{Genome: {Protein_ID: seq}}`。"""
    return {
        str(genome): {str(pid): str(seq) for pid, seq in pairs}
        for genome, pairs in _family_sequences(root, run_id, str(family)).items()
        if pairs
    }


def b1_run_candidate_sequences(root: str | Path, run_id: str) -> dict[str, Any]:
    """聚合整个 B1 Run 的候选序列、长度与来源 Family（按 Genome 内 Protein_ID 去重）。"""
    families = list_b1_run_families(root, run_id)
    sequences: dict[str, dict[str, str]] = {}
    sources: dict[str, dict[str, list[str]]] = {}
    for family in families:
        fam_seqs = b1_family_candidate_sequences(root, run_id, family)
        for genome, seq_map in fam_seqs.items():
            target = sequences.setdefault(genome, {})
            src_map = sources.setdefault(genome, {})
            for pid, seq in seq_map.items():
                target.setdefault(pid, seq)
                src = src_map.setdefault(pid, [])
                if family not in src:
                    src.append(family)
    lengths = {
        genome: {pid: len("".join(str(seq).split())) for pid, seq in seq_map.items()}
        for genome, seq_map in sequences.items()
    }
    return {
        "sequences": sequences,
        "lengths": lengths,
        "sources": sources,
        "families": families,
    }


def b1_run_genomes(root: str | Path, run_id: str) -> list[str]:
    """B1 结果覆盖的 Genome 集合（候选 FASTA 文件名；无导出时回退任务结果）。"""
    families = list_b1_run_families(root, run_id)
    genomes: set[str] = set()
    try:
        out_run = _run_output_path(root, run_id)
    except Exception:  # noqa: BLE001
        out_run = None
    if out_run is not None:
        for family in families:
            try:
                genomes.update(_family_genomes(out_run, family))
            except Exception:  # noqa: BLE001
                continue
    if not genomes:
        for family in families:
            try:
                genomes.update(_family_sequences_from_tasks(root, run_id, family).keys())
            except Exception:  # noqa: BLE001
                continue
    return sorted(str(g) for g in genomes if str(g))


def family_candidate_lengths(root: str | Path, run_id: str, family: str
                             ) -> dict[str, dict[str, int]]:
    """{Genome: {Protein_ID: length}}，只读候选 FASTA。"""
    return {genome: {ident: len(seq) for ident, seq in pairs}
            for genome, pairs in _family_sequences(root, run_id, family).items()}


def _first_positive_int(row: Mapping[str, Any], *keys: str) -> int | None:
    """从一行中取第一个可解析为正整数的字段值。"""
    for key in keys:
        if key not in row:
            continue
        try:
            value = int(str(row[key]).strip())
        except (TypeError, ValueError):
            continue
        if value > 0:
            return value
    return None


def _read_json_object(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def b1_run_reference_counts(root: str | Path, run_id: str) -> dict[str, int]:
    """按 Family 返回 B1 Reference 序列数（参考家族 FASTA 的序列条数）。

    用于 Family QC 多基因模式热图的参考计数列。按以下优先级取值，
    读取失败或缺失时静默跳过，不抛异常：

    1. 任务输出 `references/<family>/family_report.json` 的
       `inputs.reference.n_sequences` / `totals.n_reference`；
    2. 任务输出 `results/family_summary.tsv` 的
       `Reference_Protein_Count` / `N_Reference_Total`；
    3. 任务输出 `reference_manifest.json` 的 `references[].n_records`；
    4. 批次记录 `params_snapshot.families[].n_records`；
    5. 当前项目 B1 配置 `b1_config(root)["families"][].n_records`。
    """
    counts: dict[str, int] = {}
    payload: dict[str, Any] = {}
    try:
        payload = load_b1_batch(root, run_id)
    except Exception:  # noqa: BLE001
        payload = {}

    for task in payload.get("tasks") or ():
        if not isinstance(task, Mapping):
            continue
        family = str(task.get("family_name") or task.get("family_id") or "")
        if not family or family in counts:
            continue
        result_dir = Path(str(task.get("result_dir") or ""))
        task_root = result_dir.parent if str(result_dir) else Path()

        report = _read_json_object(_refs_dir(task) / "family_report.json")
        inputs = report.get("inputs") if isinstance(report.get("inputs"), dict) else {}
        ref_inputs = inputs.get("reference") if isinstance(inputs.get("reference"), dict) else {}
        totals = report.get("totals") if isinstance(report.get("totals"), dict) else {}
        value = _first_positive_int(ref_inputs, "n_sequences", "n_records", "protein_count")
        if value is None:
            value = _first_positive_int(totals, "n_reference", "n_reference_sequences")
        if value is None:
            for summary_path in (result_dir / "results" / "family_summary.tsv",
                                 result_dir / "family_summary.tsv"):
                frame = _read_tsv(summary_path)
                if frame is not None and not frame.empty:
                    value = _first_positive_int(
                        frame.iloc[0].to_dict(),
                        "Reference_Protein_Count", "N_Reference_Total")
                    if value is not None:
                        break
        if value is None and str(task_root):
            manifest = _read_json_object(task_root / "reference_manifest.json")
            refs = manifest.get("references") if isinstance(manifest.get("references"), list) else []
            matched = None
            for ref in refs:
                if not isinstance(ref, Mapping):
                    continue
                label = str(ref.get("label") or "")
                if label and (label == family or family in label or label in family):
                    matched = _first_positive_int(ref, "n_records")
                    if matched is not None:
                        break
            if matched is None and len(refs) == 1 and isinstance(refs[0], Mapping):
                matched = _first_positive_int(refs[0], "n_records")
            value = matched
        if value is not None:
            counts[family] = value

    # 回退：批次记录 params_snapshot.families[].n_records
    missing = [f for f in list_b1_run_families(root, run_id) if f not in counts]
    if missing:
        snap = payload.get("params_snapshot") if isinstance(payload.get("params_snapshot"), dict) else {}
        snap_families = snap.get("families") if isinstance(snap.get("families"), list) else []
        for fam in missing:
            for item in snap_families:
                if not isinstance(item, Mapping):
                    continue
                name = str(item.get("family_name") or item.get("family_id") or "")
                if name == fam:
                    value = _first_positive_int(item, "n_records")
                    if value is not None:
                        counts[fam] = value
                    break

    # 回退：当前项目 B1 配置
    missing = [f for f in list_b1_run_families(root, run_id) if f not in counts]
    if missing:
        try:
            from .services_project_b1 import b1_config
            config = b1_config(root)
            cfg_families = config.get("families") if isinstance(config.get("families"), list) else []
            for fam in missing:
                for item in cfg_families:
                    if not isinstance(item, Mapping):
                        continue
                    name = str(item.get("family_name") or item.get("family_id") or "")
                    if name == fam:
                        value = _first_positive_int(item, "n_records")
                        if value is not None:
                            counts[fam] = value
                        break
        except Exception:  # noqa: BLE001
            pass
    return counts


def filter_b1_family_candidates(
    root: str | Path, run_id: str, family: str,
    min_length: int, max_length: int,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """按闭区间 [min_length, max_length] 过滤某家族候选序列，生成过滤目录。"""
    error = validate_protein_length_filter(min_length, max_length)
    if error:
        raise PanVariomeError(error)
    sequences = _family_sequences(root, run_id, family)
    if not sequences:
        raise PanVariomeError(f"找不到家族候选 FASTA：{family}")
    out_run = _run_output_path(root, run_id)
    if out_dir is not None:
        target = Path(out_dir)
    elif ((out_run / "candidate_genes").is_dir()
          or (out_run / "filtered_candidates").is_dir()):
        target = out_run / "filtered_candidates" / family
    else:
        from .services_project_b1 import ProjectPaths

        target = (ProjectPaths(root).run_root(str(run_id))
                  / "filtered_candidates" / family)
    target.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    files: dict[str, str] = {}
    total_retained = total_removed = 0
    for genome, pairs in sequences.items():
        retained = [(ident, seq) for ident, seq in pairs
                    if min_length <= len(seq) <= max_length]
        removed = len(pairs) - len(retained)
        total_retained += len(retained)
        total_removed += removed
        dest = target / f"{family}_{genome}.fa"
        write_fasta([(ident, "", seq) for ident, seq in retained], dest, width=60)
        files[genome] = str(dest)
        rows.append({
            "Genome": genome,
            "Original_Count": len(pairs),
            "Retained_Count": len(retained),
            "Removed_Count": removed,
            "Retained_Percentage": round(100.0 * len(retained) / len(pairs), 2)
            if pairs else "",
            "Min_Length": min_length,
            "Max_Length": max_length,
        })
    summary_path = target / "filter_summary.tsv"
    pd.DataFrame(rows).to_csv(summary_path, sep="\t", index=False,
                              encoding="utf-8", lineterminator="\n")
    return {
        "ok": True,
        "family": family,
        "min_length": min_length,
        "max_length": max_length,
        "out_dir": str(target),
        "files": files,
        "summary_path": str(summary_path),
        "retained": total_retained,
        "removed": total_removed,
    }




def _output_marker_path(root: str | Path, run_id: str) -> Path:
    from .services_project_b1 import ProjectPaths

    return ProjectPaths(root).run_root(run_id) / "reports" / OUTPUT_MARKER_FILE


def load_output_marker(root: str | Path, run_id: str) -> str:
    path = _output_marker_path(root, run_id)
    try:
        return path.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


def list_b1_output_runs(root: str | Path) -> list[dict[str, Any]]:
    """列出所有存在输出目录的 B1 任务式运行（最新在前）。"""
    from .services_project_b1_history import KIND_LEGACY, list_b1_runs

    configured = load_b1_output_dir(root)
    last = load_b1_last_run(root)
    rows: list[dict[str, Any]] = []
    for entry in list_b1_runs(root):
        if str(entry.get("kind") or "") == KIND_LEGACY:
            continue
        run_id = str(entry.get("run_id") or "")
        if not run_id:
            continue
        candidates: list[Path] = []
        marker = load_output_marker(root, run_id)
        if marker:
            candidates.append(Path(marker))
        if configured:
            candidates.append(Path(configured) / run_id)
        candidates.append(Path(root) / DEFAULT_OUTPUT_DIRNAME / run_id)
        if last.get("output_dir") and Path(last["output_dir"]).name == run_id:
            candidates.append(Path(last["output_dir"]))
        found = ""
        for path in candidates:
            try:
                exists = (path / "candidate_genes").is_dir()
            except OSError:
                exists = False
            if exists:
                found = str(path)
                break
        if not found:
            from .services_project_b1 import ProjectPaths

            run_root = ProjectPaths(root).run_root(run_id)
            if ((run_root / "filtered_candidates").is_dir()
                    or (run_root / "candidate_genes").is_dir()):
                found = str(run_root)
        rows.append({
            "run_id": run_id,
            "output_dir": found,
            "has_output": bool(found),
            "created_at": str(entry.get("created_at") or ""),
            "families": list(entry.get("family_labels") or ()),
            "status": str(entry.get("status") or ""),
        })
    return rows



__all__ = [
    "DEFAULT_OUTPUT_DIRNAME", "SETTINGS_FILE", "REVERSE_HEADER", "COUNT_COLUMNS",
    "load_b1_output_dir", "save_b1_output_dir", "resolve_b1_output_root",
    "b1_run_output_dir", "resolve_run_output_dir", "export_b1_run_outputs",
    "save_b1_last_run", "load_b1_last_run", "list_b1_run_families",
    "family_candidate_lengths", "filter_b1_family_candidates",
    "b1_family_candidate_sequences", "b1_run_candidate_sequences",
    "b1_run_genomes", "b1_run_reference_counts",
    "OUTPUT_MARKER_FILE", "load_output_marker", "list_b1_output_runs",
]

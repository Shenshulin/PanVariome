"""Gene Family Mode：家族参考 × 多目标基因组的编排视图（Phase 3）。

两种 Method（**互不合并**）：

* `sequence`：每个参考 FASTA = 一个家族，调用既有 `run_sequence_search`
  （正向 + Reference Proteome 全蛋白组反向 + Strict RBH 分类）；
* `pfam`：每个 HMM 模型 = 一个家族，调用既有 `run_pfam_search`（B2）。

为了把每条成员可靠归因到具体基因组，编排层按「家族 × 目标基因组」逐次调用既有
实现（B1/B2 内部本来也逐目标检索），而不是把多目标塞进同一次调用后按 Species
反推 —— 后者在物种重名时会归因错误。

B1 的 `Homology_Class` 由 `RBH_Status` 决定（Strict_RBH 为 strict_rbh，其余为
candidate）；本模块不把它们升级为 ortholog / homeolog，也不做 top-hit 截断。
亚基因组分布只统计显式提供的 `Subgenome` 字段。
"""

from __future__ import annotations

import json
import time
from collections import defaultdict
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import pandas as pd

from ... import __version__
from ...core.exceptions import PanVariomeError
from ...integrations import blast
from ..family.domain_filter import PfamParams
from ..family.pfam_search import PfamSearchConfig, run_pfam_search
from ..family.sequence_search import (
    FamilySearchConfig, FamilySearchParams, TargetProteome, run_sequence_search,
)
from ..fasta import safe_tag
from .common import (
    META_COLUMNS,
    TargetGenome,
    annotate_mapping,
    validate_targets,
    write_mode_df,
)

METHODS = ("sequence", "pfam")
SOURCE_MODES = {"sequence": "family-sequence", "pfam": "family-pfam"}

#: 输出文件名
OUT_FILES: dict[str, str] = {
    "members": "family_mode_members.tsv",
    "distribution": "family_mode_distribution.tsv",
    "matrix_long": "family_mode_matrix_long.tsv",
    "matrix_wide": "family_mode_matrix_wide.tsv",
    "summary": "family_mode_summary.tsv",
    "report": "family_mode_report.json",
}

DISTRIBUTION_COLUMNS: tuple[str, ...] = (
    "Family", "Genome_ID", "Species", "Assembly", "Subgenome",
    "Source_Mode", "n_members", "n_proteins",
)
MATRIX_LONG_COLUMNS: tuple[str, ...] = (
    "Family", "Genome_ID", "Source_Mode", "N_Members",
)
SUMMARY_COLUMNS: tuple[str, ...] = (
    "Family", "Genome_ID", "Species", "Subgenome",
    "Source_Mode", "n_members", "ok", "error",
)


def empty_members() -> pd.DataFrame:
    return pd.DataFrame(columns=["Family", "Source_Mode", *META_COLUMNS])


@dataclass(slots=True)
class FamilyModeConfig:
    """Gene Family 主入口的全部输入。"""

    #: `sequence`（参考 FASTA）或 `pfam`（HMM 模型）
    method: str
    references: Sequence[Path]
    targets: Sequence[TargetGenome]
    out_dir: Path
    #: sequence 模式必填：Reference Proteome 全蛋白组，作为反向 BLAST 唯一数据库
    reference_proteome: Path | None = None
    #: 家族名（sequence 模式：与 references 一一对应；缺省取文件名）
    family_names: Sequence[str] = field(default_factory=tuple)
    #: 对应方法的参数；缺省用既有实现的默认值
    params: FamilySearchParams | PfamParams | None = None
    extra_tools: Sequence[Path | str] | None = None

    def __post_init__(self) -> None:
        self.method = str(self.method).strip().lower()
        if self.method not in METHODS:
            raise ValueError(f"不支持的 Method：{self.method}（可用：{', '.join(METHODS)}）")
        self.references = [Path(x) for x in self.references]
        self.out_dir = Path(self.out_dir)
        self.targets = list(self.targets)
        if self.reference_proteome is not None:
            self.reference_proteome = Path(self.reference_proteome)
        if not self.references:
            raise ValueError("至少需要一个参考 FASTA 或 HMM 模型")
        if self.method == "sequence" and self.reference_proteome is None:
            raise ValueError("sequence 模式必须提供 reference_proteome（全蛋白组）")
        if self.method == "sequence" and not isinstance(self.params, (FamilySearchParams, type(None))):
            raise ValueError("sequence 模式的参数必须是 FamilySearchParams")
        if self.method == "pfam" and not isinstance(self.params, (PfamParams, type(None))):
            raise ValueError("pfam 模式的参数必须是 PfamParams")


@dataclass(slots=True)
class FamilyModeOutput:
    ok: bool = False
    error: str = ""
    out_dir: Path | None = None
    members: pd.DataFrame = field(default_factory=empty_members)
    distribution: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_long: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_wide: pd.DataFrame = field(default_factory=pd.DataFrame)
    summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    per_run: dict[str, dict[str, object]] = field(default_factory=dict)
    files: dict[str, Path] = field(default_factory=dict)
    report: dict[str, object] = field(default_factory=dict)


def _order_columns(df: pd.DataFrame) -> list[str]:
    """Family / Source_Mode 在前，原始结果列居中，元数据列在尾。"""
    front = [c for c in ("Family", "Source_Mode") if c in df.columns]
    tail = [c for c in META_COLUMNS if c in df.columns]
    middle = [c for c in df.columns if c not in front and c not in tail]
    return front + middle + tail


def _targets_for_core(targets: Sequence[TargetGenome]) -> list[TargetProteome]:
    # Species 列用显式 species，缺失时用 Genome_ID 作为标签（不从路径推断）
    return [TargetProteome(species=t.species or t.genome_id,
                           path=t.proteins, mapping=t.mapping) for t in targets]


def run_family_mode(cfg: FamilyModeConfig) -> FamilyModeOutput:
    """按家族 × 目标基因组批量运行 B1/B2，汇总成员、分布与矩阵。"""
    started = time.perf_counter()
    out = FamilyModeOutput(out_dir=cfg.out_dir)
    cfg.out_dir.mkdir(parents=True, exist_ok=True)
    source_mode = SOURCE_MODES[cfg.method]

    # 所有参考都要先确认存在，避免跑到一半才发现缺文件
    for ref in cfg.references:
        validate_targets(cfg.targets, reference=ref)

    reverse_db_prefix: Path | None = None
    if cfg.method == "sequence":
        assert cfg.reference_proteome is not None
        reverse_db_prefix = cfg.out_dir / "reference_proteome" / "db" / "full_reference_proteome"
        blast.make_db(cfg.reference_proteome, reverse_db_prefix,
                      title="full_reference_proteome", reuse=True)

    frames: list[pd.DataFrame] = []
    summary_rows: list[dict[str, object]] = []
    errors: list[str] = []
    ref_index: dict[str, Path] = {}

    def record(key: str, fam: str, t: TargetGenome, *, ok: bool, error: str,
               n: int, extra: dict[str, object] | None = None) -> None:
        out.per_run[key] = {
            "family": fam, "genome_id": t.genome_id, "ok": ok,
            "error": error, "n_members": n, **(extra or {}),
        }
        if not ok:
            errors.append(f"{fam}/{t.genome_id}: {error}")
        summary_rows.append({
            "Family": fam, "Genome_ID": t.genome_id, "Species": t.species,
            "Subgenome": t.subgenome, "Source_Mode": source_mode,
            "n_members": n, "ok": ok, "error": error,
        })

    if cfg.method == "sequence":
        for i, ref in enumerate(cfg.references):
            fam = (cfg.family_names[i] if i < len(cfg.family_names)
                   and cfg.family_names[i].strip() else safe_tag(ref.stem))
            ref_index[fam] = ref
            base_params = cfg.params if cfg.params is not None else FamilySearchParams()
            for t in cfg.targets:
                key = f"{safe_tag(fam)}__{safe_tag(t.genome_id)}"
                params = deepcopy(base_params)
                params.family_name = fam
                try:
                    res = run_sequence_search(FamilySearchConfig(
                        reference=ref, targets=_targets_for_core([t]),
                        out_dir=cfg.out_dir / key, params=params,
                        extra_tools=cfg.extra_tools,
                        reference_proteome=cfg.reference_proteome,
                        reverse_db_prefix=reverse_db_prefix,
                    ))
                except PanVariomeError as exc:
                    record(key, fam, t, ok=False, error=str(exc), n=0)
                    continue
                m = res.members.copy()
                if len(m):
                    m["Family"] = fam
                    m["Source_Mode"] = source_mode
                    m["Genome_ID"] = t.genome_id
                    m["Species"] = t.species or t.genome_id
                    m["Assembly"] = t.assembly
                    m["Subgenome"] = t.subgenome
                    frames.append(m)
                record(key, fam, t, ok=bool(res.ok), error=str(""),
                       n=int(len(m)),
                       extra={"files": {k: str(v) for k, v in res.files.items()}})
    else:
        # pfam：一次调用跑全部模型 × 一个目标，成员按 Pfam_ID 分家族
        base_params = cfg.params if cfg.params is not None else PfamParams()
        for t in cfg.targets:
            key = safe_tag(t.genome_id)
            try:
                res = run_pfam_search(PfamSearchConfig(
                    models=list(cfg.references), targets=_targets_for_core([t]),
                    out_dir=cfg.out_dir / key, params=deepcopy(base_params),
                    extra_tools=cfg.extra_tools,
                ))
            except PanVariomeError as exc:
                record(key, "(pfam)", t, ok=False, error=str(exc), n=0)
                continue
            m = res.members.copy()
            fam_ids = (m["Pfam_ID"].astype(str).str.strip().replace("", pd.NA)
                       if "Pfam_ID" in m.columns else pd.Series(dtype=str))
            fallback = m.get("Reference_ID", pd.Series([""] * len(m))).astype(str)
            m["Family"] = fam_ids.fillna(fallback).replace("", safe_tag(t.genome_id))
            m["Source_Mode"] = source_mode
            m["Genome_ID"] = t.genome_id
            m["Species"] = t.species or t.genome_id
            m["Assembly"] = t.assembly
            m["Subgenome"] = t.subgenome
            for fam, n in m.groupby("Family", sort=True).size().items():
                record(f"{safe_tag(str(fam))}__{key}", str(fam), t,
                       ok=bool(res.ok), error=str(""), n=int(n))
            if len(m):
                frames.append(m)
            if not len(m):
                record(key, "(pfam)", t, ok=bool(res.ok),
                       error=str(""), n=0,
                       extra={"files": {k: str(v) for k, v in res.files.items()}})

    members = (pd.concat(frames, ignore_index=True)
               if frames else empty_members())
    if len(members):
        members = annotate_mapping(members, cfg.targets)
    members = members.loc[:, [c for c in _order_columns(members) if c in members.columns]]

    if len(members):
        dist = (members.groupby(
            ["Family", "Genome_ID", "Species", "Assembly", "Subgenome", "Source_Mode"],
            dropna=False, sort=True)
            .agg(n_members=("Protein_ID", "size"),
                 n_proteins=("Protein_ID", "nunique"))
            .reset_index())
        dist = dist.loc[:, list(DISTRIBUTION_COLUMNS)]
        mat = (members.groupby(["Family", "Genome_ID"], sort=True)
               .size().reset_index(name="N_Members"))
        mat["Source_Mode"] = source_mode
        mat = mat.loc[:, list(MATRIX_LONG_COLUMNS)]
        wide = (mat.pivot(index="Family", columns="Genome_ID", values="N_Members")
                .fillna(0).astype(int).reset_index())
        wide.columns.name = None
    else:
        dist = pd.DataFrame(columns=list(DISTRIBUTION_COLUMNS))
        mat = pd.DataFrame(columns=list(MATRIX_LONG_COLUMNS))
        wide = pd.DataFrame(columns=["Family"])

    summary = pd.DataFrame(summary_rows, columns=list(SUMMARY_COLUMNS))
    files = {
        "members": write_mode_df(members, cfg.out_dir / OUT_FILES["members"]),
        "distribution": write_mode_df(dist, cfg.out_dir / OUT_FILES["distribution"]),
        "matrix_long": write_mode_df(mat, cfg.out_dir / OUT_FILES["matrix_long"]),
        "matrix_wide": write_mode_df(wide, cfg.out_dir / OUT_FILES["matrix_wide"]),
        "summary": write_mode_df(summary, cfg.out_dir / OUT_FILES["summary"]),
    }
    report: dict[str, object] = {
        "module": "family-mode",
        "version": __version__,
        "method": cfg.method,
        "source_mode": source_mode,
        "inputs": {
            "n_references": len(cfg.references),
            "references": [str(r) for r in cfg.references],
            "family_names": [str(x) for x in cfg.family_names],
            "n_genomes": len(cfg.targets),
            "genomes": [t.as_dict() for t in cfg.targets],
        },
        "params": (base_params.as_dict()
                   if hasattr(base_params, "as_dict") else {}),
        "stats": {
            "n_runs": len(out.per_run),
            "n_runs_ok": sum(1 for r in out.per_run.values() if r["ok"]),
            "n_members": int(len(members)),
            "n_families": int(members["Family"].nunique()) if len(members) else 0,
        },
        "per_run": out.per_run,
        "errors": errors,
        "boundary": ("成员一律为 candidate；本编排层不产生 ortholog / homeolog 判定，"
                     "亚基因组仅作统计维度"),
        "outputs": [p.name for p in files.values()],
        "elapsed_seconds": round(time.perf_counter() - started, 3),
    }
    rp = cfg.out_dir / OUT_FILES["report"]
    rp.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n",
                  encoding="utf-8", newline="\n")
    files["report"] = rp

    out.ok = not errors
    out.error = "；".join(errors)
    out.members = members
    out.distribution = dist
    out.matrix_long = mat
    out.matrix_wide = wide
    out.summary = summary
    out.files = files
    out.report = report
    return out


__all__ = [
    "METHODS", "SOURCE_MODES", "OUT_FILES", "DISTRIBUTION_COLUMNS",
    "MATRIX_LONG_COLUMNS", "SUMMARY_COLUMNS", "empty_members",
    "FamilyModeConfig", "FamilyModeOutput", "run_family_mode",
]

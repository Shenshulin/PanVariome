"""Mode B1 · 基于序列的基因家族检索（正向 + 精确反向匹配）。

判定口径
--------
| 问题 | 「这个家族在这个物种里有哪些成员」 |
|---|---|
| 比对 | 正向参考 → 目标蛋白组；候选基因 → 完整 Reference Proteome |
| Strict_RBH | 反向最佳精确等于正向参考 + 反向质量合格（允许一对多） |
| 旁系同源 | 仍作为 `Non_RBH_Family` 候选保留 |

`Strict_RBH` 是精确反向匹配：

1. 目标蛋白的反向最佳命中 `Reverse_Best_Hit` 精确等于 `Forward_Reference_ID`；
2. 反向质量阈值通过；
3. 一个参考蛋白可以对应多个候选目标，不要求正向最佳或双向唯一。

`Non_RBH_Family` 保留反向最佳落在当前家族、但不等于正向参考的关系，
用于保留旁系同源成员。最终 `Family Candidate = Strict_RBH + Non_RBH_Family`。

`Homology_Class` 与 `RBH_Status` 对齐：`Strict_RBH -> strict_rbh`，其余为 `candidate`。

`Reference_Rank` 仍是纯正向排名信息（bitscore 降序 → evalue 升序 → 目标 ID 码位序），
不参与 `Strict_RBH` 判定。
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd

from panvariome import __version__
from panvariome.core.exceptions import ExternalToolError, PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_tsv
from panvariome.homology.fasta import (
    check_fasta, fasta_ids, safe_tag, subset_fasta,
)
from panvariome.integrations import diamond

#: 统一字段（任务书第五节）。**顺序即列序**，B2 也用它。
UNIFIED_COLUMNS: tuple[str, ...] = (
    "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
    "Method", "Identity", "Alignment_Length", "Query_Coverage",
    "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
)

#: B1 逐关系 RBH 列；旧列保留语义，和这些显式字段一一对应。
RBH_COLUMNS: tuple[str, ...] = (
    "Forward_Reference_ID", "Target_ID",
    "Forward_Identity", "Forward_Alignment_Length", "Forward_Query_Coverage",
    "Forward_Subject_Coverage", "Forward_E_value", "Forward_Bitscore",
    "Reverse_Best_Hit", "Reverse_Identity", "Reverse_Alignment_Length",
    "Reverse_Query_Coverage", "Reverse_Subject_Coverage", "Reverse_E_value",
    "Reverse_Bitscore", "Reverse_Quality_Passed", "RBH_Status",
)

#: B1 额外的正向统计列 + RBH 判定列。
EXTRA_COLUMNS: tuple[str, ...] = ("Reference_Rank",) + RBH_COLUMNS

#: 本模式的 `Method` 值（三种模式不共用，任务书第九节第 6 条）
METHOD = "blastp_family"

#: 本模式的 `Homology_Class`（见模块文档：不是分级，是字段对齐）
HOMOLOGY_CLASS = "candidate"

#: 输出文件名
OUT_FILES: dict[str, str] = {
    "members": "family_members.tsv",
    "fasta": "family_members.fasta",
    "summary": "family_summary.tsv",
    "report_json": "family_report.json",
    "report_html": "family_report.html",
}


def empty_members() -> pd.DataFrame:
    """列齐、类型正确的空表（零命中时下游不写特例）。"""
    dtypes: dict[str, object] = {
        "Species": object, "Gene_ID": object, "Transcript_ID": object,
        "Protein_ID": object, "Reference_ID": object, "Method": object,
        "Identity": "float64", "Alignment_Length": "int64",
        "Query_Coverage": "float64", "Subject_Coverage": "float64",
        "E_value": "float64", "Bit_Score": "float64", "Homology_Class": object,
        "Reference_Rank": "int64",
    }
    for name in RBH_COLUMNS:
        dtypes.setdefault(name, object)
    return pd.DataFrame({k: pd.Series(dtype=v) for k, v in dtypes.items()},
                        columns=list(UNIFIED_COLUMNS + EXTRA_COLUMNS))


@dataclass(slots=True)
class FamilySearchParams:
    """B1 的全部可调参数，**每一项都进报告**（任务书第九节第 8 条）。"""

    #: 比对层阈值：E-value 传给 DIAMOND，并在 Python 过滤层复核
    evalue: float = 1e-10
    #: 保留的结果条目数：四个条件（E-value / Identity / Query Coverage /
    #: Subject Coverage）都满足后，每个参考 query 在每个目标基因组内按
    #: Bit_Score 保留前 N 条；不足 N 条全部保留。不再直接传给 DIAMOND
    #: `--max-target-seqs`（DIAMOND 侧固定传 0，避免先截断再过滤）。
    max_target_seqs: int = 10
    max_hsps: int = 1
    threads: int = 2
    seg: str = "yes"
    timeout: float | None = None
    #: 筛选层阈值（在判定/汇总之前应用，0 表示不启用）
    min_identity: float = 50.0
    min_qcov: float = 50.0
    min_scov: float = 50.0
    #: 家族名（写进 summary 与报告；不参与计算）
    family_name: str = "family"
    #: 参考集最少条数。1 条也允许，但单条序列查出来的「家族」没有家族含义，
    #: 报告里会给出提示。
    min_ref_seqs: int = 1

    def as_dict(self) -> dict[str, object]:
        return {
            "family_name": self.family_name,
            "evalue": self.evalue,
            "max_target_seqs": self.max_target_seqs,
            "max_hsps": self.max_hsps,
            "threads": self.threads,
            "seg": self.seg,
            "timeout": self.timeout,
            "min_identity": self.min_identity,
            "min_qcov": self.min_qcov,
            "min_scov": self.min_scov,
            "min_ref_seqs": self.min_ref_seqs,
        }


@dataclass(slots=True)
class ReverseSearchParams:
    """B1 第二轮独立参数：搜索范围与质量阈值分开保存。

    默认值与第一轮（正向）一致，仅保留条目数改为 1（每个候选基因只取
    最佳反向命中，再对其做质量判定）。
    """

    evalue: float = 1e-10
    max_target_seqs: int = 1
    min_identity: float = 50.0
    min_qcov: float = 50.0
    min_scov: float = 50.0

    @classmethod
    def from_mapping(cls, raw: Mapping[str, Any] | None) -> "ReverseSearchParams":
        values = dict(raw or {})
        out = cls()
        for key, default in (
            ("reverse_evalue", out.evalue),
            ("reverse_max_target_seqs", out.max_target_seqs),
            ("reverse_min_identity", out.min_identity),
            ("reverse_min_qcov", out.min_qcov),
            ("reverse_min_scov", out.min_scov),
        ):
            value = values.get(key, default)
            if value in (None, ""):
                continue
            try:
                converted = int(value) if key == "reverse_max_target_seqs" else float(value)
            except (TypeError, ValueError):
                continue
            setattr(out, key.removeprefix("reverse_"), converted)
        return out

    def as_dict(self) -> dict[str, object]:
        return {
            "reverse_evalue": self.evalue,
            "reverse_max_target_seqs": self.max_target_seqs,
            "reverse_min_identity": self.min_identity,
            "reverse_min_qcov": self.min_qcov,
            "reverse_min_scov": self.min_scov,
        }


@dataclass(slots=True)
class TargetProteome:
    """一个目标物种的蛋白组（可选配一份 Gene/Transcript 映射表）。"""

    species: str
    path: Path
    mapping: Path | None = None

    def as_dict(self) -> dict[str, object]:
        return {
            "species": self.species,
            "path": str(self.path),
            "mapping": str(self.mapping) if self.mapping else "",
        }


@dataclass(slots=True)
class FamilySearchConfig:
    reference: Path
    targets: list[TargetProteome]
    out_dir: Path
    params: FamilySearchParams = field(default_factory=FamilySearchParams)
    extra_tools: Sequence[Path | str] | None = None
    reference_proteome: Path | None = None
    reverse_params: ReverseSearchParams = field(default_factory=ReverseSearchParams)
    reverse_db_prefix: Path | None = None
    reverse_db_metadata: Mapping[str, Any] | None = None

    def __post_init__(self) -> None:
        self.reference = Path(self.reference)
        self.out_dir = Path(self.out_dir)
        self.targets = list(self.targets)
        if self.reference_proteome is not None:
            self.reference_proteome = Path(self.reference_proteome)
        if self.reverse_db_prefix is not None:
            self.reverse_db_prefix = Path(self.reverse_db_prefix)
        if not self.targets:
            raise PanVariomeError("至少需要一个目标蛋白组（--target）。")


@dataclass(slots=True)
class FamilySearchOutput:
    ok: bool
    members: pd.DataFrame = field(default_factory=empty_members)
    summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    report: dict[str, object] = field(default_factory=dict)
    files: dict[str, Path] = field(default_factory=dict)


# =============================================================================
# 映射表
# =============================================================================


def load_mapping(path: Path | str) -> dict[str, tuple[str, str]]:
    """读 `gene_transcript_mapping.tsv`，返回 `{Protein_ID: (Gene_ID, Transcript_ID)}`。

    只认 `cleaning/id_mapper.py` 写出的表（列名固定）。列缺失直接报错 ——
    猜列名是「静默匹配」的另一种形式（任务书第九节第 10 条）。

    同一 `Protein_ID` 出现多行时取第一行并**记录告警**（由调用方汇总），
    不静默合并：一个蛋白 ID 对应两个基因说明上游数据有问题，用户必须知道。
    """
    p = Path(path)
    if not p.is_file():
        raise PanVariomeError(f"映射表不存在：{p}")

    import csv

    with open(p, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = reader.fieldnames or []
        need = ["Gene_ID", "Transcript_ID", "Protein_ID"]
        missing = [c for c in need if c not in cols]
        if missing:
            raise PanVariomeError(
                f"映射表缺少列 {missing}：{p}\n"
                f"  实际列：{cols}\n"
                f"  期望由 `panvariome homology clean` 生成的 "
                f"gene_transcript_mapping.tsv（含 Gene_ID / Transcript_ID / Protein_ID）。"
            )
        out: dict[str, tuple[str, str]] = {}
        for row in reader:
            pid = (row.get("Protein_ID") or "").strip()
            if not pid:
                continue
            out.setdefault(pid, ((row.get("Gene_ID") or "").strip(),
                                 (row.get("Transcript_ID") or "").strip()))
    return out


# =============================================================================
# 比对与筛选
# =============================================================================


def _scov(df: pd.DataFrame) -> pd.Series:
    """Subject_Coverage = Alignment_Length / Subject_Length × 100。

    BLAST 的 outfmt-6 标准列里只有 query 侧的 coverage（`qcovs`），subject 侧
    要自己算。`slen` 为 0 或缺失时给 NaN（不编造 0）。
    """
    slen = pd.to_numeric(df["slen"], errors="coerce")
    length = pd.to_numeric(df["length"], errors="coerce")
    cov = length / slen * 100.0
    return cov.where(slen > 0)


def _fmt_evalue(s: pd.Series) -> pd.Series:
    """把 E-value 规范成 3 位有效数字（与 BLAST 输出同精度）。

    为什么要绕一圈：`pd.to_numeric("1.24e-166")` 得到的 double 与
    Python `float("1.24e-166")` 可能差 1 ULP，于是 `str()` 写出
    `1.2400000000000001e-166` —— 17 位噪声既难读，也让跨版本 diff 变噪。

    BLAST 原始输出本来就是 3 位有效数字，格式化回去**不损失信息**；
    超过 3 位的部分不是 BLAST 给的，是我们自己算出来的浮点尾巴。
    """
    out = s.map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v)
    return out.astype("float64")


@dataclass(slots=True)
class SpeciesSearch:
    """一个物种的检索结果（中间态，也进报告）。"""

    species: str
    proteome: TargetProteome
    n_target_records: int = 0
    n_raw: int = 0
    n_dedup: int = 0
    n_filtered: int = 0
    n_removed_by_limit: int = 0
    n_forward_hits: int = 0
    n_kept: int = 0
    n_reverse_candidates: int = 0
    n_reverse_raw: int = 0
    n_reverse_dedup: int = 0
    n_reverse_filtered: int = 0
    n_reverse_kept: int = 0
    n_reverse_valid: int = 0
    n_removed_by_reverse: int = 0
    n_reverse_best: int = 0
    n_strict_rbh: int = 0
    n_non_rbh_family: int = 0
    n_non_rbh_nonfamily: int = 0
    n_reverse_unresolved: int = 0
    n_reverse_low_quality: int = 0
    n_forward_only: int = 0
    n_members: int = 0
    n_unique_proteins: int = 0
    n_reference_hit: int = 0
    seconds: float = 0.0
    db: dict[str, object] | None = None
    blast: dict[str, object] | None = None
    reverse_db: dict[str, object] | None = None
    reverse_blast: dict[str, object] | None = None

    def as_dict(self) -> dict[str, object]:
        return {
            "species": self.species,
            "proteome": str(self.proteome.path),
            "mapping": str(self.proteome.mapping) if self.proteome.mapping else "",
            "n_target_records": int(self.n_target_records),
            "n_raw_hits": int(self.n_raw),
            "n_deduped": int(self.n_dedup),
            "n_filtered_by_threshold": int(self.n_filtered),
            "n_removed_by_retained_limit": int(self.n_removed_by_limit),
            "n_forward_hits": int(self.n_forward_hits),
            "n_kept_hits": int(self.n_kept),
            "n_reverse_candidates": int(self.n_reverse_candidates),
            "n_reverse_raw": int(self.n_reverse_raw),
            "n_reverse_dedup": int(self.n_reverse_dedup),
            "n_reverse_filtered": int(self.n_reverse_filtered),
            "n_reverse_kept": int(self.n_reverse_kept),
            "n_reverse_valid": int(self.n_reverse_valid),
            "n_removed_by_reverse": int(self.n_removed_by_reverse),
            "n_reverse_best": int(self.n_reverse_best),
            "n_strict_rbh": int(self.n_strict_rbh),
            "n_non_rbh_family": int(self.n_non_rbh_family),
            "n_non_rbh_nonfamily": int(self.n_non_rbh_nonfamily),
            "n_reverse_unresolved": int(self.n_reverse_unresolved),
            "n_reverse_low_quality": int(self.n_reverse_low_quality),
            "n_forward_only": int(self.n_forward_only),
            "n_members": int(self.n_members),
            "n_unique_proteins": int(self.n_unique_proteins),
            "n_reference_hit": int(self.n_reference_hit),
            "seconds": round(self.seconds, 3),
            "db": self.db,
            "blast": self.blast,
            "reverse_db": self.reverse_db,
            "reverse_blast": self.reverse_blast,
        }


def dedup_pairs(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """同一 `(qseqid, sseqid)` 只留最佳一条，返回 `(表, 去掉的行数)`。

    `run_blastp` 已经固定 `-max_hsps 1`，正常不会有重复。但 `max_hsps` 是
    可配的，用户改成 5 时这里要兜住 —— 同一对留着多条会让 `Reference_Rank`
    把同一个蛋白数好几遍。
    """
    if len(df) == 0:
        return df, 0
    ordered = df.sort_values(
        ["qseqid", "sseqid", "bitscore", "evalue"],
        ascending=[True, True, False, True],
        kind="mergesort",
    )
    out = ordered.drop_duplicates(subset=["qseqid", "sseqid"], keep="first")
    return out.reset_index(drop=True), int(len(df) - len(out))


def apply_thresholds(df: pd.DataFrame, p: FamilySearchParams) -> tuple[pd.DataFrame, int]:
    """按附加阈值筛选，返回 `(保留的表, 被筛掉的行数)`。

    BLAST 的 `-evalue` 已经在比对层过滤过一次，这里再按 `evalue` 校一遍是
    幂等的；真正起作用的是 `min_identity` / `min_qcov` / `min_scov`。

    **0 表示不启用**（不是「>= 0 全过」这种巧合，而是显式跳过），这样报告中
    `enabled: false` 与「阈值设成 0 实际全过」是同一种结果，用户不必猜。
    """
    if len(df) == 0:
        return df, 0

    keep = pd.Series(True, index=df.index)

    ident = pd.to_numeric(df["pident"], errors="coerce")
    if p.min_identity > 0:
        keep &= ident >= p.min_identity

    qcov = pd.to_numeric(df["qcovs"], errors="coerce")
    if p.min_qcov > 0:
        keep &= qcov >= p.min_qcov

    if p.min_scov > 0:
        keep &= _scov(df) >= p.min_scov

    if p.evalue > 0:
        keep &= pd.to_numeric(df["evalue"], errors="coerce") <= p.evalue

    # NaN 一律剔除：无法验证的命中不能当成通过（不能静默当成合格）
    keep &= ident.notna() & pd.to_numeric(df["evalue"], errors="coerce").notna()

    out = df.loc[keep].reset_index(drop=True)
    return out, int(len(df) - len(out))


def limit_retained_hits(df: pd.DataFrame, max_per_query: int) -> tuple[pd.DataFrame, int]:
    """四条件过滤后，每个参考 query 保留 Bit_Score 前 N 条命中。

    返回 `(保留的表, 被截断的行数)`。语义：

    * 分组键是 `qseqid`（参考蛋白）；本函数在每个物种（目标基因组）内调用，
      因此等价于「每个参考序列在每个目标基因组」各取前 N 条；
    * 排序：`bitscore` 降序 → `evalue` 升序 → `sseqid` 升序（与
      `Reference_Rank` 同口径；NaN 排在最后）；
    * `max_per_query <= 0` 视为不限制；
    * 满足条件的结果少于 N 条时全部保留；空表原样返回。
    """
    if len(df) == 0:
        return df, 0
    try:
        n = int(max_per_query)
    except (TypeError, ValueError):
        return df, 0
    if n <= 0:
        return df, 0
    ordered = df.sort_values(
        ["qseqid", "bitscore", "evalue", "sseqid"],
        ascending=[True, False, True, True],
        na_position="last",
        kind="mergesort",
    )
    out = ordered.groupby("qseqid", sort=False, group_keys=False).head(n)
    out = out.reset_index(drop=True)
    return out, int(len(df) - len(out))


def add_reference_rank(df: pd.DataFrame) -> pd.DataFrame:
    """在每个 `(Species, Reference_ID)` 内按 bitscore 降序排名，1 = 最佳。

    tie-break 与 `rbh.TIE_BREAK` 同口径：bitscore 降序 → evalue 升序 →
    `Protein_ID` 码位序升序。**不能靠 BLAST 输出顺序** —— 同分命中在家族
    扩张 / 串联重复里非常常见，输出顺序受线程数影响。
    """
    if len(df) == 0:
        return df.assign(Reference_Rank=pd.Series(dtype="int64"))
    ordered = df.sort_values(
        ["Species", "Reference_ID", "Bit_Score", "E_value", "Protein_ID"],
        ascending=[True, True, False, True, True],
        kind="mergesort",
    )
    rank = ordered.groupby(["Species", "Reference_ID"], sort=False).cumcount() + 1
    out = ordered.assign(Reference_Rank=rank.to_numpy(dtype="int64"))
    return out.reset_index(drop=True)


def best_reference_per_gene(df: pd.DataFrame) -> dict[str, str]:
    """反向表中每个候选基因的最佳参考 ID。

    最佳口径固定为：bitscore 降序 → evalue 升序 → 参考 ID 码位序升序。
    不依赖 BLAST 输出顺序；NaN 排在最后，不会被误当成最佳。
    """
    if len(df) == 0:
        return {}
    ordered = df.sort_values(
        ["qseqid", "bitscore", "evalue", "sseqid"],
        ascending=[True, False, True, True],
        na_position="last",
        kind="mergesort",
    )
    best = ordered.drop_duplicates(subset=["qseqid"], keep="first")
    return dict(zip(best["qseqid"].astype(str), best["sseqid"].astype(str)))


def reverse_validated_forward(
    forward: pd.DataFrame,
    reverse: pd.DataFrame,
    ref_ids: Sequence[str],
    params: FamilySearchParams,
) -> tuple[pd.DataFrame, dict[str, int], dict[str, str]]:
    """家族级反向验证：筛掉反向最佳不在参考集中的候选基因。

    返回 `(保留的正向命中, 反向统计, {候选基因: 反向最佳参考})`。
    这里**不要求**反向最佳等于正向命中它的参考；只要求它属于参考集。
    通过验证的基因，其全部正向命中都保留。
    """
    candidates = (set(forward["sseqid"].astype(str)) if len(forward) else set())
    if not candidates:
        return forward, {
            "n_candidates": 0, "n_reverse_raw": int(len(reverse)),
            "n_reverse_dedup": 0, "n_reverse_filtered": 0,
            "n_reverse_kept": 0, "n_reverse_valid": 0,
            "n_removed_by_reverse": 0,
        }, {}

    dedup, n_dup = dedup_pairs(reverse)
    kept, n_filtered = apply_thresholds(dedup, params)
    best = best_reference_per_gene(kept)
    ref_set = {str(v) for v in ref_ids}
    valid = {gene for gene, ref in best.items() if ref in ref_set}
    out = (forward.loc[forward["sseqid"].astype(str).isin(valid)].reset_index(drop=True)
           if len(forward) else forward)
    return out, {
        "n_candidates": len(candidates),
        "n_reverse_raw": int(len(reverse)),
        "n_reverse_dedup": int(n_dup),
        "n_reverse_filtered": int(n_filtered),
        "n_reverse_kept": int(len(kept)),
        "n_reverse_valid": len(valid),
        "n_removed_by_reverse": len(candidates - valid),
    }, best


RBH_STRICT = "Strict_RBH"
RBH_NON_FAMILY = "Non_RBH_NonFamily"
RBH_NON_FAMILY_MEMBER = "Non_RBH_Family"
RBH_UNRESOLVED = "Reverse_Unresolved"
RBH_LOW_QUALITY = "Reverse_Low_Quality"
RBH_FORWARD_ONLY = "Forward_Only"


def select_reverse_best(reverse: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """从**原始反向结果**中按固定规则选每个 Target_ID 的最佳命中。

    这里不调用 `apply_thresholds()`：质量判定只能发生在 Reverse_Best_Hit
    确定之后，低质量最佳不能被过滤掉再让第二名顶上。
    """
    dedup, n_dup = dedup_pairs(reverse)
    if len(dedup) == 0:
        return dedup.assign(
            Reverse_Quality_Passed=pd.Series(dtype=object)), n_dup
    ordered = dedup.sort_values(
        ["qseqid", "bitscore", "evalue", "sseqid"],
        ascending=[True, False, True, True],
        kind="mergesort",
    )
    best = ordered.drop_duplicates(subset=["qseqid"], keep="first").reset_index(drop=True)
    return best, n_dup


def reverse_quality_passed(row: pd.Series, params: ReverseSearchParams) -> bool:
    """对已经确定的 Reverse_Best_Hit 做质量判定。"""
    values = {
        "pident": pd.to_numeric(row.get("pident"), errors="coerce"),
        "qcovs": pd.to_numeric(row.get("qcovs"), errors="coerce"),
        "evalue": pd.to_numeric(row.get("evalue"), errors="coerce"),
        "length": pd.to_numeric(row.get("length"), errors="coerce"),
        "slen": pd.to_numeric(row.get("slen"), errors="coerce"),
    }
    if any(pd.isna(v) for v in values.values()):
        return False
    if params.evalue > 0 and float(values["evalue"]) > params.evalue:
        return False
    if params.min_identity > 0 and float(values["pident"]) < params.min_identity:
        return False
    if params.min_qcov > 0 and float(values["qcovs"]) < params.min_qcov:
        return False
    if params.min_scov > 0:
        slen = float(values["slen"])
        if slen <= 0 or float(values["length"]) / slen * 100.0 < params.min_scov:
            return False
    return True


def reverse_best_map(
    best: pd.DataFrame, params: ReverseSearchParams,
) -> dict[str, dict[str, Any]]:
    """把 best 表转成 `{Target_ID: {字段...}}` 并附带质量判定。"""
    out: dict[str, dict[str, Any]] = {}
    for _, row in best.iterrows():
        target = str(row.get("qseqid") or "")
        if not target:
            continue
        out[target] = {
            "Reverse_Best_Hit": str(row.get("sseqid") or ""),
            "Reverse_Identity": round(float(row.get("pident")), 2)
                if pd.notna(row.get("pident")) else "",
            "Reverse_Alignment_Length": int(row.get("length"))
                if pd.notna(row.get("length")) else "",
            "Reverse_Query_Coverage": round(float(row.get("qcovs")), 2)
                if pd.notna(row.get("qcovs")) else "",
            "Reverse_Subject_Coverage": round(_scov(pd.DataFrame([row])).iloc[0], 2)
                if pd.notna(row.get("length")) and pd.notna(row.get("slen")) else "",
            "Reverse_E_value": float(row.get("evalue")) if pd.notna(row.get("evalue")) else "",
            "Reverse_Bitscore": round(float(row.get("bitscore")), 1)
                if pd.notna(row.get("bitscore")) else "",
            "Reverse_Quality_Passed": reverse_quality_passed(row, params),
        }
    return out


def classify_relation(
    *,
    forward_reference: str,
    target_id: str,
    best: Mapping[str, Any] | None,
    family_ids: set[str],
    reverse_completed: bool,
) -> tuple[str, str]:
    """对一条 Forward Reference—Target 关系独立判定 RBH 状态。"""
    if not reverse_completed:
        return RBH_FORWARD_ONLY, "candidate"
    if not best or not str(best.get("Reverse_Best_Hit") or ""):
        return RBH_UNRESOLVED, "candidate"
    hit = str(best["Reverse_Best_Hit"])
    quality = bool(best.get("Reverse_Quality_Passed"))
    if quality and hit == forward_reference:
        return RBH_STRICT, "strict_rbh"
    if quality and hit in family_ids:
        return RBH_NON_FAMILY_MEMBER, "candidate"
    if quality:
        return RBH_NON_FAMILY, "candidate"
    return RBH_LOW_QUALITY, "candidate"


def apply_rbh_status(
    members: pd.DataFrame,
    *,
    best_map: Mapping[str, Mapping[str, Any]],
    family_ids: set[str],
    reverse_completed: bool,
) -> pd.DataFrame:
    """把逐 Target 的 Reverse_Best_Hit 展开到每条正向关系上。"""
    out = members.copy()
    if len(out) == 0:
        return out
    for column in ("Reverse_Best_Hit", "Reverse_Identity", "Reverse_Alignment_Length",
                   "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
                   "Reverse_E_value", "Reverse_Bitscore", "Reverse_Quality_Passed",
                   "RBH_Status"):
        if column not in out:
            out[column] = pd.Series([""] * len(out), dtype=object)
        else:
            out[column] = out[column].astype(object)
    statuses: list[str] = []
    classes: list[str] = []
    for _, row in out.iterrows():
        target = str(row.get("Target_ID") or row.get("Protein_ID") or "")
        forward_ref = str(row.get("Forward_Reference_ID") or row.get("Reference_ID") or "")
        best = best_map.get(target)
        status, homology_class = classify_relation(
            forward_reference=forward_ref, target_id=target, best=best,
            family_ids=family_ids, reverse_completed=reverse_completed)
        statuses.append(status)
        classes.append(homology_class)
        for column in ("Reverse_Best_Hit", "Reverse_Identity", "Reverse_Alignment_Length",
                       "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
                       "Reverse_E_value", "Reverse_Bitscore", "Reverse_Quality_Passed"):
            out.at[row.name, column] = "" if best is None else best.get(column, "")
    out["RBH_Status"] = statuses
    out["Homology_Class"] = classes
    return out


def to_unified(
    df: pd.DataFrame,
    *,
    species: str,
    mapping: dict[str, tuple[str, str]] | None = None,
) -> pd.DataFrame:
    """把 BLAST 表转成统一字段。

    `Protein_ID` 取 `sseqid` 原样，**不改写**。目标蛋白组通常是 `clean` 的
    产物，此时 header 是转录本 ID；`Gene_ID` / `Transcript_ID` 由映射表填，
    查不到就留空（任务书第五节：缺失允许为空，不能编造）。
    """
    if len(df) == 0:
        return empty_members()

    mp = mapping or {}
    out = pd.DataFrame({
        "Species": species,
        "Protein_ID": df["sseqid"].astype(str),
        "Reference_ID": df["qseqid"].astype(str),
        "Method": METHOD,
        # 百分比类统一 2 位小数、bitscore 1 位：TSV 里出现
        # `95.4314715468...` 这种 15 位小数既难读，也让跨版本 diff 变噪。
        "Identity": pd.to_numeric(df["pident"], errors="coerce").round(2),
        "Alignment_Length": pd.to_numeric(df["length"], errors="coerce").fillna(0).astype("int64"),
        "Query_Coverage": pd.to_numeric(df["qcovs"], errors="coerce").round(2),
        "Subject_Coverage": _scov(df).round(2),
        "E_value": _fmt_evalue(pd.to_numeric(df["evalue"], errors="coerce")),
        "Bit_Score": pd.to_numeric(df["bitscore"], errors="coerce").round(1),
        "Homology_Class": HOMOLOGY_CLASS,
    })

    genes: list[str] = []
    tx: list[str] = []
    for pid in out["Protein_ID"]:
        g, t = mp.get(pid, ("", ""))
        genes.append(g)
        tx.append(t)
    out["Gene_ID"] = genes
    out["Transcript_ID"] = tx
    out["Forward_Reference_ID"] = df["qseqid"].astype(str)
    out["Target_ID"] = df["sseqid"].astype(str)
    out["Forward_Identity"] = out["Identity"]
    out["Forward_Alignment_Length"] = out["Alignment_Length"]
    out["Forward_Query_Coverage"] = out["Query_Coverage"]
    out["Forward_Subject_Coverage"] = out["Subject_Coverage"]
    out["Forward_E_value"] = out["E_value"]
    out["Forward_Bitscore"] = out["Bit_Score"]
    for column in ("Reverse_Best_Hit", "Reverse_Identity", "Reverse_Alignment_Length",
                   "Reverse_Query_Coverage", "Reverse_Subject_Coverage",
                   "Reverse_E_value", "Reverse_Bitscore", "Reverse_Quality_Passed",
                   "RBH_Status"):
        out[column] = ""
    out["RBH_Status"] = RBH_FORWARD_ONLY

    out = add_reference_rank(out)
    return out[list(UNIFIED_COLUMNS + EXTRA_COLUMNS)]


FAMILY_SUMMARY_COLUMNS: tuple[str, ...] = (
    "Species", "Genome_ID", "Family",
    "Reference_Protein_Count", "Reference_Proteome_Count",
    "Forward_Database_Type", "Reverse_Database_Type",
    "N_Members", "N_Unique_Proteins", "N_Reference_Hit", "N_Reference_Total",
    "Mean_Identity", "Mean_Query_Coverage",
    "Forward_Relationship_Count",
    "Strict_RBH_Relationship_Count",
    "Non_RBH_Family_Relationship_Count",
    "Non_RBH_NonFamily_Relationship_Count",
    "Reverse_Unresolved_Relationship_Count",
    "Reverse_Low_Quality_Relationship_Count",
    "Forward_Only_Relationship_Count",
    "Forward_Unique_Protein_Count",
    "Strict_RBH_Unique_Protein_Count",
    "Family_Candidate_Unique_Protein_Count",
    "Non_RBH_NonFamily_Unique_Protein_Count",
    "Forward_Unique_Gene_Count",
    "Strict_RBH_Unique_Gene_Count",
    "Non_RBH_Family_Unique_Gene_Count",
    "Family_Candidate_Unique_Gene_Count",
    "Non_RBH_NonFamily_Unique_Gene_Count",
    "Unmapped_Protein_Count",
    "Reverse_Search_Completed_Target_Count",
    "Reverse_Search_Unresolved_Target_Count",
    "Reverse_Low_Quality_Target_Count",
)

_FAMILY_CANDIDATE_STATUSES = frozenset({RBH_STRICT, RBH_NON_FAMILY_MEMBER})
_COMPLETED_REVERSE_STATUSES = frozenset({
    RBH_STRICT, RBH_NON_FAMILY_MEMBER, RBH_NON_FAMILY,
    RBH_UNRESOLVED, RBH_LOW_QUALITY,
})


def _column_values(df: pd.DataFrame, column: str) -> pd.Series:
    if column in df:
        return df[column]
    return pd.Series([""] * len(df), dtype=object, index=df.index)


def _unique_nonempty(values: pd.Series) -> int:
    text = values.astype(str).str.strip()
    return int(text[text != ""].nunique())


def deduplicate_relationships(
    members: pd.DataFrame,
    *,
    family_name: str = "family",
) -> pd.DataFrame:
    """按关系键去重；完全重复的关系不重复计数。

    关系键：`Genome_ID + Family + Forward_Reference_ID + Target_ID`。
    原始 TSV 不修改；这里只返回统计用的干净副本。
    """
    if len(members) == 0:
        return members.copy()
    out = members.copy()
    genome = _column_values(out, "Genome_ID").astype(str).str.strip()
    fallback_genome = _column_values(out, "Species").astype(str).str.strip()
    genome = genome.where(genome != "", fallback_genome)
    family = _column_values(out, "Family").astype(str).str.strip()
    family = family.where(family != "", family_name)
    reference = _column_values(out, "Forward_Reference_ID").astype(str).str.strip()
    ref_fallback = _column_values(out, "Reference_ID").astype(str).str.strip()
    reference = reference.where(reference != "", ref_fallback)
    target = _column_values(out, "Target_ID").astype(str).str.strip()
    protein = _column_values(out, "Protein_ID").astype(str).str.strip()
    target = target.where(target != "", protein)
    keys = {
        "__rel_genome": genome, "__rel_family": family,
        "__rel_reference": reference, "__rel_target": target,
    }
    for name, values in keys.items():
        out[name] = values
    deduped = out.drop_duplicates(
        subset=list(keys), keep="first").reset_index(drop=True)
    return deduped.drop(columns=list(keys))


def summarize_family_relationships(members: pd.DataFrame) -> dict[str, int]:
    """按 RBH_Status 统计逐条 Reference—Target 关系数。"""
    status = _column_values(members, "RBH_Status").astype(str)
    out = {
        "Forward_Relationship_Count": int(len(members)),
        "Strict_RBH_Relationship_Count": int((status == RBH_STRICT).sum()),
        "Non_RBH_Family_Relationship_Count": int((status == RBH_NON_FAMILY_MEMBER).sum()),
        "Non_RBH_NonFamily_Relationship_Count": int((status == RBH_NON_FAMILY).sum()),
        "Reverse_Unresolved_Relationship_Count": int((status == RBH_UNRESOLVED).sum()),
        "Reverse_Low_Quality_Relationship_Count": int((status == RBH_LOW_QUALITY).sum()),
        "Forward_Only_Relationship_Count": int((status == RBH_FORWARD_ONLY).sum()),
    }
    return out


def summarize_family_proteins(members: pd.DataFrame) -> dict[str, int]:
    """按 Target_ID 统计唯一蛋白数；Target_ID 缺失时退回 Protein_ID。"""
    if len(members) == 0:
        return {k: 0 for k in (
            "Forward_Unique_Protein_Count", "Strict_RBH_Unique_Protein_Count",
            "Family_Candidate_Unique_Protein_Count",
            "Non_RBH_NonFamily_Unique_Protein_Count",
            "Unmapped_Protein_Count")}
    target = _column_values(members, "Target_ID").astype(str).str.strip()
    fallback = _column_values(members, "Protein_ID").astype(str).str.strip()
    target = target.where(target != "", fallback)
    status = _column_values(members, "RBH_Status").astype(str)

    def unique(mask: pd.Series) -> int:
        return int(target[mask].nunique()) if int(mask.sum()) else 0

    strict = status == RBH_STRICT
    family = status == RBH_NON_FAMILY_MEMBER
    nonfamily = status == RBH_NON_FAMILY
    candidate = status.isin(_FAMILY_CANDIDATE_STATUSES)
    gene = _column_values(members, "Gene_ID").astype(str).str.strip()
    return {
        "Forward_Unique_Protein_Count": int(target.nunique()),
        "Strict_RBH_Unique_Protein_Count": unique(strict),
        "Family_Candidate_Unique_Protein_Count": unique(candidate),
        "Non_RBH_NonFamily_Unique_Protein_Count": unique(nonfamily),
        "Unmapped_Protein_Count": int(target[gene == ""].nunique()),
    }


def summarize_family_genes(members: pd.DataFrame) -> dict[str, int]:
    """按 Gene_ID 统计唯一基因数；Gene_ID 缺失不计入任何基因集合。"""
    keys = (
        "Forward_Unique_Gene_Count", "Strict_RBH_Unique_Gene_Count",
        "Non_RBH_Family_Unique_Gene_Count",
        "Family_Candidate_Unique_Gene_Count",
        "Non_RBH_NonFamily_Unique_Gene_Count",
    )
    if len(members) == 0 or "Gene_ID" not in members:
        return {k: 0 for k in keys}
    gene = members["Gene_ID"].astype(str).str.strip()
    status = _column_values(members, "RBH_Status").astype(str)

    def unique(mask: pd.Series) -> int:
        selected = gene[mask]
        return int(selected[selected != ""].nunique())

    strict = status == RBH_STRICT
    family = status == RBH_NON_FAMILY_MEMBER
    nonfamily = status == RBH_NON_FAMILY
    candidate = status.isin(_FAMILY_CANDIDATE_STATUSES)
    return {
        "Forward_Unique_Gene_Count": unique(pd.Series(True, index=members.index)),
        "Strict_RBH_Unique_Gene_Count": unique(strict),
        "Non_RBH_Family_Unique_Gene_Count": unique(family),
        "Family_Candidate_Unique_Gene_Count": unique(candidate),
        "Non_RBH_NonFamily_Unique_Gene_Count": unique(nonfamily),
    }


def _reverse_target_counts(members: pd.DataFrame) -> dict[str, int]:
    if len(members) == 0:
        return {
            "Reverse_Search_Completed_Target_Count": 0,
            "Reverse_Search_Unresolved_Target_Count": 0,
            "Reverse_Low_Quality_Target_Count": 0,
        }
    target = _column_values(members, "Target_ID").astype(str).str.strip()
    fallback = _column_values(members, "Protein_ID").astype(str).str.strip()
    target = target.where(target != "", fallback)
    status = _column_values(members, "RBH_Status").astype(str)

    def unique(mask: pd.Series) -> int:
        return int(target[mask].nunique()) if int(mask.sum()) else 0

    return {
        "Reverse_Search_Completed_Target_Count": unique(status.isin(_COMPLETED_REVERSE_STATUSES)),
        "Reverse_Search_Unresolved_Target_Count": unique(status == RBH_UNRESOLVED),
        "Reverse_Low_Quality_Target_Count": unique(status == RBH_LOW_QUALITY),
    }


def build_family_summary(
    members: pd.DataFrame,
    *,
    ref_total: int,
    family_name: str = "family",
    reference_proteome_count: int = 0,
    forward_database_type: str = "target_genome_proteome",
    reverse_database_type: str = "full_reference_proteome",
) -> pd.DataFrame:
    """按物种汇总 B1 结果，严格区分关系数、唯一蛋白数和唯一基因数。"""
    if len(members) == 0:
        return pd.DataFrame(columns=FAMILY_SUMMARY_COLUMNS)
    clean = deduplicate_relationships(members, family_name=family_name)
    species_col = "Species" if "Species" in clean else "Genome_ID"
    rows: list[dict[str, object]] = []
    for spc, grp in clean.groupby(species_col, sort=True):
        ident = pd.to_numeric(_column_values(grp, "Identity"), errors="coerce")
        qcov = pd.to_numeric(_column_values(grp, "Query_Coverage"), errors="coerce")
        row: dict[str, object] = {
            "Species": str(spc),
            "Genome_ID": str(spc),
            "Family": family_name,
            "Reference_Protein_Count": int(ref_total),
            "Reference_Proteome_Count": int(reference_proteome_count),
            "Forward_Database_Type": forward_database_type,
            "Reverse_Database_Type": reverse_database_type,
            "N_Members": int(len(grp)),
            "N_Unique_Proteins": int(_column_values(grp, "Protein_ID").nunique()),
            "N_Reference_Hit": int(_column_values(grp, "Reference_ID").nunique()),
            "N_Reference_Total": int(ref_total),
            "Mean_Identity": round(float(ident.mean()), 2) if ident.notna().any() else "",
            "Mean_Query_Coverage": round(float(qcov.mean()), 2) if qcov.notna().any() else "",
        }
        row.update(summarize_family_relationships(grp))
        row.update(summarize_family_proteins(grp))
        row.update(summarize_family_genes(grp))
        row.update(_reverse_target_counts(grp))
        rows.append(row)
    return pd.DataFrame(rows, columns=FAMILY_SUMMARY_COLUMNS)


def build_summary(
    members: pd.DataFrame,
    *,
    ref_total: int,
    family_name: str = "family",
) -> pd.DataFrame:
    """旧接口：使用默认数据库类型调用 `build_family_summary()`。"""
    return build_family_summary(members, ref_total=ref_total, family_name=family_name)


# =============================================================================
# 主流程
# =============================================================================


def _search_species(
    ref: Path,
    tp: TargetProteome,
    cfg: FamilySearchConfig,
    workdir: Path,
    ref_ids: Sequence[str],
) -> tuple[pd.DataFrame, SpeciesSearch]:
    """单个物种：正向检索 → 候选基因反向验证 → 去重/阈值 → 统一字段。"""
    p = cfg.params
    t0 = time.perf_counter()
    tag = safe_tag(tp.species)

    n_target, _ = check_fasta(tp.path, label=f"目标蛋白组 [{tp.species}]")
    db = diamond.make_db(
        tp.path, workdir / "db" / f"t_{tag}",
        log_path=workdir / "logs" / f"makediamonddb_{tag}.log",
        timeout=p.timeout, extra=cfg.extra_tools,
    )
    run = diamond.run_blastp(
        ref, db.prefix, workdir / "blast" / f"{tag}.tsv",
        evalue=p.evalue, max_target_seqs=0,
        max_hsps=p.max_hsps, threads=p.threads, seg=p.seg,
        log_path=workdir / "logs" / f"diamond_{tag}.log",
        timeout=p.timeout, extra=cfg.extra_tools,
    )
    raw = diamond.to_blast_table(diamond.read_table(run.out_path))

    st = SpeciesSearch(
        species=tp.species, proteome=tp, n_target_records=n_target,
        n_raw=int(len(raw)), db=db.as_dict(), blast=run.as_dict(),
    )

    dedup, n_dup = dedup_pairs(raw)
    st.n_dedup = n_dup
    filtered, n_filtered = apply_thresholds(dedup, p)
    st.n_filtered = n_filtered
    kept, n_limited = limit_retained_hits(filtered, p.max_target_seqs)
    st.n_removed_by_limit = n_limited
    st.n_forward_hits = int(len(kept))
    st.n_kept = int(len(kept))
    st.n_reverse_candidates = int(kept["sseqid"].nunique()) if len(kept) else 0

    rp = cfg.reverse_params
    reverse_completed = False
    best_map: dict[str, dict[str, Any]] = {}
    if st.n_reverse_candidates:
        if cfg.reverse_db_prefix is None:
            raise PanVariomeError(
                "B1 缺少 Run 级 Reference Proteome DB：反向数据库必须由"
                " reference_proteome 全蛋白组构建，不能退回 Family Reference FASTA")
        query_dir = workdir / "reverse" / tag
        query_dir.mkdir(parents=True, exist_ok=True)
        candidate_fasta = query_dir / "candidates.fasta"
        candidate_ids = kept["sseqid"].astype(str).drop_duplicates().tolist()
        n_req, n_out = subset_fasta(tp.path, candidate_ids, candidate_fasta)
        if n_out != n_req:
            raise PanVariomeError(
                f"反向查询序列抽取不完整（{n_out}/{n_req}）："
                f"目标蛋白组 [{tp.species}] 与正向命中不一致")
        st.reverse_db = dict(cfg.reverse_db_metadata or {
            "prefix": str(cfg.reverse_db_prefix),
            "database_type": "full_reference_proteome",
        })
        try:
            rev_run = diamond.run_blastp(
                candidate_fasta, cfg.reverse_db_prefix,
                workdir / "blast" / f"{tag}.reverse.tsv",
                evalue=rp.evalue, max_target_seqs=rp.max_target_seqs,
                max_hsps=1, threads=p.threads, seg=p.seg,
                log_path=workdir / "logs" / f"diamond_reverse_{tag}.log",
                timeout=p.timeout, extra=cfg.extra_tools,
            )
            reverse = diamond.to_blast_table(diamond.read_table(rev_run.out_path))
            st.reverse_blast = rev_run.as_dict()
            best_df, n_dup = select_reverse_best(reverse)
            st.n_reverse_raw = int(len(reverse))
            st.n_reverse_dedup = n_dup
            st.n_reverse_best = int(len(best_df))
            st.n_reverse_filtered = 0
            st.n_reverse_kept = int(len(best_df))
            best_map = reverse_best_map(best_df, rp)
            write_tsv(best_df, query_dir / "reverse_best_hits.tsv")
            reverse_completed = True
        except (ExternalToolError, PanVariomeError, OSError) as exc:
            st.reverse_blast = {"error": str(exc)}

    st.n_kept = int(len(kept))
    st.n_removed_by_reverse = 0

    mapping = load_mapping(tp.mapping) if tp.mapping else None
    members = to_unified(kept, species=tp.species, mapping=mapping)
    members = apply_rbh_status(
        members, best_map=best_map, family_ids=set(ref_ids),
        reverse_completed=reverse_completed)
    counts = members["RBH_Status"].value_counts().to_dict() if len(members) else {}
    st.n_reverse_valid = int(counts.get(RBH_STRICT, 0) + counts.get(RBH_NON_FAMILY_MEMBER, 0)
                             + counts.get(RBH_NON_FAMILY, 0))
    st.n_strict_rbh = int(counts.get(RBH_STRICT, 0))
    st.n_non_rbh_family = int(counts.get(RBH_NON_FAMILY_MEMBER, 0))
    st.n_non_rbh_nonfamily = int(counts.get(RBH_NON_FAMILY, 0))
    st.n_reverse_unresolved = int(counts.get(RBH_UNRESOLVED, 0))
    st.n_reverse_low_quality = int(counts.get(RBH_LOW_QUALITY, 0))
    st.n_forward_only = int(counts.get(RBH_FORWARD_ONLY, 0))

    st.n_members = int(len(members))
    st.n_unique_proteins = int(members["Protein_ID"].nunique()) if len(members) else 0
    st.n_reference_hit = int(members["Reference_ID"].nunique()) if len(members) else 0
    st.seconds = time.perf_counter() - t0
    return members, st


def run_sequence_search(cfg: FamilySearchConfig) -> FamilySearchOutput:
    """执行一次 B1 家族检索（可多物种）。

    流程：校验 → 逐物种正向检索 → 候选蛋白全蛋白组反向搜索 → 先取原始最佳
    → 再做质量判定 → 逐条正向关系分类 Strict RBH / Non-RBH → 合并 → 落盘。
    """
    from panvariome.homology.family import family_report

    t0 = time.perf_counter()
    p = cfg.params
    out_dir = cfg.out_dir
    workdir = out_dir / "work"
    for d in (out_dir, workdir, workdir / "db", workdir / "blast",
              workdir / "logs", workdir / "reverse"):
        d.mkdir(parents=True, exist_ok=True)

    # --- 1. 输入校验 ---------------------------------------------------
    n_ref, ref_dup = check_fasta(
        cfg.reference, label="参考家族 FASTA", min_records=p.min_ref_seqs)
    ref_ids = fasta_ids(cfg.reference)
    if cfg.reverse_db_prefix is None:
        if cfg.reference_proteome is None:
            raise PanVariomeError(
                "B1 缺少 Reference Proteome FASTA；反向数据库必须是完整参考蛋白组，"
                "不能退回 Family Reference FASTA")
        rp = Path(cfg.reference_proteome)
        check_fasta(rp, label="Reference Proteome FASTA")
        rp_ids = set(fasta_ids(rp))
        missing = [i for i in ref_ids if i not in rp_ids]
        if missing:
            preview = "、".join(missing[:8])
            raise PanVariomeError(
                f"Family Reference 有 {len(missing)} 个 ID 不在 Reference Proteome 中：{preview}")
        cfg.reverse_db_prefix = workdir / "db" / "full_reference_proteome"
        diamond.make_db(rp, cfg.reverse_db_prefix, title="full_reference_proteome", reuse=True)
        cfg.reverse_db_metadata = {
            "database_type": "full_reference_proteome",
            "source_fasta": str(rp),
        }
    seen: set[str] = set()
    for tp in cfg.targets:
        if tp.species in seen:
            raise PanVariomeError(
                f"目标物种名重复：{tp.species}。多个物种必须有唯一名称"
                f"（用 `--target 名称=路径` 指定）。")
        seen.add(tp.species)
        check_fasta(tp.path, label=f"目标蛋白组 [{tp.species}]")

    # --- 2. 逐物种检索 -------------------------------------------------
    parts: list[pd.DataFrame] = []
    per_species: list[SpeciesSearch] = []
    warnings: list[str] = []
    for tp in cfg.targets:
        members, st = _search_species(cfg.reference, tp, cfg, workdir, ref_ids)
        per_species.append(st)
        if st.reverse_blast and st.reverse_blast.get("error"):
            warnings.append(
                f"[{tp.species}] 反向 BLAST 未完成：{st.reverse_blast['error']}；"
                "该物种结果标记为 Forward_Only，未视为生物学无反向命中。")
        if st.n_forward_only:
            warnings.append(
                f"[{tp.species}] {st.n_forward_only} 条正向关系没有可用反向结果。")
        if st.n_non_rbh_family or st.n_non_rbh_nonfamily:
            warnings.append(
                f"[{tp.species}] 保留 {st.n_non_rbh_family} 条家族内 Non-RBH、"
                f"{st.n_non_rbh_nonfamily} 条家族外 Non-RBH 候选关系。")
        if len(members):
            parts.append(members)
        if st.n_reference_hit < n_ref:
            warnings.append(
                f"[{tp.species}] {n_ref - st.n_reference_hit} / {n_ref} 个参考蛋白"
                f"在该物种中无满足阈值的命中。")

    members = (pd.concat(parts, ignore_index=True) if parts else empty_members())

    # --- 3. 排名（跨物种合并后重算，保证组内口径一致）-------------------
    if len(members):
        members = add_reference_rank(members)

    # --- 4. 汇总 -------------------------------------------------------
    rp_count = int((cfg.reverse_db_metadata or {}).get("protein_count") or 0)
    summary = build_family_summary(
        members, ref_total=n_ref, family_name=p.family_name,
        reference_proteome_count=rp_count)

    # --- 5. 落盘 -------------------------------------------------------
    files: dict[str, Path] = {}
    files["members"] = write_tsv(members, out_dir / OUT_FILES["members"])
    files["summary"] = write_tsv(summary, out_dir / OUT_FILES["summary"])

    # 每物种一份 FASTA（任务书第六节「每个物种的同源蛋白 FASTA」）
    by_species_dir = out_dir / "by_species"
    by_species_dir.mkdir(parents=True, exist_ok=True)
    all_seq_ids: list[str] = []
    for tp in cfg.targets:
        ids = (members.loc[members["Species"] == tp.species, "Protein_ID"]
               .drop_duplicates().tolist() if len(members) else [])
        dst = by_species_dir / f"{safe_tag(tp.species)}.family.fasta"
        n_req, n_out = subset_fasta(tp.path, ids, dst)
        if n_out != n_req:
            warnings.append(
                f"[{tp.species}] 抽出候选序列 {n_out} / 请求 {n_req}："
                f"有 {n_req - n_out} 个 ID 在目标蛋白组里找不到（不应发生）。")
        files[f"fasta_{tp.species}"] = dst
        all_seq_ids.append(str(dst))

    # 合并 FASTA：多物种时逐个追加，ID 冲突要告警（不自动改名）
    merged = out_dir / OUT_FILES["fasta"]
    n_merged, conflicts = _merge_fasta([Path(x) for x in all_seq_ids], merged)
    files["fasta"] = merged
    if conflicts:
        preview = "、".join(conflicts[:5])
        warnings.append(
            f"合并 FASTA 中有 {len(conflicts)} 个 ID 在多个物种里重复出现，"
            f"合并文件里会出现同名记录（前几个：{preview}）。"
            f"按物种取序列请用 by_species/ 下的文件。")

    # --- 6. 报告 -------------------------------------------------------
    elapsed = time.perf_counter() - t0
    report = family_report.build_report(
        version=__version__, cfg=cfg, n_ref=n_ref, ref_ids=ref_ids,
        per_species=per_species, members=members, summary=summary,
        elapsed=elapsed, warnings=warnings,
    )
    files["report_json"], files["report_html"] = family_report.write(report, out_dir)

    return FamilySearchOutput(
        ok=True, members=members, summary=summary, report=report, files=files)


def _merge_fasta(paths: Iterable[Path], dst: Path) -> tuple[int, list[str]]:
    """按顺序拼接多个 FASTA，返回 `(记录数, 重复 ID 列表)`。"""
    n = 0
    seen: set[str] = set()
    conflicts: list[str] = []
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for src in paths:
            if not Path(src).is_file():
                continue
            with open(src, "r", encoding="utf-8", errors="replace") as fin:
                for line in fin:
                    if line.startswith(">"):
                        n += 1
                        hid = line[1:].split(None, 1)[0] if len(line) > 1 else ""
                        if hid in seen:
                            conflicts.append(hid)
                        seen.add(hid)
                    fout.write(line if line.endswith("\n") else line + "\n")
    return n, conflicts


__all__ = [
    "UNIFIED_COLUMNS", "EXTRA_COLUMNS", "RBH_COLUMNS", "METHOD", "HOMOLOGY_CLASS", "OUT_FILES",
    "FamilySearchParams", "ReverseSearchParams", "TargetProteome", "FamilySearchConfig",
    "FamilySearchOutput", "SpeciesSearch", "empty_members",
    "load_mapping", "dedup_pairs", "apply_thresholds", "limit_retained_hits",
    "add_reference_rank",
    "best_reference_per_gene", "reverse_validated_forward", "select_reverse_best",
    "reverse_quality_passed", "reverse_best_map", "classify_relation", "apply_rbh_status",
    "to_unified", "build_summary", "run_sequence_search",
]

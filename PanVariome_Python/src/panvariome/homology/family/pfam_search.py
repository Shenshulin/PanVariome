"""Mode B2 · 基于 Pfam HMM 结构域的基因家族检索。

与 B1（序列检索）的区别，不在工具而在**证据类型**
--------------------------------------------------
| | B1 `family-sequence` | B2 `family-pfam` |
|---|---|---|
| 输入 | 家族成员序列 | Pfam HMM 模型 |
| 工具 | `blastp` | `hmmsearch` |
| 判据 | 序列相似性（identity / coverage / E-value） | 结构域存在性（profile HMM 打分） |
| 能发现 | 整体相似的蛋白 | **只有结构域相似、全长已分化**的蛋白 |

最后一行是 B2 存在的理由：一个蛋白可能只剩激酶域的催化核心，全长早已和参考
家族不像了，BLAST 找不到，HMM 能。反过来，B2 找到一个 domain 不代表整个蛋白
是家族成员 —— 所以才有 `partial_domain` 这一级。

为什么不能与 B1 混为一种方法
--------------------------
任务书第九节第 6 条明确禁止。技术上也有硬理由：HMM 的对数几率分数与 BLAST
的 bitscore **不可比**（两者的空模型不同），合并排序会产生「HMM 命中排在
BLAST 命中前面」这种无意义的结论。本模块的 `Method` 恒为 `pfam_hmm`，与
B1 的 `blastp_family` 严格分开，汇总层也只按方法分组。

统一字段怎么对齐
----------------
任务书第五节要求三种模式列能拼起来，所以前 13 列与 B1 完全同名同序：

| 统一字段 | B2 的取值 | 说明 |
|---|---|---|
| `Identity` | **空** | HMM 没有 identity。留空不编造（任务书第五节） |
| `Alignment_Length` | 最佳 domain 的比对长度 | 真实可算 |
| `Query_Coverage` | HMM 覆盖度 × 100 | 序列级（多 domain 并集 / 模型长度） |
| `Subject_Coverage` | 蛋白覆盖度 × 100 | 序列级（多 domain 并集 / 蛋白长度） |
| `E_value` / `Bit_Score` | 序列级 full E-value / score | HMMER 的 `full sequence` 列 |
| `Homology_Class` | `candidate` | 与 B1 同义：没有反向验证就不分级 |

Pfam 专属 5 列（任务书第六节）另加 `Evidence_Level` / `Significant`：
后者是**证据等级**，不是「成员资格」。把 `high_confidence` 当成「确认的家族
成员」会高估证据 —— 结构域在，不代表功能在。
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

import pandas as pd

from panvariome import __version__
from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_tsv
from panvariome.homology.fasta import check_fasta, safe_tag, subset_fasta
from panvariome.integrations import hmmer

from . import domtblout as D
from .domain_filter import (
    GA_AUTO, GA_IGNORE, GA_REQUIRE, LEVEL_HIGH, LEVEL_LOW, LEVEL_PARTIAL,
    LEVELS, PfamParams, classify, level_counts,
)
from .hmm_model import HmmModel, parse_hmm_file, validate_hmm
from .sequence_search import (
    UNIFIED_COLUMNS, TargetProteome, load_mapping,
)

#: 本模式的 `Method`（三种模式不共用，任务书第九节第 6 条）
METHOD = "pfam_hmm"

#: 与 B1 同义：没有反向验证，成员一律是候选
HOMOLOGY_CLASS = "candidate"

#: B2 专属列（任务书第六节「Pfam 模式额外输出」+ 证据等级）
PFAM_COLUMNS: tuple[str, ...] = (
    "Pfam_ID", "Domain_Start", "Domain_End", "Domain_Evalue", "Domain_Coverage",
)

#: 额外诊断列（不属于任务书要求，但让结果能直接用）
EXTRA_COLUMNS: tuple[str, ...] = ("Evidence_Level", "Significant")

#: domain 级输出列
DOMAIN_COLUMNS: tuple[str, ...] = (
    "Species", "Protein_ID", "Gene_ID", "Transcript_ID",
    "Pfam_ID", "Model_Name", "Model_Length", "Protein_Length",
    "Domain_Index", "Domain_Of",
    "Domain_Start", "Domain_End", "HMM_Start", "HMM_End",
    "Domain_Evalue", "Domain_CEvalue", "Domain_Bit_Score",
    "Domain_Coverage", "Protein_Coverage", "HMM_Coverage",
    "HMM_Span", "Protein_Span", "Accuracy",
    "Evidence_Level", "Method",
)

OUT_FILES: dict[str, str] = {
    "members": "family_members.tsv",
    "domains": "domain_annotation.tsv",
    "fasta": "family_members.fasta",
    "summary": "family_summary.tsv",
    "report_json": "pfam_report.json",
    "report_html": "pfam_report.html",
}


def empty_members() -> pd.DataFrame:
    """列齐、类型正确的空表。"""
    dtypes: dict[str, object] = {
        "Species": object, "Gene_ID": object, "Transcript_ID": object,
        "Protein_ID": object, "Reference_ID": object, "Method": object,
        "Identity": "float64", "Alignment_Length": "int64",
        "Query_Coverage": "float64", "Subject_Coverage": "float64",
        "E_value": "float64", "Bit_Score": "float64", "Homology_Class": object,
        "Pfam_ID": object, "Domain_Start": "Int64", "Domain_End": "Int64",
        "Domain_Evalue": "float64", "Domain_Coverage": "float64",
        "Evidence_Level": object, "Significant": bool,
    }
    cols = list(UNIFIED_COLUMNS + PFAM_COLUMNS + EXTRA_COLUMNS)
    data: dict[str, pd.Series] = {}
    for c in cols:
        dt = dtypes.get(c, object)
        data[c] = pd.Series(dtype=dt)  # type: ignore[arg-type]
    return pd.DataFrame(data, columns=cols)


@dataclass(slots=True)
class PfamSearchConfig:
    """一次 B2 检索的输入。`models` 可多个（每个 .hmm 文件可含多个模型）。"""

    models: list[Path]
    targets: list[TargetProteome]
    out_dir: Path
    params: PfamParams = field(default_factory=PfamParams)
    extra_tools: Sequence[Path | str] | None = None

    def __post_init__(self) -> None:
        self.models = [Path(m) for m in self.models]
        self.out_dir = Path(self.out_dir)
        self.targets = list(self.targets)
        if not self.models:
            raise PanVariomeError("至少需要一个 HMM 模型文件（--model）。")
        if not self.targets:
            raise PanVariomeError("至少需要一个目标蛋白组（--target）。")


@dataclass(slots=True)
class SearchRecord:
    """一个（模型文件 × 物种）的检索过程记录，进报告。"""

    model_file: str
    models: str
    species: str
    n_seq_hits: int = 0
    n_dom_hits: int = 0
    n_high: int = 0
    n_partial: int = 0
    n_low: int = 0
    ga_applied: bool = False
    seconds: float = 0.0
    run: dict[str, object] | None = None

    def as_dict(self) -> dict[str, object]:
        return {
            "model_file": self.model_file,
            "models": self.models,
            "species": self.species,
            "n_seq_hits": int(self.n_seq_hits),
            "n_domain_hits": int(self.n_dom_hits),
            "n_high_confidence": int(self.n_high),
            "n_partial_domain": int(self.n_partial),
            "n_low_confidence": int(self.n_low),
            "ga_applied": bool(self.ga_applied),
            "seconds": round(self.seconds, 3),
            "hmmer": self.run,
        }


@dataclass(slots=True)
class PfamSearchOutput:
    ok: bool
    members: pd.DataFrame = field(default_factory=empty_members)
    domains: pd.DataFrame = field(default_factory=pd.DataFrame)
    summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    report: dict[str, object] = field(default_factory=dict)
    files: dict[str, Path] = field(default_factory=dict)


# =============================================================================
# 最佳 domain
# =============================================================================


def best_domains(dom: pd.DataFrame) -> pd.DataFrame:
    """每个 `(target, query)` 取一条「最佳 domain」。

    排序口径：`dom_score` 降序 → `dom_i_evalue` 升序 → `dom_index` 升序。
    必须显式 —— 多 domain 蛋白里两个 domain
    同分很常见（重复域），靠输入顺序会让同一份数据选出差不同的那条。

    返回表的列加 `best_` 前缀，避免与序列级同名列（`hmm_coverage` 等）冲突。
    """
    if len(dom) == 0:
        return pd.DataFrame(columns=["target_name", "query_name"])
    d = dom.copy()
    for c in ("dom_score", "dom_i_evalue", "dom_index"):
        if c not in d.columns:
            d[c] = 0.0 if c != "dom_i_evalue" else float("inf")
    d = d.sort_values(
        ["target_name", "query_name", "dom_score", "dom_i_evalue", "dom_index"],
        ascending=[True, True, False, True, True], kind="mergesort")
    best = d.drop_duplicates(subset=["target_name", "query_name"], keep="first")
    ren = {
        "dom_score": "best_dom_score", "dom_i_evalue": "best_dom_i_evalue",
        "dom_c_evalue": "best_dom_c_evalue",
        "hmm_coverage": "best_hmm_coverage",
        "protein_coverage": "best_protein_coverage",
        "hmm_span": "best_hmm_span", "protein_span": "best_protein_span",
        "hmm_from": "best_hmm_from", "hmm_to": "best_hmm_to",
        "ali_from": "best_ali_from", "ali_to": "best_ali_to",
        "dom_index": "best_dom_index", "dom_of": "best_dom_of",
        "dom_accuracy": "best_dom_accuracy",
    }
    keep = ["target_name", "query_name"] + [c for c in ren if c in best.columns]
    out = best[keep].rename(columns=ren)
    return out.reset_index(drop=True)


def _fmt_evalue(s: pd.Series) -> pd.Series:
    """E-value 规范到 3 位有效数字（与 B1 同口径，见 sequence_search 的说明）。"""
    out = s.map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v)
    return out.astype("float64")


def to_unified(
    seq_hits: pd.DataFrame,
    dom: pd.DataFrame,
    *,
    species: str,
    model_accessions: dict[str, str] | None = None,
    mapping: dict[str, tuple[str, str]] | None = None,
) -> pd.DataFrame:
    """序列级命中 + 最佳 domain → 统一字段 + Pfam 专属列。"""
    if len(seq_hits) == 0:
        return empty_members()

    acc = model_accessions or {}
    mp = mapping or {}
    best = best_domains(dom)
    base = seq_hits.copy()
    if len(best):
        base = base.merge(best, on=["target_name", "query_name"], how="left")
    else:
        for c in ("best_ali_from", "best_ali_to", "best_dom_i_evalue",
                  "best_hmm_coverage", "best_protein_span", "best_dom_score"):
            base[c] = pd.NA

    def num(col: str) -> pd.Series:
        if col not in base.columns:
            return pd.Series(float("nan"), index=base.index)
        return pd.to_numeric(base[col], errors="coerce")

    out = pd.DataFrame({
        "Species": species,
        "Protein_ID": base["target_name"].astype(str),
        "Reference_ID": base["query_name"].astype(str),
        "Method": METHOD,
        # HMM 没有序列 identity。留空而不是拿 coverage 顶替 —— 两者含义不同。
        "Identity": float("nan"),
        "Alignment_Length": num("best_protein_span").fillna(0).astype("int64"),
        "Query_Coverage": (num("hmm_coverage") * 100.0).round(2),
        "Subject_Coverage": (num("protein_coverage") * 100.0).round(2),
        "E_value": _fmt_evalue(num("full_evalue")),
        "Bit_Score": num("full_score").round(1),
        "Homology_Class": HOMOLOGY_CLASS,
        "Pfam_ID": [acc.get(str(q), "") for q in base["query_name"]],
        "Domain_Start": num("best_ali_from").round(0).astype("Int64"),
        "Domain_End": num("best_ali_to").round(0).astype("Int64"),
        "Domain_Evalue": _fmt_evalue(num("best_dom_i_evalue")),
        "Domain_Coverage": (num("best_hmm_coverage") * 100.0).round(2),
        "Evidence_Level": base.get("evidence_level"),
        "Significant": base.get("significant"),
    })

    genes: list[str] = []
    tx: list[str] = []
    for pid in out["Protein_ID"]:
        g, t = mp.get(pid, ("", ""))
        genes.append(g)
        tx.append(t)
    out["Gene_ID"] = genes
    out["Transcript_ID"] = tx

    out = out.sort_values(
        ["Species", "Reference_ID", "Evidence_Level", "Bit_Score", "Protein_ID"],
        ascending=[True, True, True, False, True], kind="mergesort")
    return out.reset_index(drop=True)[
        list(UNIFIED_COLUMNS + PFAM_COLUMNS + EXTRA_COLUMNS)]


def to_domain_table(
    dom: pd.DataFrame,
    seq_evidence: pd.DataFrame,
    *,
    species: str,
    model_accessions: dict[str, str] | None = None,
    mapping: dict[str, tuple[str, str]] | None = None,
) -> pd.DataFrame:
    """domain 级输出表（任务书 B2 第 6 步「记录结构域位置」）。

    `Evidence_Level` 来自序列级判定（domain 本身不分级）—— 一个 domain 的
    证据强度取决于它所在序列的整体判定，单看 domain 分数会高估片段命中。
    """
    if len(dom) == 0:
        return pd.DataFrame(columns=list(DOMAIN_COLUMNS))

    acc = model_accessions or {}
    mp = mapping or {}
    ev = {}
    if len(seq_evidence) and "evidence_level" in seq_evidence.columns:
        for t, q, lv in zip(seq_evidence["target_name"].astype(str),
                            seq_evidence["query_name"].astype(str),
                            seq_evidence["evidence_level"]):
            ev[(t, q)] = lv

    rows: list[dict[str, object]] = []
    for d in dom.itertuples(index=False):
        tgt = str(getattr(d, "target_name"))
        qry = str(getattr(d, "query_name"))
        g, tx = mp.get(tgt, ("", ""))
        rows.append({
            "Species": species,
            "Protein_ID": tgt,
            "Gene_ID": g,
            "Transcript_ID": tx,
            "Pfam_ID": acc.get(qry, ""),
            "Model_Name": qry,
            "Model_Length": getattr(d, "qlen", pd.NA),
            "Protein_Length": getattr(d, "tlen", pd.NA),
            "Domain_Index": getattr(d, "dom_index", pd.NA),
            "Domain_Of": getattr(d, "dom_of", pd.NA),
            "Domain_Start": getattr(d, "ali_from", pd.NA),
            "Domain_End": getattr(d, "ali_to", pd.NA),
            "HMM_Start": getattr(d, "hmm_from", pd.NA),
            "HMM_End": getattr(d, "hmm_to", pd.NA),
            "Domain_Evalue": getattr(d, "dom_i_evalue", pd.NA),
            "Domain_CEvalue": getattr(d, "dom_c_evalue", pd.NA),
            "Domain_Bit_Score": getattr(d, "dom_score", pd.NA),
            "Domain_Coverage": getattr(d, "hmm_coverage", pd.NA),
            "Protein_Coverage": getattr(d, "protein_coverage", pd.NA),
            "HMM_Coverage": getattr(d, "hmm_coverage", pd.NA),
            "HMM_Span": getattr(d, "hmm_span", pd.NA),
            "Protein_Span": getattr(d, "protein_span", pd.NA),
            "Accuracy": getattr(d, "dom_accuracy", pd.NA),
            "Evidence_Level": ev.get((tgt, qry), ""),
            "Method": METHOD,
        })
    out = pd.DataFrame(rows, columns=list(DOMAIN_COLUMNS))
    for c in ("Domain_Coverage", "Protein_Coverage", "HMM_Coverage"):
        out[c] = pd.to_numeric(out[c], errors="coerce").round(4)
    for c in ("Domain_Evalue", "Domain_CEvalue"):
        out[c] = _fmt_evalue(pd.to_numeric(out[c], errors="coerce"))
    for c in ("Domain_Bit_Score",):
        out[c] = pd.to_numeric(out[c], errors="coerce").round(1)
    return out.sort_values(
        ["Species", "Model_Name", "Domain_Bit_Score", "Protein_ID"],
        ascending=[True, True, False, True], kind="mergesort").reset_index(drop=True)


def build_summary(members: pd.DataFrame, *, n_models: int,
                  family_name: str = "pfam_family") -> pd.DataFrame:
    """按 `(物种, 模型)` 汇总 —— B2 的家族就是模型，不能把所有模型混成一行。"""
    cols = ["Species", "Family", "Model", "Pfam_ID", "N_Members",
            "N_Unique_Proteins", "N_High_Confidence", "N_Partial_Domain",
            "N_Low_Confidence", "Mean_HMM_Coverage", "Mean_Protein_Coverage",
            "Mean_Bit_Score"]
    if len(members) == 0:
        return pd.DataFrame(columns=cols)

    rows: list[dict[str, object]] = []
    for (spc, model), grp in members.groupby(["Species", "Reference_ID"], sort=True):
        vc = grp["Evidence_Level"].value_counts() if "Evidence_Level" in grp else {}
        rows.append({
            "Species": spc,
            "Family": family_name,
            "Model": model,
            "Pfam_ID": str(grp["Pfam_ID"].iat[0]) if "Pfam_ID" in grp else "",
            "N_Members": int(len(grp)),
            "N_Unique_Proteins": int(grp["Protein_ID"].nunique()),
            "N_High_Confidence": int(vc.get(LEVEL_HIGH, 0)),
            "N_Partial_Domain": int(vc.get(LEVEL_PARTIAL, 0)),
            "N_Low_Confidence": int(vc.get(LEVEL_LOW, 0)),
            "Mean_HMM_Coverage": _mean(grp, "Query_Coverage"),
            "Mean_Protein_Coverage": _mean(grp, "Subject_Coverage"),
            "Mean_Bit_Score": _mean(grp, "Bit_Score"),
        })
    return pd.DataFrame(rows, columns=cols)


def _mean(df: pd.DataFrame, col: str) -> object:
    if col not in df.columns:
        return ""
    v = pd.to_numeric(df[col], errors="coerce")
    return round(float(v.mean()), 2) if v.notna().any() else ""


# =============================================================================
# GA 策略
# =============================================================================


def decide_cut_ga(models: list[HmmModel], policy: str,
                  label: str) -> tuple[bool, list[str]]:
    """决定这个 HMM 文件能不能用 `--cut_ga`，返回 `(用不用, 告警)`。

    `-E/--domE` 与 `--cut_ga` 互斥，只能二选一。混合模型（部分有 GA）无法
    整体启用 GA —— HMMER 遇到没 GA 的模型会直接报错。
    """
    warns: list[str] = []
    if not models:
        return False, [f"{label} 里没有模型"]

    n_ga = sum(1 for m in models if m.has_ga)
    if policy == GA_IGNORE:
        return False, warns
    if policy == GA_REQUIRE:
        if n_ga != len(models):
            raise PanVariomeError(
                f"{label} 有 {len(models) - n_ga} 个模型没有 GA 阈值，"
                f"但 ga_policy=require。请改用 ga_policy=auto，或换用带 GA 的 Pfam 模型。")
        return True, warns
    # auto
    if n_ga == len(models):
        return True, warns
    if n_ga == 0:
        warns.append(
            f"{label} 的模型都没有 GA 阈值（自建模型常见），改用 -E/--domE 阈值。"
            f"Pfam 官方模型一般带 GA；自建模型没有 GA 属正常。")
    else:
        warns.append(
            f"{label} 只有 {n_ga} / {len(models)} 个模型带 GA，"
            f"无法整体使用 --cut_ga，已退回 -E/--domE 阈值。"
            f"如需按 GA 筛选，请把带 GA 的模型单独放一个文件。")
    return False, warns


# =============================================================================
# 主流程
# =============================================================================


def run_pfam_search(cfg: PfamSearchConfig) -> PfamSearchOutput:
    """执行一次 B2 家族检索（多模型 × 多物种）。"""
    from . import pfam_report

    t0 = time.perf_counter()
    p = cfg.params
    out_dir = cfg.out_dir
    workdir = out_dir / "work"
    for d in (out_dir, workdir, workdir / "hmm", workdir / "logs"):
        d.mkdir(parents=True, exist_ok=True)

    warnings: list[str] = []

    # --- 1. 模型校验 + GA 决策 ------------------------------------------
    model_sets: list[tuple[Path, list[HmmModel], bool]] = []
    seen_models: dict[str, str] = {}
    for mf in cfg.models:
        ok, errs, warns = validate_hmm(
            mf, require_ga=(p.ga_policy == GA_REQUIRE))
        if not ok:
            raise PanVariomeError(
                f"HMM 模型校验失败：{mf.name}\n  " + "\n  ".join(errs))
        warnings.extend(warns)
        res = parse_hmm_file(mf)
        for m in res.models:
            if m.name in seen_models:
                warnings.append(
                    f"模型名 {m.name} 在 {seen_models[m.name]} 与 {mf.name} 中重复。"
                    f"两份结果会混在同一行汇总里；建议合并 HMM 文件后只跑一次。")
            seen_models[m.name] = mf.name
        cut_ga, w = decide_cut_ga(res.models, p.ga_policy, mf.name)
        warnings.extend(w)
        model_sets.append((mf, res.models, cut_ga))

    model_accessions: dict[str, str] = {}
    model_lengths: dict[str, int] = {}
    for _, models, _ in model_sets:
        for m in models:
            model_accessions.setdefault(m.name, m.accession)
            model_lengths.setdefault(m.name, m.length)

    # --- 2. 目标校验 -----------------------------------------------------
    seen_spc: set[str] = set()
    for tp in cfg.targets:
        if tp.species in seen_spc:
            raise PanVariomeError(
                f"目标物种名重复：{tp.species}。多个物种必须有唯一名称"
                f"（用 `--target 名称=路径` 指定）。")
        seen_spc.add(tp.species)
        check_fasta(tp.path, label=f"目标蛋白组 [{tp.species}]")

    # --- 3. 逐（模型文件 × 物种）检索 -------------------------------------
    parts: list[pd.DataFrame] = []
    dom_parts: list[pd.DataFrame] = []
    records: list[SearchRecord] = []
    n_total = len(model_sets) * len(cfg.targets)
    done = 0
    for mf, models, cut_ga in model_sets:
        mlabel = ",".join(m.name for m in models) or mf.name
        for tp in cfg.targets:
            done += 1
            tag = f"{safe_tag(mf.stem)}__{safe_tag(tp.species)}"
            run = hmmer.run_hmmsearch(
                mf, tp.path, workdir / "hmm", name=tag,
                cut_ga=cut_ga,
                evalue=p.report_evalue, dom_evalue=p.report_dom_evalue,
                threads=p.threads, timeout=p.timeout, extra=cfg.extra_tools,
            )
            tp_res = D.parse_tblout(run.tbl_path)
            dp_res = D.parse_domtblout(run.dom_path)
            for r in (tp_res, dp_res):
                if r.errors:
                    warnings.extend(f"[{tp.species}] {e}" for e in r.errors)

            hits = D.build_sequence_hits(
                tp_res.table, dp_res.table, model_lengths=model_lengths)
            hits = classify(hits, p, ga_applied=cut_ga)
            counts = level_counts(hits)

            rec = SearchRecord(
                model_file=str(mf), models=mlabel, species=tp.species,
                n_seq_hits=int(len(hits)), n_dom_hits=dp_res.n_rows,
                n_high=counts[LEVEL_HIGH], n_partial=counts[LEVEL_PARTIAL],
                n_low=counts[LEVEL_LOW], ga_applied=cut_ga, seconds=run.seconds,
                run=run.as_dict(),
            )
            records.append(rec)

            if len(hits):
                parts.append(hits.assign(species=tp.species, model_file=str(mf)))
            if dp_res.n_rows:
                # 必须在这里补 span/coverage：`aggregate_domains()` 内部算的是
                # 副本，原始 domain 表并不带这四列。下游 `best_domains()` 与
                # `to_domain_table()` 都直接用这个表，缺列会让 Domain_Coverage
                # 静默变成 NaN（看起来像「没算出来」，实际是「没传进去」）。
                dom_parts.append(D.add_domain_coverage(dp_res.table).assign(
                    species=tp.species, model_file=str(mf)))

            if len(hits) == 0:
                warnings.append(
                    f"[{tp.species} × {mlabel}] 零命中。若预期有成员，"
                    f"检查蛋白组是否含该结构域、模型是否适用于该物种。")

    seq_all = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    dom_all = pd.concat(dom_parts, ignore_index=True) if dom_parts else pd.DataFrame()

    # --- 4. 统一字段 -----------------------------------------------------
    member_parts: list[pd.DataFrame] = []
    domain_parts: list[pd.DataFrame] = []
    for spc in [tp.species for tp in cfg.targets]:
        tp = next(t for t in cfg.targets if t.species == spc)
        mapping = load_mapping(tp.mapping) if tp.mapping else None
        s = seq_all[seq_all["species"] == spc] if len(seq_all) else seq_all
        dd = dom_all[dom_all["species"] == spc] if len(dom_all) else dom_all
        m = to_unified(s, dd, species=spc, model_accessions=model_accessions,
                       mapping=mapping)
        if len(m):
            member_parts.append(m)
        dt = to_domain_table(dd, s, species=spc, model_accessions=model_accessions,
                             mapping=mapping)
        if len(dt):
            domain_parts.append(dt)

    members = (pd.concat(member_parts, ignore_index=True)
               if member_parts else empty_members())
    domains = (pd.concat(domain_parts, ignore_index=True)
               if domain_parts else pd.DataFrame(columns=list(DOMAIN_COLUMNS)))

    summary = build_summary(members, n_models=len(model_lengths),
                            family_name=p.family_name)

    # --- 5. 落盘 ---------------------------------------------------------
    files: dict[str, Path] = {}
    files["members"] = write_tsv(members, out_dir / OUT_FILES["members"])
    files["domains"] = write_tsv(domains, out_dir / OUT_FILES["domains"])
    files["summary"] = write_tsv(summary, out_dir / OUT_FILES["summary"])

    by_species = out_dir / "by_species"
    by_species.mkdir(parents=True, exist_ok=True)
    member_fastas: list[Path] = []
    for tp in cfg.targets:
        ids = (members.loc[members["Species"] == tp.species, "Protein_ID"]
               .drop_duplicates().tolist() if len(members) else [])
        dst = by_species / f"{safe_tag(tp.species)}.family.fasta"
        n_req, n_out = subset_fasta(tp.path, ids, dst)
        if n_out != n_req:
            warnings.append(
                f"[{tp.species}] 抽出候选序列 {n_out} / 请求 {n_req}："
                f"有 {n_req - n_out} 个 ID 在蛋白组里找不到（不应发生）。")
        files[f"fasta_{tp.species}"] = dst
        member_fastas.append(dst)

    merged = out_dir / OUT_FILES["fasta"]
    _, conflicts = _merge_fasta(member_fastas, merged)
    files["fasta"] = merged
    if conflicts:
        warnings.append(
            f"合并 FASTA 中有 {len(conflicts)} 个 ID 在多物种里重复，"
            f"按物种取序列请用 by_species/ 下的文件。")

    # --- 6. 报告 ---------------------------------------------------------
    elapsed = time.perf_counter() - t0
    report = pfam_report.build_report(
        version=__version__, cfg=cfg, model_sets=model_sets,
        model_accessions=model_accessions, records=records,
        members=members, domains=domains, summary=summary,
        elapsed=elapsed, warnings=warnings,
    )
    files["report_json"], files["report_html"] = pfam_report.write(report, out_dir)

    return PfamSearchOutput(
        ok=True, members=members, domains=domains, summary=summary,
        report=report, files=files)


def _merge_fasta(paths: Iterable[Path], dst: Path) -> tuple[int, list[str]]:
    """按顺序拼接 FASTA，返回 `(记录数, 重复 ID 列表)`。"""
    n = 0
    seen: set[str] = set()
    conflicts: list[str] = []
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for src in paths:
            src = Path(src)
            if not src.is_file():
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
    "METHOD", "HOMOLOGY_CLASS", "PFAM_COLUMNS", "EXTRA_COLUMNS",
    "DOMAIN_COLUMNS", "OUT_FILES", "PfamSearchConfig", "PfamSearchOutput",
    "SearchRecord", "empty_members", "best_domains", "to_unified",
    "to_domain_table", "build_summary", "decide_cut_ga", "run_pfam_search",
]

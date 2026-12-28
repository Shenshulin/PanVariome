"""Module B（同源鉴定）的服务层。

和 `services.py` 一样：**不 import Qt**，只做「简单参数 → 简单数据」，
方便脱离显示器单测。所有计算都调既有 Core，不在这里重写任何算法。

返回值统一成同一个形状，让四个工作流页面共用一套结果渲染：

```
{
  "summary": [(标签, 值, 语义), ...],   # 语义 ∈ {"", "ok", "warn", "bad"}
  "rows": DataFrame | None,             # 预览表（已截断）
  "n_rows": int,                        # 真实总行数
  "files": {别名: Path},                # 产物清单
  "out_dir": Path,
  "warnings": [str],
}
```
"""

from __future__ import annotations

import logging
import os
import subprocess
from pathlib import Path
from typing import Any

import pandas as pd

from panvariome.core.exceptions import ExternalToolError, PanVariomeError

logger = logging.getLogger(__name__)

#: 示例数据集目录（打包后随程序发布，只读）
#:
#: 三种形态下位置不同：开发=工程根；ONEDIR=`_internal/`；ONEFILE=临时解包目录。
#: 统一走 `apppaths.resource_path()`，不自己拼 `__file__` 的相对层级 ——
#: 后者在 PyInstaller 里层级会变，是打包后「示例按钮点不动」的典型原因。
from panvariome.core import apppaths

EXAMPLE_DIR = apppaths.resource_path("data", "examples", "module_b")

#: 预览表最多渲染多少行（真实行数另存 `n_rows`）
PREVIEW_ROWS = 500


# =============================================================================
# 通用小工具
# =============================================================================
EXAMPLE_PATHS = {
    "gff": EXAMPLE_DIR / "example.gff3",
    "pep": EXAMPLE_DIR / "example.proteins.fasta",
    "family_ref": EXAMPLE_DIR / "reference" / "family_reference.fasta",
    "hmm": EXAMPLE_DIR / "reference" / "Pkinase.hmm",
}


def example_available() -> bool:
    """示例数据是否齐全（缺文件时 GUI 要把按钮置灰，而不是点了报错）。"""
    return all(p.is_file() for p in EXAMPLE_PATHS.values())


def load_example_paths() -> dict[str, str]:
    """返回示例数据路径（给界面填输入框用）。"""
    missing = [k for k, p in EXAMPLE_PATHS.items() if not p.is_file()]
    if missing:
        raise PanVariomeError(f"示例数据不完整，缺少：{', '.join(missing)}")
    return {k: str(p) for k, p in EXAMPLE_PATHS.items()}


def open_dir(path: str | Path) -> None:
    """在系统文件管理器里打开目录。"""
    p = Path(path)
    if not p.exists():
        raise PanVariomeError(f"目录不存在：{p}")
    if os.name == "nt":
        os.startfile(str(p))  # noqa: S606 - Windows 专用，符合预期
    elif sys_platform() == "darwin":
        subprocess.run(["open", str(p)], check=False)
    else:
        subprocess.run(["xdg-open", str(p)], check=False)


def sys_platform() -> str:
    import sys

    return sys.platform


def _require_file(path: str | Path | None, label: str) -> Path:
    if not path:
        raise PanVariomeError(f"请先选择{label}。")
    p = Path(path)
    if not p.is_file():
        raise PanVariomeError(f"{label}不存在：{p}")
    if p.stat().st_size == 0:
        raise PanVariomeError(f"{label}是空文件：{p}")
    return p


def _require_out(path: str | Path | None, label: str = "输出目录") -> Path:
    if not path:
        raise PanVariomeError(f"请先选择{label}。")
    p = Path(path)
    try:
        p.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise PanVariomeError(f"{label}无法创建：{p}（{exc}）") from exc
    if not os.access(p, os.W_OK):
        raise PanVariomeError(f"{label}不可写：{p}")
    return p


def _collect_files(out_dir: Path) -> dict[str, Path]:
    """列出产物文件（跳过 work/ 中间目录），按名称排序。"""
    out: dict[str, Path] = {}
    for p in sorted(out_dir.iterdir()):
        if p.is_file():
            out[p.name] = p
    return out


def _preview(df: pd.DataFrame | None, cols: list[str] | None = None) -> tuple[pd.DataFrame | None, int]:
    """截断预览表；返回 (预览, 真实行数)。"""
    if df is None or len(df) == 0:
        return None, 0
    n = len(df)
    view = df if cols is None else df[[c for c in cols if c in df.columns]]
    return view.head(PREVIEW_ROWS), n


def _run_guarded(fn: Any, *a: Any, **kw: Any) -> Any:
    """统一把外部工具异常翻译成可读提示。"""
    try:
        return fn(*a, **kw)
    except ExternalToolError as exc:
        raise PanVariomeError(f"外部工具失败：{exc.detail()}") from exc


# =============================================================================
# C1 蛋白清洗
# =============================================================================
def run_clean_task(
    ctx: Any,
    *,
    pep: str,
    gff: str,
    out_dir: str,
    species: str = "",
    keep_internal: bool = False,
) -> dict[str, Any]:
    """每个基因保留最长蛋白转录本，输出纯净蛋白组与对账表。"""
    from panvariome.homology.workflow import CleanConfig, run_clean

    pep_p = _require_file(pep, "蛋白 FASTA")
    gff_p = _require_file(gff, "GFF3 注释")
    out_p = _require_out(out_dir)

    ctx.step(0, 1, "解析注释与蛋白…")
    ctx.note(f"蛋白：{pep_p.name}；注释：{gff_p.name}")

    res = run_clean(CleanConfig(pep=pep_p, gff=gff_p, out_dir=out_p,
                                species=species or None,
                                keep_internal=keep_internal))
    if not res.ok:
        raise PanVariomeError(res.error or "清洗失败")
    ctx.step(1, 1, "清洗完成")

    rep = res.report or {}
    ann = rep.get("annotation") or {}
    pro = rep.get("proteins") or {}
    mat = rep.get("matching") or {}
    sel = rep.get("selection") or {}
    st = res.stats

    warnings: list[str] = []
    if mat.get("mode") == "none":
        warnings.append("PEP 与 GFF3 的 ID 对不上：请确认两个文件来自同一套注释发布")
    if st.get("n_abnormal"):
        warnings.append(f"{st['n_abnormal']} 条序列异常（见 abnormal_sequences.tsv）")
    if st.get("n_tie_broken"):
        warnings.append(f"{st['n_tie_broken']} 个基因存在长度并列，已按 ID 码位序选取")

    try:
        mapping = pd.read_csv(res.files["mapping"], sep="\t")
    except Exception:  # noqa: BLE001
        mapping = None
    rows, n_rows = _preview(mapping, ["Gene_ID", "Transcript_ID", "Protein_Length",
                                      "N_Candidates", "Tie_Broken", "N_CDS"])

    summary = [
        ("基因 / 转录本", f"{ann.get('n_genes', '?')} / {ann.get('n_transcripts', '?')}", ""),
        ("蛋白 / 残基", f"{pro.get('n_records', '?')} 条 / {int(pro.get('total_residues') or 0):,} aa", ""),
        ("ID 匹配", f"{mat.get('mode', '?')}（命中 {mat.get('n_matched', 0)}）",
         "ok" if mat.get("mode") != "none" else "bad"),
        ("选出 / 落选", f"{sel.get('n_selected', 0)} / {sel.get('n_removed', 0)}", ""),
        ("未映射蛋白", f"{st.get('n_unmapped', 0)}", "warn" if st.get("n_unmapped") else "ok"),
        ("异常序列", f"{st.get('n_abnormal', 0)}", "warn" if st.get("n_abnormal") else "ok"),
        ("长度并列", f"{st.get('n_tie_broken', 0)} 个基因", "warn" if st.get("n_tie_broken") else "ok"),
    ]
    lengths: list[int] = []
    if mapping is not None and "Protein_Length" in mapping.columns:
        lengths = [int(x) for x in pd.to_numeric(
            mapping["Protein_Length"], errors="coerce").dropna()]

    return {
        "summary": summary,
        "rows": rows,
        "n_rows": n_rows,
        "files": dict(res.files),
        "out_dir": out_p,
        "warnings": warnings,
        # 画图用的原始量（不进界面表格）
        "extra": {"stats": dict(st), "lengths": lengths},
    }


# =============================================================================
# C3 序列家族（B1）
# =============================================================================
def run_family_seq_task(
    ctx: Any,
    *,
    ref: str,
    reference_proteome: str,
    target: str,
    out_dir: str,
    mapping: str = "",
    family_name: str = "family",
    evalue: float = 1e-5,
    max_target_seqs: int = 5000,
    threads: int = 2,
    min_identity: float = 0.0,
    min_qcov: float = 0.0,
    min_scov: float = 0.0,
    species: str = "Target",
) -> dict[str, Any]:
    """DIAMOND 正向检索 + Reference Proteome 反向搜索 + Strict RBH 分类。"""
    from panvariome.homology.family import (
        FamilySearchConfig, FamilySearchParams, TargetProteome, run_sequence_search,
    )

    ref_p = _require_file(ref, "家族参考 FASTA")
    rp_p = _require_file(reference_proteome, "Reference Proteome FASTA")
    tgt_p = _require_file(target, "目标蛋白组")
    map_p = Path(mapping) if mapping else None
    if map_p is not None and not map_p.is_file():
        raise PanVariomeError(f"映射表不存在：{map_p}")
    out_p = _require_out(out_dir)

    ctx.step(0, 2, "DIAMOND 正向 + 全蛋白组反向 + RBH 分类中…")
    cfg = FamilySearchConfig(
        reference=ref_p,
        reference_proteome=rp_p,
        targets=[TargetProteome(species or "Target", tgt_p, map_p)],
        out_dir=out_p,
        params=FamilySearchParams(
            evalue=evalue, max_target_seqs=max_target_seqs, threads=threads,
            min_identity=min_identity, min_qcov=min_qcov,
            min_scov=min_scov, family_name=family_name,
        ),
    )
    res = _run_guarded(run_sequence_search, cfg)
    if not res.ok:
        raise PanVariomeError("家族检索失败（详见输出目录的报告）")
    ctx.step(2, 2, "完成")

    members = res.members
    rows, n_rows = _preview(members, [
        "Gene_ID", "Protein_ID", "Reference_ID", "Identity", "Query_Coverage",
        "E_value", "Bit_Score", "Reference_Rank",
    ])
    rep = res.report or {}
    tot = rep.get("totals") or {}
    n_prot = int(members["Protein_ID"].nunique()) if len(members) else 0
    ref_hit = "—"
    if len(res.summary) and "N_Reference_Hit" in res.summary.columns:
        ref_hit = f"{int(res.summary['N_Reference_Hit'].sum())} / {int(tot.get('n_reference', 0))}"
    summary = [
        ("参考蛋白", str(tot.get("n_reference", "—")), ""),
        ("命中关系", f"{int(tot.get('n_members', len(members))):,}", ""),
        ("唯一成员蛋白", f"{int(tot.get('n_unique_proteins', n_prot)):,}", ""),
        ("命中参考", ref_hit, ""),
        ("阈值筛掉", f"{int(tot.get('n_filtered_by_threshold', 0) or 0):,}", ""),
        ("反向验证剔除", f"{int(tot.get('n_removed_by_reverse', 0) or 0):,}", ""),
    ]
    warnings = [
        "B1 采用家族级反向验证：反向最佳命中须属于参考序列；不是严格 RBH，"
        "不要当成直系同源。通过验证基因的旁系同源全部保留。"
    ]
    return {
        "summary": summary, "rows": rows, "n_rows": n_rows,
        "files": dict(res.files) or _collect_files(out_p),
        "out_dir": out_p, "warnings": warnings,
        "extra": {"members": members, "totals": dict(tot)},
    }


# =============================================================================
# C4 Pfam / HMM（B2）
# =============================================================================
def run_pfam_task(
    ctx: Any,
    *,
    hmm: str,
    target: str,
    out_dir: str,
    mapping: str = "",
    family_name: str = "pfam_family",
    ga_policy: str = "auto",
    full_evalue: float = 1e-5,
    dom_evalue: float = 1e-5,
    min_hmm_coverage: float = 0.7,
    threads: int = 2,
    species: str = "Target",
) -> dict[str, Any]:
    """hmmsearch + GA / 覆盖度分级。"""
    from panvariome.homology.family import TargetProteome
    from panvariome.homology.family.pfam_search import (
        PfamParams, PfamSearchConfig, run_pfam_search,
    )

    hmm_p = _require_file(hmm, "HMM 模型")
    tgt_p = _require_file(target, "目标蛋白组")
    map_p = Path(mapping) if mapping else None
    if map_p is not None and not map_p.is_file():
        raise PanVariomeError(f"映射表不存在：{map_p}")
    out_p = _require_out(out_dir)

    ctx.step(0, 2, "hmmsearch 中…")
    cfg = PfamSearchConfig(
        models=[hmm_p],
        targets=[TargetProteome(species or "Target", tgt_p, map_p)],
        out_dir=out_p,
        params=PfamParams(
            full_evalue=full_evalue, dom_evalue=dom_evalue,
            min_hmm_coverage=min_hmm_coverage, threads=threads,
            ga_policy=ga_policy, family_name=family_name,
        ),
    )
    res = _run_guarded(run_pfam_search, cfg)
    if not res.ok:
        raise PanVariomeError("Pfam 检索失败（详见输出目录的报告）")
    ctx.step(2, 2, "完成")

    members = res.members
    rows, n_rows = _preview(members, [
        "Gene_ID", "Protein_ID", "Pfam_ID", "E_value", "Domain_Evalue",
        "Domain_Coverage", "Domain_Start", "Domain_End", "Evidence_Level",
    ])
    rep = res.report or {}
    tot = rep.get("totals") or {}
    levels = {}
    if len(members) and "Evidence_Level" in members.columns:
        levels = members["Evidence_Level"].value_counts().to_dict()

    ga_applied = bool((rep.get("ga") or {}).get("applied_files"))
    summary = [
        ("序列级命中", f"{int(tot.get('n_seq_hits', len(members))):,}", ""),
        ("domain 行", f"{int(tot.get('n_dom_hits', len(res.domains))):,}", ""),
        ("high_confidence", f"{levels.get('high_confidence', 0):,}", "ok"),
        ("partial_domain", f"{levels.get('partial_domain', 0):,}", ""),
        ("low_confidence", f"{levels.get('low_confidence', 0):,}",
         "warn" if levels.get("low_confidence") else "ok"),
        ("GA 生效", "是" if ga_applied else "否（用 E-value）",
         "ok" if ga_applied else "warn"),
    ]
    warnings = []
    if not ga_applied:
        warnings.append("模型没有 GA 阈值，已回退到 E-value 判据")
    return {
        "summary": summary, "rows": rows, "n_rows": n_rows,
        "files": dict(res.files) or _collect_files(out_p),
        "out_dir": out_p, "warnings": warnings,
        "extra": {"members": members, "domains": res.domains,
                  "totals": dict(tot), "ga_applied": ga_applied},
    }


# =============================================================================
# C5 统一汇总
# =============================================================================
def run_summarize_task(
    ctx: Any,
    *,
    runs: list[tuple[str, str, str, str]],
    out_dir: str,
    family_name: str = "",
) -> dict[str, Any]:
    """两路产物 → 统一长表 + OG 衔接。

    `runs` 每项是 `(运行名, 目录, 物种名, 映射表或空串)`。
    """
    from panvariome.homology.summary import SourceSpec, SummaryConfig, run_summary

    specs: list[SourceSpec] = []
    seen: set[str] = set()
    for name, path, species, mapping in runs:
        nm = (name or "").strip()
        if not nm:
            raise PanVariomeError("每个运行都要有名字。")
        if nm in seen:
            raise PanVariomeError(f"运行名重复：{nm}")
        seen.add(nm)
        d = Path(path)
        if not d.is_dir():
            raise PanVariomeError(f"运行目录不存在：{d}")
        map_p = Path(mapping) if mapping else None
        if map_p is not None and not map_p.is_file():
            raise PanVariomeError(f"映射表不存在：{map_p}")
        specs.append(SourceSpec(name=nm, path=d, species=species or "", mapping=map_p))
    if not specs:
        raise PanVariomeError("请至少添加一个运行目录。")
    out_p = _require_out(out_dir)

    ctx.step(0, 2, "读取各路产物…")
    res = run_summary(SummaryConfig(
        runs=specs, out_dir=out_p,
        family_name=family_name or None,
    ))
    if not res.ok:
        raise PanVariomeError(res.error or "汇总失败")
    ctx.step(2, 2, "完成")

    rep = res.report or {}
    st = rep.get("totals") or {}
    og = rep.get("og_bridge") or {}
    unified = None
    f = res.files.get("unified") or res.files.get("results")
    if f is not None and Path(f).is_file():
        try:
            unified = pd.read_csv(f, sep="\t", nrows=PREVIEW_ROWS + 1)
        except Exception:  # noqa: BLE001
            unified = None
    rows, n_rows = _preview(unified)

    modes = st.get("n_by_mode") or {}
    n_og = int(og.get("n_members", 0) or 0)
    summary = [
        ("统一表行数", f"{int(st.get('n_rows', 0) or 0):,}", ""),
        ("物种数", str(st.get("n_species", "—")), ""),
        ("唯一蛋白", f"{int(st.get('n_unique_proteins', 0) or 0):,}", ""),
        ("家族数", f"{int(st.get('n_families', 0) or 0):,}", ""),
        ("OG 输入成员", f"{n_og:,}", ""),
    ]
    for mode, n in modes.items():
        summary.append((f"　{mode}", f"{int(n):,}", ""))

    warnings = ["两路保留各自 Method 与 Source_Mode，未合成统一置信度"]
    if og.get("members_excluded_modes"):
        warnings.append(f"OG members 已排除 {'/'.join(og['members_excluded_modes'])}")
    return {
        "summary": summary, "rows": rows, "n_rows": n_rows,
        "files": dict(res.files), "out_dir": out_p, "warnings": warnings,
        "extra": {"by_mode": dict(modes), "totals": dict(st), "og": dict(og)},
    }


# =============================================================================
# C6/C7 Phase 3：主入口（编排视图，保留四个原工作流）
# =============================================================================
def _mode_target_list(targets: str, targets_file: str) -> list:
    """界面里多行文本框与清单文件二选一/叠加，转成显式 TargetGenome 列表。"""
    from panvariome.homology.modes import load_targets, parse_target

    out: list = []
    if targets_file and str(targets_file).strip():
        p = Path(str(targets_file).strip())
        if not p.is_file():
            raise PanVariomeError(f"目标基因组清单不存在：{p}")
        out.extend(load_targets(p))
    for line in str(targets or "").splitlines():
        item = line.strip()
        if item and not item.startswith("#"):
            out.append(parse_target(item))
    if not out:
        raise PanVariomeError("请填写目标基因组（每行 Genome_ID=蛋白FASTA），或选择清单文件")
    return out


def _multi_paths(text: str, label: str) -> list[Path]:
    out: list[Path] = []
    for line in str(text or "").splitlines():
        item = line.strip()
        if item and not item.startswith("#"):
            out.append(_require_file(item, label))
    return out


def run_family_mode_task(
    ctx: Any,
    *,
    method: str,
    references: str = "",
    models: str = "",
    family_names: str = "",
    targets: str,
    targets_file: str = "",
    out_dir: str,
    evalue: float = 1e-5,
    max_target_seqs: int = 5000,
    threads: int = 2,
    min_identity: float = 0.0,
    min_qcov: float = 0.0,
    min_scov: float = 0.0,
    ga_policy: str = "auto",
    min_hmm_coverage: float = 0.7,
) -> dict[str, Any]:
    """Gene Family 主入口：家族参考（FASTA 或多 HMM）× 多基因组。"""
    from panvariome.homology.family.domain_filter import PfamParams
    from panvariome.homology.family.sequence_search import FamilySearchParams
    from panvariome.homology.modes import FamilyModeConfig, run_family_mode

    method = str(method).strip().lower()
    if method not in ("sequence", "pfam"):
        raise PanVariomeError(f"不支持的 Method：{method}（可用 sequence / pfam）")
    refs = (_multi_paths(references, "家族参考 FASTA")
            if method == "sequence" else _multi_paths(models, "HMM 模型"))
    if not refs:
        raise PanVariomeError(f"请至少选择一个{'参考 FASTA' if method == 'sequence' else 'HMM 模型'}")
    names = [x.strip() for x in str(family_names or "").splitlines() if x.strip()]
    out_p = _require_out(out_dir)
    tgts = _mode_target_list(targets, targets_file)
    n_steps = len(refs) * len(tgts) if method == "sequence" else len(tgts)
    ctx.step(0, n_steps, f"Gene Family 主入口：{n_steps} 次检索…")
    ctx.note(f"Method：{method}；家族/模型：{len(refs)}；目标：{len(tgts)}")

    params: Any
    if method == "sequence":
        params = FamilySearchParams(
            evalue=evalue, max_target_seqs=max_target_seqs, threads=threads,
            min_identity=min_identity, min_qcov=min_qcov, min_scov=min_scov)
    else:
        params = PfamParams(full_evalue=evalue, dom_evalue=evalue, threads=threads,
                            min_hmm_coverage=min_hmm_coverage, ga_policy=ga_policy)

    res = _run_guarded(run_family_mode, FamilyModeConfig(
        method=method, references=refs, targets=tgts, out_dir=out_p,
        family_names=names, params=params,
    ))
    rep = res.report or {}
    stats = rep.get("stats") or {}
    errors = [str(x) for x in (rep.get("errors") or [])]
    if not res.ok:
        raise PanVariomeError(res.error or "所有运行都失败")
    ctx.step(n_steps, n_steps, "编排完成")

    summary = [
        ("Method", str(rep.get("source_mode", "")), ""),
        ("运行成功", f"{stats.get('n_runs_ok', 0)}/{stats.get('n_runs', 0)}", "ok"),
        ("家族数", stats.get("n_families", 0), ""),
        ("候选成员", stats.get("n_members", 0), ""),
    ]
    rows, n_rows = _preview(res.members,
                            ["Family", "Genome_ID", "Protein_ID", "Reference_ID",
                             "Homology_Class", "Bit_Score", "Subgenome", "Chromosome"])
    return {
        "summary": summary, "rows": rows, "n_rows": n_rows,
        "files": dict(res.files) or _collect_files(out_p),
        "out_dir": out_p, "warnings": errors,
        "extra": {"distribution": res.distribution, "matrix_long": res.matrix_long,
                  "summary": res.summary, "per_run": dict(res.per_run)},
    }


def run_evidence_task(
    ctx: Any,
    *,
    family_runs: str = "",
    orthofinder_runs: str = "",
    diamond_runs: str = "",
    gene_tree_runs: str = "",
    mcscanx_runs: str = "",
    tree_pairs: str = "",
    max_pairs_per_og: int = 500,
    out_dir: str,
) -> dict[str, Any]:
    """证据层（只读）：已有 Sequence / OG / DIAMOND / 树 / 共线性产物 → 证据表。

    这里不调用任何外部工具，也不产生同源判定；未接入的证据类型明确写 not_run。
    """
    from panvariome.homology.evidence import (
        EVIDENCE_KINDS, STATUS_MISSING, STATUS_NOT_RUN, STATUS_PRESENT,
        bundle_frames, collect_evidence, write_bundle,
    )

    def _dirs(raw: str, label: str) -> list[Path]:
        out: list[Path] = []
        for line in str(raw or "").splitlines():
            item = line.strip()
            if not item or item.startswith("#"):
                continue
            p = Path(item)
            if not p.is_dir():
                raise PanVariomeError(f"{label}不存在或不是目录：{p}")
            out.append(p)
        return out

    fam = _dirs(family_runs, "Family 运行目录")
    of = _dirs(orthofinder_runs, "OrthoFinder 结果目录")
    dia = _dirs(diamond_runs, "DIAMOND 运行目录")
    tree = _dirs(gene_tree_runs, "IQ-TREE 运行目录")
    syn = _dirs(mcscanx_runs, "MCScanX 运行目录")
    pairs: list[tuple[str, str]] = []
    for line in str(tree_pairs or "").splitlines():
        item = line.strip()
        if not item or item.startswith("#"):
            continue
        if "=" not in item:
            raise PanVariomeError(f"候选对格式应为 REF=CAND：{item}")
        ref, cand = (x.strip() for x in item.split("=", 1))
        if not ref or not cand:
            raise PanVariomeError(f"候选对的 REF / CAND 都不能为空：{item}")
        pairs.append((ref, cand))
    if not (fam or of or dia or tree or syn):
        raise PanVariomeError("至少填写一个运行目录。")
    out_p = _require_out(out_dir)
    total_runs = len(fam) + len(of) + len(dia) + len(tree) + len(syn)
    ctx.step(0, total_runs, f"整理证据：{total_runs} 个已存在的运行目录…")
    bundle = collect_evidence(
        family_sequence_runs=fam, orthofinder_runs=of, diamond_runs=dia,
        gene_tree_runs=tree, tree_pairs=pairs,
        mcscanx_runs=syn, max_pairs_per_og=max_pairs_per_og)
    ctx.step(total_runs, total_runs, "证据表已生成")

    files = write_bundle(bundle, out_p)
    pairs_df, items_df = bundle_frames(bundle)
    counts = bundle.status_counts()
    n_seq = counts["sequence"][STATUS_PRESENT]
    n_rbh = counts["rbh"][STATUS_PRESENT]
    not_run = [k for k in EVIDENCE_KINDS
               if counts[k][STATUS_NOT_RUN] == len(bundle.pairs)]
    # summary 的值统一是字符串（StatChip 直接塞 QLabel），这里显式格式化。
    summary = [
        ("候选关系", f"{len(bundle.pairs):,}", ""),
        ("Sequence 证据", f"{n_seq:,}", "ok" if n_seq else ""),
        ("RBH 证据", f"{n_rbh:,}", "ok" if n_rbh else ""),
        ("基因树证据", f"{counts['gene_tree'][STATUS_PRESENT]:,}",
         "ok" if counts["gene_tree"][STATUS_PRESENT] else ""),
        ("共线性证据", f"{counts['synteny'][STATUS_PRESENT]:,}",
         "ok" if counts["synteny"][STATUS_PRESENT] else ""),
        ("missing", f"{sum(counts[k][STATUS_MISSING] for k in EVIDENCE_KINDS):,}",
         "warn" if any(counts[k][STATUS_MISSING] for k in EVIDENCE_KINDS) else ""),
        ("未接入类型", f"{len(not_run)} / {len(EVIDENCE_KINDS)}", "warn"),
    ]
    rows, n_rows = _preview(pairs_df)
    warnings = [
        "candidate 不等于确认同源；证据不做加权、无统一置信度。",
        "未接入（not_run）：" + "、".join(not_run) + "；not_run 不是阴性证据。",
    ]
    return {
        "summary": summary, "rows": rows, "n_rows": n_rows,
        "files": dict(files), "out_dir": out_p, "warnings": warnings,
        "extra": {"status_counts": counts, "pairs": pairs_df,
                  "items": items_df, "bundle": bundle},
    }


# =============================================================================
# 输入预检（界面「校验」按钮）
# =============================================================================
def validate_inputs(kind: str, **kw: Any) -> list[str]:
    """只查不改：返回问题清单（空列表 = 通过）。"""
    problems: list[str] = []
    checks = {
        "clean": [("pep", "蛋白 FASTA"), ("gff", "GFF3 注释")],
        "family": [("ref", "家族参考"), ("target", "目标蛋白组")],
        "pfam": [("hmm", "HMM 模型"), ("target", "目标蛋白组")],
        "family-mode": [],
    }.get(kind, [])

    for key, label in checks:
        raw = kw.get(key)
        if not raw:
            problems.append(f"未选择{label}")
            continue
        p = Path(str(raw))
        if not p.is_file():
            problems.append(f"{label}不存在：{p}")
        elif p.stat().st_size == 0:
            problems.append(f"{label}是空文件：{p}")

    out = kw.get("out_dir")
    if not out:
        problems.append("未选择输出目录")
    else:
        p = Path(str(out))
        parent = p if p.exists() else p.parent
        if parent.exists() and not os.access(parent, os.W_OK):
            problems.append(f"输出目录不可写：{p}")

    # 编排入口：目标是多行 Genome_ID=路径，清单文件与文本框至少有一个
    if kind == "family-mode":
        tf = str(kw.get("targets_file") or "").strip()
        if tf and not Path(tf).is_file():
            problems.append(f"目标基因组清单不存在：{tf}")
        lines = [x.strip() for x in str(kw.get("targets") or "").splitlines()
                 if x.strip() and not x.strip().startswith("#")]
        if not tf and not lines:
            problems.append("未填写目标基因组（每行 Genome_ID=蛋白FASTA）或清单文件")
        for item in lines:
            if "=" not in item:
                problems.append(f"目标格式应为 Genome_ID=路径：{item}")
                continue
            raw = item.split("=", 1)[1].strip()
            if not Path(raw).is_file():
                problems.append(f"目标蛋白组不存在：{raw}")
        method = str(kw.get("method") or "sequence").strip().lower()
        field = "models" if method == "pfam" else "references"
        refs = [x.strip() for x in str(kw.get(field) or "").splitlines()
                if x.strip() and not x.strip().startswith("#")]
        if not refs:
            problems.append("未填写参考 FASTA / HMM 模型（每行一个路径）")
        for raw in refs:
            if not Path(raw).is_file():
                problems.append(f"参考文件不存在：{raw}")

    # 证据层：只读已有产物，不查外部工具
    if kind == "evidence-view":
        dirs = [x.strip() for key in ("family_runs", "orthofinder_runs",
                                      "diamond_runs", "gene_tree_runs",
                                      "mcscanx_runs")
                for x in str(kw.get(key) or "").splitlines()
                if x.strip() and not x.strip().startswith("#")]
        if not dirs:
            problems.append("至少填写一个运行目录")
        for raw in dirs:
            if not Path(raw).is_dir():
                problems.append(f"运行目录不存在：{raw}")

    # 外部工具：只在真正要用时检查
    try:
        from panvariome.integrations import diamond, hmmer

        if kind == "family" or (
                kind == "family-mode" and str(kw.get("method") or "sequence") != "pfam"):
            if diamond.locate_diamond(required=False) is None:
                problems.append("找不到 diamond（DIAMOND 未安装或未配置 PANVAR_DIAMOND）")
        if kind == "pfam" or (kind == "family-mode"
                              and str(kw.get("method") or "sequence") == "pfam"):
            if hmmer.locate_hmmsearch(required=False) is None:
                problems.append("找不到 hmmsearch（HMMER 未安装或未配置 PANVAR_HMMSEARCH）")
    except Exception as exc:  # noqa: BLE001
        problems.append(f"外部工具探测失败：{exc}")

    return problems

"""Module B 的流程编排。

Stage 1（数据清洗）的完整流程在这里；B1/B2 有独立编排
（`homology.family.run_sequence_search`、`homology.family.run_pfam_search`），
Phase 7 的汇总与 OG 衔接见 `homology.summary.run_summary`。

Stage 1 流程
------------
```
read_gff3 ─┐
           ├─ build_plan（投票定 ID 语义）─ select_longest ─ clean_all ─ 落盘 6 个文件
read_pep  ─┘                                              └─ 报告（JSON + HTML）
```

Phase 7 流程
------------
```
clean ─┬─ family-sequence (B1)┬─→ summarize ─┬─ 5 类交付物
       └─ family-pfam (B2) ───┘              ├─ og_input/（OG 统一接口）
                                             └─ homology_summary.{json,html}
```

汇总层只读三路既有产物，不重跑外部工具，也不改写任何一次运行的结论。

失败策略
--------
三种情况直接判失败（`ok=False`）并**仍然写出报告**，因为报告正是用户定位问题的依据：

* GFF3 一个基因都读不出来
* PEP 一条记录都没有
* PEP 与 GFF3 的 ID 完全对不上（`mode == "none"`）

其余情况（有告警但能产出）一律成功返回，告警进报告 —— 不因为「这条转录本缺 CDS」
就整批报错，那样用户永远跑不完。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ..logging import get_logger
from .cleaning import cleaning_report, id_mapper
from .cleaning.gff_parser import read_gff3
from .cleaning.id_mapper import write_fasta, write_tsv
from .cleaning.pep_parser import read_pep
from .cleaning.sequence_cleaner import clean_all
from .cleaning.transcript_selector import (
    select_longest, build_plan, TIE_BREAK, MATCH_MODE_LABEL,
)

log = get_logger(__name__)

#: 输出文件名（键名给调用方与测试用，避免到处写字符串字面量）
OUT_FILES: dict[str, str] = {
    "proteins": "cleaned_proteins.fasta",
    "mapping": "gene_transcript_mapping.tsv",
    "removed": "removed_transcripts.tsv",
    "unmapped": "unmapped_proteins.tsv",
    "abnormal": "abnormal_sequences.tsv",
    "transcript_statistics": "transcript_statistics.tsv",
    "alternative_transcripts": "alternative_transcripts.tsv",
    "duplicate_proteins": "duplicate_proteins.tsv",
    "report_json": cleaning_report.JSON_NAME,
    "report_html": cleaning_report.HTML_NAME,
}


@dataclass(slots=True)
class CleanConfig:
    """`homology clean` 的全部输入参数。"""

    pep: Path
    gff: Path
    out_dir: Path
    species: str | None = None
    #: 是否保留含内部终止符的序列（默认不保留，任务书要求标记为异常）
    keep_internal: bool = False
    #: FASTA 折行宽度，<=0 不折行
    fasta_width: int = 60
    #: Phase 2 可选：显式基因组清单。默认 None —— 既有产物与行为完全不变。
    annotation_manifest: Path | None = None
    #: 清单含多个基因组时，指定本次清洗对应哪一个 Genome_ID
    annotation_genome_id: str | None = None


@dataclass(slots=True)
class CleanOutput:
    ok: bool = False
    error: str = ""
    out_dir: Path | None = None
    files: dict[str, Path] = field(default_factory=dict)
    report: dict[str, object] = field(default_factory=dict)
    stats: dict[str, int] = field(default_factory=dict)


def _guess_species(pep: Path) -> str:
    """从文件名推断物种名（与 `pangenome.fasta.species_from_filename` 同口径）。"""
    try:
        from ..pangenome.fasta import species_from_filename

        s = str(species_from_filename(pep)).strip()
        return s or pep.stem
    except Exception:  # noqa: BLE001 - 推断失败就用文件名，不该因此中断清洗
        return pep.stem


def run_clean(cfg: CleanConfig) -> CleanOutput:
    """执行 Stage 1：解析 → 选最长 → 清洗 → 落盘 → 出报告。"""
    out = CleanOutput(out_dir=cfg.out_dir)
    species = (cfg.species or "").strip() or _guess_species(cfg.pep)
    cfg.out_dir.mkdir(parents=True, exist_ok=True)

    # --- 1. 解析 ------------------------------------------------------------
    log.info("读取注释：%s", cfg.gff)
    idx = read_gff3(cfg.gff)
    if idx.n_genes == 0:
        out.error = (f"没有从 {cfg.gff} 读到任何基因 —— "
                     "请确认它是 GFF3/GTF，且基因行带 ID")
        _finish_report(out, cfg, species, idx, None, None, None, error=out.error)
        return out

    log.info("读取蛋白：%s", cfg.pep)
    pep, pep_stats = read_pep(cfg.pep)
    if len(pep) == 0:
        out.error = f"没有从 {cfg.pep} 读到任何 FASTA 记录"
        _finish_report(out, cfg, species, idx, pep, pep_stats, None, error=out.error)
        return out

    # --- 2. 定 ID 语义 + 选最长 --------------------------------------------
    plan = build_plan(idx, pep)
    log.info("ID 匹配模式：%s（%s），命中 %d / %d",
             plan.mode, MATCH_MODE_LABEL.get(plan.mode, ""),
             plan.n_matched, pep_stats.n_records)
    if plan.mode == "none":
        out.error = ("PEP 的 ID 与 GFF3 的基因/转录本 ID 完全对不上；"
                     "已写出报告与 unmapped_proteins.tsv 供核对，未做任何猜测匹配")
        # 失败的路径也要把「哪些蛋白没对上」落盘 —— 用户要靠它去和注释提供方对账
        empty_sel = select_longest(idx, pep, plan)
        f = {"unmapped": write_tsv(
            id_mapper.build_unmapped(species, empty_sel, pep),
            cfg.out_dir / OUT_FILES["unmapped"])}
        _finish_report(out, cfg, species, idx, pep, pep_stats, empty_sel,
                       files=f, error=out.error)
        return out

    sel = select_longest(idx, pep, plan)
    if not sel.selections:
        out.error = "没有任何基因选出转录本 —— 见报告中的告警明细"
        _finish_report(out, cfg, species, idx, pep, pep_stats, sel, error=out.error)
        return out

    # --- 3. 清洗（只处理被选中的序列） --------------------------------------
    chosen_ids = [s.protein_id for s in sel.selections]
    by_id = pep.by_id()
    chosen_recs = [by_id[p] for p in chosen_ids if p in by_id]
    good, bad = clean_all(chosen_recs, keep_internal=cfg.keep_internal)
    log.info("清洗：可用 %d 条，异常 %d 条", len(good), len(bad))

    clean_of = {rec.protein_id: r for rec, r in good}
    # 只保留清洗后仍可用的选中项；被剔除的记为落选，附上原因
    kept: list = []
    for s in sel.selections:
        r = clean_of.get(s.protein_id)
        if r is None:
            rec = by_id.get(s.protein_id)
            why = "empty" if (rec is not None and not rec.seq) else "internal_stop"
            sel.removed.append((s.gene_id, s.transcript_id, s.protein_id,
                                s.length, why))
            continue
        kept.append(s)
    sel.selections = kept

    # --- 4. 落盘 ------------------------------------------------------------
    mapping = id_mapper.build_mapping(species, idx, pep, sel)
    removed = id_mapper.build_removed(species, sel)
    unmapped = id_mapper.build_unmapped(species, sel, pep)
    abnormal = id_mapper.build_abnormal(
        species, bad, gene_of={s.protein_id: s.gene_id for s in sel.selections})
    transcript_stats = id_mapper.build_transcript_statistics(idx, pep, sel)
    alternative = id_mapper.build_alternative_transcripts(idx, pep, sel)
    duplicates = id_mapper.build_duplicate_proteins(pep, sel)

    p_fa = write_fasta(
        [(s.protein_id, by_id[s.protein_id].description if s.protein_id in by_id else "",
          clean_of[s.protein_id].seq) for s in sel.selections],
        cfg.out_dir / OUT_FILES["proteins"], width=cfg.fasta_width)

    files = {
        "proteins": p_fa,
        "mapping": write_tsv(mapping, cfg.out_dir / OUT_FILES["mapping"]),
        "removed": write_tsv(removed, cfg.out_dir / OUT_FILES["removed"]),
        "unmapped": write_tsv(unmapped, cfg.out_dir / OUT_FILES["unmapped"]),
        "abnormal": write_tsv(abnormal, cfg.out_dir / OUT_FILES["abnormal"]),
        "transcript_statistics": write_tsv(
            transcript_stats, cfg.out_dir / OUT_FILES["transcript_statistics"]),
        "alternative_transcripts": write_tsv(
            alternative, cfg.out_dir / OUT_FILES["alternative_transcripts"]),
        "duplicate_proteins": write_tsv(
            duplicates, cfg.out_dir / OUT_FILES["duplicate_proteins"]),
    }

    # --- 5. 报告 ------------------------------------------------------------
    stats = id_mapper.mapping_stats(mapping, removed, unmapped, abnormal)
    stats["n_cleaned"] = len(good)
    stats["n_clean_bad"] = len(bad)
    _finish_report(out, cfg, species, idx, pep, pep_stats, sel, files=files,
                   stats=stats)
    # 不要在这里给 `out.files` 重新赋值 —— `_finish_report` 已经把两个报告文件
    # 加进去了，覆盖会丢掉它们（CLI 就打印不出报告路径）。
    if cfg.annotation_manifest is not None:
        _write_genome_artifacts(out, cfg, species, idx, pep, sel, good)
    out.ok = True
    out.stats = stats
    log.info("完成：%d 个基因 → %d 条蛋白（清洗剔除 %d 条）",
             len(sel), len(sel.selections), len(sel.selections) - len(good))
    return out


def _write_genome_artifacts(out: CleanOutput, cfg: CleanConfig, species: str,
                            idx, pep, sel, good) -> None:
    """Phase 2 可选并行产物：统一注释 JSON + 扩展 ID 映射表。

    复用本次清洗已解析的 `idx/pep/sel`，不重读 GFF/PEP。清单里的 GFF/PEP
    必须与本次运行一致才允许构建 —— 不一致时报错，绝不把元数据贴到别的数据上。
    """
    from .genome import GenomeManager, build_annotation, write_annotation
    from .genome.gene_protein_map import (
        EXTENDED_MAPPING_NAME, build_extended_mapping, write_mapping,
    )

    manager = GenomeManager()
    manifest = manager.load(cfg.annotation_manifest)  # type: ignore[arg-type]
    gid = (cfg.annotation_genome_id or "").strip()
    if gid:
        spec = manager.get(gid)
    elif len(manager) == 1:
        spec = manifest[0]
    else:
        raise ValueError(
            f"清单 {cfg.annotation_manifest} 含 {len(manager)} 个基因组，"
            "请用 --genome-id 指定本次清洗对应的一项")

    if spec.gff.resolve() != Path(cfg.gff).resolve() \
            or spec.pep.resolve() != Path(cfg.pep).resolve():
        raise ValueError(
            f"清单中 {spec.genome_id} 的 GFF/PEP 与本次清洗输入不一致；"
            "拒绝把元数据贴到另一套数据上")

    cleaned = {rec.protein_id: res.seq for rec, res in good}
    ann = build_annotation(
        spec, idx=idx, pep_file=pep, sel=sel, cleaned_sequences=cleaned)
    jp = write_annotation(ann, cfg.out_dir / "genome_annotation.json")
    ext = build_extended_mapping(
        species, idx, pep, sel,
        genome_id=spec.genome_id, assembly=spec.assembly,
        subgenome=spec.subgenome, annotation_source=ann.annotation_source)
    mp = write_mapping(ext, cfg.out_dir / EXTENDED_MAPPING_NAME)
    out.files["annotation_json"] = jp
    out.files["extended_mapping"] = mp
    log.info("并行产物：%s / %s", jp.name, mp.name)


def _finish_report(out: CleanOutput, cfg: CleanConfig, species: str, idx,
                   pep, pep_stats, sel, *, files: dict[str, Path] | None = None,
                   stats: dict[str, int] | None = None, error: str = "") -> None:
    """生成并写出报告（成功与失败路径共用，保证任何情况下都有报告可看）。"""
    params: dict[str, object] = {
        "tie_break": TIE_BREAK,
        "keep_internal_stop": "1" if cfg.keep_internal else "0",
        "fasta_width": cfg.fasta_width,
        "species_source": "cli" if cfg.species else "filename",
    }
    if error:
        params["failed"] = error

    rep = cleaning_report.build(
        species=species,
        gff_path=str(cfg.gff),
        pep_path=str(cfg.pep),
        idx=idx,
        pep=pep if pep is not None else _empty_pep(),
        pep_stats=pep_stats if pep_stats is not None else _empty_pep_stats(),
        sel=sel if sel is not None else _empty_sel(),
        params=params,
        outputs=[p.name for p in (files or {}).values()],
    )
    if stats:
        rep["selection"].update(stats)  # type: ignore[index]
    jp, hp = cleaning_report.write(rep, cfg.out_dir)
    out.report = rep
    merged = dict(files or {})
    merged["report_json"] = jp
    merged["report_html"] = hp
    out.files = merged


def _empty_pep():
    from .models import PepFile

    return PepFile()


def _empty_pep_stats():
    from .cleaning.pep_parser import PepStats

    return PepStats()


def _empty_sel():
    from .cleaning.transcript_selector import SelectionResult

    return SelectionResult()


# ---------------------------------------------------------------------------
# Phase 7：结果汇总与 OG 衔接
# ---------------------------------------------------------------------------
# 实现在 homology/summary/，这里 re-export，让调用方只需认 homology.workflow。
from .summary import (  # noqa: E402
    SourceSpec, SummaryConfig, SummaryOutput, run_summary,
)

__all__ = [
    "OUT_FILES", "CleanConfig", "CleanOutput", "run_clean",
    "SourceSpec", "SummaryConfig", "SummaryOutput", "run_summary",
]

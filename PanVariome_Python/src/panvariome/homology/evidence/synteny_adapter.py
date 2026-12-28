"""MCScanX 共线性 → `synteny` 证据（只读解析 + 可选执行）。

边界（与 `docs/HOMOLOGY_UPGRADE_PLAN.md` §4.3 一致）：

* 只记录 MCScanX 自己算出的**块级事实**（block、得分、e-value、染色体、朝向、
  块内位置），不重新打分、不做加权、不生成统一置信度；
* **不升级 `relation_label`**：即使进了共线性块，标签仍是原来的值。共线性是
  `putative_homeolog / paralog` 的必要证据之一，不等于判定；
* **亚基因组信息本身不算证据**：这里只记录 `same_chromosome` / `same_side`
  这类拓扑事实，绝不因为两基因在 A/C 亚基因组上就断言 homeolog；
* 基因对不在任何块里 → `missing`（真实阴性）；没跑 MCScanX → `not_run`。
  两者不能混。
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from panvariome import __version__
from panvariome.core.exceptions import PanVariomeError
from panvariome.integrations import mcscanx

from .models import (
    STATUS_MISSING, STATUS_PRESENT, EvidenceBundle, EvidenceError, EvidenceItem,
    HomologyEvidence,
)

COLLINEARITY_GLOB = "*.collinearity"
GFF_FILE = "synteny_genes.gff"
BLAST_FILE = "self.blast"
REPORT_FILE = "mcscanx_report.json"


@dataclass
class SyntenyEvidenceOutput:
    ok: bool
    out_dir: Path
    files: dict[str, Path] = field(default_factory=dict)
    report: dict[str, Any] = field(default_factory=dict)
    bundle: EvidenceBundle = field(default_factory=EvidenceBundle)


# =============================================================================
# 路径与索引
# =============================================================================
def _find_collinearity(run_dir: Path, report: dict[str, Any]) -> Path:
    raw = str(report.get("collinearity") or "").strip()
    if raw:
        p = Path(raw)
        if not p.is_absolute():
            p = run_dir / p
        if p.is_file():
            return p
    hits = sorted(run_dir.glob(COLLINEARITY_GLOB))
    if not hits:
        hits = sorted(run_dir.glob(f"*/{COLLINEARITY_GLOB}"))
    if not hits:
        raise EvidenceError(
            f"在 {run_dir} 找不到 .collinearity（无法产生 synteny 证据）")
    return hits[0]


def _read_report(run_dir: Path) -> tuple[dict[str, Any], Path | None]:
    p = run_dir / REPORT_FILE
    if not p.is_file():
        return {}, None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise EvidenceError(f"MCScanX 报告无法读取：{p}（{exc}）") from exc
    return (data if isinstance(data, dict) else {}), p


def _genes_in_gff(collinearity: Path) -> set[str]:
    """块文件同前缀的 gff 里出现的基因名（用来区分「不在块里」和「不在输入里」）。"""
    names: set[str] = set()
    for cand in (collinearity.with_suffix(".gff"),
                 collinearity.parent / GFF_FILE):
        if cand.is_file():
            try:
                names.update(g for _c, g, _s, _e in mcscanx.read_gff_rows(cand))
            except PanVariomeError:
                continue
            if names:
                return names
    return names


class _SyntenyIndex:
    """块索引：既能查「锚点对」，也能查「同一块同侧」。"""

    def __init__(self, blocks: Sequence[mcscanx.CollinearBlock]) -> None:
        self.blocks = list(blocks)
        # (g1, g2) -> [(block, pair)]；双向登记，A/B 顺序不影响查询
        self.anchors: dict[tuple[str, str], list[
            tuple[mcscanx.CollinearBlock, mcscanx.CollinearPair]]] = {}
        # gene -> [(block, side, index)]
        self.sides: dict[str, list[
            tuple[mcscanx.CollinearBlock, str, int]]] = {}
        for b in self.blocks:
            for p in b.pairs:
                self.anchors.setdefault((p.gene_a, p.gene_b), []).append((b, p))
                self.anchors.setdefault((p.gene_b, p.gene_a), []).append((b, p))
                self.sides.setdefault(p.gene_a, []).append((b, "A", p.index))
                self.sides.setdefault(p.gene_b, []).append((b, "B", p.index))

    def lookup(self, ref: str, cand: str) -> dict[str, Any] | None:
        """先查锚点对，再查同一块同一侧（种内共线性 / 旁系同源线索）。"""
        hits = self.anchors.get((ref, cand)) or []
        if hits:
            # 多块命中时取块得分最高者；得分并列取 block_id 最小的，保证可复现
            block, pair = max(
                hits, key=lambda h: (h[0].score if h[0].score is not None else -1e30,
                                     -h[0].block_id))
            ref_on_a = pair.gene_a == ref
            return {
                "block": block, "pair": pair, "same_side": False,
                "position_ref": pair.index, "position_candidate": pair.index,
                "chr_ref": block.chr_a if ref_on_a else block.chr_b,
                "chr_candidate": block.chr_b if ref_on_a else block.chr_a,
                "anchor_e_value": pair.evalue,
            }
        ref_sides = self.sides.get(ref) or []
        cand_sides = self.sides.get(cand) or []
        for rb, rside, ridx in ref_sides:
            for cb, cside, cidx in cand_sides:
                if rb is not cb or rside != cside:
                    continue
                return {
                    "block": rb, "pair": None, "same_side": True,
                    "position_ref": ridx, "position_candidate": cidx,
                    "chr_ref": rb.chr_a if rside == "A" else rb.chr_b,
                    "chr_candidate": rb.chr_a if cside == "A" else rb.chr_b,
                    "anchor_e_value": None,
                }
        return None


def _value(hit: dict[str, Any], collinearity: Path,
           report: dict[str, Any], genes: set[str]) -> dict[str, Any]:
    block: mcscanx.CollinearBlock = hit["block"]
    value: dict[str, Any] = {
        "backend": "mcscanx",
        "block_id": block.block_id,
        "block_score": block.score,
        "block_e_value": block.e_value,
        "block_n_genes": block.n_genes,
        "n_pairs_in_block": len(block.pairs),
        "chr_ref": hit["chr_ref"],
        "chr_candidate": hit["chr_candidate"],
        "orientation": block.orientation,
        "position_ref": hit["position_ref"],
        "position_candidate": hit["position_candidate"],
        "position_delta": hit["position_candidate"] - hit["position_ref"],
        "same_side": hit["same_side"],
        "same_chromosome": bool(hit["chr_ref"]) and hit["chr_ref"] == hit["chr_candidate"],
        "anchor_e_value": hit["anchor_e_value"],
        "collinearity_file": str(collinearity),
        "n_genes_in_input": len(genes) or None,
    }
    params = dict(report.get("params") or {})
    if params:
        value["tool_params"] = params
    return value


# =============================================================================
# 适配器
# =============================================================================
def from_mcscanx_run(
    run_dir: Path | str,
    *,
    source_run: str = "",
    pairs: Iterable[tuple[str, str]] = (),
    bundle: EvidenceBundle | None = None,
    id_map: Mapping[str, str] | None = None,
) -> list[HomologyEvidence]:
    """把共线性块转成 `synteny` 证据并附加到候选对。

    `pairs` 是 ``(ref_id, candidate_id)``；`bundle` 给已有证据包时自动取其中
    所有候选对（两者取并集）。没有任何候选对时返回空列表 —— 不会凭一个共线性
    块凭空造出候选关系。

    `id_map` 是**显式**的候选 ID → MCScanX 基因名映射（例如蛋白 ID 与基因 ID
    不同源时）。这里不做任何自动截断或后缀猜测；没给就要求同一命名空间。
    """
    root = Path(run_dir)
    if not root.is_dir():
        raise EvidenceError(f"MCScanX 运行目录不存在：{root}")
    report, report_path = _read_report(root)
    col = _find_collinearity(root, report)
    blocks = mcscanx.parse_collinearity(col)
    genes = _genes_in_gff(col)
    index = _SyntenyIndex(blocks)
    source = source_run or root.name
    aliases = {str(k): str(v) for k, v in (id_map or {}).items()}

    wanted: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    raw_pairs: list[tuple[str, str]] = list(pairs)
    if bundle is not None:
        raw_pairs += [(p.ref_id, p.candidate_id) for p in bundle.pairs]
    for ref, cand in raw_pairs:
        ref, cand = str(ref).strip(), str(cand).strip()
        if not ref or not cand or (ref, cand) in seen:
            continue
        seen.add((ref, cand))
        wanted.append((ref, cand))

    out: list[HomologyEvidence] = []
    header = mcscanx.parse_header(col)
    for ref, cand in wanted:
        g_ref = aliases.get(ref, ref)
        g_cand = aliases.get(cand, cand)
        hit = index.lookup(g_ref, g_cand)
        if hit is not None:
            item = EvidenceItem(
                kind="synteny", value=_value(hit, col, report, genes),
                source_run=source, method="mcscanx", status=STATUS_PRESENT, note="")
        else:
            in_input = (not genes) or (g_ref in genes and g_cand in genes)
            note = ("该基因对不在任何共线性块中（MCScanX 已运行，属阴性结果）"
                    if in_input else
                    "基因不在本次 MCScanX 的 gff 中（ID 命名空间不一致？）")
            item = EvidenceItem(
                kind="synteny", value=None, source_run=source,
                method="mcscanx", status=STATUS_MISSING, note=note)
        pair = HomologyEvidence(
            pair_id=f"syn|{ref}|{cand}|{source}",
            ref_id=ref, candidate_id=cand,
            relation_label="candidate_homolog",
            provenance={
                "Source_Run": source,
                "Source_Mode": "synteny",
                "Method": "mcscanx",
                "Collinearity": str(col),
                "Report": str(report_path) if report_path else "",
                "Params": dict(report.get("params") or header.params),
                "N_Blocks": len(blocks),
            },
        )
        pair.add(item)
        pair.validate()
        out.append(pair)
    return out


def merge_synteny_pairs(
    bundle: EvidenceBundle, syn_pairs: Sequence[HomologyEvidence],
) -> int:
    """按 (ref_id, candidate_id) 把共线性证据并入已有候选对；返回新增对数。"""
    added = 0
    for sp in syn_pairs:
        targets = [p for p in bundle.pairs
                   if p.ref_id == sp.ref_id and p.candidate_id == sp.candidate_id]
        if not targets:
            bundle.add(sp)
            added += 1
            continue
        for pair in targets:
            pair.merge(sp)
            pair.validate()
    return added


# =============================================================================
# 执行（可选）：自比对 → MCScanX → 证据
# =============================================================================
def run_mcscanx_evidence(
    gff: Path | str,
    out_dir: Path | str,
    *,
    pep: Path | str | None = None,
    blast_table: Path | str | None = None,
    name: str = "synteny",
    pairs: Iterable[tuple[str, str]] = (),
    bundle: EvidenceBundle | None = None,
    match_score: int = 50,
    gap_penalty: int = -1,
    match_size: int = 5,
    e_value: float = 1e-5,
    max_gaps: int = 25,
    overlap_window: int = 5,
    threads: int = 2,
    max_target_seqs: int = 25,
    timeout: float | None = None,
    extra: Sequence[Path | str] | None = None,
) -> SyntenyEvidenceOutput:
    """跑一次 MCScanX 并产出证据。

    `blast_table` 已给时直接用它（必须是 12 列、基因名与 gff 一致的自比对表）；
    否则用 `pep` 做 blastp 自比对。**不给 pep 也不给表**时直接报错 ——
    共线性扫描必须有同源搜索输入，不能凭空算。
    """
    src_gff = Path(gff)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)

    rows = mcscanx.read_gff_rows(src_gff)
    mcscanx.write_gff(rows, out / GFF_FILE)

    if blast_table is not None:
        table_path = Path(blast_table)
        mcscanx.check_blast_table(table_path)
        blast_params: dict[str, Any] = {"blast_table": str(table_path),
                                        "self_blast": False}
    else:
        if pep is None:
            raise EvidenceError("需要 pep（自比对）或 blast_table 之一")
        prot = Path(pep)
        if not prot.is_file():
            raise EvidenceError(f"蛋白 FASTA 不存在：{prot}")
        table_path = out / BLAST_FILE
        mcscanx.run_self_blast(
            prot, table_path, evalue=e_value, max_target_seqs=max_target_seqs,
            max_hsps=1, threads=threads,
            log_path=work / "blastp_self.log", timeout=timeout, extra=extra)
        blast_params = {"pep": str(prot), "self_blast": True,
                        "evalue": e_value, "threads": threads,
                        "max_target_seqs": max_target_seqs}

    run = mcscanx.run_mcscanx(
        out / GFF_FILE, table_path, out, name=name,
        match_score=match_score, gap_penalty=gap_penalty, match_size=match_size,
        e_value=e_value, max_gaps=max_gaps, overlap_window=overlap_window,
        timeout=timeout, extra=extra)

    n_genes = len(rows)
    report: dict[str, Any] = {
        "module": "homology.evidence.synteny",
        "version": __version__,
        "name": name,
        "tool": "MCScanX",
        # MCScanX 不提供版本号，这里明确写 null 而不是编造
        "tool_version": None,
        "inputs": {"gff": str(src_gff), "n_genes": n_genes, **blast_params},
        "params": {k: v for k, v in run.params.items() if k != "effective"},
        "effective_params": dict(run.header.params),
        "param_warnings": list(run.param_warnings),
        "outputs": {
            "collinearity": str(run.collinearity),
            "tandem": str(run.tandem) if run.tandem else "",
            "log": str(run.log_path) if run.log_path else "",
        },
        "stats": {
            "n_blocks": len(run.blocks),
            "n_collinear_pairs": sum(len(b.pairs) for b in run.blocks),
            "n_collinear_genes": run.header.n_collinear_genes,
            "n_all_genes": run.header.n_all_genes,
            "seconds": round(run.seconds, 3),
        },
    }
    report_path = out / REPORT_FILE
    report_path.write_text(
        json.dumps(report, ensure_ascii=False, indent=2, default=str) + "\n",
        encoding="utf-8")

    ev = from_mcscanx_run(out, source_run=name, pairs=pairs, bundle=bundle)
    merged = EvidenceBundle()
    for p in ev:
        merged.add(p)
    merged.validate()
    return SyntenyEvidenceOutput(
        ok=True, out_dir=out,
        files={"gff": out / GFF_FILE, "blast": table_path,
               "collinearity": run.collinearity, "report": report_path,
               **({"tandem": run.tandem} if run.tandem else {})},
        report=report, bundle=merged)


__all__ = [
    "COLLINEARITY_GLOB", "GFF_FILE", "BLAST_FILE", "REPORT_FILE",
    "SyntenyEvidenceOutput", "from_mcscanx_run", "merge_synteny_pairs",
    "run_mcscanx_evidence",
]

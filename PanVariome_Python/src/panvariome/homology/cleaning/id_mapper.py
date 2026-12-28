"""Gene / Transcript / Protein 三者映射与三张对账表。

任务书 Stage 1 要求输出 `gene_transcript_mapping.tsv`、`removed_transcripts.tsv`、
`unmapped_proteins.tsv`，第九节第 7 条要求「所有结果必须保留原始 Gene ID 和
Protein ID 映射」。

因此这里的表**只增列不改值**：`Original_Protein_ID` 原样保留 FASTA header 里的写法，
`Protein_ID` 是它在本次分析中的身份（当前两者相同，但保留两列是为了将来做 ID 规范化
时不必回头改下游）。

为什么未映射的蛋白也要单独出表
------------------------------
任务书写明「GFF3 与 FASTA ID 无法匹配时，不允许静默丢弃」。做成一张表有两个好处：
用户能直接拿去和注释提供方对账；测试能断言「未映射数 == 该表行数」，防止将来
有人为了跑通而悄悄过滤掉。
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from pathlib import Path

import pandas as pd

from ..models import GffIndex, PepFile, Protein
from .sequence_cleaner import STATUS_LABEL, CleanResult
from .transcript_selector import SelectionResult

#: 映射表列（顺序即 TSV 列序）
MAPPING_COLUMNS: tuple[str, ...] = (
    "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Original_Protein_ID",
    "Protein_Length", "N_Candidates", "Selected", "Tie_Broken",
    "N_CDS", "CDS_Length", "Notes",
)

#: 落选转录本表
REMOVED_COLUMNS: tuple[str, ...] = (
    "Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Protein_Length",
    "Chosen_Transcript", "Chosen_Length", "Reason",
)

#: 未映射蛋白表
UNMAPPED_COLUMNS: tuple[str, ...] = (
    "Species", "Protein_ID", "Protein_Length", "Reason", "Detail",
)

#: 异常序列表
ABNORMAL_COLUMNS: tuple[str, ...] = (
    "Species", "Protein_ID", "Gene_ID", "Status", "Status_Note",
    "N_Terminal_Stop", "N_Internal_Stop", "Unusual_Chars", "Ambiguous_Chars",
    "Clean_Length",
)

#: 落选原因的中文说明
REASON_LABEL: dict[str, str] = {
    "shorter_than_longest": "比该基因最长转录本短",
    "tie_lost_by_id_order": "长度并列，ID 码位序靠后",
    "not_longest_estimated": "按长度推定配对后落选",
    "internal_stop": "含内部终止符",
    "empty": "序列为空",
    "empty_after_clean": "清洗后为空",
    "kept_by_user": "含内部终止符（用户要求保留）",
    "not_in_gff": "GFF3 中找不到对应基因/转录本",
    "no_match": "PEP 与 GFF3 的 ID 完全不匹配",
}


def build_mapping(species: str, idx: GffIndex, pep: PepFile,
                  sel: SelectionResult) -> pd.DataFrame:
    """生成 `gene_transcript_mapping.tsv`（**只含被选中的记录**）。"""
    by_id = pep.by_id()
    rows: list[dict[str, object]] = []
    for s in sel:
        tx = None
        gene = idx.genes.get(s.gene_id)
        if gene is not None:
            tx = gene.transcripts.get(s.transcript_id)
        rec = by_id.get(s.protein_id)
        notes = []
        if s.tie_broken:
            notes.append(f"长度并列({len(s.tie_ids)}条)，按ID码位序取本条")
        if tx is None or tx.feature == "(synthetic)":
            notes.append("转录本由 ID 推定，注释中无对应 mRNA 行")
        rows.append({
            "Species": species,
            "Gene_ID": s.gene_id,
            "Transcript_ID": s.transcript_id,
            "Protein_ID": s.protein_id,
            "Original_Protein_ID": rec.protein_id if rec is not None else s.protein_id,
            "Protein_Length": s.length,
            "N_Candidates": s.n_candidates,
            "Selected": 1,
            "Tie_Broken": 1 if s.tie_broken else 0,
            "N_CDS": tx.n_cds if tx is not None else 0,
            "CDS_Length": tx.cds_len if tx is not None else 0,
            "Notes": "; ".join(notes),
        })
    return pd.DataFrame(rows, columns=list(MAPPING_COLUMNS))


def build_removed(species: str, sel: SelectionResult) -> pd.DataFrame:
    """生成 `removed_transcripts.tsv`（每个落选转录本一行，含落选原因）。"""
    chosen = {s.gene_id: s for s in sel}
    rows: list[dict[str, object]] = []
    for gid, tid, pid, ln, reason in sel.removed:
        c = chosen.get(gid)
        rows.append({
            "Species": species,
            "Gene_ID": gid,
            "Transcript_ID": tid,
            "Protein_ID": pid,
            "Protein_Length": ln,
            "Chosen_Transcript": c.transcript_id if c is not None else "",
            "Chosen_Length": c.length if c is not None else "",
            "Reason": reason,
        })
    return pd.DataFrame(rows, columns=list(REMOVED_COLUMNS))


def build_unmapped(species: str, sel: SelectionResult,
                   pep: PepFile) -> pd.DataFrame:
    """生成 `unmapped_proteins.tsv`（未映射的蛋白，一条不丢）。"""
    by_id = pep.by_id()
    rows: list[dict[str, object]] = []
    for pid, reason in sel.unmapped_proteins:
        rec = by_id.get(pid)
        rows.append({
            "Species": species,
            "Protein_ID": pid,
            "Protein_Length": rec.length if rec is not None else "",
            "Reason": reason,
            "Detail": REASON_LABEL.get(reason, reason),
        })
    return pd.DataFrame(rows, columns=list(UNMAPPED_COLUMNS))


def build_abnormal(species: str, bad: Sequence[tuple[Protein, CleanResult, str]],
                   gene_of: dict[str, str] | None = None) -> pd.DataFrame:
    """生成 `abnormal_sequences.tsv`（清洗阶段剔除或标记的序列）。"""
    gene_of = gene_of or {}
    rows: list[dict[str, object]] = []
    for rec, res, why in bad:
        rows.append({
            "Species": species,
            "Protein_ID": rec.protein_id,
            "Gene_ID": gene_of.get(rec.protein_id, ""),
            "Status": res.status if why != "kept_by_user" else why,
            "Status_Note": STATUS_LABEL.get(res.status, res.status),
            "N_Terminal_Stop": res.n_terminal,
            "N_Internal_Stop": res.n_internal,
            "Unusual_Chars": res.unusual,
            "Ambiguous_Chars": res.ambiguous,
            "Clean_Length": res.length,
        })
    return pd.DataFrame(rows, columns=list(ABNORMAL_COLUMNS))


def write_tsv(df: pd.DataFrame, path: str | Path) -> Path:
    """写 TSV：LF 换行、不引用、缺失写空串，**0 行也写表头**。

    与 `pangenome.orthofinder._write_tsv` 同一口径，保证同一项目里所有 TSV
    在 Windows 上也不会带 CRLF（下游 Diff/校验会因此对不上）。
    """
    p = Path(str(path))
    p.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(df.columns)]
    for row in df.itertuples(index=False, name=None):
        lines.append("\t".join("" if pd.isna(v) else str(v) for v in row))
    p.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return p


def ascii_safe(text: str) -> str:
    """把 defline 里的非 ASCII 字符换成 `_`。

    为什么必须做：BLAST+（至少 TBtools 的 2.12.0 Windows 版）解析不了
    header 里带 UTF-8 中文的 FASTA，`makeblastdb` 会直接报
    `does not match input format type, default input type is FASTA` ——
    报错完全指不到真正原因。清洗产物是 B1/B2/通路的标准输入，所以在这里统一
    转成 ASCII，避免用户拿中文描述的 FASTA 一路踩到建库失败。

    **只处理描述，不动 ID**：ID 是各表之间的连接键，改了就对不上了。
    """
    if not text:
        return ""
    out = []
    for ch in text:
        if ch == "	":
            out.append(" ")
        elif ord(ch) < 128:
            out.append(ch)
        else:
            out.append("_")
    # 连续下划线压成一个，去掉首尾多余空白与下划线
    compact = "_".join(part for part in "".join(out).split("_") if part)
    return compact.strip()


def write_fasta(records: Iterable[tuple[str, str, str]],
                path: str | Path, *, width: int = 60) -> Path:
    """写清洗后的蛋白 FASTA。

    `records` 是 `(protein_id, description, seq)` 三元组。序列按 `width` 折行
    （60 aa，与常见工具默认一致）；`width <= 0` 表示不折行。

    描述会经 `ascii_safe()` 处理（原因见该函数），ID 原样保留。
    """
    p = Path(str(path))
    p.parent.mkdir(parents=True, exist_ok=True)
    out: list[str] = []
    for pid, desc, seq in records:
        safe = ascii_safe(desc)
        out.append(f">{pid} {safe}".rstrip() if safe else f">{pid}")
        if width > 0:
            out.extend(seq[i:i + width] for i in range(0, len(seq), width))
        else:
            out.append(seq)
    p.write_text("\n".join(out) + ("\n" if out else ""), encoding="utf-8", newline="\n")
    return p


def mapping_stats(mapping: pd.DataFrame, removed: pd.DataFrame,
                  unmapped: pd.DataFrame, abnormal: pd.DataFrame) -> dict[str, int]:
    """几张表的行数汇总（报告与 CLI 屏幕输出共用，避免两处各算一遍）。"""
    return {
        "n_selected": int(len(mapping)),
        "n_removed": int(len(removed)),
        "n_unmapped": int(len(unmapped)),
        "n_abnormal": int(len(abnormal)),
        "n_tie_broken": int(mapping["Tie_Broken"].sum()) if len(mapping) else 0,
    }


TRANSCRIPT_STATISTICS_COLUMNS: tuple[str, ...] = (
    "Gene_ID", "Transcript_Count", "Protein_Count",
    "Longest_Protein_Length", "Shortest_Protein_Length",
)
ALTERNATIVE_TRANSCRIPTS_COLUMNS: tuple[str, ...] = (
    "Gene_ID", "Transcript_ID", "Protein_ID", "Protein_Length",
    "Length_Diff_From_Longest", "Selected",
)
DUPLICATE_PROTEINS_COLUMNS: tuple[str, ...] = (
    "Duplicate_Group", "Protein_ID", "Sequence_MD5", "Sequence_Length",
    "Gene_ID", "Transcript_ID", "Selected",
)


def build_transcript_statistics(idx: GffIndex, pep: PepFile,
                                sel: SelectionResult) -> pd.DataFrame:
    """每个基因的转录本/蛋白数量与蛋白长度统计。"""
    by_id = pep.by_id()
    proteins_by_gene: dict[str, list[int]] = {}
    for pid, gid in sel.plan.p2g.items():
        rec = by_id.get(pid)
        if rec is not None:
            proteins_by_gene.setdefault(gid, []).append(rec.length_no_stop)
    rows = []
    for gid in idx.order:
        gene = idx.genes.get(gid)
        lengths = proteins_by_gene.get(gid, [])
        rows.append({
            "Gene_ID": gid,
            "Transcript_Count": len(gene.transcripts) if gene is not None else 0,
            "Protein_Count": len(lengths),
            "Longest_Protein_Length": max(lengths) if lengths else 0,
            "Shortest_Protein_Length": min(lengths) if lengths else 0,
        })
    return pd.DataFrame(rows, columns=list(TRANSCRIPT_STATISTICS_COLUMNS))


def build_alternative_transcripts(idx: GffIndex, pep: PepFile,
                                  sel: SelectionResult) -> pd.DataFrame:
    """所有已映射 Protein 及其相对该基因最长蛋白的长度差异。"""
    by_id = pep.by_id()
    selected = {s.protein_id for s in sel.selections}
    per_gene: dict[str, list[tuple[str, str, str, int]]] = {}
    for pid, gid in sel.plan.p2g.items():
        rec = by_id.get(pid)
        if rec is None:
            continue
        tid = sel.plan.p2t.get(pid, "")
        per_gene.setdefault(gid, []).append((gid, tid, pid, rec.length_no_stop))
    rows = []
    for gid in sorted(per_gene):
        probes = per_gene[gid]
        longest = max(item[3] for item in probes)
        for _gid, tid, pid, length in sorted(probes, key=lambda x: (-x[3], x[2])):
            rows.append({
                "Gene_ID": gid,
                "Transcript_ID": tid,
                "Protein_ID": pid,
                "Protein_Length": length,
                "Length_Diff_From_Longest": longest - length,
                "Selected": 1 if pid in selected else 0,
            })
    return pd.DataFrame(rows, columns=list(ALTERNATIVE_TRANSCRIPTS_COLUMNS))


def build_duplicate_proteins(pep: PepFile,
                             sel: SelectionResult) -> pd.DataFrame:
    """不同 Protein ID 对应完全相同成熟蛋白序列的重复分组。"""
    from hashlib import md5

    by_id = pep.by_id()
    selected = {s.protein_id for s in sel.selections}
    groups: dict[str, list[tuple[str, str, int]]] = {}
    for rec in pep.records:
        seq = (rec.seq or "").rstrip("*")
        if not seq:
            continue
        digest = md5(seq.encode("utf-8")).hexdigest()
        gid = sel.plan.p2g.get(rec.protein_id, "")
        tid = sel.plan.p2t.get(rec.protein_id, "")
        groups.setdefault(digest, []).append((rec.protein_id, gid, tid, len(seq)))
    rows = []
    group_no = 0
    for digest in sorted(groups):
        items = groups[digest]
        ids = {item[0] for item in items}
        if len(ids) < 2:
            continue
        group_no += 1
        for pid, gid, tid, length in sorted(items):
            rows.append({
                "Duplicate_Group": f"D{group_no:04d}",
                "Protein_ID": pid,
                "Sequence_MD5": digest,
                "Sequence_Length": length,
                "Gene_ID": gid,
                "Transcript_ID": tid,
                "Selected": 1 if pid in selected else 0,
            })
    return pd.DataFrame(rows, columns=list(DUPLICATE_PROTEINS_COLUMNS))


__all__ = [
    "MAPPING_COLUMNS", "REMOVED_COLUMNS", "UNMAPPED_COLUMNS", "ABNORMAL_COLUMNS",
    "TRANSCRIPT_STATISTICS_COLUMNS", "ALTERNATIVE_TRANSCRIPTS_COLUMNS",
    "DUPLICATE_PROTEINS_COLUMNS", "REASON_LABEL",
    "build_mapping", "build_removed", "build_unmapped", "build_abnormal",
    "build_transcript_statistics", "build_alternative_transcripts",
    "build_duplicate_proteins",
    "write_tsv", "write_fasta", "mapping_stats",
]

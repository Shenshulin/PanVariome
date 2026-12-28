"""最长蛋白转录本筛选。

这是 Stage 1 的核心，也是最容易写错的一步。三个必须守住的规则（任务书 Stage 1）：

1. **不用 FASTA 记录顺序推断转录本关系**。择优只看「序列长度」，并列时的次序由
   **ID 的码位序**决定（见 `TIE_BREAK`），与文件里谁先谁后无关。
2. **同长度必须给出确定性结果**，并记录到报告里，否则同一份输入两次运行可能选出
   不同转录本，下游 BLAST 结果就不可复现。
3. **对不上就告警**，不静默丢弃（`GFF3 与 FASTA ID 无法匹配时，不允许静默丢弃`）。

PEP 的 ID 到底是基因 ID 还是转录本 ID？
---------------------------------------
这在不同物种里完全不同，而且**同一批数据里可能混着两种**：

* 甘蓝型油菜（本项目数据）：`>BnaC03G0029800ZS` 是**基因**，转录本是 `BnaC03T0029800ZS`
* 拟南芥 TAIR10：`>AT1G01010.1` 是**转录本**，基因是 `AT1G01010`

所以这里不假设，而是**用命中数投票**：分别按「ID 直接等于转录本」「ID 直接等于基因」
「去掉最后一个 `.` 后缀后等于基因」三种方式统计能对上多少，取命中最多的那种，
并把选择结果与命中率写进报告。三种都是 0 命中时直接报错，而不是继续往下跑产出空结果。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterator

from ..models import IssueLog, PepFile

#: 「同长度」时的确定性排序口径。
#: 用**码位序**（Python 默认的 str 比较）而不是大小写不敏感的 locale 序 ——
#: 后者依赖系统 locale，同一份数据在不同机器上可能选出不同转录本。
TIE_BREAK = "codepoint-ascending"

#: 匹配模式（按优先级排列，命中数相同时取靠前的）
MATCH_MODES: tuple[str, ...] = ("transcript", "gene", "gene_prefix")

#: 每种模式的中文说明（报告里展示）
MATCH_MODE_LABEL: dict[str, str] = {
    "transcript": "PEP ID 直接等于转录本 ID",
    "gene": "PEP ID 直接等于基因 ID",
    "gene_prefix": "PEP ID 去掉最后一个 . 后缀后等于基因 ID",
    "none": "无法匹配（输入不配套）",
}


@dataclass(slots=True)
class MatchPlan:
    """PEP ID 与 GFF 结构的对应关系（由投票产生）。"""

    mode: str = "none"
    #: protein_id -> transcript_id
    p2t: dict[str, str] = field(default_factory=dict)
    #: protein_id -> gene_id
    p2g: dict[str, str] = field(default_factory=dict)
    #: 每种模式的命中数（报告要展示，便于用户判断数据是否配套）
    votes: dict[str, int] = field(default_factory=dict)
    #: 一个基因对应多条蛋白的情形（gene / gene_prefix 模式下正常，transcript 模式下应为 1）
    multi_protein_genes: int = 0

    @property
    def n_matched(self) -> int:
        return len(self.p2t)


@dataclass(slots=True)
class Selection:
    """一个基因最终的择优结果。"""

    gene_id: str
    transcript_id: str
    protein_id: str
    length: int
    #: 该基因参与比较的候选数
    n_candidates: int
    #: 是否发生过同长度并列
    tie_broken: bool = False
    #: 同长度并列时的全部候选（`tie_broken` 为真才有内容）
    tie_ids: list[str] = field(default_factory=list)


@dataclass(slots=True)
class SelectionResult:
    """筛选结果 + 全部可追溯信息。"""

    selections: list[Selection] = field(default_factory=list)
    #: 落选的转录本：(gene_id, transcript_id, protein_id, length, reason)
    removed: list[tuple[str, str, str, int, str]] = field(default_factory=list)
    #: 有 GFF 转录本但找不到任何蛋白的基因
    genes_without_protein: list[str] = field(default_factory=list)
    #: 有蛋白但 GFF 里找不到的（未映射）
    unmapped_proteins: list[tuple[str, str]] = field(default_factory=list)
    issues: IssueLog = field(default_factory=IssueLog)
    plan: MatchPlan = field(default_factory=MatchPlan)

    def __len__(self) -> int:
        return len(self.selections)

    def __iter__(self) -> Iterator[Selection]:
        return iter(self.selections)

    def by_gene(self) -> dict[str, Selection]:
        return {s.gene_id: s for s in self.selections}


# =============================================================================
# 第一步：投票决定匹配模式
# =============================================================================


def build_plan(idx, pep: PepFile) -> MatchPlan:
    """按命中数投票决定 PEP ID 的语义，并建立 protein→transcript/gene 映射。

    投票是**互斥**的：同一个蛋白 ID 只归入最先命中的模式（优先级见 `MATCH_MODES`），
    避免「既是转录本 ID 又是某个基因 ID」时被重复计数、把票数算高。
    """
    plan = MatchPlan()
    gene_ids = set(idx.genes)
    tx_ids = {tx.transcript_id for tx in idx.transcripts()}
    # transcript_id -> gene_id（后续按模式反查）
    tx2gene = {tx.transcript_id: tx.gene_id for tx in idx.transcripts()}

    p_ids = [r.protein_id for r in pep.records]

    cand: dict[str, dict[str, str]] = {m: {} for m in MATCH_MODES}
    for pid in p_ids:
        if pid in tx_ids and pid not in cand["transcript"]:
            cand["transcript"][pid] = pid
            continue
        if pid in gene_ids:
            cand["gene"][pid] = pid
            continue
        base = pid.rsplit(".", 1)[0] if "." in pid else ""
        if base and base in gene_ids:
            cand["gene_prefix"][pid] = base

    plan.votes = {m: len(v) for m, v in cand.items()}
    mode = max(MATCH_MODES, key=lambda m: (len(cand[m]), -MATCH_MODES.index(m)))
    plan.mode = mode if cand[mode] else "none"

    if plan.mode == "transcript":
        for pid, tid in cand["transcript"].items():
            plan.p2t[pid] = tid
            plan.p2g[pid] = tx2gene[tid]
    elif plan.mode in ("gene", "gene_prefix"):
        # PEP 给的是基因层级：把蛋白挂到该基因下**全部**转录本上做候选，
        # 具体选哪条由长度决定 —— 这正是「每个基因只保留最长蛋白」的语义。
        for pid, gid in cand[plan.mode].items():
            gene = idx.genes.get(gid)
            if gene is None or not gene.transcripts:
                continue
            plan.p2g[pid] = gid
            # 占位：真实 transcript 在 select_longest 里按长度决定
            plan.p2t[pid] = ""

    # 统计一个基因对应多条蛋白的情形
    if plan.p2g:
        per_gene: dict[str, int] = {}
        for gid in plan.p2g.values():
            per_gene[gid] = per_gene.get(gid, 0) + 1
        plan.multi_protein_genes = sum(1 for v in per_gene.values() if v > 1)

    return plan


# =============================================================================
# 第二步：逐基因择优
# =============================================================================


def select_longest(idx, pep: PepFile, plan: MatchPlan | None = None,
                   *, tie_break: str = TIE_BREAK) -> SelectionResult:
    """对每个基因选出蛋白最长的那条转录本。

    参数
    ----
    idx : `GffIndex`
    pep : `PepFile`（已解析，`*` 未清理 —— 长度按原始序列算，与任务书一致）
    plan : 匹配方案；为 None 时内部调 `build_plan()`
    tie_break : 并列时的排序口径，目前只支持 `codepoint-ascending`
    """
    res = SelectionResult()
    plan = plan or build_plan(idx, pep)
    res.plan = plan
    issues = res.issues

    by_id = pep.by_id()

    if plan.mode == "none":
        issues.add("id_mismatch",
                   "PEP 的 ID 与 GFF3 的基因/转录本 ID 完全对不上 —— "
                   "请确认两个文件来自同一套注释（不是不同版本/不同物种）",
                   pep.path)
        res.unmapped_proteins = [(r.protein_id, "no_match") for r in pep.records]
        return res

    if tie_break != TIE_BREAK:
        raise ValueError(f"不支持的并列口径：{tie_break}（只支持 {TIE_BREAK}）")

    # protein_id -> Protein
    if plan.mode == "transcript":
        _select_by_transcript(idx, by_id, plan, res, issues)
    else:
        _select_by_gene(idx, by_id, plan, res, issues)

    # --- 未映射蛋白（有序列但 GFF 里找不到） --------------------------------
    mapped = set(plan.p2t) | set(plan.p2g)
    for r in pep.records:
        if r.protein_id not in mapped:
            res.unmapped_proteins.append((r.protein_id, "not_in_gff"))
    if res.unmapped_proteins:
        issues.add("unmapped_protein",
                   f"{len(res.unmapped_proteins)} 条蛋白在 GFF3 中找不到对应基因/转录本"
                   "（未丢弃，已写入 unmapped_proteins.tsv）", pep.path)

    # --- 有转录本但一条蛋白都没有 -----------------------------------------
    with_protein = set(plan.p2g.values())
    for gid in idx.order:
        if gid in with_protein:
            continue
        gene = idx.genes[gid]
        if gene.transcripts:
            res.genes_without_protein.append(gid)
    if res.genes_without_protein:
        issues.add("gene_without_protein",
                   f"{len(res.genes_without_protein)} 个基因在 PEP 中没有对应蛋白"
                   "（未丢弃，已计入报告）", pep.path)

    return res


def _select_by_transcript(idx, by_id, plan: MatchPlan, res: SelectionResult,
                          issues: IssueLog) -> None:
    """PEP ID 就是转录本 ID：转录本与蛋白一一对应，按基因分组取最长。"""
    # gene -> [(transcript_id, protein_id, length)]
    per_gene: dict[str, list[tuple[str, str, int]]] = {}
    for pid, tid in plan.p2t.items():
        rec = by_id.get(pid)
        if rec is None:
            continue
        gid = plan.p2g.get(pid, "")
        per_gene.setdefault(gid, []).append((tid, pid, rec.length_no_stop))

    for gid, cands in per_gene.items():
        _pick(gid, cands, res, issues)


def _select_by_gene(idx, by_id, plan: MatchPlan, res: SelectionResult,
                    issues: IssueLog) -> None:
    """PEP ID 是基因 ID：一个基因可能有多条蛋白，需要按长度挑，再回填转录本。

    转录本的回填规则：蛋白与转录本各自按「长度降序 + ID 码位升序」排序后顺序配对。
    这是**推定**，不是注释里明文声明的关系 —— 报告里会标 `not_longest_estimated`，
    让用户知道这一层是推断出来的。两边数量不等时逐个告警，不静默补齐。
    """
    per_gene: dict[str, list[tuple[str, str, int]]] = {}
    for pid, gid in plan.p2g.items():
        rec = by_id.get(pid)
        if rec is None:
            continue
        per_gene.setdefault(gid, []).append((pid, pid, rec.length_no_stop))

    for gid, cands in per_gene.items():
        gene = idx.genes.get(gid)
        txs = list(gene) if gene is not None else []
        if not txs:
            issues.add("transcript_missing",
                       f"基因 {gid} 有蛋白但没有任何转录本记录", gid)
            continue

        ordered_p = sorted(cands, key=lambda c: (-c[2], c[0]))
        ordered_t = sorted(txs, key=lambda t: (-t.cds_len, t.transcript_id))
        if len(ordered_p) != len(ordered_t):
            issues.add(
                "transcript_count_mismatch",
                f"基因 {gid} 的蛋白数({len(ordered_p)})与转录本数({len(ordered_t)})"
                "不一致，只能按长度推定对应关系", gid)

        triples: list[tuple[str, str, int]] = []
        rank = min(len(ordered_p), len(ordered_t))
        for k in range(rank):
            pid, _p, ln = ordered_p[k]
            tid = ordered_t[k].transcript_id
            plan.p2t[pid] = tid
            triples.append((tid, pid, ln))
        # 蛋白比转录本多的那几条：挂不上转录本，仍参与择优（ID 位置留空）
        for k in range(rank, len(ordered_p)):
            pid, _p, ln = ordered_p[k]
            triples.append(("", pid, ln))

        _pick(gid, triples, res, issues)


def _pick(gid: str, cands: list[tuple[str, str, int]], res: SelectionResult,
          issues: IssueLog, n_candidates: int | None = None) -> None:
    """在一个基因的候选里选最长；并列时按 ID 码位升序取第一个。"""
    if not cands:
        return
    # 长度降序，同长度按转录本 ID 码位升序 —— 这就是 TIE_BREAK 的落地
    ordered = sorted(cands, key=lambda c: (-c[2], c[0]))
    best_tid, best_pid, best_len = ordered[0]
    ties = [c[0] for c in ordered if c[2] == best_len]
    tie_broken = len(ties) > 1

    res.selections.append(Selection(
        gene_id=gid, transcript_id=best_tid, protein_id=best_pid, length=best_len,
        n_candidates=n_candidates if n_candidates is not None else len(cands),
        tie_broken=tie_broken, tie_ids=ties if tie_broken else []))

    if tie_broken:
        issues.add("tie_broken",
                   f"基因 {gid} 有 {len(ties)} 条转录本长度相同（{best_len}），"
                   f"按 ID 码位序取 {best_tid}", gid)

    for tid, pid, ln in ordered[1:]:
        if ln == best_len:
            res.removed.append((gid, tid, pid, ln, "tie_lost_by_id_order"))
        else:
            res.removed.append((gid, tid, pid, ln, "shorter_than_longest"))


def tie_break_report(res: SelectionResult) -> dict[str, object]:
    """并列情形的汇总，写进 cleaning_report.json。"""
    ties = [s for s in res.selections if s.tie_broken]
    return {
        "tie_break": TIE_BREAK,
        "n_tie_broken": len(ties),
        "examples": [
            {"gene": s.gene_id, "length": s.length,
             "chosen": s.transcript_id, "candidates": s.tie_ids}
            for s in ties[:20]
        ],
    }


__all__ = [
    "TIE_BREAK", "MATCH_MODES", "MATCH_MODE_LABEL",
    "MatchPlan", "Selection", "SelectionResult",
    "build_plan", "select_longest", "tie_break_report",
]

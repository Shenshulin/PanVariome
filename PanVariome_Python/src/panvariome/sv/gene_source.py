"""基因注释来源：数据库表 或 用户 GFF3。

为什么需要这层
--------------
`sv/query.py` 里只有两处真正依赖注释：

1. **基因坐标**（决定窗口 `[start-flank, end+flank]`）；
2. **CDS / UTR 片段**（决定 SV 落在 CDS 还是 UTR/Intron/Flank）。

其余（取 SV、算共享数、汇总）与注释无关。把这三点抽成接口后，
「库里的注释」和「用户临时上传的 GFF3」就能走**同一条查询链路**，
不需要复制一份查询逻辑 —— 复制出来的第二份迟早会与第一份漂移。

两个实现
--------
* `DbGeneSource`：读 `gene` / `cds` / `utr5` / `utr3` 表（建库时由 GFF 导入）；
* `GffGeneSource`：现读 GFF3，不依赖库里是否有这套注释。

后者不写库、不改库：用户给什么 GFF 就用什么，库只负责提供 SV 记录。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol, Sequence

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.cleaning.gff_parser import parse_attributes

from .query import GeneInfo

#: 与 query.py 中 `_gene_features()` 完全一致的键，保证下游 `_assign_region` 无需改动
FEATURE_LABELS = ("CDS", "5' UTR", "3' UTR")

_GENE_FEATS = {"gene", "pseudogene"}
_TX_FEATS = {"mrna", "transcript"}
_EXON_FEATS = {"exon"}
_CDS_FEATS = {"cds"}
_UTR5_FEATS = {"fiveprimeutr", "5utr", "utr5"}
_UTR3_FEATS = {"threeprimeutr", "3utr", "utr3"}


def _norm_feature(feature: str) -> str:
    """与 sv_gff 一致：去掉所有非字母数字并转小写（5'UTR -> 5utr）。"""
    return re.sub(r"[^a-z0-9]+", "", str(feature).lower())


# =============================================================================
# 接口
# =============================================================================
class GeneSource(Protocol):
    """查询所需的注释能力。实现者只需保证这三个方法。"""

    #: 界面/日志里显示的名字，例如「库内注释」或 GFF 文件名
    label: str

    def info(self, gene_id: str) -> GeneInfo | None:
        """基因坐标与特征段数；找不到返回 None。"""

    def features(self, gene: GeneInfo) -> dict[str, pd.DataFrame]:
        """`{"CDS": df, "5' UTR": df, "3' UTR": df}`，每张表含 chr/start/end。"""

    def search(self, prefix: str, n: int = 20) -> list[str]:
        """按前缀找基因 ID（界面输入提示用）。"""


# =============================================================================
# 实现一：数据库
# =============================================================================
@dataclass(slots=True)
class DbGeneSource:
    """沿用建库时导入的注释表（原行为，一字未改）。"""

    conn: object
    label: str = "数据库注释"

    def info(self, gene_id: str) -> GeneInfo | None:
        from . import query as q

        return q.gene_info(self.conn, gene_id)  # type: ignore[arg-type]

    def features(self, gene: GeneInfo) -> dict[str, pd.DataFrame]:
        from . import query as q

        return q._gene_features(self.conn, gene)  # type: ignore[arg-type]  # noqa: SLF001

    def search(self, prefix: str, n: int = 20) -> list[str]:
        from . import query as q

        return q.search_gene(self.conn, prefix, n)  # type: ignore[arg-type]


# =============================================================================
# 实现二：GFF3
# =============================================================================
@dataclass(slots=True)
class _Seg:
    start: int
    end: int


@dataclass(slots=True)
class _Tx:
    tx_id: str
    chr: str
    start: int
    end: int
    strand: str | None
    exons: list[_Seg] = field(default_factory=list)
    cds: list[_Seg] = field(default_factory=list)
    utr5: list[_Seg] = field(default_factory=list)
    utr3: list[_Seg] = field(default_factory=list)
    utr_generic: list[_Seg] = field(default_factory=list)


@dataclass(slots=True)
class _Gene:
    gene_id: str
    chr: str
    start: int
    end: int
    strand: str | None
    txs: list[_Tx] = field(default_factory=list)


def _merge(segs: list[_Seg]) -> list[_Seg]:
    """合并重叠/相邻区间（GFF 里同一段可能被多个转录本重复声明）。"""
    if not segs:
        return []
    ordered = sorted(segs, key=lambda s: (s.start, s.end))
    out = [_Seg(ordered[0].start, ordered[0].end)]
    for s in ordered[1:]:
        if s.start <= out[-1].end + 1:
            out[-1].end = max(out[-1].end, s.end)
        else:
            out.append(_Seg(s.start, s.end))
    return out


def _subtract(base: list[_Seg], cut: list[_Seg]) -> list[_Seg]:
    """`base - cut`，用于从 exon 推 UTR（GFF 常不写 UTR 行）。"""
    if not base:
        return []
    merged_cut = _merge(cut)
    out: list[_Seg] = []
    for b in _merge(base):
        pieces = [(b.start, b.end)]
        for c in merged_cut:
            nxt: list[tuple[int, int]] = []
            for s, e in pieces:
                if c.end < s or c.start > e:
                    nxt.append((s, e))
                    continue
                if s < c.start:
                    nxt.append((s, c.start - 1))
                if c.end < e:
                    nxt.append((c.end + 1, e))
            pieces = nxt
        out.extend(_Seg(s, e) for s, e in pieces if e >= s)
    return out


class GffGeneSource:
    """直接读 GFF3 的注释来源（gene / mRNA / exon / CDS / UTR）。

    解析容错取向与 `homology.cleaning.gff_parser` 一致：坏行跳过并计数，
    不因为一行格式错误就让整份注释不可用。
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(str(path))
        self.label = self.path.name
        self.genes: dict[str, _Gene] = {}
        self.by_tx: dict[str, str] = {}
        self._tx_index: dict[str, _Tx] = {}
        self.n_rows = 0
        self.n_skipped = 0
        self._load()

    # ------------------------------------------------------------------
    def _load(self) -> None:
        if not self.path.is_file():
            raise PanVariomeError(f"注释文件不存在：{self.path}")

        # 子特征（exon/CDS/UTR）先于 mRNA 出现时暂存，等 mRNA 建好再回填
        pending: dict[str, list[tuple[str, int, int]]] = {}
        with self.path.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                line = line.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 9:
                    self.n_skipped += 1
                    continue
                chrom, _src, feat, s, e, _score, strand, _frame, attr = parts[:9]
                key = _norm_feature(feat)
                try:
                    start, end = int(s), int(e)
                except ValueError:
                    self.n_skipped += 1
                    continue
                if start > end:
                    # 与 R / sv_gff 一致：反向坐标行直接跳过，不自动交换。
                    self.n_skipped += 1
                    continue
                a = parse_attributes(attr)
                self.n_rows += 1

                if key in _GENE_FEATS:
                    gid = self._pick(a, "ID", "gene_id", "Name", "gene")
                    if not gid:
                        self.n_skipped += 1
                        continue
                    g = self.genes.get(gid)
                    if g is None:
                        self.genes[gid] = _Gene(gid, chrom, start, end,
                                                strand if strand in "+-" else None)
                    else:  # 重复基因行：取并集
                        g.start = min(g.start, start)
                        g.end = max(g.end, end)
                    continue

                if key in _TX_FEATS:
                    tid = self._pick(a, "ID", "transcript_id", "Name")
                    gid = self._pick(a, "Parent", "gene_id", "gene")
                    if not tid or not gid:
                        self.n_skipped += 1
                        continue
                    g = self.genes.get(gid)
                    if g is None:  # 只有 mRNA 没有 gene 行：用转录本兜底建基因
                        g = _Gene(gid, chrom, start, end,
                                  strand if strand in "+-" else None)
                        self.genes[gid] = g
                    g.start = min(g.start, start)
                    g.end = max(g.end, end)
                    tx = _Tx(tid, chrom, start, end,
                             strand if strand in "+-" else None)
                    g.txs.append(tx)
                    self.by_tx[tid] = gid
                    self._tx_index[tid] = tx
                    continue

                parent = self._pick(a, "Parent", "transcript_id", "gene_id")
                if not parent:
                    self.n_skipped += 1
                    continue
                tx = self._tx_index.get(parent)
                if tx is None:
                    # 扁平 GFF：CDS/UTR 直接挂 gene（没有 mRNA/transcript 行）
                    gene = self.genes.get(parent)
                    if gene is not None:
                        tx = self._ensure_gene_tx(gene)
                    else:
                        pending.setdefault(parent, []).append((key, start, end))
                        continue
                self._add_child(tx, key, start, end)

        # 回填：父转录本/基因后来才出现的子特征
        for parent, items in pending.items():
            tx = self._tx_index.get(parent)
            if tx is None:
                gene = self.genes.get(parent)
                if gene is not None:
                    tx = self._ensure_gene_tx(gene)
            if tx is None:
                self.n_skipped += len(items)
                continue
            for key, start, end in items:
                self._add_child(tx, key, start, end)

        self._finalize()
        if not self.genes:
            raise PanVariomeError(
                f"这份文件里没有解析到任何基因：{self.path.name}。"
                f"请确认是 GFF3（第 3 列含 gene/mRNA）而不是纯 FASTA/BED。")

    def _ensure_gene_tx(self, gene: _Gene) -> _Tx:
        """为只有 gene + CDS/UTR 的扁平 GFF 建一个合成转录本。"""
        tid = f"__gene__{gene.gene_id}"
        tx = self._tx_index.get(tid)
        if tx is None:
            tx = _Tx(tid, gene.chr, gene.start, gene.end, gene.strand)
            gene.txs.append(tx)
            self._tx_index[tid] = tx
            self.by_tx[tid] = gene.gene_id
        return tx

    @staticmethod
    def _add_child(tx: _Tx, key: str, start: int, end: int) -> None:
        """把一条子特征挂到转录本上（不认识的类型直接忽略）。"""
        seg = _Seg(start, end)
        if key in _EXON_FEATS:
            tx.exons.append(seg)
        elif key in _CDS_FEATS:
            tx.cds.append(seg)
        elif key in _UTR5_FEATS:
            tx.utr5.append(seg)
        elif key in _UTR3_FEATS:
            tx.utr3.append(seg)
        elif key == "utr":
            tx.utr_generic.append(seg)

    def _finalize(self) -> None:
        """补全缺失信息：泛化 UTR 按链拆分；没有 exon 用 CDS 代替；没有 UTR 用 exon−CDS 推。"""
        for g in self.genes.values():
            for tx in g.txs:
                if not tx.utr5 and not tx.utr3 and tx.utr_generic:
                    # 泛化 UTR：+ 链 CDS 左侧为 5'，- 链 CDS 右侧为 5'；无 CDS 时按基因边界。
                    if tx.cds:
                        cut = (min(s.start for s in tx.cds) if tx.strand != "-"
                               else max(s.end for s in tx.cds))
                    else:
                        cut = g.start if tx.strand != "-" else g.end
                    for seg in tx.utr_generic:
                        is5 = ((seg.start > cut) if tx.strand == "-"
                               else (seg.end < cut))
                        (tx.utr5 if is5 else tx.utr3).append(seg)
                if not tx.exons and tx.cds:
                    tx.exons = list(tx.cds)
                if not tx.utr5 and not tx.utr3 and tx.exons and tx.cds:
                    outside = _subtract(tx.exons, tx.cds)
                    if outside:
                        # 按链方向切：+ 链左端为 5'，- 链右端为 5'
                        cut = min(s.start for s in tx.cds) if tx.strand != "-" \
                            else max(s.end for s in tx.cds)
                        u5: list[_Seg] = []
                        u3: list[_Seg] = []
                        for s in outside:
                            if tx.strand == "-":
                                (u5 if s.start > cut else u3).append(s)
                            else:
                                (u5 if s.end < cut else u3).append(s)
                        tx.utr5, tx.utr3 = u5, u3

    @staticmethod
    def _pick(attrs: dict[str, str], *keys: str) -> str:
        for k in keys:
            v = attrs.get(k) or attrs.get(k.lower()) or attrs.get(k.upper())
            if v:
                # GTF 的 Parent 可能写成 "g1,g2"
                return str(v).split(",")[0].strip().strip('"')
        return ""

    # ------------------------------------------------------------------
    # GeneSource 协议
    # ------------------------------------------------------------------
    def _resolve(self, gene_id: str) -> _Gene | None:
        gid = str(gene_id).strip()
        if gid in self.genes:
            return self.genes[gid]
        # 允许直接输入转录本 ID
        owner = self.by_tx.get(gid)
        return self.genes.get(owner) if owner else None

    def info(self, gene_id: str) -> GeneInfo | None:
        g = self._resolve(gene_id)
        if g is None:
            return None
        # 与 R gb_gene_info 一致：按注释行（跨转录本）计数，不再跨转录本合并。
        return GeneInfo(
            gene=g.gene_id, chr=g.chr, start=g.start, end=g.end,
            strand=g.strand, length=g.end - g.start + 1,
            n_cds=sum(len(tx.cds) for tx in g.txs),
            n_utr5=sum(len(tx.utr5) for tx in g.txs),
            n_utr3=sum(len(tx.utr3) for tx in g.txs),
        )

    def features_gene(self, g: _Gene) -> dict[str, list[_Seg]]:
        cds: list[_Seg] = []
        u5: list[_Seg] = []
        u3: list[_Seg] = []
        for tx in g.txs:
            cds.extend(tx.cds)
            u5.extend(tx.utr5)
            u3.extend(tx.utr3)
        return {"CDS": _merge(cds), "5' UTR": _merge(u5), "3' UTR": _merge(u3)}

    def features(self, gene: GeneInfo) -> dict[str, pd.DataFrame]:
        g = self._resolve(gene.gene)
        if g is None:
            return {k: pd.DataFrame(columns=["chr", "start", "end"]) for k in FEATURE_LABELS}
        raw = self.features_gene(g)
        return {
            k: pd.DataFrame(
                [{"chr": g.chr, "start": s.start, "end": s.end} for s in raw[k]],
                columns=["chr", "start", "end"],
            )
            for k in FEATURE_LABELS
        }

    def search(self, prefix: str, n: int = 20) -> list[str]:
        p = str(prefix).strip()
        if not p:
            return []
        hit = [g for g in self.genes if g.startswith(p)]
        return sorted(hit)[:n]

    # ------------------------------------------------------------------
    # 结构图用
    # ------------------------------------------------------------------
    def model(self, gene_id: str) -> dict[str, object] | None:
        """给「基因模型图」的最小数据：外显子/CDS 段与链向。"""
        g = self._resolve(gene_id)
        if g is None:
            return None
        txs = []
        for tx in g.txs:
            txs.append({
                "tx": tx.tx_id,
                "start": tx.start, "end": tx.end,
                "exons": [(s.start, s.end) for s in _merge(tx.exons)],
                "cds": [(s.start, s.end) for s in _merge(tx.cds)],
            })
        return {"gene": g.gene_id, "chr": g.chr, "start": g.start, "end": g.end,
                "strand": g.strand or "+", "transcripts": txs}

    def stats(self) -> dict[str, int]:
        return {
            "genes": len(self.genes),
            "transcripts": sum(len(g.txs) for g in self.genes.values()),
            "rows": self.n_rows,
            "skipped": self.n_skipped,
        }


def open_source(path: str | Path) -> GffGeneSource:
    """打开一份 GFF 作为注释来源（失败抛 `PanVariomeError`，信息可直接展示）。"""
    return GffGeneSource(path)


def suggest(source: GeneSource, prefix: str, n: int = 8) -> Sequence[str]:
    """统一的「你可能想找」提示。"""
    try:
        return source.search(prefix, n)
    except Exception:  # noqa: BLE001
        return []

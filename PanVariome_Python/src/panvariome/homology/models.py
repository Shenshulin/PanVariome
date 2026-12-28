"""同源基因鉴定模块的数据模型。

设计原则
--------
1. **保留原始标识，不覆盖不猜测**。任务书第九节第 7 条要求「所有结果必须保留原始
   Gene ID 和 Protein ID 映射」，所以这里同时存 `gene_id` / `transcript_id` /
   `protein_id` 三个原始字符串，外加一个可选的标准化 ID，任何一步都不许把原始值丢掉。
2. **不确定即告警，不静默**。任务书第九节第 10 条：GFF3/PEP 的 ID 关系不确定时
   生成警告并要求用户检查。所有「对不上」的情形都进 `issues`（结构化），
   而不是 `pass` 掉或者塞进日志。
3. **不用 FASTA 记录顺序推断关系**（任务书 Stage 1 明文禁止）。`Protein` 只记
   header 里的 ID 与描述，顺序仅作文件内定位用，不参与任何语义判断。

与现有 `sv/gff.py` 的关系
--------------------------
`sv/gff.py::read_gff` 服务于 SV 区域判定，源码注释写明「不区分转录本」，只输出扁平的
gene + cds/utr 区间。同源鉴定需要 gene→mRNA→CDS 的**父子关系**才能选最长转录本，
所以这里另建一套解析，不复用也不修改 `sv/gff.py`。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterator

# =============================================================================
# 告警（结构化，不用裸字符串）
# =============================================================================


@dataclass(slots=True)
class Issue:
    """一条「需要人工确认」的记录。

    `code` 是稳定的机器可读标识（测试与报告按它分类），`detail` 是给人看的一句话，
    `where` 指出出问题的位置（文件:行号 或 ID），便于用户直接定位。
    """

    code: str
    detail: str
    where: str = ""
    count: int = 1

    def as_row(self) -> dict[str, object]:
        return {"code": self.code, "where": self.where,
                "detail": self.detail, "count": self.count}


class IssueLog:
    """按 `code` 聚合的告警容器。

    同一类问题可能出现上万次（真实注释里孤儿转录本很常见），逐条存会把报告撑爆，
    所以按 `code` 聚合计数，只保留前若干条样例位置。
    """

    #: 每类问题最多保留多少条样例
    MAX_SAMPLES = 20

    def __init__(self) -> None:
        self._by_code: dict[str, Issue] = {}
        self._samples: dict[str, list[str]] = {}

    def add(self, code: str, detail: str, where: str = "") -> None:
        cur = self._by_code.get(code)
        if cur is None:
            self._by_code[code] = Issue(code=code, detail=detail, where=where, count=1)
            self._samples[code] = [where] if where else []
        else:
            cur.count += 1
            bucket = self._samples[code]
            if where and len(bucket) < self.MAX_SAMPLES:
                bucket.append(where)

    def __bool__(self) -> bool:
        return bool(self._by_code)

    def __len__(self) -> int:
        return len(self._by_code)

    @property
    def total(self) -> int:
        """告警总条数（按事件计，不是按类别计）。"""
        return sum(i.count for i in self._by_code.values())

    def codes(self) -> list[str]:
        return list(self._by_code)

    def get(self, code: str) -> Issue | None:
        return self._by_code.get(code)

    def samples(self, code: str) -> list[str]:
        return list(self._samples.get(code, ()))

    def rows(self) -> list[dict[str, object]]:
        """按出现顺序展开成可直接写 TSV/JSON 的行。"""
        return [i.as_row() for i in self._by_code.values()]

    def summary(self) -> dict[str, int]:
        return {i.code: i.count for i in self._by_code.values()}


# =============================================================================
# GFF3
# =============================================================================


@dataclass(slots=True)
class Transcript:
    """一条 mRNA / transcript 记录（GFF3 的 `mRNA`、`transcript` 等）。"""

    transcript_id: str
    gene_id: str
    chr: str
    start: int
    end: int
    strand: str | None = None
    feature: str = "mRNA"
    #: CDS 区段数（外显子编码片段个数，不等于 exon 个数）
    n_cds: int = 0
    #: exon 记录数
    n_exon: int = 0
    #: CDS 累加长度（1-based closed：`end - start + 1`）
    cds_len: int = 0
    #: 来源行号（GFF3 第几行，1-based），便于回溯
    line_no: int = 0
    #: GFF3 第 2 列 source（Phase 2 起保留；此前被解析循环丢弃）
    source: str = ""
    #: CDS 坐标段 `(chr, start, end, strand)`；与 `n_cds`/`cds_len` 并列，
    #: 供统一注释模型还原 gene→transcript→CDS 层级（1-based closed）
    cds_segments: list[tuple[str, int, int, str | None]] = field(default_factory=list)

    @property
    def span(self) -> int:
        """基因组跨度（不是 CDS 长度，仅用于诊断）。"""
        return max(0, self.end - self.start + 1)


@dataclass(slots=True)
class Gene:
    """一个基因及其全部转录本。

    `transcripts` 用 dict 保序（Python 3.7+ 语义），**顺序 = GFF3 中出现的顺序**。
    这个顺序只用于「同长度转录本并列时给出稳定的展示顺序」，真正的择优规则在
    `transcript_selector` 里，不依赖它 —— 任务书明确禁止用文件顺序推断关系。
    """

    gene_id: str
    chr: str
    start: int
    end: int
    strand: str | None = None
    feature: str = "gene"
    line_no: int = 0
    #: GFF3 第 2 列 source；重复 gene 行保留首次出现的值，不覆盖
    source: str = ""
    transcripts: dict[str, Transcript] = field(default_factory=dict)

    def add(self, tx: Transcript) -> None:
        self.transcripts[tx.transcript_id] = tx

    @property
    def n_transcripts(self) -> int:
        return len(self.transcripts)

    def __iter__(self) -> Iterator[Transcript]:
        return iter(self.transcripts.values())


@dataclass(slots=True)
class GffIndex:
    """GFF3 解析结果。

    `genes` 保序；`order` 是基因 ID 的文件顺序（显式存一份，避免调用方依赖 dict 迭代
    顺序的语义）。`feature_counts` 是全文件各类 feature 的原始计数（报告要展示，
    也能一眼看出文件是 GFF3 还是 GTF）。
    """

    path: str = ""
    genes: dict[str, Gene] = field(default_factory=dict)
    order: list[str] = field(default_factory=list)
    feature_counts: dict[str, int] = field(default_factory=dict)
    n_rows: int = 0
    n_comment: int = 0
    issues: IssueLog = field(default_factory=IssueLog)
    #: 检测到的格式：`gff3` / `gtf`
    fmt: str = "gff3"
    #: 全文件出现过的 GFF 第 2 列 source（去重排序，仅作 provenance，不用于推断）
    source_values: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.genes)

    @property
    def n_genes(self) -> int:
        return len(self.genes)

    @property
    def n_transcripts(self) -> int:
        return sum(g.n_transcripts for g in self.genes.values())

    def get(self, gene_id: str) -> Gene | None:
        return self.genes.get(gene_id)

    def transcripts(self) -> Iterator[Transcript]:
        for gid in self.order:
            yield from self.genes[gid]

    def chroms(self) -> list[str]:
        return sorted({g.chr for g in self.genes.values()})


# =============================================================================
# 蛋白序列
# =============================================================================


@dataclass(slots=True)
class Protein:
    """一条蛋白记录。

    * `protein_id`：header 第一个空白前的 token（BLAST/HMMER 认的就是这个）
    * `description`：header 其余部分（原样保留，不参与任何判断）
    * `seq`：拼接后的原始序列（**未清洗**，`*` 仍在）
    * `line_no`：记录在文件中第几行开始，便于回溯

    `*` 的两个计数在解析时就分开记好（任务书 Stage 1 要求「清理前统计末端和内部
    `*` 的数量」）。下游一律读这两个字段，不再自己扫序列 —— 避免不同阶段对
    「哪些 `*` 算末端」给出不一致的判断。
    """

    protein_id: str
    description: str = ""
    seq: str = ""
    line_no: int = 0
    #: 序列**末尾**连续 `*` 的个数（正常的终止符）
    n_terminal_stop: int = 0
    #: 序列**内部**（非末尾）`*` 的个数 —— 每个都意味着序列可疑，不得当正常蛋白
    n_internal_stop: int = 0

    @property
    def length(self) -> int:
        """序列长度（含 `*`，这就是「最长转录本」比较所用的长度）。"""
        return len(self.seq)

    @property
    def length_no_stop(self) -> int:
        """去掉末端 `*` 后的长度 —— 报告里的「有效长度」。"""
        return len(self.seq) - self.n_terminal_stop

    @property
    def has_internal_stop(self) -> bool:
        return self.n_internal_stop > 0


@dataclass(slots=True)
class PepFile:
    """一个蛋白 FASTA 文件的解析结果（保留重复 ID 与文件顺序）。"""

    path: str = ""
    records: list[Protein] = field(default_factory=list)
    issues: IssueLog = field(default_factory=IssueLog)

    def __len__(self) -> int:
        return len(self.records)

    def __iter__(self) -> Iterator[Protein]:
        return iter(self.records)

    def ids(self) -> list[str]:
        return [r.protein_id for r in self.records]

    def by_id(self) -> dict[str, Protein]:
        """转 dict；重复 ID 时保留**第一个**（与 `pangenome.fasta.Fasta.get` 一致）。"""
        out: dict[str, Protein] = {}
        for r in self.records:
            out.setdefault(r.protein_id, r)
        return out

    def duplicates(self) -> dict[str, int]:
        """重复 ID → 出现次数（只列重复项）。"""
        seen: dict[str, int] = {}
        for r in self.records:
            seen[r.protein_id] = seen.get(r.protein_id, 0) + 1
        return {k: v for k, v in seen.items() if v > 1}


__all__ = [
    "Issue", "IssueLog",
    "Transcript", "Gene", "GffIndex",
    "Protein", "PepFile",
]

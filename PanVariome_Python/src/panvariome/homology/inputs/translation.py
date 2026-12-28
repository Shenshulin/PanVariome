"""从基因组 DNA FASTA + GFF3 CDS 段翻译蛋白（Phase 2 新增能力）。

只做「按 GFF3 CDS 坐标取序列 → 按链取互补 → 翻译」这一件事：

* 不选择最长转录本（那是 `cleaning.transcript_selector` 的职责）；
* 不清洗内部终止符（那是 `cleaning.sequence_cleaner` 的职责）；
* 不猜 ID、不推断亚基因组；异常 CDS、内部终止、缺失序列逐条记录到
  `TranslationIssue`，由 preparation 写进 `input_validation.json`。

遗传密码表用标准码；遇到非 ACGT（N 等）翻译为 `X`，长度不被整除时截掉
末尾不足 3 个碱基并记 issue。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..cleaning.gff_parser import read_gff3
from ..models import Transcript
from ...pangenome.fasta import read_fasta

#: 标准遗传密码（DNA 编码）
CODON_TABLE: dict[str, str] = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_bases):
    for _j, _b in enumerate(_bases):
        for _k, _c in enumerate(_bases):
            CODON_TABLE[_a + _b + _c] = _aas[_i * 16 + _j * 4 + _k]

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(slots=True)
class TranslationIssue:
    transcript_id: str
    code: str
    message: str

    def to_dict(self) -> dict[str, str]:
        return {"transcript_id": self.transcript_id, "code": self.code,
                "message": self.message}


@dataclass(slots=True)
class TranslationResult:
    proteins: dict[str, str] = field(default_factory=dict)
    issues: list[TranslationIssue] = field(default_factory=list)
    n_transcripts: int = 0
    n_translated: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_transcripts": self.n_transcripts,
            "n_translated": self.n_translated,
            "issues": [i.to_dict() for i in self.issues],
        }


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def translate(seq: str) -> tuple[str, bool]:
    """翻译一条 CDS；返回 `(蛋白, 是否有非 ACGT 碱基)`。"""
    upper = seq.upper()
    unknown = any(b not in "ACGT" for b in upper)
    out: list[str] = []
    for i in range(0, len(upper) - 2, 3):
        out.append(CODON_TABLE.get(upper[i:i + 3], "X"))
    return "".join(out), unknown


def _cds_sequence(tx: Transcript, contigs: dict[str, str]) -> tuple[str, list[TranslationIssue]]:
    """按 CDS 段坐标拼接一条转录本的编码序列（1-based closed）。"""
    issues: list[TranslationIssue] = []
    pieces: list[str] = []
    for chrom, start, end, strand in tx.cds_segments:
        seq = contigs.get(chrom)
        if seq is None:
            issues.append(TranslationIssue(
                tx.transcript_id, "contig_missing",
                f"DNA FASTA 中找不到 {chrom}（CDS {start}-{end}）"))
            continue
        if start < 1 or end > len(seq) or start > end:
            issues.append(TranslationIssue(
                tx.transcript_id, "cds_out_of_range",
                f"CDS {chrom}:{start}-{end} 超出序列长度 {len(seq)}"))
            continue
        pieces.append(seq[start - 1:end])
    if not pieces:
        return "", issues
    coding = "".join(pieces)
    if (tx.strand or "").startswith("-"):
        coding = reverse_complement(coding)
    if len(coding) % 3:
        issues.append(TranslationIssue(
            tx.transcript_id, "cds_not_multiple_of_three",
            f"CDS 总长 {len(coding)} 不是 3 的倍数，末尾 {len(coding) % 3} bp 已忽略"))
    return coding, issues


def _write_translated_fasta(proteins: dict[str, str], write_fasta: Path) -> None:
    write_fasta.parent.mkdir(parents=True, exist_ok=True)
    with write_fasta.open("w", encoding="utf-8", newline="\n") as fh:
        for pid, seq in proteins.items():
            fh.write(f">{pid} translated_from_cds\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def _iter_fasta_records(path: str | Path):
    import gzip

    p = Path(path)
    opener = (lambda: gzip.open(p, "rt", encoding="utf-8", errors="replace")) \
        if p.suffix.lower() == ".gz" else \
        (lambda: p.open("r", encoding="utf-8", errors="replace"))
    cur_id = ""
    chunks: list[str] = []
    with opener() as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if cur_id:
                    yield cur_id, "".join(chunks)
                header = line[1:].strip()
                cur_id = header.split(None, 1)[0] if header else ""
                chunks = []
            elif cur_id:
                chunks.append("".join(line.split()))
    if cur_id:
        yield cur_id, "".join(chunks)


def translate_cds_records(
    cds_path: str | Path,
    *,
    write_fasta: Path | None = None,
) -> TranslationResult:
    """直接翻译用户提供的 CDS FASTA（按 ID 保留最长 CDS 记录）。"""
    out = TranslationResult()
    best: dict[str, str] = {}
    order: list[str] = []
    seen: dict[str, int] = {}
    for ident, seq in _iter_fasta_records(cds_path):
        if not ident:
            continue
        seen[ident] = seen.get(ident, 0) + 1
        upper = seq.upper()
        if ident not in best:
            best[ident] = upper
            order.append(ident)
        elif len(upper) > len(best[ident]):
            best[ident] = upper
    for ident in order:
        if seen.get(ident, 0) > 1:
            out.issues.append(TranslationIssue(
                ident, "duplicate_cds_id",
                f"CDS FASTA 中 {ident} 出现 {seen[ident]} 次，按最长序列翻译"))
        coding = best.get(ident, "")
        out.n_transcripts += 1
        if not coding:
            out.issues.append(TranslationIssue(ident, "empty_cds", "CDS 序列为空，跳过"))
            continue
        if len(coding) % 3:
            out.issues.append(TranslationIssue(
                ident, "cds_not_multiple_of_three",
                f"CDS 总长 {len(coding)} 不是 3 的倍数，末尾 {len(coding) % 3} bp 已忽略"))
        protein, unknown = translate(coding)
        if unknown:
            out.issues.append(TranslationIssue(
                ident, "ambiguous_base", "CDS 含非 ACGT 碱基，翻译为 X"))
        if "*" in protein[:-1]:
            out.issues.append(TranslationIssue(
                ident, "internal_stop",
                f"翻译结果含 {protein[:-1].count('*')} 个内部终止符，交由清洗层处理"))
        protein = protein.rstrip("*")
        if not protein:
            out.issues.append(TranslationIssue(ident, "empty_protein", "翻译结果为空，跳过"))
            continue
        out.proteins[ident] = protein
        out.n_translated += 1
    if write_fasta is not None:
        _write_translated_fasta(out.proteins, write_fasta)
    return out


def translate_cds_fasta(
    dna_path: str | Path,
    gff_path: str | Path,
    *,
    write_fasta: Path | None = None,
) -> TranslationResult:
    """按 GFF3 CDS 段从 DNA FASTA 翻译全部转录本。

    `write_fasta` 给定时把结果写成蛋白 FASTA（ID = 转录本 ID），供
    `run_clean` 直接复用；返回值的 `proteins` 也可在内存里比对。
    """
    out = TranslationResult()
    idx = read_gff3(gff_path)
    dna = read_fasta(dna_path)
    contigs: dict[str, str] = {}
    for cid, seq in dna.items():
        if cid not in contigs:
            contigs[cid] = seq.upper()
        elif contigs[cid] != seq.upper():
            out.issues.append(TranslationIssue(
                cid, "duplicate_contig", "DNA FASTA 中 contig ID 重复且序列不同"))

    for tx in idx.transcripts():
        out.n_transcripts += 1
        if not tx.cds_segments:
            out.issues.append(TranslationIssue(
                tx.transcript_id, "no_cds", "转录本没有 CDS 段，跳过翻译"))
            continue
        coding, issues = _cds_sequence(tx, contigs)
        out.issues.extend(issues)
        if not coding:
            continue
        protein, unknown = translate(coding)
        if unknown:
            out.issues.append(TranslationIssue(
                tx.transcript_id, "ambiguous_base", "CDS 含非 ACGT 碱基，翻译为 X"))
        if "*" in protein[:-1]:
            out.issues.append(TranslationIssue(
                tx.transcript_id, "internal_stop",
                f"翻译结果含 {protein[:-1].count('*')} 个内部终止符，交由清洗层处理"))
        protein = protein.rstrip("*")
        if not protein:
            out.issues.append(TranslationIssue(
                tx.transcript_id, "empty_protein", "翻译结果为空，跳过"))
            continue
        out.proteins[tx.transcript_id] = protein
        out.n_translated += 1

    if write_fasta is not None:
        _write_translated_fasta(out.proteins, write_fasta)
    return out


__all__ = [
    "CODON_TABLE", "TranslationIssue", "TranslationResult",
    "reverse_complement", "translate", "translate_cds_fasta",
    "translate_cds_records",
]

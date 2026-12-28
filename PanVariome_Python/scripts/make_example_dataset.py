"""生成 Module B 的最小可用示例数据集（`data/examples/module_b/`）。

为什么需要它
------------
本机的真实 GFF3（`Bnascaffold…ZS`）与真实蛋白组（`GSBRNA2T…`）属于**两套注释
发布**，ID 完全对不上。新用户第一次用 GUI 若随手选这两份，会在清洗第一步失败。

所以这里提供一份**内部自洽**的小数据集，让「加载示例数据 → 跑通全流程」成为
第一次使用的默认路径。

数据来源与诚实边界
------------------
* **蛋白序列全部真实**：取自仓库内 `tests/golden/hmmer_fixtures/pkinase_proteome.faa`
  的 8 条 UniProt 序列（人源激酶 ABL1/EGFR/SRC/AKT1/AKT3、鸡溶菌酶、人胰岛素、
  大肠杆菌核糖体蛋白 S4）。
* **基因结构是构造的**：坐标、外显子切分、基因/转录本编号都是为了让示例可跑而
  编出来的，**不代表任何真实基因位点**。
* 因此本数据集只能用于**软件演示与回归测试**，不能作为生物学结论的依据。
  这一点同时写进 `README.md` 与 `metadata.json`。

生成规则（可复现）
------------------
* 每个转录本的 CDS 总长 = 3 ×（去掉 `*` 后的蛋白长度），保证长度自洽；
* 基因间留 500 bp 间隔，按出现顺序线性排布，跨 chr1 / chr2 两条假染色体；
* `-` 链基因的外显子按坐标**降序**书写（GFF3 惯例）；
* 一切随机性都没有：同样的输入必然产出同样的文件。
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC_FASTA = ROOT / "tests" / "golden" / "hmmer_fixtures" / "pkinase_proteome.faa"
OUT_DIR = ROOT / "data" / "examples" / "module_b"


# =============================================================================
# 读真实序列
# =============================================================================
def read_fasta(path: Path) -> dict[str, str]:
    """极简 FASTA 读取：返回 `{第一个空格前的 ID: 序列}`。"""
    seqs: dict[str, str] = {}
    cur = ""
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur:
                seqs[cur] = "".join(buf)
            cur = line[1:].split()[0]
            buf = []
        elif line.strip():
            buf.append(line.strip())
    if cur:
        seqs[cur] = "".join(buf)
    return seqs


#: UniProt 登录号 → 本数据集里的角色
P_ROLES = {
    "P0A7V8": "RS4_ECOLI   核糖体蛋白 S4（非激酶，单转录本基线 / 内部终止模板）",
    "P00698": "LYSC_CHICK  鸡溶菌酶（多转录本、择长演示）",
    "P01308": "INS_HUMAN   人胰岛素（多转录本、等长并列演示）",
    "P12931": "SRC_HUMAN   酪氨酸激酶 SRC（末端终止符演示）",
    "P00533": "EGFR_HUMAN  表皮生长因子受体（Pfam Pkinase 阳性 + 家族成员）",
    "P00519": "ABL1_HUMAN  酪氨酸激酶 ABL1（Pfam Pkinase 阳性 + 家族成员）",
    "Q9Y243": "AKT3_HUMAN  RAC-gamma 激酶（Pfam Pkinase 阳性 + 家族成员）",
    "P31749": "AKT1_HUMAN  RAC-alpha 激酶（家族参考序列）",
}


@dataclass(slots=True)
class Tx:
    """一条转录本（= 一条蛋白记录）。"""

    gene: str
    tx: str
    protein: str
    seq: str
    note: str
    #: 写进 FASTA defline 的**纯 ASCII** 说明。
    #: BLAST+ 解析不了含中文的 defline（见 cleaning/id_mapper.ascii_safe），
    #: 所以示例数据的 header 一律英文，中文用途说明只放 metadata.json。
    ascii_note: str


def build_spec() -> list[Tx]:
    """按「代表性用例」清单构造 10 个基因 / 12 条转录本。"""
    s = read_fasta(SRC_FASTA)
    rs4 = s["sp|P0A7V8|RS4_ECOLI"]
    lyso = s["sp|P00698|LYSC_CHICK"]
    ins = s["sp|P01308|INS_HUMAN"]
    src = s["sp|P12931|SRC_HUMAN"]
    egfr = s["sp|P00533|EGFR_HUMAN"]
    abl1 = s["sp|P00519|ABL1_HUMAN"]
    akt3 = s["sp|Q9Y243|AKT3_HUMAN"]

    # 等长并列：把末位残基换掉，长度不变
    ins_alt = ins[:-1] + ("K" if ins[-1] != "K" else "R")

    return [
        Tx("DEMO01G0010", "DEMO01T0010", "DEMO01P0010", rs4,
           "单转录本基因（基线）", "single-transcript baseline"),
        Tx("DEMO01G0020", "DEMO01T0020", "DEMO01P0020", lyso,
           "多转录本：长转录本（147 aa），应被选中", "multi-transcript longest (147 aa)"),
        Tx("DEMO01G0020", "DEMO01T0021", "DEMO01P0021", lyso[:90],
           "多转录本：短转录本（90 aa），应落选", "multi-transcript shorter (90 aa)"),
        Tx("DEMO01G0030", "DEMO01T0030", "DEMO01P0030", ins,
           "等长并列：T0030 与 T0031 均 110 aa", "equal-length tie candidate A (110 aa)"),
        Tx("DEMO01G0030", "DEMO01T0031", "DEMO01P0031", ins_alt,
           "等长并列：靠 ID 码位序打破平局（T0030 胜）", "equal-length tie candidate B (110 aa)"),
        Tx("DEMO01G0040", "DEMO01T0040", "DEMO01P0040", src + "*",
           "末端终止符：清洗时去掉 `*`", "terminal stop symbol"),
        Tx("DEMO01G0050", "DEMO01T0050", "DEMO01P0050", rs4[:100] + "*" + rs4[100:],
           "内部终止符：标记异常，默认不进可用集合", "internal stop symbol (abnormal)"),
        Tx("DEMO01G0060", "DEMO01T0060", "DEMO01P0060", egfr[:400] + "XXX",
           "含模糊码 X：合法但不确定，仅提示不替换", "ambiguous residue X"),
        Tx("DEMO01G0070", "DEMO01T0070", "DEMO01P0070", egfr,
           "Pfam Pkinase 阳性 + 家族成员", "Pkinase positive, family member"),
        Tx("DEMO01G0080", "DEMO01T0080", "DEMO01P0080", abl1,
           "Pfam Pkinase 阳性 + 家族成员", "Pkinase positive, family member"),
        Tx("DEMO01G0090", "DEMO01T0090", "DEMO01P0090", akt3,
           "Pfam Pkinase 阳性 + 家族成员", "Pkinase positive, family member"),
        Tx("DEMO01G0100", "DEMO01T0100", "DEMO01P0100", rs4[:180],
           "阴性对照：非激酶，Pfam 应无命中", "negative control, non-kinase"),
    ]


# =============================================================================
# 造基因结构
# =============================================================================
@dataclass(slots=True)
class GeneLayout:
    gene: str
    chrom: str
    strand: str
    start: int
    end: int
    exons: list[tuple[int, int]]  # 按书写顺序（- 链为降序）


#: 基因排布：gene -> (染色体, 链)
GENE_PLACEMENT = {
    "DEMO01G0010": ("chr1", "+"),
    "DEMO01G0020": ("chr1", "+"),
    "DEMO01G0030": ("chr1", "-"),
    "DEMO01G0040": ("chr1", "+"),
    "DEMO01G0050": ("chr2", "+"),
    "DEMO01G0060": ("chr2", "+"),
    "DEMO01G0070": ("chr2", "-"),
    "DEMO01G0080": ("chr2", "+"),
    "DEMO01G0090": ("chr2", "+"),
    "DEMO01G0100": ("chr2", "+"),
}

#: 基因间隔（bp）
GENE_GAP = 500
#: 内含子长度（bp），用于把 CDS 切成多外显子
INTRON = 120


def layout_genes(txs: list[Tx]) -> dict[str, GeneLayout]:
    """按转录本长度算 CDS 总长，再线性排布到染色体上。"""
    # 先算每条转录本的 CDS 总长（去 `*` 后 × 3）
    cds_len: dict[str, int] = {t.tx: 3 * len(t.seq.replace("*", "")) for t in txs}

    # 每个基因取最长转录本的 CDS 长作为基因体长度（与「基因跨度≥任一转录本」一致）
    gene_len: dict[str, int] = {}
    for t in txs:
        gene_len[t.gene] = max(gene_len.get(t.gene, 0), cds_len[t.tx])

    cursors = {"chr1": 1, "chr2": 1}
    layouts: dict[str, GeneLayout] = {}
    for gene, (chrom, strand) in GENE_PLACEMENT.items():
        total = gene_len[gene]
        n_exon = 1 if total <= 400 else (2 if total <= 1500 else 3)
        # 外显子长度：均分，余数给最后一个
        base = total // n_exon
        exon_bp = [base] * (n_exon - 1) + [total - base * (n_exon - 1)]

        start = cursors[chrom]
        exons: list[tuple[int, int]] = []
        pos = start
        for i, bp in enumerate(exon_bp):
            exons.append((pos, pos + bp - 1))
            pos += bp
            if i != n_exon - 1:
                pos += INTRON
        end = exons[-1][1]
        if strand == "-":
            exons = sorted(exons, reverse=True)  # GFF3 惯例：负链降序

        layouts[gene] = GeneLayout(gene=gene, chrom=chrom, strand=strand,
                                   start=start, end=end, exons=exons)
        cursors[chrom] = end + GENE_GAP
    return layouts


def tx_cds_segments(gene: GeneLayout, cds_total: int) -> list[tuple[int, int]]:
    """把某条转录本的 CDS 长映射到该基因的外显子区间上（前 n 个外显子够用即止）。"""
    out: list[tuple[int, int]] = []
    remain = cds_total
    for s, e in gene.exons:
        if remain <= 0:
            break
        take = min(remain, e - s + 1)
        if gene.strand == "-":
            out.append((e - take + 1, e))
        else:
            out.append((s, s + take - 1))
        remain -= take
    return out


# =============================================================================
# 写出
# =============================================================================
def write_gff3(txs: list[Tx], layouts: dict[str, GeneLayout], path: Path) -> None:
    lines = [
        "##gff-version 3",
        "## PanVariome Module B 示例数据集（构造结构 + 真实蛋白序列）",
        "## 详见同目录 README.md 与 metadata.json：坐标不代表任何真实基因位点",
    ]
    seen_genes: set[str] = set()
    for t in txs:
        g = layouts[t.gene]
        if t.gene not in seen_genes:
            seen_genes.add(t.gene)
            lines.append(
                f"{g.chrom}\tPanVariome\tgene\t{g.start}\t{g.end}\t.\t{g.strand}\t.\t"
                f"ID={t.gene};Name={t.gene}")
        segs = tx_cds_segments(g, 3 * len(t.seq.replace("*", "")))
        tx_start = min(s for s, _ in segs)
        tx_end = max(e for _, e in segs)
        lines.append(
            f"{g.chrom}\tPanVariome\tmRNA\t{tx_start}\t{tx_end}\t.\t{g.strand}\t.\t"
            f"ID={t.tx};Parent={t.gene};Name={t.tx}")
        for i, (s, e) in enumerate(segs, 1):
            lines.append(
                f"{g.chrom}\tPanVariome\texon\t{s}\t{e}\t.\t{g.strand}\t.\t"
                f"ID={t.tx}.exon{i};Parent={t.tx}")
            phase = 0
            lines.append(
                f"{g.chrom}\tPanVariome\tCDS\t{s}\t{e}\t.\t{g.strand}\t{phase}\t"
                f"ID=cds.{t.tx};Parent={t.tx}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_fasta(txs: list[Tx], path: Path, width: int = 60) -> None:
    chunks: list[str] = []
    for t in txs:
        chunks.append(f">{t.tx} {t.ascii_note}")
        seq = t.seq
        for i in range(0, len(seq), width):
            chunks.append(seq[i:i + width])
    path.write_text("\n".join(chunks) + "\n", encoding="utf-8")


def write_reference(ref_dir: Path) -> None:
    """家族参考集：两条真实激酶（AKT1 与 SRC）。"""
    s = read_fasta(SRC_FASTA)
    ref_dir.mkdir(parents=True, exist_ok=True)
    # defline 用纯 ASCII：BLAST+ 建库时会拒绝含中文的 header
    picks = [
        ("sp|P31749|AKT1_HUMAN", "AKT1_HUMAN", "RAC-alpha serine/threonine kinase"),
        ("sp|P12931|SRC_HUMAN", "SRC_HUMAN", "tyrosine kinase SRC"),
    ]
    out = ["# family reference: real UniProt sequences for B1 / C2 demo"]
    for key, name, desc in picks:
        out.append(f">{name} {desc} | {key}")
        seq = s[key]
        for i in range(0, len(seq), 60):
            out.append(seq[i:i + 60])
    (ref_dir / "family_reference.fasta").write_text("\n".join(out) + "\n", encoding="utf-8")


def write_metadata(txs: list[Tx], layouts: dict[str, GeneLayout], path: Path) -> None:
    genes: list[dict[str, object]] = []
    seen: dict[str, list[Tx]] = {}
    for t in txs:
        seen.setdefault(t.gene, []).append(t)
    for gene, group in seen.items():
        g = layouts[gene]
        genes.append({
            "gene_id": gene,
            "chrom": g.chrom,
            "strand": g.strand,
            "start": g.start,
            "end": g.end,
            "n_exons_in_longest": len(g.exons),
            "n_transcripts": len(group),
            "transcripts": [
                {"transcript_id": t.tx, "protein_id": t.protein,
                 "length_aa": len(t.seq), "purpose": t.note}
                for t in group
            ],
        })
    payload = {
        "name": "PanVariome Module B 示例数据集",
        "version": 1,
        "built_at": "2026-11-19",
        "purpose": [
            "新用户第一次使用时的默认可跑数据（GUI「加载示例数据」按钮）",
            "GUI 与 CLI 的端到端回归测试夹具",
        ],
        "provenance": {
            "protein_sequences": {
                "source": "tests/golden/hmmer_fixtures/pkinase_proteome.faa",
                "origin": "UniProt/Swiss-Prot 真实序列（人源激酶 ABL1/EGFR/SRC/AKT1/AKT3、"
                          "鸡溶菌酶、人胰岛素、大肠杆菌核糖体蛋白 S4）",
                "modifications": [
                    "末端/内部插入 `*`（G0040、G0050）",
                    "截短（G0020 的 T0021、G0060、G0100）",
                    "末位残基替换（G0030 的 T0031，用于制造等长并列）",
                    "追加 `XXX`（G0060，制造 IUPAC 模糊码）",
                ],
                "license": "UniProt 数据以 CC BY 4.0 提供",
            },
            "gene_structure": {
                "source": "本脚本生成",
                "note": "坐标、外显子切分、基因/转录本编号均为构造，"
                        "**不代表任何真实基因位点**，不得用于生物学结论",
                "cds_length_rule": "CDS 总长 = 3 ×（去 `*` 后的蛋白长度）",
                "intron_length": INTRON,
                "gene_gap": GENE_GAP,
            },
            "pfam_model": {
                "file": "reference/Pkinase.hmm",
                "accession": "PF00069.32",
                "length": 262,
                "gathering_threshold": 31.7,
                "license": "Pfam 数据库以 CC0 1.0 提供",
            },
        },
        "counts": {
            "genes": len(seen),
            "transcripts": len(txs),
            "proteins": len(txs),
            "chromosomes": len({g.chrom for g in layouts.values()}),
        },
        "coverage_matrix": {
            "single_transcript": ["DEMO01G0010", "DEMO01G0040", "DEMO01G0050",
                                  "DEMO01G0060", "DEMO01G0070", "DEMO01G0080",
                                  "DEMO01G0090", "DEMO01G0100"],
            "multi_transcript": ["DEMO01G0020", "DEMO01G0030"],
            "different_lengths": ["DEMO01G0020"],
            "equal_length_tie": ["DEMO01G0030"],
            "terminal_stop": ["DEMO01G0040"],
            "internal_stop": ["DEMO01G0050"],
            "ambiguous_chars": ["DEMO01G0060"],
            "pfam_positive": ["DEMO01G0070", "DEMO01G0080", "DEMO01G0090"],
            "family_member": ["DEMO01G0070", "DEMO01G0080", "DEMO01G0090"],
            "negative_control": ["DEMO01G0100"],
        },
        "genes": genes,
    }
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    txs = build_spec()
    layouts = layout_genes(txs)

    write_gff3(txs, layouts, OUT_DIR / "example.gff3")
    write_fasta(txs, OUT_DIR / "example.proteins.fasta")
    write_reference(OUT_DIR / "reference")
    write_metadata(txs, layouts, OUT_DIR / "metadata.json")

    # Pfam 模型直接拷一份，示例目录自包含
    hmm_src = ROOT / "tests" / "golden" / "hmmer_fixtures" / "Pkinase.hmm"
    (OUT_DIR / "reference" / "Pkinase.hmm").write_bytes(hmm_src.read_bytes())

    n_genes = len({t.gene for t in txs})
    print(f"写出 {OUT_DIR}")
    print(f"  基因 {n_genes} / 转录本 {len(txs)} / 染色体 2")
    for g, lay in layouts.items():
        n_tx = sum(1 for t in txs if t.gene == g)
        print(f"  {g}  {lay.chrom}:{lay.start}-{lay.end} ({lay.strand}) "
              f"外显子 {len(lay.exons)} 转录本 {n_tx}")


if __name__ == "__main__":
    main()

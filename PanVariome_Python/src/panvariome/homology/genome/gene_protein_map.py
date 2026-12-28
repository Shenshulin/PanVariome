"""统一 Gene / Transcript / Protein ID 映射表（Phase 2）。

既有 `cleaning.id_mapper.MAPPING_COLUMNS`（12 列）是硬契约，测试钉死了列名与顺序。
因此这里**不修改原表**，而是另写一张扩展表：前 12 列逐字不变，尾部追加 5 列

    Genome_ID / Assembly / Subgenome / Annotation_Source / Chromosome

下游想拿染色体或亚基因组，只通过 `Protein_ID` 关联这张表；绝不在 B1 / B2
三套结果表里各存一份元数据列，避免再次产生列分叉。旧表（12 列）读取时自动补齐空列，
历史产物无需重跑即可被新代码消费。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from ..cleaning.id_mapper import MAPPING_COLUMNS, build_mapping, write_tsv

#: 追加列（顺序固定）
GENOME_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Assembly", "Subgenome", "Annotation_Source", "Chromosome",
)

#: 扩展映射表完整列序 = 旧 12 列 + 新 5 列
EXTENDED_MAPPING_COLUMNS: tuple[str, ...] = MAPPING_COLUMNS + GENOME_COLUMNS

#: 扩展表文件名（与旧 `gene_transcript_mapping.tsv` 并存，不覆盖）
EXTENDED_MAPPING_NAME = "gene_protein_map.tsv"


def build_extended_mapping(
    species: str, idx, pep, sel, *,
    genome_id: str = "", assembly: str = "",
    subgenome: str = "", annotation_source: str = "",
) -> pd.DataFrame:
    """生成扩展 ID 映射表；旧 12 列由 `build_mapping()` 原样产出。

    元数据一律来自显式参数，不从文件路径或染色体名推断；染色体来自 GFF 中
    gene/transcript 的实际记录，找不到时留空。
    """
    out = build_mapping(species, idx, pep, sel).copy()
    # 防御：即使将来 build_mapping 增列，也保证前 12 列的既有顺序不被打乱
    out = out.reindex(columns=list(MAPPING_COLUMNS))

    chr_of_gene = {gid: g.chr for gid, g in idx.genes.items()}
    chr_of_tx = {tx.transcript_id: tx.chr for tx in idx.transcripts()}
    chroms: list[str] = []
    for s in sel.selections:
        chroms.append(chr_of_gene.get(s.gene_id)
                      or chr_of_tx.get(s.transcript_id, ""))

    out["Genome_ID"] = str(genome_id or "")
    out["Assembly"] = str(assembly or "")
    out["Subgenome"] = str(subgenome or "")
    out["Annotation_Source"] = str(annotation_source or "")
    out["Chromosome"] = chroms
    return out.loc[:, list(EXTENDED_MAPPING_COLUMNS)]


def normalise_mapping(df: pd.DataFrame) -> pd.DataFrame:
    """把旧版 12 列表或新版 17 列表统一成可读的 DataFrame。

    * 缺失的 Genome 列补空串（**不回填、不推断**）；
    * NaN 全部转空串，避免下游 `str(nan)` 写出字面量 `nan`；
    * 列序：旧 12 列按契约顺序在前，Genome 5 列随后，其余列保持原顺序。
    """
    out = df.copy()
    for col in GENOME_COLUMNS:
        if col not in out.columns:
            out[col] = ""
    out = out.fillna("")
    canonical = [c for c in EXTENDED_MAPPING_COLUMNS if c in out.columns]
    extras = [c for c in out.columns if c not in EXTENDED_MAPPING_COLUMNS]
    return out.loc[:, canonical + extras]


def read_mapping(path: str | Path) -> pd.DataFrame:
    """读取 TSV/CSV 映射表（旧表与新表都可），返回规范化后的 DataFrame。"""
    p = Path(str(path))
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    raw = pd.read_csv(p, sep=sep, dtype=str, keep_default_na=False,
                      encoding="utf-8-sig")
    return normalise_mapping(raw)


def write_mapping(df: pd.DataFrame, path: str | Path) -> Path:
    """按项目统一口径写 TSV（LF、不引用、0 行也写表头）。"""
    return write_tsv(df, path)


__all__ = [
    "GENOME_COLUMNS", "EXTENDED_MAPPING_COLUMNS", "EXTENDED_MAPPING_NAME",
    "build_extended_mapping", "normalise_mapping", "read_mapping", "write_mapping",
]

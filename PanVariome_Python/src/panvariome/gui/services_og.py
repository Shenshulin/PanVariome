"""OG Analysis 数据服务层。

当前支持两类真实输入：GeneCount 矩阵（Orthogroups.GeneCount.tsv）与表型表；
均统一为领域层 `OgMatrix` / `TraitTable`。FASTA 仅保留上传接口，暂不运行 OrthoFinder。
表型 Genome 数可少于 OG 矩阵，分析时由领域函数取交集。
不修改 Homology 项目 schema。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import pandas as pd

from panvariome.pangenome import io as pg_io

from .og_state import OG_DATA_KINDS, data_kind_label

__all__ = [
    "ImportReport", "OGDataStore", "import_gene_count", "import_trait",
    "import_orthofinder_results", "import_orthofinder_store_result",
    "validate_fasta_dir", "check_kind", "subset_trait",
]


@dataclass
class ImportReport:
    kind: str
    ok: bool
    path: str = ""
    messages: list[str] = field(default_factory=list)
    detail: dict[str, Any] = field(default_factory=dict)

    def text(self) -> str:
        return "\n".join([f"[{data_kind_label(self.kind)}] " + ("OK" if self.ok else "FAIL"),
                          *self.messages])


def check_kind(kind: str) -> str:
    k = str(kind or "")
    if k not in OG_DATA_KINDS:
        raise ValueError(f"未知 OG 数据类型：{kind}")
    return k


class OGDataStore:
    """一次会话内的 OG 数据集合（不持久化到 Homology 项目）。"""

    def __init__(self) -> None:
        self.gene_count: pg_io.OgMatrix | None = None
        self.trait: pg_io.TraitTable | None = None
        self.orthofinder: dict[str, Any] | None = None
        self.reference_family: dict[str, Any] | None = None
        self.hmm_family: dict[str, Any] | None = None
        self.fasta_inputs: list[Path] = []
        self.reports: list[ImportReport] = []

        # ③④⑤ 共享的分析参数（在线版 `pan_source` / `pan_genomes` / 软核开关）
        self.pan_source: str = "gc"
        self.pan_genomes: list[str] = []
        self.pan_softcore: bool = True
        self.pan_shell_min: int = 3
        self._og_cache: pg_io.OgMatrix | None = None
        self._og_cache_sources: tuple[int | None, int | None] = (None, None)

    def reset_kind(self, kind: str) -> None:
        k = check_kind(kind)
        attr = {
            "genecount": "gene_count", "trait": "trait",
            "orthofinder_og": "orthofinder",
            "reference_family": "reference_family", "hmm_family": "hmm_family",
        }[k]
        setattr(self, attr, None)

    def has_matrix(self) -> bool:
        return self.gene_count is not None

    @property
    def og(self) -> pg_io.OgMatrix | None:
        """派生 OG 矩阵（在线版 `rv$og`）：GeneCount ∩ 性状表基因组，剔除全 0 行。

        按源对象身份缓存派生结果：后导入性状表或替换 GeneCount 后源对象变化，
        缓存自动失效并重新派生；保留在线版 `rebuild_og()` 的语义。
        """
        if self.gene_count is None:
            self._og_cache = None
            self._og_cache_sources = (None, None)
            return None
        sources = (id(self.gene_count), id(self.trait) if self.trait is not None else None)
        if self._og_cache is not None and self._og_cache_sources == sources:
            return self._og_cache
        derived = pg_io.derive_og_matrix(self.gene_count, self.trait)
        self._og_cache = derived
        self._og_cache_sources = sources
        return derived

    def pan_matrix(self) -> pg_io.OgMatrix | None:
        """③④⑤ 共用的泛基因组矩阵（在线版 `pan_mat()`）。

        数据源取 `pan_source`（`gc` = 原始 GeneCount / `og` = 派生矩阵），
        再按 `pan_genomes` 选列；未选或不足 2 个时回落到全部列。
        """
        base = self.og if self.pan_source == "og" else self.gene_count
        if base is None:
            base = self.gene_count or self.og
        if base is None:
            return None
        cols = {str(c) for c in base.mat.columns}
        chosen = [g for g in self.pan_genomes if g in cols]
        if len(chosen) < 2:
            chosen = list(base.mat.columns)
        m = base.mat.loc[:, chosen]
        return pg_io.OgMatrix(mat=m, genomes=[str(c) for c in chosen],
                              raw=base.raw, file=base.file, dropped=base.dropped)

    def pan_classification(self) -> pd.DataFrame | None:
        """③④⑤ 共用的五类分类（在线版 `pan_df()`），参数来自 ③ 页。"""
        from panvariome.pangenome import og as pg_og

        m = self.pan_matrix()
        if m is None or m.mat.shape[1] < 2:
            return None
        return pg_og.pan_classification(m.mat, softcore=self.pan_softcore,
                                        shell_min=self.pan_shell_min)

    def assoc_genomes(self) -> list[str]:
        """⑥⑦⑧ 可用基因组 = 派生 OG 矩阵的列（已经与性状表求过交集）。"""
        og = self.og
        if og is None or self.trait is None:
            return []
        trait_g = {str(g) for g in self.trait.genomes}
        return [str(c) for c in og.mat.columns if str(c) in trait_g]

    def trait_ids(self) -> list[str]:
        if self.trait is None:
            return []
        return [str(x) for x in self.trait.df.iloc[:, 0].tolist()]


def import_gene_count(path: Path | str) -> tuple[ImportReport, pg_io.OgMatrix | None]:
    p = Path(path)
    matrix = pg_io.load_gene_count(p)
    if matrix is None:
        return ImportReport("genecount", False, str(p), ["无法读取 GeneCount 表"]), None
    n_og, n_genome = getattr(matrix.mat, "shape", (0, 0))
    msgs = [
        f"OG 行数：{n_og}", f"Genome 列数：{n_genome}",
        f"文件：{p.name}",
    ]
    dropped = getattr(matrix, "dropped", None)
    if dropped:
        msgs.append(f"已剔除 {len(dropped)} 条异常记录（详见 detail）")
    report = ImportReport("genecount", True, str(p), msgs,
                          {"dropped": dropped, "raw": getattr(matrix, "raw", None)})
    return report, matrix


def import_trait(path: Path | str) -> tuple[ImportReport, pg_io.TraitTable | None]:
    p = Path(path)
    trait = pg_io.load_trait_table(p)
    if trait is None:
        return ImportReport("trait", False, str(p), ["无法读取性状表"]), None
    msgs = [f"样本数：{len(trait.genomes)}", f"性状列数：{trait.df.shape[1] - 1}",
            f"文件：{p.name}"]
    return ImportReport("trait", True, str(p), msgs), trait


def import_orthofinder_results(path: Path | str) -> tuple[ImportReport, pg_io.OgMatrix | None]:
    """从 OrthoFinder 结果目录导入 `Orthogroups.GeneCount.tsv`（① 页用）。"""
    from panvariome.pangenome import orthofinder as pg_of

    p = Path(path)
    if not p.is_dir():
        return ImportReport("orthofinder_og", False, str(p), ["目录不存在"]), None
    found = pg_of.find_results_dir(p)
    if not found.get("ok") or not found.get("dir"):
        return ImportReport("orthofinder_og", False, str(p),
                            [str(found.get("message") or "未找到 OrthoFinder 结果目录")]), None
    results = str(found["dir"])

    gc_file = Path(results) / "Orthogroups" / "Orthogroups.GeneCount.tsv"
    if not gc_file.is_file():
        alt = list(Path(results).rglob("Orthogroups.GeneCount.tsv"))
        if not alt:
            return ImportReport("orthofinder_og", False, str(p),
                                ["结果目录中没有 Orthogroups.GeneCount.tsv"]), None
        gc_file = alt[0]

    report, matrix = import_gene_count(gc_file)
    report.kind = "orthofinder_og"
    report.messages.insert(0, f"OrthoFinder 结果目录：{results}")
    return report, matrix


def import_orthofinder_store_result(store: OGDataStore) -> tuple[ImportReport, pg_io.OgMatrix | None]:
    """从当前 OGDataStore 中的 Step 1 OrthoFinder 结果重新导入 GeneCount。

    不重新扫描输出目录、不按文件名猜测来源；只使用 Step 1 成功后写入的
    `converted_dir` 元数据，并复用 `import_gene_count()` 完成格式与完整性校验。
    """
    meta = store.orthofinder
    if not meta:
        return (ImportReport("orthofinder_og", False, "",
                             ["请先执行 1. OrthoFinder 分析"]), None)
    converted_dir = str(meta.get("converted_dir") or "")
    results_dir = str(meta.get("results_dir") or "")
    if not converted_dir or not Path(converted_dir).is_dir():
        return (ImportReport("orthofinder_og", False, converted_dir or results_dir,
                             ["Step 1 结果的 converted 目录不存在"]), None)
    if not results_dir or not Path(results_dir).is_dir():
        return (ImportReport("orthofinder_og", False, results_dir,
                             ["Step 1 结果的 results 目录不存在"]), None)

    # convert_result() 直接把 Orthogroups.GeneCount.tsv 写在 converted_dir 下，
    # 不额外创建 Orthogroups/ 子目录。
    gc_file = Path(converted_dir) / "Orthogroups.GeneCount.tsv"
    if not gc_file.is_file():
        gc_file = Path(converted_dir) / "Orthogroups" / "Orthogroups.GeneCount.tsv"
    if not gc_file.is_file():
        gc_file = Path(results_dir) / "Orthogroups" / "Orthogroups.GeneCount.tsv"
    if not gc_file.is_file():
        return (ImportReport("orthofinder_og", False, str(gc_file),
                             ["Step 1 结果缺少 Orthogroups.GeneCount.tsv"]), None)

    if store.gene_count is None:
        return (ImportReport("orthofinder_og", False, str(gc_file),
                             ["OGDataStore 中缺少 Step 1 的 GeneCount"]), None)

    report, matrix = import_gene_count(gc_file)
    report.kind = "orthofinder_og"
    report.messages.insert(0, "来源：1. OrthoFinder 分析结果")
    if matrix is None:
        return report, None
    if matrix.mat.shape != store.gene_count.mat.shape or not matrix.mat.equals(store.gene_count.mat):
        return (ImportReport("orthofinder_og", False, str(gc_file),
                             ["Step 1 元数据与 GeneCount 数据不一致"]), None)
    mapping_count = len(meta.get("mappings") or [])
    if mapping_count:
        report.messages.append(f"ID 映射数：{mapping_count}")
    return report, matrix


def validate_fasta_dir(path: Path | str) -> ImportReport:
    p = Path(path)
    if not p.is_dir():
        return ImportReport("genecount", False, str(p), ["FASTA 目录不存在"])
    fasta = sorted([*p.glob("*.fasta"), *p.glob("*.fa"), *p.glob("*.faa"),
                    *p.glob("*.pep"), *p.glob("*.fas")])
    if not fasta:
        return ImportReport("genecount", False, str(p),
                            ["目录中没有 .fasta/.fa/.faa/.pep/.fas 文件"])
    msgs = [f"找到 {len(fasta)} 个 FASTA 文件", *[f"  {f.name}" for f in fasta[:10]]]
    if len(fasta) > 10:
        msgs.append(f"  ... 另有 {len(fasta) - 10} 个")
    return ImportReport("genecount", True, str(p), msgs,
                        {"fasta_files": [str(f) for f in fasta]})


def subset_trait(trait: Any, traits: list[str]) -> Any:
    """按勾选的性状裁剪性状表（在线版 `trait_df()`）。"""
    if not traits:
        return trait
    df = trait.df
    mask = df.iloc[:, 0].astype(str).isin({str(t) for t in traits})
    if bool(mask.all()):
        return trait
    return pg_io.TraitTable(df=df.loc[mask].reset_index(drop=True),
                            genomes=list(trait.genomes), file=trait.file)

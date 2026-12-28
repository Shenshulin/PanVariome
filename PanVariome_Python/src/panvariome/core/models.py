"""核心数据模型、表结构常量。

与 R 版 data.table 列名一一对应。命名规则：
* **入库列名保持 R 原样**（`ChrA` / `Type` / `DupType` …），因为 SQLite 库与导出 CSV 要与
  旧版逐列对齐，改大小写会让下游脚本失效；
* **Python 内部对象用 snake_case**，需要落库/落 CSV 时通过 `to_row()` 映射回 R 列名。

覆盖对象
--------
`SvRecord`   sv 表一行（sample/chr/start/end/type/class/len/id）
`GeneRecord` gene 表一行（gene/chr/start/end/strand）
`SvHit`      基因查询命中（SvRecord + Gene + region + n_samples）
`Cluster`    SV 容差合并簇（Gene/chr/cl/start/end/type/sv_ord/label）

表结构常量来自 `R/upload_index.R::.GB_INDEX_DDL` 与 `db/gene_browser.db` 实测（见
`MIGRATION_AUDIT.md` §4），供 `core.database.inspect_schema()` 做兼容性校验。
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, ClassVar

# =============================================================================
# 表结构常量
# =============================================================================

#: `sv` 表列名与顺序（R 版：sample/chr/start/end/type/class/len/id）
SV_COLUMNS: tuple[str, ...] = ("sample", "chr", "start", "end", "type", "class", "len", "id")

#: `sv_detail` 表列名（本地版全量口径，Q2）
DETAIL_COLUMNS: tuple[str, ...] = (
    "sample", "ChrA", "StartA", "EndA", "ChrB", "StartB", "EndB",
    "ID", "Parent", "Type", "DupType",
)

#: `gene` 表列名
GENE_COLUMNS: tuple[str, ...] = ("gene", "chr", "start", "end", "strand")

#: 特征表（cds / utr5 / utr3）列名 —— R 版扁平结构，无转录本列（Q1）
FEATURE_COLUMNS: tuple[str, ...] = ("chr", "start", "end")

#: 基因查询命中表的列顺序（`gb_gene_query` 返回的 hits 再加 Gene）
SV_HIT_COLUMNS: tuple[str, ...] = (
    "Gene", "chr", "type", "start", "end", "len", "sample", "n_samples", "region",
)

#: 合并簇输出列（`gb_sv_presence_matrix` 的 svs）
CLUSTER_COLUMNS: tuple[str, ...] = ("Gene", "chr", "cl", "start", "end", "type", "sv_ord", "label")

#: 库内 14 张表 -> 列名（实测 schema，顺序即建表顺序）
KNOWN_TABLES: dict[str, tuple[str, ...]] = {
    "sv": SV_COLUMNS,
    "sv_detail": DETAIL_COLUMNS,
    "gene": GENE_COLUMNS,
    "cds": FEATURE_COLUMNS,
    "utr5": FEATURE_COLUMNS,
    "utr3": FEATURE_COLUMNS,
    "agg_sample": ("sample", "n_total", "n_SR", "n_AL", "n_ShV", "n_NOTAL", "n_SNP"),
    "agg_sample_type_chr": ("sample", "class", "type", "chr", "n"),
    "agg_sample_type_len": (
        "sample", "type", "n", "min", "q1", "median", "q3", "max", "total_bp",
    ),
    "agg_sample_len": ("sample", "n", "p0", "p10", "p25", "p50", "p75", "p90", "p100"),
    "sv_shared": ("chr", "start", "end", "type", "len", "n_samples"),
    "sharing_hist": ("n_samples", "n_distinct"),
    "meta": ("key", "value"),
    "demo_file": ("sample", "file", "size_mb", "mtime"),
}

#: 建库必须存在的表（缺任意一张说明库不完整或版本不兼容）
REQUIRED_TABLES: tuple[str, ...] = ("sv", "sv_detail", "gene", "meta")

#: 可选表：`demo_file` 只存在于 R 版**分发版**库（记录随包附带的演示 .out），
#: `gb_build_index()` 本身不建它。缺了不算结构问题，存在时仍校验列名。
OPTIONAL_TABLES: tuple[str, ...] = ("demo_file",)

#: 索引名（实测 8 个），供完整性检查用
KNOWN_INDEXES: tuple[str, ...] = (
    "idx_sv_chr", "idx_sv_sample", "idx_sv_len",
    "idx_gene_id", "idx_gene_chr",
    "idx_detail_sm", "idx_shared_n", "idx_shared_chr",
)

#: `meta` 表的已知键（18 个），值一律按字符串存放
META_KEYS: tuple[str, ...] = (
    "build_time", "chr_list", "data_dir", "detail_types", "drop_snp", "edition",
    "gff_path", "keep_types", "min_len", "n_detail", "n_distinct_sv",
    "n_dropped_sv", "n_genes", "n_samples", "n_shared_sv", "n_snp",
    "n_total_sv", "src_n_total_sv",
)

#: 区域判定优先级，从高到低（`gb_gene_query` 后写覆盖前写）
REGION_LEVELS: tuple[str, ...] = ("CDS", "5' UTR", "3' UTR", "Intron", "Flank")

#: 明细表保留的类别（本地版全量；在线版为 ("SR", "NOTAL")，见 Q2）
DETAIL_CLASSES_FULL: tuple[str, ...] = ("SR", "AL", "NOTAL")
DETAIL_CLASSES_ONLINE: tuple[str, ...] = ("SR", "NOTAL")


# =============================================================================
# 数据对象
# =============================================================================

@dataclass(slots=True)
class SvRecord:
    """`sv` 表一行。

    `chr is None` 表示 B 侧未比对区（参考基因组上无坐标），这类行保留入库（Q4），
    但所有区间查询会以 `chr IS NOT NULL` 排除。
    """

    sample: str
    chr: str | None
    start: int | None
    end: int | None
    type: str
    sv_class: str
    length: float | None
    id: str | None = None

    #: 落库时的列名（R 用 `class`，Python 里不能用关键字做属性名）
    COLUMN_OF: ClassVar[dict[str, str]] = {"sv_class": "class", "length": "len"}

    def to_row(self) -> dict[str, Any]:
        row = asdict(self)
        for attr, col in self.COLUMN_OF.items():
            row[col] = row.pop(attr)
        return row


@dataclass(slots=True)
class GeneRecord:
    """`gene` 表一行。"""

    gene: str
    chr: str
    start: int
    end: int
    strand: str = "."

    def to_row(self) -> dict[str, Any]:
        return asdict(self)

    @property
    def length(self) -> int:
        return int(self.end) - int(self.start) + 1


@dataclass(slots=True)
class SvHit:
    """基因窗口查询命中的一条 SV（`gb_gene_query` 的 hits 行）。"""

    Gene: str
    chr: str
    type: str
    start: int
    end: int
    length: float | None
    sample: str
    n_samples: int
    region: str = "Flank"

    COLUMN_OF: ClassVar[dict[str, str]] = {"length": "len"}

    def to_row(self) -> dict[str, Any]:
        row = asdict(self)
        for attr, col in self.COLUMN_OF.items():
            row[col] = row.pop(attr)
        return row


@dataclass(slots=True)
class Cluster:
    """容差合并后的一个 SV 簇（`gb_sv_presence_matrix` 的 svs 行）。

    `start` / `end` 是簇内中位数代表坐标，`sv_ord` 是按基因内从 1 起的编号，
    `label` 是热图行标签（含基因前缀）。
    """

    Gene: str
    chr: str
    cl: int
    start: float
    end: float
    type: str
    sv_ord: int
    label: str

    def to_row(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class ScanResult:
    """单文件扫描结果（`syri_scan_file` 的返回结构）。

    用 dataclass 而不是裸 dict：字段固定、拼错即报错；各表为 pandas DataFrame，
    列名与 R 版 data.table 一致，便于黄金测试逐列比对。
    """

    ok: bool
    path: str
    sample: str
    file: str
    n_records: int = 0
    n_raw: int = 0
    n_snp: int = 0
    size_mb: float = 0.0
    mtime: float | None = None
    message: str = ""
    by_type: Any = None
    by_class: Any = None
    by_chr: Any = None
    by_dup: Any = None
    len_summary: Any = None
    from_cache: bool = False
    extra: dict[str, Any] = field(default_factory=dict)


__all__ = [
    "SV_COLUMNS", "DETAIL_COLUMNS", "GENE_COLUMNS", "FEATURE_COLUMNS",
    "SV_HIT_COLUMNS", "CLUSTER_COLUMNS", "KNOWN_TABLES", "REQUIRED_TABLES",
    "KNOWN_INDEXES", "META_KEYS", "REGION_LEVELS",
    "DETAIL_CLASSES_FULL", "DETAIL_CLASSES_ONLINE",
    "SvRecord", "GeneRecord", "SvHit", "Cluster", "ScanResult",
]

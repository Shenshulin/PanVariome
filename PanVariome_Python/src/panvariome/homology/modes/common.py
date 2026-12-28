"""两个主入口共用的目标基因组声明与结果拼装工具。

目标基因组清单
--------------
TSV（列序不强制，按表头识别），相对路径相对清单所在目录解析：

    Genome_ID<TAB>Species<TAB>Proteins<TAB>Mapping<TAB>Assembly<TAB>Subgenome
    Bna_A<TAB>Brassica napus<TAB>clean/A.fasta<TAB>clean/gene_protein_map.tsv<TAB>ZS11<TAB>A

`Proteins` 是清洗后的蛋白 FASTA；`Mapping` 可选（来自 `homology clean` 的
扩展 ID 映射表）。`Subgenome` **必须显式给出**，不从染色体名或文件名猜。

元数据回填
----------
hits / members 表里只保留蛋白 ID 作为连接键；`annotate_mapping()` 通过映射表
补 Gene_ID / Transcript_ID / Chromosome / Subgenome，避免三套结果表各自复制元数据。
"""

from __future__ import annotations

import csv
import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from ...core.exceptions import PanVariomeError
from ..cleaning.id_mapper import write_tsv
from ..genome.gene_protein_map import read_mapping

#: 目标清单列（建议顺序）
TARGET_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Species", "Proteins", "Mapping", "Assembly", "Subgenome",
)
#: 必填列
TARGET_REQUIRED: tuple[str, ...] = ("Genome_ID", "Proteins")

#: 结果表追加的元数据列（顺序固定）
META_COLUMNS: tuple[str, ...] = (
    "Genome_ID", "Species", "Assembly", "Subgenome",
    "Chromosome", "Gene_ID", "Transcript_ID",
)

_ALIASES: dict[str, str] = {
    "ID": "Genome_ID", "NAME": "Genome_ID", "GENOME": "Genome_ID",
    "GENOMEID": "Genome_ID", "PEP": "Proteins", "FASTA": "Proteins",
    "PROTEIN": "Proteins", "ANNOTATION_SOURCE": "Annotation_Source",
}
#: 规范列的大写形式 → 规范列名（表头大小写不敏感，但内部只认规范名）
_CANON_BY_UPPER: dict[str, str] = {c.upper(): c for c in TARGET_COLUMNS}


def _canon(raw: object) -> str:
    key = str(raw or "").strip().replace("-", "_").upper()
    return _ALIASES.get(key, _CANON_BY_UPPER.get(key, key))


@dataclass(slots=True)
class TargetGenome:
    """一个目标基因组（显式声明的标签 + 清洗后蛋白组 + 可选映射表）。"""

    genome_id: str
    proteins: Path
    mapping: Path | None = None
    species: str = ""
    assembly: str = ""
    subgenome: str = ""

    def __post_init__(self) -> None:
        self.genome_id = str(self.genome_id).strip()
        if not self.genome_id:
            raise ValueError("Genome_ID 不能为空（不允许从文件名推断）")
        self.proteins = Path(self.proteins)
        self.mapping = Path(self.mapping) if self.mapping else None
        for attr in ("species", "assembly", "subgenome"):
            setattr(self, attr, str(getattr(self, attr) or "").strip())

    def as_dict(self) -> dict[str, object]:
        return {
            "genome_id": self.genome_id,
            "species": self.species,
            "proteins": str(self.proteins),
            "mapping": str(self.mapping) if self.mapping else "",
            "assembly": self.assembly,
            "subgenome": self.subgenome,
        }


def parse_target(text: str) -> TargetGenome:
    """解析 `--target Genome_ID=路径`。

    新主入口要求显式 Genome_ID：裸路径会报错，不按文件名推断标识。
    """
    item = str(text).strip()
    if "=" not in item:
        raise ValueError(
            f"目标必须写成 Genome_ID=路径：{item!r}（新主入口不从文件名推断标识）")
    left, right = item.split("=", 1)
    if not left.strip() or not right.strip():
        raise ValueError(f"目标格式不完整：{item!r}，应为 Genome_ID=路径")
    return TargetGenome(genome_id=left, proteins=right)


def load_targets(path: str | Path) -> list[TargetGenome]:
    """读取目标基因组清单（TSV/JSON）。`Genome_ID` 重复直接报错。"""
    p = Path(str(path))
    if not p.is_file():
        raise FileNotFoundError(f"目标基因组清单不存在：{p}")
    base = p.parent

    if p.suffix.lower() == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        raw = data.get("targets", []) if isinstance(data, dict) else data
        if not isinstance(raw, list):
            raise ValueError("JSON 清单必须是数组或含 `targets` 数组的对象")
        rows: list[dict[str, str]] = []
        for item in raw:
            if not isinstance(item, dict):
                raise ValueError("JSON 清单中的每一项必须是对象")
            rows.append({k: ("" if v is None else str(v).strip())
                         for k, v in item.items()})
    else:
        with p.open("r", encoding="utf-8-sig", newline="") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            sep = "," if (p.suffix.lower() == ".csv" and "\t" not in sample) else "\t"
            rows = []
            for raw_row in csv.DictReader(fh, delimiter=sep):
                rows.append({_canon(k): ("" if v is None else str(v).strip())
                             for k, v in raw_row.items()})

    def resolve(value: str) -> Path:
        q = Path(value)
        return q if q.is_absolute() else (base / q)

    out: list[TargetGenome] = []
    seen: set[str] = set()
    for row in rows:
        row = {_canon(k): v for k, v in row.items()}
        missing = [c for c in TARGET_REQUIRED if not row.get(c, "").strip()]
        if missing:
            raise ValueError(
                f"目标清单缺少必填字段 {', '.join(missing)}（行：{row}）")
        gid = row["Genome_ID"]
        if gid in seen:
            raise ValueError(f"目标清单 Genome_ID 重复：{gid}（{p}）")
        seen.add(gid)
        out.append(TargetGenome(
            genome_id=gid, proteins=resolve(row["Proteins"]),
            mapping=resolve(row["Mapping"]) if row.get("Mapping") else None,
            species=row.get("Species", ""), assembly=row.get("Assembly", ""),
            subgenome=row.get("Subgenome", ""),
        ))
    if not out:
        raise ValueError(f"目标清单为空：{p}")
    return out


def validate_targets(targets: Sequence[TargetGenome], *, reference: Path) -> None:
    """检查输入文件齐全；映射表缺失按 PanVariomeError 报出，不静默跳过。"""
    if not targets:
        raise PanVariomeError("至少需要一个目标基因组")
    if not Path(reference).is_file():
        raise PanVariomeError(f"参考文件不存在：{reference}")
    seen: set[str] = set()
    for t in targets:
        if t.genome_id in seen:
            raise PanVariomeError(f"Genome_ID 重复：{t.genome_id}")
        seen.add(t.genome_id)
        if not t.proteins.is_file():
            raise PanVariomeError(f"{t.genome_id} 的蛋白组不存在：{t.proteins}")
        if t.mapping is not None and not t.mapping.is_file():
            raise PanVariomeError(f"{t.genome_id} 的映射表不存在：{t.mapping}")


def annotate_mapping(df: pd.DataFrame, targets: Sequence[TargetGenome]) -> pd.DataFrame:
    """用 `gene_protein_map.tsv` 回填染色体 / Gene ID / 亚基因组。

    映射表里已经填好的值不覆盖；缺失时留空，不猜。亚基因组优先取目标清单里的
    显式声明，其次才用映射表（它来自 Phase 2 的显式清单）。
    """
    out = df.copy()
    for col in META_COLUMNS:
        if col not in out.columns:
            out[col] = ""

    by_target: dict[str, pd.DataFrame] = {}
    for t in targets:
        if t.mapping is None:
            continue
        m = read_mapping(t.mapping)
        cols = [c for c in ("Protein_ID", "Gene_ID", "Transcript_ID",
                            "Chromosome", "Subgenome") if c in m.columns]
        by_target[t.genome_id] = m[cols]

    if not by_target:
        return out

    # 一次性建 `(genome_id, protein_id) -> 元数据` 索引，避免逐行读表
    lookup: dict[tuple[str, str], dict[str, str]] = {}
    for gid, m in by_target.items():
        for row in m.itertuples(index=False, name=None):
            rec = dict(zip(m.columns, row))
            pid = str(rec.get("Protein_ID", "")).strip()
            if pid:
                lookup.setdefault((gid, pid), rec)

    for i in out.index:
        gid = str(out.at[i, "Genome_ID"] or "").strip()
        pid = str(out.at[i, "Protein_ID"] if "Protein_ID" in out.columns else "").strip()
        if not pid and "gene_id" in out.columns:
            pid = str(out.at[i, "gene_id"] or "").strip()
        rec = lookup.get((gid, pid))
        if rec is None:
            continue
        for col in ("Chromosome", "Gene_ID", "Transcript_ID", "Subgenome"):
            cur = str(out.at[i, col] or "").strip()
            if not cur and rec.get(col):
                out.at[i, col] = rec[col]
    return out


def write_mode_df(df: pd.DataFrame, path: str | Path) -> Path:
    """结果表统一用项目的 TSV 口径（LF、不引用、0 行也写表头）。"""
    p = Path(str(path))
    p.parent.mkdir(parents=True, exist_ok=True)
    return write_tsv(df, p)


__all__ = [
    "TARGET_COLUMNS", "TARGET_REQUIRED", "META_COLUMNS",
    "TargetGenome", "parse_target", "load_targets", "validate_targets",
    "annotate_mapping", "write_mode_df",
]

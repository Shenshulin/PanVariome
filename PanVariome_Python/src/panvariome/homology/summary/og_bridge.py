"""Module B → 泛基因组 OG 分析的统一接口（任务书第六节「预留统一接口」）。

契约
----
`OgInput` 是**纯数据结构**，不含外部工具调用，也不做同源判定。下游
（`pangenome.og` / `pangenome.orthofinder` / 未来的 OG 构建器）只需消费：

* `members`   —— 家族候选成员长表（统一字段，带 `Source_Mode` / `Method`）
* `matrix_wide` / `matrix_long` —— 标准化基因家族矩阵（值 = 唯一蛋白数）
* `id_map`    —— Protein_ID ↔ Gene_ID / Transcript_ID 对照
* `fasta_by_species` —— 各物种同源蛋白 FASTA
* `provenance` —— 每次运行的算法、工具版本、阈值（可复现）

关键约束
--------
`members` 与 `matrix` 只包含 B1/B2 的家族候选成员；`Source_Mode` 列保留以区分算法。

`schema_version` 用于下游判断兼容性；契约变更必须升版本。
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from panvariome.homology.cleaning.id_mapper import write_tsv
from .aggregate import Bundle, Deliverables, MATRIX_MODES
from .readers import ALL_COLUMNS

#: 契约版本。下游按此判断 `OgInput` 的字段口径。
SCHEMA_VERSION = "homology-og-input/1"

#: 契约说明（写进 manifest，避免下游靠猜）。
OG_INPUT_CONTRACT: dict[str, str] = {
    "members": "统一字段长表；仅 family-sequence / family-pfam 的候选成员，"
               "每行带 Source_Run / Source_Mode / Method",
    "matrix_long": "长表：Family_ID + Source_Mode + Species → 唯一蛋白数 N_Members",
    "matrix_wide": "宽表：行 (Family_ID, Source_Mode, Source_Method)，列 Species，值 N_Members，缺失填 0",
    "id_map": "Protein_ID → Gene_ID / Transcript_ID / Original_Protein_ID；"
              "Mapping_Status = mapped / partial / unmapped",
    "fasta_by_species": "物种名 → 同源蛋白 FASTA 路径",
    "provenance": "每次运行的 module / method / tools / params / thresholds",
}


@dataclass(slots=True)
class OgInput:
    """后续 OG 分析的标准化输入。"""

    schema_version: str = SCHEMA_VERSION
    family_name: str = "family"
    members: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_long: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_wide: pd.DataFrame = field(default_factory=pd.DataFrame)
    id_map: pd.DataFrame = field(default_factory=pd.DataFrame)
    fasta_by_species: dict[str, Path] = field(default_factory=dict)
    provenance: list[dict[str, object]] = field(default_factory=list)
    #: 未纳入矩阵/members 的来源模式（当前恒为空，保留字段兼容下游）
    excluded_modes: list[str] = field(default_factory=list)
    members_excluded_modes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def manifest(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "contract": OG_INPUT_CONTRACT,
            "family_name": self.family_name,
            "n_members": int(len(self.members)),
            "n_matrix_rows": int(len(self.matrix_long)),
            "n_species": len(self.fasta_by_species),
            "species": sorted(self.fasta_by_species),
            "excluded_modes": list(self.excluded_modes),
            "members_excluded_modes": list(self.members_excluded_modes),
            "provenance": self.provenance,
            "warnings": list(self.warnings),
        }


def build_og_input(bundle: Bundle, d: Deliverables) -> OgInput:
    """从汇总结果构造 OG 输入（纯函数，不写盘）。"""
    warnings: list[str] = [
        "家族矩阵只含 B1（序列家族）与 B2（Pfam HMM）；"
        "跨 Source_Mode 的同一 Family_ID 不合并（BLAST 与 HMM 不混算）。"]

    members = bundle.table[
        bundle.table["Source_Mode"].isin(MATRIX_MODES)
    ][list(ALL_COLUMNS)].copy()
    provenance = [r.as_report_row() for r in bundle.runs]
    return OgInput(
        family_name=bundle.family_name,
        members=members,
        matrix_long=d.matrix_long,
        matrix_wide=d.matrix_wide,
        id_map=d.gene_id_map,
        fasta_by_species={k.split(":", 1)[1]: v for k, v in d.files.items()
                          if k.startswith("fasta:")},
        provenance=provenance,
        warnings=warnings,
    )


def validate_og_input(og: OgInput) -> list[str]:
    """契约自检，返回问题列表（空列表 = 合规）。下游加载前可先调。"""
    problems: list[str] = []
    if og.schema_version != SCHEMA_VERSION:
        problems.append(f"schema_version 不匹配：{og.schema_version!r} != {SCHEMA_VERSION!r}")
    for col in ("Protein_ID", "Species", "Method", "Source_Mode"):
        if col not in og.members.columns:
            problems.append(f"members 缺少列 {col}")
    if len(og.members):
        bad = sorted(set(og.members["Source_Mode"]) - set(MATRIX_MODES))
        if bad:
            problems.append(f"members 混入非 family 侧来源：{bad}")
    for col in ("Protein_ID", "Gene_ID", "Mapping_Status"):
        if col not in og.id_map.columns:
            problems.append(f"id_map 缺少列 {col}")
    for sp, p in og.fasta_by_species.items():
        if not Path(p).is_file():
            problems.append(f"物种 {sp!r} 的 FASTA 不存在：{p}")
    if not og.provenance:
        problems.append("provenance 为空：无法追溯算法与工具版本")
    return problems


def write_og_input(og: OgInput, out_dir: Path) -> dict[str, Path]:
    """把 OG 输入落盘成一份自洽、可搬走的目录。"""
    out_dir.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {
        "members": write_tsv(og.members, out_dir / "og_members.tsv"),
        "matrix_long": write_tsv(og.matrix_long, out_dir / "og_matrix_long.tsv"),
        "matrix_wide": write_tsv(og.matrix_wide, out_dir / "og_matrix.tsv"),
        "id_map": write_tsv(og.id_map, out_dir / "og_id_map.tsv"),
    }
    mf = out_dir / "og_manifest.json"
    mf.write_text(json.dumps(og.manifest(), ensure_ascii=False, indent=2),
                  encoding="utf-8", newline="\n")
    files["manifest"] = mf

    # FASTA 用相对路径引用汇总目录里的 by_species，不复制序列（避免两份不一致）
    fa_dir = out_dir / "fasta_links"
    fa_dir.mkdir(parents=True, exist_ok=True)
    listing: dict[str, str] = {}
    for sp, p in sorted(og.fasta_by_species.items()):
        listing[sp] = str(Path(p).resolve())
    (fa_dir / "README.txt").write_text(
        "各物种同源蛋白 FASTA 的路径清单（绝对路径，指向汇总产物 by_species/）。\n"
        "不复制序列，避免两份 FASTA 不一致。\n\n"
        + "\n".join(f"{sp}\t{path}" for sp, path in listing.items()) + "\n",
        encoding="utf-8", newline="\n")
    return files


__all__ = [
    "SCHEMA_VERSION", "OG_INPUT_CONTRACT", "OgInput", "build_og_input",
    "validate_og_input", "write_og_input",
]

"""统一汇总与 5 类交付物（任务书第六节）。

产物清单
--------
1. `homology_results.tsv`      —— 全部来源的统一字段长表（超集列）
   `by_mode/<mode>.tsv`        —— 每个模式一份，互不混合
   `by_species/<sp>.homologs.tsv` —— 每个物种的候选同源基因列表
2. `by_species/<sp>.homologs.fasta` —— 每个物种的同源蛋白 FASTA
3. `family_count_summary.tsv`  —— 各物种家族成员数量统计
4. `gene_id_map.tsv`           —— Gene ID 对照表
5. `family_matrix_long.tsv` / `family_matrix.tsv` —— 标准化基因家族矩阵

关键口径
--------
* **不混合算法**：`by_mode` 按来源拆开；`homology_results.tsv` 虽然拼在一张表里，
  但 `Source_Run` / `Source_Mode` / `Method` 三列足以把任何一行还原到原算法，
  且没有任何一行被改写 `Homology_Class`。
* **不编造**：Species / Gene_ID / 序列缺失一律留空或跳过 + 告警，不猜测。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from panvariome.core.exceptions import PanVariomeError
from panvariome.homology.cleaning.id_mapper import write_tsv
from panvariome.homology.fasta import write_records
from panvariome.pangenome.fasta import read_fasta
from .readers import (
    ALL_COLUMNS, SourceRun, concat_runs,
)

#: 参与家族矩阵的模式。
MATRIX_MODES: tuple[str, ...] = ("family-sequence", "family-pfam")

#: Species 为空时用的占位名（明确可见，不静默丢弃）。
UNASSIGNED = "_unassigned"


def _tag(name: str) -> str:
    """物种名 → 安全文件名片段；保留中文/字母/数字/`-_.`，其余转下划线。

    注意**不要 strip 下划线**：`UNASSIGNED = "_unassigned"` 的前导下划线是刻意的，
    strip 掉会让「未指定物种」写成 `unassigned.*`，与常量对不上。
    """
    s = re.sub(r"[^\w.\-]+", "_", str(name), flags=re.UNICODE).strip()
    return s or UNASSIGNED


def _species_values(table: pd.DataFrame) -> list[str]:
    """按出现顺序取 Species（空值归到 UNASSIGNED）。"""
    seen: list[str] = []
    for v in table["Species"].astype(str):
        s = v.strip() or UNASSIGNED
        if s not in seen:
            seen.append(s)
    return seen


@dataclass(slots=True)
class Bundle:
    """一次汇总的中间结果（纯内存，方便测试直接断言）。"""

    runs: list[SourceRun]
    table: pd.DataFrame
    family_name: str
    warnings: list[str] = field(default_factory=list)


def build_bundle(runs: list[SourceRun], *, family_name: str | None = None) -> Bundle:
    """拼接所有运行，决定家族名，汇总告警。"""
    if not runs:
        raise PanVariomeError("没有任何运行目录：`homology summarize` 至少需要 --run 一次。")
    warnings: list[str] = []
    for r in runs:
        warnings.extend(r.warnings)

    names = {r.family_name for r in runs if r.family_name and r.family_name != "family"}
    if family_name:
        fname = family_name
    elif len(names) == 1:
        fname = next(iter(names))
    elif len(names) > 1:
        fname = "family"
        warnings.append(
            f"各运行的 family_name 不一致（{sorted(names)}），汇总统一记为 'family'；"
            "每行仍可用 Source_Run 追溯。")
    else:
        fname = "family"

    # 同名运行是配置错误：报告里的溯源列会失去意义
    seen: set[str] = set()
    for r in runs:
        if r.spec.name in seen:
            raise PanVariomeError(
                f"运行名重复：{r.spec.name!r}。请用 `--run 名称=路径` 给每次运行不同名称。")
        seen.add(r.spec.name)

    n_empty_species = int((concat_runs(runs)["Species"].astype(str) == "").sum())
    if n_empty_species:
        warnings.append(
            f"统一表中有 {n_empty_species} 行 Species 为空，"
            f"它们归入 {UNASSIGNED!r}，不猜测物种名。")

    return Bundle(runs=runs, table=concat_runs(runs), family_name=fname,
                  warnings=warnings)


# ---------------------------------------------------------------------------
# 1. 统一 TSV / 按模式 / 按物种列表
# ---------------------------------------------------------------------------

def write_tables(bundle: Bundle, out_dir: Path) -> dict[str, Path]:
    """写统一长表与两份拆分表，返回 {键: 路径}。"""
    files: dict[str, Path] = {}
    t = bundle.table[list(ALL_COLUMNS)]
    files["unified"] = write_tsv(t, out_dir / "homology_results.tsv")

    by_mode = out_dir / "by_mode"
    for mode in ("family-sequence", "family-pfam"):
        sub = t[t["Source_Mode"] == mode]
        # 空表也写表头：下游不必为「某模式没跑」写特例
        files[f"mode:{mode}"] = write_tsv(
            sub[list(ALL_COLUMNS)], by_mode / f"{mode.replace('-', '_')}.tsv")

    by_species = out_dir / "by_species"
    for sp in _species_values(t):
        if sp == UNASSIGNED:
            sub = t[t["Species"].astype(str).str.strip() == ""]
        else:
            sub = t[t["Species"].astype(str).str.strip() == sp]
        files[f"species:{sp}"] = write_tsv(
            sub[list(ALL_COLUMNS)], by_species / f"{_tag(sp)}.homologs.tsv")
    return files


# ---------------------------------------------------------------------------
# 2. 每个物种的同源蛋白 FASTA
# ---------------------------------------------------------------------------

def _ids_for_species(table: pd.DataFrame, sp: str) -> list[str]:
    if sp == UNASSIGNED:
        sub = table[table["Species"].astype(str).str.strip() == ""]
    else:
        sub = table[table["Species"].astype(str).str.strip() == sp]
    out: list[str] = []
    seen: set[str] = set()
    for p in sub["Protein_ID"].astype(str):
        pid = p.strip()
        if pid and pid not in seen:
            seen.add(pid)
            out.append(pid)
    return out


def _run_fasta_for(run: SourceRun, sp: str) -> Path | None:
    """挑一个能覆盖该物种的 FASTA 源（按优先级，找不到就返回 None）。"""
    if sp != UNASSIGNED:
        # by_species/ 是精确按物种拆分的，优先用它；物种名可能被安全化过
        for key in (sp, _tag(sp)):
            if key in run.fasta_by_species:
                return run.fasta_by_species[key]
    if run.members_fasta is not None:
        return run.members_fasta
    if run.target_fasta is not None:
        return run.target_fasta
    return None


def write_fastas(bundle: Bundle, out_dir: Path) -> tuple[dict[str, Path], list[str]]:
    """按物种抽取同源蛋白序列。

    同一个蛋白可能出现在多个运行里（B1 命中 + B2 结构域命中），
    FASTA 只写一次；**序列不一致时保留第一次并告警**，不静默挑一个。

    注意：**每个 run 只贡献它自己在该物种下的 ID**。若直接拿全量合并 FASTA
    对全部 ID 取序列，不同物种恰好用了相同蛋白 ID 时就会串味（实测演示数据
    里 Bna / SpA / SpB 共用同一批 ID），既会写出错误序列也会误报冲突。
    """
    warnings: list[str] = []
    files: dict[str, Path] = {}
    t = bundle.table
    by_species = out_dir / "by_species"

    # 预先算好每个 run 在每个物种下的 ID 集合
    per_run: dict[tuple[str, str], set[str]] = {}
    for run in bundle.runs:
        for row_sp, row_pid in zip(run.members["Species"].astype(str),
                                   run.members["Protein_ID"].astype(str)):
            s = row_sp.strip() or UNASSIGNED
            p = row_pid.strip()
            if p:
                per_run.setdefault((run.spec.name, s), set()).add(p)

    for sp in _species_values(t):
        ids = _ids_for_species(t, sp)
        seqs: dict[str, str] = {}
        conflicts: list[str] = []
        missing: list[str] = []
        for run in bundle.runs:
            run_ids = per_run.get((run.spec.name, sp), set())
            if not run_ids:
                continue
            src = _run_fasta_for(run, sp)
            if src is None:
                continue
            index = {i: s for i, s in read_fasta(src).items()}
            for pid in ids:
                if pid not in run_ids or pid not in index:
                    continue
                s = index[pid]
                if pid in seqs and seqs[pid] != s:
                    conflicts.append(f"{pid}（{run.spec.name}）")
                else:
                    seqs.setdefault(pid, s)
        for pid in ids:
            if pid not in seqs:
                missing.append(pid)

        path = by_species / f"{_tag(sp)}.homologs.fasta"
        write_records(path, [(pid, seqs[pid]) for pid in sorted(seqs)])
        files[sp] = path

        if conflicts:
            warnings.append(
                f"物种 {sp!r} 有 {len(conflicts)} 个蛋白在不同运行的 FASTA 中序列不一致："
                f"{'、'.join(conflicts[:5])}{'…' if len(conflicts) > 5 else ''}。"
                "保留首次出现的序列，请核对上游是否混用了不同版本的蛋白组。")
        if missing:
            warnings.append(
                f"物种 {sp!r} 有 {len(missing)} 个命中蛋白在可用 FASTA 里找不到序列："
                f"{'、'.join(missing[:5])}{'…' if len(missing) > 5 else ''}。"
                "已跳过（不编造序列）；请检查产物目录是否被移动或 `--mapping` 是否匹配。")
    return files, warnings


# ---------------------------------------------------------------------------
# 3. 各物种家族成员数量统计
# ---------------------------------------------------------------------------

COUNT_COLUMNS = (
    "Species", "Source_Run", "Source_Mode", "Source_Method", "Homology_Class",
    "N_Relations", "N_Unique_Proteins", "N_Unique_References",
    "N_High_Confidence", "N_Partial_Domain", "N_Low_Confidence",
)


def build_count_summary(bundle: Bundle) -> pd.DataFrame:
    t = bundle.table
    rows: list[dict[str, object]] = []
    keys = ["Species", "Source_Run", "Source_Mode", "Source_Method", "Homology_Class"]
    if len(t):
        grouped = t.groupby(keys, dropna=False, sort=True)
        for k, g in grouped:
            lv = g["Evidence_Level"].astype(str)
            rows.append({
                "Species": (str(k[0]).strip() or UNASSIGNED),
                "Source_Run": k[1], "Source_Mode": k[2], "Source_Method": k[3],
                "Homology_Class": k[4],
                "N_Relations": int(len(g)),
                "N_Unique_Proteins": int(g["Protein_ID"].nunique()),
                "N_Unique_References": int(
                    g.loc[g["Reference_ID"].astype(str) != "", "Reference_ID"].nunique()),
                "N_High_Confidence": int((lv == "high_confidence").sum()),
                "N_Partial_Domain": int((lv == "partial_domain").sum()),
                "N_Low_Confidence": int((lv == "low_confidence").sum()),
            })
    return pd.DataFrame(rows, columns=list(COUNT_COLUMNS))


# ---------------------------------------------------------------------------
# 4. Gene ID 对照表
# ---------------------------------------------------------------------------

ID_MAP_COLUMNS = (
    "Species", "Protein_ID", "Gene_ID", "Transcript_ID", "Original_Protein_ID",
    "Source_Run", "Mapping_Status",
)


def _load_original_ids(runs: list[SourceRun]) -> dict[str, str]:
    """从 --mapping 指向的 clean 映射表读 `Original_Protein_ID`（若存在）。"""
    out: dict[str, str] = {}
    for r in runs:
        p = r.spec.mapping
        if p is None or not p.is_file():
            continue
        try:
            d = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
        except (OSError, ValueError):
            continue
        if "Original_Protein_ID" not in d.columns or "Protein_ID" not in d.columns:
            continue
        for pid, orig in zip(d["Protein_ID"], d["Original_Protein_ID"]):
            if pid:
                out.setdefault(str(pid), str(orig))
    return out


def build_gene_id_map(bundle: Bundle) -> tuple[pd.DataFrame, list[str]]:
    """`(Species, Protein_ID)` → Gene/Transcript/Original ID，冲突显式告警。"""
    warnings: list[str] = []
    originals = _load_original_ids(bundle.runs)
    t = bundle.table
    groups: dict[tuple[str, str], dict[str, object]] = {}
    for row in t.itertuples(index=False, name=None):
        d = dict(zip(ALL_COLUMNS, row))
        sp = str(d["Species"]).strip() or UNASSIGNED
        pid = str(d["Protein_ID"]).strip()
        if not pid:
            continue
        key = (sp, pid)
        g = groups.setdefault(key, {
            "genes": [], "trans": [], "runs": [],
        })
        for col, bucket in (("Gene_ID", "genes"),
                            ("Transcript_ID", "trans"),
                            ("Source_Run", "runs")):
            v = str(d[col]).strip()
            if v and v not in g[bucket]:  # type: ignore[index]
                g[bucket].append(v)  # type: ignore[union-attr]

    rows: list[dict[str, object]] = []
    for (sp, pid), g in groups.items():
        genes: list[str] = g["genes"]  # type: ignore[assignment]
        trans: list[str] = g["trans"]  # type: ignore[assignment]
        runs: list[str] = g["runs"]  # type: ignore[assignment]
        if len(genes) > 1:
            warnings.append(
                f"蛋白 {pid}（{sp}）在不同来源里有 {len(genes)} 个不同 Gene_ID："
                f"{'、'.join(genes[:4])}。对照表取第一个并保留全部来源，"
                "请核对上游映射表，不静默选值。")
        if len(trans) > 1:
            warnings.append(
                f"蛋白 {pid}（{sp}）的 Transcript_ID 有 {len(trans)} 个不同值，"
                "对照表取第一个，请核对。")
        gid = genes[0] if genes else ""
        tid = trans[0] if trans else ""
        status = ("mapped" if gid and tid else
                  "partial" if gid else "unmapped")
        rows.append({
            "Species": sp, "Protein_ID": pid, "Gene_ID": gid,
            "Transcript_ID": tid, "Original_Protein_ID": originals.get(pid, ""),
            "Source_Run": ";".join(runs), "Mapping_Status": status,
        })
    df = pd.DataFrame(rows, columns=list(ID_MAP_COLUMNS))
    n_unmapped = int((df["Mapping_Status"] == "unmapped").sum()) if len(df) else 0
    if n_unmapped:
        warnings.append(
            f"Gene ID 对照表有 {n_unmapped} 个蛋白没有 Gene_ID（未静默匹配）。"
            "需要基因层级结果时给对应运行加 `--mapping`。")
    return df, warnings


# ---------------------------------------------------------------------------
# 5. 标准化基因家族矩阵
# ---------------------------------------------------------------------------

MATRIX_LONG_COLUMNS = (
    "Family_ID", "Family_Name", "Source_Mode", "Source_Method", "Species",
    "N_Members", "N_Relations",
)


def _family_id(row: dict[str, str]) -> str:
    """B2 优先用 Pfam accession，其次模型名；B1 用参考蛋白 ID。"""
    for col in ("Pfam_ID", "Reference_ID"):
        v = str(row.get(col, "")).strip()
        if v:
            return v
    return ""


def build_family_matrix(bundle: Bundle) -> tuple[pd.DataFrame, pd.DataFrame]:
    """返回 (长表, 宽表)。

    * 行键 = `(Family_ID, Source_Mode)`：B1 的 `Reference_ID` 与 B2 的
      `Pfam_ID` 语义不同，**不跨模式合并**，否则等于把 BLAST 与 HMM 混算。
    * 值 = 该物种该家族的**唯一蛋白数**（拷贝数），不是关系条数。
    * 没出现的 (家族, 物种) 组合填 0（矩阵语义，不是「编造命中」）。
    """
    t = bundle.table
    sub = t[t["Source_Mode"].isin(MATRIX_MODES)].copy()

    rows: list[dict[str, object]] = []
    if len(sub):
        # 逐行算 Family_ID（按列取值，避免 apply 里丢类型）
        fam_ids = [
            _family_id({"Pfam_ID": p, "Reference_ID": r})
            for p, r in zip(sub["Pfam_ID"].astype(str),
                            sub["Reference_ID"].astype(str))
        ]
        sub["_Family_ID"] = fam_ids
        sub["_Species"] = sub["Species"].astype(str).str.strip().replace("", UNASSIGNED)
        keys = ["_Family_ID", "Source_Mode", "Source_Method", "_Species"]
        for k, g in sub.groupby(keys, dropna=False, sort=True):
            rows.append({
                "Family_ID": k[0] or UNASSIGNED,
                "Family_Name": bundle.family_name,
                "Source_Mode": k[1], "Source_Method": k[2], "Species": k[3],
                "N_Members": int(g["Protein_ID"].nunique()),
                "N_Relations": int(len(g)),
            })
    long = pd.DataFrame(rows, columns=list(MATRIX_LONG_COLUMNS))

    # 宽表：行 = (Family_ID, Source_Mode, Source_Method)，列 = 物种
    if len(long):
        wide = long.pivot_table(
            index=["Family_ID", "Source_Mode", "Source_Method"],
            columns="Species", values="N_Members", aggfunc="sum",
            fill_value=0, observed=True,
        ).reset_index()
        wide.columns.name = None
        for c in wide.columns:
            if c not in ("Family_ID", "Source_Mode", "Source_Method"):
                wide[c] = wide[c].astype("int64")
        wide = wide.sort_values(
            ["Family_ID", "Source_Mode"], kind="mergesort").reset_index(drop=True)
    else:
        wide = pd.DataFrame(columns=["Family_ID", "Source_Mode", "Source_Method"])
    return long, wide


# ---------------------------------------------------------------------------
# 汇总写出
# ---------------------------------------------------------------------------

@dataclass(slots=True)
class Deliverables:
    files: dict[str, Path] = field(default_factory=dict)
    count_summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    gene_id_map: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_long: pd.DataFrame = field(default_factory=pd.DataFrame)
    matrix_wide: pd.DataFrame = field(default_factory=pd.DataFrame)
    warnings: list[str] = field(default_factory=list)


def write_deliverables(bundle: Bundle, out_dir: Path) -> Deliverables:
    out_dir.mkdir(parents=True, exist_ok=True)
    d = Deliverables()
    d.files.update(write_tables(bundle, out_dir))
    fasta_files, fasta_warn = write_fastas(bundle, out_dir)
    d.files.update({f"fasta:{k}": v for k, v in fasta_files.items()})
    d.warnings.extend(fasta_warn)

    d.count_summary = build_count_summary(bundle)
    d.files["count_summary"] = write_tsv(
        d.count_summary, out_dir / "family_count_summary.tsv")

    d.gene_id_map, id_warn = build_gene_id_map(bundle)
    d.warnings.extend(id_warn)
    d.files["gene_id_map"] = write_tsv(
        d.gene_id_map, out_dir / "gene_id_map.tsv")

    d.matrix_long, d.matrix_wide = build_family_matrix(bundle)
    d.files["matrix_long"] = write_tsv(
        d.matrix_long, out_dir / "family_matrix_long.tsv")
    d.files["matrix"] = write_tsv(d.matrix_wide, out_dir / "family_matrix.tsv")
    return d


__all__ = [
    "MATRIX_MODES", "UNASSIGNED", "Bundle", "build_bundle", "write_tables",
    "write_fastas", "build_count_summary", "build_gene_id_map",
    "build_family_matrix", "Deliverables", "write_deliverables",
]

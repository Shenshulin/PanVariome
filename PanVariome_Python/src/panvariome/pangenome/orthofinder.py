"""OrthoFinder 结果导入（只解析，不重写算法）。

R 源：`R/og_adapter.R`（`og_find_results_dir` / `og_read_orthogroups` /
`og_read_gene_count` / `og_read_unassigned` / `og_find_hog_file` / `og_count_matrix` /
`og_cross_check` / `og_convert_result`）+ `R/og_local.R::og_write_orthofinder`。

设计原则（照搬 R 版，不自行发明）：

* **只做格式转换**，不复制任何统计或绘图代码 —— 输出必须能被 `pangenome.io` 的
  `load_gene_count` / `load_og_matrix` / `load_trait_table` 原样读取；
* **不能无损转换的部分一律显式记录**，绝不静默丢弃（未分配基因、HOG 旁路、
  跨 OG 重复基因都进报告）；
* **GeneCount 一律由 `Orthogroups.tsv` 计数生成**，不读 HOG。HOG 是层级**拆分**
  后的结果，成员与 OG 不同；用 HOG 计数会让 GeneCount 系统性偏小（R 版实测：
  同一份运行 OG0000000 是 Bsub 5 / Ecoli 3 / Paer 11，N1.HOG0000000 却是 0 / 2 / 1）。

一处**刻意差异**：`og_write_orthofinder` 的 R 版在 Windows 上写 CRLF，这里统一写
LF（与 `core.io.write_csv` 同一取向）；测试比对时把 CRLF 归一化。
"""

from __future__ import annotations

import json
import re
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from panvariome.pangenome import rbh

#: Orthogroups.tsv 在结果目录里的相对位置。
ORTHOGROUPS_REL = ("Orthogroups", "Orthogroups.tsv")
GENECOUNT_REL = ("Orthogroups", "Orthogroups.GeneCount.tsv")
UNASSIGNED_REL = ("Orthogroups", "Orthogroups_UnassignedGenes.tsv")
HOG_DIR = "Phylogenetic_Hierarchical_Orthogroups"
TREE_REL = ("Species_Tree", "SpeciesTree_rooted_node_labels.txt")

#: HOG 表里非物种的列名。
HOG_ID_COLS = ("HOG", "OG", "Gene Tree Parent Clade")


# =============================================================================
# 基础 IO
# =============================================================================

def _read_tsv(path: str | Path) -> pd.DataFrame | None:
    """按制表符读，**保留空单元格为空串**（等价 `fread(quote="", na.strings=NULL)`）。

    不用 `pandas.read_csv`：`quote` 语义与 `fread` 不一致，而 OrthoFinder 的
    单元格里可能出现引号类字符（基因 ID 常见 `'`），一旦被当作引号整行就会错位。
    这里手工切分，短行补空串（`fill=TRUE` 的等效做法）。
    """
    p = Path(str(path))
    if not p.is_file():
        return None
    text = p.read_text(encoding="utf-8", errors="replace")
    lines = [ln.rstrip("\r") for ln in text.split("\n")]
    while lines and lines[-1] == "":
        lines.pop()
    if not lines:
        return None
    header = lines[0].split("\t")
    ncol = len(header)
    if ncol == 0:
        return None
    rows = []
    for ln in lines[1:]:
        cells = ln.split("\t")
        if len(cells) < ncol:
            cells = cells + [""] * (ncol - len(cells))
        rows.append(cells[:ncol])
    return pd.DataFrame(rows, columns=header, dtype=object)


def split_cell(cell: object) -> list[str]:
    """单元格 → 基因 ID 列表（`og_split_cell`）：按 `,` 切、去空白、丢空项。"""
    if cell is None:
        return []
    s = str(cell).strip()
    if not s:
        return []
    return [v.strip() for v in s.split(",") if v.strip()]


def _norm(path: Path) -> str:
    return str(path).replace("\\", "/")


# =============================================================================
# 定位结果目录
# =============================================================================

def find_results_dir(path: str | Path) -> dict[str, object]:
    """找到 OrthoFinder 的 `Results_*` 目录（`og_find_results_dir`）。

    接受三种输入：`Results_*` 本身、`-o` 指定的输出目录（其下可能有多个
    `Results_*`，取 **mtime 最新**）、或任一祖先目录。
    """
    p = Path(str(path))
    if not p.is_dir():
        return {"ok": False, "dir": None, "all": [], "message": f"目录不存在：{path}"}

    def probe(d: Path) -> bool:
        f = d.joinpath(*ORTHOGROUPS_REL)
        return f.is_file() and f.stat().st_size > 0

    if probe(p):
        return {"ok": True, "dir": _norm(p.resolve()), "all": [_norm(p.resolve())], "message": ""}

    subs = [q for q in p.iterdir() if q.is_dir() and q.name.startswith("Results_")]
    hits = [q for q in subs if probe(q)]
    if not hits:
        return {"ok": False, "dir": None, "all": [],
                "message": (f"在 {p.name} 下找不到 Orthogroups/Orthogroups.tsv；"
                            "请确认这是 OrthoFinder 的结果目录。")}
    hits.sort(key=lambda q: q.stat().st_mtime, reverse=True)
    all_dirs = [_norm(q.resolve()) for q in hits]
    return {"ok": True, "dir": all_dirs[0], "all": all_dirs, "message": ""}


# =============================================================================
# 读 Orthogroups.tsv（成员列表，OG 层级）
# =============================================================================

def read_orthogroups(results_dir: str | Path) -> dict[str, object]:
    """读 `Orthogroups/Orthogroups.tsv`（`og_read_orthogroups`）。

    返回 `{ok, og, species, members, message, path}`，其中 `members[sp][i]` 是
    第 i 个 OG 在该物种下的基因 ID 列表。
    """
    path = Path(str(results_dir)).joinpath(*ORTHOGROUPS_REL)
    df = _read_tsv(path)
    if df is None or not df.shape[1]:
        return {"ok": False, "og": [], "species": [], "members": {},
                "message": "读不到 Orthogroups.tsv"}

    names = list(df.columns)
    names[0] = "Orthogroup"
    df.columns = names

    og = [str(v).strip() for v in df["Orthogroup"]]
    keep = [bool(v) for v in og]
    if not all(keep):
        df = df.loc[keep].reset_index(drop=True)
        og = [v for v, k in zip(og, keep) if k]
    if len(set(og)) != len(og):
        dups: list[str] = []
        for v in og:
            if og.count(v) > 1 and v not in dups:
                dups.append(v)
        return {"ok": False, "og": og, "species": [], "members": {},
                "message": "Orthogroups.tsv 里有重复 OG ID：" + ", ".join(dups[:5])}

    species = [c for c in df.columns if c != "Orthogroup" and str(c).strip()]
    members = {str(sp): [split_cell(v) for v in df[sp]] for sp in species}
    return {"ok": True, "og": og, "species": species, "members": members,
            "message": "", "path": str(path)}


# =============================================================================
# 读官方 GeneCount（用于交叉校验）
# =============================================================================

def read_gene_count(results_dir: str | Path) -> dict[str, object] | None:
    """读 `Orthogroups.GeneCount.tsv`（`og_read_gene_count`），返回矩阵 + Total。

    ⚠ 先建列再赋 index：`pd.DataFrame({...}, index=og)` 会按索引**对齐**，
    RangeIndex 与 OG 名字对不上就整张表变 NaN（且不报错）。
    """
    path = Path(str(results_dir)).joinpath(*GENECOUNT_REL)
    df = _read_tsv(path)
    if df is None:
        return None
    names = list(df.columns)
    names[0] = "Orthogroup"
    df.columns = names
    has_total = "Total" in names
    sp = [str(c) for c in names if c not in ("Orthogroup", "Total")]
    og = [str(v).strip() for v in df["Orthogroup"]]
    mat = pd.DataFrame({s: pd.to_numeric(df[s], errors="coerce").astype("float64").to_numpy()
                        for s in sp}, columns=sp)
    mat.index = pd.Index(og)
    total = (pd.to_numeric(df["Total"], errors="coerce").astype("float64").to_numpy()
             if has_total else None)
    return {"mat": mat, "species": sp, "has_total": has_total, "total": total}


# =============================================================================
# 读未分配基因
# =============================================================================

def read_unassigned(results_dir: str | Path) -> dict[str, object]:
    """读 `Orthogroups_UnassignedGenes.tsv`（`og_read_unassigned`）。"""
    path = Path(str(results_dir)).joinpath(*UNASSIGNED_REL)
    df = _read_tsv(path)
    if df is None:
        return {"n": 0, "by_species": {}, "og": []}
    names = list(df.columns)
    names[0] = "Orthogroup"
    df.columns = names
    sp = [c for c in names if c != "Orthogroup"]
    by = {str(s): int(sum(len(split_cell(v)) for v in df[s])) for s in sp}
    return {"n": int(sum(by.values())), "by_species": by,
            "og": [str(v) for v in df["Orthogroup"]]}


# =============================================================================
# HOG 文件（旁路信息，不参与主表）
# =============================================================================

_ROOT_RE = re.compile(r"\)([A-Za-z0-9_.]+)\s*;?\s*$")


def find_hog_file(results_dir: str | Path) -> dict[str, object]:
    """按物种树根节点找 HOG 文件并逐级回退（`og_find_hog_file`）。

    回退顺序（R 版实测得出）：
      1) `SpeciesTree_rooted_node_labels.txt` 的根标签 `<root>.tsv`；
      2) 覆盖全部物种的那个 tsv（按表头物种集合数取最大）。

    R 版还有第 3 级「任意 tsv」，但第 2 级的条件 `any(nsp == max(nsp))` 在文件非空时
    恒真，所以那一级**不可能到达**（死代码）；这里照样不实现，遇到时行为一致。
    """
    d = Path(str(results_dir)).joinpath(HOG_DIR)
    if not d.is_dir():
        return {"ok": False, "file": None, "level": None,
                "reason": "没有 Phylogenetic_Hierarchical_Orthogroups 目录"}
    files = sorted(q for q in d.iterdir() if q.is_file() and q.suffix == ".tsv")
    if not files:
        return {"ok": False, "file": None, "level": None, "reason": "目录为空"}

    root = None
    tree = Path(str(results_dir)).joinpath(*TREE_REL)
    if tree.is_file():
        tl = "".join(tree.read_text(encoding="utf-8", errors="replace").splitlines())
        m = _ROOT_RE.search(tl)
        if m:
            root = m.group(1)
    if root:
        for f in files:
            if f.stem.lower() == root.lower():
                return {"ok": True, "file": str(f), "level": root,
                        "reason": f"按物种树根节点 {root} 选中"}

    heads = []
    for f in files:
        df = _read_tsv(f)
        cols = [] if df is None else [c for c in df.columns if c not in HOG_ID_COLS]
        heads.append(len(cols))
    best = int(np.argmax(heads)) if heads else 0        # which.max = 第一个最大值
    pick = files[best]
    return {"ok": True, "file": str(pick), "level": pick.stem,
            "reason": "未匹配到根节点标签，选覆盖物种最多的层级文件"}


# =============================================================================
# 计数与交叉校验
# =============================================================================

def count_matrix(og, species, members) -> pd.DataFrame:
    """由成员列表算 OG × 物种 计数矩阵（`og_count_matrix`）。

    ⚠ 用**列表**而不是 `Series` 填列：pandas 会按索引对齐，`Series` 的 RangeIndex
    与 `og` 的索引一对不上就整列变 NaN（这个坑踩过一次，计数全 0 还不报错）。
    """
    og = [str(v) for v in og]
    species = [str(s) for s in species]
    data = {sp: [len(g) for g in list(members[sp])[:len(og)]] for sp in species}
    df = pd.DataFrame(data, columns=species, dtype="int64")
    df.index = pd.Index(og)
    return df


def cross_check(calc: pd.DataFrame,
                official: dict[str, object] | None) -> dict[str, object]:
    """自算计数与官方 GeneCount 逐格比对（`og_cross_check`）。

    这是「不得静默丢数据」的兜底：只要有一格对不上，就说明解析与 OrthoFinder
    自己的计数不一致，此时**阻断转换**并报出差异。
    """
    if official is None:
        return {"ok": True, "available": False, "n_mismatch": 0, "details": pd.DataFrame(),
                "message": "官方 GeneCount 不可用，跳过交叉校验"}
    mat = official["mat"]
    assert isinstance(mat, pd.DataFrame)
    common_sp = [c for c in calc.columns if c in mat.columns]
    common_og = [i for i in calc.index if i in mat.index]
    if not common_sp or not common_og:
        return {"ok": False, "available": True, "n_mismatch": None, "details": pd.DataFrame(),
                "message": "自算结果与官方 GeneCount 没有共同的 OG 或物种"}

    a = calc.loc[common_og, common_sp]
    b = mat.loc[common_og, common_sp].fillna(0)
    rows: list[dict[str, object]] = []
    # which(a != b, arr.ind=TRUE) 是**列优先**顺序：先按物种列，再按 OG 行
    for sp in common_sp:
        av = a[sp].to_numpy(dtype="float64")
        bv = b[sp].to_numpy(dtype="float64")
        for k in range(len(common_og)):
            if av[k] != bv[k]:
                rows.append({"Orthogroup": common_og[k], "Species": sp,
                             "calculated": int(av[k]), "official": int(bv[k])})
    details = pd.DataFrame(rows, columns=["Orthogroup", "Species", "calculated", "official"])
    n_cells = len(common_og) * len(common_sp)
    n_mis = len(details)
    return {
        "ok": n_mis == 0, "available": True, "n_mismatch": n_mis, "details": details,
        "n_cells": n_cells,
        "missing_og": [i for i in mat.index if i not in calc.index],
        "extra_og": [i for i in calc.index if i not in mat.index],
        "message": (f"交叉校验通过：{n_cells} 个单元格与官方 GeneCount 完全一致"
                    if n_mis == 0 else
                    f"交叉校验失败：{n_mis} / {n_cells} 个单元格与官方 GeneCount 不一致"),
    }


# =============================================================================
# 写 OrthoFinder 同构目录（本机引擎的产物）
# =============================================================================

def _write_tsv(df: pd.DataFrame, path: Path, na: str = "") -> Path:
    """写 TSV（LF 换行、不引用）；**0 行也写表头**（`fwrite`/`write.table` 一致）。

    `na` 是缺失值的写法：成员表/计数表用空串（`fwrite(na="")`），
    trait 模板用 `"NA"`（`fwrite(na="NA")`）—— 两处口径本来就不一样。
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(str(c) for c in df.columns)]
    for row in df.itertuples(index=False, name=None):
        lines.append("\t".join(na if pd.isna(v) else str(v) for v in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_results(clusters, unassigned, species, out_dir: str | Path) -> dict[str, object]:
    """把同源群写成 OrthoFinder 同构目录（`og_write_orthofinder`）。

    产出 `Orthogroups/Orthogroups.tsv`、`Orthogroups.GeneCount.tsv`、
    `Orthogroups_UnassignedGenes.tsv`，外加 `LOCAL_ENGINE.txt` 让
    `find_results_dir()` 认得出来。
    """
    d = Path(str(out_dir))
    od = d / "Orthogroups"
    od.mkdir(parents=True, exist_ok=True)

    clusters = [list(map(str, c)) for c in clusters]
    species = [str(s) for s in species]
    n = len(clusters)
    og_id = [f"OG{k:07d}" for k in range(n)]

    cells: dict[str, list[str]] = {}
    for sp in species:
        col = []
        for mem in clusters:
            genes = [rbh.gene_of(m) for m in mem if rbh.species_part(m) == sp]
            col.append(", ".join(genes))
        cells[sp] = col

    tbl = {"Orthogroup": og_id}
    for sp in species:
        tbl[sp] = cells[sp]
    orthogroups = _write_tsv(pd.DataFrame(tbl, columns=["Orthogroup", *species]),
                             od / "Orthogroups.tsv")

    cnt = pd.DataFrame({sp: [len([g for g in v.split(", ") if g]) if v else 0
                             for v in cells[sp]] for sp in species},
                       index=range(n), columns=species).astype("int64")
    gc: dict[str, object] = {"Orthogroup": og_id}
    for sp in species:
        gc[sp] = cnt[sp].tolist()
    gc["Total"] = cnt.sum(axis=1).tolist()
    gene_count = _write_tsv(pd.DataFrame(gc, columns=["Orthogroup", *species, "Total"]),
                            od / "Orthogroups.GeneCount.tsv")

    unassigned = [str(v) for v in unassigned]
    if unassigned:
        u_sp = [rbh.species_part(v) for v in unassigned]
        u_id = [rbh.gene_of(v) for v in unassigned]
        ut: dict[str, object] = {"Orthogroup": u_id}
        for sp in species:
            hit = [g for g, s in zip(u_id, u_sp) if s == sp]
            pad = hit + [""] * max(0, len(u_id) - len(hit))
            ut[sp] = pad[:len(u_id)]
        un_df = pd.DataFrame(ut, columns=["Orthogroup", *species])
    else:
        un_df = pd.DataFrame({"Orthogroup": pd.Series(dtype=object),
                             **{sp: pd.Series(dtype=object) for sp in species}},
                             columns=["Orthogroup", *species])
    unassigned_path = _write_tsv(un_df, od / "Orthogroups_UnassignedGenes.tsv")

    (d / "LOCAL_ENGINE.txt").write_text(
        "# Produced by syri_suite local engine (orthologr DIAMOND2 RBH)\n"
        f"# species: {', '.join(species)}\n"
        f"# clusters: {n}\n", encoding="utf-8")

    return {"ok": True, "dir": str(od), "gene_count": str(gene_count),
            "orthogroups": str(orthogroups)}


# =============================================================================
# 主转换
# =============================================================================

def convert_result(results_dir: str | Path, out_dir: str | Path, species_order=None,
                   params: dict[str, object] | None = None,
                   block_on_mismatch: bool = True) -> dict[str, object]:
    """把 OrthoFinder 结果转成三张表（`og_convert_result`）。

    表 A `Orthogroups.GeneCount.tsv`（含 Total，与 OrthoFinder 原生同格式）、
    表 C `trait_template.txt`（**只能给空模板** —— 表型数据 OrthoFinder 里没有来源，
    拿示例表型硬套就是伪造数据）、以及无损旁路 `orthogroup_members.tsv`。
    """
    warnings: list[str] = []
    errors: list[str] = []

    # -- 1. 定位 ---------------------------------------------------------------
    loc = find_results_dir(results_dir)
    if not loc["ok"]:
        return {"ok": False, "report": {"ok": False, "errors": [loc["message"]]},
                "paths": {}}
    rd = Path(str(loc["dir"]))

    # -- 2. 读成员 -------------------------------------------------------------
    og = read_orthogroups(rd)
    if not og["ok"]:
        return {"ok": False, "report": {"ok": False, "errors": [og["message"]]}, "paths": {}}

    species = list(og["species"])              # type: ignore[arg-type]
    members = og["members"]
    assert isinstance(members, dict)
    og_list = list(og["og"])                   # type: ignore[arg-type]

    if species_order is not None:
        order = [str(s) for s in species_order]
        miss = [s for s in order if s not in species]
        extra = [s for s in species if s not in order]
        if miss:
            errors.append("期望的物种在结果里找不到：" + ", ".join(miss)
                          + "（结果里的物种：" + ", ".join(species) + "）")
        if extra:
            warnings.append("结果里有未预期的物种列：" + ", ".join(extra)
                            + "（可能是上传了多余的文件）")
        species = [s for s in order if s in species] + extra
        members = {s: members[s] for s in species}

    # -- 3. 计数 ---------------------------------------------------------------
    calc = count_matrix(og_list, species, members)

    all_genes: list[str] = []
    for sp in species:
        for lst in members[sp]:
            all_genes.extend(lst)
    counts: dict[str, int] = {}
    for g in all_genes:
        counts[g] = counts.get(g, 0) + 1
    n_dup_gene = sum(1 for g in all_genes if counts[g] > 1)
    if n_dup_gene:
        dup_ex = [g for g in dict.fromkeys(all_genes) if counts[g] > 1]
        warnings.append(f"有 {n_dup_gene} 个基因 ID 出现在多个 OG 中（如 "
                        + ", ".join(dup_ex[:3]) + "）；OrthoFinder 正常不会这样，"
                        "请确认输入未混入重复序列。")

    # -- 4. 交叉校验 -----------------------------------------------------------
    official = read_gene_count(rd)
    cc = cross_check(calc, official)
    if cc["available"] and not cc["ok"]:
        if block_on_mismatch:
            errors.append(str(cc["message"]))
            det = cc["details"]
            assert isinstance(det, pd.DataFrame)
            if len(det):
                head = det.head(3)
                errors.append("前几个差异：" + "；".join(
                    f"{r.Orthogroup}/{r.Species} 自算{int(r.calculated)} vs 官方{int(r.official)}"
                    for r in head.itertuples(index=False)))
        else:
            warnings.append(str(cc["message"]))

    # -- 5. 未分配 -------------------------------------------------------------
    un = read_unassigned(rd)
    if int(un["n"]) > 0:                       # type: ignore[arg-type]
        by = un["by_species"]
        assert isinstance(by, dict)
        warnings.append(f"有 {un['n']} 条基因未分配到任何 OG（"
                        + ", ".join(f"{k}={v}" for k, v in by.items())
                        + "）；已原样保留在 Orthogroups_UnassignedGenes.tsv，不参与三张表。")

    # -- 6. HOG 旁路 -----------------------------------------------------------
    hog = find_hog_file(rd)

    # -- 7. 写表 ---------------------------------------------------------------
    out = Path(str(out_dir))
    out.mkdir(parents=True, exist_ok=True)

    gc_tbl: dict[str, object] = {"Orthogroup": og_list}
    for sp in species:
        gc_tbl[sp] = calc[sp].tolist()
    gc_tbl["Total"] = calc.sum(axis=1).astype("int64").tolist()
    p_gc = out / "Orthogroups.GeneCount.tsv"

    tr_tbl: dict[str, object] = {"ID": ["Trait1"]}
    for sp in species:
        tr_tbl[sp] = [float("nan")]
    p_tr = out / "trait_template.txt"

    mem_tbl: dict[str, object] = {"Orthogroup": og_list,
                                  "TotalGenes": calc.sum(axis=1).astype("int64").tolist()}
    for sp in species:
        mem_tbl[sp] = [", ".join(members[sp][i]) for i in range(len(og_list))]
    p_mem = out / "orthogroup_members.tsv"

    if not errors:
        gc_df = pd.DataFrame(gc_tbl, columns=["Orthogroup", *species, "Total"])
        _write_tsv(gc_df, p_gc)
        _write_tsv(pd.DataFrame(tr_tbl, columns=["ID", *species]), p_tr, na="NA")
        _write_tsv(pd.DataFrame(mem_tbl, columns=["Orthogroup", "TotalGenes", *species]),
                   p_mem)
        src_un = rd.joinpath(*UNASSIGNED_REL)
        if src_un.is_file():
            shutil.copyfile(src_un, out / "Orthogroups_UnassignedGenes.tsv")

    # -- 8. 报告 ---------------------------------------------------------------
    report: dict[str, object] = {
        "ok": not errors,
        "errors": errors,
        "warnings": warnings,
        "results_dir": _norm(rd),
        "n_og": len(og_list),
        "n_species": len(species),
        "species": species,
        "n_genes_assigned": int(calc.to_numpy().sum()),
        "n_genes_unassigned": int(un["n"]),    # type: ignore[arg-type]
        "per_species_genes": {sp: int(calc[sp].sum()) for sp in species},
        "hog": {"file": Path(str(hog["file"])).name if hog["ok"] else None,
                "level": hog["level"], "reason": hog["reason"],
                "used_for_tables": False,
                "note": "HOG 为层级拆分结果，成员与 OG 不同；仅记录，不参与三张表"},
        "cross_check": {"available": cc["available"], "ok": cc["ok"],
                        "n_cells": cc.get("n_cells"),
                        "n_mismatch": cc.get("n_mismatch"),
                        "missing_og": list(cc.get("missing_og") or [])[:20],
                        "message": cc["message"]},
        "params": params,
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }
    (out / "conversion_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    return {"ok": bool(report["ok"]), "report": report,
            "paths": {"gene_count": str(p_gc), "trait_template": str(p_tr),
                      "members": str(p_mem),
                      "report": str(out / "conversion_report.json")}}


__all__ = [
    "ORTHOGROUPS_REL", "GENECOUNT_REL", "UNASSIGNED_REL", "HOG_DIR", "TREE_REL",
    "split_cell", "find_results_dir", "read_orthogroups", "read_gene_count",
    "read_unassigned", "find_hog_file", "count_matrix", "cross_check",
    "write_results", "convert_result",
]

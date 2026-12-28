"""泛基因组输入表的读取与矩阵派生。

R 源：`R/pg_utils.R`（`read_delim_safe` / `to_numeric` / `df_to_matrix` /
`load_gene_count` / `load_og_matrix` / `derive_og_matrix` / `load_trait_table`）。

三个「看起来能简化、简化就错」的口径
--------------------------------------
1. **`Total` 列必须先剔掉再算矩阵**。`Orthogroups.GeneCount.tsv` 末尾带一列
   `Total`（每行拷贝数之和），R 版在建矩阵之前删掉它；留着会被当成第 16 个
   「基因组」，泛基因组分类当场全错。
2. **`derive_og_matrix()` 要剔全 0 行**。取完与性状表的交集基因组之后，有些 OG
   在这批基因组里一个拷贝都没有（只在被裁掉的基因组上有），occupancy = 0 无类可归，
   不剔会被硬塞进 Shell。剔掉的行数记在 `dropped` 里如实报出来。
3. **交集为空时不裁列**。性状表与 GeneCount 的基因组名一个都对不上时，R 版保留
   完整矩阵，让用户在数据页看到「名字不匹配」，而不是拿到一个空表。

`read_delim_safe()` 的缺失值口径也照 R 版钉死：只有 `NA / NaN / na / N/A / 空串`
算缺失。**不要**用 pandas 默认的 `keep_default_na`，它还会把 `NULL`、`None`、
`#N/A`、`<NA>` 也当缺失，而 R 的 `fread(na.strings=...)` 不会。
"""

from __future__ import annotations


from dataclasses import dataclass
from pathlib import Path

import pandas as pd

#: R 版 `fread(na.strings = c("NA", "NaN", "na", "N/A", ""))`
NA_STRINGS: tuple[str, ...] = ("NA", "NaN", "na", "N/A", "")

#: `read_delim_safe()` 认得的分隔符（`fread` 自动识别的三种）
DELIMS: tuple[str, ...] = ("\t", ",", ";")

#: 主键列名：GeneCount / OG 矩阵用 `Orthogroup`，性状表用 `ID`
ID_ORTHOGROUP: str = "Orthogroup"
ID_TRAIT: str = "ID"

#: GeneCount 里必须剔除的汇总列
TOTAL_COL: str = "Total"


@dataclass(slots=True)
class OgMatrix:
    """OG × 基因组拷贝数矩阵（R 版 `load_gene_count()` 等的返回值）。"""

    mat: pd.DataFrame
    genomes: list[str]
    raw: pd.DataFrame | None = None
    file: str = ""
    #: `derive_og_matrix()` 剔掉的全 0 行数；其它来源为 None
    dropped: int | None = None


@dataclass(slots=True)
class TraitTable:
    """性状表（行 = 性状，列 = 基因组）。"""

    df: pd.DataFrame
    genomes: list[str]
    file: str = ""


# =============================================================================
# 基础工具
# =============================================================================

def sniff_delimiter(line: str) -> str:
    """在制表符 / 逗号 / 分号里挑出现次数最多的那个（引号内不算）。

    与 `fread` 的自动识别对齐；全都没有时退回制表符（本项目的默认格式）。
    """
    best, best_n = "\t", 0
    for d in DELIMS:
        n = 0
        in_quote = False
        for ch in line:
            if ch == '"':
                in_quote = not in_quote
            elif ch == d and not in_quote:
                n += 1
        if n > best_n:
            best, best_n = d, n
    return best


def _is_number(tok: str) -> bool:
    try:
        float(tok)
    except (TypeError, ValueError):
        return False
    return True


def _has_header(first_line: str, sep: str) -> bool:
    """判断第一行是表头还是数据（`fread` 的自动识别，规则写死在这里）。

    优先认已知的主键列名；否则「第一行里一个数值都没有」就当表头。本项目的三种
    输入（GeneCount / og.txt / trait.txt）都带表头；无表头时首行是
    `OG1\\t3\\t2` 这种带数值的行，不会被误当表头。
    """
    tokens = [t.strip().strip('"') for t in first_line.split(sep)]
    if len(tokens) <= 1:
        return False
    if any(t in (ID_ORTHOGROUP, ID_TRAIT, TOTAL_COL) for t in tokens):
        return True
    return not any(_is_number(t) for t in tokens)


def read_delim_safe(path: str | Path) -> pd.DataFrame:
    """读分隔符表格：自动识别 `\\t` / `,` / `;`，列名去空白、丢掉空列名。

    空文件返回空 DataFrame（R 版 `fread` 会报错，但界面里空文件是常态，
    这里给一个能判断的空表更有用）。
    """
    p = Path(path)
    raw = p.read_text(encoding="utf-8-sig", errors="replace")
    if not raw.strip("\r\n"):
        return pd.DataFrame()

    first = raw.splitlines()[0]
    sep = sniff_delimiter(first)
    use_header = _has_header(first, sep)

    df = pd.read_csv(
        p, sep=sep, header=0 if use_header else None,
        keep_default_na=False, na_values=list(NA_STRINGS),
        encoding="utf-8-sig", engine="python",
    )
    if not use_header:
        df.columns = [str(i) for i in range(df.shape[1])]

    df.columns = [str(c).strip() for c in df.columns]
    keep = [bool(str(c)) for c in df.columns]
    return df.loc[:, keep]


def to_numeric(values) -> pd.Series:
    """字符 -> 数值（转不了的记 NaN），等价 `suppressWarnings(as.numeric(as.character(x)))`。"""
    if isinstance(values, pd.Series):
        return pd.to_numeric(values.astype(str).where(values.notna()), errors="coerce")
    return pd.to_numeric(pd.Series(values, dtype="object").astype(str), errors="coerce")


def df_to_matrix(
    df: pd.DataFrame, id_col: str = ID_ORTHOGROUP, na_to_zero: bool = False
) -> pd.DataFrame:
    """data.frame -> 数值矩阵（行名 = `id_col`，列 = 其余列）。

    `na_to_zero=True` 用于 GeneCount（缺失的拷贝数就是 0）；OG 矩阵保持 NaN，
    因为「没有这个数字」和「零个拷贝」在历史文件里是两种意思。
    """
    ids = df[id_col].astype(str).tolist()
    gcols = [c for c in df.columns if c != id_col]
    data = {g: to_numeric(df[g]).to_numpy(dtype="float64") for g in gcols}
    mat = pd.DataFrame(data, index=pd.Index(ids, name=id_col), columns=gcols)
    if na_to_zero:
        mat = mat.fillna(0.0)
    return mat


# =============================================================================
# 读入
# =============================================================================

def load_gene_count(path: str | Path) -> OgMatrix | None:
    """读 `Orthogroups.GeneCount.tsv`（先剔 `Total`）。"""
    df = read_delim_safe(path)
    if df.empty:
        return None
    if ID_ORTHOGROUP not in df.columns:
        df = df.rename(columns={df.columns[0]: ID_ORTHOGROUP})
    if TOTAL_COL in df.columns:
        df = df.drop(columns=[TOTAL_COL])

    return OgMatrix(
        mat=df_to_matrix(df, ID_ORTHOGROUP, na_to_zero=True),
        genomes=[c for c in df.columns if c != ID_ORTHOGROUP],
        raw=df,
        file=Path(path).name,
    )


def load_og_matrix(path: str | Path) -> OgMatrix | None:
    """读历史 `og.txt`（OG × genome 拷贝数矩阵，带 `Total` 也不剔）。

    2026-10-31 起界面上不再上传 `og.txt`：它与 GeneCount 是同一份矩阵（只多 `Total`
    列），直接由 `derive_og_matrix()` 从 GeneCount 派生。本函数保留，仅用于读历史文件。
    """
    df = read_delim_safe(path)
    if df.empty:
        return None
    if ID_ORTHOGROUP not in df.columns:
        df = df.rename(columns={df.columns[0]: ID_ORTHOGROUP})

    return OgMatrix(
        mat=df_to_matrix(df, ID_ORTHOGROUP),
        genomes=[c for c in df.columns if c != ID_ORTHOGROUP],
        raw=df,
        file=Path(path).name,
    )


def load_trait_table(path: str | Path) -> TraitTable | None:
    """读 `trait.txt`（行 = 性状，列 = 基因组；除 `ID` 外一律转数值）。"""
    df = read_delim_safe(path)
    if df.empty:
        return None
    if ID_TRAIT not in df.columns:
        df = df.rename(columns={df.columns[0]: ID_TRAIT})

    gcols = [c for c in df.columns if c != ID_TRAIT]
    for g in gcols:
        df[g] = to_numeric(df[g])

    return TraitTable(df=df, genomes=gcols, file=Path(path).name)


def derive_og_matrix(gc: OgMatrix | None, trait: TraitTable | None = None) -> OgMatrix | None:
    """由 GeneCount 派生 OG 矩阵（`derive_og_matrix`）。

    列 = GeneCount 与性状表的**交集**基因组（性状表缺失或用不上时取全部）；
    行 = 在这批基因组里至少有一个拷贝的 OG（全 0 行剔除，条数记在 `dropped`）。
    """
    if gc is None or gc.mat is None or gc.mat.size == 0:
        return None

    g = list(gc.mat.columns)
    if trait is not None:
        keep = [c for c in g if c in set(trait.genomes)]
        # 一个都对不上时不裁列：让用户看见完整矩阵，并由数据页给出名称不匹配的提示
        if keep:
            g = keep

    m = gc.mat.loc[:, g]
    # 在这批基因组里一个拷贝都没有的 OG：occupancy = 0，classify_occupancy() 无类可归
    n_copies = (m > 0).sum(axis=1)
    empty = (n_copies == 0) & n_copies.notna()
    dropped = int(empty.sum())
    if dropped:
        m = m.loc[~empty]
    if m.shape[0] == 0:
        return None

    raw = m.reset_index()
    raw = raw.rename(columns={raw.columns[0]: ID_ORTHOGROUP})
    return OgMatrix(mat=m, genomes=g, raw=raw, dropped=dropped, file="由 GeneCount 派生")


__all__ = [
    "NA_STRINGS", "DELIMS", "ID_ORTHOGROUP", "ID_TRAIT", "TOTAL_COL",
    "OgMatrix", "TraitTable",
    "sniff_delimiter", "read_delim_safe", "to_numeric", "df_to_matrix",
    "load_gene_count", "load_og_matrix", "load_trait_table", "derive_og_matrix",
]

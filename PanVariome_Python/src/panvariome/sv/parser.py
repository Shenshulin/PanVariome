"""SYRI `.out` 解析：发现、分层读取、长度口径、单文件聚合。

R 源：`R/syri_io.R` + `R/gb_util.R::gb_read_sv`。

文件格式（固定，无表头，制表符分隔，缺失值写作 `-` 或 `.`）
----------------------------------------------------
```
1 ChrA  2 StartA  3 EndA  4 RefSeq  5 AltSeq
6 ChrB  7 StartB  8 EndB  9 ID      10 Parent  11 Type  12 DupType
```
`ChrA` 为空表示「非参考基因组一侧的未比对区」，只存在于 `.out`，VCF 表达不了；
这类行会被保留（Q4），但长度与坐标为空。

四层读取（与 R 版一一对应，不要合并）
--------------------------------
| 用途 | 函数 | 读哪些列 | 产出 |
|---|---|---|---|
| 扫描聚合 | `read_slim` | 1,2,3,4,5,11,12 | 窄表 + `Len` |
| 长度密度 | `read_lengths` | 2,3,4,5,11 | `{type: ndarray}` |
| 明细页 | `read_detail` | 1,2,3,6,7,8,9,10,11,12 | 10 列 |
| 基因注释 | `read_positions` | 1,2,3,4,5,9,11 | 坐标 + `ID` + `Len` |

长度口径（最关键的一处，任何「简化」都会让结果对不上）
------------------------------------------------
* SNP 恒为 1；
* DEL = `len(RefSeq) - len(AltSeq)`；
* INS = `len(AltSeq) - len(RefSeq)`；
* 其余类型 = `EndA - StartA + 1`；
* 结果 `<= 0` 记为 NA；两条序列任一缺失时 DEL/INS 退回参考跨度。

R 版注释里写得很清楚：SYRI 对 INS 把 `StartA/EndA` 写成同一锚点，参考跨度恒为 1，
真实插入长度只在 `AltSeq` 里；DEL 的参考跨度比实际缺失碱基数多 1。
"""

from __future__ import annotations

import os
import re
from dataclasses import replace
from pathlib import Path
from typing import Iterable, Iterator, Sequence

import numpy as np
import pandas as pd

from panvariome.core.exceptions import ParseError
from panvariome.core.models import ScanResult
from panvariome.logging import get_logger
from panvariome.sv.filter import (
    DEFAULT_PATTERN,
    DROP_SNP,
    SYRI_CLASS_LEVELS,
    UNPLACED,
    class_of,
)

log = get_logger(__name__)

#: `.out` 的 12 个列名（顺序即文件顺序）
COLUMNS: tuple[str, ...] = (
    "ChrA", "StartA", "EndA", "RefSeq", "AltSeq",
    "ChrB", "StartB", "EndB", "ID", "Parent", "Type", "DupType",
)

#: R 版 `na.strings = c("-", ".")`
NA_STRINGS: tuple[str, ...] = ("-", ".")

_SLIM_COLS = (0, 1, 2, 3, 4, 10, 11)
_DETAIL_COLS = (0, 1, 2, 5, 6, 7, 8, 9, 10, 11)
_LEN_COLS = (1, 2, 3, 4, 10)
_POS_COLS = (0, 1, 2, 3, 4, 8, 10)

_READ_KW = dict(
    sep="\t",
    header=None,
    na_values=list(NA_STRINGS),
    keep_default_na=False,   # 只把 "-" / "." 当缺失，避免 "NA" 被误吞（基因 ID 可能是 NA 开头）
    low_memory=False,
)

#: 每个「样本 × 类型」为画密度曲线保留的长度样本上限。
#: 一份 .out 里 DEL 可能上百万行，KDE 需要的只是分布形状；等距抽样到 6000 点后
#: 曲线与全量几乎重合（实测），但避免了再读一遍文件（每份 268 MB，约 8 秒）。
LEN_SAMPLE_MAX: int = 6000


# =============================================================================
# 小工具：长度、样本名、文件发现
# =============================================================================

def _as_1d(values: object, *, numeric: bool) -> np.ndarray:
    """把标量/序列统一成 1 维数组；数值列按 R 的 `as.numeric()` 语义强转（失败为 NaN）。"""
    arr = np.atleast_1d(np.asarray(values, dtype=object))
    if numeric:
        return pd.to_numeric(pd.Series(arr), errors="coerce").to_numpy(dtype="float64")
    return arr


def class_vector(types: Iterable[object]) -> np.ndarray:
    """类型列 -> 大类向量（`class_of` 的向量化版本）。

    词表只有 20 个类型，先对**唯一值**做 Python 级映射，再按分类编码取值；
    对 300 万行逐行调用 `class_of()` 会多花 2–3 秒（实测），这是扫描的主要开销之一。
    """
    s = pd.Series(types, dtype="object")
    cat = s.astype("category")
    categories = list(cat.cat.categories)
    labels = np.array([class_of(c) for c in categories], dtype=object)
    codes = cat.cat.codes.to_numpy()
    out = np.empty(len(codes), dtype=object)
    known = codes >= 0
    out[known] = labels[codes[known]]
    out[~known] = "其他"
    return out


def variant_length(
    type_: object,
    start: object,
    end: object,
    ref: object,
    alt: object,
) -> np.ndarray:
    """五类长度口径（逐字复刻 `R/syri_io.R::.syri_variant_len`）。

    参数可为标量或等长序列（pandas Series / list / ndarray），返回 `float64` 数组，
    缺失与 `<= 0` 的位置是 `NaN`。

    实现上刻意避免逐行 Python 循环：真实文件单文件 200–700 万行，
    逐行 `len(str(x))` 会让单文件扫描从 2 秒级退化到分钟级。
    """
    ty = _as_1d(type_, numeric=False)
    n = ty.size
    st = _as_1d(start, numeric=True)
    en = _as_1d(end, numeric=True)
    rf = _as_1d(ref, numeric=False)
    al = _as_1d(alt, numeric=False)

    def _fit(arr: np.ndarray, label: str) -> np.ndarray:
        """标量广播到 n；长度既不是 1 也不是 n 就报错（不静默截断）。"""
        if arr.size == 1 and n > 1:
            return np.repeat(arr, n)
        if arr.size != n:
            raise ValueError(f"variant_length: {label} 长度 {arr.size} 与 type 长度 {n} 不一致")
        return arr

    st = _fit(st, "start")
    en = _fit(en, "end")
    rf = _fit(rf, "ref")
    al = _fit(al, "alt")

    # 参考跨度兜底：R 是 as.numeric(end) - as.numeric(start) + 1
    length = (en - st + 1.0).astype("float64", copy=True)

    # nchar(NA) 在 R 里返回 2，所以 R 自己的注释也强调「缺失判断必须用原始列」；
    # 这里先把缺失的长度记 0，随后用 has_allele 掩码保证不会被用到。
    # "-" / "." 在文件里是缺失标记（R 的 na.strings），直接传数组时也要按缺失处理。
    s_ref = pd.Series(rf)
    s_alt = pd.Series(al)
    ref_missing = s_ref.isna() | s_ref.isin(NA_STRINGS)
    alt_missing = s_alt.isna() | s_alt.isin(NA_STRINGS)
    has_allele = (~ref_missing).to_numpy() & (~alt_missing).to_numpy()
    n_ref = s_ref.str.len().where(~ref_missing, 0).to_numpy(dtype="float64")
    n_alt = s_alt.str.len().where(~alt_missing, 0).to_numpy(dtype="float64")

    i_snp = ty == "SNP"
    i_del = (ty == "DEL") & has_allele
    i_ins = (ty == "INS") & has_allele

    length[i_snp] = 1.0
    length[i_del] = n_ref[i_del] - n_alt[i_del]
    length[i_ins] = n_alt[i_ins] - n_ref[i_ins]

    # R: len[!is.na(len) & len <= 0] <- NA
    bad = (~np.isnan(length)) & (length <= 0)
    length[bad] = np.nan
    return length


def coerce_numeric(df: pd.DataFrame, cols: Iterable[str]) -> pd.DataFrame:
    """保证坐标列是数值型（对应 R 的 `.syri_coerce_numeric`）。

    `fread` 的类型推断在极端文件上会给出 character（例如整列都是 `-`），
    这里统一做一次 `to_numeric`，无法解析的值变 NaN 而不是抛异常。
    """
    for col in cols:
        if col in df.columns and not pd.api.types.is_numeric_dtype(df[col]):
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def sample_name(path: str | Path) -> str:
    """文件名 -> 样本名（`R/syri_io.R::syri_sample_name`，**不去参考前缀**）。

    >>> sample_name("zs_HTR001syri.out")   # 'zs_HTR001'
    >>> sample_name("zs11_zs4syri.out")    # 'zs11_zs4'
    """
    base = os.path.basename(str(path))
    b = re.sub(r"\.gz$", "", base, flags=re.IGNORECASE)
    b = re.sub(r"\.(out|txt|tsv)$", "", b, flags=re.IGNORECASE)
    b2 = re.sub(r"syri$", "", b, flags=re.IGNORECASE)
    b2 = re.sub(r"[_.\s-]+$", "", b2)
    return b2 if b2 else b


def gb_sample_name(path: str | Path) -> str:
    """文件名 -> 展示用样本名（`R/gb_util.R::gb_sample_name`，**会去掉参考前缀**）。

    >>> gb_sample_name("zs_HTR001syri.out")   # 'HTR001'
    >>> gb_sample_name("zs11_zs4syri.out")    # 'zs4'
    >>> gb_sample_name("ZS_ZS9syri.out")      # 'ZS9'
    """
    base = os.path.basename(str(path))
    b = re.sub(r"\.gz$", "", base, flags=re.IGNORECASE)
    b = re.sub(r"\.(out|txt|tsv)$", "", b, flags=re.IGNORECASE)
    b = re.sub(r"syri$", "", b, flags=re.IGNORECASE)
    b = re.sub(r"[_.\s-]+$", "", b)
    b = re.sub(r"^(zs11_|zs_|ZS_)", "", b)
    return b if b else base


def find_out_files(
    directory: str | Path | None,
    pattern: str | None = DEFAULT_PATTERN,
    recursive: bool = False,
) -> list[Path]:
    """列出目录下非空 `.out` 文件（对应 `syri_find_files`）。

    返回**排序后**的列表：R 的 `list.files` 也是字典序，扫描顺序必须稳定，
    否则 `--jobs` 并行时日志顺序会飘。
    """
    if directory is None:
        return []
    d = Path(directory)
    if not d.is_dir():
        return []
    pat = re.compile(pattern or DEFAULT_PATTERN, re.IGNORECASE)

    it = d.rglob("*") if recursive else d.glob("*")
    files = [p for p in it if p.is_file() and pat.search(p.name)]
    files.sort(key=lambda p: str(p).lower())
    return [p for p in files if p.stat().st_size > 0]


# =============================================================================
# 缓存（键 = 用途 + 绝对路径 + 大小 + 修改时间，文件一变自动失效）
# =============================================================================

_CACHE: dict[str, object] = {}


def cache_key(path: str | Path, what: str) -> str:
    p = Path(path).resolve()
    st = p.stat()
    return f"{what}|{p.as_posix()}|{st.st_size}|{st.st_mtime_ns}"


def cache_get(key: str) -> object | None:
    return _CACHE.get(key)


def cache_set(key: str, value: object) -> None:
    _CACHE[key] = value


def clear_cache() -> None:
    """清空进程内缓存（测试与「强制重读」用）。"""
    _CACHE.clear()


def cache_info() -> dict[str, int]:
    """缓存条目数，供 doctor 观察内存占用。"""
    return {"entries": len(_CACHE)}


def _check_readable(path: str | Path) -> Path:
    p = Path(path)
    if not p.exists():
        raise ParseError(f"文件不存在：{p}")
    if p.is_dir():
        raise ParseError(f"期望 .out 文件，但给的是目录：{p}")
    return p


def _read(path: str | Path, cols: Sequence[int]) -> pd.DataFrame:
    """按列序号读取，列名取 `COLUMNS` 对应项。"""
    names = [COLUMNS[i] for i in cols]
    try:
        return pd.read_csv(path, usecols=list(cols), names=names, **_READ_KW)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=names)
    except (pd.errors.ParserError, UnicodeDecodeError, OSError) as exc:
        raise ParseError(f"解析失败：{path}（{exc}）") from exc


# =============================================================================
# 分层读取
# =============================================================================

def read_slim(path: str | Path) -> pd.DataFrame:
    """扫描用窄表：`ChrA/StartA/EndA/Type/DupType` + `Len`。

    `RefSeq/AltSeq` 只在算长度时用一下，算完立即丢弃（长序列不入内存/库）。
    """
    p = _check_readable(path)
    df = _read(p, _SLIM_COLS)
    coerce_numeric(df, ("StartA", "EndA"))
    df["Len"] = variant_length(df["Type"], df["StartA"], df["EndA"], df["RefSeq"], df["AltSeq"])
    return df.drop(columns=["RefSeq", "AltSeq"])


def read_detail(path: str | Path) -> pd.DataFrame:
    """完整 10 列（不含两条序列），明细页用。"""
    p = _check_readable(path)
    df = _read(p, _DETAIL_COLS)
    return coerce_numeric(df, ("StartA", "EndA", "StartB", "EndB"))


def read_lengths(path: str | Path, use_cache: bool = True) -> dict[str, np.ndarray]:
    """类型 -> 长度向量（只保留 `Len > 0` 的记录）。

    与 R 版一致：`Len` 不超过 `int32` 上限时用 `int32` 存储（省一半内存），
    超大跨度退回 `float64`。返回的 dict 按类型名排序（等价于 R 的 `split()`）。
    """
    p = _check_readable(path)
    key = cache_key(p, "len")
    if use_cache:
        hit = cache_get(key)
        if hit is not None:
            return hit  # type: ignore[return-value]

    df = _read(p, _LEN_COLS)
    coerce_numeric(df, ("StartA", "EndA"))
    length = variant_length(df["Type"], df["StartA"], df["EndA"], df["RefSeq"], df["AltSeq"])
    ty = df["Type"].astype("object")

    keep = (~np.isnan(length)) & (length > 0) & (ty.notna().to_numpy())
    length = length[keep]
    ty = ty.to_numpy()[keep]

    out: dict[str, np.ndarray] = {}
    if length.size:
        dtype = "int32" if float(np.nanmax(length)) <= np.iinfo(np.int32).max else "float64"
        for t in sorted(pd.unique(ty)):
            out[str(t)] = length[ty == t].astype(dtype if dtype == "int32" else "float64", copy=True)

    if use_cache:
        cache_set(key, out)
    return out


def read_positions(path: str | Path, use_cache: bool = True) -> pd.DataFrame:
    """坐标 + `ID` + `Len`，供基因区域注释使用（`syri_read_positions`）。"""
    p = _check_readable(path)
    key = cache_key(p, "pos")
    if use_cache:
        hit = cache_get(key)
        if hit is not None:
            return hit  # type: ignore[return-value]

    df = _read(p, _POS_COLS)
    coerce_numeric(df, ("StartA", "EndA"))
    df["Len"] = variant_length(df["Type"], df["StartA"], df["EndA"], df["RefSeq"], df["AltSeq"])
    df = df.drop(columns=["RefSeq", "AltSeq"])

    if use_cache:
        cache_set(key, df)
    return df


def read_detail_filtered(
    path: str | Path,
    classes: Sequence[str] = ("SR", "AL", "NOTAL"),
    use_cache: bool = True,
) -> pd.DataFrame:
    """明细 + 类别 + 参考跨度（`syri_read_detail_filtered`）。

    注意缓存的是**整张过滤后明细**（几十万行），R 版也这么干；
    批量扫 15 个样本时会占几百 MB，批量场景请传 `use_cache=False`。
    """
    p = _check_readable(path)
    key = cache_key(p, f"detail:{','.join(sorted(classes))}")
    if use_cache:
        hit = cache_get(key)
        if hit is not None:
            return hit  # type: ignore[return-value]

    df = read_detail(p)
    df["Class"] = class_vector(df["Type"])
    df = df[df["Class"].isin(list(classes))].copy()
    df["Span"] = pd.to_numeric(df["EndA"], errors="coerce") - pd.to_numeric(df["StartA"], errors="coerce") + 1
    df = df[["Class", "Type", "ChrA", "StartA", "EndA", "Span",
             "ChrB", "StartB", "EndB", "ID", "Parent", "DupType"]]

    if use_cache:
        cache_set(key, df)
    return df


# =============================================================================
# 单文件聚合扫描
# =============================================================================

def _empty(path: Path, message: str) -> ScanResult:
    try:
        size_mb = round(path.stat().st_size / 1024 ** 2, 1)
    except OSError:
        size_mb = 0.0
    return ScanResult(ok=False, path=str(path), sample=sample_name(path), file=path.name,
                      size_mb=size_mb, message=message)


def _order_by_class(df: pd.DataFrame) -> pd.DataFrame:
    """按 SYRI_CLASS_LEVELS 排序（含「其他」在最后），与 R 的 factor 排序一致。"""
    rank = {c: i for i, c in enumerate(SYRI_CLASS_LEVELS)}
    df = df.copy()
    df["_rank"] = df["Class"].map(lambda c: rank.get(c, len(rank)))
    df = df.sort_values("_rank", kind="mergesort").drop(columns="_rank")
    return df.reset_index(drop=True)


def _count_by_desc(df: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """分组计数并按 N 降序；并列时保持 keys 的字典序（R: keyby 先排序再 order(-N)）。"""
    counts = (df.groupby(keys, dropna=False, observed=True).size()
              .rename("N").reset_index())
    counts = counts.sort_values(keys, kind="mergesort")
    counts = counts.sort_values("N", ascending=False, kind="mergesort")
    return counts.reset_index(drop=True)


def scan_file(path: str | Path, use_cache: bool = True, *, drop_snp: bool | None = None) -> ScanResult:
    """单文件扫描聚合（`syri_scan_file`）。

    返回 `ScanResult`。**读失败不抛异常**，而是 `ok=False` + `message`：
    批量扫描 15 个样本时，一个坏文件不应该让整批中断（R 版同样是 `tryCatch` 包住）。

    聚合口径：SNP 默认不参与（只留 `n_snp` 计数），所以 `by_type` / `by_chr` /
    `len_summary` 全部是「不含 SNP」的，与建库、看板一致。
    """
    p = Path(path)
    drop = DROP_SNP if drop_snp is None else drop_snp

    # 先做显式的存在性检查：否则 p.stat() 会抛 Windows 的 WinError 2，
    # 用户看到的是一串系统错误而不是「文件不存在：xxx」。
    if not p.exists():
        return _empty(p, f"文件不存在：{p}")
    if p.is_dir():
        return _empty(p, f"期望 .out 文件，但给的是目录：{p}")

    key = cache_key(p, f"scan:{int(drop)}")
    if use_cache:
        hit = cache_get(key)
        if hit is not None:
            return replace(hit, from_cache=True)  # type: ignore[arg-type]

    try:
        st = p.stat()
        df = read_slim(p)
        df["Class"] = class_vector(df["Type"])

        n_raw = int(len(df))
        n_snp = int((df["Type"] == "SNP").sum()) if drop else 0
        if n_snp > 0:
            df = df[df["Type"] != "SNP"]
        n = int(len(df))

        by_type = _count_by_desc(df[["Class", "Type"]], ["Class", "Type"])
        by_class = _order_by_class(_count_by_desc(df[["Class"]], ["Class"]))

        chr_col = df["ChrA"].astype("object").where(df["ChrA"].notna(), UNPLACED)
        by_chr = (
            pd.DataFrame({"ChrA": chr_col, "Class": df["Class"], "Type": df["Type"]})
            .groupby(["ChrA", "Class", "Type"], dropna=False, observed=True)
            .size().rename("N").reset_index()
            .sort_values(["ChrA", "Class", "Type"], kind="mergesort")
            .reset_index(drop=True)
        )

        dup = df[df["DupType"].notna()][["DupType"]]
        by_dup = (_count_by_desc(dup, ["DupType"]) if len(dup)
                  else pd.DataFrame(columns=["DupType", "N"]))

        ld = df[(df["Type"] != "SNP") & (df["Len"].notna()) & (df["Len"] > 0)][
            ["Class", "Type", "Len"]]
        len_pct: dict[str, float] | None = None
        len_samples: dict[str, np.ndarray] = {}
        if len(ld):
            # 样本级分位数（p0/p10/…/p100）：看板的长箱线图要用 P10/P90 作须，
            # 而 `len_summary` 只按 类×型 汇总，缺的是「每个样本一条」的那份。
            q = ld["Len"].quantile([0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
            len_pct = {
                "n": int(len(ld)),
                "p0": float(q.loc[0.0]), "p10": float(q.loc[0.1]),
                "p25": float(q.loc[0.25]), "p50": float(q.loc[0.5]),
                "p75": float(q.loc[0.75]), "p90": float(q.loc[0.9]),
                "p100": float(q.loc[1.0]),
            }
            for t, sub in ld.groupby("Type", observed=True)["Len"]:
                arr = np.asarray(sub, dtype=float)
                if arr.size > LEN_SAMPLE_MAX:
                    # 等距抽样：SYRI 文件的行序与长度无关，抽样不改变分布形状，
                    # 但把核密度的内存/耗时压到常数级（千万行→几千点）。
                    step = max(1, arr.size // LEN_SAMPLE_MAX)
                    arr = arr[::step][:LEN_SAMPLE_MAX]
                len_samples[str(t)] = arr

        if len(ld):
            g = ld.groupby(["Class", "Type"], observed=True)["Len"]
            len_summary = pd.DataFrame({
                "N": g.size(),
                "Min": g.min(),
                "Q1": g.quantile(0.25),
                "Median": g.median(),
                "Q3": g.quantile(0.75),
                "Max": g.max(),
                "TotalBp": g.sum(),
            }).reset_index()
            len_summary = len_summary.sort_values(["Class", "Type"], kind="mergesort")
            len_summary = len_summary.sort_values("N", ascending=False, kind="mergesort")
            len_summary = len_summary.reset_index(drop=True)
        else:
            len_summary = pd.DataFrame(columns=["Class", "Type", "N", "Min", "Q1",
                                                "Median", "Q3", "Max", "TotalBp"])

        res = ScanResult(
            ok=True,
            path=str(p),
            sample=sample_name(p),
            file=p.name,
            n_records=n,
            n_raw=n_raw,
            n_snp=n_snp,
            size_mb=round(st.st_size / 1024 ** 2, 1),
            mtime=st.st_mtime,
            message="",
            by_type=by_type,
            by_class=by_class,
            by_chr=by_chr,
            by_dup=by_dup,
            len_summary=len_summary,
            from_cache=False,
            extra={"len_pct": len_pct, "len_samples": len_samples},
        )
    except (ParseError, OSError, ValueError) as exc:
        log.warning("扫描失败 %s：%s", p, exc)
        return _empty(p, str(exc))

    # 与 R 版一致：`use_cache=False` 表示「绕过缓存重读」，但结果**仍要回写**，
    # 否则「刷新一次」之后下一条请求又要重读 268 MB。
    cache_set(key, res)
    return res


def scan_files(
    paths: Iterable[str | Path],
    use_cache: bool = True,
    *,
    drop_snp: bool | None = None,
) -> list[ScanResult]:
    """批量扫描（顺序执行；并行留给 CLI 层，避免在库代码里埋线程）。"""
    return [scan_file(p, use_cache=use_cache, drop_snp=drop_snp) for p in paths]


# =============================================================================
# 长度过滤
# =============================================================================

def is_filtering(lo: float | None, hi: float | None) -> bool:
    """是否真的在按长度过滤（`syri_is_filtering`）：`lo <= 1` 且无上限视为不过滤。"""
    lo_ok = lo is not None and np.isfinite(lo) and lo > 1
    hi_ok = hi is not None and np.isfinite(hi)
    return bool(lo_ok or hi_ok)


def count_by_length(
    len_by_file: dict[str, dict[str, np.ndarray]],
    types: Sequence[str],
    lo: float = 1,
    hi: float = np.inf,
) -> pd.DataFrame | None:
    """按长度区间 `[lo, hi]` 统计每个样本每个类型的条数（`syri_count_by_length`）。

    返回列 `Sample, Type, N, Class`，只保留 `N > 0` 的行；无数据时返回 `None`。
    """
    if not len_by_file or not types:
        return None
    rows: list[dict[str, object]] = []
    for sample, per in len_by_file.items():
        if not per:
            continue
        for t in types:
            vals = per.get(t)
            if vals is None or len(vals) == 0:
                continue
            n = int(np.count_nonzero((vals >= lo) & (vals <= hi)))
            if n > 0:
                rows.append({"Sample": sample, "Type": t, "N": n})
    if not rows:
        return None
    out = pd.DataFrame(rows)
    out["Class"] = class_vector(out["Type"])
    return out[["Sample", "Type", "N", "Class"]]


def len_retained(
    len_by_file: dict[str, dict[str, np.ndarray]],
    lo: float = 1,
    hi: float = np.inf,
) -> dict[str, int]:
    """长度区间内保留了多少条（`syri_len_retained`），用于反馈「过滤后还剩多少」。"""
    kept = total = 0
    for per in len_by_file.values():
        if not per:
            continue
        for vals in per.values():
            if vals is None or len(vals) == 0:
                continue
            total += int(len(vals))
            kept += int(np.count_nonzero((vals >= lo) & (vals <= hi)))
    return {"kept": kept, "total": total}


# =============================================================================
# 跨文件汇总
# =============================================================================

def _ok_results(results: Sequence[ScanResult]) -> list[ScanResult]:
    return [r for r in results if r.ok]


def bind_types(results: Sequence[ScanResult]) -> pd.DataFrame | None:
    """全部文件的按类型长表：`Sample, File, Class, Type, N`。"""
    ok = _ok_results(results)
    if not ok:
        return None
    parts = []
    for r in ok:
        d = r.by_type.copy()
        d.insert(0, "Sample", r.sample)
        d.insert(1, "File", r.file)
        parts.append(d)
    return pd.concat(parts, ignore_index=True)[["Sample", "File", "Class", "Type", "N"]]


def bind_classes(results: Sequence[ScanResult]) -> pd.DataFrame | None:
    """全部文件的按大类长表：`Sample, File, Class, N`。"""
    ok = _ok_results(results)
    if not ok:
        return None
    parts = []
    for r in ok:
        d = r.by_class.copy()
        d.insert(0, "Sample", r.sample)
        d.insert(1, "File", r.file)
        parts.append(d)
    return pd.concat(parts, ignore_index=True)[["Sample", "File", "Class", "N"]]


def bind_chr(results: Sequence[ScanResult]) -> pd.DataFrame | None:
    """全部文件的按染色体长表：`Sample, ChrA, Class, Type, N`。"""
    ok = _ok_results(results)
    if not ok:
        return None
    parts = []
    for r in ok:
        d = r.by_chr.copy()
        d.insert(0, "Sample", r.sample)
        parts.append(d)
    return pd.concat(parts, ignore_index=True)[["Sample", "ChrA", "Class", "Type", "N"]]


def bind_len_summary(results: Sequence[ScanResult]) -> pd.DataFrame | None:
    """全部文件的长度汇总长表。"""
    ok = _ok_results(results)
    if not ok:
        return None
    parts = []
    for r in ok:
        d = r.len_summary.copy()
        d.insert(0, "Sample", r.sample)
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def type_matrix(long: pd.DataFrame | None) -> pd.DataFrame | None:
    """宽表：`Class + Type` 为行，每样本一列，再加 `Total` / `Pct`（`syri_type_matrix`）。"""
    if long is None or len(long) == 0:
        return None
    wide = (long.pivot_table(index=["Class", "Type"], columns="Sample", values="N",
                             aggfunc="sum", fill_value=0)
            .reset_index())
    wide.columns.name = None
    sample_cols = [c for c in wide.columns if c not in ("Class", "Type")]
    wide["Total"] = wide[sample_cols].sum(axis=1)
    total = int(wide["Total"].sum())
    wide["Pct"] = (100.0 * wide["Total"] / total).round(4) if total else 0.0
    wide = wide.sort_values("Total", ascending=False, kind="mergesort").reset_index(drop=True)
    return wide[["Class", "Type", *sample_cols, "Total", "Pct"]]


def grand_totals(results: Sequence[ScanResult]) -> dict[str, int]:
    """全样本总计（`syri_grand_totals`），用于指标卡。"""
    ok = _ok_results(results)
    bc = bind_classes(ok)
    def n_of(cls: str) -> int:
        if bc is None:
            return 0
        return int(bc.loc[bc["Class"] == cls, "N"].sum())

    return {
        "n_files": len(ok),
        "n_failed": len(results) - len(ok),
        "n_records": int(sum(r.n_records for r in ok)),
        "n_raw": int(sum(r.n_raw if r.n_raw is not None else r.n_records for r in ok)),
        "n_snp": int(sum(r.n_snp for r in ok)),
        "SR": n_of("SR"),
        "AL": n_of("AL"),
        "ShV": n_of("ShV"),
        "NOTAL": n_of("NOTAL"),
    }


# =============================================================================
# 建库用窄表（R/gb_util.R::gb_read_sv）
# =============================================================================

def read_sv_table(path: str | Path, sample: str | None = None) -> pd.DataFrame:
    """建库窄表：`sample/chr/start/end/type/class/len/id`（`gb_read_sv`）。

    `chr` 为空的行保留（Q4），`start/end` 用可空整数（Int64）以便落库为 NULL。
    整表在内存里拼好；建库这种几百万行的场景请用 `iter_sv_table()` 分块。
    """
    chunks = list(iter_sv_table(path, sample))
    if not chunks:
        return _empty_sv_frame(sample)
    return pd.concat(chunks, ignore_index=True)


def _empty_sv_frame(sample: str | None) -> pd.DataFrame:
    return pd.DataFrame({
        "sample": pd.Series(dtype="object"),
        "chr": pd.Series(dtype="object"),
        "start": pd.Series(dtype="Int64"),
        "end": pd.Series(dtype="Int64"),
        "type": pd.Series(dtype="object"),
        "class": pd.Series(dtype="object"),
        "len": pd.Series(dtype="float64"),
        "id": pd.Series(dtype="object"),
    })


def iter_sv_table(
    path: str | Path,
    sample: str | None = None,
    *,
    chunksize: int = 400_000,
) -> Iterator[pd.DataFrame]:
    """`read_sv_table` 的分块版：**每块**都是与整表同构的 DataFrame。

    建库时 15 个样本、3,200 万行，整表读进来光 `RefSeq/AltSeq` 就上 GB；
    分块后峰值只与 `chunksize` 有关，且每块算完长度立刻丢掉两条序列。
    """
    p = _check_readable(path)
    name = str(sample) if sample is not None else sample_name(p)
    for chunk in _iter_chunks(p, _POS_COLS, chunksize):
        coerce_numeric(chunk, ("StartA", "EndA"))
        length = variant_length(
            chunk["Type"], chunk["StartA"], chunk["EndA"], chunk["RefSeq"], chunk["AltSeq"]
        )
        yield pd.DataFrame({
            "sample": name,
            "chr": chunk["ChrA"].astype("object"),
            "start": pd.to_numeric(chunk["StartA"], errors="coerce").astype("Int64"),
            "end": pd.to_numeric(chunk["EndA"], errors="coerce").astype("Int64"),
            "type": chunk["Type"].astype("object"),
            "class": class_vector(chunk["Type"]),
            "len": length,
            "id": chunk["ID"].astype("object"),
        })


def iter_detail(
    path: str | Path,
    *,
    chunksize: int = 400_000,
    classes: Sequence[str] | None = None,
) -> Iterator[pd.DataFrame]:
    """明细的分块版；给了 `classes` 就只产出这些大类的行（建库用 SR/AL/NOTAL）。"""
    p = _check_readable(path)
    for chunk in _iter_chunks(p, _DETAIL_COLS, chunksize):
        coerce_numeric(chunk, ("StartA", "EndA", "StartB", "EndB"))
        if classes is not None:
            keep = np.isin(class_vector(chunk["Type"]), list(classes))
            if not keep.any():
                continue
            chunk = chunk.loc[keep]
        yield chunk.reset_index(drop=True)


def _iter_chunks(path: Path, cols: Sequence[int], chunksize: int) -> Iterator[pd.DataFrame]:
    names = [COLUMNS[i] for i in cols]
    try:
        reader = pd.read_csv(
            path, usecols=list(cols), names=names, chunksize=int(chunksize), **_READ_KW
        )
        yield from reader
    except pd.errors.EmptyDataError:
        return
    except (pd.errors.ParserError, UnicodeDecodeError, OSError) as exc:
        raise ParseError(f"解析失败：{path}（{exc}）") from exc


__all__ = [
    "COLUMNS", "NA_STRINGS", "variant_length", "coerce_numeric", "class_vector",
    "sample_name", "gb_sample_name", "find_out_files",
    "read_slim", "read_detail", "read_lengths", "read_positions",
    "read_detail_filtered", "read_sv_table", "iter_sv_table", "iter_detail",
    "scan_file", "scan_files", "is_filtering", "count_by_length", "len_retained",
    "bind_types", "bind_classes", "bind_chr", "bind_len_summary",
    "type_matrix", "grand_totals",
    "cache_key", "cache_get", "cache_set", "clear_cache", "cache_info",
]

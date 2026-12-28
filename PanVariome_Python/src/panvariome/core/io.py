"""表格落盘：CSV 导出的唯一入口。

R 版下载一律 `data.table::fwrite(..., bom = TRUE)`（UTF-8 BOM、LF 换行、缺失写空串）。
Excel 打开带 BOM 的 UTF-8 才不会把中文/基因名里的非 ASCII 字符变成乱码；LF 则保证
跨平台与黄金测试的字节一致（Windows 上 `to_csv` 默认 CRLF 会让 md5 对不上）。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def write_csv(df: pd.DataFrame, path: str | Path, *, bom: bool = True) -> Path:
    """把 DataFrame 写成 CSV（UTF-8，默认带 BOM，LF 换行，缺失为空串）。"""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(
        p,
        index=False,
        encoding="utf-8-sig" if bom else "utf-8",
        lineterminator="\n",
        na_rep="",
    )
    return p


__all__ = ["write_csv"]

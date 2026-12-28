"""项目上下文：数据目录、参考注释、样本清单的唯一发现点。

R 源：`R/global.R`（路径常量）+ `R/gb_util.R::gb_find_gff` + `R/syri_io.R::syri_find_files`。

为什么单独有个 `Project`
-----------------------
Python 版把「路径怎么来」集中到这里，命令层只拿现成结论：
`Project.load()` 不猜、不补、不创建数据目录（配置里写了什么就是什么），
发现不到就明确返回 `None` / 报错，避免「配置看起来有值、跑起来才发现是空目录」。
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from panvariome.config import Settings
from panvariome.sv.parser import find_out_files

#: R 版 `list.files(pattern = "\\.(gff3?|gtf)(\\.gz)?$", ignore.case = TRUE)`
GFF_PATTERN = re.compile(r"\.(?:gff|gff3|gtf)(?:\.gz)?$", re.IGNORECASE)


def find_gff(data_dir: str | Path) -> Path | None:
    """在数据目录里找唯一的参考注释。

    * 没有 → `None`（R 版返回 `character(0)`）；
    * 有多个 → 抛 `ValueError` 而不是随便挑一个：挑错了整库注释都是错的，
      而且这种错误在页面上看起来「只是有些基因查不到」，极难发现。
    """
    d = Path(data_dir)
    if not d.is_dir():
        return None
    hits = sorted(p for p in d.iterdir() if p.is_file() and GFF_PATTERN.search(p.name))
    if not hits:
        return None
    if len(hits) > 1:
        names = "、".join(p.name for p in hits)
        raise ValueError(f"目录里有多个 GFF/GTF：{names}。请显式指定参考注释。")
    return hits[0]


@dataclass(frozen=True, slots=True)
class Project:
    """一次分析要用到的三样东西：`.out` 目录、注释、目标库。"""

    data_dir: Path
    db_path: Path
    gff_path: Path | None = None
    drop_snp: bool = True

    @classmethod
    def load(cls, settings: Settings | None = None) -> "Project":
        st = settings or Settings.load()
        gff = st.gff_path
        if gff is None:
            gff = find_gff(st.data_dir)
        return cls(data_dir=st.data_dir, db_path=st.db_path, gff_path=gff, drop_snp=st.drop_snp)

    def out_files(self, recursive: bool = False) -> list[Path]:
        """`.out` 清单（按文件名排序，保证样本顺序稳定）。"""
        return find_out_files(self.data_dir, recursive=recursive)

    def describe(self) -> dict[str, str]:
        return {
            "data_dir": str(self.data_dir),
            "db_path": str(self.db_path),
            "gff_path": str(self.gff_path) if self.gff_path else "(未找到)",
            "n_out": str(len(self.out_files())) if self.data_dir.is_dir() else "0",
            "drop_snp": "1" if self.drop_snp else "0",
        }


__all__ = ["GFF_PATTERN", "find_gff", "Project"]

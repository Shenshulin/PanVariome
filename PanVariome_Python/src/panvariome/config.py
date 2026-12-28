"""运行配置：数据目录、数据库路径、外部工具路径、日志级别。

R 源：`R/global.R`（GB_DATA_DIR / GB_DB_PATH / GB_UPLOAD_INDEX_DIR / GB_DROP_SNP）。

与 R 版的差异只在于「怎么给」：
  * R 版用 `Sys.getenv()` 散落在 global.R 顶部，缺失时靠 `normalizePath(mustWork = FALSE)` 兜底；
  * Python 版集中到一个 frozen dataclass，读取顺序为 PANVAR_* > GB_*（兼容旧脚本）> 默认值，
    并且**不做目录存在性兜底**：路径不存在时在真正使用它的函数里报错，
    避免「配置看起来有值、用起来才发现是空目录」。

环境变量对照
------------
| 作用 | 新变量（优先） | 旧变量（兼容） | 默认值 |
|---|---|---|---|
| SYRI .out 目录 | PANVAR_DATA_DIR | GB_DATA_DIR | ../syri_out（相对工程根） |
| SQLite 库 | PANVAR_DB_PATH | GB_DB_PATH | db/gene_browser.db（相对工程根；缺失时若 db/ 下只有一个 gene_browser*.db 则采用它） |
| 参考注释 | PANVAR_GFF_PATH | — | None（由 core.project.find_gff 自动发现） |
| 上传建库目录 | PANVAR_INDEX_DIR | GB_UPLOAD_INDEX_DIR | logs/index |
| 日志目录 | PANVAR_LOG_DIR | — | logs |
| 是否丢弃 SNP | PANVAR_DROP_SNP | GB_DROP_SNP | 1（丢弃） |
"""

from __future__ import annotations

import os
from dataclasses import dataclass, replace
from pathlib import Path

from panvariome.core import apppaths

# src/panvariome/config.py -> parents[0]=panvariome, [1]=src, [2]=工程根
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: R 版把 SNP 排除在分析范围外（`GB_DROP_SNP`，见 `R/gb_util.R`）
_FALSEY = {"0", "false", "no", "off"}


def as_bool(value: str | bool | None, *, default: bool = True) -> bool:
    """按 R 版语义解析布尔开关：仅在明确写成假值时返回 False。

    R 版写法是 `!(tolower(trimws(Sys.getenv("GB_DROP_SNP", "true"))) %in% c("0","false","no","off"))`，
    即「除了这几个词，其他一律算真」，包括空串。
    """
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return value.strip().lower() not in _FALSEY


def _pick(env: dict[str, str], *names: str) -> str | None:
    """按顺序取第一个非空环境变量。"""
    for name in names:
        raw = env.get(name)
        if raw is not None and raw.strip() != "":
            return raw.strip()
    return None


#: 默认库名（R 版与早期 Python 版都叫这个）
DEFAULT_DB_NAME = "gene_browser.db"


def _default_data_dir() -> Path:
    """SYRI .out 目录默认值。

    开发形态沿用「工程根的上一级/syri_out」（历史行为，测试依赖）；
    打包后程序旁边没有数据，落到用户数据目录，由设置页指向真实位置。
    """
    if apppaths.is_frozen():
        return apppaths.data_home() / "data"
    return PROJECT_ROOT.parent / "syri_out"


def _default_log_dir() -> Path:
    return apppaths.logs_dir() if apppaths.is_frozen() else (PROJECT_ROOT / "logs")


def _default_index_dir() -> Path:
    return apppaths.cache_dir() / "index" if apppaths.is_frozen() else (PROJECT_ROOT / "logs" / "index")


def _default_db_path() -> Path:
    """默认库路径：先找 `db/gene_browser.db`，找不到再看 `db/gene_browser*.db`。

    加这层回退的原因：实际交付里库常被命名成 `gene_browser.full.db`（按 edition 区分），
    此时 `doctor` 会误报「数据库不存在」，用户以为装坏了。

    **只在候选唯一时回退**：`db/` 下若同时存在 `gene_browser.db` 与
    `gene_browser.full.db`，说明有多个口径的库，此时不猜，仍返回默认名，
    由调用方报错并让用户 `--db` 明确指定。
    """
    db_dir = apppaths.default_db_dir() if apppaths.is_frozen() else (PROJECT_ROOT / "db")
    default = db_dir / DEFAULT_DB_NAME
    if default.exists():
        return default
    try:
        candidates = sorted(p for p in db_dir.glob("gene_browser*.db") if p.is_file())
    except OSError:
        return default
    if len(candidates) == 1:
        return candidates[0]
    return default


@dataclass(frozen=True, slots=True)
class Settings:
    """一次运行所需的全部路径与开关。不可变，需要变体时用 `dataclasses.replace()`。"""

    data_dir: Path
    db_path: Path
    gff_path: Path | None
    index_dir: Path
    log_dir: Path
    log_level: str = "INFO"
    drop_snp: bool = True

    # ---- 构造 ----------------------------------------------------------------
    @classmethod
    def load(cls, env: dict[str, str] | None = None) -> "Settings":
        """从环境变量构造配置；`env` 可注入，便于测试。"""
        e = dict(os.environ if env is None else env)

        data_dir = Path(_pick(e, "PANVAR_DATA_DIR", "GB_DATA_DIR") or _default_data_dir())
        db_path = Path(_pick(e, "PANVAR_DB_PATH", "GB_DB_PATH") or _default_db_path())
        gff_raw = _pick(e, "PANVAR_GFF_PATH")
        index_dir = Path(_pick(e, "PANVAR_INDEX_DIR", "GB_UPLOAD_INDEX_DIR") or _default_index_dir())
        log_dir = Path(_pick(e, "PANVAR_LOG_DIR") or _default_log_dir())
        log_level = (_pick(e, "PANVAR_LOG_LEVEL") or "INFO").upper()
        drop_snp = as_bool(_pick(e, "PANVAR_DROP_SNP", "GB_DROP_SNP"), default=True)

        return cls(
            data_dir=data_dir.expanduser(),
            db_path=db_path.expanduser(),
            gff_path=Path(gff_raw).expanduser() if gff_raw else None,
            index_dir=index_dir.expanduser(),
            log_dir=log_dir.expanduser(),
            log_level=log_level,
            drop_snp=drop_snp,
        )

    # ---- 变体 ----------------------------------------------------------------
    def with_paths(self, **kwargs: object) -> "Settings":
        """返回替换若干字段后的副本（`replace` 的薄封装）。"""
        return replace(self, **kwargs)  # type: ignore[arg-type]

    # ---- 便捷 ----------------------------------------------------------------
    def ensure_dirs(self) -> None:
        """创建可写目录（数据目录/数据库只读，不创建）。"""
        for d in (self.index_dir, self.log_dir):
            d.mkdir(parents=True, exist_ok=True)

    def describe(self) -> dict[str, str]:
        """给 `db-info` / `doctor` 用的纯文本摘要。"""
        return {
            "data_dir": str(self.data_dir),
            "db_path": str(self.db_path),
            "gff_path": str(self.gff_path) if self.gff_path else "(auto)",
            "index_dir": str(self.index_dir),
            "drop_snp": "1" if self.drop_snp else "0",
        }


def load_settings(env: dict[str, str] | None = None) -> Settings:
    """模块级便捷函数，等价于 `Settings.load(env)`。"""
    return Settings.load(env)

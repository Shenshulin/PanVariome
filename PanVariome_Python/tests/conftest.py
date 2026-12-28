"""pytest 公共夹具。

原则（对应任务书约束）：
* **不用随机数据**：小样本用固定内容的 `.out` 文本，内容与真实 SYRI 输出同构；
* **黄金值来自 R 版**：`tests/golden/*.json` 由 `make_golden_scan.R` 生成，测试只比对；
* 真实大文件缺失时**跳过而不是伪造**，让 CI 与本地表现可区分。
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

TESTS_DIR = Path(__file__).resolve().parent
GOLDEN_DIR = TESTS_DIR / "golden"

#: 默认真实样本（15 个样本里最小的一个，268 MB）
DEFAULT_REAL_OUT = Path(r"D:\syri\syri_out\zs_HTR001syri.out")

#: 默认真实参考注释（120 MB，与既有库同一份）
DEFAULT_REAL_GFF = Path(r"D:\syri\syri_out\Bna_ZS11.gff3")

#: 默认既有库（分发版，268 MB）；全量库 3.8 GB 只在需要时用环境变量指定
DEFAULT_DB = Path(r"D:\syri\syri_suite\db\gene_browser.db")

#: 全量库（15 样本）；查询/矩阵的全量黄金比对用它
DEFAULT_FULL_DB = Path(r"D:\syri\syri_suite\db\gene_browser.full.db")

#: 小样本：7 行，覆盖 DEL / INS / SNP / INV / TRANS / NOTAL 与两种缺失写法
MINI_ROWS: tuple[tuple[str, ...], ...] = (
    ("chr1", "100", "110", "ACGTACGTAC", "ACG", "chr1", "100", "102", "a1", "p1", "DEL", "-"),
    ("chr1", "200", "200", "A", "AAAAAA", "chr1", "200", "205", "a2", "p2", "INS", "-"),
    ("chr1", "300", "300", "A", "T", "chr1", "300", "300", "a3", "p3", "SNP", "-"),
    ("chr1", "400", "450", "-", "-", "chr1", "400", "450", "a4", "p4", "INV", "-"),
    ("chr2", "500", "500", "A", "T", "chr2", "500", "500", "a5", "p5", "SNP", "-"),
    ("-", "-", "-", "-", "-", "chr1", "900", "1000", "a6", "p6", "NOTAL", "-"),
    ("chr1", "600", "620", "-", "-", "chr1", "600", "620", "a7", "p7", "TRANS", "-"),
)


def write_mini_out(path: Path, rows: tuple[tuple[str, ...], ...] = MINI_ROWS) -> Path:
    """把固定行写成 .out（tab 分隔、无表头、末尾换行）。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture(scope="session", autouse=True)
def _isolate_gui_config(tmp_path_factory):
    """整个测试会话把 GUI 配置目录指到临时目录。

    不隔离会出**真实事故**：任何构造 `AppState` 再 `set_paths(db_path=tmp)` 的测试
    都会把临时库路径写进用户的 `%APPDATA%\\PanVariome\\gui.json`，界面下次启动
    就拿这个（可能已删除的）库查 SV，表现是「基因查询 0 条命中」——
    功能其实好的，坏的是配置。`PANVAR_CONFIG_DIR` 由 `apppaths.config_dir()` 每次调用重新解析，
    所以这里设一次就够。
    """
    d = tmp_path_factory.mktemp("guiconfig")
    old = os.environ.get("PANVAR_CONFIG_DIR")
    os.environ["PANVAR_CONFIG_DIR"] = str(d)
    yield d
    if old is None:
        os.environ.pop("PANVAR_CONFIG_DIR", None)
    else:
        os.environ["PANVAR_CONFIG_DIR"] = old


@pytest.fixture
def mini_out(tmp_path: Path) -> Path:
    """单个小样本 .out。"""
    return write_mini_out(tmp_path / "zs_DEMOsyri.out")


@pytest.fixture
def mini_dir(tmp_path: Path) -> Path:
    """一个小目录：两个 .out + 一个空 .out + 一个无关文件。"""
    d = tmp_path / "out_dir"
    d.mkdir()
    write_mini_out(d / "zs_DEMOsyri.out")
    write_mini_out(d / "zs_OTHERsyri.out", MINI_ROWS[:3])
    (d / "zs_EMPTYsyri.out").write_text("", encoding="utf-8")
    (d / "note.txt").write_text("not a syri file\n", encoding="utf-8")
    return d


@pytest.fixture(scope="session")
def real_out() -> Path:
    """真实 .out；可用 PANVAR_GOLDEN_OUT 覆盖，缺失则跳过。"""
    p = Path(os.environ.get("PANVAR_GOLDEN_OUT", str(DEFAULT_REAL_OUT)))
    if not p.exists():
        pytest.skip(f"真实样本不存在，跳过：{p}")
    return p


@pytest.fixture(scope="session")
def real_db() -> Path:
    """真实库；可用 PANVAR_GOLDEN_DB 覆盖，缺失则跳过。"""
    p = Path(os.environ.get("PANVAR_GOLDEN_DB", str(DEFAULT_DB)))
    if not p.exists():
        pytest.skip(f"真实库不存在，跳过：{p}")
    return p


@pytest.fixture(scope="session")
def golden_scan() -> dict:
    """R 版生成的扫描黄金值。"""
    p = GOLDEN_DIR / "zs_HTR001.scan.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_scan.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def real_gff() -> Path:
    """真实参考注释；可用 PANVAR_GOLDEN_GFF 覆盖，缺失则跳过。"""
    p = Path(os.environ.get("PANVAR_GOLDEN_GFF", str(DEFAULT_REAL_GFF)))
    if not p.exists():
        pytest.skip(f"真实注释不存在，跳过：{p}")
    return p


@pytest.fixture(scope="session")
def golden_gff() -> dict:
    """R 版生成的 GFF 解析黄金值（含四表 + 启动子的 md5）。"""
    p = GOLDEN_DIR / "Bna_ZS11.gff.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_gff.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_index() -> dict:
    """R 版生成的建库黄金值（两样本，逐表 md5 + 11 个 meta 键）。"""
    p = GOLDEN_DIR / "index_2samples.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_index.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_annot() -> dict:
    """R 版生成的区域注释黄金值（区域等级、基因名、TSS 距离逐行 md5）。"""
    p = GOLDEN_DIR / "zs_HTR001.annot.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_annot.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_query_demo() -> dict:
    """R 版生成的查询/矩阵黄金值（分发版库，268 MB）。"""
    p = GOLDEN_DIR / "query_demo.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_query.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_query_full() -> dict:
    """R 版生成的查询/矩阵黄金值（全量库，15 样本）。"""
    p = GOLDEN_DIR / "query_full.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_query.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_struct_demo() -> dict:
    """R 版生成的基因结构投影黄金值（外显子、投影片段、缺失、统计、图层）。"""
    p = GOLDEN_DIR / "struct_demo.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_struct.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def full_db() -> Path:
    """全量库（15 样本）；可用 PANVAR_GOLDEN_FULL_DB 覆盖，缺失则跳过。"""
    p = Path(os.environ.get("PANVAR_GOLDEN_FULL_DB", str(DEFAULT_FULL_DB)))
    if not p.exists():
        pytest.skip(f"全量库不存在，跳过：{p}")
    return p


@pytest.fixture(scope="session")
def golden_pg() -> dict:
    """R 版生成的泛基因组黄金值（分类、派生、累积曲线、关联统计）。"""
    p = GOLDEN_DIR / "pg.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_pg.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def golden_og() -> dict:
    """R 版生成的泛基因组输入层黄金值（FASTA 校验 / RBH 聚类 / OrthoFinder 导入）。"""
    p = GOLDEN_DIR / "og.json"
    if not p.exists():
        pytest.skip(f"黄金值不存在，先运行 make_golden_og.R：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def og_fixtures() -> Path:
    """`make_golden_og.R` 写出的夹具目录（FASTA 样本 + 期望产物）。"""
    p = GOLDEN_DIR / "og_fixtures"
    if not p.exists():
        pytest.skip(f"夹具目录不存在，先运行 make_golden_og.R：{p}")
    return p

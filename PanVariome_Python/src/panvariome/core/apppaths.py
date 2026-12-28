"""应用资源与用户数据路径（打包/开发两种形态共用一套规则）。

为什么需要这一层
----------------
打包后有三类路径必须分开，混在一起就是「装完能跑、一保存就崩」：

1. **只读资源**：随程序发布的示例数据、图标、模板、HMM 模型。
   在 ONEFILE 里它们被解到 `sys._MEIPASS` 的临时目录，**程序退出就没了**，
   绝不能往里写。
2. **可写用户数据**：配置、日志、缓存、默认输出目录、用户导入的库。
   必须落在用户目录，不能写 `Program Files`（无权限）。
3. **外部工具**：BLAST+/HMMER 等可执行文件。可能随包放在 `tools/`，
   也可能是用户自己装的 —— 只读区域，只做发现，不做写入。

三种运行形态
------------
| 形态 | 判定 | 资源根 | 工具根 |
|---|---|---|---|
| 开发（源码） | 无 `sys.frozen` | 工程根 | 工程根/tools |
| ONEDIR | `sys.frozen` 且无 `_MEIPASS` | exe 所在目录 | exe 所在目录/tools |
| ONEFILE | `sys.frozen` 且有 `_MEIPASS` | `sys._MEIPASS`（临时） | **exe 所在目录**/tools |

注意最后一行的差异：ONEFILE 下资源在临时目录，但**工具不能在临时目录**——
用户配置的路径与同目录的 tools/ 都要在 exe 旁边找。

目录约定（Windows）
-------------------
* 配置：`%APPDATA%\\PanVariome`（漫游，跟着用户走）
* 数据 / 日志 / 缓存 / 默认输出：`%LOCALAPPDATA%\\PanVariome`
* 两者都支持用 `PANVAR_CONFIG_DIR` / `PANVAR_DATA_HOME` 覆盖（便于测试与绿色版）
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

APP_NAME = "PanVariome"

#: 环境变量覆盖（测试与绿色部署用）
ENV_CONFIG_DIR = "PANVAR_CONFIG_DIR"
ENV_DATA_HOME = "PANVAR_DATA_HOME"
ENV_RESOURCE_DIR = "PANVAR_RESOURCE_DIR"


# =============================================================================
# 运行形态
# =============================================================================
def is_frozen() -> bool:
    """是否由 PyInstaller 等打包器启动。"""
    return bool(getattr(sys, "frozen", False))


def is_onefile() -> bool:
    """ONEFILE 形态判定。

    **不能只看有没有 `_MEIPASS`**：PyInstaller 6 起 ONEDIR 也会设它
    （指向 `exe目录/_internal`）。真正的区别是位置：
    * ONEDIR → `_MEIPASS` 在程序目录**之下**（`_internal`），跟着安装走；
    * ONEFILE → `_MEIPASS` 在 `%TEMP%/` 下的 `_MEIxxxxx` 子目录，退出即删。

    第一版没区分，设置页把 ONEDIR 显示成了「单文件」，实测才暴露。
    """
    if not (is_frozen() and getattr(sys, "_MEIPASS", None)):
        return False
    try:
        meipass = Path(getattr(sys, "_MEIPASS")).resolve()
        app = app_dir().resolve()
    except OSError:
        return False
    # 在程序目录之下 → ONEDIR 的 _internal；否则是临时解包 → ONEFILE
    try:
        meipass.relative_to(app)
        return False
    except ValueError:
        return True


def app_dir() -> Path:
    """可执行文件所在目录（开发形态下是工程根）。

    这是**唯一**可以写「相对程序位置」文件的地方：tools/、用户放的数据等。
    """
    if is_frozen():
        return Path(sys.executable).resolve().parent
    # src/panvariome/core/apppaths.py -> parents[0]=core [1]=panvariome [2]=src [3]=工程根
    return Path(__file__).resolve().parents[3]


def resource_root() -> Path:
    """只读资源根目录。

    * ONEFILE：`sys._MEIPASS`（临时解包目录，退出即删）
    * ONEDIR / 开发：与 `app_dir()` 相同
    """
    env = os.environ.get(ENV_RESOURCE_DIR)
    if env:
        return Path(env).expanduser().resolve()
    # 打包后资源一律在 _MEIPASS：ONEDIR 指向 `_internal`，ONEFILE 指向临时目录。
    # 两者都**不是** app_dir，工具目录才在 app_dir（见 tools_dirs）。
    meipass = getattr(sys, "_MEIPASS", None)
    if is_frozen() and meipass:
        return Path(meipass)
    return app_dir()


def resource_path(*parts: str) -> Path:
    """拼一个资源路径（不保证存在；调用方自己判断）。"""
    return resource_root().joinpath(*parts)


# =============================================================================
# 用户数据目录
# =============================================================================
def _env_path(name: str) -> Path | None:
    raw = os.environ.get(name, "").strip()
    return Path(raw).expanduser() if raw else None


def _platform_base(roaming: bool) -> Path:
    """按平台返回「程序数据」基目录。"""
    if os.name == "nt":
        key = "APPDATA" if roaming else "LOCALAPPDATA"
        base = os.environ.get(key)
        if base:
            return Path(base)
        # 极少数精简系统没有这两个变量，退回用户目录
        return Path.home() / ("AppData/Roaming" if roaming else "AppData/Local")
    # 非 Windows：遵守 XDG
    if roaming:
        return Path(os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config"))
    return Path(os.environ.get("XDG_DATA_HOME") or (Path.home() / ".local" / "share"))


def config_dir() -> Path:
    """配置目录（可写，漫游）。"""
    env = _env_path(ENV_CONFIG_DIR)
    if env:
        return env
    return _platform_base(roaming=True) / APP_NAME


def data_home() -> Path:
    """用户数据根（可写，不漫游）：日志、缓存、默认输出。"""
    env = _env_path(ENV_DATA_HOME)
    if env:
        return env
    return _platform_base(roaming=False) / APP_NAME


def logs_dir() -> Path:
    return data_home() / "logs"


def cache_dir() -> Path:
    return data_home() / "cache"


def outputs_dir() -> Path:
    """默认分析输出目录（GUI 里可改）。"""
    return data_home() / "outputs"


def staging_dir() -> Path:
    """外部工具（如 OrthoFinder）的临时 staging 根目录。"""
    return data_home() / "staging"


def default_db_dir() -> Path:
    """用户放置 / 导入 SQLite 库的位置。"""
    return data_home() / "db"


# =============================================================================
# 外部工具目录
# =============================================================================
def tools_dirs() -> list[Path]:
    """随包工具的候选目录（按优先级）。

    只返回**存在**的目录，避免调用方逐个判空。
    """
    cands = [app_dir() / "tools", app_dir() / "resources" / "tools"]
    # ONEFILE 下资源根是临时目录，一般不放工具；但若用户放进去也认
    if is_onefile():
        cands.append(resource_root() / "tools")
    return [p for p in cands if p.is_dir()]


# =============================================================================
# 创建与自检
# =============================================================================
def ensure_user_dirs() -> list[Path]:
    """确保可写目录存在，返回创建/确认过的列表。

    只在需要写的那一刻调用（启动时调一次即可）；失败**不抛异常**，
    由调用方决定是降级还是提示 —— 启动阶段因为建目录失败直接崩掉体验太差。
    """
    created: list[Path] = []
    for d in (config_dir(), data_home(), logs_dir(), cache_dir(), staging_dir()):
        try:
            d.mkdir(parents=True, exist_ok=True)
            created.append(d)
        except OSError:
            continue
    return created


def describe() -> dict[str, str]:
    """当前路径解析结果（写日志、报错信息、诊断页都用它）。"""
    return {
        "frozen": "yes" if is_frozen() else "no",
        "onefile": "yes" if is_onefile() else "no",
        "app_dir": str(app_dir()),
        "resource_root": str(resource_root()),
        "config_dir": str(config_dir()),
        "data_home": str(data_home()),
        "logs_dir": str(logs_dir()),
        "tools_dirs": ";".join(str(p) for p in tools_dirs()),
    }


def check_writable(
    path: str | Path,
    *,
    probe_name: str = ".panvariome-write-test",
) -> tuple[bool, OSError | None]:
    """真实探测目录可写性，返回 (是否成功, 原始 OSError)。

    Windows 上 `os.access(..., W_OK)` 对只读目录不可靠，因此这里始终实际创建
    文件。`probe_name` 允许调用方传入唯一名称，避免并发预检互相冲突。
    """
    if not probe_name or Path(probe_name).name != probe_name:
        raise ValueError("probe_name 必须是单个文件名")
    p = Path(path)
    probe = p / probe_name
    try:
        p.mkdir(parents=True, exist_ok=True)
        if not p.is_dir():
            raise NotADirectoryError(f"路径不是目录：{p}")
        with probe.open("x", encoding="utf-8") as fh:
            fh.write("ok")
    except OSError as exc:
        try:
            probe.unlink()
        except OSError:
            pass
        return False, exc
    try:
        probe.unlink()
    except FileNotFoundError:
        pass
    except OSError as exc:
        return False, exc
    return True, None


def is_writable(path: str | Path) -> bool:
    """真实探测可写性（Windows 上 os.access 对只读目录不可靠）。"""
    return check_writable(path)[0]

"""进程内 stat-keyed 缓存工具。

用于 GUI/Flet 刷新路径上的只读元数据、解析结果缓存：以文件路径 + 大小 +
mtime_ns 作为失效依据，避免重复读取大 TSV/JSON/FASTA。调用方只应读取缓存
结果，不要原地修改；需要修改时请先复制。
"""

from __future__ import annotations

import threading
from pathlib import Path
from typing import Any, Callable, Hashable, Iterable

_LOCK = threading.RLock()
_CACHES: dict[str, dict[Hashable, tuple[Any, Any]]] = {}


def file_signature(path: str | Path | None) -> tuple[Any, ...]:
    """返回单个文件/目录的轻量 stat 签名（不存在也可表示）。"""
    if path is None:
        return ("", False, -1, -1)
    p = Path(path)
    try:
        st = p.stat()
    except OSError:
        return (str(p), False, -1, -1)
    return (str(p), True, int(st.st_size), int(st.st_mtime_ns))


def paths_signature(*paths: str | Path | None) -> tuple[tuple[Any, ...], ...]:
    """组合多个路径的签名。"""
    out: list[tuple[Any, ...]] = []
    for path in paths:
        out.append(file_signature(path))
    return tuple(out)


def cached(
    namespace: str,
    key: Hashable,
    signature: Any,
    builder: Callable[[], Any],
    *,
    max_entries: int = 256,
) -> Any:
    """按 ``(namespace, key)`` 缓存 ``builder`` 结果，签名变化时重建。"""
    with _LOCK:
        cache = _CACHES.setdefault(namespace, {})
        hit = cache.get(key)
        if hit is not None and hit[0] == signature:
            return hit[1]
    value = builder()
    with _LOCK:
        cache = _CACHES.setdefault(namespace, {})
        if key not in cache and max_entries > 0 and len(cache) >= max_entries:
            # 简单淘汰最旧条目（dict 保持插入顺序）
            oldest = next(iter(cache))
            cache.pop(oldest, None)
        cache[key] = (signature, value)
    return value


def clear_caches(namespace: str | None = None) -> None:
    """清空全部或指定命名空间缓存（测试/主动失效用）。"""
    with _LOCK:
        if namespace is None:
            _CACHES.clear()
        else:
            _CACHES.pop(namespace, None)


def clear_prefix(prefix: str) -> None:
    """按命名空间前缀清理缓存。"""
    with _LOCK:
        for name in list(_CACHES):
            if name.startswith(prefix):
                _CACHES.pop(name, None)


def stat_files(paths: Iterable[str | Path]) -> tuple[tuple[Any, ...], ...]:
    return tuple(file_signature(p) for p in paths)


__all__ = [
    "cached", "clear_caches", "clear_prefix", "file_signature",
    "paths_signature", "stat_files",
]

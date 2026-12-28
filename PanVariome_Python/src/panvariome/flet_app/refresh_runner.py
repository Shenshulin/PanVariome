"""Flet 视图后台刷新小工具。

Flet 的事件回调与 ``page.update`` 运行在单线程 asyncio 事件循环中；把磁盘
读取、解析与绘图放到工作线程，回到 UI 线程再修改控件，可以避免切页/切换
数据时界面冻结。每个视图使用递增 token 丢弃过期结果。
"""

from __future__ import annotations

import asyncio
from typing import Any, Callable


def _get_page(owner: Any) -> Any | None:
    try:
        return owner.page
    except Exception:  # noqa: BLE001
        return None


def _runner(page: Any) -> Callable[..., Any] | None:
    runner = getattr(page, "run_task", None)
    return runner if callable(runner) else None


def safe_update(owner: Any, *controls: Any) -> None:
    """安全地局部更新指定控件；无页面/测试环境时静默跳过。"""
    page = _get_page(owner)
    if page is None:
        return
    try:
        updater = page.update
        if controls:
            updater(*controls)
        else:
            updater()
    except Exception:  # noqa: BLE001
        pass


def schedule_refresh(
    owner: Any,
    loader: Callable[[], Any],
    apply: Callable[[Any], None],
    *,
    on_error: Callable[[Exception], None] | None = None,
    loading: Callable[[], None] | None = None,
    token_attr: str = "_refresh_token",
    busy_attr: str = "_refresh_busy",
    skip_if_busy: bool = False,
) -> bool:
    """在工作线程执行 ``loader()``，再回到 UI 线程执行 ``apply(data)``。

    * ``page is None`` 或测试用 fake page 没有 ``run_task`` 时同步执行，
      保持现有单元测试的同步语义；
    * 每次调用递增 token；加载完成时若 token 已过期则丢弃结果；
    * 返回 True 表示已调度后台任务，False 表示同步执行完成。
    """
    if skip_if_busy and getattr(owner, busy_attr, False):
        return False
    token = int(getattr(owner, token_attr, 0) or 0) + 1
    setattr(owner, token_attr, token)
    setattr(owner, busy_attr, True)

    page = _get_page(owner)
    runner = _runner(page)
    if runner is None:
        try:
            data = loader()
            if getattr(owner, token_attr, None) != token:
                return False
            setattr(owner, busy_attr, False)
            apply(data)
        except Exception:
            if getattr(owner, token_attr, None) == token:
                setattr(owner, busy_attr, False)
            raise
        return False

    if loading is not None:
        try:
            loading()
        except Exception:  # noqa: BLE001
            pass

    async def _task() -> None:
        try:
            data = await asyncio.to_thread(loader)
        except Exception as exc:  # noqa: BLE001
            if getattr(owner, token_attr, None) == token:
                setattr(owner, busy_attr, False)
                if on_error is not None:
                    try:
                        on_error(exc)
                    except Exception:  # noqa: BLE001
                        pass
            return
        if getattr(owner, token_attr, None) != token:
            return
        setattr(owner, busy_attr, False)
        try:
            apply(data)
        except Exception as exc:  # noqa: BLE001
            if on_error is not None:
                try:
                    on_error(exc)
                except Exception:  # noqa: BLE001
                    pass

    try:
        runner(_task)
    except Exception as exc:  # noqa: BLE001
        setattr(owner, busy_attr, False)
        raise exc
    return True


__all__ = ["safe_update", "schedule_refresh"]

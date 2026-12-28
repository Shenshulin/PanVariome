"""OrthoFinder Windows Runtime 适配层的明确异常类型。

全部继承 `PanVariomeError`，这样 GUI 的 `TaskRunner` 会把它们当作用户可读错误，
而不是打印 traceback。
"""
from __future__ import annotations

from panvariome.core.exceptions import PanVariomeError

__all__ = [
    "InputValidationError", "RuntimeNotFoundError", "RuntimeVersionError",
    "OutputPathError", "ExecutionError", "ExecutionTimeoutError",
    "ExecutionCancelledError", "ResultParseError", "ResultIntegrityError",
]


class InputValidationError(PanVariomeError):
    """输入 FASTA / 物种标识不合法。"""


class RuntimeNotFoundError(PanVariomeError):
    """冻结 Runtime 或其中某个必需文件不存在。"""


class RuntimeVersionError(PanVariomeError):
    """Runtime 版本 / 哈希与发布基线不一致。"""


class OutputPathError(PanVariomeError):
    """输出目录违反冻结 Runtime 约束（已存在、含空格等）。"""


class ExecutionError(PanVariomeError):
    """Runtime 执行失败（非零退出码或日志中的致命错误）。"""

    def __init__(self, message: str, *, log_path: str = "", returncode: int | None = None) -> None:
        self.log_path = log_path
        self.returncode = returncode
        super().__init__(message)


class ExecutionTimeoutError(ExecutionError):
    """Runtime 超时被终止。"""


class ExecutionCancelledError(ExecutionError):
    """用户取消导致 Runtime 被终止。"""


class ResultParseError(PanVariomeError):
    """OrthoFinder 输出文件缺失或无法解析。"""


class ResultIntegrityError(PanVariomeError):
    """结果完整性校验失败（基因重复/丢失、GeneCount 不一致等）。"""

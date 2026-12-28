"""领域异常类型，避免把底层异常直接抛给 CLI 用户。

对应 R 版各函数返回 list(ok = FALSE, message = ...) 的错误表达，
Python 版改用异常，CLI 层统一渲染成可读信息（不打印 traceback）。
"""

__all__ = [
    "PanVariomeError", "DatabaseError", "ParseError", "GeneNotFoundError",
    "ExternalToolError", "ToolNotFoundError", "ToolTimeoutError",
    "Cancelled",
]


class PanVariomeError(Exception):
    """所有领域异常的基类。"""


class Cancelled(RuntimeError):
    """任务被用户取消（协作式取消）。

    定义在 core 里，保证任务服务不依赖 Qt；GUI 的 `workers` 再导出同名类。
    """


class DatabaseError(PanVariomeError):
    """数据库缺失、只读打开失败、schema 不兼容。"""


class ParseError(PanVariomeError):
    """SYRI / GFF3 解析失败。"""


class GeneNotFoundError(PanVariomeError):
    """基因 ID 在注释表中不存在。"""


# =============================================================================
# 外部工具（Module B Phase 4 起）
# =============================================================================


class ExternalToolError(PanVariomeError):
    """外部可执行文件存在，但运行失败（非零返回码）。

    `cmd` / `returncode` / `stderr_tail` 三项一定要带上：BLAST / HMMER 的报错
    全在 stderr，只抛一句「比对失败」用户无从下手。
    """

    def __init__(self, message: str, *, cmd: list[str] | None = None,
                 returncode: int | None = None, stderr_tail: str = "") -> None:
        super().__init__(message)
        self.cmd = list(cmd or [])
        self.returncode = returncode
        self.stderr_tail = stderr_tail

    def detail(self) -> str:
        """多行明细（CLI 直接排版打印）。"""
        lines = [str(self.args[0]) if self.args else "外部工具运行失败"]
        if self.cmd:
            lines.append("  命令：" + _short_cmd(self.cmd))
        if self.returncode is not None:
            lines.append(f"  返回码：{self.returncode}")
        if self.stderr_tail:
            lines.append("  stderr：")
            lines.extend("    " + ln for ln in self.stderr_tail.rstrip().splitlines()[-12:])
        return "\n".join(lines)


class ToolNotFoundError(PanVariomeError):
    """找不到可执行文件。

    单独一类是因为处理方式不同：`ExternalToolError` 要用户看日志，
    这一类要用户去装工具或设环境变量，提示语完全不同。
    """

    def __init__(self, tool: str, *, searched: list[str] | None = None,
                 env_vars: tuple[str, ...] = ()) -> None:
        self.tool = tool
        self.searched = list(searched or [])
        self.env_vars = tuple(env_vars)
        msg = f"找不到可执行文件 {tool}"
        msg += "。请在 GUI「设置 → 外部工具」中指定可执行文件/目录，"
        msg += "或将工具目录加入 PATH"
        if env_vars:
            msg += f"；也可设置环境变量 {' / '.join(env_vars)}"
        super().__init__(msg)


class ToolTimeoutError(ExternalToolError):
    """外部工具超时被终止。"""


def _short_cmd(cmd: list[str], *, limit: int = 240) -> str:
    """把命令拼成一行并截断（日志里不需要看全路径参数）。"""
    text = " ".join(str(c) for c in cmd)
    return text if len(text) <= limit else text[: limit - 3] + "..."

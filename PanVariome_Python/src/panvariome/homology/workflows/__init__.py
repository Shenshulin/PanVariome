"""PanHomo 项目级 Gene Family 工作流。

只编排生命周期（检查 → 标准化 → 算法调用 → 注释 → 报告），
不复制算法实现。
"""

from .family_workflow import FamilyProjectOutput, run_family_project

__all__ = ["FamilyProjectOutput", "run_family_project"]

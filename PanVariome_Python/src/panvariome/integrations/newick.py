"""轻量 Newick 解析：只取叶集合与内部分支支持值，不重建进化算法。

IQ-TREE 的 ``*.treefile`` 形如 ``(A:0.1,B:0.2)95:0.3;``；内节点标签是
bootstrap / SH-aLRT 支持值。这里把这些原始拓扑事实抽出来给证据层，
**不据此自动判定 ortholog / paralog / homeolog**。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

from panvariome.core.exceptions import ParseError

_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


@dataclass(slots=True)
class _Node:
    label: str = ""
    length: float | None = None
    children: list["_Node"] = field(default_factory=list)


@dataclass(frozen=True)
class Clade:
    """一个内节点对应的叶集合及原始支持值。"""

    leaves: frozenset[str]
    support: float | None


@dataclass(frozen=True)
class TreeInfo:
    newick: str
    leaves: tuple[str, ...]
    clades: tuple[Clade, ...]


def _skip(text: str, i: int) -> int:
    n = len(text)
    while True:
        while i < n and text[i].isspace():
            i += 1
        if i < n and text[i] == "[":  # Newick 注释
            end = text.find("]", i + 1)
            if end < 0:
                raise ParseError("Newick 注释没有闭合的 ]")
            i = end + 1
            continue
        return i


def _branch_length(text: str, i: int) -> tuple[float | None, int]:
    if i >= len(text) or text[i] != ":":
        return None, i
    i += 1
    start = i
    while i < len(text) and text[i] not in ",();":
        i += 1
    raw = text[start:i].strip()
    try:
        return float(raw), i
    except ValueError:
        return None, i


def _parse_node(text: str, i: int) -> tuple[_Node, int]:
    i = _skip(text, i)
    if i >= len(text):
        raise ParseError("Newick 在节点中途结束")
    if text[i] == "(":
        i += 1
        children: list[_Node] = []
        while True:
            child, i = _parse_node(text, i)
            children.append(child)
            i = _skip(text, i)
            if i >= len(text):
                raise ParseError("Newick 内节点没有闭合的 )")
            if text[i] == ",":
                i += 1
                continue
            if text[i] == ")":
                i += 1
                break
            raise ParseError(f"Newick 内节点出现意外字符：{text[i]!r}")
        node = _Node(children=children)
        i = _skip(text, i)
        start = i
        while i < len(text) and text[i] not in ",():;":
            i += 1
        node.label = text[start:i].strip().strip("'")
        node.length, i = _branch_length(text, i)
        return node, i
    if text[i] in ",);":
        raise ParseError(f"Newick 缺少叶名（遇到 {text[i]!r}）")
    if text[i] == "'":
        i += 1
        start = i
        while i < len(text) and text[i] != "'":
            i += 1
        label = text[start:i]
        i += 1
    else:
        start = i
        while i < len(text) and not text[i].isspace() and text[i] not in ",():;":
            i += 1
        label = text[start:i]
    node = _Node(label=label)
    node.length, i = _branch_length(text, i)
    return node, i


def _walk(node: _Node):
    yield node
    for child in node.children:
        yield from _walk(child)


def _leaf_names(node: _Node) -> frozenset[str]:
    if not node.children:
        return frozenset({node.label}) if node.label else frozenset()
    out: set[str] = set()
    for child in node.children:
        out.update(_leaf_names(child))
    return frozenset(out)


def _support(label: str) -> float | None:
    m = _NUM.search(label or "")
    return float(m.group()) if m else None


def parse_newick(text: str) -> TreeInfo:
    """解析第一棵树；少于两个叶、重复叶名或语法错误都抛 `ParseError`。"""
    raw = (text or "").strip()
    if not raw:
        raise ParseError("Newick 为空")
    node, i = _parse_node(raw, 0)
    i = _skip(raw, i)
    if i < len(raw) and raw[i] == ";":
        i += 1
    i = _skip(raw, i)
    if i < len(raw):
        raise ParseError(f"Newick 树之后有多余内容：{raw[i:i + 40]!r}")
    leaves = sorted(_leaf_names(node))
    if len(leaves) < 2:
        raise ParseError("Newick 树少于两个叶节点")
    if len(leaves) != sum(1 for n in _walk(node) if not n.children):
        raise ParseError("Newick 树存在重复叶名；无法映射到候选对")
    clades: list[Clade] = []
    for n in _walk(node):
        names = _leaf_names(n)
        if len(names) >= 2:
            clades.append(Clade(leaves=frozenset(names), support=_support(n.label)))
    return TreeInfo(newick=raw, leaves=tuple(leaves), clades=tuple(clades))


def pair_topology(tree: TreeInfo, ref: str, candidate: str) -> dict[str, Any] | None:
    """一对叶子的最细化拓扑事实；任一方不在树里返回 `None`。"""
    if ref not in tree.leaves or candidate not in tree.leaves:
        return None
    want = frozenset({ref, candidate})
    containing = [c for c in tree.clades if want <= c.leaves]
    if not containing:
        # 只有两个叶的树没有内节点标签，仍然是一对一姐妹关系。
        return {
            "topology": "sister_pair", "clade_size": 2,
            "support": None, "clade_leaves": sorted(want),
        }
    smallest = min(containing, key=lambda c: len(c.leaves))
    return {
        "topology": "sister_pair" if len(smallest.leaves) == 2 else "same_clade",
        "clade_size": len(smallest.leaves),
        "support": smallest.support,
        "clade_leaves": sorted(smallest.leaves),
    }


__all__ = ["Clade", "TreeInfo", "parse_newick", "pair_topology"]

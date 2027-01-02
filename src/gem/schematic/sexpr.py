"""S-expressions of KiCad files. A list is a `Node` (a Python list whose first entry is its name), unquoted atoms are `Sym`,
quoted ones plain `str`. Top-level items remember their source text, so that a file is written back unchanged except for the
items that were edited (`touch`)."""
from __future__ import annotations

import re
from typing import Iterator

_TOKEN = re.compile(r'\s*(?:(\()|(\))|"((?:[^"\\]|\\.)*)"|([^\s()"]+))', re.S)
_ESC = {"n": "\n", "r": "\r", "t": "\t", '"': '"', "\\": "\\"}


class SexprError(ValueError):
    pass


class Sym(str):
    """Unquoted atom (keyword, number, uuid of old files)."""
    __slots__ = ()


class Node(list):
    """(name child child ...)"""
    src: str | None = None

    @property
    def name(self) -> str:
        return self[0] if self and isinstance(self[0], str) else ""

    def nodes(self, name: str) -> Iterator["Node"]:
        return (c for c in self if isinstance(c, Node) and c.name == name)

    def find(self, name: str) -> "Node | None":
        return next(self.nodes(name), None)

    def value(self, name: str, default=None):
        """First argument of the child `name`."""
        n = self.find(name)
        return n[1] if n is not None and len(n) > 1 else default

    def put(self, name: str, *args) -> "Node":
        """Replace the arguments of the child `name` (append it if missing)."""
        n = self.find(name)
        if n is None:
            n = Node([Sym(name)])
            self.append(n)
        n[1:] = args
        return n

    def copy(self) -> "Node":
        out = Node(c.copy() if isinstance(c, Node) else c for c in self)
        out.src = self.src
        return out


def _unescape(s: str) -> str:
    return re.sub(r"\\(.)", lambda m: _ESC.get(m.group(1), m.group(1)), s, flags=re.S) if "\\" in s else s


def quote(s: str) -> str:
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'


def num(v: float) -> Sym:
    """Number as KiCad writes it: at most 6 decimals, no trailing zeros."""
    t = f"{v:.6f}".rstrip("0").rstrip(".")
    return Sym("0" if t in ("-0", "") else t)


def parse(text: str) -> Node:
    """One expression; the lists directly below the root keep their source text."""
    stack: list[Node] = []
    start, pos, root = 0, 0, None
    while True:
        m = _TOKEN.match(text, pos)
        if not m:
            if text[pos:].strip():
                raise SexprError(f"unexpected text at character {pos}")
            break
        if root is not None:
            raise SexprError("text after the last parenthesis")
        pos = m.end()
        if m.group(1):
            if len(stack) == 1:
                start = m.start(1)
            stack.append(Node())
        elif m.group(2):
            if not stack:
                raise SexprError("unbalanced parentheses")
            n = stack.pop()
            if not stack:
                root = n
            else:
                stack[-1].append(n)
                if len(stack) == 1:
                    n.src = text[start:pos]
        else:
            if not stack:
                raise SexprError("not an S-expression file")
            stack[-1].append(_unescape(m.group(3)) if m.group(3) is not None else Sym(m.group(4)))
    if root is None:
        raise SexprError("the file ends inside an expression" if stack else "empty file")
    return root


def dumps(n: Node, depth: int = 0) -> str:
    """KiCad's layout: short lists on one line, others with one child list per line (tabs)."""
    if n.src is not None:
        return n.src
    atom = lambda a: a if isinstance(a, Sym) else quote(a)                                            # noqa: E731
    if not any(isinstance(c, Node) for c in n):
        return "(" + " ".join(atom(c) for c in n) + ")"
    if n.name == "pts":
        return "(pts " + " ".join(dumps(c) for c in n[1:]) + ")"
    out, pad = "(", "\n" + "\t" * (depth + 1)
    for k, c in enumerate(n):
        out += (pad + dumps(c, depth + 1)) if isinstance(c, Node) else ((" " if k else "") + atom(c))
    return out + "\n" + "\t" * depth + ")"


def dump_file(root: Node) -> str:
    out = "(" + " ".join(a if isinstance(a, Sym) else quote(a) for a in root if not isinstance(a, Node))
    for c in root:
        if isinstance(c, Node):
            out += "\n\t" + dumps(c, 1)
    return out + "\n)\n"

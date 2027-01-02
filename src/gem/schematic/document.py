"""Editable KiCad schematic (spec §21.1): symbols, wires, junctions, labels and texts of one sheet, with undo.

Points are sheet coordinates in mm (x right, y down), rounded to 1e-4 as in KiCad. Everything the editor does not know stays
in the file as it was. Hierarchical sheets and buses are not supported: such files are refused.
"""
from __future__ import annotations

import bisect
import heapq
import json
import math
import re
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from ..elements import REGISTRY, ParamError
from ..kicad import DEVICE_ALIASES
from ..kicad_lib import FMT_VERSION, LIBRARY, symbol_sexpr
from ..kicad_sch import LIB, Sch
from ..units import _ASSIGN_RE
from .sexpr import Node, SexprError, Sym, dump_file, num, parse

GRID = 1.27                                    # mm, KiCad's 50 mil grid
Pt = tuple[float, float]
LABELS = ("label", "global_label", "hierarchical_label")
GND = "GND"
GND_SYMBOL = '''(symbol "power:GND" (power) (pin_numbers hide) (pin_names (offset 0) hide) (exclude_from_sim no) (in_bom yes) (on_board yes)
  (property "Reference" "#PWR" (at 0 -6.35 0) (effects (font (size 1.27 1.27)) hide))
  (property "Value" "GND" (at 0 -3.81 0) (effects (font (size 1.27 1.27))))
  (property "Footprint" "" (at 0 0 0) (effects (font (size 1.27 1.27)) hide))
  (property "Datasheet" "" (at 0 0 0) (effects (font (size 1.27 1.27)) hide))
  (property "Description" "Power symbol creates a global label with name \\"GND\\" , ground" (at 0 0 0) (effects (font (size 1.27 1.27)) hide))
  (property "ki_keywords" "global power" (at 0 0 0) (effects (font (size 1.27 1.27)) hide))
  (symbol "GND_0_1" (polyline (pts (xy 0 0) (xy 0 -1.27) (xy 1.27 -1.27) (xy 0 -2.54) (xy -1.27 -1.27) (xy 0 -1.27))
    (stroke (width 0) (type default)) (fill (type none))))
  (symbol "GND_1_1" (pin power_in line (at 0 0 270) (length 0) (name "GND" (effects (font (size 1.27 1.27))))
    (number "1" (effects (font (size 1.27 1.27)))))))'''


class EditError(ValueError):
    """Edit or file that is not possible; the message is for the user."""


def rnd(p) -> Pt:
    return round(float(p[0]), 4) + 0.0, round(float(p[1]), 4) + 0.0


def snap(p, grid: float = GRID) -> Pt:
    return rnd((round(p[0] / grid) * grid, round(p[1] / grid) * grid))


def on_segment(p: Pt, a: Pt, b: Pt, ends: bool = True) -> bool:
    """p on the segment a-b (ends included or not)."""
    if p in (a, b):
        return ends
    cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
    if abs(cross) > 1e-3 * max(math.dist(a, b), 1e-9):
        return False
    return min(a[0], b[0]) - 1e-4 <= p[0] <= max(a[0], b[0]) + 1e-4 and min(a[1], b[1]) - 1e-4 <= p[1] <= max(a[1], b[1]) + 1e-4


@dataclass(frozen=True)
class Transform:
    """Symbol placement: library point (y up) -> sheet; rotation first, then the mirror (sheet axes)."""
    x: float
    y: float
    rot: int = 0
    mirror: str = ""

    def vec(self, p) -> Pt:
        return Sch._xform(p, self.rot, self.mirror or None)

    def __call__(self, p) -> Pt:
        v = self.vec(p)
        return rnd((self.x + v[0], self.y + v[1]))

    @property
    def swaps(self) -> bool:
        """Library x axis is vertical on the sheet."""
        return self.rot % 180 == 90


class _Maker(Sch):
    """`Sch` as a factory of symbol items with fresh uuids."""

    def _uuid(self, key: str) -> str:
        return self.root if key == "root" else str(uuid.uuid4())

    def __init__(self, project: str, root: str):
        self.root = root
        super().__init__(project, "")


class Symbol:
    """View of one (symbol ...) item."""

    def __init__(self, doc: "Document", node: Node):
        self.doc, self.node = doc, node

    # ---- identity
    @property
    def uuid(self) -> str:
        return self.node.value("uuid", "")

    @property
    def lib_id(self) -> str:
        return self.node.value("lib_id", "")

    @property
    def definition(self) -> Node | None:
        return self.doc.lib.get(self.node.value("lib_name") or self.lib_id)

    @property
    def is_power(self) -> bool:
        d = self.definition
        return d is not None and d.find("power") is not None

    @property
    def type(self) -> str | None:
        """GEM element type, as the importer decides it."""
        t = self.prop("GemType")
        if t:
            return t.strip()
        lib, _, part = self.lib_id.rpartition(":")
        return part if part in REGISTRY else DEVICE_ALIASES.get(part) if lib == "Device" else None

    @property
    def cls(self):
        return REGISTRY.get(self.type or "")

    # ---- fields
    def prop_node(self, name: str) -> Node | None:
        return next((p for p in self.node.nodes("property") if len(p) > 2 and p[1] == name), None)

    def prop(self, name: str, default: str = "") -> str:
        p = self.prop_node(name)
        return p[2] if p is not None else default

    @property
    def ref(self) -> str:
        return self.prop("Reference")

    @property
    def value(self) -> str:
        return self.prop("Value")

    def fields(self) -> dict[str, str]:
        return {p[1]: p[2] for p in self.node.nodes("property") if len(p) > 2}

    # ---- placement
    @property
    def t(self) -> Transform:
        at = self.node.find("at")
        m = self.node.value("mirror", "")
        return Transform(float(at[1]), float(at[2]), int(float(at[3])) % 360 if len(at) > 3 else 0, str(m))

    def units(self) -> list[Node]:
        """Graphic bodies that apply: unit 0 (common) and the unit of this symbol, body style 1."""
        d, unit, out = self.definition, int(self.node.value("unit", "1")), []
        for s in (d.nodes("symbol") if d is not None else ()):
            m = re.search(r"_(\d+)_(\d+)$", s[1])
            if m and int(m.group(1)) in (0, unit) and int(m.group(2)) in (0, 1):
                out.append(s)
        return out

    def pins(self) -> dict[str, Pt]:
        """Pin number -> connection point on the sheet."""
        return self.doc.memo("pins", self.node, self._pins)

    def _pins(self) -> dict[str, Pt]:
        t, out = self.t, {}
        for u in self.units():
            for p in u.nodes("pin"):
                at = p.find("at")
                out[p.value("number", "")] = t((float(at[1]), float(at[2])))
        return out

    # ---- parameters
    def raw(self) -> tuple[dict[str, str], dict[str, str]]:
        """(texts given in the Value field, texts given in fields of their own); R, L, C have their value under '_value'."""
        c, val, extra = self.cls, {}, {}
        if c is None:
            return val, extra
        if c.name in ("R", "L", "C"):
            val["_value"] = self.value
        else:
            val = {k: v for k, v, _ in value_tokens(self.value)}
        for k, v in self.fields().items():
            p = c.param(k)
            if p is not None and v.strip():
                extra[p.name] = v.strip()
        return val, extra

    def params(self) -> dict[str, str]:
        """Parameter name -> text as written; only those that are given."""
        val, extra = self.raw()
        return {**{(self.cls.param(k).name if self.cls.param(k) else k): v for k, v in val.items()}, **extra}

    def error(self) -> str:
        """Why the parameters are not valid ('' = fine)."""
        return self.doc.memo("error", self.node, self._error)

    def _error(self) -> str:
        if self.cls is None or self.is_power:
            return "" if self.is_power else f"{self.lib_id}: not a GEM element"
        try:
            raw = self.params()
            if self.cls.name in ("R", "L", "C") and not raw.get("Pkg"):
                from ..elements.lumped import package_from_footprint
                pkg = package_from_footprint(self.prop("Footprint"))
                if pkg:
                    raw["Pkg"] = pkg
            self.cls.resolve_params(raw)
        except (ParamError, ValueError) as e:
            return str(e)
        return ""


def value_tokens(text: str) -> list[tuple[str, str, tuple[int, int]]]:
    """'W=3mm, L=20mm' -> [(key, value text, (start, end) of the value in the text)]."""
    ms, out = list(_ASSIGN_RE.finditer(text)), []
    for i, m in enumerate(ms):
        end = ms[i + 1].start() if i + 1 < len(ms) else len(text)
        raw = text[m.end():end]
        v = raw.strip().rstrip(",;").strip()
        a = m.end() + (len(raw) - len(raw.lstrip()))
        out.append((m.group(1), v, (a, a + len(v))))
    return out


def set_token(text: str, key: str, value: str | None) -> str:
    """Value string with one parameter changed, added or (None) removed; the rest keeps its spelling."""
    for k, _, (a, b) in value_tokens(text):
        if k.lower() == key.lower():
            if value is not None:
                return text[:a] + value + text[b:]
            head = text[:a].rstrip()
            head = head[: head.rstrip("= ").rfind(k)] if k in head else head
            return (head + text[b:].lstrip(" ,;")).strip().rstrip(",;").strip()
    return text if value is None else f"{text.strip().rstrip(',;')}, {key}={value}" if text.strip() else f"{key}={value}"


class Document:
    def __init__(self, root: Node, path: Path | None = None):
        self.root, self.path = root, path
        self._undo: list[tuple[str, list]] = []
        self._redo: list[tuple[str, list]] = []
        self._open: tuple[str, list] | None = None
        self.saved: list | None = list(root)
        self._memo: dict = {}
        self._index()

    def memo(self, what: str, node: Node, make):
        """make(), kept for as long as `node` is the same item (an edit replaces the item, see _edit)."""
        key = what, id(node)
        if key not in self._memo:
            if len(self._memo) > 20000:
                self._memo.clear()
            self._memo[key] = (node, make())                 # holds the node: its id stays unique
        return self._memo[key][1]

    # ---- files
    @classmethod
    def load(cls, path: str | Path) -> "Document":
        path = Path(path)
        try:
            root = parse(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, SexprError) as e:
            raise EditError(f"{path.name}: cannot read the schematic ({e})") from None
        if root.name != "kicad_sch":
            raise EditError(f"{path.name}: not a KiCad schematic")
        for what, text in (("sheet", "hierarchical sheets"), ("bus", "buses"), ("bus_entry", "buses")):
            if root.find(what) is not None:
                raise EditError(f"{path.name}: the GEM editor does not support {text}; please edit this schematic in KiCad")
        return cls(root, path)

    @classmethod
    def new(cls, name: str = "design", template: bool = True) -> "Document":
        """Empty A4 sheet; with `template` a substrate and a sweep symbol."""
        rid = str(uuid.uuid4())
        root = parse(f'(kicad_sch (version {FMT_VERSION}) (generator "gem") (generator_version "1.0") (uuid "{rid}") (paper "A4")\n'
                     f'(lib_symbols)\n(sheet_instances (path "/" (page "1"))))')
        d = cls(root)
        d.project = name
        if template:
            d.add_symbol("MSUB", (48.26, 38.1))
            d.add_symbol("SP", (106.68, 38.1))
            d._undo.clear()
        d.saved = None
        return d

    def text(self) -> str:
        return dump_file(self.root)

    def save(self, path: str | Path | None = None) -> Path:
        """Write the schematic; a new one also gets its project file and the entry for the GEM symbol library."""
        path = Path(path or self.path or "")
        if not path.name:
            raise EditError("no file name")
        if path.suffix != ".kicad_sch":
            path = path.with_name(path.name + ".kicad_sch")
        if path != self.path:
            self._rename_project(path.stem)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(self.text(), encoding="utf-8")
        tmp.replace(path)
        pro, table = path.with_suffix(".kicad_pro"), path.parent / "sym-lib-table"
        if not pro.exists() and not list(path.parent.glob("*.kicad_pro")):
            pro.write_text(json.dumps({"meta": {"filename": pro.name, "version": 1}}, indent=2) + "\n")
            if not table.exists():
                from .sexpr import quote
                table.write_text(f'(sym_lib_table\n  (version 7)\n  (lib (name "{LIB}")(type "KiCad")(uri {quote(str(LIBRARY))})'
                                 '(options "")(descr "GEM RF elements"))\n)\n')
        self.path, self.saved = path, list(self.root)
        return path

    @property
    def dirty(self) -> bool:
        return self.saved is None or len(self.saved) != len(self.root) or any(a is not b for a, b in zip(self.saved, self.root))

    # ---- content
    def _index(self):
        ls = self.root.find("lib_symbols")
        self.lib = {s[1]: s for s in ls.nodes("symbol")} if ls is not None else {}
        self.symbols = [Symbol(self, n) for n in self.root.nodes("symbol")]
        self.root_uuid = self.root.value("uuid", "")
        self.project = next((p[1] for s in self.symbols for p in (s.node.find("instances") or Node()).nodes("project")),
                            getattr(self, "project", self.path.stem if self.path else "design"))

    def by_uuid(self, uid: str) -> Node | None:
        return next((n for n in self.root if isinstance(n, Node) and n.value("uuid") == uid), None)

    def symbol(self, key: str) -> Symbol | None:
        """Symbol by uuid or reference."""
        return next((s for s in self.symbols if key in (s.uuid, s.ref)), None)

    def wires(self) -> list[tuple[Node, Pt, Pt]]:
        out = []
        for n in self.root.nodes("wire"):
            p = [rnd(x[1:3]) for x in n.find("pts").nodes("xy")]
            out.append((n, p[0], p[1]))
        return out

    def labels(self) -> list[tuple[Node, Pt]]:
        return [(n, rnd(n.find("at")[1:3])) for k in LABELS for n in self.root.nodes(k)]

    def junctions(self) -> list[tuple[Node, Pt]]:
        return [(n, rnd(n.find("at")[1:3])) for n in self.root.nodes("junction")]

    def no_connects(self) -> list[tuple[Node, Pt]]:
        return [(n, rnd(n.find("at")[1:3])) for n in self.root.nodes("no_connect")]

    # ---- undo: items are never changed in place, an edit replaces them; a step is the old list of items
    def begin(self, what: str):
        """Start one undo step (nested calls join the outer one)."""
        if self._open is None:
            self._open = (what, list(self.root))
            return True
        return False

    def commit(self, mine: bool = True):
        if mine and self._open is not None:
            what, old = self._open
            self._open = None
            if len(old) != len(self.root) or any(a is not b for a, b in zip(old, self.root)):
                self._undo.append((what, old))
                self._redo.clear()
            self._index()

    def rollback(self):
        """Drop the changes since begin()."""
        if self._open is not None:
            self.root[:] = self._open[1]
            self._open = None
            self._index()

    def restart(self):
        """Back to the state at begin(), the step stays open (live dragging)."""
        if self._open is not None:
            self.root[:] = self._open[1]
            self._index()

    def _swap(self, frm, to) -> str:
        if not frm:
            return ""
        what, items = frm.pop()
        to.append((what, list(self.root)))
        self.root[:] = items
        self._index()
        return what

    def undo(self) -> str:
        return self._swap(self._undo, self._redo)

    def redo(self) -> str:
        return self._swap(self._redo, self._undo)

    def _edit(self, node: Node) -> Node:
        """Changeable copy of a top-level item, put in its place."""
        new = node.copy()
        new.src = None
        k = next(i for i, n in enumerate(self.root) if n is node)
        self.root[k] = new
        for s in self.symbols:
            if s.node is node:
                s.node = new
        return new

    def _add(self, text: str) -> Node:
        n = parse(text)
        for c in n:
            if isinstance(c, Node):
                c.src = None
        n.src = None
        tail = next((i for i, c in enumerate(self.root) if isinstance(c, Node) and c.name in ("sheet_instances", "symbol_instances")),
                    len(self.root))
        self.root.insert(tail, n)
        return n

    def _drop(self, node: Node):
        k = next((i for i, n in enumerate(self.root) if n is node), None)
        if k is not None:
            del self.root[k]

    # ---- symbols
    def next_ref(self, prefix: str, taken: Iterable[str] = ()) -> str:
        used = {s.ref for s in self.symbols} | set(taken)
        k = 1
        while f"{prefix}{k:02d}" in used if prefix.startswith("#") else f"{prefix}{k}" in used:
            k += 1
        return f"{prefix}{k:02d}" if prefix.startswith("#") else f"{prefix}{k}"

    def _embed(self, name: str, text: str):
        if name in self.lib:
            return
        ls = self.root.find("lib_symbols")
        if ls is None:
            self.root.insert(1 + max(i for i, c in enumerate(self.root) if not isinstance(c, Node)), Node([Sym("lib_symbols")]))
            ls = self.root.find("lib_symbols")
        d = parse(text)
        for c in d:
            if isinstance(c, Node):
                c.src = None
        new = self._edit(ls)
        new.append(d)
        self.lib[name] = d

    def add_symbol(self, kind: str, at: Pt, rot: int = 0, mirror: str = "", value: str | None = None,
                   ref: str | None = None, fields: dict[str, str] | None = None) -> Symbol:
        """Place a GEM element (or 'GND') with its origin at `at`."""
        mine, at = self.begin(f"add {kind}"), rnd(at)
        if kind == GND:
            self._embed("power:GND", GND_SYMBOL)
            ref = ref or self.next_ref("#PWR")
            text = (f'(symbol (lib_id "power:GND") (at {num(at[0])} {num(at[1])} {rot}) (unit 1) (exclude_from_sim no) (in_bom yes) '
                    f'(on_board yes) (dnp no) (uuid "{uuid.uuid4()}")'
                    f'(property "Reference" "{ref}" (at {num(at[0])} {num(at[1] + 6.35)} 0) (effects (font (size 1.27 1.27)) hide))'
                    f'(property "Value" "GND" (at {num(at[0])} {num(at[1] + 3.81)} 0) (effects (font (size 1.27 1.27))))'
                    f'(pin "1" (uuid "{uuid.uuid4()}"))'
                    f'(instances (project "{self.project}" (path "/{self.root_uuid}" (reference "{ref}") (unit 1)))))')
        else:
            cls = REGISTRY[kind]
            self._embed(f"{LIB}:{kind}", symbol_sexpr(kind, LIB + ":"))
            if value is None:
                value = cls.example_value
                if kind == "PORT":
                    nums = {s.params().get("Num", "") for s in self.symbols if s.type == "PORT"}
                    k = next(i for i in range(1, 999) if str(i) not in nums)
                    value = f"Num={k}, Z=50Ohm"
            mk = _Maker(self.project, self.root_uuid)
            mk.place(kind, ref or self.next_ref(cls.ref_prefix), value, at=at, rot=rot, mirror=mirror or None, fields=fields)
            text = mk.items[-1]
        node = self._add(text)
        s = Symbol(self, node)
        self.symbols.append(s)
        self.commit(mine)
        return self.symbol(s.uuid) or s

    def set_prop(self, s: Symbol, name: str, text: str | None):
        """Change, add or (None) remove a field."""
        mine = self.begin(f"{s.ref} {name}")
        n = self._edit(s.node)
        s.node = n
        p = s.prop_node(name)
        if text is None:
            if p is not None:
                n[:] = [c for c in n if c is not p]
        elif p is not None:
            p[2] = text
        else:
            at = n.find("at")
            new = parse(f'(x (property "" "" (at {at[1]} {at[2]} 0) (effects (font (size 1.27 1.27)) hide)))')[1]
            new.src, new[1], new[2] = None, name, text
            k = max((i for i, c in enumerate(n) if isinstance(c, Node) and c.name == "property"), default=len(n) - 1)
            n.insert(k + 1, new)
        if name == "Reference":
            for pr in (n.find("instances") or Node()).nodes("project"):
                for path in pr.nodes("path"):
                    path.put("reference", text)
        self.commit(mine)

    def set_ref(self, s: Symbol, ref: str):
        ref = ref.strip()
        if not re.fullmatch(r"#?[A-Za-z_]+\d+", ref):
            raise EditError(f"'{ref}' is not a reference (letters and a number, e.g. TL3)")
        if any(o.ref == ref and o.uuid != s.uuid for o in self.symbols):
            raise EditError(f"{ref} is used already")
        self.set_prop(s, "Reference", ref)

    def set_param(self, s: Symbol, key: str, text: str | None):
        """Change one parameter where it is written (Value string or field of its own); None / '' removes it."""
        text = (text or "").strip() or None
        val, extra = s.raw()
        p = s.cls.param(key) if s.cls else None
        name = p.name if p else key
        mine = self.begin(f"{s.ref} {name}")
        if name == "_value":
            if text:
                self.set_prop(s, "Value", text)
        elif name in extra or "_value" in val:
            self.set_prop(s, name, text)
        else:
            self.set_prop(s, "Value", set_token(s.value, name, text))
        self.commit(mine)

    # ---- wires, labels, texts
    def add_wire(self, a: Pt, b: Pt) -> Node | None:
        a, b = rnd(a), rnd(b)
        if a == b:
            return None
        return self._add(f'(wire (pts (xy {num(a[0])} {num(a[1])}) (xy {num(b[0])} {num(b[1])})) '
                         f'(stroke (width 0) (type default)) (uuid "{uuid.uuid4()}"))')

    def connect(self, points: list[Pt], what: str = "add wire") -> None:
        """Wire along points; diagonal steps become an L. Junctions are put where they are needed."""
        mine = self.begin(what)
        pts = [rnd(p) for p in points]
        for a, b in zip(pts, pts[1:]):
            for u, v in elbow(a, b):
                self.add_wire(u, v)
        self.tidy()
        self.commit(mine)

    def add_label(self, name: str, at: Pt, angle: int = 0) -> Node:
        name = name.strip()
        if not name or re.search(r"[\s\"{}]", name):
            raise EditError("a net name has no spaces, quotes or braces")
        mine, at = self.begin("add label"), rnd(at)
        just = "left bottom" if angle in (0, 90) else "right bottom"
        n = self._add(f'(label "{name}" (at {num(at[0])} {num(at[1])} {angle}) (effects (font (size 1.27 1.27)) (justify {just})) '
                      f'(uuid "{uuid.uuid4()}"))')
        self.tidy()
        self.commit(mine)
        return n

    def add_text(self, text: str, at: Pt) -> Node:
        from .sexpr import quote
        mine, at = self.begin("add text"), rnd(at)
        n = self._add(f'(text {quote(text)} (exclude_from_sim no) (at {num(at[0])} {num(at[1])} 0) '
                      f'(effects (font (size 1.27 1.27)) (justify left)) (uuid "{uuid.uuid4()}"))')
        self.commit(mine)
        return n

    def set_text(self, uid: str, text: str):
        """Text of a label or a text item."""
        n = self.by_uuid(uid)
        if n.name in LABELS and (not text.strip() or re.search(r"[\s\"{}]", text.strip())):
            raise EditError("a net name has no spaces, quotes or braces")
        mine = self.begin("edit text")
        self._edit(n)[1] = text.strip() if n.name in LABELS else text
        self.commit(mine)

    def delete(self, uids: Iterable[str]):
        uids = set(uids)
        mine = self.begin("delete")
        self.root[:] = [n for n in self.root if not (isinstance(n, Node) and n.name in MOVABLE and n.value("uuid") in uids)]
        self.symbols = [s for s in self.symbols if s.uuid not in uids]
        self.tidy()
        self.commit(mine)

    # ---- moving
    def move(self, uids: Iterable[str], d: Pt, stretch: bool = True):
        """Shift items; with `stretch` wires and parts that touch them stay connected."""
        self._transform(set(uids), lambda p: rnd((p[0] + d[0], p[1] + d[1])), None, stretch, "move")

    def rotate(self, uids: Iterable[str], centre: Pt | None = None, clockwise: bool = False):
        """Quarter turn about `centre` (default: the symbol, or the middle of the selection)."""
        uids = set(uids)
        c = centre or self._centre(uids)
        s = 1 if clockwise else -1                        # sheet y points down
        self._transform(uids, lambda p: rnd((c[0] - s * (p[1] - c[1]), c[1] + s * (p[0] - c[0]))), "cw" if clockwise else "ccw",
                        True, "rotate")

    def mirror(self, uids: Iterable[str], axis: str = "y", centre: Pt | None = None):
        """axis 'y': left <-> right, 'x': top <-> bottom."""
        uids = set(uids)
        c = centre or self._centre(uids)
        f = (lambda p: rnd((2 * c[0] - p[0], p[1]))) if axis == "y" else (lambda p: rnd((p[0], 2 * c[1] - p[1])))
        self._transform(uids, f, axis, True, "mirror")

    def move_field(self, s: Symbol, name: str, d: Pt):
        """Shift the text of a field only."""
        mine = self.begin(f"move {s.ref} {name}")
        s.node = self._edit(s.node)
        at = s.prop_node(name).find("at")
        p = rnd((float(at[1]) + d[0], float(at[2]) + d[1]))
        at[1:3] = num(p[0]), num(p[1])
        self.commit(mine)

    def _centre(self, uids: set[str]) -> Pt:
        syms = [s for s in self.symbols if s.uuid in uids]
        if len(syms) == 1:
            return rnd((syms[0].t.x, syms[0].t.y))
        pts = [p for n in self.root if isinstance(n, Node) and n.value("uuid") in uids for p in item_points(n)]
        if not pts:
            return 0.0, 0.0
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        return snap(((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2))

    def _transform(self, uids: set[str], f, turn: str | None, stretch: bool, what: str):
        mine = self.begin(what)
        touch: dict[Pt, Pt] = {}                            # old connection point -> new one
        sel = [n for n in self.root if isinstance(n, Node) and n.name in MOVABLE and n.value("uuid") in uids]
        before = {s.uuid: s.pins() for s in self.symbols}
        if stretch:
            from .netlist import Groups
            net = Groups(self)
            owner = {n.value("uuid"): net.find(item_points(n)[0]) for n in self.root
                     if isinstance(n, Node) and n.name in ("wire", "junction", *LABELS)}
        for n in sel:
            if n.name == "symbol":
                self._place(n, f, turn)
            else:
                new = self._edit(n)
                if n.name == "wire":
                    for xy in new.find("pts").nodes("xy"):
                        p = rnd(xy[1:3])
                        q = touch[p] = f(p)
                        xy[1:3] = num(q[0]), num(q[1])
                else:
                    at = new.find("at")
                    p = rnd(at[1:3])
                    q = f(p)
                    at[1:3] = num(q[0]), num(q[1])
                    if n.name in LABELS:
                        touch[p] = q
                    if turn in ("cw", "ccw") and len(at) > 3 and n.name in LABELS:
                        set_angle(new, (int(float(at[3])) + (90 if turn == "ccw" else 270)) % 360)
        for s in self.symbols:
            if s.uuid in uids:
                new = s.pins()
                for k, p in before[s.uuid].items():
                    touch[p] = new[k]
        if stretch:
            self._stretch(uids, touch, before, net.find, owner)
        self.tidy()
        self.commit(mine)

    def _place(self, n: Node, f, turn: str | None):
        """Move / turn a symbol; its texts keep their place relative to it and stay readable."""
        s = next(x for x in self.symbols if x.node is n)
        old, new = s.t, self._edit(n)
        at = new.find("at")
        x, y = f((old.x, old.y))
        rot, mir = old.rot, old.mirror
        if turn:
            probe = [(1.0, 0.0), (0.0, 1.0)]                # where the library axes must point afterwards
            o = f((old.x, old.y))
            want = []
            for p in probe:
                q = old.vec(p)
                g = f((old.x + q[0], old.y + q[1]))
                want.append((round(g[0] - o[0]), round(g[1] - o[1])))
            rot, mir = next((r, m) for m in ("", "x", "y") for r in (0, 90, 180, 270)
                            if [tuple(map(round, Transform(0, 0, r, m).vec(p))) for p in probe] == want)
        at[1:] = num(x), num(y), num(rot)
        new[:] = [c for c in new if not (isinstance(c, Node) and c.name == "mirror")]
        if mir:
            new.insert(next(i for i, c in enumerate(new) if c is at) + 1, Node([Sym("mirror"), Sym(mir)]))
        if turn:                                            # texts go where a fresh symbol would have them
            kind = s.type if s.lib_id.startswith(LIB + ":") else None
            if kind:
                mk = _Maker(self.project, self.root_uuid)
                mk.place(kind, s.ref, s.value, at=(x, y), rot=rot, mirror=mir or None)
                fresh = {p[1]: p for p in parse(mk.items[-1]).nodes("property")}
            for p in new.nodes("property"):
                if kind and p[1] in ("Reference", "Value"):
                    for part in ("at", "effects"):
                        p[next(i for i, c in enumerate(p) if isinstance(c, Node) and c.name == part)] = fresh[p[1]].find(part)
                else:
                    a = p.find("at")
                    q = f((float(a[1]), float(a[2])))
                    a[1:3] = num(q[0]), num(q[1])
        else:
            for p in new.nodes("property"):
                a = p.find("at")
                q = f((float(a[1]), float(a[2])))
                a[1:3] = num(q[0]), num(q[1])

    def _stretch(self, uids: set[str], touch: dict[Pt, Pt], before: dict[str, dict[str, Pt]], net, owner: dict):
        """Keep everything that touched a moved point connected to it, without touching other nets. `net`: net of a point
        before the move; `owner`: net of the wires, dots and labels before the move."""
        moved = {a: b for a, b in touch.items() if a != b}
        if not moved:
            return
        todo = []                                           # from, to, net, horizontal first
        for n, a, b in self.wires():
            if n.value("uuid") in uids:
                continue
            a2, b2 = moved.get(a, a), moved.get(b, b)
            if (a2, b2) != (a, b):
                self._drop(n)
                flat = a[1] == b[1]                         # keep the direction at the end that stays
                todo.append((a2, b2, net(a), flat if b2 != b else not flat))
            todo += [(p, moved[p], net(p), True) for p in moved if on_segment(p, a, b, ends=False) and net(p) == net(a)]
        for n, p in self.labels():
            if n.value("uuid") not in uids and p in moved:
                at = self._edit(n).find("at")
                at[1:3] = num(moved[p][0]), num(moved[p][1])
        rest = {p for s in self.symbols if s.uuid not in uids for p in before[s.uuid].values()}
        todo += [(p, moved[p], net(p), True) for p in moved if p in rest]     # pin on pin: a wire now joins them
        if not todo:
            return
        points = [(p, net(before[s.uuid][k])) for s in self.symbols for k, p in s.pins().items()]
        points += [(p, owner[n.value("uuid")]) for n, p in [*self.labels(), *self.junctions()]]
        wires = [(a, b, owner[n.value("uuid")]) for n, a, b in self.wires()]
        for a, b, g, flat in todo:
            other_p = [p for p, o in points if o != g] + [p for u, v, o in wires if o != g for p in (u, v)]
            other_w = [(u, v) for u, v, o in wires if o != g]
            for u, v in route(a, b, flat, other_p, other_w):
                self.add_wire(u, v)
                wires.append((u, v, g))

    # ---- connections
    def tidy(self):
        """Wires without length or twice the same go; wires are split where something connects to their middle; junction dots
        are where three or more ends meet, and nowhere else."""
        pins = {p for s in self.symbols for p in s.pins().values()}
        seen = set()
        for n, a, b in self.wires():
            key = frozenset((a, b))
            if a == b or key in seen:
                self._drop(n)
            seen.add(key)
        points = pins | {p for _, a, b in self.wires() for p in (a, b)} | {p for _, p in self.labels()}
        points |= {p for _, p in self.junctions()}
        seen = set()
        for n, a, b in self.wires():
            mid = sorted((p for p in points if on_segment(p, a, b, ends=False)), key=lambda p: math.dist(a, p))
            chain = [a, *mid, b]
            parts = [s for s in zip(chain, chain[1:]) if frozenset(s) not in seen]
            seen |= {frozenset(s) for s in parts}
            if len(parts) == 1 and parts[0] == (a, b):
                continue
            self._drop(n)
            for u, v in parts:
                self.add_wire(u, v)
        self._join_collinear(points=pins | {p for _, p in self.labels()})
        ends: dict[Pt, int] = {}
        for _, a, b in self.wires():
            for p in (a, b):
                ends[p] = ends.get(p, 0) + 1
        for s in self.symbols:
            for p in s.pins().values():
                if p in ends:
                    ends[p] += 1
        need = {p for p, k in ends.items() if k >= 3}
        for n, p in self.junctions():
            if p not in need:
                self._drop(n)
            need.discard(p)
        for p in sorted(need):
            self._add(f'(junction (at {num(p[0])} {num(p[1])}) (diameter 0) (color 0 0 0 0) (uuid "{uuid.uuid4()}"))')

    def _join_collinear(self, points: set[Pt]):
        """Two new wire pieces in line, with nothing at their common end, become one. Wires of the file stay as they are."""
        while True:
            at: dict[Pt, list] = {}
            for w in self.wires():
                for p in w[1:]:
                    at.setdefault(p, []).append(w)
            for p, ws in at.items():
                if len(ws) != 2 or p in points or all(w[0].src is not None for w in ws):
                    continue
                (n1, a1, b1), (n2, a2, b2) = ws
                u, v = a1 if b1 == p else b1, a2 if b2 == p else b2
                if on_segment(p, u, v, ends=False):
                    self._drop(n1)
                    self._drop(n2)
                    self.add_wire(u, v)
                    break
            else:
                return

    def attached(self, p: Pt) -> bool:
        """Something connects at p: a pin, a wire or a label."""
        return any(p in s.pins().values() for s in self.symbols) or any(on_segment(p, a, b) for _, a, b in self.wires()) \
            or any(p == q for _, q in self.labels())

    def open_pins(self) -> list[tuple[Symbol, str, Pt]]:
        """Pins that connect to nothing."""
        ends = [p for _, a, b in self.wires() for p in (a, b)] + [p for _, p in self.labels()] + [p for _, p in self.no_connects()]
        pins = [(s, k, p) for s in self.symbols for k, p in s.pins().items()]
        count: dict[Pt, int] = {}
        for p in ends + [p for *_, p in pins]:
            count[p] = count.get(p, 0) + 1
        return [(s, k, p) for s, k, p in pins if count[p] < 2 and not any(on_segment(p, a, b) for _, a, b in self.wires())]

    # ---- copies
    def copy_items(self, uids: Iterable[str]) -> list[Node]:
        uids = set(uids)
        return [n.copy() for n in self.root if isinstance(n, Node) and n.name in MOVABLE and n.value("uuid") in uids]

    def paste(self, items: list[Node], d: Pt, lib: dict[str, Node] | None = None) -> list[str]:
        """Insert copies shifted by d, with new references; returns their uuids."""
        mine, out, taken = self.begin("paste"), [], []
        for n in items:
            n = n.copy()
            n.src = None
            uid = str(uuid.uuid4())
            n.put("uuid", uid)
            if n.name == "wire":
                for xy in n.find("pts").nodes("xy"):
                    xy[1:3] = num(float(xy[1]) + d[0]), num(float(xy[2]) + d[1])
            else:
                for at in [n.find("at"), *(p.find("at") for p in n.nodes("property"))]:
                    at[1:3] = num(float(at[1]) + d[0]), num(float(at[2]) + d[1])
            tail = next((i for i, c in enumerate(self.root) if isinstance(c, Node) and c.name in ("sheet_instances", "symbol_instances")),
                        len(self.root))
            self.root.insert(tail, n)
            if n.name == "symbol":
                for p in n.nodes("pin"):
                    p.put("uuid", str(uuid.uuid4()))
                inst = parse(f'(x (instances (project "{self.project}" (path "/{self.root_uuid}" (reference "X") (unit 1)))))')[1]
                inst.src = None
                n[:] = [c for c in n if not (isinstance(c, Node) and c.name == "instances")] + [inst]
                s = Symbol(self, n)
                lid = n.value("lib_name") or n.value("lib_id")
                if lid not in self.lib and lib and lid in lib:
                    new = self._edit(self.root.find("lib_symbols"))
                    new.append(lib[lid].copy())
                    self.lib[lid] = new[-1]
                self.symbols.append(s)
                ref = self.next_ref(s.ref.rstrip("0123456789") or "X", taken)
                taken.append(ref)
                self.set_prop(s, "Reference", ref)
                if s.type == "PORT":
                    nums = {o.params().get("Num") for o in self.symbols if o is not s and o.type == "PORT"}
                    self.set_param(s, "Num", str(next(i for i in range(1, 999) if str(i) not in nums)))
            out.append(uid)
        self.tidy()
        self.commit(mine)
        return out

    def _rename_project(self, name: str):
        """The instances of the symbols name the project: it follows the file name of 'save as'."""
        if all(p[1] == name for s in self.symbols for p in (s.node.find("instances") or Node()).nodes("project")):
            self.project = name
            return
        mine = self.begin("save as")
        for s in self.symbols:
            if any(p[1] != name for p in (s.node.find("instances") or Node()).nodes("project")):
                for p in self._edit(s.node).find("instances").nodes("project"):
                    p[1] = name
        self.commit(mine)
        self.project = name


MOVABLE = ("symbol", "wire", "text", "no_connect", *LABELS)


def item_points(n: Node) -> list[Pt]:
    if n.name == "wire":
        return [rnd(x[1:3]) for x in n.find("pts").nodes("xy")]
    at = n.find("at")
    return [rnd(at[1:3])] if at is not None else []


def set_angle(label: Node, angle: int):
    """Angle of a label with the justification KiCad uses for it."""
    label.find("at")[3] = num(angle)
    e = label.find("effects")
    if e is not None:
        e.put("justify", Sym("left" if angle in (0, 90) else "right"), Sym("bottom"))


def elbow(a: Pt, b: Pt, horizontal_first: bool = True) -> list[tuple[Pt, Pt]]:
    """One or two axis-parallel segments from a to b."""
    if a == b:
        return []
    if a[0] == b[0] or a[1] == b[1]:
        return [(a, b)]
    c = (b[0], a[1]) if horizontal_first else (a[0], b[1])
    return [(a, c), (c, b)]


def route(a: Pt, b: Pt, horizontal_first: bool, points: list[Pt], wires: list[tuple[Pt, Pt]]) -> list[tuple[Pt, Pt]]:
    """Axis-parallel path from a to b that touches none of the foreign points and wires (plain crossings are fine): an elbow
    if it is free, else the best path on the grid. If there is none, the elbow."""
    def free(path):
        corners = [v for _, v in path[:-1]]
        return not any(on_segment(p, u, v) for u, v in path for p in points if p not in (a, b)) \
            and not any(on_segment(c, u, v) for c in corners for u, v in wires)
    for first in (horizontal_first, not horizontal_first):
        path = elbow(a, b, first)
        if free(path):
            return path
    return _grid_route(a, b, points, wires) or elbow(a, b, horizontal_first)


def _grid_route(a: Pt, b: Pt, points: list[Pt], wires: list[tuple[Pt, Pt]], margin: int = 24) -> list[tuple[Pt, Pt]]:
    """A* on the 50 mil grid through a (and the lines of b), few bends preferred."""
    def lines(k):
        lo, hi = min(a[k], b[k]), max(a[k], b[k])
        n0, n1 = math.floor((lo - a[k]) / GRID) - margin, math.ceil((hi - a[k]) / GRID) + margin
        return sorted({round(a[k] + i * GRID, 4) for i in range(n0, n1 + 1)} | {b[k]})
    xs, ys = lines(0), lines(1)
    near = lambda v, c: bisect.bisect_left(v, c - 1e-4)                                              # noqa: E731
    nodes, edges, no_bend = set(), set(), set()              # blocked nodes, blocked edges (node, axis), nodes on foreign wires
    for p in points:
        i, j = near(xs, p[0]), near(ys, p[1])
        on_x, on_y = i < len(xs) and abs(xs[i] - p[0]) < 2e-4, j < len(ys) and abs(ys[j] - p[1]) < 2e-4
        if p in (a, b):
            continue
        if on_x and on_y:
            nodes.add((i, j))
        elif on_y:
            edges.add((i - 1, j, 0))
        elif on_x:
            edges.add((i, j - 1, 1))
    for u, v in wires:
        for i in range(near(xs, min(u[0], v[0])), min(len(xs), near(xs, max(u[0], v[0])) + 1)):
            for j in range(near(ys, min(u[1], v[1])), min(len(ys), near(ys, max(u[1], v[1])) + 1)):
                if on_segment((xs[i], ys[j]), u, v):
                    no_bend.add((i, j))
    start, goal = (near(xs, a[0]), near(ys, a[1])), (near(xs, b[0]), near(ys, b[1]))
    heap, best, came = [(0.0, 0.0, start, -1)], {(start, -1): 0.0}, {}
    while heap:
        _, cost, n, axis = heapq.heappop(heap)
        if n == goal:
            pts = [b]
            key = (n, axis)
            while key in came:
                key = came[key]
                pts.append((xs[key[0][0]], ys[key[0][1]]))
            pts.reverse()
            out = [p for k, p in enumerate(pts) if k in (0, len(pts) - 1)
                   or not (pts[k - 1][0] == p[0] == pts[k + 1][0] or pts[k - 1][1] == p[1] == pts[k + 1][1])]
            return list(zip(out, out[1:]))
        if cost > best[n, axis]:
            continue
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            m, ax = (n[0] + di, n[1] + dj), 0 if di else 1
            if not (0 <= m[0] < len(xs) and 0 <= m[1] < len(ys)) or m in nodes \
                    or (min(n[0], m[0]), min(n[1], m[1]), ax) in edges or (axis not in (-1, ax) and n in no_bend):
                continue
            c = cost + abs(xs[m[0]] - xs[n[0]]) + abs(ys[m[1]] - ys[n[1]]) + (6 * GRID if axis not in (-1, ax) else 0)
            if c < best.get((m, ax), math.inf):
                best[m, ax] = c
                came[m, ax] = (n, axis)
                heapq.heappush(heap, (c + abs(xs[m[0]] - b[0]) + abs(ys[m[1]] - b[1]), c, m, ax))
    return []

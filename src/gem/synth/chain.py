"""Element chains: the physical result of a synthesis (spec §14.4).

A chain is a list of Parts from port 1 to port 2. Each part is entered at
`pin_in` and left at `pin_out` (None for a terminating part such as MOPEN or
MVIA); `hang` attaches side chains to other pins (stubs on a tee, open ends
of coupled lines). An `Array` describes parallel-line structures instead
(hairpin, interdigital: one coupled block over all resonators, split into
sections where a tap tee replaces a line). Both are written as a KiCad XML
netlist (parsed in-process for the circuit simulation) and as a KiCad
schematic, so the wizard's preview and the exported file describe the same
circuit.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any
from xml.sax.saxutils import escape

from ..elements import REGISTRY
from ..kicad_lib import defs
from ..units import Kind

PAPERS = (("A4", 297, 210), ("A3", 420, 297), ("A2", 594, 420), ("A1", 841, 594), ("A0", 1189, 841))


@dataclass
class Part:
    etype: str
    params: dict[str, Any]
    pin_in: str = "1"
    pin_out: str | None = "2"
    hang: dict[str, list["Part"]] = field(default_factory=dict)
    ref: str = ""


@dataclass
class Board:
    """Everything around the chain: substrate, sweep, ports, title texts."""
    name: str
    title: str
    sub_type: str                   # MSUB | MSUBW
    sub_value: str                  # value string of the substrate symbol
    sweep_value: str                # value string of the SP symbol
    z1: float = 50.0
    z2: float = 50.0
    lines: list[str] = field(default_factory=list)


@dataclass
class Section:
    """A stretch of an Array: a coupled block over `lines` (MCLINn / MCLIN / MLIN; None when every
    line is an insert) and parts inserted in the other lines (tap tees: pin 1 at the L side, 2 at R)."""
    part: Part | None
    lines: list[int]
    inserts: dict[int, Part] = field(default_factory=dict)


@dataclass
class Array:
    """Parallel lines 0..nlines-1 (line 0 on the block x-axis, the others towards -y). Every block
    runs from its L end (x=0) to its R end; sections follow each other along x.

    ends:  (line, 'L'|'R') -> chain terminating that line end (MOPEN, MLIN + MOPEN, MVIA, ...)
    links: chains from one line end to another (U-turns)
    feeds: (port number, section, line, pin of the insert, chain to the port)
    """
    nlines: int
    sections: list[Section]
    ends: dict[tuple[int, str], list[Part]] = field(default_factory=dict)
    links: list[tuple[tuple[int, str], tuple[int, str], list[Part]]] = field(default_factory=list)
    feeds: list[tuple[int, int, int, str, list[Part]]] = field(default_factory=list)

    def items(self):
        for sec in self.sections:
            if sec.part is not None:
                yield sec.part
        for sec in self.sections:
            yield from sec.inserts.values()
        for *_, seq in self.feeds:
            yield from walk(seq)
        for seq in self.ends.values():
            yield from walk(seq)
        for *_, seq in self.links:
            yield from walk(seq)

    def pin(self, line: int, k: int, side: str) -> tuple[str, str]:
        """(ref, pin) of `line` at the `side` end of section k."""
        sec = self.sections[k]
        if line in sec.inserts:
            return sec.inserts[line].ref, "1" if side == "L" else "2"
        return sec.part.ref, block_pin(sec.part, sec.lines.index(line), side)

    def outer(self, line: int, side: str) -> tuple[str, str]:
        return self.pin(line, 0 if side == "L" else len(self.sections) - 1, side)


def block_pin(part: Part, k: int, side: str) -> str:
    """Pin of the k-th line (0-based) of a coupled block at its L (x=0) or R end."""
    if part.etype == "MCLIN":
        return {(0, "L"): "1", (0, "R"): "2", (1, "L"): "4", (1, "R"): "3"}[(k, side)]
    if part.etype == "MLIN":
        return "1" if side == "L" else "2"
    return str(2 * k + 1) if side == "L" else str(2 * k + 2)


def fmt_value(v: Any, kind: Kind) -> str:
    if kind is Kind.LENGTH:
        return f"{round(v * 1e3, 3):g}mm"
    if kind is Kind.RES:
        return f"{v:g}Ohm"
    if kind is Kind.FREQ:
        return f"{v / 1e6:g}MHz"
    if kind is Kind.INT:
        return str(int(v))
    if kind in (Kind.ANGLE, Kind.NUMBER):
        return f"{v:g}"
    return str(v)


def value_string(p: Part) -> str:
    cls = REGISTRY[p.etype]
    out = []
    for prm in cls.params:
        v = p.params.get(prm.name)
        if v is None or (not prm.required and prm.default is not None and v == prm.default):
            continue                      # defaults are left out (shorter schematic texts)
        out.append(f"{prm.name}={fmt_value(v, prm.kind)}")
    return ", ".join(out)


def walk(parts):
    if isinstance(parts, Array):
        yield from parts.items()
        return
    for p in parts:
        yield p
        for seq in p.hang.values():
            yield from walk(seq)


def number(parts: list[Part]) -> None:
    """Assign references TL1, TE1, ... in chain order."""
    count: dict[str, int] = {}
    for p in walk(parts):
        pre = REGISTRY[p.etype].ref_prefix
        count[pre] = count.get(pre, 0) + 1
        p.ref = f"{pre}{count[pre]}"


def _chain(nets: list, start, seq: list[Part]):
    cur = start
    for p in seq:
        nets.append([cur, (p.ref, p.pin_in)])
        for pin, sub in p.hang.items():
            _chain(nets, (p.ref, pin), sub)
        if p.pin_out is None:
            return None
        cur = (p.ref, p.pin_out)
    return cur


def _nets(parts) -> list[list[tuple[str, str]]]:
    nets: list[list[tuple[str, str]]] = []
    if isinstance(parts, Array):
        _array_nets(parts, nets)
    else:
        end = _chain(nets, ("P1", "1"), parts)
        if end is None:
            raise ValueError("chain ends without a through path to port 2")
        nets.append([end, ("P2", "1")])
    seen: set = set()
    for net in nets:
        for node in net:
            if node in seen:
                raise ValueError(f"pin {node[0]}.{node[1]} is connected twice")
            seen.add(node)
    return nets


def _array_nets(a: Array, nets: list) -> None:
    last = len(a.sections) - 1
    for line in range(a.nlines):
        for k in range(last):
            nets.append([a.pin(line, k, "R"), a.pin(line, k + 1, "L")])
    for (line, side), seq in a.ends.items():
        if _chain(nets, a.outer(line, side), seq) is not None:
            raise ValueError(f"end chain of line {line} side {side} must terminate")
    for (la, sa), (lb, sb), seq in a.links:
        nets.append([_chain(nets, a.outer(la, sa), seq), a.outer(lb, sb)])
    for port, k, line, pin, seq in a.feeds:
        part = a.sections[k].inserts[line]
        end = _chain(nets, (part.ref, pin), seq)
        if port:
            nets.append([end, (f"P{port}", "1")])


def netlist(parts: list[Part], board: Board) -> str:
    """KiCad XML netlist (as kicad-cli exports it) of the chain with substrate, sweep and ports."""
    number(parts)
    comps = [("SUB1", board.sub_type, board.sub_value), ("SIM1", "SP", board.sweep_value),
             ("P1", "PORT", f"Num=1, Z={board.z1:g}Ohm"), ("P2", "PORT", f"Num=2, Z={board.z2:g}Ohm")]
    comps += [(p.ref, p.etype, value_string(p)) for p in walk(parts)]
    out = ["<export version=\"E\"><components>"]
    for ref, part, value in comps:
        out.append(f"<comp ref=\"{ref}\"><value>{escape(value)}</value><fields/>"
                   f"<libsource lib=\"gem_rf\" part=\"{part}\" description=\"\"/></comp>")
    out.append("</components><nets>")
    for i, nodes in enumerate(_nets(parts), 1):
        nx = "".join(f"<node ref=\"{r}\" pin=\"{p}\"/>" for r, p in nodes)
        out.append(f"<net code=\"{i}\" name=\"N{i}\">{nx}</net>")
    out.append("</nets></export>")
    return "".join(out)


def to_design(parts: list[Part], board: Board):
    """(Design, diagnostics) of the chain, without kicad-cli."""
    from ..kicad import parse_netlist
    return parse_netlist(netlist(parts, board), name=board.name)


# ---- schematic -------------------------------------------------------------------------

def _pin_dirs(sym: str) -> dict[str, tuple[float, float]]:
    """Outward direction of each pin (library coordinates, y up)."""
    out = {}
    for p in defs()[sym][1]:
        at = p.split("(at ")[1].split(")")[0].split()
        num = p.split("(number \"")[1].split("\"")[0]
        a = int(float(at[2])) % 360
        out[num] = {0: (-1.0, 0.0), 180: (1.0, 0.0), 90: (0.0, -1.0), 270: (0.0, 1.0)}[a]
    return out


def _mirrored(p: Part) -> str | None:
    if p.etype in ("MTEE", "MCLIN") and p.params.get("Flip"):
        return "x"
    if p.etype == "MBEND" and p.params.get("Angle", 90) < 0:
        return "x"
    return None


def _orient(sch, p: Part, travel: tuple[float, float]) -> tuple[int, str | None]:
    """Symbol rotation/mirror so that pin_in faces back against the travel direction."""
    dirs = _pin_dirs(p.etype)
    want = (-travel[0], -travel[1])
    cands = [(0, "y"), (0, None), (90, None), (180, None), (270, None)] if p.etype == "PORT" else \
        [(r, _mirrored(p)) for r in (0, 90, 180, 270)]
    for rot, mir in cands:
        v = sch._xform(dirs[p.pin_in], rot, mir)
        if abs(v[0] - want[0]) < 1e-9 and abs(v[1] - want[1]) < 1e-9:
            return rot, mir
    raise ValueError(f"no symbol orientation for {p.etype} pin {p.pin_in}")


def _place_chain(sch, start, travel, seq: list[Part]):
    cur, d = start, travel
    for p in seq:
        rot, mir = _orient(sch, p, d)
        gap = 2.54 if p.etype in ("MOPEN", "MVIA") else None
        pins = sch.attach(cur, p.etype, p.ref, value_string(p) if p.etype != "PORT" else p.params["value"],
                          pin=p.pin_in, d=d, rot=rot, mirror=mir, gap=gap)
        dirs = _pin_dirs(p.etype)
        for pin, sub in p.hang.items():
            hd = tuple(round(v) for v in sch._xform(dirs[pin], rot, mir))
            if p.etype == "MCLIN":            # open ends drawn away from the other line, not along it
                a, c = (pins["1"], pins["4"]) if pin == "4" else (pins["4"], pins["1"])
                v = (c[0] - a[0], c[1] - a[1])
                n = math.hypot(*v) or 1.0
                hd = (round(v[0] / n), round(v[1] / n))
            _place_chain(sch, pins[pin], hd, sub)
        if p.pin_out is None:
            return None, None
        cur, d = pins[p.pin_out], tuple(round(v) for v in sch._xform(dirs[p.pin_out], rot, mir))
    return cur, d


def _port(board: Board, n: int) -> Part:
    return Part("PORT", {"value": f"Num={n}, Z={board.z1 if n == 1 else board.z2:g}Ohm"}, ref=f"P{n}",
                pin_out=None)


ROW = 5.08          # array schematic: line pitch (= MCLIN / MCLINn symbol pitch)


def _place_array(s, a: Array, board: Board, x0: float, y0: float) -> None:
    """Blocks in columns (one per section), lines in rows; line ends get net labels and their
    terminations / U-turns are drawn below the array; tap tees sit outside the outer rows with
    their feed and port."""
    from ..kicad_sch import GRID, snap_up
    row = {line: y0 + line * ROW for line in range(a.nlines)}
    out_y = {0: y0 - 2 * ROW, a.nlines - 1: y0 + (a.nlines + 1) * ROW}       # outer tee rows
    widths = []
    for sec in a.sections:
        txt = [value_string(p) for p in ([sec.part] if sec.part else []) + list(sec.inserts.values())]
        widths.append(max([15.24] + [len(t) * 1.05 + 2.54 for t in txt]))
    xs, x = [], x0
    for k, w in enumerate(widths):
        if k:
            x += snap_up((widths[k - 1] + w) / 2 + GRID)
        xs.append(x)
    pins: dict[tuple[int, int, str], tuple[float, float]] = {}
    tee_pins: dict[tuple[int, int], dict] = {}
    for k, (sec, xc) in enumerate(zip(a.sections, xs)):
        if sec.part is not None:
            l0 = sec.lines[0]
            pts = s.place(sec.part.etype, sec.part.ref, value_string(sec.part),
                          pin=block_pin(sec.part, 0, "L"), to=(xc - 7.62, row[l0]))
            for i, line in enumerate(sec.lines):
                pins[(line, k, "L")] = pts[block_pin(sec.part, i, "L")]
                pins[(line, k, "R")] = pts[block_pin(sec.part, i, "R")]
        for line, p in sec.inserts.items():
            top = line == 0
            pts = s.place(p.etype, p.ref, value_string(p), pin="1", to=(xc - 7.62, out_y[line]),
                          mirror=None if top else "x")
            pins[(line, k, "L")], pins[(line, k, "R")] = pts["1"], pts["2"]
            tee_pins[(k, line)] = pts
    last = len(a.sections) - 1
    for line in range(a.nlines):
        for k in range(last):
            s.wire(pins[(line, k, "R")], pins[(line, k + 1, "L")])
    # line ends: stub + label
    names = {}
    for line in range(a.nlines):
        for side, k, dx in (("L", 0, -1), ("R", last, 1)):
            p = pins[(line, k, side)]
            q_ = (round(p[0] + dx * 2 * GRID, 3), p[1])
            s.wire(p, q_)
            names[(line, side)] = f"E{line + 1}{side}"
            s.label(names[(line, side)], q_, 180 if dx < 0 else 0)
    # feeds (tee pin 3 outwards) with their ports
    for port, k, line, pin, seq in a.feeds:
        d = (0, -1) if line == 0 else (0, 1)
        _place_chain(s, tee_pins[(k, line)][pin], d, seq + [_port(board, port)])
    # terminations and U-turns, below the array
    items = [([names[key]], seq, None) for key, seq in a.ends.items()]
    items += [([names[ea]], seq, names[eb]) for ea, eb, seq in a.links]
    y = snap_up(max(pt[1] for pt in s.owner) + 12.7)          # below everything placed so far
    x, col_w, x_max = x0, 60.96, max(xs[-1] + 40.0, x0 + 4 * 60.96)
    for (start,), seq, end in items:
        if x + col_w > x_max:
            x, y = x0, y + 12.7
        pt = (round(x, 3), round(y, 3))
        s.label(start, pt, 180)
        cur, d = _place_chain(s, pt, (1, 0), seq)
        if end is not None:
            q_ = (round(cur[0] + 2 * GRID, 3), cur[1])
            s.wire(cur, q_)
            s.label(end, q_, 0)
        x += col_w


def schematic(parts, board: Board):
    """gem.kicad_sch.Sch of the chain / array; paper size and origin chosen to fit."""
    from ..kicad_sch import Sch
    number(parts)

    def build(x0: float, y0: float, paper: str):
        s = Sch(board.name, board.title, paper=paper, generator="gem_wizard", avoid=True)
        s.header(board.lines, (board.sub_type, board.sub_value), board.sweep_value)
        if isinstance(parts, Array):
            _place_array(s, parts, board, x0 + 20.32, y0 + 15.24)
            return s
        p1 = s.place("PORT", "P1", f"Num=1, Z={board.z1:g}Ohm", pin="1", to=(x0, y0))
        cur, d = _place_chain(s, p1["1"], (1, 0), parts)
        _place_chain(s, cur, d, [_port(board, 2)])
        return s

    def extent(s):
        xs = [k[0] for k in s.owner] + [x + len(t) * 1.9 for t, x, _ in s.texts]
        ys = [k[1] for k in s.owner]
        return min(xs), min(ys), max(xs), max(ys)

    s = build(30.48, 101.6, "A4")
    x_lo, y_lo, x_hi, y_hi = extent(s)
    dx = max(0.0, 25.4 - x_lo)
    dy = max(0.0, 63.5 - y_lo)
    dx, dy = math.ceil(dx / 2.54) * 2.54, math.ceil(dy / 2.54) * 2.54
    w, h = x_hi + dx + 30, y_hi + dy + 30
    paper = next((name for name, pw, ph in PAPERS if w <= pw and h <= ph), "A0")
    return build(30.48 + dx, 101.6 + dy, paper)

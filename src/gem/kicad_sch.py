"""Write KiCad schematics with gem_rf symbols (example generator, component wizards).

Symbols are placed by origin or by pin; `attach` places a symbol next to a
pin and wires it, choosing the spacing so value texts do not overlap.
"""
from __future__ import annotations

import json
import math
import uuid
from pathlib import Path

from .kicad_lib import FMT_VERSION, FOOTPRINT_DEFAULT, LIBRARY, defs, pin_offsets, q, symbol_sexpr

LIB = "gem_rf"
F = "(effects (font (size 1.27 1.27)))"
F_LEFT = "(effects (font (size 1.27 1.27)) (justify left))"
F_HIDE = "(effects (font (size 1.27 1.27)) hide)"
FV = "(effects (font (size 1.0 1.0)))"
CHAR_W = 0.9          # mm per character of a size-1.0 KiCad stroke-font field (measured ~0.86)
GRID = 2.54


def snap_up(v: float) -> float:
    return math.ceil(v / GRID - 1e-9) * GRID



class Sch:
    def __init__(self, name: str, title: str, paper: str = "A4", generator: str = "gem", avoid: bool = False):
        """avoid: attach() widens the gap until the new symbol and its texts overlap nothing
        placed so far (used by the wizards; the example generator keeps fixed spacing)."""
        self.name, self.title, self.paper, self.generator = name, title, paper, generator
        self.avoid = avoid
        self.boxes: list[tuple[float, float, float, float]] = []
        self.owner: dict[tuple, tuple[float, float]] = {}   # pin point -> (value width, half length)
        self.root_uuid = self._uuid("root")
        self.items: list[str] = []
        self.used: set[str] = set()
        self.texts: list[tuple[str, float, float]] = []

    def _uuid(self, key: str) -> str:
        return str(uuid.uuid5(uuid.NAMESPACE_URL, f"gem/{self.name}/{key}"))

    @staticmethod
    def _xform(p, rot, mirror):
        x, y = p[0], -p[1]                      # library (y up) -> sheet (y down)
        a = math.radians(rot)                   # KiCad: rotate first, then mirror (sheet axes)
        c, s = round(math.cos(a)), round(math.sin(a))
        x, y = x * c + y * s, -x * s + y * c
        if mirror == "x":
            y = -y
        elif mirror == "y":
            x = -x
        return (x, y)

    def place(self, sym, ref, value, *, at=None, pin=None, to=None, rot=0, mirror=None, fields=None):
        """Place a symbol by origin (at) or so that `pin` lands on point `to`; fields: extra hidden
        properties (e.g. Pkg of a chip part)."""
        offs = {k: self._xform(v, rot, mirror) for k, v in pin_offsets(sym).items()}
        if at is None:
            ox, oy = offs[pin]
            at = (to[0] - ox, to[1] - oy)
        X, Y = round(at[0], 3), round(at[1], 3)
        self.used.add(sym)
        _, _, rpos, vpos = defs()[sym]
        if rot in (90, 270):
            # field angle is stored relative to the symbol: 90 keeps the text horizontal
            # Field angles are relative to the symbol; 90 keeps text horizontal. The
            # justification is mirrored too, so it differs between 90 and 270 deg.
            j = "right" if rot == 90 else "left"
            rf = f"(at {X + 5.08} {Y - 1.27} 90) (effects (font (size 1.27 1.27)) (justify {j}))"
            vf = f"(at {X + 5.08} {Y + 1.27} 90) (effects (font (size 1.0 1.0)) (justify {j}))"
        else:
            rf = f"(at {X + rpos[0]} {Y - rpos[1]} 0) {F}"
            vf = f"(at {X + vpos[0]} {Y - vpos[1]} 0) {FV}"
        mir = f" (mirror {mirror})" if mirror else ""
        fp = FOOTPRINT_DEFAULT.get(sym, "")
        part = "yes" if fp else "no"
        pins = " ".join(f"(pin {q(n)} (uuid {q(self._uuid(ref + '/' + n))}))" for n in offs)
        self.items.append(
            f"  (symbol (lib_id {q(LIB + ':' + sym)}) (at {X} {Y} {rot}){mir} (unit 1)"
            f" (exclude_from_sim yes) (in_bom {part}) (on_board {part}) (dnp no)\n"
            f"    (uuid {q(self._uuid(ref))})\n"
            f"    (property \"Reference\" {q(ref)} {rf})\n"
            f"    (property \"Value\" {q(value)} {vf})\n"
            f"    (property \"Footprint\" {q(fp)} (at {X} {Y} 0) {F_HIDE})\n"
            f"    (property \"Datasheet\" \"\" (at {X} {Y} 0) {F_HIDE})\n"
            + "".join(f"    (property {q(k)} {q(v)} (at {X} {Y} 0) {F_HIDE})\n" for k, v in (fields or {}).items())
            + f"    {pins}\n"
            f"    (instances (project {q(self.name)} (path {q('/' + self.root_uuid)} (reference {q(ref)}) (unit 1))))\n"
            f"  )\n")
        pts = {k: (round(X + v[0], 3), round(Y + v[1], 3)) for k, v in offs.items()}
        self.boxes += self._boxes(sym, ref, value, X, Y, rot, mirror)
        half = max((abs(v[0]) for v in offs.values()), default=0.0) if rot in (0, 180) else 0.0
        width = len(value) * CHAR_W if rot in (0, 180) else 0.0
        for pt in pts.values():
            self.owner[pt] = (width, half)
        return pts

    def _boxes(self, sym, ref, value, X, Y, rot, mirror):
        """Occupied rectangles (sheet mm) of a placement: body (pins + 1.27 mm) and both texts."""
        offs = [self._xform(v, rot, mirror) for v in pin_offsets(sym).values()] or [(0.0, 0.0)]
        xs = [X + v[0] for v in offs] + [X]
        ys = [Y + v[1] for v in offs] + [Y]
        out = [(min(xs) - 1.27, min(ys) - 1.27, max(xs) + 1.27, max(ys) + 1.27)]
        _, _, rpos, vpos = defs()[sym]
        if rot in (90, 270):
            out.append((X + 5.08, Y - 2.2, X + 5.08 + len(ref) * 1.3, Y - 0.3))
            out.append((X + 5.08, Y + 0.3, X + 5.08 + len(value) * 1.05, Y + 2.0))
        else:
            for (dx, dy), txt, cw, hh in ((rpos, ref, 1.3, 0.9), (vpos, value, 1.05, 0.75)):
                cx, cy = X + dx, Y - dy
                out.append((cx - len(txt) * cw / 2, cy - hh, cx + len(txt) * cw / 2, cy + hh))
        return out

    @staticmethod
    def _hit(a, b) -> bool:
        return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]

    def wire(self, a, b):
        if a == b:
            return
        segs = [(a, b)] if (a[0] == b[0] or a[1] == b[1]) else [(a, (b[0], a[1])), ((b[0], a[1]), b)]
        for s, e in segs:
            key = f"w{len(self.items)}"
            self.items.append(f"  (wire (pts (xy {s[0]} {s[1]}) (xy {e[0]} {e[1]})) "
                              f"(stroke (width 0) (type default)) (uuid {q(self._uuid(key))}))\n")

    def attach(self, frm, sym, ref, value, *, pin="1", d=(1, 0), gap=None, rot=0, mirror=None, dy=0.0,
               extra=0.0, fields=None):
        """Place `sym` so its `pin` sits `gap` away from point `frm` in direction d; wire them.

        For horizontal attachment without an explicit gap, the gap is chosen so
        the value texts of both symbols do not overlap. dy offsets the new
        symbol vertically (L-shaped wire)."""
        if gap is None:
            gap = 5.08
            if d[1] == 0 and rot in (0, 180) and not self.avoid:
                w_prev, h_prev = self.owner.get(frm, (0.0, 0.0))
                h_new = max((abs(v[0]) for v in pin_offsets(sym).values()), default=0.0)
                w_new = len(value) * CHAR_W
                gap = max(gap, snap_up((w_prev + w_new) / 2 + 2.54 - h_prev - h_new)) + extra
        if self.avoid:
            offs = {k: self._xform(v, rot, mirror) for k, v in pin_offsets(sym).items()}
            for _ in range(40):
                to = (round(frm[0] + d[0] * gap, 3), round(frm[1] + d[1] * gap + dy, 3))
                at = (to[0] - offs[pin][0], to[1] - offs[pin][1])
                mine = self._boxes(sym, ref, value, at[0], at[1], rot, mirror)
                if not any(self._hit(m, o) for m in mine for o in self.boxes):
                    break
                gap += GRID
        to = (round(frm[0] + d[0] * gap, 3), round(frm[1] + d[1] * gap + dy, 3))
        pins = self.place(sym, ref, value, pin=pin, to=to, rot=rot, mirror=mirror, fields=fields)
        self.wire(frm, to)
        return pins

    def label(self, name: str, pt, angle: int = 0):
        """Local net label at pt (a wire end); angle 0: text to the right, 180: to the left."""
        just = "left bottom" if angle in (0, 90) else "right bottom"
        self.items.append(f"  (label {q(name)} (at {pt[0]} {pt[1]} {angle}) (fields_autoplaced yes) "
                          f"(effects (font (size 1.27 1.27)) (justify {just})) "
                          f"(uuid {q(self._uuid('lbl/' + name + '/' + str(pt)))}))\n")
        w = len(name) * 1.3
        x0 = pt[0] if angle in (0, 90) else pt[0] - w
        self.boxes.append((x0, pt[1] - 1.8, x0 + w, pt[1] + 0.3))
        self.owner[(round(pt[0], 3), round(pt[1], 3))] = (0.0, 0.0)

    def text(self, s, x, y):
        self.texts.append((s, x, y))

    def header(self, title_lines, sub, sweep, em: str = ""):
        self.place(sub[0], "SUB1", sub[1], at=(48.26, 38.1))
        self.place("SP", "SIM1", sweep, at=(137.16, 38.1))
        if em:
            self.place("EMSETUP", "EM1", em, at=(226.06, 38.1))
        for i, line in enumerate(title_lines):
            self.text(line, 25.4, 17.78 + 3.81 * i)

    def write(self, folder: Path, lib_uri: str | None = None) -> Path:
        """Write <folder>/<name>.kicad_sch, .kicad_pro and a sym-lib-table pointing at the
        gem_rf library (lib_uri; default: the repository library by absolute path)."""
        folder.mkdir(parents=True, exist_ok=True)
        libsyms = "".join(symbol_sexpr(n, LIB + ":") for n in sorted(self.used))
        texts = "".join(
            f"  (text {q(s)} (exclude_from_sim no) (at {x} {y} 0) {F_LEFT} (uuid {q(self._uuid('t' + s))}))\n"
            for s, x, y in self.texts)
        sch = (f"(kicad_sch (version {FMT_VERSION}) (generator {q(self.generator)}) (generator_version \"1.0\")\n"
               f"  (uuid {q(self.root_uuid)})\n  (paper {q(self.paper)})\n"
               f"  (title_block (title {q(self.title)}))\n"
               f"  (lib_symbols\n{libsyms}  )\n{''.join(self.items)}{texts}"
               f"  (sheet_instances (path \"/\" (page \"1\")))\n)\n")
        (folder / f"{self.name}.kicad_sch").write_text(sch)
        (folder / f"{self.name}.kicad_pro").write_text(json.dumps(
            {"meta": {"filename": f"{self.name}.kicad_pro", "version": 1}}, indent=2) + "\n")
        uri = lib_uri or str(LIBRARY)
        (folder / "sym-lib-table").write_text(
            '(sym_lib_table\n  (version 7)\n  (lib (name "gem_rf")(type "KiCad")'
            f'(uri {q(uri)})(options "")(descr "GEM RF elements"))\n)\n')
        return folder / f"{self.name}.kicad_sch"

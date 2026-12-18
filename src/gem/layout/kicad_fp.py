"""KiCad footprint + symbol export of the generated layout (spec §7.2, M9).

One footprint holds the whole RF structure:

* microstrip copper as filled F.Cu polygons (one per element polygon, so the
  copper is exactly the simulated geometry; overlaps are harmless), repeated
  on F.Mask so the copper is exposed (no solder mask, as simulated; user
  decision 2026-11-28; `mask_open=False` keeps it covered),
* every PORT as an SMD pad at its reference plane (number = PORT Num), the pad
  lying on the line end (width = line width, length PortPad),
* every MVIA as a plated through-hole pad "GND" (drill D, pad Pad),
* chip R/L/C land patterns as SMD pads numbered "<ref>.<pin>" (e.g. R1.1;
  user decision 2026-11-28: no separate part footprint; no symbol pin),
* one KiCad net-tie group (`net_tie_pad_groups`) per copper island with all
  pads on it. KiCad treats footprint copper graphics touching a pad as a short
  unless the pad is in a net-tie group, and does not count them as a connection
  (so same-numbered pads on one island would show as unconnected); with one
  group per island the copper joins P1-line-P2, a stub shorted to GND, or a
  part pad, with 0 DRC violations (checked with kicad-cli pcb drc, M9).
  Islands that share a pad number (several GND vias, e.g. interdigital
  resonators) form one group, and the footprint declares duplicate pad numbers
  as jumpers, so the GND pads count as one net (M12).

The matching symbol has one passive pin per port ("1", "2", ...) and "GND"
when there are vias; its Footprint field points to `<lib>:<name>`.
Coordinates: KiCad mm, y down; the footprint origin is PORT 1's reference plane.
"""
from __future__ import annotations

import math
import uuid
from dataclasses import dataclass, field
from pathlib import Path

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import split, unary_union

from ..design import Design
from ..elements import REGISTRY, Category
from .placer import Layout
from .preview import _polys

MM = 1e3
FMT_FP = 20260206          # KiCad 10 footprint format (as the 10.0 standard library; needs KiCad >= 10)
FMT_SYM = 20231120


@dataclass
class FootprintOptions:
    name: str | None = None                 # footprint / symbol name (default: design name)
    lib: str | None = None                  # library nickname (default: name)
    port_pad_length: float = 0.5e-3         # m, along the line; capped at the line width
    courtyard: float = 0.25e-3              # m, courtyard clearance around the copper
    mask_open: bool = True                  # solder mask opened over the RF copper (exposed, as simulated)
    reference: str = "RF"                   # symbol reference prefix


@dataclass
class PadInfo:
    number: str
    kind: str                               # "port" | "via" | "part"
    x: float                                # mm, KiCad coordinates
    y: float
    desc: str = ""


@dataclass
class ExportResult:
    footprint: Path
    symbol: Path
    parts_csv: Path | None
    pads: list[PadInfo] = field(default_factory=list)
    net_ties: list[list[str]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _q(s: str) -> str:
    return '"' + str(s).replace("\\", "\\\\").replace('"', '\\"') + '"'


def _n(v: float) -> str:
    """mm number, trimmed."""
    s = f"{v:.6f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def _kc(x: float, y: float) -> tuple[float, float]:
    """Layout (m, y up) -> KiCad (mm, y down)."""
    return x * MM, -y * MM


def _no_holes(poly: Polygon) -> list[Polygon]:
    """fp_poly has no holes: split a holed polygon through each hole (rarely needed:
    element polygons are simple)."""
    if not poly.interiors:
        return [poly]
    h = Polygon(poly.interiors[0])
    cx = h.centroid.x
    x0, y0, x1, y1 = poly.bounds
    parts = split(poly, LineString([(cx, y0 - 1), (cx, y1 + 1)]))
    return [q for g in parts.geoms for q in _no_holes(g)]


class _Uuid:
    def __init__(self, key: str):
        self.key, self.k = key, 0

    def __call__(self) -> str:
        self.k += 1
        return str(uuid.uuid5(uuid.NAMESPACE_URL, f"gem/fp/{self.key}/{self.k}"))


TOUCH = 1e-8      # m: copper closer than this counts as connected (placement round-off)


def _islands(layout: Layout) -> list[Polygon]:
    """Copper islands; with a stackup per layer (each island gets a `.layer` lookup via _ISL_LAYER)."""
    _ISL_LAYER.clear()
    by_layer: dict[int, list] = {}
    for pe in layout.elements:
        for k, p in enumerate(pe.geom.polygons):
            by_layer.setdefault(pe.geom.layer_of(k) or 1, []).append(p.buffer(TOUCH, join_style=2))
    out = []
    for lay, polys in sorted(by_layer.items()):
        u = unary_union(polys)
        for g in (list(u.geoms) if hasattr(u, "geoms") else [u]):
            _ISL_LAYER[len(out)] = lay
            out.append(g)
    return out


_ISL_LAYER: dict[int, int] = {}


def _which(islands: list[Polygon], x: float, y: float, layer: int | None = None) -> int | None:
    pt = Point(x, y)
    d = [isl.distance(pt) if layer is None or _ISL_LAYER.get(i, 1) == (layer or 1) else 1.0
         for i, isl in enumerate(islands)]
    k = min(range(len(d)), key=d.__getitem__) if d else None
    return k if k is not None and d[k] < 1e-7 else None


def export_kicad(layout: Layout, design: Design, out_dir: Path, opts: FootprintOptions | None = None) -> ExportResult:
    """Write <out_dir>/<lib>.pretty/<name>.kicad_mod, <out_dir>/<lib>.kicad_sym and (with chip
    parts) <out_dir>/<name>_parts.csv."""
    opts = opts or FootprintOptions()
    name = opts.name or layout.name
    lib = opts.lib or name
    uid = _Uuid(name)
    els = {e.ref: e for e in design.elements}
    islands = _islands(layout)
    notes: list[str] = []

    pads: list[PadInfo] = []
    items: list[str] = []
    groups: dict[int, set[str]] = {k: set() for k in range(len(islands))}

    # ---- copper polygons (not the pads of chip parts / vias: those are pads)
    stk = layout.stackup
    for pe in layout.elements:
        cls = REGISTRY[pe.type]
        if cls.category is not Category.PHYSICAL or pe.type == "MVIA":
            continue
        for kpoly, poly in enumerate(pe.geom.polygons):
            lay = pe.geom.layer_of(kpoly) or 1
            cu = stk.kicad_name(lay) if stk is not None else "F.Cu"
            mask = {"F.Cu": "F.Mask", "B.Cu": "B.Mask"}.get(cu)
            for q in _no_holes(poly):
                pts = " ".join(f"(xy {_n(a)} {_n(b)})" for a, b in (_kc(x, y) for x, y in q.exterior.coords[:-1]))
                layers = (cu, mask) if opts.mask_open and mask else (cu,)
                for layer in layers:          # F.Mask graphics = solder-mask openings
                    items.append(f"\t(fp_poly\n\t\t(pts {pts})\n\t\t(stroke (width 0) (type solid))\n\t\t(fill yes)\n"
                                 f"\t\t(layer \"{layer}\")\n\t\t(uuid {_q(uid())})\n\t)")

    # ---- bottom copper (B.Cu) and, on an open board with ground (antennas, spec §8.8), the ground plane
    ground = (design.em_setup.ground or "plane").lower()
    bottom = list(_polys(layout.bottom))
    board = None
    if ground in ("board", "none"):
        from ..em.openboard import board_rect
        rect_mm, _ = board_rect(design, layout)
        if rect_mm is not None:
            board = tuple(v / MM for v in rect_mm)
            if ground == "board":
                bx0, by0, bx1, by1 = board
                bottom.append(Polygon([(bx0, by0), (bx1, by0), (bx1, by1), (bx0, by1)]))
    for poly in bottom:
        for q in _no_holes(poly):
            pts = " ".join(f"(xy {_n(a)} {_n(b)})" for a, b in (_kc(x, y) for x, y in q.exterior.coords[:-1]))
            items.append(f"\t(fp_poly\n\t\t(pts {pts})\n\t\t(stroke (width 0) (type solid))\n\t\t(fill yes)\n"
                         f"\t\t(layer \"B.Cu\")\n\t\t(uuid {_q(uid())})\n\t)")
    if board is not None:              # board (dielectric) extent of the EM model: drawing layer
        (ax, ay), (bx2, by2) = _kc(board[0], board[3]), _kc(board[2], board[1])
        items.append(_rect(ax, ay, bx2, by2, "Dwgs.User", 0.1, uid))
        items.append(_text("board extent (EM model)", ax + 0.5, ay + 1.0, "Dwgs.User", uid, size=0.8))

    # ---- port pads
    for p in sorted(layout.ports, key=lambda p: p.number):
        f = p.frame
        w = f.width or 0.0
        if stk is not None and f.layer not in (None, 1, stk.n):
            notes.append(f"{p.ref}: on inner layer {stk.kicad_name(f.layer)} - no pad (SMD pads are outer-layer "
                         f"only); connect the trace end in the PCB")
            continue
        pad_cu = stk.kicad_name(f.layer) if stk is not None and f.layer else "F.Cu"
        if f.kind == "gap" and w and f.axis is not None:     # balanced feed: a pad on each side of the gap
            ln = min(opts.port_pad_length, w)
            ca, sa = math.cos(f.axis), math.sin(f.axis)
            for sign, num in ((1, str(p.number)), (-1, f"{p.number}N")):
                d = sign * (f.gap / 2 + ln / 2)
                x, y = _kc(f.x + ca * d, f.y + sa * d)
                pads.append(PadInfo(num, "port", x, y, f"{p.ref} {'+' if sign > 0 else '-'} (gap feed, Z={p.z0:g} ohm)"))
                items.append(f"\t(pad {_q(num)} smd rect\n\t\t(at {_n(x)} {_n(y)} {_n(math.degrees(f.axis) % 360)})\n"
                             f"\t\t(size {_n(ln * MM)} {_n(w * MM)})\n\t\t(layers \"F.Cu\" \"F.Mask\")\n"
                             f"\t\t(uuid {_q(uid())})\n\t)")
                k = _which(islands, f.x + ca * d, f.y + sa * d)
                if k is not None:
                    groups[k].add(num)
            continue
        if not w or f.heading is None:
            notes.append(f"{p.ref}: no line width/heading at the port, pad skipped")
            continue
        ln = min(opts.port_pad_length, w)
        cx, cy = f.x - math.cos(f.heading) * ln / 2, f.y - math.sin(f.heading) * ln / 2
        x, y = _kc(cx, cy)
        ang = math.degrees(f.heading) % 360
        num = str(p.number)
        pads.append(PadInfo(num, "port", x, y, f"{p.ref} (Z={p.z0:g} ohm)"))
        pad_mask = "B.Mask" if pad_cu == "B.Cu" else "F.Mask"
        items.append(f"\t(pad {_q(num)} smd rect\n\t\t(at {_n(x)} {_n(y)} {_n(ang)})\n"
                     f"\t\t(size {_n(ln * MM)} {_n(w * MM)})\n\t\t(layers \"{pad_cu}\" \"{pad_mask}\")\n"
                     f"\t\t(uuid {_q(uid())})\n\t)")
        k = _which(islands, f.x, f.y, f.layer)
        if k is not None:
            groups[k].add(num)

    # ---- vias
    for v in layout.vias:
        x, y = _kc(v.x, v.y)
        pads.append(PadInfo("GND", "via", x, y, f"via D={v.drill * MM:g} mm"))
        items.append(f"\t(pad \"GND\" thru_hole circle\n\t\t(at {_n(x)} {_n(y)})\n\t\t(size {_n(v.pad * MM)} "
                     f"{_n(v.pad * MM)})\n\t\t(drill {_n(v.drill * MM)})\n\t\t(layers \"*.Cu\" \"*.Mask\")\n"
                     f"\t\t(remove_unused_layers no)\n\t\t(uuid {_q(uid())})\n\t)")
        k = _which(islands, v.x, v.y)
        if k is not None:
            groups[k].add("GND")

    # ---- stackup vias: plated through-hole pads (signal: named after the via, joins its two layers'
    # islands; ground: GND)
    for pe in layout.elements:
        for v in pe.geom.layer_vias:
            x, y = _kc(v.x, v.y)
            num = "GND" if v.ground else pe.ref
            pads.append(PadInfo(num, "via", x, y, f"{pe.ref} D={v.drill * MM:g} mm"))
            items.append(f"\t(pad {_q(num)} thru_hole circle\n\t\t(at {_n(x)} {_n(y)})\n\t\t(size {_n(v.pad * MM)} "
                         f"{_n(v.pad * MM)})\n\t\t(drill {_n(v.drill * MM)})\n\t\t(layers \"*.Cu\" \"*.Mask\")\n"
                         f"\t\t(remove_unused_layers yes)\n\t\t(uuid {_q(uid())})\n\t)")
            for lay in {v.a, v.b}:
                k = _which(islands, v.x, v.y, lay)
                if k is not None:
                    groups[k].add(num)
            if not v.ground:
                notes.append(f"{pe.ref}: keep anti-pads of {v.antipad * MM:g} mm in the ground planes the via crosses")

    # ---- chip parts: land pattern pads, numbered by island
    parts = []
    for pe in layout.elements:
        cls = REGISTRY[pe.type]
        if cls.category is Category.PHYSICAL or not pe.geom.polygons:
            continue
        e = els[pe.ref]
        nums = []
        pin_names = [sorted(pp)[0] for pp in (pe.geom.polygon_pins or [])] or [str(i + 1) for i in range(len(pe.geom.polygons))]
        for poly, pin in zip(pe.geom.polygons, pin_names):
            c = poly.centroid
            k = _which(islands, c.x, c.y)
            num = f"{pe.ref}.{pin}"
            nums.append(num)
            # pad size from the local (unrotated) rectangle: rotate back by the element angle
            ca, sa = math.cos(-pe.angle), math.sin(-pe.angle)
            loc = [(ca * (x - c.x) - sa * (y - c.y), sa * (x - c.x) + ca * (y - c.y)) for x, y in poly.exterior.coords]
            sx = max(p[0] for p in loc) - min(p[0] for p in loc)
            sy = max(p[1] for p in loc) - min(p[1] for p in loc)
            x, y = _kc(c.x, c.y)
            pads.append(PadInfo(num, "part", x, y, f"{pe.ref} pad"))
            items.append(f"\t(pad {_q(num)} smd rect\n\t\t(at {_n(x)} {_n(y)} {_n(math.degrees(pe.angle) % 360)})\n"
                         f"\t\t(size {_n(sx * MM)} {_n(sy * MM)})\n\t\t(layers \"F.Cu\" \"F.Paste\" \"F.Mask\")\n"
                         f"\t\t(uuid {_q(uid())})\n\t)")
            if k is not None:
                groups[k].add(num)
        body = pe.geom.lumped[0].box if pe.geom.lumped else None
        bx, by = (body.centroid.x, body.centroid.y) if body is not None else (pe.x, pe.y)
        x, y = _kc(bx, by)
        val = _part_value(e)
        parts.append((pe.ref, pe.type, val, e.params.get("Pkg", ""), x, y, math.degrees(pe.angle) % 360, nums))
        if body is not None:      # fab outline + reference of the part
            pts = " ".join(f"(xy {_n(a)} {_n(b)})" for a, b in (_kc(px, py) for px, py in body.exterior.coords[:-1]))
            items.append(f"\t(fp_poly\n\t\t(pts {pts})\n\t\t(stroke (width 0.1) (type solid))\n\t\t(fill no)\n"
                         f"\t\t(layer \"F.Fab\")\n\t\t(uuid {_q(uid())})\n\t)")
            items.append(_text(f"{pe.ref} {val}", x, y - 1.0, "F.Fab", uid, size=0.6))

    # islands sharing a pad number (several GND vias) form one group: KiCad allows a pad number
    # in one net-tie group only
    merged: list[set[str]] = []
    for g in (g for g in groups.values() if g):
        hit = [m for m in merged if m & g]
        for m in hit:
            merged.remove(m)
            g = g | m
        merged.append(set(g))
    ties = [sorted(g, key=_pad_key) for g in merged]

    # ---- fab / courtyard / port labels
    allg = unary_union(islands + [Point(v.x, v.y).buffer(v.pad / 2) for v in layout.vias]) if islands else None
    if allg is not None:
        x0, y0, x1, y1 = allg.bounds
        c = opts.courtyard
        (ax, ay), (bx2, by2) = _kc(x0 - c, y1 + c), _kc(x1 + c, y0 - c)
        items.append(_rect(ax, ay, bx2, by2, "F.CrtYd", 0.05, uid))
        (ax, ay), (bx2, by2) = _kc(x0, y1), _kc(x1, y0)
        items.append(_rect(ax, ay, bx2, by2, "F.Fab", 0.1, uid))
        top, bottom = ay, by2
    else:
        top, bottom = -1.0, 1.0
    for p in layout.ports:
        x, y = _kc(p.frame.x + math.cos(p.frame.heading or 0) * 1e-3, p.frame.y + math.sin(p.frame.heading or 0) * 1e-3)
        items.append(_text(f"P{p.number}", x, y, "F.Fab", uid, size=0.8))

    sub = layout.substrate
    descr = (f"GEM RF layout '{layout.name}': {sub.kind} Er={sub.er:g}, H={sub.h * MM:g} mm, T={sub.t * 1e6:g} um, "
             f"TanD={sub.tand:g}. Solder mask {'open over' if opts.mask_open else 'covering'} the RF copper. Pads: ports {', '.join(str(p.number) for p in sorted(layout.ports, key=lambda p: p.number))}"
             + (", GND vias" if layout.vias else "")
             + (f"; parts {', '.join(f'{r} {v}' for r, _, v, *_ in parts)}" if parts else "")
             + (". Antenna on an open board: the B.Cu ground plane is part of the footprint; Dwgs.User shows the "
                "simulated board extent" if ground == "board" else
                ". Antenna on an open board without ground plane: keep copper and ground pours away (Dwgs.User: "
                "simulated board extent)" if ground == "none" else ". Needs a ground plane under the whole footprint."))
    attr = "through_hole" if layout.vias else "smd"
    head = [f"(footprint {_q(name)}",
            f"\t(version {FMT_FP})", "\t(generator \"gem\")", "\t(generator_version \"M9\")", "\t(layer \"F.Cu\")",
            f"\t(descr {_q(descr)})", "\t(tags \"RF microstrip GEM\")",
            _prop("Reference", "REF**", 0, top - 1.5, "F.SilkS", uid),
            _prop("Value", name, 0, bottom + 1.5, "F.Fab", uid),
            _prop("Datasheet", "", 0, 0, "F.Fab", uid, hide=True),
            _prop("Description", descr, 0, 0, "F.Fab", uid, hide=True),
            f"\t(attr {attr} exclude_from_pos_files)"]
    if ties:
        head.append("\t(net_tie_pad_groups " + " ".join(_q(", ".join(t)) for t in ties) + ")")
    # several GND via pads: one net, joined by the ground plane (KiCad: duplicate pad numbers are jumpers)
    head.append(f"\t(duplicate_pad_numbers_are_jumpers {'yes' if len(layout.vias) > 1 else 'no'})")
    text = "\n".join(head + items + ["\t(embedded_fonts no)", ")"]) + "\n"

    out_dir = Path(out_dir)
    fp_dir = out_dir / f"{lib}.pretty"
    fp_dir.mkdir(parents=True, exist_ok=True)
    fp_path = fp_dir / f"{name}.kicad_mod"
    fp_path.write_text(text)

    sym_path = out_dir / f"{lib}.kicad_sym"
    sym_path.write_text(_symbol(name, lib, layout, opts, parts, descr))
    csv = None
    if parts:
        csv = out_dir / f"{name}_parts.csv"
        rows = ["ref,type,value,package,x_mm,y_mm,rotation_deg,pads"]
        rows += [f"{r},{t},{v},{pk},{_n(x)},{_n(y)},{_n(a)},{'/'.join(n)}" for r, t, v, pk, x, y, a, n in parts]
        csv.write_text("\n".join(rows) + "\n")
        notes.append(f"{len(parts)} chip part(s) are pads of the footprint (no separate part footprint); "
                     f"positions relative to the footprint origin in {csv.name}")
    return ExportResult(fp_path, sym_path, csv, pads, ties, notes)


def _pad_key(s: str):
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def _part_value(e) -> str:
    """'100R', '10nH', '1pF' style value of a chip part."""
    for key, unit in (("R", "Ohm"), ("L", "H"), ("C", "F")):
        v = e.params.get(key)
        if v is not None:
            for f, pre in ((1e9, "G"), (1e6, "M"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "u"), (1e-9, "n"), (1e-12, "p"), (1e-15, "f")):
                if abs(v) >= f * 0.999:
                    return f"{v / f:.4g}{pre}{unit}"
            return f"{v:g}{unit}"
    return ""


def _prop(key, value, x, y, layer, uid, hide=False) -> str:
    h = "\n\t\t(hide yes)" if hide else ""
    return (f"\t(property {_q(key)} {_q(value)}\n\t\t(at {_n(x)} {_n(y)} 0)\n\t\t(layer {_q(layer)}){h}\n"
            f"\t\t(uuid {_q(uid())})\n\t\t(effects (font (size 1 1) (thickness 0.15)))\n\t)")


def _text(s, x, y, layer, uid, size=1.0) -> str:
    return (f"\t(fp_text user {_q(s)}\n\t\t(at {_n(x)} {_n(y)} 0)\n\t\t(layer {_q(layer)})\n"
            f"\t\t(uuid {_q(uid())})\n\t\t(effects (font (size {_n(size)} {_n(size)}) (thickness {_n(size * 0.15)})))\n\t)")


def _rect(x0, y0, x1, y1, layer, width, uid) -> str:
    return (f"\t(fp_rect\n\t\t(start {_n(x0)} {_n(y0)})\n\t\t(end {_n(x1)} {_n(y1)})\n"
            f"\t\t(stroke (width {_n(width)}) (type solid))\n\t\t(fill no)\n\t\t(layer {_q(layer)})\n"
            f"\t\t(uuid {_q(uid())})\n\t)")


def _symbol(name, lib, layout, opts, parts, descr) -> str:
    """One symbol: passive pins per port (left: port 1, right: the others), GND at the bottom."""
    ports = sorted(layout.ports, key=lambda p: p.number)
    left, right = ports[:1], ports[1:]
    rows = max(len(left), len(right), 1)
    half_h = 2.54 * (rows + 1) / 2 + 1.27
    width = max(10.16, 1.27 * len(name) + 2.54)
    half_w = 2.54 * math.ceil(width / 2 / 2.54)
    pins = []

    def ypos(i, n):
        return 2.54 * ((n - 1) / 2 - i)
    for i, p in enumerate(left):
        pins.append(_pin(str(p.number), f"P{p.number}", -half_w - 2.54, _snap(ypos(i, len(left))), 0))
        if p.frame.kind == "gap":           # balanced feed: second terminal below
            pins.append(_pin(f"{p.number}N", f"P{p.number}-", -half_w - 2.54, _snap(ypos(i, len(left))) - 2.54, 0))
    for i, p in enumerate(right):
        pins.append(_pin(str(p.number), f"P{p.number}", half_w + 2.54, _snap(ypos(i, len(right))), 180))
    gnd = bool(layout.vias)
    if gnd:
        half_h = max(5.08, 2.54 * math.ceil(half_h / 2.54))
        pins.append(_pin("GND", "GND", 0, -half_h - 2.54, 90))
    half_h = 2.54 * math.ceil(half_h / 2.54)
    in_bom = "yes" if parts else "no"
    part_list = "; ".join(f"{r}={v} {pk}".strip() for r, _, v, pk, *_ in parts)
    f = "(effects (font (size 1.27 1.27)) hide)"
    props = [f"    (property \"Reference\" {_q(opts.reference)} (at 0 {_n(half_h + 1.27)} 0) (effects (font (size 1.27 1.27))))",
             f"    (property \"Value\" {_q(name)} (at 0 {_n(-half_h - 1.27 - (3.81 if gnd else 0))} 0) (effects (font (size 1.27 1.27))))",
             f"    (property \"Footprint\" {_q(f'{lib}:{name}')} (at 0 0 0) {f})",
             "    (property \"Datasheet\" \"\" (at 0 0 0) " + f + ")",
             f"    (property \"Description\" {_q(descr)} (at 0 0 0) {f})"]
    if parts:
        props.append(f"    (property \"Parts\" {_q(part_list)} (at 0 0 0) {f})")
    return (f"(kicad_symbol_lib (version {FMT_SYM}) (generator \"gem\")\n"
            f"  (symbol {_q(name)} (pin_numbers hide) (exclude_from_sim yes) (in_bom {in_bom}) (on_board yes)\n"
            + "\n".join(props) + "\n"
            f"    (symbol {_q(name + '_0_1')}\n"
            f"      (rectangle (start {_n(-half_w)} {_n(half_h)}) (end {_n(half_w)} {_n(-half_h)}) "
            f"(stroke (width 0.254) (type default)) (fill (type background)))\n"
            f"      (text {_q(name)} (at 0 {_n(1.27 if gnd else 0)} 0) (effects (font (size 1.27 1.27))))\n    )\n"
            f"    (symbol {_q(name + '_1_1')}\n" + "\n".join(pins) + "\n    )\n  )\n)\n")


def _snap(v: float) -> float:
    return round(v / 2.54) * 2.54


def _pin(num, pname, x, y, ang) -> str:
    return (f"      (pin passive line (at {_n(x)} {_n(y)} {ang}) (length 2.54) "
            f"(name {_q(pname)} (effects (font (size 1.27 1.27)))) (number {_q(num)} (effects (font (size 1.27 1.27)))))")

"""Netlist -> layout placement (spec §7).

Starting at PORT 1 (reference plane at the origin, signal travelling +x),
elements are placed breadth-first: a neighbour is rotated/translated so its
pin sits on the already placed pin with opposite heading. Reaching an
already placed element must close within POS_TOL / ANG_TOL.
"""
from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass, field

from shapely import set_precision, unary_union
from shapely.geometry.base import BaseGeometry

from ..design import Design, Substrate
from ..diagnostics import Diagnostic, error, info, warning
from ..elements import REGISTRY, Category, ParamError
from .geometry import LocalGeometry, PinFrame, Via, angle_diff, wrap

POS_TOL = 1e-6                    # m   (1 µm)
ANG_TOL = math.radians(0.01)      # rad (0.01°)
GRID = 1e-9                       # m, precision grid for the copper union


@dataclass
class PlacedElement:
    ref: str
    type: str
    x: float
    y: float
    angle: float                  # rad
    geom: LocalGeometry           # in board coordinates


@dataclass
class PortFrame:
    number: int
    ref: str
    z0: float
    frame: PinFrame               # heading points away from the structure


@dataclass
class Layout:
    name: str
    substrate: Substrate
    elements: list[PlacedElement] = field(default_factory=list)
    ports: list[PortFrame] = field(default_factory=list)
    copper: BaseGeometry | None = None
    vias: list[Via] = field(default_factory=list)
    bottom: BaseGeometry | None = None      # bottom-layer copper drawn by elements (B.Cu, spec §6.6)
    layers: dict[int, BaseGeometry] = field(default_factory=dict)   # copper per stackup layer (M19), 1 = top
    layer_vias: list = field(default_factory=list)                  # stackup vias (LayerVia, layers resolved)

    @property
    def stackup(self):
        return getattr(self.substrate, "stackup", None)
    @property
    def bbox(self) -> tuple[float, float, float, float]:
        xs, ys = [], []
        for g in (self.copper, self.bottom, *self.layers.values()):
            if g is not None and not g.is_empty:
                x0, y0, x1, y1 = g.bounds
                xs += [x0, x1]
                ys += [y0, y1]
        for p in self.ports:
            xs.append(p.frame.x)
            ys.append(p.frame.y)
        return min(xs), min(ys), max(xs), max(ys)


def place(design: Design, closures: list | None = None) -> tuple[Layout | None, list[Diagnostic]]:
    """Place the design. With a `closures` list, loop mismatches are appended to it as
    (ref, pin, nref, npin, dx, dy, angle_error) instead of being errors (synthesis tools solve
    their free lengths against them)."""
    diags: list[Diagnostic] = []
    els = {e.ref: e for e in design.elements}
    others = [e for e in design.elements if not REGISTRY[e.type].has_layout(e.params)]
    if others:
        names = ", ".join(f"{e.ref} ({e.type})" for e in others)
        return None, [error(None, f"layout not possible, circuit-only elements present: {names}")]
    for net in design.nets.values():
        laid = [n for n in net.nodes if n[0] in els]
        if net.is_ground and laid:
            return None, [error(r, f"pin {p} is on ground net '{net.name}': in the layout, ground is "
                                   f"reached through MVIA") for r, p in laid]
        if len(laid) > 2:
            refs = ", ".join(f"{r}.{p}" for r, p in laid)
            return None, [error(None, f"net '{net.name}' joins {len(laid)} pins ({refs}); in the layout "
                                      f"every junction needs MTEE/MCROSS")]
    for e in design.elements:              # balanced gap feeds take a PORT only (spec §6.6)
        cls = REGISTRY[e.type]
        for pin in getattr(cls, "gap_pins", ()):
            net = e.pins.get(pin)
            others = [n for n in design.nets[net].nodes if n[0] in els and n != (e.ref, pin)] if net else []
            if others:
                return None, [error(e.ref, f"pin {pin} is a balanced gap feed: connect a PORT to it directly "
                                           f"(found {', '.join(f'{r}.{p}' for r, p in others)})")]
    port1 = next((p for p in design.ports if p.number == 1), None)
    if port1 is None or port1.net is None:
        return None, [error(None, "layout needs a connected PORT with Num=1")]

    local: dict[str, LocalGeometry] = {}
    notes: list[Diagnostic] = []            # remarks of the elements about their EM model
    for e in design.elements:
        try:
            cls_ = REGISTRY[e.type]
            lp = cls_.layout_params(e.params, design, e.subst)
            notes += [info(e.ref, t) for t in lp.get("_notes", ())]
            local[e.ref] = cls_.geometry(lp)
        except ParamError as ex:
            diags.append(error(e.ref, str(ex)))
    if diags:
        return None, diags

    def neighbours(ref: str, pin: str):
        net = els[ref].pins.get(pin)
        if net is None:
            return []
        return [n for n in design.nets[net].nodes if n != (ref, pin) and n[0] in els]

    placed: dict[str, PlacedElement] = {}

    def put(ref: str, pin: str, target: PinFrame) -> None:
        """Place `ref` so that its `pin` meets `target` (target heading = desired pin heading)."""
        lp = local[ref].pins[pin]
        phi = 0.0 if lp.heading is None or target.heading is None else wrap(target.heading - lp.heading)
        c, s = math.cos(phi), math.sin(phi)
        tx = target.x - (c * lp.x - s * lp.y)
        ty = target.y - (s * lp.x + c * lp.y)
        placed[ref] = PlacedElement(ref, els[ref].type, tx, ty, phi, local[ref].transformed(tx, ty, phi))

    # start: element attached to PORT 1, its pin heading back towards the port (-x)
    start = [n for n in design.nets[port1.net].nodes if n[0] in els]
    if len(start) != 1:
        return None, [error(port1.ref, "PORT 1 must connect to exactly one element pin")]
    put(start[0][0], start[0][1], PinFrame(0.0, 0.0, math.pi, None))

    queue = deque([start[0][0]])
    while queue:
        ref = queue.popleft()
        here = placed[ref]
        for pin, pf in here.geom.pins.items():
            for nref, npin in neighbours(ref, pin):
                want_h = None if pf.heading is None else wrap(pf.heading + math.pi)
                if nref not in placed:
                    put(nref, npin, PinFrame(pf.x, pf.y, want_h, None))
                    queue.append(nref)
                    continue
                got = placed[nref].geom.pins[npin]
                dx, dy = got.x - pf.x, got.y - pf.y
                ang_bad = (want_h is not None and got.heading is not None
                           and angle_diff(want_h, got.heading) > ANG_TOL)
                if closures is not None:
                    closures.append((ref, pin, nref, npin, dx, dy,
                                     0.0 if want_h is None or got.heading is None
                                     else angle_diff(want_h, got.heading)))
                    continue
                if math.hypot(dx, dy) > POS_TOL or ang_bad:
                    msg = (f"loop does not close between {ref}.{pin} and {nref}.{npin}: "
                           f"offset ({dx * 1e3:+.4f}, {dy * 1e3:+.4f}) mm")
                    if ang_bad:
                        msg += f", angle error {math.degrees(angle_diff(want_h, got.heading)):.3f}°"
                    msg += " - check arm lengths / bend angles"
                    if not any(d.message == msg for d in diags):
                        diags.append(error(None, msg))

    missing = sorted(set(els) - set(placed))
    if missing:
        diags.append(error(None, f"not connected to PORT 1, cannot be placed: {', '.join(missing)}"))
    if any(d.level == "error" for d in diags):
        return None, diags

    elements = [placed[e.ref] for e in design.elements]
    subst_name = next((e.subst for e in design.elements if e.subst and REGISTRY[e.type].category is Category.PHYSICAL),
                      next((e.subst for e in design.elements if e.subst), None))
    if subst_name is None:
        return None, [error(None, "layout needs an MSUB substrate")]
    subst = design.substrates[subst_name]
    ldiags = _resolve_layers(design, elements, subst)
    if ldiags:
        return None, ldiags
    ports: list[PortFrame] = []
    for p in design.ports:
        nodes = [n for n in design.nets[p.net].nodes if n[0] in els] if p.net else []
        if len(nodes) == 1:
            ports.append(PortFrame(p.number, p.ref, p.z0, placed[nodes[0][0]].geom.pins[nodes[0][1]]))
    polys = [poly for pe in elements for k, poly in enumerate(pe.geom.polygons) if pe.geom.layer_of(k) in (None, 1)]
    copper = set_precision(unary_union(polys), GRID) if polys else None
    by_layer: dict[int, list] = {}
    for pe in elements:
        for k, poly in enumerate(pe.geom.polygons):
            by_layer.setdefault(pe.geom.layer_of(k) or 1, []).append(poly)
    bpolys = [poly for pe in elements for poly in pe.geom.bottom]
    layout_vias = [v for pe in elements for v in pe.geom.layer_vias]
    layout = Layout(design.name, subst, elements, ports, copper,
                    [v for pe in elements for v in pe.geom.vias],
                    set_precision(unary_union(bpolys), GRID) if bpolys else None,
                    {k: set_precision(unary_union(v), GRID) for k, v in sorted(by_layer.items())}, layout_vias)
    diags += _overlaps(design, elements)
    return layout, notes + diags


def _resolve_layers(design: Design, elements: list[PlacedElement], subst) -> list[Diagnostic]:
    """Layer names -> stackup layer numbers (in place); connected pins must share a layer (M19)."""
    from dataclasses import replace
    stk = getattr(subst, "stackup", None)
    diags = []

    def num(ref, name):
        if name is None:
            return 1
        if isinstance(name, int):
            return name
        if stk is None:
            if str(name).strip().lower() in ("l1", "top", "f.cu", "1"):
                return 1
            diags.append(error(ref, f"Layer={name}: inner layers need a STACKUP substrate"))
            return 1
        try:
            return stk.index(name)
        except ValueError as e:
            diags.append(error(ref, f"Layer: {e}"))
            return 1
    for pe in elements:
        g = pe.geom
        if g.layers is not None:
            g.layers = [num(pe.ref, x) for x in g.layers]
        g.pins = {k: replace(v, layer=num(pe.ref, v.layer)) for k, v in g.pins.items()}
        g.layer_vias = [replace(v, a=num(pe.ref, v.a), b=num(pe.ref, v.b)) for v in g.layer_vias]
        if stk is not None:
            for k in range(len(g.polygons)):
                lay = g.layer_of(k) or 1
                if stk.is_plane(lay):
                    diags.append(error(pe.ref, f"L{lay} is a ground plane in the stackup: no traces on it"))
                    break
    if diags:
        return diags
    by_ref = {pe.ref: pe for pe in elements}
    for net in design.nets.values():
        pins = [(r, p) for r, p in net.nodes if r in by_ref and p in by_ref[r].geom.pins]
        lays = {by_ref[r].geom.pins[p].layer for r, p in pins}
        if len(lays) > 1:
            diags.append(error(None, f"net '{net.name}' joins pins on different layers "
                                     f"({', '.join(f'{r}.{p} L{by_ref[r].geom.pins[p].layer}' for r, p in pins)}): "
                                     f"use a via (SVIA) to change layers"))
    return diags


def _conductors(pe: PlacedElement) -> list[set[str]]:
    """Pin groups that are one conductor within an element (gap sides and coupled lines are separate)."""
    g = pe.geom
    if g.polygon_pins is not None:
        return g.polygon_pins
    if pe.type == "MGAP":
        return [{p} for p in g.pins]
    return [set(g.pins)]


def _overlaps(design: Design, elements: list[PlacedElement]) -> list[Diagnostic]:
    """Copper that is not meant to be connected must neither overlap nor touch.

    Each polygon is a conductor piece carrying some pins. Two pieces may touch
    when they share a net or are joined through one conductor of another
    element (e.g. the arms at a tee, both sides of a bend or step).
    """
    els = {e.ref: e for e in design.elements}
    link: dict[str, set[str]] = {}               # net -> nets reachable through one conductor
    for pe in elements:
        for group in _conductors(pe):
            nets = {els[pe.ref].pins.get(p) for p in group} - {None}
            for n in nets:
                link.setdefault(n, set()).update(nets)

    pieces = []                                  # (ref, polygon, nets)
    for pe in elements:
        for k, poly in enumerate(pe.geom.polygons):
            nets = {els[pe.ref].pins.get(p) for p in pe.geom.pins_of(k)} - {None}
            for n in list(nets):
                nets |= link.get(n, set())
            if k in pe.geom.ground_polys:           # ground copper (CPWG side grounds): one ground net
                nets.add("#GND")
            pieces.append((pe.ref, poly, nets, pe.geom.layer_of(k) or 1))
    out, seen = [], set()
    for i, (ra, pa, na, la) in enumerate(pieces):
        for rb, pb, nb, lb in pieces[i + 1:]:
            if ra == rb or na & nb or (ra, rb) in seen or la != lb:
                continue
            if (na == {"#GND"}) != (nb == {"#GND"}) and pa.distance(pb) < 1e-6:   # also nearly touching corners
                sig, gnd = (rb, ra) if na == {"#GND"} else (ra, rb)
                out.append(error(None, f"copper of {sig} is shorted to the ground copper of {gnd}: join different "
                                       f"CPWG widths with a CPWSTEP or CPWTAPER"))
                seen.add((ra, rb))
                continue
            inter = pa.intersection(pb)
            if inter.area > 1e-12:          # > 1 µm²
                out.append(warning(None, f"copper of {ra} and {rb} overlaps ({inter.area * 1e6:.3g} mm²)"))
                seen.add((ra, rb))
            elif pa.distance(pb) < 1e-9:
                out.append(warning(None, f"copper of {ra} and {rb} touches - unintended connection "
                                         f"(check widths and gaps)"))
                seen.add((ra, rb))
    return out

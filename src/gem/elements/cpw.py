"""Grounded coplanar waveguide (CPWG) elements (spec §6.8, M20, D33, D36, D37).

Centre strip W, slots S, side grounds G on the top copper, ground plane below (MSUB: the substrate
ground; STACKUP: the nearest plane below L1). Each element draws its centre conductor, its side
grounds (marked as ground copper) and a via fence tying them to the plane.

Geometry: from centreline segments - signal = buffer W/2, slots = buffer W/2 + S, outer = buffer
W/2 + S + G (flat caps at the reference planes); side grounds = outer - slots. Fence vias (drill FD,
pad FP) at their pitch along the slot edge offset by FE (via centre to slot edge).

Defaults (D36, `layout_params`): G = max(2 (W + 2S), 2 H); Pitch = lambda_g / 20 at the sweep stop
(eps_eff ~ (er + 1) / 2), at most 2 mm, at least 2 FP; FD 0.3 mm, FP 0.5 mm, FE 0.5 mm.

Circuit (D31, D37): lines from the 2D cross-section solver with the drawn side grounds as grounded
conductors (checked against the conformal-mapping CPWG formula); discontinuities from the
EM tables of spec §9.5; without one (idealised model) quasi-static estimates, and the element says so: open end = extension (W + 2S)/4, short end =
extension (W + 2S)/8, series gap = two open ends + Cs, step = its pull-back line, curve = centreline length,
tee = centreline junction of its arms.
"""
from __future__ import annotations

import math

import numpy as np
from shapely import affinity
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

from ..circuit import cross2d as X
from ..circuit import models as cm
from ..layout.geometry import LocalGeometry, PinFrame, Via, rect
from ..stackup import Stackup
from ..units import Kind
from .base import FLIP, SUBST, Category, ElementType, Param, ParamError, register

PI = math.pi
C0 = 299_792_458.0
Z_REF = 50.0
ESTIMATE = "quasi-static estimate (no EM-characterised CPWG table used, D37)"


def _len(name, doc, required=False):
    return Param(name, Kind.LENGTH, required=required, min=0, exclusive_min=True, doc=doc)


FENCE = (Param("G", Kind.LENGTH, min=0, exclusive_min=True, doc="side-ground width (default max(2(W+2S), 2H))"),
         Param("Fence", Kind.INT, default=1, min=0, max=1, doc="via fence on the side grounds"),
         Param("FD", Kind.LENGTH, default=0.3e-3, min=0, exclusive_min=True, doc="fence via drill"),
         Param("FP", Kind.LENGTH, default=0.5e-3, min=0, exclusive_min=True, doc="fence via pad"),
         Param("FE", Kind.LENGTH, default=0.5e-3, min=0, exclusive_min=True, doc="fence via centre to slot edge"),
         Param("Pitch", Kind.LENGTH, min=0, exclusive_min=True, doc="fence pitch (default lambda_g/20 at f_stop)"))


def stackup_of(subst) -> Stackup:
    """The layered medium of a CPWG: a STACKUP as is, an MSUB as one dielectric over a plane."""
    if subst is None:
        raise ParamError("needs a substrate (MSUB or STACKUP)")
    stk = getattr(subst, "stackup", None)
    if stk is not None:
        return stk
    return Stackup([subst.h], [subst.er], [subst.tand], t=subst.t, cond=subst.cond, planes=[2])


def plane_height(subst) -> float:
    stk = getattr(subst, "stackup", None)
    if stk is None:
        return subst.h
    _, below = stk.planes_around(1)
    if below is None:
        raise ParamError("CPWG needs a ground plane below L1 in the STACKUP")
    return stk.z(1) - stk.z(below)


def strips(w: float, s: float, g: float, x0: float = 0.0):
    """Centre strip and its two grounded side grounds (cross2d)."""
    return [X.Strip(1, x0 - w / 2, x0 + w / 2), X.Strip(1, x0 - w / 2 - s - g, x0 - w / 2 - s, True),
            X.Strip(1, x0 + w / 2 + s, x0 + w / 2 + s + g, True)]


def line_zg(freq, subst, w, s, g, lossy=True):
    zp, yp = X.per_unit_length(stackup_of(subst), strips(w, s, g), freq.f, lossy=lossy)
    z, y = zp[:, 0, 0], yp[:, 0, 0]
    return np.sqrt(z / y), np.sqrt(z * y)


def cpw_line(freq, subst, w, s, g, length, name, lossy=True):
    from .stripline import lines_network
    return lines_network(freq, stackup_of(subst), strips(w, s, g), length, name, lossy)


def em_table(ctx, subst, kind: str, *point):
    """(H, parameters | None) of the EM-characterised table (spec §9.5) at `point` (already normalised)."""
    from ..circuit import disc
    if not ctx.hammerstad:
        return plane_height(subst), None
    q, note = disc.lookup("cpw", kind, *point)
    if note:
        ctx.note(f"{ctx.name}: {note}")
    return plane_height(subst), q


def _line_net(freq, zc, gl, name):
    import skrf as rf
    abcd = np.zeros((len(freq.f), 2, 2), dtype=complex)
    abcd[:, 0, 0] = abcd[:, 1, 1] = np.cosh(gl)
    abcd[:, 0, 1], abcd[:, 1, 0] = zc * np.sinh(gl), np.sinh(gl) / zc
    return rf.Network(frequency=freq, s=rf.network.a2s(abcd, Z_REF), z0=Z_REF, name=name)


def default_g(w, s, h) -> float:
    return max(2 * (w + 2 * s), 2 * h)


# ---- geometry helpers ---------------------------------------------------------------------------

def _cpw_shapes(segments, g_of):
    """segments: [(LineString centreline, W, S)] -> (signal, slots, ground) geometries."""
    sig = unary_union([cl.buffer(w / 2, cap_style=2, join_style=2) for cl, w, s in segments])
    slots = unary_union([cl.buffer(w / 2 + s, cap_style=2, join_style=2) for cl, w, s in segments])
    outer = unary_union([cl.buffer(w / 2 + s + g_of(w, s), cap_style=2, join_style=2) for cl, w, s in segments])
    return sig, slots, outer.difference(slots.buffer(CLEAR, join_style=2))


CLEAR = 2e-9               # ground kept this far from the slot region (no numerical point contacts)


def _polys(g):
    if g.is_empty:
        return []
    out = [g] if isinstance(g, Polygon) else [q for q in g.geoms if isinstance(q, Polygon)]
    return [q for q in out if q.area > 1e-14]


def fence_vias(p, slots, ground) -> list[Via]:
    """Vias at pitch along the slot boundary offset by FE, inside the side grounds."""
    if not p.get("Fence", 1):
        return []
    fe, fp, fd, pitch = p["FE"], p["FP"], p["FD"], p["Pitch"]
    path = slots.buffer(fe, join_style=2).boundary
    inside = ground.buffer(-fp / 2 + 1e-9, join_style=2)
    track = path.intersection(inside)
    lines = [track] if isinstance(track, LineString) else [q for q in getattr(track, "geoms", []) if isinstance(q, LineString)]
    out = []
    for ln in lines:
        n = int(math.floor(ln.length / pitch + 0.5))
        if n < 1:
            if ln.length >= fp:
                pt = ln.interpolate(0.5, normalized=True)
                out.append(Via(pt.x, pt.y, fd, fp, fence=True))
            continue
        for k in range(n):
            pt = ln.interpolate((k + 0.5) / n, normalized=True)
            out.append(Via(pt.x, pt.y, fd, fp, fence=True))
    return out


def slots_min(segments) -> float:
    return min(s for _, _, s in segments)


def _behind_pins(pins, size: float):
    """Region behind every pin's reference plane (the element's own side of each plane)."""
    reg = None
    for pf in pins.values():
        if pf.heading is None:
            continue
        hx, hy = math.cos(pf.heading), math.sin(pf.heading)
        nx, ny = -hy, hx
        half = Polygon([(pf.x + nx * size, pf.y + ny * size), (pf.x - nx * size, pf.y - ny * size),
                        (pf.x - nx * size - hx * size, pf.y - ny * size - hy * size),
                        (pf.x + nx * size - hx * size, pf.y + ny * size - hy * size)])
        reg = half if reg is None else reg.intersection(half)
    return reg


def _extended(cl: LineString, e: float, pins) -> LineString:
    """Centreline extended by e along its end tangents at the ends that are pins (the copper is clipped
    at the pin planes after buffering, so strip ends are exactly flush with them, also on curves);
    ends at an internal junction (tee) stay as they are."""
    pts = list(cl.coords)

    def at_pin(pt):
        return any(math.hypot(pt[0] - pf.x, pt[1] - pf.y) < 1e-9 for pf in pins.values())
    (x0, y0), (x1, y1) = pts[0], pts[1]
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    d0, d1 = math.hypot(x1 - x0, y1 - y0), math.hypot(xb - xa, yb - ya)
    head = [(x0 - e * (x1 - x0) / d0, y0 - e * (y1 - y0) / d0)] if at_pin(pts[0]) else []
    tail = [(xb + e * (xb - xa) / d1, yb + e * (yb - ya) / d1)] if at_pin(pts[-1]) else []
    return LineString(head + pts + tail)


def _geom(p, segments, pins, extra_sig=None, extra_ground=None, ground_pins=()):
    g_of = lambda w, s: p["G"]                                                          # noqa: E731
    own = _behind_pins(pins, 1.0)                    # no copper beyond the element's reference planes
    if own is not None:
        segments = [(_extended(cl, w + 2 * s + 2 * p["G"], pins), w, s) for cl, w, s in segments]
    sig, slots, ground = _cpw_shapes(segments, g_of)
    if own is not None:
        sig = sig.intersection(own)
        ground = ground.intersection(own).difference(sig.buffer(CLEAR + slots_min(segments), join_style=2))
        slots = slots.intersection(own)
    if extra_sig is not None:
        sig = sig.union(extra_sig)
    if extra_ground is not None:
        ground = ground.union(extra_ground)
    sigs, grounds = _polys(sig), _polys(ground)
    polys = sigs + grounds
    ppins = [set(pins) for _ in sigs] + [set(ground_pins) for _ in grounds]
    g = LocalGeometry(polys, pins, polygon_pins=ppins)
    g.ground_polys = list(range(len(sigs), len(polys)))
    g.vias = fence_vias(p, slots, ground)
    return g


def _pin(x, y, h, w, s, g):
    return PinFrame(x, y, h, w, kind="cpw", gap=s, ground_w=g)


class _CPW(ElementType):
    category = Category.PHYSICAL
    stackup_aware = True
    thick_metal = True
    ref_prefix = "CW"

    @classmethod
    def layout_params(cls, params, design, subst=None):
        """G and Pitch defaults (D36) from the substrate and the sweep stop; without a design (geometry
        called directly) H = 1.6 mm, Er 4.4, f_stop 6 GHz."""
        p = dict(params)
        if design is None:
            subst = None
        else:
            subst = design.substrates.get(subst or "", next(iter(design.substrates.values()), None))
        f_stop = design.sweep.stop if design is not None else 6e9
        h = plane_height(subst) if subst is not None else 1.6e-3
        w = max(p.get(k, 0) for k in ("W", "W1", "W2", "W3") if k in p)
        s = max(p.get(k, 0) for k in ("S", "S1", "S2", "S3") if k in p)
        if "G" not in p:
            p["G"] = default_g(w, s, h)
        if "Pitch" not in p:
            er = subst.er if subst is not None else 4.4
            lam = C0 / f_stop / math.sqrt((er + 1) / 2)
            p["Pitch"] = min(max(lam / 20, 2 * p.get("FP", 0.5e-3)), 2e-3)
        return p

    @classmethod
    def lossy(cls, ctx) -> bool:
        return ctx.model != "ideal"

    @staticmethod
    def g_for(p, subst, w, s):
        return p.get("G") or default_g(w, s, plane_height(subst))


@register
class CPWLIN(_CPW):
    name = "CPWLIN"
    pins = ("1", "2")
    params = (_len("W", "centre strip", True), _len("S", "slot width", True), _len("L", "length", True)) + FENCE + (SUBST,)
    description = "Grounded coplanar waveguide line (CPWG, via fence)"
    example_value = "W=1.5mm, S=0.3mm, L=20mm"

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w, s, ln, g = p["W"], p["S"], p["L"], p["G"]
        return _geom(p, [(LineString([(0, 0), (ln, 0)]), w, s)],
                     {"1": _pin(0, 0, PI, w, s, g), "2": _pin(ln, 0, 0.0, w, s, g)})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w, s = p["W"], p["S"]
        return cpw_line(freq, subst, w, s, cls.g_for(p, subst, w, s), p["L"], ctx.name, cls.lossy(ctx))


@register
class CPWTAPER(_CPW):
    name = "CPWTAPER"
    pins = ("1", "2")
    params = (_len("W1", "centre strip at pin 1", True), _len("S1", "slot at pin 1", True),
              _len("W2", "centre strip at pin 2", True), _len("S2", "slot at pin 2", True),
              _len("L", "length", True)) + FENCE + (SUBST,)
    description = "CPWG linear taper (centre strip and slots)"
    example_value = "W1=1.5mm, S1=0.3mm, W2=0.6mm, S2=0.2mm, L=5mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w1, s1, w2, s2, ln, g = p["W1"], p["S1"], p["W2"], p["S2"], p["L"], p["G"]
        sig = Polygon([(0, -w1 / 2), (ln, -w2 / 2), (ln, w2 / 2), (0, w1 / 2)])
        a1, a2 = w1 / 2 + s1, w2 / 2 + s2
        top = max(a1, a2) + g
        slots = Polygon([(0, -a1), (ln, -a2), (ln, a2), (0, a1)])
        ground = rect(0, ln, -top, top).difference(slots)
        polys = [sig] + _polys(ground)
        lg = LocalGeometry(polys, {"1": _pin(0, 0, PI, w1, s1, g), "2": _pin(ln, 0, 0.0, w2, s2, g)},
                           polygon_pins=[{"1", "2"}] + [set() for _ in polys[1:]])
        lg.ground_polys = list(range(1, len(polys)))
        lg.vias = fence_vias(p, slots, ground)
        return lg

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        n = 10
        nets = []
        for i in range(n):
            t = (i + 0.5) / n
            w = p["W1"] + (p["W2"] - p["W1"]) * t
            s = p["S1"] + (p["S2"] - p["S1"]) * t
            nets.append(cpw_line(freq, subst, w, s, cls.g_for(p, subst, w, s), p["L"] / n, f"{ctx.name}_{i}",
                                 cls.lossy(ctx)))
        out = nets[0]
        for nn in nets[1:]:
            out = out ** nn
        out.name = ctx.name
        return out


@register
class CPWCURVE(_CPW):
    name = "CPWCURVE"
    pins = ("1", "2")
    params = (_len("W", "centre strip", True), _len("S", "slot width", True),
              Param("Angle", Kind.ANGLE, required=True, min=-180, max=180, doc="signed turn, + = left"),
              _len("Radius", "centreline radius", True)) + FENCE + (SUBST,)
    description = "CPWG curved bend"
    example_value = "W=1.5mm, S=0.3mm, Angle=90, Radius=4mm"

    @classmethod
    def validate(cls, p):
        if p["Angle"] == 0:
            raise ParamError("Angle must not be 0")

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w, s, r, g = p["W"], p["S"], p["Radius"], p["G"]
        th = math.radians(abs(p["Angle"]))
        n = max(16, math.ceil(math.degrees(th) / 3))
        pts = [(r * math.sin(th * i / n), r - r * math.cos(th * i / n)) for i in range(n + 1)]
        end = pts[-1]
        lg = _geom(p, [(LineString(pts), w, s)],
                   {"1": _pin(0, 0, PI, w, s, g), "2": _pin(end[0], end[1], th, w, s, g)})
        return lg if p["Angle"] > 0 else lg.mirrored()

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w, s = p["W"], p["S"]
        h = plane_height(subst)
        _, q = em_table(ctx, subst, "curve", w / h, s / h, p["Radius"] / (w + 2 * s))
        if q:
            z0, g = line_zg(freq, subst, w, s, cls.g_for(p, subst, w, s), cls.lossy(ctx))
            return _line_net(freq, z0 * q[1], g * q[0] * p["Radius"] * math.radians(abs(p["Angle"])), ctx.name)
        ctx.note(f"CPWCURVE: centreline length, {ESTIMATE}")
        return cpw_line(freq, subst, w, s, cls.g_for(p, subst, w, s), p["Radius"] * math.radians(abs(p["Angle"])),
                        ctx.name, cls.lossy(ctx))


@register
class CPWOPEN(_CPW):
    name = "CPWOPEN"
    pins = ("1",)
    params = (_len("W", "centre strip", True), _len("S", "slot width", True),
              Param("SE", Kind.LENGTH, min=0, exclusive_min=True, doc="end slot (default S)")) + FENCE + (SUBST,)
    description = "CPWG open end (centre strip ends, ground wraps around)"
    example_value = "W=1.5mm, S=0.3mm"

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w, s, g = p["W"], p["S"], p["G"]
        se = p.get("SE") or s
        slots = rect(0, se, -(w / 2 + s), w / 2 + s)
        ground = rect(0, se + g, -(w / 2 + s + g), w / 2 + s + g).difference(slots)
        polys = _polys(ground)
        lg = LocalGeometry(polys, {"1": _pin(0, 0, PI, w, s, g)}, polygon_pins=[set() for _ in polys])
        lg.ground_polys = list(range(len(polys)))
        lg.vias = fence_vias(p, slots, ground)
        return lg

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w, s = p["W"], p["S"]
        z0, gm = line_zg(freq, subst, w, s, cls.g_for(p, subst, w, s), cls.lossy(ctx))
        h = plane_height(subst)
        _, q = em_table(ctx, subst, "open", w / h, s / h)
        dl = q[0] * h if q else (w + 2 * s) / 4
        if not q:
            ctx.note(f"CPWOPEN: open-end extension {dl * 1e3:.3f} mm, {ESTIMATE}")
        elif p.get("SE") and abs(p["SE"] / s - 1) > 0.5:
            ctx.note("CPWOPEN: characterised for an end slot equal to S")
        return cm.one_port(freq, z0 / np.tanh(gm * dl), ctx.name)


@register
class CPWSHORT(_CPW):
    name = "CPWSHORT"
    pins = ("1",)
    params = (_len("W", "centre strip", True), _len("S", "slot width", True)) + FENCE + (SUBST,)
    description = "CPWG short end (centre strip joined to the grounds)"
    example_value = "W=1.5mm, S=0.3mm"

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w, s, g = p["W"], p["S"], p["G"]
        wall = rect(0, g, -(w / 2 + s + g), w / 2 + s + g)
        lg = LocalGeometry([wall], {"1": _pin(0, 0, PI, w, s, g)}, polygon_pins=[{"1"}])
        lg.ground_polys = [0]                     # ground copper that also carries pin 1: an intended short
        slots = rect(-1e-6, 0, -(w / 2 + s), w / 2 + s)
        lg.vias = fence_vias(p, slots, wall)
        return lg

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w, s = p["W"], p["S"]
        z0, gm = line_zg(freq, subst, w, s, cls.g_for(p, subst, w, s), cls.lossy(ctx))
        h = plane_height(subst)
        _, q = em_table(ctx, subst, "short", w / h, s / h)
        dl = q[0] * h if q else (w + 2 * s) / 8
        if not q:
            ctx.note(f"CPWSHORT: short-end extension {dl * 1e3:.3f} mm, {ESTIMATE}")
        return cm.one_port(freq, z0 * np.tanh(gm * dl), ctx.name)


@register
class CPWGAP(_CPW):
    name = "CPWGAP"
    pins = ("1", "2")
    params = (_len("W", "centre strip", True), _len("S", "slot width", True),
              _len("Gap", "gap in the centre strip", True)) + FENCE + (SUBST,)
    description = "CPWG series gap in the centre strip"
    example_value = "W=1.5mm, S=0.3mm, Gap=0.3mm"

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w, s, gp, g = p["W"], p["S"], p["Gap"], p["G"]
        _, slots, ground = _cpw_shapes([(LineString([(0, 0), (gp, 0)]), w, s)], lambda w_, s_: g)
        polys = _polys(ground)
        lg = LocalGeometry(polys, {"1": _pin(0, 0, PI, w, s, g), "2": _pin(gp, 0, 0.0, w, s, g)},
                           polygon_pins=[set() for _ in polys])
        lg.ground_polys = list(range(len(polys)))
        lg.vias = fence_vias(p, slots, ground)
        return lg

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        import skrf as rf
        w, s, gp = p["W"], p["S"], p["Gap"]
        z0, gm = line_zg(freq, subst, w, s, cls.g_for(p, subst, w, s), cls.lossy(ctx))
        h = plane_height(subst)
        er = stackup_of(subst).er[0]
        _, q = em_table(ctx, subst, "gap", w / h, s / h, gp / h)
        if q:                                          # Cs scales with the mean permittivity (er + 1) / 2
            from .stripline import _gap_net
            return _gap_net(freq, np.tanh(gm * q[0] * h) / z0,
                            q[1] * 8.8541878e-12 * 4.4 * h * (er + 1) / 5.4, ctx.name)
        zo = z0 / np.tanh(gm * (w + 2 * s) / 4)
        cs = 8.854e-12 * (er + 1) / 2 * w / PI * math.log(1 / math.tanh(PI * gp / (4 * (w + 2 * s))))
        om = 2 * PI * freq.f
        y = np.zeros((len(om), 2, 2), dtype=complex)
        y[:, 0, 0] = y[:, 1, 1] = 1 / zo + 1j * om * cs
        y[:, 0, 1] = y[:, 1, 0] = -1j * om * cs
        ctx.note(f"CPWGAP: Cs {cs * 1e15:.1f} fF, {ESTIMATE}")
        return rf.Network(frequency=freq, s=rf.network.y2s(y, Z_REF), z0=Z_REF, name=ctx.name)


@register
class CPWSTEP(_CPW):
    """Step of centre strip and slot. Where the wide side's ground opening is larger, the narrow side's ground is
    pulled back by its own slot width (D40), so the end face of the wide strip keeps a slot in front of it and
    cannot meet the ground: the element is that piece of narrow strip (length `pullback`), pin 1 at x = 0."""
    name = "CPWSTEP"
    pins = ("1", "2")
    params = (_len("W1", "centre strip at pin 1", True), _len("S1", "slot at pin 1", True),
              _len("W2", "centre strip at pin 2", True), _len("S2", "slot at pin 2", True)) + FENCE + (SUBST,)
    description = "CPWG step (centre strip and slot change)"
    example_value = "W1=1.5mm, S1=0.3mm, W2=0.8mm, S2=0.2mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        g = p["G"]
        ln, wn, sn, op = cls.pullback(p)
        pins = {"1": _pin(0, 0, PI, p["W1"], p["S1"], g), "2": _pin(ln, 0, 0.0, p["W2"], p["S2"], g)}
        if ln == 0:
            return LocalGeometry([], pins)
        if wn / 2 + sn + g <= op:
            raise ParamError(f"side ground G={g * 1e3:.3g} mm too narrow: the grounds of the two sides do not meet "
                             f"(needs more than {(op - wn / 2 - sn) * 1e3:.3g} mm)")
        slots = rect(0, ln, -op, op)
        ground = rect(0, ln, -(op + g), op + g).difference(rect(-ln, 2 * ln, -op - CLEAR, op + CLEAR))
        polys = [rect(0, ln, -wn / 2, wn / 2)] + _polys(ground)
        lg = LocalGeometry(polys, pins, polygon_pins=[{"1", "2"}] + [set() for _ in polys[1:]])
        lg.ground_polys = list(range(1, len(polys)))
        lg.vias = fence_vias(p, slots, ground)
        return lg

    @staticmethod
    def pullback(p):
        """(length, narrow strip W, its slot S, half ground opening over the length)."""
        (wn, sn), (ww, sw) = sorted([(p["W1"], p["S1"]), (p["W2"], p["S2"])])
        op = ww / 2 + sw
        return (sn if ww > wn and op > wn / 2 + sn + 1e-9 else 0.0), wn, sn, op

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w1, w2, sl = p["W1"], p["W2"], (p["S1"] + p["S2"]) / 2
        h = plane_height(subst)
        ln, wn, sn, op = cls.pullback(p)
        _, q = em_table(ctx, subst, "step", w1 / h, w2 / h, sl / h)
        if q:                                          # characterised for S1 = S2 (their mean used otherwise)
            q = (q[0] + (ln / h if w1 < w2 else 0.0), q[1] + (ln / h if w2 < w1 else 0.0))   # table: beyond pull-back
            a, b = [cpw_line(freq, subst, w, s, p.get("G") or default_g(w, s, h), d * h, f"{ctx.name}_{i}", cls.lossy(ctx))
                    if abs(d * h) > 1e-9 else cm.thru(freq, f"{ctx.name}_{i}")
                    for i, (w, s, d) in enumerate(((w1, p["S1"], q[0]), (w2, p["S2"], q[1])))]
            out = a ** b
            out.name = ctx.name
            return out
        ctx.note(f"CPWSTEP: strip between the pulled-back grounds, no step reactance, {ESTIMATE}")
        if ln:
            return cpw_line(freq, subst, wn, op - wn / 2, p.get("G") or default_g(wn, op - wn / 2, h), ln, ctx.name,
                            cls.lossy(ctx))
        return cm.thru(freq, ctx.name)


@register
class CPWTEE(_CPW):
    """T-junction: main line pin 1 (x = 0) to pin 2 (x = 2c), branch pin 3 at (c, Wm/2 + S + G) towards +y
    (Flip: -y); c = W3/2 + S + 2 FE so the side grounds and a fence via fit between the branch slot
    and the main-line reference planes."""
    name = "CPWTEE"
    pins = ("1", "2", "3")
    params = (_len("W1", "main strip at pin 1", True), _len("W2", "main strip at pin 2", True),
              _len("W3", "branch strip", True), _len("S", "slot width", True)) + FENCE + (FLIP, SUBST)
    description = "CPWG T-junction"
    example_value = "W1=1.5mm, W2=1.5mm, W3=1.5mm, S=0.3mm"

    @classmethod
    def pin_width(cls, p, pin):
        return {"1": p["W1"], "2": p["W2"], "3": p["W3"]}[pin]

    @staticmethod
    def dims(p, g=None):
        w1, w2, w3, s = p["W1"], p["W2"], p["W3"], p["S"]
        g = g if g is not None else p["G"]
        c = w3 / 2 + s + 2 * p["FE"]
        wm = max(w1, w2)
        y3 = wm / 2 + s + g
        return w1, w2, w3, s, g, c, wm, y3

    @classmethod
    def geometry(cls, p):
        p = p if "G" in p and "Pitch" in p else cls.layout_params(p, None)
        w1, w2, w3, s, g, c, wm, y3 = cls.dims(p)
        segs = [(LineString([(0, 0), (c, 0)]), w1, s), (LineString([(c, 0), (2 * c, 0)]), w2, s),
                (LineString([(c, 0), (c, y3)]), w3, s)]
        lg = _geom(p, segs, {"1": _pin(0, 0, PI, w1, s, g), "2": _pin(2 * c, 0, 0.0, w2, s, g),
                             "3": _pin(c, y3, PI / 2, w3, s, g)})
        return lg.mirrored() if p.get("Flip") else lg

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        from skrf.circuit import Circuit
        w1, w2, w3, s, g, c, wm, y3 = cls.dims(p, cls.g_for(p, subst, max(p["W1"], p["W2"]), p["S"]))
        at_node, ports = [], []
        h = plane_height(subst)
        wa = (w1 + w2 + w3) / 3
        _, q = em_table(ctx, subst, "tee", wa / h, s / h)
        ex, node = [0.0, 0.0, 0.0], None
        if q:       # the table holds the arms of the default geometry at H = 1 mm (FE 0.5 mm): keep the excess
            u, v = min(max(wa / h, 0.4), 2.0), min(max(s / h, 0.15), 0.6)
            c0, y0 = u / 2 + v + 1.0, u / 2 + v + max(2 * (u + 2 * v), 2.0)
            ex = [(q[0] - c0) * h, (q[1] - c0) * h, (q[2] - y0) * h]
            from ..circuit.disc import EPS0, MU0
            node = q[3] * EPS0 * 4.4 * h * (stackup_of(subst).er[0] + 1) / 5.4, q[4] * MU0 * h
            if max(w1, w2, w3) > 1.3 * min(w1, w2, w3):
                ctx.note("CPWTEE: characterised for equal strip widths; their mean is used")
        for i, (w, ln) in enumerate(((w1, c + ex[0]), (w2, c + ex[1]), (w3, y3 + ex[2])), 1):
            arm = cpw_line(freq, subst, w, s, g, ln, f"{ctx.name}_arm{i}", cls.lossy(ctx))
            at_node.append((arm, 0))
            ports.append([(Circuit.Port(freq, f"{ctx.name}_p{i}", z0=Z_REF), 0), (arm, 1)])
        from .stripline import join
        net = Circuit(ports + join(freq, at_node, node, ctx.name)).network
        net.name = ctx.name
        if not q:
            ctx.note(f"CPWTEE: centreline junction of its arms, {ESTIMATE}")
        return net

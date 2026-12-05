"""Physical microstrip elements (spec §6.2, §6.3): parameters, pins, geometry.

Local frame: pin 1 at origin, signal travels into the element along +x,
+y is to the left of travel. Pin headings point outward from the element.
Circuit models: model sets "ideal" (gem.circuit.models) and "hammerstad"
(gem.circuit.hammerstad), selected by ctx.model (spec §9.1).
"""
from __future__ import annotations

import math
from typing import Any

from shapely.geometry import Polygon

from ..circuit import hammerstad as hm
from ..circuit import models as cm
from ..circuit import radial
from ..layout.geometry import LocalGeometry, PinFrame, Via, circle, rect
from ..units import Kind
from .base import FLIP, SUBST, W, Category, ElementType, Param, ParamError, register

PI = math.pi


class _Physical(ElementType):
    category = Category.PHYSICAL


def _maybe_flip(g: LocalGeometry, params: dict[str, Any]) -> LocalGeometry:
    return g.mirrored() if params.get("Flip") else g


def _range_note(ctx, what: str, u: float, u_rng, er: float | None, er_rng) -> None:
    """Note when a closed-form model is used outside its fitted range."""
    if not u_rng[0] <= u <= u_rng[1]:
        ctx.note(f"{what} model fitted for {u_rng[0]:g} <= W/H <= {u_rng[1]:g}, got {u:.3g}")
    if er is not None and not er_rng[0] <= er <= er_rng[1]:
        ctx.note(f"{what} model fitted for {er_rng[0]:g} <= Er <= {er_rng[1]:g}, got {er:g}")


@register
class MLIN(_Physical):
    name = "MLIN"
    pins = ("1", "2")
    params = (W(), Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True), SUBST)
    ref_prefix = "TL"
    description = "Microstrip line"
    example_value = "W=3.05mm, L=20mm"

    @classmethod
    def geometry(cls, p):
        w, l = p["W"], p["L"]
        return LocalGeometry([rect(0, l, -w / 2, w / 2)],
                             {"1": PinFrame(0, 0, PI, w), "2": PinFrame(l, 0, 0.0, w)})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        return cm.mline(freq, p["W"], p["L"], subst, ctx.name)


def bend_left(w: float, theta: float, miter: float) -> LocalGeometry:
    """Corner of a left turn by theta (0 < theta <= 90 deg, radians).

    Reference planes are perpendicular to each arm through the inner corner
    I, which sits at x = 0 (spec §6.3). Miter removes the fraction `miter`
    of the outer-corner -> inner-corner diagonal, measured from the outer
    corner.
    """
    u = (math.cos(theta), math.sin(theta))          # outgoing direction
    n = (-u[1], u[0])                               # left normal of outgoing arm
    t = w / 2 * math.tan(theta / 2)
    c = w / 2 * (math.sin(theta) - math.tan(theta / 2) * math.cos(theta))   # centreline corner x
    inner = (0.0, w / 2)
    p2 = (c + t * u[0], t * u[1])
    outer2 = (p2[0] - n[0] * w / 2, p2[1] - n[1] * w / 2)
    q = (c - n[0] * w / 2 - t * u[0], -n[1] * w / 2 - t * u[1])            # outer corner
    poly = Polygon([(0.0, -w / 2), q, outer2, inner])
    if miter > 0:
        d = math.dist(q, inner)
        e = ((inner[0] - q[0]) / d, (inner[1] - q[1]) / d)
        cut = (q[0] + e[0] * miter * d, q[1] + e[1] * miter * d)
        big = 10 * w
        # half-plane {p : (p - cut) . e >= 0}
        half = Polygon([(cut[0] - e[1] * big, cut[1] + e[0] * big),
                        (cut[0] + e[1] * big, cut[1] - e[0] * big),
                        (cut[0] + e[1] * big + e[0] * big, cut[1] - e[0] * big + e[1] * big),
                        (cut[0] - e[1] * big + e[0] * big, cut[1] + e[0] * big + e[1] * big)])
        poly = poly.intersection(half)
        if poly.is_empty or poly.area < 1e-15:
            raise ParamError("Miter removes the whole corner")
    return LocalGeometry([poly], {"1": PinFrame(0, 0, PI, w), "2": PinFrame(p2[0], p2[1], theta, w)})


@register
class MBEND(_Physical):
    name = "MBEND"
    pins = ("1", "2")
    params = (W(), Param("Angle", Kind.ANGLE, default=90.0, min=-90, max=90,
                         doc="signed turn, + = left"),
              Param("Miter", Kind.NUMBER, default=0.0, min=0, max=0.95), SUBST)
    ref_prefix = "BN"
    description = "Microstrip bend (square or mitred corner)"
    example_value = "W=3.05mm, Angle=90"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Angle"] == 0:
            raise ParamError("Angle must not be 0")

    @classmethod
    def geometry(cls, p):
        g = bend_left(p["W"], math.radians(abs(p["Angle"])), p["Miter"])
        return g if p["Angle"] > 0 else g.mirrored()

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        th = math.radians(abs(p["Angle"]))
        w = p["W"]
        if ctx.hammerstad:
            if abs(abs(p["Angle"]) - 90) < 1e-9:
                _range_note(ctx, "bend", w / subst.h, (0.2, 6.0), subst.er, (2.36, 10.4))
                if p["Miter"] > 0.7:
                    ctx.note(f"Miter={p['Miter']:g} beyond the mitred-bend fit (about 0.5); model extrapolated")
                return hm.bend90(freq, w, subst, p["Miter"], ctx.name)
            ctx.note(f"no discontinuity model for a {abs(p['Angle']):g} deg bend; using the ideal "
                     f"centreline line")
        # ideal: line along the corner centreline (pin 1 plane -> corner -> pin 2 plane); mitre ignored
        length = w / 2 * (math.sin(th) - math.tan(th / 2) * math.cos(th)) + w / 2 * math.tan(th / 2)
        return cm.mline(freq, w, length, subst, ctx.name)


@register
class MCURVE(_Physical):
    name = "MCURVE"
    pins = ("1", "2")
    params = (W(), Param("Angle", Kind.ANGLE, required=True, min=-180, max=180),
              Param("Radius", Kind.LENGTH, required=True, min=0, exclusive_min=True,
                    doc="centreline radius"), SUBST)
    ref_prefix = "BN"
    description = "Curved microstrip line"
    example_value = "W=3.05mm, Angle=90, Radius=10mm"
    SEG_DEG = 3.0          # polygon segment angle

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Angle"] == 0:
            raise ParamError("Angle must not be 0")
        if p["Radius"] <= p["W"] / 2:
            raise ParamError("Radius must be larger than W/2")

    @classmethod
    def geometry(cls, p):
        w, r, th = p["W"], p["Radius"], math.radians(abs(p["Angle"]))
        n = max(8, math.ceil(math.degrees(th) / cls.SEG_DEG))
        angs = [th * i / n for i in range(n + 1)]
        # left turn: arc centre at (0, r); point at angle a: (r sin a, r - r cos a)
        outer = [((r + w / 2) * math.sin(a), r - (r + w / 2) * math.cos(a)) for a in angs]
        inner = [((r - w / 2) * math.sin(a), r - (r - w / 2) * math.cos(a)) for a in reversed(angs)]
        g = LocalGeometry([Polygon(outer + inner)],
                          {"1": PinFrame(0, 0, PI, w),
                           "2": PinFrame(r * math.sin(th), r - r * math.cos(th), th, w)})
        return g if p["Angle"] > 0 else g.mirrored()

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if ctx.hammerstad:          # EM-characterised equivalent line (M7)
            net, notes = hm.curve(freq, p["W"], p["Radius"], p["Angle"], subst, ctx.name)
            for n in notes:
                ctx.note(n)
            return net
        return cm.mline(freq, p["W"], p["Radius"] * math.radians(abs(p["Angle"])), subst, ctx.name)


@register
class MSTEP(_Physical):
    name = "MSTEP"
    pins = ("1", "2")
    params = (W("W1"), W("W2"),
              Param("Offset", Kind.LENGTH, default=0.0,
                    doc="lateral offset of line 2's centre (+ = left of travel); layout only"), SUBST)
    ref_prefix = "ST"
    description = "Microstrip width step"
    example_value = "W1=3.05mm, W2=1mm"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if abs(p.get("Offset", 0.0)) > (p["W1"] + p["W2"]) / 2 - 1e-9:
            raise ParamError("Offset must leave the two lines overlapping (|Offset| < (W1+W2)/2)")

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def geometry(cls, p):   # zero length: the two lines abut (centre-aligned unless Offset)
        return LocalGeometry([], {"1": PinFrame(0, 0, PI, p["W1"]),
                                  "2": PinFrame(0, p.get("Offset", 0.0), 0.0, p["W2"])})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if p.get("Offset"):
            ctx.note("step offset is not modelled (centre-aligned Gupta step)")
        if ctx.hammerstad:
            r = max(p["W1"], p["W2"]) / min(p["W1"], p["W2"])
            if r > hm.STEP_R_MAX_C:
                ctx.note(f"step width ratio {r:.1f} is outside the Gupta fits (C: 1.5-3.5, L: <= 5); "
                         f"the fits are held at their range ends (approximation, spec §13 Q8)")
            _range_note(ctx, "step", subst and min(p["W1"], p["W2"]) / subst.h, (0.0, 1e9),
                        subst.er if subst else None, (1.0, 10.0))
            return hm.step(freq, p["W1"], p["W2"], subst, ctx.name)
        return cm.thru(freq, ctx.name)       # ideal: impedance step comes from the adjacent lines


@register
class MTAPER(_Physical):
    name = "MTAPER"
    pins = ("1", "2")
    params = (W("W1"), W("W2"), Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True), SUBST)
    ref_prefix = "TP"
    description = "Linear microstrip taper W1 -> W2"
    example_value = "W1=3.02mm, W2=1mm, L=20mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def geometry(cls, p):
        w1, w2, l = p["W1"], p["W2"], p["L"]
        return LocalGeometry([Polygon([(0, -w1 / 2), (l, -w2 / 2), (l, w2 / 2), (0, w1 / 2)])],
                             {"1": PinFrame(0, 0, PI, w1), "2": PinFrame(l, 0, 0.0, w2)})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        return cm.taper(freq, p["W1"], p["W2"], p["L"], subst, ctx.name)


@register
class MRSTUB(_Physical):
    name = "MRSTUB"
    pins = ("1",)
    params = (W("Wi", "feed (input) width"),
              Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True,
                    doc="length from the input edge to the outer arc, along the axis"),
              Param("Angle", Kind.ANGLE, default=60.0, min=0, max=180, exclusive_min=True,
                    doc="sector angle"), SUBST)
    ref_prefix = "RS"
    description = "Microstrip radial stub (sector, fed at its narrow edge)"
    example_value = "Wi=1mm, L=10mm, Angle=60"
    ARC_DEG = 3.0

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Angle"] >= 180:
            raise ParamError("Angle must be below 180")

    @classmethod
    def pin_width(cls, p, pin):
        return p["Wi"]

    @classmethod
    def geometry(cls, p):
        wi, l, th = p["Wi"], p["L"], math.radians(p["Angle"])
        d0 = wi / 2 / math.tan(th / 2)              # apex sits at x = -d0
        ro = d0 + l
        n = max(8, math.ceil(p["Angle"] / cls.ARC_DEG))
        arc = [(-d0 + ro * math.cos(a), ro * math.sin(a))
               for a in (-th / 2 + th * i / n for i in range(n + 1))]
        return LocalGeometry([Polygon([(0, -wi / 2), *arc, (0, wi / 2)])], {"1": PinFrame(0, 0, PI, wi)})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        return radial.radial_stub(freq, p["Wi"], p["L"], math.radians(p["Angle"]), subst, ctx.name)


@register
class MOPEN(_Physical):
    name = "MOPEN"
    pins = ("1",)
    params = (W(), SUBST)
    ref_prefix = "OP"
    description = "Microstrip open end"
    example_value = "W=3.05mm"

    @classmethod
    def geometry(cls, p):   # no copper: the line simply ends here
        return LocalGeometry([], {"1": PinFrame(0, 0, PI, p["W"])})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if ctx.hammerstad:
            return hm.open_end(freq, p["W"], subst, ctx.name)
        return cm.one_port(freq, None, ctx.name)      # ideal open, no end-effect


@register
class MGAP(_Physical):
    name = "MGAP"
    pins = ("1", "2")
    params = (W(), Param("S", Kind.LENGTH, required=True, min=0, exclusive_min=True), SUBST)
    ref_prefix = "GP"
    description = "Microstrip series gap"
    example_value = "W=3.05mm, S=0.2mm"

    @classmethod
    def geometry(cls, p):   # no copper: pins are S apart
        return LocalGeometry([], {"1": PinFrame(0, 0, PI, p["W"]), "2": PinFrame(p["S"], 0, 0.0, p["W"])})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if ctx.hammerstad:
            if not hm.gap_cs_em(p["W"], p["S"], subst)[1]:
                ctx.note("gap outside the EM-characterised range (S/H 0.05-1, W/H 0.3-3, Er 2.2-10); "
                         "Cs extrapolated from the nearest table point")
            return hm.gap(freq, p["W"], p["S"], subst, ctx.name)
        return cm.rf.Network(frequency=freq, s=cm.np.tile(cm.np.eye(2), (len(freq), 1, 1)),
                             z0=cm.Z_REF, name=ctx.name)      # ideal: two opens, no coupling


@register
class MTEE(_Physical):
    name = "MTEE"
    pins = ("1", "2", "3")
    params = (W("W1"), W("W2"), W("W3", "branch width"), FLIP, SUBST)
    ref_prefix = "TE"
    description = "Microstrip T-junction (branch at pin 3, left of 1->2)"
    example_value = "W1=3.05mm, W2=3.05mm, W3=3.05mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W" + pin]

    @classmethod
    def geometry(cls, p):
        w1, w2, w3 = p["W1"], p["W2"], p["W3"]
        wm = max(w1, w2)
        g = LocalGeometry([rect(0, w3, -wm / 2, wm / 2)],
                          {"1": PinFrame(0, 0, PI, w1), "2": PinFrame(w3, 0, 0.0, w2),
                           "3": PinFrame(w3 / 2, wm / 2, PI / 2, w3)})
        return _maybe_flip(g, p)

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        w1, w2, w3 = p["W1"], p["W2"], p["W3"]
        if ctx.hammerstad:
            corr, notes = hm.tee_factors(w1, w2, w3, subst.h)
            for n_ in notes:
                ctx.note(n_)
            return hm.tee(freq, w1, w2, w3, subst, ctx.name, corr)
        wm = max(w1, w2)
        return cm.junction(freq, [(w1, w3 / 2), (w2, w3 / 2), (w3, wm / 2)], subst, ctx.name)


@register
class MCROSS(_Physical):
    name = "MCROSS"
    pins = ("1", "2", "3", "4")
    params = (W("W1"), W("W2"), W("W3"), W("W4"), SUBST)
    ref_prefix = "CR"
    description = "Microstrip cross-junction (pins counter-clockwise W,S,E,N)"
    example_value = "W1=3.05mm, W2=3.05mm, W3=3.05mm, W4=3.05mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W" + pin]

    @classmethod
    def geometry(cls, p):
        wx, wy = max(p["W2"], p["W4"]), max(p["W1"], p["W3"])
        return LocalGeometry([rect(0, wx, -wy / 2, wy / 2)],
                             {"1": PinFrame(0, 0, PI, p["W1"]),
                              "2": PinFrame(wx / 2, -wy / 2, -PI / 2, p["W2"]),
                              "3": PinFrame(wx, 0, 0.0, p["W3"]),
                              "4": PinFrame(wx / 2, wy / 2, PI / 2, p["W4"])})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if ctx.hammerstad:
            ws = (p["W1"], p["W2"], p["W3"], p["W4"])
            _range_note(ctx, "cross", min(ws) / subst.h, (0.3, 3.0), None, None)
            _range_note(ctx, "cross", max(ws) / subst.h, (0.3, 3.0), None, None)
            return hm.cross(freq, ws, subst, ctx.name)
        wx, wy = max(p["W2"], p["W4"]), max(p["W1"], p["W3"])
        return cm.junction(freq, [(p["W1"], wx / 2), (p["W2"], wy / 2), (p["W3"], wx / 2), (p["W4"], wy / 2)],
                           subst, ctx.name)


@register
class MCLIN(_Physical):
    name = "MCLIN"
    pins = ("1", "2", "3", "4")
    params = (W(), Param("S", Kind.LENGTH, required=True, min=0, exclusive_min=True),
              Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True), FLIP, SUBST)
    ref_prefix = "CL"
    description = "Coupled microstrip lines (1-2 line A, 4-3 line B)"
    example_value = "W=2.8mm, S=0.5mm, L=21mm"

    @classmethod
    def geometry(cls, p):
        w, s, l = p["W"], p["S"], p["L"]
        yb = -(w + s)
        g = LocalGeometry([rect(0, l, -w / 2, w / 2), rect(0, l, yb - w / 2, yb + w / 2)],
                          {"1": PinFrame(0, 0, PI, w), "2": PinFrame(l, 0, 0.0, w),
                           "3": PinFrame(l, yb, 0.0, w), "4": PinFrame(0, yb, PI, w)},
                          polygon_pins=[{"1", "2"}, {"3", "4"}])
        return _maybe_flip(g, p)

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        # Flip is layout-only
        return cm.coupled_lines(freq, p["W"], p["S"], p["L"], subst, ctx.name, dispersion=ctx.hammerstad)


@register
class MVIA(_Physical):
    name = "MVIA"
    pins = ("1",)
    params = (Param("D", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="drill diameter"),
              Param("Pad", Kind.LENGTH, min=0, exclusive_min=True, doc="pad diameter, default 2*D"),
              SUBST)
    ref_prefix = "VIA"
    description = "Via hole to ground plane"
    example_value = "D=0.8mm, Pad=1.6mm"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p.get("Pad") is None:
            p["Pad"] = 2 * p["D"]
        if p["Pad"] < p["D"]:
            raise ParamError("Pad must be at least D")

    @classmethod
    def pin_width(cls, p, pin):
        return None  # a via pad accepts any incoming line width

    @classmethod
    def geometry(cls, p):   # pin at pad centre, any heading
        return LocalGeometry([circle(0, 0, p["Pad"] / 2)], {"1": PinFrame(0, 0, None, None)},
                             [Via(0, 0, p["D"], p["Pad"])])


    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        lv = cm.via_inductance(subst.h, p["D"])
        if ctx.hammerstad:          # EM-characterised: current crowding from the line into the via (M13)
            k, notes = hm.via_factors(ctx.attached_widths.get("1"), p["D"], subst.h)
            lv *= k
            for n in notes:
                ctx.note(n)
        return cm.one_port(freq, 2j * math.pi * freq.f * lv, ctx.name)

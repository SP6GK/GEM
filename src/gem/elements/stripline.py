"""Stripline / multi-layer elements (spec §6.7, M19): traces on a layer of a STACKUP.

Geometry is that of the microstrip element of the same shape (SLIN = MLIN, SBEND = MBEND, ...) on
the copper layer `Layer`. Circuit models (D31, D34):

* lines (SLIN, STAPER sections, SCLIN, SXCLIN): the quasi-static 2D cross-section solver
  (gem.circuit.cross2d) on the actual stackup - C, C0, conductor loss (incremental inductance),
  dielectric loss (complex eps) - and the modal multi-conductor line; exact for TEM stripline,
  quasi-static for inhomogeneous layers (no dispersion).
* discontinuities (SOPEN, SGAP, SSTEP, SBEND, SCURVE, STEE, SCROSS): planar-waveguide estimates
  until the EM-characterised stripline tables exist (D34): effective width W_e = C' / (eps0 *
  sum_sides 1 / sum(h/er)) from the solver (parallel-plate model; for a wide symmetric strip
  W_e - W = 2 b ln2 / pi, Altschuler-Oliner), open end = line extension (W_e - W) / 2, gap = the two
  open ends plus a series capacitance, step = ideal at the reference plane, bend / curve = centreline
  line, tee / cross = centreline junction. Each element notes that it is an estimate.
* vias: SVIA (signal via between two layers, through the whole board by default: the stubs beyond
  the signal layers are part of the model) and SVIAG (via from a trace to the ground planes).
"""
from __future__ import annotations

import math

import numpy as np
import skrf as rf

from ..circuit import cross2d as X
from ..circuit import disc
from ..circuit import models as cm
from ..circuit.mtl import abcd_to_s, mtl_abcd
from ..layout.geometry import LayerVia, LocalGeometry, PinFrame, circle, rect
from ..units import Kind
from .base import FLIP, SUBST, W, Category, ElementType, Param, ParamError, register

PI = math.pi
EPS0, MU0, C0 = X.EPS0, X.MU0, X.C0
Z_REF = 50.0
LAYER = Param("Layer", Kind.STRING, required=True, doc="copper layer of the STACKUP (L2, In1.Cu, ...)")
ESTIMATE = "planar-waveguide estimate (EM-characterised stripline table pending, D34)"


def _stk(subst, ref: str):
    stk = getattr(subst, "stackup", None)
    if stk is None:
        raise ParamError("needs a STACKUP substrate (Subst=)")
    return stk


def _layer(p, stk, key="Layer") -> int:
    try:
        k = stk.index(p[key])
    except ValueError as e:
        raise ParamError(f"{key}: {e}") from None
    if stk.is_plane(k):
        raise ParamError(f"{key}={p[key]} is a ground plane")
    return k


def lines_network(freq, stk, strips, length: float, name: str, lossy: bool = True) -> rf.Network:
    """2N-port of N parallel strips (cross2d + modal MTL); pin order per strip (x=0, x=L)."""
    zp, yp = X.per_unit_length(stk, strips, freq.f, lossy=lossy)
    sm = abcd_to_s(*mtl_abcd(zp, yp, length))
    n = sum(not getattr(s, "ground", False) for s in strips)        # grounded strips (CPWG) are not lines
    perm = [k for i in range(n) for k in (i, n + i)]
    return rf.Network(frequency=freq, s=sm[:, perm][:, :, perm], z0=Z_REF, name=name)


def line_zg(freq, stk, layer: int, w: float, lossy: bool = True):
    """(Z0(f), gamma(f)) of one strip."""
    zp, yp = X.per_unit_length(stk, [X.Strip(layer, -w / 2, w / 2)], freq.f, lossy=lossy)
    z, y = zp[:, 0, 0], yp[:, 0, 0]
    return np.sqrt(z / y), np.sqrt(z * y)


def line(freq, stk, layer, w, length, name, lossy=True) -> rf.Network:
    return lines_network(freq, stk, [X.Strip(layer, -w / 2, w / 2)], length, name, lossy)


def effective_width(stk, layer: int, w: float) -> float:
    """Parallel-plate (planar waveguide) width of a strip: C' / (eps0 sum_sides 1 / sum(h / er))."""
    c, _ = X.capacitance(stk, [X.Strip(layer, -w / 2, w / 2)])
    above, below = stk.planes_around(layer)
    inv = 0.0
    for p in (above, below):
        if p is None:
            continue
        ds = stk.dielectric_between(layer, p)
        inv += 1 / sum(stk.h[d] / stk.er[d] for d in ds)
    if inv == 0:
        raise ParamError("no ground plane above or below the layer")
    return float(c[0, 0].real / (EPS0 * inv))


def plane_spacing(stk, layer: int) -> float:
    above, below = stk.planes_around(layer)
    if above and below:
        return stk.z(above) - stk.z(below) - stk.t
    p = above or below
    return 2 * abs(stk.z(p) - stk.z(layer))


def open_dl(stk, layer, w) -> float:
    return max(0.5 * (effective_width(stk, layer, w) - w), 0.0)


def _open_z(freq, stk, layer, w, lossy=True):
    z0, g = line_zg(freq, stk, layer, w, lossy)
    dl = open_dl(stk, layer, w)
    return z0 / np.tanh(g * dl) if dl > 0 else np.full(len(freq.f), 1e15 + 0j)


def em_table(ctx, stk, layer: int, kind: str, ws, *rest):
    """EM-characterised parameters (spec §9.5) of a discontinuity between two ground planes: (b, params) or
    (b, None) where the table does not apply. ws: strip widths (normalised to b here), rest: ratios."""
    above, below = stk.planes_around(layer)
    b = plane_spacing(stk, layer)
    if not (above and below) or not ctx.hammerstad:
        return b, None
    p, note = disc.lookup("sl", kind, *[w / b for w in ws], *rest)
    if note:
        ctx.note(f"{ctx.name}: {note}")
    return b, p


def join(freq, at_node, node, name) -> list:
    """skrf connections joining the arm ends `at_node`: one ideal node, or through the junction (C, M)."""
    if node is None:
        return [at_node]
    from ..circuit.disc import node_y
    n = len(at_node)
    j = rf.Network(frequency=freq, s=rf.network.y2s(node_y(freq.f, n, *node), Z_REF), z0=Z_REF, name=f"{name}_node")
    return [[a, (j, i)] for i, a in enumerate(at_node)]


def arms_net(freq, stk, layer, arms, name, lossy=True, node=None) -> rf.Network:
    """Junction of stripline arms (width, length); lengths may be negative (reference-plane shifts). node =
    (shunt C [F], mutual inductance of adjacent arms [H]) of the junction (spec §9.5); None: ideal."""
    return junction_net(freq, stk, layer, arms, name, lossy, signed=True, node=node)


def table_node(stk, layer, b, c, m) -> tuple[float, float]:
    """(C, M) of a junction from its normalised table values."""
    from ..circuit.disc import EPS0, MU0
    return c * EPS0 * _er(stk, layer) * b, m * MU0 * b


def junction_net(freq, stk, layer, arms, name, lossy=True, signed=False, node=None) -> rf.Network:
    """Node (ideal, or arms_net's `node`) with one stripline arm (width, length) per pin."""
    from skrf.circuit import Circuit
    at_node, ports = [], []
    for i, (w, length) in enumerate(arms, 1):
        arm = line(freq, stk, layer, w, length if signed and abs(length) > 1e-9 else max(length, 1e-9), f"{name}_arm{i}", lossy)
        at_node.append((arm, 0))
        ports.append([(Circuit.Port(freq, f"{name}_p{i}", z0=Z_REF), 0), (arm, 1)])
    net = Circuit(ports + join(freq, at_node, node, name)).network
    net.name = name
    return net


class _Strip(ElementType):
    category = Category.PHYSICAL
    stackup_aware = True
    ref_prefix = "TL"
    base: str = ""                      # microstrip element with the same geometry

    @classmethod
    def geometry(cls, p):
        from . import REGISTRY
        q = {k: v for k, v in p.items() if k != "Layer"}
        return REGISTRY[cls.base].geometry(q).on_layer(p["Layer"])

    @classmethod
    def lossy(cls, ctx) -> bool:
        return ctx.model != "ideal"


def _base_params(base: str, extra=()):
    from . import microstrip  # noqa: F401  (registration order)
    from .base import REGISTRY
    return tuple(q for q in REGISTRY[base].params if q.name != "Subst") + (LAYER,) + tuple(extra) + (SUBST,)


@register
class SLIN(_Strip):
    name, base = "SLIN", "MLIN"
    pins = ("1", "2")
    params = _base_params("MLIN")
    description = "Stripline / inner-layer line (2D field solver)"
    example_value = "W=0.35mm, L=20mm, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        return line(freq, stk, _layer(p, stk), p["W"], p["L"], ctx.name, cls.lossy(ctx))


@register
class STAPER(_Strip):
    name, base = "STAPER", "MTAPER"
    pins = ("1", "2")
    params = _base_params("MTAPER")
    description = "Stripline linear taper"
    example_value = "W1=0.35mm, W2=1mm, L=10mm, Layer=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = _layer(p, stk)
        n = 20
        ws = p["W1"] + (p["W2"] - p["W1"]) * (np.arange(n) + 0.5) / n
        nets = [line(freq, stk, k, float(w), p["L"] / n, f"{ctx.name}_{i}", cls.lossy(ctx)) for i, w in enumerate(ws)]
        out = nets[0]
        for nn in nets[1:]:
            out = out ** nn
        out.name = ctx.name
        return out


@register
class SOPEN(_Strip):
    name, base = "SOPEN", "MOPEN"
    pins = ("1",)
    params = _base_params("MOPEN")
    description = "Stripline open end"
    example_value = "W=0.35mm, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = _layer(p, stk)
        b, q = em_table(ctx, stk, k, "open", [p["W"]])
        if q:
            z0, g = line_zg(freq, stk, k, p["W"], cls.lossy(ctx))
            return cm.one_port(freq, z0 / np.tanh(g * q[0] * b), ctx.name)
        ctx.note(f"SOPEN: open-end extension {open_dl(stk, _layer(p, stk), p['W']) * 1e3:.3f} mm, {ESTIMATE}")
        return cm.one_port(freq, _open_z(freq, stk, _layer(p, stk), p["W"], cls.lossy(ctx)), ctx.name)


@register
class SGAP(_Strip):
    name, base = "SGAP", "MGAP"
    pins = ("1", "2")
    params = _base_params("MGAP")
    description = "Stripline series gap"
    example_value = "W=0.35mm, S=0.2mm, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = _layer(p, stk)
        w, s = p["W"], p["S"]
        b, q = em_table(ctx, stk, k, "gap", [w], s / plane_spacing(stk, k))
        if q:
            z0, g = line_zg(freq, stk, k, w, cls.lossy(ctx))
            return _gap_net(freq, np.tanh(g * q[0] * b) / z0, q[1] * EPS0 * _er(stk, k) * b, ctx.name)
        we = effective_width(stk, k, w)
        er = _er(stk, k)
        cs = 2 * EPS0 * er * we / PI * math.log(1 / math.tanh(PI * s / (2 * b)))
        zo = _open_z(freq, stk, k, w, cls.lossy(ctx))
        ctx.note(f"SGAP: Cs {cs * 1e15:.1f} fF, {ESTIMATE}")
        return _gap_net(freq, 1 / zo, cs, ctx.name)


def _er(stk, k: int) -> float:
    return stk.er[k - 1] if k < stk.n else stk.er[-1]


def _gap_net(freq, yp, cs: float, name: str) -> rf.Network:
    """Pi network: shunt admittance yp on both sides, series capacitance cs."""
    ys = 1j * 2 * PI * freq.f * cs
    y = np.zeros((len(freq.f), 2, 2), dtype=complex)
    y[:, 0, 0] = y[:, 1, 1] = yp + ys
    y[:, 0, 1] = y[:, 1, 0] = -ys
    return rf.Network(frequency=freq, s=rf.network.y2s(y, Z_REF), z0=Z_REF, name=name)


@register
class SSTEP(_Strip):
    name, base = "SSTEP", "MSTEP"
    pins = ("1", "2")
    params = _base_params("MSTEP")
    description = "Stripline width step"
    example_value = "W1=0.35mm, W2=1mm, Layer=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = _layer(p, stk)
        b, q = em_table(ctx, stk, k, "step", [p["W1"], p["W2"]])
        if q:
            return arms_net(freq, stk, k, [(p["W1"], q[0] * b), (p["W2"], q[1] * b)], ctx.name, cls.lossy(ctx))
        ctx.note(f"SSTEP: ideal connection at the step, {ESTIMATE}")
        return cm.thru(freq, ctx.name)


@register
class SBEND(_Strip):
    name, base = "SBEND", "MBEND"
    pins = ("1", "2")
    params = _base_params("MBEND")
    description = "Stripline bend"
    example_value = "W=0.35mm, Angle=90, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        w, th = p["W"], math.radians(abs(p["Angle"]))
        if abs(abs(p["Angle"]) - 90) < 1e-9:
            k = _layer(p, stk)
            b, q = em_table(ctx, stk, k, "bend", [w], p.get("Miter", 0.0))
            if q:                                  # T: series-inductance / shunt-capacitance lengths of the line
                z0, g = line_zg(freq, stk, k, w, cls.lossy(ctx))
                zs, y = z0 * g * q[0] * b / 2, g * q[1] * b / z0
                abcd = np.zeros((len(freq.f), 2, 2), dtype=complex)
                abcd[:, 0, 0] = abcd[:, 1, 1] = 1 + zs * y
                abcd[:, 0, 1], abcd[:, 1, 0] = zs * (2 + zs * y), y
                return rf.Network(frequency=freq, s=rf.network.a2s(abcd, Z_REF), z0=Z_REF, name=ctx.name)
        length = w * math.tan(th / 2)              # centreline through the corner (reference planes at the inner corner)
        ctx.note(f"SBEND: centreline line {length * 1e3:.3f} mm, {ESTIMATE}")
        return line(freq, stk, _layer(p, stk), w, max(length, 1e-9), ctx.name, cls.lossy(ctx))


@register
class SCURVE(_Strip):
    name, base = "SCURVE", "MCURVE"
    pins = ("1", "2")
    params = _base_params("MCURVE")
    description = "Stripline curved bend"
    example_value = "W=0.35mm, Angle=90, Radius=1mm, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        length = p["Radius"] * math.radians(abs(p["Angle"]))
        k = _layer(p, stk)
        b, q = em_table(ctx, stk, k, "curve", [p["W"]], p["Radius"] / p["W"])
        if q:                                      # electrical / centreline length, impedance ratio
            z0, g = line_zg(freq, stk, k, p["W"], cls.lossy(ctx))
            d = q[0] * length
            zc, sh = z0 * q[1], np.sinh(g * d)
            abcd = np.zeros((len(freq.f), 2, 2), dtype=complex)
            abcd[:, 0, 0] = abcd[:, 1, 1] = np.cosh(g * d)
            abcd[:, 0, 1], abcd[:, 1, 0] = zc * sh, sh / zc
            return rf.Network(frequency=freq, s=rf.network.a2s(abcd, Z_REF), z0=Z_REF, name=ctx.name)
        ctx.note(f"SCURVE: centreline length, {ESTIMATE}")
        return line(freq, stk, _layer(p, stk), p["W"], length, ctx.name, cls.lossy(ctx))


@register
class STEE(_Strip):
    name, base = "STEE", "MTEE"
    pins = ("1", "2", "3")
    params = _base_params("MTEE")
    description = "Stripline T-junction"
    example_value = "W1=0.35mm, W2=0.35mm, W3=0.35mm, Layer=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return {"1": p["W1"], "2": p["W2"], "3": p["W3"]}[pin]

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        w1, w2, w3 = p["W1"], p["W2"], p["W3"]
        wm = max(w1, w2)
        k = _layer(p, stk)
        b, q = em_table(ctx, stk, k, "tee", [w1, w2, w3])
        if q:
            return arms_net(freq, stk, k, [(w, d * b) for w, d in zip((w1, w2, w3), q)], ctx.name, cls.lossy(ctx),
                            table_node(stk, k, b, q[3], q[4]))
        ctx.note(f"STEE: centreline junction, {ESTIMATE}")
        return junction_net(freq, stk, _layer(p, stk), [(w1, w3 / 2), (w2, w3 / 2), (w3, wm / 2)], ctx.name,
                            cls.lossy(ctx))


@register
class SCROSS(_Strip):
    name, base = "SCROSS", "MCROSS"
    pins = ("1", "2", "3", "4")
    params = _base_params("MCROSS")
    description = "Stripline cross junction"
    example_value = "W1=0.35mm, W2=0.35mm, W3=0.35mm, W4=0.35mm, Layer=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return p[f"W{pin}"]

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        wx, wy = max(p["W2"], p["W4"]), max(p["W1"], p["W3"])
        k = _layer(p, stk)
        wa, wb = (p["W1"] + p["W3"]) / 2, (p["W2"] + p["W4"]) / 2
        b, q = em_table(ctx, stk, k, "cross", [wa, wb])
        if q:                                      # characterised for W1 = W3, W2 = W4 (means used otherwise)
            return arms_net(freq, stk, k, [(p["W1"], q[0] * b), (p["W2"], q[1] * b), (p["W3"], q[0] * b),
                                           (p["W4"], q[1] * b)], ctx.name, cls.lossy(ctx),
                            table_node(stk, k, b, q[2], q[3]))
        ctx.note(f"SCROSS: centreline junction, {ESTIMATE}")
        return junction_net(freq, stk, _layer(p, stk), [(p["W1"], wx / 2), (p["W2"], wy / 2), (p["W3"], wx / 2),
                                                        (p["W4"], wy / 2)], ctx.name, cls.lossy(ctx))


@register
class SCLIN(_Strip):
    name, base = "SCLIN", "MCLIN"
    pins = ("1", "2", "3", "4")
    params = _base_params("MCLIN")
    description = "Edge-coupled stripline (same layer)"
    example_value = "W=0.3mm, S=0.2mm, L=15mm, Layer=L3"

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = _layer(p, stk)
        w, s = p["W"], p["S"]
        strips = [X.Strip(k, -w / 2, w / 2), X.Strip(k, -w / 2 - (w + s), w / 2 - (w + s))]
        n = lines_network(freq, stk, strips, p["L"], ctx.name, cls.lossy(ctx))
        return n.subnetwork([0, 1, 3, 2]) if hasattr(n, "subnetwork") else _reorder(n, [0, 1, 3, 2])


def _reorder(n: rf.Network, order) -> rf.Network:
    s = n.s[:, order][:, :, order]
    return rf.Network(frequency=n.frequency, s=s, z0=Z_REF, name=n.name)


@register
class SXCLIN(_Strip):
    """Coupled strips on two layers (broadside: Offset=0; offset-coupled otherwise): line A on LayerA
    along y = 0, line B on LayerB at y = -Offset (Flip: +Offset). Pins as MCLIN: 1, 2 line A at x = 0, L;
    3 line B at x = L, 4 line B at x = 0."""
    name = "SXCLIN"
    pins = ("1", "2", "3", "4")
    params = (W("WA", "width of line A"), W("WB", "width of line B"),
              Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True),
              Param("LayerA", Kind.STRING, required=True), Param("LayerB", Kind.STRING, required=True),
              Param("Offset", Kind.LENGTH, default=0.0, doc="lateral centre offset of line B (0 = broadside)"),
              FLIP, SUBST)
    description = "Coupled lines on two layers (broadside / offset coupling)"
    example_value = "WA=0.3mm, WB=0.3mm, L=15mm, LayerA=L2, LayerB=L3, Offset=0"

    @classmethod
    def pin_width(cls, p, pin):
        return p["WA"] if pin in ("1", "2") else p["WB"]

    @classmethod
    def geometry(cls, p):
        wa, wb, ln, off = p["WA"], p["WB"], p["L"], p["Offset"]
        g = LocalGeometry([rect(0, ln, -wa / 2, wa / 2), rect(0, ln, -off - wb / 2, -off + wb / 2)],
                          {"1": PinFrame(0, 0, PI, wa, layer=p["LayerA"]), "2": PinFrame(ln, 0, 0.0, wa, layer=p["LayerA"]),
                           "3": PinFrame(ln, -off, 0.0, wb, layer=p["LayerB"]),
                           "4": PinFrame(0, -off, PI, wb, layer=p["LayerB"])},
                          polygon_pins=[{"1", "2"}, {"3", "4"}], layers=[p["LayerA"], p["LayerB"]])
        return g.mirrored() if p.get("Flip") else g

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        ka, kb = _layer(p, stk, "LayerA"), _layer(p, stk, "LayerB")
        if ka == kb:
            raise ParamError("LayerA and LayerB are the same layer: use SCLIN")
        wa, wb, off = p["WA"], p["WB"], p["Offset"]
        strips = [X.Strip(ka, -wa / 2, wa / 2), X.Strip(kb, -off - wb / 2, -off + wb / 2)]
        n = lines_network(freq, stk, strips, p["L"], ctx.name, cls.lossy(ctx))
        return _reorder(n, [0, 1, 3, 2])


# ---- vias ----------------------------------------------------------------------------------------

def _via_params(two: bool):
    ps = [Param("D", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="drill diameter"),
          Param("Pad", Kind.LENGTH, min=0, exclusive_min=True, doc="pad diameter (default 2 D)")]
    if two:
        ps += [Param("Antipad", Kind.LENGTH, min=0, exclusive_min=True,
                     doc="clearance hole in the planes (default Pad + 0.4 mm)"),
               Param("From", Kind.STRING, required=True, doc="layer of pin 1"),
               Param("To", Kind.STRING, required=True, doc="layer of pin 2"),
               Param("Span", Kind.STRING, default="through", choices=("through", "blind"),
                     doc="through: barrel L1..LN (stubs beyond From/To); blind: From..To only")]
    else:
        ps += [Param("Layer", Kind.STRING, required=True, doc="layer of the trace")]
    return tuple(ps) + (SUBST,)


@register
class SVIA(ElementType):
    """Signal via between two layers (layer transition). Pad on both signal layers, clearance holes
    (anti-pads) in every ground plane the barrel crosses. Circuit model (estimate): the barrel as a
    coaxial line (outer radius = anti-pad) between the two layers, open coaxial stubs for the barrel
    beyond them (through via), pad capacitance to neighbouring planes the barrel does not cross."""
    name = "SVIA"
    category = Category.PHYSICAL
    stackup_aware = True
    pins = ("1", "2")
    params = _via_params(True)
    ref_prefix = "V"
    description = "Signal via / layer transition (STACKUP)"
    example_value = "D=0.3mm, Pad=0.6mm, Antipad=1mm, From=L1, To=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return None

    @staticmethod
    def sizes(p):
        pad = p.get("Pad") or 2 * p["D"]
        anti = p.get("Antipad") or pad + 0.4e-3
        if pad <= p["D"] or anti <= pad:
            raise ParamError("need D < Pad < Antipad")
        return p["D"], pad, anti

    @classmethod
    def geometry(cls, p):
        d, pad, anti = cls.sizes(p)
        g = LocalGeometry([circle(0, 0, pad / 2, 32), circle(0, 0, pad / 2, 32)],
                          {"1": PinFrame(0, 0, None, None, layer=p["From"]), "2": PinFrame(0, 0, None, None, layer=p["To"])},
                          polygon_pins=[{"1"}, {"2"}], layers=[p["From"], p["To"]])
        g.layer_vias = [LayerVia(0, 0, d, pad, anti, p["From"], p["To"], ground=False, through=p["Span"] == "through")]
        return g

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        d, pad, anti = cls.sizes(p)
        ka, kb = _layer(p, stk, "From"), _layer(p, stk, "To")
        if ka == kb:
            raise ParamError("From and To are the same layer")
        top, bot = min(ka, kb), max(ka, kb)
        er = float(np.mean(stk.er[top - 1:bot - 1]))
        zc = ETA_COAX(er) * math.log(anti / d)
        om = 2 * PI * freq.f

        def coax(length, name):
            gam = 1j * om * math.sqrt(er) / C0 + 0 * om
            return cm._media(freq, zc, gam).line(max(length, 1e-12), "m")
        main = coax(stk.z(top) - stk.z(bot), ctx.name)
        notes = [f"barrel Zc {zc:.1f} ohm over {(stk.z(top) - stk.z(bot)) * 1e3:.3f} mm"]
        # pad capacitance: parallel plate to the nearest planes - only to planes the barrel does not cross
        # (a crossed plane has the anti-pad, larger than the pad, right under it)
        span = (1, stk.n) if p["Span"] == "through" else (top, bot)
        cpad = []
        for k in (ka, kb):
            c = 0.0
            for pl in stk.planes_around(k):
                if pl is None or span[0] <= pl <= span[1]:
                    continue
                ds = stk.dielectric_between(k, pl)
                c += EPS0 * PI * ((pad / 2) ** 2 - (d / 2) ** 2) / sum(stk.h[j] / stk.er[j] for j in ds)
            cpad.append(c)
        y = [1j * om * c for c in cpad]
        # stubs beyond the signal layers (through via)
        stub_a = stub_b = 0.0
        if p["Span"] == "through":
            stub_a = stk.z(1) - stk.z(top)
            stub_b = stk.z(bot) - stk.z(stk.n)
        ya = y[0 if ka == top else 1] + (1 / (zc / np.tanh(1j * om * math.sqrt(er) / C0 * stub_a)) if stub_a > 0 else 0)
        yb = y[1 if ka == top else 0] + (1 / (zc / np.tanh(1j * om * math.sqrt(er) / C0 * stub_b)) if stub_b > 0 else 0)
        sh_a = _shunt(freq, ya)
        sh_b = _shunt(freq, yb)
        out = sh_a ** main ** sh_b if ka == top else sh_b ** main ** sh_a
        notes.append(f"pads {cpad[0] * 1e15:.1f} / {cpad[1] * 1e15:.1f} fF; stubs {stub_a * 1e3:.2f} / {stub_b * 1e3:.2f} mm")
        ctx.note("SVIA: coaxial barrel model (estimate): " + "; ".join(notes))
        out.name = ctx.name
        return out


def ETA_COAX(er: float) -> float:
    """Coaxial line impedance per ln(b/a): eta0 / (2 pi sqrt(er))."""
    return 376.730313668 / (2 * PI * math.sqrt(er))


def _shunt(freq, y) -> rf.Network:
    y = np.broadcast_to(np.asarray(y, dtype=complex), (len(freq.f),))
    abcd = np.zeros((len(freq.f), 2, 2), dtype=complex)
    abcd[:, 0, 0] = abcd[:, 1, 1] = 1
    abcd[:, 1, 0] = y
    return rf.Network(frequency=freq, s=rf.network.a2s(abcd, Z_REF), z0=Z_REF)


@register
class SVIAG(ElementType):
    """Via from a trace on `Layer` to all ground planes the barrel meets (through the board): a
    short to ground. Circuit: Goldfarb-Pucel inductance of the barrel to the nearest plane above and
    below, in parallel (estimate)."""
    name = "SVIAG"
    category = Category.PHYSICAL
    stackup_aware = True
    pins = ("1",)
    params = _via_params(False)
    ref_prefix = "V"
    description = "Via to the ground planes (STACKUP)"
    example_value = "D=0.3mm, Pad=0.6mm, Layer=L3"

    @classmethod
    def pin_width(cls, p, pin):
        return None

    @classmethod
    def geometry(cls, p):
        d = p["D"]
        pad = p.get("Pad") or 2 * d
        g = LocalGeometry([circle(0, 0, pad / 2, 32)], {"1": PinFrame(0, 0, None, None, layer=p["Layer"])},
                          layers=[p["Layer"]])
        g.layer_vias = [LayerVia(0, 0, d, pad, pad, p["Layer"], p["Layer"], ground=True, through=True)]
        return g

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        stk = _stk(subst, ctx.name)
        k = stk.index(p["Layer"])
        ls = []
        for pl in stk.planes_around(k):
            if pl is not None:
                ls.append(cm.via_inductance(abs(stk.z(pl) - stk.z(k)), p["D"]))
        if not ls:
            raise ParamError("no ground plane in the stackup")
        lval = 1 / sum(1 / x for x in ls)
        ctx.note(f"SVIAG: {lval * 1e12:.0f} pH (Goldfarb-Pucel to the nearest planes, estimate)")
        return cm.one_port(freq, 1j * 2 * PI * freq.f * lval, ctx.name)

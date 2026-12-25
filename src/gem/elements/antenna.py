"""Antenna elements (spec §6.6, M18): one feed pin, closed-form 1-port circuit models.

Antennas are simulated in EM on an open board (EMSETUP Ground=board|none, spec §8.8). Their
circuit models are closed-form estimates for the wizard and for quick looks; the EM run is the
reference (the wizard can tune the resonant length on EM, D28).

* PATCH  - rectangular patch, inset microstrip feed (pin 1 = the feed strip at the patch edge).
  Transmission-line model (Balanis ch. 14): two radiating slots of conductance G1 + G12 (exact
  integrals) at the ends of the patch-width line, open-end extension dL (Hammerstad) on both
  ends, feed point at the inset depth, the feed strip inside the notch in series.
* DIPOLE - printed strip dipole with a balanced gap feed in the middle (pin 1 = gap port).
  Induced-EMF self impedance of a thin dipole (Balanis 8-60), equivalent radius W/4, wavenumber
  scaled by the effective permittivity of a printed thin conductor (logarithmic filling factor,
  `strip_eeff`), free-space wave impedance.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import j0, sici

from ..circuit import models as cm
from ..layout.geometry import LocalGeometry, PinFrame, rect
from ..units import Kind
from .base import SUBST, Category, ElementType, Param, ParamError, register

C0 = 299_792_458.0
ETA0 = 376.730313668
PI = math.pi


class _Antenna(ElementType):
    category = Category.PHYSICAL


# ---- patch: transmission-line model ----------------------------------------------------

def patch_dl(w: float, h: float, eeff: float) -> float:
    """Hammerstad open-end extension of a patch edge (Balanis 14-2)."""
    u = w / h
    return 0.412 * h * (eeff + 0.3) * (u + 0.264) / ((eeff - 0.258) * (u + 0.8))


def slot_g(f, w: float, l: float) -> tuple[np.ndarray, np.ndarray]:
    """(G1, G12) [S] of the radiating slots of a patch of width w and length l (Balanis 14-8a,
    14-18a), by numerical integration over theta."""
    f = np.atleast_1d(np.asarray(f, float))
    n = 720
    th = (np.arange(n) + 0.5) * PI / n
    k0 = (2 * PI * f / C0)[:, None]
    a = (np.sin(k0 * w / 2 * np.cos(th)) / np.cos(th)) ** 2 * np.sin(th) ** 3
    dth = PI / n
    g1 = a.sum(axis=1) * dth / (120 * PI ** 2)
    g12 = (a * j0(k0 * l * np.sin(th))).sum(axis=1) * dth / (120 * PI ** 2)
    return g1, g12


def patch_eeff(w: float, sub) -> float:
    return cm.hj_single(w / sub.h, sub.er)[1]


def patch_edge_r(f: float, w: float, l: float, sub) -> float:
    """Resonant input resistance at the radiating edge, 1 / (2 (G1 + G12))."""
    g1, g12 = slot_g(f, w, l)
    return float(1 / (2 * (g1[0] + g12[0])))


def _zin_line(zl, z0, gamma, length):
    t = np.tanh(gamma * length)
    return z0 * (zl + z0 * t) / (z0 + zl * t)


def patch_feed_z(freq, w: float, l: float, y0: float, subst) -> np.ndarray:
    """Transmission-line model impedance at the feed point y0 from the feed-side edge (no notch strip):
    slots G1 + G12 at both ends, extended by dL, joined by the lossy patch-width line."""
    f = freq.f
    m = cm.mline_media(freq, w, subst)
    z0, gam = np.asarray(m.z0_characteristic), np.asarray(m.gamma)
    dl = patch_dl(w, subst.h, patch_eeff(w, subst))
    g1, g12 = slot_g(f, w, l)
    zs = 1 / (g1 + g12)
    za = _zin_line(zs, z0, gam, y0 + dl)                  # towards the feed-side slot
    zb = _zin_line(zs, z0, gam, l - y0 + dl)              # towards the far slot
    return 1 / (1 / za + 1 / zb)


@register
class PATCH(_Antenna):
    name = "PATCH"
    pins = ("1",)
    params = (Param("W", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="patch width (across the feed)"),
              Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="resonant length (along the feed)"),
              Param("Wf", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="feed strip width"),
              Param("Inset", Kind.LENGTH, default=0.0, min=0, doc="feed point depth from the patch edge"),
              Param("Gap", Kind.LENGTH, min=0, exclusive_min=True,
                    doc="notch gap beside the feed strip (default Wf/2; only with Inset)"),
              SUBST)
    ref_prefix = "ANT"
    description = "Rectangular patch antenna, inset microstrip feed (open board, Ground=board)"
    example_value = "W=38mm, L=29mm, Wf=3mm, Inset=10mm"
    ground = "required"

    @classmethod
    def validate(cls, p):
        g = p.get("Gap", p["Wf"] / 2)
        if p["Inset"] > 0 and p["Wf"] + 2 * g >= p["W"]:
            raise ParamError("Wf + 2*Gap must be smaller than W")
        if p["Wf"] >= p["W"]:
            raise ParamError("Wf must be smaller than W")
        if p["Inset"] >= p["L"] / 2:
            raise ParamError("Inset must be less than L/2")

    @classmethod
    def pin_width(cls, p, pin):
        return p["Wf"]

    @classmethod
    def geometry(cls, p):
        w, l, wf, y0 = p["W"], p["L"], p["Wf"], p["Inset"]
        body = rect(0, l, -w / 2, w / 2)
        if y0 > 0:
            g = p.get("Gap", wf / 2)
            body = body.difference(rect(0, y0, -(wf / 2 + g), wf / 2 + g)).union(rect(0, y0, -wf / 2, wf / 2))
        return LocalGeometry([body], {"1": PinFrame(0, 0, PI, wf)})

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        if subst is None:
            raise ParamError("PATCH needs a substrate (MSUB)")
        w, l, wf, y0 = p["W"], p["L"], p["Wf"], p["Inset"]
        zf = patch_feed_z(freq, w, l, y0, subst)
        if y0 > 0:                                            # feed strip inside the notch
            mf = cm.mline_media(freq, wf, subst)
            zf = _zin_line(zf, np.asarray(mf.z0_characteristic), np.asarray(mf.gamma), y0)
            ctx.note("PATCH: transmission-line model; the notch beside the inset feed is not modelled")
        if w / subst.h > 40:
            ctx.note(f"PATCH: W/H = {w / subst.h:.1f} beyond the microstrip fits (<= 40)")
        return cm.one_port(freq, zf, ctx.name)


# ---- dipole: induced EMF ---------------------------------------------------------------

def strip_eeff(w: float, h: float, er: float, f) -> np.ndarray:
    """Effective permittivity of a printed thin dipole (strip width w on a sheet h, er; air around):
    the near field of a thin conductor (radius a = w/4) falls as 1/rho out to lambda0 / (2 pi); the
    part within h of the strip is half dielectric, so the filling factor is
    q = 1/2 ln(1 + h/a) / ln(lambda0 / (2 pi a)). Checked against openEMS (M18, spec §16.3): the
    resonance of 50 mm strips on 0.8/1.6 mm, Er 3.0/4.4, W 2/4 mm within 1 % (Er 3.0: 2.3 %)."""
    f = np.atleast_1d(np.asarray(f, float))
    if er <= 1 or h <= 0:
        return np.ones_like(f)
    a = w / 4
    r = C0 / f / (2 * PI) / a
    q = 0.5 * np.log1p(h / a) / np.log(np.maximum(r, math.e))
    return 1 + (er - 1) * np.minimum(q, 0.5)


def slab_loss(subst) -> float:
    """TanD er / (er - 1): times (eps_eff - 1) / eps_eff it is the loss tangent of a partly filled line."""
    return subst.tand * subst.er / (subst.er - 1) if subst is not None and subst.er > 1 else 0.0


def dipole_z(f, length: float, a: float, eeff=1.0, eta: float = ETA0) -> np.ndarray:
    """Input impedance of a centre-fed thin dipole (induced EMF, Balanis 8-60a/b, 8-61), total
    length `length`, radius a, wavenumber k0 sqrt(eeff) (eeff scalar or per f). The wave impedance
    stays eta (free space: a printed dipole radiates into air; matches openEMS within ~5 %)."""
    f = np.atleast_1d(np.asarray(f, float))
    k = 2 * PI * f * np.sqrt(eeff) / C0
    kl = k * length
    g = 0.5772156649
    si1, ci1 = sici(kl)
    si2, ci2 = sici(2 * kl)
    _, cia = sici(2 * k * a * a / length)
    rr = eta / (2 * PI) * (g + np.log(kl) - ci1 + 0.5 * np.sin(kl) * (si2 - 2 * si1)
                           + 0.5 * np.cos(kl) * (g + np.log(kl / 2) + ci2 - 2 * ci1))
    xm = eta / (4 * PI) * (2 * si1 + np.cos(kl) * (2 * si1 - si2) - np.sin(kl) * (2 * ci1 - ci2 - cia))
    s2 = np.maximum(np.sin(kl / 2) ** 2, 1e-3)
    return (rr + 1j * xm) / s2


@register
class DIPOLE(_Antenna):
    name = "DIPOLE"
    pins = ("1",)
    gap_pins = ("1",)
    params = (Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="total length, tip to tip"),
              Param("W", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="strip width"),
              Param("Gap", Kind.LENGTH, min=0, exclusive_min=True, doc="feed gap (default W)"),
              SUBST)
    ref_prefix = "ANT"
    description = "Printed strip dipole, balanced gap feed (open board, Ground=none)"
    example_value = "L=55mm, W=2mm, Gap=1mm"
    ground = "none"

    @classmethod
    def validate(cls, p):
        g = p.get("Gap", p["W"])
        if g >= p["L"] / 2:
            raise ParamError("Gap must be less than L/2")

    @classmethod
    def pin_width(cls, p, pin):
        return None

    @classmethod
    def geometry(cls, p):
        """Arms along local y (gap centre at the origin), port current along +y."""
        l, w = p["L"], p["W"]
        g = p.get("Gap", w)
        arms = [rect(-w / 2, w / 2, g / 2, l / 2), rect(-w / 2, w / 2, -l / 2, -g / 2)]
        return LocalGeometry(arms, {"1": PinFrame(0, 0, None, w, kind="gap", gap=g, axis=PI / 2)},
                             polygon_pins=[{"1"}, {"1"}])

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        l, w = p["L"], p["W"]
        ee = strip_eeff(w, subst.h, subst.er, freq.f) if subst is not None else np.ones(len(freq.f))
        z = dipole_z(freq.f, l, w / 4, ee)
        ctx.note(f"DIPOLE: induced-EMF model, eps_eff {ee[len(ee) // 2]:.3f} at the sweep centre (printed strip), "
                 f"radius W/4 - an estimate; EM is the reference")
        return cm.one_port(freq, z, ctx.name)


# ---- bow-tie ---------------------------------------------------------------------------------------------

@register
class BOWTIE(_Antenna):
    """Triangular dipole: strip width We at the feed gap opening linearly to W at the ends."""
    name = "BOWTIE"
    pins = ("1",)
    gap_pins = ("1",)
    params = (Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="total length, end to end"),
              Param("W", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="width at the ends"),
              Param("We", Kind.LENGTH, default=1e-3, min=0, exclusive_min=True, doc="width at the feed gap"),
              Param("Gap", Kind.LENGTH, default=1e-3, min=0, exclusive_min=True, doc="feed gap"), SUBST)
    ref_prefix = "ANT"
    description = "Printed bow-tie dipole, balanced gap feed (open board, Ground=none)"
    example_value = "L=45mm, W=25mm, We=2mm, Gap=1mm"
    ground = "none"

    @classmethod
    def validate(cls, p):
        if p["Gap"] >= p["L"] / 2:
            raise ParamError("Gap must be less than L/2")
        if p["We"] > p["W"]:
            raise ParamError("We must not exceed W")

    @classmethod
    def pin_width(cls, p, pin):
        return None

    @classmethod
    def geometry(cls, p):
        from shapely.geometry import Polygon
        a, b, w, g = p["L"] / 2, p["Gap"] / 2, p["W"] / 2, p["We"] / 2
        arms = [Polygon([(-g, b), (g, b), (w, a), (-w, a)]), Polygon([(-g, -b), (-w, -a), (w, -a), (g, -b)])]
        return LocalGeometry(arms, {"1": PinFrame(0, 0, None, p["We"], kind="gap", gap=p["Gap"], axis=PI / 2)},
                             polygon_pins=[{"1"}, {"1"}])

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        z = bowtie_z(freq.f, p["L"], p["W"], p["We"], subst)
        ctx.note("BOWTIE: thick-dipole estimate (mean width, end extension); EM is the reference")
        return cm.one_port(freq, z, ctx.name)


def bowtie_z(f, length: float, w: float, we: float, subst) -> np.ndarray:
    """Equivalent dipole of the mean strip width: the flare loads the ends, which adds length and, as the
    current flows over the physical length only, lowers the resistance (both fitted, spec §16.7)."""
    wm = (w + we) / 2
    ee = strip_eeff(wm, subst.h, subst.er, f) if subst is not None else 1.0
    c, p, q = BOW_FIT
    le = length * (1 + c * (max(w - we, 0.0) / length) ** p)
    z = dipole_z(f, le, wm / 4, ee)
    return z.real * (length / le) ** q + 1j * z.imag


# extension c L ((W - We)/L)^p, resistance factor (L/Le)^q: openEMS, W/L 0.23, 0.50, 1.07 (2.4 GHz, 1.6 mm FR4)
BOW_FIT = (0.56, 0.64, 1.25)


# ---- arrays of printed dipoles -------------------------------------------------------------------------------

@register
class YAGI(_Antenna):
    """Printed Yagi: reflector, gap-fed driven dipole and Nd equal directors, all on the top copper. The feed
    gap is at the origin, the port current along +y; directors towards +x (the main beam)."""
    name = "YAGI"
    pins = ("1",)
    gap_pins = ("1",)
    params = (Param("Ld", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="driven dipole length"),
              Param("Lr", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="reflector length"),
              Param("Lx", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="director length"),
              Param("Nd", Kind.INT, default=1, min=0, max=10, doc="number of directors"),
              Param("Sr", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="reflector spacing"),
              Param("Sx", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="director spacing"),
              Param("W", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="strip width"),
              Param("Gap", Kind.LENGTH, default=1e-3, min=0, exclusive_min=True, doc="feed gap"), SUBST)
    ref_prefix = "ANT"
    description = "Printed Yagi antenna, gap-fed (open board, Ground=none)"
    example_value = "Ld=44mm, Lr=50mm, Lx=40mm, Nd=2, Sr=22mm, Sx=22mm, W=2mm"
    ground = "none"

    @classmethod
    def validate(cls, p):
        if min(p["Sr"], p["Sx"]) <= p["W"]:
            raise ParamError("Sr and Sx must be larger than W")
        if p["Gap"] >= p["Ld"] / 2:
            raise ParamError("Gap must be less than Ld/2")

    @classmethod
    def pin_width(cls, p, pin):
        return None

    @staticmethod
    def elements(p):
        """(lengths, x positions, driven index)."""
        n = int(p["Nd"])
        return [p["Lr"], p["Ld"]] + [p["Lx"]] * n, [-p["Sr"], 0.0] + [(k + 1) * p["Sx"] for k in range(n)], 1

    @classmethod
    def geometry(cls, p):
        ls, xs, drv = cls.elements(p)
        w, g = p["W"], p["Gap"]
        polys, pp = [], []
        for i, (ln, x) in enumerate(zip(ls, xs)):
            if i == drv:
                polys += [rect(x - w / 2, x + w / 2, g / 2, ln / 2), rect(x - w / 2, x + w / 2, -ln / 2, -g / 2)]
                pp += [{"1"}, {"1"}]
            else:
                polys.append(rect(x - w / 2, x + w / 2, -ln / 2, ln / 2))
                pp.append(set())
        return LocalGeometry(polys, {"1": PinFrame(0, 0, None, w, kind="gap", gap=g, axis=PI / 2)}, polygon_pins=pp)

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        from ..circuit import wires
        ls, xs, drv = cls.elements(p)
        ee = strip_eeff(p["W"], subst.h, subst.er, freq.f) if subst is not None else np.ones(len(freq.f))
        z, _ = wires.yagi_zin(freq.f, ls, xs, drv, p["W"], ee, slab_loss(subst))
        ctx.note("YAGI: coupled thin dipoles (induced EMF) - an estimate; EM is the reference")
        return cm.one_port(freq, z, ctx.name)


@register
class LPDA(_Antenna):
    """Log-periodic dipole array on two layers: a boom strip on the top and one on the bottom copper form the
    feeder; the arms of each dipole sit on different layers and swap sides from element to element (the
    crossed feeder). Pin 1 is the boom at the short end (edge port between the booms at the board edge); the
    main beam points towards the feed (-x)."""
    name = "LPDA"
    pins = ("1",)
    params = (Param("L1", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="longest dipole, tip to tip"),
              Param("Tau", Kind.NUMBER, default=0.88, min=0.7, max=0.98, doc="length ratio of neighbours"),
              Param("Sigma", Kind.NUMBER, default=0.15, min=0.03, max=0.25, doc="spacing / (2 x longer length)"),
              Param("N", Kind.INT, required=True, min=3, max=30, doc="number of dipoles"),
              Param("W", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="width of the longest dipole"),
              Param("Ws", Kind.LENGTH, min=0, exclusive_min=True, doc="width of the shortest dipole (default W Tau^(N-1))"),
              Param("Wb", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="boom strip width"),
              Param("Lead", Kind.LENGTH, default=5e-3, min=0, exclusive_min=True, doc="boom from the feed to the first dipole"),
              Param("Stub", Kind.LENGTH, default=0.0, min=0, doc="boom behind the longest dipole (open)"), SUBST)
    ref_prefix = "ANT"
    description = "Log-periodic dipole array, arms on top and bottom copper (open board, Ground=none)"
    example_value = "L1=70mm, Tau=0.88, Sigma=0.15, N=8, W=3mm, Wb=1.5mm"
    ground = "none"

    @classmethod
    def pin_width(cls, p, pin):
        return p["Wb"]

    @staticmethod
    def elements(p):
        """(lengths, x positions, widths), shortest first."""
        n, t = int(p["N"]), p["Tau"]
        ls = [p["L1"] * t ** (n - 1 - k) for k in range(n)]
        ws = p.get("Ws") or p["W"] * t ** (n - 1)
        q = (p["W"] / ws) ** (1 / (n - 1))
        xs = [p["Lead"]]
        for k in range(1, n):
            xs.append(xs[-1] + 2 * p["Sigma"] * ls[k])
        return ls, xs, [ws * q ** k for k in range(n)]

    @classmethod
    def validate(cls, p):
        ls, xs, ws = cls.elements(p)
        if any(b - a <= (u + v) / 2 for a, b, u, v in zip(xs, xs[1:], ws, ws[1:])):
            raise ParamError("the dipoles touch: increase Sigma or reduce W")
        if ls[0] / 2 <= p["Wb"]:
            raise ParamError("the shortest dipole is not longer than the boom is wide: reduce N or Wb")

    @classmethod
    def geometry(cls, p):
        from shapely.ops import unary_union
        ls, xs, ws = cls.elements(p)
        wb = p["Wb"]
        end = xs[-1] + max(ws[-1] / 2, p["Stub"])
        lay = {0: [rect(0, end, -wb / 2, wb / 2)], 1: [rect(0, end, -wb / 2, wb / 2)]}
        for k, (ln, x, w) in enumerate(zip(ls, xs, ws)):
            up = k % 2 == 0
            for side, y in ((0, 1 if up else -1), (1, -1 if up else 1)):
                y0, y1 = sorted((0.0, y * ln / 2))
                lay[side].append(rect(x - w / 2, x + w / 2, y0, y1))
        g = LocalGeometry([unary_union(lay[0])], {"1": PinFrame(0, 0, PI, wb)})
        g.bottom = [unary_union(lay[1])]
        return g

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        z, _ = lpda_model(p, subst, freq.f)
        ctx.note("LPDA: coupled thin dipoles on a crossed feeder (Carrel) - an estimate; EM is the reference")
        return cm.one_port(freq, z, ctx.name)


def paired_strip(w: float, h: float, er: float) -> tuple[float, float]:
    """(Z0, eps_eff) of two equal strips facing each other across the board: twice a microstrip on h/2."""
    z, ee = cm.hj_single(2 * w / h, er)
    return 2 * z, ee


def lpda_model(p, subst, f):
    """(Zin at the feed, dipole currents) of the LPDA circuit model."""
    from ..circuit import wires
    ls, xs, ws = LPDA.elements(p)
    wm = float(np.exp(np.mean(np.log(ws))))
    h, er = (subst.h, subst.er) if subst is not None else (1e-3, 1.0)
    z0, eb = paired_strip(p["Wb"], h, er)
    loss = slab_loss(subst)
    g = 2 * PI * np.asarray(f, float) * math.sqrt(eb) / C0 * (1j + loss * (eb - 1) / eb / 2)
    zin, cur = wires.lpda_zin(f, ls, xs, wm, strip_eeff(wm, h, er, f), z0, g, loss=loss)
    t = np.tanh(g * xs[0])
    return z0 * (zin + z0 * t) / (z0 + zin * t), cur

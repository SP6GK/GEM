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

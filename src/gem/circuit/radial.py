"""Microstrip radial stub (MRSTUB): March radial-line model with EM-characterised fringing (spec §9.1, §13 Q15).

The stub is a sector of angle phi; its input is the straight edge of width Wi (feed width) at distance
Wi/2/tan(phi/2) from the apex, so the inner radius (apex -> input corners) is r_i = Wi / (2 sin(phi/2)) and
the outer radius r_o = Wi/2/tan(phi/2) + L. A radial line of angle phi is a parallel-plate radial waveguide of
height h; its TEM-like mode gives the input impedance at r_i of a line open at r_o (Bessel functions J0/J1, Y0/Y1).

Fringing (`radial_stub_zin`): extra copper of width dw along both straight sides and dr at the rim, dielectric Er
everywhere. The width at radius r, phi r + 2 dw, is that of the same sector at r + 2 dw / phi: the closed form with
all radii moved by 2 dw / phi. dw and dr come from the openEMS table gem.circuit.stub_table (tools/stub_sweep.py).

Without the table `march_plain`: qucsator's msrstub ("March"), fringing only at the rim (circular-disc edge
correction, Wheeler/Shen: sqrt(1 + 2h/(pi eps_r r)(ln(pi r/2h) + 1.7726))) and in the feed width. Its
admittance is 1.2-1.6 times too small and its resonance up to 20 % low.
"""
from __future__ import annotations

import functools
import math

import numpy as np
import skrf as rf
from scipy.special import jv, yv

from ..design import Substrate
from . import models as cm
from .models import C0, ETA0, MU0

EULER = math.e
LH_CHECKED = 24.24          # beyond the table's largest L/H the widths are constant; checked against EM up to here


def _w_eff(w: float, s: Substrate) -> float:
    """Hammerstad-Jensen strip width with thickness correction."""
    if s.t <= 0:
        return w
    tn, u = s.t / s.h, w / s.h
    du1 = tn / math.pi * math.log(1 + 4 * EULER / (tn / math.tanh(math.sqrt(6.517 * u)) ** 2))
    return w + s.h * du1 / 2 * (1 + 1 / math.cosh(math.sqrt(s.er - 1)))


def radii(wi: float, length: float, angle: float) -> tuple[float, float]:
    """(r_i, r_o) of the sector for feed width wi, length L along the axis, angle (rad)."""
    d0 = wi / 2 / math.tan(angle / 2)
    return wi / (2 * math.sin(angle / 2)), d0 + length


@functools.lru_cache(maxsize=4096)
def _table(u: float, lh: float, angle: float, er: float) -> tuple[float, float]:
    """(dw, dr) in units of H inside the EM table: linear in log Wi/H and log Er, monotone cubic in log L/H and angle."""
    from scipy.interpolate import PchipInterpolator
    from . import stub_table as st
    k = min(max(int(np.searchsorted(st.ER, er)) - 1, 0), len(st.ER) - 2)
    a = math.log(er / st.ER[k]) / math.log(st.ER[k + 1] / st.ER[k])
    b = math.log(u / st.U[0]) / math.log(st.U[1] / st.U[0])
    out = []
    for tab in (st.DW, st.DR):
        g = (1 - a) * np.array(tab[k]) + a * np.array(tab[k + 1])                      # (angle, L/H, u)
        g = (1 - b) * g[..., 0] + b * g[..., 1]
        out.append(float(PchipInterpolator(st.ANGLE, PchipInterpolator(np.log(st.LH), g, axis=1)(math.log(lh)))(angle)))
    return out[0], out[1]


def fringing(wi: float, length: float, angle: float, s: Substrate) -> tuple[float, float, list[str]] | None:
    """EM-characterised fringing widths (dw at each side, dr at the rim [m], notes); inputs outside the table are
    clamped (note). None without a table."""
    try:
        from . import stub_table as st
    except ImportError:
        return None
    notes, v = [], []
    for x, axis, top, what in ((wi / s.h, st.U, st.U[-1], "Wi/H"), (length / s.h, st.LH, LH_CHECKED, "L/H"),
                               (math.degrees(angle), st.ANGLE, st.ANGLE[-1], "Angle"), (s.er, st.ER, st.ER[-1], "Er")):
        if x < axis[0] * 0.98 or x > top * 1.02:
            notes.append(f"MRSTUB model: {what}={x:.3g} outside the EM table {axis[0]:g}..{axis[-1]:g}, clamped")
        v.append(min(max(x, axis[0]), axis[-1]))
    dw, dr = _table(*v)
    return dw * s.h, dr * s.h, notes


def radial_stub_zin(freq: rf.Frequency, wi: float, length: float, angle: float, s: Substrate,
                    lossy: bool = True) -> np.ndarray:
    """Input impedance at the feed edge."""
    em = fringing(wi, length, angle, s)
    if em is None:
        return march_plain(freq, wi, length, angle, s, lossy)
    r_i, r_o = radii(wi, length, angle)
    r_0 = (2 * em[0] + _w_eff(wi, s) - wi) / angle                 # sides: fringing and copper thickness
    kb = 2 * np.pi * freq.f * math.sqrt(s.er) / C0
    ka = _attenuation(freq.f, kb, s.er, s) if lossy else 0.0
    return march_zin(kb - 1j * ka, r_i + r_0, r_o + em[1] + r_0, angle, s.er, s.h)


def _attenuation(f: np.ndarray, kb: np.ndarray, ee: float, s: Substrate) -> np.ndarray:
    """Parallel-plate conductor + dielectric loss [Np/m]."""
    return np.sqrt(np.pi * f * MU0 / s.cond) * math.sqrt(ee) / (ETA0 * s.h) + kb * s.tand / 2


def march_plain(freq: rf.Frequency, wi: float, length: float, angle: float, s: Substrate,
                lossy: bool = True) -> np.ndarray:
    """Input impedance at the feed edge (March model, effective radii, no fringing at the sides)."""
    f = freq.f
    h, er = s.h, s.er
    r_i, r_o = radii(wi, length, angle)
    w_e = _w_eff(wi, s)
    r_ie = w_e / (2 * math.sin(angle / 2))
    r_oe = (r_o * math.sqrt(1 + 2 * h / (math.pi * er * r_o) * (math.log(math.pi * r_o / (2 * h)) + 1.7726))
            + (w_e - wi) / (2 * math.sin(angle / 2)))
    # effective permittivity of a line as wide as the stub's mean chord
    _, ee = cm.hj_single((r_o + r_i) * math.sin(angle / 2) / h, er)
    kb = 2 * np.pi * f * math.sqrt(ee) / C0
    ka = _attenuation(f, kb, ee, s) if lossy else 0.0
    return march_zin(kb - 1j * ka, r_ie, r_oe, angle, ee, h)


def march_zin(k, r_in: float, r_out: float, angle: float, eeff: float, h: float):
    """Input impedance at r_in of a radial line of angle `angle`, open at r_out (March)."""
    z0 = ETA0 * h / (r_in * angle * math.sqrt(eeff))
    a, b = k * r_in, k * r_out
    cot = (yv(0, a) * jv(1, b) - jv(0, a) * yv(1, b)) / (jv(1, a) * yv(1, b) - yv(1, a) * jv(1, b))
    return -1j * z0 * cot


def radial_stub(freq: rf.Frequency, wi: float, length: float, angle: float, s: Substrate,
                name: str) -> rf.Network:
    return cm.one_port(freq, radial_stub_zin(freq, wi, length, angle, s), name)

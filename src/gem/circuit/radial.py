"""Microstrip radial stub (MRSTUB): March radial-line model (spec §9.1).

Ported from qucsator msrstub ("March" model with "Giannini" effective
dimensions). The stub is a sector of angle phi; its input is the straight
edge of width Wi (feed width) at distance Wi/2/tan(phi/2) from the apex,
so the inner radius (apex -> input corners) is r_i = Wi / (2 sin(phi/2)) and
the outer radius r_o = Wi/2/tan(phi/2) + L.

The radial line of angle phi is a parallel-plate radial waveguide of height
h; its TEM-like mode gives the input impedance at r_i of a line open at r_o
(Bessel functions J0/J1, Y0/Y1). Fringing is included by effective radii:
r_ie from the effective feed width, r_oe from the circular-disc edge
correction (Wheeler/Shen: sqrt(1 + 2h/(pi eps_r r)(ln(pi r/2h) + 1.7726))).
"""
from __future__ import annotations

import math

import numpy as np
import skrf as rf
from scipy.special import jv, yv

from ..design import Substrate
from . import models as cm
from .models import C0, ETA0, MU0

EULER = math.e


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


def radial_stub_zin(freq: rf.Frequency, wi: float, length: float, angle: float, s: Substrate,
                    lossy: bool = True) -> np.ndarray:
    """Input impedance at the feed edge (March model, effective radii)."""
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
    if lossy:
        rs = np.sqrt(np.pi * f * MU0 / s.cond)                   # surface resistance
        ka = rs * math.sqrt(ee) / (ETA0 * h) + kb * s.tand / 2   # parallel-plate conductor + dielectric
    else:
        ka = 0.0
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

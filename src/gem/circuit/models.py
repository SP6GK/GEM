"""Circuit-model building blocks (spec §9). All networks use Z_REF port impedance.

Model set "ideal" (M3, first step; "hammerstad" discontinuities live in
gem.circuit.hammerstad):
- lines: scikit-rf MLine (Hammerstad-Jensen + Kirschning-Jansen dispersion,
  conductor and dielectric loss, frequency-invariant Er/TanD);
- junctions (tee, cross, bend): ideal node joined by line sections that span the
  junction copper drawn in the layout (reference plane -> junction centre), no
  parasitics;
- step: ideal thru (the impedance step comes from the adjacent lines);
- open end / gap: ideal open (no end-effect, no gap coupling);
- via: Goldfarb-Pucel inductance to ground;
- coupled lines: Kirschning-Jansen even/odd static model (no dispersion yet).
"""
from __future__ import annotations

import math

import numpy as np
import skrf as rf
from skrf.circuit import Circuit

from ..design import Substrate

Z_REF = 50.0
C0 = 299_792_458.0
ETA0 = 376.730313668
MU0 = 4e-7 * math.pi


# ---- generic networks ---------------------------------------------------

def _media(freq: rf.Frequency, z0, gamma) -> rf.media.DefinedGammaZ0:
    return rf.media.DefinedGammaZ0(frequency=freq, z0_port=Z_REF, z0=z0, gamma=gamma)


def thru(freq: rf.Frequency, name: str) -> rf.Network:
    n = _media(freq, Z_REF, 1j).thru()
    n.name = name
    return n


def one_port(freq: rf.Frequency, z: np.ndarray | complex | None, name: str) -> rf.Network:
    """1-port with impedance z to ground (None = open)."""
    if z is None:
        g = np.ones(len(freq))
    else:
        z = np.broadcast_to(np.asarray(z, dtype=complex), (len(freq),))
        g = (z - Z_REF) / (z + Z_REF)
    return rf.Network(frequency=freq, s=g.reshape(-1, 1, 1), z0=Z_REF, name=name)


def ideal_line(freq: rf.Frequency, z0: float, e_deg: float, f_ref: float, name: str) -> rf.Network:
    """Lossless TEM line with electrical length e_deg at f_ref."""
    gamma = 1j * math.radians(e_deg) * freq.f / f_ref       # per 'metre' of a 1 m line
    n = _media(freq, z0, gamma).line(1.0, "m")
    n.name = name
    return n


def mline_media(freq: rf.Frequency, w: float, s: Substrate, lossy: bool = True) -> rf.media.MLine:
    """Hammerstad-Jensen / Kirschning-Jansen line; with a wideband substrate (MSUBW)
    Er(f) and TanD(f) are passed per frequency."""
    if s.dielectric is not None:
        er, tand = s.er_f(freq.f), s.tand_f(freq.f)
    else:
        er, tand = s.er, s.tand
    return rf.media.MLine(frequency=freq, z0_port=Z_REF, w=w, h=s.h, t=s.t, ep_r=er,
                          tand=tand if lossy else 0.0, rho=1 / s.cond if lossy else 0.0, rough=0.0,
                          model="hammerstadjensen", disp="kirschningjansen", diel="frequencyinvariant")


def mline(freq: rf.Frequency, w: float, length: float, s: Substrate, name: str) -> rf.Network:
    n = mline_media(freq, w, s).line(length, "m")
    n.name = name
    return n


def junction(freq: rf.Frequency, arms: list[tuple[float, float]], s: Substrate, name: str) -> rf.Network:
    """Ideal node with one microstrip arm (width, length) per pin, pins in order."""
    node = []
    ports = []
    for i, (w, length) in enumerate(arms, 1):
        arm = mline(freq, w, length, s, f"{name}_arm{i}")
        node.append((arm, 0))
        ports.append([(Circuit.Port(freq, f"{name}_p{i}", z0=Z_REF), 0), (arm, 1)])
    net = Circuit(ports + [node]).network
    net.name = name
    return net


def via_inductance(h: float, d: float) -> float:
    """Goldfarb & Pucel (1991) via-hole inductance [H]; h substrate height, d drill diameter."""
    r = d / 2
    root = math.sqrt(r * r + h * h)
    return MU0 / (2 * math.pi) * (h * math.log((h + root) / r) + 1.5 * (r - root))


# ---- coupled microstrip (Kirschning & Jansen 1984, static) ---------------------

def hj_single(u: float, er: float) -> tuple[float, float]:
    """Hammerstad-Jensen static single microstrip, zero thickness: (Z0, eps_eff)."""
    a = 1 + math.log((u ** 4 + (u / 52) ** 2) / (u ** 4 + 0.432)) / 49 + math.log(1 + (u / 18.1) ** 3) / 18.7
    b = 0.564 * ((er - 0.9) / (er + 3)) ** 0.053
    eeff = (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / u) ** (-a * b)
    fu = 6 + (2 * math.pi - 6) * math.exp(-(30.666 / u) ** 0.7528)
    z_air = ETA0 / (2 * math.pi) * math.log(fu / u + math.sqrt(1 + 4 / u ** 2))
    return z_air / math.sqrt(eeff), eeff


def kj_coupled(u: float, g: float, er: float) -> tuple[float, float, float, float]:
    """Static even/odd parameters of symmetric coupled microstrip.

    u = W/h, g = S/h. Returns (Z0e, Z0o, eps_eff_e, eps_eff_o).
    Even/odd eps_eff after Hammerstad & Jensen (1980), impedances after
    Kirschning & Jansen (1984), as given in the Qucs technical documentation.
    """
    zl, eeff = hj_single(u, er)
    # even-mode effective permittivity
    v = u * (20 + g * g) / (10 + g * g) + g * math.exp(-g)
    ae = 1 + math.log((v ** 4 + (v / 52) ** 2) / (v ** 4 + 0.432)) / 49 + math.log(1 + (v / 18.1) ** 3) / 18.7
    be = 0.564 * ((er - 0.9) / (er + 3)) ** 0.053
    ee = (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / v) ** (-ae * be)
    # odd-mode effective permittivity
    ao = 0.7287 * (eeff - (er + 1) / 2) * (1 - math.exp(-0.179 * u))
    bo = 0.747 * er / (0.15 + er)
    co = bo - (bo - 0.207) * math.exp(-0.414 * u)
    do = 0.593 + 0.694 * math.exp(-0.562 * u)
    eo = ((er + 1) / 2 + ao - eeff) * math.exp(-co * g ** do) + eeff
    # impedances
    q1 = 0.8695 * u ** 0.194
    q2 = 1 + 0.7519 * g + 0.189 * g ** 2.31
    q3 = (0.1975 + (16.6 + (8.4 / g) ** 6) ** -0.387
          + math.log(g ** 10 / (1 + (g / 3.4) ** 10)) / 241)
    q4 = 2 * q1 / q2 / (u ** q3 * math.exp(-g) + (2 - math.exp(-g)) * u ** -q3)
    q5 = 1.794 + 1.14 * math.log(1 + 0.638 / (g + 0.517 * g ** 2.43))
    q6 = (0.2305 + math.log(g ** 10 / (1 + (g / 5.8) ** 10)) / 281.3
          + math.log(1 + 0.598 * g ** 1.154) / 5.1)
    q7 = (10 + 190 * g * g) / (1 + 82.3 * g ** 3)
    q8 = math.exp(-6.5 - 0.95 * math.log(g) - (g / 0.15) ** 5)
    q9 = math.log(q7) * (q8 + 1 / 16.5)
    q10 = q4 - q5 / q2 * math.exp(q6 * math.log(u) * u ** -q9)
    z0e = zl * math.sqrt(eeff / ee) / (1 - zl / ETA0 * math.sqrt(eeff) * q4)
    z0o = zl * math.sqrt(eeff / eo) / (1 - zl / ETA0 * math.sqrt(eeff) * q10)
    return z0e, z0o, ee, eo


def coupled_lines(freq: rf.Frequency, w: float, sgap: float, length: float, s: Substrate,
                  name: str, dispersion: bool = False) -> rf.Network:
    """4-port symmetric coupled lines; pins 1-2 line A, 4-3 line B (1 and 4 at x=0).

    dispersion=True adds Kirschning-Jansen (1984) frequency dependence of the
    even/odd Z0 and eeff (model set "hammerstad").
    """
    z0e, z0o, ee, eo = kj_coupled(w / s.h, sgap / s.h, s.er)
    f = freq.f
    if dispersion:
        from .hammerstad import kj_coupled_dispersion
        z0e, z0o, ee, eo = kj_coupled_dispersion(w / s.h, sgap / s.h, s.er, f * s.h * 1e-6, z0e, z0o, ee, eo)
    # conductor loss of an isolated line of the same width (approximation for both modes)
    # (scikit-rf's MLine divides by Er-1 in its dielectric-loss term, so keep Er > 1 here)
    alpha_c = np.real(mline_media(freq, w, Substrate(s.name, max(s.er, 1.001), s.h, s.t, 0.0, s.cond)).gamma)
    er_f, tand_f = np.full(len(f), s.er), np.full(len(f), s.tand)
    if s.dielectric is not None:
        # wideband substrate: the closed forms use the scalar Er (sweep centre); the Er(f)
        # variation is applied to both modes as the single line's eeff ratio
        er_f, tand_f = s.er_f(f), s.tand_f(f)
        ratio = (np.real(mline_media(freq, w, s, lossy=False).ep_reff_f)
                 / np.real(mline_media(freq, w, Substrate(s.name, s.er, s.h, s.t, 0.0, s.cond), lossy=False).ep_reff_f))
        ee, eo = ee * ratio, eo * ratio

    def mode(z0, eeff):
        k0 = 2 * np.pi * f / C0
        alpha_d = k0 * er_f / np.sqrt(eeff) * (eeff - 1) / (er_f - 1) * tand_f / 2 if s.er > 1 else 0 * f
        gamma = alpha_c + alpha_d + 1j * k0 * np.sqrt(eeff)
        return _media(freq, z0, gamma).line(length, "m").s      # (F, 2, 2): [left, right]

    se, so = mode(z0e, ee), mode(z0o, eo)
    a, b = (se + so) / 2, (se - so) / 2
    S = np.zeros((len(f), 4, 4), dtype=complex)
    L, R = 0, 1
    idx = {"1": (L, "A"), "2": (R, "A"), "3": (R, "B"), "4": (L, "B")}
    pins = ["1", "2", "3", "4"]
    for i, pi in enumerate(pins):
        for j, pj in enumerate(pins):
            (si, li), (sj, lj) = idx[pi], idx[pj]
            S[:, i, j] = (a if li == lj else b)[:, si, sj]
    return rf.Network(frequency=freq, s=S, z0=Z_REF, name=name)


def taper(freq: rf.Frequency, w1: float, w2: float, length: float, s: Substrate, name: str) -> rf.Network:
    """Linear taper W1 -> W2: cascade of uniform MLine sections (staircase approximation).

    Sections: at least 20 and each at most lambda_g/50 at the highest
    frequency, so the staircase error is far below the line-model accuracy.
    """
    lam = C0 / (freq.f.max() * math.sqrt(s.er))
    n = max(20, int(math.ceil(length / (lam / 50))))
    dl = length / n
    net = None
    for k in range(n):
        w = w1 + (w2 - w1) * (k + 0.5) / n
        sec = mline_media(freq, w, s).line(dl, "m")
        net = sec if net is None else net ** sec
    net.name = name
    return net

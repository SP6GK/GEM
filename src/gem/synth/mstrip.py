"""Microstrip synthesis: dimensions from electrical targets, with the same models
the circuit simulator uses ("hammerstad" set), so a synthesised element
reproduces its target in `gem sim` (spec §14.2).

All values SI. Single-line quantities include dispersion at the design
frequency (and Er(f) of a wideband substrate); coupled lines use the
Kirschning-Jansen even/odd model with dispersion like MCLIN.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
import skrf as rf
from scipy.optimize import brentq

from ..circuit import hammerstad as hm
from ..circuit import models as cm
from ..circuit.radial import radial_stub_zin
from ..design import Substrate

C0 = cm.C0
U_MIN, U_MAX = 0.02, 40.0          # W/H search range of the single-line synthesis
G_MIN, G_MAX = 0.01, 10.0          # S/H search range of coupled lines and gaps


class SynthError(ValueError):
    """A target that cannot be realised; the message is user-facing."""


def _quiet(fn):
    """Silence scikit-rf's divide warnings for lossless lines (rho = 0)."""
    import functools

    @functools.wraps(fn)
    def wrapper(*a, **k):
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            return fn(*a, **k)
    return wrapper


def _freq(f: float) -> rf.Frequency:
    return rf.Frequency.from_f([f], unit="Hz")


@_quiet
def line(w: float, sub: Substrate, f: float) -> tuple[float, float]:
    """(Z0, eps_eff) of a single line at f (lossless, dispersive)."""
    z, e = hm.line_props(_freq(f), w, sub)
    return float(z[0]), float(e[0])


def beta(w: float, sub: Substrate, f: float) -> float:
    return 2 * math.pi * f * math.sqrt(line(w, sub, f)[1]) / C0


def width(z0: float, sub: Substrate, f: float) -> float:
    """Strip width for characteristic impedance z0 at f."""
    lo, hi = U_MIN * sub.h, U_MAX * sub.h
    z_lo, z_hi = line(lo, sub, f)[0], line(hi, sub, f)[0]
    if not z_hi <= z0 <= z_lo:
        raise SynthError(f"{z0:.1f} Ω is outside the realisable range {z_hi:.1f}–{z_lo:.1f} Ω "
                         f"(W/H {U_MIN:g}–{U_MAX:g}) on this substrate")
    return math.exp(brentq(lambda lw: line(math.exp(lw), sub, f)[0] - z0, math.log(lo), math.log(hi),
                           xtol=1e-6))


def length(theta: float, w: float, sub: Substrate, f: float) -> float:
    """Physical length of electrical length theta [rad] at f."""
    return theta / beta(w, sub, f)


@_quiet
def open_end_dl(w: float, sub: Substrate, f: float) -> float:
    """Open-end extension (Kirschning-Jansen-Koster, as MOPEN)."""
    _, ee = line(w, sub, f)
    return float(hm.open_end_dl(w / sub.h, sub.at(f).er, ee)) * sub.h


def coupled(w: float, s: float, sub: Substrate, f: float) -> tuple[float, float, float, float]:
    """(Z0e, Z0o, eps_e, eps_o) at f, as the MCLIN circuit model (hammerstad set)."""
    sf = sub.at(f)
    z0e, z0o, ee, eo = cm.kj_coupled(w / sf.h, s / sf.h, sf.er)
    z0e, z0o, ee, eo = hm.kj_coupled_dispersion(w / sf.h, s / sf.h, sf.er, np.array([f * sf.h * 1e-6]),
                                                z0e, z0o, ee, eo)
    return float(np.ravel(z0e)[0]), float(np.ravel(z0o)[0]), float(np.ravel(ee)[0]), float(np.ravel(eo)[0])


def coupling(w: float, s: float, sub: Substrate, f: float) -> float:
    """Voltage coupling (Z0e - Z0o) / (Z0e + Z0o)."""
    ze, zo, _, _ = coupled(w, s, sub, f)
    return (ze - zo) / (ze + zo)


def coupled_beta(w: float, s: float, sub: Substrate, f: float) -> float:
    """Mean phase constant of the even and odd modes."""
    _, _, ee, eo = coupled(w, s, sub, f)
    return math.pi * f * (math.sqrt(ee) + math.sqrt(eo)) / C0


def gap_for_coupling(c: float, w: float, sub: Substrate, f: float, what: str = "") -> float:
    """Spacing S of coupled lines of width w with voltage coupling c."""
    lo, hi = G_MIN * sub.h, G_MAX * sub.h
    c_max, c_min = coupling(w, lo, sub, f), coupling(w, hi, sub, f)
    if not c_min <= c <= c_max:
        raise SynthError(f"{what}coupling {20 * math.log10(max(c, 1e-9)):.1f} dB is outside "
                         f"{20 * math.log10(c_min):.1f}…{20 * math.log10(c_max):.1f} dB for W={w * 1e3:.3f} mm "
                         f"(S/H {G_MIN:g}–{G_MAX:g})")
    return math.exp(brentq(lambda ls: coupling(w, math.exp(ls), sub, f) - c, math.log(lo), math.log(hi),
                           xtol=1e-6))


def coupled_ws(z0e: float, z0o: float, sub: Substrate, f: float, what: str = "") -> tuple[float, float]:
    """(W, S) of coupled lines with even/odd impedances z0e, z0o at f."""
    if not z0e > z0o > 0:
        raise SynthError(f"{what}needs Z0e > Z0o > 0 (got {z0e:.1f} / {z0o:.1f} Ω)")
    ratio, zm = z0e / z0o, math.sqrt(z0e * z0o)
    g_lo, g_hi = G_MIN * sub.h, G_MAX * sub.h

    def r_of(w, ls):
        ze, zo, _, _ = coupled(w, math.exp(ls), sub, f)
        return ze / zo - ratio

    def s_for(w):                    # None: ratio not reachable at this width (Z0e/Z0o falls with W)
        if r_of(w, math.log(g_lo)) < 0:
            return None
        if r_of(w, math.log(g_hi)) > 0:
            return g_hi
        return math.exp(brentq(lambda ls: r_of(w, ls), math.log(g_lo), math.log(g_hi), xtol=1e-7))

    def zmean(lw):                   # decreasing in W; unreachable (too wide) counts as too low
        w = math.exp(lw)
        sw = s_for(w)
        if sw is None:
            return -1e9
        ze, zo, _, _ = coupled(w, sw, sub, f)
        return math.sqrt(ze * zo) - zm

    lo, hi = math.log(0.05 * sub.h), math.log(10 * sub.h)
    if zmean(hi) > 0:
        raise SynthError(f"{what}Z0e/Z0o = {z0e:.1f}/{z0o:.1f} Ω needs W/H > 10")
    if zmean(lo) < 0:
        raise SynthError(f"{what}Z0e/Z0o = {z0e:.1f}/{z0o:.1f} Ω needs S/H < {G_MIN:g} or W/H < 0.05 "
                         f"(coupling too tight for this substrate)")
    w = math.exp(brentq(zmean, lo, hi, xtol=1e-7))
    sw = s_for(w)
    if sw is None or abs(zmean(math.log(w))) > 0.01 * zm:
        raise SynthError(f"{what}Z0e/Z0o = {z0e:.1f}/{z0o:.1f} Ω needs S/H < {G_MIN:g} "
                         f"(coupling too tight for this substrate)")
    return w, sw


@_quiet
def gap_for_cs(cs: float, w: float, sub: Substrate, f: float, what: str = "") -> float:
    """Gap spacing S of an MGAP of width w with series capacitance cs (EM-fitted model)."""
    sf = sub.at(f)
    fr = _freq(f)
    lo, hi = G_MIN * sub.h, 3 * sub.h
    c_of = lambda ls: hm.gap_caps(fr, w, w, math.exp(ls), sf)[0]   # noqa: E731
    if cs > c_of(math.log(lo)):
        raise SynthError(f"{what}series C {cs * 1e15:.1f} fF needs a gap below S/H = {G_MIN:g} "
                         f"(bandwidth too wide for end coupling)")
    if cs < c_of(math.log(hi)):
        return hi
    return math.exp(brentq(lambda ls: c_of(ls) - cs, math.log(lo), math.log(hi), xtol=1e-7))


@_quiet
def gap_shunt_c(w: float, s: float, sub: Substrate, f: float) -> tuple[float, float]:
    """(Cs, Cp) of a symmetric gap (Cp per side)."""
    cs, c1, _, _ = hm.gap_caps(_freq(f), w, w, s, sub.at(f))
    return float(cs), float(np.ravel(c1)[0])


@_quiet
def step_lc(w1: float, w2: float, sub: Substrate, f: float) -> tuple[float, float, float]:
    """(L1, C, L2) of an MSTEP (Gupta, clamped like the circuit model)."""
    l1, c, l2 = hm.step_lc(_freq(f), w1, w2, sub.at(f))
    return float(np.ravel(l1)[0]), float(c), float(np.ravel(l2)[0])


@_quiet
def tee_arms(wa: float, wb: float, w3: float, sub: Substrate, f: float) -> tuple[float, float, float]:
    """Arm lengths (la, lb, l2) of the Hammerstad MTEE model at f: the junction's electrical
    extent along the main line (pin 1 / pin 2 side) and into the branch, as the circuit model
    places its reference planes. A wide branch on a narrow line gives la << W3/2."""
    c, _ = hm.tee_factors(wa, wb, w3, sub.h)
    _, la, lb, l2 = hm.tee_core(_freq(f), wa, wb, w3, sub.at(f), c[3])
    return float(np.ravel(la)[0]) + c[0], float(np.ravel(lb)[0]) + c[1], float(np.ravel(l2)[0]) + c[2]


@_quiet
def tee_shunt_b(wa: float, wb: float, w3: float, y_pin3: complex, sub: Substrate, f: float) -> float:
    """Shunt susceptance the MTEE model presents on the main line (between its reference planes
    la/lb) when its branch pin is loaded by y_pin3: includes the branch arm l2, the junction
    susceptance and the turns ratios of the Hammerstad core (ABCD C element)."""
    from ..circuit.models import Z_REF
    c, _ = hm.tee_factors(wa, wb, w3, sub.h)
    S, _, _, l2 = hm.tee_core(_freq(f), wa, wb, w3, sub.at(f), c[3])
    l2 = l2 + c[2]
    S = S[0]
    z3, _ = line(w3, sub, f)
    t = math.tan(beta(w3, sub, f) * float(np.ravel(l2)[0]))
    y3 = (y_pin3 + 1j * t / z3) / (1 + 1j * z3 * y_pin3 * t)
    gam = (1 / Z_REF - y3) / (1 / Z_REF + y3)
    s2 = S[:2, :2] + np.outer(S[:2, 2], S[2, :2]) * gam / (1 - S[2, 2] * gam)
    abcd = rf.network.s2a(s2[None], Z_REF)[0]
    return float(abcd[1, 0].imag)


@_quiet
def solve_stub(y_of_len, wa: float, wb: float, w3: float, sub: Substrate, f: float, target_b: float,
               l0: float, what: str = "", lo: float | None = None, hi: float | None = None) -> float:
    """Stub length whose MTEE + stub model gives the shunt susceptance target_b at f.
    y_of_len(L) is the stub admittance at the tee branch pin; l0 the closed-form estimate.
    The root closest to l0 within [lo, hi] (default 0.3·l0 .. 1.7·l0) is returned."""
    lo = lo if lo is not None else 0.3 * l0
    hi = hi if hi is not None else 1.7 * l0
    lo = max(lo, 1e-6)
    fn = lambda L: tee_shunt_b(wa, wb, w3, y_of_len(L), sub, f) - target_b   # noqa: E731
    ls = np.linspace(lo, hi, 81)
    vs = [fn(v) for v in ls]
    roots = []
    for i in range(len(ls) - 1):
        a, c = vs[i], vs[i + 1]
        if np.isfinite(a) and np.isfinite(c) and a * c < 0:
            r = brentq(fn, ls[i], ls[i + 1], xtol=1e-10)
            if abs(fn(r)) < 1e-6:                  # a jump through a pole is not a root
                roots.append(r)
    if not roots:
        raise SynthError(f"{what}no stub length between {lo * 1e3:.2f} and {hi * 1e3:.2f} mm gives the "
                         f"required susceptance with the MTEE junction")
    return min(roots, key=lambda r: abs(r - l0))


def open_stub_y(w: float, sub: Substrate, f: float):
    """L -> admittance of an MLIN of length L ended by MOPEN (open-end C), lossless."""
    z, _ = line(w, sub, f)
    bt, dl = beta(w, sub, f), open_end_dl(w, sub, f)
    return lambda L: 1j * math.tan(bt * (L + dl)) / z


def shorted_stub_y(w: float, via_d: float, sub: Substrate, f: float):
    """L -> admittance of an MLIN of length L ended by an MVIA (GEM's via model), lossless."""
    z, _ = line(w, sub, f)
    bt = beta(w, sub, f)
    ze = 2j * math.pi * f * via_inductance(sub, via_d, w)
    return lambda L: 1 / (z * (ze + 1j * z * math.tan(bt * L)) / (z + 1j * ze * math.tan(bt * L)))


@_quiet
def bend_phase(w: float, sub: Substrate, f: float, miter: float = 0.0) -> float:
    """Electrical length [rad] of a 90° MBEND (Gupta L-C-L; mitred: the circuit model's fit) on a
    line of width w."""
    l, c = hm.bend90_lc(w, sub.at(f), miter)
    z, _ = line(w, sub, f)
    om = 2 * math.pi * f
    return (om * 2 * l / z + om * c * z) / 2


@_quiet
def uturn_half(w: float, ga: float, sub: Substrate, f: float) -> float:
    """Equivalent electrical length [rad] of half a hairpin U-turn (square MBEND + line ga/2) ending
    at the resonator centre. The fundamental of a λ/2 resonator has a voltage null there
    (virtual short), so the bend's series L counts fully and its shunt C hardly at all; the
    half U is evaluated as a shorted structure: Z = jZr tan(phi)."""
    l, c = hm.bend90_lc(w, sub.at(f), 0.0)
    z, _ = line(w, sub, f)
    om = 2 * math.pi * f
    zl = 1j * z * math.tan(beta(w, sub, f) * ga / 2) + 1j * om * l     # line to the short + inner L
    zin = 1j * om * l + 1 / (1j * om * c + 1 / zl)                      # outer L + shunt C
    return math.atan(zin.imag / z)


def via_inductance(sub: Substrate, d: float, w: float | None = None) -> float:
    """Inductance of a via (drill d) at the end of a line of width w, as GEM's circuit model has it
    (Goldfarb-Pucel x the EM factor of the hammerstad set)."""
    from ..circuit import hammerstad as hm
    return cm.via_inductance(sub.h, d) * hm.via_factors(w, d, sub.h)[0]


@_quiet
def radial_y(wi: float, length_: float, angle_deg: float, sub: Substrate, f) -> np.ndarray:
    """Input admittance of an MRSTUB (March model, lossless) at frequencies f."""
    fr = rf.Frequency.from_f(np.atleast_1d(f), unit="Hz")
    return 1 / radial_stub_zin(fr, wi, length_, math.radians(angle_deg), sub, lossy=False)


@_quiet
def radial_length(b: float, wi: float, angle_deg: float, arm: float, sub: Substrate, f: float,
                  what: str = "") -> float:
    """Radial-stub length L whose input susceptance, seen through a line of width wi and
    length `arm` (the tee branch arm), is b at f."""
    zw, _ = line(wi, sub, f)
    bt = beta(wi, sub, f) * arm

    def b_of(l_):
        y = complex(radial_y(wi, l_, angle_deg, sub, f)[0])
        t = math.tan(bt)
        y_in = (y + 1j * t / zw) / (1 + 1j * zw * y * t)
        return y_in.imag

    # B grows with L up to the first stub resonance; bracket below it
    ls = np.geomspace(0.02 * sub.h, 0.6 * C0 / f, 200)
    bs = [b_of(v) for v in ls]
    k = next((i for i in range(1, len(bs)) if bs[i] < bs[i - 1]), len(bs))
    if b <= bs[0] or b >= max(bs[:k]):
        raise SynthError(f"{what}radial stub cannot give B = {b * 1e3:.2f} mS at {f / 1e9:g} GHz "
                         f"(range {bs[0] * 1e3:.2f}–{max(bs[:k]) * 1e3:.2f} mS; change Angle or Wi)")
    i = next(i for i in range(k) if bs[i] >= b)
    return brentq(lambda v: b_of(v) - b, ls[i - 1], ls[i], xtol=1e-9)

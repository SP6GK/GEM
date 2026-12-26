"""Model set "hammerstad": microstrip discontinuity models (spec §9.1).

Closed-form models as implemented in qucsator (Qucs technical documentation),
ported to numpy. Reference planes coincide with the §6.3 layout pins.

- open end      Kirschning, Jansen, Koster (1981) end extension dL
                -> C_end = dL * sqrt(eeff(f)) / (c0 * Z0(f))
- gap           pi-network: series Cs from an openEMS characterisation table
                (M6, + copper side-wall term), shunt C1/C2 Kirschning, Jansen, Koster
- step          Gupta, Garg, Bahl: shunt C at the step, series L split by the
                per-unit-length inductance of the two lines
- 90° bend      T-network L-C-L; L and C from an openEMS characterisation table (square and mitred); Gupta fits without it
- tee           Hammerstad (1981): transformers + shunt susceptance + arm lines
- cross         Gupta/Wheeler with qucsator's asymmetric extension and
                Er correction
- coupled lines Kirschning & Jansen (1984) dispersion of even/odd eeff and Z0

Line parameters (Z0(f), eeff(f)) come from the same scikit-rf MLine used for
MLIN (Hammerstad-Jensen + Kirschning-Jansen dispersion).
"""
from __future__ import annotations

import functools
import math

import numpy as np
import skrf as rf
from skrf.circuit import Circuit

from ..design import Substrate
from . import models as cm
from .models import C0, ETA0, Z_REF

EPS0 = 8.8541878128e-12
MU0 = 4e-7 * math.pi

TINY = 1e-30


# ---- helpers ----------------------------------------------------------------

def line_props(freq: rf.Frequency, w: float, s: Substrate, er: float | None = None):
    """Real, dispersive (Z0(f), eeff(f)) of a lossless microstrip of width w."""
    sub = s if er is None else Substrate(s.name, er, s.h, s.t, 0.0, s.cond)
    m = cm.mline_media(freq, w, sub, lossy=False)
    return np.real(m.z0_characteristic), np.real(m.ep_reff_f)


def _abcd_network(freq: rf.Frequency, abcd: np.ndarray, name: str) -> rf.Network:
    return rf.Network(frequency=freq, s=rf.network.a2s(abcd, Z_REF), z0=Z_REF, name=name)


def _series(z: np.ndarray) -> np.ndarray:
    a = np.zeros((len(z), 2, 2), dtype=complex)
    a[:, 0, 0] = a[:, 1, 1] = 1
    a[:, 0, 1] = z
    return a


def _shunt(y: np.ndarray) -> np.ndarray:
    a = np.zeros((len(y), 2, 2), dtype=complex)
    a[:, 0, 0] = a[:, 1, 1] = 1
    a[:, 1, 0] = y
    return a


def _tee_lcl(freq: rf.Frequency, l1, c, l2, name: str) -> rf.Network:
    """Series L1 - shunt C - series L2 (all may be arrays)."""
    w = 2 * np.pi * freq.f
    a = _series(1j * w * l1) @ _shunt(1j * w * c) @ _series(1j * w * l2)
    return _abcd_network(freq, a, name)


def _attach_lines(core: rf.Network, lines: list[rf.Network], name: str) -> rf.Network:
    """External port k -> lines[k] (port 0 outer, port 1 inner) -> core port k."""
    freq = core.frequency
    cnx = []
    for k, ln in enumerate(lines):
        cnx.append([(Circuit.Port(freq, f"{name}_p{k + 1}", z0=Z_REF), 0), (ln, 0)])
        cnx.append([(ln, 1), (core, k)])
    net = Circuit(cnx).network
    net.name = name
    return net


# ---- open end ---------------------------------------------------------------

def open_end_dl(u: float, er: float, eeff):
    """Kirschning/Jansen/Koster end extension dL/h (eeff may be dispersive)."""
    q6 = eeff ** 0.81
    q7 = u ** 0.8544
    q1 = 0.434907 * (q6 + 0.26) / (q6 - 0.189) * (q7 + 0.236) / (q7 + 0.87)
    q2 = u ** 0.371 / (2.358 * er + 1) + 1
    q3 = np.arctan(0.084 * u ** (1.9413 / q2)) * 0.5274 / eeff ** 0.9236 + 1
    q4 = 0.0377 * (6 - 5 * math.exp(0.036 * (1 - er))) * math.atan(0.067 * u ** 1.456) + 1
    q5 = 1 - 0.218 * math.exp(-7.5 * u)
    return q1 * q3 * q5 / q4


def open_end_c(freq: rf.Frequency, w: float, s: Substrate) -> np.ndarray:
    zl, ee = line_props(freq, w, s)
    return open_end_dl(w / s.h, s.er, ee) * s.h * np.sqrt(ee) / (C0 * zl)


def open_end(freq: rf.Frequency, w: float, s: Substrate, name: str) -> rf.Network:
    c = open_end_c(freq, w, s)
    return cm.one_port(freq, 1 / (2j * np.pi * freq.f * c), name)


# ---- gap ----------------------------------------------------------------------

def _kjk_cs(w1: float, w2: float, sgap: float, s: Substrate) -> float:
    """Kirschning-Jansen-Koster series gap capacitance (w1 <= w2)."""
    r, u, g = w2 / w1, w1 / s.h, sgap / s.h
    q5 = 1.23 / (1 + 0.12 * (r - 1) ** 0.9)
    q1 = 0.04598 * (0.03 + u ** q5) * (0.272 + 0.07 * s.er)
    return 5e-10 * s.h * math.exp(-1.86 * g) * q1 * (1 + 4.19 * (1 - math.exp(-0.785 * math.sqrt(1 / u) * r)))


def gap_caps_kjk(freq: rf.Frequency, w1: float, w2: float, sgap: float, s: Substrate):
    """(Cs series, C1 shunt at pin 1, C2 shunt at pin 2), Kirschning-Jansen-Koster."""
    flip = w2 < w1
    if flip:
        w1, w2 = w2, w1
    c1 = open_end_c(freq, w1, s)
    c2 = open_end_c(freq, w2, s)
    r, u, g = w2 / w1, w1 / s.h, sgap / s.h
    q2 = 0.107 * (u + 9) * g ** 3.23 + 2.09 * g ** 1.05 * (1.5 + 0.3 * u) / (1 + 0.6 * u)
    q3 = math.exp(-0.5978 * r ** 1.35) - 0.55
    q4 = math.exp(-0.5978 * r ** -1.35) - 0.55
    cs = _kjk_cs(w1, w2, sgap, s)
    c1 = c1 * (q2 + q3) / (q2 + 1)
    c2 = c2 * (q2 + q4) / (q2 + 1)
    if flip:
        c1, c2 = c2, c1
    return cs, c1, c2


def _lagrange3(xs, ys, x: float) -> float:
    (x0, x1, x2), (y0, y1, y2) = xs, ys
    return (y0 * (x - x1) * (x - x2) / ((x0 - x1) * (x0 - x2)) + y1 * (x - x0) * (x - x2) / ((x1 - x0) * (x1 - x2))
            + y2 * (x - x0) * (x - x1) / ((x2 - x0) * (x2 - x1)))


def gap_cs_em(w: float, sgap: float, s: Substrate) -> tuple[float, bool]:
    """EM-characterised series capacitance of a symmetric gap, sheet metal (M6).

    Interpolates the openEMS table (gem.circuit.gap_table): natural cubic
    spline in ln(S/H), quadratic in ln(W/H) and ln(Er). Outside the table the
    EM/KJK ratio at the nearest table point is applied to KJK. Returns
    (Cs, inside_table).
    """
    from scipy.interpolate import CubicSpline
    from . import gap_table as gt
    g, u, er = sgap / s.h, w / s.h, s.er

    def clamp(v, axis):
        return min(max(v, axis[0]), axis[-1])
    gc, uc, ec = clamp(g, gt.G), clamp(u, gt.U), clamp(er, gt.ER)
    inside = (gc, uc, ec) == (g, u, er)
    lg = [math.log(v) for v in gt.G]
    per_u = [[float(CubicSpline(lg, gt.LN_CS[i][j], bc_type="natural")(math.log(gc))) for j in range(3)]
             for i in range(3)]
    lu, le = [math.log(v) for v in gt.U], [math.log(v) for v in gt.ER]
    per_er = [_lagrange3(lu, per_u[i], math.log(uc)) for i in range(3)]
    val = _lagrange3(le, per_er, math.log(ec))
    sc = Substrate(s.name, ec, s.h, s.t, s.tand, s.cond)
    cs_table = EPS0 * uc * s.h * math.exp(val)
    if inside:
        return cs_table, True
    ratio = cs_table / _kjk_cs(uc * s.h, uc * s.h, gc * s.h, sc)
    return ratio * _kjk_cs(w, w, sgap, s), False


def gap_caps(freq: rf.Frequency, w1: float, w2: float, sgap: float, s: Substrate):
    """(Cs, C1, C2, inside_table) of the "hammerstad" gap model (M6):

    Cs from the openEMS table (sheet metal) plus the side-wall capacitance of
    the copper thickness, eps0 * T * W / S (verified in EM for 35 um copper);
    C1, C2 Kirschning-Jansen-Koster (EM extraction of the shunt part was not
    accurate enough to improve on it, spec §13).
    """
    _, c1, c2 = gap_caps_kjk(freq, w1, w2, sgap, s)
    w = math.sqrt(w1 * w2)
    cs, inside = gap_cs_em(w, sgap, s)
    return cs + EPS0 * s.t * w / sgap, c1, c2, inside


def gap(freq: rf.Frequency, w: float, sgap: float, s: Substrate, name: str) -> rf.Network:
    cs, c1, c2, _ = gap_caps(freq, w, w, sgap, s)
    jw = 2j * np.pi * freq.f
    y = np.empty((len(freq), 2, 2), dtype=complex)
    y[:, 0, 0] = jw * (c1 + cs)
    y[:, 1, 1] = jw * (c2 + cs)
    y[:, 0, 1] = y[:, 1, 0] = -jw * cs
    return rf.Network(frequency=freq, s=rf.network.y2s(y, Z_REF), z0=Z_REF, name=name)


# ---- step ---------------------------------------------------------------------

STEP_R_MAX_C, STEP_R_MAX_L = 3.5, 5.0      # Gupta fit ranges of W_wide/W_narrow (used without the EM table)


def step_excess(w1: float, w2: float, s: Substrate) -> tuple[float, float, list[str]] | None:
    """EM-characterised (L [H], C [F], notes) of a width step (gem.circuit.step_table; tools/step_sweep.py).

    Linear in W/H and Er (as the parallel-plate part of C is); a cell on the diagonal W1 = W2 is split into two triangles, so that equal
    widths give exactly zero. Inputs outside the table are clamped (note). None without a table."""
    try:
        from . import step_table as st
    except ImportError:
        return None
    notes, lo, hi = [], min(w1, w2) / s.h, max(w1, w2) / s.h
    if lo == hi:
        return 0.0, 0.0, notes

    def locate(v, axis, what, tol):
        if v < axis[0] * (1 - tol) or v > axis[-1] * (1 + tol):
            notes.append(f"MSTEP model: {what}={v:.3g} outside the EM table {axis[0]:g}..{axis[-1]:g}, clamped")
        v = min(max(v, axis[0]), axis[-1])
        i = min(max(int(np.searchsorted(axis, v)) - 1, 0), len(axis) - 2)
        return i, (v - axis[i]) / (axis[i + 1] - axis[i])

    (i, a), (j, b) = locate(lo, st.U, "W/H", 0.02), locate(hi, st.U, "W/H", 0.02)
    k, c = locate(s.er, st.ER, "Er", 0.02)

    def value(tab):
        def plane(g):
            if i == j:                                   # a <= b: between (i, i), (i, i+1) and (i+1, i+1)
                return g[i][i] * (1 - b) + g[i][i + 1] * (b - a) + g[i + 1][i + 1] * a
            return ((g[i][j] * (1 - b) + g[i][j + 1] * b) * (1 - a) + (g[i + 1][j] * (1 - b) + g[i + 1][j + 1] * b) * a)
        return plane(tab[k]) * (1 - c) + plane(tab[k + 1]) * c
    return value(st.L) * MU0 * s.h, value(st.C) * EPS0 * s.h, notes


def step_lc(freq: rf.Frequency, w1: float, w2: float, s: Substrate):
    """(L1, C, L2) of a width step: total L and C from the EM table, L split by the per-unit-length L of the
    two lines. Without the table the Gupta fits, clamped at >= 0 and held at the ends of their ratio ranges.
    """
    z1, e1 = line_props(freq, w1, s)
    z2, e2 = line_props(freq, w2, s)
    lw1, lw2 = z1 * np.sqrt(e1) / C0, z2 * np.sqrt(e2) / C0       # per-unit-length L
    em = step_excess(w1, w2, s)
    if em is not None:
        ls, c = em[0], em[1]
    else:
        r = max(w1, w2) / min(w1, w2)
        rc, rl = min(r, STEP_R_MAX_C), min(r, STEP_R_MAX_L)
        t1 = math.log10(s.er)
        c = max(0.0, math.sqrt(w1 * w2) * (rc * (10.1 * t1 + 2.33) - 12.6 * t1 - 3.17) * 1e-12)
        ls = max(0.0, s.h * ((rl - 1) * (40.5 + 0.2 * (rl - 1)) - 75 * math.log10(rl)) * 1e-9)
    return ls * lw1 / (lw1 + lw2), c, ls * lw2 / (lw1 + lw2)


def step(freq: rf.Frequency, w1: float, w2: float, s: Substrate, name: str) -> rf.Network:
    l1, c, l2 = step_lc(freq, w1, w2, s)
    return _tee_lcl(freq, l1, np.full(len(freq), c), l2, name)


# ---- 90° bends ----------------------------------------------------------------

def corner_lc(w: float, s: Substrate) -> tuple[float, float]:
    """Square 90° corner (Gupta): (L per side, shunt C)."""
    u = w / s.h
    c = w * ((10.35 * s.er + 2.5) * u + (2.6 * s.er + 5.64)) * 1e-12
    l = 220 * s.h * (1 - 1.35 * math.exp(-0.18 * u ** 1.39)) * 1e-9
    return l, c


def mitred_lc(w: float, s: Substrate) -> tuple[float, float]:
    """Mitred (~50 %) 90° bend (Gupta): (L per side, shunt C)."""
    u = w / s.h
    c = w * ((3.93 * s.er + 0.62) * u + (7.6 * s.er + 3.80)) * 1e-12
    l = 440 * s.h * (1 - 1.062 * math.exp(-0.177 * u ** 0.947)) * 1e-9
    return l, c


MITRE_FIT = 0.5            # mitre fraction the Gupta mitred-bend fit stands for


def bend90_gupta(w: float, s: Substrate, miter: float) -> tuple[float, float]:
    """(L per side, C): linear blend between the square corner (M=0) and the mitred fit (M>=0.5)."""
    lq, cq = corner_lc(w, s)
    lm, cmit = mitred_lc(w, s)
    k = min(miter / MITRE_FIT, 1.0)
    return lq + k * (lm - lq), cq + k * (cmit - cq)


@functools.lru_cache(maxsize=256)
def _bend_table(u: float, miter: float, er: float) -> tuple[float, float]:
    """(total L in mu0 H, C in units of a line of length W) inside the EM table: monotone cubic in log W/H and in the
    mitre, linear in log Er."""
    from scipy.interpolate import PchipInterpolator
    from . import bend_table as bt
    k = min(max(int(np.searchsorted(bt.ER, er)) - 1, 0), len(bt.ER) - 2)
    a = math.log(er / bt.ER[k]) / math.log(bt.ER[k + 1] / bt.ER[k])
    out = []
    for tab in (bt.L, bt.C):
        g = (1 - a) * np.array(tab[k]) + a * np.array(tab[k + 1])                      # (miter, u)
        out.append(float(PchipInterpolator(bt.MITER, PchipInterpolator(np.log(bt.U), g, axis=1)(math.log(u)))(miter)))
    return out[0], out[1]


def bend_em(w: float, s: Substrate, miter: float) -> tuple[float, float, list[str]] | None:
    """EM-characterised (L per side [H], C [F], notes) of a 90° bend (gem.circuit.bend_table; tools/bend_sweep.py);
    inputs outside the table are clamped (note). None without a table."""
    try:
        from . import bend_table as bt
    except ImportError:
        return None
    notes, v = [], []
    for x, axis, what in ((w / s.h, bt.U, "W/H"), (miter, bt.MITER, "Miter"), (s.er, bt.ER, "Er")):
        if x < axis[0] * 0.98 or x > axis[-1] * 1.02:
            notes.append(f"MBEND model: {what}={x:.3g} outside the EM table {axis[0]:g}..{axis[-1]:g}, clamped")
        v.append(min(max(x, axis[0]), axis[-1]))
    l, c = _bend_table(*v)
    z, e = cm.hj_single(w / s.h, s.er)
    return l * MU0 * s.h / 2, c * w * math.sqrt(e) / (z * C0), notes


def bend90_lc(w: float, s: Substrate, miter: float) -> tuple[float, float]:
    """(L per side, C) of a 90° bend: the EM table, or the Gupta fits without it."""
    em = bend_em(w, s, miter)
    return em[:2] if em is not None else bend90_gupta(w, s, miter)


def bend90(freq: rf.Frequency, w: float, s: Substrate, miter: float, name: str) -> rf.Network:
    l, c = bend90_lc(w, s, miter)
    n = len(freq)
    return _tee_lcl(freq, np.full(n, l), np.full(n, c), np.full(n, l), name)


# ---- T-junction (Hammerstad) --------------------------------------------------

def tee_core(freq: rf.Frequency, wa: float, wb: float, w2: float, s: Substrate):
    """Hammerstad tee: (S core, La, Lb, L2 arrays). Main arm a = pin 1, b = pin 2, branch = pin 3."""
    f = freq.f
    zla, era = line_props(freq, wa, s)
    zlb, erb = line_props(freq, wb, s)
    zl2, er2 = line_props(freq, w2, s)
    h, er = s.h, s.er
    da_ = ETA0 / zla * h / np.sqrt(era)            # parallel-plate equivalent widths
    db_ = ETA0 / zlb * h / np.sqrt(erb)
    d2_ = ETA0 / zl2 * h / np.sqrt(er2)
    fpa = 0.4e6 * zla / h                           # first higher-order mode cut-offs
    fpb = 0.4e6 * zlb / h
    lda = C0 / np.sqrt(era) / f
    ldb = C0 / np.sqrt(erb) / f
    da = 0.055 * d2_ * zla / zl2 * (1 - 2 * zla / zl2 * (f / fpa) ** 2)
    db = 0.055 * d2_ * zlb / zl2 * (1 - 2 * zlb / zl2 * (f / fpb) ** 2)
    la = 0.5 * w2 - da
    lb = 0.5 * w2 - db
    r = np.sqrt(zla * zlb) / zl2
    q = f ** 2 / fpa / fpb
    d2 = np.sqrt(da_ * db_) * (0.5 - r * (0.05 + 0.7 * np.exp(-1.6 * r) + 0.25 * r * q - 0.17 * np.log(r)))
    l2 = 0.5 * max(wa, wb) - d2
    ta2 = np.maximum(1 - np.pi * (f / fpa) ** 2 * ((zla / zl2) ** 2 / 12 + (0.5 - d2 / da_) ** 2), TINY)
    tb2 = np.maximum(1 - np.pi * (f / fpb) ** 2 * ((zlb / zl2) ** 2 / 12 + (0.5 - d2 / db_) ** 2), TINY)
    bt = (5.5 * (er + 2) / er * 0.5 * (da * da_ / (ta2 * lda) + db * db_ / (tb2 * ldb)) / (d2_ * zl2)
          * (1 + 0.9 * np.log(r) + 4.5 * r * q - 4.4 * np.exp(-1.3 * r) - 20 * (zl2 / ETA0) ** 2))
    jb = 1j * bt * Z_REF
    n1 = ta2 * (1 + 1 / tb2 + jb)
    n2 = tb2 * (1 + 1 / ta2 + jb)
    n3 = 1 / ta2 + 1 / tb2 + jb
    S = np.empty((len(f), 3, 3), dtype=complex)
    S[:, 0, 0] = (1 - n1) / (1 + n1)
    S[:, 1, 1] = (1 - n2) / (1 + n2)
    S[:, 2, 2] = (1 - n3) / (1 + n3)
    S[:, 0, 2] = S[:, 2, 0] = 2 * np.sqrt(ta2) / (1 + n1)
    S[:, 1, 2] = S[:, 2, 1] = 2 * np.sqrt(tb2) / (1 + n2)
    S[:, 0, 1] = S[:, 1, 0] = 2 / (np.sqrt(ta2 * tb2) * (1 + jb) + np.sqrt(ta2 / tb2) + np.sqrt(tb2 / ta2))
    return S, la, lb, l2


def tee_junction(freq: rf.Frequency, wa: float, wb: float, w2: float, s: Substrate, corr=None):
    """(S core referenced to Z_REF, La, Lb, L2 arrays): the Hammerstad tee with the EM-characterised corrections
    corr = (dLa, dLb, dL2, M) of tee_factors: reference-plane shifts and a mutual inductance between the branch
    and each main arm (the current turning the corner takes a shorter path than Hammerstad's junction has)."""
    da, db, d2, m = tee_factors(wa, wb, w2, s.h)[0] if corr is None else corr
    S, la, lb, l2 = tee_core(freq, wa, wb, w2, s)
    if m:
        i = np.eye(3)
        c = S * (1 - 1e-7)                                   # an ideal node has no admittance matrix
        y = np.linalg.solve(i + c, i - c)
        z = 1j * 2 * np.pi * freq.f[:, None, None] * m / Z_REF * np.array([[0, 0, 1], [0, 0, 1], [1, 1, 0]])
        y = np.linalg.solve(i + y @ z, y)
        S = np.linalg.solve(i + y, i - y)
    return S, la + da, lb + db, l2 + d2


def tee(freq: rf.Frequency, wa: float, wb: float, w2: float, s: Substrate, name: str, corr=None) -> rf.Network:
    S, la, lb, l2 = tee_junction(freq, wa, wb, w2, s, corr)
    core = rf.Network(frequency=freq, s=S, z0=Z_REF, name=f"{name}_core")
    lines = [_var_line(freq, wa, la, s, f"{name}_a"), _var_line(freq, wb, lb, s, f"{name}_b"),
             _var_line(freq, w2, l2, s, f"{name}_2")]
    return _attach_lines(core, lines, name)


def _var_line(freq: rf.Frequency, w: float, length: np.ndarray, s: Substrate, name: str) -> rf.Network:
    """Lossy line section, length per frequency point (may be negative: plane shift)."""
    m = cm.mline_media(freq, w, s)
    g, z = m.gamma, m.z0_characteristic
    a = np.empty((len(freq), 2, 2), dtype=complex)
    a[:, 0, 0] = a[:, 1, 1] = np.cosh(g * length)
    a[:, 0, 1] = z * np.sinh(g * length)
    a[:, 1, 0] = np.sinh(g * length) / z
    return _abcd_network(freq, a, name)


# ---- cross (Gupta / Wheeler, qucsator variant) ---------------------------------

def _cross_cap(w1: float, h: float, w2: float) -> float:
    u1, u2 = w1 / h, w2 / h
    x = math.log10(u1) * (86.6 * u2 - 30.9 * math.sqrt(u2) + 367) + u2 ** 3 + 74 * u2 + 130
    return 1e-12 * w1 * (0.25 * x * u1 ** (-1 / 3) - 60 + 1 / u2 / 2 - 0.375 * u1 * (1 - u2))


def _cross_ind(w1: float, h: float, w2: float) -> float:
    u1, u2 = w1 / h, w2 / h
    y = 165.6 * u2 + 31.2 * math.sqrt(u2) - 11.8 * u2 ** 2
    return 1e-9 * h * (y * u1 - 32 * u2 + 3) * u1 ** -1.5


def cross(freq: rf.Frequency, ws: tuple[float, float, float, float], s: Substrate, name: str) -> rf.Network:
    """Pins 1..4 counter-clockwise (1/3 and 2/4 opposite)."""
    w1, w2, w3, w4 = ws
    h = s.h
    u13, u24 = (w1 + w3) / 2 / h, (w2 + w4) / 2 / h
    caps = [_cross_cap(w1, h, (w2 + w4) / 2), _cross_cap(w2, h, (w1 + w3) / 2),
            _cross_cap(w3, h, (w2 + w4) / 2), _cross_cap(w4, h, (w1 + w3) / 2)]
    inds = [_cross_ind(w1, h, (w2 + w4) / 2), _cross_ind(w2, h, (w1 + w3) / 2),
            _cross_ind(w3, h, (w2 + w4) / 2), _cross_ind(w4, h, (w1 + w3) / 2)]
    l5 = 0.8 * 1e-9 * h * (5 * u24 * math.cos(math.pi / 2 * (1.5 - u13)) - (1 + 7 / u13) / u24 - 337.5)

    def corr(w):            # formulas are fitted for Er = 9.9
        z1, e1 = line_props(freq, w, s, er=9.9)
        z2, e2 = line_props(freq, w, s)
        return z1 / z2 * np.sqrt(e2 / e1)

    o = 2 * np.pi * freq.f
    yc = [1j * o * c * corr(w) for c, w in zip(caps, ws)]
    yl = [1 / (1j * o * l) for l in inds]
    yl5 = 1 / (1j * o * l5)
    n = len(freq)
    Y = np.zeros((n, 6, 6), dtype=complex)
    centre = [4, 5, 4, 5]               # pins 1,3 -> node 5; pins 2,4 -> node 6
    for k in range(4):
        c = centre[k]
        Y[:, k, k] = yl[k] + yc[k]
        Y[:, k, c] = Y[:, c, k] = -yl[k]
        Y[:, c, c] += yl[k]
    Y[:, 4, 5] = Y[:, 5, 4] = -yl5
    Y[:, 4, 4] += yl5
    Y[:, 5, 5] += yl5
    # Kron reduction of the two internal nodes
    yee, yei, yie, yii = Y[:, :4, :4], Y[:, :4, 4:], Y[:, 4:, :4], Y[:, 4:, 4:]
    yr = yee - yei @ np.linalg.solve(yii, yie)
    return rf.Network(frequency=freq, s=rf.network.y2s(yr, Z_REF), z0=Z_REF, name=name)


# ---- coupled-line dispersion (Kirschning & Jansen 1984) -------------------------

def _kj_er_single(u, fn, er, eeff0):
    """Single-line eeff(fn), Kirschning & Jansen (1982)."""
    p1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn) ** 20) * u - 0.065683 * math.exp(-8.7513 * u)
    p2 = 0.33622 * (1 - math.exp(-0.03442 * er))
    p3 = 0.0363 * math.exp(-4.6 * u) * (1 - np.exp(-(fn / 38.7) ** 4.97))
    p4 = 1 + 2.751 * (1 - math.exp(-(er / 15.916) ** 8))
    p = p1 * p2 * ((0.1844 + p3 * p4) * fn) ** 1.5763
    return er - (er - eeff0) / (1 + p)


def _kj_zl_single(u, fn, er, eeff0, eeff_f, z0):
    """Single-line Z0(fn) and exponent R17, Kirschning & Jansen (1982)."""
    r1 = 0.03891 * er ** 1.4
    r2 = 0.267 * u ** 7
    r3 = 4.766 * math.exp(-3.228 * u ** 0.641)
    r4 = 0.016 + (0.0514 * er) ** 4.524
    r5 = (fn / 28.843) ** 12
    r6 = 22.20 * u ** 1.92
    r7 = 1.206 - 0.3144 * math.exp(-r1) * (1 - math.exp(-r2))
    r8 = 1 + 1.275 * (1 - np.exp(-0.004625 * r3 * er ** 1.674 * (fn / 18.365) ** 2.745))
    r9 = (5.086 * r4 * r5 / (0.3838 + 0.386 * r4) * math.exp(-r6) / (1 + 1.2992 * r5)
          * (er - 1) ** 6 / (1 + 10 * (er - 1) ** 6))
    r10 = 0.00044 * er ** 2.136 + 0.0184
    r11 = (fn / 19.47) ** 6 / (1 + 0.0962 * (fn / 19.47) ** 6)
    r12 = 1 / (1 + 0.00245 * u ** 2)
    r13 = 0.9408 * eeff_f ** r8 - 0.9603
    r14 = (0.9408 - r9) * eeff0 ** r8 - 0.9603
    r15 = 0.707 * r10 * (fn / 12.3) ** 1.097
    r16 = 1 + 0.0503 * er ** 2 * r11 * (1 - math.exp(-(u / 15) ** 6))
    r17 = r7 * (1 - 1.1241 * r12 / r16 * np.exp(-0.026 * fn ** 1.15656 - r15))
    return z0 * (r13 / r14) ** r17, r17


def kj_coupled_dispersion(u: float, g: float, er: float, fn: np.ndarray,
                          z0e: float, z0o: float, ee: float, eo: float):
    """Frequency-dependent (Z0e, Z0o, eeff_e, eeff_o); fn = f*h in GHz*mm, zero strip thickness.

    Follows qucsator's mscoupled, except P1 of the even/odd eeff dispersion,
    which is taken from the single-line formula (0.27488 + ...*u) as in
    Kirschning & Jansen; qucsator has 0.27488 * (...) there. With this, both
    modes reduce to the single-line dispersion for g -> infinity (tested).
    Impedance dispersion uses the single-line Z_L(fn), eeff(fn) of width W.
    """
    fn = np.asarray(fn, dtype=float)
    zl0, el0 = cm.hj_single(u, er)
    el_f = _kj_er_single(u, fn, er, el0)
    zl_f, q0 = _kj_zl_single(u, fn, er, el0, el_f, zl0)

    p1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn) ** 20) * u - 0.065683 * math.exp(-8.7513 * u)
    p2 = 0.33622 * (1 - math.exp(-0.03442 * er))
    p3 = 0.0363 * math.exp(-4.6 * u) * (1 - np.exp(-(fn / 38.7) ** 4.97))
    p4 = 1 + 2.751 * (1 - math.exp(-(er / 15.916) ** 8))
    p5 = 0.334 * math.exp(-3.3 * (er / 15) ** 3) + 0.746
    p6 = p5 * np.exp(-(fn / 18) ** 0.368)
    p7 = 1 + 4.069 * p6 * g ** 0.479 * math.exp(-1.347 * g ** 0.595 - 0.17 * g ** 2.5)
    fe = p1 * p2 * ((p3 * p4 + 0.1844 * p7) * fn) ** 1.5763
    ee_f = er - (er - ee) / (1 + fe)

    p8 = 0.7168 * (1 + 1.076 / (1 + 0.0576 * (er - 1)))
    p9 = p8 - 0.7913 * (1 - np.exp(-(fn / 20) ** 1.424)) * math.atan(2.481 * (er / 8) ** 0.946)
    p10 = 0.242 * (er - 1) ** 0.55
    p11 = 0.6366 * (np.exp(-0.3401 * fn) - 1) * math.atan(1.263 * (u / 3) ** 1.629)
    p12 = p9 + (1 - p9) / (1 + 1.183 * u ** 1.376)
    p13 = 1.695 * p10 / (0.414 + 1.605 * p10)
    p14 = 0.8928 + 0.1072 * (1 - np.exp(-0.42 * (fn / 20) ** 3.215))
    p15 = np.abs(1 - 0.8928 * (1 + p11) * math.exp(-p13 * g ** 1.092) * p12 / p14)
    fo = p1 * p2 * ((p3 * p4 + 0.1844) * fn * p15) ** 1.5763
    eo_f = er - (er - eo) / (1 + fo)

    # even-mode impedance
    q11 = 0.893 * (1 - 0.3 / (1 + 0.7 * (er - 1)))
    t = (fn / 20) ** 4.91
    q12 = 2.121 * t / (1 + q11 * t) * math.exp(-2.87 * g) * g ** 0.902
    q13 = 1 + 0.038 * (er / 8) ** 5.1
    t = (er / 15) ** 4
    q14 = 1 + 1.203 * t / (1 + t)
    q15 = (1.887 * math.exp(-1.5 * g ** 0.84) * g ** q14
           / (1 + 0.41 * (fn / 15) ** 3 * u ** (2 / q13) / (0.125 + u ** (1.626 / q13))))
    q16 = q15 * (1 + 9 / (1 + 0.403 * (er - 1) ** 2))
    q17 = 0.394 * (1 - math.exp(-1.47 * (u / 7) ** 0.672)) * (1 - np.exp(-4.25 * (fn / 20) ** 1.87))
    q18 = 0.61 * (1 - math.exp(-2.31 * (u / 8) ** 1.593)) / (1 + 6.544 * g ** 4.17)
    q19 = 0.21 * g ** 4 / (1 + 0.18 * g ** 4.9) / (1 + 0.1 * u ** 2) / (1 + (fn / 24) ** 3)
    q20 = q19 * (0.09 + 1 / (1 + 0.1 * (er - 1) ** 2.7))
    t = u ** 2.5
    q21 = abs(1 - 42.54 * g ** 0.133 * math.exp(-0.812 * g) * t / (1 + 0.033 * t))
    re = (fn / 28.843) ** 12
    qe = 0.016 + (0.0514 * er * q21) ** 4.524
    pe = 4.766 * math.exp(-3.228 * u ** 0.641)
    t = (er - 1) ** 6
    de = (5.086 * qe * re / (0.3838 + 0.386 * qe) * math.exp(-22.2 * u ** 1.92)
          / (1 + 1.2992 * re) * t / (1 + 10 * t))
    ce = (1 + 1.275 * (1 - np.exp(-0.004625 * pe * er ** 1.674 * (fn / 18.365) ** 2.745))
          - q12 + q16 - q17 + q18 + q20)
    z0e_f = z0e * ((0.9408 * el_f ** ce - 0.9603) / ((0.9408 - de) * el0 ** ce - 0.9603)) ** q0

    # odd-mode impedance
    q29 = 15.16 / (1 + 0.196 * (er - 1) ** 2)
    t = (er - 1) ** 2
    q25 = 0.3 * fn ** 2 / (10 + fn ** 2) * (1 + 2.333 * t / (5 + t))
    t = ((er - 1) / 13) ** 12
    q26 = 30 - 22.2 * t / (1 + 3 * t) - q29
    t = (er - 1) ** 1.5
    q27 = 0.4 * g ** 0.84 * (1 + 2.5 * t / (5 + t))
    t = (er - 1) ** 3
    q28 = 0.149 * t / (94.5 + 0.038 * t)
    q22 = 0.925 * (fn / q26) ** 1.536 / (1 + 0.3 * (fn / 30) ** 1.536)
    q23 = 1 + 0.005 * fn * q27 / (1 + 0.812 * (fn / 15) ** 1.9) / (1 + 0.025 * u ** 2)
    t = u ** 0.894
    q24 = 2.506 * q28 * t / (3.575 + t) * ((1 + 1.3 * u) * fn / 99.25) ** 4.29
    z0o_f = zl_f + (z0o * (eo_f / eo) ** q22 - zl_f * q23) / (1 + q24 + (0.46 * g) ** 2.2 * q25)
    return z0e_f, z0o_f, ee_f, eo_f



# ---- curved bend (M7) ---------------------------------------------------------

def curve_factors(w: float, radius: float, s: Substrate) -> tuple[float, float, list[str]]:
    """EM-characterised (zc, k_theta) of a curved bend (gem.circuit.curve_table).

    The bend is a uniform line of impedance zc * Z0(W) and electrical length
    k_theta * beta * R * theta. PCHIP interpolation in ln(R/W), ln(W/H), ln(Er);
    outside the table the inputs are clamped, except R/W above the table where
    the deviation from 1 is scaled with the curvature W/R. Returns notes for
    the diagnostics.
    """
    from scipy.interpolate import PchipInterpolator
    from . import curve_table as ct
    u, rw, er = w / s.h, radius / w, s.er
    notes = []

    def clamp(v, axis, what):
        c = min(max(v, axis[0]), axis[-1])
        if c != v and what:
            notes.append(f"curve model characterised for {axis[0]:g} <= {what} <= {axis[-1]:g}, got {v:.3g}")
        return c

    uc = clamp(u, ct.U, "W/H")
    ec = clamp(er, ct.ER, "Er" if len(ct.ER) > 1 else "")
    if len(ct.ER) == 1 and er != ct.ER[0]:
        notes.append(f"curve model characterised at Er={ct.ER[0]:g} only, got {er:g}")
    rwc = clamp(rw, ct.RW, "R/W" if rw < ct.RW[0] else "")
    lr, lu = np.log(ct.RW), np.log(ct.U)

    def interp(tab):
        per_er = [float(PchipInterpolator(lu, [PchipInterpolator(lr, row)(math.log(rwc)) for row in plane])(math.log(uc)))
                  for plane in tab]
        return per_er[0] if len(per_er) == 1 else float(PchipInterpolator(np.log(ct.ER), per_er)(math.log(ec)))
    zc, kt = interp(ct.ZC), interp(ct.KT)
    if rw > ct.RW[-1]:
        scale = ct.RW[-1] / rw                     # deviation ~ curvature W/R
        zc, kt = 1 + (zc - 1) * scale, 1 + (kt - 1) * scale
    return zc, kt, notes


def curve(freq: rf.Frequency, w: float, radius: float, angle_deg: float, s: Substrate,
          name: str) -> tuple[rf.Network, list[str]]:
    """Curved bend as the EM-equivalent line (losses of the straight line of width w)."""
    zc, kt, notes = curve_factors(w, radius, s)
    if abs(abs(angle_deg) - 90) > 1e-9:
        notes.append(f"curve model characterised for 90 deg bends, applied per unit length to {abs(angle_deg):g} deg")
    m = cm.mline_media(freq, w, s)
    net = cm._media(freq, zc * m.z0_characteristic, m.gamma).line(kt * radius * math.radians(abs(angle_deg)), "m")
    net.name = name
    return net, notes


# ---- via at a line end (M13) -----------------------------------------------------------

def tee_factors(w1: float, w2: float, w3: float, h: float) -> tuple[tuple[float, float, float, float], list[str]]:
    """EM-characterised MTEE corrections (dLa, dLb, dL2 [m], M [H]) for main widths w1 (pin 1), w2 (pin 2)
    and branch w3 on height h (gem.circuit.tee_table: openEMS, Er 4.4; linear in W/H). Main lines wider than the
    table add the change from U[-1] to their width found on tees with equal main lines (table W), each arm its own.
    Inputs outside the table are clamped (note). No table: no correction."""
    try:
        from . import tee_table as tt
    except ImportError:
        return (0.0, 0.0, 0.0, 0.0), []
    def along(axis, data, u):                    # linear in u, first index of data; clamped at the ends
        u = min(max(u, axis[0]), axis[-1])
        i = min(max(int(np.searchsorted(axis, u)) - 1, 0), len(axis) - 2)
        k = (u - axis[i]) / (axis[i + 1] - axis[i])
        return data[i] * (1 - k) + data[i + 1] * k
    notes, us = [], [w / h for w in (w1, w2, w3)]
    for u, what, top in zip(us, ("W1/H", "W2/H", "W3/H"), (tt.UW[-1], tt.UW[-1], tt.U[-1])):
        if u < tt.U[0] * 0.98 or u > top * 1.02:
            notes.append(f"MTEE model: {what}={u:.3g} outside the EM table {tt.U[0]:g}..{top:g}, clamped")
    data = np.asarray(tt.P)
    for u in us:
        data = along(tt.U, data, u)
    wide = np.array([along(tt.U, row, us[2]) for row in np.asarray(tt.W)])      # [UW][main shift, branch shift, M]
    ga, gb = (along(tt.UW, wide, u) - wide[0] for u in us[:2])                  # zero up to W/H = U[-1]
    da, db, d2, m = (float(v) for v in data + np.array([ga[0], gb[0], *(ga[1:] + gb[1:]) / 2]))
    return (da * h, db * h, d2 * h, m * MU0 * h), notes


def via_factors(w: float | None, d: float, h: float) -> tuple[float, list[str]]:
    """EM-characterised ratio L_via / L_Goldfarb-Pucel for a via (drill d, pad 2d) at the end of a
    line of width w on height h (gem.circuit.via_table: openEMS, interpolated bilinearly in
    ln(W/H), ln(D/H) on ln k). Inputs outside the table are clamped (note). w=None: the table
    value at W = pad width."""
    from . import via_table as vt
    notes = []
    u = (w if w else 2 * d) / h
    dh = d / h

    def clamp(v, axis, what):
        lo, hi = axis[0], axis[-1]
        if v < lo or v > hi:
            notes.append(f"via model: {what}={v:.3g} outside the EM table {lo:g}..{hi:g}, clamped")
        return min(max(v, lo), hi)
    lu, ld = math.log(clamp(u, vt.U, "W/H")), math.log(clamp(dh, vt.DH, "D/H"))
    xs, ys = [math.log(v) for v in vt.U], [math.log(v) for v in vt.DH]
    i = min(max(np.searchsorted(xs, lu) - 1, 0), len(xs) - 2)
    j = min(max(np.searchsorted(ys, ld) - 1, 0), len(ys) - 2)
    tx, ty = (lu - xs[i]) / (xs[i + 1] - xs[i]), (ld - ys[j]) / (ys[j + 1] - ys[j])
    t = vt.LN_K
    lk = ((1 - tx) * (1 - ty) * t[i][j] + tx * (1 - ty) * t[i + 1][j]
          + (1 - tx) * ty * t[i][j + 1] + tx * ty * t[i + 1][j + 1])
    return math.exp(lk), notes

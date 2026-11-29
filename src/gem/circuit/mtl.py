"""Multi-conductor coupled microstrip lines (spec §9.2, M12).

Static part: per-unit-length capacitance matrices C (with the substrate) and
C0 (air) of N parallel zero-thickness strips on a grounded dielectric slab,
by the method of moments: pulse basis with cosine-graded segments, point
matching, and the exact image-series Green's function of a line charge on
the air/dielectric interface,

    phi(x) = 1/(2 pi eps0 (1+er)) * sum_n K^n ln((x^2 + (2(n+1)h)^2) / (x^2 + (2nh)^2)),
    K = (1-er)/(1+er),

whose segment integrals are closed-form. L = mu0 eps0 C0^-1.

Line part: modal multi-conductor transmission-line solution (ABCD of the
N-conductor line from the eigen-decomposition of Z'Y', converted to S
without inverting Y or Z, so lossless lines of length k*lambda/2 are fine).

Dispersion ("hammerstad" model set): each mode's eps_eff follows the
Kirschning-Jansen single-line law eps(f) = er - (er - eps0_m)/(1 + P(f)) with
the mode's static eps0_m and P(f) of the single strip having that eps0_m;
modal voltage patterns are kept. Losses: conductor
R per line from an isolated line of the same width, dielectric
G' = w tanD er/(er-1) (C - C0) (exact for the filling factor of each mode).
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
import skrf as rf

from ..design import Substrate

EPS0 = 8.8541878128e-12
MU0 = 4e-7 * math.pi
C0 = 299_792_458.0
Z_REF = 50.0
NSEG = 24                 # segments per strip (cosine graded): Z0 within 0.1 % (tests)


# ---- static capacitance (method of moments) -----------------------------------------

def _f(t: np.ndarray, d: float) -> np.ndarray:
    """Antiderivative of ln(t^2 + d^2) dt."""
    if d == 0.0:
        with np.errstate(divide="ignore", invalid="ignore"):
            out = t * np.log(t * t) - 2 * t
        return np.where(t == 0.0, 0.0, out)
    return t * np.log(t * t + d * d) - 2 * t + 2 * d * np.arctan(t / d)


def _segments(widths, gaps, nseg):
    a, b, owner = [], [], []
    x = 0.0
    for i, w in enumerate(widths):
        k = np.arange(nseg + 1)
        e = x + w / 2 * (1 - np.cos(np.pi * k / nseg))
        a.append(e[:-1])
        b.append(e[1:])
        owner += [i] * nseg
        x += w + (gaps[i] if i < len(gaps) else 0.0)
    return np.concatenate(a), np.concatenate(b), np.array(owner)


def _cap(widths: tuple, gaps: tuple, h: float, er: float, nseg: int) -> np.ndarray:
    a, b, owner = _segments(widths, gaps, nseg)
    xc = (a + b) / 2
    ta, tb = xc[:, None] - a[None, :], xc[:, None] - b[None, :]

    def J(d):
        return _f(ta, d) - _f(tb, d)

    k = (1 - er) / (1 + er)
    if k == 0.0:
        p = J(2 * h) - J(0.0)
    else:
        nmax = min(400, max(1, int(math.ceil(math.log(1e-10) / math.log(abs(k))))))
        p = -J(0.0)
        for m in range(1, nmax + 1):
            p += (k ** (m - 1) - k ** m) * J(2 * m * h)
        p += k ** nmax * J(2 * (nmax + 1) * h)
    p /= 2 * math.pi * EPS0 * (1 + er)
    n = len(widths)
    v = np.zeros((len(xc), n))
    v[np.arange(len(xc)), owner] = 1.0
    sigma = np.linalg.solve(p, v)                         # charge density per excitation
    bmat = np.zeros((len(xc), n))
    bmat[np.arange(len(xc)), owner] = b - a
    c = bmat.T @ sigma
    return (c + c.T) / 2


@lru_cache(maxsize=512)
def _cap_cached(widths: tuple, gaps: tuple, h: float, er: float, nseg: int):
    return _cap(widths, gaps, h, er, nseg), _cap(widths, gaps, h, 1.0, nseg)


def capacitance(widths, gaps, h: float, er: float, nseg: int = NSEG) -> tuple[np.ndarray, np.ndarray]:
    """(C, C0) per unit length [F/m] of strips with `widths` separated by `gaps` (edge to edge)."""
    widths = tuple(round(float(w), 12) for w in widths)
    gaps = tuple(round(float(g), 12) for g in gaps)
    if len(gaps) != len(widths) - 1:
        raise ValueError("need len(gaps) == len(widths) - 1")
    if min(widths) <= 0 or (gaps and min(gaps) <= 0):
        raise ValueError("widths and gaps must be > 0")
    c, c0 = _cap_cached(widths, gaps, round(float(h), 12), round(float(er), 9), nseg)
    return c.copy(), c0.copy()


def static_modes(widths, gaps, h: float, er: float):
    """Static modal eps_eff (ascending) and per-unit-length L, C, C0."""
    c, c0 = capacitance(widths, gaps, h, er)
    lmat = MU0 * EPS0 * np.linalg.inv(c0)
    ee = np.sort(np.real(np.linalg.eigvals(lmat @ c))) * C0 ** 2
    return ee, lmat, c, c0


def single_line(w: float, h: float, er: float) -> tuple[float, float]:
    """(Z0, eps_eff) of one strip from the MoM solution (zero thickness)."""
    c, c0 = capacitance((w,), (), h, er)
    ee = c[0, 0] / c0[0, 0]
    return 1 / (C0 * math.sqrt(c[0, 0] * c0[0, 0])), ee


# ---- network --------------------------------------------------------------------------

def u_equivalent(e0: float, er: float) -> float:
    """W/H of a single strip (Hammerstad-Jensen) with static eps_eff e0, clamped to 0.01..100."""
    from scipy.optimize import brentq
    from .models import hj_single
    fn = lambda lu: hj_single(math.exp(lu), er)[1] - e0       # noqa: E731
    lo, hi = math.log(0.01), math.log(100.0)
    if fn(lo) >= 0:
        return 0.01
    if fn(hi) <= 0:
        return 100.0
    return math.exp(brentq(fn, lo, hi, xtol=1e-6))


def _dispersion(ee0: np.ndarray, er: float, fn: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(F, N) modal eps_eff(f) and impedance ratio Z_m(f)/Z_m(0).

    Kirschning-Jansen single-line laws (eps_eff 1982, Z0 1982) for each mode,
    evaluated for the single strip that has the mode's static eps_eff: an
    even-like mode disperses like a wide strip, an odd-like mode like a narrow
    one. For N=2 this follows KJ's coupled-line dispersion (even/odd eps_eff
    within 0.01, Z0e within 0.3 %, Z0o within 0.5 % at 2 GHz on 1.6 mm FR4; tests).
    """
    from .hammerstad import _kj_er_single, _kj_zl_single
    eps, rho = [], []
    for e in ee0:
        u = u_equivalent(e, er)
        ef = _kj_er_single(u, fn, er, e)
        eps.append(ef)
        rho.append(_kj_zl_single(u, fn, er, e, ef, 1.0)[0])
    return np.stack(eps, axis=1), np.stack(rho, axis=1)


def abcd_to_s(a, b, c, d, z0: float = Z_REF) -> np.ndarray:
    """(F, 2N, 2N) S of a 2N-port given as N-conductor ABCD blocks (port order: left 1..N, right 1..N)."""
    bh, ch = b / z0, c * z0
    n = a.shape[-1]
    eye = np.eye(n)
    delta_inv = np.linalg.inv(a + bh + ch + d)
    s21 = 2 * delta_inv
    s22 = -delta_inv @ (a - bh + ch - d)
    s11 = (a + bh) @ s21 - eye
    s12 = (a + bh) @ s22 + (a - bh)
    return np.block([[s11, s12], [s21, s22]])


def mtl_abcd(zp: np.ndarray, yp: np.ndarray, length: float):
    """N-conductor line ABCD blocks from per-unit-length Z' (F,N,N) and Y' (F,N,N)."""
    lam, t = np.linalg.eig(zp @ yp)
    g = np.sqrt(lam.astype(complex))
    g = np.where(np.real(g) < 0, -g, g)
    ti = np.linalg.solve(zp, t * g[:, None, :])          # current modal matrix Z'^-1 T Gamma
    gl = g * length
    ch, sh = np.cosh(gl), np.sinh(gl)
    t_inv, ti_inv = np.linalg.inv(t), np.linalg.inv(ti)
    a = (t * ch[:, None, :]) @ t_inv
    b = (t * sh[:, None, :]) @ ti_inv
    c = (ti * sh[:, None, :]) @ t_inv
    d = (ti * ch[:, None, :]) @ ti_inv
    return a, b, c, d


def _modal_frame(lmat: np.ndarray, cmat: np.ndarray):
    """T with L = T T^T and C = T^-T diag(lam) T^-1 (lam = eps_eff/c^2, ascending)."""
    wl, vl = np.linalg.eigh(lmat)
    ls = (vl * np.sqrt(wl)) @ vl.T                       # L^1/2
    lam, u = np.linalg.eigh(ls @ cmat @ ls)
    return ls @ u, lam


def per_unit_length(freq: rf.Frequency, widths, gaps, s: Substrate, dispersion: bool,
                    lossy: bool = True):
    """(Z', Y') arrays (F, N, N) of the coupled strips on substrate s.

    Modal form: L(f) = T diag(l_m) T^T, C(f) = T^-T diag(c_m) T^-1 with the static
    voltage patterns T; l_m, c_m give each mode its eps_eff(f) and Z_m(f).
    """
    from .models import mline_media
    f = freq.f
    w_ = 2 * np.pi * f
    n = len(widths)
    _, lmat, cmat, c0mat = static_modes(widths, gaps, s.h, s.er)
    tv, lam = _modal_frame(lmat, cmat)
    ee0 = lam * C0 ** 2
    ones = np.ones((len(f), n))
    eps, rho = (_dispersion(ee0, s.er, f * s.h * 1e-6) if dispersion else (ee0 * ones, ones))
    ratio = np.ones(len(f))
    if s.dielectric is not None:
        # wideband substrate: MoM at the sweep-centre Er; Er(f) applied as the single line's
        # eps_eff ratio (modal Z scales with 1/sqrt of it)
        wm = float(np.mean(widths))
        ratio = (np.real(mline_media(freq, wm, s, lossy=False).ep_reff_f)
                 / np.real(mline_media(freq, wm, Substrate(s.name, s.er, s.h, s.t, 0.0, s.cond),
                                       lossy=False).ep_reff_f))
    k = np.sqrt(eps / ee0)
    lm = rho * k
    cm_ = lam * k / rho * ratio[:, None]
    tinv = np.linalg.inv(tv)
    lf = np.einsum("ij,fj,kj->fik", tv, lm, tv)
    cf = np.einsum("ji,fj,jk->fik", tinv, cm_, tinv)
    zp = 1j * w_[:, None, None] * lf
    yp = 1j * w_[:, None, None] * cf
    if lossy:
        er_f = s.er_f(f) if s.dielectric is not None else np.full(len(f), s.er)
        tand_f = s.tand_f(f) if s.dielectric is not None else np.full(len(f), s.tand)
        if s.er > 1 and np.any(tand_f > 0):
            scale = (w_ * tand_f * er_f / (er_f - 1))[:, None, None]
            yp = yp + scale * (cf - c0mat[None, :, :])
        lossless_d = Substrate(s.name, max(s.er, 1.001), s.h, s.t, 0.0, s.cond)
        for i, w in enumerate(widths):
            # conductor loss of an isolated line of the same width (proximity effect neglected)
            m = mline_media(freq, w, lossless_d)
            zp[:, i, i] += 2 * np.real(m.gamma) * np.real(m.z0)
    return zp, yp


def coupled_network(freq: rf.Frequency, widths, gaps, length: float, s: Substrate, name: str,
                    dispersion: bool = True, lossy: bool = True) -> rf.Network:
    """2N-port of N coupled strips; pin order: line k -> pins 2k-1 (x=0), 2k (x=L)."""
    zp, yp = per_unit_length(freq, widths, gaps, s, dispersion, lossy)
    sm = abcd_to_s(*mtl_abcd(zp, yp, length))
    n = len(widths)
    perm = [k for i in range(n) for k in (i, n + i)]           # (left_i, right_i) per line
    sm = sm[:, perm][:, :, perm]
    return rf.Network(frequency=freq, s=sm, z0=Z_REF, name=name)

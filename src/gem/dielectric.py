"""Wideband (causal) dielectric model of a substrate (spec §5.1, §9.1, M8).

The permittivity is a sum of Debye relaxations (e^{jwt} convention):

    eps(f) = eps_inf + sum_k d_k / (1 + j f / f_k),   d_k >= 0

which is causal by construction and maps 1:1 onto openEMS' Debye material,
so circuit and EM use the same eps(f). The relaxation frequencies f_k are
fixed, two per decade from 100 kHz to 1 THz; eps_inf and d_k are fitted by
non-negative least squares to a target built from what the user knows:

* Er, TanD at Fref only        -> Djordjevic-Sarkar (flat TanD, Er slope
                                  implied by causality: about -1.47 TanD per decade)
* + dEr (% change per decade)  -> Er(f) = Er (1 + dEr/100 log10(f/Fref)), TanD flat
* + Er2 (TanD2) at F2          -> Er and TanD log-linear through both points
* measured table (f, Er, TanD) -> log-interpolated, held constant outside

Er slope and loss are tied by Kramers-Kronig; a target that violates it
cannot be met by any causal model. The fit then compromises (Er weighted
10x more than TanD, since Er sets resonance frequencies) and the residual is
reported so the caller can warn.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

POLES = tuple(10.0 ** (k / 2) for k in range(10, 25))   # 2 per decade, 100 kHz ... 1 THz
FIT_BAND = (1e6, 100e9)                            # target sampled here
DS_BAND = (1e3, 1e12)                              # Djordjevic-Sarkar corner frequencies
W_TAND = 0.1                                       # weight of relative TanD error vs relative Er error
SMOOTH = 0.02                                      # regularisation of neighbouring pole weights
WARN_ER, WARN_TAND = 0.005, 0.10                   # residuals above these are reported as conflicts


@dataclass
class Dielectric:
    """Fitted Debye-sum permittivity. `points` are the user data it was fitted to."""
    eps_inf: float
    poles: list[tuple[float, float]]            # (d_k, f_k [Hz])
    source: str = ""                            # human-readable origin
    f_ref: float = 1e9
    err_er: float = 0.0                         # max relative Er residual vs the target (fit band)
    err_tand: float = 0.0                       # max relative TanD residual
    points: list[tuple[float, float, float]] = field(default_factory=list)   # (f, Er, TanD) given

    def eps(self, f) -> np.ndarray:
        f = np.asarray(f, dtype=float)
        e = np.full(f.shape, self.eps_inf, dtype=complex)
        for d, fk in self.poles:
            e = e + d / (1 + 1j * f / fk)
        return e

    def er(self, f) -> np.ndarray:
        return np.real(self.eps(f))

    def tand(self, f) -> np.ndarray:
        e = self.eps(f)
        return -np.imag(e) / np.real(e)

    def slope(self, f: float) -> float:
        """d Er / Er per decade at f, in %."""
        e1, e2 = self.er([f / 1.1, f * 1.1])
        return float((e2 - e1) / self.er(f) / (2 * math.log10(1.1)) * 100)

    def for_band(self, f_lo: float, f_hi: float, f_pole_max: float | None = None,
                 per_decade: float = 1.0) -> "Dielectric":
        """Compact Debye set that reproduces this model in [f_lo, f_hi] (for EM).

        Each pole costs memory and time per dielectric cell in openEMS, and
        openEMS needs tau >= 3 timesteps (f_pole_max). Poles are log-spaced
        from f_lo/10 to min(10 f_hi, f_pole_max), refitted to eps(f) in the
        band; err_er / err_tand are the band residuals vs this model.
        """
        top = min(10 * f_hi, f_pole_max or math.inf)
        lo = f_lo / 10
        n = max(2, int(math.ceil(per_decade * math.log10(top / lo))) + 1)
        poles = tuple(np.logspace(math.log10(lo), math.log10(top), n))
        f = np.logspace(math.log10(f_lo), math.log10(f_hi), 80)
        er_t, tand_t = self.er(f), self.tand(f)
        d = _fit(f, er_t, tand_t, np.ones(len(f)), self.source + " (EM band fit)", self.f_ref, self.points,
                 poles=poles, smooth=0.0, w_tand=0.1)
        return d


def causal_slope(tand: float) -> float:
    """Er slope (% per decade) that a flat TanD implies (Djordjevic-Sarkar)."""
    return -2 * math.log(10) / math.pi * tand * 100


def _ds(f, er_ref: float, tand_ref: float, f_ref: float) -> np.ndarray:
    """Djordjevic-Sarkar eps(f) with eps(f_ref) = er_ref (1 - j tand_ref)."""
    f1, f2 = DS_BAND
    k = np.log((f2 + 1j * f_ref) / (f1 + 1j * f_ref))
    # eps = eps_inf + a * log((f2 + jf)/(f1 + jf)); solve a, eps_inf from eps(f_ref)
    a = -er_ref * tand_ref / np.imag(k) if tand_ref else 0.0
    eps_inf = er_ref - a * np.real(k)
    return eps_inf + a * np.log((f2 + 1j * np.asarray(f)) / (f1 + 1j * np.asarray(f)))


def _fit(f, er_t, tand_t, weight, source: str, f_ref: float, points, poles=POLES, smooth=SMOOTH,
         w_tand=W_TAND) -> Dielectric:
    from scipy.optimize import nnls
    f = np.asarray(f, float)
    x = f[:, None] / np.array(poles)[None, :]
    re_b = 1 / (1 + x ** 2)                       # Re of 1/(1 + jx)
    im_b = x / (1 + x ** 2)                       # -Im
    eps2_t = er_t * tand_t
    floor = 1e-4 * er_t
    a_re = np.hstack([np.ones((len(f), 1)), re_b]) / er_t[:, None]
    a_im = np.hstack([np.zeros((len(f), 1)), im_b]) / np.maximum(eps2_t, floor)[:, None] * w_tand
    b_re = np.ones(len(f))
    b_im = eps2_t / np.maximum(eps2_t, floor) * w_tand
    w = np.sqrt(weight)[:, None]
    n = len(poles)
    reg = np.zeros((n - 1, n + 1))
    scale = smooth * math.sqrt(len(f)) / float(np.mean(er_t))
    for k in range(n - 1):
        reg[k, k + 1], reg[k, k + 2] = scale, -scale
    A = np.vstack([a_re * w, a_im * w, reg])
    b = np.concatenate([b_re * w[:, 0], b_im * w[:, 0], np.zeros(n - 1)])
    sol, _ = nnls(A, b, maxiter=2000)
    d = Dielectric(float(sol[0]), [(float(v), float(fk)) for v, fk in zip(sol[1:], poles) if v > 0], source, f_ref,
                   points=list(points))
    inside = weight >= 1
    d.err_er = float(np.max(np.abs(d.er(f[inside]) / er_t[inside] - 1)))
    t = d.tand(f[inside])
    d.err_tand = float(np.max(np.abs(t - tand_t[inside]) / np.maximum(tand_t[inside], 1e-4)))
    if not np.any(tand_t > 0):
        d.err_tand = 0.0
    return d


def _grid() -> np.ndarray:
    lo, hi = FIT_BAND
    return np.logspace(math.log10(lo), math.log10(hi), int(20 * math.log10(hi / lo)) + 1)


def from_points(points: list[tuple[float, float, float]], f_ref: float | None = None,
                d_er: float | None = None, source: str = "") -> Dielectric:
    """Fit from user data: points = [(f, Er, TanD), ...] (one point: optionally with dEr)."""
    if not points:
        raise ValueError("no dielectric data")
    pts = sorted(points)
    f = _grid()
    lf = np.log10(f)
    if len(pts) == 1:
        f0, er0, t0 = pts[0]
        if d_er is None:                                     # Djordjevic-Sarkar
            e = _ds(f, er0, t0, f0)
            er_t, tand_t = np.real(e), -np.imag(e) / np.real(e)
            src = source or f"Djordjevic-Sarkar from Er={er0:g}, TanD={t0:g} at {f0 / 1e9:g} GHz"
        else:
            er_t = er0 * (1 + d_er / 100 * (lf - math.log10(f0)))
            tand_t = np.full(len(f), t0)
            src = source or f"Er={er0:g} ({d_er:+g} %/decade), TanD={t0:g} at {f0 / 1e9:g} GHz"
        weight = np.ones(len(f))
        if np.any(er_t < 1):
            raise ValueError(f"dEr={d_er:g} %/decade makes Er < 1 inside {FIT_BAND[0] / 1e6:g} MHz-"
                             f"{FIT_BAND[1] / 1e9:g} GHz")
    else:
        pf = np.log10([p[0] for p in pts])
        pe = np.array([p[1] for p in pts])
        pt = np.array([p[2] for p in pts])
        if len(pts) == 2:                                    # log-linear through both, extrapolated
            er_t = np.interp(lf, pf, pe, left=np.nan, right=np.nan)
            sl = (pe[1] - pe[0]) / (pf[1] - pf[0])
            er_t = np.where(lf < pf[0], pe[0] + sl * (lf - pf[0]), er_t)
            er_t = np.where(lf > pf[1], pe[1] + sl * (lf - pf[1]), er_t)
            st = (pt[1] - pt[0]) / (pf[1] - pf[0])
            tand_t = pt[0] + st * (lf - pf[0])
            tand_t = np.clip(tand_t, 0.2 * pt.min(), None) if pt.min() > 0 else np.clip(tand_t, 0, None)
            if np.any(er_t < 1):
                raise ValueError("the two Er points extrapolate to Er < 1 inside the fit band")
        else:                                                # table: held constant outside
            er_t = np.interp(lf, pf, pe)
            tand_t = np.interp(lf, pf, pt)
        weight = np.where((lf >= pf[0] - 1e-9) & (lf <= pf[-1] + 1e-9), 1.0, 0.3)
        src = source or f"fit to {len(pts)} points {pts[0][0] / 1e9:g}-{pts[-1][0] / 1e9:g} GHz"
    return _fit(f, np.asarray(er_t, float), np.asarray(tand_t, float), weight, src,
                f_ref or pts[0][0], pts)


def read_table(path, freq_parser) -> list[tuple[float, float, float]]:
    """CSV/whitespace table: frequency, Er, TanD per line; '#' comments.

    The frequency unit comes from a header ('f [GHz], Er, TanD', 'freq_MHz ...')
    or from suffixes on each value ('2.4GHz'); bare numbers without a unit
    header are rejected (ambiguous).
    """
    import re
    from pathlib import Path
    unit = None
    rows = []
    for ln, raw in enumerate(Path(path).read_text().splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = [p for p in re.split(r"[,;\t ]+", line) if p]
        try:
            er, tand = float(parts[1]), float(parts[2])
        except (ValueError, IndexError):
            if rows:
                raise ValueError(f"{path}:{ln}: expected 'frequency, Er, TanD'")
            m = re.search(r"(THz|GHz|MHz|kHz|Hz)", line, re.I)
            unit = {"thz": 1e12, "ghz": 1e9, "mhz": 1e6, "khz": 1e3, "hz": 1.0}[m.group(1).lower()] if m else None
            continue
        try:
            f = float(parts[0]) * unit if unit else None
        except ValueError:
            f = None
        if f is None:
            if re.fullmatch(r"[0-9.eE+-]+", parts[0]):
                raise ValueError(f"{path}:{ln}: frequency '{parts[0]}' has no unit (add a header like "
                                 f"'f [GHz], Er, TanD' or write '{parts[0]}GHz')")
            f = freq_parser(parts[0])
        rows.append((f, er, tand))
    if not rows:
        raise ValueError(f"{path}: no data rows")
    return rows


def from_msubw(params: dict, base_dir=None) -> Dielectric:
    """Dielectric model from MSUBW parameters (SI). Raises ValueError naming the parameter."""
    from pathlib import Path
    from .units import Kind, to_si
    f0, er, tand = params["Fref"], params["Er"], params["TanD"]
    if params.get("File"):
        path = Path(params["File"])
        if not path.is_absolute() and base_dir is not None:
            path = Path(base_dir) / path
        if not path.exists():
            raise ValueError(f"File='{params['File']}' not found ({path})")
        try:
            pts = read_table(path, lambda s: to_si(s, Kind.FREQ))
        except Exception as e:                       # noqa: BLE001 - report any parse problem
            raise ValueError(f"File: {e}") from None
        return from_points(pts, f_ref=f0, source=f"table {path.name} ({len(pts)} points)")
    if params.get("Er2") is not None:
        t2 = params.get("TanD2")
        pts = [(f0, er, tand), (params["F2"], params["Er2"], tand if t2 is None else t2)]
        return from_points(pts, f_ref=f0)
    try:
        return from_points([(f0, er, tand)], f_ref=f0, d_er=params.get("dEr"))
    except ValueError as e:
        raise ValueError(f"dEr: {e}") from None

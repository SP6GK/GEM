"""Lowpass prototype element values g0..g(n+1) (spec §14.1).

Normalisation: Chebyshev has its ripple edge at Omega = 1, all other
approximations have -3 dB at Omega = 1. The ladder starts with a shunt C
(g1); g(n+1) is the load resistance when g(n) is a shunt C and the load
conductance when g(n) is a series L.

Butterworth and Chebyshev use the closed forms. Bessel, Gaussian and the
equiripple-phase approximations are all-pole transfer functions S21 = E(0)/E(s);
their ladders come from a Darlington synthesis: F(s)F(-s) = E(s)E(-s) - E(0)^2
(minimum-phase F), Y_in = (E - F)/(E + F), Cauer continued fraction.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, linprog

APPROXIMATIONS = {
    "butterworth": "Butterworth (maximally flat)",
    "chebyshev": "Chebyshev (equiripple)",
    "bessel": "Bessel (maximally flat delay)",
    "gaussian": "Gaussian",
    "linphase05": "Linear phase, 0.5° equiripple error",
    "linphase005": "Linear phase, 0.05° equiripple error",
}
ALIASES = {"butter": "butterworth", "bw": "butterworth", "cheby": "chebyshev", "cheb": "chebyshev",
           "gauss": "gaussian", "lp05": "linphase05", "lp005": "linphase005",
           "linphase0.5": "linphase05", "linphase0.05": "linphase005"}
MAX_ORDER = 15
MAX_ORDER_NUMERIC = 10          # Bessel / Gaussian / linear phase (Darlington synthesis in floats)


class PrototypeError(ValueError):
    pass


def canonical(approx: str) -> str:
    a = approx.strip().lower().replace(" ", "").replace("-", "")
    a = ALIASES.get(a, a)
    if a not in APPROXIMATIONS:
        raise PrototypeError(f"unknown approximation '{approx}' (use {', '.join(APPROXIMATIONS)})")
    return a


def g_values(approx: str, n: int, ripple_db: float = 0.1) -> list[float]:
    """[g0, g1, ..., gn, g(n+1)] of the lowpass prototype."""
    a = canonical(approx)
    if not 1 <= n <= MAX_ORDER:
        raise PrototypeError(f"order {n} outside 1..{MAX_ORDER}")
    if a == "butterworth":
        return [1.0] + [2 * math.sin((2 * k - 1) * math.pi / (2 * n)) for k in range(1, n + 1)] + [1.0]
    if a == "chebyshev":
        if not 0 < ripple_db <= 3:
            raise PrototypeError(f"Chebyshev ripple {ripple_db} dB outside (0, 3]")
        return chebyshev(n, ripple_db)
    if n > MAX_ORDER_NUMERIC:
        raise PrototypeError(f"{APPROXIMATIONS[a]}: order {n} above {MAX_ORDER_NUMERIC}")
    return list(_g_allpole(a, n))


def chebyshev(n: int, ripple_db: float) -> list[float]:
    beta = math.log(1 / math.tanh(ripple_db / 17.37))
    gam = math.sinh(beta / (2 * n))
    a = [math.sin((2 * k - 1) * math.pi / (2 * n)) for k in range(1, n + 1)]
    b = [gam ** 2 + math.sin(k * math.pi / n) ** 2 for k in range(1, n + 1)]
    g = [2 * a[0] / gam]
    for k in range(2, n + 1):
        g.append(4 * a[k - 2] * a[k - 1] / (b[k - 2] * g[-1]))
    g_load = 1.0 if n % 2 else 1 / math.tanh(beta / 4) ** 2
    return [1.0] + g + [g_load]


@lru_cache(maxsize=None)
def _g_allpole(approx: str, n: int) -> tuple[float, ...]:
    if approx == "bessel":
        e = bessel_e(n)
    elif approx == "gaussian":
        e = gaussian_e(n)
    else:
        e = linphase_e(n, 0.5 if approx == "linphase05" else 0.05)
    return (1.0, *ladder(norm_3db(e)))


# ---- all-pole transfer functions E(s) (numpy coefficients, highest power first) ----------

def bessel_e(n: int) -> np.ndarray:
    """Reverse Bessel polynomial (unit delay at DC)."""
    a = [math.factorial(2 * n - k) / (2 ** (n - k) * math.factorial(k) * math.factorial(n - k))
         for k in range(n + 1)]
    return np.array(a[::-1], dtype=float)


def gaussian_e(n: int) -> np.ndarray:
    """|E(jw)|^2 = sum_k w^2k / k!  (Taylor series of exp(w^2), Dishal)."""
    p = [(-1) ** k / math.factorial(k) for k in range(n + 1)]          # P(x), x = s^2, low -> high
    xr = np.roots(p[::-1])
    s = -np.sqrt(xr.astype(complex))                                   # left half plane
    e = np.real(np.poly(s))
    return e / e[-1]


def linphase_e(n: int, eps_deg: float, grid: int = 120) -> np.ndarray:
    """All-pole E(s) whose phase arg E(jw) stays within w +- eps over the widest band [0, w_e].

    For fixed w the condition is linear in the coefficients (E(jw) inside a cone of
    half-angle eps around angle w), so feasibility of a band is a linear program;
    w_e is found by bisection. At the limit the error is equiripple (Chebyshev
    alternation), cf. Ulbrich & Piloty's equiripple-phase-error filters.
    """
    eps = math.radians(eps_deg)

    def lp(we: float):
        # scaled variable u = w / we in (0, 1]: unknowns b_k = a_k * we^k keep the LP well conditioned
        u = np.linspace(1.0 / (grid * n), 1.0, grid * n)
        w = we * u
        pw = np.array([u ** k for k in range(n + 1)])                 # (n+1, K)
        re = np.array([(k % 4 == 0) - (k % 4 == 2) for k in range(n + 1)], float)[:, None] * pw
        im = np.array([(k % 4 == 1) - (k % 4 == 3) for k in range(n + 1)], float)[:, None] * pw
        lo, hi = w - eps, w + eps
        c1 = np.cos(lo) * im - np.sin(lo) * re          # >= 0 : angle >= w - eps
        c2 = np.sin(hi) * re - np.cos(hi) * im          # >= 0 : angle <= w + eps
        rows = np.vstack([c1.T, c2.T])                  # (2K, n+1); column 0 multiplies b0 = 1
        rows = rows / np.linalg.norm(rows, axis=1)[:, None]
        # maximise t: rows[:,1:] b + rows[:,0] >= t  ->  -rows[:,1:] b + t <= rows[:,0]
        a_ub = np.hstack([-rows[:, 1:], np.ones((len(rows), 1))])
        res = linprog(np.r_[np.zeros(n), -1.0], A_ub=a_ub, b_ub=rows[:, 0],
                      bounds=[(None, None)] * n + [(None, 1.0)], method="highs")
        if res.status != 0:
            return None, -1.0
        return np.r_[1.0, res.x[:n] / we ** np.arange(1, n + 1)], res.x[n]

    lo_w, hi_w = 0.05, 1.0
    while lp(hi_w)[1] >= 0:
        lo_w, hi_w = hi_w, hi_w * 1.5
        if hi_w > 100:
            raise PrototypeError(f"linear-phase approximation n={n} did not converge")
    for _ in range(50):
        mid = (lo_w + hi_w) / 2
        if lp(mid)[1] >= 0:
            lo_w = mid
        else:
            hi_w = mid
    a, _ = lp(lo_w)
    e = a[::-1]
    if np.any(np.real(np.roots(e)) >= 0):
        raise PrototypeError(f"linear-phase approximation n={n} is not stable")
    return e


def norm_3db(e: np.ndarray) -> np.ndarray:
    """Rescale frequency so |E(0)/E(j1)| = -3 dB."""
    e = np.asarray(e, float) / e[-1]
    mag2 = lambda w: abs(np.polyval(e, 1j * w)) ** 2 - 2.0   # noqa: E731
    w3 = brentq(mag2, 1e-6, 1e3)
    n = len(e) - 1
    return e * np.array([w3 ** (n - i) for i in range(n + 1)])


def ladder(e: np.ndarray) -> list[float]:
    """g1..g(n+1) of the doubly terminated ladder (shunt C first) with S21 = E(0)/E(s)."""
    e = np.asarray(e, float) / e[-1]
    n = len(e) - 1
    sign = np.array([(-1) ** (n - i) for i in range(n + 1)], float)
    q = np.polymul(e, e * sign)
    q[-1] = 0.0                                          # E(0)^2 - 1
    qx = q[0::2]                                         # q is even: polynomial in x = s^2
    m = 0                                                # exact roots at x = 0 (transmission
    while m < n and abs(qx[-1 - m]) <= 1e-9 * np.max(np.abs(qx)):   # flat at DC), kept exact
        m += 1
    xr = np.roots(qx[:len(qx) - m]) if m < n else np.zeros(0)
    xr = np.r_[xr, np.zeros(n - len(xr))].astype(complex)
    # roots of F: one of +-sqrt(x) per x root, left half plane. Reflection zeros on the
    # jw axis (x real < 0) are double roots of F(s)F(-s): take +j and -j alternately.
    axis = (xr.real < 0) & (np.abs(xr.imag) < 1e-6 * np.abs(xr))
    sr = -np.sqrt(xr)
    ax = np.sort(-xr[axis].real)
    sr[axis] = [1j * math.sqrt(v) * (1 if i % 2 == 0 else -1) for i, v in enumerate(ax)]
    f = -e[0] * np.real(np.poly(sr))
    # Y_in = (E - F) / (E + F); the s^n terms of E + F cancel. Each extraction of g*s
    # cancels the two leading terms of the remainder (one in the last step), so the
    # degrees are known exactly and no tolerance-based trimming is needed.
    num, den = e - f, (e + f)[1:]
    g = []
    for _ in range(n):
        k = len(num) - 1
        gk = num[0] / den[0]
        g.append(gk)
        rem = np.polysub(num, np.polymul([gk, 0.0], den))
        num, den = den, (rem[2:] if k >= 2 else rem[1:])
    g.append(num[-1] / den[-1])
    return [float(v) for v in g]


# ---- responses ------------------------------------------------------------------------

def load_resistance(g: list[float]) -> float:
    """Normalised load resistance of the ladder (g(n+1) or 1/g(n+1))."""
    n = len(g) - 2
    return g[-1] if n % 2 else 1 / g[-1]


def ladder_abcd(g: list[float], omega: np.ndarray) -> np.ndarray:
    """ABCD of the normalised ladder (shunt C first) at prototype frequencies omega (any real map)."""
    om = np.asarray(omega, float)
    m = np.zeros(om.shape + (2, 2), complex)
    m[..., 0, 0] = m[..., 1, 1] = 1
    for k, gk in enumerate(g[1:-1]):
        e = np.zeros_like(m)
        e[..., 0, 0] = e[..., 1, 1] = 1
        if k % 2 == 0:
            e[..., 1, 0] = 1j * om * gk          # shunt C
        else:
            e[..., 0, 1] = 1j * om * gk          # series L
        m = m @ e
    return m


def ladder_response(g: list[float], omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(S11, S21) of the prototype between 1 ohm and its load."""
    from .ideal import sparams
    return sparams(ladder_abcd(g, omega), 1.0, load_resistance(g))

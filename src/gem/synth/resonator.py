"""Coupled-resonator extraction on GEM's circuit models (spec §14.5, M12).

Small sub-circuits (one tapped resonator, a pair of coupled resonators) are
built from the same element models as the circuit simulation, on a lossless
copy of the substrate with Er taken at f0. Extracted quantities (Hong &
Lancaster ch. 8):

- resonances: zeros of Im Y_in seen by a probe port at an open end
  (Im Y_in rises through zero at a resonance of the otherwise closed structure);
- coupling of a synchronous pair: k = (f2^2 - f1^2) / (f2^2 + f1^2); the pair's
  mean frequency sqrt(f1 f2) gives the loading each resonator receives from
  the other;
- external Q of a tapped resonator: Qe = w0 * tau(w0) / 4, tau = group delay of
  S11 at its peak (the resonance with the port attached).

These are per-element solves (one gap, one tap at a time), not an
optimisation of the whole filter (D20).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import skrf as rf
from scipy.optimize import brentq
from skrf.circuit import Circuit

from ..circuit import mtl
from ..circuit.engine import CircuitContext
from ..design import Substrate
from ..elements import REGISTRY
from .mstrip import SynthError


def lossless_at(sub: Substrate, f0: float) -> Substrate:
    s = sub.at(f0)
    return Substrate(s.name, s.er, s.h, s.t, 0.0, 1e12)


class Ckt:
    """Sub-circuit of GEM element models with one probe/feed port."""

    def __init__(self, sub: Substrate, f: np.ndarray, lossy: bool = False):
        self.sub = sub
        self.lossy = lossy                # coupled blocks with losses (the other elements follow sub)
        self.freq = rf.Frequency.from_f(np.atleast_1d(np.asarray(f, float)), unit="hz")
        self.nodes: dict[str, list] = {}
        self.port_node: str | None = None
        self.z0 = 50.0
        self.n = 0

    def _add(self, ntw: rf.Network, nodes) -> None:
        self.n += 1
        ntw.name = f"e{self.n}"
        for k, nd in enumerate(nodes):
            self.nodes.setdefault(nd, []).append((ntw, k))

    def el(self, etype: str, nodes, attached: dict | None = None, **params) -> None:
        """attached: pin -> width of the line connected there (models that depend on it, e.g. MVIA)."""
        cls = REGISTRY[etype]
        ctx = CircuitContext(f"e{self.n}", Path("."), attached_widths=attached or {})
        self._add(cls.circuit(cls._check(dict(params)), self.sub, self.freq, ctx), nodes)

    def block(self, widths, gaps, length: float, nodes) -> None:
        """Coupled strips; nodes = [(L node, R node) per line]."""
        if len(widths) == 1:
            self.el("MLIN", nodes[0], W=widths[0], L=length)
            return
        ntw = mtl.coupled_network(self.freq, widths, gaps, length, self.sub, "b", dispersion=True,
                                  lossy=self.lossy)
        self._add(ntw, [nd for pair in nodes for nd in pair])

    def port(self, node: str, z0: float = 50.0) -> None:
        """Add a port (port 1 first)."""
        self.ports = getattr(self, "ports", []) + [(node, z0)]
        self.port_node, self.z0 = self.ports[0]

    def network(self) -> rf.Network:
        ports = getattr(self, "ports", [])
        cx = [[(Circuit.Port(self.freq, f"P{i + 1}", z0=z), 0)] + self.nodes[nd]
              for i, (nd, z) in enumerate(ports)]
        used = {nd for nd, _ in ports}
        cx += [v for k, v in self.nodes.items() if k not in used]
        bad = [k for k, v in self.nodes.items() if len(v) < 2 and k not in used]
        if bad:
            raise ValueError(f"dangling nodes {bad}")
        return Circuit(cx).network

    def s11(self) -> np.ndarray:
        return self.network().s[:, 0, 0]


def im_y(build, f) -> np.ndarray:
    """Im(Y_in) * z0 at the probe port of build(f) -> Ckt."""
    c = build(np.atleast_1d(f))
    s = c.s11()
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.imag((1 - s) / (1 + s))


def resonances(build, f_lo: float, f_hi: float, n: int = 240) -> list[float]:
    """Resonant frequencies in [f_lo, f_hi]: rising zero crossings of Im Y_in."""
    f = np.linspace(f_lo, f_hi, n)
    y = im_y(build, f)
    out = []
    for i in np.where((y[:-1] < 0) & (y[1:] >= 0) & np.isfinite(y[:-1]) & np.isfinite(y[1:]))[0]:
        out.append(brentq(lambda x: float(im_y(build, x)[0]), f[i], f[i + 1], xtol=f[i] * 1e-7))
    return out


def group_delay_peak(build, f_lo: float, f_hi: float, n: int = 400) -> tuple[float, float]:
    """(frequency, group delay [s]) of the S11 group-delay maximum in [f_lo, f_hi]."""
    def gd(f):
        s = build(f).s11()
        ph = np.unwrap(np.angle(s))
        return -np.gradient(ph, 2 * np.pi * f)
    f = np.linspace(f_lo, f_hi, n)
    t = gd(f)
    i = int(np.argmax(t[1:-1])) + 1
    # refine on a fine grid around the peak
    df = f[1] - f[0]
    f2 = np.linspace(f[i] - 2 * df, f[i] + 2 * df, 81)
    t2 = gd(f2)
    j = int(np.argmax(t2[1:-1])) + 1
    a, b, c = t2[j - 1], t2[j], t2[j + 1]
    den = a - 2 * b + c
    x = 0.5 * (a - c) / den if den != 0 else 0.0
    return f2[j] + x * (f2[1] - f2[0]), b - 0.25 * (a - c) * x


def qe_and_f(build, f0: float, span: float = 0.4) -> tuple[float, float]:
    """(Qe, loaded resonance) of a singly loaded resonator from its S11 group delay."""
    fr, tau = group_delay_peak(build, f0 * (1 - span), f0 * (1 + span))
    return 2 * math.pi * fr * tau / 4, fr


def pair_k(build, f0: float, span: float = 0.45) -> tuple[float, float]:
    """(k, sqrt(f1 f2)) of a synchronous pair: the two resonances nearest f0."""
    rs = resonances(build, f0 * (1 - span), f0 * (1 + span))
    if len(rs) < 2:
        raise SynthError(f"coupled pair: found {len(rs)} resonance(s) near f0, need 2")
    rs.sort(key=lambda x: abs(x - f0))
    f1, f2 = sorted(rs[:2])
    return (f2 ** 2 - f1 ** 2) / (f2 ** 2 + f1 ** 2), math.sqrt(f1 * f2)


def solve_monotonic(fn, target: float, lo: float, hi: float, what: str, log: bool = True,
                    xtol: float = 1e-6) -> float:
    """x in [lo, hi] with fn(x) = target (fn monotonic); scans for a bracket first."""
    xs = np.geomspace(lo, hi, 9) if log else np.linspace(lo, hi, 9)
    vals = []
    for x in xs:
        try:
            vals.append(fn(x) - target)
        except SynthError:
            vals.append(np.nan)
    for i in range(len(xs) - 1):
        a, b = vals[i], vals[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a * b <= 0:
            return brentq(lambda x: fn(x) - target, xs[i], xs[i + 1], xtol=xtol * xs[i])
    fin = [v for v in vals if np.isfinite(v)]
    rng = f"{min(fin) + target:.4g} … {max(fin) + target:.4g}" if fin else "-"
    raise SynthError(f"{what}: target {target:.4g} outside the reachable range {rng} "
                     f"({lo * 1e3:.3g}…{hi * 1e3:.3g} mm)")


def secant(fn, target: float, x0: float, x1: float, what: str, lo: float | None = None,
           hi: float | None = None, increasing: bool | None = None, log: bool = False,
           rtol: float = 2e-5, maxit: int = 14) -> float:
    """x with fn(x) = target by secant steps from x0, x1 (smooth fn near the solution);
    falls back to a bracketing solve in [lo, hi] if the steps leave the range or stall."""
    tr = (lambda x: math.log(x)) if log else (lambda x: x)
    it = (lambda u: math.exp(u)) if log else (lambda u: u)
    u0, u1 = tr(x0), tr(x1)
    f0_, f1_ = fn(x0) - target, fn(x1) - target
    for _ in range(maxit):
        if abs(f1_) <= rtol * abs(target) or f1_ == f0_:
            break
        u2 = u1 - f1_ * (u1 - u0) / (f1_ - f0_)
        u2 = min(max(u2, u1 - 0.5), u1 + 0.5) if log else u2
        x2 = it(u2)
        if (lo is not None and x2 < lo) or (hi is not None and x2 > hi):
            break
        u0, f0_ = u1, f1_
        u1, f1_ = u2, fn(x2) - target
    else:
        pass
    if abs(f1_) <= 10 * rtol * abs(target):
        return it(u1)
    if lo is None or hi is None:
        raise SynthError(f"{what}: no solution near {x0 * 1e3:.4g} mm")
    sgn = -1.0 if increasing is False else 1.0
    return solve_monotonic(lambda x: sgn * fn(x), sgn * target, lo, hi, what, log=log)

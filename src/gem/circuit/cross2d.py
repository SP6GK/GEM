"""Quasi-static 2D cross-section solver for strips in a layered stackup (spec §9.3, M19, D31).

Per-unit-length capacitance matrices of N strips on any copper layers of a `Stackup`:
C (with the dielectrics, complex: dielectric loss as eps' (1 - j tanD)) and C0 (all air). From them
L = mu0 eps0 C0^-1, Z0 / eps_eff of a single line and the modal multi-conductor line of coupled
strips - also strips on different layers (broadside / offset coupling).

Method: finite differences of div(eps grad phi) = 0 on a non-uniform rectilinear grid, cells
graded from d0 at strip edges up to the far field; ground planes are equipotential bands (their
copper thickness T), strips are rectangles W x T centred on their layer (T = 0: a line of nodes);
the box far away is grounded (stripline fields decay as exp(-pi x / b); open sides lie 25x the
stack size away). The charge on a conductor is the discrete Gauss law at its nodes (residual of the
assembled operator), so C is consistent with the discretisation. Conductor loss: Wheeler's
incremental inductance rule on the same solver (all conductor surfaces receding by delta/2).
Checked against the exact zero-thickness stripline (Cohn) and the exact edge-coupled stripline.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from ..stackup import Stackup

EPS0 = 8.8541878128e-12
MU0 = 4e-7 * math.pi
C0 = 299_792_458.0
ETA0 = MU0 * C0


@dataclass(frozen=True)
class Strip:
    layer: int              # 1-based copper layer
    x0: float               # left edge (m)
    x1: float               # right edge (m)
    ground: bool = False    # grounded conductor (CPW side ground, M20): held at 0 V, not in C


def _grid(fixed: list[float], singular: list[float], lo: float, hi: float, d0: float, dmax: float,
          growth: float = 0.1) -> np.ndarray:
    """1D grid through all `fixed` points; cell size d0 at the `singular` points growing linearly
    (by `growth` x the distance) up to dmax."""
    pts = sorted({min(max(v, lo), hi) for v in fixed} | {lo, hi})
    sing = np.array(sorted(singular)) if singular else np.array([0.5 * (lo + hi)])

    def size(x):
        return min(dmax, d0 + growth * float(np.min(np.abs(sing - x))))
    out = [pts[0]]
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-15:
            continue
        x, seg = a, []
        while True:
            s = min(size(x), size(min(x + size(x), b)))
            if x + 1.5 * s >= b:
                break
            x += s
            seg.append(x)
        if seg:                                 # stretch the interior points to land exactly on b
            n = len(seg) + 1
            span = np.array([a] + seg + [b])
            span = a + (span - a) * (b - a) / (span[-1] - a)
            seg = list(span[1:-1])
            del n
        out += seg + [b]
    return np.array(out)


def _key(stk: Stackup) -> tuple:
    return (tuple(stk.h), tuple(stk.er), tuple(stk.tand), stk.t, tuple(stk.planes))


SOLVER_VERSION = 4          # bump when _solve changes: invalidates the disk cache


def _cache_dir():
    import os
    from pathlib import Path
    d = os.environ.get("GEM_CACHE")
    return Path(d) if d else Path.home() / ".cache" / "gem" / "cross2d"


@lru_cache(maxsize=256)
def _solve_cached(skey: tuple, strips: tuple[Strip, ...], refine: float, shrink: float):
    """In memory and on disk (~/.cache/gem/cross2d, or $GEM_CACHE): solves take 0.3-3 s and the same
    cross-sections recur in every simulation, synthesis and test."""
    import hashlib
    key = repr((SOLVER_VERSION, skey, tuple((s.layer, round(s.x0, 12), round(s.x1, 12), s.ground) for s in strips),
                round(refine, 9), round(shrink, 15)))
    path = _cache_dir() / (hashlib.sha1(key.encode()).hexdigest() + ".npz")
    if path.exists():
        try:
            z = np.load(path)
            return z["c"], z["c0"]
        except (OSError, ValueError, KeyError):
            pass
    h, er, tand, t, planes = skey
    stk = Stackup(list(h), list(er), list(tand), t=t, planes=list(planes))
    c, c0 = _solve(stk, strips, refine, shrink)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, c=c, c0=c0)
        tmp.replace(path)
    except OSError:
        pass
    return c, c0


def capacitance(stk: Stackup, strips, refine: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """(C complex (N, N), C0 (N, N)) [F/m] of `strips` (Strip list) in the stackup."""
    c, c0 = _solve_cached(_key(stk), tuple(strips), float(refine), 0.0)
    return c.copy(), c0.copy()


def _solve(stk: Stackup, strips: tuple[Strip, ...], refine: float, shrink: float):
    import scipy.sparse as sp
    from scipy.sparse.linalg import splu
    n = stk.n
    t = stk.t
    zc = [stk.z(k) for k in range(1, n + 1)]          # layer centres
    widths = [s.x1 - s.x0 for s in strips]
    feats = widths + [min(stk.h)]
    xs_sorted = sorted([s.x0 for s in strips] + [s.x1 for s in strips])
    gaps = [b - a for a, b in zip(xs_sorted[:-1], xs_sorted[1:]) if b - a > 1e-12]
    feats += gaps
    if t > 0:
        feats.append(4 * t)
    # edge cell: zero-thickness strips need /320 (Z0 within 0.25 % of the exact stripline); thick copper
    # has no edge singularity and converges 4x coarser (within 0.11 % of refine 2, M20)
    d0 = min(feats) / ((80 if t > 0 else 320) * refine)
    # vertical extent: the ground planes enclosing all strips bound the box (no field beyond them),
    # otherwise open air far away
    used_layers = [s.layer for s in strips]
    p_top = max((p for p in stk.planes if p < min(used_layers)), default=None)
    p_bot = min((p for p in stk.planes if p > max(used_layers)), default=None)
    top_plane, bot_plane = p_top is not None, p_bot is not None
    zlo_c = zc[p_bot - 1] if bot_plane else zc[-1]
    zhi_c = zc[p_top - 1] if top_plane else zc[0]
    xmin, xmax = min(s.x0 for s in strips), max(s.x1 for s in strips)
    height = zhi_c - zlo_c
    span = max(xmax - xmin, height, max(widths))
    air = 25 * span
    ylo = zlo_c - t / 2 if bot_plane else zc[-1] - air
    yhi = zhi_c + t / 2 if top_plane else zc[0] + air
    # lateral extent: far enough for the fields to vanish
    side = 12 * max(height, max(widths)) + 2 * max(widths)
    if not (top_plane and bot_plane):
        side = max(side, air)
    xlo, xhi = xmin - side, xmax + side
    dmax_x = max(span, side / 6)
    # grid lines: strip edges, conductor and plane faces, dielectric interfaces
    used = sorted({s.layer for s in strips})
    xfix = [v for s in strips for v in (s.x0 + shrink, s.x1 - shrink)]
    yfix, ysing = [], []
    for k in range(1, n + 1):
        lo_, hi_ = zc[k - 1] - t / 2, zc[k - 1] + t / 2
        if not ylo - 1e-15 <= zc[k - 1] <= yhi + 1e-15:
            continue
        if k in stk.planes:                       # plane surfaces recede into the plane (loss rule)
            yfix += [lo_ + shrink, hi_ - shrink] if t > 0 else [zc[k - 1]]
        elif k in used:
            yfix += [lo_ + shrink, hi_ - shrink, zc[k - 1]] if t > 0 else [zc[k - 1]]
            ysing += [lo_, hi_] if t > 0 else [zc[k - 1]]
        else:
            yfix += [zc[k - 1]]
    for k in range(1, n):                         # dielectric faces
        yfix += [v for v in (zc[k - 1] - t / 2, zc[k] + t / 2) if ylo <= v <= yhi]
    x = _grid(xfix, xfix, xlo, xhi, d0, dmax_x / 4)
    y = _grid(yfix, ysing + [zc[k - 1] for k in stk.planes if ylo <= zc[k - 1] <= yhi], ylo, yhi, d0,
              max(height, span) / 16 if top_plane and bot_plane else span / 4)
    nx, ny = len(x), len(y)
    dx, dy = np.diff(x), np.diff(y)
    ym = 0.5 * (y[:-1] + y[1:])

    # cell permittivity (complex) by height
    eps_c = np.ones(ny - 1, dtype=complex)
    for d in range(n - 1):                        # dielectric d between layers d+1 and d+2 (incl. copper bands)
        top_, bot_ = zc[d], zc[d + 1]
        if d == 0:                                # outer copper sits on the laminate: air beside it
            top_ -= t / 2
        if d == n - 2:
            bot_ += t / 2
        m = (ym < top_) & (ym > bot_)
        eps_c[m] = stk.er[d] * (1 - 1j * stk.tand[d])
    eps_cell = np.broadcast_to(eps_c[None, :], (nx - 1, ny - 1))

    # Dirichlet nodes: box boundary, planes, strips
    X, Y = np.meshgrid(x, y, indexing="ij")
    tol = 1e-12 + d0 * 1e-6
    fixed = np.zeros((nx, ny), dtype=int) - 1      # -1 free, 0 ground, k+1 strip k
    fixed[0, :] = fixed[-1, :] = 0
    fixed[:, 0] = fixed[:, -1] = 0
    for k in stk.planes:
        zz = zc[k - 1]
        th = max(t / 2 - shrink, 0.0)
        band = (Y >= zz - th - tol) & (Y <= zz + th + tol)
        fixed[band] = 0
    sig = [s for s in strips if not s.ground]
    for s in strips:
        zz = zc[s.layer - 1]
        th = max(t / 2 - shrink, 0.0)
        m = ((X >= s.x0 + shrink - tol) & (X <= s.x1 - shrink + tol) & (Y >= zz - th - tol) & (Y <= zz + th + tol))
        if not m.any():
            raise ValueError("strip not resolved by the 2D grid")
        fixed[m] = 0 if s.ground else sig.index(s) + 1

    def assemble(eps):
        ax = np.zeros((nx - 1, ny), dtype=complex)    # coupling (i,j)-(i+1,j)
        ax[:, 1:] += eps * dy[None, :] / 2
        ax[:, :-1] += eps * dy[None, :] / 2
        ax /= dx[:, None]
        ay = np.zeros((nx, ny - 1), dtype=complex)    # coupling (i,j)-(i,j+1)
        ay[1:, :] += eps * dx[:, None] / 2
        ay[:-1, :] += eps * dx[:, None] / 2
        ay /= dy[None, :]
        idx = np.arange(nx * ny).reshape(nx, ny)
        rows = np.concatenate([idx[:-1, :].ravel(), idx[1:, :].ravel(), idx[:, :-1].ravel(), idx[:, 1:].ravel()])
        cols = np.concatenate([idx[1:, :].ravel(), idx[:-1, :].ravel(), idx[:, 1:].ravel(), idx[:, :-1].ravel()])
        vals = np.concatenate([ax.ravel(), ax.ravel(), ay.ravel(), ay.ravel()])
        off = sp.csr_matrix((-vals, (rows, cols)), shape=(nx * ny, nx * ny))
        diag = -np.asarray(off.sum(axis=1)).ravel()
        return (off + sp.diags(diag)).tocsr()

    fl = fixed.ravel()
    free = np.where(fl < 0)[0]
    out = []
    for eps in (eps_cell, np.ones_like(eps_cell)):
        k_full = assemble(eps)
        kff = k_full[free][:, free].tocsc()
        lu = splu(kff)
        cm = np.zeros((len(sig), len(sig)), dtype=complex)
        for j in range(len(sig)):
            phi = np.zeros(nx * ny, dtype=complex)
            phi[fl == j + 1] = 1.0
            rhs = -(k_full[free] @ phi)
            phi[free] = lu.solve(rhs)
            q = k_full @ phi                          # node charges / eps0
            for i in range(len(sig)):
                cm[i, j] = EPS0 * q[fl == i + 1].sum()
        out.append(cm)
    c, c0 = out
    c0 = np.real(c0)
    return 0.5 * (c + c.T), 0.5 * (c0 + c0.T)


# ---- derived line quantities ----------------------------------------------------------------------

def single(stk: Stackup, layer: int, w: float, refine: float = 1.0) -> tuple[float, float, float]:
    """(Z0, eps_eff, tan_delta_eff) of one strip of width w on `layer`."""
    c, c0 = capacitance(stk, [Strip(layer, -w / 2, w / 2)], refine)
    cr, ci = c[0, 0].real, -c[0, 0].imag
    z0 = 1 / (C0 * math.sqrt(cr * c0[0, 0]))
    return z0, cr / c0[0, 0], ci / cr


def conductor_r(stk: Stackup, strips, f: np.ndarray, refine: float = 1.0) -> np.ndarray:
    """Conductor-loss resistance matrix (F, N, N) [ohm/m] by Wheeler's incremental inductance rule:
    R = Rs / mu0 * dL/dn with all conductor surfaces (strips and planes) receding by delta."""
    strips = tuple(strips)
    _, c0 = _solve_cached(_key(stk), strips, float(refine), 0.0)
    w_min = min(s.x1 - s.x0 for s in strips)
    delta = min(w_min, min(stk.h), stk.t if stk.t > 0 else w_min) / 40
    _, c0s = _solve_cached(_key(stk), strips, float(refine), delta)
    l0 = MU0 * EPS0 * np.linalg.inv(c0)
    ls = MU0 * EPS0 * np.linalg.inv(c0s)
    dldn = (ls - l0) / delta                         # surfaces receding by delta
    rs = np.sqrt(np.pi * np.asarray(f, float) * MU0 / stk.cond)
    return rs[:, None, None] * dldn[None] / MU0


def per_unit_length(stk: Stackup, strips, f: np.ndarray, lossy: bool = True, refine: float = 1.0):
    """(Z', Y') (F, N, N) of the strips (quasi-static: frequency independent L, C; losses scale)."""
    f = np.asarray(f, float)
    w = 2 * np.pi * f
    c, c0 = capacitance(stk, strips, refine)
    lmat = MU0 * EPS0 * np.linalg.inv(c0)
    if not lossy:
        c = np.real(c) + 0j
    zp = 1j * w[:, None, None] * lmat[None].astype(complex)
    yp = 1j * w[:, None, None] * c[None]
    if lossy:
        zp = zp + conductor_r(stk, strips, f, refine)
    return zp, yp


def width_for(stk: Stackup, layer: int, z0: float, refine: float = 1.0) -> float:
    """Strip width with characteristic impedance z0 on `layer`: bracketing on a coarse grid, then
    secant steps on the normal grid (Z0 within 0.01 %)."""
    from scipy.optimize import brentq
    ref = min(stk.h)
    lo, hi = 0.02 * ref, 30 * ref
    coarse = lambda lw: single(stk, layer, math.exp(lw), 0.15 * refine)[0] - z0          # noqa: E731
    if coarse(math.log(lo)) < 0 or coarse(math.log(hi)) > 0:
        raise ValueError(f"{z0:g} ohm not realisable on L{layer} (W {lo * 1e3:.3g}-{hi * 1e3:.3g} mm)")
    x0 = brentq(coarse, math.log(lo), math.log(hi), xtol=1e-3)
    fine = lambda lw: single(stk, layer, math.exp(lw), refine)[0] - z0                     # noqa: E731
    x1 = x0 + 0.02
    f0, f1 = fine(x0), fine(x1)
    for _ in range(6):
        if abs(f1) < 1e-4 * z0 or f1 == f0:
            break
        x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
        f1 = fine(x1)
    return math.exp(x1)


def stripline_z0_exact(w: float, b: float, er: float) -> float:
    """Exact Z0 of a zero-thickness strip centred between planes b apart (Cohn):
    Z0 = 30 pi / sqrt(er) K(k) / K(k'), k = sech(pi w / 2b)."""
    from scipy.special import ellipk
    k = 1 / math.cosh(math.pi * w / (2 * b))
    kp = math.tanh(math.pi * w / (2 * b))
    return 30 * math.pi / math.sqrt(er) * ellipk(k * k) / ellipk(kp * kp)


def coupled_stripline_exact(w: float, s: float, b: float, er: float) -> tuple[float, float]:
    """Exact (Z0e, Z0o) of two zero-thickness strips centred between planes b apart (Cohn 1955)."""
    from scipy.special import ellipk
    a, c = math.pi * w / (2 * b), math.pi * (w + s) / (2 * b)
    ke = math.tanh(a) * math.tanh(c)
    ko = math.tanh(a) / math.tanh(c)
    z = lambda k: 30 * math.pi / math.sqrt(er) * ellipk(1 - k * k) / ellipk(k * k)   # noqa: E731
    return z(ke), z(ko)

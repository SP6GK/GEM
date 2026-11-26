"""Tiny 2-D finite-difference quasi-static solver for (coupled) microstrip.

Independent reference for the closed-form models: solves div(eps grad phi) = 0
on a uniform grid (grounded box, ground plane at y=0, zero-thickness strips at
y=h) and gets per-unit-length capacitance from the field energy. Accuracy is
~1-2 % at the default resolution, which is enough to catch formula errors.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

C0 = 299_792_458.0
EPS0 = 8.8541878128e-12


def _energy_capacitance(er: float, h: float, strips: list[tuple[float, float, float]], cells_h: int) -> float:
    """strips: (x_left, x_right, potential). Returns C' = 2*energy / 1V^2-normalisation (see callers)."""
    d = h / cells_h
    x_min = min(s[0] for s in strips) - 10 * h
    x_max = max(s[1] for s in strips) + 10 * h
    nx = int(round((x_max - x_min) / d)) + 1
    ny = 12 * cells_h + 1
    jh = cells_h
    fixed = np.zeros((ny, nx), dtype=bool)
    val = np.zeros((ny, nx))
    fixed[0, :] = fixed[-1, :] = True
    fixed[:, 0] = fixed[:, -1] = True
    xs = x_min + d * np.arange(nx)
    for x0, x1, v in strips:
        m = (xs >= x0 - 1e-12) & (xs <= x1 + 1e-12)
        fixed[jh, m] = True
        val[jh, m] = v

    # edge permittivities
    eh = np.where(np.arange(ny)[:, None] < jh, er, 1.0) * np.ones((1, nx - 1))      # horizontal edges
    eh[jh, :] = (er + 1) / 2
    ev = np.where(np.arange(ny - 1)[:, None] < jh, er, 1.0) * np.ones((1, nx))      # vertical edges (j, j+1)

    flat_val = val.ravel()
    free = ~fixed.ravel()
    idx = -np.ones(ny * nx, dtype=int)
    idx[free] = np.arange(free.sum())
    node = np.arange(ny * nx).reshape(ny, nx)
    k1 = np.concatenate([node[:, :-1].ravel(), node[:-1, :].ravel()])
    k2 = np.concatenate([node[:, 1:].ravel(), node[1:, :].ravel()])
    w = np.concatenate([eh.ravel(), ev.ravel()])
    n = int(free.sum())
    i1, i2 = idx[k1], idx[k2]
    diag = np.bincount(i1[i1 >= 0], w[i1 >= 0], n) + np.bincount(i2[i2 >= 0], w[i2 >= 0], n)
    both = (i1 >= 0) & (i2 >= 0)
    rows = np.concatenate([i1[both], i2[both], np.arange(n)])
    cols = np.concatenate([i2[both], i1[both], np.arange(n)])
    data = np.concatenate([-w[both], -w[both], diag])
    m1 = (i1 >= 0) & (i2 < 0)          # free node 1, fixed node 2
    m2 = (i2 >= 0) & (i1 < 0)
    b = (np.bincount(i1[m1], w[m1] * flat_val[k2[m1]], n) + np.bincount(i2[m2], w[m2] * flat_val[k1[m2]], n))
    A = sp.csr_matrix((data, (rows, cols)), shape=(n, n))
    phi = val.copy().ravel()
    phi[free] = spla.spsolve(A, b)
    phi = phi.reshape(ny, nx)
    energy2 = (eh * np.diff(phi, axis=1) ** 2).sum() + (ev * np.diff(phi, axis=0) ** 2).sum()
    return EPS0 * energy2          # = integral eps |grad phi|^2 (2x the stored energy)


def single(w: float, h: float, er: float, cells_h: int = 24) -> tuple[float, float]:
    """(Z0, eps_eff) of a zero-thickness microstrip."""
    strips = [(-w / 2, w / 2, 1.0)]
    c = _energy_capacitance(er, h, strips, cells_h)
    ca = _energy_capacitance(1.0, h, strips, cells_h)
    return 1 / (C0 * math.sqrt(c * ca)), c / ca


def coupled(w: float, s: float, h: float, er: float, cells_h: int = 24) -> tuple[float, float, float, float]:
    """(Z0e, Z0o, eps_eff_e, eps_eff_o) of symmetric coupled microstrip."""
    out = []
    for sign in (1.0, -1.0):
        strips = [(-s / 2 - w, -s / 2, 1.0), (s / 2, s / 2 + w, sign)]
        # two strips at |V|=1: integral = 2 * C_mode
        c = _energy_capacitance(er, h, strips, cells_h) / 2
        ca = _energy_capacitance(1.0, h, strips, cells_h) / 2
        out.append((1 / (C0 * math.sqrt(c * ca)), c / ca))
    (ze, ee), (zo, eo) = out
    return ze, zo, ee, eo

"""Lookup of the EM-characterised stripline / CPWG discontinuity tables (spec §9.5, M19b)."""
from __future__ import annotations

import importlib

import numpy as np

TOL = 0.02                      # relative overshoot of a table axis that is clamped silently


def lookup(fam: str, kind: str, *point: float) -> tuple[list[float] | None, str | None]:
    """(parameters, note) of a discontinuity by multilinear interpolation (logarithmic axes; an axis that
    contains 0 is linear). None without a table. Points outside the table are clamped, with a note."""
    try:
        tab = importlib.import_module(f"gem.circuit.{fam}_table").TABLE.get(kind)
    except ImportError:
        tab = None
    if tab is None:
        return None, None
    data = np.asarray(tab["data"], float)
    note = None
    for ax, v in zip(tab["axes"], point):
        a = np.asarray(ax, float)
        if v < a[0] * (1 - TOL) - 1e-12 or v > a[-1] * (1 + TOL) + 1e-12:
            note = f"outside the EM-characterised range ({v:.3g} not in {a[0]:g}-{a[-1]:g}): held at its end"
        v = min(max(v, a[0]), a[-1])
        x, q = (a, v) if a[0] <= 0 else (np.log(a), np.log(v))
        i = int(np.clip(np.searchsorted(x, q) - 1, 0, len(a) - 2))
        t = (q - x[i]) / (x[i + 1] - x[i])
        data = data[i] * (1 - t) + data[i + 1] * t
    return [float(v) for v in data], note


EPS0, MU0 = 8.8541878e-12, 4e-7 * np.pi
ADJACENT = {3: ((0, 2), (1, 2)), 4: ((0, 1), (1, 2), (2, 3), (3, 0))}       # tee: branch - main arms; cross


def node_y(f, n: int, c: float, m: float) -> np.ndarray:
    """(F, n, n) admittance of a junction node: shunt capacitance c [F] and a mutual inductance m [H] between
    adjacent arms (the current turning the corner takes a shorter path than the one going straight)."""
    w = 2 * np.pi * np.asarray(f, float)
    lm = np.zeros((n, n))
    for i, j in ADJACENT[n]:
        lm[i, j] = lm[j, i] = m
    y = np.linalg.inv(1j * w[:, None, None] * lm + 1e-7 * np.eye(n))
    return y - y.sum(2)[:, :, None] * y.sum(1)[:, None, :] / (y.sum((1, 2)) + 1j * w * c)[:, None, None]

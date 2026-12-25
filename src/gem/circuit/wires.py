"""Coupled thin dipoles by the induced-EMF method (spec §6.9, M21): Yagi and log-periodic arrays.

Parallel, centre-fed, side-by-side strip dipoles with sinusoidal currents. The self reactance is the
closed form of gem.elements.antenna.dipole_z (equivalent radius W/4); the mutual impedance (and, at the distance of
one radius, the self resistance) integrates the
field of one dipole along the other (Balanis 8-68 ff.) numerically. A printed dipole's current wavenumber is
k0 sqrt(eeff) (strip_eeff, valid for one dipole on a narrow board). In an array all elements share one wide
sheet, which loads them more and slows the near-field coupling: ARRAY_LOADING, ARRAY_COUPLING (spec §16.7).
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

C0 = 299_792_458.0
ETA0 = 376.730313668
# (eps - 1) of the element currents and of the coupling, relative to strip_eeff - 1: fitted to the openEMS input
# impedance of one 4-element Yagi (2.4 GHz, 1.6 mm FR4; spec §16.7)
ARRAY_LOADING, ARRAY_COUPLING = 1.387, 0.457


@lru_cache(maxsize=None)
def _gauss(n: int):
    return np.polynomial.legendre.leggauss(n)


def mutual(f, l1: float, l2: float, d: float, ee1=1.0, ee2=1.0, n: int = 81) -> np.ndarray:
    """Mutual impedance (F,) at the feed points of two parallel dipoles of total lengths l1, l2 (centres
    side by side, distance d)."""
    f = np.atleast_1d(np.asarray(f, float))
    k0 = 2 * np.pi * f / C0
    k1, k2 = k0 * np.sqrt(ee1), k0 * np.sqrt(ee2)
    h1, h2 = l1 / 2, l2 / 2
    # dipole 2's half is integrated by Gauss-Legendre on [0, h2] (even integrand)
    x, w = _gauss(n)
    z = (x + 1) / 2 * h2
    w = w * h2                                   # both halves
    r1, r2, r0 = np.hypot(d, z - h1), np.hypot(d, z + h1), np.hypot(d, z)
    e = lambda r: np.exp(-1j * np.outer(k0, r)) / r                              # noqa: E731
    # field of dipole 1 for a unit current maximum (exact for k1 = k0; its current wavenumber otherwise)
    ez = -1j * ETA0 / (4 * np.pi) * (e(r1) + e(r2) - 2 * np.cos(k1 * h1)[:, None] * e(r0))
    i2 = np.sin(k2[:, None] * (h2 - z))
    s1, s2 = np.sin(k1 * h1), np.sin(k2 * h2)
    s1 = np.where(np.abs(s1) < 0.03, 0.03, s1)
    s2 = np.where(np.abs(s2) < 0.03, 0.03, s2)
    return -(ez * i2 * w).sum(axis=1) / (s1 * s2)


def z_matrix(f, lengths, xs, w: float, eeff, loss=0.0) -> np.ndarray:
    """(F, N, N) impedance matrix of parallel dipoles at positions xs. eeff: (F,) of the printed strip;
    loss: TanD er / (er - 1), so that eps_eff has the loss tangent loss (eps_eff - 1) / eps_eff."""
    from ..elements.antenna import dipole_z
    f = np.atleast_1d(np.asarray(f, float))
    n = len(lengths)
    air = np.broadcast_to(np.asarray(eeff, float), f.shape) - 1
    ee, ec = 1 + ARRAY_LOADING * air, 1 + ARRAY_COUPLING * air
    z = np.zeros((len(f), n, n), dtype=complex)
    def coupling(i, j, d, nodes=81):
        # a medium of permittivity ec: wavenumbers and wave impedance scale with sqrt(ec)
        return mutual(f * np.sqrt(ec), lengths[i], lengths[j], d, ee / ec, ee / ec, nodes) / np.sqrt(ec)
    for i in range(n):
        # the slowed current radiates from the physical length: resistance as the coupling at one radius
        x, x1 = (dipole_z(f * s, lengths[i], w / 4, ee).imag for s in (1.0, 1.001))
        # dielectric loss: w -> w (1 - j delta / 2) in j X(w)
        r_loss = np.maximum(loss * (ee - 1) / ee / 2 * (x1 - x) / 0.001, 0.0)
        z[:, i, i] = coupling(i, i, w / 4, 201).real + r_loss + 1j * x
        for j in range(i):
            z[:, i, j] = z[:, j, i] = coupling(i, j, abs(xs[i] - xs[j]))
    return z


def yagi_zin(f, lengths, xs, driven: int, w: float, eeff, loss=0.0) -> tuple[np.ndarray, np.ndarray]:
    """(Zin (F,), currents (F, N) for 1 V) of an array with every element but `driven` shorted."""
    y = np.linalg.inv(z_matrix(f, lengths, xs, w, eeff, loss))
    return 1 / y[:, driven, driven], y[:, :, driven]


def lpda_zin(f, lengths, xs, w: float, eeff, z0, gamma_per_m, stub: float = 0.0, loss=0.0) -> tuple[np.ndarray, np.ndarray]:
    """Log-periodic dipole array (Carrel): element 0 (shortest) at the feed; the feeder (z0, gamma arrays over
    f) is crossed between neighbours; `stub` = shorted feeder length behind the longest element (0: open).
    Returns (Zin, base currents (F, N) for 1 A at the feed)."""
    f = np.atleast_1d(np.asarray(f, float))
    n = len(lengths)
    ya = np.linalg.inv(z_matrix(f, lengths, xs, w, eeff, loss))
    z0 = np.broadcast_to(np.asarray(z0, dtype=complex), (len(f),))
    g = np.broadcast_to(np.asarray(gamma_per_m, dtype=complex), (len(f),))
    yt = np.zeros_like(ya)
    for i in range(n - 1):
        gl = g * abs(xs[i + 1] - xs[i])
        c, s = 1 / (z0 * np.tanh(gl)), 1 / (z0 * np.sinh(gl))
        yt[:, i, i] += c
        yt[:, i + 1, i + 1] += c
        yt[:, i, i + 1] += s                       # + : crossed feeder (phase reversal per element)
        yt[:, i + 1, i] += s
    if stub > 0:
        yt[:, -1, -1] += 1 / (z0 * np.tanh(g * stub))
    src = np.zeros((len(f), n, 1), dtype=complex)
    src[:, 0, 0] = 1.0
    v = np.linalg.solve(ya + yt, src)
    return v[:, 0, 0], (ya @ v)[:, :, 0]


def pattern(f0: float, currents, lengths, xs, eeff: float, theta, phi) -> np.ndarray:
    """|E|^2 (relative) of dipoles along y at positions x (free-space pattern): theta from +z, phi from +x."""
    k0 = 2 * np.pi * f0 / C0
    ux, uy = np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi)
    e = 0
    for i, ln, x in zip(currents, lengths, xs):
        k, h = k0 * np.sqrt(eeff), ln / 2
        # transform of sin(k (h - |y|)) / sin(k h) along y
        d = k * k - (k0 * uy) ** 2
        t = 2 * k * (np.cos(k0 * uy * h) - np.cos(k * h)) / (d * np.sin(k * h))
        e = e + i * t * np.exp(1j * k0 * ux * x)
    return np.abs(e) ** 2 * (1 - uy ** 2)


def directivity(f0, currents, lengths, xs, eeff: float) -> tuple[float, float]:
    """(Dmax toward +x [dBi], front-to-back ratio +x / -x [dB])."""
    th, wt = np.polynomial.legendre.leggauss(60)
    th = np.arccos(th)
    ph = np.linspace(0, 2 * np.pi, 120, endpoint=False)
    t, p = np.meshgrid(th, ph, indexing="ij")
    u = pattern(f0, currents, lengths, xs, eeff, t, p)
    prad = float((u * wt[:, None]).sum() * 2 * np.pi / len(ph))
    fr = [float(pattern(f0, currents, lengths, xs, eeff, np.array(np.pi / 2), np.array(a))) for a in (0.0, np.pi)]
    return 10 * np.log10(4 * np.pi * fr[0] / prad), 10 * np.log10(fr[0] / fr[1])

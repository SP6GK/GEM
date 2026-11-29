"""Ideal two-port blocks (ABCD) for fast filter responses (spec §14.3).

A block is a function f[Hz] (array) -> ABCD array (F, 2, 2). Transmission
lines are TEM: electrical length proportional to frequency.
"""
from __future__ import annotations

from typing import Callable

import numpy as np

Block = Callable[[np.ndarray], np.ndarray]


def _abcd(a, b, c, d) -> np.ndarray:
    a, b, c, d = np.broadcast_arrays(*(np.asarray(v, dtype=complex) for v in (a, b, c, d)))
    m = np.empty(a.shape + (2, 2), dtype=complex)
    m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1] = a, b, c, d
    return m


def series(z: Callable[[np.ndarray], np.ndarray]) -> Block:
    """Series impedance z(f)."""
    return lambda f: _abcd(1, z(f), 0, 1)


def shunt(y: Callable[[np.ndarray], np.ndarray]) -> Block:
    """Shunt admittance y(f) to ground."""
    return lambda f: _abcd(1, 0, y(f), 1)


def tline(z: float, theta0: float, f0: float) -> Block:
    """Line of impedance z, electrical length theta0 [rad] at f0."""
    def blk(f):
        t = theta0 * f / f0
        return _abcd(np.cos(t), 1j * z * np.sin(t), 1j * np.sin(t) / z, np.cos(t))
    return blk


def open_stub(z: float, theta0: float, f0: float) -> Block:
    return shunt(lambda f: 1j * np.tan(theta0 * f / f0) / z)


def short_stub(z: float, theta0: float, f0: float) -> Block:
    return shunt(lambda f: -1j / (z * np.tan(theta0 * f / f0)))


def inverter(j: float) -> Block:
    """Ideal admittance inverter J (frequency independent): ABCD [[0, j/J], [jJ, 0]]."""
    return lambda f: _abcd(np.zeros(len(f)), 1j / j, 1j * j, np.zeros(len(f)))


def coupled_section(z0e: float, z0o: float, theta0: float, f0: float) -> Block:
    """Parallel-coupled section used between pins 1 and 3 (2 and 4 open), TEM."""
    def blk(f):
        t = theta0 * f / f0
        z11 = -0.5j * (z0e + z0o) / np.tan(t)
        z21 = -0.5j * (z0e - z0o) / np.sin(t)
        return _abcd(z11 / z21, (z11 ** 2 - z21 ** 2) / z21, 1 / z21, z11 / z21)
    return blk


def cascade(blocks: list[Block], f: np.ndarray) -> np.ndarray:
    m = _abcd(np.ones(len(f)), 0, 0, 1)
    for b in blocks:
        m = m @ b(f)
    return m


def sparams(abcd: np.ndarray, z1: float = 50.0, z2: float = 50.0) -> tuple[np.ndarray, np.ndarray]:
    """(S11, S21) between real terminations z1 (input) and z2 (output)."""
    a, b, c, d = abcd[..., 0, 0], abcd[..., 0, 1], abcd[..., 1, 0], abcd[..., 1, 1]
    den = a * z2 + b + c * z1 * z2 + d * z1
    return (a * z2 + b - c * z1 * z2 - d * z1) / den, 2 * np.sqrt(z1 * z2) / den


def response(blocks: list[Block], f: np.ndarray, z1: float = 50.0, z2: float = 50.0):
    return sparams(cascade(blocks, f), z1, z2)

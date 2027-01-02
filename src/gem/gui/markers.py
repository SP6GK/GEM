"""Plot markers: values at a frequency, delta markers, peak search (no Qt; unit-tested)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

N_MARKERS = 4


@dataclass
class Marker:
    name: str
    enabled: bool = False
    freq: float | None = None          # Hz
    trace: tuple[int, int] = (1, 0)    # (i, j) zero-based: S_{i+1,j+1}


def tname(t: tuple[int, int]) -> str:
    return f"S{t[0] + 1}{t[1] + 1}"


def parse_trace(s: str) -> tuple[int, int]:
    s = s.strip().upper()
    if len(s) != 3 or s[0] != "S" or not s[1:].isdigit():
        raise ValueError(f"trace '{s}': expected e.g. S21")
    return int(s[1]) - 1, int(s[2]) - 1


def value_at(net, t: tuple[int, int], f: float) -> complex | None:
    """S_t at frequency f (Hz), linear interpolation of re/im; None outside the data or port range."""
    i, j = t
    if i >= net.nports or j >= net.nports or f < net.f[0] or f > net.f[-1]:
        return None
    s = net.s[:, i, j]
    return complex(np.interp(f, net.f, s.real), np.interp(f, net.f, s.imag))


def extremum(net, t: tuple[int, int], kind: str = "max", fmin: float | None = None,
             fmax: float | None = None) -> float | None:
    """Frequency of the |S_t| maximum or minimum (dB), with parabolic refinement."""
    i, j = t
    if i >= net.nports or j >= net.nports:
        return None
    f = net.f
    k = np.ones(len(f), bool)
    if fmin is not None:
        k &= f >= fmin
    if fmax is not None:
        k &= f <= fmax
    if k.sum() < 3:
        return None
    ff, y = f[k], net.s_db[k, i, j]
    n = int(np.argmax(y) if kind == "max" else np.argmin(y))
    if 0 < n < len(y) - 1:
        a, b, c = y[n - 1], y[n], y[n + 1]
        den = a - 2 * b + c
        if den:
            return float(ff[n] + 0.5 * (a - c) / den * (ff[1] - ff[0]))
    return float(ff[n])


def ffmt(f: float) -> str:
    return f"{f / 1e9:.4f} GHz" if abs(f) >= 1e9 else f"{f / 1e6:.3f} MHz"


def _db(v: complex) -> float:
    return 20 * np.log10(max(abs(v), 1e-15))


def describe(v: complex, t: tuple[int, int], z0: float) -> str:
    s = f"{_db(v):8.3f} dB {np.degrees(np.angle(v)):8.2f}°"
    if t[0] == t[1]:
        g = abs(v)
        z = z0 * (1 + v) / (1 - v) if abs(1 - v) > 1e-12 else complex("inf")
        vswr = (1 + g) / (1 - g) if g < 1 else float("inf")
        s += f"  Z={z.real:.2f}{z.imag:+.2f}j Ω  VSWR={vswr:.3f}"
    return s


def readout(markers: list[Marker], results: dict, delta: bool = False, ref: str | None = None) -> list[str]:
    """One text line per enabled marker and result set. With delta, markers other
    than the reference show differences to it (on their own trace)."""
    lines = []
    w = max([8, *(len(k) for k in results)])
    refm = next((m for m in markers if m.name == ref and m.enabled and m.freq is not None), None) if delta else None
    for m in markers:
        if not m.enabled or m.freq is None:
            continue
        for label, net in results.items():
            v = value_at(net, m.trace, m.freq)
            head = f"{m.name} {tname(m.trace)} {ffmt(m.freq):>14s} {label:{w}s}"
            if v is None:
                lines.append(f"{head} (outside the data)")
                continue
            z0 = float(np.real(net.z0[0, m.trace[0]]))
            if refm is not None and m is not refm:
                r = value_at(net, refm.trace, refm.freq)
                if r is None:
                    lines.append(f"Δ{m.name}-{refm.name}: reference outside the data")
                    continue
                dph = (np.degrees(np.angle(v)) - np.degrees(np.angle(r)) + 180) % 360 - 180
                lines.append(f"Δ{m.name}-{refm.name} {tname(m.trace)}-{tname(refm.trace)} "
                             f"Δf={ffmt(m.freq - refm.freq):>14s} {label:{w}s} "
                             f"Δ={_db(v) - _db(r):8.3f} dB {dph:8.2f}°")
            else:
                lines.append(f"{head} {describe(v, m.trace, z0)}" + ("  (ref)" if m is refm else ""))
    return lines

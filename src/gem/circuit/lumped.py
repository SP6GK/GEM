"""Circuit models of lumped R/L/C with SMD pads (spec §9.1, M7)."""
from __future__ import annotations

import numpy as np
import skrf as rf

from ..design import Substrate
from . import models as cm
from .models import Z_REF


def series_impedance(freq: rf.Frequency, R=None, L=None, C=None) -> np.ndarray:
    """Impedance of R, L, C in series (None = absent)."""
    jw = 2j * np.pi * freq.f
    z = np.zeros(len(freq), dtype=complex)
    if R:
        z += R
    if L:
        z += jw * L
    if C:
        z += 1 / (jw * C)
    return z


def body_inductance(f: float, bw: float, gap: float, s: Substrate) -> float:
    """Inductance of the body strip across the pad gap [H] (see footprint) at f."""
    freq = rf.Frequency(f, f, 1, unit="Hz")
    m = cm.mline_media(freq, bw, s)
    return float(np.imag(m.gamma * m.z0_characteristic)[0] / (2 * np.pi * f)) * gap


def _y_series(z: np.ndarray) -> np.ndarray:
    y = np.empty((len(z), 2, 2), dtype=complex)
    y[:, 0, 0] = y[:, 1, 1] = 1 / z
    y[:, 0, 1] = y[:, 1, 0] = -1 / z
    return y


def series_element(freq: rf.Frequency, z: np.ndarray, name: str) -> rf.Network:
    """Ideal series 2-port of impedance z (ABCD [[1, z], [0, 1]])."""
    a = np.zeros((len(freq), 2, 2), dtype=complex)
    a[:, 0, 0] = a[:, 1, 1] = 1
    a[:, 0, 1] = z
    return rf.Network(frequency=freq, s=rf.network.a2s(a, Z_REF), z0=Z_REF, name=name)


def footprint(freq: rf.Frequency, z: np.ndarray, pw: float, pl: float, gap: float, s: Substrate,
              name: str, gap_model: bool = True, bw: float | None = None, body_l: bool = True) -> rf.Network:
    """Pad line (pw, pl) - [component z || gap pi-network] - pad line.

    gap_model=False ("ideal" set): the pads' mutual/fringing capacitance and the body are left out.
    bw: body width; the body is a strip of this width across the gap: its line inductance is in series with z,
    its line capacitance replaces the pads' open-end fringe (compared with openEMS in spec §6.5). body_l=False: z
    already contains the inductance of the body (measured parts).
    """
    yb = None
    if gap_model and bw:
        m = cm.mline_media(freq, bw, s)
        if body_l:
            z = z + 1j * np.imag(m.gamma * m.z0_characteristic) * gap
        yb = 1j * np.imag(m.gamma / m.z0_characteristic) * gap / 2
    y = _y_series(z)
    if gap_model:
        from . import hammerstad as hm
        cs, c1, c2, _ = hm.gap_caps(freq, pw, pw, gap, s)
        jw = 2j * np.pi * freq.f
        y[:, 0, 0] += jw * cs + (jw * c1 if yb is None else yb)
        y[:, 1, 1] += jw * cs + (jw * c2 if yb is None else yb)
        y[:, 0, 1] += -jw * cs
        y[:, 1, 0] += -jw * cs
    core = rf.Network(frequency=freq, s=rf.network.y2s(y, Z_REF), z0=Z_REF, name=f"{name}_core")
    pad = cm.mline(freq, pw, pl, s, f"{name}_pad")
    net = pad ** core ** pad
    net.name = name
    return net


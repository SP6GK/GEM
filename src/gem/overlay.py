"""Measured (or any other) Touchstone data shown next to the circuit and EM results (spec §10.1).

The file keeps its own frequency points. Ports can be reordered or selected, and the data are converted to the
port impedances of the simulation, so that a 75 Ω design can be compared with a 50 Ω measurement.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

FILTER = "Touchstone (*.s1p *.s2p *.s3p *.s4p *.s[5-9]p *.s[0-9][0-9]p *.ts);;All files (*)"


class OverlayError(ValueError):
    """Unusable file or port list; the message is for the user and names the file."""


@dataclass
class Overlay:
    path: Path
    net: object                      # skrf.Network as in the file
    ports: str = ""                  # "" = as in the file; "2,1": GEM port 1 is port 2 of the file, GEM port 2 is port 1
    name: str = ""                   # legend text

    def port_list(self) -> list[int]:
        """Zero-based ports of the file, in the order of the GEM ports."""
        n = self.net.nports
        if not self.ports.strip():
            return list(range(n))
        try:
            out = [int(t) - 1 for t in re.split(r"[,;\s]+", self.ports.strip()) if t]
        except ValueError:
            raise OverlayError(f"{self.path.name}: port order '{self.ports}': expected e.g. 2,1") from None
        if not out or len(set(out)) != len(out) or min(out) < 0 or max(out) >= n:
            raise OverlayError(f"{self.path.name}: port order '{self.ports}': use each of the ports 1 to {n} at most once")
        return out

    def network(self, z0=None):
        """Network in GEM port order; z0 (per GEM port, real) = reference impedances to convert to.
        Ports that are left out stay terminated with the reference impedance of the file."""
        idx = self.port_list()
        net = self.net.copy()
        if idx != list(range(net.nports)):
            s, z = net.s[:, idx][:, :, idx], net.z0[:, idx]
            net = type(net)(frequency=net.frequency, s=s, z0=z)
        if z0 is not None:
            want = np.real(np.atleast_1d(z0)).astype(float)
            k = min(len(want), net.nports)
            new = np.array(net.z0, dtype=complex)
            new[:, :k] = want[:k]
            if not np.allclose(new, net.z0, rtol=1e-3):
                net.renormalize(new)
        net.name = self.name
        return net


def load(path: str | Path, ports: str = "", taken=()) -> Overlay:
    """Read a Touchstone file; `taken` = legend texts in use (the new one differs from them)."""
    import skrf as rf
    path = Path(path).expanduser()
    if not path.is_file():
        raise OverlayError(f"{path.name or path}: file not found")
    try:
        net = rf.Network(str(path))
    except Exception as e:                      # noqa: BLE001 - skrf raises many types on a damaged file
        raise OverlayError(f"{path.name}: not a readable Touchstone file ({type(e).__name__}: {e})") from None
    if not len(net.f) or not np.all(np.isfinite(net.s)):
        raise OverlayError(f"{path.name}: no usable data points")
    base = name = path.stem if path.stem not in ("circuit", "EM", "em") else path.name
    k = 2
    while name in taken:
        name, k = f"{base} ({k})", k + 1
    o = Overlay(path, net, ports, name)
    o.port_list()                               # report a wrong port list now
    return o


def reference(results: dict) -> np.ndarray | None:
    """Port impedances of the simulation results (circuit first: an EM run of some ports has the measured line values)."""
    for net in results.values():
        return np.real(net.z0[0])
    return None


def difference(net, ref, f_lo: float | None = None, f_hi: float | None = None) -> dict[tuple[int, int], float]:
    """Largest |ΔS| per S-parameter between an overlay and a result over the common frequencies ({} = no overlap)."""
    lo, hi = max(net.f[0], ref.f[0], f_lo or 0.0), min(net.f[-1], ref.f[-1], f_hi or np.inf)
    f = ref.f[(ref.f >= lo) & (ref.f <= hi)]
    if not len(f):
        return {}
    out = {}
    for i in range(min(net.nports, ref.nports)):
        for j in range(min(net.nports, ref.nports)):
            a = np.interp(f, net.f, net.s[:, i, j].real) + 1j * np.interp(f, net.f, net.s[:, i, j].imag)
            b = np.interp(f, ref.f, ref.s[:, i, j].real) + 1j * np.interp(f, ref.f, ref.s[:, i, j].imag)
            out[i, j] = float(np.abs(a - b).max())
    return out

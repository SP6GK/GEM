"""Measured two-terminal parts from Touchstone files (spec §6.5): impedance over frequency and a series R-L-C fit.

Manufacturers publish chip capacitors as 2-ports with the part in series between the ports or as shunt to ground,
sometimes as a 1-port to ground. All three give the impedance of the part between its terminals:

* series: B of the ABCD matrix (= -1/Y21), exact also with shunt capacitances at both ends (those are dropped);
* shunt:  1/C of the ABCD matrix (= Z21), exact also with series inductances in both arms;
* 1-port: Z = Z0 (1 + S11) / (1 - S11).

The circuit simulation uses the impedance as measured, EM the fit (openEMS lumped element).
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import skrf as rf


class MeasuredError(ValueError):
    pass


@dataclass(frozen=True)
class Fit:
    """Series R-L-C of a part over f1..f2; err = largest reflection error in 50 ohm (series connection)."""
    r: float
    l: float
    c: float
    f1: float
    f2: float
    err: float

    def z(self, f) -> np.ndarray:
        w = 2 * np.pi * np.asarray(f, float)
        return self.r + 1j * (w * self.l - 1 / (w * self.c))

    @property
    def srf(self) -> float:
        return 1 / (2 * np.pi * np.sqrt(self.l * self.c)) if self.l > 0 else np.inf

    def text(self) -> str:
        srf = f", series resonance {self.srf / 1e9:.3g} GHz" if np.isfinite(self.srf) else ""
        return f"C {self.c * 1e12:.4g} pF, ESR {self.r:.3g} ohm, ESL {self.l * 1e9:.3g} nH{srf}"


@dataclass(frozen=True)
class MeasuredPart:
    path: Path
    kind: str                       # series | shunt | 1-port
    f: np.ndarray
    z: np.ndarray

    def covers(self, f1: float, f2: float) -> bool:
        return self.f[0] <= f1 * (1 + 1e-9) and self.f[-1] >= f2 * (1 - 1e-9)

    def fit(self, f1: float, f2: float) -> Fit:
        """Least-squares series R-L-C over the part of f1..f2 that the file covers, evenly spaced in frequency and
        weighted by the effect on a 50 ohm line."""
        a, b = max(f1, self.f[0]), min(f2, self.f[-1])
        if a > b:
            raise MeasuredError(f"{self.path.name} covers {_rng(self.f[0], self.f[-1])}, needed {_rng(f1, f2)}")
        f = np.linspace(a, b, 201) if b > a else np.array([a, a * 1.001])
        z = self.at(np.clip(f, self.f[0], self.f[-1]))
        w, g = 2 * np.pi * f, 1 / np.abs(z + 100)
        r = max(float(np.sum(g**2 * z.real) / np.sum(g**2)), 0.0)
        m = np.column_stack([w * 1e-9, -1 / (w * 1e-12)]) * g[:, None]
        (l_nh, inv), *_ = np.linalg.lstsq(m, z.imag * g, rcond=None)
        if l_nh < 0:                                    # no inductance visible in this range
            l_nh, inv = 0.0, float(np.sum(m[:, 1] * z.imag * g) / np.sum(m[:, 1] ** 2))
        if inv <= 0:
            raise MeasuredError(f"{self.path.name} is not a capacitor between {_rng(a, b)}")
        out = Fit(r, float(l_nh) * 1e-9, 1e-12 / float(inv), a, b, 0.0)
        gam = lambda v: v / (v + 100)                                                      # noqa: E731
        return Fit(out.r, out.l, out.c, a, b, float(np.max(np.abs(gam(out.z(f)) - gam(z)))))

    def at(self, f) -> np.ndarray:
        """Impedance at f; only inside the range of the file. The capacitive part is taken out for the interpolation."""
        f = np.asarray(f, float)
        w0, w = 2 * np.pi * self.f, 2 * np.pi * f
        y = self.z * 1j * w0                            # finite and smooth for R + jwL + 1/jwC
        return (np.interp(f, self.f, y.real) + 1j * np.interp(f, self.f, y.imag)) / (1j * w)

    def impedance(self, f) -> tuple[np.ndarray, str | None]:
        """Impedance at any f (outside the file: series R-L-C fit) and a remark about it."""
        f = np.asarray(f, float)
        inside = (f >= self.f[0] * (1 - 1e-9)) & (f <= self.f[-1] * (1 + 1e-9))
        if inside.all():
            return self.at(f), None
        ft = self.fit(float(f.min()), float(f.max()))
        z = ft.z(f)
        z[inside] = self.at(f[inside])
        return z, (f"{self.path.name} covers {_rng(self.f[0], self.f[-1])}: outside a series R-L-C fit is used "
                   f"({ft.text()})")


def _rng(a, b) -> str:
    return f"{a / 1e6:g}-{b / 1e6:g} MHz"


def load(path: str | Path) -> MeasuredPart:
    p = Path(path)
    if not p.is_file():
        raise MeasuredError(f"Touchstone file not found: {p}")
    return _load(p.resolve(), p.stat().st_mtime_ns)


@lru_cache(maxsize=32)
def _load(p: Path, _stamp: int) -> MeasuredPart:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            n = rf.Network(str(p))
    except Exception as e:                              # noqa: BLE001 - scikit-rf raises many types on bad files
        raise MeasuredError(f"{p.name} is not a readable Touchstone file ({e})") from None
    keep = n.f > 0                                      # a capacitor has no finite impedance at DC
    if n.nports not in (1, 2) or keep.sum() < 2:
        raise MeasuredError(f"{p.name}: need a 1-port or 2-port file with at least two frequencies above 0 Hz")
    s, z0, f = n.s[keep], n.z0[keep], n.f[keep]
    with np.errstate(all="ignore"):
        if n.nports == 1:
            kind, z = "1-port", z0[:, 0] * (1 + s[:, 0, 0]) / (1 - s[:, 0, 0])
        else:
            a = rf.network.s2a(s, z0)
            # a pure series part has S11 + S21 = 1, a pure shunt part S21 - S11 = 1
            ser, shu = np.max(abs(s[:, 0, 0] + s[:, 1, 0] - 1)), np.max(abs(s[:, 1, 0] - s[:, 0, 0] - 1))
            kind, z = ("series", a[:, 0, 1]) if ser <= shu else ("shunt", 1 / a[:, 1, 0])
    if not np.all(np.isfinite(z)):
        raise MeasuredError(f"{p.name}: no finite impedance (open or short at some frequencies)")
    return MeasuredPart(p, kind, f, z)

"""LC matching on the Smith chart (spec §20.2): a ladder of series / shunt L and C that moves a start impedance towards
a target, part values from a point on the chart, S11 and S21 over frequency. No Qt.

The ladder is listed from the start impedance (the load) to the input. `target` is the impedance wanted at the input;
the source that belongs to it is its conjugate, so S11 = 0 and S21 = 0 dB mean maximum power transfer.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from .rfcalc import CalcError, Part, eng, fmt_z, nearest

HOW = {"series": "series", "shunt": "parallel"}
XR = (1e-3, 1e3)                              # reactance range of a part, relative to the chart impedance


@dataclass
class Ladder:
    z_start: complex = 50 + 0j
    target: complex = 50 + 0j
    f0: float = 1e9
    z0: float = 50.0                          # normalisation of the chart
    parts: list[Part] = field(default_factory=list)
    ql: float = math.inf                      # quality factors at every frequency
    qc: float = math.inf
    load: object = None                       # measured 1-port (skrf.Network) in place of z_start

    # ---- impedances
    def start(self, f=None):
        """Start impedance at f (default f0); a constant unless a file is loaded."""
        f = self.f0 if f is None else f
        if self.load is None:
            return self.z_start if np.isscalar(f) else np.full(np.shape(f), self.z_start, dtype=complex)
        s, ff = self.load.s[:, 0, 0], self.load.f
        g = np.interp(f, ff, s.real) + 1j * np.interp(f, ff, s.imag)
        z = np.real(self.load.z0[0, 0]) * (1 + g) / (1 - g)
        return complex(z) if np.isscalar(f) else z

    def z_part(self, p: Part, f):
        w = 2 * np.pi * f
        if p.kind == "L":
            return w * p.value * (1j + 1 / self.ql)
        return (1 / self.qc - 1j) / (w * p.value)

    def step(self, z, p: Part, f):
        zp = self.z_part(p, f)
        return z + zp if p.how == "series" else z * zp / (z + zp)

    def nodes(self, f: float | None = None) -> list[complex]:
        """Impedance at the start and after every part."""
        f = self.f0 if f is None else f
        out = [self.start(f)]
        for p in self.parts:
            out.append(self.step(out[-1], p, f))
        return out

    def z_in(self, f):
        z = self.start(f)
        for p in self.parts:
            z = self.step(z, p, f)
        return z

    def gamma(self, z):
        """Point on the chart."""
        return (z - self.z0) / (z + self.z0)

    def mismatch(self, z):
        """Reflection (power waves) at the input against the source that wants `target`."""
        return (z - self.target) / (z + np.conj(self.target))

    # ---- response
    def response(self, f: np.ndarray):
        """(S11, S21) over frequency between the load and the source conj(target); transducer gain |S21|².
        S11 and |S21| only: the phase of S21 refers to the input current."""
        z = self.start(f)
        ratio = np.ones_like(z)                          # load current / input current
        rl = z.real
        for p in self.parts:
            if p.how == "shunt":
                zp = self.z_part(p, f)
                ratio = ratio * zp / (z + zp)
            z = self.step(z, p, f)
        s11 = self.mismatch(z)
        s21 = 2 * np.sqrt(np.maximum(rl, 0) * self.target.real) * ratio / (z + np.conj(self.target))
        return s11, s21

    # ---- part value from the chart
    def sweep(self, k: int, n: int = 1201) -> tuple[np.ndarray, np.ndarray]:
        """(part values, impedances after part k) over the usable range of values of part k."""
        p, w = self.parts[k], 2 * np.pi * self.f0
        z = self.start(self.f0)
        for q in self.parts[:k]:
            z = self.step(z, q, self.f0)
        ref = abs(z) if 1e-3 * self.z0 < abs(z) < 1e3 * self.z0 else self.z0
        x = np.geomspace(XR[0] * ref, XR[1] * ref, n)
        v = x / w if p.kind == "L" else 1 / (w * x)
        zp = x * ((1j + 1 / self.ql) if p.kind == "L" else (1 / self.qc - 1j))
        return v, (z + zp if p.how == "series" else z * zp / (z + zp))

    def value_at(self, k: int, g: complex, snap: float = 0.0) -> float:
        """Value of part k that brings the impedance after it closest to the chart point g. Within `snap` of g, values
        that reach the target or its constant-R / constant-G circle are preferred (the next part can then finish)."""
        v, z = self.sweep(k)
        gz = self.gamma(z)
        d = np.abs(gz - g)
        i = int(np.argmin(d))
        if snap:
            best = None
            for c in self._specials(k, v, z):
                gc = self.gamma(self.step(self._before(k), replace(self.parts[k], value=c[0]), self.f0))
                if abs(gc - gz[i]) < snap * c[1] and (best is None or c[1] > best[1]):
                    best = c
            if best:
                return float(best[0])
        a, b = max(i - 1, 0), min(i + 1, len(v) - 1)            # refine between the neighbours
        t = np.geomspace(v[a], v[b], 201)
        zb = self._before(k)
        gt = np.array([self.gamma(self.step(zb, replace(self.parts[k], value=x), self.f0)) for x in t])
        return float(t[int(np.argmin(np.abs(gt - g)))])

    def _before(self, k: int) -> complex:
        z = self.start(self.f0)
        for q in self.parts[:k]:
            z = self.step(z, q, self.f0)
        return z

    def _specials(self, k, v, z):
        """(value, weight) where the path of part k crosses the R or G circle of the target, or passes the target."""
        zb, out = self._before(k), []
        for what in (lambda q: np.real(q) - self.target.real, lambda q: np.real(1 / q) - (1 / self.target).real,
                     lambda q: np.imag(q) - self.target.imag if self.parts[k].how == "series"
                     else np.imag(1 / q) - (1 / self.target).imag):
            e = what(z)
            for i in np.flatnonzero(np.sign(e[:-1]) * np.sign(e[1:]) < 0):
                lo, hi = math.log(v[i]), math.log(v[i + 1])
                f = lambda t: float(what(self.step(zb, replace(self.parts[k], value=math.exp(t)), self.f0)))  # noqa: E731,B023
                flo = f(lo)
                for _ in range(50):
                    mid = (lo + hi) / 2
                    if f(mid) * flo > 0:
                        lo = mid
                    else:
                        hi = mid
                val = math.exp((lo + hi) / 2)
                zz = self.step(zb, replace(self.parts[k], value=val), self.f0)
                out.append((val, 1.6 if abs(self.mismatch(zz)) < 0.02 else 1.0))
        return out

    def path(self, k: int, n: int = 61) -> np.ndarray:
        """Chart points from before part k to after it, as the part grows from nothing to its value."""
        p, zb = self.parts[k], self._before(k)
        zp = self.z_part(p, self.f0)
        big = abs(zp / zb) if p.how == "series" else abs(zb / zp)       # change relative to the value before the part
        t = np.tan(np.linspace(0, math.atan(big), n)) / big             # even steps along the arc, also for large parts
        z = zb + t * zp if p.how == "series" else 1 / (1 / zb + t / zp)
        return self.gamma(z)

    def set_value(self, k: int, value: float, series: str | None = None) -> None:
        if not 0 < value < math.inf:
            raise CalcError("the value must be positive")
        self.parts[k] = replace(self.parts[k], value=nearest(value, series))

    def add(self, how: str, kind: str) -> int:
        """Append a part that does almost nothing yet; returns its index."""
        x, w = 1e-3 * self.z0 if how == "series" else 1e3 * self.z0, 2 * math.pi * self.f0
        self.parts.append(Part(how, kind, x / w if kind == "L" else 1 / (w * x)))
        return len(self.parts) - 1

    # ---- texts
    def names(self) -> list[str]:
        n, out = {"L": 0, "C": 0}, []
        for p in self.parts:
            n[p.kind] += 1
            out.append(f"{p.kind}{n[p.kind]}")
        return out

    def report(self) -> str:
        z = self.nodes()
        src = f" ({Path(self.load.name or 'file').name})" if self.load is not None else ""
        lines = [f"start  {fmt_z(z[0])}{src} at {self.f0 / 1e9:.6g} GHz"]
        for nm, p, zz in zip(self.names(), self.parts, z[1:]):
            lines.append(f"{nm:3s} {HOW[p.how]:8s} {eng(p.value, 'H' if p.kind == 'L' else 'F'):>10s}  ->  {fmt_z(zz)}")
        g = abs(self.mismatch(z[-1]))
        s21 = abs(self.response(np.array([self.f0]))[1][0])
        db = lambda x: 20 * math.log10(max(x, 1e-15))                                                 # noqa: E731
        lines.append(f"target {fmt_z(self.target)}:  S11 {max(db(g), -99):.1f} dB, S21 {db(s21):.2f} dB, "
                     f"VSWR {(1 + g) / (1 - g):.3g}" if g < 1 else "no match: |S11| = 1")
        return "\n".join(lines)


def load_file(path: str | Path):
    """1-port (or port 1 of an N-port, the others matched) for the start impedance."""
    from ..overlay import load
    o = load(path, "1")
    n = o.network()
    n.name = Path(path).name
    return n


def bandwidth(f: np.ndarray, s11: np.ndarray, f0: float, level_db: float = -10.0) -> tuple[float, float] | None:
    """Edges of the band around f0 with |S11| below level_db (None when f0 itself is above it)."""
    y = 20 * np.log10(np.maximum(np.abs(s11), 1e-15))
    i = int(np.argmin(np.abs(f - f0)))
    if y[i] > level_db:
        return None
    a = b = i
    while a > 0 and y[a - 1] <= level_db:
        a -= 1
    while b < len(f) - 1 and y[b + 1] <= level_db:
        b += 1
    cross = lambda p, q: f[p] + (level_db - y[p]) / (y[q] - y[p]) * (f[q] - f[p])                     # noqa: E731
    return float(cross(a - 1, a) if a > 0 else f[a]), float(cross(b, b + 1) if b < len(f) - 1 else f[b])


def export(ld: Ladder, folder: Path, name: str, f_lo: float, f_hi: float) -> Path:
    """GEM schematic of the ladder with PORT 1 at the input. PORTs are real, so both impedances must be."""
    from ..kicad_sch import Sch
    z = ld.start()
    for what, zz in (("target", ld.target), ("start", z)):
        if ld.load is not None or abs(zz.imag) > 1e-6 * abs(zz):
            raise CalcError(f"export: a PORT has a real impedance, the {what} impedance is "
                            + ("a file" if ld.load is not None else fmt_z(zz)))
    if not ld.parts:
        raise CalcError("export: the network has no parts")
    s = Sch(name, "LC match", avoid=True)
    step = (f_hi - f_lo) / 400
    s.header(["LC match from the GEM Smith chart tool"], ("MSUB", "Er=4.4, H=1.6mm, T=35um, TanD=0.02"),
             f"Start={f_lo / 1e6:.6g}MHz, Stop={f_hi / 1e6:.6g}MHz, Step={step / 1e6:.6g}MHz")
    y, pt = 101.6, (50.8, 101.6)
    s.place("PORT", "P1", f"Num=1, Z={ld.target.real:.6g}Ohm", pin="1", to=pt)
    for nm, p in reversed(list(zip(ld.names(), ld.parts))):           # from the input to the load
        val, fields = f"{p.value / (1e-9 if p.kind == 'L' else 1e-12):.5g}{'n' if p.kind == 'L' else 'p'}", {"Pkg": "none"}
        nxt = (round(pt[0] + 15.24, 2), y)
        if p.how == "series":
            pins = s.place(p.kind, nm, val, pin="1", to=(round(pt[0] + 5.08, 2), y), fields=fields)
            s.wire(pt, pins["1"])
            pt = (round(pins["2"][0] + 7.62, 2), y)
            s.wire(pins["2"], pt)
        else:
            s.wire(pt, nxt)
            pins = s.place(p.kind, nm, val, pin="1", to=(nxt[0], y + 5.08), rot=270, fields=fields)
            s.wire(nxt, pins["1"])
            end = (pins["2"][0], round(pins["2"][1] + 2.54, 2))
            s.wire(pins["2"], end)
            s.label("GND", end)
            pt = (round(nxt[0] + 7.62, 2), y)
            s.wire(nxt, pt)
    s.place("PORT", "P2", f"Num=2, Z={z.real:.6g}Ohm", pin="1", to=pt)
    return s.write(folder)

"""Transistor matching networks from datasheet load-pull data (spec §18, M22, D38).

Input and output networks between the device leads and Z0, synthesised over a band:

* "lines" - N sections of microstrip line in cascade, rectangular blocks without shunt elements (D42);
* "caps"  - N sections of microstrip line + shunt chip capacitor (to a via);
* "stubs" - N sections of microstrip line + shunt open stub (lines and stubs only).

Order from the device: lead pad line - [bias feed tee] - section 1..N - (step) - Z0 line [DC block].
Synthesis: (1) global random search plus local refinement on a fast ABCD model (lines with
Hammerstad-Jensen impedances, capacitors with their ESL, branch arm and via); (2) the best start is
rebuilt from GEM elements (MTEE, MSTEP, C footprint, MVIA) and its lengths and capacitors are tuned on
the GEM circuit model, capacitors snapped to E24 and the lengths tuned again. The error is the
mismatch |Gamma| between the impedance presented to the device and the target, worst case over the band.
"""
from __future__ import annotations

import math
import shutil
import warnings
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

import numpy as np

from ..design import Substrate
from . import biasfeed
from . import loadpull as LP
from . import mstrip
from .chain import Board, Part, number, schematic, to_design

C0 = 299_792_458.0
SIDES = ("input", "output")
STYLES = {"lines": "microstrip lines only", "caps": "microstrip lines + shunt capacitors",
          "stubs": "microstrip lines + open stubs"}
C_ESL = 0.3e-9                  # H, chip capacitor series inductance (0603, typical)
DC_ESR = 0.1                    # ohm, assumed loss resistance of the DC block (spec §18.3)
STEP_MAX = 5.0                   # largest width ratio of a step the synthesis aims for
STEP_EM = 17.5                   # largest one checked against EM (V13, spec §11); limit of the line-only networks
STEP_GAP = 0.35                 # line between a shunt tee and a width step, in line widths (step touching: +0.2 nH)
CAP_W = {"0402": 0.62e-3, "0603": 0.95e-3, "0805": 1.45e-3}      # pad width (gem.elements.lumped)


class MatchError(ValueError):
    pass


@dataclass
class MatchSpec:
    table: LP.Table
    f1: float
    f2: float                       # = f1: single frequency
    sections: int = 2
    sections_out: int | None = None  # output network (None: as `sections`)
    style: str = "lines"
    mix: float = 0.0                # 0 maximum power load ... 1 maximum efficiency load
    z0: float = 50.0
    vias: int = 0                   # source vias (0: source ideally grounded, e.g. soldered to a carrier)
    via_d: float = 0.3e-3
    via_pitch: float | None = None
    via_rows: int | None = None     # via rows from the gate to the drain side (None: near-square field)
    ls: float | None = None         # known source inductance [H]: replaces the via estimate
    lead_w: float | None = None     # width of the lead pad line (None: width of the first section)
    lead_l: float = 2e-3
    bias: bool = True               # quarter-wave DC feed next to the lead (biasfeed)
    bias_w: float | None = None     # its line width (None: 80 ohm)
    bias_end: str = "cap"           # RF short at its end: cap | radial
    bias_runs: int = 0              # meander runs: 0 (straight), 2, 4
    vdd: float | None = None        # drain supply voltage, for the DC current of the output feed (None: no check)
    dc_block: float | None = 100e-12        # series capacitor at the Z0 port (None: no capacitor, unless dc_file)
    dc_pkg: str | None = None       # its package (None: as pkg)
    dc_esr: float = DC_ESR
    dc_esl: float = 0.0             # inductance of the part beyond that of its body on the board
    dc_file: str | None = None      # Touchstone file of the real part: replaces dc_block, dc_esr and dc_esl
    pkg: str = "0603"               # shunt capacitors and DC feed
    wmax: float = 12e-3
    wmin: float | None = None       # narrowest section line (None: the Z0 line width - drain current, step model)
    points: int = 9

    def freqs(self) -> np.ndarray:
        return np.array([self.f1]) if self.f2 <= self.f1 * (1 + 1e-9) else np.linspace(self.f1, self.f2, self.points)

    @property
    def fc(self) -> float:
        return 0.5 * (self.f1 + self.f2)

    def dc_part(self):
        """The measured DC block (gem.circuit.measured), None without a file."""
        from ..circuit import measured
        if not self.dc_file:
            return None
        try:
            return measured.load(self.dc_file)
        except measured.MeasuredError as e:
            raise MatchError(f"DC block: {e}") from None

    def dc_params(self, w: float) -> dict | None:
        """Parameters of the DC-block element C on a line of width w; None: no capacitor."""
        part = self.dc_part()
        if part is None and not self.dc_block:
            return None
        p = {"C": self.dc_block, "Pkg": self.dc_pkg or self.pkg, "W": w}
        if part is None:
            p |= {"ESR": self.dc_esr, "Ls": self.dc_esl}
        else:
            p |= {"C": part.fit(self.f1, self.f2).c, "File": str(part.path)}
        return p | {"_value": f"{p['C'] * 1e12:.4g}p"}

    def count(self, side: str) -> int:
        return self.sections_out if side == "output" and self.sections_out is not None else self.sections

    @property
    def step_max(self) -> float:
        """Largest width step aimed for: line-only networks need the wide steps, that is how they transform."""
        return STEP_EM if self.style == "lines" else STEP_MAX

    @property
    def length_weight(self) -> float:
        """Mismatch |Gamma| that one wavelength of board is worth when candidates are compared: many line-only
        networks of very different length match equally well."""
        return 0.1 if self.style == "lines" else 0.02


@dataclass
class Network:
    side: str
    spec: MatchSpec
    sub: Substrate
    w: list[float]
    l: list[float]
    x: list[float]                  # shunt capacitance [F] or stub length [m] per section (lines: empty)
    ws: float                       # stub width (stubs) or capacitor pad width (caps)
    target: np.ndarray              # (F,) wanted impedance at the lead, source vias included
    f: np.ndarray = None
    z: np.ndarray = None            # presented impedance (GEM model)
    loss_db: np.ndarray = None      # dissipation of the network
    notes: list[tuple[str, str]] = field(default_factory=list)
    feed: biasfeed.Feed | None = None       # DC feed of the parts() built last

    @property
    def gamma(self) -> np.ndarray:
        return LP.mismatch(self.z, self.target)

    @property
    def worst(self) -> float:
        return float(np.max(self.gamma))

    # ---- GEM elements
    def parts(self) -> list[Part]:
        s, sub, fc = self.spec, self.sub, self.spec.fc
        w50 = mstrip.width(s.z0, sub, fc)
        lead_w = s.lead_w or self.w[0]
        via_d = 0.3e-3 if sub.h < 1e-3 else 0.6e-3
        out: list[Part] = [Part("MLIN", {"W": lead_w, "L": s.lead_l})]
        cur = lead_w

        def go(w):
            nonlocal cur
            if abs(w - cur) > 1e-7:
                out.append(Part("MSTEP", {"W1": cur, "W2": w}))
                cur = w

        def cap(c, w):
            return [Part("C", {"C": c, "_value": f"{c * 1e12:.4g}p", "Pkg": s.pkg, "W": w}),
                    Part("MVIA", {"D": via_d, "Pad": max(w, 2 * via_d)}, pin_out=None)]
        if s.bias:
            fd = self.feed = biasfeed.build(sub, fc, s.bias_w, s.bias_end, s.bias_runs, 47e-12, s.pkg, CAP_W[s.pkg], via_d,
                                             s.lead_l)
            out.append(Part("MTEE", {"W1": cur, "W2": cur, "W3": fd.w, "Flip": 1}, hang={"3": fd.parts}))
        for k, (w, ln) in enumerate(zip(self.w, self.l)):
            go(w)
            out.append(Part("MLIN", {"W": w, "L": ln}))
            if s.style == "lines":
                continue
            x = self.x[k]
            sh = cap(x, self.ws) if s.style == "caps" else [Part("MLIN", {"W": self.ws, "L": x}),
                                                             Part("MOPEN", {"W": self.ws}, pin_out=None)]
            out.append(Part("MTEE", {"W1": w, "W2": w, "W3": self.ws}, hang={"3": sh}))
            nxt = self.w[k + 1] if k + 1 < len(self.w) else w50
            if abs(nxt - w) > 1e-7:              # keep the width step away from the junction (spec §18.3)
                out.append(Part("MLIN", {"W": w, "L": max(round(STEP_GAP * w * 1e6), 1) * 1e-6}))
        go(w50)
        out.append(Part("MLIN", {"W": w50, "L": 3e-3}))
        dc = s.dc_params(w50)
        if dc:
            out += [Part("C", dc), Part("MLIN", {"W": w50, "L": 3e-3})]
        return out

    def board(self, name: str, f_stop: float | None = None, dated: bool = True) -> Board:
        from .filter import substrate_value
        s = self.spec
        band = f"{s.f1 / 1e6:g} MHz" if s.f2 <= s.f1 else f"{s.f1 / 1e6:g}-{s.f2 / 1e6:g} MHz"
        k = len(self.f) // 2 if self.f is not None else 0
        t = self.target[k]
        lead = "gate" if self.side == "input" else "drain"
        lines = [f"{self.side.capitalize()} matching network, {band}, {len(self.w)} section(s), {STYLES[s.style]}",
                 f"P1 = {lead} lead (target {t.real:.2f}{t.imag:+.2f}j Ohm at {self.f[k] / 1e6:g} MHz, looking into "
                 f"the board), P2 = {s.z0:g} Ohm",
                 f"Source inductance {s.ls * 1e12:.3g} pH" if s.ls is not None else
                 f"Source vias: {s.vias} x {s.via_d * 1e3:g} mm" if s.vias else "Source grounded without vias",
                 "Generated by the GEM matching tool" + (f" ({date.today().isoformat()})" if dated else "")
                 + "; check the final layout in EM."]
        stop = f_stop or 2 * s.f2
        step = max(round(stop / 200 / 5e6) * 5e6, 5e6)
        return Board(name=name, title=lines[0], sub_type=self.sub.kind, sub_value=substrate_value(self.sub),
                     sweep_value=f"Start={step / 1e6:g}MHz, Stop={stop / 1e6:g}MHz, Step={step / 1e6:g}MHz",
                     z1=s.z0, z2=s.z0, lines=lines)

    def lead_text(self) -> str:
        """Label of the device port: a lead with the impedance the board presents there, not a 50 ohm port."""
        k = len(self.f) // 2
        z, (lead, sym) = self.z[k], (("gate", "Zs") if self.side == "input" else ("drain", "Zl"))
        return f"{lead}: {sym} = {z.real:.1f} {'-' if z.imag < 0 else '+'} j{abs(z.imag):.1f} Ω\n({self.f[k] / 1e6:g} MHz)"

    def simulate(self, f: np.ndarray, model: str = "hammerstad"):
        """skrf network (P1 lead, P2 = Z0) of the GEM circuit model."""
        from ..circuit.engine import simulate
        f = np.atleast_1d(np.asarray(f, float))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d, dg = to_design(self.parts(), self.board("match") if self.f is not None else _bare(self))
            # a single point needs a second one for the sweep object
            g = f if len(f) > 1 else np.array([f[0], f[0] * 1.0001])
            d.sweep.start, d.sweep.stop, d.sweep.points = float(g[0]), float(g[-1]), len(g)
            net, dg2 = simulate(d, model=model)
        if net is None:
            raise MatchError("; ".join(str(x) for x in dg + dg2 if x.level == "error"))
        return net[:1] if len(f) == 1 else net

    def evaluate(self, f=None, target=None):
        """Fill z (presented impedance) and loss_db at f (uniform grid)."""
        if f is not None:
            self.f, self.target = np.asarray(f, float), target
        s = self.simulate(self.f).s
        g = s[:, 0, 0]                                    # P2 is terminated in its reference, Z0
        self.z = self.spec.z0 * (1 + g) / (1 - g)
        self.loss_db = -10 * np.log10(np.abs(s[:, 1, 0]) ** 2 / (1 - np.abs(g) ** 2))
        return self

    def port_s11(self) -> np.ndarray:
        """|S| at the Z0 port with the device end terminated in the conjugate of the target (lossy model)."""
        s = self.simulate(self.f).s
        zt = np.conj(self.target)
        g = (zt - self.spec.z0) / (zt + self.spec.z0)
        return np.abs(s[:, 1, 1] + s[:, 1, 0] * s[:, 0, 1] * g / (1 - s[:, 0, 0] * g))

    @property
    def feed_name(self) -> str:
        return "gate bias" if self.side == "input" else "drain supply"

    def feed_marks(self) -> list[tuple[str, str | None, str]]:
        """Layout labels (reference, pin or None = middle of the part, text) of the DC feed; after to_design(parts())."""
        if self.feed is None:
            return []
        p, pin = self.feed.supply
        return [(self.feed.line.ref, None, f"{self.feed.line.ref}: DC feed"), (p.ref, pin, f"{self.feed_name}\nconnects here")]

    def write(self, folder: Path, name: str, lib_uri=None, dated=True) -> Path:
        parts, board = self.parts(), self.board(name, dated=dated)
        folder = Path(folder)
        for p in parts:                                   # the schematic gets its own copy of the measured part
            if p.etype == "C" and p.params.get("File"):
                src = Path(p.params["File"])
                folder.mkdir(parents=True, exist_ok=True)
                if src.resolve() != (folder / src.name).resolve():
                    shutil.copyfile(src, folder / src.name)
                p.params["File"] = src.name
        if self.feed is not None:
            number(parts)
            p, pin = self.feed.supply
            board.lines.insert(2, f"DC feed ({self.feed_name}): from {self.feed.parts[0].ref}, quarter wave; the supply connects at "
                                  f"{p.ref} pin {pin}")
        return schematic(parts, board).write(folder, lib_uri)


def _bare(n: Network) -> Board:
    from .filter import substrate_value
    return Board("match", "match", n.sub.kind, substrate_value(n.sub), "Start=1MHz, Stop=2MHz, Step=1MHz")


# ---- fast model -----------------------------------------------------------------------------------------

class _Fast:
    """Vectorised ABCD model: presented impedance for many candidates at once."""

    def __init__(self, side, spec: MatchSpec, sub: Substrate, f: np.ndarray):
        self.spec, self.sub, self.f = spec, sub, f
        fc = spec.fc
        self.w50 = mstrip.width(spec.z0, sub, fc)
        self.wmin = spec.wmin or self.w50
        self.wmax = min(spec.wmax, mstrip.U_MAX * sub.h * 0.99)
        if self.wmin >= self.wmax:
            raise MatchError(f"wmin {self.wmin * 1e3:.3g} mm must be below wmax {self.wmax * 1e3:.3g} mm")
        lw = np.linspace(math.log(min(self.wmin, self.w50) * 0.8), math.log(self.wmax), 60)
        ze = np.array([mstrip.line(math.exp(v), sub, fc) for v in lw])
        self._lw, self._z, self._e = lw, ze[:, 0], ze[:, 1]
        self.lam = C0 / fc / math.sqrt(float(np.interp(math.log(self.w50), lw, self._e)))
        self.om = 2 * np.pi * f
        part, self.z_dc = spec.dc_part(), None                 # DC block
        if part is not None:
            self.z_dc = part.at(f)
        elif spec.dc_block:
            self.z_dc = spec.dc_esr + 1j * self.om * (C_ESL + spec.dc_esl) + 1 / (1j * self.om * spec.dc_block)
        via_d = 0.3e-3 if sub.h < 1e-3 else 0.6e-3
        self.lvia = mstrip.via_inductance(sub, via_d, CAP_W[spec.pkg])
        self.z_feed = mstrip.line(spec.bias_w or biasfeed.default_width(sub, fc), sub, fc)[0]
        self.ws = CAP_W[spec.pkg] if spec.style == "caps" else min(max(self.w50, 1e-3), 3e-3)

    def zb(self, w):
        lw = np.log(w)
        z, e = np.interp(lw, self._lw, self._z), np.interp(lw, self._lw, self._e)
        return z[..., None], (np.sqrt(e) / C0)[..., None] * self.om

    def lines(self, zl, w, ln):
        z, b = self.zb(w)
        t = np.tan(b * ln[..., None])
        return z * (zl + 1j * z * t) / (z + 1j * zl * t)

    def presented(self, w, ln, x):
        """w, ln, x: (M, N) arrays -> (M, F) impedance at the lead."""
        s = self.spec
        m, n = w.shape
        one = np.ones(m)
        z = np.full((m, len(self.f)), s.z0, dtype=complex)
        if self.z_dc is not None:
            z = z + self.z_dc
        z = self.lines(z, one * self.w50, one * 3e-3)
        for k in reversed(range(n)):
            if s.style == "lines":
                z = self.lines(z, w[:, k], ln[:, k])
                continue
            if s.style == "caps":
                zs = 1 / (1j * self.om * x[:, k, None]) + 1j * self.om * (C_ESL + self.lvia)
                zs = self.lines(zs, one * self.ws, one * 1.0e-3)
            else:
                zc, b = self.zb(one * self.ws)
                zs = zc / (1j * np.tan(b * (x[:, k] + 0.4 * self.sub.h)[:, None]))
            z = self.lines(z, w[:, k], STEP_GAP * w[:, k])
            z = 1 / (1 / z + 1 / zs)
            z = self.lines(z, w[:, k], ln[:, k])
        if s.bias:                                       # quarter wave, shorted by its capacitor at fc
            zc = self.z_feed
            z = 1 / (1 / z + 1 / (1j * zc * np.tan(np.pi / 2 * self.f / s.fc) + 1e-6))
        return self.lines(z, one * s.lead_w if s.lead_w else w[:, 0], one * s.lead_l)


def _search(fm: _Fast, target: np.ndarray, n: int, keep: int, seed: int = 1):
    """Best (w, l, x) candidates of a random global search refined by least squares."""
    from scipy.optimize import least_squares
    s = fm.spec
    rng = np.random.default_rng(seed)
    lines = s.style == "lines"
    lmin = 1.5e-3 if lines else max(1.5e-3, fm.ws * 1.2)
    xlo, xhi = (0.3e-12, 60e-12) if s.style == "caps" else (1e-3, 0.23 * fm.lam)
    nx = 0 if lines else n                     # line-only sections may have to turn the impedance by more than 90 deg
    lo = np.r_[np.full(n, math.log(fm.wmin)), np.full(n, math.log(lmin)), np.full(nx, math.log(xlo))]
    hi = np.r_[np.full(n, math.log(fm.wmax)), np.full(n, math.log(max((0.45 if lines else 0.24) * fm.lam, 2 * lmin))),
               np.full(nx, math.log(xhi))]
    split = lambda p: (np.exp(p[..., :n]), np.exp(p[..., n:2 * n]), np.exp(p[..., 2 * n:]))    # noqa: E731

    def gam(p):
        z = fm.presented(*split(p))
        return (z - target) / (z + np.conj(target))
    pool = []
    for _ in range(6):
        p = lo + (hi - lo) * rng.random((8000, len(lo)))
        g = np.max(np.abs(gam(p)), axis=1)
        i = np.argsort(g)[:8]
        pool += [p[j] for j in i]
    found = []

    def steps(q):
        """Excess of the width steps (section to section, last to the Z0 line) over the step model's range."""
        lw = np.r_[q[:n], math.log(fm.w50)]
        return np.maximum(np.abs(np.diff(lw)) - math.log(s.step_max * 0.98), 0.0)

    def res(q):
        g = gam(q[None])[0]
        a = np.abs(g)
        # emphasise the band's worst points (minimax); a small weight keeps the board short
        g = g * (0.3 + a / (a.max() + 1e-9))
        return np.r_[g.real, g.imag, 0.01 * np.exp(q[n:2 * n]) / fm.lam, 0.3 * steps(q)]
    for q in pool:
        r = least_squares(res, np.clip(q, lo + 1e-6, hi - 1e-6), bounds=(lo, hi), max_nfev=60)
        g = float(np.max(np.abs(gam(r.x[None])[0])))
        size = float(np.exp(r.x[n:2 * n]).sum())
        if all(np.max(np.abs(r.x - o[2])) > 0.15 for o in found):
            found.append((g + s.length_weight * size / fm.lam + 0.1 * float(steps(r.x).sum()), g, r.x))
    found.sort(key=lambda t: t[0])
    return [split(t[2]) for t in found[:keep]]


E24 = (10, 11, 12, 13, 15, 16, 18, 20, 22, 24, 27, 30, 33, 36, 39, 43, 47, 51, 56, 62, 68, 75, 82, 91)


def e24(v: float) -> float:
    d = 10 ** math.floor(math.log10(v))
    return min((m / 10 * d * k for m in E24 for k in (1, 10)), key=lambda c: abs(math.log(c / v)))


def _polish(net: Network, fm: _Fast, snap: bool = True) -> Network:
    """Tune lengths and capacitors on the GEM model; capacitors to E24, lengths once more."""
    from scipy.optimize import least_squares
    n = len(net.w)
    style, step_max = net.spec.style, net.spec.step_max
    caps, lines = style == "caps", style == "lines"
    lmin = 1.0e-3 if lines else max(1.0e-3, 0.2 * net.ws)

    def run(free_x):
        """Lengths and shunt elements (free_x) or lengths and widths (capacitors fixed at E24)."""
        lo = np.log(np.full(n, lmin))
        hi = np.log(np.full(n, (0.5 if lines else 0.4) * fm.lam))
        if free_x:
            second = np.array(net.x)
            lo = np.r_[lo, np.log(second / 3)]
            hi = np.r_[hi, np.log(np.minimum(second * 3, np.inf if caps else 0.24 * fm.lam))]
        else:
            second = np.array(net.w)
            k = 2.5 if lines else 1.4
            lo = np.r_[lo, np.log(np.maximum(second / k, fm.wmin * 0.999))]
            hi = np.r_[hi, np.log(np.minimum(second * k, fm.wmax * 1.001))]
        p0 = np.log(np.r_[net.l, second])

        def put(p):
            v = [float(q) for q in np.exp(p)]
            net.l = v[:n]
            if free_x:
                net.x = v[n:]
            else:
                net.w = v[n:]

        def res(p):
            put(p)
            net.evaluate()
            g = (net.z - net.target) / (net.z + np.conj(net.target))
            a = np.abs(g)
            g = g * (0.3 + a / (a.max() + 1e-9))
            r = np.array([math.log(max(u, v) / min(u, v) / step_max) for u, v in zip(net.w, net.w[1:] + [fm.w50])])
            return np.r_[g.real, g.imag, 0.3 * np.maximum(r + 0.02, 0)]
        # 1 % steps: the netlist rounds dimensions to 1 um, 0.1 % of a short line; 8 evaluations did not converge
        r = least_squares(res, np.clip(p0, lo + 1e-6, hi - 1e-6), bounds=(lo, hi), diff_step=1e-2, max_nfev=25)
        put(r.x)
        net.evaluate()
    run(not lines)
    if caps and snap:
        net.x = [e24(c) for c in net.x]
        run(False)
    return net


def _round(net: Network):
    r = lambda v: round(v * 1e6) * 1e-6                  # 1 um grid, as written                # noqa: E731
    net.w, net.l, net.ws = [r(v) for v in net.w], [r(v) for v in net.l], r(net.ws)
    if net.spec.style == "stubs":
        net.x = [r(v) for v in net.x]


@dataclass
class MatchDesign:
    spec: MatchSpec
    sub: Substrate
    t: LP.Targets
    ls: float
    zs: np.ndarray                  # board targets with the source inductance
    zl: np.ndarray
    dgain: np.ndarray | None
    nets: dict[str, Network]
    notes: list[tuple[str, str]] = field(default_factory=list)

    def performance(self) -> dict:
        """Estimates over the band (dB, W); None where the table has no data."""
        o, i = self.nets.get("output"), self.nets.get("input")
        out: dict = {"f": self.t.f}
        if o is not None:
            ml = LP.loss_db(o.gamma)
            out["out_mismatch_db"], out["out_loss_db"] = ml, o.loss_db
            if self.t.p_w is not None:
                k0, k1 = self.t.k_drop
                out["p_hi"] = self.t.p_w * 10 ** (-(k0 * ml + o.loss_db) / 10)
                out["p_lo"] = self.t.p_w * 10 ** (-(k1 * ml + o.loss_db) / 10)
        if i is not None:
            out["s11_db"] = 20 * np.log10(np.maximum(i.port_s11(), 1e-6))
            out["in_loss_db"], out["in_mismatch_db"] = i.loss_db, LP.loss_db(i.gamma)
        if self.t.gain_db is not None and self.dgain is not None and o is not None and i is not None:
            out["gain_db"] = (self.t.gain_db + self.dgain - i.loss_db - out["in_mismatch_db"] - o.loss_db
                              - out["out_mismatch_db"])
        return out


def design(spec: MatchSpec, sub: Substrate, sides=SIDES, progress=lambda m: None, starts: int = 2) -> MatchDesign:
    if spec.style not in STYLES:
        raise MatchError(f"style '{spec.style}' must be one of {', '.join(STYLES)}")
    if not all(1 <= spec.count(side) <= 4 for side in SIDES):
        raise MatchError("sections must be 1..4")
    if spec.f1 <= 0 or spec.f2 < spec.f1 or spec.f2 / spec.f1 > 2:
        raise MatchError("band: need 0 < f1 <= f2 <= 2 f1")
    if not 0 <= spec.mix <= 1:
        raise MatchError("mix must be 0 (power) .. 1 (efficiency)")
    for pkg in (spec.pkg, spec.dc_pkg or spec.pkg):
        if pkg not in CAP_W:
            raise MatchError(f"package '{pkg}' must be one of {', '.join(CAP_W)}")
    if spec.bias_end not in biasfeed.ENDS or spec.bias_runs not in biasfeed.RUNS:
        raise MatchError(f"DC feed: end must be one of {', '.join(biasfeed.ENDS)}, meander runs one of "
                         f"{', '.join(map(str, biasfeed.RUNS))}")
    if spec.bias_w is not None and not 0.05e-3 <= spec.bias_w <= 0.2 * C0 / spec.fc / math.sqrt(sub.er):
        raise MatchError(f"DC feed: width {spec.bias_w * 1e3:g} mm is not usable for a quarter-wave line")
    if getattr(sub, "stackup", None) is not None:
        raise MatchError("the matching tool needs an MSUB / MSUBW substrate")
    dc_notes = _check_dc_block(spec)
    f = spec.freqs()
    t = LP.targets(spec.table, f, spec.mix)
    if spec.ls is not None:
        ls = lo_ls = hi_ls = spec.ls
        if ls < 0:
            raise MatchError("the source inductance must not be negative")
    else:
        ls, lo_ls, hi_ls = LP.source_inductance(spec.vias, spec.via_d, sub.h, spec.via_pitch, spec.via_rows)
    zs, zl, dg = LP.with_source_inductance(t, ls)
    notes = list(t.notes) + dc_notes
    if ls > 0:
        what = (f"source inductance {ls * 1e12:.1f} pH (given)" if spec.ls is not None else
                f"source vias {spec.vias} x {spec.via_d * 1e3:g} mm: about {ls * 1e12:.0f} pH "
                f"({lo_ls * 1e12:.1f}-{hi_ls * 1e12:.0f} pH, depending on how the currents share the vias)")
        if dg is None:
            what += "; no gain in the table: only its reactance is corrected"
        else:
            g = [float(np.min(LP.with_source_inductance(t, v)[2])) for v in (lo_ls, hi_ls)]
            what += f"; estimated gain change {np.min(dg):+.1f} dB" + (f" ({g[0]:+.1f} to {g[1]:+.1f})" if lo_ls < hi_ls else "")
        notes.append(("info", what))
        if dg is not None and np.min(dg) < -2:
            notes.append(("warning", "the source vias cost more than 2 dB of gain: use more vias, a larger pitch or a "
                          "metal insert under the source"))
    fm = _Fast("", spec, sub, f)
    nets = {}
    for side in sides:
        target = zs if side == "input" else zl
        progress(f"{side}: searching {spec.count(side)}-section networks ...")
        best, low = None, 0.0
        for k, (w, ln, x) in enumerate(_search(fm, target, spec.count(side), starts), 1):
            net = Network(side, spec, sub, list(w), list(ln), list(x), fm.ws, target, f=f)
            progress(f"{side}: tuning start {k} on the GEM model ...")
            try:
                _polish(net, fm)
                _round(net)
                net.evaluate()
            except (MatchError, mstrip.SynthError) as e:
                notes.append(("warning", f"{side}: a start failed: {e}"))
                continue
            cost = net.worst + (spec.length_weight * sum(net.l) / fm.lam if spec.style == "lines" else 0.0)
            if best is None or cost < low:
                best, low = net, cost
            if best.worst < 0.03:
                break
        if best is None:
            raise MatchError(f"{side}: no realisable network found")
        if best.worst > 0.2:
            notes.append(("warning", f"{side}: worst mismatch {best.worst:.2f} over the band - try more sections or a "
                          f"narrower band"))
        r = [max(a, b) / min(a, b) for a, b in zip(best.w, best.w[1:] + [fm.w50])]
        if max(r) > STEP_EM:
            notes.append(("warning", f"{side}: width step ratio {max(r):.1f} is beyond the largest one checked against EM (17): "
                          f"check this network in EM"))
        if spec.bias:
            best.parts()
            notes += [(lv, f"{side}: {m}") for lv, m in best.feed.notes]
        nets[side] = best
    if spec.bias and "output" in nets:
        notes += _feed_current(spec, sub, t, nets["output"].feed)
    return MatchDesign(spec, sub, t, ls, zs, zl, dg, nets, notes)


def _check_dc_block(spec: MatchSpec) -> list[tuple[str, str]]:
    """Errors in the DC block's specification; remarks for the report."""
    from ..circuit.measured import MeasuredError
    part = spec.dc_part()
    if part is not None:
        if not part.covers(spec.f1, spec.f2):
            raise MatchError(f"DC block: {part.path.name} covers {part.f[0] / 1e6:g}-{part.f[-1] / 1e6:g} MHz, not the band")
        try:
            ft = part.fit(spec.f1, spec.f2)
        except MeasuredError as e:
            raise MatchError(f"DC block: {e}") from None
        z = part.at(np.array([spec.fc]))[0]
        return [("info", f"DC block from {part.path.name} ({part.kind} data): {z.real:.2g} {'-' if z.imag < 0 else '+'} j{abs(z.imag):.2g} ohm "
                         f"at {spec.fc / 1e6:g} MHz; in the band like {ft.text()}")]
    if not spec.dc_block:
        return [("warning", "no DC block: the supply voltage of the DC feed is on the Z0 port")] if spec.bias else []
    if spec.dc_block < 0 or spec.dc_esr < 0 or spec.dc_esl < 0:
        raise MatchError("DC block: capacitance, ESR and ESL must not be negative")
    x = 1 / (2 * math.pi * spec.f1 * spec.dc_block)
    if x > 0.1 * spec.z0:
        return [("warning", f"DC block: {spec.dc_block * 1e12:.3g} pF has {x:.1f} ohm at {spec.f1 / 1e6:g} MHz, more than a tenth of Z0")]
    return []


def drain_current(t: LP.Targets, vdd: float | None) -> float | None:
    """Largest DC drain current over the band from the table's power and efficiency; None without the data."""
    if not vdd or t.p_w is None or t.eff is None or np.min(t.eff) <= 0:
        return None
    return float(np.max(t.p_w / (t.eff / 100))) / vdd


def _feed_current(spec, sub, t, feed) -> list[tuple[str, str]]:
    i = drain_current(t, spec.vdd)
    if i is None or sub.t <= 0:
        return [("info", "drain feed: DC current not checked (needs P, efficiency and the supply voltage)")]
    rise = biasfeed.temperature_rise(i, feed.w, sub.t)
    msg = f"drain feed: {i:.1f} A DC heats the {feed.w * 1e3:.2f} mm trace by about {rise:.0f} K (IPC-2221 estimate)"
    if rise <= biasfeed.RISE_MAX:
        return [("info", msg)]
    return [("warning", f"{msg}; {biasfeed.width_for(i, sub.t) * 1e3:.2f} mm keeps it below {biasfeed.RISE_MAX:g} K")]


def _dc_text(s: MatchSpec) -> str:
    if s.dc_file:
        return f"{Path(s.dc_file).name}, {s.dc_pkg or s.pkg}"
    if not s.dc_block:
        return "none"
    return (f"{s.dc_block * 1e12:.4g} pF, {s.dc_pkg or s.pkg}, ESR {s.dc_esr:g} ohm"
            + (f", ESL {s.dc_esl * 1e9:.3g} nH besides the body" if s.dc_esl else ""))


def report(d: MatchDesign) -> str:
    s = d.spec
    out = []
    p = d.performance()
    fz = lambda z: f"{z.real:.2f}{z.imag:+.2f}j"                                             # noqa: E731
    for side, n in d.nets.items():
        out.append(f"{side} network ({len(n.w)} section(s), {STYLES[s.style]}), from the device:")
        for k, (w, ln) in enumerate(zip(n.w, n.l)):
            sh = ("" if s.style == "lines" else f"; shunt C {n.x[k] * 1e12:.3g} pF" if s.style == "caps" else
                  f"; shunt stub {n.ws * 1e3:.2f} x {n.x[k] * 1e3:.2f} mm")
            out.append(f"  {k + 1}: line W {w * 1e3:.3f} mm, L {ln * 1e3:.3f} mm{sh}")
        out.append(f"  DC block: {_dc_text(s)}")
        if n.feed is not None:
            out.append(f"  DC feed ({n.feed_name}): {n.feed.text()}")
        out.append("    f [MHz]   target [ohm]    presented [ohm]  |G|    mismatch  network loss [dB]")
        for k, f in enumerate(d.t.f):
            out.append(f"  {f / 1e6:9.1f}  {fz(n.target[k]):>13s}  {fz(n.z[k]):>15s}  {n.gamma[k]:.3f}  "
                       f"{LP.loss_db(n.gamma[k]):6.2f}    {n.loss_db[k]:6.2f}")
    out.append("estimates over the band (not a nonlinear simulation):")
    rng = lambda a: f"{np.min(a):.1f} ... {np.max(a):.1f}"                                    # noqa: E731
    if "p_lo" in p:
        out.append(f"  output power at the {s.z0:g} ohm port: {np.min(p['p_lo']):.0f} ... {np.max(p['p_hi']):.0f} W "
                   f"(table {rng(d.t.p_w)} W; drop = {d.t.k_drop[0]:.1f}-{d.t.k_drop[1]:.1f} x mismatch loss)")
    if "s11_db" in p:
        out.append(f"  input return loss (S11 at the {s.z0:g} ohm port): {rng(p['s11_db'])} dB (if the gate impedance is the conjugate of Zs)")
    if "gain_db" in p:
        out.append(f"  gain: {rng(p['gain_db'])} dB (table {rng(d.t.gain_db)} dB, incl. vias, losses, mismatch)")
    out += [f"  {lv}: {m}" for lv, m in d.notes]
    return "\n".join(out)

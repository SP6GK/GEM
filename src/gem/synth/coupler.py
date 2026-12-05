"""Coupler / divider wizard (spec §15, M15).

Types: Wilkinson divider (1-4 sections; unequal split for one section), branch-line hybrid (any
coupling), rat-race hybrid (any split), coupled-line directional coupler (1, 3 or 5 sections,
lumped compensation capacitors for one section). 1-to-N: a corporate tree of 2-way blocks
(Wilkinson, branch-line, rat-race; unequal splits give the requested output weights), or a
single-stage N-way Wilkinson with star resistors (not planar: circuit only). User decisions
2026-12-04 (D25).

Each design is a `Chains` graph of gem_rf parts (written as a normal GEM schematic) plus an
ideal model (ideal TLIN lines and resistors on the same topology, or even/odd TEM sections for
coupled lines). Line lengths come from the electrical targets with closed-form corrections: tee
reference planes (Hammerstad MTEE model), curved corners (EM-characterised MCURVE). Loops
(Wilkinson resistors, rings, compensation capacitors) are closed by solving free straight
lengths against the layout placer (Newton on the closure offsets), so the drawn layout closes
exactly while every arm keeps its electrical length.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any, Callable

import numpy as np

from ..design import Substrate
from ..diagnostics import Diagnostic, error, info, warning
from ..elements.lumped import FOOTPRINTS
from . import mstrip as ms
from .chain import GND, Board, Chains, Part, Row, label, netlist, number, schematic, to_design

HALF_PI = math.pi / 2
KINDS = {"wilkinson": "Wilkinson divider", "branchline": "Branch-line hybrid", "ratrace": "Rat-race hybrid",
         "coupled": "Coupled-line coupler"}
TREE_KINDS = ("wilkinson", "branchline", "ratrace")
E24 = (1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0, 3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2,
       6.8, 7.5, 8.2, 9.1)
MITER = 0.5                                   # mitred-bend corners where curves do not fit
TINY = 1e-7                                   # m: placeholder length of a vanishing straight


class CouplerError(ValueError):
    pass


OPTIONS = {
    "style": "tree|star - Wilkinson 1-to-N: corporate tree of 2-way dividers (planar) or single-stage star "
             "(ideal circuit only); default tree",
    "isolated": "port|load - hybrids with 2 outputs: isolated / Δ port as a port or a chip-R load (trees: load)",
    "pkg": "0402|0603|0805|1206 - chip resistor package (default 0603)",
    "cpkg": "0402|0603|0805|1206 - compensation capacitor package (default 0603)",
    "comp": "1|0 - coupled lines, one section: compensation capacitors (default 1)",
    "rk": "corner radius / line width of curved corners (default 1.5; MCURVE table 1..5)",
    "via_d": "drill of the load vias (default 0.4mm)",
    "gap": "minimum edge gap between output lines (default max(3 H, 2 W0))",
    "equalize": "1|0 - trees: equal output phases at f0 by lengthening output lines (default 1)",
}
_NUMERIC = {"rk", "comp", "equalize"}
_LENGTHS = {"via_d", "gap"}


def parse_options(raw: dict[str, str]) -> dict[str, Any]:
    from ..units import Kind, to_si
    out: dict[str, Any] = {}
    for k, v in raw.items():
        key = k.strip().lower()
        if key not in OPTIONS:
            raise CouplerError(f"unknown option '{k}' (use {', '.join(OPTIONS)})")
        if key in _NUMERIC:
            out[key] = float(v)
        elif key in _LENGTHS:
            out[key] = to_si(v, Kind.LENGTH)
        else:
            out[key] = str(v).strip().lower()
    return out


def default_name(d: "CouplerDesign") -> str:
    sp = d.spec
    short = {"wilkinson": "wilk", "branchline": "bline", "ratrace": "ratrace", "coupled": "cpl"}[sp.kind]
    if sp.n > 2:
        return f"{short}_1to{sp.n}" + ("_star" if not d.planar else "")
    if sp.weights is None and abs(sp.coupling_db - 10 * math.log10(2)) > 0.02 or sp.kind == "coupled":
        return f"{short}_{sp.coupling_db:g}dB" + (f"_{sp.sections}s" if sp.sections > 1 else "")
    return short + (f"_{sp.sections}s" if sp.sections > 1 else "")


@dataclass
class CouplerSpec:
    kind: str = "wilkinson"
    f0: float = 1e9
    z0: float = 50.0
    n: int = 2                                # outputs (1-to-N)
    coupling_db: float = 10 * math.log10(2)  # 2-way: power at output 2 (coupled port) below the input
    weights: list[float] | None = None        # output power weights (default: from coupling_db / equal)
    sections: int = 1
    bw: float = 0.4                           # fractional bandwidth of multi-section Wilkinson
    feed: float = 5e-3
    options: dict[str, Any] = field(default_factory=dict)
    # options: style tree|star (Wilkinson N>2), isolated port|load (hybrids, N=2), pkg (R package),
    #          cpkg (C package), comp 1|0 (coupled-line compensation), rk (corner radius / W),
    #          via_d (load via drill), gap (output line spacing)

    def opt(self, key, default):
        v = self.options.get(key)
        return default if v is None or v == "" else v

    def powers(self) -> list[float]:
        """Output powers (sum 1), output 1 first."""
        if self.weights is None and self.n == 2:
            c2 = 10 ** (-self.coupling_db / 10)
            if not 0 < c2 < 1:
                raise CouplerError("coupling must be > 0 dB")
            return [1 - c2, c2]
        w = self.weights or [1.0] * self.n
        if len(w) != self.n or min(w) <= 0:
            raise CouplerError(f"need {self.n} positive output weights")
        return [x / sum(w) for x in w]


@dataclass
class TableRow:
    ref: str
    role: str
    electrical: str
    w: float | None = None
    l: float | None = None
    s: float | None = None


@dataclass
class CouplerDesign:
    spec: CouplerSpec
    sub: Substrate
    graph: Chains
    ideal: Any                                # Chains of ideal parts, or callable f -> S (F, P, P)
    ports: dict[int, str]                     # port number -> role
    rows: list[TableRow]
    diags: list[Diagnostic]
    title: str
    planar: bool = True
    outputs: list[int] = field(default_factory=list)      # ports carrying the split power
    isolated: list[int] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not any(d.level == "error" for d in self.diags)

    def sweep(self, start=None, stop=None, step=None) -> tuple[float, float, float]:
        stop = stop or 2 * self.spec.f0
        step = step or _nice_step(stop)
        return start or step, stop, step

    def board(self, name="coupler", start=None, stop=None, step=None, dated=True) -> Board:
        from .filter import substrate_value
        start, stop, step = self.sweep(start, stop, step)
        sp = self.spec
        split = ", ".join(f"{10 * math.log10(p):.2f}" for p in sp.powers())
        stamp = f" ({date.today().isoformat()})" if dated else ""
        lines = [self.title,
                 f"f0={sp.f0 / 1e9:g} GHz, Z0={sp.z0:g} Ohm, outputs {split} dB"
                 + (f", {sp.sections} sections" if sp.sections > 1 else ""),
                 "Ports: " + "; ".join(f"P{k} {r}" for k, r in sorted(self.ports.items())),
                 f"Generated by the GEM coupler wizard{stamp}; closed-form corrections for tees and curves"
                 + ("; Wilkinson arms tuned on the GEM model." if sp.kind == "wilkinson" and sp.sections == 1
                    and self.planar else ".")]
        return Board(name=name, title=self.title, sub_type=self.sub.kind, sub_value=substrate_value(self.sub),
                     sweep_value=f"Start={start / 1e6:g}MHz, Stop={stop / 1e6:g}MHz, Step={step / 1e6:g}MHz",
                     lines=lines, ports={k: sp.z0 for k in self.ports})

    def netlist(self, name="coupler") -> str:
        return netlist(self.graph, self.board(name))

    def gem_design(self, name="coupler", start=None, stop=None, step=None):
        return to_design(self.graph, self.board(name, start, stop, step))

    def ideal_response(self, f: np.ndarray) -> np.ndarray:
        """(F, P, P) S matrix of the ideal model."""
        f = np.asarray(f, float)
        if callable(self.ideal):
            return self.ideal(f)
        return _simulate(self.ideal, self.board("ideal"), f, "ideal")

    def gem_response(self, f: np.ndarray, model: str = "hammerstad") -> np.ndarray:
        return _simulate(self.graph, self.board("gem"), np.asarray(f, float), model)

    def write(self, folder: Path, name: str, start=None, stop=None, step=None, lib_uri=None, note="",
              dated=True) -> Path:
        board = self.board(name, start, stop, step, dated)
        if note:
            board.lines.append(note)
        return schematic(self.graph, board).write(Path(folder), lib_uri)


def _simulate(graph: Chains, board: Board, f: np.ndarray, model: str) -> np.ndarray:
    from ..circuit.engine import simulate
    design, diags = to_design(graph, board)
    design.sweep.start, design.sweep.stop, design.sweep.points = float(f[0]), float(f[-1]), len(f)
    net, sd = simulate(design, model=model)
    if net is None:
        raise CouplerError(f"{model} model failed: " + "; ".join(map(str, diags + sd)))
    return net.s


def _nice_step(span: float) -> float:
    raw = span / 1000
    e = 10 ** math.floor(math.log10(raw))
    return next(m * e for m in (1, 2, 5, 10) if m * e >= raw)


def e24(r: float) -> float:
    d = 10 ** math.floor(math.log10(r))
    return min((m * d * k for m in E24 for k in (1, 10)), key=lambda v: abs(math.log(v / r)))


# ---- parts -------------------------------------------------------------------------------

def mlin(w, L, fine=False):
    """Straight; fine: a loop-closing length written with 0.1 um resolution (others: 1 um)."""
    p = {"W": w, "L": max(L, TINY)}
    if fine or L < 1e-6:
        p["_fine"] = True
    return Part("MLIN", p)


def curve(w, ang, R):
    return Part("MCURVE", {"W": w, "Angle": float(ang), "Radius": R})


def tee(w1, w2, w3, flip=0, pin_in="1", pin_out="2", hang=None):
    return Part("MTEE", {"W1": w1, "W2": w2, "W3": w3, "Flip": flip}, pin_in=pin_in, pin_out=pin_out,
                hang=hang or {})


def step(w1, w2, offset=0.0):
    p = {"W1": w1, "W2": w2}
    if offset:
        p["Offset"] = offset
        p["_fine"] = True
        if abs(offset) >= (w1 + w2) / 2:
            raise CouplerError(f"lines of widths {w1 * 1e3:.3f} / {w2 * 1e3:.3f} mm cannot be joined with a "
                               f"lateral offset of {offset * 1e3:.3f} mm (section gaps differ too much: use fewer "
                               f"sections or tighter coupling)")
    return Part("MSTEP", p)


def resistor(r, pkg):
    return Part("R", {"_value": f"{r:.4g}", "Pkg": pkg})


def tlin(z, theta, f0):
    return Part("TLIN", {"Z": z, "E": math.degrees(theta), "F": f0})


def _prune(seq: list[Part]) -> list[Part]:
    """Drop vanishing straights (placeholders kept while solving)."""
    out = []
    for p in seq:
        for k, sub in p.hang.items():
            p.hang[k] = _prune(sub)
        if p.etype == "MLIN" and p.params["L"] <= 2 * TINY:
            continue
        out.append(p)
    return out


def _jog(w, sg, J, R, lead=0.0, tail=0.0) -> list[Part]:
    """Parts moving a +x line sideways by J (sg=+1 left/up) with two curves of radius R (J >= 2R)."""
    parts = [mlin(w, lead)] if lead > TINY else []
    if J > 1e-9:
        J = max(J, 2 * R)
        parts += [curve(w, 90 * sg, R)] + ([mlin(w, J - 2 * R)] if J - 2 * R > TINY else []) + \
                 [curve(w, -90 * sg, R)]
    if tail > TINY:
        parts.append(mlin(w, tail))
    return parts


# ---- physical helpers ----------------------------------------------------------------------

class Phys:
    """Widths, phase constants, junction corrections at f0; geometry solving against the placer."""

    def __init__(self, spec: CouplerSpec, sub: Substrate):
        self.spec, self.sub, self.f0 = spec, sub, spec.f0
        self.rk = float(spec.opt("rk", 1.5))           # corner radius / W (MCURVE EM table: 1..5)
        self.pkg = str(spec.opt("pkg", "0603"))
        if self.pkg not in FOOTPRINTS["R"]:
            raise CouplerError(f"resistor package '{self.pkg}' (use {', '.join(FOOTPRINTS['R'])})")
        self.diags: list[Diagnostic] = []
        self.rows: list[tuple] = []
        self.w0 = self.w(spec.z0)
        self.kq = 1.0                                  # Wilkinson quarter-wave phase factor (circuit tuning)
        self.kq_cache: dict[float, float] = {}        # split ratio -> tuned kq (identical tree nodes)

    def w(self, z: float) -> float:
        return ms.width(z, self.sub, self.f0)

    def beta(self, w: float) -> float:
        return ms.beta(w, self.sub, self.f0)

    def tee(self, wa, wb, w3) -> tuple[float, float, float]:
        """Electrical lengths [rad] of the MTEE arms (pin 1, pin 2, branch) beyond the reference planes."""
        la, lb, l2 = ms.tee_arms(wa, wb, w3, self.sub, self.f0)
        return self.beta(wa) * la, self.beta(wb) * lb, self.beta(w3) * l2

    def radius(self, w: float) -> float:
        return self.rk * w

    def curve(self, w: float, R: float | None = None, deg: float = 90.0) -> float:
        """Electrical length [rad] of an MCURVE corner (EM-characterised)."""
        from ..circuit.hammerstad import curve_factors
        R = R or self.radius(w)
        _, kth, _ = curve_factors(w, R, self.sub.at(self.f0))
        return kth * self.beta(w) * R * math.radians(abs(deg))

    def corner_phase(self, w: float, kind: str = "curve") -> float:
        """Electrical length [rad] of a 90° corner: MCURVE (R = rk W) or mitred MBEND."""
        return self.curve(w) if kind == "curve" else ms.bend_phase(w, self.sub, self.f0, MITER)

    def corner_factory(self, w: float, kind: str = "curve") -> Callable:
        if kind == "curve":
            return lambda ang: curve(w, ang, self.radius(w))
        return lambda ang: Part("MBEND", {"W": w, "Angle": float(ang), "Miter": MITER})

    def resistor(self) -> tuple[float, float]:
        """(pin-to-pin length, pad width) of the chip resistor."""
        pitch, pl, pw = FOOTPRINTS["R"][self.pkg]
        return (pitch + pl) * 1e-3, pw * 1e-3

    def straight(self, theta: float, w: float) -> float:
        return theta / self.beta(w)

    def load(self, w: float) -> list[Part]:
        """Matched termination: short line, step to the pad, chip R = Z0, via to ground."""
        _, pw = self.resistor()
        d = float(self.spec.opt("via_d", 0.4e-3))
        return [mlin(w, w), step(w, pw), resistor(self.spec.z0, self.pkg),
                Part("MVIA", {"D": d, "Pad": max(pw, 1.5 * d)}, pin_out=None)]

    def row(self, part: Part | None, role: str, el: str, w: float | None = None):
        self.rows.append((part, role, el, w))

    # -- geometry solving --

    def probe(self, rows: list[Row], labels: list[str]) -> Chains:
        """Rows plus ports on the block labels (first = port 1) for placement."""
        out = [Row(("port", 1), [], ("label", labels[0]))]
        out += [Row(("label", lb), [], ("port", k + 2)) for k, lb in enumerate(labels[1:])]
        return Chains(rows + out)

    def place(self, rows: list[Row], labels: list[str], closures: list | None = None):
        from ..layout.placer import place
        g = self.probe(rows, labels)
        number(g)
        b = Board("probe", "probe", self.sub.kind, _subval(self.sub), "Start=10MHz, Stop=20MHz, Step=10MHz",
                  ports={k: self.spec.z0 for k in range(1, len(labels) + 1)})
        design, diags = to_design(g, b)
        if any(d.level == "error" for d in diags):
            raise CouplerError("internal: " + "; ".join(map(str, diags))[:400])
        lay, ld = place(design, closures)
        if lay is None:
            raise CouplerError("layout failed: " + "; ".join(map(str, ld))[:400])
        return lay, ld

    def solve(self, make: Callable, x0, labels: list[str], extra: Callable | None = None, what: str = "",
              strict: bool = True):
        """Free straight lengths x so that every loop closes (and extra(positions, parts) = 0).
        make(x) -> (rows, parts dict). Placement is linear in straight lengths: Newton with a
        finite-difference Jacobian converges in about two steps."""
        def resid(x):
            rows, parts = make(x)
            cl: list = []
            lay, _ = self.place(rows, labels, cl)
            r = [v for c in cl for v in (c[4], c[5], 1e-3 * c[6])]
            if extra:
                pos = {pe.ref: pe for pe in lay.elements}
                r += list(extra(pos, parts))
            return np.array(r, float)
        x = np.array(x0, float)
        for _ in range(8):
            r = resid(x)
            if r.size == 0 or np.max(np.abs(r)) < 1e-7:
                return x
            h = 1e-5
            J = np.column_stack([(resid(x + h * e) - r) / h for e in np.eye(len(x))])
            J[np.abs(J) < 1e-4] = 0.0                   # rounding noise (lengths are written to 0.1 um)
            x = x + np.linalg.lstsq(J, -r, rcond=1e-9)[0]
        r = resid(x)
        if np.max(np.abs(r)) > 4e-7 and strict:
            raise CouplerError(f"{what}: layout does not close (residual {np.max(np.abs(r)) * 1e3:.3g} mm)")
        return x


def _subval(sub):
    from .filter import substrate_value
    return substrate_value(sub)


def _check_positive(what: str, **lengths):
    for name, v in lengths.items():
        if v < -1e-9:
            raise CouplerError(f"{what}: straight '{name}' would be {v * 1e3:.3f} mm < 0 (corners and junctions "
                               f"longer than the line; lower the corner radius rk)")


def _pin(pos, part: Part, pin: str):
    return pos[part.ref].geom.pins[pin]


@dataclass
class Block:
    """A 2-way block: rows joined to the outside by labels {tag}IN, {tag}O1, {tag}O2, {tag}ISO."""
    rows: list[Row]
    elec: dict
    iso: bool                     # has an isolated-port label


# ---- Wilkinson -------------------------------------------------------------------------------

def wilkinson_values(z0: float, k2: float, sections: int, bw: float):
    """(arm impedances (top, bottom) per section, resistors, output transformers (top, bottom) or None).
    k2 = P_bottom / P_top. Multi-section: equal split only."""
    if sections == 1:
        k = math.sqrt(k2)
        z_bot = z0 * math.sqrt((1 + k2) / k ** 3)
        z_top = k2 * z_bot
        r = z0 * (k + 1 / k)
        zt = None if abs(k2 - 1) < 1e-9 else (z0 * math.sqrt(k), z0 / math.sqrt(k))
        return [(z_top, z_bot)], [r], zt
    if abs(k2 - 1) > 1e-9:
        raise CouplerError("multi-section Wilkinson: equal split only")
    zs = chebyshev_transformer(2 * z0, z0, sections, bw)
    rs = cohn_resistors(zs, z0, bw)
    return [(z, z) for z in zs], rs, None


def _band(bw: float, n: int = 41) -> np.ndarray:
    th_m = HALF_PI * (1 - bw / 2)
    return np.linspace(th_m, math.pi - th_m, n)


def _zin(zs, z_load, th):
    zin = np.full(len(th), z_load, dtype=complex)
    t = 1j * np.tan(th)
    for z in zs[::-1]:
        zin = z * (zin + z * t) / (z + zin * t)
    return zin


def chebyshev_transformer(z_in: float, z_out: float, n: int, bw: float) -> list[float]:
    """Section impedances (input side first) of an n-section quarter-wave transformer from z_out up to
    z_in, equiripple over the fractional band bw (binomial start, then minimax by least squares)."""
    from scipy.optimize import least_squares
    th = _band(bw)
    cum = np.cumsum([math.comb(n, k) for k in range(n + 1)])[:-1] / 2 ** n
    x0 = math.log(z_in) + (math.log(z_out) - math.log(z_in)) * cum

    def gam(x):
        zin = _zin(np.exp(x), z_out, th)
        return np.abs((zin - z_in) / (zin + z_in))
    r = least_squares(lambda x: 10 * gam(x), x0)
    r = least_squares(lambda x: (10 * gam(x)) ** 4, r.x)
    return [float(v) for v in np.exp(r.x)]


def cohn_resistors(zs: list[float], z0: float, bw: float) -> list[float]:
    """Isolation resistors of a multi-section equal-split Wilkinson: odd-mode match over the band.
    Odd mode seen from an output: shunt R_n/2, section n, ..., shunt R_1/2, section 1, short (the
    input junction is a virtual ground). Resistor k sits at the output end of section k."""
    from scipy.optimize import least_squares
    th = _band(bw)
    t = 1j * np.tan(th)

    def refl(lr):
        y = np.full(len(th), 1e9 + 0j)
        for z, r in zip(zs, np.exp(lr)):
            zl = 1 / y
            y = (z + zl * t) / (z * (zl + z * t)) + 2 / r
        zin = 1 / y
        return np.abs((zin - z0) / (zin + z0))
    x0 = np.log([2 * z0 * (len(zs) - k) for k in range(len(zs))])
    r = least_squares(lambda x: 10 * refl(x), x0)
    r = least_squares(lambda x: (10 * refl(x)) ** 4, r.x)
    return [float(v) for v in np.exp(r.x)]


def wilkinson_block(ph: Phys, k2: float, tag: str, iso_load: bool = True) -> Block:
    """Input tee (main line vertical, input from -x). Per section a top and a bottom arm: out from
    the axis, along +x, back towards the axis and into the main line of a junction tee T_k / B_k
    (travel +x); the tee branches face each other and carry the chip resistor. The outputs leave
    T_n / B_n along the main line (+x), through lambda/4 transformers when unequal."""
    sp = ph.spec
    zsec, rvals, zt = wilkinson_values(sp.z0, k2, sp.sections, sp.bw)
    _, pw = ph.resistor()
    w0, n = ph.w0, len(zsec)
    wt = [ph.w(z[0]) for z in zsec]
    wb = [ph.w(z[1]) for z in zsec]
    wo = (ph.w(zt[0]), ph.w(zt[1])) if zt else (w0, w0)
    w2 = [(wt[k + 1], wb[k + 1]) if k + 1 < n else wo for k in range(n)]     # main width after T_k / B_k
    lead = [max(wt[k], wb[k]) for k in range(n)]        # straight into T_k (and out of T_(k-1))
    fixed = [lead[k] * (1 if k == 0 else 2) for k in range(n)]
    th0 = ph.tee(wb[0], wt[0], w0)
    S, corners = [], []                                 # straight length / corner kind per (section, side)
    for k in range(n):
        ss, cc = [], []
        for side, w in ((0, wt[k]), (1, wb[k])):
            th_start = th0[1 - side] if k == 0 else ph.tee((wt, wb)[side][k - 1], w, pw)[1]
            th_end = ph.tee(w, w2[k][side], pw)[0]
            nc = 3 if k == 0 else 4
            for kind in ("curve", "bend"):
                st = ph.straight(ph.kq * HALF_PI - th_start - th_end - nc * ph.corner_phase(w, kind), w)
                if st - fixed[k] > 2 * w or kind == "bend":
                    break
            ss.append(st)
            cc.append(kind)
        S.append(ss)
        corners.append(cc)
        if "bend" in cc:
            ph.diags.append(info(None, f"Wilkinson {tag}section {k + 1}: curves do not fit the arm length, mitred "
                                       f"MBEND corners used"))
    run = [max(min(S[k][i] - fixed[k] for i in (0, 1)) / 3, lead[k]) for k in range(n)]

    lr, _ = ph.resistor()
    gap = float(sp.opt("gap", max(3 * ph.sub.h, 2 * w0)))
    tjog = max(0.0, (gap + (wo[0] + wo[1]) / 2 - lr - max(wt[-1], wo[0]) / 2 - max(wb[-1], wo[1]) / 2) / 2)
    tjog = max(tjog, 2 * ph.radius(max(wo)))

    def make(x):
        parts = {}
        top: list[Part] = []
        bot: list[Part] = []
        for k in range(n):
            rise_t, rise_b, run_b = x[3 * k: 3 * k + 3]
            for side, sg, w, rise, rn, seq in ((0, 1, wt[k], rise_t, run[k], top),
                                               (1, -1, wb[k], rise_b, run_b, bot)):
                fall = S[k][side] - fixed[k] - rise - rn
                parts[f"neg{k}{side}"] = min(rise, rn, fall)
                c = ph.corner_factory(w, corners[k][side])
                if k > 0:
                    seq += [mlin(w, lead[k]), c(90 * sg)]
                seq += [mlin(w, rise, True), c(-90 * sg), mlin(w, rn, True), c(-90 * sg),
                        mlin(w, fall, True), c(90 * sg), mlin(w, lead[k])]
            jr = f"{tag}R{k + 1}"
            r = resistor(rvals[k], ph.pkg)
            parts[f"R{k}"] = r
            parts[f"T{k}"] = tee(wt[k], w2[k][0], pw, flip=1, hang={"3": [r, label(jr)]})
            parts[f"B{k}"] = tee(wb[k], w2[k][1], pw, flip=0, hang={"3": [label(jr)]})
            top.append(parts[f"T{k}"])
            bot.append(parts[f"B{k}"])
        outs = []
        for side, lab in enumerate((f"{tag}O1", f"{tag}O2")):
            if zt:
                # transformer jogs away from the other one first (no coupled run between them)
                w, sg = wo[side], (1, -1)[side]
                kind = "curve" if ph.radius(w) * 2 < tjog else "bend"
                c = ph.corner_factory(w, kind)
                rise = tjog - (2 * ph.radius(w) if kind == "curve" else w)
                lt = ph.straight(ph.kq * HALF_PI - ph.tee((wt, wb)[side][-1], w, pw)[1] - 2 * ph.corner_phase(w, kind), w)
                lt -= max(rise, 0) + w
                parts[f"X{side}"] = mlin(w, lt)
                parts[f"negX{side}"] = lt
                outs.append([mlin(w, w), c(90 * sg), mlin(w, rise), c(-90 * sg), parts[f"X{side}"], step(w, w0),
                             label(lab)])
            else:
                outs.append([label(lab)])
        t0 = tee(wb[0], wt[0], w0, flip=0, pin_in="3", pin_out="2", hang={"1": bot + outs[1]})
        return [Row(("label", f"{tag}IN"), [t0] + top + outs[0])], parts

    def sym(pos, parts):
        return [_pin(pos, parts[f"T{k}"], "1").y + _pin(pos, parts[f"B{k}"], "1").y for k in range(n)]
    x0 = []
    for k in range(n):
        free = [S[k][i] - fixed[k] - run[k] for i in (0, 1)]
        if min(free) <= 0:
            raise CouplerError(f"Wilkinson section {k + 1}: arms too short for their corners (lower rk)")
        x0 += [free[0] / 2, free[1] / 2, run[k]]
    what = f"Wilkinson {tag}".strip()
    labels = [f"{tag}IN", f"{tag}O1", f"{tag}O2"]
    for _ in range(3):
        x = ph.solve(make, x0, labels, sym, what, strict=False)
        short = [lead[k] - x[3 * k + 2] for k in range(n)]      # bottom run shorter than allowed
        if max(short) <= 1e-9:
            break
        for k in range(n):
            if short[k] > 0:
                run[k] += short[k]
                x0[3 * k + 2] = x[3 * k + 2] + short[k]
    x = ph.solve(make, x, labels, sym, what)
    rows, parts = make(x)
    _check_positive(what, **{k: v for k, v in parts.items() if k.startswith("neg")})
    for r in rows:
        r.parts = _prune(r.parts)
    for k in range(n):
        ph.row(None, f"{tag} section {k + 1} arms".strip(), f"Z={zsec[k][0]:.2f} / {zsec[k][1]:.2f} Ω, 90°, "
               f"straight {S[k][0] * 1e3:.3f} / {S[k][1] * 1e3:.3f} mm", wt[k] if wt[k] == wb[k] else None)
        ph.row(parts[f"R{k}"], f"{tag} isolation resistor {k + 1}".strip(),
               f"R={rvals[k]:.4g} Ω (E24 {e24(rvals[k]):g} Ω), {ph.pkg}")
    if zt:
        ph.row(parts["X0"], f"{tag} output 1 λ/4 transformer".strip(), f"Z={zt[0]:.2f} Ω, 90°")
        ph.row(parts["X1"], f"{tag} output 2 λ/4 transformer".strip(), f"Z={zt[1]:.2f} Ω, 90°")
    return Block(rows, {"zsec": zsec, "r": rvals, "zt": zt}, False)


def wilkinson_ideal(sp: CouplerSpec, elec: dict, tag: str, iso_load: bool = True) -> list[Row]:
    f0 = sp.f0
    rows = []
    pt = pb = f"{tag}IN"
    for k, ((zt_, zb_), r) in enumerate(zip(elec["zsec"], elec["r"])):
        nt, nb = f"{tag}iT{k + 1}", f"{tag}iB{k + 1}"
        rows.append(Row(("label", pt), [tlin(zt_, HALF_PI, f0)], ("label", nt)))
        rows.append(Row(("label", pb), [tlin(zb_, HALF_PI, f0)], ("label", nb)))
        rows.append(Row(("label", nt), [Part("R", {"_value": f"{r:.8g}", "Pkg": "none"})], ("label", nb)))
        pt, pb = nt, nb
    for i, (node, o) in enumerate(((pt, f"{tag}O1"), (pb, f"{tag}O2"))):
        parts = [tlin(elec["zt"][i], HALF_PI, f0)] if elec["zt"] else []
        rows.append(Row(("label", node), parts, ("label", o)))
    return rows


# ---- branch-line -------------------------------------------------------------------------------

def branchline_values(z0: float, c2: float) -> tuple[float, float]:
    """(series arm Z, shunt arm Z) for coupled power c2 = |S31|^2, all ports Z0."""
    c, t = math.sqrt(c2), math.sqrt(1 - c2)
    return z0 * t, z0 * t / c


def branchline_block(ph: Phys, k2: float, tag: str, iso_load: bool = True) -> Block:
    """Rectangle: input top-left (from -x), O1 through top-right (+x), O2 coupled bottom-right (+x),
    isolated bottom-left (-x)."""
    sp = ph.spec
    za, zb = branchline_values(sp.z0, k2 / (1 + k2))
    w0, wa, wb = ph.w0, ph.w(za), ph.w(zb)
    t1 = ph.tee(w0, wa, wb)
    t2 = ph.tee(wa, w0, wb)
    la = ph.straight(HALF_PI - t1[1] - t2[0], wa)
    lb = ph.straight(HALF_PI - t1[2] - t2[2], wb)
    _check_positive(f"branch-line {tag}".strip(), series=la, shunt=lb)
    sa, sa2, sb, sb2 = mlin(wa, la), mlin(wa, la), mlin(wb, lb), mlin(wb, lb)
    iso = ph.load(w0) if iso_load else [label(f"{tag}ISO")]
    rows = [Row(("label", f"{tag}IN"), [tee(w0, wa, wb, flip=1, hang={"3": [sb, label(f"{tag}BL")]}), sa,
                                       tee(wa, w0, wb, flip=1, hang={"3": [sb2, label(f"{tag}BR")]})],
                ("label", f"{tag}O1")),
            Row(("label", f"{tag}BL"), [tee(w0, wa, wb, flip=0, pin_in="3", pin_out="2", hang={"1": iso}), sa2,
                                        tee(wa, w0, wb, flip=0, hang={"3": [label(f"{tag}BR")]})],
                ("label", f"{tag}O2"))]
    ph.row(sa, f"{tag} series arms".strip(), f"Z={za:.2f} Ω, 90°")
    ph.row(sb, f"{tag} shunt arms".strip(), f"Z={zb:.2f} Ω, 90°")
    if iso_load:
        ph.row(iso[2], f"{tag} isolated-port load".strip(), f"R={sp.z0:g} Ω, {ph.pkg}")
    return Block(rows, {"za": za, "zb": zb}, not iso_load)


def branchline_ideal(sp, elec, tag, iso_load=True) -> list[Row]:
    f0, za, zb = sp.f0, elec["za"], elec["zb"]
    n1, n2, n3, n4 = f"{tag}IN", f"{tag}O1", f"{tag}O2", f"{tag}iISO"
    rows = [Row(("label", n1), [tlin(za, HALF_PI, f0)], ("label", n2)),
            Row(("label", n4), [tlin(za, HALF_PI, f0)], ("label", n3)),
            Row(("label", n1), [tlin(zb, HALF_PI, f0)], ("label", n4)),
            Row(("label", n2), [tlin(zb, HALF_PI, f0)], ("label", n3))]
    rows.append(_ideal_iso(sp, n4, iso_load, tag))
    return rows


def _ideal_iso(sp, node, iso_load, tag) -> Row:
    if iso_load:
        return Row(("label", node), [Part("R", {"_value": f"{sp.z0:g}", "Pkg": "none"}), label(GND)])
    return Row(("label", node), [], ("label", f"{tag}ISO"))


# ---- rat-race ----------------------------------------------------------------------------------

def ring_s(z0: float, za: float, zb: float, theta=HALF_PI) -> np.ndarray:
    """S of the ideal ring, ports (Σ, O1, O2, Δ). Arms Σ-O1 Za, O1-Δ Zb (3 theta), Δ-O2 Za, O2-Σ Zb."""
    theta = np.atleast_1d(np.asarray(theta, float))
    out = np.zeros((len(theta), 4, 4), complex)
    for i, th in enumerate(theta):
        y = np.zeros((4, 4), complex)              # node order Σ, O1, O2, Δ
        for (p, q), z, t in (((0, 1), za, th), ((1, 3), zb, 3 * th), ((3, 2), za, th), ((2, 0), zb, th)):
            yl = np.array([[1 / (1j * z * np.tan(t)), -1 / (1j * z * np.sin(t))],
                           [-1 / (1j * z * np.sin(t)), 1 / (1j * z * np.tan(t))]])
            y[np.ix_([p, q], [p, q])] += yl
        out[i] = np.linalg.solve(np.eye(4) + z0 * y, np.eye(4) - z0 * y)
    return out


def ratrace_values(z0: float, k2: float) -> tuple[float, float]:
    """(Za, Zb) for |S_O2|^2 / |S_O1|^2 = k2 with a matched Σ port."""
    if abs(k2 - 1) < 1e-12:
        return math.sqrt(2) * z0, math.sqrt(2) * z0
    from scipy.optimize import fsolve

    def resid(x):
        s = ring_s(z0, *np.exp(x))[0]
        return [abs(s[0, 0]) * 10, math.log(abs(s[2, 0]) ** 2 / abs(s[1, 0]) ** 2) - math.log(k2)]
    x = fsolve(resid, np.log([math.sqrt(2) * z0] * 2), xtol=1e-12)
    if max(abs(v) for v in resid(x)) > 1e-6:
        raise CouplerError(f"rat-race: no ring impedances for the split {10 * math.log10(k2):+.2f} dB")
    return float(math.exp(x[0])), float(math.exp(x[1]))


def ratrace_block(ph: Phys, k2: float, tag: str, iso_load: bool = True, east: bool = False) -> Block:
    """Rectangular ring travelled clockwise from Σ (left side, input from -x): up, corner, top to O1
    (feed up), 3 lambda/4 along the top, down the right side and back along the bottom to Δ (feed
    down), lambda/4 to O2 (feed down), lambda/4 along the bottom, corner, up to Σ.
    east: the output feeds turn to +x (tree blocks)."""
    sp = ph.spec
    za, zb = ratrace_values(sp.z0, k2)
    w0, wa, wb = ph.w0, ph.w(za), ph.w(zb)
    R = ph.radius(max(wa, wb))
    ca, cb = ph.curve(wa, R), ph.curve(wb, R)
    ts = ph.tee(wb, wa, w0)                  # Σ: pin1 from O2-Σ (Zb), pin2 to Σ-O1 (Za)
    t1 = ph.tee(wa, wb, w0)                  # O1: Za -> Zb
    td = ph.tee(wb, wa, w0)                  # Δ: Zb -> Za
    t2 = ph.tee(wa, wb, w0)                  # O2: Za -> Zb
    s1 = ph.straight(HALF_PI - ts[1] - t1[0] - ca, wa)          # Σ-O1: up + top
    s2 = ph.straight(3 * HALF_PI - t1[1] - td[0] - 2 * cb, wb)  # O1-Δ: top, right side, bottom
    s3 = ph.straight(HALF_PI - td[1] - t2[0], wa)               # Δ-O2: bottom
    s4 = ph.straight(HALF_PI - t2[1] - ts[0] - cb, wb)          # O2-Σ: bottom + up
    what = f"rat-race {tag}".strip()
    _check_positive(what, sigma_o1=s1, o1_delta=s2, delta_o2=s3, o2_sigma=s4)
    up = min(s1, s4) / 2

    lr, pw = ph.resistor()
    load_len = (w0 + lr + max(pw, 1.5 * float(sp.opt("via_d", 0.4e-3)))) if iso_load else sp.feed

    def out(o, sg):
        """Output feed: O1 points up (sg=+1), O2 down; east turns it to +x (O2 below the Δ load)."""
        if not east:
            return [label(o)]
        lead = w0 if sg > 0 else load_len + w0
        return [mlin(w0, lead), curve(w0, -90 * sg, ph.radius(w0)), label(o)]

    def make(x):
        t1_, r_ = x
        t2_ = s2 - t1_ - r_
        parts = {"neg": min(t1_, r_, t2_, s1 - up, s4 - up)}
        iso = ph.load(w0) if iso_load else [label(f"{tag}ISO")]
        ring = [mlin(wa, up), curve(wa, -90, R), mlin(wa, s1 - up),
                tee(wa, wb, w0, hang={"3": out(f"{tag}O1", 1)}),
                mlin(wb, t1_, True), curve(wb, -90, R), mlin(wb, r_, True), curve(wb, -90, R), mlin(wb, t2_, True),
                tee(wb, wa, w0, hang={"3": iso}),
                mlin(wa, s3),
                tee(wa, wb, w0, hang={"3": out(f"{tag}O2", -1)}),
                mlin(wb, s4 - up), curve(wb, -90, R), mlin(wb, up)]
        parts.update(sa=ring[0], sb=ring[4], iso=iso)
        sigma = tee(wb, wa, w0, pin_in="3", pin_out="2", hang={"1": [label(f"{tag}RING")]})
        return [Row(("label", f"{tag}IN"), [sigma] + ring, ("label", f"{tag}RING"))], parts

    # first guess: right side as tall as the left, top longer than the bottom by the Δ-O2 arm
    r0 = 2 * up + w0
    t10 = (s2 - r0 + s3 + w0) / 2
    labels = [f"{tag}IN", f"{tag}O1", f"{tag}O2"] + ([f"{tag}ISO"] if not iso_load else [])
    x = ph.solve(make, [t10, r0], labels, None, what)
    rows, parts = make(x)
    _check_positive(what, ring=parts["neg"])
    for r in rows:
        r.parts = _prune(r.parts)
    ph.row(None, f"{tag} ring Σ-O1, Δ-O2".strip(), f"Z={za:.2f} Ω, 90°", wa)
    ph.row(None, f"{tag} ring O1-Δ, O2-Σ".strip(), f"Z={zb:.2f} Ω, 270° / 90°", wb)
    if iso_load:
        ph.row(parts["iso"][2], f"{tag} Δ-port load".strip(), f"R={sp.z0:g} Ω, {ph.pkg}")
    return Block(rows, {"za": za, "zb": zb}, not iso_load)


def ratrace_ideal(sp, elec, tag, iso_load=True) -> list[Row]:
    f0, za, zb = sp.f0, elec["za"], elec["zb"]
    s, o1, o2, d = f"{tag}IN", f"{tag}O1", f"{tag}O2", f"{tag}iISO"
    rows = [Row(("label", s), [tlin(za, HALF_PI, f0)], ("label", o1)),
            Row(("label", o1), [tlin(zb, 3 * HALF_PI, f0)], ("label", d)),
            Row(("label", d), [tlin(za, HALF_PI, f0)], ("label", o2)),
            Row(("label", o2), [tlin(zb, HALF_PI, f0)], ("label", s))]
    rows.append(_ideal_iso(sp, d, iso_load, tag))
    return rows


IDEAL = {"wilkinson": wilkinson_ideal, "branchline": branchline_ideal, "ratrace": ratrace_ideal}


def _block(ph: Phys, kind: str, k2: float, tag: str, iso_load: bool, east: bool) -> Block:
    if kind == "ratrace":
        return ratrace_block(ph, k2, tag, iso_load, east)
    if kind == "branchline":
        return branchline_block(ph, k2, tag, iso_load)
    return tuned_wilkinson_block(ph, k2, tag)


def _centre(f: np.ndarray, s: np.ndarray, f0: float, hw: float) -> float:
    """Frequency scale sh such that the window f0 sh (1 +- hw) minimises the maximum of
    |S11|^2 + |S23|^2 (input match and isolation of a 3-port divider)."""
    from scipy.optimize import minimize_scalar
    m = np.abs(s[:, 0, 0]) ** 2 + np.abs(s[:, 1, 2]) ** 2
    x = np.linspace(-hw, hw, 81)

    def cost(sh):                              # minimax: worst point of the window
        return float(np.max(np.interp(f0 * sh * (1 + x), f, m)))
    return float(minimize_scalar(cost, bounds=(0.9, 1.1), method="bounded", options={"xatol": 1e-5}).x)


def tuned_wilkinson_block(ph: Phys, k2: float, tag: str) -> Block:
    """Wilkinson block with the quarter-wave phase factor kq tuned on the GEM model (user decision
    D26): the closed form sets each arm to 90° between the tee reference planes, which ignores the
    junction susceptances and the resistor pads; kq is scaled until input match and isolation of the
    block alone (ports on its labels) are centred at f0 (minimax over f0 +- 5 %). Single section only:
    multi-section designs are broadband and stay closed form."""
    sp = ph.spec
    if sp.sections > 1:                        # broadband: the closed form is centred (worst in-band point
        return wilkinson_block(ph, k2, tag)    # is the ripple peak at f0, insensitive to kq)
    hw = 0.05
    f = sp.f0 * np.linspace(1 - hw - 0.15, 1 + hw + 0.15, 241)
    labels = [f"{tag}IN", f"{tag}O1", f"{tag}O2"]
    n_rows, n_diags = len(ph.rows), len(ph.diags)
    key = round(k2, 9)

    def build(kq):
        del ph.rows[n_rows:]
        del ph.diags[n_diags:]
        ph.kq = kq
        try:
            return wilkinson_block(ph, k2, tag)
        finally:
            ph.kq = 1.0

    def shift(kq):
        blk = build(kq)
        g = ph.probe(blk.rows, labels)
        number(g)
        b = Board("tune", "tune", ph.sub.kind, _subval(ph.sub), "Start=10MHz, Stop=20MHz, Step=10MHz",
                  ports={k: sp.z0 for k in (1, 2, 3)})
        return _centre(f, _simulate(g, b, f, "hammerstad"), sp.f0, hw) - 1.0, blk
    if key in ph.kq_cache:
        return build(ph.kq_cache[key])
    k0, (e0, blk) = 1.0, shift(1.0)
    best = (abs(e0), k0, blk)
    k1 = k0 * (1 + e0)
    stopped = ""
    for _ in range(6):
        if abs(e0) < 2e-4:
            break
        try:
            e1, blk = shift(k1)
        except CouplerError as e:              # arms too short / do not close at this kq
            stopped = str(e)
            break
        if abs(e1) < best[0]:
            best = (abs(e1), k1, blk)
        if abs(e1) < 2e-4 or e1 == e0:
            break
        k0, k1, e0 = k1, k1 - e1 * (k1 - k0) / (e1 - e0), e1
    _, kq, _ = best
    blk = build(kq)                            # rebuild: rows / diags of the chosen kq only
    ph.kq_cache[key] = kq
    if stopped:
        ph.diags.append(warning(None, f"Wilkinson {tag.rstrip('_')} arm tuning stopped at x{kq:.4f}: {stopped}"))
    ph.diags.append(info(None, f"Wilkinson {tag.rstrip('_')} arms tuned on the GEM model: quarter-wave phase "
                               f"x{kq:.4f} (match and isolation centred at f0)".replace("  ", " ")))
    return blk


# ---- coupled-line coupler -----------------------------------------------------------------------

def coupled_coefficients(c0: float, n: int) -> list[float]:
    """Section voltage couplings (symmetric, n odd) of a maximally flat coupler with mid-band coupling
    c0 (Pozar §7.6): C(theta) = 2 sin(theta) [C1 cos((n-1) theta) + ... + C_M / 2], M = (n+1)/2;
    C(pi/2) = c0 and the even derivatives up to order n-1 vanish at pi/2."""
    if n == 1:
        return [c0]
    m = (n + 1) // 2

    def col(j, d):
        # d-th derivative at pi/2 of the j-th term: 2 sin(t) cos(k t) = sin((k+1) t) - sin((k-1) t)
        k = n - 1 - 2 * j
        fac = 1.0 if j < m - 1 else 0.5
        v = 0.0
        for kk, sg in ((k + 1, 1), (k - 1, -1)):
            v += sg * kk ** d * math.sin(kk * HALF_PI + d * HALF_PI)
        return fac * v
    a = np.array([[col(j, 2 * i) for j in range(m)] for i in range(m)])
    b = np.zeros(m)
    b[0] = c0
    cs = np.linalg.solve(a, b)
    return [float(v) for v in list(cs) + list(cs[:-1][::-1])]


def coupled_ideal_fn(z0: float, secs: list[tuple[float, float]], f0: float):
    """f -> S (ports 1 in, 2 through, 3 coupled, 4 isolated) of ideal TEM coupled sections."""
    def fn(f):
        th = HALF_PI * np.asarray(f, float) / f0
        modes = []
        for idx in (0, 1):
            a = np.ones(len(th), complex)
            b = np.zeros(len(th), complex)
            c = np.zeros(len(th), complex)
            d = np.ones(len(th), complex)
            for zz in secs:
                z = zz[idx]
                ct, st = np.cos(th), np.sin(th)
                a, b, c, d = (a * ct + b * 1j * st / z, a * 1j * z * st + b * ct,
                              c * ct + d * 1j * st / z, c * 1j * z * st + d * ct)
            den = a + b / z0 + c * z0 + d
            modes.append(((a + b / z0 - c * z0 - d) / den, 2 / den))
        (ge, te), (go, to) = modes
        s11, s21, s31, s41 = (ge + go) / 2, (te + to) / 2, (ge - go) / 2, (te - to) / 2
        out = np.zeros((len(th), 4, 4), complex)
        # line A: ports 1-2, line B: 3 (next to 1) - 4 (next to 2)
        perm = {0: (0, 1, 2, 3), 1: (1, 0, 3, 2), 2: (2, 3, 0, 1), 3: (3, 2, 1, 0)}
        for j, p in perm.items():
            for i, val in zip(p, (s11, s21, s31, s41)):
                out[:, i, j] = val
        return out
    return fn


def _mode_betas(w, s, sub, f0):
    _, _, ee, eo = ms.coupled(w, s, sub, f0)
    k0 = 2 * math.pi * f0 / 299_792_458.0
    return k0 * math.sqrt(ee), k0 * math.sqrt(eo)


def coupled_design(ph: Phys, kz: float = 1.0) -> tuple[list[Row], dict]:
    """Coupled-line backward coupler: P1 in, P2 through (line A), P3 coupled, P4 isolated (line B,
    leaving downwards). One section may carry compensation capacitors between the line ends
    (odd-mode loading: the loaded odd mode gets the even-mode electrical length at f0)."""
    sp = ph.spec
    c0 = 10 ** (-sp.coupling_db / 20)
    n = sp.sections
    if n not in (1, 3, 5):
        raise CouplerError("coupled-line coupler: 1, 3 or 5 sections")
    cs = coupled_coefficients(c0, n)
    if max(cs) >= 0.95 or min(cs) <= 0:
        raise CouplerError("coupling not realisable with this number of sections")
    f0, z0 = sp.f0, sp.z0
    comp = bool(int(sp.opt("comp", 1))) and n == 1
    cpkg = str(sp.opt("cpkg", "0603"))
    if comp and cpkg not in FOOTPRINTS["C"]:
        raise CouplerError(f"capacitor package '{cpkg}' (use {', '.join(FOOTPRINTS['C'])})")
    secs = [(z0 * math.sqrt((1 + c) / (1 - c)), z0 * math.sqrt((1 - c) / (1 + c))) for c in cs]
    geo = []
    cap = None
    for i, (ze, zo) in enumerate(secs):
        what = f"section {i + 1}: " if n > 1 else ""
        w, s = ms.coupled_ws(ze, zo, ph.sub, f0, what)
        if comp:
            # the capacitor tees sit (w + g) before the section on both lines: the section is shortened
            # by that electrical length so the whole coupled structure is 90 deg (even mode) at f0.
            # Odd mode with end capacitors C (2C to the virtual ground) = a line Z_eq, theta_eq:
            # cos(theta_eq) = cos(theta_o) - B Zo sin(theta_o), Z_eq = Zo sin(theta_o) / sin(theta_eq);
            # theta_eq = theta_e (section) -> line Zo = Z0o sin(theta_e) / sin(theta_o)
            for _ in range(6):
                be, bo = _mode_betas(w, s, ph.sub, f0)
                th_e = HALF_PI - 2 * _cap_extra(ph, w, s, cpkg)
                th_o = bo / be * th_e
                w, s = ms.coupled_ws(ze, kz * zo * math.sin(th_e) / math.sin(th_o), ph.sub, f0, what)
            be, bo = _mode_betas(w, s, ph.sub, f0)
            th_e = HALF_PI - 2 * _cap_extra(ph, w, s, cpkg)
            th_o = bo / be * th_e
            zo_l = ms.coupled(w, s, ph.sub, f0)[1]
            cap = (math.cos(th_o) - math.cos(th_e)) / (zo_l * math.sin(th_o)) / (2 * 2 * math.pi * f0)
            length = th_e / be
        else:
            length = HALF_PI / ms.coupled_beta(w, s, ph.sub, f0)
        geo.append((round(w, 6), round(s, 6), length))     # 1 um: the step offsets stay exact

    def build(x):
        yA = [(g[0] + g[1]) / 2 for g in geo]
        yB = [-(g[0] + g[1]) / 2 for g in geo]
        ends = _coupled_ends(ph, geo, x, cap, cpkg)
        chain = list(ends["la"])
        mcl = []
        for i, (w, s, length) in enumerate(geo):
            hang = {"4": ends["lb"] if i == 0 else [label(f"CB{i}")]}
            if i == n - 1:
                hang["3"] = ends["rb"]
            else:
                hang["3"] = [step(w, geo[i + 1][0], yB[i + 1] - yB[i]), label(f"CB{i + 1}")]
            p = Part("MCLIN", {"W": w, "S": s, "L": length}, hang=hang)
            mcl.append(p)
            chain.append(p)
            if i < n - 1:
                chain.append(step(w, geo[i + 1][0], yA[i + 1] - yA[i]))
        chain += ends["ra"]
        return [Row(("label", "IN"), chain, ("label", "O1"))], {"mcl": mcl, **ends}

    x = None
    if comp:
        x = ph.solve(build, _cap_guess(ph, geo, cpkg), ["IN", "O1", "O2", "ISO"], None, "compensation capacitors")
    rows, parts = build(x)
    _check_positive("compensation capacitors", **parts["neg"])
    for r in rows:
        r.parts = _prune(r.parts)
    for i, p in enumerate(parts["mcl"]):
        ph.row(p, f"section {i + 1}" + (f" ({20 * math.log10(cs[i]):.2f} dB)" if n > 1 else ""),
               f"Z0e={secs[i][0]:.2f} Ω, Z0o={secs[i][1]:.2f} Ω, 90°")
    return rows, {"secs": secs, "cap": cap, "caps": parts.get("caps", []), "cpkg": cpkg}


def _cap_geometry(ph: Phys, geo, cpkg):
    """Compensation-capacitor geometry: tee A one line width before the coupled section, line B
    jogs down with square bends so that tee B sits under tee A."""
    w, s = geo[0][0], geo[0][1]
    pitch, pl, pwc = FOOTPRINTS["C"][cpkg]
    lc, pwc = (pitch + pl) * 1e-3, pwc * 1e-3
    base = w + s                        # tee-A branch pin to tee-B branch pin without a jog
    h = max(0.0, lc - base + 0.2e-3)
    g = max(s, 0.2e-3)                  # clearance between the capacitor and the bend
    return w, lc, pwc, h, base, g


def _cap_extra(ph: Phys, w: float, s: float, cpkg: str) -> float:
    """Electrical length [rad] from a capacitor tee's centre to the coupled section (line A)."""
    _, _, pwc = FOOTPRINTS["C"][cpkg]
    g = max(s, 0.2e-3)
    return ph.beta(w) * (w + g) + ph.tee(w, w, pwc * 1e-3)[1]


def _cap_guess(ph, geo, cpkg):
    w, lc, pwc, h, base, g = _cap_geometry(ph, geo, cpkg)
    return [base + h - lc, base + h - lc]


def _coupled_ends(ph: Phys, geo, x, cap, cpkg):
    """Ends of the coupled section. Line A: steps to the feeds. Line B: curves away (down) to the
    coupled / isolated ports. With compensation (x = pad-width line length per end, solved so the
    loop closes): a tee on line A one width before the section and a tee on line B after a
    square-bend jog down, joined by the chip capacitor and the pad-width line."""
    w0 = ph.w0
    wl, wr = geo[0][0], geo[-1][0]
    if cap is None:
        Rl, Rr = ph.radius(wl), ph.radius(wr)
        return {"la": [step(w0, wl)], "ra": [step(wr, w0)],
                "lb": [curve(wl, 90, Rl), mlin(wl, w0), step(wl, w0), label("O2")],
                "rb": [curve(wr, -90, Rr), mlin(wr, w0), step(wr, w0), label("ISO")], "neg": {}}
    w, lc, pwc, h, base, g = _cap_geometry(ph, geo, cpkg)
    R = ph.radius(w)
    out: dict = {"neg": {}, "caps": []}
    cval = f"{cap * 1e12:.4g}p"
    for i, side in enumerate(("L", "R")):
        ls = x[i]
        name = f"CC{side}"
        c = Part("C", {"_value": cval, "Pkg": cpkg})
        out["caps"].append(c)
        out["neg"][f"ls{side}"] = ls
        ta = tee(w, w, pwc, flip=1, hang={"3": [c, mlin(pwc, ls, True), label(name)]})
        turn = 90 if side == "L" else -90       # line B leaves heading -x (left) / +x (right)
        tb = tee(w, w, pwc, flip=1 if side == "L" else 0, hang={"3": [label(name)]})
        bend = [Part("MBEND", {"W": w, "Angle": float(turn)}), mlin(w, h, True),
                Part("MBEND", {"W": w, "Angle": float(-turn)}), mlin(w, g)]
        bpath = bend + [tb, mlin(w, w), curve(w, turn, R), mlin(w, w0), step(w, w0),
                        label("O2" if side == "L" else "ISO")]
        if side == "L":
            out["la"], out["lb"] = [step(w0, w), ta, mlin(w, w + g)], bpath
        else:
            out["ra"], out["rb"] = [mlin(w, w + g), ta, step(w, w0)], bpath
    return out


def tune_compensation(d: "CouplerDesign", caps: list[Part], c0: float) -> float:
    """Capacitor value maximising the directivity at f0 in the GEM model (1-D, log scale)."""
    from scipy.optimize import minimize_scalar
    f = np.array([d.spec.f0 * 0.999, d.spec.f0, d.spec.f0 * 1.001])

    def iso(lc):
        for c in caps:
            c.params["_value"] = f"{math.exp(lc) * 1e12:.6g}p"
        s = d.gem_response(f)
        return float(np.mean(np.abs(s[:, 3, 0]) ** 2))
    r = minimize_scalar(iso, bounds=(math.log(c0 / 4), math.log(c0 * 4)), method="bounded",
                        options={"xatol": 1e-3})
    c = math.exp(r.x)
    for p in caps:
        p.params["_value"] = f"{c * 1e12:.4g}p"
    return c


def tune_coupled(d: "CouplerDesign", attempt: Callable, cinfo: dict):
    """Compensated coupler: the capacitor value (directivity) and the odd-mode impedance target kz
    (coupling at f0) tuned on the GEM model - the junctions that carry the capacitors are close to
    but not at the line ends. Secant on log(kz), C re-tuned at every step."""
    target = -d.spec.coupling_db

    def run(kz):
        graph, ci = attempt(kz)
        d.graph = graph
        ci["c_tuned"] = tune_compensation(d, ci["caps"], ci["cap"])
        s = d.gem_response(np.array([d.spec.f0]))
        return float(db(s[0, 2, 0])) - target, graph, ci
    k0, k1 = 1.0, 0.97
    e0, g, ci = run(k0)
    best = (abs(e0), g, ci)
    for _ in range(5):
        if abs(e0) < 0.02:
            break
        e1, g, ci = run(k1)
        if abs(e1) < best[0]:
            best = (abs(e1), g, ci)
        if abs(e1) < 0.02 or e1 == e0:
            break
        k0, k1, e0 = k1, math.exp(math.log(k1) - e1 * (math.log(k1) - math.log(k0)) / (e1 - e0)), e1
    return best[1], best[2]


# ---- 1-to-N ---------------------------------------------------------------------------------

def star_wilkinson(ph: Phys) -> tuple[list[Row], list[Row]]:
    """Single-stage N-way Wilkinson, equal split: N lambda/4 arms Z0 sqrt(N), star resistors Z0 to a
    common node. Not planar (N+1-line junction, resistor star): ideal TLIN arms and resistors
    without footprint, circuit simulation only."""
    sp = ph.spec
    n, z0, f0 = sp.n, sp.z0, sp.f0
    if sp.weights and len(set(sp.weights)) > 1:
        raise CouplerError("single-stage N-way Wilkinson: equal split only (use the tree for weights)")
    za = z0 * math.sqrt(n)
    rows = [Row(("port", 1), [tlin(z0, HALF_PI, f0)], ("label", "J"))]     # ports need a single pin
    for k in range(n):
        arm = tlin(za, HALF_PI, f0)
        rows.append(Row(("label", "J"), [arm], ("label", f"O{k + 1}")))
        rows.append(Row(("label", f"O{k + 1}"), [Part("R", {"_value": f"{z0:g}", "Pkg": "none"})], ("label", "STAR")))
        rows.append(Row(("label", f"O{k + 1}"), [tlin(z0, HALF_PI, f0)], ("port", k + 2)))
        if k == 0:
            ph.row(arm, f"{n} arms", f"Z={za:.2f} Ω, 90° (ideal lines)")
            ph.row(rows[0].parts[0], "port feeds", f"Z={z0:g} Ω, 90° (ideal lines, all ports)")
    ph.row(None, f"{n} star resistors", f"R={z0:g} Ω to a common node")
    ph.diags.append(warning(None, "single-stage N-way Wilkinson: the star resistors and the (N+1)-line "
                                  "junction are not planar - ideal circuit only, no layout / EM; use the tree "
                                  "style for a board"))
    return rows, rows


@dataclass
class TNode:
    weights: list[float]
    ports: list[int]
    children: list["TNode"] = field(default_factory=list)


def split_tree(weights: list[float], ports: list[int]) -> TNode:
    """Binary split with the power halves as equal as possible (equal weights, N=2^m: balanced)."""
    node = TNode(weights, ports)
    if len(weights) > 1:
        tot = sum(weights)
        k = min(range(1, len(weights)),
                key=lambda i: (round(abs(sum(weights[:i]) - tot / 2), 12), abs(2 * i - len(weights))))
        node.children = [split_tree(weights[:k], ports[:k]), split_tree(weights[k:], ports[k:])]
    return node


def _bumps(w: float, extra: float) -> tuple[int, float]:
    """(count, height) of the delay bumps adding `extra` path length to a +x line."""
    hmax = 4 * w
    nb = max(1, math.ceil(extra / (2 * hmax)))
    return nb, extra / (2 * nb)


def _bump_parts(w: float, nb: int, h: float) -> list[Part]:
    """nb upward U-bumps of height h (mitred bends), legs 2w apart, 2w straight between bumps."""
    out: list[Part] = []
    for _ in range(nb):
        out += [Part("MBEND", {"W": w, "Angle": 90.0, "Miter": MITER}), mlin(w, h, True),
                Part("MBEND", {"W": w, "Angle": -90.0, "Miter": MITER}), mlin(w, 2 * w),
                Part("MBEND", {"W": w, "Angle": -90.0, "Miter": MITER}), mlin(w, h, True),
                Part("MBEND", {"W": w, "Angle": 90.0, "Miter": MITER}), mlin(w, 2 * w)]
    return out


def tree_design(ph: Phys, delay: dict[int, float] | None = None) -> tuple[list[Row], list[Row], dict[int, Part]]:
    """Corporate tree of 2-way blocks (outputs towards +x); output lines jog apart so the subtrees
    clear each other, all outputs end at a common x. delay: extra path length per output port,
    realised as upward bumps in its output line (room reserved in the tree)."""
    sp = ph.spec
    delay = delay or {}
    kind = sp.kind
    root = split_tree(sp.powers(), list(range(2, sp.n + 2)))
    w0 = ph.w0
    R = ph.radius(w0)
    gap = float(sp.opt("gap", max(3 * ph.sub.h, 2 * w0)))
    count = iter(range(1, 1000))

    def build(node: TNode) -> dict:
        if len(node.weights) == 1:
            p = node.ports[0]
            if delay.get(p, 0.0) > 1e-5:
                nb, h = _bumps(w0, delay[p])
                return {"leaf": True, "port": p, "up": 1.5 * w0 + h, "down": w0 / 2, "width": nb * 6 * w0,
                        "bump": (nb, h)}
            return {"leaf": True, "port": p, "up": w0 / 2, "down": w0 / 2, "width": 0.0}
        top, bot = node.children
        k2 = sum(bot.weights) / sum(top.weights)
        tag = f"S{next(count)}_"
        blk = _block(ph, kind, k2, tag, True, True)
        lay, _ = ph.place(blk.rows, [f"{tag}IN", f"{tag}O1", f"{tag}O2"])
        pf = {p.number: p.frame for p in lay.ports}
        outs = [(pf[2].x, pf[2].y), (pf[3].x, pf[3].y)]
        bx = lay.bbox
        ct, cb = build(top), build(bot)
        need = (ct["down"] + cb["up"] + gap - (outs[0][1] - outs[1][1])) / 2
        J = 0.0 if need <= 0 else max(need, 2 * R)
        x_child = max(bx[2], max(o[0] for o in outs)) + w0 + (2 * R if J > 0 else 0.0)
        return {"leaf": False, "tag": tag, "blk": blk, "outs": outs, "J": J, "x_child": x_child,
                "kids": (ct, cb),
                "up": max(bx[3], outs[0][1] + J + ct["up"]), "down": max(-bx[1], -(outs[1][1] - J) + cb["down"]),
                "width": max(bx[2], x_child + max(ct["width"], cb["width"]))}
    geo = build(root)
    x_end = geo["width"] + w0
    rows: list[Row] = [Row(("port", 1), [mlin(w0, sp.feed)] if sp.feed > 0 else [], ("label", "TIN"))]
    ideal: list[Row] = [Row(("port", 1), [], ("label", "TIN"))]
    leaves: dict[int, Part] = {}

    def emit(g, x_in, start):
        if g["leaf"]:
            if "bump" in g:
                nb, h = g["bump"]
                parts = [mlin(w0, w0)] + _bump_parts(w0, nb, h)
                leaf = mlin(w0, x_end - x_in + sp.feed - w0 - nb * 6 * w0)
                parts.append(leaf)
            else:
                leaf = mlin(w0, x_end - x_in + sp.feed)
                parts = [leaf]
            leaves[g["port"]] = leaf
            rows.append(Row(("label", start), parts, ("port", g["port"])))
            ideal.append(Row(("label", start), [], ("port", g["port"])))
            return
        tag = g["tag"]
        rows.append(Row(("label", start), [], ("label", f"{tag}IN")))
        ideal.append(Row(("label", start), [], ("label", f"{tag}IN")))
        rows.extend(g["blk"].rows)
        ideal.extend(IDEAL[kind](sp, g["blk"].elec, tag, True))
        for i, (child, sg) in enumerate(zip(g["kids"], (1, -1))):
            ox = g["outs"][i][0]
            tail = g["x_child"] - ox - w0 - (2 * R if g["J"] > 0 else 0.0)
            nxt = f"{tag}C{i + 1}"
            rows.append(Row(("label", f"{tag}O{i + 1}"), _jog(w0, sg, g["J"], R, lead=w0, tail=tail),
                            ("label", nxt)))
            ideal.append(Row(("label", f"{tag}O{i + 1}"), [], ("label", nxt)))
            emit(child, x_in + g["x_child"], nxt)
    emit(geo, 0.0, "TIN")
    return rows, ideal, leaves


# ---- top level --------------------------------------------------------------------------------

ALIASES = {"rat": "ratrace", "hybridring": "ratrace", "ring": "ratrace", "branch": "branchline",
           "quadrature": "branchline", "coupledline": "coupled", "coupledlines": "coupled",
           "directional": "coupled", "wilk": "wilkinson"}


def canonical_kind(kind: str) -> str:
    k = kind.strip().lower().replace("-", "").replace(" ", "").replace("_", "")
    k = ALIASES.get(k, k)
    if k not in KINDS:
        raise CouplerError(f"unknown coupler type '{kind}' (use {', '.join(KINDS)})")
    return k


def synthesize(spec: CouplerSpec, sub: Substrate) -> CouplerDesign:
    diags: list[Diagnostic] = []
    ports: dict[int, str] = {1: "input"}
    planar, outputs, isolated = True, [], []
    title = "Coupler"
    graph, ideal = Chains([]), Chains([])
    ph = None
    cinfo: dict = {}
    leaves: dict[int, Part] = {}
    try:
        spec.kind = canonical_kind(spec.kind)
        kind = spec.kind
        title = KINDS[kind] + (f", 1:{spec.n}" if spec.n > 2 else "")
        if spec.n < 2:
            raise CouplerError("need at least 2 outputs")
        if not 1 <= spec.sections <= 5:
            raise CouplerError("sections: 1..5")
        if spec.sections > 1 and kind in ("branchline", "ratrace"):
            raise CouplerError(f"{KINDS[kind]}: single section only")
        if kind == "wilkinson" and spec.sections > 4:
            raise CouplerError("Wilkinson: 1..4 sections")
        ph = Phys(spec, sub)
        diags = ph.diags
        def feed():
            return [mlin(ph.w0, spec.feed)] if spec.feed > 0 else []
        pw = spec.powers()
        if kind == "coupled":
            if spec.n != 2:
                raise CouplerError("coupled-line coupler: 2 outputs (through and coupled) only")
            ports.update({2: "through", 3: "coupled", 4: "isolated"})
            outputs, isolated = [2, 3], [4]

            def attempt(kz):
                ph.rows = []
                rows, ci = coupled_design(ph, kz)
                rows += [Row(("port", 1), feed(), ("label", "IN")), Row(("label", "O1"), feed(), ("port", 2)),
                         Row(("label", "O2"), feed(), ("port", 3)), Row(("label", "ISO"), feed(), ("port", 4))]
                return Chains(rows), ci
            graph, cinfo = attempt(1.0)
            ideal = coupled_ideal_fn(spec.z0, cinfo["secs"], spec.f0)
            if cinfo["cap"] is not None:
                graph, cinfo = tune_coupled(CouplerDesign(spec, sub, graph, ideal, ports, [], [], title, True,
                                                          outputs, isolated), attempt, cinfo)
            if spec.sections > 1 and int(spec.opt("comp", 1)):
                diags.append(info(None, "compensation capacitors are applied to a single section only"))
        elif spec.n == 2:
            iso_load = str(spec.opt("isolated", "port")) == "load"
            blk = _block(ph, kind, pw[1] / pw[0], "", iso_load, False)
            gap = float(spec.opt("gap", max(3 * sub.h, 2 * ph.w0)))
            rows = list(blk.rows) + [Row(("port", 1), feed(), ("label", "IN"))]
            irows = IDEAL[kind](spec, blk.elec, "", iso_load) + [Row(("port", 1), [], ("label", "IN"))]
            if kind == "wilkinson":
                lay, _ = ph.place(blk.rows, ["IN", "O1", "O2"])
                pf = {p.number: p.frame for p in lay.ports}
                J = max(0.0, (ph.w0 + gap - (pf[2].y - pf[3].y)) / 2)
                for i, sg in ((0, 1), (1, -1)):
                    rows.append(Row(("label", f"O{i + 1}"),
                                    _jog(ph.w0, sg, J, ph.radius(ph.w0), ph.w0, spec.feed), ("port", i + 2)))
            else:
                rows += [Row(("label", "O1"), feed(), ("port", 2)), Row(("label", "O2"), feed(), ("port", 3))]
            irows += [Row(("label", "O1"), [], ("port", 2)), Row(("label", "O2"), [], ("port", 3))]
            if blk.iso:
                rows.append(Row(("label", "ISO"), feed(), ("port", 4)))
                irows.append(Row(("label", "ISO"), [], ("port", 4)))
            graph, ideal = Chains(rows), Chains(irows)
            names = {"wilkinson": ("output 1", "output 2", ""),
                     "branchline": ("through (-90°)", "coupled (-180°)", "isolated"),
                     "ratrace": ("output 1 (Σ, in phase)", "output 2 (Σ, in phase)", "Δ (isolated)")}[kind]
            ports.update({2: names[0], 3: names[1]})
            outputs = [2, 3]
            if blk.iso:
                ports[4] = names[2]
                isolated = [4]
        else:
            style = str(spec.opt("style", "tree"))
            if kind == "wilkinson" and style == "star":
                rows, irows = star_wilkinson(ph)
                planar = False
            elif kind in TREE_KINDS:
                rows, irows, leaves = tree_design(ph)
                if int(spec.opt("equalize", 1)):
                    rows, irows, leaves = equalized_tree(ph, rows, irows, leaves,
                                                         {k: "" for k in range(1, spec.n + 2)}, title)
                if kind != "wilkinson":
                    diags.append(info(None, f"{KINDS[kind]} tree: isolated ports terminated on the board"))
            else:
                raise CouplerError(f"{KINDS[kind]}: 2 outputs only")
            graph, ideal = Chains(rows), Chains(irows)
            for k in range(spec.n):
                ports[k + 2] = f"output {k + 1} ({10 * math.log10(pw[k]):.2f} dB)"
            outputs = list(range(2, spec.n + 2))
    except (CouplerError, ms.SynthError) as e:
        diags.append(error(None, str(e)))
        graph, ideal = Chains([]), Chains([])
    diags = [x for i, x in enumerate(diags) if str(x) not in map(str, diags[:i])]     # rebuilt blocks repeat notes
    d = CouplerDesign(spec, sub, graph, ideal, ports, [], diags, title, planar, outputs, isolated)
    if d.ok and ph is not None:
        if cinfo.get("cap") is not None:
            ph.row(cinfo["caps"][0], "compensation capacitors (both ends)",
                   f"C={cinfo['c_tuned'] * 1e12:.3f} pF (closed form {cinfo['cap'] * 1e12:.3f} pF; C and gap tuned "
                   f"in the GEM model: directivity, coupling), {cinfo['cpkg']}")
        merge_rows(graph)
        number(graph)
        d.rows = [TableRow(p.ref if p else "", role, el, *_dims(p, w)) for p, role, el, w in ph.rows]
        if d.planar:
            _ports_outside(d)
            _layout_check(d)
    return d


def equalized_tree(ph: Phys, rows, irows, leaves, ports, title):
    """Equal output phases at f0 (GEM model): delay bumps in the output lines of the outputs that lead
    (modulo 360°), refined twice on the GEM model; all outputs still end at one x (EM ports)."""
    sp = ph.spec
    b = ph.beta(ph.w0)
    delay: dict[int, float] = {}
    n_rows, n_diags = len(ph.rows), len(ph.diags)
    for it in range(4):
        d = CouplerDesign(sp, ph.sub, Chains(rows), None, ports, [], [], title)
        s = d.gem_response(np.array([sp.f0]))[0]
        lag = {p: -np.angle(s[p - 1, 0]) for p in leaves}
        ref = max(lag.values())
        res = {p: (ref - lag[p] + math.pi) % (2 * math.pi) - math.pi for p in leaves}   # wrapped, rad
        if max(abs(v) for v in res.values()) < math.radians(0.3):
            break
        if it == 0:                                  # only delay can be added: 0..360° behind the most lagging
            res = {p: (ref - lag[p]) % (2 * math.pi) for p in leaves}
            res = {p: 0.0 if v > 2 * math.pi - math.radians(0.3) else v for p, v in res.items()}
        new = {p: delay.get(p, 0.0) + res[p] / b for p in leaves}
        base = min(new.values())                     # a common delay on every output is not needed
        delay = {p: v - base for p, v in new.items()}
        del ph.rows[n_rows:]
        del ph.diags[n_diags:]
        rows, irows, leaves = tree_design(ph, delay)
    added = [f"P{p} +{v * 1e3:.2f} mm" for p, v in sorted(delay.items()) if v > 1e-5]
    if added:
        ph.diags.append(info(None, "output phases equalised at f0 (GEM model) with delay bumps: " + ", ".join(added)))
    return rows, irows, leaves


def merge_rows(c: Chains) -> Chains:
    """Join a row ending in label X with the row starting at X when X is used nowhere else (fewer
    net labels in the schematic; same netlist)."""
    def uses(name):
        n = 0
        for r in c.rows:
            n += (r.start == ("label", name)) + (r.end == ("label", name))
            for p in _walk_all(r.parts):
                n += p.etype == "LABEL" and p.params["name"] == name
        return n
    changed = True
    while changed:
        changed = False
        for a in c.rows:
            if a.end and a.end[0] == "label" and uses(a.end[1]) == 2:
                b = next((r for r in c.rows if r is not a and r.start == a.end), None)
                if b is not None:
                    a.parts, a.end = a.parts + b.parts, b.end
                    c.rows.remove(b)
                    changed = True
                    break
    return c


def _walk_all(parts):
    for p in parts:
        yield p
        for sub in p.hang.values():
            yield from _walk_all(sub)


def _ports_outside(d: CouplerDesign) -> None:
    """EM needs every port on the domain boundary: lengthen a port's feed line until no copper lies
    beyond its reference plane (e.g. the coupled-line ports next to line B's turn-downs)."""
    from ..layout.placer import place
    feeds: dict[int, Part] = {}
    for r in d.graph.rows:
        if r.end and r.end[0] == "port" and r.parts and r.parts[-1].etype == "MLIN":
            feeds[r.end[1]] = r.parts[-1]
        if r.start[0] == "port" and r.parts and r.parts[0].etype == "MLIN":
            feeds[r.start[1]] = r.parts[0]
    for _ in range(3):
        design, _ = d.gem_design()
        lay, _ = place(design)
        if lay is None or lay.copper is None:
            return
        x0, y0, x1, y1 = lay.copper.bounds
        over = {}
        for pf in lay.ports:
            fr = pf.frame
            hx, hy = round(math.cos(fr.heading)), round(math.sin(fr.heading))
            over[pf.number] = {(-1, 0): fr.x - x0, (1, 0): x1 - fr.x, (0, -1): fr.y - y0,
                               (0, 1): y1 - fr.y}.get((hx, hy), 0.0)
        if d.spec.kind != "coupled":                 # dividers / hybrids: output phases must stay equal
            out_over = max((over.get(p, 0.0) for p in d.outputs), default=0.0)
            for p in d.outputs:                      # the same extra length on every output
                over[p] = out_over
        moved = False
        for p, v in over.items():
            if v > 1e-6 and p in feeds:
                feeds[p].params["L"] += v
                moved = True
        if not moved:
            return


def _layout_check(d: CouplerDesign) -> None:
    from ..layout.placer import place
    design, _ = d.gem_design()
    _, ld = place(design)
    d.diags += [x for x in ld if x.level in ("error", "warning")]


def _dims(p, w=None):
    if p is None:
        return w, None, None
    return p.params.get("W"), p.params.get("L"), p.params.get("S")


# ---- reporting --------------------------------------------------------------------------------

def db(x):
    return 20 * np.log10(np.maximum(np.abs(x), 1e-12))


def summary(d: CouplerDesign, f: np.ndarray, s: np.ndarray, label_: str) -> str:
    """Values at f0: match, outputs, output phases, isolations."""
    k = int(np.argmin(np.abs(f - d.spec.f0)))
    parts = [f"S11 {db(s[k, 0, 0]):.1f} dB"]
    parts += [f"S{p}1 {db(s[k, p - 1, 0]):.2f} dB" for p in d.outputs]
    if d.spec.kind == "coupled":
        parts.append(f"S41 {db(s[k, 3, 0]):.1f} dB, directivity {db(s[k, 2, 0]) - db(s[k, 3, 0]):.1f} dB")
    else:
        ph0 = np.angle(s[k, d.outputs[0] - 1, 0], deg=True)
        rel = [(np.angle(s[k, p - 1, 0], deg=True) - ph0 + 180) % 360 - 180 for p in d.outputs[1:]]
        parts.append("phase " + "/".join(f"{v:+.1f}°" for v in rel))
        iso = max(db(s[k, a - 1, b - 1]) for a in d.outputs for b in d.outputs if a != b)
        parts.append(f"output isolation {-iso:.1f} dB")
        for p in d.isolated:
            parts.append(f"S{p}1 {db(s[k, p - 1, 0]):.1f} dB")
    return f"{label_} at {d.spec.f0 / 1e9:g} GHz: " + ", ".join(parts)


def table_text(d: CouplerDesign) -> str:
    rows = [("Ref", "Role", "Electrical", "W [mm]", "L [mm]", "S [mm]")]
    for r in d.rows:
        rows.append((r.ref, r.role, r.electrical, *("" if v is None else f"{v * 1e3:.3f}" for v in (r.w, r.l, r.s))))
    widths = [max(len(str(row[i])) for row in rows) for i in range(6)]
    lines = ["  ".join(str(c).ljust(w) for c, w in zip(row, widths)).rstrip() for row in rows]
    lines.insert(1, "  ".join("-" * w for w in widths))
    return "\n".join(lines)


def draw(fig, d: CouplerDesign, curves: dict[str, tuple], f_unit: float = 1e9, ymin: float = -40.0) -> None:
    """Two panels: magnitudes (match, outputs, isolation) and output phase differences.
    curves: name -> (f, S) with S (F, P, P)."""
    fig.clear()
    ax, ax2 = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    styles = {"ideal": "--", "GEM": "-"}
    colors = [f"C{i}" for i in range(10)]
    for name, (f, s) in curves.items():
        ls = styles.get(name, ":")
        x = f / f_unit
        ci = iter(colors)
        ax.plot(x, db(s[:, 0, 0]), ls, color=next(ci), label=f"S11 {name}")
        for p in d.outputs[:6] + d.isolated:
            ax.plot(x, db(s[:, p - 1, 0]), ls, color=next(ci), label=f"S{p}1 {name}")
        if d.spec.kind != "coupled":
            a, b = d.outputs[0], d.outputs[1]
            ax.plot(x, db(s[:, b - 1, a - 1]), ls, color=next(ci), label=f"S{b}{a} {name}")
            ph0 = np.angle(s[:, a - 1, 0], deg=True)
            ci2 = iter(colors[2:])
            for p in d.outputs[1:6]:
                rel = (np.angle(s[:, p - 1, 0], deg=True) - ph0 + 180) % 360 - 180
                ax2.plot(x, rel, ls, color=next(ci2), label=f"∠S{p}1-∠S{a}1 {name}")
    ax.set_ylim(ymin, 1)
    ax.set_ylabel("dB")
    ax.grid(True, alpha=0.3)
    ax.axvline(d.spec.f0 / f_unit, color="k", lw=0.5, alpha=0.4)
    ax.legend(fontsize=7, ncol=2, loc="lower right")
    ax.set_title(d.title + f", f0={d.spec.f0 / 1e9:g} GHz", fontsize=9)
    ax2.set_ylabel("phase [°]")
    ax2.set_xlabel("f [GHz]")
    ax2.set_ylim(-185, 185)
    ax2.set_yticks([-180, -90, 0, 90, 180])
    ax2.grid(True, alpha=0.3)
    if ax2.lines:
        ax2.legend(fontsize=7, loc="lower right")

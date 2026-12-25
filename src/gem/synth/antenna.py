"""Antenna wizard (spec §16, M18): closed-form designs, GEM schematic export, EM tuning loop.

Types (M18): inset-fed rectangular patch, printed strip dipole. Bow-tie, Yagi and log-periodic
follow in M19. Each design is a GEM schematic: PORT 1 -> (feed line) -> antenna element, with an
EMSETUP for the open board (Ground=board for the patch, none for the dipole) and far field on.

Closed forms (user decision D28: closed form + optional EM tuning):
* patch (Balanis ch. 14): W = c / (2 f0) sqrt(2 / (er + 1)); eps_eff Hammerstad-Jensen (W/H);
  dL Hammerstad; L = c / (2 f0 sqrt(eps_eff)) - 2 dL; edge resistance 1 / (2 (G1 + G12)); inset
  y0 = L / pi * acos(sqrt(Z0 / R_edge)); feed width for Z0; the feed line runs from the board
  edge to the patch over the ground margin (default lambda0 / 4 beyond the patch, D29).
* dipole: length at which the induced-EMF impedance (eps_eff of a strip on the substrate) is
  real at f0.
EM tuning (`em_tune`): each run simulates the board in openEMS, finds the resonance (patch: the
|S11| minimum; dipole: Im Zin = 0) and rescales the resonant length (patch: L + 2 dL; dipole: L);
for the patch the inset is re-solved from the resistance at the patch edge (port impedance
de-embedded through the feed line with its line model, R ~ cos^2(pi y0 / L)).
"""
from __future__ import annotations

import math
import shutil
from dataclasses import dataclass, field, replace
from datetime import date
from pathlib import Path
from typing import Any, Callable

import numpy as np

from ..design import Substrate
from ..elements.antenna import (LPDA, slab_loss, bowtie_z, dipole_z, lpda_model, paired_strip, patch_dl, patch_edge_r, patch_eeff,
                                strip_eeff)
from . import mstrip
from .chain import Board, Chains, Part, Row, fmt_value, schematic, to_design
from ..units import Kind, to_si

C0 = 299_792_458.0

KINDS = {"patch": "Rectangular patch, inset microstrip feed",
         "dipole": "Printed strip dipole, balanced gap feed",
         "bowtie": "Printed bow-tie dipole, balanced gap feed",
         "yagi": "Printed Yagi (reflector, driven dipole, directors), balanced gap feed",
         "lpda": "Log-periodic dipole array, two layers, boom feed"}
OPTIONS = {
    "patch": {"W": "patch width (default Balanis c/(2 f0) sqrt(2/(er+1)))",
              "margin": "ground plane beyond the patch (default lambda0/4)",
              "notch": "gap beside the inset feed strip (default Wf/3)"},
    "dipole": {"W": "strip width (default 2 mm)", "gap": "feed gap (default 1 mm)",
               "margin": "board beyond the dipole (default 5 mm)"},
    "bowtie": {"W": "width at the ends (default half the length)", "We": "width at the feed gap (default 2 mm)",
               "gap": "feed gap (default 1 mm)", "margin": "board beyond the antenna (default 5 mm)"},
    "yagi": {"directors": "number of directors (default 1)", "W": "strip width (default 2 mm)",
             "gap": "feed gap (default 1 mm)", "margin": "board beyond the elements (default 5 mm)"},
    "lpda": {"f2": "highest frequency (default 2 f0; f0 is the lowest)", "tau": "length ratio (default 0.88)",
             "sigma": "relative spacing (default 0.15)", "W": "width of the longest dipole (default 2.5 mm)",
             "boom": "boom strip width (default: matched to the port impedance)",
             "margin": "board beyond the dipoles (default 5 mm)"},
}
OPTION_KINDS = {"directors": Kind.INT, "tau": Kind.NUMBER, "sigma": Kind.NUMBER, "f2": Kind.FREQ}
ALIASES = {"bow-tie": "bowtie", "bow tie": "bowtie", "log-periodic": "lpda", "logperiodic": "lpda", "lpd": "lpda"}
ETYPES = {"patch": "PATCH", "dipole": "DIPOLE", "bowtie": "BOWTIE", "yagi": "YAGI", "lpda": "LPDA"}


class AntennaError(ValueError):
    pass


def canonical_kind(text: str) -> str:
    t = text.strip().lower()
    if t in KINDS:
        return t
    if t in ALIASES:
        return ALIASES[t]
    raise AntennaError(f"unknown antenna type '{text}' (valid: {', '.join(KINDS)})")


def parse_options(kind: str, raw: dict[str, str]) -> dict[str, float]:
    out = {}
    valid = OPTIONS[kind]
    for k, v in raw.items():
        key = next((o for o in valid if o.lower() == k.lower()), None)
        if key is None:
            raise AntennaError(f"unknown option '{k}' for {kind} (valid: {', '.join(valid)})")
        out[key] = float(to_si(v, OPTION_KINDS.get(key, Kind.LENGTH)))
    return out


@dataclass
class AntennaSpec:
    kind: str
    f0: float
    z0: float = 50.0
    options: dict[str, float] = field(default_factory=dict)


@dataclass
class AntennaDesign:
    spec: AntennaSpec
    sub: Substrate
    title: str
    element: dict[str, float]            # antenna element parameters (SI)
    feed: dict[str, float] | None        # feed MLIN (patch) or None
    em: dict[str, str]                   # EMSETUP parameters (value strings)
    rows: list[tuple[str, str]]          # table: quantity, value
    notes: list[str] = field(default_factory=list)
    tuned: list[dict] = field(default_factory=list)      # EM tuning history
    scale: float = 1.0                   # Yagi: common factor of all lengths and spacings

    @property
    def etype(self) -> str:
        return ETYPES[self.spec.kind]

    def sweep(self, start=None, stop=None, step=None) -> tuple[float, float, float]:
        f0 = self.spec.f0
        if self.spec.kind == "lpda":                  # a band antenna: f0 ... f2
            stop = stop or 1.25 * lpda_f2(self.spec)
        stop = stop or 1.5 * f0
        step = step or _nice_step(stop - (start or 0.5 * f0))
        start = start or max(step, math.floor(0.5 * f0 / step) * step)
        return start, stop, step

    def graph(self) -> Chains:
        parts = []
        if self.feed:
            parts.append(Part("MLIN", dict(self.feed)))
        parts.append(Part(self.etype, dict(self.element), pin_out=None))
        return Chains([Row(("port", 1), parts)])

    def board(self, name="antenna", start=None, stop=None, step=None, dated=True) -> Board:
        from .filter import substrate_value
        start, stop, step = self.sweep(start, stop, step)
        stamp = f" ({date.today().isoformat()})" if dated else ""
        lines = [self.title, f"f0={self.spec.f0 / 1e9:g} GHz, port Z={self.spec.z0:g} Ohm",
                 f"Generated by the GEM antenna wizard{stamp}; closed form"
                 + (f", resonant length tuned on {len(self.tuned)} EM run(s)" if self.tuned else "")
                 + ". Simulate with EM (open board, far field)."]
        return Board(name=name, title=self.title, sub_type=self.sub.kind, sub_value=substrate_value(self.sub),
                     sweep_value=f"Start={start / 1e6:g}MHz, Stop={stop / 1e6:g}MHz, Step={step / 1e6:g}MHz",
                     lines=lines, ports={1: self.spec.z0},
                     em_value=", ".join(f"{k}={v}" for k, v in self.em.items()))

    def gem_design(self, name="antenna", start=None, stop=None, step=None):
        return to_design(self.graph(), self.board(name, start, stop, step))

    def circuit_response(self, f: np.ndarray, model: str = "hammerstad") -> np.ndarray:
        """S11 (F,) of the closed-form circuit model at the PORT Z."""
        from ..circuit.engine import simulate
        import warnings
        design, _ = self.gem_design("antenna_model")
        design.sweep.start, design.sweep.stop, design.sweep.points = float(f[0]), float(f[-1]), len(f)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            net, diags = simulate(design, model=model)
        if net is None:
            raise AntennaError("; ".join(str(d) for d in diags))
        return net.s[:, 0, 0]

    def write(self, folder: Path, name: str, start=None, stop=None, step=None, lib_uri=None, dated=True,
              note: str = "") -> Path:
        board = self.board(name, start, stop, step, dated)
        if note:
            board.lines.append(note)
        return schematic(self.graph(), board).write(Path(folder), lib_uri)


def _nice_step(span: float) -> float:
    raw = span / 100
    p = 10 ** math.floor(math.log10(raw))
    return min((m * p for m in (1, 2, 2.5, 5, 10) if m * p >= raw), default=10 * p)


def default_name(d: AntennaDesign) -> str:
    return f"{d.spec.kind}_{d.spec.f0 / 1e9:g}GHz".replace(".", "p")


def _mm(v: float) -> str:
    return fmt_value(v, Kind.LENGTH)


# ---- patch ---------------------------------------------------------------------------

def inset_for(r_edge: float, z0: float, length: float) -> float:
    """Inset depth giving z0 for an edge resistance r_edge (R(y0) = R_edge cos^2(pi y0 / L))."""
    if r_edge <= z0:
        return 0.0
    return length / math.pi * math.acos(math.sqrt(z0 / r_edge))


def patch_design(spec: AntennaSpec, sub: Substrate, length: float | None = None,
                 inset: float | None = None) -> AntennaDesign:
    f0, z0 = spec.f0, spec.z0
    s = sub.at(f0)
    lam0 = C0 / f0
    w = spec.options.get("W") or C0 / (2 * f0) * math.sqrt(2 / (s.er + 1))
    ee = patch_eeff(w, s)
    dl = patch_dl(w, s.h, ee)
    l_cf = C0 / (2 * f0 * math.sqrt(ee)) - 2 * dl
    r_edge = patch_edge_r(f0, w, l_cf, s)
    if length is None:                   # centre the lossy TL model: resonance at f0, R(feed) = Z0
        l, y0, r_model = centre_patch(f0, w, l_cf, inset_for(r_edge, z0, l_cf), z0, sub)
    else:
        l, y0, r_model = length, inset, None
    wf = mstrip.width(z0, s, f0)
    gap = spec.options.get("notch") or wf / 3
    margin = spec.options.get("margin") or lam0 / 4
    if wf + 2 * gap >= w:
        raise AntennaError("feed strip and notch wider than the patch")
    element = {"W": w, "L": l, "Wf": wf, "Inset": y0}
    if y0 > 0:
        element["Gap"] = gap
    rows = [("patch W x L", f"{w * 1e3:.3f} x {l * 1e3:.3f} mm"),
            ("eps_eff (W/H), dL", f"{ee:.4f}, {dl * 1e3:.3f} mm"),
            ("edge resistance 1/(2(G1+G12))", f"{r_edge:.1f} Ohm (lossless slots)"
             + (f"; lossy TL model {r_model:.1f} Ohm" if r_model else "")),
            ("inset y0 for Z0", f"{y0 * 1e3:.3f} mm (notch gap {gap * 1e3:.3f} mm)"),
            ("feed line", f"W {wf * 1e3:.3f} mm ({z0:g} Ohm), length {margin * 1e3:.2f} mm"),
            ("ground plane", f"{margin * 1e3:.2f} mm beyond the patch (board "
                             f"{(l + margin * 2) * 1e3:.1f} x {(w + 2 * margin) * 1e3:.1f} mm)")]
    rows.insert(1, ("closed-form L (Balanis)", f"{l_cf * 1e3:.3f} mm, inset {inset_for(r_edge, z0, l_cf) * 1e3:.3f} mm"))
    em = {"Ground": "board", "BoardMargin": _mm(margin), "FarField": "on"}
    return AntennaDesign(spec, sub, f"Patch antenna {f0 / 1e9:g} GHz, inset feed", element,
                         {"W": wf, "L": margin}, em, rows)


def _feed_resonance(f0: float, w: float, l: float, y0: float, sub: Substrate) -> tuple[float, float]:
    """(f, R) where the TL-model feed-point reactance crosses zero nearest f0."""
    import skrf as rf
    from ..elements.antenna import patch_feed_z
    f = np.linspace(0.8 * f0, 1.2 * f0, 801)
    z = patch_feed_z(rf.Frequency.from_f(f, unit="Hz"), w, l, y0, sub)
    idx = np.where((np.imag(z[:-1]) > 0) & (np.imag(z[1:]) <= 0))[0]     # parallel resonance: X + -> -
    if not len(idx):
        k = int(np.argmax(np.real(z)))
        return float(f[k]), float(np.real(z[k]))
    i = idx[int(np.argmin(np.abs(f[idx] - f0)))]
    t = -np.imag(z[i]) / (np.imag(z[i + 1]) - np.imag(z[i]))
    return float(f[i] + t * (f[i + 1] - f[i])), float(np.real(z[i] + t * (z[i + 1] - z[i])))


def centre_patch(f0: float, w: float, l: float, y0: float, z0: float, sub: Substrate):
    """Length and inset at which the lossy TL model resonates at f0 with R(feed) = z0 (fixed point:
    L + 2 dL scales with the resonance, R(y0) ~ cos^2(pi y0 / L)). Returns (L, y0, R_edge of the model)."""
    s = sub.at(f0)
    dl = patch_dl(w, s.h, patch_eeff(w, s))
    for _ in range(30):
        fr, r = _feed_resonance(f0, w, l, y0, s)
        c2 = math.cos(math.pi * y0 / l) ** 2
        r_edge = r / max(c2, 1e-3)
        l_new = (l + 2 * dl) * fr / f0 - 2 * dl
        y_new = inset_for(r_edge, z0, l_new)
        done = abs(l_new - l) < 1e-7 and abs(y_new - y0) < 1e-7
        l, y0 = l_new, y_new
        if done:
            break
    return l, y0, r_edge


# ---- dipole --------------------------------------------------------------------------

def dipole_length(f0: float, w: float, ee: float) -> float:
    """Length at which the induced-EMF impedance is real at f0 (first resonance)."""
    from scipy.optimize import brentq
    lam = C0 / f0 / math.sqrt(ee)
    return brentq(lambda l: float(np.imag(dipole_z(f0, l, w / 4, ee))[0]), 0.3 * lam, 0.55 * lam, xtol=1e-7)


def dipole_design(spec: AntennaSpec, sub: Substrate, length: float | None = None) -> AntennaDesign:
    f0 = spec.f0
    s = sub.at(f0)
    w = spec.options.get("W") or 2e-3
    gap = spec.options.get("gap") or 1e-3
    margin = spec.options.get("margin") or 5e-3
    ee = float(strip_eeff(w, s.h, s.er, f0)[0])
    l_cf = dipole_length(f0, w, ee)
    l = length or l_cf
    zr = complex(dipole_z(f0, l, w / 4, ee)[0])
    rows = [("length tip to tip", f"{l * 1e3:.3f} mm ({l * f0 / C0:.4f} lambda0)"),
            ("strip width, feed gap", f"{w * 1e3:.3f} mm, {gap * 1e3:.3f} mm"),
            ("eps_eff of the strip", f"{ee:.3f}"),
            ("model Zin at f0", f"{zr.real:.1f} {zr.imag:+.1f}j Ohm (port {spec.z0:g} Ohm)"),
            ("board", f"{margin * 1e3:.1f} mm beyond the copper, no ground plane")]
    if length is not None:
        rows.insert(1, ("closed-form length", f"{l_cf * 1e3:.3f} mm"))
    em = {"Ground": "none", "BoardMargin": _mm(margin), "FarField": "on"}
    return AntennaDesign(spec, sub, f"Printed dipole {f0 / 1e9:g} GHz", {"L": l, "W": w, "Gap": gap}, None, em, rows)


# ---- bow-tie -------------------------------------------------------------------------

def bowtie_design(spec: AntennaSpec, sub: Substrate, length: float | None = None) -> AntennaDesign:
    from scipy.optimize import brentq
    f0, o = spec.f0, spec.options
    s = sub.at(f0)
    we, gap, margin = o.get("We") or 2e-3, o.get("gap") or 1e-3, o.get("margin") or 5e-3
    wide = lambda l: o.get("W") or 0.5 * l                                                    # noqa: E731
    lam = C0 / f0
    x = lambda l: float(np.imag(bowtie_z(f0, l, wide(l), we, s))[0])                          # noqa: E731
    try:
        l_cf = brentq(x, 0.1 * lam, 0.55 * lam, xtol=1e-7)
    except ValueError:
        raise AntennaError("no resonant bow-tie with this width") from None
    l = length or l_cf
    w = wide(l)
    if w > 2 * l:
        raise AntennaError("the end width must not exceed twice the length")
    z = complex(bowtie_z(f0, l, w, we, s)[0])
    rows = [("length end to end", f"{l * 1e3:.3f} mm ({l * f0 / C0:.4f} lambda0)"),
            ("width at the ends / feed", f"{w * 1e3:.3f} / {we * 1e3:.3f} mm "
                                         f"(flare {2 * math.degrees(math.atan((w - we) / (l - gap))):.0f} deg)"),
            ("model Zin at f0", f"{z.real:.1f} {z.imag:+.1f}j Ohm (port {spec.z0:g} Ohm)"),
            ("board", f"{margin * 1e3:.1f} mm beyond the copper, no ground plane")]
    if length is not None:
        rows.insert(1, ("closed-form length", f"{l_cf * 1e3:.3f} mm"))
    return AntennaDesign(spec, sub, f"Bow-tie antenna {f0 / 1e9:g} GHz", {"L": l, "W": w, "We": we, "Gap": gap}, None,
                         {"Ground": "none", "BoardMargin": _mm(margin), "FarField": "on"}, rows)


# ---- Yagi ------------------------------------------------------------------------------

def yagi_design(spec: AntennaSpec, sub: Substrate, scale: float = 1.0) -> AntennaDesign:
    """Lengths and spacings maximising the realised forward gain at f0 (coupled-dipole model, port Z), with
    penalties below 12 dB front-to-back and above -15 dB |S11|;
    `scale` multiplies them all (EM tuning)."""
    from scipy.optimize import minimize
    from ..circuit import wires
    f0, o = spec.f0, spec.options
    s = sub.at(f0)
    w, gap, margin = o.get("W") or 2e-3, o.get("gap") or 1e-3, o.get("margin") or 5e-3
    nd = int(o.get("directors", 1))
    if not 0 <= nd <= 8:
        raise AntennaError("directors must be 0..8")
    lam = C0 / f0
    ee = strip_eeff(w, s.h, s.er, f0)
    ld0 = dipole_length(f0, w, float(ee[0]))

    def arr(q):
        lr, ld, lx, sr, sx = np.array(q) * np.array([ld0, ld0, ld0, lam, lam])
        return [lr, ld] + [lx] * nd, [-sr, 0.0] + [(k + 1) * sx for k in range(nd)]

    def perf(q):
        ls, xs = arr(q)
        z, i = wires.yagi_zin([f0], ls, xs, 1, w, ee, slab_loss(s))
        d, fb = wires.directivity(f0, i[0], ls, xs, float(ee[0]))
        g = abs((z[0] - spec.z0) / (z[0] + spec.z0))
        return complex(z[0]), d, fb, 10 * math.log10(max(1 - g * g, 1e-9))
    lo, hi = np.array([1.0, 0.85, 0.75, 0.12, 0.10]), np.array([1.25, 1.12, 1.0, 0.30, 0.32])

    def cost(q):
        z, d, fb, m = perf(np.clip(q, lo, hi))
        s11 = 10 * math.log10(max(1 - 10 ** (m / 10), 1e-6))
        return -(d + m) + 0.03 * max(0.0, 12 - fb) + 0.1 * max(0.0, s11 + 15) + 50 * float(np.sum(np.maximum(q - hi, 0) + np.maximum(lo - q, 0)))
    best = min((minimize(cost, x0, method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-3})
                for x0 in ([1.08, 1.0, 0.92, 0.2, 0.15], [1.05, 0.97, 0.88, 0.25, 0.25])), key=lambda r: r.fun)
    q = np.clip(best.x, lo, hi)
    z, d, fb, m = perf(q)
    ls, xs = arr(q)
    ls, xs = [v * scale for v in ls], [v * scale for v in xs]
    element = {"Ld": ls[1], "Lr": ls[0], "Lx": ls[2] if nd else ls[1], "Nd": nd, "Sr": -xs[0],
               "Sx": xs[2] if nd else 0.15 * lam, "W": w, "Gap": gap}
    rows = [("driven dipole, reflector", f"{ls[1] * 1e3:.3f} mm, {ls[0] * 1e3:.3f} mm at {-xs[0] * 1e3:.3f} mm"),
            ("directors", f"{nd} x {ls[2] * 1e3:.3f} mm, spacing {xs[2] * 1e3:.3f} mm" if nd else "none"),
            ("strip width, feed gap", f"{w * 1e3:.3f} mm, {gap * 1e3:.3f} mm"),
            ("model Zin at f0", f"{z.real:.1f} {z.imag:+.1f}j Ohm (port {spec.z0:g} Ohm)"),
            ("model directivity, front/back", f"{d:.1f} dBi, {fb:.1f} dB (free-space array; beam towards the directors, +x)"),
            ("board", f"{(max(xs) - min(xs) + w + 2 * margin) * 1e3:.1f} x {(ls[0] + 2 * margin) * 1e3:.1f} mm, no ground plane")]
    if scale != 1.0:
        rows.insert(0, ("EM scale factor", f"{scale:.4f} on all lengths and spacings"))
    dsg = AntennaDesign(spec, sub, f"Printed Yagi {f0 / 1e9:g} GHz, {nd + 2} elements", element, None,
                        {"Ground": "none", "BoardMargin": _mm(margin), "FarField": "on"}, rows)
    dsg.scale = scale
    return dsg


# ---- log-periodic dipole array ------------------------------------------------------------

def lpda_f2(spec: AntennaSpec) -> float:
    return spec.options.get("f2") or 2 * spec.f0


def lpda_design(spec: AntennaSpec, sub: Substrate) -> AntennaDesign:
    """Carrel's procedure (Balanis 11.4): longest dipole resonant at f0, active-region bandwidth, number of
    dipoles; boom width matched over the band with the crossed-feeder model."""
    from scipy.optimize import minimize_scalar
    f1, f2, o = spec.f0, lpda_f2(spec), spec.options
    if not 1.1 <= f2 / f1 <= 10:
        raise AntennaError("lpda: f2 must be 1.1 ... 10 times f0")
    tau, sig = o.get("tau", 0.88), o.get("sigma", 0.15)
    if not (0.75 <= tau <= 0.97 and 0.04 <= sig <= 0.22):
        raise AntennaError("lpda: tau must be 0.75..0.97 and sigma 0.04..0.22")
    fm = math.sqrt(f1 * f2)
    s = sub.at(fm)
    w, margin = o.get("W") or 2.5e-3, o.get("margin") or 5e-3
    l1 = dipole_length(f1, w, float(strip_eeff(w, s.h, s.er, f1)[0])) * 1.04
    cot = 4 * sig / (1 - tau)
    bar = 1.1 + 7.7 * (1 - tau) ** 2 * cot
    n = max(4, math.ceil(1 + math.log(f2 / f1 * bar) / math.log(1 / tau)))
    if n > 30:
        raise AntennaError(f"lpda: {n} dipoles needed (at most 30): lower tau or the band")
    f = np.linspace(f1, f2, 41)
    base = {"L1": l1, "Tau": tau, "Sigma": sig, "N": n, "W": w, "Lead": 5e-3, "Stub": 0.0}

    def refl(wb):
        z, _ = lpda_model({**base, "Wb": wb}, s, f)
        return np.abs((z - spec.z0) / (z + spec.z0))
    wlo, whi = max(0.3e-3, 0.15 * s.h), min(6 * s.h, 0.25 * l1 * tau ** (n - 1))
    if o.get("boom"):
        wb = o["boom"]
    else:
        r = minimize_scalar(lambda u: float(np.mean(refl(math.exp(u)) ** 2)), bounds=(math.log(wlo), math.log(whi)),
                            method="bounded", options={"xatol": 0.01})
        wb = math.exp(r.x)
    element = {**base, "Wb": wb}
    ls, xs, ws = LPDA.elements(element)
    g = refl(wb)
    zb, eb = paired_strip(wb, s.h, s.er)
    _, cur = lpda_model(element, s, np.array([fm]))
    from ..circuit import wires
    d, fb = wires.directivity(fm, cur[0], ls, [-x for x in xs], float(strip_eeff(w, s.h, s.er, fm)[0]))
    rows = [("band", f"{f1 / 1e9:g}-{f2 / 1e9:g} GHz (active-region factor {bar:.2f})"),
            ("tau, sigma, dipoles", f"{tau:g}, {sig:g}, {n}"),
            ("dipole lengths", f"{ls[-1] * 1e3:.2f} ... {ls[0] * 1e3:.2f} mm (width {ws[-1] * 1e3:.2f} ... {ws[0] * 1e3:.2f} mm)"),
            ("boom strips (top and bottom)", f"{wb * 1e3:.3f} mm wide, {zb:.1f} Ohm, eps_eff {eb:.2f}"),
            ("model |S11| in the band", f"worst {20 * np.log10(g.max()):.1f} dB, mean {20 * np.log10(np.sqrt(np.mean(g ** 2))):.1f} dB"),
            ("model directivity, front/back", f"{d:.1f} dBi, {fb:.1f} dB at {fm / 1e9:.3g} GHz (beam towards the feed, -x)"),
            ("board", f"{(xs[-1] + ws[-1] / 2 + margin) * 1e3:.1f} x {(ls[-1] + 2 * margin) * 1e3:.1f} mm, no ground plane")]
    ff = " ".join(f"{v / 1e6:.0f}MHz" for v in (f1, fm, f2))
    return AntennaDesign(spec, sub, f"Log-periodic array {f1 / 1e9:g}-{f2 / 1e9:g} GHz, {n} dipoles", element, None,
                         {"Ground": "none", "BoardMargin": _mm(margin), "FarField": ff}, rows)


def synthesize(spec: AntennaSpec, sub: Substrate) -> AntennaDesign:
    if spec.f0 <= 0 or spec.z0 <= 0:
        raise AntennaError("f0 and Z0 must be positive")
    if spec.kind == "patch":
        return patch_design(spec, sub)
    if spec.kind == "dipole":
        return dipole_design(spec, sub)
    if spec.kind in ("bowtie", "yagi", "lpda"):
        return {"bowtie": bowtie_design, "yagi": yagi_design, "lpda": lpda_design}[spec.kind](spec, sub)
    raise AntennaError(f"unknown antenna type '{spec.kind}'")


def redesign(d: AntennaDesign, **upd) -> AntennaDesign:
    """Same spec with a changed resonant length / inset (EM tuning); keeps the tuning history."""
    if d.spec.kind == "patch":
        nd = patch_design(d.spec, d.sub, length=upd.get("length"), inset=upd.get("inset"))
    elif d.spec.kind == "bowtie":
        nd = bowtie_design(d.spec, d.sub, length=upd.get("length"))
    elif d.spec.kind == "yagi":
        nd = yagi_design(d.spec, d.sub, scale=upd.get("scale", d.scale))
    elif d.spec.kind == "lpda":
        nd = lpda_design(d.spec, d.sub)
    else:
        nd = dipole_design(d.spec, d.sub, length=upd.get("length"))
    nd.tuned = list(d.tuned)
    return nd


# ---- EM tuning ---------------------------------------------------------------------

def resonance(f: np.ndarray, z: np.ndarray, s11: np.ndarray, f0: float, kind: str) -> float:
    """Resonance nearest f0: dipole Im Z = 0 (rising, series resonance), patch |S11| minimum
    (parabolic refinement)."""
    if kind in ("dipole", "bowtie", "yagi"):
        idx = np.where((np.imag(z[:-1]) < 0) & (np.imag(z[1:]) >= 0))[0]
        if len(idx):
            i = idx[int(np.argmin(np.abs(f[idx] - f0)))]
            t = -np.imag(z[i]) / (np.imag(z[i + 1]) - np.imag(z[i]))
            return float(f[i] + t * (f[i + 1] - f[i]))
    m = np.abs(s11)
    i = int(np.argmin(m))
    if 0 < i < len(f) - 1:
        a, b, c = m[i - 1], m[i], m[i + 1]
        den = a - 2 * b + c
        if den > 0:
            return float(f[i] + 0.5 * (a - c) / den * (f[1] - f[0]))
    return float(f[i])


def _deembed_feed(d: AntennaDesign, f: np.ndarray, zin: np.ndarray) -> np.ndarray:
    """Impedance at the patch edge: the port impedance moved back through the feed MLIN model."""
    import skrf as rf
    from ..circuit import models as cm
    s = d.sub
    freq = rf.Frequency.from_f(f, unit="Hz")
    m = cm.mline_media(freq, d.feed["W"], s)
    z0, g = np.asarray(m.z0_characteristic), np.asarray(m.gamma)
    t = np.tanh(g * d.feed["L"])
    return z0 * (zin - z0 * t) / (z0 - zin * t)


def em_tune(d: AntennaDesign, workdir: Path, runs: int = 4, tol: float = 0.005, fast: bool = False,
            progress: Callable[[str], None] = print, stop: Callable[[], bool] | None = None):
    """Tune the resonant length (and the patch inset) on openEMS. Returns (design, last EM network,
    last run folder). Each run is <workdir>/run_<k>; d.tuned lists the runs."""
    from ..em.openems import plan, simulate
    from ..layout.placer import place
    import warnings
    workdir = Path(workdir)
    net = run_dir = None
    for k in range(1, runs + 1):
        if stop is not None and stop():
            break
        design, diags = d.gem_design(f"tune{k}")
        layout, ld = place(design)
        if layout is None:
            raise AntennaError("; ".join(str(x) for x in ld))
        pl, pd = plan(design, layout, fast=fast)
        if pl is None:
            raise AntennaError("; ".join(str(x) for x in pd))
        run_dir = workdir / f"run_{k}"
        if run_dir.exists():
            shutil.rmtree(run_dir)
        progress(f"EM tuning run {k}/{runs}: {pl.cells / 1e6:.2f} Mcells ...")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            net, sd = simulate(design, layout, pl, run_dir, progress=progress)
        f, s11, z = net.f, net.s[:, 0, 0], net.z[:, 0, 0]
        f0 = d.spec.f0
        if d.spec.kind == "lpda":                 # broadband: one run, no resonance to tune
            b = (f >= f0) & (f <= lpda_f2(d.spec))
            worst = float(20 * np.log10(np.max(np.abs(s11[b]))))
            d.tuned.append({"run": k, "band": True, "worst_s11_db": worst})
            progress(f"  run {k}: worst |S11| in the band {worst:.1f} dB")
            break
        fr = resonance(f, z, s11, f0, d.spec.kind)
        k0 = int(np.argmin(np.abs(f - f0)))
        rec = {"run": k, "f_res": fr, "err": fr / f0 - 1, "s11_f0_db": float(20 * np.log10(abs(s11[k0]))),
               "L": d.element.get("L", d.element.get("Ld")), "inset": d.element.get("Inset")}
        if d.spec.kind == "patch":
            zp = _deembed_feed(d, f, z)
            kr = int(np.argmin(np.abs(f - fr)))
            rec["r_edge_side"] = float(np.real(zp[kr]))
        d.tuned.append(rec)
        progress(f"  run {k}: resonance {fr / 1e9:.4f} GHz ({100 * rec['err']:+.2f} %), |S11(f0)| "
                 f"{rec['s11_f0_db']:.1f} dB")
        match_ok = d.spec.kind != "patch" or rec["s11_f0_db"] < -15
        if abs(rec["err"]) < tol and match_ok or k == runs:
            break
        if d.spec.kind == "patch":
            s = d.sub.at(f0)
            w, l, y0 = d.element["W"], d.element["L"], d.element["Inset"]
            dl = patch_dl(w, s.h, patch_eeff(w, s))
            l_new = (l + 2 * dl) * fr / f0 - 2 * dl
            r_meas = rec["r_edge_side"]
            c2 = math.cos(math.pi * y0 / l) ** 2 if y0 > 0 else 1.0
            r_edge = r_meas / max(c2, 1e-3)
            y_new = inset_for(r_edge, d.spec.z0, l_new)
            d = redesign(d, length=l_new, inset=y_new)
        elif d.spec.kind == "yagi":
            d = redesign(d, scale=d.scale * fr / f0)
        else:
            d = redesign(d, length=d.element["L"] * fr / f0)
    return d, net, run_dir


def tuning_text(d: AntennaDesign) -> str:
    if not d.tuned:
        return ""
    if d.tuned[0].get("band"):
        return f"EM run (openEMS): worst |S11| in the band {d.tuned[0]['worst_s11_db']:.1f} dB"
    lines = ["EM tuning (openEMS):", "  run  L [mm]    inset [mm]  resonance [GHz]  error    |S11(f0)| [dB]"]
    for r in d.tuned:
        ins = f"{r['inset'] * 1e3:10.3f}" if r.get("inset") is not None else "         -"
        lines.append(f"  {r['run']:3d}  {r['L'] * 1e3:8.3f}  {ins}  {r['f_res'] / 1e9:15.4f}  {100 * r['err']:+6.2f} %"
                     f"  {r['s11_f0_db']:8.1f}")
    return "\n".join(lines)


def table_text(d: AntennaDesign) -> str:
    w = max(len(k) for k, _ in d.rows)
    return "\n".join(f"  {k:<{w}}  {v}" for k, v in d.rows)

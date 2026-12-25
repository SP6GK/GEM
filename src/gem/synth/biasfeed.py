"""DC feed of a matching network (spec §18.3, D43): a quarter-wave line between the strip next to the device lead
and an RF short; the supply connects at the short.

* end "cap":    chip capacitor to a via; the supply connects at the capacitor's line-side pad;
* end "radial": radial stub, series resonant at the band centre, in line with the feed; a short supply line leaves
                sideways between feed and stub. The line is offset so that the sector stays on the network side of the
                device's lead plane (otherwise it would run under the package);
* runs 0 (straight), 2 or 4: meander of parallel runs with curved U-turns. It keeps to the side away from the device
                and has the electrical length of the straight line (curves with their EM-characterised length).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from ..design import Substrate
from . import mstrip
from .chain import Part

Z_FEED = 80.0                   # ohm, default line impedance
ENDS = {"cap": "capacitor to a via", "radial": "radial stub"}
RUNS = (0, 2, 4)
STUB_ANGLE = 60.0
SUPPLY_L = 3e-3                 # supply line beside a radial stub
RUN_GAPS = (3.0, 2.0)           # edge gap between the runs in H, tried in this order (coupling is not in the circuit model)
RUN_MIN = 0.3e-3                # shortest straight run between two curves
CLEAR = 1e-3                    # least distance of the radial stub from the lead plane
RISE_MAX = 20.0                 # K, trace heating above which the feed is reported as too narrow


@dataclass
class Feed:
    parts: list[Part]
    supply: tuple[Part, str]    # part and pin where the supply connects
    line: Part                  # line that carries the label
    w: float
    length: float               # copper length of the feed (centreline)
    height: float               # how far the feed line reaches from the strip
    runs: int
    end: str
    stub: float | None = None   # radial stub length
    notes: list[tuple[str, str]] = field(default_factory=list)

    def text(self) -> str:
        shape = f"meander of {self.runs} runs, {self.height * 1e3:.1f} mm high" if self.runs else "straight"
        end = f"radial stub {self.stub * 1e3:.2f} mm, {STUB_ANGLE:g} deg" if self.stub else ENDS[self.end]
        return f"W {self.w * 1e3:.3f} mm, quarter wave ({self.length * 1e3:.2f} mm, {shape}), {end}"


def default_width(sub: Substrate, f: float) -> float:
    return mstrip.width(min(Z_FEED, mstrip.line(max(0.15e-3, mstrip.U_MIN * sub.h), sub, f)[0]), sub, f)


def radial_short(wi: float, arm: float, sub: Substrate, f: float, angle: float = STUB_ANGLE) -> float:
    """Length of the radial stub that, behind a line of length `arm`, is a short at f (first series resonance)."""
    from scipy.optimize import brentq
    x_arm = mstrip.line(wi, sub, f)[0] * math.tan(mstrip.beta(wi, sub, f) * arm)
    x = lambda ln: (1 / complex(mstrip.radial_y(wi, ln, angle, sub, f)[0])).imag + x_arm           # noqa: E731
    lam = mstrip.C0 / f / math.sqrt(sub.at(f).er)
    ls = np.linspace(0.03 * lam, 0.35 * lam, 60)
    xs = [x(v) for v in ls]
    for a, b, xa, xb in zip(ls, ls[1:], xs, xs[1:]):
        if xa < 0 <= xb:
            return float(brentq(x, a, b, xtol=1e-8))
    raise mstrip.SynthError(f"no radial stub of {angle:g} deg on a {wi * 1e3:.2f} mm line is a short at {f / 1e9:g} GHz")


def _r1(v: float) -> float:
    return round(v * 1e6) * 1e-6


def _curve(w: float, a: float, r: float) -> Part:
    return Part("MCURVE", {"W": w, "Angle": a, "Radius": r})


def _jog(w: float, shift: float, sub: Substrate, f: float) -> tuple[list[Part], float, float] | None:
    """(parts, copper length, height) of a quarter-wave line moved sideways (+x) by at least `shift` with two curves."""
    from ..circuit.hammerstad import curve_factors
    r = _r1(1.5 * w)
    s0 = _r1(max(1e-3, 3 * sub.h - (r - w / 2)))
    mid = _r1(max(shift - 2 * r, 0.0))
    turns = math.pi * r
    rest = _r1(mstrip.length(math.pi / 2, w, sub, f) - s0 - mid - curve_factors(w, r, sub.at(f))[1] * turns)
    if rest < RUN_MIN:
        return None
    parts = [Part("MLIN", {"W": w, "L": s0}), _curve(w, 90.0, r)]     # feed leaves towards -y: a left turn leads to +x
    if mid:
        parts.append(Part("MLIN", {"W": w, "L": mid}))
    parts += [_curve(w, -90.0, r), Part("MLIN", {"W": w, "L": rest})]
    return parts, s0 + mid + rest + turns, s0 + 2 * r + rest


def _meander(w: float, runs: int, shift: float, sub: Substrate, f: float) -> tuple[list[Part], float, float] | None:
    """(parts, copper length, height) of a quarter-wave meander starting and ending in the direction away from the
    strip and ending `shift` further from the device (+x) than it started, by making the runs towards +x longer than
    those back; None when a run would get too short."""
    from ..circuit.hammerstad import curve_factors
    total = mstrip.length(math.pi / 2, w, sub, f)
    for gap in RUN_GAPS:
        r = _r1(max((w + gap * sub.h) / 2, 1.5 * w))
        s0 = _r1(max(1e-3, 3 * sub.h - (r - w / 2)))                # first run at least 3 H away from the strip
        se = 1e-3
        kth = curve_factors(w, r, sub.at(f))[1]
        turns = math.pi * r * runs                                    # two quarter turns and runs - 1 half turns
        run = (total - s0 - se - kth * turns) / runs
        out, back = _r1(run + shift / runs), _r1(run - shift / runs)
        if back < RUN_MIN:
            continue
        parts = [Part("MLIN", {"W": w, "L": s0}), _curve(w, 90.0, r)]
        for k in range(runs):
            turn = 90.0 if k == runs - 1 else -180.0 if k % 2 == 0 else 180.0
            parts += [Part("MLIN", {"W": w, "L": back if k % 2 else out}), _curve(w, turn, r)]
        return parts, s0 + se + runs // 2 * (out + back) + turns, s0 + se + 2 * r * runs
    return None


def build(sub: Substrate, f: float, w: float | None = None, end: str = "cap", runs: int = 0, cap: float = 47e-12,
          pkg: str = "0603", pad: float = 0.95e-3, via_d: float = 0.3e-3, lead: float = 2e-3) -> Feed:
    """Feed for the branch of a tee whose pin 3 has width `w` (None: 80 ohm) and points away from the strip; the tee
    starts `lead` from the device's lead plane."""
    w = round((w or default_width(sub, f)) * 1e6) * 1e-6
    notes: list[tuple[str, str]] = []
    line = lambda ln: Part("MLIN", {"W": w, "L": ln})                                                # noqa: E731
    ls, shift = None, 0.0
    if end == "radial":
        ls = _r1(radial_short(w, mstrip.tee_arms(w, w, w, sub, f)[1], sub, f))
        shift = max(0.0, ls * math.sin(math.radians(STUB_ANGLE / 2)) + CLEAR - lead)
    got = _meander(w, runs, shift, sub, f) if runs else None
    if runs and got is None:
        notes.append(("warning", f"DC feed: a quarter wave is too short for a meander of {runs} runs on this substrate, "
                      f"drawn straight"))
        runs = 0
    if got:
        parts, length, height = got
        parts.append(line(1e-3))
        lab = parts[2]
    elif shift and (got := _jog(w, shift, sub, f)):
        parts, length, height = got
        lab = parts[-1]
    else:
        if shift:
            notes.append(("warning", f"DC feed: the radial stub reaches {(shift - CLEAR) * 1e3:.1f} mm behind the lead plane, "
                          f"towards the transistor; use the capacitor instead"))
        length = height = mstrip.length(math.pi / 2, w, sub, f)
        parts = [line(length)]
        lab = parts[0]
    if end == "radial":
        stop = Part("MOPEN", {"W": w}, pin_out=None)
        parts += [Part("MTEE", {"W1": w, "W2": w, "W3": w}, hang={"3": [line(SUPPLY_L), stop]}),
                  Part("MRSTUB", {"Wi": w, "L": ls, "Angle": STUB_ANGLE}, pin_out=None)]
        return Feed(parts, (stop, "1"), lab, w, length, height, runs, end, ls, notes)
    if abs(w - pad) > 1e-7:
        parts.append(Part("MSTEP", {"W1": w, "W2": pad}))
    c = Part("C", {"C": cap, "_value": f"{cap * 1e12:.4g}p", "Pkg": pkg, "W": pad})
    parts += [c, Part("MVIA", {"D": via_d, "Pad": max(pad, 2 * via_d)}, pin_out=None)]
    return Feed(parts, (c, "1"), lab, w, length, height, runs, end, None, notes)


# ---- DC current ------------------------------------------------------------------------------------------

def temperature_rise(i: float, w: float, t: float) -> float:
    """Heating [K] of an outer-layer trace (IPC-2221: I = 0.048 dT^0.44 A^0.725, A in square mils); an estimate, a
    ground plane close below keeps the trace cooler."""
    a = w * t / 25.4e-6 ** 2
    return (i / (0.048 * a ** 0.725)) ** (1 / 0.44)


def width_for(i: float, t: float, rise: float = RISE_MAX) -> float:
    return (i / (0.048 * rise ** 0.44)) ** (1 / 0.725) * 25.4e-6 ** 2 / t

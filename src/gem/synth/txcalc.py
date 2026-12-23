"""Transmission-line calculator (spec §17, M20b): width <-> impedance, electrical <-> physical length.

Line types and models (the same ones the circuit simulation uses, so the numbers agree with GEM):

* microstrip - MSUB / MSUBW: Hammerstad-Jensen with Kirschning-Jansen dispersion and losses (skrf MLine,
  gem.circuit.models.mline_media) - frequency dependent;
* stripline  - any signal layer of a STACKUP: the 2D cross-section solver (quasi-static);
* cpwg       - grounded CPW on an MSUB or on L1 of a STACKUP: the 2D solver with the side grounds
  (default width max(2(W+2S), 2H)) - quasi-static.

Analysis gives Z0, eps_eff, lambda_g, phase constant, delay and loss at f; synthesis solves the width
(CPWG: the width for a given slot, or the slot for a given width) for Z0. Electrical length theta [deg]
and physical length L are related by theta = beta L (beta at f, with dispersion for microstrip).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from ..design import Substrate

C0 = 299_792_458.0
KINDS = {"microstrip": "Microstrip (MSUB/MSUBW, Hammerstad-Jensen + Kirschning-Jansen)",
         "stripline": "Stripline / inner layer (STACKUP layer, 2D field solver)",
         "cpwg": "Grounded CPW (MSUB or STACKUP L1, 2D field solver)"}


class TxError(ValueError):
    pass


@dataclass
class TxLine:
    kind: str
    sub: Substrate
    w: float
    s: float | None = None          # CPWG slot
    g: float | None = None          # CPWG side-ground width (None: default)
    layer: int = 1                  # stripline layer

    def label(self) -> str:
        t = f"W={self.w * 1e3:.4g} mm"
        if self.kind == "cpwg":
            t += f", S={self.s * 1e3:.4g} mm, G={self.ground() * 1e3:.4g} mm"
        if self.kind == "stripline":
            t += f", L{self.layer}"
        return t

    def ground(self) -> float:
        from ..elements.cpw import default_g, plane_height
        return self.g or default_g(self.w, self.s, plane_height(self.sub))


@dataclass
class Result:
    f: float
    z0: complex
    eps_eff: float
    beta: float                     # rad/m
    alpha_db_m: float               # dB/m (conductor + dielectric)
    notes: list[str] = field(default_factory=list)

    @property
    def lambda_g(self) -> float:
        return 2 * math.pi / self.beta

    @property
    def delay_ps_mm(self) -> float:
        return math.sqrt(self.eps_eff) / C0 * 1e9      # ps/mm

    def length_for(self, theta_deg: float) -> float:
        return math.radians(theta_deg) / self.beta

    def theta_for(self, length: float) -> float:
        return math.degrees(self.beta * length)


def _check(line: TxLine):
    if line.kind not in KINDS:
        raise TxError(f"unknown line type '{line.kind}' (valid: {', '.join(KINDS)})")
    stk = getattr(line.sub, "stackup", None)
    if line.kind == "stripline" and stk is None:
        raise TxError("stripline needs a STACKUP substrate")
    if line.kind == "microstrip" and stk is not None:
        h, er, td = stk.microstrip_equivalent(1)
        line.sub = Substrate(line.sub.name, er, h, stk.t, td, stk.cond)
    if line.kind == "cpwg" and not line.s:
        raise TxError("CPWG needs the slot width S")
    if line.w <= 0:
        raise TxError("width must be positive")


def analyse(line: TxLine, f: float) -> Result:
    """Line parameters at frequency f."""
    import skrf as rf
    _check(line)
    freq = rf.Frequency.from_f([f], unit="Hz")
    if line.kind == "microstrip":
        from ..circuit.models import mline_media
        m = mline_media(freq, line.w, line.sub)
        z0 = complex(np.asarray(m.z0_characteristic)[0])
        g = complex(np.asarray(m.gamma)[0])
        ee = float(np.real(np.asarray(m.ep_reff_f)[0]))
        notes = ["Hammerstad-Jensen + Kirschning-Jansen dispersion (as MLIN)"]
    else:
        from ..circuit import cross2d as X
        if line.kind == "stripline":
            stk = line.sub.stackup
            strips = [X.Strip(line.layer, -line.w / 2, line.w / 2)]
            notes = [f"2D field solver, L{line.layer} ({stk.kind_of(line.layer)}), quasi-static"]
        else:
            from ..elements.cpw import stackup_of, strips as cpw_strips
            stk = stackup_of(line.sub)
            strips = cpw_strips(line.w, line.s, line.ground())
            notes = ["2D field solver with the side grounds, quasi-static (no dispersion)"]
        zp, yp = X.per_unit_length(stk, strips, np.array([f]))
        z, y = zp[0, 0, 0], yp[0, 0, 0]
        z0, g = complex(np.sqrt(z / y)), complex(np.sqrt(z * y))
        c, c0 = X.capacitance(stk, strips)
        ee = float(c[0, 0].real / c0[0, 0])
    return Result(f, z0, ee, float(g.imag), float(g.real * 20 / math.log(10)), notes)


def _z_static(line: TxLine, refine: float = 1.0) -> float:
    """Lossless quasi-static Z0 of a 2D-solver line (synthesis: no conductor-loss solves)."""
    from ..circuit import cross2d as X
    if line.kind == "stripline":
        stk, strips = line.sub.stackup, [X.Strip(line.layer, -line.w / 2, line.w / 2)]
    else:
        from ..elements.cpw import stackup_of, strips as cpw_strips
        stk, strips = stackup_of(line.sub), cpw_strips(line.w, line.s, line.ground())
    c, c0 = X.capacitance(stk, strips, refine)
    return 1 / (C0 * math.sqrt(c[0, 0].real * c0[0, 0]))


def synthesize(line: TxLine, z0: float, f: float, solve: str = "w") -> TxLine:
    """Line with Re Z0 = z0 at f: solve the width (solve='w') or, for CPWG, the slot (solve='s')."""
    from scipy.optimize import brentq
    _check(line)
    h = line.sub.h if getattr(line.sub, "stackup", None) is None else min(line.sub.stackup.h)

    def zfor(v, refine=0.15):
        trial = TxLine(line.kind, line.sub, v if solve == "w" else line.w,
                       v if solve == "s" else line.s, line.g, line.layer)
        if line.kind == "microstrip":
            return analyse(trial, f).z0.real - z0
        return _z_static(trial, refine) - z0      # 2D solver: bracket on a coarse grid, polish below
    lo, hi = (0.02 * h, 40 * h) if solve == "w" else (0.01 * h, 10 * max(h, line.w))
    try:
        flo, fhi = zfor(lo), zfor(hi)
    except ValueError as e:
        raise TxError(str(e)) from None
    if flo * fhi > 0:
        raise TxError(f"{z0:g} ohm is outside the range {min(flo, fhi) + z0:.1f}-{max(flo, fhi) + z0:.1f} ohm "
                      f"for {'W' if solve == 'w' else 'S'} {lo * 1e3:.3g}-{hi * 1e3:.3g} mm")
    x1 = brentq(lambda lv: zfor(math.exp(lv)), math.log(lo), math.log(hi), xtol=1e-6 if line.kind == "microstrip"
                else 1e-3)
    if line.kind != "microstrip":                 # secant steps on the normal grid (Z0 within 0.01 %)
        x0, x1 = x1, x1 + 0.02
        f0, f1 = zfor(math.exp(x0), 1.0), zfor(math.exp(x1), 1.0)
        for _ in range(6):
            if abs(f1) < 1e-4 * z0 or f1 == f0:
                break
            x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
            f1 = zfor(math.exp(x1), 1.0)
    v = math.exp(x1)
    return TxLine(line.kind, line.sub, v if solve == "w" else line.w, v if solve == "s" else line.s, line.g,
                  line.layer)


def report(line: TxLine, r: Result, theta: float | None = None, length: float | None = None) -> str:
    out = [f"{KINDS[line.kind]}", f"  {line.label()} at {r.f / 1e9:g} GHz:",
           f"  Z0 {r.z0.real:.3f} {r.z0.imag:+.3f}j ohm, eps_eff {r.eps_eff:.4f}, lambda_g {r.lambda_g * 1e3:.3f} mm,",
           f"  beta {math.degrees(r.beta) / 1e3:.4f} deg/mm, delay {r.delay_ps_mm:.3f} ps/mm, loss {r.alpha_db_m / 1e3:.4f} dB/mm"]
    if theta is not None:
        out.append(f"  {theta:g} deg -> L = {r.length_for(theta) * 1e3:.4f} mm")
    if length is not None:
        out.append(f"  L = {length * 1e3:g} mm -> {r.theta_for(length):.3f} deg, loss "
                   f"{r.alpha_db_m * length:.4f} dB")
    out += [f"  ({n})" for n in r.notes]
    return "\n".join(out)

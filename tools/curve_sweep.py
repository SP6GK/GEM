"""openEMS characterisation of the 90° curved bend MCURVE (spec §9.1, M7).

For each (Er, W/H, R/W) case: P1 - MLIN(W, 10H) - MCURVE(W, 90°, R) - MLIN(W, 10H) - P2,
lossless, sheet metal, both ports excited, at mesh refinement 1 and 2 (staircased arcs converge
slowly; the two runs allow a Richardson estimate). The feeds are de-embedded
with the line measured on the *passive* port section (smoothed: median Z,
quadratic beta/f), and the curve's 2-port is stored renormalised to that line
impedance, so a perfect line would give S11 = 0.

Usage: .venv/bin/python tools/curve_sweep.py OUT.json [--stage1] [--points "er,u,rw;..."] [--refines 1,2]
       .venv/bin/python tools/curve_sweep.py --analyse OUT.json
       .venv/bin/python tools/curve_sweep.py --emit OUT.json src/gem/circuit/curve_table.py
Results are appended case by case (resumable).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import skrf as rf

warnings.simplefilter("ignore")
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep   # noqa: E402
from gem.em.openems import plan, simulate     # noqa: E402
from gem.layout.placer import place           # noqa: E402

H = 1.6e-3
LF = 10 * H
ERS = (2.2, 4.4, 10.0)
US = (0.5, 1.0, 1.9, 3.0)
RWS = (1.0, 1.5, 2.0, 3.0, 5.0)
REFINES = (1.0, 2.0)


def curve_design(er: float, u: float, rw: float, angle: float = 90.0) -> Design:
    w = u * H
    sub = Substrate("SUB1", er, H, 0.0, 0.0, 5.8e7)
    els = [Element("TL1", "MLIN", {"W": w, "L": LF}, {"1": "a", "2": "b"}, "SUB1"),
           Element("BN1", "MCURVE", {"W": w, "Angle": angle, "Radius": rw * w}, {"1": "b", "2": "c"}, "SUB1"),
           Element("TL2", "MLIN", {"W": w, "L": LF}, {"1": "c", "2": "d"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("BN1", "1")]),
            "c": Net("c", [("BN1", "2"), ("TL2", "1")]), "d": Net("d", [("TL2", "2"), ("P2", "1")])}
    ports = [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "d")]
    em = EMSetup(losses=False, excite="all")
    return Design("curve", {"SUB1": sub}, els, nets, ports, Sweep(100e6, 3e9, 59), em)


def deembed(net: rf.Network, zl: np.ndarray, gamma: np.ndarray) -> tuple[rf.Network, float, np.ndarray]:
    """Curve 2-port (full EM matrix, PORT-referenced) with the feeds removed, renormalised to the
    smoothed measured line."""
    f = net.f
    k = (f > 0.3e9) & (f < 2.9e9)
    z = float(np.median(np.real(zl[k])))
    c = np.polyfit(f[k], np.imag(gamma[k]) / f[k], 2)
    beta = np.polyval(c, f) * f
    em = net
    line = rf.media.DefinedGammaZ0(frequency=em.frequency, z0_port=50, z0=z, gamma=1j * beta).line(LF, "m")
    cv = line.inv ** em ** line.inv
    cv.renormalize(z)
    return cv, z, beta


def main(argv: list[str]) -> int:
    out = Path(argv[0])
    cases = list(itertools.product(ERS, US, RWS))
    if "--stage1" in argv:
        cases = [(4.4, u, rw) for u in US for rw in RWS]
    if "--points" in argv:
        cases = [tuple(float(v) for v in p.split(",")) for p in argv[argv.index("--points") + 1].split(";") if p]
    refines = REFINES
    if "--refines" in argv:                  # convergence check, e.g. --refines 3
        refines = tuple(float(v) for v in argv[argv.index("--refines") + 1].split(","))
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(c["er"], c["u"], c["rw"], c["refine"]) for c in done}
    work = out.parent / f"{out.stem}_runs"
    for er, u, rw in cases:
        for r in refines:
            if (er, u, rw, r) in have:
                continue
            d = curve_design(er, u, rw)
            lay, _ = place(d)
            pl, _ = plan(d, lay, refine=r)
            t0 = time.time()
            lines: dict = {}
            net, _ = simulate(d, lay, pl, work / f"er{er}_u{u}_rw{rw}_r{r:g}", progress=lambda *a: None,
                              port_lines=lines)
            cv, z, beta = deembed(net, *lines[2])                    # passive port's line
            rec = {"er": er, "u": u, "rw": rw, "refine": r, "z_line": z, "f": list(net.f),
                   "beta": list(beta), "s11": [[v.real, v.imag] for v in cv.s[:, 0, 0]],
                   "s21": [[v.real, v.imag] for v in cv.s[:, 1, 0]], "cells": pl.cells,
                   "seconds": time.time() - t0}
            done.append(rec)
            out.write_text(json.dumps(done))
            k15, k3 = int(np.argmin(abs(net.f - 1.5e9))), -1
            print(f"er={er:4.1f} u={u:3.1f} R/W={rw:3.1f} refine {r:g}: |S11| {cv.s_db[k15, 0, 0]:6.1f} / "
                  f"{cv.s_db[k3, 0, 0]:6.1f} dB @1.5/3 GHz, Zline {z:.1f}  {pl.cells / 1e6:.2f} Mc "
                  f"{rec['seconds']:.0f} s", flush=True)
    return 0




# ---------------------------------------------------------------- analysis
BAND = (0.5e9, 2.5e9)        # below the -42 dB straight-line floor region limit (spec §8.4)


def _line_s(zc: float, kt: float, theta0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """S11, S21 of a lossless uniform line of normalised impedance zc and length kt * theta0."""
    th = kt * theta0
    den = 2 * zc * np.cos(th) + 1j * (zc ** 2 + 1) * np.sin(th)
    return 1j * (zc ** 2 - 1) * np.sin(th) / den, 2 * zc / den


def equivalent_line(rec: dict) -> dict:
    """Least-squares fit of the curve's 2-port (in BAND) by a uniform line.

    zc = Zc / Z_line and k_theta = theta_c / (beta R theta) (R centreline radius).
    Returns the fit, the residual max |dS11| and max |S21 phase error|.
    """
    from scipy.optimize import least_squares
    f = np.array(rec["f"])
    k = (f >= BAND[0]) & (f <= BAND[1])
    s11 = np.array([complex(*v) for v in rec["s11"]])[k]
    s21 = np.array([complex(*v) for v in rec["s21"]])[k]
    theta0 = np.array(rec["beta"])[k] * rec["rw"] * rec["u"] * H * np.pi / 2

    def resid(p):
        m11, m21 = _line_s(p[0], p[1], theta0)
        d = np.concatenate([m11 - s11, m21 - s21])
        return np.concatenate([d.real, d.imag])
    zc, kt = least_squares(resid, [1.0, 1.0]).x
    m11, m21 = _line_s(zc, kt, theta0)
    return {"zc": float(zc), "kt": float(kt), "ds11": float(np.max(np.abs(m11 - s11))),
            "dph": float(np.max(np.abs(np.degrees(np.angle(m21 / s21))))),
            "s11_max": float(np.max(np.abs(s11)))}


def analyse(path: Path) -> list[dict]:
    """Per case: fitted (zc, k_theta) at each refinement and the first-order
    Richardson estimate X = 2 X(h/2) - X(h) (staircased arcs converge ~ h)."""
    data = json.loads(Path(path).read_text())
    out = []
    for key in sorted({(d["er"], d["u"], d["rw"]) for d in data}):
        recs = {d["refine"]: d for d in data if (d["er"], d["u"], d["rw"]) == key}
        row = {"er": key[0], "u": key[1], "rw": key[2]}
        for r, rec in recs.items():
            fit = equivalent_line(rec)
            row.update({f"{n}_{r:g}": v for n, v in fit.items()})
        if 1.0 in recs and 2.0 in recs:
            row["zc"] = 2 * row["zc_2"] - row["zc_1"]
            row["kt"] = 2 * row["kt_2"] - row["kt_1"]
        out.append(row)
    return out


EMIT_HEADER = '''"""EM-characterised 90 deg curved bend MCURVE (generated by tools/curve_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, feeds 10H de-embedded with the measured line;
equivalent uniform line fitted over 0.5-2.5 GHz, Richardson-extrapolated from
meshes 1x and 2x. ZC[i][j][k] = Zc / Z0(W), KT[i][j][k] = theta / (beta R theta_bend)
for ER[i], U[j] (= W/H), RW[k] (= R/W, R centreline radius).
Source data: docs/data/curve_em_sheet.json.
"""
'''


def emit(src: Path, dst: Path) -> None:
    rows = {(r["er"], r["u"], r["rw"]): r for r in analyse(src) if "zc" in r}
    ers = [er for er in ERS if all((er, u, rw) in rows for u in US for rw in RWS)]
    if not ers:
        raise SystemExit("no complete Er plane in the data")
    zc = [[[round(rows[(er, u, rw)]["zc"], 5) for rw in RWS] for u in US] for er in ers]
    kt = [[[round(rows[(er, u, rw)]["kt"], 5) for rw in RWS] for u in US] for er in ers]
    dst.write_text(EMIT_HEADER + f"ER = {tuple(ers)!r}\nU = {US!r}\nRW = {RWS!r}\nZC = {zc!r}\nKT = {kt!r}\n")
    print(f"wrote {dst}: Er planes {ers}")


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "--analyse":
    for r in analyse(Path(sys.argv[2])):
        print(f"er={r['er']:4.1f} u={r['u']:3.1f} R/W={r['rw']:3.1f}: zc {r.get('zc_1', 0):.4f} / {r.get('zc_2', 0):.4f}"
              f" -> {r.get('zc', float('nan')):.4f};  k_theta {r.get('kt_1', 0):.4f} / {r.get('kt_2', 0):.4f}"
              f" -> {r.get('kt', float('nan')):.4f};  fit residual |dS11| {20 * np.log10(r.get('ds11_2', 1e-9)):.1f} dB"
              f" (|S11| max {20 * np.log10(r.get('s11_max_2', 1e-9)):.1f} dB), phase {r.get('dph_2', 0):.2f} deg")
elif __name__ == "__main__" and len(sys.argv) > 3 and sys.argv[1] == "--emit":
    emit(Path(sys.argv[2]), Path(sys.argv[3]))
elif __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

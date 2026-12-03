"""openEMS characterisation of a via at the end of a microstrip line (spec §9.1, MVIA).

For each case: P1 - MLIN(W, 10H) - MVIA(D, Pad), lossless, sheet metal, H = 1.6 mm,
ViaCells uniform cells across the drill. The feed is de-embedded with the line
impedance and propagation constant openEMS measures on the port section (as in
tools/gap_sweep.py); the remaining 1-port is the via seen from the pad centre
(GEM's MVIA reference plane): Z = 50 (1+G)/(1-G). L_eff = Im Z / w averaged over
BAND (quasi-static range), R = Re Z (numerical, ~0).

Usage: .venv/bin/python tools/via_sweep.py OUT.json [--refine R] [--via-cells N] [--points "er,u,dh,p;..."]
       .venv/bin/python tools/via_sweep.py --emit docs/data/via_em.json src/gem/circuit/via_table.py
Case key: er, u = W/H, dh = D/H, p = Pad/D (Pad = max(p*D, ...)). Results are appended case by
case (resumable); each record also stores the Goldfarb-Pucel inductance for comparison.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import skrf as rf

warnings.simplefilter("ignore")
from gem.circuit import models as cm     # noqa: E402
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep   # noqa: E402
from gem.em.openems import plan, simulate     # noqa: E402
from gem.layout.placer import place           # noqa: E402

H = 1.6e-3
MU0 = 4e-7 * math.pi
ERS = (4.4,)
US = (0.5, 1.0, 2.0, 4.0)            # W/H
DHS = (0.125, 0.25, 0.5)             # D/H
PS = (2.0,)                          # Pad/D
BAND = (0.4e9, 2.4e9)
LF = 10 * H


def via_design(er: float, u: float, dh: float, p: float, via_cells: int = 8, end_db: float = -40.0) -> Design:
    w, d = u * H, dh * H
    sub = Substrate("SUB1", er, H, 0.0, 0.0, 5.8e7)
    els = [Element("TL1", "MLIN", {"W": w, "L": LF}, {"1": "a", "2": "b"}, "SUB1"),
           Element("VIA1", "MVIA", {"D": d, "Pad": p * d}, {"1": "b"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("VIA1", "1")])}
    zp = round(cm.hj_single(u, er)[0], 2)          # port referenced to the line: small de-embedding mismatch
    em = EMSetup(losses=False, excite="all", metal_model="sheet", via_cells=via_cells, end_crit_db=end_db)
    return Design("via", {"SUB1": sub}, els, nets, [Port(1, "P1", zp, "a")], Sweep(100e6, 3e9, 59), em)


def thru_line(er: float, u: float, refine: float, work: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(f, Z_line, gamma) of a matched line W measured on a passive port (P1 - MLIN(2*LF) - P2), same mesh
    rules. The via run's own (excited) port sees a standing wave: its line measurement is biased by
    0.3-0.4 % in beta and fails where a voltage null reaches the probes."""
    work.mkdir(parents=True, exist_ok=True)
    npz = work / f"thru_er{er}_u{u}_r{refine}.npz"
    if not npz.exists():
        w = u * H
        sub = Substrate("SUB1", er, H, 0.0, 0.0, 5.8e7)
        zp = round(cm.hj_single(u, er)[0], 2)
        els = [Element("TL1", "MLIN", {"W": w, "L": 2 * LF}, {"1": "a", "2": "b"}, "SUB1")]
        nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("P2", "1")])}
        d = Design("thru", {"SUB1": sub}, els, nets, [Port(1, "P1", zp, "a"), Port(2, "P2", zp, "b")],
                   Sweep(100e6, 3e9, 59), EMSetup(losses=False, excite="1", metal_model="sheet"))
        lay, _ = place(d)
        pl, _ = plan(d, lay, refine=refine)
        lines: dict = {}
        net, _ = simulate(d, lay, pl, work / npz.stem, progress=lambda *a: None, port_lines=lines)
        np.savez_compressed(npz, f=net.f, zl=lines[2][0], g=lines[2][1])
    z = np.load(npz)
    return z["f"], z["zl"], z["g"]


def l_of_f(raw, ref) -> tuple[np.ndarray, np.ndarray]:
    """(f, L(f)) at the pad centre from the excited port's raw v, i at its measurement plane:
    reflection with the reference line impedance Z(f), de-embedded over (measurement plane ->
    reference plane -> pad centre) with the reference beta (quadratic fits of the matched line)."""
    f, v, i, shift = raw
    f_r, zl_r, g_r = ref
    k = (f_r > 0.2e9) & (f_r < 2.95e9)
    c = np.polyfit(f_r[k], np.imag(g_r[k]) / f_r[k], 2)
    cz = np.polyfit(f_r[k], np.real(zl_r[k]), 2)       # Z(f): a constant (median) Z leaves a standing-
    z = np.polyval(cz, f)                               # wave ripple of +-10 % in L on high-Z lines
    beta = np.polyval(c, f) * f
    gm = (v - z * i) / (v + z * i)
    g = gm * np.exp(2j * beta * (shift + LF))
    return f, np.imag(z * (1 + g) / (1 - g)) / (2 * np.pi * f)


def extract(raw, ref) -> tuple[float, float, int]:
    """(L_eff [H], relative slope of L over BAND [1/GHz], number of points): mean of L(f) over BAND."""
    f, lf = l_of_f(raw, ref)
    k = (f >= BAND[0]) & (f <= BAND[1])
    c = np.polyfit(f[k] / 1e9, lf[k], 1)
    return float(np.mean(lf[k])), float(c[0] / np.mean(lf[k])), int(k.sum())


def run(er, u, dh, p, work: Path, refine: float = 1.0, via_cells: int = 8, end_db: float = -40.0) -> dict:
    d = via_design(er, u, dh, p, via_cells, end_db)
    lay, _ = place(d)
    pl, _ = plan(d, lay, refine=refine)
    t0 = time.time()
    lines: dict = {}
    tag = f"er{er}_u{u}_dh{dh}_p{p}_r{refine}_v{via_cells}_e{-end_db:g}"
    raw_d: dict = {}
    net, _ = simulate(d, lay, pl, work / tag, progress=lambda *a: None, port_lines=lines, port_raw=raw_d)
    v, i, shift = raw_d[1]
    np.savez_compressed(work / f"{tag}.npz", f=net.f, s=net.s, z0=net.z0, zl=lines[1][0], g=lines[1][1],
                        v=v, i=i, shift=shift)
    raw = (net.f, v, i, float(shift))
    ref = thru_line(er, u, refine, work)
    lv, slope, npts = extract(raw, ref)
    f, lf = l_of_f(raw, ref)
    lgp = cm.via_inductance(H, dh * H)
    return {"er": er, "u": u, "dh": dh, "p": p, "refine": refine, "via_cells": via_cells, "end_db": end_db,
            "L": lv, "slope": slope, "points": npts, "L_gp": lgp, "cells": pl.cells, "seconds": time.time() - t0,
            "Lf": [[float(a), float(b)] for a, b in zip(f[::4], lf[::4])]}


FINAL = {"refine": 2.0, "via_cells": 4}     # mesh of the table (refine 1 under-resolves thin vias)

EMIT_HEADER = '''"""EM-characterised via inductance at a line end (generated by tools/via_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, Er = 4.4, H = 1.6 mm, mesh refine 2 with ViaCells 4 (+ the pad rule of
gem.em.openems), feed 10H de-embedded with a separately simulated matched line; reference plane = pad
centre (GEM's MVIA pin). LN_K[i][j] = ln(L_EM / L_Goldfarb-Pucel) for U[i] (= W/H), DH[j] (= D/H),
Pad = 2*D. Source data: docs/data/via_em.json.
"""
'''


def emit(src: Path, dst: Path) -> None:
    data = json.loads(src.read_text())
    best = {}
    for d in data:
        if all(d.get(k) == v for k, v in FINAL.items()) and d["er"] == 4.4 and d["p"] == 2.0:
            best[(d["u"], d["dh"])] = d["L"] / d["L_gp"]
    # W/H 0.5, D/H 0.5: drill as wide as the line, pad twice as wide - the pad swallows the line end and
    # the 1-port extraction fails (L 11 -> 322 pH over the band); filled with the mean of its neighbours
    best[(0.5, 0.5)] = (best[(0.5, 0.25)] + best[(1.0, 0.5)]) / 2
    rows = [[round(math.log(best[(u, dh)]), 5) for dh in DHS] for u in US]
    dst.write_text(EMIT_HEADER + "# LN_K[0][2] (W/H 0.5, D/H 0.5) is the mean of its neighbours (not measurable)\n"
                   + f"U = {US!r}\nDH = {DHS!r}\nLN_K = {rows!r}\n")


def reextract(out: Path) -> None:
    """Recompute L, slope, R, L(f) of every record from its saved raw data (extraction changes)."""
    done = json.loads(out.read_text())
    work = out.parent / f"{out.stem}_runs"
    for rec in done:
        tag = (f"er{rec['er']}_u{rec['u']}_dh{rec['dh']}_p{rec['p']}_r{rec['refine']}_v{rec['via_cells']}"
               f"_e{-rec.get('end_db', -40.0):g}")
        npz = work / f"{tag}.npz"
        if not npz.exists():
            continue
        z = np.load(npz)
        if "v" not in z:
            continue
        raw = (z["f"], z["v"], z["i"], float(z["shift"]))
        ref = thru_line(rec["er"], rec["u"], rec["refine"], work)
        rec["L"], rec["slope"], rec["points"] = extract(raw, ref)
        rec.pop("R", None)
        f, lf = l_of_f(raw, ref)
        rec["Lf"] = [[float(a), float(b)] for a, b in zip(f[::4], lf[::4])]
    out.write_text(json.dumps(done, indent=1))


def main(argv: list[str]) -> int:
    if argv[0] == "--emit":
        emit(Path(argv[1]), Path(argv[2]))
        return 0
    if argv[0] == "--reextract":
        reextract(Path(argv[1]))
        return 0
    out = Path(argv[0])
    refine = float(argv[argv.index("--refine") + 1]) if "--refine" in argv else 1.0
    vc = int(argv[argv.index("--via-cells") + 1]) if "--via-cells" in argv else 8
    end_db = float(argv[argv.index("--end-crit") + 1]) if "--end-crit" in argv else -40.0
    cases = list(itertools.product(ERS, US, DHS, PS))
    if "--points" in argv:
        spec = argv[argv.index("--points") + 1]
        cases = [tuple(float(v) for v in q.split(",")) for q in spec.split(";") if q]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(c["er"], c["u"], c["dh"], c["p"], c["refine"], c["via_cells"], c.get("end_db", -40.0)) for c in done}
    work = out.parent / f"{out.stem}_runs"
    for er, u, dh, p in cases:
        if (er, u, dh, p, refine, vc, end_db) in have:
            continue
        rec = run(er, u, dh, p, work, refine, vc, end_db)
        done.append(rec)
        out.write_text(json.dumps(done, indent=1))
        print(f"er={er:4.1f} u={u:4.2f} D/H={dh:5.3f} Pad/D={p:3.1f} refine={refine:g} cells={vc} end={end_db:g}: "
              f"L {rec['L'] * 1e12:7.1f} pH (GP {rec['L_gp'] * 1e12:6.1f}, x{rec['L'] / rec['L_gp']:5.3f}) "
              f"slope {rec['slope'] * 100:+.1f} %/GHz ({rec['points']} pts)  {rec['cells'] / 1e6:.2f} Mc "
              f"{rec['seconds']:.0f} s", flush=True)
        print("   L(f) pH:", " ".join(f"{a / 1e9:.1f}:{b * 1e12:.0f}" for a, b in rec["Lf"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

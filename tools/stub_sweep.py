"""openEMS characterisation of the microstrip radial stub MRSTUB (spec §9.1, §13 Q15).

Each case (W = Wi/H, L/H, Angle, Er; H = 1.6 mm): P1 - MLIN(Wi, 10H) - MRSTUB, lossless, sheet metal. The 1-port has
|S11| = 1, so the reflection is taken from the raw v, i of the port section with the impedance and phase constant of a
separately simulated matched line of the same width, mesh and frequency range (as in tools/via_sweep.py), and moved to
GEM's MRSTUB pin. The sweep stops at 1.5, 3, 6 or 12 GHz: the first that is at least 1.4 x the stub's series resonance.

`fit` describes the reactance over BAND x f_res by a radial line in the substrate's Er with fringing as extra copper: a strip dw
along each straight side and dr at the rim (units of H). A sector of angle A widened by 2 dw is the radial line with all
radii moved by 2 dw / A, so the March closed form still holds.

Usage: .venv/bin/python tools/stub_sweep.py OUT.json [--refine R] [--jobs 1] [--threads 8] [--points "u,l,angle,er;..."]
       .venv/bin/python tools/stub_sweep.py --analyse OUT.json
       .venv/bin/python tools/stub_sweep.py --emit OUT.json src/gem/circuit/stub_table.py
Resumable: finished cases are kept in OUT.json, matched lines in OUT_runs/thru_*.json.
"""
from __future__ import annotations

import itertools
import json
import math
import multiprocessing as mp
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.simplefilter("ignore")
H = 1.6e-3
LF = 10 * H
US = (0.5, 1.5)                                 # Wi/H
LS = (3.0, 7.0, 16.0)                           # L/H
ANGLES = (30.0, 60.0, 120.0)
ERS = (2.2, 4.4, 10.0)
FMAX = (1.5e9, 3e9, 6e9, 12e9)
BAND = (0.3, 1.15)                              # fitted range in units of the series resonance


def substrate(er: float):
    from gem.design import Substrate
    return Substrate("SUB1", er, H, 0.0, 0.0, 5.8e7)


def fringed(f, u: float, l: float, angle: float, er: float, dw: float, dr: float) -> np.ndarray:
    """Reactance of the radial line with fringing widths dw (sides) and dr (rim), in units of H."""
    from gem.circuit import radial
    a = math.radians(angle)
    ri, ro = radial.radii(u * H, l * H, a)
    r0 = 2 * dw * H / a
    k = 2 * np.pi * np.asarray(f) * math.sqrt(er) / radial.C0
    return np.imag(radial.march_zin(k, ri + r0, ro + dr * H + r0, a, er, H))


def march(f, u: float, l: float, angle: float, er: float) -> np.ndarray:
    """Reactance of the plain March model (M6), which has no fringing at the sides."""
    from gem.circuit import radial
    from gem.circuit import models as cm
    a, s = math.radians(angle), substrate(er)
    ri, ro = radial.radii(u * H, l * H, a)
    roe = ro * math.sqrt(1 + 2 * H / (math.pi * er * ro) * (math.log(math.pi * ro / (2 * H)) + 1.7726))
    _, ee = cm.hj_single((ro + ri) * math.sin(a / 2) / s.h, er)
    return np.imag(radial.march_zin(2 * np.pi * np.asarray(f) * math.sqrt(ee) / radial.C0, ri, roe, a, ee, H))


def f_res(u, l, angle, er) -> float:
    from scipy.optimize import brentq
    f = np.linspace(0.05e9, 30e9, 4000)
    x = march(f, u, l, angle, er)
    i = int(np.argmax(x > 0))
    return float(brentq(lambda v: march(np.array([v]), u, l, angle, er)[0], f[i - 1], f[i]))


def f_max(u, l, angle, er) -> float:
    return next((v for v in FMAX if v >= 1.4 * f_res(u, l, angle, er)), FMAX[-1])


def design(u: float, er: float, fm: float, stub: tuple[float, float] | None):
    from gem.circuit import models as cm
    from gem.design import Design, Element, EMSetup, Net, Port, Sweep
    w, zp = u * H, round(cm.hj_single(u, er)[0], 2)
    els = [Element("TL1", "MLIN", {"W": w, "L": LF if stub else 2 * LF}, {"1": "a", "2": "b"}, "SUB1")]
    ports, end = [Port(1, "P1", zp, "a")], ("P2", "1")
    if stub:
        els.append(Element("RS1", "MRSTUB", {"Wi": w, "L": stub[0] * H, "Angle": stub[1]}, {"1": "b"}, "SUB1"))
        end = ("RS1", "1")
    else:
        ports.append(Port(2, "P2", zp, "b"))
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), end])}
    return Design("stub", {"SUB1": substrate(er)}, els, nets, ports, Sweep(fm / 60, fm, 60),
                  EMSetup(losses=False, excite="1"))


def em_run(d, folder: Path, refine: float):
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    lay, dg = place(d)
    bad = [x.message for x in dg if x.level in ("warning", "error")]
    if lay is None or bad:
        raise RuntimeError(f"placement: {bad or dg}")
    pl, _ = plan(d, lay, refine=refine)
    lines, raw = {}, {}
    net, dg = simulate(d, lay, pl, folder, progress=lambda *a: None, port_lines=lines, port_raw=raw)
    if net is None:
        raise RuntimeError(f"EM: {dg}")
    return net, lines, raw, pl, [str(x) for x in dg if x.level == "warning"]


def thru(u: float, er: float, fm: float, refine: float, work: Path) -> dict:
    """Z(f) and beta(f)/f (quadratic fits) of the matched line, read at its passive port."""
    p = work / f"thru_u{u:g}_er{er:g}_f{fm / 1e9:g}_r{refine:g}.json"
    if not p.exists():
        work.mkdir(parents=True, exist_ok=True)
        net, lines, *_ = em_run(design(u, er, fm, None), work / p.stem, refine)
        f, (z, g) = net.f, lines[2]
        k = (f > 0.12 * fm) & (f < 0.97 * fm)
        p.write_text(json.dumps({"z": np.polyfit(f[k], np.real(z[k]), 2).tolist(),
                                 "b": np.polyfit(f[k], np.imag(g[k]) / f[k], 2).tolist()}))
    return json.loads(p.read_text())


def run_case(job):
    c, refine, work, threads = job
    os.environ["GEM_EM_THREADS"] = str(threads)
    u, l, angle, er = c
    t0 = time.time()
    try:
        fm = f_max(*c)
        ref = thru(u, er, fm, refine, Path(work))
        net, _, raw, pl, warn = em_run(design(u, er, fm, (l, angle)), Path(work) / f"u{u:g}_l{l:g}_a{angle:g}_er{er:g}_r{refine:g}",
                                       refine)
        v, i, shift = raw[1]
        return c, {"u": u, "l": l, "angle": angle, "er": er, "refine": refine, "fmax": fm, "ref": ref, "f": net.f.tolist(),
                   "v": [[x.real, x.imag] for x in v], "i": [[x.real, x.imag] for x in i], "shift": float(shift),
                   "warn": warn, "cells": pl.cells, "sec": time.time() - t0}, None
    except Exception as e:                       # noqa: BLE001 - reported, the sweep continues
        return c, None, repr(e)


def reactance(r: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(f, X(f), |reflection|) at the MRSTUB pin; |reflection| = 1 is the check of the extraction."""
    f = np.array(r["f"])
    v, i = (np.array(r[k]) @ [1, 1j] for k in "vi")
    z, b = np.polyval(r["ref"]["z"], f), np.polyval(r["ref"]["b"], f) * f
    g = (v - z * i) / (v + z * i) * np.exp(2j * b * (r["shift"] + LF))
    k = (f > 0.11 * r["fmax"]) & (f < 0.97 * r["fmax"])
    p = np.exp(1j * np.angle(g))
    return f[k], np.imag(z * (1 + p) / (1 - p))[k], np.abs(g)[k]


def resonance(f, x) -> float:
    i = int(np.argmax(x > 0))
    return float(np.interp(0, x[i - 1:i + 1], f[i - 1:i + 1])) if i else math.nan


def fit(r: dict) -> dict:
    """dw, dr and the largest reflection phase error [rad] over BAND, referenced to the stub's own slope impedance."""
    from scipy.optimize import least_squares
    c = (r["u"], r["l"], r["angle"], r["er"])
    f, x, mag = reactance(r)
    fr = resonance(f, x)
    k = (f >= BAND[0] * fr) & (f <= BAND[1] * fr)
    f, x, mag = f[k], x[k], mag[k]
    zr = float(np.interp(0.5 * fr, f, np.abs(x)))
    ph = lambda q: 2 * np.arctan(q / zr)                                                   # noqa: E731
    q = least_squares(lambda p: ph(fringed(f, *c, *p)) - ph(x), [1.0, 0.1])
    return {"dw": float(q.x[0]), "dr": float(q.x[1]), "err": float(np.abs(q.fun).max()), "fr": fr, "fr0": f_res(*c),
            "mag": float(np.abs(mag - 1).max()), "err0": float(np.abs(ph(march(f, *c)) - ph(x)).max())}


def cases() -> list[tuple]:
    return list(itertools.product(US, LS, ANGLES, ERS))


def main(argv: list[str]) -> int:
    opt = lambda k, d: type(d)(argv[argv.index(k) + 1]) if k in argv else d              # noqa: E731
    out, refine, jobs, threads = Path(argv[0]), opt("--refine", 2.0), opt("--jobs", 1), opt("--threads", 8)
    todo = cases()
    if "--points" in argv:
        todo = [tuple(float(v) for v in p.split(",")) for p in opt("--points", "").split(";") if p]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(r["u"], r["l"], r["angle"], r["er"], r["refine"]) for r in done}
    todo = [c for c in todo if (*c, refine) not in have]
    work = (out.parent / f"{out.stem}_runs").resolve()
    print(f"{len(todo)} cases, {jobs} at a time, {threads} threads each", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=8) as pool:
        for n, (c, rec, err) in enumerate(pool.imap_unordered(run_case, [(c, refine, str(work), threads) for c in todo]), 1):
            if rec is None:
                print(f"FAILED {c}: {err}", flush=True)
                continue
            done.append(rec)
            tmp = out.with_suffix(".tmp")
            tmp.write_text(json.dumps(done))
            tmp.replace(out)
            q = fit(rec)
            print(f"[{n}/{len(todo)} {time.time() - t0:.0f}s] {c} r{refine:g} {rec['cells'] / 1e6:.2f} Mc {rec['sec']:.0f} s  "
                  f"dw {q['dw']:.3f} dr {q['dr']:+.3f} err {q['err0']:.3f} -> {q['err']:.3f} |G|-1 {q['mag']:.3f} "
                  f"{' '.join(rec['warn'])}", flush=True)
    return 0


EMIT_HEADER = '''"""EM-characterised microstrip radial stub MRSTUB (generated by tools/stub_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, H 1.6 mm, mesh refine 2, feed 10H de-embedded with separately simulated matched lines.
Fringing widths in units of H of a radial line in the substrate's Er, fitted over 0.3-1.15 x the stub's own resonance:
DW[k][a][l][u] along each straight side, DR[k][a][l][u] at the rim, for ER[k], ANGLE[a] [deg], L/H = LH[l], Wi/H = U[u].
Source data: docs/data/stub_em.json.
"""
'''


def emit(src: Path, dst: Path) -> None:
    q = {(r["u"], r["l"], r["angle"], r["er"]): fit(r) for r in json.loads(src.read_text()) if r["refine"] == 2.0}
    missing = [c for c in cases() if c not in q]
    if missing:
        raise SystemExit(f"missing cases: {missing}")
    tab = {n: [[[[round(q[u, l, a, er][n], 4) for u in US] for l in LS] for a in ANGLES] for er in ERS] for n in ("dw", "dr")}
    dst.write_text(EMIT_HEADER + f"U = {US!r}\nLH = {LS!r}\nANGLE = {ANGLES!r}\nER = {ERS!r}\n"
                   f"DW = {tab['dw']!r}\nDR = {tab['dr']!r}\n")
    print(f"wrote {dst}; largest phase error of the fit {max(q[c]['err'] for c in cases()):.3f} rad")


def analyse(path: Path) -> None:
    for r in sorted(json.loads(path.read_text()), key=lambda r: (r["er"], r["u"], r["angle"], r["l"], r["refine"])):
        q = fit(r)
        print(f"er {r['er']:g} u {r['u']:g} A {r['angle']:g} L/H {r['l']:g} r{r['refine']:g}: dw {q['dw']:.4f} dr {q['dr']:+.4f} "
              f"phase err {q['err0']:.3f} -> {q['err']:.4f}  f_res {q['fr'] / 1e9:.4f} GHz (March {q['fr0'] / 1e9:.4f}) "
              f"|G|-1 {q['mag']:.4f}")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print(__doc__)
    elif sys.argv[1].startswith("--") and sys.argv[1] not in ("--analyse", "--emit"):
        raise SystemExit(f"unknown option {sys.argv[1]}; see --help")
    elif sys.argv[1] == "--analyse":
        analyse(Path(sys.argv[2]))
    elif sys.argv[1] == "--emit":
        emit(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit(main(sys.argv[1:]))

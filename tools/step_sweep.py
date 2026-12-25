"""openEMS characterisation of the microstrip width step MSTEP (spec §9.1, §13 Q8).

Each case (u1 = W1/H <= u2 = W2/H, Er; H = 1.6 mm, 1 mm above W/H 8): P1 - MLIN(W1, 10H) - MSTEP - MLIN(W2, 10H) - P2, lossless,
sheet metal, both ports excited. u1 = u2 is a straight line ("thru"): it calibrates the phase constant that the
port sections read (a few 0.1 % low), as in tools/disc_sweep.py. The feeds are removed with the calibrated phase
constants of the case's own mesh, S is referenced to the measured line impedances, and an ideal impedance step
with reference-plane shifts d1, d2 (units of H) is fitted over BAND.

Usage: .venv/bin/python tools/step_sweep.py OUT.json [--refine R] [--jobs 3] [--threads N] [--points "u1,u2,er;..."]
       .venv/bin/python tools/step_sweep.py --analyse OUT.json
       .venv/bin/python tools/step_sweep.py --emit OUT.json src/gem/circuit/step_table.py
Resumable: finished cases are kept in OUT.json. Cases with u1 > u2 are mirrors (not simulated).
"""
from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.simplefilter("ignore")
H = 1.6e-3
US = (0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 14.0, 24.0)          # W/H
ERS = (2.2, 4.4, 10.0)
BAND = (0.5e9, 2.5e9)


def height(u1: float, u2: float) -> float:
    """Substrate height of a case: thinner for very wide lines, which would not stay quasi-TEM over BAND."""
    return H if max(u1, u2) <= 8 else 1e-3


def step_design(u1: float, u2: float, er: float):
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    h = height(u1, u2)
    w1, w2, lf = u1 * h, u2 * h, 10 * h
    thru = u1 == u2
    els = [Element("TL1", "MLIN", {"W": w1, "L": lf}, {"1": "a", "2": "b"}, "SUB1"),
           Element("TL2", "MLIN", {"W": w2, "L": lf}, {"1": "b" if thru else "c", "2": "d"}, "SUB1")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("TL2", "1")], "d": [("TL2", "2"), ("P2", "1")]}
    if not thru:
        els.insert(1, Element("ST1", "MSTEP", {"W1": w1, "W2": w2, "Offset": 0.0}, {"1": "b", "2": "c"}, "SUB1"))
        nets |= {"b": [("TL1", "2"), ("ST1", "1")], "c": [("ST1", "2"), ("TL2", "1")]}
    nets = {n: Net(n, v) for n, v in nets.items()}
    return Design("step", {"SUB1": Substrate("SUB1", er, h, 0.0, 0.0, 5.8e7)}, els, nets,
                  [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "d")], Sweep(100e6, 3e9, 59),
                  EMSetup(losses=False, excite="all"))


def run_case(job):
    (u1, u2, er), refine, work, threads = job
    h = height(u1, u2)
    os.environ["GEM_EM_THREADS"] = str(threads)
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    t0 = time.time()
    try:
        d = step_design(u1, u2, er)
        lay, dg = place(d)
        bad = [x.message for x in dg if x.level in ("warning", "error")]
        if lay is None or bad:                          # a shorted layout must not become a table entry
            return (u1, u2, er), None, f"placement: {bad or dg}"
        pl, _ = plan(d, lay, refine=refine)
        lines: dict = {}
        net, dg = simulate(d, lay, pl, Path(work) / f"u{u1:g}_{u2:g}_er{er:g}_r{refine:g}_h{h * 1e3:g}", progress=lambda *a: None,
                           port_lines=lines)
        if net is None:
            return (u1, u2, er), None, f"EM: {dg}"
        f = net.f
        k = (f > 0.3e9) & (f < 2.9e9)
        z = [float(np.median(np.real(lines[i][0][k]))) for i in (1, 2)]
        beta = [[float(v) for v in np.polyfit(f[k], np.imag(lines[i][1][k]) / f[k], 2)] for i in (1, 2)]
        net.renormalize(z)
        return (u1, u2, er), {"u1": u1, "u2": u2, "er": er, "h": h, "refine": refine, "z": z, "beta": beta, "f": f.tolist(),
                              "re": net.s.real.tolist(), "im": net.s.imag.tolist(), "cells": pl.cells,
                              "warn": [str(x) for x in dg if x.level == "warning"], "sec": time.time() - t0}, None
    except Exception as e:                       # noqa: BLE001 - reported, the sweep continues
        return (u1, u2, er), None, repr(e)


def s_step(z, theta):
    """Ideal step between lines z1, z2 with electrical lengths theta (F, 2) at the pins, referenced to z."""
    g = (z[1] - z[0]) / (z[1] + z[0])
    s = np.array([[g, np.sqrt(1 - g * g)], [np.sqrt(1 - g * g), -g]], dtype=complex)
    e = np.exp(-1j * theta)
    return s[None] * e[:, :, None] * e[:, None, :]


def calibration(recs: list[dict]) -> dict:
    """Line phase constant / port-section phase constant per (u, er, refine), from the thru cases."""
    cal = {}
    for r in recs:
        if r["u1"] != r["u2"]:
            continue
        f = np.array(r["f"])
        k = (f >= BAND[0]) & (f <= BAND[1])
        s21 = (np.array(r["re"]) + 1j * np.array(r["im"]))[:, 1, 0]
        th = -np.unwrap(np.angle(s21[k]))
        b = np.mean([np.polyval(q, f[k]) * f[k] for q in r["beta"]], axis=0) * 20 * r.get("h", H)
        th += 2 * np.pi * np.round(np.mean(b - th) / (2 * np.pi))
        cal[(r["u1"], r["er"], r["refine"])] = float(np.sum(th * b) / np.sum(b * b))
    return cal


def cal_of(cal: dict, u: float, er: float, refine: float) -> float:
    """Calibration of the nearest thru (it varies by a few 0.1 % only); 1 without any."""
    if not cal:
        return 1.0
    key = min(cal, key=lambda c: (abs(np.log(c[1] / er)), abs(np.log(c[0] / u)), abs(c[2] - refine)))
    return cal[key]


def junction(r: dict, cal: dict):
    """(f, S at the pins referenced to z, z, beta (F, 2)) over BAND."""
    f = np.array(r["f"])
    k = (f >= BAND[0]) & (f <= BAND[1])
    f = f[k]
    b = np.stack([np.polyval(q, f) * f * cal_of(cal, u, r["er"], r["refine"])
                  for q, u in zip(r["beta"], (r["u1"], r["u2"]))], axis=1)
    s = (np.array(r["re"]) + 1j * np.array(r["im"]))[k]
    e = np.exp(1j * b * 10 * r.get("h", H))
    return f, s * e[:, :, None] * e[:, None, :], np.array(r["z"]), b


def analyse(recs: list[dict]) -> list[dict]:
    from scipy.optimize import least_squares
    cal, out = calibration(recs), []
    for r in recs:
        f, s, z, b = junction(r, cal)
        base = {k: r[k] for k in ("u1", "u2", "er", "refine", "z", "beta")} | {"h": r.get("h", H)}
        if r["u1"] == r["u2"]:
            out.append(base | {"d": (0.0, 0.0), "cal": cal[(r["u1"], r["er"], r["refine"])],
                               "err0": float(np.abs(s[:, 0, 0]).max()), "err": float(np.abs(s[:, 0, 0]).max())})
            continue
        res = least_squares(lambda q: (lambda v: np.r_[v.real, v.imag])((s_step(z, b * q * base["h"]) - s).ravel()), [0.0, 0.0])
        out.append(base | {"d": tuple(float(v) for v in res.x), "err0": float(np.abs(s_step(z, 0 * b) - s).max()),
                           "err": float(np.abs(s_step(z, b * res.x * base["h"]) - s).max())})
    return out


def excess(r: dict) -> tuple[float, float]:
    """(L / (mu0 H), C / (eps0 H)) of a step: the two plane shifts as excess line lengths, at 1.5 GHz."""
    bw = [np.polyval(q, 1.5e9) / (2 * np.pi) for q in r["beta"]]                    # beta/omega
    return (sum(z * b * d for z, b, d in zip(r["z"], bw, r["d"])) / (4e-7 * np.pi),
            sum(b * d / z for z, b, d in zip(r["z"], bw, r["d"])) / 8.8541878e-12)


EMIT_HEADER = '''"""EM-characterised microstrip width step MSTEP (generated by tools/step_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, H 1.6 mm (1 mm above W/H 8), feeds 10H de-embedded; fitted over 0.5-2.5 GHz.
L[k][i][j] = series inductance in mu0 H, C[k][i][j] = shunt capacitance in eps0 H, beyond the ideal impedance
step, for ER[k], W/H = U[i], U[j] (symmetric). Source data: docs/data/step_em.json.
"""
'''


def emit(src: Path, dst: Path) -> None:
    best = {}
    for r in analyse(json.loads(src.read_text())):
        key = (r["u1"], r["u2"], r["er"])
        if key not in best or r["refine"] > best[key]["refine"]:
            best[key] = r
    missing = [c for c in cases() if c not in best]
    if missing:
        raise SystemExit(f"missing cases: {missing}")
    n = len(US)
    lt, ct = np.zeros((2, len(ERS), n, n))
    for k, er in enumerate(ERS):
        for i, j in itertools.combinations(range(n), 2):
            l, c = excess(best[(US[i], US[j], er)])
            lt[k, i, j] = lt[k, j, i] = round(l, 5)
            ct[k, i, j] = ct[k, j, i] = round(c, 4)
    dst.write_text(EMIT_HEADER + f"U = {US!r}\nER = {ERS!r}\nL = {lt.tolist()!r}\nC = {ct.tolist()!r}\n")
    print(f"wrote {dst}")


def cases() -> list[tuple]:
    return [(a, b, er) for er in ERS for a, b in itertools.combinations_with_replacement(US, 2)]


def main(argv: list[str]) -> int:
    opt = lambda k, d: type(d)(argv[argv.index(k) + 1]) if k in argv else d              # noqa: E731
    out, refine, jobs = Path(argv[0]), opt("--refine", 1.0), opt("--jobs", 3)
    todo = cases()
    if "--points" in argv:
        todo = [tuple(float(v) for v in p.split(",")) for p in opt("--points", "").split(";") if p]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(r["u1"], r["u2"], r["er"], r["refine"]) for r in done}
    todo = [c for c in todo if (*c, refine) not in have]
    threads = opt("--threads", max(1, (os.cpu_count() or 4) // jobs))
    work = (out.parent / f"{out.stem}_runs").resolve()
    print(f"{len(todo)} cases, {jobs} at a time, {threads} threads each", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=8) as pool:
        for i, (c, rec, err) in enumerate(pool.imap_unordered(run_case, [(c, refine, str(work), threads) for c in todo]), 1):
            if rec is None:
                print(f"FAILED {c}: {err}", flush=True)
                continue
            done.append(rec)
            tmp = out.with_suffix(".tmp")
            tmp.write_text(json.dumps(done))
            tmp.replace(out)
            print(f"[{i}/{len(todo)} {time.time() - t0:.0f}s] {c} {rec['cells'] / 1e6:.2f} Mc {rec['sec']:.0f} s "
                  f"{' '.join(rec['warn'])}", flush=True)
    return 0


if __name__ == "__main__":
    if sys.argv[1] == "--analyse":
        for r in sorted(analyse(json.loads(Path(sys.argv[2]).read_text())), key=lambda r: (r["er"], r["u1"], r["u2"])):
            print(f"u {r['u1']:g}/{r['u2']:g} er {r['er']:g} r{r['refine']:g} z {np.round(r['z'], 2)} d1 {r['d'][0]:+.4f} "
                  f"d2 {r['d'][1]:+.4f} H  L {excess(r)[0]:+.4f} mu0H C {excess(r)[1]:+.3f} eps0H  max|dS| {r['err0']:.4f} -> {r['err']:.4f}"
                  + (f"  cal {r['cal']:.5f}" if "cal" in r else ""))
    elif sys.argv[1] == "--emit":
        emit(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit(main(sys.argv[1:]))

"""openEMS characterisation of the 90° microstrip bend MBEND, square and mitred (spec §9.1, §13 Q11).

Each case (W/H, Miter, Er; H = 1.6 mm): P1 - MLIN(W, 10H) - MBEND(W, 90, Miter) - MLIN(W, 10H) - P2, lossless, sheet
metal, port 1 excited (the bend is symmetric: S22 = S11, S12 = S21). The feeds are removed with the phase constant
the port sections read, calibrated with straight lines of the same width and mesh refinement (OUT_thru.json, written by
tools/step_sweep.py with u1 = u2; the refine-1 ones of docs/data/step_em.json where it has none). A calibration from
another refinement is 0.1-0.2 % off, as much as the inductance of a narrow bend.
The bend is then a symmetric lossless 2-port between GEM's MBEND pins; `analyse` gives its equivalent line and the
total series L and shunt C fitted over the part of BAND where the bend is electrically small (LIMIT); there L comes
out independent of Er, as it must.

Usage: .venv/bin/python tools/bend_sweep.py OUT.json [--refine R] [--jobs 3] [--threads N] [--points "u,miter,er;..."]
       .venv/bin/python tools/bend_sweep.py --analyse OUT.json
       .venv/bin/python tools/bend_sweep.py --emit OUT.json src/gem/circuit/bend_table.py
Resumable: finished cases are kept in OUT.json.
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
sys.path.insert(0, str(Path(__file__).parent))
import step_sweep as ss     # noqa: E402

H = 1.6e-3
US = (0.2, 0.5, 1.0, 2.0, 4.0, 8.0)             # W/H
MITERS = (0.0, 0.3, 0.5, 0.7)
ERS = (2.2, 4.4, 10.0)
BAND = (0.5e9, 2.5e9)
LIMIT, F_MIN_TOP = 0.5, 0.9e9                   # beta (W + H) [rad] at the upper end of the fit, never below F_MIN_TOP
THRU = Path(__file__).parents[1] / "docs/data/step_em.json"


def bend_design(u: float, miter: float, er: float):
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    w, lf = u * H, 10 * H
    els = [Element("TL1", "MLIN", {"W": w, "L": lf}, {"1": "a", "2": "b"}, "SUB1"),
           Element("BN1", "MBEND", {"W": w, "Angle": 90.0, "Miter": miter}, {"1": "b", "2": "c"}, "SUB1"),
           Element("TL2", "MLIN", {"W": w, "L": lf}, {"1": "c", "2": "d"}, "SUB1")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("BN1", "1")], "c": [("BN1", "2"), ("TL2", "1")],
            "d": [("TL2", "2"), ("P2", "1")]}
    return Design("bend", {"SUB1": Substrate("SUB1", er, H, 0.0, 0.0, 5.8e7)}, els, {n: Net(n, v) for n, v in nets.items()},
                  [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "d")], Sweep(100e6, 3e9, 59),
                  EMSetup(losses=False, excite="1"))


def run_case(job):
    (u, miter, er), refine, work, threads = job
    os.environ["GEM_EM_THREADS"] = str(threads)
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    t0 = time.time()
    try:
        d = bend_design(u, miter, er)
        lay, dg = place(d)
        bad = [x.message for x in dg if x.level in ("warning", "error")]
        if lay is None or bad:
            return (u, miter, er), None, f"placement: {bad or dg}"
        pl, _ = plan(d, lay, refine=refine)
        lines: dict = {}
        net, dg = simulate(d, lay, pl, Path(work) / f"u{u:g}_m{miter:g}_er{er:g}_r{refine:g}", progress=lambda *a: None,
                           port_lines=lines)
        if net is None:
            return (u, miter, er), None, f"EM: {dg}"
        f = net.f
        k = (f > 0.3e9) & (f < 2.9e9)
        z = [float(np.median(np.real(lines[i][0][k]))) for i in (1, 2)]
        beta = [[float(v) for v in np.polyfit(f[k], np.imag(lines[i][1][k]) / f[k], 2)] for i in (1, 2)]
        s = net.s[:, :, 0]                                     # referenced to the measured port lines
        return (u, miter, er), {"u": u, "miter": miter, "er": er, "refine": refine, "z": z, "beta": beta, "f": f.tolist(),
                                "s11": [[v.real, v.imag] for v in s[:, 0]], "s21": [[v.real, v.imag] for v in s[:, 1]],
                                "z0": np.real(net.z0[len(f) // 2]).tolist(), "cells": pl.cells, "sec": time.time() - t0}, None
    except Exception as e:                       # noqa: BLE001 - reported, the sweep continues
        return (u, miter, er), None, repr(e)


def calibration(path: Path) -> dict:
    own = path.with_name(f"{path.stem}_thru.json")
    return ss.calibration(json.loads(THRU.read_text()) + (json.loads(own.read_text()) if own.exists() else []))


def bend(r: dict, cal: dict):
    """(f, S11, S21 at the MBEND pins, z, beta) over the fitted part of BAND."""
    f = np.array(r["f"])
    b = np.mean([np.polyval(q, f) for q in r["beta"]], axis=0) * f
    top = np.clip(np.interp(LIMIT, b * (r["u"] + 1) * H, f), F_MIN_TOP, BAND[1])
    k = (f >= BAND[0]) & (f <= top)
    f = f[k]
    b = np.mean([np.polyval(q, f) for q in r["beta"]], axis=0) * f * ss.cal_of(cal, r["u"], r["er"], r["refine"])
    e = np.exp(2j * b * 10 * H)
    s11, s21 = ((np.array(r[n]) @ [1, 1j])[k] * e for n in ("s11", "s21"))
    return f, s11, s21, float(np.mean(r["z"])), b


def lc(r: dict, cal: dict) -> dict:
    """Series L and shunt C (total, quasi-static limit from the band) and what is left of three topologies."""
    from scipy.optimize import least_squares
    f, s11, s21, z, b = bend(r, cal)
    om = 2 * np.pi * f

    def two_port(ze, zo):                       # even / odd input impedances of the half circuits
        ge, go = (ze - z) / (ze + z), (zo - z) / (zo + z)
        return (ge + go) / 2, (ge - go) / 2

    def lumped(l, c):                           # L/2 - C - L/2
        return two_port(0.5j * om * l + 2 / (1j * om * c), 0.5j * om * l)

    def line(l, c):                             # uniform line with the total L and C
        zc, t = np.sqrt(l / c), np.tan(om * np.sqrt(l * c) / 2)
        return two_port(zc / (1j * t), 1j * zc * t)

    def mixed(l, c):                            # line Z0 of the total L, the rest of C lumped in the middle
        t = np.tan(om * l / z / 2)
        yc = 0.5j * om * (c - l / z ** 2)
        return two_port(z * (1 / yc + 1j * z * t) / (z + 1j * t / yc), 1j * z * t)
    out = {}
    x0 = [z * b[len(b) // 2] / om[len(b) // 2] * r["u"] * H * 0.7, b[len(b) // 2] / om[len(b) // 2] / z * r["u"] * H]
    for name, fn in (("lumped", lumped), ("line", line), ("mixed", mixed)):
        def res(q, fn=fn):
            a, c = fn(q[0] * x0[0], q[1] * x0[1])
            v = np.r_[a - s11, c - s21]
            return np.r_[v.real, v.imag]
        q = least_squares(res, [1.0, 1.05]).x
        out[name] = (q[0] * x0[0] / (4e-7 * np.pi * H), q[1] * x0[1] / (8.8541878e-12 * H), float(np.abs(res(q)).max()))
    return out


def cases() -> list[tuple]:
    return list(itertools.product(US, MITERS, ERS))


def main(argv: list[str]) -> int:
    opt = lambda k, d: type(d)(argv[argv.index(k) + 1]) if k in argv else d              # noqa: E731
    out, refine, jobs = Path(argv[0]), opt("--refine", 1.0), opt("--jobs", 3)
    todo = cases()
    if "--points" in argv:
        todo = [tuple(float(v) for v in p.split(",")) for p in opt("--points", "").split(";") if p]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(r["u"], r["miter"], r["er"], r["refine"]) for r in done}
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
            print(f"[{i}/{len(todo)} {time.time() - t0:.0f}s] {c} r{refine:g} {rec['cells'] / 1e6:.2f} Mc {rec['sec']:.0f} s",
                  flush=True)
    return 0


EMIT_HEADER = '''"""EM-characterised 90 deg microstrip bend MBEND (generated by tools/bend_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, H 1.6 mm, mesh refine 2, feeds 10H de-embedded; L/2 - C - L/2 between the MBEND pins.
L[k][m][i] = total series inductance in mu0 H, C[k][m][i] = shunt capacitance in units of the static capacitance of a
line of length W (zero thickness), for ER[k], MITER[m], W/H = U[i]. Source data: docs/data/bend_em.json.
"""
'''


def line_c(u: float, er: float) -> float:
    """Static capacitance of a zero-thickness line of length W, in eps0 H."""
    from gem.circuit.models import C0, hj_single
    z, e = hj_single(u, er)
    return np.sqrt(e) / (z * C0) * u / 8.8541878128e-12


def emit(src: Path, dst: Path) -> None:
    cal = calibration(src)
    best = {(r["u"], r["miter"], r["er"]): r for r in sorted(json.loads(src.read_text()), key=lambda r: r["refine"])}
    missing = [c for c in cases() if c not in best]
    if missing:
        raise SystemExit(f"missing cases: {missing}")
    q = {c: lc(best[c], cal)["lumped"] for c in cases()}
    lt = [[[round(float(q[u, m, er][0]), 5) for u in US] for m in MITERS] for er in ERS]
    ct = [[[round(float(q[u, m, er][1] / line_c(u, er)), 5) for u in US] for m in MITERS] for er in ERS]
    dst.write_text(EMIT_HEADER + f"U = {US!r}\nMITER = {MITERS!r}\nER = {ERS!r}\nL = {lt!r}\nC = {ct!r}\n")
    print(f"wrote {dst}; largest |dS| of the fit {max(v[2] for v in q.values()):.4f}")


def analyse(path: Path) -> None:
    from gem.circuit import hammerstad as hm
    from gem.design import Substrate
    cal = calibration(path)
    for r in sorted(json.loads(path.read_text()), key=lambda r: (r["er"], r["u"], r["miter"], r["refine"])):
        g = hm.bend90_gupta(r["u"] * H, Substrate("S", r["er"], H, 0.0, 0.0, 5.8e7), r["miter"])
        q = lc(r, cal)
        print(f"er {r['er']:g} u {r['u']:g} m {r['miter']:g} r{r['refine']:g}: " + "  ".join(
            f"{n} L {v[0]:.4f} C {v[1]:.3f} err {v[2]:.4f}" for n, v in q.items())
            + f"  Gupta L {2 * g[0] / (4e-7 * np.pi * H):.4f} C {g[1] / (8.8541878e-12 * H):.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "--analyse":
        analyse(Path(sys.argv[2]))
    elif sys.argv[1] == "--emit":
        emit(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit(main(sys.argv[1:]))

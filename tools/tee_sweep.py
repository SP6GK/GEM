"""openEMS characterisation of the microstrip T-junction MTEE (spec §9.1, M16).

For each case (W1/H, W2/H, W3/H; Er 4.4, H = 1.6 mm): P1 - MLIN(W1, 10H) - MTEE - MLIN(W2, 10H) - P2,
branch MTEE.3 - MLIN(W3, 10H) - P3; lossless, sheet metal, two ports excited. The feeds are
de-embedded with the line each port section measures (median Z, quadratic beta/f), giving the
junction 3-port at GEM's MTEE pins referenced to the measured line impedances. The Hammerstad
tee is fitted over BAND with three reference-plane shifts (M16) and a mutual inductance M between the branch and
the main arms. (Without M wide branches on narrow lines were up to 0.09 off in S, with it 0.03.)

Usage: .venv/bin/python tools/tee_sweep.py OUT.json [--refine R] [--er 4.4] [--h MM] [--jobs 3] [--threads N] [--points "u1,u2,u3;..."]
       .venv/bin/python tools/tee_sweep.py OUT.json --wide        (equal main arms of W/H 12 and 24, H 0.508 mm)
       .venv/bin/python tools/tee_sweep.py --analyse OUT.json
       .venv/bin/python tools/tee_sweep.py --emit OUT.json src/gem/circuit/tee_table.py
Results are appended case by case (resumable). Cases with u1 > u2 are mirrors (not simulated).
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
import skrf as rf

warnings.simplefilter("ignore")
from gem.circuit import hammerstad as hm     # noqa: E402
from gem.circuit import models as cm         # noqa: E402
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep   # noqa: E402
from gem.em.openems import plan, simulate     # noqa: E402
from gem.layout.placer import place           # noqa: E402

H = 1.6e-3
ER = 4.4
LF = 10 * H
US = (0.2, 0.5, 1.0, 1.9, 3.0, 6.0)            # W/H of the main arms (u1 <= u2) and of the branch
US_WIDE = (12.0, 24.0)                        # equal, wide main arms (transistor matching): simulated on H_WIDE, on
H_WIDE = 0.508e-3                             # 1.6 mm such a line would be half a wavelength wide at 2.5 GHz
BAND = (0.5e9, 2.5e9)


def sub(er: float = ER, h: float = H) -> Substrate:
    return Substrate("SUB1", er, h, 0.0, 0.0, 5.8e7)


def tee_design(u1: float, u2: float, u3: float, er: float = ER, h: float = H) -> Design:
    w1, w2, w3, lf = u1 * h, u2 * h, u3 * h, 10 * h
    els = [Element("TL1", "MLIN", {"W": w1, "L": lf}, {"1": "a", "2": "b"}, "SUB1"),
           Element("TE1", "MTEE", {"W1": w1, "W2": w2, "W3": w3, "Flip": 0}, {"1": "b", "2": "c", "3": "e"}, "SUB1"),
           Element("TL2", "MLIN", {"W": w2, "L": lf}, {"1": "c", "2": "d"}, "SUB1"),
           Element("TL3", "MLIN", {"W": w3, "L": lf}, {"1": "e", "2": "g"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("TE1", "1")]),
            "c": Net("c", [("TE1", "2"), ("TL2", "1")]), "d": Net("d", [("TL2", "2"), ("P2", "1")]),
            "e": Net("e", [("TE1", "3"), ("TL3", "1")]), "g": Net("g", [("TL3", "2"), ("P3", "1")])}
    ports = [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "d"), Port(3, "P3", 50.0, "g")]
    # two excitations are enough for a lossless junction (complete); 4 GHz: a pulse 25 % shorter than up to 3 GHz
    return Design("tee", {"SUB1": sub(er, h)}, els, nets, ports, Sweep(100e6, 4e9, 79),
                  EMSetup(losses=False, excite="1,3" if u1 == u2 else "1,2"))


def complete(s: np.ndarray) -> np.ndarray:
    """Missing reflection of the port that was not excited: S22 = S11 of a symmetric tee, else S33 from the
    unitarity of a lossless 3-port (within 0.006 of the simulated one, the EM floor)."""
    s = s.copy()
    if np.isnan(s[:, 1, 1]).any():
        s[:, 1, 1] = s[:, 0, 0]
    if np.isnan(s[:, 2, 2]).any():
        q = [-(np.conj(s[:, 0, k]) * s[:, 0, 2] + np.conj(s[:, 1, k]) * s[:, 1, 2]) / np.conj(s[:, 2, k]) for k in (0, 1)]
        s[:, 2, 2] = (q[0] + q[1]) / 2
    return s


def _smooth(f, zl, gamma):
    k = (f > 0.45e9) & (f < 2.9e9)
    z = float(np.median(np.real(zl[k])))
    c = np.polyfit(f[k], np.imag(gamma[k]) / f[k], 2)
    return z, np.polyval(c, f) * f


def deembed(net: rf.Network, lines: dict, lf: float = LF) -> tuple[np.ndarray, list[float], np.ndarray]:
    """Junction S (F, 3, 3) at the MTEE pins, referenced to the measured line impedances."""
    f = net.f
    zs, betas = zip(*[_smooth(f, *lines[k]) for k in (1, 2, 3)])
    n = net.copy()
    n.s = complete(n.s)
    n.renormalize(list(zs))
    ph = np.exp(1j * np.stack(betas, axis=1) * lf)              # (F, 3): undo the feed delay
    s = n.s * ph[:, :, None] * ph[:, None, :]
    return s, list(zs), np.stack(betas, axis=1)


REG = 0.1                  # weak pull towards no correction where the EM data leave a parameter open: smooth table


def fit(rec: dict) -> dict:
    """Corrections (dLa, dLb, dL2 in H, M in mu0 H) of GEM's tee model (hammerstad.tee_junction) that fit the EM
    junction; err0 is the plain Hammerstad tee."""
    from scipy.optimize import least_squares
    f = np.array(rec["f"])
    k = (f >= BAND[0]) & (f <= BAND[1])
    s = np.array([[complex(*v) for v in row] for row in rec["s"]]).reshape(len(f), 3, 3)[k]
    h = rec.get("h", H)
    w, f, sb = [rec[q] * h for q in ("u1", "u2", "u3")], f[k], sub(rec.get("er", ER), h)
    freq = rf.Frequency.from_f(f, unit="Hz")
    media = [cm.mline_media(freq, wi, sb, lossy=False) for wi in w]
    z = np.stack([np.real(m.z0_characteristic) for m in media], axis=1)
    beta = np.stack([np.imag(m.gamma) for m in media], axis=1)

    def model(q):                    # S at the pins, referenced to the model's own lines
        core, *arms = hm.tee_junction(freq, *w, sb, (q[0] * h, q[1] * h, q[2] * h, q[3] * 4e-7 * np.pi * h))
        n = rf.Network(frequency=freq, s=core, z0=cm.Z_REF)
        n.renormalize(z)
        e = np.exp(-1j * beta * np.stack(arms, axis=1))
        return n.s * e[:, :, None] * e[:, None, :]

    def resid(q):
        d = (model(q) - s).ravel()
        return np.r_[d.real, d.imag, np.sqrt(len(f) / 11) * REG * np.array(q)]
    best = least_squares(resid, [0.0, 0.0, 0.0, 0.02], x_scale=[0.1, 0.1, 0.1, 0.05])
    return {"p": [float(v) for v in best.x], "err0": float(np.abs(model([0.0] * 4) - s).max()),
            "err": float(np.abs(model(best.x) - s).max())}


def cases() -> list[tuple]:
    return [(u1, u2, u3) for u1, u2 in itertools.combinations_with_replacement(US, 2) for u3 in US]


def run_case(job):
    (u1, u2, u3), r, work, threads, er, h = job
    os.environ["GEM_EM_THREADS"] = str(threads)
    t0 = time.time()
    try:
        d = tee_design(u1, u2, u3, er, h)
        lay, dg = place(d)
        bad = [x.message for x in dg if x.level in ("warning", "error")]
        if lay is None or bad:                          # a shorted layout must not become a table entry
            return (u1, u2, u3), None, f"placement: {bad or dg}"
        pl, _ = plan(d, lay, refine=r)
        lines: dict = {}
        net, diags = simulate(d, lay, pl, Path(work) / f"u{u1}_{u2}_{u3}_er{er:g}_r{r:g}_h{h * 1e3:g}", progress=lambda *a: None,
                              port_lines=lines)
        if net is None:
            return (u1, u2, u3), None, f"EM: {diags}"
        s, zs, betas = deembed(net, lines, 10 * h)
        return (u1, u2, u3), {"u1": u1, "u2": u2, "u3": u3, "er": er, "h": h, "refine": r, "z_lines": zs, "f": list(net.f),
                              "s": [[[v.real, v.imag] for v in row] for row in s.reshape(len(net.f), 9)],
                              "cells": pl.cells, "seconds": time.time() - t0}, None
    except Exception as e:                       # noqa: BLE001 - reported, the sweep continues
        return (u1, u2, u3), None, repr(e)


def main(argv: list[str]) -> int:
    opt = lambda k, d: type(d)(argv[argv.index(k) + 1]) if k in argv else d              # noqa: E731
    out, r, jobs = Path(argv[0]), opt("--refine", 1.0), opt("--jobs", 3)
    er, h = opt("--er", ER), opt("--h", H * 1e3) * 1e-3
    todo = cases()
    if "--wide" in argv:
        h, todo = H_WIDE, [(u, u, u3) for u in US_WIDE for u3 in US]
    if "--points" in argv:
        todo = [tuple(float(v) for v in p.split(",")) for p in opt("--points", "").split(";") if p]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(c["u1"], c["u2"], c["u3"], c["refine"]) for c in done if (c.get("er", ER), c.get("h", H)) == (er, h)}
    todo = [c for c in todo if (*c, r) not in have]
    threads = opt("--threads", max(1, (os.cpu_count() or 4) // jobs))
    work = (out.parent / f"{out.stem}_runs").resolve()
    print(f"{len(todo)} cases, {jobs} at a time, {threads} threads each", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=8) as pool:
        for i, (c, rec, err) in enumerate(pool.imap_unordered(run_case, [(c, r, str(work), threads, er, h) for c in todo]), 1):
            if rec is None:
                print(f"FAILED {c}: {err}", flush=True)
                continue
            done.append(rec)
            tmp = out.with_suffix(".tmp")
            tmp.write_text(json.dumps(done))
            tmp.replace(out)
            ft = fit(rec)
            print(f"[{i}/{len(todo)} {time.time() - t0:.0f}s] u {c[0]:g}/{c[1]:g}/{c[2]:g} refine {r:g}: {show(ft)}  "
                  f"{rec['cells'] / 1e6:.2f} Mc {rec['seconds']:.0f} s", flush=True)
    return 0


def show(ft: dict) -> str:
    q = ft["p"]
    return (f"dLa {q[0]:+.3f} dLb {q[1]:+.3f} dL2 {q[2]:+.3f} H, M {q[3]:+.3f} mu0 H; "
            f"max|dS| Hammerstad {ft['err0']:.3f}, fit {ft['err']:.3f}")


def analyse(path: Path) -> list[dict]:
    rows = []
    for rec in json.loads(Path(path).read_text()):
        rows.append({k: rec[k] for k in ("u1", "u2", "u3", "refine")} | {"er": rec.get("er", ER)} | fit(rec))
    return rows


EMIT_HEADER = '''"""EM-characterised microstrip T-junction MTEE (generated by tools/tee_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, Er 4.4, H 1.6 mm, feeds 10H de-embedded with the measured lines;
corrections of the Hammerstad tee fitted over 0.5-2.5 GHz.
P[i][j][k] = [shift of pin 1, pin 2, branch (in H), mutual inductance M branch - main arms (in mu0 H)]
for W1/H = U[i], W2/H = U[j], W3/H = U[k]. Source data: docs/data/tee_em.json.
W[i][k] = [shift of the main arms, shift of the branch, M] for W1/H = W2/H = UW[i], W3/H = U[k] (UW > U[-1]: H 0.508 mm).
"""
'''


def emit(src: Path, dst: Path) -> None:
    rows = {}
    for r in analyse(src):
        key = (r["u1"], r["u2"], r["u3"])
        if r["er"] == ER and (key not in rows or r["refine"] > rows[key]["refine"]):
            rows[key] = r
    wide = [(u, u, u3) for u in US_WIDE for u3 in US]
    missing = [c for c in cases() + wide if c not in rows]
    if missing:
        raise SystemExit(f"missing cases: {missing}")
    n = len(US)
    p = np.zeros((n, n, n, 4))
    for i, j, k in itertools.product(range(n), range(n), range(n)):
        q = rows[(US[min(i, j)], US[max(i, j)], US[k])]["p"]
        if i == j:
            q = [(q[0] + q[1]) / 2] * 2 + q[2:]
        p[i, j, k] = q if i <= j else [q[1], q[0], *q[2:]]        # mirrored case: pins 1 and 2 swap
    w = np.zeros((1 + len(US_WIDE), n, 3))
    for i, k in itertools.product(range(len(w)), range(n)):
        u = (US[-1], *US_WIDE)[i]
        q = rows[(u, u, US[k])]["p"]
        w[i, k] = (q[0] + q[1]) / 2, q[2], q[3]
    dst.write_text(EMIT_HEADER + f"U = {US!r}\nP = {np.round(p, 4).tolist()!r}\n"
                   f"UW = {(US[-1], *US_WIDE)!r}\nW = {np.round(w, 4).tolist()!r}\n")
    print(f"wrote {dst}")


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "--analyse":
    for r in analyse(Path(sys.argv[2])):
        print(f"u {r['u1']:g}/{r['u2']:g}/{r['u3']:g} er {r['er']:g} refine {r['refine']:g}: {show(r)}")
elif __name__ == "__main__" and len(sys.argv) > 3 and sys.argv[1] == "--emit":
    emit(Path(sys.argv[2]), Path(sys.argv[3]))
elif __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

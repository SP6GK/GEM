"""openEMS characterisation of the microstrip T-junction MTEE (spec §9.1, M16).

For each case (W1/H, W2/H, W3/H; Er 4.4, H = 1.6 mm): P1 - MLIN(W1, 10H) - MTEE - MLIN(W2, 10H) - P2,
branch MTEE.3 - MLIN(W3, 10H) - P3; lossless, sheet metal, all three ports excited. The feeds are
de-embedded with the line each port section measures (median Z, quadratic beta/f), giving the
junction 3-port at GEM's MTEE pins referenced to the measured line impedances. The Hammerstad
model (same pins, referenced to its own line impedances) is then fitted with three reference-plane
shifts dLa, dLb, dL2 over BAND (the core's susceptance is kept).

Usage: .venv/bin/python tools/tee_sweep.py OUT.json [--refine R] [--points "u1,u2,u3;..."]
       .venv/bin/python tools/tee_sweep.py --analyse OUT.json
       .venv/bin/python tools/tee_sweep.py --emit OUT.json src/gem/circuit/tee_table.py
Results are appended case by case (resumable). Cases with u1 > u2 are mirrors (not simulated).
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
from gem.circuit import hammerstad as hm     # noqa: E402
from gem.circuit import models as cm         # noqa: E402
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep   # noqa: E402
from gem.em.openems import plan, simulate     # noqa: E402
from gem.layout.placer import place           # noqa: E402

H = 1.6e-3
ER = 4.4
LF = 10 * H
US = (0.5, 1.0, 1.9, 3.0)            # W/H of the main arms (u1 <= u2) and of the branch
BAND = (0.5e9, 2.5e9)


def sub() -> Substrate:
    return Substrate("SUB1", ER, H, 0.0, 0.0, 5.8e7)


def tee_design(u1: float, u2: float, u3: float) -> Design:
    w1, w2, w3 = u1 * H, u2 * H, u3 * H
    els = [Element("TL1", "MLIN", {"W": w1, "L": LF}, {"1": "a", "2": "b"}, "SUB1"),
           Element("TE1", "MTEE", {"W1": w1, "W2": w2, "W3": w3, "Flip": 0}, {"1": "b", "2": "c", "3": "e"}, "SUB1"),
           Element("TL2", "MLIN", {"W": w2, "L": LF}, {"1": "c", "2": "d"}, "SUB1"),
           Element("TL3", "MLIN", {"W": w3, "L": LF}, {"1": "e", "2": "g"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("TE1", "1")]),
            "c": Net("c", [("TE1", "2"), ("TL2", "1")]), "d": Net("d", [("TL2", "2"), ("P2", "1")]),
            "e": Net("e", [("TE1", "3"), ("TL3", "1")]), "g": Net("g", [("TL3", "2"), ("P3", "1")])}
    ports = [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "d"), Port(3, "P3", 50.0, "g")]
    return Design("tee", {"SUB1": sub()}, els, nets, ports, Sweep(100e6, 3e9, 59), EMSetup(losses=False, excite="all"))


def _smooth(f, zl, gamma):
    k = (f > 0.3e9) & (f < 2.9e9)
    z = float(np.median(np.real(zl[k])))
    c = np.polyfit(f[k], np.imag(gamma[k]) / f[k], 2)
    return z, np.polyval(c, f) * f


def deembed(net: rf.Network, lines: dict) -> tuple[np.ndarray, list[float], np.ndarray]:
    """Junction S (F, 3, 3) at the MTEE pins, referenced to the measured line impedances."""
    f = net.f
    zs, betas = zip(*[_smooth(f, *lines[k]) for k in (1, 2, 3)])
    n = net.copy()
    n.renormalize(list(zs))
    ph = np.exp(1j * np.stack(betas, axis=1) * LF)              # (F, 3): undo the feed delay
    s = n.s * ph[:, :, None] * ph[:, None, :]
    return s, list(zs), np.stack(betas, axis=1)


def model_s(f: np.ndarray, u1, u2, u3, corr=(0.0, 0.0, 0.0, 1.0)) -> np.ndarray:
    """GEM MTEE model at the pins, referenced to the model's own line impedances (lossless)."""
    freq = rf.Frequency.from_f(f, unit="Hz")
    w = (u1 * H, u2 * H, u3 * H)
    net = hm.tee(freq, *w, sub(), "t", corr)
    zl = np.stack([np.real(cm.mline_media(freq, wi, sub(), lossy=False).z0_characteristic) for wi in w], axis=1)
    net.renormalize(zl)
    return net.s


def fit(rec: dict) -> dict:
    """Plane shifts (in units of H) and susceptance scale that fit the model to the EM junction."""
    from scipy.optimize import least_squares
    f = np.array(rec["f"])
    k = (f >= BAND[0]) & (f <= BAND[1])
    s = np.array([[complex(*v) for v in row] for row in rec["s"]]).reshape(len(f), 3, 3)[k]
    u = (rec["u1"], rec["u2"], rec["u3"])
    fk = f[k]

    def resid(p):
        m = model_s(fk, *u, (p[0] * H, p[1] * H, p[2] * H, 1.0))
        d = (m - s).ravel()
        return np.concatenate([d.real, d.imag])
    # plane shifts only: a junction-susceptance scale was tried as a 4th parameter (M16) but is
    # ill-conditioned (-30..+10 across the table, mesh dependent) and barely lowers the residual
    r = least_squares(resid, [0.0, 0.0, 0.0])
    m0 = model_s(fk, *u)
    m1 = model_s(fk, *u, (r.x[0] * H, r.x[1] * H, r.x[2] * H, 1.0))
    return {"da": float(r.x[0]), "db": float(r.x[1]), "d2": float(r.x[2]), "kb": 1.0,
            "err0": float(np.max(np.abs(m0 - s))), "err": float(np.max(np.abs(m1 - s)))}


def cases() -> list[tuple]:
    return [(u1, u2, u3) for u1, u2 in itertools.combinations_with_replacement(US, 2) for u3 in US]


def main(argv: list[str]) -> int:
    out = Path(argv[0])
    todo = cases()
    if "--points" in argv:
        todo = [tuple(float(v) for v in p.split(",")) for p in argv[argv.index("--points") + 1].split(";") if p]
    r = float(argv[argv.index("--refine") + 1]) if "--refine" in argv else 1.0
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(c["u1"], c["u2"], c["u3"], c["refine"]) for c in done}
    work = out.parent / f"{out.stem}_runs"
    for u1, u2, u3 in todo:
        if (u1, u2, u3, r) in have:
            continue
        d = tee_design(u1, u2, u3)
        lay, _ = place(d)
        pl, _ = plan(d, lay, refine=r)
        t0 = time.time()
        lines: dict = {}
        net, diags = simulate(d, lay, pl, work / f"u{u1}_{u2}_{u3}_r{r:g}", progress=lambda *a: None,
                              port_lines=lines)
        if net is None:
            print(f"u {u1}/{u2}/{u3}: EM failed: {diags}", flush=True)
            continue
        s, zs, betas = deembed(net, lines)
        rec = {"u1": u1, "u2": u2, "u3": u3, "refine": r, "z_lines": zs, "f": list(net.f),
               "s": [[[v.real, v.imag] for v in row] for row in s.reshape(len(net.f), 9)],
               "cells": pl.cells, "seconds": time.time() - t0}
        done.append(rec)
        out.write_text(json.dumps(done))
        ft = fit(rec)
        print(f"u {u1}/{u2}/{u3} refine {r:g}: dLa {ft['da']:+.3f}H dLb {ft['db']:+.3f}H dL2 {ft['d2']:+.3f}H "
              f"kb {ft['kb']:.3f}; max|dS| model {ft['err0']:.3f} -> {ft['err']:.3f}  "
              f"{pl.cells / 1e6:.2f} Mc {rec['seconds']:.0f} s", flush=True)
    return 0


def analyse(path: Path) -> list[dict]:
    rows = []
    for rec in json.loads(Path(path).read_text()):
        rows.append({k: rec[k] for k in ("u1", "u2", "u3", "refine")} | fit(rec))
    return rows


EMIT_HEADER = '''"""EM-characterised microstrip T-junction MTEE (generated by tools/tee_sweep.py --emit; do not edit).

openEMS, lossless, sheet metal, Er 4.4, H 1.6 mm, feeds 10H de-embedded with the measured lines;
the Hammerstad model fitted over 0.5-2.5 GHz with reference-plane shifts.
DA/DB/D2[i][j][k] = shift of pin 1 / pin 2 / branch in units of H,
for U[i] = W1/H <= U[j] = W2/H, U[k] = W3/H (pins 1 and 2 swapped for W1 > W2).
Source data: docs/data/tee_em.json.
"""
'''


def emit(src: Path, dst: Path) -> None:
    rows = {}
    for r in analyse(src):
        key = (r["u1"], r["u2"], r["u3"])
        if key not in rows or r["refine"] > rows[key]["refine"]:
            rows[key] = r
    missing = [c for c in cases() if c not in rows]
    if missing:
        raise SystemExit(f"missing cases: {missing}")
    n = len(US)

    def grid(name):
        g = [[[0.0] * n for _ in range(n)] for _ in range(n)]
        for i, j, k in itertools.product(range(n), range(n), range(n)):
            a, b = (i, j) if i <= j else (j, i)
            v = rows[(US[a], US[b], US[k])][name]
            if i > j and name in ("da", "db"):        # mirrored case: pins 1 and 2 swap
                v = rows[(US[a], US[b], US[k])]["db" if name == "da" else "da"]
            g[i][j][k] = round(v, 5)
        return g
    dst.write_text(EMIT_HEADER + f"U = {US!r}\nDA = {grid('da')!r}\nDB = {grid('db')!r}\nD2 = {grid('d2')!r}\n"
                   f"KB = None\n")
    print(f"wrote {dst}")


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "--analyse":
    for r in analyse(Path(sys.argv[2])):
        print(f"u {r['u1']}/{r['u2']}/{r['u3']} refine {r['refine']:g}: dLa {r['da']:+.3f}H dLb {r['db']:+.3f}H "
              f"dL2 {r['d2']:+.3f}H; max|dS| {r['err0']:.3f} -> {r['err']:.3f}")
elif __name__ == "__main__" and len(sys.argv) > 3 and sys.argv[1] == "--emit":
    emit(Path(sys.argv[2]), Path(sys.argv[3]))
elif __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

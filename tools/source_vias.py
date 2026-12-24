"""openEMS check of the source-via array inductance (spec §18.2, M22).

A line of width W (the source pad) with an nx x ny via field at its centre between two matched ports. The
transfer impedance of the field, Z21 = jwL, is the impedance shared by the gate loop and the drain loop.
S is de-embedded to the field's centre with the line's own propagation constant; a thru shunted by Z has
Z = Z0 S21 / (2 (1 - S21)).

Usage: .venv/bin/python tools/source_vias.py OUTDIR [jobs]
"""
import multiprocessing as mp
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.simplefilter("ignore")
H, ER = 0.508e-3, 3.66
CASES = [  # nx (along the current), ny, drill, pitch, W
    (0, 0, 0.3e-3, 0.6e-3, 6e-3), (1, 1, 0.3e-3, 0.6e-3, 6e-3), (1, 5, 0.3e-3, 1.2e-3, 6e-3), (2, 5, 0.3e-3, 1.2e-3, 6e-3),
    (4, 5, 0.3e-3, 0.6e-3, 6e-3), (4, 5, 0.3e-3, 1.0e-3, 6e-3)]


def run(job):
    (nx, ny, d, p, w), out, thr = job
    os.environ["GEM_EM_THREADS"] = str(thr)
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    from gem.em.openems import plan, simulate
    from gem.layout.geometry import Via
    from gem.layout.placer import place
    ln = 16e-3
    des = Design("v", {"S": Substrate("S", ER, H, 0.0, 0.0, 5.8e7)}, [Element("T", "MLIN", {"W": w, "L": ln}, {"1": "a", "2": "b"}, "S")],
                 {"a": Net("a", [("T", "1"), ("P1", "1")]), "b": Net("b", [("T", "2"), ("P2", "1")])},
                 [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "b")], Sweep(1e8, 6e9, 60), EMSetup(losses=False, excite="all"))
    lay, _ = place(des)
    lay.vias = [Via(ln / 2 + (i - (nx - 1) / 2) * p, (j - (ny - 1) / 2) * p, d, d) for i in range(nx) for j in range(ny)]
    pl, _ = plan(des, lay)
    t = time.time()
    net, _ = simulate(des, lay, pl, Path(out).resolve() / f"n{nx}x{ny}_p{p * 1e3:g}", progress=lambda *a: None)
    return (nx, ny, d, p, w), net.f, net.s, pl.cells, time.time() - t


if __name__ == "__main__":
    out, jobs = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=1) as pool:
        res = pool.map(run, [(c, out, 3) for c in CASES], chunksize=1)
    from gem.synth.loadpull import via_array_inductance
    import skrf as rf
    f, s0 = res[0][1], res[0][2]
    k = (f > 1.2e9) & (f < 4e9)
    # line impedance and delay from the straight line's ABCD
    a = rf.network.s2a(s0, np.full((len(f), 2), 50.0))
    z0 = np.real(np.sqrt(a[:, 0, 1] / a[:, 1, 0]))
    th = np.arccos(np.clip(np.real(a[:, 0, 0]), -1, 1))
    print(f"line Z0 {np.median(z0[k]):.2f} ohm; {'vias':>6s} pitch  L_EM [pH]  L_formula [pH]")
    zr = float(np.median(z0[k]))
    for (nx, ny, d, p, w), f, s, cells, sec in res[1:]:
        n = rf.Network(f=f, f_unit="Hz", s=s, z0=50.0)
        n.renormalize(zr)
        s21 = n.s[:, 1, 0] * np.exp(1j * th)
        z = zr * s21 / (2 * (1 - s21))
        lem = np.median((np.imag(z) / (2 * np.pi * f))[k])
        print(f"{nx:3d}x{ny:<3d} {p * 1e3:4.1f}   {lem * 1e12:7.2f}   {via_array_inductance(nx * ny, d, H, p) * 1e12:7.2f}"
              f"      ({cells / 1e6:.2f} Mc, {sec:.0f} s)")

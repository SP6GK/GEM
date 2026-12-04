"""Circuit (GEM hammerstad) vs EM for the coupler-wizard examples V18-V22 (spec §15.7).

Usage: .venv/bin/python tools/coupler_em_report.py [--plots]   (needs em.sNp from `gem sim --em`)"""
from __future__ import annotations

import math
import sys
import warnings
from pathlib import Path

import numpy as np
import skrf as rf

warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
F0 = 2e9
CASES = {"V18_wilkinson": "wilkinson", "V19_branchline": "branchline", "V20_ratrace": "ratrace",
         "V21_coupler_10dB": "coupled", "V22_wilkinson_1to4": "tree"}


def circuit(sch: Path, f: np.ndarray) -> np.ndarray:
    from gem.circuit.engine import simulate
    from gem.kicad import load_schematic
    d, _ = load_schematic(sch)
    d.sweep.start, d.sweep.stop, d.sweep.points = float(f[0]), float(f[-1]), len(f)
    net, _ = simulate(d)
    return net.s


def db(x):
    return 20 * np.log10(np.maximum(np.abs(x), 1e-12))


def null(f, x, lo=1.5e9, hi=2.5e9):
    m = (f >= lo) & (f <= hi)
    return f[m][np.argmin(np.abs(x[m]))]


def at(f, x):
    return x[np.argmin(np.abs(f - F0))]


def metrics(kind, f, s):
    out = {"S11 null [GHz]": null(f, s[:, 0, 0]) / 1e9, "S11(f0) [dB]": db(at(f, s[:, 0, 0]))}
    if kind == "wilkinson":
        out.update({"S21(f0)": db(at(f, s[:, 1, 0])), "S31(f0)": db(at(f, s[:, 2, 0]))})
        if np.any(np.abs(s[:, 2, 1]) > 0):
            out.update({"S32 null [GHz]": null(f, s[:, 2, 1]) / 1e9, "S32(f0)": db(at(f, s[:, 2, 1]))})
    elif kind in ("branchline", "ratrace"):
        out.update({"S41 null [GHz]": null(f, s[:, 3, 0]) / 1e9, "S41(f0)": db(at(f, s[:, 3, 0])),
                    "S21(f0)": db(at(f, s[:, 1, 0])), "S31(f0)": db(at(f, s[:, 2, 0])),
                    "phase S31-S21 (f0) [deg]": float(np.angle(at(f, s[:, 2, 0]) / at(f, s[:, 1, 0]), deg=True))})
    elif kind == "coupled":
        m = (f > 1.6e9) & (f < 2.4e9)
        c, i = db(s[:, 2, 0]), db(s[:, 3, 0])
        out.update({"S21(f0)": db(at(f, s[:, 1, 0])), "S31(f0)": at(f, c), "S31 peak [GHz]": f[m][np.argmax(c[m])] / 1e9,
                    "S41(f0)": at(f, i), "directivity f0": at(f, c - i), "directivity min 1.6-2.4": (c - i)[m].min()})
    else:
        p = [at(f, s[:, k, 0]) for k in range(1, s.shape[1])]
        out.update({"S_k1(f0) min/max": (min(db(x) for x in p), max(db(x) for x in p)),
                    "phase spread (f0) [deg]": float(np.ptp([np.angle(x / p[0], deg=True) for x in p]))})
    return out


def main():
    plots = "--plots" in sys.argv
    for name, kind in CASES.items():
        folder = ROOT / "examples" / name
        em = sorted((folder / f"{name}.gem").glob("em.s*p"))
        if not em:
            print(f"{name}: no EM result")
            continue
        ne = rf.Network(str(em[0]))
        f = ne.f
        sc = circuit(folder / f"{name}.kicad_sch", f)
        mc, me = metrics(kind, f, sc), metrics(kind, f, ne.s)
        print(f"== {name}")
        for k in mc:
            fmt = (lambda v: "/".join(f"{x:.2f}" for x in v)) if isinstance(mc[k], tuple) else (lambda v: f"{v:.3f}")
            print(f"  {k:28s} circuit {fmt(mc[k]):>14s}   EM {fmt(me[k]):>14s}")
        if plots:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(8, 5))
            for j in range(min(sc.shape[1], 5)):
                ax.plot(f / 1e9, db(sc[:, j, 0]), f"C{j}-", label=f"S{j + 1}1 circuit")
                ax.plot(f / 1e9, db(ne.s[:, j, 0]), f"C{j}--", label=f"S{j + 1}1 EM")
            if kind == "wilkinson":
                ax.plot(f / 1e9, db(sc[:, 2, 1]), "C5-", label="S32 circuit")
                ax.plot(f / 1e9, db(ne.s[:, 2, 1]), "C5--", label="S32 EM")
            ax.set_ylim(-45, 1)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7, ncol=2)
            ax.set_xlabel("f [GHz]")
            ax.set_title(name)
            out = folder / f"{name}.gem" / "circuit_vs_em.png"
            fig.savefig(out, dpi=100)
            print(f"  wrote {out}")


if __name__ == "__main__":
    main()

"""Compare the circuit model sets with openEMS results for the validation examples (spec §11).

Usage: .venv/bin/python tools/validate_models.py [--plots] [V4=path/to/em.s2p ...]

Reads examples/<name>/<name>.gem/em.sNp (from `gem sim --em`), simulates the
"ideal" and "hammerstad" circuit model sets and prints each example's figures
of merit with the frequency error against EM. --plots writes overlay plots
to <name>.gem/models/.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import skrf as rf

warnings.simplefilter("ignore")
from gem.circuit.engine import simulate          # noqa: E402
from gem.kicad import load_schematic             # noqa: E402
from gem.results import plot                     # noqa: E402

EX = Path(__file__).resolve().parents[1] / "examples"
NAMES = ["V1_mlin50", "V2_open_stub", "V3a_bend_square", "V3b_bend_mitred", "V4_coupled_bpf",
         "V5_branchline", "V6_shorted_stub", "V7_series_gap", "V8_cross_stubs", "V9_radial_stub",
         "V10_taper", "V11_curved_bend", "V12_wilkinson"]


def peak(f, y, mode):
    """Extremum with parabolic refinement."""
    i = int(np.argmin(y) if mode == "min" else np.argmax(y))
    if 0 < i < len(y) - 1:
        a, b, c = y[i - 1], y[i], y[i + 1]
        den = a - 2 * b + c
        if den != 0:
            return f[i] + 0.5 * (a - c) / den * (f[1] - f[0])
    return f[i]


def at(f, y, f0):
    return y[int(np.argmin(abs(f - f0)))]


def metrics(name: str, n: rf.Network) -> dict[str, float]:
    tag = name.split("_")[0].rstrip("ab")          # V1 ... V11 (V3a/V3b -> V3)
    f, s = n.f / 1e9, n.s_db
    ph21 = np.degrees(np.unwrap(np.angle(n.s[:, 1, 0])))
    if tag == "V1":
        return {"S21 phase@3G deg": ph21[-1], "S11 max dB": s[f >= 0.3, 0, 0].max()}       # in the EM pulse band
    if tag == "V2":
        return {"notch GHz": peak(f, s[:, 1, 0], "min")}
    if tag == "V3":
        return {"S11@1.5G dB": at(f, s[:, 0, 0], 1.5), "S11@3G dB": s[-1, 0, 0], "S21 phase@3G deg": ph21[-1]}
    if tag == "V4":
        band = f[s[:, 1, 0] > s[:, 1, 0].max() - 3]
        return {"centre GHz": (band.min() + band.max()) / 2, "BW MHz": (band.max() - band.min()) * 1e3,
                "IL dB": -s[:, 1, 0].max()}
    if tag == "V5":
        return {"isol min GHz": peak(f, s[:, 3, 0], "min"), "S11 min GHz": peak(f, s[:, 0, 0], "min")}
    if tag == "V6":
        hi = f > 1.5
        return {"peak GHz": peak(f, s[:, 1, 0], "max"), "notch GHz": peak(f[hi], s[hi, 1, 0], "min")}
    if tag == "V7":
        return {"S21@1G dB": at(f, s[:, 1, 0], 1.0), "S21@3G dB": s[-1, 1, 0],
                "S21 phase@1G deg": at(f, ph21, 1.0)}
    if tag == "V9":
        return {"notch GHz": peak(f, s[:, 1, 0], "min"), "notch depth dB": s[:, 1, 0].min()}
    if tag == "V10":
        return {"S11 max dB": s[:, 0, 0].max(), "S11 peak GHz": peak(f[f > 0.5], s[f > 0.5, 0, 0], "max"),
                "S21 phase@3G deg": ph21[-1]}
    if tag == "V12":
        return {"isolation min GHz": peak(f, s[:, 2, 1], "min"), "S11@1G dB": at(f, s[:, 0, 0], 1.0),
                "S21@1G dB": at(f, s[:, 1, 0], 1.0)}
    if tag == "V11":
        return {"S11@1.5G dB": at(f, s[:, 0, 0], 1.5), "S11@3G dB": s[-1, 0, 0], "S21 phase@3G deg": ph21[-1]}
    if tag == "V8":
        lo, hi = f < 1.6, f >= 1.6
        return {"notch 1 GHz": peak(f[lo], s[lo, 1, 0], "min"), "notch 2 GHz": peak(f[hi], s[hi, 1, 0], "min")}
    return {}


def main(argv: list[str]) -> int:
    plots = "--plots" in argv
    override = dict(a.split("=", 1) for a in argv if "=" in a)
    for name in NAMES:
        d, _ = load_schematic(EX / name / f"{name}.kicad_sch")
        res: dict[str, rf.Network] = {}
        for m in ("ideal", "hammerstad"):
            res[m], notes = simulate(d, model=m)
            for x in notes:
                print("   ", x)
        out = EX / name / f"{name}.gem"
        emf = override.get(name.split("_")[0]) or next(out.glob("em.s*p"), None)
        if emf:
            em = rf.Network(str(emf))
            res["EM"] = em if len(em.f) == len(res["ideal"].f) else em.interpolate(res["ideal"].frequency)
        mm = {k: metrics(name, v) for k, v in res.items()}
        print(name)
        for key in mm["ideal"]:
            row = "  ".join(f"{k:>10s} {mm[k][key]:9.4g}" for k in mm)
            extra = ""
            if "EM" in mm and "GHz" in key:
                e = mm["EM"][key]
                extra = "   vs EM: ideal {:+.1f} %, hammerstad {:+.1f} %".format(
                    100 * (mm["ideal"][key] / e - 1), 100 * (mm["hammerstad"][key] / e - 1))
            print(f"  {key:18s} {row}{extra}")
        if plots:
            plot(res, out / "models", f"{name} (ideal vs hammerstad vs EM)", show=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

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
         "V10_taper", "V11_curved_bend", "V12_wilkinson", "V13_lpf_6g",
         "V14_hairpin_bpf", "V15_stub_lpf", "V16_coupled_bpf", "V17_interdigital_bpf"]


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


def notches(f, y, bands, mode="min"):
    """Extremum in each (lo, hi) band [GHz]."""
    out = []
    for lo, hi in bands:
        k = (f >= lo) & (f <= hi)
        out.append(peak(f[k], y[k], mode))
    return out


def rel_edges(f, y, drop=3.0):
    """Edges where |S21| dB falls `drop` below its maximum (lossy filters: band position)."""
    i = int(np.argmax(y))
    lvl = y[i] - drop
    lo = np.where(y[:i] < lvl)[0]
    hi = np.where(y[i:] < lvl)[0]
    f1 = np.interp(lvl, [y[lo[-1]], y[lo[-1] + 1]], [f[lo[-1]], f[lo[-1] + 1]]) if len(lo) else np.nan
    j = i + hi[0] if len(hi) else None
    f2 = np.interp(lvl, [y[j], y[j - 1]], [f[j], f[j - 1]]) if j else np.nan
    return f1, f2


def metrics(name: str, n: rf.Network) -> dict[str, float]:
    tag = name.split("_")[0].rstrip("ab")          # V1 ... V13 (V3a/V3b -> V3)
    f, s = n.f / 1e9, n.s_db
    ph21 = np.degrees(np.unwrap(np.angle(n.s[:, 1, 0])))
    six = f[-1] > 5.9                              # M8: 6 GHz examples (wideband FR4)
    if tag == "V1":
        m = {"S21 phase@3G deg": at(f, ph21, 3), "S11 max dB": s[f >= 0.1 * f[-1], 0, 0].max()}   # EM pulse band
        if six:
            m.update({"S21 phase@6G deg": at(f, ph21, 6), "IL@1G dB": -at(f, s[:, 1, 0], 1),
                      "IL@3G dB": -at(f, s[:, 1, 0], 3), "IL@6G dB": -at(f, s[:, 1, 0], 6)})
        return m
    if tag == "V2":
        if six:
            n1, n3, n5 = notches(f, s[:, 1, 0], ((0.7, 1.3), (2.7, 3.4), (4.6, 5.5)))
            return {"notch 1 GHz": n1, "notch 3 GHz": n3, "notch 5 GHz": n5,
                    "IL@2G dB": -at(f, s[:, 1, 0], 2), "IL@4G dB": -at(f, s[:, 1, 0], 4)}
        return {"notch GHz": peak(f, s[:, 1, 0], "min")}
    if tag == "V3":
        m = {"S11@1.5G dB": at(f, s[:, 0, 0], 1.5), "S11@3G dB": at(f, s[:, 0, 0], 3),
             "S21 phase@3G deg": at(f, ph21, 3)}
        if six:
            m.update({"S11@4.5G dB": at(f, s[:, 0, 0], 4.5), "S11@6G dB": at(f, s[:, 0, 0], 6),
                      "S21 phase@6G deg": at(f, ph21, 6)})
        return m
    if tag == "V4":
        band = f[s[:, 1, 0] > s[:, 1, 0].max() - 3]
        return {"centre GHz": (band.min() + band.max()) / 2, "BW MHz": (band.max() - band.min()) * 1e3,
                "IL dB": -s[:, 1, 0].max()}
    if tag == "V5":
        return {"isol min GHz": peak(f, s[:, 3, 0], "min"), "S11 min GHz": peak(f, s[:, 0, 0], "min")}
    if tag == "V6":
        if six:     # passband maxima are too flat to locate reliably (+-0.05 dB over +-100 MHz)
            n2, n4 = notches(f, s[:, 1, 0], ((1.6, 2.4), (3.6, 4.4)))
            return {"notch 2 GHz": n2, "notch 4 GHz": n4, "S21@1G dB": at(f, s[:, 1, 0], 1),
                    "S21@3G dB": at(f, s[:, 1, 0], 3)}
        hi = f > 1.5
        return {"peak GHz": peak(f, s[:, 1, 0], "max"), "notch GHz": peak(f[hi], s[hi, 1, 0], "min")}
    if tag == "V7":
        if six:     # 1 GHz is near the 6 GHz pulse's lower edge: weak-|S21| phase unreliable there
            return {"S21@1G dB": at(f, s[:, 1, 0], 1.0), "S21@3G dB": at(f, s[:, 1, 0], 3),
                    "S21@6G dB": at(f, s[:, 1, 0], 6), "S21 phase@3G deg": at(f, ph21, 3.0)}
        return {"S21@1G dB": at(f, s[:, 1, 0], 1.0), "S21@3G dB": at(f, s[:, 1, 0], 3),
                "S21 phase@1G deg": at(f, ph21, 1.0)}
    if tag == "V13":
        k = np.where(s[:, 1, 0] < -3)[0]
        return {"-3 dB GHz": f[k[0]] if len(k) else np.nan, "S11 max pass dB": s[(f > 0.1) & (f < 2.25), 0, 0].max(),
                "S21@3G dB": at(f, s[:, 1, 0], 3), "S21@4G dB": at(f, s[:, 1, 0], 4),
                "S21@5G dB": at(f, s[:, 1, 0], 5), "S21@6G dB": at(f, s[:, 1, 0], 6),
                "IL@1G dB": -at(f, s[:, 1, 0], 1)}
    if tag in ("V14", "V16", "V17"):               # M11/M12 wizard bandpass filters (lossy FR4)
        band = (f > 1.4) & (f < 2.6)
        f1, f2 = rel_edges(f[band], s[band, 1, 0])
        return {"peak S21 dB": s[band, 1, 0].max(), "edge1 (-3dB rel) GHz": f1, "edge2 (-3dB rel) GHz": f2,
                "centre GHz": (f1 + f2) / 2, "BW MHz": (f2 - f1) * 1e3,
                "S11 min pass dB": s[(f > f1) & (f < f2), 0, 0].min(), "S21@1.5G dB": at(f, s[:, 1, 0], 1.5)}
    if tag == "V15":
        k = np.where(s[:, 1, 0] < -3)[0]
        return {"-3 dB GHz": f[k[0]] if len(k) else np.nan, "IL@1G dB": -at(f, s[:, 1, 0], 1),
                "S11 max pass dB": s[(f > 0.1) & (f < 1.4), 0, 0].max(), "S21@2.5G dB": at(f, s[:, 1, 0], 2.5),
                "S21@3G dB": at(f, s[:, 1, 0], 3), "S21@4G dB": at(f, s[:, 1, 0], 4)}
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
            if len(em.f) != len(res["ideal"].f) or em.f[-1] != res["ideal"].f[-1]:
                lo, hi = max(em.f[0], res["ideal"].f[0]), min(em.f[-1], res["ideal"].f[-1])
                for k in list(res):                         # compare on the common range only
                    res[k] = res[k][f"{lo}-{hi}hz"]
                em = em.interpolate(res["ideal"].frequency)
                print(f"    (EM sweep {em.f[0] / 1e9:g}-{hi / 1e9:g} GHz: compared on the common range)")
            res["EM"] = em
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

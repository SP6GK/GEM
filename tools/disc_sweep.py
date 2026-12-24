"""openEMS characterisation of stripline and CPWG discontinuities (spec §9.5, M19b, D34, D37).

Each case is the discontinuity between feeds of the same lines, lossless, zero-thickness copper, all ports
excited. The feeds are removed with the propagation constant of a straight line of the same
cross-section ("thru" cases) scaled by the ratio of the port-line phase constants, since the mesh of a case, and
with it the line, differs from the thru's (Z0 up to 3 %; the leftover feed phase fell into the small shifts), S is referenced to the measured line
impedances, and a small equivalent circuit at the element's pins is fitted over BANDS:

  open / short : line extension d
  gap          : series Cs and end extension d (pi network)
  step         : ideal impedance step with reference-plane shifts d1, d2
  bend         : T network, series-inductance length dl and shunt-capacitance length dc
  curve        : line of effective length d and impedance ratio kz
  tee / cross  : arm length per pin, shunt C and mutual inductance M >= 0 of adjacent arms at the node

Lengths are stored in units of the scale (stripline: plane spacing b; CPWG: substrate height H).

Usage: .venv/bin/python tools/disc_sweep.py sl|cpw OUT.json [--kinds open,gap] [--jobs 4] [--threads N] [--refine 2]
                                            [--er 4.4] [--limit N]
       .venv/bin/python tools/disc_sweep.py --analyse OUT.json
       .venv/bin/python tools/disc_sweep.py --emit sl|cpw OUT.json TABLE.py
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
C0 = 299_792_458.0
SCALE = {"sl": 2.0e-3, "cpw": 1.0e-3}           # b, H
FSTOPS = {"sl": 12e9, "cpw": 6e9}               # sl: a short pulse, b = 0.14 wavelengths at the top of the band
BANDS = {"sl": (2.5e9, 8e9), "cpw": (1.5e9, 5e9)}
U_SL = (0.1, 0.25, 0.5, 1.0)                    # W/b
G_SL = (0.05, 0.1, 0.2, 0.4)                    # gap/b
MIT = (0.0, 0.3, 0.6)
RW = (1.0, 1.5, 3.0)                            # R/W
W_CP = (0.4, 1.0, 2.0)                          # W/H
S_CP = (0.15, 0.3, 0.6)                         # S/H
G_CP = (0.15, 0.3, 0.6)                         # gap/H
R_CP = (1.0, 2.0)                               # R/(W + 2S)


def cases(fam: str) -> list[tuple]:
    if fam == "sl":
        pairs = list(itertools.combinations(U_SL, 2))
        eq = list(itertools.combinations_with_replacement(U_SL, 2))
        return ([("thru", u) for u in U_SL] + [("open", u) for u in U_SL]
                + [("gap", u, g) for u in U_SL for g in G_SL] + [("step", *p) for p in pairs]
                + [("bend", u, m) for u in U_SL for m in MIT] + [("curve", u, r) for u in U_SL for r in RW]
                + [("tee", a, b, c) for a, b in eq for c in U_SL] + [("cross", a, b) for a, b in eq])
    ws = list(itertools.product(W_CP, S_CP))
    return ([("thru", w, s) for w, s in ws] + [("open", w, s) for w, s in ws] + [("short", w, s) for w, s in ws]
            + [("gap", w, s, g) for w, s in ws for g in G_CP]
            + [("step", a, b, s) for a, b in itertools.combinations(W_CP, 2) for s in S_CP]
            + [("curve", w, s, r) for w, s in ws for r in R_CP] + [("tee", w, s) for w, s in ws])


def feed_len(fam):
    return (3.0 if fam == "sl" else 8.0) * SCALE[fam]


def design(fam: str, case: tuple, er: float):
    from gem.build import build_substrate
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    from gem.elements import REGISTRY
    x, kind, lf = SCALE[fam], case[0], feed_len(fam)
    if fam == "sl":
        h = f"{x / 2 * 1e3}mm"
        sub = build_substrate("SUB1", "STACKUP", REGISTRY["STACKUP"].resolve_params(
            {"H": f"{h}/{h}", "Er": str(er), "TanD": "0", "T": "0um", "Gnd": "L1/L3"}), None)
        sh = {"Layer": "L2"}
        line = lambda c: ("SLIN", {"W": c * x, **sh})                                     # noqa: E731
        two = lambda t, **k: (t, {**k, **sh})                                              # noqa: E731
    else:
        sub = Substrate("SUB1", er, x, 0.0, 0.0, 5.8e7)
        line = lambda c: ("CPWLIN", {"W": c[0] * x, "S": c[1] * x})                      # noqa: E731
        two = lambda t, **k: (t, k)                                                        # noqa: E731
    a = case[1:]
    if fam == "sl":
        w = [u * x for u in a]
        mid, arms = {
            "thru": (None, a[:1] * 2), "open": (("SOPEN", {"W": w[0]}), a[:1]),
            "gap": (("SGAP", {"W": w[0], "S": w[-1]}), a[:1] * 2),
            "step": (("SSTEP", {"W1": w[0], "W2": w[-1]}), a[:2]),
            "bend": (("SBEND", {"W": w[0], "Angle": 90.0, "Miter": a[-1]}), a[:1] * 2),
            "curve": (("SCURVE", {"W": w[0], "Angle": 90.0, "Radius": a[-1] * w[0]}), a[:1] * 2),
            "tee": (("STEE", {"W1": w[0], "W2": w[1 % len(w)], "W3": w[-1], "Flip": 0}), a[:3]),
            "cross": (("SCROSS", {"W1": w[0], "W3": w[0], "W2": w[-1], "W4": w[-1]}), (a[0], a[-1]) * 2)}[kind]
        if mid:
            mid = two(mid[0], **mid[1])
    else:
        w, s = a[0] * x, (a[2] if kind == "step" else a[1]) * x
        ws = {"W": w, "S": s}
        c1 = (a[0], a[2] if kind == "step" else a[1])
        a3 = a[-1]                                  # third value of step / gap / curve (the table below is built whole)
        mid, arms = {
            "thru": (None, (c1, c1)), "open": (("CPWOPEN", ws), (c1,)), "short": (("CPWSHORT", ws), (c1,)),
            "gap": (("CPWGAP", {**ws, "Gap": a[-1] * x}), (c1, c1)),
            "step": (("CPWSTEP", {"W1": w, "S1": s, "W2": a[1] * x, "S2": s}), (c1, (a[1], a3))),
            "curve": (("CPWCURVE", {**ws, "Angle": 90.0, "Radius": a[-1] * (w + 2 * s)}), (c1, c1)),
            "tee": (("CPWTEE", {"W1": w, "W2": w, "W3": w, "S": s}), (c1,) * 3)}[kind]
    def full(t, p):
        cls = REGISTRY[t]
        return {q.name: p.get(q.name, q.default) for q in cls.params if p.get(q.name, q.default) is not None}
    els, nets, ports = [], {}, []
    for i, c in enumerate(arms, 1):
        t, p = line(c)
        inner = "m" if kind == "thru" else f"n{i}"
        pins = {"1": f"p{i}", "2": inner} if i == 1 else {"1": inner, "2": f"p{i}"}
        els.append(Element(f"F{i}", t, full(t, {**p, "L": lf}), pins, "SUB1"))
        ports.append(Port(i, f"P{i}", 50.0, f"p{i}"))
        nets.setdefault(f"p{i}", []).append((f"P{i}", "1"))
    if mid:
        els.append(Element("D1", mid[0], full(*mid), {str(i): f"n{i}" for i in range(1, len(arms) + 1)}, "SUB1"))
    for e in els:
        for pin, n in e.pins.items():
            nets.setdefault(n, []).append((e.ref, pin))
    d = Design("disc", {"SUB1": sub}, els, {n: Net(n, v) for n, v in nets.items()}, ports,
               Sweep(0.1e9, FSTOPS[fam], 60), EMSetup(losses=False, excite="all", margin=2 * x if fam == "sl" else None))
    return d, list(arms)


def run_case(job):
    fam, case, er, refine, work, threads, *rest = job
    reuse = bool(rest and rest[0])
    os.environ["GEM_EM_THREADS"] = str(threads)
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    t0 = time.time()
    try:
        d, arms = design(fam, case, er)
        lay, dg = place(d)
        bad = [x.message for x in dg if x.level in ("warning", "error")]
        if lay is None or bad:                          # a shorted layout must not become a table entry
            return case, None, f"placement: {bad or dg}"
        pl, dg = plan(d, lay, refine=refine)
        if pl is None:
            return case, None, f"plan: {dg}"
        lines: dict = {}
        name = "_".join(str(v) for v in case) + f"_er{er:g}_r{refine:g}"
        net, dg = simulate(d, lay, pl, Path(work) / name, progress=lambda *a: None, port_lines=lines, reuse=reuse)
        f = net.f
        k = (f >= BANDS[fam][0]) & (f <= BANDS[fam][1])
        z = [float(np.median(np.real(lines[i][0][k]))) for i in range(1, len(arms) + 1)]
        net.renormalize(z)
        # phase constant of the feeds on this case's own mesh: beta/f linear in f, robust against the glitches of
        # an excited port at standing-wave nulls
        bf = []
        for i in range(1, len(arms) + 1):
            q = np.imag(lines[i][1][k]) / f[k]
            keep = np.abs(q / np.median(q) - 1) < 0.05
            bf.append([float(v) for v in np.polyfit(f[k][keep], q[keep], 1)])
        warn = [str(x) for x in dg if x.level == "warning"]
        return case, {"case": list(case), "er": er, "refine": refine, "z": z, "beta": bf, "f": f[k].tolist(),
                      "re": net.s[k].real.tolist(), "im": net.s[k].imag.tolist(), "cells": pl.cells,
                      "warn": warn, "sec": time.time() - t0}, None
    except Exception as e:                       # noqa: BLE001 - reported, the sweep continues
        return case, None, repr(e)


# ---- extraction ------------------------------------------------------------------------------------

def arm_keys(fam, case):
    k, a = case[0], case[1:]
    if fam == "sl":
        return {"step": a[:2], "tee": a[:3], "cross": (a[0], a[1]) * 2 if k == "cross" else ()}.get(
            k, (a[0],) * (1 if k == "open" else 2))
    c = (a[0], a[2] if k == "step" else a[1])
    return {"step": (c, (a[1], a[2]) if k == "step" else c), "tee": (c,) * 3}.get(
        k, (c,) * (1 if k in ("open", "short") else 2))


def s_junction(z, theta):
    """Ideal parallel junction of lines z_i with electrical arm lengths theta_i (F, n), referenced to z."""
    y = 1 / np.asarray(z)
    n = len(y)
    s = 2 * np.sqrt(np.outer(y, y)) / y.sum() - np.eye(n)
    e = np.exp(-1j * theta)
    return s[None] * e[:, :, None] * e[:, None, :]


def s_node(f, z, theta, c, m, x):
    """Junction with shunt C = c eps0 4.4 x, mutual inductance m mu0 x of adjacent arms and arm lengths theta (F, n)."""
    from gem.circuit.disc import EPS0, MU0, node_y
    q = np.sqrt(np.asarray(z))
    y = node_y(f, len(q), c * EPS0 * 4.4 * x, m * MU0 * x) * q[:, None] * q[None, :]
    i = np.eye(len(q))
    e = np.exp(-1j * theta)
    return np.linalg.solve(i + y, i - y) * e[:, :, None] * e[:, None, :]


def s_line(theta, kz):
    """Line of impedance ratio kz and electrical length theta between unit reference impedances."""
    a = np.cos(theta)
    b, c = 1j * kz * np.sin(theta), 1j * np.sin(theta) / kz
    d = 2 * a + b + c
    s = np.zeros((len(theta), 2, 2), dtype=complex)
    s[:, 0, 0] = s[:, 1, 1] = (b - c) / d
    s[:, 0, 1] = s[:, 1, 0] = 2 / d
    return s


def s_tee_net(b, dl, dc):
    """T network of a short bend: series inductance dl/2 - shunt capacitance dc - series dl/2 (as line lengths)."""
    zs, y = 1j * b * dl / 2, 1j * b * dc
    a = 1 + zs * y
    bb, c = zs * (2 + zs * y), y
    d = 2 * a + bb + c
    s = np.zeros((len(b), 2, 2), dtype=complex)
    s[:, 0, 0] = s[:, 1, 1] = (bb - c) / d
    s[:, 0, 1] = s[:, 1, 0] = 2 / d
    return s


def analyse(fam: str, recs: list[dict]) -> list[dict]:
    from scipy.optimize import least_squares
    x, lf = SCALE[fam], feed_len(fam)
    beta, zline, cal = {}, {}, {}
    for r in recs:
        if r["case"][0] != "thru":
            continue
        f = np.array(r["f"])
        s21 = (np.array(r["re"]) + 1j * np.array(r["im"]))[:, 1, 0]
        th = -np.unwrap(np.angle(s21))
        th -= 2 * np.pi * np.round((th[0] - th[0] / 1) / (2 * np.pi))
        # absolute phase: the slope fixes the 2 pi branch
        n = np.polyfit(f, th, 1)
        th -= 2 * np.pi * round(n[1] / (2 * np.pi))
        key = (arm_keys(fam, tuple(r["case"]))[0], r["er"], r["refine"])
        beta[key] = np.polyfit(f, th / (2 * lf) / f, 1)          # beta/f, linear in f
        zline[key] = r["z"][1]
        if "beta" in r:                    # port sections read ~0.35 % low: calibrate them on the line's phase
            cal[key] = float(np.mean(np.polyval(beta[key], f) / np.mean([np.polyval(q, f) for q in r["beta"]], axis=0)))
    out = []
    for r in recs:
        case = tuple(r["case"])
        kind = case[0]
        f = np.array(r["f"])
        s = np.array(r["re"]) + 1j * np.array(r["im"])
        keys = [(k, r["er"], r["refine"]) for k in arm_keys(fam, case)]
        if any(k not in beta for k in keys):
            continue
        own = r.get("beta") if kind not in ("thru", "open", "short") else None     # one-ports: own port glitches
        b = np.stack([np.polyval(own[i], f) * f * cal[k] if own else np.polyval(beta[k], f) * f for i, k in enumerate(keys)], axis=1)
        e = np.exp(1j * b * lf)
        s = s * e[:, :, None] * e[:, None, :]                      # at the element pins
        z = np.array(r["z"] if own else [zline[k] for k in keys])
        ee = float(np.mean((b[:, 0] * C0 / (2 * np.pi * f)) ** 2))
        rec = {"case": case, "er": r["er"], "refine": r["refine"], "z": z.tolist(), "eps": ee}
        if kind == "thru":
            rec |= {"p": [], "err": float(np.max(np.abs(s[:, 0, 0])))}
            out.append(rec)
            continue
        if kind in ("open", "short"):
            g = s[:, 0, 0] * (1 if kind == "open" else -1)
            d = -np.unwrap(np.angle(g)) / (2 * b[:, 0])
            p = [float(np.median(d))]          # median: the one-port's own line measurement glitches at nulls
            m = (1 if kind == "open" else -1) * np.exp(-2j * b[:, :1] * p[0])[:, :, None]
        elif kind == "gap":
            i2 = np.eye(2)
            y = np.stack([np.linalg.solve(i2 + q, i2 - q) for q in s]) / z[0]
            om = 2 * np.pi * f
            cs = float(np.mean(-y[:, 1, 0].imag / om))
            yp = np.mean([(y[:, 0, 0] + y[:, 1, 0]).imag, (y[:, 1, 1] + y[:, 1, 0]).imag], axis=0)
            d = float(np.mean(np.arctan(yp * z[0]) / b[:, 0]))
            p = [d, cs]
            yy = np.zeros_like(y)
            ypm = 1j * np.tan(b[:, 0] * d) / z[0]
            yy[:, 0, 0] = yy[:, 1, 1] = ypm + 1j * om * cs
            yy[:, 0, 1] = yy[:, 1, 0] = -1j * om * cs
            m = np.stack([np.linalg.solve(i2 + q * z[0], i2 - q * z[0]) for q in yy])
        else:
            if kind == "bend":
                fn = lambda q: s_tee_net(b[:, 0], q[0] * x, q[1] * x)                       # noqa: E731
                x0 = [0.3, 0.3]
            elif kind == "curve":
                fn = lambda q: s_line(b[:, 0] * q[0] * x, q[1])                           # noqa: E731
                x0 = [0.5, 1.0]
            elif kind in ("tee", "cross"):       # M >= 0 keeps one of two equivalent solutions: the table is interpolated
                n = 2 if kind == "cross" else 3
                arms = (lambda q: np.array([q[0], q[1]] * 2)) if kind == "cross" else (lambda q: np.array(q[:3]))
                fn = lambda q: s_node(f, z, b * arms(q) * x, q[n], q[n + 1], x)            # noqa: E731
                x0 = [0.1] * n + [0.0, 0.01]
            else:
                fn = lambda q: s_junction(z, b * np.array(q) * x)                          # noqa: E731
                x0 = [0.0] * len(z)
            node = kind in ("tee", "cross")
            res = least_squares(lambda q: np.r_[(lambda v: np.r_[v.real, v.imag])((fn(q) - s).ravel()),
                                                0.1 * np.array(q) if node and kind == "tee" else []], x0,
                                bounds=([-20.0] * (len(x0) - 1) + [0.0 if node else -20.0], 20.0),
                                x_scale=[0.1] * n + [0.5, 0.02] if node else 1.0)
            m = fn(res.x)
            p = [float(v) for v in res.x]
        if kind in ("open", "short", "gap"):
            p[0] /= x
        rec |= {"p": p, "err": float(np.max(np.abs(m - s)))}
        out.append(rec)
    return out


def emit(fam: str, src: Path, dst: Path) -> None:
    """Regular tables per kind from the highest refine of every case; kinds with missing cases are left out."""
    from gem.circuit.cross2d import EPS0
    best = {}
    for r in analyse(fam, json.loads(src.read_text())):
        if r["er"] == 4.4 and (r["case"] not in best or r["refine"] > best[r["case"]]["refine"]):
            best[r["case"]] = r
    x = SCALE[fam]
    if fam == "sl":
        axes = {"open": (U_SL,), "gap": (U_SL, G_SL), "step": (U_SL, U_SL), "bend": (U_SL, MIT), "curve": (U_SL, RW),
                "tee": (U_SL, U_SL, U_SL), "cross": (U_SL, U_SL)}
    else:
        axes = {"open": (W_CP, S_CP), "short": (W_CP, S_CP), "gap": (W_CP, S_CP, G_CP), "step": (W_CP, W_CP, S_CP),
                "curve": (W_CP, S_CP, R_CP), "tee": (W_CP, S_CP)}
    out, missing = {}, {}
    for kind, ax in axes.items():
        shape = tuple(len(a) for a in ax)
        data, miss = None, []
        for idx in np.ndindex(*shape):
            v = tuple(a[i] for a, i in zip(ax, idx))
            swap = kind in ("step", "tee", "cross") and len(v) > 1 and v[0] > v[1] and not (fam == "cpw" and kind == "tee")
            key = (kind, v[1], v[0], *v[2:]) if swap else (kind, *v)
            if kind == "step" and v[0] == v[1]:
                q = [0.0, 0.0]
            elif key not in best:
                miss.append(key)
                continue
            else:
                q = list(best[key]["p"])
                if kind == "gap":
                    q[1] /= EPS0 * 4.4 * x                      # Cs / (eps0 er scale)
                if kind == "curve":                             # length / centreline length: smooth over the table
                    q[0] /= v[-1] * (v[0] if fam == "sl" else v[0] + 2 * v[1]) * np.pi / 2
                if kind == "step" and fam == "cpw":            # beyond the ground pull-back (narrow side, S long)
                    q[0] -= v[2]
                if swap:
                    q[0], q[1] = q[1], q[0]
            if data is None:
                data = np.zeros(shape + (len(q),))
            data[idx] = q
        if miss:
            missing[kind] = miss
        else:
            out[kind] = {"axes": [list(a) for a in ax], "data": np.round(data, 5).tolist()}
    body = ",\n".join(f"    {k!r}: {v!r}" for k, v in out.items())
    dst.write_text(f'''"""EM-characterised {'stripline' if fam == 'sl' else 'CPWG'} discontinuities (generated by tools/disc_sweep.py --emit; do not edit).

Lengths in units of the {'plane spacing b' if fam == 'sl' else 'substrate height H'}, Cs of gaps and C of junctions in eps0 er x that scale, M of junctions in
mu0 x that scale, curve length relative to its centreline. Source: docs/data/{src.name}; spec §9.5.
"""
TABLE = {{
{body}
}}
''')
    print(f"wrote {dst}: {', '.join(out)}" + (f"; incomplete: { {k: len(v) for k, v in missing.items()} }" if missing else ""))


def main(argv):
    opt = lambda k, d: type(d)(argv[argv.index(k) + 1]) if k in argv else d              # noqa: E731
    fam, out = argv[0], Path(argv[1])
    er, refine, jobs = opt("--er", 4.4), opt("--refine", 2.0), opt("--jobs", 4)
    kinds = opt("--kinds", "").split(",") if "--kinds" in argv else None
    todo = [c for c in cases(fam) if kinds is None or c[0] in kinds][:opt("--limit", 10 ** 6)]
    done = json.loads(out.read_text()) if out.exists() else []
    have = {(tuple(r["case"]), r["er"], r["refine"]) for r in done}
    reuse = "--reextract" in argv           # evaluate the saved probe files of earlier runs again (all cases)
    work = (out.parent / f"{opt('--runs', out.stem + '_runs')}").resolve()
    if reuse:
        done = []
        todo = [c for c in todo if (work / ("_".join(str(v) for v in c) + f"_er{er:g}_r{refine:g}")).is_dir()]
    else:
        todo = [c for c in todo if (c, er, refine) not in have]
    threads = opt("--threads", max(1, (os.cpu_count() or 4) // jobs))
    print(f"{len(todo)} cases, {jobs} at a time, {threads} threads each", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=8) as pool:
        for i, (case, rec, err) in enumerate(pool.imap_unordered(
                run_case, [(fam, c, er, refine, str(work), threads, reuse) for c in todo]), 1):
            if rec is None:
                print(f"FAILED {case}: {err}", flush=True)
                continue
            done.append(rec)
            tmp = out.with_suffix(".tmp")
            tmp.write_text(json.dumps(done))
            tmp.replace(out)
            print(f"[{i}/{len(todo)} {time.time() - t0:.0f}s] {case} {rec['cells'] / 1e6:.2f} Mc {rec['sec']:.0f} s "
                  f"{' '.join(rec['warn'])}", flush=True)
    return 0


if __name__ == "__main__":
    if sys.argv[1] == "--analyse":
        recs = json.loads(Path(sys.argv[2]).read_text())
        fam = "cpw" if any(len(r["case"]) == 3 and r["case"][0] == "thru" for r in recs) else "sl"
        for r in sorted(analyse(fam, recs), key=lambda r: str(r["case"])):
            ps = " ".join(f"{v:+.4f}" if abs(v) > 1e-6 or v == 0 else f"{v * 1e15:.2f}f" for v in r["p"])
            print(f"{str(r['case']):28s} er {r['er']:g} r{r['refine']:g} z {np.round(r['z'], 1)} eps {r['eps']:.3f} "
                  f"p {ps}  max|dS| {r['err']:.3f}")
    elif sys.argv[1] == "--emit":
        emit(sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]))
    else:
        raise SystemExit(main(sys.argv[1:]))

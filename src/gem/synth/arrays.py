"""Coupled-resonator arrays: hairpin and interdigital bandpass filters (spec §14.5, M12).

All resonators lie side by side and are modelled as ONE multi-conductor
coupled block (MCLINn), so every arm couples to every other arm (the
hairpin's own second arm and non-adjacent resonators included). The block
is split into sections where a tap tee replaces an outer line.

Design (coupled-resonator method, Hong & Lancaster ch. 8) on GEM's circuit
models (gem.synth.resonator), lossless, Er at f0:
1. Zr: the first of Z0, 1.1·Z0, ... whose tap can reach the needed Qe;
   resonator length so that an isolated resonator resonates at f0;
2. start: gaps from isolated pairs (k = FBW/sqrt(g_i g_i+1)), tap estimate;
3. Dishal, in place (neighbours detuned by a via on one open end): resonator
   lengths for f0, end resonators' tap for Qe = g0 g1/FBW (S11 group delay)
   with their length for the delay peak at f0, gaps for k;
4. final tuning (user decision M12, amends D20): least-squares match of the
   full filter's |S11| to the lumped prototype over the passband and skirts,
   varying lengths (±4 %), gaps (±25 %) and taps. Per-resonator steps leave
   1-3 % relative detuning (neighbours detune each other differently when
   resonant) and cannot see couplings between non-adjacent resonators
   (interdigital: ~15 % of the main coupling).
Resonators of different length share the block length; the difference is a
line extension at their open ends.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import least_squares

from ..elements import REGISTRY
from ..elements.mclinn import N_MAX, type_for
from ..units import Kind
from . import ideal as idl
from . import mstrip as ms
from . import resonator as rs
from .chain import Array, Part, Section, _nets, number, walk
from .filter import VIA_D, Builder, Implementation, Option, opt_z, register

C0 = 299_792_458.0


@dataclass
class Geo:
    kind: str                       # "hairpin" | "interdigital"
    w: float                        # resonator line width
    gaps: list[float]               # gap between resonators r, r+1
    lengths: list[float]            # line (arm) length per resonator
    ga: float = 0.0                 # hairpin: gap between the two arms of one hairpin
    radius: float = 0.0             # hairpin: U-turn centreline radius
    wf: float = 0.0                 # tap tee branch (feed) width
    taps: dict[int, float] = field(default_factory=dict)   # resonator -> tee centre from the U-turn/via end
    via: tuple[float, float] = (0.6e-3, 1.2e-3)            # interdigital (D, Pad)

    @property
    def per(self) -> int:
        return 2 if self.kind == "hairpin" else 1

    @staticmethod
    def side(r: int) -> str:
        """U-turn (hairpin) / via (interdigital) side of resonator r; alternates."""
        return "R" if r % 2 == 0 else "L"


def build(geo: Geo, res: list[int], feeds: dict[int, int] | None = None, feed_len: float = 0.0,
          w0: float = 0.0, detuned: dict[int, int] | None = None, open_tees: tuple[int, ...] = ()) -> Array:
    """Array of the resonators `res` (consecutive). feeds: port number -> tapped resonator.

    For extraction: `detuned` resonators (r -> its line 0..per-1) get that line's open end
    short-circuited by a via (Dishal), `open_tees` resonators get their tap tee with the
    branch left open."""
    feeds = feeds or {}
    detuned = detuned or {}
    per, w = geo.per, geo.w
    nl = per * len(res)
    line_gaps = []
    for i, r in enumerate(res):
        if per == 2:
            line_gaps.append(geo.ga)
        if i < len(res) - 1:
            line_gaps.append(geo.gaps[r])
    length = min(geo.lengths[r] for r in res)
    # tap tees: outer line of the first / last resonator
    tees = {}
    for r in list(feeds.values()) + list(open_tees):
        line = 0 if r == res[0] else nl - 1
        t = geo.taps[r]
        x = length - t if geo.side(r) == "R" else t
        lo, hi = x - geo.wf / 2, x + geo.wf / 2
        if lo < -1e-9 or hi > length + 1e-9:
            raise ms.SynthError(f"tap of resonator {r + 1} does not fit on the coupled lines "
                                f"(t={t * 1e3:.3f} mm, tee {geo.wf * 1e3:.3f} mm, lines {length * 1e3:.3f} mm)")
        tees[line] = (max(lo, 0.0), min(hi, length))
    ivs = list(tees.values())
    if len(ivs) == 2 and abs(ivs[0][0] - ivs[1][0]) > 1e-9 and ivs[0][0] < ivs[1][1] and ivs[1][0] < ivs[0][1]:
        raise ms.SynthError("input and output taps overlap along the lines (change Zr or the gap between arms)")
    cuts = sorted({0.0, length, *[v for iv in ivs for v in iv]})
    cuts = [c for i, c in enumerate(cuts) if i == 0 or c - cuts[i - 1] > 1e-9]
    sections = []
    for x0, x1 in zip(cuts[:-1], cuts[1:]):
        ins = {line: iv for line, iv in tees.items() if iv[0] <= x0 + 1e-9 and x1 <= iv[1] + 1e-9}
        lines = [k for k in range(nl) if k not in ins]
        part = _block(lines, line_gaps, w, x1 - x0) if lines else None
        inserts = {line: Part("MTEE", {"W1": w, "W2": w, "W3": geo.wf, "Flip": 0 if line == 0 else 1})
                   for line in ins}
        sections.append(Section(part, lines, inserts))
    arr = Array(nl, sections)
    for i, r in enumerate(res):
        u = geo.side(r)
        free = "L" if u == "R" else "R"
        ext = geo.lengths[r] - length
        lines = [per * i + k for k in range(per)]
        for k, line in enumerate(lines):
            seq = [Part("MLIN", {"W": w, "L": ext})] if ext > 1e-6 else []
            if detuned.get(r) == k:
                d = min(geo.via[0], 0.5 * w)
                seq.append(Part("MVIA", {"D": d, "Pad": max(w, 1.2 * d)}, pin_out=None))
            else:
                seq.append(Part("MOPEN", {"W": w}, pin_out=None))
            arr.ends[(line, free)] = seq
        if per == 2:
            ang = -180.0 if u == "R" else 180.0
            arr.links.append(((lines[0], u), (lines[1], u),
                              [Part("MCURVE", {"W": w, "Angle": ang, "Radius": geo.radius})]))
        else:
            arr.ends[(lines[0], u)] = [Part("MVIA", {"D": geo.via[0], "Pad": geo.via[1]}, pin_out=None)]
    for port, r in sorted(feeds.items()) + [(0, r) for r in open_tees]:
        line = 0 if r == res[0] else nl - 1
        k = next(i for i, sec in enumerate(sections) if line in sec.inserts)
        if port == 0:                                    # extraction: tee branch left open
            arr.feeds.append((0, k, line, "3", [Part("MOPEN", {"W": geo.wf}, pin_out=None)]))
            continue
        seq = [Part("MLIN", {"W": w0, "L": feed_len})] if feed_len > 0 else []
        arr.feeds.append((port, k, line, "3", seq))
    return arr


def _block(lines: list[int], line_gaps: list[float], w: float, length: float) -> Part:
    n = len(lines)
    etype = type_for(n) if n > 1 else "MLIN"
    if n == 1:
        return Part(etype, {"W": w, "L": length})
    gaps = [line_gaps[lines[i]] if lines[i + 1] == lines[i] + 1 else None for i in range(n - 1)]
    if None in gaps:
        raise ValueError("coupled block lines must be adjacent")
    if n == 2:
        return Part(etype, {"W": w, "S": gaps[0], "L": length})
    common = max(set(gaps), key=lambda g: (gaps.count(g), -g))
    p = {"W": w, "S": common, "L": length}
    p.update({f"S{i + 1}": g for i, g in enumerate(gaps) if abs(g - common) > 1e-12})
    return Part(etype, p)


def _ends(res: list[int], n: int) -> tuple[int, ...]:
    """End resonators (with a tap tee) among `res`."""
    return tuple(r for r in (0, n - 1) if r in res)[: 1 if n == 1 else 2]


def to_ckt(arr: Array, sub, f, probe: tuple[int, str] | None = None, z0: float = 50.0) -> rs.Ckt:
    """Circuit of an Array: P1 is the feed port, or `probe` (line, side) at a line end."""
    number(arr)
    nets = _nets(arr)
    node = {}
    for i, net in enumerate(nets):
        for n_ in net:
            node[n_] = f"n{i}"
    parts = {p.ref: p for p in walk(arr)}
    members: dict[str, list] = {}
    for (ref, pin), nd in node.items():
        members.setdefault(nd, []).append((ref, pin))

    def width_at(ref, pin):
        nd = node.get((ref, pin))
        ws = {round(REGISTRY[parts[r].etype].pin_width(REGISTRY[parts[r].etype]._check(dict(parts[r].params)), q), 12)
              for r, q in members.get(nd, []) if r != ref and r in parts
              and REGISTRY[parts[r].etype].pin_width(REGISTRY[parts[r].etype]._check(dict(parts[r].params)), q)}
        return ws.pop() if len(ws) == 1 else None
    c = rs.Ckt(sub, f)
    for p in walk(arr):
        pins = REGISTRY[p.etype].pins
        # only the via model uses attached widths today; computing them for every part would cost
        # time in the many extraction circuits
        att = {pin: width_at(p.ref, pin) for pin in pins} if p.etype == "MVIA" else None
        c.el(p.etype, [node.get((p.ref, pin), f"x_{p.ref}_{pin}") for pin in pins], attached=att, **p.params)
    if probe is not None:
        c.port(node[arr.outer(*probe)], z0)
    else:
        for k in (1, 2):
            if ("P" + str(k), "1") in node:
                c.port(node[(f"P{k}", "1")], z0)
    return c


class ResonatorArray(Implementation):
    response = "bandpass"
    method = ("gaps, taps and lengths from the GEM circuit model (in-place resonator extraction and a final "
              "tuning step); one multi-conductor block over all lines")
    kind = ""
    tap_ref = ""
    min_order = 2

    # resonator-specific pieces
    tap_hint = ""

    def geometry(self, spec, sub, opt, zr: float) -> Geo:
        raise NotImplementedError

    def length_estimate(self, geo: Geo, sub, f0: float) -> float:
        raise NotImplementedError

    def tap_estimate(self, geo: Geo, qe: float, z0: float, zr: float, length: float, sub, f0) -> float:
        raise NotImplementedError

    def ideal_blocks(self, g, fbw, zr, z0, f0) -> list:
        """Ideal TEM equivalent of the resonator array (wizard's 'ideal' curve)."""
        raise NotImplementedError

    def ideal_only(self, spec, g, sub, opt) -> list:
        """The ideal model without the physical synthesis (mask search; Zr = option or Z0)."""
        return self.ideal_blocks(g, spec.fbw, opt["Zr"] or spec.z0, spec.z0, spec.f0)

    ZR_AUTO = (1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6)     # x Z0, tried in turn when Zr is not given

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0, fbw, n, z0 = spec.f0, spec.fbw, spec.order, spec.z0
        sl = rs.lossless_at(sub, f0)
        free = "L"                                        # open end of resonator 0 (U-turn / via at R)
        w0 = b.w0
        qes = {0: g[0] * g[1] / fbw, n - 1: g[n] * g[n + 1] / fbw}
        cands = [opt["Zr"]] if opt["Zr"] else [z0 * m for m in self.ZR_AUTO]

        def f_res(geo: Geo, length: float) -> float:
            gl = replace(geo, lengths=[length] * n)

            def bld(f):
                return to_ckt(build(gl, [0]), sl, f, probe=(0, free))
            found = rs.resonances(bld, 0.55 * f0, 1.6 * f0, n=160)
            if not found:
                raise ms.SynthError("no resonance near f0")
            return min(found, key=lambda x: abs(x - f0))

        def qe_of(geo: Geo, length: float, t: float, target_f: float):
            gq = replace(geo, lengths=[length] * n, taps={0: t})

            def bld(f):
                return to_ckt(build(gq, [0], feeds={1: 0}), sl, f, z0=z0)
            return rs.qe_and_f(bld, target_f)

        # 1. resonator (and Zr: the first candidate whose tap reaches both Qe)
        reach = []
        for i, zr in enumerate(cands):
            b.progress(f"{self.title}: resonator with Zr={zr:g} Ω")
            geo = self.geometry(spec, sub, opt, zr)
            geo.wf = w0
            lam = C0 / (f0 * math.sqrt(ms.line(geo.w, sub, f0)[1]))
            l_est = self.length_estimate(geo, sub, f0)
            if l_est <= 0.1 * lam / 4:
                reach.append(f"Zr={zr:g} Ω: resonator too short for its U-turn")
                continue
            l_iso = rs.solve_monotonic(lambda x: f_res(geo, x), f0, 0.6 * l_est, 1.4 * l_est,
                                       "resonator length", log=False)
            t_lo, t_hi = w0 / 2 + 1e-6, l_iso - w0 / 2 - 1e-6
            q_hi, q_lo = qe_of(geo, l_iso, t_lo, f0)[0], qe_of(geo, l_iso, t_hi, f0)[0]
            if q_lo <= min(qes.values()) and max(qes.values()) <= q_hi:
                break
            reach.append(f"Zr={zr:g} Ω: Qe {q_lo:.3g}…{q_hi:.3g}")
        else:
            raise ms.SynthError(f"taps cannot reach Qe={'/'.join(f'{q:.3g}' for q in qes.values())} ("
                                + "; ".join(reach) + ")" + (self.tap_hint if opt["Zr"] is None else
                                                            " - try another Zr (or leave it automatic)"))
        if opt["Zr"] is None and zr != z0:
            b.note(f"Zr={zr:g} Ω chosen automatically ({'; '.join(reach)} - out of reach of the tap)")
        per = geo.per
        ks = [fbw / math.sqrt(g[r + 1] * g[r + 2]) for r in range(n - 1)]
        sym = (all(abs(ks[i] - ks[n - 2 - i]) < 1e-9 * ks[i] for i in range(n - 1))
               and abs(qes[0] - qes[n - 1]) < 1e-9 * qes[0])

        def around(r: int, active: set[int]) -> tuple[list[int], dict[int, int]]:
            """Resonators r-1..r+1 (clipped); the inactive ones detuned at their far line."""
            res = [x for x in range(min(active) - 1, max(active) + 2) if 0 <= x < n]
            return res, {x: (0 if x < r else per - 1) for x in res if x not in active}

        def probe_of(res: list[int], r: int) -> tuple[int, str]:
            return per * res.index(r), "L" if geo.side(r) == "R" else "R"

        def tune(r: int) -> None:
            """Length of inner resonator r: resonance f0 with its neighbours detuned."""
            res, det = around(r, {r})

            def fr(length):
                gl = replace(geo, lengths=[length if x == r else geo.lengths[x] for x in range(n)])

                def bld(f):
                    return to_ckt(build(gl, res, detuned=det, open_tees=_ends(res, n)), sl, f,
                                  probe=probe_of(res, r))
                found = rs.resonances(bld, 0.7 * f0, 1.35 * f0, n=120)
                if not found:
                    raise ms.SynthError(f"resonator {r + 1}: no resonance near f0")
                return min(found, key=lambda x: abs(x - f0))
            geo.lengths[r] = rs.secant(fr, f0, geo.lengths[r], geo.lengths[r] * 1.005, f"resonator {r + 1}")

        def tap(r: int) -> None:
            """Tap position (Qe) and length (group-delay peak at f0) of end resonator r,
            its neighbour detuned."""
            res, det = around(r, {r})

            def q(t, length):
                gq = replace(geo, lengths=[length if x == r else geo.lengths[x] for x in range(n)],
                             taps={**geo.taps, r: t})

                def bld(f):
                    return to_ckt(build(gq, res, feeds={1: r}, detuned=det), sl, f, z0=z0)
                return rs.qe_and_f(bld, f0, span=0.25)
            t, length = geo.taps[r], geo.lengths[r]
            for _ in range(3):
                t = rs.secant(lambda tt: q(tt, length)[0], qes[r], t, t * 1.05, f"tap of resonator {r + 1}",
                              lo=t_lo, hi=length - w0 / 2 - 1e-6, increasing=False)
                length = rs.secant(lambda ll: q(t, ll)[1], f0, length, length * 1.005,
                                   f"resonator {r + 1}")
            geo.taps[r], geo.lengths[r] = t, length

        def couple(r: int) -> None:
            """Gap r (resonators r, r+1) for k with the next resonators detuned."""
            res, det = around(r, {r, r + 1})

            def k_of(sg):
                gp = replace(geo, gaps=[sg if x == r else geo.gaps[x] for x in range(n - 1)])

                def bld(f):
                    return to_ckt(build(gp, res, detuned=det, open_tees=_ends(res, n)), sl, f,
                                  probe=probe_of(res, r))
                return rs.pair_k(bld, f0, span=0.3)[0]
            geo.gaps[r] = rs.secant(k_of, ks[r], geo.gaps[r], geo.gaps[r] * 1.1, f"gap {r + 1}-{r + 2}",
                                    lo=max(0.02 * sub.h, 20e-6), hi=8 * sub.h, increasing=False, log=True)

        # starting point: isolated pairs and the isolated tapped resonator
        b.progress(f"{self.title}: couplings of isolated pairs")
        geo.lengths = [l_iso] * n
        geo.gaps = []
        cache = {}
        for r, kt in enumerate(ks):
            key = round(kt, 9)
            if key not in cache:
                def k_iso(sg):
                    gp = replace(geo, gaps=[sg] * max(n - 1, 1))

                    def bld(f):
                        return to_ckt(build(gp, [0, 1]), sl, f, probe=(0, free))
                    return rs.pair_k(bld, f0)[0]
                cache[key] = rs.solve_monotonic(lambda sg: -k_iso(sg), -kt, max(0.02 * sub.h, 20e-6),
                                                8 * sub.h, f"gap {r + 1}-{r + 2} (k={kt:.4f})")
            geo.gaps.append(cache[key])
        t0 = self.tap_estimate(geo, qes[0], z0, zr, l_iso, sub, f0)
        geo.taps = {0: t0, n - 1: t0}
        # Dishal: tune / tap / couple in place
        half_r = range((n + 1) // 2) if sym else range(n)
        half_k = range(n // 2) if sym else range(n - 1)
        for r in half_r:
            b.progress(f"{self.title}: tuning resonator {r + 1} in place")
            tap(r) if r in (0, n - 1) else tune(r)
            if sym:
                geo.lengths[n - 1 - r] = geo.lengths[r]
                if r == 0:
                    geo.taps[n - 1] = geo.taps[0]
        for r in half_k:
            b.progress(f"{self.title}: coupling {r + 1}-{r + 2} in place")
            couple(r)
            if sym:
                geo.gaps[n - 2 - r] = geo.gaps[r]
        # final tuning on the full filter (user decision M12, D20 amended)
        b.progress(f"{self.title}: final tuning on the GEM circuit model")
        before, after, delta = self.tune_full(geo, spec, g, sl, w0, z0, sym, t_lo, b)
        b.note(f"final tuning on the GEM circuit model (lossless): in-band |S11| max {before:.1f} -> "
               f"{after:.1f} dB; {delta}")
        lengths = list(geo.lengths)

        # 5. the array
        arr = build(geo, list(range(n)), feeds={1: 0, 2: n - 1}, feed_len=spec.feed, w0=w0)
        b.parts = arr
        number(arr)
        self.rows(b, arr, geo, ks, qes, lengths)
        th_feed = ms.beta(w0, sub, f0) * spec.feed
        b.ideal = [idl.tline(z0, th_feed, f0)] + self.ideal_blocks(g, fbw, zr, z0, f0) \
            + [idl.tline(z0, th_feed, f0)]
        b.note(f"Zr={zr:g} Ω (W={geo.w * 1e3:.3f} mm); gaps, taps and lengths from the GEM circuit model "
               f"(one coupled block over all lines)")

    def tune_full(self, geo: Geo, spec, g, sl, w0, z0, sym: bool, t_lo: float, b: Builder):
        """Least-squares match of the full filter's |S11| to the lumped prototype over the
        passband and its skirts: resonator lengths (+-4 %), gaps (+-25 %), tap positions."""
        from .filter import ladder_response, omega
        n = len(geo.lengths)
        f = np.linspace(spec.f1 - 0.3 * spec.bw, spec.f2 + 0.3 * spec.bw, 121)
        target = np.abs(ladder_response(g, omega(spec, f))[0])
        nl = (n + 1) // 2 if sym else n
        ng = n // 2 if sym else n - 1
        l0, s0 = list(geo.lengths), list(geo.gaps)
        t0 = {0: geo.taps[0], n - 1: geo.taps[n - 1]}
        nt = 1 if sym else 2

        def geo_of(x):
            gg = replace(geo, lengths=list(l0), gaps=list(s0), taps=dict(t0))
            for i in range(nl):
                gg.lengths[i] = l0[i] * (1 + x[i])
                if sym:
                    gg.lengths[n - 1 - i] = gg.lengths[i]
            for i in range(ng):
                gg.gaps[i] = s0[i] * math.exp(x[nl + i])
                if sym:
                    gg.gaps[n - 2 - i] = gg.gaps[i]
            gg.taps[0] = t0[0] + 1e-3 * x[nl + ng]
            gg.taps[n - 1] = gg.taps[0] if sym else t0[n - 1] + 1e-3 * x[nl + ng + 1]
            return gg

        def s11(x):
            arr = build(geo_of(x), list(range(n)), feeds={1: 0, 2: n - 1}, w0=w0)
            return np.abs(to_ckt(arr, sl, f, z0=z0).network().s[:, 0, 0])

        def resid(x):
            b.progress(None)
            try:
                return s11(x) - target
            except (ms.SynthError, ValueError):
                return np.full(len(f), 2.0)
        x0 = np.zeros(nl + ng + nt)
        l_hi = min(l0)
        lo = [-0.04] * nl + [-0.25] * ng + [(t_lo - t0[r]) * 1e3 + 1e-6 for r in ((0,) if sym else (0, n - 1))]
        hi = [0.04] * nl + [0.25] * ng + [(l_hi * 0.96 - w0 / 2 - t0[r]) * 1e3 for r in ((0,) if sym else (0, n - 1))]
        lo = [min(a, -1e-9) for a in lo]
        hi = [max(a, 1e-9) for a in hi]
        pb = (f >= spec.f1) & (f <= spec.f2)

        def worst(x):
            return 20 * math.log10(max(float(np.max(s11(x)[pb])), 1e-6))
        before = worst(x0)
        r = least_squares(resid, x0, bounds=(lo, hi), diff_step=1e-3, x_scale="jac", max_nfev=40)
        gg = geo_of(r.x)
        geo.lengths, geo.gaps, geo.taps = gg.lengths, gg.gaps, gg.taps
        dl = max(abs(a / b - 1) for a, b in zip(gg.lengths, l0))
        ds = max(abs(a / b - 1) for a, b in zip(gg.gaps, s0)) if s0 else 0.0
        dt = max(abs(gg.taps[k] - t0[k]) for k in t0)
        return before, worst(r.x), (f"lengths changed by up to {100 * dl:.2f} %, gaps {100 * ds:.2f} %, "
                                    f"taps {dt * 1e6:.0f} µm")

    def rows(self, b: Builder, arr: Array, geo: Geo, ks, qes, lengths):
        n = len(lengths)
        for r in range(n):
            b.row(None, f"resonator {r + 1}", f"line {lengths[r] * 1e3:.3f} mm", dims=(geo.w, lengths[r], None))
        for r, kk in enumerate(ks):
            b.row(None, f"k{r + 1}{r + 2} = {kk:.4f}", "gap between resonators", dims=(None, None, geo.gaps[r]))
        for r, port in ((0, 1), (n - 1, 2)):
            tee = next(sec.inserts[line] for sec in arr.sections for line in sec.inserts
                       if (line == 0) == (port == 1))
            b.row(tee, f"{'input' if port == 1 else 'output'} tap, Qe={qes[r]:.2f}",
                  f"tee centre {geo.taps[r] * 1e3:.3f} mm from the {self.tap_ref} end")
        for sec in arr.sections:
            if sec.part is not None:
                b.row(sec.part, f"coupled lines {sec.lines[0] + 1}-{sec.lines[-1] + 1}",
                      f"{len(sec.lines)} lines")


@register
class Hairpin(ResonatorArray):
    key = "hairpin"
    kind = "hairpin"
    title = "Hairpin (tapped)"
    tap_ref = "U-turn"
    max_order = N_MAX // 2
    doc = ("Folded λ/2 resonators of width Wr with a curved U-turn (MCURVE, radius (Ga+Wr)/2), alternately "
           "oriented and tapped on the outer arms. All arms form one multi-conductor coupled block (MCLINn), "
           "so each hairpin's second arm and the non-adjacent resonators are included. Gaps (k = "
           "FBW/sqrt(g_i g_i+1)), taps (Qe = g0 g1/FBW) and lengths come from the GEM circuit model: "
           "resonators tuned and coupled in place (Dishal), then a final tuning of the whole filter to the "
           "prototype's |S11| (lengths ±4 %, gaps ±25 %, taps). Second passband below 2·f0.")
    options = (opt_z("Zr", None, "resonator line impedance (default: Z0, raised in 10 % steps until the "
                                 "tap reaches the needed Qe)"),
               Option("Ga", Kind.LENGTH, None, "gap between the two arms of a hairpin (default Wr; >= Wr, "
                                                "U-turn radius (Ga+Wr)/2)"))

    tap_hint = " - a narrower band needs the tap closer to the U-turn centre: use fewer resonators or a wider band"

    def geometry(self, spec, sub, opt, zr):
        w = ms.width(zr, sub, spec.f0)
        ga = opt["Ga"] or w
        if ga < w * (1 - 1e-9):
            raise ms.SynthError(f"Ga={ga * 1e3:.3f} mm below Wr={w * 1e3:.3f} mm: the curved U-turn needs "
                                f"radius >= Wr (EM-characterised range)")
        return Geo("hairpin", w, [], [], ga=ga, radius=(ga + w) / 2)

    def length_estimate(self, geo, sub, f0):
        lam = C0 / (f0 * math.sqrt(ms.line(geo.w, sub, f0)[1]))
        return (lam / 2 - math.pi * geo.radius) / 2 - ms.open_end_dl(geo.w, sub, f0)

    def tap_estimate(self, geo, qe, z0, zr, length, sub, f0):
        s2 = min(0.95, (math.pi / 2) * (z0 / zr) / qe)
        psi = math.asin(math.sqrt(s2))
        bu = ms.beta(geo.w, sub, f0) * math.pi * geo.radius / 2
        return min(max(geo.wf / 2 + 1e-4, (psi - bu) / ms.beta(geo.w, sub, f0)), length - geo.wf)

    def ideal_blocks(self, g, fbw, zr, z0, f0):
        # parallel-coupled lambda/2 resonators (same couplings, TEM): J inverters as coupled sections
        from .bandpass import j_inverters
        return [idl.coupled_section(z0 * (1 + j + j * j), z0 * (1 - j + j * j), math.pi / 2, f0)
                for j in j_inverters(g, fbw)]


@register
class Interdigital(ResonatorArray):
    key = "interdigital"
    kind = "interdigital"
    title = "Interdigital (tapped)"
    tap_ref = "via"
    max_order = 15
    doc = ("λ/4 resonators of width Wr, shorted by a via (MVIA) at alternate ends and tapped near the via "
           "of the first and last resonator, all in one multi-conductor coupled block (MCLINn). Gaps (k = "
           "FBW/sqrt(g_i g_i+1)), taps (Qe = g0 g1/FBW) and lengths come from the GEM circuit model: "
           "resonators tuned and coupled in place (Dishal), then a final tuning of the whole filter to the "
           "prototype's |S11| (couplings between non-adjacent lines are ~15 % of the main ones). Second "
           "passband near 3·f0.")
    options = (opt_z("Zr", None, "resonator line impedance (default: Z0, raised in 10 % steps until the "
                                 "tap reaches the needed Qe)"), VIA_D,
               Option("ViaPad", Kind.LENGTH, None, "via pad diameter (default Wr, flush with the line)"))

    tap_hint = " - a wider band needs the tap nearer the open end: use more resonators or a narrower band"

    def geometry(self, spec, sub, opt, zr):
        w = ms.width(zr, sub, spec.f0)
        d = opt["ViaD"]
        pad = opt["ViaPad"] or w
        if pad < d + 0.1e-3:
            raise ms.SynthError(f"via pad {pad * 1e3:.3f} mm too small for the drill {d * 1e3:.3f} mm "
                                f"(raise ViaPad or lower Zr)")
        return Geo("interdigital", w, [], [], via=(d, pad))

    def length_estimate(self, geo, sub, f0):
        lam = C0 / (f0 * math.sqrt(ms.line(geo.w, sub, f0)[1]))
        return lam / 4 - ms.open_end_dl(geo.w, sub, f0)

    def tap_estimate(self, geo, qe, z0, zr, length, sub, f0):
        s2 = min(0.95, (math.pi / 4) * (z0 / zr) / qe)
        return min(max(geo.wf / 2 + 1e-4, math.asin(math.sqrt(s2)) / ms.beta(geo.w, sub, f0)), length - geo.wf)

    def ideal_blocks(self, g, fbw, zr, z0, f0):
        # shorted lambda/4 resonators between ideal admittance inverters (Matthaei 8.11)
        n, slope = len(g) - 2, (math.pi / 4) / zr
        js = [math.sqrt(slope * fbw / (z0 * g[0] * g[1]))]
        js += [fbw * slope / math.sqrt(g[k] * g[k + 1]) for k in range(1, n)]
        js.append(math.sqrt(slope * fbw / (z0 * g[n] * g[n + 1])))
        out = []
        for k in range(n):
            out += [idl.inverter(js[k]), idl.short_stub(zr, math.pi / 2, f0)]
        return out + [idl.inverter(js[n])]

    def plot_stop(self, spec):
        return 3.5 * spec.f0

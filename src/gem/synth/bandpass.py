"""Bandpass implementations: edge-coupled, hairpin, end-coupled (gap), quarter-wave stubs (spec §14.5)."""
from __future__ import annotations

import math

from ..units import Kind
from . import ideal as idl
from . import mstrip as ms
from .chain import Part
from .filter import SIDES, VIA_D, VIA_PAD, Builder, Implementation, Option, deg, opt_z, register

HALF_PI = math.pi / 2


def j_inverters(g: list[float], fbw: float) -> list[float]:
    """Normalised admittance inverters J/Y0 of a parallel-/end-coupled half-wave filter (Pozar 8.8)."""
    n = len(g) - 2
    j = [math.sqrt(math.pi * fbw / (2 * g[0] * g[1]))]
    j += [math.pi * fbw / (2 * math.sqrt(g[k] * g[k + 1])) for k in range(1, n)]
    j.append(math.sqrt(math.pi * fbw / (2 * g[n] * g[n + 1])))
    return j


@register
class EdgeCoupled(Implementation):
    response, key = "bandpass", "coupled"
    title = "Edge-coupled (parallel λ/2)"
    doc = ("N+1 parallel-coupled λ/4 sections. J inverters (Pozar 8.8) -> Z0e = Z0(1+JZ0+(JZ0)²), "
           "Z0o = Z0(1-JZ0+(JZ0)²) -> W, S from the Kirschning-Jansen coupled-line model at f0. "
           "Section length = 90° of the mean even/odd phase constant minus the open-end extension; "
           "MSTEP between sections of different width.")

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0, z0 = spec.f0, spec.z0
        js = j_inverters(g, spec.fbw)
        secs = []
        for k, jz in enumerate(js):
            ze, zo = z0 * (1 + jz + jz * jz), z0 * (1 - jz + jz * jz)
            w, s = ms.coupled_ws(ze, zo, sub, f0, f"section {k + 1}: ")
            secs.append([ze, zo, w, s, HALF_PI / ms.coupled_beta(w, s, sub, f0) - ms.open_end_dl(w, sub, f0)])
        # junctions: where the wider line of one section would reach the open end of the other's
        # outer line (clearance < S/2), a short line of the narrower width (length S) separates them;
        # its phase is taken out of the coupled sections so every resonator keeps 180°
        n = len(secs)
        joints = []
        for k in range(n - 1):
            wa, wb = secs[k][2], secs[k + 1][2]
            s_side = secs[k][3] if wb > wa else secs[k + 1][3]
            if abs(wb - wa) / 2 > s_side / 2:
                wn = min(wa, wb)
                joints.append((wn, s_side, ms.beta(wn, sub, f0) * s_side))
            else:
                joints.append(None)
        if any(joints):
            import numpy as np
            a = np.zeros((n - 1, n))
            rhs = np.zeros(n - 1)
            for k, jt in enumerate(joints):
                a[k, k] = ms.coupled_beta(secs[k][2], secs[k][3], sub, f0)
                a[k, k + 1] = ms.coupled_beta(secs[k + 1][2], secs[k + 1][3], sub, f0)
                rhs[k] = -(jt[2] if jt else 0.0)
            dl = np.linalg.lstsq(a, rhs, rcond=None)[0]           # minimum-norm length changes
            for k in range(n):
                secs[k][4] += dl[k]
        secs = [(ze, zo, w, s, b.phys_length(length, f"section {k + 1}")) for k, (ze, zo, w, s, length)
                in enumerate(secs)]
        b.feed()
        w1, s1 = secs[0][2], secs[0][3]
        b.step(b.w0, w1)
        if b.w0 / 2 > w1 / 2 + s1 / 2:          # keep the wide feed clear of line B's open end
            lead = Part("MLIN", {"W": w1, "L": b.w0})
            b.parts.append(lead)
            b.ideal.append(idl.tline(ms.line(w1, sub, f0)[0], ms.beta(w1, sub, f0) * b.w0, f0))
        for k, (ze, zo, w, s, length) in enumerate(secs):
            if k > 0:
                jt, wp = joints[k - 1], secs[k - 1][2]
                if jt is None:
                    b.step(wp, w)
                elif w > wp:                    # narrow spacer before widening
                    b.parts.append(Part("MLIN", {"W": wp, "L": jt[1]}))
                    b.step(wp, w)
                else:                           # narrowing: step first, then the narrow spacer
                    b.step(wp, w)
                    b.parts.append(Part("MLIN", {"W": w, "L": jt[1]}))
            p = Part("MCLIN", {"W": w, "S": s, "L": length}, pin_in="1", pin_out="3",
                     hang={"2": [Part("MOPEN", {"W": w}, pin_out=None)],
                           "4": [Part("MOPEN", {"W": w}, pin_out=None)]})
            b.parts.append(p)
            b.ideal.append(idl.coupled_section(ze, zo, HALF_PI, f0))
            b.row(p, f"J{k}{k + 1}/Y0 = {js[k]:.4f}", f"Z0e={ze:.2f} Ω, Z0o={zo:.2f} Ω, 90°")
        if any(joints):
            b.note("short spacer lines at the section junctions keep the wider line clear of the open "
                   "ends (their phase is taken out of the coupled sections)")
        wn, sn = secs[-1][2], secs[-1][3]
        if b.w0 / 2 > wn / 2 + sn / 2:
            b.parts.append(Part("MLIN", {"W": wn, "L": b.w0}))
            b.ideal.append(idl.tline(ms.line(wn, sub, f0)[0], ms.beta(wn, sub, f0) * b.w0, f0))
        b.step(wn, b.w0)
        b.feed()


@register
class Hairpin(Implementation):
    response, key = "bandpass", "hairpin"
    title = "Hairpin (tapped)"
    doc = ("Folded λ/2 resonators of width Wr; adjacent arms coupled over their length (MCLIN), "
           "coupling k = FBW/sqrt(g_i g_i+1) realised as section coupling C = (πk/2)/(1+(πk/2)²). "
           "Input/output tapped on the outer arms: Qe = g0 g1/FBW = (π/2)(Z0/Zr)/sin²(ψ), ψ = electrical "
           "distance of the tap from the resonator centre. Arms = (180° - U-turn)/2 minus the open-end "
           "extension; the U-turn (two square MBENDs + line of the inner gap) is evaluated at the "
           "resonator's voltage null, where the bends act through their series L. "
           "EM check (V14): passband about 35 % narrower than the GEM model, because a two-line "
           "coupled-line model leaves out each hairpin's other arm (spec §14.7).")
    options = (opt_z("Zr", None, "resonator line impedance (default Z0)"),
               Option("Ga", Kind.LENGTH, None, "inner gap between the two arms of a hairpin (default Wr)"))
    min_order = 2

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0, z0, n, fbw = spec.f0, spec.z0, spec.order, spec.fbw
        zr = opt["Zr"] or z0
        wr = ms.width(zr, sub, f0)
        ga = opt["Ga"] or wr
        br = ms.beta(wr, sub, f0)
        phi_u = 2 * ms.uturn_half(wr, ga, sub, f0)     # U-turn at the voltage null (see mstrip)
        arm = (math.pi - phi_u) / 2                     # electrical length of one arm incl. open end
        if arm <= 0.2:
            raise ms.SynthError(f"U-turn ({deg(phi_u)}) too long for a λ/2 resonator (reduce Ga)")
        dl = ms.open_end_dl(wr, sub, f0)
        b.warn("hairpin: EM gives a passband about 35 % narrower than the GEM circuit model (V14; the "
               "two-line MCLIN model leaves out the other arm of each hairpin) - check in EM")
        # couplings
        secs = []
        for k in range(1, n):
            kk = fbw / math.sqrt(g[k] * g[k + 1])
            jy = HALF_PI * kk
            c = jy / (1 + jy * jy)
            s = ms.gap_for_coupling(c, wr, sub, f0, f"resonators {k}-{k + 1}: ")
            length = arm / ms.coupled_beta(wr, s, sub, f0) - dl
            secs.append((kk, c, s, b.phys_length(length, f"arms {k}-{k + 1}")))
        # taps
        def tap(qe, which):
            s2 = HALF_PI * (z0 / zr) / qe
            if s2 >= 1:
                raise ms.SynthError(f"{which} tap: Qe={qe:.2f} below the minimum {HALF_PI * z0 / zr:.2f} "
                                    f"(bandwidth too wide for tapping; lower Zr)")
            psi = math.asin(math.sqrt(s2))
            la, lb, _ = ms.tee_arms(wr, wr, b.w0, sub, f0)
            to_u = (psi - phi_u / 2) / br - lb
            to_open = (HALF_PI - psi) / br - la - dl
            if to_u <= 0:
                raise ms.SynthError(f"{which} tap ψ={deg(psi)} lies inside the U-turn (reduce Ga or Zr)")
            return psi, to_u, b.phys_length(to_open, f"{which} tap to open end")
        qe_in, qe_out = g[0] * g[1] / fbw, g[n] * g[n + 1] / fbw
        psi_in, u_in, o_in = tap(qe_in, "input")
        psi_out, u_out, o_out = tap(qe_out, "output")

        def uturn(h: int) -> list[Part]:
            a = 90.0 if h > 0 else -90.0                # turn towards +y (away from the input feed)
            return [Part("MBEND", {"W": wr, "Angle": a}), Part("MLIN", {"W": wr, "L": ga}),
                    Part("MBEND", {"W": wr, "Angle": a})]

        # ideal model (TEM): tap = open stub (tap -> open end) + line (tap -> centre -> U end);
        # coupled arms as parallel-coupled sections; whole U-turns between them
        b.feed()
        te_in = Part("MTEE", {"W1": wr, "W2": wr, "W3": b.w0, "Flip": 0}, pin_in="3", pin_out="2",
                     hang={"1": [Part("MLIN", {"W": wr, "L": o_in}), Part("MOPEN", {"W": wr}, pin_out=None)]})
        b.parts.append(te_in)
        b.row(te_in, f"input tap, Qe={qe_in:.2f}", f"ψ={deg(psi_in)} from the resonator centre")
        b.parts.append(Part("MLIN", {"W": wr, "L": u_in}))
        b.ideal += [idl.open_stub(zr, HALF_PI - psi_in, f0), idl.tline(zr, psi_in + phi_u / 2, f0)]
        h = -1                                          # arm heading (+1: +x); first arm runs -x
        for k, (kk, c, s, length) in enumerate(secs):
            b.parts += uturn(h)
            h = -h
            p = Part("MCLIN", {"W": wr, "S": s, "L": length, "Flip": 1 if h > 0 else 0}, pin_in="1",
                     pin_out="3", hang={"2": [Part("MOPEN", {"W": wr}, pin_out=None)],
                                        "4": [Part("MOPEN", {"W": wr}, pin_out=None)]})
            b.parts.append(p)
            b.row(p, f"k{k + 1}{k + 2} = {kk:.4f}", f"C={20 * math.log10(c):.2f} dB, arm {deg(arm)}")
            ze, zo, _, _ = ms.coupled(wr, s, sub, f0)
            zm = math.sqrt(ze * zo)
            if k > 0:
                b.ideal.append(idl.tline(zr, phi_u, f0))
            b.ideal.append(idl.coupled_section(ze * zr / zm, zo * zr / zm, arm, f0))
        b.parts += uturn(h)
        h = -h
        b.parts.append(Part("MLIN", {"W": wr, "L": u_out}))
        te_out = Part("MTEE", {"W1": wr, "W2": wr, "W3": b.w0, "Flip": 0 if h > 0 else 1}, pin_in="1",
                      pin_out="3", hang={"2": [Part("MLIN", {"W": wr, "L": o_out}),
                                               Part("MOPEN", {"W": wr}, pin_out=None)]})
        b.parts.append(te_out)
        b.row(te_out, f"output tap, Qe={qe_out:.2f}", f"ψ={deg(psi_out)} from the resonator centre")
        b.ideal += [idl.tline(zr, phi_u / 2 + psi_out, f0), idl.open_stub(zr, HALF_PI - psi_out, f0)]
        b.feed()
        b.note(f"Zr={zr:g} Ω (W={wr * 1e3:.3f} mm), inner gap Ga={ga * 1e3:.3f} mm, U-turn {deg(phi_u)}; "
               f"coupling between non-adjacent arms is neglected")


@register
class EndCoupled(Implementation):
    response, key = "bandpass", "gap"
    title = "End-coupled (gaps, λ/2)"
    doc = ("λ/2 resonators in line, coupled through series gaps (MGAP). J inverters (Pozar 8.8) -> "
           "B = J/(1-J²) -> gap S from the EM-fitted gap model at f0; resonator length "
           "θ = π - ½[atan(2B_left) + atan(2B_right)] minus the gaps' shunt capacitance as line length. "
           "Practical only for narrow bands: the end gaps need large series C (FBW ≲ 1 %, more on thin, "
           "high-Er substrates).")
    options = (opt_z("Zr", None, "resonator line impedance (default Z0)"),)

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0, z0 = spec.f0, spec.z0
        zr = opt["Zr"] or z0
        wr = ms.width(zr, sub, f0)
        br = ms.beta(wr, sub, f0)
        w = 2 * math.pi * f0
        js = j_inverters(g, spec.fbw)
        bs = [j / (1 - j * j) for j in js]
        gaps = []
        for k, bk in enumerate(bs):
            cs = bk / (w * zr)
            s = ms.gap_for_cs(cs, wr, sub, f0, f"gap {k + 1}: ")
            _, cp = ms.gap_shunt_c(wr, s, sub, f0)
            gaps.append((cs, s, cp))
        b.feed()
        b.step(b.w0, wr)
        for k, (cs, s, cp) in enumerate(gaps):
            p = Part("MGAP", {"W": wr, "S": s})
            b.parts.append(p)
            b.ideal.append(idl.series(lambda f, cs=cs: 1 / (2j * math.pi * f * cs)))
            b.row(p, f"J{k}{k + 1}/Y0 = {js[k]:.4f}", f"B/Y0={bs[k]:.4f}, Cs={cs * 1e15:.2f} fF")
            if k < len(bs) - 1:
                th = math.pi - 0.5 * (math.atan(2 * bs[k]) + math.atan(2 * bs[k + 1]))
                dl = (math.atan(w * cp * zr) + math.atan(w * gaps[k + 1][2] * zr)) / br
                r = Part("MLIN", {"W": wr, "L": b.phys_length(th / br - dl, f"resonator {k + 1}")})
                b.parts.append(r)
                b.ideal.append(idl.tline(zr, th, f0))
                b.row(r, f"resonator {k + 1}", f"θ={deg(th)} (gap Cp as {dl * 1e3:.3f} mm)")
        b.step(wr, b.w0)
        b.feed()


def stub_filter(b: Builder, spec, g, sub, opt, f0: float, fbw: float, kind: str) -> None:
    """Shunt stubs (λ/4 shorted or λ/2 open at f0) joined by λ/4 lines (Matthaei/Hong 5.2.2)."""
    n, z0 = spec.order, spec.z0
    h = opt["h"]
    th = HALF_PI * (1 - fbw / 2)
    t = math.tan(th)
    g0 = g[0]
    j = {1: g0 * math.sqrt(h * g[1] / g[2]), n - 1: g0 * math.sqrt(h * g[1] * g[n + 1] / (g0 * g[n - 1]))}
    for i in range(2, n - 1):
        j[i] = h * g0 * g[1] / math.sqrt(g[i] * g[i + 1])
    nn = {i: math.sqrt(j[i] ** 2 + (h * g0 * g[1] * t / 2) ** 2) for i in range(1, n)}
    y = {1: g0 * (1 - h / 2) * g[1] * t + nn[1] - j[1],
         n: (g[n] * g[n + 1] - g0 * g[1] * h / 2) * t + nn[n - 1] - j[n - 1]}
    for i in range(2, n):
        y[i] = nn[i - 1] + nn[i] - j[i - 1] - j[i]
    zs = {i: z0 / y[i] for i in y}
    zc = {i: z0 / j[i] for i in j}
    if any(v <= 0 for v in y.values()):
        raise ms.SynthError("stub admittance <= 0 (change h)")
    if kind == "open":
        zs = {i: 2 * v for i, v in zs.items()}         # λ/2 open stub: twice the slope -> half the admittance
    ws = {i: ms.width(zs[i], sub, f0, ) for i in zs}
    wc = {i: ms.width(zc[i], sub, f0) for i in zc}
    d_via = opt.get("ViaD") or 0.6e-3
    pad = opt.get("ViaPad") or 2 * d_via
    w_om = 2 * math.pi * f0
    widths = [b.w0] + [wc[i] for i in range(1, n)] + [b.w0]          # main line left/right of tee i
    arms = {i: ms.tee_arms(widths[i - 1], widths[i], ws[i], sub, f0) for i in range(1, n + 1)}
    b.feed()
    flip = 0
    for i in range(1, n + 1):
        left, right = widths[i - 1], widths[i]
        bst = ms.beta(ws[i], sub, f0)
        if kind == "short":
            dl_via = math.atan(w_om * ms.via_inductance(sub, d_via) / zs[i]) / bst
            l0 = HALF_PI / bst - arms[i][2] - dl_via
            length = ms.solve_stub(ms.shorted_stub_y(ws[i], d_via, sub, f0), left, right, ws[i], sub, f0, 0.0,
                                   l0, f"stub {i}: ") if l0 > 0 else l0
            stub = [Part("MLIN", {"W": ws[i], "L": b.phys_length(length, f"stub {i}")}),
                    Part("MVIA", {"D": d_via, "Pad": pad}, pin_out=None)]
            b.ideal.append(idl.short_stub(zs[i], HALF_PI, f0))
            el = f"Z={zs[i]:.2f} Ω, 90° shorted"
        else:
            l0 = math.pi / bst - arms[i][2] - ms.open_end_dl(ws[i], sub, f0)
            length = ms.solve_stub(ms.open_stub_y(ws[i], sub, f0), left, right, ws[i], sub, f0, 0.0, l0,
                                   f"stub {i}: ", 0.7 * l0, 1.3 * l0) if l0 > 0 else l0
            stub = [Part("MLIN", {"W": ws[i], "L": b.phys_length(length, f"stub {i}")}),
                    Part("MOPEN", {"W": ws[i]}, pin_out=None)]
            b.ideal.append(idl.open_stub(zs[i], math.pi, f0))
            el = f"Z={zs[i]:.2f} Ω, 180° open"
        b.parts.append(Part("MTEE", {"W1": left, "W2": right, "W3": ws[i], "Flip": flip}, hang={"3": stub}))
        b.row(stub[0], f"stub {i}", el)
        if opt["Sides"] == "alternate":
            flip = 1 - flip
        if i < n:
            bc = ms.beta(wc[i], sub, f0)
            length = HALF_PI / bc - arms[i][1] - arms[i + 1][0]
            p = Part("MLIN", {"W": wc[i], "L": b.phys_length(length, f"line {i}-{i + 1}",
                                                              "stubs too wide: lower h")})
            b.parts.append(p)
            b.ideal.append(idl.tline(zc[i], HALF_PI, f0))
            b.row(p, f"line {i}-{i + 1}", f"Z={zc[i]:.2f} Ω, 90°")
    b.feed()


STUB_OPTIONS = (Option("h", Kind.NUMBER, 2.0, "admittance level of the stubs (Matthaei; 2 is usual)"),
                SIDES, VIA_D, VIA_PAD)


@register
class QuarterWaveStubs(Implementation):
    response, key = "bandpass", "stubs"
    title = "λ/4 shorted stubs"
    doc = ("Shunt stubs joined by λ/4 lines (Matthaei / Hong 5.2.2, valid for wide bands). Stubs λ/4 "
           "shorted by MVIA or λ/2 open (half the admittance). Each stub length is solved so that the "
           "MTEE junction model + stub (via inductance / open end included) resonate at f0; lines are "
           "shortened by the MTEE reference planes.")
    options = (Option("Stub", Kind.STRING, "short", "λ/4 shorted (via) or λ/2 open", ("short", "open")),
               ) + STUB_OPTIONS
    min_order = 3

    def synthesize(self, spec, g, sub, opt, b: Builder):
        stub_filter(b, spec, g, sub, opt, spec.f0, spec.fbw, opt["Stub"])

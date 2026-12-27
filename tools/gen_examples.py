"""Generate the reference-case KiCad schematics V1..V6 (spec §11) in examples/.

Run:  .venv/bin/python tools/gen_examples.py
Dimensions are FR4 (Er=4.4, H=1.6 mm) starting points from closed-form
microstrip formulas; they are refined during validation (M5).
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gem.kicad_sch import Sch as _Sch  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FR4 = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Cond=5.8e7"
SWEEP = "Start=10MHz, Stop=3GHz, Step=10MHz"
# M8: wideband FR4 (Djordjevic-Sarkar from the 1 GHz values) and 6 GHz sweeps
FR4W = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Fref=1GHz"
FR4W08 = "Er=4.4, H=0.8mm, T=35um, TanD=0.02, Fref=1GHz"
SWEEP6 = "Start=10MHz, Stop=6GHz, Step=10MHz"
WB6 = (("MSUBW", FR4W), SWEEP6)
W50, W35 = "3.02mm", "5.19mm"


class Sch(_Sch):
    """Example schematics: FR4 / 3 GHz header defaults, library path relative to examples/<name>/."""

    def __init__(self, name: str, title: str, paper: str = "A4"):
        super().__init__(name, title, paper, generator="gem_examples")

    def header(self, title_lines, sub=("MSUB", FR4), sweep=SWEEP):
        super().header(title_lines, sub, sweep)

    def write(self, folder: Path):
        return super().write(folder, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym")

Y = 101.6        # main signal row
X0 = 30.48       # port 1 pin


def through(s: Sch, l_in: str, l_out: str, w=W50):
    """P1 - TL1 - <middle> - TL2 - P2 helper: returns (tl1 pins, function to finish)."""
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", f"W={w}, L={l_in}")

    def finish(frm, ref="TL2"):
        tl2 = s.attach(frm, "MLIN", ref, f"W={w}, L={l_out}")
        s.attach(tl2["2"], "PORT", "P2", "Num=2, Z=50Ohm", mirror="y")
    return tl1, finish


def v1():
    s = Sch("V1_mlin50", "V1: 50 Ohm microstrip line on FR4")
    s.header(["V1 - 50 Ohm MLIN, 50 mm, FR4 1.6 mm (wideband dielectric, to 6 GHz).",
              "Check: Z0 and eps_eff from EM within 2 % of Hammerstad-Jensen; loss circuit vs EM."], *WB6)
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y))
    tl = s.attach(p1["1"], "MLIN", "TL1", f"W={W50}, L=50mm")
    s.attach(tl["2"], "PORT", "P2", "Num=2, Z=50Ohm", mirror="y")
    return s


def v2():
    s = Sch("V2_open_stub", "V2: quarter-wave open stub notch at 1 GHz")
    s.header(["V2 - lambda/4 open stub on MTEE, notch at 1 GHz (stub shortened for open-end and junction).",
              "Check: notch frequencies (1, 3, 5 GHz) circuit vs EM within 2 %."], *WB6)
    tl1, finish = through(s, "30mm", "30mm")
    te = s.attach(tl1["2"], "MTEE", "TE1", f"W1={W50}, W2={W50}, W3={W50}")
    stub = s.attach(te["3"], "MLIN", "TL3", f"W={W50}, L=39.5mm", d=(0, -1), rot=90)
    s.attach(stub["2"], "MOPEN", "OP1", f"W={W50}", d=(0, -1), rot=90)
    finish(te["2"])
    return s


def v3(miter: float, tag: str):
    kind = "square" if miter == 0 else f"mitred (M={miter})"
    s = Sch(f"V3{tag}_bend_{'square' if miter == 0 else 'mitred'}", f"V3{tag}: 90 deg {kind} bend")
    s.header([f"V3{tag} - 90 deg {kind} MBEND between two 25 mm 50 Ohm lines.",
              "Check: mitred bend has lower |S11| than square bend across the band."], *WB6)
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y + 25.4))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", f"W={W50}, L=25mm")
    bn = s.attach(tl1["2"], "MBEND", "BN1", f"W={W50}, Angle=90, Miter={miter}")
    tl2 = s.attach(bn["2"], "MLIN", "TL2", f"W={W50}, L=25mm", d=(0, -1), rot=90)
    s.attach(tl2["2"], "PORT", "P2", "Num=2, Z=50Ohm", d=(0, -1), rot=270)
    return s


def v4():
    s = Sch("V4_coupled_bpf", "V4: 3rd-order edge-coupled bandpass filter, 2 GHz", paper="A3")
    s.header(["V4 - edge-coupled BPF, 4 MCLIN sections, centre ~2 GHz (starting-point dimensions).",
              "Check: centre frequency within 2 %, passband |S21| within 0.5 dB, circuit vs EM."])
    sections = [("CL1", "0.2mm"), ("CL2", "1.0mm"), ("CL3", "1.0mm"), ("CL4", "0.2mm")]
    wc, lc = "2.6mm", "21mm"
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y - 25.4))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", f"W={W50}, L=20mm")
    st = s.attach(tl1["2"], "MSTEP", "ST1", f"W1={W50}, W2={wc}")
    # short line at the coupled-line width: keeps the wider 50 ohm feed away from line B (gap 0.2 mm)
    tl3 = s.attach(st["2"], "MLIN", "TL3", f"W={wc}, L=2mm")
    frm, n_open = tl3["2"], 0
    for ref, gap in sections:
        cl = s.attach(frm, "MCLIN", ref, f"W={wc}, S={gap}, L={lc}", dy=0 if ref == "CL1" else 12.7,
                      extra=12.7 if ref == "CL1" else 0.0)
        n_open += 1
        s.attach(cl["2"], "MOPEN", f"OP{n_open}", f"W={wc}", gap=2.54)
        n_open += 1
        s.attach(cl["4"], "MOPEN", f"OP{n_open}", f"W={wc}", d=(-1, 0), gap=2.54, mirror="y")
        frm = cl["3"]
    tl4 = s.attach(frm, "MLIN", "TL4", f"W={wc}, L=2mm", dy=12.7)
    st2 = s.attach(tl4["2"], "MSTEP", "ST2", f"W1={wc}, W2={W50}")
    tl2 = s.attach(st2["2"], "MLIN", "TL2", f"W={W50}, L=20mm")
    s.attach(tl2["2"], "PORT", "P2", "Num=2, Z=50Ohm", mirror="y")
    return s


def v5():
    s = Sch("V5_branchline", "V5: branch-line coupler, 1.5 GHz")
    s.header(["V5 - branch-line 90 deg hybrid at 1.5 GHz. Series arms 35.4 Ohm, shunt arms 50 Ohm.",
              "Arm lengths = lambda/4 centre-to-centre minus junction size (starting point).",
              "Check: loop closes in layout; |S21|,|S31| within 0.5 dB of -3 dB at 1.5 GHz."])
    xt, yt, yb = 50.8, 76.2, 127.0
    feed = f"W={W50}, L=20mm"
    # top row: P1 - TL1 - TE1 - TL5 (35 Ohm) - TE2 - TL2 - P2 ; branches point down (Flip=1)
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(xt - 20.32, yt))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", feed)
    te1 = s.attach(tl1["2"], "MTEE", "TE1", f"W1={W50}, W2={W35}, W3={W50}, Flip=1", mirror="x")
    tl5 = s.attach(te1["2"], "MLIN", "TL5", f"W={W35}, L=23.7mm")
    te2 = s.attach(tl5["2"], "MTEE", "TE2", f"W1={W35}, W2={W50}, W3={W50}, Flip=1", mirror="x")
    tl2 = s.attach(te2["2"], "MLIN", "TL2", feed)
    s.attach(tl2["2"], "PORT", "P2", "Num=2, Z=50Ohm", mirror="y")
    # bottom row: P4 - TL4 - TE4 - TL6 (35 Ohm) - TE3 - TL3 - P3 ; branches point up (Flip=0)
    p4 = s.place("PORT", "P4", "Num=4, Z=50Ohm", pin="1", to=(xt - 20.32, yb))
    tl4 = s.attach(p4["1"], "MLIN", "TL4", feed)
    te4 = s.attach(tl4["2"], "MTEE", "TE4", f"W1={W50}, W2={W35}, W3={W50}, Flip=0")
    tl6 = s.attach(te4["2"], "MLIN", "TL6", f"W={W35}, L=23.7mm")
    te3 = s.attach(tl6["2"], "MTEE", "TE3", f"W1={W35}, W2={W50}, W3={W50}, Flip=0")
    tl3 = s.attach(te3["2"], "MLIN", "TL3", feed)
    s.attach(tl3["2"], "PORT", "P3", "Num=3, Z=50Ohm", mirror="y")
    # shunt arms (50 Ohm): drawn vertically between the rows
    for ref, top, bot in (("TL7", te1, te4), ("TL8", te2, te3)):
        mid_y = (top["3"][1] + bot["3"][1]) / 2
        arm = s.place("MLIN", ref, f"W={W50}, L=22.3mm", at=(top["3"][0], round(mid_y / 2.54) * 2.54), rot=90)
        s.wire(top["3"], arm["2"])
        s.wire(arm["1"], bot["3"])
    return s


def v6():
    s = Sch("V6_shorted_stub", "V6: quarter-wave shorted stub, 1 GHz")
    s.header(["V6 - lambda/4 stub shorted by MVIA on MTEE: passes 1 GHz, rejects DC and 2 GHz.",
              "Check: resonances within 3 % circuit vs EM."], *WB6)
    tl1, finish = through(s, "30mm", "30mm")
    te = s.attach(tl1["2"], "MTEE", "TE1", f"W1={W50}, W2={W50}, W3={W50}")
    stub = s.attach(te["3"], "MLIN", "TL3", f"W={W50}, L=39.5mm", d=(0, -1), rot=90)
    s.attach(stub["2"], "MVIA", "VIA1", "D=0.8mm, Pad=1.6mm", d=(0, -1), rot=180)
    finish(te["2"])
    return s


def v7():
    s = Sch("V7_series_gap", "V7: series gap between two 50 Ohm lines")
    s.header(["V7 - MGAP S=0.3 mm between two 25 mm 50 Ohm lines (gap model check).",
              "Check: |S21| circuit (hammerstad) vs EM within 1 dB."], *WB6)
    tl1, finish = through(s, "25mm", "25mm")
    gp = s.attach(tl1["2"], "MGAP", "GP1", f"W={W50}, S=0.3mm")
    finish(gp["2"])
    return s


def v8():
    s = Sch("V8_cross_stubs", "V8: cross junction with two open stubs")
    s.header(["V8 - MCROSS with open stubs of 20 mm (north) and 30 mm (south): two notches.",
              "Check: notch frequencies circuit (hammerstad) vs EM within 2 %."])
    tl1, finish = through(s, "25mm", "25mm")
    cr = s.attach(tl1["2"], "MCROSS", "CR1", f"W1={W50}, W2={W50}, W3={W50}, W4={W50}")
    up = s.attach(cr["4"], "MLIN", "TL3", f"W={W50}, L=20mm", d=(0, -1), rot=90)
    s.attach(up["2"], "MOPEN", "OP1", f"W={W50}", d=(0, -1), rot=90)
    dn = s.attach(cr["2"], "MLIN", "TL4", f"W={W50}, L=30mm", d=(0, 1), rot=270)
    s.attach(dn["2"], "MOPEN", "OP2", f"W={W50}", d=(0, 1), rot=270)
    finish(cr["3"])
    return s


def v9():
    s = Sch("V9_radial_stub", "V9: radial stub on a tee (band-stop)")
    s.header(["V9 - MRSTUB (Wi=1 mm, L=10 mm, 60 deg) fed by a 2 mm, 1 mm wide line from an MTEE.",
              "Check: notch frequency circuit vs EM within 2 %."])
    tl1, finish = through(s, "25mm", "25mm")
    te = s.attach(tl1["2"], "MTEE", "TE1", f"W1={W50}, W2={W50}, W3=1mm")
    feed = s.attach(te["3"], "MLIN", "TL3", "W=1mm, L=2mm", d=(0, -1), rot=90)
    s.attach(feed["2"], "MRSTUB", "RS1", "Wi=1mm, L=10mm, Angle=60", d=(0, -1), rot=90)
    finish(te["2"])
    return s


def v10():
    s = Sch("V10_taper", "V10: linear tapers 50 Ohm -> 1 mm line -> 50 Ohm")
    s.header(["V10 - MTAPER 3.02 -> 1 mm over 15 mm, 20 mm of 1 mm line, MTAPER back to 3.02 mm.",
              "Check: |S11| ripple and S21 phase circuit vs EM."])
    tl1, finish = through(s, "10mm", "10mm")
    tp1 = s.attach(tl1["2"], "MTAPER", "TP1", f"W1={W50}, W2=1mm, L=15mm")
    tl3 = s.attach(tp1["2"], "MLIN", "TL3", "W=1mm, L=20mm")
    tp2 = s.attach(tl3["2"], "MTAPER", "TP2", f"W1=1mm, W2={W50}, L=15mm")
    finish(tp2["2"])
    return s


def v11():
    s = Sch("V11_curved_bend", "V11: 90 deg curved bend (MCURVE)")
    s.header(["V11 - 90 deg MCURVE, centreline radius 6 mm, between two 25 mm 50 Ohm lines.",
              "Check: |S11| and S21 phase circuit vs EM (compare with V3a/V3b)."])
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y + 25.4))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", f"W={W50}, L=25mm")
    cv = s.attach(tl1["2"], "MCURVE", "BN1", f"W={W50}, Angle=90, Radius=6mm")
    tl2 = s.attach(cv["2"], "MLIN", "TL2", f"W={W50}, L=25mm", d=(0, -1), rot=90)
    s.attach(tl2["2"], "PORT", "P2", "Num=2, Z=50Ohm", d=(0, -1), rot=270)
    return s


def v12(l2: float = 31.5):
    """Wilkinson divider, 1 GHz. Layout (placer): input into the branch of TE1, arms up/down and
    right, output tees TE2/TE3 with the 100 Ohm 0603 resistor between their main-line ends.
    Arm A: up L1, right L2, down L3; L3 closes the loop at the resistor:
    L3 = L1 - W50/2 - Lr/2, Lr = 2.45 mm (0603 R: 2 pads 0.8 mm + gap 0.85 mm)."""
    w50, w70, wpad, lr, l1 = 3.02, 1.57, 0.95, 2.45, 6.0
    l3 = l1 - w50 / 2 - lr / 2
    s = Sch("V12_wilkinson", "V12: Wilkinson divider 1 GHz with 0603 resistor", paper="A3")
    s.header(["V12 - Wilkinson 1 GHz: 70.7 Ohm (1.57 mm) lambda/4 arms, 100 Ohm 0603 resistor between the "
              "output tees.",
              "Check: |S21|,|S31| -3 dB, isolation |S32| and |S11| minima at 1 GHz, circuit vs EM (lumped R)."])
    x0, y0 = X0, Y + 25.4
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(x0, y0))
    tl1 = s.attach(p1["1"], "MLIN", "TL1", f"W={W50}, L=10mm")
    te1 = s.attach(tl1["2"], "MTEE", "TE1", f"W1={w70}mm, W2={w70}mm, W3={W50}", pin="3", rot=90)
    arm = f"W={w70}mm"
    # arm A: up, right, down to TE2, the resistor, TE3 (schematic mirrors the layout)
    a1 = s.attach(te1["2"], "MLIN", "TL3", f"{arm}, L={l1:g}mm", d=(0, -1), rot=90)
    b1 = s.attach(a1["2"], "MBEND", "BN1", f"{arm}, Angle=-90", d=(0, -1), rot=90, mirror="y")
    a2 = s.attach(b1["2"], "MLIN", "TL4", f"{arm}, L={l2:g}mm")
    b2 = s.attach(a2["2"], "MBEND", "BN2", f"{arm}, Angle=-90", mirror="x")
    a3 = s.attach(b2["2"], "MLIN", "TL5", f"{arm}, L={l3:.3f}mm", d=(0, 1), rot=270)
    te2 = s.attach(a3["2"], "MTEE", "TE2", f"W1={w70}mm, W2={wpad}mm, W3={W50}", d=(0, 1), rot=270)
    r1 = s.attach(te2["2"], "R", "R1", "100", d=(0, 1), rot=270, gap=7.62)
    te3 = s.attach(r1["2"], "MTEE", "TE3", f"W1={w70}mm, W2={wpad}mm, W3={W50}, Flip=1", pin="2",
                   d=(0, 1), rot=90, mirror="y", gap=7.62)
    # arm B: TE1 down, right, up into TE3 (bottom row placed below TE3)
    xr = te3["1"][0]
    c3 = s.place("MLIN", "TL8", f"{arm}, L={l3:.3f}mm", pin="2", to=(xr, te3["1"][1] + 5.08), rot=90)
    s.wire(c3["2"], te3["1"])
    d2 = s.place("MBEND", "BN4", f"{arm}, Angle=90", pin="2", to=(xr, c3["1"][1] + 5.08))
    s.wire(d2["2"], c3["1"])
    yb = d2["1"][1]
    d1 = s.place("MBEND", "BN3", f"{arm}, Angle=90", pin="1", to=(te1["1"][0], yb - 7.62), rot=270)
    c2 = s.place("MLIN", "TL7", f"{arm}, L={l2:g}mm", pin="1", to=(d1["2"][0] + 5.08, yb))
    s.wire(d1["2"], c2["1"])
    s.wire(c2["2"], d2["1"])
    c1 = s.attach(te1["1"], "MLIN", "TL6", f"{arm}, L={l1:g}mm", d=(0, 1), rot=270)
    s.wire(c1["2"], d1["1"])
    # outputs, spread apart to limit coupling
    for te, sign, n, refs in ((te2, -1, 2, ("TL9", "BN5", "TL10", "BN6", "TL11")),
                              (te3, 1, 3, ("TL12", "BN7", "TL13", "BN8", "TL14"))):
        o1 = s.attach(te["3"], "MLIN", refs[0], f"W={W50}, L=4mm", gap=30.48)
        up = sign < 0
        bn = s.attach(o1["2"], "MBEND", refs[1], f"W={W50}, Angle={'90' if up else '-90'}",
                      mirror=None if up else "x")
        o2 = s.attach(bn["2"], "MLIN", refs[2], f"W={W50}, L=8mm", d=(0, sign), rot=90 if up else 270)
        bn2 = s.attach(o2["2"], "MBEND", refs[3], f"W={W50}, Angle={'-90' if up else '90'}", d=(0, sign),
                       rot=90 if up else 270, mirror="y" if up else None)
        o3 = s.attach(bn2["2"], "MLIN", refs[4], f"W={W50}, L=10mm")
        s.attach(o3["2"], "PORT", f"P{n}", f"Num={n}, Z=50Ohm", mirror="y")
    return s


def v13(lc=(4.64, 7.41, 4.64), ll=(6.34, 6.34)):
    """Stepped-impedance low-pass, Chebyshev 0.1 dB N=5, fc 2.5 GHz, on 0.8 mm FR4 (wideband
    dielectric), 20 / 100 Ohm sections (5.55 / 0.32 mm), swept to 6 GHz. Lengths tuned on the
    circuit model (steps included) for -3 dB at 2.5 GHz and 16 dB passband return loss."""
    w50, wl, wh = "1.50mm", "5.55mm", "0.32mm"
    s = Sch("V13_lpf_6g", "V13: stepped-impedance low-pass 2.5 GHz on 0.8 mm FR4", paper="A3")
    s.header(["V13 - stepped-impedance LPF (Chebyshev 0.1 dB, N=5, fc 2.5 GHz), 20/100 Ohm sections, "
              "MSTEP at every width change; FR4 0.8 mm, wideband dielectric, 10 MHz - 6 GHz.",
              "Check: -3 dB cutoff within 2 % and stopband |S21| circuit vs EM."], ("MSUBW", FR4W08), SWEEP6)
    p1 = s.place("PORT", "P1", "Num=1, Z=50Ohm", pin="1", to=(X0, Y))
    prev = s.attach(p1["1"], "MLIN", "TL1", f"W={w50}, L=10mm")["2"]
    secs = [(wl, lc[0]), (wh, ll[0]), (wl, lc[1]), (wh, ll[1]), (wl, lc[2])]
    wprev, n = w50, 2
    for k, (w, length) in enumerate(secs, 1):
        st = s.attach(prev, "MSTEP", f"ST{k}", f"W1={wprev}, W2={w}")
        prev = s.attach(st["2"], "MLIN", f"TL{n}", f"W={w}, L={length:g}mm")["2"]
        wprev, n = w, n + 1
    st = s.attach(prev, "MSTEP", "ST6", f"W1={wprev}, W2={w50}")
    tl = s.attach(st["2"], "MLIN", f"TL{n}", f"W={w50}, L=10mm")
    s.attach(tl["2"], "PORT", "P2", "Num=2, Z=50Ohm", mirror="y")
    return s


def wizard(name: str, note: str, stop: float, **spec):
    """Reference cases generated by the filter wizard (M11): FR4 1.6 mm, wideband dielectric."""
    from gem.synth import filter as F
    from gem.synth import report as R
    d = F.synthesize(F.FilterSpec(**spec), R.substrate_from_text(FR4W, "MSUBW"))
    assert d.ok, d.diags
    return name, d, note, stop


def wizard_cases():
    return [
        wizard("V14_hairpin_bpf", "V14 check: passband edges and return loss circuit vs EM (wizard, "
               "multi-conductor coupled block, curved U-turns).",
               4e9, response="bandpass", impl="hairpin", approx="chebyshev", order=4, ripple_db=0.1,
               f0=2e9, bw=0.2e9),
        wizard("V15_stub_lpf", "V15 check: -3 dB cutoff and stopband circuit vs EM (wizard closed-form design).",
               4.5e9, response="lowpass", impl="stubs", approx="chebyshev", order=5, ripple_db=0.1, fc=1.5e9),
        wizard("V16_coupled_bpf", "V16 check: passband edges circuit vs EM (wizard closed-form design).",
               4e9, response="bandpass", impl="coupled", approx="chebyshev", order=3, ripple_db=0.1,
               f0=2e9, bw=0.2e9),
        wizard("V17_interdigital_bpf", "V17 check: passband edges and return loss circuit vs EM "
               "(wizard, multi-conductor coupled block).", 4e9, response="bandpass", impl="interdigital",
               approx="chebyshev", order=5, ripple_db=0.1, f0=2e9, bw=0.2e9),
    ]


def coupler(name: str, note: str, stop: float, **spec):
    """Reference cases generated by the coupler wizard (M15): FR4 1.6 mm, wideband dielectric."""
    from gem.synth import coupler as C
    from gem.synth import report as R
    d = C.synthesize(C.CouplerSpec(f0=2e9, **spec), R.substrate_from_text(FR4W, "MSUBW"))
    assert d.ok, d.diags
    return name, d, note, stop


def coupler_cases():
    return [
        coupler("V18_wilkinson", "V18 check: match, isolation and split circuit vs EM (coupler wizard, chip R "
                "0603).", 4e9, kind="wilkinson"),
        coupler("V19_branchline", "V19 check: split, quadrature phase and isolation circuit vs EM (coupler "
                "wizard).", 4e9, kind="branchline"),
        coupler("V20_ratrace", "V20 check: in-phase split and Δ-port isolation circuit vs EM (coupler wizard).",
                4e9, kind="ratrace"),
        coupler("V21_coupler_10dB", "V21 check: coupling and directivity circuit vs EM (coupler wizard, "
                "compensation capacitors 0603).", 4e9, kind="coupled", coupling_db=10.0),
        coupler("V22_wilkinson_1to4", "V22 check: 1:4 Wilkinson tree, split and phase balance circuit vs EM "
                "(coupler wizard).", 4e9, kind="wilkinson", n=4),
    ]


def write_couplers():
    for name, d, note, stop in coupler_cases():
        d.write(ROOT / "examples" / name, name, None, stop, 10e6, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym", note,
                dated=False)
        print("wrote", name)


FR4 = "Er=4.4, H=1.6mm, T=35um, TanD=0.02"


def antenna(name: str, note: str, sub: str, losses: bool = True, **spec):
    """Reference cases generated by the antenna wizard (M18): closed-form designs (EM tuning is reported
    in spec §16.6, not written here: it depends on minutes-long openEMS runs)."""
    from gem.synth import antenna as A
    from gem.synth import report as R
    d = A.synthesize(A.AntennaSpec(**spec), R.substrate_from_text(sub, "MSUB"))
    if not losses:
        d.em["Losses"] = "0"
    return name, d, note


def antenna_cases():
    return [
        antenna("V23_patch_2g4", "V23 check: resonance, match and far field (gain, efficiency, F/B) closed form vs "
                "EM (antenna wizard, inset feed, edge port).", FR4, kind="patch", f0=2.4e9),
        antenna("V24_dipole_2g4", "V24 check: resonance closed form vs EM, far field (antenna wizard, printed "
                "dipole, gap port).", FR4, kind="dipole", f0=2.4e9),
        antenna("V25_dipole_air", "V25 check: strip dipole in free space (Er=1, PEC) vs the textbook half-wave "
                "dipole: resonance ~0.47 lambda, 2.15 dBi, HPBW 78 deg, efficiency 100 %.",
                "Er=1, H=0.5mm, T=0um, TanD=0", losses=False, kind="dipole", f0=3e9, z0=73.0,
                options={"W": 1e-3}),
    ]


def antenna_cases_2():
    """M21: bow-tie, Yagi, log-periodic."""
    return [
        antenna("V36_bowtie_2g4", "V36 check: bow-tie resonance closed form vs EM, far field (antenna wizard).",
                FR4, kind="bowtie", f0=2.4e9),
        antenna("V37_yagi_2g4", "V37 check: 4-element printed Yagi, Zin, gain and front/back, coupled-dipole "
                "model vs EM (antenna wizard).", FR4, kind="yagi", f0=2.4e9, options={"directors": 2}),
        antenna("V38_lpda_1g5_3g", "V38 check: log-periodic array on two layers, match and gain over the band vs "
                "EM (antenna wizard).", FR4, kind="lpda", f0=1.5e9, options={"f2": 3e9, "boom": 2.391e-3}),
    ]


def write_antennas(cases=None):
    for name, d, note in (cases or antenna_cases()):
        d.write(ROOT / "examples" / name, name, None, None, None, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym",
                dated=False, note=note)
        print("wrote", name)


# ---- stripline / multi-layer (M19) ---------------------------------------------------------------
STK6 = "H=0.2mm/0.5mm/0.2mm/0.5mm/0.2mm, Er=4.4, TanD=0.02, T=35um, Gnd=L2/L5"
STK_SWEEP = "Start=10MHz, Stop=6GHz, Step=10MHz"


def _stk():
    from gem.build import build_substrate
    from gem.elements import REGISTRY
    p = REGISTRY["STACKUP"].resolve_params(dict(x.split("=") for x in STK6.replace(" ", "").split(",")))
    return build_substrate("SUB1", "STACKUP", p, None).stackup


def _coupled(stk, strips_of, z0: float, c_db: float, x0):
    """Solve two parameters (log W, second) so that Z0e Z0o = z0^2 and (Z0e - Z0o)/(Z0e + Z0o) = 10^(-c/20)."""
    import math
    import numpy as np
    from scipy.optimize import fsolve
    from gem.circuit import cross2d as X
    k = 10 ** (-c_db / 20)

    def zeo(v):
        w, q = math.exp(v[0]), v[1]
        c, c0 = X.capacitance(stk, strips_of(w, q))
        c = c.real
        ze = 1 / (X.C0 * math.sqrt((c[0, 0] + c[0, 1]) * (c0[0, 0] + c0[0, 1])))
        zo = 1 / (X.C0 * math.sqrt((c[0, 0] - c[0, 1]) * (c0[0, 0] - c0[0, 1])))
        return ze, zo

    def res(v):
        ze, zo = zeo(v)
        return [math.log(ze * zo / z0 ** 2), (ze - zo) / (ze + zo) - k]
    v = fsolve(res, x0, xtol=1e-6)
    ze, zo = zeo(v)
    return math.exp(v[0]), float(v[1]), ze, zo


def stripline_cases():
    import math
    from gem.circuit import cross2d as X
    from gem.synth.chain import Board, Chains, Part, Row, label
    stk = _stk()
    mm = lambda v: f"{round(v * 1e3, 4):g}mm"         # noqa: E731
    w3 = X.width_for(stk, 3, 50.0)
    w4 = X.width_for(stk, 4, 50.0)
    w1 = X.width_for(stk, 1, 50.0)
    w6 = X.width_for(stk, 6, 50.0)
    lam4 = 299792458 / 2e9 / math.sqrt(4.4) / 4                 # lambda/4 at 2 GHz (homogeneous Er)
    sl = lambda w, ln, lay: Part("SLIN", {"W": w, "L": ln, "Layer": lay})                     # noqa: E731
    cv = lambda w, a, lay: Part("SCURVE", {"W": w, "Angle": a, "Radius": 3 * w, "Layer": lay})  # noqa: E731

    def board(name, title, lines, ports):
        return Board(name=name, title=title, sub_type="STACKUP", sub_value=STK6, sweep_value=STK_SWEEP,
                     lines=[title] + lines, ports={k: 50.0 for k in ports})
    out = []
    # V26: 50 ohm stripline
    out.append(("V26_stripline50", Chains([Row(("port", 1), [sl(w3, 30e-3, "L3")], ("port", 2))]),
                board("V26_stripline50", "V26: 50 Ohm stripline on L3 of a 6-layer FR4 stack (L2, L5 ground)",
                      [f"SLIN W={mm(w3)} (2D solver 50 Ohm), 30 mm. Check: EM port-line Z0 / eps_eff vs the solver, "
                       "S21 phase and loss circuit vs EM."], (1, 2))))
    # V27: edge-coupled 10 dB coupler on L3
    wc, sc, ze, zo = _coupled(stk, lambda w, s: [X.Strip(3, -w / 2, w / 2), X.Strip(3, -1.5 * w - s, -0.5 * w - s)],
                              50.0, 10.0, [math.log(0.35e-3), 0.15e-3])
    st = lambda a, b: Part("SSTEP", {"W1": a, "W2": b, "Layer": "L3"})                         # noqa: E731
    a_ = [sl(w3, 5e-3, "L3"), st(w3, wc)]
    cl = Part("SCLIN", {"W": wc, "S": sc, "L": lam4, "Layer": "L3"},
              hang={"4": [cv(wc, 90, "L3"), sl(wc, 5e-3, "L3"), label("c4")],
                    "3": [cv(wc, -90, "L3"), sl(wc, 5e-3, "L3"), label("c3")]})
    out.append(("V27_stripline_coupler", Chains([Row(("port", 1), a_ + [cl, st(wc, w3), sl(w3, 5e-3, "L3")],
                                                     ("port", 2)),
                                                 Row(("label", "c3"), [], ("port", 3)),
                                                 Row(("label", "c4"), [], ("port", 4))]),
                board("V27_stripline_coupler", "V27: 10 dB edge-coupled stripline coupler, 2 GHz, L3",
                      [f"SCLIN W={mm(wc)}, S={mm(sc)} (solver: Z0e {ze:.1f}, Z0o {zo:.1f} Ohm), L=lambda/4. "
                       "Check: coupling S41 and isolation S31 circuit vs EM."], (1, 2, 3, 4))))
    # V28: 3 dB broadside / offset coupler between L3 and L4 (coupling between layers)
    wb, off, ze, zo = _coupled(stk, lambda w, o: [X.Strip(3, -w / 2, w / 2), X.Strip(4, -o - w / 2, -o + w / 2)],
                               50.0, 6.0, [math.log(0.33e-3), 0.15e-3])
    xc = Part("SXCLIN", {"WA": wb, "WB": wb, "L": lam4, "LayerA": "L3", "LayerB": "L4", "Offset": off},
              hang={"4": [cv(wb, -90, "L4"), sl(wb, 5e-3, "L4"), label("b4")],
                    "3": [cv(wb, 90, "L4"), sl(wb, 5e-3, "L4"), label("b3")]})
    out.append(("V28_broadside_coupler", Chains([Row(("port", 1), [sl(wb, 5e-3, "L3"), cv(wb, -90, "L3"), xc,
                                                                   cv(wb, -90, "L3"), sl(wb, 5e-3, "L3")], ("port", 2)),
                                                 Row(("label", "b3"), [], ("port", 3)),
                                                 Row(("label", "b4"), [], ("port", 4))]),
                board("V28_broadside_coupler", "V28: 6 dB offset-broadside coupler, L3 over L4, 2 GHz",
                      [f"SXCLIN W={mm(wb)}, Offset={mm(off)} (solver: Z0e {ze:.1f}, Z0o {zo:.1f} Ohm), "
                       "L=lambda/4; coupling between two layers. Check: S21/S41 split and S31 isolation circuit vs EM."],
                      (1, 2, 3, 4))))
    # V29: microstrip L1 -> via -> stripline L3 -> via -> L6
    via = lambda a, b: Part("SVIA", {"D": 0.3e-3, "Pad": 0.6e-3, "Antipad": 1.0e-3, "From": a, "To": b})  # noqa: E731
    out.append(("V29_via_transition", Chains([Row(("port", 1), [
        Part("MLIN", {"W": w1, "L": 10e-3}), via("L1", "L3"), sl(w3, 20e-3, "L3"), via("L3", "L6"),
        sl(w6, 10e-3, "L6")], ("port", 2))]),
                board("V29_via_transition", "V29: L1 microstrip -> via -> L3 stripline -> via -> L6",
                      [f"Through vias D 0.3 / pad 0.6 / anti-pad 1.0 mm; 50 Ohm on each layer (W {mm(w1)}, {mm(w3)}, "
                       f"{mm(w6)}). Check: match and via-stub resonance circuit vs EM."], (1, 2))))
    # V30: stripline open-stub notch at 3 GHz
    lstub = 299792458 / 3e9 / math.sqrt(4.4) / 4 - w3 / 2
    tee = Part("STEE", {"W1": w3, "W2": w3, "W3": w3, "Layer": "L3"}, pin_out="2",
               hang={"3": [sl(w3, lstub, "L3"), Part("SOPEN", {"W": w3, "Layer": "L3"}, pin_out=None)]})
    out.append(("V30_stripline_stub", Chains([Row(("port", 1), [sl(w3, 10e-3, "L3"), tee, sl(w3, 10e-3, "L3")],
                                                  ("port", 2))]),
                board("V30_stripline_stub", "V30: stripline open-stub notch, 3 GHz, L3",
                      [f"STEE + SLIN {mm(lstub)} + SOPEN (lambda/4 minus half the tee). Check: notch frequency "
                       "circuit (planar-waveguide tee / open end) vs EM."], (1, 2))))
    return out


def write_striplines():
    from gem.synth.chain import schematic
    for name, graph, board in stripline_cases():
        schematic(graph, board).write(ROOT / "examples" / name, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym")
        print("wrote", name)


# ---- grounded CPW (M20) -------------------------------------------------------------------------------
FR4_MSUB = "Er=4.4, H=1.6mm, T=35um, TanD=0.02"


def _cpw_s(sub, w: float, z0: float = 50.0) -> float:
    """Slot width for z0 with the 2D solver (default side grounds)."""
    import math
    from scipy.optimize import brentq
    from gem.circuit import cross2d as X
    from gem.elements.cpw import default_g, plane_height, stackup_of, strips
    stk, h = stackup_of(sub), plane_height(sub)

    def z(s):
        c, c0 = X.capacitance(stk, strips(w, s, default_g(w, s, h)))
        return 1 / (X.C0 * math.sqrt(c[0, 0].real * c0[0, 0])) - z0
    return brentq(z, 0.03e-3, 2e-3, xtol=1e-6)


def cpw_cases():
    from gem.synth import report as R
    from gem.synth.chain import Board, Chains, Part, Row
    msub = R.substrate_from_text(FR4_MSUB)
    from gem.build import build_substrate
    from gem.elements import REGISTRY
    stk_sub = build_substrate("SUB1", "STACKUP", REGISTRY["STACKUP"].resolve_params(
        dict(x.split("=") for x in STK6.replace(" ", "").split(","))), None)
    mm = lambda v: f"{round(v * 1e3, 4):g}mm"          # noqa: E731
    w1 = 1.5e-3
    s1 = _cpw_s(msub, w1)
    w3 = 0.3e-3
    s3 = _cpw_s(stk_sub, w3)
    ln = lambda w, s, l: Part("CPWLIN", {"W": w, "S": s, "L": l})                       # noqa: E731

    def board(name, title, lines, sub_type, sub_value):
        return Board(name=name, title=title, sub_type=sub_type, sub_value=sub_value, sweep_value=STK_SWEEP,
                     lines=[title] + lines, ports={1: 50.0, 2: 50.0})
    from gem.circuit import cross2d as X
    from gem.elements.cpw import default_g, stackup_of, strips
    g1 = default_g(w1, s1, 1.6e-3)
    c_, c0_ = X.capacitance(stackup_of(msub), strips(w1, s1, g1))
    ee1 = c_[0, 0].real / c0_[0, 0]
    # quarter wave at 3 GHz minus the tee's branch arm (W/2 + S + G) and the open-end extension (W + 2S)/4
    lstub = 299792458 / 3e9 / ee1 ** 0.5 / 4 - (w1 / 2 + s1 + g1) - (w1 + 2 * s1) / 4
    tee = Part("CPWTEE", {"W1": w1, "W2": w1, "W3": w1, "S": s1}, pin_out="2",
               hang={"3": [ln(w1, s1, lstub), Part("CPWOPEN", {"W": w1, "S": s1}, pin_out=None)]})
    return [
        ("V31_cpwg50", Chains([Row(("port", 1), [ln(w1, s1, 30e-3)], ("port", 2))]),
         board("V31_cpwg50", "V31: 50 Ohm grounded CPW on FR4 1.6 mm, via fence",
               [f"CPWLIN W={mm(w1)}, S={mm(s1)} (2D solver 50 Ohm, default side grounds and fence), 30 mm. "
                "Check: EM port-line Z0 / eps_eff vs the solver, S21 phase."], "MSUB", FR4_MSUB)),
        ("V32_cpwg_stub", Chains([Row(("port", 1), [ln(w1, s1, 10e-3), tee, ln(w1, s1, 10e-3)], ("port", 2))]),
         board("V32_cpwg_stub", "V32: grounded-CPW open-stub notch, ~3 GHz, FR4 1.6 mm",
               [f"CPWTEE + CPWLIN {mm(lstub)} + CPWOPEN (quarter wave at 3 GHz minus the branch arm and the open end). "
               "Check: notch frequency circuit (CPWG estimates) vs EM."],
               "MSUB", FR4_MSUB)),
        ("V33_cpwg_stackup", Chains([Row(("port", 1), [ln(w3, s3, 8e-3), Part("CPWCURVE", {"W": w3, "S": s3, "Angle": 90,
                                                                                          "Radius": 2e-3}),
                                                       ln(w3, s3, 8e-3)], ("port", 2))]),
         board("V33_cpwg_stackup", "V33: grounded CPW on L1 of the 6-layer stack (plane L2), 90 deg curve",
               [f"CPWLIN W={mm(w3)}, S={mm(s3)} (2D solver 50 Ohm), CPWCURVE R 2 mm. Check: match and S21 phase "
                "circuit vs EM."], "STACKUP", STK6)),
    ]


def write_cpws():
    from gem.synth.chain import schematic
    for name, graph, board in cpw_cases():
        schematic(graph, board).write(ROOT / "examples" / name, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym")
        print("wrote", name)


# ---- transistor matching (M22) -----------------------------------------------------------------------
MATCH_TABLE = """
[power]
1810 ; 1.8 - j5.4 ; 3.0 - j1.2 ; 44 ; 19.1 ; 60.9
1840 ; 1.6 - j5.8 ; 3.0 - j1.2 ; 44 ; 19.6 ; 62.6
1880 ; 1.8 - j6.1 ; 2.9 - j1.6 ; 44 ; 19.1 ; 60.9
"""


def v35_network():
    """V35 as tuned on openEMS (space mapping, spec §18.5), not the wizard's closed-form result."""
    from gem.synth import loadpull as L
    from gem.synth import matching as M
    from gem.synth import report as R
    sub = R.substrate_from_text("Er=3.66, H=0.508mm, T=35um, TanD=0.0037")
    spec = M.MatchSpec(L.parse_table(MATCH_TABLE), 1.81e9, 1.88e9, sections=2, vias=20, via_pitch=1e-3, style="caps")
    f = spec.freqs()
    target = L.with_source_inductance(L.targets(spec.table, f), L.source_inductance(20, 0.3e-3, sub.h, 1e-3)[0])[1]
    n = M.Network("output", spec, sub, [11.938e-3, 2.777e-3], [2.294e-3, 10.943e-3], [3.6e-12, 1.6e-12], 0.95e-3,
                  target, f=f)
    n.evaluate()
    return n


def write_matches():
    """V34 / V35: input and output network of a 20 W LDMOS stage, 1810-1880 MHz, RO4350B 0.508 mm."""
    from gem.synth import loadpull as L
    from gem.synth import matching as M
    from gem.synth import report as R
    sub = R.substrate_from_text("Er=3.66, H=0.508mm, T=35um, TanD=0.0037")
    d = M.design(M.MatchSpec(L.parse_table(MATCH_TABLE), 1.81e9, 1.88e9, sections=2, vias=20, via_pitch=1e-3,
                             style="caps"), sub)
    print(M.report(d))
    nets = {"V34_pa_input": d.nets["input"], "V35_pa_output": v35_network()}
    for name, net in nets.items():
        net.write(ROOT / "examples" / name, name, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym", dated=False)
        print("wrote", name)


def write_line_matches():
    """V39 / V40: the V34 / V35 stage matched with rectangular line sections only (2 input, 1 output) and DC feeds with
    a 2-run meander and a radial stub (D42, D43)."""
    from gem.synth import loadpull as L
    from gem.synth import matching as M
    from gem.synth import report as R
    sub = R.substrate_from_text("Er=3.66, H=0.508mm, T=35um, TanD=0.0037")
    d = M.design(M.MatchSpec(L.parse_table(MATCH_TABLE), 1.81e9, 1.88e9, sections=2, sections_out=1, vias=20, via_pitch=1e-3,
                             bias_w=0.75e-3, bias_end="radial", bias_runs=2, vdd=28.0, dc_esr=0.0), sub)
    d.spec.dc_esr = M.DC_ESR         # networks as synthesised and checked in EM with a lossless DC block; its ESR added after
    for n in d.nets.values():
        n.evaluate()
    print(M.report(d))
    for name, side in (("V39_pa_lines_in", "input"), ("V40_pa_lines_out", "output")):
        d.nets[side].write(ROOT / "examples" / name, name, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym", dated=False)
        print("wrote", name)


if __name__ == "__main__":
    import sys
    if "--match-lines" in sys.argv:         # line-only matching networks
        write_line_matches()
        sys.exit(0)
    if "--couplers" in sys.argv:            # only the coupler-wizard cases
        write_couplers()
        sys.exit(0)
    if "--antennas2" in sys.argv:           # M21: bow-tie, Yagi, log-periodic
        write_antennas(antenna_cases_2())
        sys.exit()
    if "--antennas" in sys.argv:            # only the antenna-wizard cases
        write_antennas()
        sys.exit(0)
    if "--match" in sys.argv:               # only the transistor matching cases
        write_matches()
        sys.exit(0)
    if "--cpw" in sys.argv:                 # only the grounded-CPW cases
        write_cpws()
        sys.exit(0)
    if "--striplines" in sys.argv:          # only the stripline / multi-layer cases
        write_striplines()
        sys.exit(0)
    for sch in (v1(), v2(), v3(0, "a"), v3(0.57, "b"), v4(), v5(), v6(), v7(), v8(), v9(), v10(), v11(), v12(),
                v13()):
        sch.write(ROOT / "examples" / sch.name)
        print("wrote", sch.name)
    for name, d, note, stop in wizard_cases():
        d.write(ROOT / "examples" / name, name, None, stop, 10e6, "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym", note,
                dated=False)
        print("wrote", name)

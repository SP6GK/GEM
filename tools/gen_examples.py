"""Generate the reference-case KiCad schematics V1..V6 (spec §11) in examples/.

Run:  .venv/bin/python tools/gen_examples.py
Dimensions are FR4 (Er=4.4, H=1.6 mm) starting points from closed-form
microstrip formulas; they are refined during validation (M5).
"""
from __future__ import annotations

import json
import math
import uuid
from pathlib import Path

from kicad_symbols import FMT_VERSION, FOOTPRINT_DEFAULT, defs, pin_offsets, q, symbol_sexpr

ROOT = Path(__file__).resolve().parents[1]
LIB = "gem_rf"
F = "(effects (font (size 1.27 1.27)))"
F_LEFT = "(effects (font (size 1.27 1.27)) (justify left))"
F_HIDE = "(effects (font (size 1.27 1.27)) hide)"
FV = "(effects (font (size 1.0 1.0)))"
CHAR_W = 0.9          # mm per character of a size-1.0 KiCad stroke-font field (measured ~0.86)
GRID = 2.54


def snap_up(v: float) -> float:
    return math.ceil(v / GRID - 1e-9) * GRID

FR4 = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Cond=5.8e7"
SWEEP = "Start=10MHz, Stop=3GHz, Step=10MHz"
# M8: wideband FR4 (Djordjevic-Sarkar from the 1 GHz values) and 6 GHz sweeps
FR4W = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Fref=1GHz"
FR4W08 = "Er=4.4, H=0.8mm, T=35um, TanD=0.02, Fref=1GHz"
SWEEP6 = "Start=10MHz, Stop=6GHz, Step=10MHz"
WB6 = (("MSUBW", FR4W), SWEEP6)
W50, W35 = "3.02mm", "5.19mm"


class Sch:
    def __init__(self, name: str, title: str, paper: str = "A4"):
        self.name, self.title, self.paper = name, title, paper
        self.owner: dict[tuple, tuple[float, float]] = {}   # pin point -> (value width, half length)
        self.root_uuid = self._uuid("root")
        self.items: list[str] = []
        self.used: set[str] = set()
        self.texts: list[tuple[str, float, float]] = []

    def _uuid(self, key: str) -> str:
        return str(uuid.uuid5(uuid.NAMESPACE_URL, f"gem/{self.name}/{key}"))

    @staticmethod
    def _xform(p, rot, mirror):
        x, y = p[0], -p[1]                      # library (y up) -> sheet (y down)
        a = math.radians(rot)                   # KiCad: rotate first, then mirror (sheet axes)
        c, s = round(math.cos(a)), round(math.sin(a))
        x, y = x * c + y * s, -x * s + y * c
        if mirror == "x":
            y = -y
        elif mirror == "y":
            x = -x
        return (x, y)

    def place(self, sym, ref, value, *, at=None, pin=None, to=None, rot=0, mirror=None):
        """Place a symbol by origin (at) or so that `pin` lands on point `to`."""
        offs = {k: self._xform(v, rot, mirror) for k, v in pin_offsets(sym).items()}
        if at is None:
            ox, oy = offs[pin]
            at = (to[0] - ox, to[1] - oy)
        X, Y = round(at[0], 3), round(at[1], 3)
        self.used.add(sym)
        _, _, rpos, vpos = defs()[sym]
        if rot in (90, 270):
            # field angle is stored relative to the symbol: 90 keeps the text horizontal
            # Field angles are relative to the symbol; 90 keeps text horizontal. The
            # justification is mirrored too, so it differs between 90 and 270 deg.
            j = "right" if rot == 90 else "left"
            rf = f"(at {X + 5.08} {Y - 1.27} 90) (effects (font (size 1.27 1.27)) (justify {j}))"
            vf = f"(at {X + 5.08} {Y + 1.27} 90) (effects (font (size 1.0 1.0)) (justify {j}))"
        else:
            rf = f"(at {X + rpos[0]} {Y - rpos[1]} 0) {F}"
            vf = f"(at {X + vpos[0]} {Y - vpos[1]} 0) {FV}"
        mir = f" (mirror {mirror})" if mirror else ""
        fp = FOOTPRINT_DEFAULT.get(sym, "")
        part = "yes" if fp else "no"
        pins = " ".join(f"(pin {q(n)} (uuid {q(self._uuid(ref + '/' + n))}))" for n in offs)
        self.items.append(
            f"  (symbol (lib_id {q(LIB + ':' + sym)}) (at {X} {Y} {rot}){mir} (unit 1)"
            f" (exclude_from_sim yes) (in_bom {part}) (on_board {part}) (dnp no)\n"
            f"    (uuid {q(self._uuid(ref))})\n"
            f"    (property \"Reference\" {q(ref)} {rf})\n"
            f"    (property \"Value\" {q(value)} {vf})\n"
            f"    (property \"Footprint\" {q(fp)} (at {X} {Y} 0) {F_HIDE})\n"
            f"    (property \"Datasheet\" \"\" (at {X} {Y} 0) {F_HIDE})\n"
            f"    {pins}\n"
            f"    (instances (project {q(self.name)} (path {q('/' + self.root_uuid)} (reference {q(ref)}) (unit 1))))\n"
            f"  )\n")
        pts = {k: (round(X + v[0], 3), round(Y + v[1], 3)) for k, v in offs.items()}
        half = max((abs(v[0]) for v in offs.values()), default=0.0) if rot in (0, 180) else 0.0
        width = len(value) * CHAR_W if rot in (0, 180) else 0.0
        for pt in pts.values():
            self.owner[pt] = (width, half)
        return pts

    def wire(self, a, b):
        if a == b:
            return
        segs = [(a, b)] if (a[0] == b[0] or a[1] == b[1]) else [(a, (b[0], a[1])), ((b[0], a[1]), b)]
        for s, e in segs:
            key = f"w{len(self.items)}"
            self.items.append(f"  (wire (pts (xy {s[0]} {s[1]}) (xy {e[0]} {e[1]})) "
                              f"(stroke (width 0) (type default)) (uuid {q(self._uuid(key))}))\n")

    def attach(self, frm, sym, ref, value, *, pin="1", d=(1, 0), gap=None, rot=0, mirror=None, dy=0.0,
               extra=0.0):
        """Place `sym` so its `pin` sits `gap` away from point `frm` in direction d; wire them.

        For horizontal attachment without an explicit gap, the gap is chosen so
        the value texts of both symbols do not overlap. dy offsets the new
        symbol vertically (L-shaped wire)."""
        if gap is None:
            gap = 5.08
            if d[1] == 0 and rot in (0, 180):
                w_prev, h_prev = self.owner.get(frm, (0.0, 0.0))
                h_new = max((abs(v[0]) for v in pin_offsets(sym).values()), default=0.0)
                w_new = len(value) * CHAR_W
                gap = max(gap, snap_up((w_prev + w_new) / 2 + 2.54 - h_prev - h_new)) + extra
        to = (round(frm[0] + d[0] * gap, 3), round(frm[1] + d[1] * gap + dy, 3))
        pins = self.place(sym, ref, value, pin=pin, to=to, rot=rot, mirror=mirror)
        self.wire(frm, to)
        return pins

    def text(self, s, x, y):
        self.texts.append((s, x, y))

    def header(self, title_lines, sub=("MSUB", FR4), sweep=SWEEP):
        self.place(sub[0], "SUB1", sub[1], at=(48.26, 38.1))
        self.place("SP", "SIM1", sweep, at=(137.16, 38.1))
        for i, line in enumerate(title_lines):
            self.text(line, 25.4, 17.78 + 3.81 * i)

    def write(self, folder: Path):
        folder.mkdir(parents=True, exist_ok=True)
        libsyms = "".join(symbol_sexpr(n, LIB + ":") for n in sorted(self.used))
        texts = "".join(
            f"  (text {q(s)} (exclude_from_sim no) (at {x} {y} 0) {F_LEFT} (uuid {q(self._uuid('t' + s))}))\n"
            for s, x, y in self.texts)
        sch = (f"(kicad_sch (version {FMT_VERSION}) (generator \"gem_examples\") (generator_version \"1.0\")\n"
               f"  (uuid {q(self.root_uuid)})\n  (paper {q(self.paper)})\n"
               f"  (title_block (title {q(self.title)}))\n"
               f"  (lib_symbols\n{libsyms}  )\n{''.join(self.items)}{texts}"
               f"  (sheet_instances (path \"/\" (page \"1\")))\n)\n")
        (folder / f"{self.name}.kicad_sch").write_text(sch)
        (folder / f"{self.name}.kicad_pro").write_text(json.dumps(
            {"meta": {"filename": f"{self.name}.kicad_pro", "version": 1}}, indent=2) + "\n")
        (folder / "sym-lib-table").write_text(
            '(sym_lib_table\n  (version 7)\n  (lib (name "gem_rf")(type "KiCad")'
            '(uri "${KIPRJMOD}/../../kicad/gem_rf.kicad_sym")(options "")(descr "GEM RF elements"))\n)\n')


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


if __name__ == "__main__":
    for sch in (v1(), v2(), v3(0, "a"), v3(0.57, "b"), v4(), v5(), v6(), v7(), v8(), v9(), v10(), v11(), v12(),
                v13()):
        sch.write(ROOT / "examples" / sch.name)
        print("wrote", sch.name)

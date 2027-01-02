"""RF calculator window (spec §20.1): level and voltage, return loss / VSWR, attenuators, splitters, LC match.
Every page calculates while typing; the formulas are in gem.synth.rfcalc."""
from __future__ import annotations

import math

import numpy as np
from PySide6 import QtWidgets

from ..synth import lcsmith as S
from ..synth import rfcalc as R
from ..trace_colors import trace_color
from ..units import Kind, UnitError, to_si
from . import qt
from .circuit_view import CircuitView, Item
from .qt import Combo, Group, Plot, TextBox, Var, button, entry

SERIES = ("exact", *R.SERIES)
OHM = lambda v: "open" if v == math.inf else R.eng(v, "Ω")                                            # noqa: E731
DB = lambda v: "> 60 dB" if v > 60 else f"{v:.2f} dB"                                                 # noqa: E731


def _num(v: float, digits: int = 5) -> str:
    return "∞" if v == math.inf else f"{v:.{digits}g}"


class RfCalcWindow(QtWidgets.QWidget):
    TITLE = "RF calculator"

    def __init__(self, open_smith=None):
        qt.application()
        super().__init__()
        self.setWindowTitle(f"GEM — {self.TITLE}")
        self.resize(860, 640)
        self.open_smith = open_smith
        self.nb = qt.tab_widget()
        for title, make in (("Power / voltage", self._level_page), ("Return loss / VSWR", self._match_page),
                            ("Attenuator", self._pad_page), ("Splitter", self._split_page), ("LC match", self._lc_page)):
            self.nb.addTab(make(), title)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(self.nb)

    @staticmethod
    def _page(*widgets) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(4, 8, 4, 4)
        for x in widgets:
            lay.addStretch(1) if x is None else lay.addWidget(x, 1 if isinstance(x, (Plot, QtWidgets.QSplitter)) else 0)
        return w

    def _linked(self, group: Group, units: dict[str, str], variables: dict[str, Var], edited, hints=None):
        """One field per unit; typing into one calls edited(unit)."""
        for u, text in units.items():
            e = group.row(text, entry(variables[u]), (hints or {}).get(u, ""))
            e.textEdited.connect(lambda _t, u=u: edited(u))

    # ---- level
    def _level_page(self):
        self.lv = {u: Var("") for u in R.LEVEL_UNITS}
        self.lv_z, self.lv_last = Var("50"), "dBm"
        g = Group("Level of a sine wave: type into any field")
        self._linked(g, R.LEVEL_UNITS, self.lv, self.level_edited, {"W": "e.g. 2.5m, 10", "Vpp": "e.g. 630m"})
        e = g.row("Z0 [Ω]", entry(self.lv_z), "real")
        e.textEdited.connect(lambda _t: self.level_edited(self.lv_last))
        self.lv_msg = qt.label("", wrap=True)
        self.lv["dBm"].set("0")
        self.level_edited("dBm")
        return self._page(g, self.lv_msg, None)

    def level_edited(self, unit: str):
        self.lv_last = unit
        try:
            r = R.level(R.num(self.lv[unit].get()), unit, R.num(self.lv_z.get()))
        except (R.CalcError, OverflowError) as e:
            self._say(self.lv_msg, str(e))
            return
        self._say(self.lv_msg, "")
        for u, v in r.items():
            if u != unit:
                self.lv[u].set(f"{v:.3f}".rstrip("0").rstrip(".") if u.startswith("dB") else
                               R.eng(v, {"W": "W", "Irms": "A"}.get(u, "V")))

    @staticmethod
    def _say(lbl, text: str):
        lbl.setText(text)
        qt.recolor(lbl, "error" if text else None)

    # ---- reflection
    def _match_page(self):
        self.ma = {u: Var("") for u in R.MATCH_UNITS}
        g = Group("Reflection: type into any field")
        self._linked(g, R.MATCH_UNITS, self.ma, self.match_edited)
        z = Group("From an impedance")
        self.ma_z, self.ma_z0 = Var("75"), Var("50")
        for text, v, h in (("Z [Ω]", self.ma_z, "e.g. 30-j12"), ("Z0 [Ω]", self.ma_z0, "real")):
            z.row(text, entry(v), h).textEdited.connect(lambda _t: self.match_from_z())
        self.ma_g = z.wide(qt.label(""))
        self.ma_msg = qt.label("", wrap=True)
        self.match_from_z()
        return self._page(g, z, self.ma_msg, None)

    def match_edited(self, unit: str | None, gamma: float | None = None):
        try:
            r = R.mismatch(R.num(self.ma[unit].get()), unit) if unit else R.mismatch(gamma, "gamma")
        except (R.CalcError, OverflowError) as e:
            self._say(self.ma_msg, str(e))
            return
        self._say(self.ma_msg, "")
        if unit:
            self.ma_g.setText("")
        for u, v in r.items():
            if u != unit:
                self.ma[u].set(_num(v))

    def match_from_z(self):
        try:
            z, z0 = R.parse_z(self.ma_z.get()), R.num(self.ma_z0.get())
            if z.real < 0 or z0 <= 0:
                raise R.CalcError("resistances must be positive")
        except R.CalcError as e:
            self._say(self.ma_msg, str(e))
            return
        g = R.gamma_of(z, z0)
        self.match_edited(None, min(abs(g), 1.0))
        self.ma_g.setText(f"Γ = {abs(g):.4f} ∠ {math.degrees(math.atan2(g.imag, g.real)):.2f}°")

    # ---- attenuator
    def _pad_page(self):
        self.pad = {"kind": Var(R.PAD_KINDS["pi"]), "a": Var("10"), "z1": Var("50"), "z2": Var("50"),
                    "series": Var("E24"), "p": Var("")}
        v, g = self.pad, Group("Resistive attenuator")
        g.row("Circuit", Combo(v["kind"], R.PAD_KINDS.values()))
        self.e_att = g.row("Attenuation [dB]", entry(v["a"]))
        g.row("Z1 [Ω]", entry(v["z1"]), "input")
        g.row("Z2 [Ω]", entry(v["z2"]), "output")
        g.row("Resistors", Combo(v["series"], SERIES), "E24: 5 %, E96: 1 %")
        g.row("Input power [dBm]", entry(v["p"]), "optional: power in each resistor")
        self.pad_view, self.pad_txt = CircuitView(215), TextBox(lines=7)
        for x in v.values():
            x.trace(self.pad_changed)
        self.pad_changed()
        return self._page(g, self.pad_view, self.pad_txt, None)

    def pad_changed(self):
        v = {k: x.get() for k, x in self.pad.items()}
        kind = next(k for k, t in R.PAD_KINDS.items() if t == v["kind"])
        self.e_att.setEnabled(kind != "l")
        try:
            z1, z2 = R.num(v["z1"]), R.num(v["z2"])
            a = 0.0 if kind == "l" else R.num(v["a"])
            exact = R.pad(kind, a, z1, z2)
            p = exact if v["series"] == "exact" else R.pad(kind, a, z1, z2, v["series"])
            w = 1e-3 * 10 ** (R.num(v["p"]) / 10) if v["p"].strip() else None
        except (R.CalcError, OverflowError, ZeroDivisionError) as e:
            self.pad_txt.set(f"{e}")
            self.pad_view.clear()
            return
        how = {"pi": ("shunt", "series", "shunt"), "tee": ("series", "shunt", "series"),
               "bridged": ("series", "shunt", "series", "bridge"),
               "l": ("series", "shunt") if z1 > z2 else ("shunt", "series")}[kind]
        names = {"bridged": ("R1", "R3", "R2", "R4"), "l": ("R1", "R2") if z1 > z2 else ("R2", "R1")}.get(kind, tuple(p.r))
        parts = [Item(h, "R", n, OHM(p.r[n])) for h, n in zip(how, names) if not (h == "shunt" and p.r[n] == math.inf)]
        self.pad_view.show_ladder(f"{z1:g} Ω", f"{z2:g} Ω", parts)
        lines = [f"attenuation {p.loss_db:.2f} dB   return loss: input {DB(p.rl1_db)}, output {DB(p.rl2_db)}",
                 f"smallest possible attenuation between {z1:g} and {z2:g} Ω: {R.min_loss_db(z1, z2):.2f} dB" if z1 != z2 else "", ""]
        for n in p.r:
            lines.append(f"{n}  {OHM(p.r[n]):>10s}" + (f"   exact {OHM(exact.r[n])}" if p is not exact else "")
                         + (f"   {R.eng(p.power[n] * w, 'W', 3)}" if w else f"   {100 * p.power[n]:.1f} % of the input power"))
        self.pad_txt.set("\n".join(lines))

    # ---- splitter
    def _split_page(self):
        self.sp = {"kind": Var("Star"), "n": Var("2"), "z0": Var("50"), "series": Var("exact"), "p": Var("")}
        v, g = self.sp, Group("Resistive splitter (matched at all ports)")
        g.row("Circuit", Combo(v["kind"], ("Star", "Delta")))
        self.sp_n = g.row("Outputs", qt.Spin(v["n"], 2, 16))
        g.row("Z0 [Ω]", entry(v["z0"]))
        g.row("Resistors", Combo(v["series"], SERIES))
        g.row("Input power [dBm]", entry(v["p"]), "optional")
        self.sp_view, self.sp_txt = CircuitView(240), TextBox(lines=5)
        for x in v.values():
            x.trace(self.split_changed)
        self.split_changed()
        return self._page(g, self.sp_view, self.sp_txt, None)

    def split_changed(self):
        v = {k: x.get() for k, x in self.sp.items()}
        kind = v["kind"].lower()
        self.sp_n.setEnabled(kind == "star")
        try:
            s = R.splitter(2 if kind == "delta" else int(v["n"]), R.num(v["z0"]), kind, v["series"])
            p = R.num(v["p"]) if v["p"].strip() else None
        except R.CalcError as e:
            self.sp_txt.set(str(e))
            self.sp_view.clear()
            return
        self.sp_view.show_splitter(kind, s.n, f"{R.num(v['z0']):g} Ω", OHM(s.r))
        ideal = 10 * math.log10(s.n)
        t = [f"{s.count} resistors of {OHM(s.r)}", f"input to each output {s.loss_db:.2f} dB (lossless splitter: {ideal:.2f} dB); "
             f"the same between outputs", f"return loss {DB(s.rl_db)}"]
        if p is not None:
            t.append(f"each output {p - s.loss_db:.2f} dBm; resistor at the input {R.eng(s.p_r_in * 1e-3 * 10 ** (p / 10), 'W', 3)}")
        self.sp_txt.set("\n".join(t))

    # ---- LC match
    def _lc_page(self):
        self.lc = {"zs": Var("50"), "zl": Var("10-j5"), "f": Var("1GHz"), "series": Var("exact"), "net": Var("")}
        self.lc_nets: list[list[R.Part]] = []
        v, g = self.lc, Group("Match of a load to a source with two parts")
        g.row("Source impedance [Ω]", entry(v["zs"]), "e.g. 50 or 20+j5")
        g.row("Load impedance [Ω]", entry(v["zl"]), "e.g. 10-j5")
        g.row("Frequency", entry(v["f"]))
        g.row("Part values", Combo(v["series"], ("exact", "E12", "E24")))
        self.cb_net = g.row("Network", Combo(v["net"], (), self.lc_draw, width=40))
        if self.open_smith:
            g.wide(qt.box(button("Open in the Smith chart tool", self.lc_to_smith, accent=True)))
        self.lc_view, self.lc_msg, self.lc_plot = CircuitView(165), qt.label("", wrap=True), Plot(toolbar=False)
        for k in ("zs", "zl", "f", "series"):
            v[k].trace(self.lc_changed)
        page = self._page(g, self.lc_view, self.lc_msg, self.lc_plot)
        self.lc_changed()
        return page

    def lc_changed(self):
        v = {k: x.get() for k, x in self.lc.items()}
        try:
            zs, zl, f = R.parse_z(v["zs"]), R.parse_z(v["zl"]), to_si(v["f"], Kind.FREQ)
            nets = R.l_match(zl, zs.conjugate(), f)
        except (R.CalcError, UnitError) as e:
            self._say(self.lc_msg, str(e))
            self.lc_nets = []
            self.cb_net.set_values(())
            self.lc_view.clear()
            self.lc_plot.message("")
            return
        self.lc_in = (zs, zl, f)
        keep = self.cb_net.currentIndex()
        self.lc_nets = nets
        texts = [f"{k + 1}: " + (", ".join(f"{S.HOW[p.how]} {p.kind}" for p in n[::-1]) or "already matched") for k, n in enumerate(nets)]
        self.lc["net"].set(texts[keep if 0 <= keep < len(texts) else 0])
        self.cb_net.set_values(texts)
        self.lc_draw()

    def lc_ladder(self) -> S.Ladder | None:
        k = self.cb_net.currentIndex()
        if not 0 <= k < len(self.lc_nets):
            return None
        zs, zl, f = self.lc_in
        ser = self.lc["series"].get()
        return S.Ladder(zl, zs.conjugate(), f, parts=[R.Part(p.how, p.kind, R.nearest(p.value, ser)) for p in self.lc_nets[k]])

    def lc_draw(self):
        ld = self.lc_ladder()
        if ld is None:
            return
        zs, zl, f = self.lc_in
        it = [Item(p.how, p.kind, n, R.eng(p.value, "H" if p.kind == "L" else "F", 3)) for n, p in zip(ld.names(), ld.parts)][::-1]
        self.lc_view.show_ladder(f"source\n{R.fmt_z(zs)}", f"load\n{R.fmt_z(zl)}", it)
        ff = np.linspace(0.5 * f, 1.5 * f, 401)
        s11, s21 = ld.response(ff)
        bw = S.bandwidth(ff, s11, f)
        db = lambda x: 20 * np.log10(np.maximum(np.abs(x), 1e-4))                                     # noqa: E731
        m = db(s11[200])
        qt.recolor(self.lc_msg)
        self.lc_msg.setText(f"at {R.eng(f, 'Hz')}: return loss {DB(-m)}, loss by mismatch {abs(db(s21[200])):.3f} dB;  "
                            + (f"return loss above 10 dB from {R.eng(bw[0], 'Hz')} to {R.eng(bw[1], 'Hz')}" if bw else "")
                            + f";  Q {R.l_q(zl, ld.parts, f):.2f} (ideal parts)")
        draw_response(self.lc_plot, ff, s11, s21, f)

    def lc_to_smith(self):
        ld = self.lc_ladder()
        if ld is not None:
            self.open_smith(ld)


def draw_response(plot: Plot, f, s11, s21, f0: float, ymin: float = -40.0):
    """|S11| and |S21| in dB over frequency with a line at the design frequency."""
    sc, u = (1e9, "GHz") if f[-1] >= 2e9 else (1e6, "MHz")
    plot.fig.clear()
    ax = plot.fig.add_subplot(111)
    for s, (i, j) in ((s11, (0, 0)), (s21, (1, 0))):
        ax.plot(f / sc, 20 * np.log10(np.maximum(np.abs(s), 1e-6)), color=trace_color(i, j), lw=1.6, label=f"S{i + 1}{j + 1}")
    ax.axvline(f0 / sc, color=qt.MUTED, lw=0.8, ls="--")
    ax.set_ylim(ymin, 2)
    ax.set_xlim(f[0] / sc, f[-1] / sc)
    ax.set_xlabel(f"frequency [{u}]")
    ax.set_ylabel("|S| [dB]")
    ax.grid(True, alpha=0.4)
    ax.legend(fontsize=8, loc="lower right")
    plot.tight()
    plot.canvas.draw_idle()
    return ax


def run() -> int:
    from .lcsmith import open_window
    keep = []
    return qt.run_window(lambda: RfCalcWindow(lambda ld: keep.append(open_window(ld))))

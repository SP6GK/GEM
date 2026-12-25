"""'Radiation' tab: far field of an open-board EM run (antennas, spec §8.8, §4.5).

Reads `<out>/em/farfield_P<n>.npz` through gem.em.farfield: polar cuts (xz, yz, board plane) with
the total field and the E_theta / E_phi parts, a 3D gain surface, or directivity / gain /
efficiency over frequency. Needs no design or layout.
"""
from __future__ import annotations

from pathlib import Path

from PySide6 import QtWidgets

from ..em import farfield as FF
from . import qt
from .qt import Combo, Plot, Var, entry

NO_DATA = "no far field - antennas: EMSETUP Ground=board or none, run EM"
VIEWS = ("Polar cuts", "3D pattern", "vs frequency")
QUANTITIES = {"Gain": "gain", "Realized gain": "realized", "Directivity": "directivity"}


class RadiationTab(QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        self.ff: dict[int, FF.FarField] = {}
        self.var_view, self.var_f, self.var_p = Var(VIEWS[0]), Var(""), Var("")
        self.var_q, self.var_floor = Var("Gain"), Var("-30")
        self.cb_f = Combo(self.var_f, (), self.redraw, width=10)
        self.cb_p = Combo(self.var_p, (), self.redraw, width=4)
        bar = qt.box(qt.label("View"), Combo(self.var_view, VIEWS, self.redraw), qt.label("Frequency"), self.cb_f,
                     qt.label("Driven port"), self.cb_p, qt.label("Quantity"),
                     Combo(self.var_q, QUANTITIES, self.redraw), qt.label("Floor [dBi]"),
                     entry(self.var_floor, self.redraw, width=5), margins=(4, 3, 4, 3))
        self.lbl = qt.label("", wrap=True)
        self.lbl.setContentsMargins(6, 0, 6, 2)
        self.plot = Plot(relayout=False)
        self.fig = self.plot.fig
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        for w in (bar, self.lbl):
            lay.addWidget(w)
        lay.addWidget(self.plot, 1)
        self._message(NO_DATA)

    def _message(self, text: str):
        self.plot.message(text)
        self.lbl.setText("")

    @staticmethod
    def _flabel(f: float, pattern) -> str:
        return f"{f / 1e9:g} GHz" + (" *" if any(abs(f - p) < 1 for p in pattern) else "")

    def load(self, em_dir: Path | None) -> bool:
        self.ff = FF.load(em_dir) if em_dir is not None and Path(em_dir).exists() else {}
        if not self.ff:
            self._message(NO_DATA)
            return False
        pl = [f"P{j}" for j in self.ff]
        self.cb_p.set_values(pl)
        if self.var_p.get() not in pl:
            self.var_p.set(pl[0])
        self._freqs()
        self.redraw()
        return True

    def _freqs(self):
        ff = self.current()
        fl = [self._flabel(f, ff.pattern) for f in ff.f]
        self.cb_f.set_values(fl)
        if self.var_f.get() not in fl:
            pat = [x for x in fl if x.endswith("*")]
            self.var_f.set(pat[0] if pat else fl[len(fl) // 2])

    def current(self) -> FF.FarField:
        return self.ff[int(self.var_p.get().lstrip("P"))]

    def selection(self) -> tuple[FF.FarField, float]:
        ff = self.current()
        labels = [self._flabel(f, ff.pattern) for f in ff.f]
        return ff, float(ff.f[labels.index(self.var_f.get())])

    def redraw(self):
        if not self.ff:
            return
        try:
            self._freqs()
            ff, f = self.selection()
            floor = float(self.var_floor.get() or -30)
        except (ValueError, KeyError):
            return
        s = ff.summary(ff.k(f))
        self.lbl.setText((f"{ff.ref} driven, {f / 1e9:g} GHz:  Dmax {s['dmax_dbi']:.2f} dBi at theta "
                                 f"{s['theta_max']:.1f} / phi {s['phi_max']:.1f} deg,  G {s['gain_dbi']:.2f} dBi,  "
                                 f"realized {s['realized_dbi']:.2f} dBi,  efficiency {100 * s['efficiency']:.1f} %,  "
                                 f"F/B {s['front_back_db']:.1f} dB,  HPBW xz {s['hpbw_xz']:.1f} / yz "
                                 f"{s['hpbw_yz']:.1f} deg   (theta from +z = copper side, phi from +x)"))
        self.fig.clf()
        view = self.var_view.get()
        if view == "3D pattern":
            FF.draw_3d(self.fig.add_subplot(111, projection="3d"), ff, f, floor=max(floor, -40))
        elif view == "vs frequency":
            FF.draw_vs_f(self.fig.add_subplot(111), ff)
        else:
            FF.draw_cuts(self.fig, ff, f, QUANTITIES[self.var_q.get()], floor=floor)
            self.fig.tight_layout(rect=(0, 0.05, 1, 0.92))
        self.plot.canvas.draw_idle()

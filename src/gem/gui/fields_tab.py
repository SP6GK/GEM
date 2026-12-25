"""'3D results' tab: EM field maps (surface current, |E| in horizontal planes), spec §8.7.

View 'Peak' shows the phasor magnitude (dB or linear); 'Instantaneous' shows Re{F e^(j wt)} at the phase
of the slider (|Js(t)|, signed Ez(t)), and Play runs it over the RF cycle - computed from the phasors,
so it needs no saved animation.

The data come from an EM run with EMSETUP Fields set (GUI: 'Save EM fields'); the tab reads
`<out>/em/fields.json` and the HDF5 planes through gem.em.fields, so it needs no design or layout.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtWidgets

from ..em import fields as F
from . import qt
from .qt import Combo, Plot, Var, button, entry

NO_DATA = "no field data - tick 'Save EM fields' in the EM settings and run EM"


class FieldsVar:
    """EM panel control for EMSETUP Fields: a checkbox plus a frequency entry, read and written as the
    parameter text ('' = off, 'on' = sweep centre, or frequencies)."""
    OFF = ("", "off", "none", "no", "0", "default")
    ON = ("on", "yes", "1", "centre", "center")

    def __init__(self):
        self.on, self.freqs = Var(False), Var("")

    def get(self) -> str:
        if not self.on.get():
            return ""
        return self.freqs.get().strip() or "on"

    def set(self, text: str) -> None:
        t = (text or "").strip()
        self.on.set(t.lower() not in self.OFF)
        self.freqs.set("" if t.lower() in self.OFF + self.ON else t)


class FieldsTab(QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        self.fs: F.FieldSet | None = None
        self._src = None                     # (key, instant source) cache for the instantaneous view
        self._set_phase = None               # updater of the drawn instantaneous plot
        self.timer = QtCore.QTimer(self, interval=int(1000 / F.ANIM_FPS))      # runs while playing
        self.timer.timeout.connect(self._tick)
        self.var_q, self.var_f, self.var_p = Var(""), Var(""), Var("")
        self.var_scale, self.var_range, self.var_view = Var("dB"), Var("40"), Var("Peak")
        self.var_phase = Var(0.0)
        self.cb_q = Combo(self.var_q, (), self.redraw, width=20)
        self.cb_f = Combo(self.var_f, (), self.redraw, width=8)
        self.cb_p = Combo(self.var_p, (), self.redraw, width=4)
        self.sc_phase = QtWidgets.QSlider(qt.Qt.Horizontal)
        self.sc_phase.setRange(0, 360)
        self.sc_phase.setFixedWidth(130)
        self.sc_phase.valueChanged.connect(self._slider_moved)
        self.btn_play = button("Play", self.toggle_play)
        bar = qt.box(qt.label("Quantity"), self.cb_q, qt.label("Frequency"), self.cb_f, qt.label("Driven port"), self.cb_p,
                     margins=(4, 3, 4, 0))
        bar2 = qt.box(qt.label("View"), Combo(self.var_view, ("Peak", "Instantaneous"), self.redraw), qt.label("Scale"),
                      Combo(self.var_scale, ("dB", "linear"), self.redraw), qt.label("Range [dB]"),
                      entry(self.var_range, self.redraw, width=4), qt.label("ωt"), self.sc_phase, self.btn_play,
                      margins=(4, 3, 4, 3))
        self.plot = Plot()
        self.fig = self.plot.fig
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(bar)
        lay.addWidget(bar2)
        lay.addWidget(self.plot, 1)
        self.plot.message(NO_DATA)

    def load(self, em_dir: Path | None) -> bool:
        """Read the field set of an EM output folder; False (and a hint) when there is none."""
        self.stop()
        self._src = None
        self.fs = F.load(em_dir) if em_dir is not None else None
        if self.fs is None or not self.fs.ports:
            self.fs = None
            self.plot.message(NO_DATA)
            return False
        qs = [F.QUANTITIES[q] for q in F.QUANTITIES if q in self.fs.available(self.fs.ports[0])]
        self.cb_q.set_values(qs)
        if self.var_q.get() not in qs:
            self.var_q.set(qs[0] if qs else "")
        fl = [f"{f / 1e9:g} GHz" for f in self.fs.freqs]
        self.cb_f.set_values(fl)
        if self.var_f.get() not in fl:
            self.var_f.set(fl[0])
        pl = [f"P{j}" for j in self.fs.ports]
        self.cb_p.set_values(pl)
        if self.var_p.get() not in pl:
            self.var_p.set(pl[0])
        self.redraw()
        return True

    def selection(self) -> tuple[str, float, int]:
        q = next(k for k, v in F.QUANTITIES.items() if v == self.var_q.get())
        f = self.fs.freqs[[f"{x / 1e9:g} GHz" for x in self.fs.freqs].index(self.var_f.get())]
        return q, f, int(self.var_p.get().lstrip("P"))

    def instantaneous(self) -> bool:
        return self.var_view.get() == "Instantaneous"

    def redraw(self):
        self._set_phase = None
        if self.fs is None:
            return
        try:
            q, f, p = self.selection()
            rng = float(self.var_range.get() or 40)
        except (ValueError, StopIteration):
            return
        if not self.instantaneous():
            self.stop()
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        try:
            if self.instantaneous():
                key = (q, f, p)
                if self._src is None or self._src[0] != key:
                    self._src = (key, F.instant_source(self.fs, q, p, f))
                _im, self._set_phase = F.draw_instant(ax, self.fs, q, p, f, np.radians(self.var_phase.get()),
                                                      src=self._src[1])
            else:
                F.draw(ax, self.fs, q, p, f, db=self.var_scale.get() == "dB", range_db=rng)
        except (OSError, KeyError) as e:
            self.plot.message(f"cannot read the field data: {e}")
            return
        self.plot.tight()
        self.plot.canvas.draw_idle()

    # ---- instantaneous view: phase slider and playback
    def _slider_moved(self, deg: int):
        if deg != round(self.var_phase.get()):        # moved by the user, not by the playback
            self.set_phase(float(deg))

    def set_phase(self, deg: float):
        self.var_phase.set(deg)
        self.sc_phase.setValue(round(deg))
        if self.fs is None:
            return
        if not self.instantaneous():
            self.var_view.set("Instantaneous")
            self.redraw()
        elif self._set_phase is not None:
            self._set_phase(np.radians(deg))
            self.plot.canvas.draw_idle()

    @property
    def playing(self) -> bool:
        return self.timer.isActive()

    def toggle_play(self):
        if self.playing:
            self.stop()
            return
        if self.fs is None:
            return
        if not self.instantaneous():
            self.var_view.set("Instantaneous")
            self.redraw()
        if self._set_phase is not None:
            self.btn_play.setText("Stop")
            self.timer.start()

    def _tick(self):
        if self._set_phase is None:
            self.stop()
            return
        self.set_phase((self.var_phase.get() + 360.0 / F.ANIM_FRAMES) % 360.0)

    def stop(self):
        self.timer.stop()
        self.btn_play.setText("Play")

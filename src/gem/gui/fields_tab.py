"""'3D results' tab: EM field maps (surface current, |E| in horizontal planes), spec §8.7.

View 'Peak' shows the phasor magnitude (dB or linear); 'Instantaneous' shows Re{F e^(j wt)} at the phase
of the slider (|Js(t)|, signed Ez(t)), and Play runs it over the RF cycle - computed from the phasors,
so it needs no saved animation.

The data come from an EM run with EMSETUP Fields set (GUI: 'Save EM fields'); the tab reads
`<out>/em/fields.json` and the HDF5 planes through gem.em.fields, so it needs no design or layout.
"""
from __future__ import annotations

import tkinter as tk
from pathlib import Path
from tkinter import ttk

import numpy as np

from ..em import fields as F


class FieldsVar:
    """EM panel control for EMSETUP Fields: a checkbox plus a frequency entry, read and written as the
    parameter text ('' = off, 'on' = sweep centre, or frequencies)."""
    OFF = ("", "off", "none", "no", "0", "default")
    ON = ("on", "yes", "1", "centre", "center")

    def __init__(self):
        self.on = tk.BooleanVar(value=False)
        self.freqs = tk.StringVar()

    def get(self) -> str:
        if not self.on.get():
            return ""
        return self.freqs.get().strip() or "on"

    def set(self, text: str) -> None:
        t = (text or "").strip()
        self.on.set(t.lower() not in self.OFF)
        self.freqs.set("" if t.lower() in self.OFF + self.ON else t)


class FieldsTab(ttk.Frame):
    def __init__(self, master):
        super().__init__(master)
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        self.fs: F.FieldSet | None = None
        self._src = None                     # (key, instant source) cache for the instantaneous view
        self._set_phase = None               # updater of the drawn instantaneous plot
        self._after = None                   # Tk timer id while playing
        bar = ttk.Frame(self)
        bar.pack(side="top", fill="x", padx=4, pady=2)
        self.var_q, self.var_f, self.var_p = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.var_scale, self.var_range = tk.StringVar(value="dB"), tk.StringVar(value="40")
        self.cb_q = self._combo(bar, "Quantity", self.var_q, 22)
        self.cb_f = self._combo(bar, "Frequency", self.var_f, 10)
        self.cb_p = self._combo(bar, "Driven port", self.var_p, 6)
        self.var_view = tk.StringVar(value="Peak")
        self._combo(bar, "View", self.var_view, 12, ("Peak", "Instantaneous"))
        self._combo(bar, "Scale", self.var_scale, 7, ("dB", "linear"))
        ttk.Label(bar, text="Range [dB]").pack(side="left", padx=(8, 2))
        e = ttk.Entry(bar, textvariable=self.var_range, width=5)
        e.pack(side="left")
        e.bind("<Return>", lambda _e: self.redraw())
        self.var_phase = tk.DoubleVar(value=0.0)
        ttk.Label(bar, text="wt").pack(side="left", padx=(8, 2))
        self.sc_phase = ttk.Scale(bar, from_=0.0, to=360.0, variable=self.var_phase, length=120,
                                  command=lambda _v: self._phase_moved())
        self.sc_phase.pack(side="left")
        self.btn_play = ttk.Button(bar, text="Play", width=5, command=self.toggle_play)
        self.btn_play.pack(side="left", padx=4)
        self.fig = Figure(figsize=(8, 5), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._message("no field data - tick 'Save EM fields' in the EM settings and run EM")

    def _combo(self, bar, label, var, width, values=()):
        ttk.Label(bar, text=label).pack(side="left", padx=(8, 2))
        cb = ttk.Combobox(bar, textvariable=var, values=values, state="readonly", width=width)
        cb.pack(side="left")
        cb.bind("<<ComboboxSelected>>", lambda _e: self.redraw())
        return cb

    def _message(self, text: str):
        self.fig.clf()
        ax = self.fig.add_subplot(111)
        ax.set_axis_off()
        ax.text(0.5, 0.5, text, ha="center", va="center", color="gray")
        self.canvas.draw_idle()

    def load(self, em_dir: Path | None) -> bool:
        """Read the field set of an EM output folder; False (and a hint) when there is none."""
        self.stop()
        self._src = None
        self.fs = F.load(em_dir) if em_dir is not None else None
        if self.fs is None or not self.fs.ports:
            self.fs = None
            self._message("no field data - tick 'Save EM fields' in the EM settings and run EM")
            return False
        qs = [F.QUANTITIES[q] for q in F.QUANTITIES if q in self.fs.available(self.fs.ports[0])]
        self.cb_q.configure(values=qs)
        if self.var_q.get() not in qs:
            self.var_q.set(qs[0] if qs else "")
        fl = [f"{f / 1e9:g} GHz" for f in self.fs.freqs]
        self.cb_f.configure(values=fl)
        if self.var_f.get() not in fl:
            self.var_f.set(fl[0])
        pl = [f"P{j}" for j in self.fs.ports]
        self.cb_p.configure(values=pl)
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
        self.fig.clf()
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
            self._message(f"cannot read the field data: {e}")
            return
        self.fig.tight_layout()
        self.canvas.draw_idle()

    # ---- instantaneous view: phase slider and playback
    def _phase_moved(self):
        if self.fs is None:
            return
        if not self.instantaneous():
            self.var_view.set("Instantaneous")
            self.redraw()
        elif self._set_phase is not None:
            self._set_phase(np.radians(self.var_phase.get()))
            self.canvas.draw_idle()

    def toggle_play(self):
        if self._after is not None:
            self.stop()
            return
        if self.fs is None:
            return
        if not self.instantaneous():
            self.var_view.set("Instantaneous")
            self.redraw()
        self.btn_play.configure(text="Stop")
        self._tick()

    def _tick(self):
        if self._set_phase is None:
            self.stop()
            return
        self.var_phase.set((self.var_phase.get() + 360.0 / F.ANIM_FRAMES) % 360.0)
        self._set_phase(np.radians(self.var_phase.get()))
        self.canvas.draw_idle()
        self._after = self.after(int(1000 / F.ANIM_FPS), self._tick)

    def stop(self):
        if self._after is not None:
            self.after_cancel(self._after)
            self._after = None
        self.btn_play.configure(text="Play")

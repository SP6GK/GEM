"""'Radiation' tab: far field of an open-board EM run (antennas, spec §8.8, §4.5).

Reads `<out>/em/farfield_P<n>.npz` through gem.em.farfield: polar cuts (xz, yz, board plane) with
the total field and the E_theta / E_phi parts, a 3D gain surface, or directivity / gain /
efficiency over frequency. Needs no design or layout.
"""
from __future__ import annotations

import tkinter as tk
from pathlib import Path
from tkinter import ttk

from ..em import farfield as FF

VIEWS = ("Polar cuts", "3D pattern", "vs frequency")
QUANTITIES = {"Gain": "gain", "Realized gain": "realized", "Directivity": "directivity"}


class RadiationTab(ttk.Frame):
    def __init__(self, master):
        super().__init__(master)
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        self.ff: dict[int, FF.FarField] = {}
        bar = ttk.Frame(self)
        bar.pack(side="top", fill="x", padx=4, pady=2)
        self.var_view, self.var_f, self.var_p = tk.StringVar(value=VIEWS[0]), tk.StringVar(), tk.StringVar()
        self.var_q, self.var_floor = tk.StringVar(value="Gain"), tk.StringVar(value="-30")
        self.cb_view = self._combo(bar, "View", self.var_view, 12, VIEWS)
        self.cb_f = self._combo(bar, "Frequency", self.var_f, 11)
        self.cb_p = self._combo(bar, "Driven port", self.var_p, 6)
        self._combo(bar, "Quantity", self.var_q, 13, tuple(QUANTITIES))
        ttk.Label(bar, text="Floor [dBi]").pack(side="left", padx=(8, 2))
        e = ttk.Entry(bar, textvariable=self.var_floor, width=5)
        e.pack(side="left")
        e.bind("<Return>", lambda _e: self.redraw())
        self.lbl = ttk.Label(self, text="", foreground="gray25", font="TkFixedFont", justify="left")
        self.lbl.pack(side="top", fill="x", padx=6)
        self.fig = Figure(figsize=(9, 5), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._message("no far field - antennas: EMSETUP Ground=board or none, run EM")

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
        self.lbl.configure(text="")
        self.canvas.draw_idle()

    @staticmethod
    def _flabel(f: float, pattern) -> str:
        return f"{f / 1e9:g} GHz" + (" *" if any(abs(f - p) < 1 for p in pattern) else "")

    def load(self, em_dir: Path | None) -> bool:
        self.ff = FF.load(em_dir) if em_dir is not None and Path(em_dir).exists() else {}
        if not self.ff:
            self._message("no far field - antennas: EMSETUP Ground=board or none, run EM")
            return False
        pl = [f"P{j}" for j in self.ff]
        self.cb_p.configure(values=pl)
        if self.var_p.get() not in pl:
            self.var_p.set(pl[0])
        self._freqs()
        self.redraw()
        return True

    def _freqs(self):
        ff = self.current()
        fl = [self._flabel(f, ff.pattern) for f in ff.f]
        self.cb_f.configure(values=fl)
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
        self.lbl.configure(text=(f"{ff.ref} driven, {f / 1e9:g} GHz:  Dmax {s['dmax_dbi']:.2f} dBi at theta "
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
        self.canvas.draw_idle()

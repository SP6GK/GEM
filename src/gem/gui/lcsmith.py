"""LC matching on a live Smith chart (spec §20.2). Add a series or shunt L or C, then move the cursor over the chart: the
value of the new part follows it, with the circuit and S11 / S21 updated at once. A click fixes the value."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from ..synth import lcsmith as S
from ..synth import rfcalc as R
from ..trace_colors import trace_color
from ..units import Kind, UnitError, to_si
from . import qt
from .circuit_view import CircuitView, Item
from .qt import Combo, Group, Plot, TextBox, Var, button, check, entry
from .smith import draw_grid

PARTS = (("series", "L"), ("series", "C"), ("shunt", "L"), ("shunt", "C"))
HOW_TEXT = {"series": "Series", "shunt": "Parallel"}
SNAP = 0.045                                   # catch radius on the chart
IDLE = ("Add a part, then move the cursor over the chart. Click a part in the circuit, or drag a point of the path, "
        "to change its value.")
LIVE = "Move the cursor to set {}. Left click: keep the value. Right click or Esc: cancel."


class Layer:
    """Curves drawn over a cached background, so that they can follow the mouse (a full redraw takes ~30 ms per figure)."""

    def __init__(self, plot: Plot):
        self.canvas, self.artists, self.back = plot.canvas, [], None
        self.canvas.mpl_connect("draw_event", self._drawn)

    def set(self, artists):
        for a in artists:
            a.set_animated(True)
        self.artists, self.back = list(artists), None

    def _drawn(self, _e):
        self.back = self.canvas.copy_from_bbox(self.canvas.figure.bbox)
        self._paint()

    def _paint(self):
        for a in self.artists:
            self.canvas.figure.draw_artist(a)

    def update(self):
        if self.back is None:
            self.canvas.draw_idle()
            return
        self.canvas.restore_region(self.back)
        self._paint()
        self.canvas.blit(self.canvas.figure.bbox)


class LcSmithWindow(QtWidgets.QWidget):
    TITLE = "LC match on the Smith chart"

    def __init__(self, ladder: S.Ladder | None = None):
        qt.application()
        super().__init__()
        self.setWindowTitle(f"GEM — {self.TITLE}")
        self.resize(1480, 920)
        self.ld = ladder or S.Ladder(10 - 20j, 50 + 0j, 1e9)
        self.live: int | None = None           # part that follows the cursor
        self.drag = False
        self.before: list | None = None        # parts before the live edit
        self.undo_stack: list[list] = []
        z = lambda v: R.fmt_z(v, 6).replace(" Ω", "").replace(" ", "")                                # noqa: E731
        f0 = self.ld.f0
        self.v = {k: Var(d) for k, d in (
            ("zs", z(self.ld.z_start)), ("zt", z(self.ld.target)), ("f0", f"{f0 / 1e6:.6g}MHz"), ("z0", f"{self.ld.z0:g}"),
            ("f1", f"{0.5 * f0 / 1e6:.6g}MHz"), ("f2", f"{1.5 * f0 / 1e6:.6g}MHz"), ("ql", ""), ("qc", ""), ("series", "exact"))}
        self.v_conj, self.v_snap, self.v_y = Var(False), Var(True), Var(True)
        self.smith = Plot(toolbar=False, relayout=False)
        self.resp = Plot(toolbar=False)
        self.smith_layer, self.resp_layer = Layer(self.smith), Layer(self.resp)
        self.circ = CircuitView(200)
        self.circ.picked.connect(self.edit_part)
        self.circ.clickable = True
        self.hint = qt.label(IDLE, wrap=True)
        self.txt = TextBox(lines=6)
        self._build()
        c = self.smith.canvas
        c.setFocusPolicy(Qt.StrongFocus)
        c.mpl_connect("motion_notify_event", self._moved)
        c.mpl_connect("button_press_event", self._pressed)
        c.mpl_connect("button_release_event", self._released)
        c.mpl_connect("resize_event", lambda e: self._fit())
        self._target_pos = None
        self._timer = QtCore.QTimer(self, singleShot=True, interval=12)        # joins fast mouse moves
        self._timer.timeout.connect(self._follow)
        for k in self.v:
            if k != "series":
                self.v[k].trace(self.inputs_changed)
        for x in (self.v_conj, self.v_y):
            x.trace(self.inputs_changed)
        for key, fn in (("Escape", self.cancel), ("Ctrl+Z", self.undo)):
            QtGui.QShortcut(QtGui.QKeySequence(key), self, activated=fn)
        self.inputs_changed()

    # ---- window
    def _build(self):
        v = self.v
        a = Group("Impedances")
        a.row("Port impedance [Ω]", entry(v["zs"]), "start, e.g. 10-j20")
        self.lbl_file = qt.label("", muted=True, wrap=True)
        self.b_file = button("From a .s1p file…", self.pick_file)
        self.b_const = button("Use the value", self.drop_file)
        a.wide(qt.box(self.b_file, self.b_const))
        a.wide(self.lbl_file)
        a.row("Match to [Ω]", entry(v["zt"]), "target")
        a.wide(check("The target is a source or load: match to its conjugate", self.v_conj))
        a.row("Frequency", entry(v["f0"]))
        a.row("Chart Z0 [Ω]", entry(v["z0"]), "centre")
        b = Group("Add a part (next to the last one)")
        g = QtWidgets.QGridLayout()
        g.setContentsMargins(0, 0, 0, 0)
        for k, (how, kind) in enumerate(PARTS):
            g.addWidget(button(f"{HOW_TEXT[how]} {kind}", lambda how=how, kind=kind: self.add(how, kind), accent=True), k // 2, k % 2)
        h = QtWidgets.QWidget()
        h.setLayout(g)
        b.wide(h)
        b.wide(check("Snap to the circles of the target", self.v_snap))
        b.row("Values", Combo(v["series"], ("exact", "E12", "E24")), "preferred values")
        self.parts_grid = QtWidgets.QGridLayout()
        self.parts_grid.setContentsMargins(0, 0, 0, 0)
        p = Group("Parts (from the port to the target)")
        h = QtWidgets.QWidget()
        h.setLayout(self.parts_grid)
        p.wide(h)
        p.wide(qt.box(button("Undo", self.undo), button("Remove last", self.remove_last), button("Clear", self.clear)))
        o = Group("Losses and plot")
        o.row("Q of inductors", entry(v["ql"]), "blank: lossless")
        o.row("Q of capacitors", entry(v["qc"]), "blank: lossless")
        o.row("Plot from", entry(v["f1"]))
        o.row("to", entry(v["f2"]))
        o.wide(check("Admittance circles", self.v_y))
        o.wide(qt.box(button("Copy report", lambda: QtWidgets.QApplication.clipboard().setText(self.ld.report())),
                      button("Export KiCad schematic…", self.export)))
        plots = qt.splitter(self.smith, self.resp, sizes=(560, 480), stretch=(1, 1))
        lower = qt.splitter(self.circ, self.txt, sizes=(640, 400), stretch=(3, 2))
        right = qt.box(self.hint, qt.splitter(plots, lower, vertical=True, sizes=(620, 220), stretch=(1, 0)), vertical=True, stretch=False)
        right.layout().setStretch(1, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(qt.splitter(qt.scroll_panel(a, b, p, o, width=390), right, sizes=(400, 1080), stretch=(0, 1)))

    # ---- inputs
    def inputs_changed(self):
        v, ld = {k: x.get() for k, x in self.v.items()}, self.ld
        try:
            zs, zt = R.parse_z(v["zs"]), R.parse_z(v["zt"])
            f0, f1, f2 = (to_si(v[k], Kind.FREQ) for k in ("f0", "f1", "f2"))
            z0 = R.num(v["z0"])
            ql, qc = (R.num(v[k]) if v[k].strip() else math.inf for k in ("ql", "qc"))
            if zs.real <= 0 or zt.real <= 0:
                raise R.CalcError("port and target impedance need a positive real part")
            if min(z0, f0, f1, ql, qc) <= 0 or f2 <= f1:
                raise R.CalcError("frequencies, Z0 and Q must be positive, and the plot must end above its start")
            if ld.load is not None and not ld.load.f[0] <= f0 <= ld.load.f[-1]:
                raise R.CalcError(f"{ld.load.name} covers {R.eng(ld.load.f[0], 'Hz')} to {R.eng(ld.load.f[-1], 'Hz')}")
        except (R.CalcError, UnitError, ValueError) as e:
            self.hint.setText(str(e))
            qt.recolor(self.hint, "error")
            return
        ld.z_start, ld.target = zs, zt.conjugate() if self.v_conj.get() else zt
        ld.f0, ld.z0, ld.ql, ld.qc, self.f_range = f0, z0, ql, qc, (f1, f2)
        self.b_const.setVisible(ld.load is not None)
        self.lbl_file.setVisible(ld.load is not None)
        if ld.load is not None:
            self.lbl_file.setText(f"{ld.load.name}: {R.fmt_z(ld.start())} at {R.eng(f0, 'Hz')}")
        self._draw_base()
        self._rows()
        self.refresh()

    def pick_file(self):
        p = qt.open_file(self, "Impedance from S-parameters (port 1)", "", "Touchstone (*.s1p *.s2p);;All files (*)")
        if p:
            self.load_file(p)

    def load_file(self, path):
        try:
            self.ld.load = S.load_file(path)
        except ValueError as e:
            qt.error(self, self.TITLE, str(e))
            return
        f = self.ld.load.f
        if not f[0] <= self.ld.f0 <= f[-1]:
            self.v["f0"].set(f"{(f[0] + f[-1]) / 2e6:.6g}MHz")
        self.v["f1"].set(f"{max(f[0], 0.5 * self.ld.f0) / 1e6:.6g}MHz")
        self.v["f2"].set(f"{min(f[-1], 1.5 * self.ld.f0) / 1e6:.6g}MHz")
        self.inputs_changed()

    def drop_file(self):
        self.ld.load = None
        self.inputs_changed()

    # ---- parts
    def _begin(self):
        self.before = list(self.ld.parts)

    def _commit(self):
        if self.before is not None and self.before != self.ld.parts:
            self.undo_stack.append(self.before)
        self.before, self.live, self.drag = None, None, False
        self._rows()
        self.refresh()

    def add(self, how: str, kind: str):
        """New part; it follows the cursor until a click."""
        if self.live is not None:
            self._commit()
        self._begin()
        self.live = self.ld.add(how, kind)
        self._rows()
        self.refresh()
        self.smith.canvas.setFocus()

    def edit_part(self, k: int):
        """Let an existing part follow the cursor (k counts as in the drawing: from the port)."""
        if self.live is not None:
            self._commit()
        self._begin()
        self.live = k
        self.refresh()

    def cancel(self):
        if self.live is not None:
            self.ld.parts = self.before
            self.before, self.live, self.drag = None, None, False
            self._rows()
            self.refresh()

    def undo(self):
        if self.live is not None:
            self.cancel()
        elif self.undo_stack:
            self.ld.parts = self.undo_stack.pop()
            self._rows()
            self.refresh()

    def _change(self, parts):
        self.cancel()
        self._begin()
        self.ld.parts = parts
        self._commit()

    def remove(self, k: int):
        self.cancel()
        self._change([p for i, p in enumerate(self.ld.parts) if i != k])

    def remove_last(self):
        self.cancel()
        if self.ld.parts:
            self._change(self.ld.parts[:-1])

    def clear(self):
        self._change([])

    def set_text(self, k: int, e: QtWidgets.QLineEdit):
        """Value typed into the list, e.g. 3.3n or 3.3nH."""
        try:
            val = R.num(e.text())
            if val <= 0:
                raise R.CalcError("the value must be positive")
        except R.CalcError as err:
            self.hint.setText(str(err))
            qt.recolor(self.hint, "error")
            return
        p = self.ld.parts[k]
        if self._value(p) != e.text():
            self._change([R.Part(p.how, p.kind, val) if i == k else q for i, q in enumerate(self.ld.parts)])

    @staticmethod
    def _value(p: R.Part) -> str:
        return R.eng(p.value, "H" if p.kind == "L" else "F", 3)

    def _rows(self):
        g = self.parts_grid
        while g.count():
            w = g.takeAt(0).widget()
            w.hide()
            w.deleteLater()
        self.rows = []
        if not self.ld.parts:
            g.addWidget(qt.label("none yet", muted=True), 0, 0)
        for k, (nm, p) in enumerate(zip(self.ld.names(), self.ld.parts)):
            e = QtWidgets.QLineEdit(self._value(p))
            e.editingFinished.connect(lambda k=k, e=e: self.set_text(k, e))
            self.rows.append(e)
            for c, w in enumerate((qt.label(nm), qt.label(HOW_TEXT[p.how].lower(), muted=True), e,
                                   button("Move", lambda k=k: self.edit_part(k), tip="let the value follow the cursor"),
                                   button("×", lambda k=k: self.remove(k), width=26, tip="remove"))):
                g.addWidget(w, k, c)
            g.setColumnStretch(2, 1)

    # ---- mouse on the chart
    def _gamma_of(self, e) -> complex | None:
        if e.x is None or self.ax is None:
            return None
        x, y = self.ax.transData.inverted().transform((e.x, e.y))
        return complex(x, y)

    def _moved(self, e):
        if self.live is None:
            return
        self._target_pos = self._gamma_of(e)
        if not self._timer.isActive():
            self._timer.start()

    def _follow(self):
        if self.live is None or self._target_pos is None:
            return
        v = self.ld.value_at(self.live, self._target_pos, SNAP if self.v_snap.get() else 0.0)
        self.ld.set_value(self.live, v, self.v["series"].get())
        self.rows[self.live].setText(self._value(self.ld.parts[self.live]))
        self.refresh()

    def _pressed(self, e):
        if e.button == 3:
            self.cancel()
        elif e.button == 1 and self.live is not None:
            self._target_pos = self._gamma_of(e)
            self._follow()
            self._commit()
        elif e.button == 1 and self.ld.parts:            # drag a point of the path
            g = self._gamma_of(e)
            d = [abs(self.ld.gamma(z) - g) for z in self.ld.nodes()[1:]]
            k = int(np.argmin(d))
            if d[k] < 0.05:
                self.edit_part(k)
                self.drag = True

    def _released(self, _e):
        if self.drag:
            self._follow()
            self._commit()

    # ---- drawing
    def _fit(self):
        """Chart as large as possible (equal axes)."""
        self.smith.fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)

    def _draw_base(self):
        """Grid, target and its circles; redrawn only when an input changes."""
        fig, ld = self.smith.fig, self.ld
        fig.clear()
        ax = self.ax = fig.add_subplot(111)
        draw_grid(ax, "#3f464c", "#7a828a")
        t = np.linspace(0, 2 * np.pi, 361)
        if self.v_y.get():
            for g in (0.2, 0.5, 1, 2, 5):
                c, r = g / (1 + g), 1 / (1 + g)
                ax.plot(-c + r * np.cos(t), r * np.sin(t), color="#2d3b44", lw=0.6, zorder=0)
        for r0, sg in ((ld.target.real / ld.z0, 1), ((1 / ld.target).real * ld.z0, -1)):
            c, r = sg * r0 / (1 + r0), 1 / (1 + r0)
            ax.plot(c + r * np.cos(t), r * np.sin(t), color=qt.LEVELS["ok"], lw=0.9, ls="--", alpha=0.7)
        g = ld.gamma(ld.target)
        self.star, = ax.plot([g.real], [g.imag], marker="*", ms=15, color=qt.LEVELS["ok"], mec="black", mew=0.5, zorder=8)
        self.ln_paths, self.ln_sweep = [], ax.plot([], [], color=qt.ACCENT, lw=0.9, alpha=0.5)[0]
        self.ln_load = ax.plot([], [], color=trace_color(0, 0), lw=1.0, alpha=0.8)[0]
        self.pts = ax.plot([], [], "o", ms=7, color=qt.TEXT, mec=qt.PLOT, zorder=6)[0]
        self.start_pt = ax.plot([], [], "s", ms=8, color=trace_color(0, 0), mec=qt.PLOT, zorder=7)[0]
        self.note = ax.annotate("", (0, 0), xytext=(12, 12), textcoords="offset points", fontsize=10, color="white", zorder=9,
                                bbox=dict(boxstyle="round,pad=0.3", fc="#2b1a10", ec=qt.ACCENT))
        self._fit()
        self.resp_ax = None
        self._layers()
        self.smith.canvas.draw_idle()

    def _layers(self):
        self.smith_layer.set([self.ln_sweep, self.ln_load, *self.ln_paths, self.pts, self.start_pt, self.star, self.note])

    def refresh(self):
        """Everything that depends on the part values."""
        ld, n = self.ld, len(self.ld.parts)
        for k in range(len(self.ln_paths), n):
            self.ln_paths.append(self.ax.plot([], [], lw=2.4, zorder=5)[0])
            self._layers()
            self.smith.canvas.draw_idle()
        for k, ln in enumerate(self.ln_paths):
            g = ld.path(k) if k < n else np.array([])
            ln.set_data(np.real(g), np.imag(g))
            ln.set_color(qt.ACCENT if k == self.live else "#d9dee2")
        g = ld.gamma(np.array(ld.nodes()))
        self.start_pt.set_data([g[0].real], [g[0].imag])
        self.pts.set_data(g[1:].real, g[1:].imag)
        self.note.set_visible(self.live is not None)
        if self.live is not None:
            _, z = ld.sweep(self.live, 301)
            s = ld.gamma(z)
            self.ln_sweep.set_data(s.real, s.imag)
            p, q = ld.parts[self.live], g[self.live + 1]
            self.note.xy = (q.real, q.imag)
            self.note.set_text(f"{ld.names()[self.live]} = {self._value(p)}")
            self.note.set_position((-12 if q.real > 0.35 else 12, 12))
            self.note.set_ha("right" if q.real > 0.35 else "left")
        else:
            self.ln_sweep.set_data([], [])
        f = np.linspace(*self.f_range, 401)
        if ld.load is not None:
            f = np.linspace(max(self.f_range[0], ld.load.f[0]), min(self.f_range[1], ld.load.f[-1]), 401)
        zin = ld.gamma(ld.z_in(f))
        self.ln_load.set_data(zin.real, zin.imag)
        s11, s21 = ld.response(f)
        if self.resp_ax is None:
            from .rfcalc import draw_response
            self.resp_ax = draw_response(self.resp, f, s11, s21, ld.f0)
            self.resp_layer.set(self.resp_ax.lines[:2])
        else:
            sc = 1e9 if f[-1] >= 2e9 else 1e6
            for ln, s in zip(self.resp_ax.lines, (s11, s21)):
                ln.set_data(f / sc, 20 * np.log10(np.maximum(np.abs(s), 1e-6)))
            self.resp_layer.update()
        self.smith_layer.update()
        it = [Item(p.how, p.kind, nm, self._value(p)) for nm, p in zip(ld.names(), ld.parts)]
        self.circ.show_ladder(f"port\n{R.fmt_z(ld.start())}", f"target\n{R.fmt_z(ld.target)}", it, self.live)
        bw = S.bandwidth(f, s11, ld.f0)
        self.txt.set(ld.report() + (f"\nreturn loss > 10 dB from {R.eng(bw[0], 'Hz')} to {R.eng(bw[1], 'Hz')}" if bw else ""))
        qt.recolor(self.hint)
        self.hint.setText(LIVE.format(ld.names()[self.live]) if self.live is not None else IDLE)

    # ---- export
    def export(self):
        p = qt.save_file(self, "Export KiCad schematic", "lc_match.kicad_sch", "KiCad schematic (*.kicad_sch)", ".kicad_sch")
        if p:
            self.export_to(Path(p))

    def export_to(self, p: Path) -> Path | None:
        """Schematic in a folder of its own, as the other tools do."""
        try:
            out = S.export(self.ld, p.parent / p.stem, p.stem, *self.f_range)
        except (ValueError, OSError) as e:
            qt.error(self, self.TITLE, str(e))
            return None
        qt.info(self, self.TITLE, f"written: {out}")
        return out


def open_window(ladder: S.Ladder | None = None) -> LcSmithWindow:
    w = LcSmithWindow(ladder)
    w.show()
    w.raise_()
    return w


def run() -> int:
    return qt.run_window(LcSmithWindow)

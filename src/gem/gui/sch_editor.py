"""Schematic editor window (spec §21.3, §21.4): list of parts, drawing surface, one field per parameter, tuning sliders,
live response and live layout. Reads and writes KiCad schematics (gem.schematic)."""
from __future__ import annotations

import shutil
import subprocess
import textwrap
import time
from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from .. import host
from ..results import parse_traces, traces
from ..schematic import Document, EditError
from ..schematic import palette as P
from ..schematic.netlist import design as build_design
from ..trace_colors import trace_color
from ..units import Kind, fmt
from . import qt
from .live import LiveResult, LiveSim
from .qt import Combo, Group, Layer, Plot, Var, button
from .sch_canvas import SchCanvas, thumbnail

SCH_FILTER = "KiCad schematic (*.kicad_sch)"
HELP = """Click a value next to a part to edit it (Tab: next value, arrow keys: step).
Ctrl + wheel over a value tunes it.

Parts: pick one in the list, then click in the drawing.
Click a pin: start a wire
W wire   P ground   L net label   T text
R rotate   X / Y mirror   M move   Del delete
Ctrl+C / V / D copy, paste, duplicate
Ctrl+Z / Ctrl+Y undo, redo   Home fit
Wheel zoom, middle button pan"""
KIND_ROLE = Qt.UserRole


class PartList(QtWidgets.QWidget):
    """Element types by category, with a search field."""
    picked = QtCore.Signal(str)

    def __init__(self):
        super().__init__()
        self.find = QtWidgets.QLineEdit()
        self.find.setPlaceholderText("search parts")
        self.find.setClearButtonEnabled(True)
        self.find.textChanged.connect(self._filter)
        self.find.returnPressed.connect(self._first)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QtCore.QSize(54, 26))
        self.tree.setIndentation(12)
        self.tree.setStyleSheet("QTreeWidget { border: none; }")
        cache: dict = {}
        ratio = self.devicePixelRatioF()
        for title, kinds in P.categories():
            top = QtWidgets.QTreeWidgetItem(self.tree, [title])
            top.setFlags(Qt.ItemIsEnabled)
            many = None
            for k in kinds:
                parent = top
                if k.startswith("MCLIN") and k[5:].isdigit() and int(k[5:]) > 4:      # 5..24 lines: one level down
                    if many is None:
                        many = QtWidgets.QTreeWidgetItem(top, ["5 to 24 lines"])
                        many.setFlags(Qt.ItemIsEnabled)
                    parent = many
                it = QtWidgets.QTreeWidgetItem(parent, [k])
                it.setData(0, KIND_ROLE, k)
                it.setToolTip(0, P.describe(k))
                it.setIcon(0, QtGui.QIcon(thumbnail(k, cache, ratio=ratio)))
        self._collapse()
        self.tree.itemClicked.connect(self._click)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.find)
        lay.addWidget(self.tree, 1)

    def _items(self):
        it = QtWidgets.QTreeWidgetItemIterator(self.tree)
        while it.value():
            yield it.value()
            it += 1

    def _collapse(self):
        self.tree.collapseAll()
        for i in range(self.tree.topLevelItemCount()):
            if self.tree.topLevelItem(i).text(0) in ("Microstrip", "Ports and ground"):
                self.tree.topLevelItem(i).setExpanded(True)

    def _filter(self, text: str):
        hits = set(P.search(text)) if text.strip() else None
        for it in self._items():
            k = it.data(0, KIND_ROLE)
            if k:
                it.setHidden(hits is not None and k not in hits)
        for it in reversed(list(self._items())):
            if not it.data(0, KIND_ROLE):
                it.setHidden(all(it.child(i).isHidden() for i in range(it.childCount())))
        self.tree.expandAll() if hits is not None else self._collapse()

    def _click(self, it, _col):
        k = it.data(0, KIND_ROLE)
        if k:
            self.picked.emit(k)
        else:
            it.setExpanded(not it.isExpanded())

    def _first(self):
        k = next((it.data(0, KIND_ROLE) for it in self._items() if it.data(0, KIND_ROLE) and not it.isHidden()), None)
        if k:
            self.picked.emit(k)


class Properties(Group):
    """One field per parameter of the selected parts."""

    def __init__(self, editor: "SchEditor"):
        super().__init__("Properties")
        self.ed, self.key, self.fields = editor, None, {}

    def show_selection(self):
        syms = [s for s in self.ed.canvas.selected() if not s.is_power]
        key = tuple(s.uuid for s in syms), tuple(s.type for s in syms)
        if key != self.key:
            self.key = key
            self._build(syms)
        self._fill(syms)

    def _build(self, syms):
        self.clear()
        self.n, self.fields, self.info = 0, {}, None
        kinds = {s.type for s in syms}
        if len(kinds) != 1 or syms[0].cls is None:
            self.setTitle("Properties")
            self.wide(qt.label(HELP if not syms else f"{syms[0].lib_id}: not a GEM element" if len(syms) == 1 else
                               f"{len(syms)} parts of different types", muted=True, wrap=True))
            return
        cls = syms[0].cls
        self.setTitle(f"{syms[0].ref if len(syms) == 1 else f'{len(syms)} x'} {cls.name}")
        self.wide(qt.label(cls.description, muted=True, wrap=True))
        if len(syms) == 1:
            self._field("Reference", "Reference", None)
        if cls.name in ("R", "L", "C"):
            self._field("_value", "Value", None, True)
        for p in cls.params:
            self._field(p.name, p.name, p, p.kind not in (Kind.STRING, Kind.INT))
        self.info = self.wide(qt.label("", muted=True, wrap=True))
        self.bad = self.wide(qt.label("", wrap=True))
        qt.recolor(self.bad, "error")

    def _field(self, name: str, text: str, p, tune: bool = False):
        choices = list(p.choices) if p is not None and p.choices else \
            [s.ref for s in self.ed.doc.symbols if s.type in ("MSUB", "MSUBW", "STACKUP")] if name == "Subst" else None
        if choices:
            w = QtWidgets.QComboBox()
            w.setEditable(True)
            w.addItems(choices)
            w.setMinimumWidth(84)
            w.wheelEvent = lambda e: e.ignore()
            w.activated.connect(lambda _i, n=name: self._commit(n))
            line = w.lineEdit()
        else:
            w = line = QtWidgets.QLineEdit()
        line.editingFinished.connect(lambda n=name: self._commit(n))
        tip = (p.doc if p is not None else "") or text
        w.setToolTip(tip)
        lab = qt.label(text)
        lab.setToolTip(tip)
        self.grid.addWidget(lab, self.n, 0)
        self.grid.addWidget(w, self.n, 1, 1, 1 if tune else 2)
        if tune:
            b = button("Tune", lambda n=name: self.ed.tuning.add(n), tip="slider for this value", width=48)
            self.grid.addWidget(b, self.n, 2)
        self.n += 1
        self.fields[name] = (line, p)

    def _fill(self, syms):
        for name, (w, p) in self.fields.items():
            texts = {s.ref if name == "Reference" else s.params().get(name, "") for s in syms}
            t = texts.pop() if len(texts) == 1 else None
            default = "required" if p is not None and p.required else f"{fmt(p.default, p.kind)}" if p is not None and p.default not in (None, "") else ""
            w.setPlaceholderText("(different)" if t is None else default)
            if not w.hasFocus() or not w.isModified():
                if w.text() != (t or ""):
                    w.setText(t or "")
                    w.setCursorPosition(0)
                w.setModified(False)
        if getattr(self, "info", None) is not None:
            self.bad.setText("\n".join(f"{s.ref}: {e}" for s in syms if (e := s.error())))
            self.bad.setVisible(bool(self.bad.text()))
            d = self.ed.design
            el = next((e for e in d.elements if e.ref == syms[0].ref), None) if d is not None and len(syms) == 1 else None
            self.info.setText(P.line_info(el, d) if el is not None else "")
            self.info.setVisible(bool(self.info.text()))

    def _commit(self, name: str):
        w = self.fields[name][0] if name in self.fields else None
        if w is None:
            return
        text = w.text().strip()
        w.setModified(False)
        syms = [s for s in self.ed.canvas.selected() if s.cls is not None]
        todo = [s for s in syms if (s.ref if name == "Reference" else s.params().get(name, "")) != text]
        if not todo or not text and (len(syms) > 1 and w.placeholderText() == "(different)" or name in ("Reference", "_value")):
            self._fill(syms)
            return
        mine = self.ed.doc.begin(f"{todo[0].ref} {name}" if len(todo) == 1 else f"{name} of {len(todo)} parts")
        try:
            for s in todo:
                self.ed.doc.set_ref(s, text) if name == "Reference" else self.ed.doc.set_param(s, name, text)
        except EditError as e:
            self.ed.say(str(e), "error")
        self.ed.doc.commit(mine)
        self.ed.canvas._done()

    def focus_first(self):
        names = [n for n in self.fields if n != "Reference"]
        if names:
            w = self.fields[names[0]][0]
            w.setFocus()
            w.selectAll()


class Tuning(Group):
    """Sliders that change values while the response follows. Parts that were selected together share a slider."""
    STEPS = 400

    def __init__(self, editor: "SchEditor"):
        super().__init__("Tuning")
        self.ed, self.rows = editor, []                     # {uids, name, range, slider, label}
        self.span = Var("20")
        self.start: dict[tuple[str, str], str] = {}
        self._build()

    def _build(self):
        self.clear()
        self.n = 0
        if not self.rows:
            self.wide(qt.label("Press Tune next to a value to get a slider for it. Parts selected together share one slider.",
                               muted=True, wrap=True))
            return
        for r in self.rows:
            r["slider"] = sl = QtWidgets.QSlider(Qt.Horizontal)
            sl.setRange(0, self.STEPS)
            sl.setMinimumWidth(90)
            r["label"] = qt.label("")
            r["label"].setMinimumWidth(70)
            sl.sliderPressed.connect(lambda r=r: self.ed.doc.begin(f"tune {self._title(r)}"))
            sl.sliderReleased.connect(self._released)
            sl.valueChanged.connect(lambda v, r=r: self._moved(r, v))
            self.grid.addWidget(qt.label(self._title(r)), self.n, 0)
            self.grid.addWidget(sl, self.n, 1)
            self.grid.addWidget(qt.box(r["label"], button("✕", lambda r=r: self.remove(r), width=24), stretch=False), self.n, 2)
            self.n += 1
        self.wide(qt.box(qt.label("Range ±%", muted=True), Combo(self.span, ("5", "10", "20", "50"), self._new_span), None,
                         button("Reset values", self.reset, tip="back to the values at the start of the tuning"), stretch=False))
        self.refresh()

    def _syms(self, r) -> list:
        return [s for u in r["uids"] if (s := self.ed.doc.symbol(u)) is not None and s.cls is not None]

    def _title(self, r) -> str:
        refs = [s.ref for s in self._syms(r)]
        return f"{', '.join(refs[:2])}{' …' if len(refs) > 2 else ''}{'' if r['name'] == '_value' else ' ' + r['name']}"

    def _text(self, s, name: str) -> str | None:
        """Value as written, or the default of the parameter."""
        p = s.cls.param(name)
        return s.params().get(name) or (fmt(p.default, p.kind).replace(" ", "") if p is not None and p.default is not None else None)

    def add(self, name: str):
        syms = [s for s in self.ed.canvas.selected() if s.cls and P.split_value(self._text(s, name) or "") is not None]
        uids = [s.uuid for s in syms]
        if not syms or any(r["uids"] == uids and r["name"] == name for r in self.rows):
            return
        for s in syms:
            self.start.setdefault((s.uuid, name), self._text(s, name))
        self.rows.append({"uids": uids, "name": name, "range": P.tune_range(self._text(syms[0], name), float(self.span.get()))})
        self._build()

    def remove(self, r):
        self.rows = [x for x in self.rows if x is not r]
        self._build()

    def drop(self):
        """Another document."""
        self.rows, self.start = [], {}
        self._build()

    def _value(self, r) -> str | None:
        """Value of the first part of a row; None when its parts were deleted."""
        t = [self._text(s, r["name"]) for s in self._syms(r)]
        return t[0] if t and P.split_value(t[0] or "") is not None else None

    def _new_span(self, *_):
        for r in self.rows:
            r["range"] = P.tune_range(self._value(r), float(self.span.get()))
        self.refresh()

    def refresh(self):
        """Sliders follow the document (undo, typed values, deleted parts)."""
        if any(self._value(r) is None for r in self.rows):
            self.rows = [r for r in self.rows if self._value(r) is not None]
            self._build()
            return
        for r in self.rows:
            text = self._value(r)
            x = P.split_value(text)[0]
            lo, hi, _ = r["range"]
            if not lo <= x <= hi:
                lo, hi, _ = r["range"] = P.tune_range(text, float(self.span.get()))
            r["label"].setText(text)
            if not r["slider"].isSliderDown():
                r["slider"].blockSignals(True)
                r["slider"].setValue(round((x - lo) / (hi - lo) * self.STEPS))
                r["slider"].blockSignals(False)

    def _moved(self, r, v: int):
        lo, hi, dec = r["range"]
        text = f"{lo + (hi - lo) * v / self.STEPS:.{dec}f}{P.split_value(self._value(r))[1]}"
        mine = self.ed.doc.begin(f"tune {self._title(r)}")   # the keyboard moves a slider without pressing it
        for s in self._syms(r):
            if text != self._text(s, r["name"]):
                self.ed.doc.set_param(s, r["name"], text)
        self.ed.doc.commit(mine)
        self.ed.canvas._done()

    def _released(self):
        self.ed.doc.commit()
        self.ed.canvas._done()

    def reset(self):
        mine = self.ed.doc.begin("reset tuning")
        for r in self.rows:
            for s in self._syms(r):
                self.ed.doc.set_param(s, r["name"], self.start[s.uuid, r["name"]])
        self.ed.doc.commit(mine)
        self.ed.canvas._done()


class Response(QtWidgets.QWidget):
    """|S| of the schematic as it is now; a kept reference is dashed."""

    def __init__(self):
        super().__init__()
        self.plot = Plot()
        self.layer = Layer(self.plot)
        self.names, self.ref, self.net = Var(""), None, None
        self.shape = None
        self.lines: dict = {}
        self.read = qt.StatusLabel("")
        e = qt.entry(self.names, self.rebuild)
        e.setPlaceholderText("traces, e.g. S11 S21")
        e.setToolTip("traces to show, e.g. S11 S21 S33; empty: S11, S21, … ")
        e.setMaximumWidth(150)
        top = qt.box(e, button("Keep as reference", self.keep, tip="dashed curves of the present state, to compare with"),
                     button("Clear", self.clear_ref), self.read, stretch=False)
        top.layout().setStretchFactor(self.read, 1)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(top)
        lay.addWidget(self.plot, 1)
        self.plot.canvas.mpl_connect("motion_notify_event", self._readout)
        self.plot.message("no result yet")

    def keep(self):
        self.ref = self.net
        self.rebuild()

    def clear_ref(self):
        self.ref = None
        self.rebuild()

    def _traces(self, net):
        names = self.names.get().replace(",", " ").split()
        try:
            return parse_traces(names, net.nports) if names else [t for t in traces(net.nports) if t[1] == 0]
        except ValueError as e:
            self.read.setText(str(e))
            return [(0, 0)]

    def show_net(self, net):
        """New result; None keeps the old curves, greyed."""
        if net is None:
            for ln in self.lines.values():
                ln.set_alpha(0.25)
            self.layer.update()
            return
        self.net = net
        shape = (net.nports, float(net.f[0]), float(net.f[-1]))
        if shape != self.shape:
            self.shape = shape
            self.ref = self.ref if self.ref is not None and self.ref.nports == net.nports else None
            self.rebuild()
            return
        for (i, j), ln in self.lines.items():
            ln.set_data(net.f / 1e9, _db(net.s[:, i, j]))
            ln.set_alpha(1.0)
        lo = self._bottom()
        full = self.ax.get_xlim() == self.full
        if full and lo < self.ax.get_ylim()[0] or full and lo > self.ax.get_ylim()[0] + 15:
            self.ax.set_ylim(lo, 3)
            self.plot.canvas.draw_idle()
        else:
            self.layer.update()

    def _bottom(self) -> float:
        ys = [ln.get_ydata() for ln in self.lines.values()]
        if self.ref is not None:
            ys += [_db(self.ref.s[:, i, j]) for i, j in self.lines if max(i, j) < self.ref.nports]
        lo = min((float(np.min(y)) for y in ys if len(y)), default=-40.0)
        return max(-70.0, 10 * np.floor(lo / 10 - 0.1))

    def rebuild(self):
        net = self.net
        if net is None:
            return
        fig = self.plot.fig
        fig.clear()
        ax = self.ax = fig.add_subplot(111)
        self.lines = {}
        for i, j in self._traces(net):
            if self.ref is not None:
                ax.plot(self.ref.f / 1e9, _db(self.ref.s[:, i, j]), "--", lw=1.1, alpha=0.6, color=trace_color(i, j))
            self.lines[i, j], = ax.plot(net.f / 1e9, _db(net.s[:, i, j]), lw=1.8, color=trace_color(i, j), label=f"S{i + 1}{j + 1}")
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("|S| (dB)")
        ax.grid(True, alpha=0.3)
        ax.legend(loc="lower right", fontsize=8, ncols=3)
        ax.set_xlim(net.f[0] / 1e9, net.f[-1] / 1e9)
        ax.set_ylim(self._bottom(), 3)
        self.full = ax.get_xlim()
        self.layer.set(self.lines.values())
        self.plot.tight()
        self.plot.canvas.draw_idle()

    def _readout(self, e):
        if e.xdata is None or self.net is None or not self.lines:
            return
        k = int(np.argmin(abs(self.net.f / 1e9 - e.xdata)))
        self.read.setText(f"{self.net.f[k] / 1e9:.4g} GHz   " + "   ".join(
            f"S{i + 1}{j + 1} {_db(self.net.s[k, i, j]):.2f} dB" for i, j in self.lines))


def _db(s):
    return 20 * np.log10(np.maximum(np.abs(s), 1e-6))


class LayoutView(Plot):
    """Layout of the schematic as it is now; a click selects the part."""
    picked = QtCore.Signal(str)

    def __init__(self):
        super().__init__()
        self.now = self.stale = None
        self.sel: set[str] = set()
        self.marks: list = []
        self._wait = QtCore.QTimer(self, singleShot=True, interval=400)     # a redraw takes ~0.2 s: not for every change
        self._wait.timeout.connect(self._draw)
        self.canvas.mpl_connect("button_press_event", self._click)
        self.message("no layout yet")

    def show_layout(self, layout, diags, sel: set[str]):
        self.sel = sel
        if layout is None or not layout.elements:
            self.now = None
            first = next((x for x in diags if x.level == "error"), None)
            self.message("no layout\n\n" + "\n".join(textwrap.wrap(f"{first.ref + ': ' if first.ref else ''}{first.message}", 60))
                         if first else "nothing to place yet")
            return
        first = self.now is None and self.stale is None
        self.stale = (layout, diags)
        if first and self.isVisible():
            self._draw()
        elif not self._wait.isActive():
            self._wait.start()

    def showEvent(self, e):
        super().showEvent(e)
        self._draw()

    def _draw(self):
        from ..layout.preview import draw
        if self.stale is None or not self.isVisible():
            return
        t0 = time.perf_counter()
        (self.now, diags), self.stale = self.stale, None
        keep = [(a.get_xlim(), a.get_ylim()) for a in self.fig.axes[:1]] if self.toolbar.mode or self._zoomed() else []
        self.fig.clear()
        draw(self.fig, self.now, diags)
        self.home = (self.fig.axes[0].get_xlim(), self.fig.axes[0].get_ylim())
        if keep:
            self.fig.axes[0].set_xlim(keep[0][0])
            self.fig.axes[0].set_ylim(keep[0][1])
        self.marks = []
        self.select(self.sel)
        self.tight()
        self._wait.setInterval(max(300, round(6e3 * (time.perf_counter() - t0))))     # big layouts less often

    def _zoomed(self) -> bool:
        ax = self.fig.axes[0] if self.fig.axes else None
        return ax is not None and getattr(self, "home", None) is not None and bool(self.toolbar._nav_stack()) and \
            (ax.get_xlim(), ax.get_ylim()) != self.home

    def select(self, refs: set[str]):
        from ..layout.preview import _patch
        self.sel = refs
        for m in self.marks:
            m.remove()
        self.marks = []
        if self.now is not None and self.fig.axes:
            for pe in self.now.elements:
                if pe.ref in refs:
                    for poly in [*pe.geom.polygons, *pe.geom.bottom]:
                        self.marks.append(self.fig.axes[0].add_patch(_patch(poly, facecolor="none", edgecolor="#e02010", lw=2.2, zorder=8)))
        self.canvas.draw_idle()

    def _click(self, e):
        if e.xdata is None or self.busy_tool() or self.now is None:
            return
        from shapely.geometry import Point
        p = Point(e.xdata / 1e3, e.ydata / 1e3)
        near = min(((g.distance(p), pe.ref) for pe in self.now.elements
                    for g in [*pe.geom.polygons, *pe.geom.bottom, *(lp.box for lp in pe.geom.lumped)]), default=None)
        x0, x1 = self.fig.axes[0].get_xlim()
        if near and near[0] <= 0.02 * abs(x1 - x0) / 1e3:
            self.picked.emit(near[1])


class SchEditor(QtWidgets.QWidget):
    TITLE = "Schematic editor"

    def __init__(self, path: str | Path | None = None, on_saved=None, on_simulate=None, start_dir: str = ""):
        """on_saved(path): after saving; on_simulate(path): the button that loads the schematic in the main window."""
        qt.application()
        super().__init__()
        self.on_saved, self.on_simulate, self.start_dir = on_saved, on_simulate, start_dir
        self.design = self.disk = self.last = None
        self.doc = Document.new()
        self.resize(1560, 960)
        self.canvas = SchCanvas(self.doc)
        self.parts = PartList()
        self.props, self.tuning = Properties(self), Tuning(self)
        self.response, self.layout_view = Response(), LayoutView()
        self.checks = QtWidgets.QListWidget()
        self.checks.setStyleSheet("QListWidget { border: none; }")
        self.checks.itemClicked.connect(lambda it: it.data(KIND_ROLE) and self.canvas.show_symbol(it.data(KIND_ROLE)))
        self.status = qt.StatusLabel("")
        self.live_on = Var(True)
        self.sim = LiveSim(self)
        self.sim.done.connect(self._result)
        self._full = QtCore.QTimer(self, singleShot=True, interval=300)
        self._full.timeout.connect(lambda: self.update_live(fast=False))
        self._build()
        self.parts.picked.connect(self.canvas.start_place)
        self.canvas.hint.connect(self.say)
        self.canvas.changed.connect(self._changed)
        self.canvas.selection.connect(self._selected)
        self.canvas.properties.connect(self.props.focus_first)
        self.layout_view.picked.connect(self._pick)
        if path:
            self.load(path)
        else:
            self.set_document(self.doc)

    # ---- window
    def _build(self):
        c = self.canvas.command
        files = qt.box(button("New", self.new), button("Open…", self.open), button("Save", self.save, accent=True, tip="Ctrl+S"),
                       button("Save as…", self.save_as), qt.label(" "),
                       button("Undo", lambda: c("undo"), tip="Ctrl+Z"), button("Redo", lambda: c("redo"), tip="Ctrl+Y"), qt.label(" "),
                       button("Wire", lambda: c("w"), tip="W, or click a pin"), button("Ground", lambda: c("gnd"), tip="P"),
                       button("Label", lambda: c("l"), tip="L: net name; equal names are connected"), button("Text", lambda: c("t"), tip="T"),
                       qt.label(" "), button("Rotate", lambda: c("r"), tip="R"), button("Mirror", lambda: c("x"), tip="X: left-right, Y: top-bottom"),
                       button("Delete", lambda: c("del"), tip="Del"), button("Fit", lambda: c("fit"), tip="Home"), None,
                       qt.check("Live simulation", self.live_on, lambda: self.update_live(fast=False)),
                       button("Open in KiCad", self.open_kicad, tip="save and open the schematic in KiCad"),
                       *([button("Use in GEM", self.simulate, accent=True, tip="save and load it in the main window (EM, plots, layout export)")]
                         if self.on_simulate else []), stretch=False)
        self.side = qt.tab_widget()
        self.side.addTab(self.layout_view, "Layout")
        self.side.addTab(self.checks, "Checks")
        results = qt.splitter(self.response, self.side, sizes=(620, 480), stretch=(1, 1))
        middle = qt.splitter(self.canvas, results, vertical=True, sizes=(560, 340), stretch=(3, 2))
        right = qt.scroll_panel(self.props, self.tuning, width=330)
        body = qt.splitter(self.parts, middle, right, sizes=(200, 1010, 350), stretch=(0, 1, 0))
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(files)
        lay.addWidget(body, 1)
        lay.addWidget(self.status)
        for keys, fn in ((QtGui.QKeySequence.Save, self.save), (QtGui.QKeySequence.Open, self.open), (QtGui.QKeySequence.New, self.new),
                         ("Ctrl+F", self.parts.find.setFocus)):
            QtGui.QShortcut(QtGui.QKeySequence(keys), self, activated=fn)

    def say(self, text: str, level: str | None = None):
        self.status.setText(text)
        qt.recolor(self.status, level)

    def _title(self):
        name = self.doc.path.name if self.doc.path else "new schematic"
        self.setWindowTitle(f"GEM — {name}{' *' if self.doc.dirty else ''} — {self.TITLE}")

    # ---- documents
    def set_document(self, doc: Document):
        self.doc = doc
        self.disk = self._mtime()
        self.canvas.set_document(doc)
        self.tuning.drop()
        self.response.ref = self.response.shape = None
        self._title()
        self.update_live(fast=False)

    def _mtime(self):
        try:
            return self.doc.path.stat().st_mtime_ns if self.doc.path else None
        except OSError:
            return None

    def load(self, path: str | Path) -> bool:
        try:
            doc = Document.load(path)
        except EditError as e:
            qt.error(self, "GEM", str(e))
            return False
        self.set_document(doc)
        lock = doc.path.with_name(f"~{doc.path.name}.lck")
        self.say(f"{doc.path.name} is open in KiCad too: save it in one program only" if lock.exists() else f"{doc.path}",
                 "warning" if lock.exists() else None)
        return True

    def may_drop(self) -> bool:
        """Unsaved changes: save, discard or keep editing."""
        self.canvas.cancel()
        if not self.doc.dirty or self.doc.path is None and not self.doc._undo:
            return True
        b = QtWidgets.QMessageBox
        a = b.question(self, "GEM", f"Save the changes of {self.doc.path.name if self.doc.path else 'the new schematic'}?",
                       b.Save | b.Discard | b.Cancel, b.Save)
        return a == b.Discard or a == b.Save and self.save()

    def new(self):
        if self.may_drop():
            self.set_document(Document.new())
            self.say("pick parts in the list; substrate and sweep are placed already")

    def open(self):
        if self.may_drop():
            p = qt.open_file(self, "KiCad schematic", self._dir(), SCH_FILTER)
            if p:
                self.load(p)

    def _dir(self) -> str:
        return str(self.doc.path.parent) if self.doc.path else self.start_dir

    def save(self) -> bool:
        self.canvas.cancel()
        if self.doc.path is None:
            return self.save_as()
        if self._mtime() not in (None, self.disk) and not qt.ask(
                self, "GEM", f"{self.doc.path.name} was changed by another program since it was opened here. Overwrite those changes?"):
            return False
        return self._write(self.doc.path)

    def save_as(self) -> bool:
        self.canvas.cancel()
        p = qt.save_file(self, "Save schematic", str(Path(self._dir() or ".") / (self.doc.path.name if self.doc.path else "design.kicad_sch")),
                         SCH_FILTER, ".kicad_sch")
        return bool(p) and self._write(Path(p))

    def _write(self, path: Path) -> bool:
        try:
            path = self.doc.save(path)
        except (OSError, EditError) as e:
            qt.error(self, "GEM", f"Cannot save: {e}")
            return False
        self.disk = self._mtime()
        self._title()
        self.say(f"saved {path}", "ok")
        if self.on_saved:
            self.on_saved(path)
        return True

    def changeEvent(self, e):
        super().changeEvent(e)
        if e.type() == QtCore.QEvent.ActivationChange and self.isActiveWindow():
            QtCore.QTimer.singleShot(0, self.check_disk)

    def check_disk(self):
        """The file was changed by KiCad: take it over, or ask when there are changes here as well."""
        m = self._mtime()
        if m in (None, self.disk):
            return
        self.disk = m
        if not self.doc.dirty or qt.ask(self, "GEM", f"{self.doc.path.name} was changed by another program. "
                                        "Reload it and lose the changes made here?"):
            self.load(self.doc.path)

    def open_kicad(self):
        if (self.doc.dirty or self.doc.path is None) and not self.save():
            return
        exe = shutil.which("eeschema")
        if exe is None:
            qt.error(self, "GEM", "KiCad's schematic editor (eeschema) was not found on the PATH.")
            return
        subprocess.Popen([exe, str(self.doc.path)], env=host.env(), start_new_session=True,
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    def simulate(self):
        if (not self.doc.dirty and self.doc.path) or self.save():
            self.on_simulate(self.doc.path)

    def closeEvent(self, e):
        if not self.may_drop():
            e.ignore()
            return
        self._full.stop()
        self.sim.stop()
        super().closeEvent(e)

    # ---- live results
    def _changed(self):
        self._title()
        self.props.show_selection()
        self.tuning.refresh()
        self.update_live(fast=True)

    def update_live(self, fast: bool):
        """Simulate the present state: few frequency points while it changes, the whole sweep when it is quiet."""
        if fast:
            self._full.start()
        d, diags = build_design(self.doc)
        self.design = d
        base = self.doc.path.parent if self.doc.path else Path(self.start_dir or ".")
        self.sim.request(d, diags, base, fast, simulate=bool(self.live_on.get()))

    def _result(self, r: LiveResult):
        self.last = r
        if r.net is not None or self.live_on.get():
            self.response.show_net(r.net)
        self.layout_view.show_layout(r.layout, r.diags, self._sel_refs())
        self.checks.clear()
        for x in sorted(r.diags, key=lambda x: ("error", "warning").index(x.level) if x.level in ("error", "warning") else 2):
            it = QtWidgets.QListWidgetItem(f"{x.ref + ': ' if x.ref else ''}{x.message}")
            it.setForeground(QtGui.QColor(qt.LEVELS.get(x.level, qt.LEVELS["info"])))
            it.setData(KIND_ROLE, x.ref)
            self.checks.addItem(it)
        n = {k: sum(x.level == k for x in r.diags) for k in ("error", "warning")}
        self.side.setTabText(1, "Checks" + (f" ({n['error']} errors)" if n["error"] else f" ({n['warning']} warnings)" if n["warning"] else ""))
        self.props.show_selection()

    def _sel_refs(self) -> set[str]:
        return {s.ref for s in self.canvas.selected()}

    def _selected(self):
        if hasattr(self, "layout_view"):
            self.props.show_selection()
            self.layout_view.select(self._sel_refs())

    def _pick(self, ref: str):
        s = self.doc.symbol(ref)
        if s is not None:
            self.canvas.show_symbol(s.uuid)


def run(path: str | None = None) -> int:
    return qt.run_window(lambda: SchEditor(path))

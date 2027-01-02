"""GEM main window (PySide6 + embedded matplotlib), spec §4.5 (M10, D41).

Top: schematic, output folder, run buttons with progress, tool windows. Left: result tabs (magnitude, phase,
Smith, group delay), layout, mesh, 3D results, radiation, schematic, log; the marker readout below them.
Right: "Simulation" (sweep, substrate, EM options, layout export, overrides) and "Display" (traces, plot
options, markers M1-M4 with delta mode, click-to-place, peak/min search).
"""
from __future__ import annotations

import json
import queue
import shlex
import shutil
import subprocess
import tempfile
import threading
import time
from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtWidgets

from .. import host
from .. import overlay as ovl
from ..trace_colors import trace_color, trace_index
from ..units import Kind, UnitError, to_si
from . import markers as mk
from . import qt
from .fields_tab import FieldsTab, FieldsVar
from .model import EM_FIELDS, EM_HINTS, MODES, SUBST_FIELDS, Fields, Job, Snapshot, default_out, fields_from, find_schematic, overrides
from .progress import Progress, diagnostics
from .qt import Busy, Combo, Group, ImageView, Plot, TextBox, Var, button, check, entry, radio
from .radiation_tab import RadiationTab
from .runner import Runner

CONFIG = Path.home() / ".config" / "gem" / "gui.json"
STYLES = {"circuit": "-", "EM": "--"}
# Measured data: one style per file; a file with a color of its own has one style per S-parameter (S11, S21, S12, S22 differ)
OVERLAY_STYLES = (":", "-.", (0, (5, 1, 1, 1, 1, 1)), (0, (1, 3)))
JOBS_AFTER_EDIT = ("check", "layout")                            # "Use in GEM" in the schematic editor
PLOT_TABS = ("Magnitude", "Phase", "Smith", "Group delay")
SUB_HINTS = {"Er": "at Fref", "H": "thickness", "T": "copper", "TanD": "at Fref", "Fref": "MSUBW only"}
NO_MARKERS = "no markers: tick one on the Display page and enter a frequency, or click a plot"


class App(QtWidgets.QMainWindow):
    def __init__(self, initial: str | None = None):
        qt.application()
        super().__init__()
        self.setWindowTitle("GEM — KiCad RF circuit / openEMS")
        self.q: queue.Queue = queue.Queue()
        self.runner = Runner(self.q)
        self.snap: Snapshot | None = None
        self.sch: Path | None = None
        self.results: dict = {}
        self.overlays: list[tuple[ovl.Overlay, Var, Var, Var]] = []      # data, shown, port order, color ("" = per trace)
        self.job: Job | None = None
        self.progress: Progress | None = None
        self.job_lines: list[str] = []
        self.t_start = 0.0
        self.markers = [mk.Marker(f"M{k + 1}") for k in range(mk.N_MARKERS)]
        self.trace_vars: dict[tuple[int, int], Var] = {}
        self.tools: dict[str, QtWidgets.QWidget] = {}
        cfg = self._load_cfg()
        self.resize(1560, 960)
        if cfg.get("window"):
            self.restoreGeometry(QtCore.QByteArray.fromBase64(cfg["window"].encode()))

        side = qt.tab_widget()
        side.addTab(qt.scroll_panel(*self._simulation_page()), "Simulation")
        side.addTab(qt.scroll_panel(*self._display_page()), "Display")
        self.side = side
        self._build_tabs()
        self.txt_mk = TextBox(NO_MARKERS, lines=4)
        results = qt.splitter(self.nb, self.txt_mk, vertical=True, sizes=(760, 100), stretch=(1, 0))
        root = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(root)
        lay.setContentsMargins(8, 6, 8, 8)
        lay.setSpacing(6)
        lay.addWidget(self._top_bar())
        lay.addWidget(qt.splitter(side, results, sizes=(450, 1090), stretch=(0, 1)), 1)
        self.setCentralWidget(root)

        self.var_sch.set(initial or cfg.get("schematic", ""))
        self.var_out.set("" if initial else cfg.get("out", ""))
        if cfg.get("mode") in MODES:
            self.var_mode.set(cfg["mode"])
        self.after_load: tuple[tuple[str, ...], bool] = ((), False)  # jobs to start after loading, no message boxes
        self.load_id, self.loading, self.loaded_stamp = 0, False, None    # number of the latest load, state of the file it read
        self.next_jobs: tuple[str, ...] = ()                         # jobs that follow the running one if it has no errors
        self.held_warnings: list[str] = []                           # of the jobs before the last one, shown together
        self.timer = QtCore.QTimer(self, interval=150)
        self.timer.timeout.connect(self._poll)
        self.timer.start()
        self.btns["sim"].setFocus()
        self.redraw()
        if initial:
            QtCore.QTimer.singleShot(100, self.load)

    # ---------------------------------------------------------------- top bar
    def _top_bar(self):
        self.var_sch, self.var_out, self.var_mode = Var(""), Var(""), Var("Circuit")
        e_out = entry(self.var_out)
        e_out.setPlaceholderText("blank: <name>.gem next to the schematic")
        e_sch = entry(self.var_sch)
        e_sch.returnPressed.connect(self.load)
        files = qt.box(qt.label("Schematic"), e_sch, button("File…", self.browse_sch),
                       button("Folder…", self.browse_sch_dir), button("Load", self.load),
                       button("Edit…", self.open_editor, tip="schematic editor with live tuning"),
                       button("New…", self.new_schematic, tip="draw a new schematic"),
                       qt.label("  Output"), e_out, button("Browse…", self.browse_out), stretch=False)
        files.layout().setStretchFactor(e_sch, 3)
        files.layout().setStretchFactor(e_out, 2)
        self.btns = {k: button(txt, lambda k=k: self.start_job(k), accent=k == "sim", tip=tip) for k, txt, tip in (
            ("sim", "Run", "simulate (circuit and / or EM)"), ("check", "Check", "check the schematic"),
            ("layout", "Layout", "layout preview and KiCad footprint"), ("mesh", "Mesh", "EM mesh preview"))}
        self.btn_stop = button("Stop", self.stop)
        self.btn_stop.setEnabled(False)
        self.pbar = Busy()
        self.pbar.setFixedWidth(150)
        self.pbar.hide()                      # shown while something runs
        self.lbl_status = qt.StatusLabel("load a schematic")
        tools = [button(txt, cmd, tip=tip) for txt, cmd, tip in (
            ("Filter…", self.open_filter_wizard, "filter wizard"), ("Coupler…", self.open_coupler_wizard, "coupler wizard"),
            ("Antenna…", self.open_antenna_wizard, "antenna wizard"),
            ("Matching…", self.open_match, "transistor matching from load-pull data"),
            ("TX line…", self.open_txline, "transmission line calculator"),
            ("LC / Smith…", self.open_lcsmith, "LC matching on a live Smith chart"),
            ("RF calc…", self.open_rfcalc, "dBm, VSWR, attenuators, splitters, LC match"))]
        run = qt.box(Combo(self.var_mode, MODES), self.btns["sim"], self.btn_stop, self.btns["check"], self.btns["layout"],
                     self.btns["mesh"], self.pbar, self.lbl_status, qt.label("Tools", muted=True), *tools, stretch=False)
        run.layout().setStretchFactor(self.lbl_status, 1)
        return qt.box(files, run, vertical=True, stretch=False)

    # ---------------------------------------------------------------- settings: simulation
    def _simulation_page(self):
        s = Group("Frequency sweep (from SP; edit to override)")
        self.var_fstart, self.var_fstop, self.var_count = (Var("", self._sweep_info) for _ in range(3))
        self.var_count_mode, self.var_model = Var("points"), Var("hammerstad")
        s.row("Start", entry(self.var_fstart), "e.g. 10MHz")
        s.row("Stop", entry(self.var_fstop), "e.g. 6GHz")
        self.lbl_sweep = qt.label("", muted=True)
        pts = qt.box(*(radio(txt, v, self.var_count_mode, self._count_mode_changed)
                       for txt, v in (("Points", "points"), ("Step", "step"))))
        for c, w in enumerate((pts, entry(self.var_count), self.lbl_sweep)):
            s.grid.addWidget(w, s.n, c)
        s.n += 1
        s.row("Circuit models", Combo(self.var_model, ("hammerstad", "ideal")))
        s.wide(qt.box(button("Reset all fields to the schematic", self.reset_fields)))

        b = Group("Substrate (edit to override)")
        self.var_sub_ref, self.var_sub_kind = Var(""), Var("")
        self.cb_sub = b.row("Substrate", Combo(self.var_sub_ref, (), self._fill_substrate))
        self.cb_sub_kind = b.row("Dielectric model", Combo(self.var_sub_kind, ("MSUB", "MSUBW"), self._kind_changed),
                                 "MSUBW = wideband")
        self.sub_vars = {k: Var("") for k in SUBST_FIELDS}
        self.sub_entries = {k: b.row(k, entry(self.sub_vars[k]), SUB_HINTS[k]) for k in SUBST_FIELDS}
        self.lbl_stack = b.wide(qt.label("", muted=True, wrap=True))
        self.lbl_stack.hide()

        em = Group("EM simulation (openEMS)")
        self.em_vars: dict[str, Var | FieldsVar] = {}
        for name, text, kind, choices in EM_FIELDS:
            if kind == "check":
                v = Var(True)
                w = em.wide(check(text, v))
                if name in EM_HINTS:                # e.g. Animate: warn about the file size
                    w.setToolTip(EM_HINTS[name])
                    h = em.wide(qt.label("      " + EM_HINTS[name]))
                    qt.recolor(h, "warning")
            elif kind == "fields":                  # EMSETUP Fields: checkbox + frequencies (extra run time)
                v = FieldsVar()
                e = entry(v.freqs, width=11)
                e.setPlaceholderText("centre")
                em.wide(qt.box(check(text, v.on), e))
            else:
                v = Var("")
                em.row(text, entry(v, width=11) if kind == "entry" else Combo(v, choices, editable=kind == "editcombo"))
            self.em_vars[name] = v
        self.var_fast = Var(False)
        em.wide(check("Fast smoke mode (coarse mesh, early stop)", self.var_fast))

        lf = Group("Layout / KiCad footprint export")
        self.var_fp, self.var_mask, self.var_portpad, self.var_fpname = Var(True), Var("open"), Var("0.5mm"), Var("")
        lf.wide(check("Write KiCad footprint + symbol", self.var_fp))
        lf.row("Solder mask on RF copper", Combo(self.var_mask, ("open", "covered")))
        lf.row("Port pad length", entry(self.var_portpad))
        lf.row("Footprint name", entry(self.var_fpname), "blank: schematic")

        xo = Group("Extra overrides (one 'TARGET: Key=value' per line)")
        self.txt_extra = xo.wide(TextBox(read_only=False, lines=3))
        return [s, b, em, lf, xo]

    # ---------------------------------------------------------------- settings: display
    def _display_page(self):
        tr = Group("Traces")
        self.trace_grid = QtWidgets.QGridLayout()
        self.trace_grid.setHorizontalSpacing(12)
        holder = QtWidgets.QWidget()
        holder.setLayout(self.trace_grid)
        tr.wide(holder)
        self.lbl_traces = tr.wide(qt.label("no results yet", muted=True))
        self.var_show_c, self.var_show_e = Var(True), Var(True)
        tr.wide(qt.box(check("circuit (solid)", self.var_show_c, self.redraw),
                       check("EM (dashed)", self.var_show_e, self.redraw), None,
                       button("Reload results", self.load_results), stretch=False))
        ms = Group("Measured data (reference trace from .s2p)")
        self.ovl_list = QtWidgets.QGridLayout()
        self.ovl_list.setContentsMargins(0, 0, 0, 0)
        self.ovl_list.setColumnStretch(0, 1)
        holder = QtWidgets.QWidget()
        holder.setLayout(self.ovl_list)
        ms.wide(holder)
        ms.wide(qt.box(button("Add file…", self.browse_overlay)))
        self.lbl_ovl = ms.wide(qt.label("", muted=True, wrap=True))
        po = Group("Plot")
        self.var_unit, self.var_ymin, self.var_unwrap = Var("auto"), Var("-60"), Var(False)
        po.row("Frequency unit", Combo(self.var_unit, ("auto", "MHz", "GHz"), self.redraw))
        po.row("Lowest level [dB]", entry(self.var_ymin, self.redraw))
        po.wide(check("unwrap phase", self.var_unwrap, self.redraw))

        mf = Group("Markers (click a plot to move the active one)")
        self.var_active = Var("M1")
        self.mk_vars = []
        g = QtWidgets.QGridLayout()
        g.setHorizontalSpacing(5)
        for c, h in enumerate(("active", "on", "frequency", "trace")):
            g.addWidget(qt.label(h, muted=True), 0, c)
        for r, m in enumerate(self.markers, 1):
            on, fr, tv = Var(False), Var(""), Var("S21")
            cbt = Combo(tv, ("S11", "S21"), self.markers_changed, width=4)
            for c, w in enumerate((radio(m.name, m.name, self.var_active), check("", on, self.markers_changed),
                                   entry(fr, self.markers_changed), cbt,
                                   button("max", lambda k=r - 1: self.search(k, "max"), width=38),
                                   button("min", lambda k=r - 1: self.search(k, "min"), width=38))):
                g.addWidget(w, r, c)
            self.mk_vars.append((on, fr, tv, cbt))
        g.setColumnStretch(2, 1)
        h = QtWidgets.QWidget()
        h.setLayout(g)
        g.setContentsMargins(0, 0, 0, 0)
        mf.wide(h)
        self.var_delta, self.var_ref = Var(False), Var("M1")
        mf.wide(qt.box(check("Delta mode, reference", self.var_delta, self.markers_changed),
                       Combo(self.var_ref, [m.name for m in self.markers], self.markers_changed, width=3), None,
                       button("Clear", self.clear_markers), stretch=False))
        self._overlay_rows()
        return [tr, ms, po, mf]

    # ---------------------------------------------------------------- results
    def _build_tabs(self):
        self.nb = qt.tab_widget()
        self.tabs: dict[str, Plot] = {}
        for name in PLOT_TABS:
            p = self.tabs[name] = Plot()
            self.nb.addTab(p, name)
            p.canvas.mpl_connect("button_press_event", lambda e, n=name: self.on_plot_click(n, e))
        self.img_layout = ImageView("no layout yet (Layout, Mesh or an EM run)")
        self.img_mesh = ImageView("no mesh yet (Mesh or an EM run)")
        self.img_sch = ImageView("the schematic appears after loading")
        self.tab_fields, self.tab_rad = FieldsTab(), RadiationTab()
        self.txt_log = TextBox()
        for w, n in ((self.img_layout, "Layout"), (self.img_mesh, "Mesh"), (self.tab_fields, "3D results"),
                     (self.tab_rad, "Radiation"), (self.img_sch, "Schematic"), (self.txt_log, "Log")):
            self.nb.addTab(w, n)

    # ---------------------------------------------------------------- files
    def _open(self, p: str):
        if p:
            self.var_sch.set(p)
            self.var_out.set("")
            self.load()

    def browse_sch(self):
        self._open(qt.open_file(self, "KiCad schematic", self._start_dir(),
                                "KiCad schematic (*.kicad_sch);;GEM design (*.gem.json);;All files (*)"))

    def browse_sch_dir(self):
        self._open(qt.folder(self, "Folder with the KiCad schematic", self._start_dir()))

    def _start_dir(self) -> str:
        return str(self.sch.parent) if self.sch else ""

    def browse_out(self):
        p = qt.folder(self, "Output directory", self._start_dir())
        if p:
            self.var_out.set(p)
            self.load_results()
            self.load_images()

    def out_dir(self) -> Path:
        o = self.var_out.get().strip()
        return Path(o).expanduser().resolve() if o else default_out(self.sch)

    # ---------------------------------------------------------------- loading
    def load(self):
        if self.runner.busy:
            return
        try:
            sch = find_schematic(self.var_sch.get().strip()).resolve()
        except FileNotFoundError as e:
            qt.error(self, "GEM", str(e))
            return
        if sch != self.sch:
            self.overlays = []                # measured data belong to one schematic
        self.sch = sch
        self.var_sch.set(str(sch))
        if not self.var_out.get().strip():
            self.var_out.set(str(default_out(sch)))
        self.status(f"loading {sch.name} …")
        self.log(f"=== load {sch}", "cmd")
        self.pbar.start()
        self.pbar.show()
        self.load_id += 1
        self.loading, self.loaded_stamp, n = True, self._stamp(), self.load_id

        def work():
            try:
                from ..checks import check_design
                from ..cli import load_design
                d, diags = load_design(sch)
                diags = diags + check_design(d)
                self.q.put(("loaded", n, d, diags))
            except Exception as e:           # noqa: BLE001 - shown to the user
                self.q.put(("loaderr", n, f"{type(e).__name__}: {e}"))
        threading.Thread(target=work, daemon=True).start()
        self.render_schematic()

    def _stamp(self):
        """State of the schematic file, to see whether it was written since it was loaded."""
        try:
            st = self.sch.stat()
            return st.st_mtime_ns, st.st_size
        except OSError:
            return None

    def _loaded(self, d, diags):
        self.pbar.hide()
        self.snap = Snapshot.of(d)
        self.reset_fields()
        for x in diags:
            self.log(str(x), x.level)
        errs = [str(x) for x in diags if x.level == "error"]
        warns = [str(x) for x in diags if x.level == "warning"]
        self.status(f"{d.name}: {len(d.elements)} elements, {len(d.ports)} ports, "
                    f"{len(errs)} error(s), {len(warns)} warning(s)")
        self._restore_overlays()
        self._save_cfg()
        self.load_results()
        self.load_images()
        (jobs, quiet), self.after_load = self.after_load, ((), False)
        if jobs and not errs:
            self.start_job(*jobs)
        elif quiet and not jobs:                     # saved by the editor, which shows the checks itself
            return
        elif errs:
            if jobs:
                self.nb.setCurrentWidget(self.txt_log)
            qt.error(self, "GEM: schematic errors", "\n".join(errs[:20]))
        elif warns:
            qt.warning(self, "GEM: warnings", "\n".join(warns[:20]))

    def reset_fields(self):
        if not self.snap:
            return
        f = fields_from(self.snap, self.var_sub_ref.get() or None)
        self.var_fstart.set(f.fstart)
        self.var_fstop.set(f.fstop)
        self.var_count_mode.set("points")
        self.var_count.set(f.count)
        self.var_model.set(f.model)
        for name, *_ in EM_FIELDS:
            v = self.em_vars[name]
            if isinstance(v.get(), bool):
                v.set(f.em.get(name, "1") not in ("0", ""))
            else:
                v.set(f.em.get(name, ""))
        self.cb_sub.set_values(list(self.snap.substrates))
        self.var_sub_ref.set(f.subst_ref)
        self._fill_substrate()
        ports = self.snap.ports
        traces = [f"S{i}{j}" for j in ports for i in ports]
        for on, fr, tr, cbt in self.mk_vars:
            cbt.set_values(traces)
            if tr.get() not in traces:
                tr.set("S21" if "S21" in traces else (traces[0] if traces else ""))
        self._sweep_info()

    def _fill_substrate(self):
        if not self.snap or not self.var_sub_ref.get():
            return
        f = fields_from(self.snap, self.var_sub_ref.get())
        self.var_sub_kind.set(f.subst_kind)
        for k in SUBST_FIELDS:
            self.sub_vars[k].set(f.subst.get(k, ""))
        self._kind_changed()

    def _kind_changed(self):
        self.sub_entries["Fref"].setEnabled(self.var_sub_kind.get() == "MSUBW")
        stk = self.var_sub_kind.get() == "STACKUP"     # stackup: H, Er, TanD are '/' lists; Gnd via overrides
        self.cb_sub_kind.set_values(("STACKUP",) if stk else ("MSUB", "MSUBW"))
        self.cb_sub_kind.setEnabled(not stk)
        self.lbl_stack.setVisible(stk)
        if stk and self.snap is not None:
            _, p = self.snap.substrates.get(self.var_sub_ref.get(), ("", {}))
            self.lbl_stack.setText(f"STACKUP: Gnd={p.get('Gnd', '')}; H/Er/TanD per dielectric, e.g. "
                                   "0.2mm/0.5mm (top to bottom)")

    def _count_mode_changed(self):
        """Convert the count field between points and step."""
        try:
            a, b = to_si(self.var_fstart.get(), Kind.FREQ), to_si(self.var_fstop.get(), Kind.FREQ)
            if self.var_count_mode.get() == "step":
                n = int(to_si(self.var_count.get(), Kind.INT))
                self.var_count.set(f"{(b - a) / max(n - 1, 1) / 1e6:g}MHz")
            else:
                st = to_si(self.var_count.get(), Kind.FREQ)
                self.var_count.set(str(int(round((b - a) / st)) + 1))
        except (UnitError, ValueError, ZeroDivisionError):
            pass

    def _sweep_info(self):
        try:
            a, b = to_si(self.var_fstart.get(), Kind.FREQ), to_si(self.var_fstop.get(), Kind.FREQ)
            if self.var_count_mode.get() == "points":
                n = int(to_si(self.var_count.get(), Kind.INT))
                txt = f"step {(b - a) / max(n - 1, 1) / 1e6:g} MHz"
            else:
                st = to_si(self.var_count.get(), Kind.FREQ)
                txt = f"{int(round((b - a) / st)) + 1} points"
        except (UnitError, ValueError, ZeroDivisionError):
            txt = "?"
        self.lbl_sweep.setText(txt)

    def gui_fields(self) -> Fields:
        f = Fields(fstart=self.var_fstart.get(), fstop=self.var_fstop.get(), count_mode=self.var_count_mode.get(),
                   count=self.var_count.get(), model=self.var_model.get(), subst_ref=self.var_sub_ref.get(),
                   subst_kind=self.var_sub_kind.get())
        for name, *_ in EM_FIELDS:
            v = self.em_vars[name]
            f.em[name] = ("1" if v.get() else "0") if isinstance(v.get(), bool) else v.get()
        for k in SUBST_FIELDS:
            if k == "Fref" and self.var_sub_kind.get() != "MSUBW":
                continue
            f.subst[k] = self.sub_vars[k].get()
        f.extra = self.txt_extra.get().splitlines()
        return f

    # ---------------------------------------------------------------- jobs
    def start_job(self, action: str, *then: str):
        """Run one job; the jobs in `then` follow as long as there are no errors."""
        if self.runner.busy:
            return
        follows, self.next_jobs = bool(self.next_jobs), ()
        if not follows:
            self.held_warnings = []
        if self.snap is None or self.sch is None:
            qt.info(self, "GEM", "Load a schematic first.")
            return
        try:
            ov = overrides(self.snap, self.gui_fields())
        except UnitError as e:
            qt.error(self, "GEM: invalid field", str(e))
            return
        if not follows and self._unsaved_edits() and qt.ask(self, "GEM", "The schematic editor has changes that are not saved. Save them and use them "
                                            "for this run?"):
            if self._unsaved_edits().save():             # loads the schematic again; the run starts when it is loaded
                self.after_load = ((action, *then), True)
            return
        mode = MODES.get(self.var_mode.get(), "circuit")
        self.job = Job(action, self.sch, self.out_dir(), ov, mode=mode, fast=self.var_fast.get(),
                       footprint=self.var_fp.get(), fp_name=self.var_fpname.get(), mask=self.var_mask.get(),
                       port_pad=self.var_portpad.get())
        try:
            end = float(self.em_vars["EndCrit"].get() or -40)
        except ValueError:
            end = -40.0
        self.progress = Progress(action, mode if action == "sim" else "circuit", -20.0 if self.var_fast.get() else end)
        self.job_lines = []
        cmd = self.job.command()
        self.log("=== gem " + " ".join(shlex.quote(c) for c in cmd[len(host.gem_command()):]), "cmd")
        if ov:
            self.log("overrides: " + " | ".join(ov), "info")
        try:
            self.runner.start(cmd, self.job.out_dir, cwd=self.sch.parent)
        except (OSError, RuntimeError) as e:
            qt.error(self, "GEM", f"cannot start: {e}")
            return
        self.next_jobs = then
        self.t_start = time.time()
        self._busy(True)
        if not self.progress.determinate:
            self.pbar.start()
        else:
            self.pbar.set(0)
        self.status(self.progress.status)
        if action == "sim" and mode != "circuit":
            self.nb.setCurrentWidget(self.txt_log)            # follow the log during EM

    def stop(self):
        if self.runner.busy and qt.ask(self, "GEM", "Stop the running job?"):
            self.log("=== stopped by user", "warning")
            self.runner.stop()

    def _busy(self, on: bool):
        for b in self.btns.values():
            b.setEnabled(not on)
        self.btn_stop.setEnabled(on)
        self.pbar.setVisible(on)

    def _done(self, rc: int):
        job, prog = self.job, self.progress
        prog.done(rc == 0)
        self._busy(False)
        dt = time.time() - self.t_start
        self.status(f"{job.action} {'finished' if rc == 0 else f'failed (exit {rc})'} in {dt:.0f} s")
        self.log(f"=== {job.action} exit {rc}, {dt:.1f} s", "cmd" if rc == 0 else "error")
        if job.action in ("sim",):
            self.load_results()
        if job.action in ("layout", "mesh") or (job.action == "sim" and job.mode != "circuit"):
            self.load_images()
            self.nb.setCurrentWidget(self.img_mesh if job.action == "mesh" else
                           self.img_layout if job.action == "layout" else self.tabs["Magnitude"])
        elif job.action == "sim":
            self.nb.setCurrentWidget(self.tabs["Magnitude"])
        errs, warns = diagnostics(self.job_lines)
        if rc != 0 and not errs:
            errs = [ln for ln in self.job_lines[-12:]] or [f"exit code {rc}"]
        warns = self.held_warnings = list(dict.fromkeys(self.held_warnings + warns))
        if errs and self.next_jobs:
            self.nb.setCurrentWidget(self.txt_log)
        elif self.next_jobs:
            self.start_job(*self.next_jobs)
            return
        self.next_jobs = ()
        if errs:
            qt.error(self, f"GEM: {job.action} errors", "\n".join(errs[:20]))
        elif warns:
            qt.warning(self, f"GEM: {job.action} warnings", "\n".join(warns[:20]))

    # ---------------------------------------------------------------- queue / log
    def _poll(self):
        while True:
            try:
                msg = self.q.get_nowait()
            except queue.Empty:
                break
            kind = msg[0]
            if kind == "line":
                line = msg[1]
                self.job_lines.append(line)
                lvl = "error" if line.startswith(("error", "gem:", "Traceback")) else \
                    "warning" if line.startswith("warning") else None
                self.log(line, lvl)
                if self.progress:
                    self.progress.line(line)
            elif kind == "energy" and self.progress:
                self.progress.energy(msg[1])
            elif kind == "done":
                self._done(msg[1])
            elif kind == "loaded":
                if msg[1] == self.load_id:           # else: loaded again in the meantime
                    self.loading = False
                    self._loaded(msg[2], msg[3])
            elif kind == "loaderr":
                if msg[1] == self.load_id:
                    self.loading, self.after_load = False, ((), False)
                    self.pbar.hide()
                    self.log(msg[2], "error")
                    self.status("load failed")
                    qt.error(self, "GEM: cannot load", msg[2])
            elif kind == "schimg":
                self.img_sch.load(msg[1])
            elif kind == "schimgerr":
                self.log(f"schematic image: {msg[1]}", "warning")
        if self.runner.busy and self.progress:
            if self.progress.determinate:
                self.pbar.set(self.progress.frac)
            self.status(f"{self.progress.status}  —  {time.time() - self.t_start:.0f} s")

    def log(self, text: str, tag: str | None = None):
        self.txt_log.add(text, tag)

    def status(self, text: str):
        self.lbl_status.setText(text)
        self.lbl_status.setToolTip(text)

    # ---------------------------------------------------------------- images
    def render_schematic(self):
        """kicad-cli sch export pdf -> pdftoppm PNG (SVG->PNG converters garble KiCad text)."""
        sch = self.sch
        if sch is None or sch.suffix != ".kicad_sch":
            return
        out = self.out_dir()

        def work():
            try:
                if not shutil.which("kicad-cli") or not shutil.which("pdftoppm"):
                    raise RuntimeError("needs kicad-cli and pdftoppm (poppler-utils)")
                out.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory() as tmp:
                    pdf = Path(tmp) / "sch.pdf"
                    subprocess.run(["kicad-cli", "sch", "export", "pdf", "-o", str(pdf), str(sch)],
                                   check=True, capture_output=True, timeout=60, env=host.env())
                    subprocess.run(["pdftoppm", "-png", "-r", "150", "-singlefile", str(pdf), str(out / "schematic")],
                                   check=True, capture_output=True, timeout=60, env=host.env())
                self.q.put(("schimg", out / "schematic.png"))
            except Exception as e:                  # noqa: BLE001
                self.q.put(("schimgerr", str(e)))
        threading.Thread(target=work, daemon=True).start()

    def load_images(self):
        if self.sch is None:
            return
        out = self.out_dir()
        self.img_layout.load(out / "layout.png" if (out / "layout.png").exists() else None)
        self.img_mesh.load(out / "mesh_xy.png" if (out / "mesh_xy.png").exists() else None)

    # ---------------------------------------------------------------- results / plots
    def load_results(self):
        import skrf as rf
        self.results = {}
        if self.sch is None:
            return
        out = self.out_dir()
        info = []
        for label, stem in (("circuit", "circuit"), ("EM", "em")):
            files = sorted(out.glob(f"{stem}.s*p"), key=lambda p: p.stat().st_mtime)
            if files:
                try:
                    self.results[label] = rf.Network(str(files[-1]))
                    info.append(f"{files[-1].name} ({time.strftime('%d.%m. %H:%M', time.localtime(files[-1].stat().st_mtime))})")
                except Exception as e:      # noqa: BLE001
                    self.log(f"cannot read {files[-1]}: {e}", "warning")
        if self.tab_fields.load(out / "em"):
            info.append("EM fields (3D results)")
        if self.tab_rad.load(out / "em"):
            info.append("far field (Radiation)")
        if info:
            self.log("results: " + ", ".join(info), "info")
        self._trace_boxes()
        self.redraw()

    # ---- measured data
    def browse_overlay(self):
        p = qt.open_file(self, "Measured S-parameters", self._start_dir(), ovl.FILTER)
        if p:
            self.add_overlay(p)

    def add_overlay(self, path, ports: str = "", shown: bool = True, color: str = "") -> bool:
        try:
            o = ovl.load(path, ports, [x[0].name for x in self.overlays] + list(STYLES))
        except ovl.OverlayError as e:
            qt.error(self, "GEM: measured data", str(e))
            return False
        self.overlays.append((o, Var(shown), Var(ports), Var(color)))
        self.log(f"measured data: {o.path} ({o.net.nports}-port, {len(o.net.f)} points, "
                 f"{mk.ffmt(o.net.f[0])} to {mk.ffmt(o.net.f[-1])})", "info")
        self._overlay_rows()
        self._trace_boxes()
        self.overlay_changed()
        return True

    def remove_overlay(self, k: int):
        del self.overlays[k]
        self._overlay_rows()
        self._trace_boxes()
        self.overlay_changed()

    def overlay_changed(self):
        for o, _, ports, _ in self.overlays:
            old, o.ports = o.ports, ports.get()
            try:
                o.port_list()
            except ovl.OverlayError as e:
                o.ports = old
                ports.set(old)
                qt.error(self, "GEM: measured data", str(e))
        self._save_cfg()
        self.redraw()

    def _overlay_rows(self):
        g = self.ovl_list
        while g.count():
            w = g.takeAt(0).widget()
            w.setParent(None)
            w.deleteLater()
        if not self.overlays:
            g.addWidget(qt.label("no file", muted=True), 0, 0)
            return
        for c, t in enumerate(("file", "port order", "color")):
            g.addWidget(qt.label(t, muted=True), 0, c)
        for k, (o, on, ports, color) in enumerate(self.overlays):
            b = check(o.name, on, self.overlay_changed)
            b.setToolTip(str(o.path))
            e = entry(ports, self.overlay_changed, width=8)
            e.setPlaceholderText(",".join(str(i + 1) for i in range(o.net.nports)))
            e.setToolTip("ports of the file in the order of the GEM ports, e.g. 2,1")
            cb = qt.ColorButton(color, self.overlay_changed, auto="as S-parameter", auto_colors=(trace_color(0, 0), trace_color(1, 0)))
            for c, w in enumerate((b, e, cb, button("Remove", lambda k=k: self.remove_overlay(k)))):
                g.addWidget(w, k + 1, c)

    def _restore_overlays(self):
        """Files that were shown with this schematic the last time."""
        if self.overlays:
            return
        for path, ports, shown, *color in self._load_cfg().get("overlays", {}).get(str(self.sch), []):
            try:
                o = ovl.load(path, ports, [x[0].name for x in self.overlays] + list(STYLES))
            except ovl.OverlayError as e:
                self.log(f"measured data: {e}", "warning")
                continue
            self.overlays.append((o, Var(shown), Var(ports), Var(color[0] if color else "")))
        self._overlay_rows()

    def _overlay_info(self, res: dict):
        """Largest difference of the shown measurements to the shown simulations, for S11 and S21."""
        lines = []
        for o, on, *_ in self.overlays:
            for label in STYLES:
                if on.get() and label in res and o.name in res:
                    d = ovl.difference(res[o.name], res[label])
                    t = ", ".join(f"{mk.tname(k)} {d[k]:.3f}" for k in ((0, 0), (1, 0)) if k in d)
                    lines.append(f"{o.name} vs {label}: " + (f"max |ΔS| {t}" if t else "no common frequencies"))
        self.lbl_ovl.setText("\n".join(lines))
        self.lbl_ovl.setVisible(bool(lines))

    def _trace_boxes(self):
        while self.trace_grid.count():
            w = self.trace_grid.takeAt(0).widget()
            w.setParent(None)
            w.deleteLater()
        n = max((net.nports for net in self.results.values()), default=0) or \
            max((len(o.port_list()) for o, *_ in self.overlays), default=0)
        self.lbl_traces.setVisible(not n)
        if not n:
            self.trace_vars = {}
            return
        old = {k: v.get() for k, v in self.trace_vars.items()}
        self.trace_vars = {}
        default = {(i, 0) for i in range(n)} | ({(1, 1)} if n > 1 else set())
        for i in range(n):
            for j in range(n):
                v = self.trace_vars[(i, j)] = Var(old.get((i, j), (i, j) in default))
                self.trace_grid.addWidget(check(f"S{i + 1}{j + 1}", v, self.redraw), i, j)

    def visible(self) -> dict:
        out = {}
        if self.var_show_c.get() and "circuit" in self.results:
            out["circuit"] = self.results["circuit"]
        if self.var_show_e.get() and "EM" in self.results:
            out["EM"] = self.results["EM"]
        z0 = ovl.reference(self.results)
        for o, on, *_ in self.overlays:
            if on.get():
                out[o.name] = o.network(z0)
        return out

    def _fmax(self) -> float:
        """End of the frequency axis data: of the simulation, or of the measurement when there is none."""
        nets = self.results.values() or [o.net for o, *_ in self.overlays]
        return max((n.f[-1] for n in nets), default=1e9)

    def _unit(self):
        fmax = self._fmax()
        u = self.var_unit.get()
        u = u if u != "auto" else ("GHz" if fmax >= 2e9 else "MHz")
        return u, {"MHz": 1e6, "GHz": 1e9}[u]

    def redraw(self):
        res = self.visible()
        traces = sorted((t for t, v in self.trace_vars.items() if v.get()), key=lambda t: t[::-1])
        unit, sc = self._unit()
        try:
            ymin = float(self.var_ymin.get())
        except ValueError:
            ymin = -60.0
        styles = dict(STYLES)
        styles.update({o.name: OVERLAY_STYLES[k % len(OVERLAY_STYLES)] for k, (o, *_) in enumerate(self.overlays)})
        own = {o.name: color.get() for o, _, _, color in self.overlays if color.get()}
        self._overlay_info(res)
        for name, tab in self.tabs.items():
            fig = tab.fig
            fig.clear()
            ax = tab.ax = fig.add_subplot(111)
            if name == "Smith":
                from .smith import draw_grid
                draw_grid(ax, "#3f464c", "#7a828a")
            for label, net in res.items():
                if label not in STYLES and self.results:        # measured data: only the simulated range is drawn
                    net = self._clip(net)
                f = net.f / sc
                for t in traces:
                    i, j = t
                    if i >= net.nports or j >= net.nports:
                        continue
                    ls = OVERLAY_STYLES[trace_index(i, j) % len(OVERLAY_STYLES)] if label in own else styles[label]
                    kw = dict(color=own.get(label) or trace_color(i, j), ls=ls, lw=1.3 if label in STYLES else 1.7,
                              label=f"{mk.tname(t)} {label}" if len(res) > 1 else mk.tname(t))
                    s = net.s[:, i, j]
                    if name == "Magnitude":
                        ax.plot(f, net.s_db[:, i, j], **kw)
                    elif name == "Phase":
                        ph = np.unwrap(np.angle(s)) if self.var_unwrap.get() else np.angle(s)
                        ax.plot(f, np.degrees(ph), **kw)
                    elif name == "Group delay" and len(f) > 2:
                        ax.plot(f, -np.gradient(np.unwrap(np.angle(s)), 2 * np.pi * net.f) * 1e9, **kw)
                    elif name == "Smith" and i == j:
                        ax.plot(s.real, s.imag, **kw)
            self._draw_markers(name, ax, res, sc)
            if name != "Smith":
                ax.set_xlabel(f"frequency [{unit}]")
                ax.set_ylabel({"Magnitude": "|S| [dB]", "Phase": "phase [deg]", "Group delay": "group delay [ns]"}[name])
                ax.grid(True, alpha=0.4)
                if name == "Magnitude" and res:
                    lo, hi = ax.get_ylim()
                    ax.set_ylim(max(lo, ymin), hi)
            if res and ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8, ncol=2, loc="best")
            title = self.snap.name if self.snap else ""
            ax.set_title(f"{title} — {name}" + ("" if res else " (no results)"), fontsize=10)
            tab.tight()
            tab.canvas.draw_idle()
        self._readout()

    def _clip(self, net):
        lo, hi = min(n.f[0] for n in self.results.values()), max(n.f[-1] for n in self.results.values())
        k = (net.f >= lo) & (net.f <= hi)
        return net[np.flatnonzero(k)[0]:np.flatnonzero(k)[-1] + 1] if k.any() and not k.all() else net

    def _draw_markers(self, tab: str, ax, res: dict, sc: float):
        delta, ref = self.var_delta.get(), self.var_ref.get()
        for m in self.markers:
            if not m.enabled or m.freq is None:
                continue
            lab = (f"Δ{m.name}" if delta and m.name != ref else m.name)
            for k, (label, net) in enumerate(res.items()):
                v = mk.value_at(net, m.trace, m.freq)
                if v is None:
                    continue
                fc = "white" if k == 0 else qt.PLOT
                if tab == "Magnitude":
                    x, y = m.freq / sc, 20 * np.log10(max(abs(v), 1e-15))
                elif tab == "Phase":
                    if self.var_unwrap.get():
                        i, j = m.trace
                        x, y = m.freq / sc, float(np.interp(m.freq, net.f, np.degrees(np.unwrap(np.angle(net.s[:, i, j])))))
                    else:
                        x, y = m.freq / sc, np.degrees(np.angle(v))
                elif tab == "Group delay":
                    i, j = m.trace
                    gd = -np.gradient(np.unwrap(np.angle(net.s[:, i, j])), 2 * np.pi * net.f) * 1e9
                    x, y = m.freq / sc, float(np.interp(m.freq, net.f, gd))
                elif tab == "Smith" and m.trace[0] == m.trace[1]:
                    x, y = v.real, v.imag
                else:
                    continue
                ax.plot([x], [y], marker="v", ms=9, mfc=fc, mec=qt.ACCENT, mew=1.4, zorder=5)
                ax.annotate(lab, (x, y), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8,
                            fontweight="bold", zorder=6)

    def _readout(self):
        lines = mk.readout(self.markers, self.visible(), self.var_delta.get(), self.var_ref.get())
        self.txt_mk.set("\n".join(lines) or NO_MARKERS)

    # ---------------------------------------------------------------- markers
    def markers_changed(self):
        for m, (on, fr, tr, _) in zip(self.markers, self.mk_vars):
            m.enabled = on.get()
            txt = fr.get().strip()
            try:
                m.freq = float(to_si(txt, Kind.FREQ)) if txt else None
            except UnitError:
                m.freq = None
                if m.enabled:
                    self.status(f"{m.name}: cannot read frequency '{txt}' (e.g. 1.5GHz; bare numbers are MHz)")
            try:
                m.trace = mk.parse_trace(tr.get()) if tr.get() else m.trace
            except ValueError:
                pass
        self.redraw()

    def _set_marker(self, k: int, f: float, trace: tuple[int, int] | None = None):
        on, fr, tr, _ = self.mk_vars[k]
        on.set(True)
        fr.set(mk.ffmt(f).replace(" ", ""))
        if trace is not None:
            tr.set(mk.tname(trace))
        self.markers_changed()

    def on_plot_click(self, tab: str, e):
        t = self.tabs[tab]
        if e.inaxes is None or t.busy_tool() or e.button != 1 or not (self.results or self.overlays):
            return
        k = int(self.var_active.get()[1:]) - 1
        if tab == "Smith":
            best = None
            for net in self.visible().values():
                for i in range(net.nports):
                    tr = (i, i)
                    if tr not in self.trace_vars or not self.trace_vars[tr].get():
                        continue
                    s = net.s[:, i, i]
                    d = np.abs(s - complex(e.xdata, e.ydata))
                    n = int(np.argmin(d))
                    if best is None or d[n] < best[0]:
                        best = (d[n], net.f[n], tr)
            if best:
                self._set_marker(k, best[1], best[2])
            return
        _, sc = self._unit()
        self._set_marker(k, float(e.xdata) * sc)

    def search(self, k: int, kind: str):
        m = self.markers[k]
        self.markers_changed()
        net = next(iter(self.visible().values()), None)
        if net is None:
            return
        ax = self.tabs["Magnitude"].ax
        _, sc = self._unit()
        lo, hi = ax.get_xlim()
        f = mk.extremum(net, m.trace, kind, lo * sc, hi * sc)      # within the visible (zoomed) range
        if f is not None:
            self._set_marker(k, f)

    def clear_markers(self):
        for on, fr, *_ in self.mk_vars:
            on.set(False)
            fr.set("")
        self.markers_changed()

    # ---------------------------------------------------------------- tool windows
    def _tool(self, key: str, make):
        """Show the tool window `key`; a window that is still open is brought to the front."""
        w = self.tools.get(key)
        if w is None or not w.isVisible():
            w = self.tools[key] = make()
        w.show()
        w.raise_()
        w.activateWindow()

    def _wizard(self, key: str, cls):
        self._tool(key, lambda: cls(*self._wizard_hooks(), start_dir=str(self.sch.parent.parent) if self.sch else ""))

    def open_editor(self, new: bool = False):
        """Schematic editor; it edits the loaded schematic, and this window follows when it is saved."""
        from .sch_editor import SchEditor
        path = None if new or self.sch is None or self.sch.suffix != ".kicad_sch" else self.sch
        ed = self.tools.get("editor")
        if ed is not None and ed.isVisible() and (new or path is not None and ed.doc.path != path):
            if new:
                ed.new()
            elif ed.may_drop():
                ed.load(path)
        self._tool("editor", lambda: SchEditor(path, self._edited, self._use_edited, str(self.sch.parent.parent) if self.sch else ""))

    def new_schematic(self):
        self.open_editor(new=True)

    def _edited(self, path: Path):
        """The editor saved a file."""
        if self.sch is not None and path.resolve() == self.sch:
            if not self.runner.busy:                 # else the file is read again with "Use in GEM" or Load
                self.after_load = ((), True)
                self.load()

    def _use_edited(self, path: Path):
        """The button "Use in GEM": show the schematic in this window, check it and generate the layout."""
        self.raise_()
        self.activateWindow()
        if self.runner.busy:
            qt.info(self, "GEM", "A job is running. Press \"Use in GEM\" again when it has finished.")
            return
        if self.sch is None or path.resolve() != self.sch:
            self._open(str(path))
        elif not self.loading and self.loaded_stamp != self._stamp():
            self.load()
        if self.loading:
            self.after_load = (JOBS_AFTER_EDIT, True)
        elif self.snap is not None:
            self.start_job(*JOBS_AFTER_EDIT)

    def _unsaved_edits(self):
        """The editor window, if it has changes of the loaded schematic that are not saved."""
        ed = self.tools.get("editor")
        ok = ed is not None and ed.isVisible() and ed.doc.dirty and ed.doc.path is not None and ed.doc.path.resolve() == self.sch
        return ed if ok else None

    def open_filter_wizard(self):
        from .filter_wizard import FilterWizard
        self._wizard("filter", FilterWizard)

    def open_coupler_wizard(self):
        from .coupler_wizard import CouplerWizard
        self._wizard("coupler", CouplerWizard)

    def open_antenna_wizard(self):
        from .antenna_wizard import AntennaWizard
        self._wizard("antenna", AntennaWizard)

    def open_match(self):
        from .match_wizard import MatchWindow
        self._wizard("match", MatchWindow)

    def open_txline(self):
        from .txline import TxLineWindow
        self._tool("txline", lambda: TxLineWindow(self._wizard_hooks()[0]))

    def open_lcsmith(self, ladder=None):
        from .lcsmith import LcSmithWindow
        if ladder is not None and "lcsmith" in self.tools:
            self.tools.pop("lcsmith").close()              # opened with a network: a new window
        self._tool("lcsmith", lambda: LcSmithWindow(ladder))

    def open_rfcalc(self):
        from .rfcalc import RfCalcWindow
        self._tool("rfcalc", lambda: RfCalcWindow(self.open_lcsmith))

    def _wizard_hooks(self):
        def get_sub():
            if self.snap is None:
                return None
            f = self.gui_fields()
            return f.subst_kind, dict(f.subst)

        def on_open(path: Path):
            self._open(str(path))
            self.raise_()
            self.activateWindow()
        return get_sub, on_open

    # ---------------------------------------------------------------- config
    def _load_cfg(self) -> dict:
        try:
            return json.loads(CONFIG.read_text())
        except (OSError, ValueError):
            return {}

    def _save_cfg(self):
        try:
            CONFIG.parent.mkdir(parents=True, exist_ok=True)
            ov = self._load_cfg().get("overlays", {})
            if self.sch is not None:
                ov.pop(str(self.sch), None)
                if self.overlays:
                    ov[str(self.sch)] = [[str(o.path), o.ports, bool(on.get()), color.get()]
                                         for o, on, _, color in self.overlays]
            CONFIG.write_text(json.dumps({"schematic": self.var_sch.get(), "out": self.var_out.get(),
                                          "mode": self.var_mode.get(), "overlays": dict(list(ov.items())[-30:]),
                                          "window": bytes(self.saveGeometry().toBase64()).decode()}, indent=1))
        except OSError:
            pass

    def closeEvent(self, e):
        if self.runner.busy:
            if not qt.ask(self, "GEM", "A job is running. Stop it and quit?"):
                e.ignore()
                return
        for w in self.tools.values():
            if not w.close():                            # the editor asks about unsaved changes
                e.ignore()
                return
        if self.runner.busy:
            self.runner.stop()
        self.timer.stop()
        self.tab_fields.stop()
        self._save_cfg()
        super().closeEvent(e)


def run(initial: str | None = None) -> int:
    return qt.run_window(lambda: App(initial), splash=True)

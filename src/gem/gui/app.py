"""GEM main window (tkinter + embedded matplotlib), spec §4.5 (M10).

Left: files, sweep, substrate, simulation and EM options, layout export,
extra overrides, actions with progress. Right: result tabs (magnitude,
phase, Smith, group delay), layout, mesh, schematic, log; below them plot
options and markers (M1-M4, delta mode, click-to-place, peak/min search).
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
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np

from ..units import Kind, UnitError, to_si
from . import markers as mk
from .fields_tab import FieldsTab, FieldsVar
from .radiation_tab import RadiationTab
from .model import EM_FIELDS, EM_HINTS, MODES, SUBST_FIELDS, Fields, Job, Snapshot, default_out, fields_from, find_schematic, overrides
from .progress import Progress, diagnostics
from .runner import Runner

CONFIG = Path.home() / ".config" / "gem" / "gui.json"
STYLES = {"circuit": "-", "EM": "--"}
PLOT_TABS = ("Magnitude", "Phase", "Smith", "Group delay")


# ---------------------------------------------------------------- image tab

class ImageView(ttk.Frame):
    """Scrollable image with fit / zoom (Pillow)."""

    def __init__(self, master, empty_text: str):
        super().__init__(master)
        bar = ttk.Frame(self)
        bar.pack(fill="x")
        for txt, cmd in (("Fit", self.fit), ("−", lambda: self.zoom(1 / 1.25)), ("+", lambda: self.zoom(1.25)),
                         ("1:1", lambda: self.set_scale(1.0))):
            ttk.Button(bar, text=txt, width=4, command=cmd).pack(side="left", padx=1, pady=1)
        self.info = ttk.Label(bar, text=empty_text)
        self.info.pack(side="left", padx=8)
        self.canvas = tk.Canvas(self, background="white", highlightthickness=0)
        xs = ttk.Scrollbar(self, orient="horizontal", command=self.canvas.xview)
        ys = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(xscrollcommand=xs.set, yscrollcommand=ys.set)
        ys.pack(side="right", fill="y")
        xs.pack(side="bottom", fill="x")
        self.canvas.pack(fill="both", expand=True)
        self.img = None
        self.photo = None
        self.scale = None          # None = fit to window
        self.empty_text = empty_text
        self.canvas.bind("<Configure>", lambda e: self.scale is None and self._render())
        self.canvas.bind("<Control-MouseWheel>", lambda e: self.zoom(1.25 if e.delta > 0 else 0.8))
        self.canvas.bind("<Control-Button-4>", lambda e: self.zoom(1.25))
        self.canvas.bind("<Control-Button-5>", lambda e: self.zoom(0.8))

    def load(self, path: Path | None) -> None:
        from PIL import Image
        if path is None or not Path(path).exists():
            self.img = None
            self.info.config(text=self.empty_text)
        else:
            with Image.open(path) as im:
                self.img = im.convert("RGB")
            ts = time.strftime("%H:%M:%S", time.localtime(Path(path).stat().st_mtime))
            self.info.config(text=f"{Path(path).name}  ({self.img.width}×{self.img.height}, {ts})")
        self._render()

    def fit(self):
        self.scale = None
        self._render()

    def set_scale(self, s: float):
        self.scale = s
        self._render()

    def zoom(self, k: float):
        self.set_scale(max(0.05, min(8.0, (self.scale or self._fit_scale()) * k)))

    def _fit_scale(self) -> float:
        if self.img is None:
            return 1.0
        w, h = max(self.canvas.winfo_width(), 50), max(self.canvas.winfo_height(), 50)
        return min(w / self.img.width, h / self.img.height)

    def _render(self):
        from PIL import Image, ImageTk
        self.canvas.delete("all")
        if self.img is None:
            self.canvas.create_text(20, 20, anchor="nw", text=self.empty_text, fill="gray40")
            return
        s = self.scale or self._fit_scale()
        w, h = max(1, int(self.img.width * s)), max(1, int(self.img.height * s))
        self.photo = ImageTk.PhotoImage(self.img.resize((w, h), Image.LANCZOS))
        self.canvas.create_image(0, 0, anchor="nw", image=self.photo)
        self.canvas.configure(scrollregion=(0, 0, w, h))


def scrollable(master, width: int = 430):
    """Vertically scrollable frame; returns the inner frame (its .master_frame goes into the parent)."""
    outer = ttk.Frame(master)
    canvas = tk.Canvas(outer, width=width, highlightthickness=0)
    sb = ttk.Scrollbar(outer, orient="vertical", command=canvas.yview)
    inner = ttk.Frame(canvas)
    inner.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all"),
                                                         width=inner.winfo_reqwidth()))
    canvas.create_window((0, 0), window=inner, anchor="nw")
    canvas.configure(yscrollcommand=sb.set)
    sb.pack(side="right", fill="y")
    canvas.pack(side="left", fill="both", expand=True)

    def wheel(e):
        canvas.yview_scroll(-1 if (getattr(e, "num", 0) == 4 or getattr(e, "delta", 0) > 0) else 1, "units")
    for w in (canvas, inner):
        w.bind("<Enter>", lambda e: (canvas.bind_all("<Button-4>", wheel), canvas.bind_all("<Button-5>", wheel),
                                     canvas.bind_all("<MouseWheel>", wheel)))
        w.bind("<Leave>", lambda e: (canvas.unbind_all("<Button-4>"), canvas.unbind_all("<Button-5>"),
                                     canvas.unbind_all("<MouseWheel>")))
    inner.master_frame = outer
    return inner


# ---------------------------------------------------------------- plot tab

class PlotTab(ttk.Frame):
    def __init__(self, master, smith: bool = False):
        super().__init__(master)
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(8, 5), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.smith = smith

    def busy_tool(self) -> bool:
        return bool(getattr(self.toolbar, "mode", ""))


# ---------------------------------------------------------------- main window

class App:
    def __init__(self, root: tk.Tk, initial: str | None = None):
        self.root = root
        root.title("GEM — KiCad RF circuit / openEMS")
        style = ttk.Style(root)
        if "clam" in style.theme_names():
            style.theme_use("clam")
        style.configure("Accent.TButton", font=("TkDefaultFont", 10, "bold"))
        self.q: queue.Queue = queue.Queue()
        self.runner = Runner(self.q)
        self.snap: Snapshot | None = None
        self.sch: Path | None = None
        self.results: dict = {}
        self.job: Job | None = None
        self.progress: Progress | None = None
        self.job_lines: list[str] = []
        self.t_start = 0.0
        self.markers = [mk.Marker(f"M{k + 1}") for k in range(mk.N_MARKERS)]
        self.trace_vars: dict[tuple[int, int], tk.BooleanVar] = {}
        cfg = self._load_cfg()
        root.geometry(cfg.get("geometry", "1500x950"))

        pw = ttk.PanedWindow(root, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = self._scrollable(pw)
        right = ttk.PanedWindow(pw, orient="vertical")
        pw.add(left.master_frame, weight=0)
        pw.add(right, weight=1)
        self._build_left(left)
        self._build_right(right)

        self.var_sch.set(initial or cfg.get("schematic", ""))
        self.var_out.set("" if initial else cfg.get("out", ""))
        self.var_mode.set(cfg.get("mode", "Circuit"))
        menu = tk.Menu(root)
        tools = tk.Menu(menu, tearoff=0)
        tools.add_command(label="Filter wizard…", command=self.open_filter_wizard)
        tools.add_command(label="Coupler wizard…", command=self.open_coupler_wizard)
        tools.add_command(label="Antenna wizard…", command=self.open_antenna_wizard)
        tools.add_separator()
        tools.add_command(label="Transistor matching…", command=self.open_match)
        tools.add_command(label="TX line calculator…", command=self.open_txline)
        menu.add_cascade(label="Tools", menu=tools)
        root.config(menu=menu)
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        root.after(100, self._poll)
        if initial:
            root.after(200, self.load)

    # ---------------------------------------------------------------- layout helpers
    def _scrollable(self, master):
        return scrollable(master)

    @staticmethod
    def _row(frame, r, label, widget, hint: str = ""):
        ttk.Label(frame, text=label).grid(row=r, column=0, sticky="w", padx=(4, 6), pady=1)
        widget.grid(row=r, column=1, sticky="we", pady=1)
        if hint:
            ttk.Label(frame, text=hint, foreground="gray40").grid(row=r, column=2, sticky="w", padx=4)

    # ---------------------------------------------------------------- left panel
    def _build_left(self, p):
        p.columnconfigure(0, weight=1)
        # files
        f = ttk.LabelFrame(p, text="Files")
        f.grid(row=0, column=0, sticky="we", padx=6, pady=4)
        f.columnconfigure(1, weight=1)
        self.var_sch, self.var_out = tk.StringVar(), tk.StringVar()
        ttk.Label(f, text="KiCad schematic").grid(row=0, column=0, sticky="w", padx=4)
        ttk.Entry(f, textvariable=self.var_sch).grid(row=0, column=1, columnspan=3, sticky="we", padx=2)
        ttk.Button(f, text="File…", command=self.browse_sch).grid(row=1, column=1, sticky="w", padx=2, pady=2)
        ttk.Button(f, text="Folder…", command=self.browse_sch_dir).grid(row=1, column=2, sticky="w", padx=2)
        ttk.Button(f, text="Load", style="Accent.TButton", command=self.load).grid(row=1, column=3, sticky="e", padx=2)
        ttk.Label(f, text="Output directory").grid(row=2, column=0, sticky="w", padx=4)
        ttk.Entry(f, textvariable=self.var_out).grid(row=2, column=1, columnspan=3, sticky="we", padx=2)
        ttk.Button(f, text="Browse…", command=self.browse_out).grid(row=3, column=1, sticky="w", padx=2, pady=2)
        ttk.Label(f, text="(blank: <name>.gem next to the schematic)", foreground="gray40").grid(
            row=3, column=2, columnspan=2, sticky="w")
        ttk.Button(f, text="Filter wizard…", command=self.open_filter_wizard).grid(
            row=4, column=1, sticky="w", padx=2, pady=2)
        ttk.Button(f, text="Coupler wizard…", command=self.open_coupler_wizard).grid(
            row=4, column=2, sticky="w", padx=2, pady=2)
        ttk.Button(f, text="Antenna wizard…", command=self.open_antenna_wizard).grid(
            row=4, column=3, sticky="w", padx=2, pady=2)
        ttk.Button(f, text="Transistor matching…", command=self.open_match).grid(
            row=5, column=2, columnspan=2, sticky="w", padx=2, pady=2)
        ttk.Button(f, text="TX line calculator…", command=self.open_txline).grid(
            row=5, column=1, sticky="w", padx=2, pady=2)

        # sweep
        s = ttk.LabelFrame(p, text="Frequency sweep (from SP; edit to override)")
        s.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        s.columnconfigure(1, weight=1)
        self.var_fstart, self.var_fstop, self.var_count = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.var_count_mode, self.var_model = tk.StringVar(value="points"), tk.StringVar(value="hammerstad")
        self._row(s, 0, "Start", ttk.Entry(s, textvariable=self.var_fstart, width=14), "e.g. 10MHz")
        self._row(s, 1, "Stop", ttk.Entry(s, textvariable=self.var_fstop, width=14), "e.g. 6GHz")
        rb = ttk.Frame(s)
        ttk.Radiobutton(rb, text="Points", value="points", variable=self.var_count_mode,
                        command=self._count_mode_changed).pack(side="left")
        ttk.Radiobutton(rb, text="Step", value="step", variable=self.var_count_mode,
                        command=self._count_mode_changed).pack(side="left")
        rb.grid(row=2, column=0, sticky="w", padx=2)
        ttk.Entry(s, textvariable=self.var_count, width=14).grid(row=2, column=1, sticky="we")
        self.lbl_sweep = ttk.Label(s, text="", foreground="gray40")
        self.lbl_sweep.grid(row=2, column=2, sticky="w", padx=4)
        for v in (self.var_fstart, self.var_fstop, self.var_count):
            v.trace_add("write", lambda *a: self._sweep_info())
        self._row(s, 3, "Circuit models", ttk.Combobox(s, textvariable=self.var_model, state="readonly", width=12,
                                                       values=("hammerstad", "ideal")))
        ttk.Button(s, text="Reset all fields to schematic", command=self.reset_fields).grid(
            row=4, column=0, columnspan=3, sticky="w", padx=2, pady=2)

        # substrate
        b = ttk.LabelFrame(p, text="Substrate (edit to override)")
        b.grid(row=2, column=0, sticky="we", padx=6, pady=4)
        b.columnconfigure(1, weight=1)
        self.var_sub_ref, self.var_sub_kind = tk.StringVar(), tk.StringVar()
        self.cb_sub = ttk.Combobox(b, textvariable=self.var_sub_ref, state="readonly", width=10)
        self.cb_sub.bind("<<ComboboxSelected>>", lambda e: self._fill_substrate())
        self._row(b, 0, "Substrate", self.cb_sub)
        cb_kind = ttk.Combobox(b, textvariable=self.var_sub_kind, state="readonly", width=10, values=("MSUB", "MSUBW"))
        self.cb_sub_kind = cb_kind
        cb_kind.bind("<<ComboboxSelected>>", lambda e: self._kind_changed())
        self._row(b, 1, "Dielectric model", cb_kind, "MSUBW = wideband")
        self.sub_vars = {k: tk.StringVar() for k in SUBST_FIELDS}
        self.sub_entries = {}
        hints = {"Er": "at Fref", "H": "thickness", "T": "copper", "TanD": "at Fref", "Fref": "MSUBW only"}
        for r, k in enumerate(SUBST_FIELDS, 2):
            e = ttk.Entry(b, textvariable=self.sub_vars[k], width=14)
            self.sub_entries[k] = e
            self._row(b, r, k, e, hints[k])
        self.lbl_stack = ttk.Label(b, text="", foreground="gray30", wraplength=380, justify="left")
        self.lbl_stack.grid(row=len(SUBST_FIELDS) + 2, column=0, columnspan=3, sticky="w", padx=4)

        # simulation + EM
        m = ttk.LabelFrame(p, text="Simulation")
        m.grid(row=3, column=0, sticky="we", padx=6, pady=4)
        m.columnconfigure(1, weight=1)
        self.var_mode = tk.StringVar(value="Circuit")
        self._row(m, 0, "Run", ttk.Combobox(m, textvariable=self.var_mode, state="readonly", width=14,
                                            values=tuple(MODES)))
        em = ttk.LabelFrame(p, text="EM simulation (openEMS)")
        em.grid(row=4, column=0, sticky="we", padx=6, pady=4)
        em.columnconfigure(1, weight=1)
        self.em_vars: dict[str, tk.Variable] = {}
        for r, (name, label, kind, choices) in enumerate(EM_FIELDS):
            if kind == "check":
                v = tk.BooleanVar(value=True)
                ttk.Checkbutton(em, text=label, variable=v).grid(row=r, column=0, columnspan=2, sticky="w", padx=4)
                if name in EM_HINTS:                # e.g. Animate: warn about the file size
                    ttk.Label(em, text=EM_HINTS[name], foreground="#b05000").grid(
                        row=r, column=2, sticky="w", padx=4)
            elif kind == "fields":                  # EMSETUP Fields: checkbox + frequencies (extra run time)
                v = FieldsVar()
                ttk.Checkbutton(em, text=label, variable=v.on).grid(row=r, column=0, sticky="w", padx=4)
                ttk.Entry(em, textvariable=v.freqs, width=12).grid(row=r, column=1, sticky="we", pady=1)
                ttk.Label(em, text="blank: centre", foreground="gray40").grid(row=r, column=2, sticky="w", padx=4)
            else:
                v = tk.StringVar()
                if kind == "entry":
                    w = ttk.Entry(em, textvariable=v, width=12)
                else:
                    w = ttk.Combobox(em, textvariable=v, values=choices, width=10,
                                     state="readonly" if kind == "combo" else "normal")
                self._row(em, r, label, w)
            self.em_vars[name] = v
        self.var_fast = tk.BooleanVar(value=False)
        ttk.Checkbutton(em, text="Fast smoke mode (coarse mesh, -20 dB)", variable=self.var_fast).grid(
            row=len(EM_FIELDS), column=0, columnspan=2, sticky="w", padx=4)

        # layout / footprint
        lf = ttk.LabelFrame(p, text="Layout / KiCad footprint export")
        lf.grid(row=5, column=0, sticky="we", padx=6, pady=4)
        lf.columnconfigure(1, weight=1)
        self.var_fp, self.var_mask = tk.BooleanVar(value=True), tk.StringVar(value="open")
        self.var_portpad, self.var_fpname = tk.StringVar(value="0.5mm"), tk.StringVar()
        ttk.Checkbutton(lf, text="Write KiCad footprint + symbol", variable=self.var_fp).grid(
            row=0, column=0, columnspan=2, sticky="w", padx=4)
        self._row(lf, 1, "Solder mask on RF copper", ttk.Combobox(lf, textvariable=self.var_mask, state="readonly",
                                                                  width=10, values=("open", "covered")))
        self._row(lf, 2, "Port pad length", ttk.Entry(lf, textvariable=self.var_portpad, width=12))
        self._row(lf, 3, "Footprint name", ttk.Entry(lf, textvariable=self.var_fpname, width=12), "blank: schematic")

        # extra overrides
        xo = ttk.LabelFrame(p, text="Extra overrides (one 'TARGET: Key=value' per line)")
        xo.grid(row=6, column=0, sticky="we", padx=6, pady=4)
        self.txt_extra = tk.Text(xo, height=3, width=48, font="TkFixedFont")
        self.txt_extra.pack(fill="x", padx=2, pady=2)

        # actions
        a = ttk.LabelFrame(p, text="Run")
        a.grid(row=7, column=0, sticky="we", padx=6, pady=4)
        bb = ttk.Frame(a)
        bb.pack(fill="x")
        self.btns = {}
        for key, txt, cmd in (("check", "Check", lambda: self.start_job("check")),
                              ("layout", "Layout", lambda: self.start_job("layout")),
                              ("mesh", "Mesh preview", lambda: self.start_job("mesh")),
                              ("sim", "Start", lambda: self.start_job("sim"))):
            b_ = ttk.Button(bb, text=txt, command=cmd, style="Accent.TButton" if key == "sim" else "TButton")
            b_.pack(side="left", padx=2, pady=2)
            self.btns[key] = b_
        self.btn_stop = ttk.Button(bb, text="Stop", command=self.stop, state="disabled")
        self.btn_stop.pack(side="left", padx=2)
        self.pbar = ttk.Progressbar(a, maximum=1000, mode="determinate")
        self.pbar.pack(fill="x", padx=4, pady=2)
        self.lbl_status = ttk.Label(a, text="load a schematic", wraplength=400)
        self.lbl_status.pack(fill="x", padx=4, pady=(0, 4))

    # ---------------------------------------------------------------- right side
    def _build_right(self, pw):
        self.nb = ttk.Notebook(pw)
        pw.add(self.nb, weight=4)
        self.tabs: dict[str, PlotTab] = {}
        for name in PLOT_TABS:
            t = PlotTab(self.nb, smith=name == "Smith")
            self.nb.add(t, text=name)
            self.tabs[name] = t
            t.canvas.mpl_connect("button_press_event", lambda e, n=name: self.on_plot_click(n, e))
        self.img_layout = ImageView(self.nb, "no layout yet (Layout / Mesh preview / EM)")
        self.img_mesh = ImageView(self.nb, "no mesh yet (Mesh preview or EM run)")
        self.img_sch = ImageView(self.nb, "schematic image appears after loading")
        self.tab_fields = FieldsTab(self.nb)
        self.tab_rad = RadiationTab(self.nb)
        for v, n in ((self.img_layout, "Layout"), (self.img_mesh, "Mesh"), (self.tab_fields, "3D results"),
                     (self.tab_rad, "Radiation"),
                     (self.img_sch, "Schematic")):
            self.nb.add(v, text=n)
        lg = ttk.Frame(self.nb)
        self.txt_log = tk.Text(lg, font="TkFixedFont", wrap="none", state="disabled")
        ys = ttk.Scrollbar(lg, orient="vertical", command=self.txt_log.yview)
        xs = ttk.Scrollbar(lg, orient="horizontal", command=self.txt_log.xview)
        self.txt_log.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        ys.pack(side="right", fill="y")
        xs.pack(side="bottom", fill="x")
        self.txt_log.pack(fill="both", expand=True)
        for tag, col in (("error", "#b00020"), ("warning", "#b36b00"), ("cmd", "#1f4e9e"), ("info", "gray35")):
            self.txt_log.tag_configure(tag, foreground=col)
        self.nb.add(lg, text="Log")

        bottom = ttk.Frame(pw)
        pw.add(bottom, weight=1)
        # plot options
        po = ttk.LabelFrame(bottom, text="Plot")
        po.pack(fill="x", padx=4, pady=2)
        self.frm_traces = ttk.Frame(po)
        self.frm_traces.pack(side="left", padx=4)
        ttk.Label(self.frm_traces, text="Traces: (load results)").pack(side="left")
        self.var_show_c, self.var_show_e = tk.BooleanVar(value=True), tk.BooleanVar(value=True)
        self.var_unit, self.var_ymin, self.var_unwrap = tk.StringVar(value="auto"), tk.StringVar(value="-60"), tk.BooleanVar()
        opt = ttk.Frame(po)
        opt.pack(side="right", padx=4)
        ttk.Checkbutton(opt, text="circuit", variable=self.var_show_c, command=self.redraw).pack(side="left")
        ttk.Checkbutton(opt, text="EM", variable=self.var_show_e, command=self.redraw).pack(side="left")
        ttk.Label(opt, text="  unit").pack(side="left")
        cb = ttk.Combobox(opt, textvariable=self.var_unit, values=("auto", "MHz", "GHz"), width=5, state="readonly")
        cb.pack(side="left")
        cb.bind("<<ComboboxSelected>>", lambda e: self.redraw())
        ttk.Label(opt, text="  dB min").pack(side="left")
        e = ttk.Entry(opt, textvariable=self.var_ymin, width=5)
        e.pack(side="left")
        e.bind("<Return>", lambda ev: self.redraw())
        ttk.Checkbutton(opt, text="unwrap phase", variable=self.var_unwrap, command=self.redraw).pack(side="left")
        ttk.Button(opt, text="Reload results", command=self.load_results).pack(side="left", padx=4)

        # markers
        mf = ttk.LabelFrame(bottom, text="Markers (click a plot to place the active marker)")
        mf.pack(fill="both", expand=True, padx=4, pady=2)
        grid = ttk.Frame(mf)
        grid.pack(side="left", anchor="n", padx=2)
        self.var_active = tk.StringVar(value="M1")
        self.mk_vars = []
        for c, h in enumerate(("active", "on", "frequency", "trace", "", "")):
            ttk.Label(grid, text=h, foreground="gray40").grid(row=0, column=c)
        for r, m in enumerate(self.markers, 1):
            on, fr, tr = tk.BooleanVar(), tk.StringVar(), tk.StringVar(value="S21")
            ttk.Radiobutton(grid, text=m.name, value=m.name, variable=self.var_active).grid(row=r, column=0, sticky="w")
            ttk.Checkbutton(grid, variable=on, command=self.markers_changed).grid(row=r, column=1)
            ent = ttk.Entry(grid, textvariable=fr, width=12)
            ent.grid(row=r, column=2, padx=2)
            ent.bind("<Return>", lambda e: self.markers_changed())
            ent.bind("<FocusOut>", lambda e: self.markers_changed())
            cbt = ttk.Combobox(grid, textvariable=tr, width=5, state="readonly", values=("S11", "S21"))
            cbt.grid(row=r, column=3)
            cbt.bind("<<ComboboxSelected>>", lambda e: self.markers_changed())
            ttk.Button(grid, text="max", width=4, command=lambda k=r - 1: self.search(k, "max")).grid(row=r, column=4)
            ttk.Button(grid, text="min", width=4, command=lambda k=r - 1: self.search(k, "min")).grid(row=r, column=5)
            self.mk_vars.append((on, fr, tr, cbt))
        dl = ttk.Frame(grid)
        dl.grid(row=len(self.markers) + 1, column=0, columnspan=6, sticky="w", pady=2)
        self.var_delta, self.var_ref = tk.BooleanVar(), tk.StringVar(value="M1")
        ttk.Checkbutton(dl, text="Delta mode, reference", variable=self.var_delta,
                        command=self.markers_changed).pack(side="left")
        cr = ttk.Combobox(dl, textvariable=self.var_ref, values=[m.name for m in self.markers], width=4, state="readonly")
        cr.pack(side="left")
        cr.bind("<<ComboboxSelected>>", lambda e: self.markers_changed())
        ttk.Button(dl, text="Clear", command=self.clear_markers).pack(side="left", padx=6)
        self.txt_mk = tk.Text(mf, height=8, font="TkFixedFont", wrap="none", state="disabled")
        self.txt_mk.pack(side="left", fill="both", expand=True, padx=4)

    # ---------------------------------------------------------------- files
    def browse_sch(self):
        p = filedialog.askopenfilename(title="KiCad schematic", filetypes=[
            ("KiCad schematic", "*.kicad_sch"), ("GEM design", "*.gem.json"), ("all files", "*")])
        if p:
            self.var_sch.set(p)
            self.var_out.set("")
            self.load()

    def browse_sch_dir(self):
        p = filedialog.askdirectory(title="Folder with the KiCad schematic")
        if p:
            self.var_sch.set(p)
            self.var_out.set("")
            self.load()

    def browse_out(self):
        p = filedialog.askdirectory(title="Output directory")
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
            messagebox.showerror("GEM", str(e))
            return
        self.sch = sch
        self.var_sch.set(str(sch))
        if not self.var_out.get().strip():
            self.var_out.set(str(default_out(sch)))
        self.status(f"loading {sch.name} …")
        self.log(f"=== load {sch}", "cmd")
        self.pbar.configure(mode="indeterminate")
        self.pbar.start(12)

        def work():
            try:
                from ..checks import check_design
                from ..cli import load_design
                d, diags = load_design(sch)
                diags = diags + check_design(d)
                self.q.put(("loaded", d, diags))
            except Exception as e:           # noqa: BLE001 - shown to the user
                self.q.put(("loaderr", f"{type(e).__name__}: {e}"))
        threading.Thread(target=work, daemon=True).start()
        self.render_schematic()

    def _loaded(self, d, diags):
        self.pbar.stop()
        self.pbar.configure(mode="determinate", value=0)
        self.snap = Snapshot.of(d)
        self.reset_fields()
        for x in diags:
            self.log(str(x), x.level)
        errs = [str(x) for x in diags if x.level == "error"]
        warns = [str(x) for x in diags if x.level == "warning"]
        self.status(f"{d.name}: {len(d.elements)} elements, {len(d.ports)} ports, "
                    f"{len(errs)} error(s), {len(warns)} warning(s)")
        self._save_cfg()
        self.load_results()
        self.load_images()
        if errs:
            messagebox.showerror("GEM: schematic errors", "\n".join(errs[:20]))
        elif warns:
            messagebox.showwarning("GEM: warnings", "\n".join(warns[:20]))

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
            if isinstance(v, tk.BooleanVar):
                v.set(f.em.get(name, "1") not in ("0", ""))
            else:
                v.set(f.em.get(name, ""))
        self.cb_sub.configure(values=list(self.snap.substrates))
        self.var_sub_ref.set(f.subst_ref)
        self._fill_substrate()
        ports = self.snap.ports
        traces = [f"S{i}{j}" for j in ports for i in ports]
        for on, fr, tr, cbt in self.mk_vars:
            cbt.configure(values=traces)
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
        self.sub_entries["Fref"].configure(state="normal" if self.var_sub_kind.get() == "MSUBW" else "disabled")
        stk = self.var_sub_kind.get() == "STACKUP"     # stackup: H, Er, TanD are '/' lists; Gnd via overrides
        self.cb_sub_kind.configure(state="disabled" if stk else "readonly")
        if hasattr(self, "lbl_stack"):
            text = ""
            if stk and self.snap is not None:
                _, p = self.snap.substrates.get(self.var_sub_ref.get(), ("", {}))
                text = f"STACKUP: Gnd={p.get('Gnd', '')}; H/Er/TanD per dielectric, e.g. 0.2mm/0.5mm (top to bottom)"
            self.lbl_stack.configure(text=text)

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
        self.lbl_sweep.configure(text=txt)

    def gui_fields(self) -> Fields:
        f = Fields(fstart=self.var_fstart.get(), fstop=self.var_fstop.get(), count_mode=self.var_count_mode.get(),
                   count=self.var_count.get(), model=self.var_model.get(), subst_ref=self.var_sub_ref.get(),
                   subst_kind=self.var_sub_kind.get())
        for name, *_ in EM_FIELDS:
            v = self.em_vars[name]
            f.em[name] = ("1" if v.get() else "0") if isinstance(v, tk.BooleanVar) else v.get()
        for k in SUBST_FIELDS:
            if k == "Fref" and self.var_sub_kind.get() != "MSUBW":
                continue
            f.subst[k] = self.sub_vars[k].get()
        f.extra = self.txt_extra.get("1.0", "end").splitlines()
        return f

    # ---------------------------------------------------------------- jobs
    def start_job(self, action: str):
        if self.runner.busy:
            return
        if self.snap is None or self.sch is None:
            messagebox.showinfo("GEM", "Load a schematic first.")
            return
        try:
            ov = overrides(self.snap, self.gui_fields())
        except UnitError as e:
            messagebox.showerror("GEM: invalid field", str(e))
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
        self.log("=== gem " + " ".join(shlex.quote(c) for c in cmd[4:]), "cmd")
        if ov:
            self.log("overrides: " + " | ".join(ov), "info")
        try:
            self.runner.start(cmd, self.job.out_dir, cwd=self.sch.parent)
        except (OSError, RuntimeError) as e:
            messagebox.showerror("GEM", f"cannot start: {e}")
            return
        self.t_start = time.time()
        self._busy(True)
        if not self.progress.determinate:
            self.pbar.configure(mode="indeterminate")
            self.pbar.start(12)
        else:
            self.pbar.configure(mode="determinate", value=0)
        self.status(self.progress.status)
        if action == "sim" and mode != "circuit":
            self.nb.select(self.nb.tabs()[-1])            # follow the log during EM

    def stop(self):
        if self.runner.busy and messagebox.askyesno("GEM", "Stop the running job?"):
            self.log("=== stopped by user", "warning")
            self.runner.stop()

    def _busy(self, on: bool):
        for b in self.btns.values():
            b.configure(state="disabled" if on else "normal")
        self.btn_stop.configure(state="normal" if on else "disabled")

    def _done(self, rc: int):
        job, prog = self.job, self.progress
        prog.done(rc == 0)
        self.pbar.stop()
        self.pbar.configure(mode="determinate", value=1000 if rc == 0 else self.pbar["value"])
        self._busy(False)
        dt = time.time() - self.t_start
        self.status(f"{job.action} {'finished' if rc == 0 else f'failed (exit {rc})'} in {dt:.0f} s")
        self.log(f"=== {job.action} exit {rc}, {dt:.1f} s", "cmd" if rc == 0 else "error")
        if job.action in ("sim",):
            self.load_results()
        if job.action in ("layout", "mesh") or (job.action == "sim" and job.mode != "circuit"):
            self.load_images()
            self.nb.select(self.img_mesh if job.action == "mesh" else
                           self.img_layout if job.action == "layout" else self.tabs["Magnitude"])
        elif job.action == "sim":
            self.nb.select(self.tabs["Magnitude"])
        errs, warns = diagnostics(self.job_lines)
        if rc != 0 and not errs:
            errs = [ln for ln in self.job_lines[-12:]] or [f"exit code {rc}"]
        if errs:
            messagebox.showerror(f"GEM: {job.action} errors", "\n".join(errs[:20]))
        elif warns:
            messagebox.showwarning(f"GEM: {job.action} warnings", "\n".join(warns[:20]))

    # ---------------------------------------------------------------- queue / log
    def _poll(self):
        try:
            while True:
                msg = self.q.get_nowait()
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
                    self._loaded(msg[1], msg[2])
                elif kind == "loaderr":
                    self.pbar.stop()
                    self.log(msg[1], "error")
                    self.status("load failed")
                    messagebox.showerror("GEM: cannot load", msg[1])
                elif kind == "schimg":
                    self.img_sch.load(msg[1])
                elif kind == "schimgerr":
                    self.log(f"schematic image: {msg[1]}", "warning")
        except queue.Empty:
            pass
        if self.runner.busy and self.progress:
            if self.progress.determinate:
                self.pbar.configure(value=int(self.progress.frac * 1000))
            self.status(f"{self.progress.status}  —  {time.time() - self.t_start:.0f} s")
        self.root.after(150, self._poll)

    def log(self, text: str, tag: str | None = None):
        self.txt_log.configure(state="normal")
        self.txt_log.insert("end", text + "\n", (tag,) if tag in ("error", "warning", "cmd", "info") else ())
        self.txt_log.see("end")
        self.txt_log.configure(state="disabled")

    def status(self, text: str):
        self.lbl_status.configure(text=text)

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
                                   check=True, capture_output=True, timeout=60)
                    subprocess.run(["pdftoppm", "-png", "-r", "150", "-singlefile", str(pdf), str(out / "schematic")],
                                   check=True, capture_output=True, timeout=60)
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

    def _trace_boxes(self):
        for w in self.frm_traces.winfo_children():
            w.destroy()
        n = max((net.nports for net in self.results.values()), default=0)
        if not n:
            ttk.Label(self.frm_traces, text="Traces: (no results yet)").pack(side="left")
            return
        ttk.Label(self.frm_traces, text="Traces:").pack(side="left")
        old = {k: v.get() for k, v in self.trace_vars.items()}
        self.trace_vars = {}
        default = {(i, 0) for i in range(n)} | ({(1, 1)} if n > 1 else set())
        for j in range(n):
            for i in range(n):
                v = tk.BooleanVar(value=old.get((i, j), (i, j) in default))
                ttk.Checkbutton(self.frm_traces, text=f"S{i + 1}{j + 1}", variable=v, command=self.redraw).pack(side="left")
                self.trace_vars[(i, j)] = v

    def visible(self) -> dict:
        out = {}
        if self.var_show_c.get() and "circuit" in self.results:
            out["circuit"] = self.results["circuit"]
        if self.var_show_e.get() and "EM" in self.results:
            out["EM"] = self.results["EM"]
        return out

    def _unit(self):
        fmax = max((n.f[-1] for n in self.results.values()), default=1e9)
        u = self.var_unit.get()
        u = u if u != "auto" else ("GHz" if fmax >= 2e9 else "MHz")
        return u, {"MHz": 1e6, "GHz": 1e9}[u]

    def redraw(self):
        res = self.visible()
        traces = [t for t, v in self.trace_vars.items() if v.get()]
        unit, sc = self._unit()
        colors = [f"C{k}" for k in range(10)]
        try:
            ymin = float(self.var_ymin.get())
        except ValueError:
            ymin = -60.0
        for name, tab in self.tabs.items():
            fig = tab.fig
            fig.clf()
            ax = tab.ax = fig.add_subplot(111)
            if name == "Smith":
                from .smith import draw_grid
                draw_grid(ax)
            for k, (label, net) in enumerate(res.items()):
                f = net.f / sc
                for c, t in enumerate(traces):
                    i, j = t
                    if i >= net.nports or j >= net.nports:
                        continue
                    kw = dict(color=colors[c % 10], ls=STYLES.get(label, "-"), lw=1.3,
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
            fig.tight_layout()
            tab.canvas.draw_idle()
        self._readout()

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
                fc = "k" if k == 0 else "white"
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
                ax.plot([x], [y], marker="v", ms=9, mfc=fc, mec="k", zorder=5)
                ax.annotate(lab, (x, y), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8,
                            fontweight="bold", zorder=6)

    def _readout(self):
        lines = mk.readout(self.markers, self.visible(), self.var_delta.get(), self.var_ref.get())
        self.txt_mk.configure(state="normal")
        self.txt_mk.delete("1.0", "end")
        self.txt_mk.insert("end", "\n".join(lines) if lines else "no markers (tick 'on' and enter a frequency, "
                                                                    "or click a plot)")
        self.txt_mk.configure(state="disabled")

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
        if e.inaxes is None or t.busy_tool() or e.button != 1 or not self.results:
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

    # ---------------------------------------------------------------- wizards
    def open_filter_wizard(self):
        from .filter_wizard import FilterWizard
        self.wizard = FilterWizard(self.root, *self._wizard_hooks(),
                                   start_dir=str(self.sch.parent.parent) if self.sch else "")

    def open_coupler_wizard(self):
        from .coupler_wizard import CouplerWizard
        self.coupler_wizard = CouplerWizard(self.root, *self._wizard_hooks(),
                                            start_dir=str(self.sch.parent.parent) if self.sch else "")

    def open_match(self):
        from .match_wizard import MatchWindow
        self.match = MatchWindow(self.root, *self._wizard_hooks(),
                                 start_dir=str(self.sch.parent.parent) if self.sch else "")

    def open_txline(self):
        from .txline import TxLineWindow
        self.txline = TxLineWindow(self.root, self._wizard_hooks()[0])

    def open_antenna_wizard(self):
        from .antenna_wizard import AntennaWizard
        self.antenna_wizard = AntennaWizard(self.root, *self._wizard_hooks(),
                                            start_dir=str(self.sch.parent.parent) if self.sch else "")

    def _wizard_hooks(self):
        def get_sub():
            if self.snap is None:
                return None
            f = self.gui_fields()
            return f.subst_kind, dict(f.subst)

        def on_open(path: Path):
            self.var_sch.set(str(path))
            self.var_out.set("")
            self.load()
            self.root.lift()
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
            CONFIG.write_text(json.dumps({"schematic": self.var_sch.get(), "out": self.var_out.get(),
                                          "mode": self.var_mode.get(), "geometry": self.root.geometry()}, indent=1))
        except OSError:
            pass

    def on_close(self):
        if self.runner.busy:
            if not messagebox.askyesno("GEM", "A job is running. Stop it and quit?"):
                return
            self.runner.stop()
        self._save_cfg()
        self.root.destroy()


def run(initial: str | None = None) -> int:
    root = tk.Tk()
    App(root, initial)
    root.mainloop()
    return 0

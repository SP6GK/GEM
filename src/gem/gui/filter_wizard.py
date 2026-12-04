"""Filter wizard window (spec §14.6): specification, implementation options and substrate on the
left; response (lumped / ideal / GEM circuit model), element table, KiCad schematic preview and
layout on the right. Export writes a GEM schematic and can open it in the main window.

Limit-mask mode (§14.8): the user enters limits; *Find filter* searches topology (unless one is
chosen), approximation and order; the response plot shows the mask with the chosen candidate's
lumped, ideal and GEM curves, and the candidate list lets the user switch between the ranked designs."""
from __future__ import annotations

import queue
import shutil
import subprocess
import tempfile
import threading
import tkinter as tk
import warnings
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Callable

import numpy as np

from ..units import Kind, UnitError, to_si
from ..synth import filter as F
from ..synth import mask as M
from ..synth import report as R


class _Cancelled(Exception):
    """A newer edit superseded this synthesis."""

TYPES = {"Lowpass": "lowpass", "Highpass": "highpass", "Bandpass": "bandpass", "Bandstop": "bandstop"}
AUTO_IMPL = "Automatic (all topologies)"
AUTO_APPROX = "Automatic (Chebyshev / Butterworth)"
MASK_EXAMPLE = """# one limit per line: S21|S11  >=|<=  level dB  f1..f2   (bare numbers: MHz)
S21 >= -8 dB 1.9GHz..2.1GHz
S11 <= -12 dB 1.9GHz..2.1GHz
S21 <= -30 dB 0..1.6GHz
S21 <= -30 dB 2.45GHz..3.5GHz
"""
SUB_FIELDS = ("Er", "H", "T", "TanD", "Fref")
SUB_DEFAULT = {"Er": "4.4", "H": "1.6mm", "T": "35um", "TanD": "0.02", "Fref": "1GHz"}


def parse_spec(v: dict[str, str], opts: dict[str, str]) -> F.FilterSpec:
    """Field texts -> FilterSpec (raises ValueError with a readable message)."""
    resp = TYPES[v["type"]]
    impl = next(i for i in F.implementations(resp) if i.title == v["impl"])

    def q(key, kind, what):
        try:
            return to_si(v[key], kind)
        except (UnitError, ValueError) as e:
            raise ValueError(f"{what}: {e}") from None
    f0 = q("f0", Kind.FREQ, "f0") if resp in ("bandpass", "bandstop") else 2e9
    bw_txt = v["bw"].strip()
    if resp in ("bandpass", "bandstop"):
        if bw_txt.endswith("%"):
            try:
                bw = float(bw_txt[:-1]) / 100 * f0
            except ValueError:
                raise ValueError(f"BW: cannot read '{bw_txt}'") from None
        else:
            bw = q("bw", Kind.FREQ, "BW")
    else:
        bw = 0.2e9
    try:
        order = int(v["order"])
    except ValueError:
        raise ValueError(f"order: '{v['order']}' is not an integer") from None
    try:
        ripple = float(v["ripple"])
    except ValueError:
        raise ValueError(f"ripple: '{v['ripple']}' is not a number") from None
    approx = next((k for k, t in F.APPROXIMATIONS.items() if t == v["approx"]), v["approx"])
    return F.FilterSpec(response=resp, impl=impl.key, approx=approx, order=order, ripple_db=ripple,
                        fc=q("fc", Kind.FREQ, "fc") if resp in ("lowpass", "highpass") else 1e9, f0=f0, bw=bw,
                        z0=q("z0", Kind.RES, "Z0"), feed=q("feed", Kind.LENGTH, "feed"),
                        w_min=q("wmin", Kind.LENGTH, "min W"), s_min=q("smin", Kind.LENGTH, "min S"),
                        options=F.parse_options(impl, {k: t for k, t in opts.items() if t.strip()}))


def substrate_text(kind: str, fields: dict[str, str]) -> str:
    keys = SUB_FIELDS if kind == "MSUBW" else SUB_FIELDS[:-1]
    return ", ".join(f"{k}={fields[k].strip()}" for k in keys if fields.get(k, "").strip())


class FilterWizard:
    def __init__(self, master, get_substrate: Callable[[], tuple[str, dict[str, str]] | None] | None = None,
                 on_open: Callable[[Path], None] | None = None, out_dir: str = "", start_dir: str = ""):
        self.top = tk.Toplevel(master)
        self.top.title("GEM — Filter wizard")
        self.top.geometry("1400x900")
        self.get_substrate, self.on_open = get_substrate, on_open
        self.start_dir = start_dir or str(Path.cwd())
        self.q: queue.Queue = queue.Queue()
        self.gen = 0
        self.design: F.FilterDesign | None = None
        self.curves: dict = {}
        self.tmp = Path(tempfile.mkdtemp(prefix="gem_wizard_"))
        self._after = None
        self.opt_vars: dict[str, tk.StringVar] = {}
        self.mode = tk.StringVar(value="spec")
        self.mask: M.Mask | None = None
        self.mask_result: M.Result | None = None
        self.mask_cands: list[M.Candidate] = []

        from .app import scrollable
        pw = ttk.PanedWindow(self.top, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = scrollable(pw, 470)
        rp = ttk.PanedWindow(pw, orient="vertical")
        right = ttk.Notebook(rp)
        pw.add(left.master_frame, weight=0)
        pw.add(rp, weight=1)
        rp.add(right, weight=5)
        mf = ttk.LabelFrame(rp, text="Messages")
        rp.add(mf, weight=1)
        self.msg = tk.Text(mf, height=7, wrap="word", font="TkDefaultFont")
        self.msg.pack(fill="both", expand=True)
        for lv, col in (("error", "#b00020"), ("warning", "#a05a00"), ("info", "gray25"), ("ok", "#106010")):
            self.msg.tag_configure(lv, foreground=col)
        self._build_left(left)
        self._build_right(right)
        self.nb = right
        self.out_var.set(out_dir)
        self.fr_mask.grid_remove()
        self.type_changed()
        if get_substrate:
            self.sub_from_gem(quiet=True)
        self.top.protocol("WM_DELETE_WINDOW", self.close)
        self.top.after(120, self._poll)
        self.schedule()

    # ------------------------------------------------------------------ widgets
    def _var(self, value="", trace=True) -> tk.StringVar:
        v = tk.StringVar(value=value)
        if trace:
            v.trace_add("write", lambda *_: self.schedule())
        return v

    @staticmethod
    def _row(frame, r, label, widget, hint=""):
        ttk.Label(frame, text=label).grid(row=r, column=0, sticky="w", padx=(4, 6), pady=1)
        widget.grid(row=r, column=1, sticky="we", pady=1)
        if hint:
            ttk.Label(frame, text=hint, foreground="gray40").grid(row=r, column=2, sticky="w", padx=4)

    def _build_left(self, p):
        p.columnconfigure(0, weight=1)
        md = ttk.Frame(p)
        md.grid(row=0, column=0, sticky="we", padx=6, pady=(4, 0))
        ttk.Label(md, text="Mode:").pack(side="left")
        for val, txt in (("spec", "Specification"), ("mask", "Limit mask (automatic design)")):
            ttk.Radiobutton(md, text=txt, value=val, variable=self.mode,
                            command=self.mode_changed).pack(side="left", padx=4)
        s = ttk.LabelFrame(p, text="Filter")
        s.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        self.fr_filter = s
        self.v = {"type": self._var("Lowpass"), "impl": self._var(),
                  "approx": self._var(F.APPROXIMATIONS["chebyshev"]),
                  "order": self._var("5"), "ripple": self._var("0.1"), "fc": self._var("1.5GHz"),
                  "f0": self._var("2GHz"), "bw": self._var("200MHz"), "z0": self._var("50"),
                  "feed": self._var("5mm"), "wmin": self._var("0.1mm"), "smin": self._var("0.1mm")}
        cb = ttk.Combobox(s, textvariable=self.v["type"], values=list(TYPES), state="readonly", width=22)
        cb.bind("<<ComboboxSelected>>", lambda e: self.type_changed())
        self._row(s, 0, "Type", cb)
        self.cb_type = cb
        self.cb_impl = ttk.Combobox(s, textvariable=self.v["impl"], state="readonly", width=26)
        self.cb_impl.bind("<<ComboboxSelected>>", lambda e: self.impl_changed())
        self._row(s, 1, "Implementation", self.cb_impl)
        self.cb_approx = ttk.Combobox(s, textvariable=self.v["approx"], state="readonly",
                                      values=list(F.APPROXIMATIONS.values()), width=30)
        self._row(s, 2, "Approximation", self.cb_approx)
        self.sp_order = ttk.Spinbox(s, from_=1, to=15, textvariable=self.v["order"], width=8)
        self._row(s, 3, "Order N", self.sp_order)
        self.e_ripple = ttk.Entry(s, textvariable=self.v["ripple"], width=12)
        self._row(s, 4, "Ripple [dB]", self.e_ripple, "Chebyshev")
        self.e_fc = ttk.Entry(s, textvariable=self.v["fc"], width=12)
        self._row(s, 5, "fc", self.e_fc, "passband edge")
        self.e_f0 = ttk.Entry(s, textvariable=self.v["f0"], width=12)
        self._row(s, 6, "f0", self.e_f0, "centre")
        self.e_bw = ttk.Entry(s, textvariable=self.v["bw"], width=12)
        self._row(s, 7, "BW", self.e_bw, "e.g. 200MHz or 10%")
        self._row(s, 8, "Z0 [Ω]", ttk.Entry(s, textvariable=self.v["z0"], width=12))
        self.lbl_band = ttk.Label(s, text="", foreground="gray30", wraplength=380)
        self.lbl_band.grid(row=9, column=0, columnspan=3, sticky="w", padx=4)

        k = ttk.LabelFrame(p, text="Limit mask")
        k.grid(row=2, column=0, sticky="we", padx=6, pady=4)
        k.columnconfigure(0, weight=1)
        self.fr_mask = k
        self.txt_mask = tk.Text(k, height=7, width=50, wrap="none", font="TkFixedFont", undo=True)
        self.txt_mask.grid(row=0, column=0, columnspan=4, sticky="we", padx=4, pady=2)
        self.txt_mask.insert("1.0", MASK_EXAMPLE)
        self.txt_mask.edit_modified(False)
        self.txt_mask.bind("<<Modified>>", self._mask_edited)
        mr = ttk.Frame(k)
        mr.grid(row=1, column=0, columnspan=4, sticky="we")
        ttk.Label(mr, text="Margin [dB]").pack(side="left", padx=4)
        self.v_margin = tk.StringVar(value=f"{M.DEFAULT_MARGIN:g}")
        self.v_margin.trace_add("write", lambda *_: self._mask_edited())
        ttk.Entry(mr, textvariable=self.v_margin, width=6).pack(side="left")
        ttk.Button(mr, text="Find filter", style="Accent.TButton",
                   command=self.find_filter).pack(side="left", padx=6)
        ttk.Button(mr, text="Load…", command=self.load_mask).pack(side="left", padx=2)
        ttk.Button(mr, text="Save…", command=self.save_mask).pack(side="left", padx=2)
        ttk.Label(k, text="Candidate").grid(row=2, column=0, sticky="w", padx=4)
        self.v_cand = tk.StringVar()
        self.cb_cand = ttk.Combobox(k, textvariable=self.v_cand, state="readonly", width=60)
        self.cb_cand.grid(row=3, column=0, columnspan=4, sticky="we", padx=4, pady=2)
        self.cb_cand.bind("<<ComboboxSelected>>", lambda e: self.select_candidate(self.cb_cand.current()))
        self.lbl_mask = ttk.Label(k, text="", foreground="gray30", wraplength=420, justify="left")
        self.lbl_mask.grid(row=4, column=0, columnspan=4, sticky="w", padx=4)

        self.fr_opt = ttk.LabelFrame(p, text="Implementation options (blank = auto/default)")
        self.fr_opt.grid(row=3, column=0, sticky="we", padx=6, pady=4)

        b = ttk.LabelFrame(p, text="Substrate")
        b.grid(row=4, column=0, sticky="we", padx=6, pady=4)
        self.sub_kind = self._var("MSUB")
        self._row(b, 0, "Type", ttk.Combobox(b, textvariable=self.sub_kind, values=("MSUB", "MSUBW"),
                                             state="readonly", width=10))
        self.sub_vars = {k: self._var(SUB_DEFAULT[k]) for k in SUB_FIELDS}
        for i, k in enumerate(SUB_FIELDS, 1):
            self._row(b, i, k, ttk.Entry(b, textvariable=self.sub_vars[k], width=12),
                      "MSUBW only" if k == "Fref" else "")
        bb = ttk.Frame(b)
        bb.grid(row=len(SUB_FIELDS) + 1, column=0, columnspan=3, sticky="w")
        if self.get_substrate:
            ttk.Button(bb, text="From GEM window", command=self.sub_from_gem).pack(side="left", padx=2, pady=2)
        ttk.Button(bb, text="From schematic…", command=self.sub_from_file).pack(side="left", padx=2, pady=2)

        m = ttk.LabelFrame(p, text="Layout")
        m.grid(row=5, column=0, sticky="we", padx=6, pady=4)
        self._row(m, 0, "Feed length", ttk.Entry(m, textvariable=self.v["feed"], width=12), "Z0 line at each port")
        self._row(m, 1, "Min. width", ttk.Entry(m, textvariable=self.v["wmin"], width=12), "warning below")
        self._row(m, 2, "Min. gap", ttk.Entry(m, textvariable=self.v["smin"], width=12), "warning below")

        pl = ttk.LabelFrame(p, text="Plot")
        pl.grid(row=6, column=0, sticky="we", padx=6, pady=4)
        self.v_stop = self._var("")
        self._row(pl, 0, "Stop frequency", ttk.Entry(pl, textvariable=self.v_stop, width=12), "blank = auto")
        cf = ttk.Frame(pl)
        cf.grid(row=1, column=0, columnspan=3, sticky="w")
        self.show = {k: tk.BooleanVar(value=True) for k in ("lumped", "ideal", "GEM", "S11")}
        self.v_delay = tk.BooleanVar(value=False)
        for k in ("lumped", "ideal", "GEM", "S11"):
            ttk.Checkbutton(cf, text=k if k != "GEM" else "GEM model", variable=self.show[k],
                            command=self.redraw if k != "GEM" else self.schedule).pack(side="left")
        ttk.Checkbutton(cf, text="group delay", variable=self.v_delay, command=self.redraw).pack(side="left")

        o = ttk.LabelFrame(p, text="Export")
        o.grid(row=7, column=0, sticky="we", padx=6, pady=4)
        o.columnconfigure(1, weight=1)
        self.out_var = tk.StringVar()
        self.name_var = tk.StringVar()
        ttk.Label(o, text="Folder").grid(row=0, column=0, sticky="w", padx=4)
        ttk.Entry(o, textvariable=self.out_var, width=30).grid(row=0, column=1, sticky="we")
        ttk.Button(o, text="Browse…", command=self.browse).grid(row=0, column=2, padx=2)
        ttk.Label(o, text="Name").grid(row=1, column=0, sticky="w", padx=4)
        ttk.Entry(o, textvariable=self.name_var, width=30).grid(row=1, column=1, sticky="we")
        ttk.Label(o, text="blank = auto", foreground="gray40").grid(row=1, column=2, sticky="w")
        ab = ttk.Frame(o)
        ab.grid(row=2, column=0, columnspan=3, sticky="w", pady=2)
        ttk.Button(ab, text="Synthesize", command=self.synth_button).pack(side="left", padx=2)
        ttk.Button(ab, text="Export schematic", command=lambda: self.export(False)).pack(side="left", padx=2)
        if self.on_open:
            ttk.Button(ab, text="Export & open in GEM", style="Accent.TButton",
                       command=lambda: self.export(True)).pack(side="left", padx=2)


    def _build_right(self, nb):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        from .app import ImageView

        def plot_tab(title):
            fr = ttk.Frame(nb)
            nb.add(fr, text=title)
            fig = Figure(figsize=(8, 5))
            cv = FigureCanvasTkAgg(fig, master=fr)
            NavigationToolbar2Tk(cv, fr).update()
            cv.get_tk_widget().pack(fill="both", expand=True)
            return fig, cv
        self.fig, self.canvas = plot_tab("Response")
        fr = ttk.Frame(nb)
        nb.add(fr, text="Elements")
        self.txt_table = tk.Text(fr, wrap="none", font="TkFixedFont")
        self.txt_table.pack(fill="both", expand=True)
        self.img_sch = ImageView(nb, "schematic preview (needs kicad-cli and pdftoppm)")
        nb.add(self.img_sch, text="Schematic")
        self.fig_lay, self.canvas_lay = plot_tab("Layout")

    # ------------------------------------------------------------------ field logic
    def type_changed(self):
        resp = TYPES[self.v["type"].get()]
        impls = F.implementations(resp)
        titles = [i.title for i in impls]
        if self.mode.get() == "mask":
            titles = [AUTO_IMPL] + titles
        self.cb_impl.configure(values=titles)
        if self.v["impl"].get() not in titles:
            self.v["impl"].set(titles[0])
        lp = resp in ("lowpass", "highpass")
        mask = self.mode.get() == "mask"
        for e in (self.e_fc,):
            e.configure(state="normal" if lp and not mask else "disabled")
        for e in (self.e_f0, self.e_bw):
            e.configure(state="disabled" if lp or mask else "normal")
        self.impl_changed()

    def impl(self) -> F.Implementation | None:
        """Selected implementation (None: automatic, mask mode)."""
        resp = TYPES[self.v["type"].get()]
        return next((i for i in F.implementations(resp) if i.title == self.v["impl"].get()), None)

    def impl_changed(self):
        for w in self.fr_opt.winfo_children():
            w.destroy()
        impl = self.impl()
        old = {k: v.get() for k, v in self.opt_vars.items()}
        self.opt_vars = {}
        if impl is None:
            ttk.Label(self.fr_opt, text="Automatic topology: every implementation with its default options. "
                                        "Choose one to set its options (only the order is then searched).",
                      wraplength=400, foreground="gray30", justify="left").grid(row=0, column=0, sticky="w",
                                                                                 padx=4, pady=2)
            self.schedule()
            return
        from .model import show
        for r, o in enumerate(impl.options):
            dflt = "" if o.default is None else (o.default if o.kind is Kind.STRING else show(o.default, o.kind))
            var = self._var(old.get(o.name, dflt) if o.name in old else dflt)
            if o.choices:
                if var.get() not in o.choices:
                    var.set(o.default)
                w = ttk.Combobox(self.fr_opt, textvariable=var, values=o.choices, state="readonly", width=12)
            else:
                w = ttk.Entry(self.fr_opt, textvariable=var, width=12)
            self._row(self.fr_opt, r, o.name, w, o.doc)
            self.opt_vars[o.name] = var
        ttk.Label(self.fr_opt, text=impl.doc, wraplength=400, foreground="gray30", justify="left").grid(
            row=len(impl.options), column=0, columnspan=3, sticky="w", padx=4, pady=2)
        self.e_ripple.configure(state="disabled" if self.mode.get() == "mask" else "normal")
        self.schedule()

    # ------------------------------------------------------------------ limit-mask mode
    def mode_changed(self):
        mask = self.mode.get() == "mask"
        if mask:
            self.fr_mask.grid()
            self.cb_approx.configure(values=[AUTO_APPROX] + list(F.APPROXIMATIONS.values()))
            self.v["approx"].set(AUTO_APPROX)
            self._mask_edited()
        else:
            self.fr_mask.grid_remove()
            self.cb_approx.configure(values=list(F.APPROXIMATIONS.values()))
            if self.v["approx"].get() == AUTO_APPROX:
                self.v["approx"].set(F.APPROXIMATIONS["chebyshev"])
            self.mask_result, self.mask_cands = None, []
        self.cb_type.configure(state="disabled" if mask else "readonly")
        self.sp_order.configure(state="disabled" if mask else "normal")
        self.type_changed()

    def read_mask(self) -> M.Mask:
        try:
            margin = float(self.v_margin.get())
        except ValueError:
            raise M.MaskError(f"margin: '{self.v_margin.get()}' is not a number") from None
        return M.parse_mask(self.txt_mask.get("1.0", "end"), margin)

    def _mask_edited(self, *_):
        if hasattr(self, "txt_mask"):
            self.txt_mask.edit_modified(False)
        if self.mode.get() != "mask":
            return
        self.mask_result, self.mask_cands = None, []
        self.cb_cand.configure(values=[])
        self.v_cand.set("")
        self.design = None
        try:
            self.mask = self.read_mask()
            plan = M.analyse(self.mask)
        except M.MaskError as e:
            self.mask = None
            self.lbl_mask.configure(text=str(e), foreground="#b00020")
            self.redraw()
            return
        self.lbl_mask.configure(text=plan.text() + " - press Find filter", foreground="gray30")
        title = next(t for t, r in TYPES.items() if r == plan.response)
        if self.v["type"].get() != title:
            self.v["type"].set(title)
            self.type_changed()
        self.redraw()

    def load_mask(self):
        path = filedialog.askopenfilename(parent=self.top, initialdir=self.start_dir,
                                          filetypes=[("Limit mask", "*.mask *.txt"), ("All", "*")])
        if path:
            self.txt_mask.delete("1.0", "end")
            self.txt_mask.insert("1.0", Path(path).read_text())

    def save_mask(self):
        path = filedialog.asksaveasfilename(parent=self.top, initialdir=self.start_dir, defaultextension=".mask",
                                            filetypes=[("Limit mask", "*.mask")])
        if path:
            Path(path).write_text(self.txt_mask.get("1.0", "end"))

    def synth_button(self):
        if self.mode.get() == "mask":
            self.find_filter()
        else:
            self.schedule(0)

    def find_filter(self):
        """Run the mask search in the worker thread (spec §14.8)."""
        if self._after is not None:
            self.top.after_cancel(self._after)
            self._after = None
        self.gen += 1
        gen = self.gen
        try:
            mask = self.read_mask()
            M.analyse(mask)
            _, sub, _ = self.read(spec=False)
            base = self.base_spec()
        except (ValueError, F.FilterError) as e:
            self.show_msgs([("error", str(e))])
            return
        impl = self.impl()
        approx = self.v["approx"].get()
        approx = None if approx == AUTO_APPROX else next(k for k, t in F.APPROXIMATIONS.items() if t == approx)
        self.mask = mask
        self.show_msgs([("info", "searching topologies, approximations and orders …")])

        def progress(text):
            if gen != self.gen:
                raise _Cancelled
            if text:
                self.q.put(("progress", gen, text))

        def work():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    res = M.search(mask, sub, base, impl=impl.key if impl else None, approx=approx,
                                   progress=progress)
                except _Cancelled:
                    return
                except (ValueError, F.FilterError) as e:
                    self.q.put(("err", gen, str(e)))
                    return
                self.q.put(("mask", gen, res))
        threading.Thread(target=work, daemon=True).start()

    def base_spec(self) -> F.FilterSpec:
        """Port impedance, feed, limits and (for a chosen topology) its options, for the mask search."""
        v = {k: x.get() for k, x in self.v.items()}

        def q(key, kind, what):
            try:
                return to_si(v[key], kind)
            except (UnitError, ValueError) as e:
                raise ValueError(f"{what}: {e}") from None
        impl = self.impl()
        opts = {k: x.get() for k, x in self.opt_vars.items() if x.get().strip()} if impl else {}
        given = F.parse_options(impl, opts) if impl else {}
        return F.FilterSpec(z0=q("z0", Kind.RES, "Z0"), feed=q("feed", Kind.LENGTH, "feed"),
                            w_min=q("wmin", Kind.LENGTH, "min W"), s_min=q("smin", Kind.LENGTH, "min S"),
                            options={k: given[k] for k in opts})

    def _on_mask(self, res: M.Result):
        self.mask_result = res
        self.mask_cands = [c for c in res.candidates if c.design is not None and c.design.ok]
        self.cb_cand.configure(values=[f"{i}. {c.label()}" for i, c in enumerate(self.mask_cands, 1)])
        lines = M.candidate_table(res).splitlines()
        self.show_msgs([("ok" if self.mask_cands and self.mask_cands[0].gem_ok else "warning", lines[0])]
                       + [("info", t) for t in lines[1:] if t.strip()])
        if not self.mask_cands:
            self.design = None
            self.add_msgs([("error", "no filter could be designed for this mask (see above)")])
            self.redraw()
            return
        self.select_candidate(0)

    def select_candidate(self, i: int):
        if not 0 <= i < len(self.mask_cands):
            return
        c = self.mask_cands[i]
        self.cb_cand.current(i)
        d = c.design
        sp = d.spec
        self.gen += 1
        gen = self.gen
        # show the chosen design in the (disabled) specification fields
        for key, val in (("order", str(sp.order)), ("ripple", f"{sp.ripple_db:.4g}"),
                         ("fc", f"{sp.fc / 1e9:.5g}GHz"), ("f0", f"{sp.f0 / 1e9:.5g}GHz"),
                         ("bw", f"{sp.bw / 1e6:.5g}MHz")):
            self.v[key].set(val)              # mask mode: edits only redraw (no synthesis)
        self.lbl_band.configure(text=F.band_text(sp))
        stop = max(d.plot_stop, self.mask.f_max * 1.05)
        start, stop_, step = F.sweep_for(d, None, stop, None)
        f = np.linspace(max(start, stop_ / 4000), stop_, 2001)
        curves = {"lumped": (f, *d.lumped(f)), "ideal": (f, *d.ideal_response(f))}
        if c.gem is not None:
            curves["GEM"] = c.gem
        self.design, self.curves, self.sweep = d, curves, (start, stop_, step)
        self.txt_table.delete("1.0", "end")
        self.txt_table.insert("1.0", R.table_text(d))
        self.lbl_mask.configure(text=f"{c.label()}", foreground="#106010" if c.gem_ok else "#a05a00")
        self.redraw()
        threading.Thread(target=lambda: self._previews(d, gen, (start, stop_, step)), daemon=True).start()

    def _previews(self, d, gen, sweep):
        """Layout and schematic previews (worker thread)."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                from ..layout.placer import place
                design, _ = d.gem_design("filter", *sweep)
                lay, ld = place(design)
                self.q.put(("layout", gen, lay, ld))
            except Exception as e:     # noqa: BLE001 - preview only
                self.q.put(("layout", gen, None, [str(e)]))
            self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))

    def sub_from_gem(self, quiet=False):
        got = self.get_substrate() if self.get_substrate else None
        if not got:
            if not quiet:
                messagebox.showinfo("Filter wizard", "No schematic loaded in the GEM window.", parent=self.top)
            return
        kind, fields = got
        self.sub_kind.set(kind)
        for k in SUB_FIELDS:
            if fields.get(k):
                self.sub_vars[k].set(fields[k])

    def sub_from_file(self):
        path = filedialog.askopenfilename(parent=self.top, filetypes=[("KiCad schematic", "*.kicad_sch")])
        if not path:
            return
        try:
            sub = R.substrate_from_schematic(Path(path))
        except Exception as e:                 # noqa: BLE001 - shown to the user
            messagebox.showerror("Filter wizard", str(e), parent=self.top)
            return
        from .model import show
        from ..elements import REGISTRY
        cls = REGISTRY[sub.kind]
        self.sub_kind.set(sub.kind)
        for k in SUB_FIELDS:
            prm = cls.param(k)
            if prm is not None:
                self.sub_vars[k].set(show(sub.params.get(k, prm.default), prm.kind))

    def browse(self):
        d = filedialog.askdirectory(parent=self.top, initialdir=self.out_var.get() or self.start_dir)
        if d:
            self.out_var.set(d)

    # ------------------------------------------------------------------ synthesis (worker thread)
    def schedule(self, delay: int = 500):
        if self._after is not None:
            try:
                self.top.after_cancel(self._after)
            except tk.TclError:
                pass
        self._after = self.top.after(delay, self.synthesize)

    def read(self, spec: bool = True):
        v = {k: x.get() for k, x in self.v.items()}
        spec = parse_spec(v, {k: x.get() for k, x in self.opt_vars.items()}) if spec else None
        sub = R.substrate_from_text(substrate_text(self.sub_kind.get(), {k: x.get() for k, x in self.sub_vars.items()}),
                                    self.sub_kind.get())
        stop = to_si(self.v_stop.get(), Kind.FREQ) if self.v_stop.get().strip() else None
        return spec, sub, stop

    def synthesize(self):
        self._after = None
        if self.mode.get() == "mask":          # the search is heavy: it runs on Find filter only
            if self.mask_result is None:
                self.redraw()
            return
        self.gen += 1
        gen = self.gen
        try:
            spec, sub, stop = self.read()
        except (ValueError, F.FilterError) as e:
            self.show_msgs([("error", str(e))])
            return
        want_gem = self.show["GEM"].get()
        self.lbl_band.configure(text=F.band_text(spec))
        self.show_msgs([("info", "synthesising …")])

        def progress(text):
            if gen != self.gen:
                raise _Cancelled
            if text:
                self.q.put(("progress", gen, text))

        def work():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    d = F.synthesize(spec, sub, progress=progress)
                except _Cancelled:
                    return
                except (F.FilterError, ValueError) as e:
                    self.q.put(("err", gen, str(e)))
                    return
                if not d.ok:
                    self.q.put(("design", gen, d, {}, None))
                    return
                start, stop_, step = F.sweep_for(d, None, stop, None)
                f = np.linspace(max(start, stop_ / 4000), stop_, 2001)
                curves = {"lumped": (f, *d.lumped(f)), "ideal": (f, *d.ideal_response(f))}
                self.q.put(("design", gen, d, curves, (start, stop_, step)))
                if want_gem:
                    gf, g11, g21, gd = R.gem_response(d, start, stop_, step)
                    self.q.put(("gem", gen, (gf, g11, g21), gd))
            self._previews(d, gen, (start, stop_, step))
        threading.Thread(target=work, daemon=True).start()

    def render_schematic(self, d: F.FilterDesign, gen: int, sweep) -> Path | None:
        if not shutil.which("kicad-cli") or not shutil.which("pdftoppm"):
            return None
        try:
            folder = self.tmp / f"g{gen}"
            path = d.write(folder, "filter", *sweep)
            pdf = folder / "sch.pdf"
            subprocess.run(["kicad-cli", "sch", "export", "pdf", "-o", str(pdf), str(path)],
                           check=True, capture_output=True, timeout=60)
            subprocess.run(["pdftoppm", "-png", "-r", "110", "-singlefile", str(pdf), str(folder / "sch")],
                           check=True, capture_output=True, timeout=60)
            return folder / "sch.png"
        except (subprocess.SubprocessError, OSError):
            return None

    def _poll(self):
        try:
            while True:
                m = self.q.get_nowait()
                if m[1] != self.gen:
                    continue
                getattr(self, "_on_" + m[0])(*m[2:])
        except queue.Empty:
            pass
        except tk.TclError:
            return
        if self.top.winfo_exists():
            self.top.after(120, self._poll)

    def _on_progress(self, text):
        self.show_msgs([("info", text + " …")])

    def _on_err(self, text):
        self.design = None
        self.show_msgs([("error", text)])

    def _on_design(self, d, curves, sweep):
        self.design, self.curves, self.sweep = d, dict(curves), sweep
        msgs = [(x.level, str(x)) for x in d.diags]
        if d.ok:
            sp = d.spec
            msgs.insert(0, ("ok", f"{d.title}: {F.APPROXIMATIONS[sp.approx]}, N={sp.order} — "
                                  f"{len(d.rows)} table rows; export ready"))
            self.txt_table.delete("1.0", "end")
            self.txt_table.insert("1.0", R.table_text(d))
            msgs[1:1] = [("info", R.summary(d, c[0], c[2], k)) for k, c in curves.items()]
        self.show_msgs(msgs)
        self.redraw()

    def _on_gem(self, curve, diags):
        if curve[0] is not None:
            self.curves["GEM"] = curve
            self.add_msgs([("info", R.summary(self.design, curve[0], curve[2], "GEM model (lossy)"))])
            self.redraw()
        errs = [str(x) for x in diags if x.level == "error"]
        if errs:
            self.add_msgs([("error", "GEM model: " + e) for e in errs[:5]])

    def _on_layout(self, lay, diags):
        from ..layout.preview import draw
        self.fig_lay.clear()
        if lay is not None:
            draw(self.fig_lay, lay, [x for x in diags if getattr(x, "level", "") in ("warning", "error")])
            warn = [str(x) for x in diags if getattr(x, "level", "") in ("warning", "error")]
            if warn:
                self.add_msgs([("warning", "layout: " + w) for w in warn[:5]])
        else:
            self.fig_lay.text(0.05, 0.5, "\n".join(map(str, diags))[:400], fontsize=9)
        self.canvas_lay.draw_idle()

    def _on_sch(self, png):
        self.img_sch.load(png)

    def redraw(self):
        d = self.design
        mask = self.mask if self.mode.get() == "mask" else None
        if d is None or not d.ok:
            self.fig.clear()
            if mask is not None:
                R.draw(self.fig, None, {}, mask=mask)
            self.canvas.draw_idle()
            return
        cur = {k: c for k, c in self.curves.items() if self.show.get(k, tk.BooleanVar(value=True)).get()}
        R.draw(self.fig, d, cur, show_s11=self.show["S11"].get(), delay=self.v_delay.get(), mask=mask)
        self.canvas.draw_idle()

    def show_msgs(self, msgs):
        self.msg.delete("1.0", "end")
        self.add_msgs(msgs)

    def add_msgs(self, msgs):
        for lv, text in msgs:
            self.msg.insert("end", text + "\n", lv)

    # ------------------------------------------------------------------ export
    def export(self, open_in_gem: bool):
        d = self.design
        if d is None or not d.ok:
            messagebox.showerror("Filter wizard", "No valid design to export (see the messages).", parent=self.top)
            return
        folder = self.out_var.get().strip()
        if not folder:
            folder = filedialog.askdirectory(parent=self.top, title="Folder for the new schematic",
                                             initialdir=self.start_dir)
            if not folder:
                return
            self.out_var.set(folder)
        sp = d.spec
        short = {"lowpass": "lpf", "highpass": "hpf", "bandpass": "bpf", "bandstop": "bsf"}[sp.response]
        name = self.name_var.get().strip() or f"{short}_{sp.impl}_{sp.approx}{sp.order}"
        target = Path(folder) / name / f"{name}.kicad_sch"
        if target.exists() and not messagebox.askyesno(
                "Filter wizard", f"{target} exists. Overwrite?", parent=self.top):
            return
        note = ""
        if self.mode.get() == "mask" and self.mask is not None:
            note = f"Limit mask (margin {self.mask.margin:g} dB): " + "; ".join(x.text() for x in self.mask.limits)
        try:
            path = d.write(Path(folder) / name, name, *self.sweep, note=note)
        except OSError as e:
            messagebox.showerror("Filter wizard", str(e), parent=self.top)
            return
        warns = [str(x) for x in d.diags if x.level == "warning"]
        self.add_msgs([("ok", f"wrote {path}")])
        if warns:
            messagebox.showwarning("Filter wizard", f"Wrote {path}\n\nWarnings:\n" + "\n".join(warns[:10]),
                                   parent=self.top)
        if open_in_gem and self.on_open:
            self.on_open(path)
        elif not warns:
            messagebox.showinfo("Filter wizard", f"Wrote {path}", parent=self.top)

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)
        self.top.destroy()


def run() -> int:
    """Stand-alone wizard (gem filter --gui)."""
    root = tk.Tk()
    root.withdraw()
    w = FilterWizard(root)
    w.top.protocol("WM_DELETE_WINDOW", lambda: (w.close(), root.destroy()))
    root.mainloop()
    return 0

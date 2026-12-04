"""Coupler / divider wizard window (spec §15.6): type, split and options, substrate on the left;
response (ideal / GEM circuit model, magnitudes and output phase differences), element table,
KiCad schematic preview and layout on the right. Export writes a GEM schematic and can open it
in the main window. Same structure as the filter wizard (no limit-mask mode)."""
from __future__ import annotations

import math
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

from ..synth import coupler as C
from ..synth import report as R
from ..units import Kind, UnitError, to_si
from .filter_wizard import SUB_DEFAULT, SUB_FIELDS, substrate_text

TYPES = {title: key for key, title in C.KINDS.items()}
STYLES = {"Corporate tree (planar)": "tree", "Single-stage star (ideal circuit only)": "star"}
ISO = {"Port": "port", "Chip-R load": "load"}


def parse_spec(v: dict[str, str]) -> C.CouplerSpec:
    """Field texts -> CouplerSpec (raises ValueError with a readable message)."""
    kind = TYPES[v["type"]]

    def q(key, k, what):
        try:
            return to_si(v[key], k)
        except (UnitError, ValueError) as e:
            raise ValueError(f"{what}: {e}") from None

    def num(key, what, cast=float):
        try:
            return cast(v[key])
        except ValueError:
            raise ValueError(f"{what}: '{v[key]}' is not a number") from None
    n = num("n", "outputs", int)
    weights = None
    if v["weights"].strip() and n > 2:
        try:
            weights = [float(x) for x in v["weights"].replace(";", ",").split(",") if x.strip()]
        except ValueError:
            raise ValueError(f"weights: cannot read '{v['weights']}'") from None
        if len(weights) != n:
            raise ValueError(f"weights: {len(weights)} values for {n} outputs")
    raw = {"style": STYLES[v["style"]], "isolated": ISO[v["isolated"]], "pkg": v["pkg"], "cpkg": v["cpkg"],
           "comp": "1" if v["comp"] == "1" else "0", "rk": v["rk"], "equalize": "1" if v["equalize"] == "1" else "0"}
    return C.CouplerSpec(kind=kind, f0=q("f0", Kind.FREQ, "f0"), z0=q("z0", Kind.RES, "Z0"), n=n,
                         coupling_db=num("coupling", "coupling"), weights=weights,
                         sections=num("sections", "sections", int), bw=num("bw", "bandwidth") / 100,
                         feed=q("feed", Kind.LENGTH, "feed"),
                         options=C.parse_options({k: x for k, x in raw.items() if str(x).strip()}))


class CouplerWizard:
    def __init__(self, master, get_substrate: Callable[[], tuple[str, dict[str, str]] | None] | None = None,
                 on_open: Callable[[Path], None] | None = None, out_dir: str = "", start_dir: str = ""):
        self.top = tk.Toplevel(master)
        self.top.title("GEM — Coupler wizard")
        self.top.geometry("1400x900")
        self.get_substrate, self.on_open = get_substrate, on_open
        self.start_dir = start_dir or str(Path.cwd())
        self.q: queue.Queue = queue.Queue()
        self.gen = 0
        self.design: C.CouplerDesign | None = None
        self.curves: dict = {}
        self.sweep = None
        self.tmp = Path(tempfile.mkdtemp(prefix="gem_coupler_"))
        self._after = None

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
        self.out_var.set(out_dir)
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
        s = ttk.LabelFrame(p, text="Coupler / divider")
        s.grid(row=0, column=0, sticky="we", padx=6, pady=4)
        self.v = {"type": self._var(C.KINDS["wilkinson"]), "f0": self._var("2GHz"), "z0": self._var("50"),
                  "n": self._var("2"), "coupling": self._var("3.01"), "weights": self._var(""),
                  "sections": self._var("1"), "bw": self._var("40"), "style": self._var(list(STYLES)[0]),
                  "isolated": self._var("Port"), "pkg": self._var("0603"), "cpkg": self._var("0603"),
                  "comp": self._var("1"), "rk": self._var("1.5"), "equalize": self._var("1"), "feed": self._var("5mm")}
        cb = ttk.Combobox(s, textvariable=self.v["type"], values=list(TYPES), state="readonly", width=24)
        cb.bind("<<ComboboxSelected>>", lambda e: self.type_changed())
        self._row(s, 0, "Type", cb)
        self._row(s, 1, "f0", ttk.Entry(s, textvariable=self.v["f0"], width=12), "centre frequency")
        self._row(s, 2, "Z0 [Ω]", ttk.Entry(s, textvariable=self.v["z0"], width=12))
        self.sp_n = ttk.Spinbox(s, from_=2, to=32, textvariable=self.v["n"], width=8, command=self.type_changed)
        self._row(s, 3, "Outputs N", self.sp_n, "1-to-N")
        self.e_coupling = ttk.Entry(s, textvariable=self.v["coupling"], width=12)
        self._row(s, 4, "Coupling [dB]", self.e_coupling, "N=2: output 2 below input")
        self.e_weights = ttk.Entry(s, textvariable=self.v["weights"], width=20)
        self._row(s, 5, "Weights", self.e_weights, "N>2: e.g. 1,2,1 (blank = equal)")
        self.sp_sec = ttk.Spinbox(s, from_=1, to=5, textvariable=self.v["sections"], width=8)
        self._row(s, 6, "Sections", self.sp_sec, "Wilkinson 1-4, coupled 1/3/5")
        self.e_bw = ttk.Entry(s, textvariable=self.v["bw"], width=12)
        self._row(s, 7, "Bandwidth [%]", self.e_bw, "multi-section Wilkinson")
        self.lbl_split = ttk.Label(s, text="", foreground="gray30", wraplength=400, justify="left")
        self.lbl_split.grid(row=8, column=0, columnspan=3, sticky="w", padx=4)

        o = ttk.LabelFrame(p, text="Options")
        o.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        self.cb_style = ttk.Combobox(o, textvariable=self.v["style"], values=list(STYLES), state="readonly", width=34)
        self._row(o, 0, "N-way style", self.cb_style)
        self.cb_iso = ttk.Combobox(o, textvariable=self.v["isolated"], values=list(ISO), state="readonly", width=12)
        self._row(o, 1, "Isolated port", self.cb_iso, "hybrids, N=2")
        self._row(o, 2, "R package", ttk.Combobox(o, textvariable=self.v["pkg"], values=("0402", "0603", "0805", "1206"),
                                                  state="readonly", width=8))
        self.cb_cpkg = ttk.Combobox(o, textvariable=self.v["cpkg"], values=("0402", "0603", "0805", "1206"),
                                    state="readonly", width=8)
        self._row(o, 3, "C package", self.cb_cpkg, "compensation")
        self.ck_comp = ttk.Checkbutton(o, text="compensation capacitors (coupled lines, 1 section)",
                                       variable=self.v["comp"], onvalue="1", offvalue="0")
        self.ck_comp.grid(row=4, column=0, columnspan=3, sticky="w", padx=4)
        self.ck_eq = ttk.Checkbutton(o, text="equal output phases (trees)", variable=self.v["equalize"],
                                     onvalue="1", offvalue="0")
        self.ck_eq.grid(row=5, column=0, columnspan=3, sticky="w", padx=4)
        self._row(o, 6, "Corner radius / W", ttk.Entry(o, textvariable=self.v["rk"], width=8), "curves, 1..5")
        self._row(o, 7, "Feed length", ttk.Entry(o, textvariable=self.v["feed"], width=12), "Z0 line at each port")

        b = ttk.LabelFrame(p, text="Substrate")
        b.grid(row=2, column=0, sticky="we", padx=6, pady=4)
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

        pl = ttk.LabelFrame(p, text="Plot")
        pl.grid(row=3, column=0, sticky="we", padx=6, pady=4)
        self.v_stop = self._var("")
        self._row(pl, 0, "Stop frequency", ttk.Entry(pl, textvariable=self.v_stop, width=12), "blank = 2 f0")
        cf = ttk.Frame(pl)
        cf.grid(row=1, column=0, columnspan=3, sticky="w")
        self.show = {k: tk.BooleanVar(value=True) for k in ("ideal", "GEM")}
        for k in ("ideal", "GEM"):
            ttk.Checkbutton(cf, text=k if k != "GEM" else "GEM model", variable=self.show[k],
                            command=self.redraw if k != "GEM" else self.schedule).pack(side="left")

        e = ttk.LabelFrame(p, text="Export")
        e.grid(row=4, column=0, sticky="we", padx=6, pady=4)
        e.columnconfigure(1, weight=1)
        self.out_var = tk.StringVar()
        self.name_var = tk.StringVar()
        ttk.Label(e, text="Folder").grid(row=0, column=0, sticky="w", padx=4)
        ttk.Entry(e, textvariable=self.out_var, width=30).grid(row=0, column=1, sticky="we")
        ttk.Button(e, text="Browse…", command=self.browse).grid(row=0, column=2, padx=2)
        ttk.Label(e, text="Name").grid(row=1, column=0, sticky="w", padx=4)
        ttk.Entry(e, textvariable=self.name_var, width=30).grid(row=1, column=1, sticky="we")
        ttk.Label(e, text="blank = auto", foreground="gray40").grid(row=1, column=2, sticky="w")
        ab = ttk.Frame(e)
        ab.grid(row=2, column=0, columnspan=3, sticky="w", pady=2)
        ttk.Button(ab, text="Synthesize", command=lambda: self.schedule(0)).pack(side="left", padx=2)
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
            fig = Figure(figsize=(8, 5.5))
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
        kind = TYPES[self.v["type"].get()]
        try:
            n = int(self.v["n"].get())
        except ValueError:
            n = 2
        if kind == "coupled":
            self.v["n"].set("2")
            n = 2
        self.sp_n.configure(state="disabled" if kind == "coupled" else "normal")
        self.e_coupling.configure(state="normal" if n == 2 else "disabled")
        self.e_weights.configure(state="normal" if n > 2 else "disabled")
        self.sp_sec.configure(state="normal" if kind in ("wilkinson", "coupled") else "disabled")
        if kind not in ("wilkinson", "coupled"):
            self.v["sections"].set("1")
        self.e_bw.configure(state="normal" if kind == "wilkinson" else "disabled")
        self.cb_style.configure(state="readonly" if kind == "wilkinson" and n > 2 else "disabled")
        self.cb_iso.configure(state="readonly" if kind in ("branchline", "ratrace") and n == 2 else "disabled")
        for w in (self.cb_cpkg, self.ck_comp):
            w.configure(state="normal" if kind == "coupled" else "disabled")
        self.ck_eq.configure(state="normal" if n > 2 else "disabled")
        if kind == "coupled" and abs(float(self.v["coupling"].get() or 0) - 3.01) < 0.01:
            self.v["coupling"].set("10")
        self.schedule()

    def sub_from_gem(self, quiet=False):
        got = self.get_substrate() if self.get_substrate else None
        if not got:
            if not quiet:
                messagebox.showinfo("Coupler wizard", "No schematic loaded in the GEM window.", parent=self.top)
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
            messagebox.showerror("Coupler wizard", str(e), parent=self.top)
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

    def read(self):
        spec = parse_spec({k: x.get() for k, x in self.v.items()})
        sub = R.substrate_from_text(substrate_text(self.sub_kind.get(), {k: x.get() for k, x in self.sub_vars.items()}),
                                    self.sub_kind.get())
        stop = to_si(self.v_stop.get(), Kind.FREQ) if self.v_stop.get().strip() else None
        return spec, sub, stop

    def synthesize(self):
        self._after = None
        self.gen += 1
        gen = self.gen
        try:
            spec, sub, stop = self.read()
            pw = spec.powers()
        except (ValueError, C.CouplerError) as e:
            self.show_msgs([("error", str(e))])
            return
        self.lbl_split.configure(text="outputs: " + ", ".join(f"{10 * math.log10(p):.2f} dB" for p in pw))
        want_gem = self.show["GEM"].get()
        self.show_msgs([("info", "synthesising …")])

        def work():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    d = C.synthesize(spec, sub)
                except (C.CouplerError, ValueError) as e:
                    self.q.put(("err", gen, str(e)))
                    return
                if gen != self.gen:
                    return
                if not d.ok:
                    self.q.put(("design", gen, d, {}, None))
                    return
                sweep = d.sweep(None, stop, None)
                f = np.linspace(max(sweep[0], sweep[1] / 1000), sweep[1], 801)
                try:
                    curves = {"ideal": (f, d.ideal_response(f))}
                except C.CouplerError as e:
                    self.q.put(("err", gen, str(e)))
                    return
                self.q.put(("design", gen, d, curves, sweep))
                if want_gem and gen == self.gen:
                    try:
                        self.q.put(("gem", gen, (f, d.gem_response(f))))
                    except C.CouplerError as e:
                        self.q.put(("err", gen, str(e)))
                if d.planar and gen == self.gen:
                    self._previews(d, gen, sweep)
                elif gen == self.gen:
                    self.q.put(("layout", gen, None, ["not planar: no layout (circuit only)"]))
                    self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))
        threading.Thread(target=work, daemon=True).start()

    def _previews(self, d, gen, sweep):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                from ..layout.placer import place
                design, _ = d.gem_design("coupler", *sweep)
                lay, ld = place(design)
                self.q.put(("layout", gen, lay, ld))
            except Exception as e:     # noqa: BLE001 - preview only
                self.q.put(("layout", gen, None, [str(e)]))
            self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))

    def render_schematic(self, d: C.CouplerDesign, gen: int, sweep) -> Path | None:
        if not shutil.which("kicad-cli") or not shutil.which("pdftoppm"):
            return None
        try:
            folder = self.tmp / f"g{gen}"
            path = d.write(folder, "coupler", *sweep)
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

    def _on_err(self, text):
        self.design = None
        self.show_msgs([("error", text)])
        self.redraw()

    def _on_design(self, d, curves, sweep):
        self.design, self.curves, self.sweep = d, dict(curves), sweep
        msgs = [(x.level, str(x)) for x in d.diags]
        if d.ok:
            msgs.insert(0, ("ok", f"{d.title}: " + ", ".join(f"P{k} {r}" for k, r in sorted(d.ports.items()))
                            + " — export ready"))
            self.txt_table.delete("1.0", "end")
            self.txt_table.insert("1.0", C.table_text(d))
            msgs[1:1] = [("info", C.summary(d, c[0], c[1], k + " model")) for k, c in curves.items()]
        self.show_msgs(msgs)
        self.redraw()

    def _on_gem(self, curve):
        self.curves["GEM"] = curve
        self.add_msgs([("info", C.summary(self.design, curve[0], curve[1], "GEM model (lossy)"))])
        self.redraw()

    def _on_layout(self, lay, diags):
        from ..layout.preview import draw
        self.fig_lay.clear()
        if lay is not None:
            bad = [x for x in diags if getattr(x, "level", "") in ("warning", "error")]
            draw(self.fig_lay, lay, bad)
            if bad:
                self.add_msgs([("warning", f"layout: {w}") for w in bad[:5]])
        else:
            self.fig_lay.text(0.05, 0.5, "\n".join(map(str, diags))[:400], fontsize=9)
        self.canvas_lay.draw_idle()

    def _on_sch(self, png):
        self.img_sch.load(png)

    def redraw(self):
        d = self.design
        self.fig.clear()
        if d is not None and d.ok:
            cur = {k: c for k, c in self.curves.items() if self.show.get(k, tk.BooleanVar(value=True)).get()}
            C.draw(self.fig, d, cur)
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
            messagebox.showerror("Coupler wizard", "No valid design to export (see the messages).", parent=self.top)
            return
        folder = self.out_var.get().strip()
        if not folder:
            folder = filedialog.askdirectory(parent=self.top, title="Folder for the new schematic",
                                             initialdir=self.start_dir)
            if not folder:
                return
            self.out_var.set(folder)
        name = self.name_var.get().strip() or C.default_name(d)
        target = Path(folder) / name / f"{name}.kicad_sch"
        if target.exists() and not messagebox.askyesno(
                "Coupler wizard", f"{target} exists. Overwrite?", parent=self.top):
            return
        try:
            path = d.write(Path(folder) / name, name, *self.sweep)
        except OSError as e:
            messagebox.showerror("Coupler wizard", str(e), parent=self.top)
            return
        warns = [str(x) for x in d.diags if x.level == "warning"]
        self.add_msgs([("ok", f"wrote {path}")])
        if warns:
            messagebox.showwarning("Coupler wizard", f"Wrote {path}\n\nWarnings:\n" + "\n".join(warns[:10]),
                                   parent=self.top)
        if open_in_gem and self.on_open:
            self.on_open(path)
        elif not warns:
            messagebox.showinfo("Coupler wizard", f"Wrote {path}", parent=self.top)

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)
        self.top.destroy()


def run() -> int:
    """Stand-alone wizard (gem coupler --gui)."""
    root = tk.Tk()
    root.withdraw()
    w = CouplerWizard(root)
    w.top.protocol("WM_DELETE_WINDOW", lambda: (w.close(), root.destroy()))
    root.mainloop()
    return 0

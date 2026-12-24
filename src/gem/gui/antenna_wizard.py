"""Antenna wizard window (spec §16.5): type, f0, Z0, options and substrate on the left; closed-form
model response (|S11|, Zin), design table, layout, far-field pattern and schematic preview on the
right. "Tune with EM" runs the openEMS tuning loop (gem.synth.antenna.em_tune) in a worker thread;
export writes the GEM schematic and, after tuning, the last EM run as its EM result."""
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

from ..synth import antenna as A
from ..synth import report as R
from ..units import Kind, UnitError, to_si
from .filter_wizard import SUB_DEFAULT, SUB_FIELDS, substrate_text

TYPES = {title: key for key, title in A.KINDS.items()}
OPT_FIELDS = (("W", "W"), ("margin", "Margin"), ("notch", "Notch gap"), ("gap", "Feed gap"), ("We", "Feed width"),
              ("directors", "Directors"), ("f2", "Upper frequency"), ("tau", "Tau"), ("sigma", "Sigma"),
              ("boom", "Boom width"))


def parse_spec(v: dict[str, str]) -> A.AntennaSpec:
    kind = TYPES[v["type"]]
    try:
        f0, z0 = to_si(v["f0"], Kind.FREQ), to_si(v["z0"], Kind.RES)
    except (UnitError, ValueError) as e:
        raise ValueError(f"f0 / Z0: {e}") from None
    raw = {k: v[f"opt_{k}"] for k in A.OPTIONS[kind] if v.get(f"opt_{k}", "").strip()}
    return A.AntennaSpec(kind, f0, z0, A.parse_options(kind, raw))


class AntennaWizard:
    def __init__(self, master, get_substrate: Callable[[], tuple[str, dict[str, str]] | None] | None = None,
                 on_open: Callable[[Path], None] | None = None, out_dir: str = "", start_dir: str = ""):
        self.top = tk.Toplevel(master)
        self.top.title("GEM — Antenna wizard")
        self.top.geometry("1400x900")
        self.get_substrate, self.on_open = get_substrate, on_open
        self.start_dir = start_dir or str(Path.cwd())
        self.q: queue.Queue = queue.Queue()
        self.gen = 0
        self.design: A.AntennaDesign | None = None
        self.curve = None
        self.em = None                       # (f, s11) of the last EM tuning run
        self.em_dir: Path | None = None      # its output folder
        self.sweep = None
        self.tuning = False
        self._stop = False
        self.tmp = Path(tempfile.mkdtemp(prefix="gem_antenna_"))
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
        self.msg = tk.Text(mf, height=8, wrap="word", font="TkDefaultFont")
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
        s = ttk.LabelFrame(p, text="Antenna")
        s.grid(row=0, column=0, sticky="we", padx=6, pady=4)
        self.v = {"type": self._var(A.KINDS["patch"]), "f0": self._var("2.4GHz"), "z0": self._var("50")}
        for k, _ in OPT_FIELDS:
            self.v[f"opt_{k}"] = self._var("")
        cb = ttk.Combobox(s, textvariable=self.v["type"], values=list(TYPES), state="readonly", width=34)
        cb.bind("<<ComboboxSelected>>", lambda e: self.type_changed())
        self._row(s, 0, "Type", cb)
        self._row(s, 1, "f0", ttk.Entry(s, textvariable=self.v["f0"], width=12), "design frequency")
        self._row(s, 2, "Port Z [Ω]", ttk.Entry(s, textvariable=self.v["z0"], width=12))
        ttk.Label(s, text="f0 is the lowest frequency of a log-periodic array", foreground="gray40").grid(
            row=3, column=0, columnspan=3, sticky="w", padx=4)

        o = ttk.LabelFrame(p, text="Options (blank = default)")
        o.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        self.opt_entries, self.opt_hints = {}, {}
        for r, (k, label) in enumerate(OPT_FIELDS):
            e = ttk.Entry(o, textvariable=self.v[f"opt_{k}"], width=12)
            self._row(o, r, label, e)
            h = ttk.Label(o, text="", foreground="gray40", wraplength=230, justify="left")
            h.grid(row=r, column=2, sticky="w", padx=4)
            self.opt_entries[k], self.opt_hints[k] = e, h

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

        t = ttk.LabelFrame(p, text="EM tuning (openEMS, minutes per run)")
        t.grid(row=3, column=0, sticky="we", padx=6, pady=4)
        self.v_runs = tk.StringVar(value="4")
        self._row(t, 0, "Max. runs", ttk.Spinbox(t, from_=1, to=8, textvariable=self.v_runs, width=6))
        self.v_fast = tk.BooleanVar(value=False)
        ttk.Checkbutton(t, text="coarse mesh (smoke mode, less accurate)", variable=self.v_fast).grid(
            row=1, column=0, columnspan=3, sticky="w", padx=4)
        tb = ttk.Frame(t)
        tb.grid(row=2, column=0, columnspan=3, sticky="w", pady=2)
        self.btn_tune = ttk.Button(tb, text="Tune with EM", command=self.tune)
        self.btn_tune.pack(side="left", padx=2)
        self.btn_stop = ttk.Button(tb, text="Stop after this run", command=self.stop_tuning, state="disabled")
        self.btn_stop.pack(side="left", padx=2)
        self.pb = ttk.Progressbar(t, mode="indeterminate")
        self.pb.grid(row=3, column=0, columnspan=3, sticky="we", padx=4, pady=2)

        pl = ttk.LabelFrame(p, text="Plot")
        pl.grid(row=4, column=0, sticky="we", padx=6, pady=4)
        self.v_stop = self._var("")
        self._row(pl, 0, "Stop frequency", ttk.Entry(pl, textvariable=self.v_stop, width=12), "blank = 1.5 f0")

        e = ttk.LabelFrame(p, text="Export")
        e.grid(row=5, column=0, sticky="we", padx=6, pady=4)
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
        nb.add(fr, text="Design")
        self.txt_table = tk.Text(fr, wrap="none", font="TkFixedFont")
        self.txt_table.pack(fill="both", expand=True)
        self.fig_lay, self.canvas_lay = plot_tab("Layout")
        self.fig_pat, self.canvas_pat = plot_tab("Pattern (EM)")
        self.img_sch = ImageView(nb, "schematic preview (needs kicad-cli and pdftoppm)")
        nb.add(self.img_sch, text="Schematic")

    # ------------------------------------------------------------------ field logic
    def type_changed(self):
        kind = TYPES[self.v["type"].get()]
        for k, e in self.opt_entries.items():
            on = k in A.OPTIONS[kind]
            e.configure(state="normal" if on else "disabled")
            self.opt_hints[k].configure(text=A.OPTIONS[kind].get(k, ""))
        self.schedule()

    def sub_from_gem(self, quiet=False):
        got = self.get_substrate() if self.get_substrate else None
        if not got:
            if not quiet:
                messagebox.showinfo("Antenna wizard", "No schematic loaded in the GEM window.", parent=self.top)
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
            messagebox.showerror("Antenna wizard", str(e), parent=self.top)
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
        if self.tuning:
            return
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
        except (ValueError, A.AntennaError) as e:
            self.show_msgs([("error", str(e))])
            return
        self.show_msgs([("info", "synthesising …")])
        self.em = self.em_dir = None

        def work():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    d = A.synthesize(spec, sub)
                    sweep = d.sweep(None, stop, None)
                    f = np.linspace(sweep[0], sweep[1], 401)
                    curve = (f, d.circuit_response(f))
                except (A.AntennaError, ValueError) as e:
                    self.q.put(("err", gen, str(e)))
                    return
                self.q.put(("design", gen, d, curve, sweep))
                self._previews(d, gen, sweep)
        threading.Thread(target=work, daemon=True).start()

    def _previews(self, d, gen, sweep):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                from ..layout.placer import place
                design, _ = d.gem_design("antenna", *sweep)
                lay, ld = place(design)
                self.q.put(("layout", gen, lay, ld))
            except Exception as e:     # noqa: BLE001 - preview only
                self.q.put(("layout", gen, None, [str(e)]))
            self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))

    def render_schematic(self, d: A.AntennaDesign, gen: int, sweep) -> Path | None:
        if not shutil.which("kicad-cli") or not shutil.which("pdftoppm"):
            return None
        try:
            folder = self.tmp / f"g{gen}"
            path = d.write(folder, "antenna", *sweep)
            pdf = folder / "sch.pdf"
            subprocess.run(["kicad-cli", "sch", "export", "pdf", "-o", str(pdf), str(path)],
                           check=True, capture_output=True, timeout=60)
            subprocess.run(["pdftoppm", "-png", "-r", "110", "-singlefile", str(pdf), str(folder / "sch")],
                           check=True, capture_output=True, timeout=60)
            return folder / "sch.png"
        except (subprocess.SubprocessError, OSError):
            return None

    # ------------------------------------------------------------------ EM tuning (worker thread)
    def tune(self):
        d = self.design
        if d is None or self.tuning:
            return
        try:
            runs = max(1, int(self.v_runs.get()))
        except ValueError:
            runs = 4
        self.tuning, self._stop = True, False
        self.btn_tune.configure(state="disabled")
        self.btn_stop.configure(state="normal")
        self.pb.start(80)
        gen = self.gen
        work = self.tmp / f"tune{gen}"
        fast = self.v_fast.get()
        sweep = self.sweep
        self.add_msgs([("info", f"EM tuning: up to {runs} openEMS run(s) in {work} …")])

        def job():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    nd, net, run_dir = A.em_tune(A.redesign(d), work, runs=runs, fast=fast,
                                                 progress=lambda m: self.q.put(("log", gen, m)),
                                                 stop=lambda: self._stop)
                    self.q.put(("tuned", gen, nd, net, run_dir, sweep))
                except Exception as e:      # noqa: BLE001 - shown to the user
                    self.q.put(("tune_err", gen, str(e)))
        threading.Thread(target=job, daemon=True).start()

    def stop_tuning(self):
        self._stop = True
        self.add_msgs([("info", "stopping after the current EM run …")])

    def _tuning_done(self):
        self.tuning = False
        self.pb.stop()
        self.btn_tune.configure(state="normal")
        self.btn_stop.configure(state="disabled")

    def _on_log(self, text):
        if text.startswith(("  run", "EM tuning run")):
            self.add_msgs([("info", text.strip())])

    def _on_tune_err(self, text):
        self._tuning_done()
        self.add_msgs([("error", f"EM tuning failed: {text}")])

    def _on_tuned(self, d, net, run_dir, sweep):
        self._tuning_done()
        if net is None:
            self.add_msgs([("warning", "EM tuning stopped before the first run finished")])
            return
        self.design = d
        self.em = (net.f, net.s[:, 0, 0])
        self.em_dir = run_dir
        self.txt_table.delete("1.0", "end")
        self.txt_table.insert("1.0", A.table_text(d) + "\n\n" + A.tuning_text(d))
        last = d.tuned[-1]
        if last.get("band"):
            res = f"EM: worst |S11| in the band {last['worst_s11_db']:.1f} dB"
        else:
            res = (f"EM: resonance {last['f_res'] / 1e9:.4f} GHz ({100 * last['err']:+.2f} %), |S11(f0)| "
                   f"{last['s11_f0_db']:.1f} dB after {len(d.tuned)} run(s)")
        self.add_msgs([("ok", res + " — export writes this schematic with its EM result")])
        self.redraw()
        self._pattern()
        self.gen += 1
        threading.Thread(target=self._previews, args=(d, self.gen, sweep), daemon=True).start()

    def _pattern(self):
        from ..em import farfield as FF
        self.fig_pat.clear()
        ffs = FF.load(self.em_dir) if self.em_dir else {}
        if ffs:
            ff = next(iter(ffs.values()))
            FF.draw_cuts(self.fig_pat, ff, float(ff.pattern[0]) if len(ff.pattern) else float(ff.f[0]))
            self.fig_pat.tight_layout(rect=(0, 0, 1, 0.92))
            s = ff.summary(ff.k(self.design.spec.f0))
            self.add_msgs([("info", f"far field at {s['f'] / 1e9:g} GHz: Dmax {s['dmax_dbi']:.2f} dBi, gain "
                                    f"{s['gain_dbi']:.2f} dBi, efficiency {100 * s['efficiency']:.0f} %, "
                                    f"F/B {s['front_back_db']:.1f} dB")])
        self.canvas_pat.draw_idle()

    # ------------------------------------------------------------------ queue
    def _poll(self):
        try:
            while True:
                m = self.q.get_nowait()
                if m[1] != self.gen and m[0] not in ("log", "tuned", "tune_err"):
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

    def _on_design(self, d, curve, sweep):
        self.design, self.curve, self.sweep = d, curve, sweep
        self.txt_table.delete("1.0", "end")
        self.txt_table.insert("1.0", A.table_text(d))
        f, s = curve
        k0, km = int(np.argmin(abs(f - d.spec.f0))), int(np.argmin(abs(s)))
        self.show_msgs([("ok", f"{d.title} — export ready"),
                        ("info", f"closed-form model: |S11| {20 * np.log10(abs(s[k0])):.1f} dB at f0, minimum "
                                 f"{20 * np.log10(abs(s[km])):.1f} dB at {f[km] / 1e9:.4f} GHz. EM (open board, far "
                                 f"field) is the reference: 'Tune with EM' or simulate the exported schematic.")])
        self.redraw()

    def _on_layout(self, lay, diags):
        from ..layout.preview import draw
        self.fig_lay.clear()
        if lay is not None:
            bad = [x for x in diags if getattr(x, "level", "") in ("warning", "error")]
            draw(self.fig_lay, lay, bad)
        else:
            self.fig_lay.text(0.05, 0.5, "\n".join(map(str, diags))[:400], fontsize=9)
        self.canvas_lay.draw_idle()

    def _on_sch(self, png):
        self.img_sch.load(png)

    def redraw(self):
        self.fig.clear()
        d = self.design
        if d is not None and self.curve is not None:
            ax = self.fig.add_subplot(211)
            ax2 = self.fig.add_subplot(212, sharex=ax)
            f, s = self.curve
            z0 = d.spec.z0
            ax.plot(f / 1e9, 20 * np.log10(np.abs(s)), label="closed-form model")
            z = z0 * (1 + s) / (1 - s)
            ax2.plot(f / 1e9, z.real, label="R model")
            ax2.plot(f / 1e9, z.imag, label="X model")
            if self.em is not None:
                fe, se = self.em
                ze = z0 * (1 + se) / (1 - se)
                ax.plot(fe / 1e9, 20 * np.log10(np.abs(se)), label="EM (last tuning run)")
                ax2.plot(fe / 1e9, ze.real, "--", label="R EM")
                ax2.plot(fe / 1e9, ze.imag, "--", label="X EM")
            for a in (ax, ax2):
                a.axvline(d.spec.f0 / 1e9, color="gray", lw=0.8, ls=":")
                a.grid(True, alpha=0.4)
                a.legend(fontsize=8)
            ax.set_ylabel(f"|S11| [dB] (Z={z0:g} Ω)")
            ax2.set_ylabel("Zin [Ω]")
            ax2.set_xlabel("f [GHz]")
            ax2.set_ylim(-3 * z0, 4 * z0)
            ax.set_title(d.title, fontsize=10)
            self.fig.tight_layout()
        self.canvas.draw_idle()

    def show_msgs(self, msgs):
        self.msg.delete("1.0", "end")
        self.add_msgs(msgs)

    def add_msgs(self, msgs):
        for lv, text in msgs:
            self.msg.insert("end", text + "\n", lv)
        self.msg.see("end")

    # ------------------------------------------------------------------ export
    def export(self, open_in_gem: bool):
        d = self.design
        if d is None:
            messagebox.showerror("Antenna wizard", "No valid design to export (see the messages).", parent=self.top)
            return
        folder = self.out_var.get().strip()
        if not folder:
            folder = filedialog.askdirectory(parent=self.top, title="Folder for the new schematic",
                                             initialdir=self.start_dir)
            if not folder:
                return
            self.out_var.set(folder)
        name = self.name_var.get().strip() or A.default_name(d)
        target = Path(folder) / name / f"{name}.kicad_sch"
        if target.exists() and not messagebox.askyesno("Antenna wizard", f"{target} exists. Overwrite?",
                                                        parent=self.top):
            return
        try:
            path = d.write(Path(folder) / name, name, *self.sweep)
            if self.em_dir is not None and self.em is not None:      # the tuning run is this design's EM result
                from ..results import write_touchstone
                from ..em import farfield as FF
                import skrf as rf
                em = Path(folder) / name / f"{name}.gem" / "em"
                if em.exists():
                    shutil.rmtree(em)
                shutil.copytree(self.em_dir, em)
                fe, se = self.em
                write_touchstone(rf.Network(frequency=rf.Frequency.from_f(fe, unit="Hz"), s=se.reshape(-1, 1, 1),
                                            z0=d.spec.z0, name=name), em)
                FF.write_pngs(em, em.parent / "antenna")
        except OSError as e:
            messagebox.showerror("Antenna wizard", str(e), parent=self.top)
            return
        self.add_msgs([("ok", f"wrote {path}")])
        if open_in_gem and self.on_open:
            self.on_open(path)
        else:
            messagebox.showinfo("Antenna wizard", f"Wrote {path}", parent=self.top)

    def close(self):
        self._stop = True
        shutil.rmtree(self.tmp, ignore_errors=True)
        self.top.destroy()


def run() -> int:
    """Stand-alone wizard (gem antenna --gui)."""
    root = tk.Tk()
    root.withdraw()
    w = AntennaWizard(root)
    w.top.protocol("WM_DELETE_WINDOW", lambda: (w.close(), root.destroy()))
    root.mainloop()
    return 0

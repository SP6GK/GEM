"""Transistor matching window (spec §18.6): load-pull table, band, network options, source vias and substrate
on the left; Smith chart (targets vs presented), estimates over the band, design table and layout on the
right. The design runs in a worker thread (about half a minute)."""
from __future__ import annotations

import queue
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Callable

import numpy as np

from ..synth import loadpull as L
from ..synth import matching as M
from ..synth import report as R
from ..units import Kind, UnitError, to_si
from .filter_wizard import SUB_FIELDS, substrate_text

SUB_START = {"Er": "3.66", "H": "0.508mm", "T": "35um", "TanD": "0.0037", "Fref": "1GHz"}
STYLES = {"Lines + shunt capacitors": "caps", "Lines + open stubs only": "stubs"}
EXAMPLE = """# f [MHz] ; Zs ; Zl ; P [W] ; Gain [dB] ; eff [%]      (last three optional)
# Zs, Zl: impedance the board presents to gate / drain
[power]
1810 ; 1.8 - j5.4 ; 3.0 - j1.2 ; 44 ; 19.1 ; 60.9
1840 ; 1.6 - j5.8 ; 3.0 - j1.2 ; 44 ; 19.6 ; 62.6
1880 ; 1.8 - j6.1 ; 2.9 - j1.6 ; 44 ; 19.1 ; 60.9
[efficiency]
1810 ; 1.8 - j5.4 ; 1.9 + j0.0 ; 33 ; 20.9 ; 69.4
1840 ; 1.6 - j5.8 ; 1.9 + j0.0 ; 31 ; 21.7 ; 69.4
1880 ; 1.8 - j6.1 ; 1.8 - j0.2 ; 32 ; 21.6 ; 70.7
"""
FIELDS = (("f1", "Band from", "1810MHz", "= to: single frequency"), ("f2", "to", "1880MHz", ""),
          ("sections", "Sections", "2", "1..4 per side"), ("z0", "Z0 [Ω]", "50", ""),
          ("wmin", "Min. line width", "", "blank: Z0 line width"), ("wmax", "Max. line width", "12mm", ""),
          ("lead_w", "Lead pad width", "", "blank: as section 1"), ("lead_l", "Lead pad length", "2mm", ""))
VIAS = (("vias", "Number of vias", "20", "0: source ideally grounded"), ("via_d", "Diameter", "0.3mm", ""),
        ("via_pitch", "Pitch", "", "blank: 2 x diameter"), ("via_rows", "Rows gate to drain", "", "blank: square field"),
        ("ls", "or inductance", "", "known value, e.g. 5pH (overrides the vias)"))


def parse_spec(v: dict[str, str], table: str) -> M.MatchSpec:
    """Field texts -> MatchSpec (ValueError with a readable message)."""
    def q(key, k, what, opt=False):
        t = v[key].strip()
        if not t and opt:
            return None
        try:
            return float(to_si(t, k))
        except (UnitError, ValueError) as e:
            raise ValueError(f"{what}: {e}") from None

    def n(key, what):
        try:
            return int(v[key])
        except ValueError:
            raise ValueError(f"{what}: '{v[key]}' is not a whole number") from None
    f1 = q("f1", Kind.FREQ, "band")
    return M.MatchSpec(L.parse_table(table), f1, q("f2", Kind.FREQ, "band", True) or f1, sections=n("sections", "sections"),
                       style=STYLES[v["style"]], mix=float(v["mix"]) / 100, z0=q("z0", Kind.RES, "Z0"),
                       vias=n("vias", "number of vias"), via_d=q("via_d", Kind.LENGTH, "via diameter"),
                       via_rows=n("via_rows", "via rows") if v["via_rows"].strip() else None,
                       ls=q("ls", Kind.IND, "source inductance", True), via_pitch=q("via_pitch", Kind.LENGTH, "via pitch", True),
                       lead_w=q("lead_w", Kind.LENGTH, "lead pad width", True), lead_l=q("lead_l", Kind.LENGTH, "lead pad length"),
                       bias=v["bias"] == "1", dc_block=100e-12 if v["dc"] == "1" else None, pkg=v["pkg"],
                       wmin=q("wmin", Kind.LENGTH, "min. width", True), wmax=q("wmax", Kind.LENGTH, "max. width"))


class MatchWindow:
    def __init__(self, master, get_substrate: Callable | None = None, on_open: Callable[[Path], None] | None = None,
                 start_dir: str = ""):
        from .app import scrollable
        self.top = tk.Toplevel(master)
        self.top.title("GEM — Transistor matching")
        self.top.geometry("1400x900")
        self.get_substrate, self.on_open = get_substrate, on_open
        self.start_dir = start_dir or str(Path.cwd())
        self.q: queue.Queue = queue.Queue()
        self.busy = False
        self.design: M.MatchDesign | None = None
        self.v = {k: tk.StringVar(value=d) for k, _, d, _ in FIELDS + VIAS}
        self.v |= {"style": tk.StringVar(value=next(iter(STYLES))), "mix": tk.StringVar(value="0"),
                   "bias": tk.StringVar(value="1"), "dc": tk.StringVar(value="1"), "pkg": tk.StringVar(value="0603")}
        pw = ttk.PanedWindow(self.top, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = scrollable(pw, 520)
        right = ttk.Notebook(pw)
        pw.add(left.master_frame, weight=0)
        pw.add(right, weight=1)
        self._left(left)
        self._right(right)
        self.top.after(120, self._poll)

    @staticmethod
    def _rows(f, rows, var):
        for r, (k, label, _, hint) in enumerate(rows):
            ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", padx=(4, 6), pady=1)
            ttk.Entry(f, textvariable=var[k], width=12).grid(row=r, column=1, sticky="we", pady=1)
            ttk.Label(f, text=hint, foreground="gray40").grid(row=r, column=2, sticky="w", padx=4)

    def _left(self, p):
        a = ttk.LabelFrame(p, text="Load-pull table (datasheet)")
        a.grid(row=0, column=0, sticky="we", padx=6, pady=4)
        self.txt_table = tk.Text(a, width=66, height=15, font="TkFixedFont", wrap="none")
        self.txt_table.insert("1.0", EXAMPLE)
        self.txt_table.pack(fill="both", expand=True)
        ab = ttk.Frame(a)
        ab.pack(anchor="w")
        ttk.Button(ab, text="Load…", command=self.load_table).pack(side="left", padx=2, pady=2)
        ttk.Button(ab, text="Save…", command=self.save_table).pack(side="left", padx=2)
        b = ttk.LabelFrame(p, text="Match")
        b.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        self._rows(b, FIELDS, self.v)
        n = len(FIELDS)
        for r, (label, key, vals) in enumerate((("Networks", "style", tuple(STYLES)), ("Capacitors", "pkg", tuple(M.CAP_W))), n):
            ttk.Label(b, text=label).grid(row=r, column=0, sticky="w", padx=(4, 6))
            ttk.Combobox(b, textvariable=self.v[key], values=vals, state="readonly", width=24).grid(
                row=r, column=1, columnspan=2, sticky="w", pady=1)
        ttk.Label(b, text="Load goal").grid(row=n + 2, column=0, sticky="w", padx=(4, 6))
        g = ttk.Frame(b)
        g.grid(row=n + 2, column=1, columnspan=2, sticky="w")
        ttk.Label(g, text="power").pack(side="left")
        ttk.Scale(g, from_=0, to=100, length=150, command=lambda x: self.v["mix"].set(f"{float(x):.0f}")).pack(side="left", padx=4)
        ttk.Label(g, text="efficiency").pack(side="left")
        ttk.Label(g, textvariable=self.v["mix"], width=4).pack(side="left")
        for r, (t, k) in enumerate((("quarter-wave bias feed", "bias"), ("DC-block capacitor (100 pF)", "dc")), n + 3):
            ttk.Checkbutton(b, text=t, variable=self.v[k], onvalue="1", offvalue="0").grid(
                row=r, column=0, columnspan=3, sticky="w", padx=4)
        c = ttk.LabelFrame(p, text="Source-to-ground vias")
        c.grid(row=2, column=0, sticky="we", padx=6, pady=4)
        self._rows(c, VIAS, self.v)
        d = ttk.LabelFrame(p, text="Substrate")
        d.grid(row=3, column=0, sticky="we", padx=6, pady=4)
        self.sub_kind = tk.StringVar(value="MSUB")
        ttk.Label(d, text="Type").grid(row=0, column=0, sticky="w", padx=(4, 6))
        ttk.Combobox(d, textvariable=self.sub_kind, values=("MSUB", "MSUBW"), state="readonly", width=10).grid(
            row=0, column=1, sticky="w")
        self.sub_vars = {k: tk.StringVar(value=SUB_START.get(k, "")) for k in SUB_FIELDS}
        for r, k in enumerate(SUB_FIELDS, 1):
            ttk.Label(d, text=k).grid(row=r, column=0, sticky="w", padx=(4, 6))
            ttk.Entry(d, textvariable=self.sub_vars[k], width=12).grid(row=r, column=1, sticky="we", pady=1)
        if self.get_substrate:
            ttk.Button(d, text="From GEM window", command=self.sub_from_gem).grid(row=9, column=0, columnspan=2, sticky="w", padx=2)
        e = ttk.Frame(p)
        e.grid(row=4, column=0, sticky="we", padx=6, pady=6)
        self.b_run = ttk.Button(e, text="Design", style="Accent.TButton", command=self.run)
        self.b_run.pack(side="left", padx=2)
        ttk.Button(e, text="Export schematics…", command=lambda: self.export(False)).pack(side="left", padx=2)
        if self.on_open:
            ttk.Button(e, text="Export & open output network", command=lambda: self.export(True)).pack(side="left", padx=2)
        self.pb = ttk.Progressbar(p, mode="indeterminate")
        self.pb.grid(row=5, column=0, sticky="we", padx=6)
        self.lbl = ttk.Label(p, text="", foreground="gray30", wraplength=410, justify="left")
        self.lbl.grid(row=6, column=0, sticky="w", padx=6)

    def _right(self, nb):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        self.figs = {}
        for name in ("Match", "Input layout", "Output layout"):
            fr = ttk.Frame(nb)
            nb.add(fr, text=name)
            fig = Figure(figsize=(8, 6))
            cv = FigureCanvasTkAgg(fig, master=fr)
            NavigationToolbar2Tk(cv, fr).update()
            cv.get_tk_widget().pack(fill="both", expand=True)
            self.figs[name] = (fig, cv)
        fr = ttk.Frame(nb)
        nb.insert(1, fr, text="Report")
        self.txt = tk.Text(fr, font="TkFixedFont", wrap="none")
        self.txt.pack(fill="both", expand=True)

    # ---- actions
    def load_table(self):
        p = filedialog.askopenfilename(parent=self.top, initialdir=self.start_dir)
        if p:
            self.txt_table.delete("1.0", "end")
            self.txt_table.insert("1.0", Path(p).read_text())

    def save_table(self):
        p = filedialog.asksaveasfilename(parent=self.top, initialdir=self.start_dir, defaultextension=".txt")
        if p:
            Path(p).write_text(self.txt_table.get("1.0", "end"))

    def sub_from_gem(self):
        got = self.get_substrate()
        if not got or got[0] not in ("MSUB", "MSUBW"):
            messagebox.showinfo("Transistor matching", "No MSUB / MSUBW substrate in the GEM window.", parent=self.top)
            return
        self.sub_kind.set(got[0])
        for k in SUB_FIELDS:
            if got[1].get(k):
                self.sub_vars[k].set(got[1][k])

    def run(self):
        if self.busy:
            return
        try:
            spec = parse_spec({k: x.get() for k, x in self.v.items()}, self.txt_table.get("1.0", "end"))
            sub = R.substrate_from_text(substrate_text(self.sub_kind.get(), {k: x.get() for k, x in self.sub_vars.items()}),
                                        self.sub_kind.get())
        except ValueError as e:
            self.lbl.configure(text=f"error: {e}", foreground="#b00020")
            return
        self.busy = True
        self.b_run.configure(state="disabled")
        self.pb.start(60)

        def job():
            try:
                self.q.put(("done", M.design(spec, sub, progress=lambda m: self.q.put(("log", m)))))
            except Exception as e:                       # noqa: BLE001 - shown to the user
                self.q.put(("err", str(e)))
        threading.Thread(target=job, daemon=True).start()

    def _poll(self):
        try:
            while True:
                kind, x = self.q.get_nowait()
                if kind == "log":
                    self.lbl.configure(text=x, foreground="gray30")
                    continue
                self.busy = False
                self.pb.stop()
                self.b_run.configure(state="normal")
                if kind == "err":
                    self.lbl.configure(text=f"error: {x}", foreground="#b00020")
                else:
                    self.show(x)
        except queue.Empty:
            pass
        except tk.TclError:
            return
        if self.top.winfo_exists():
            self.top.after(120, self._poll)

    def show(self, d: M.MatchDesign):
        self.design = d
        warn = [m for lv, m in d.notes if lv == "warning"]
        self.lbl.configure(text="done" + ("; warnings:\n" + "\n".join(warn) if warn else ""),
                           foreground="#a05a00" if warn else "#106010")
        self.txt.delete("1.0", "end")
        self.txt.insert("1.0", M.report(d))
        fig, cv = self.figs["Match"]
        fig.clf()
        draw_match(fig, d)
        cv.draw_idle()
        from ..layout.placer import place
        from ..layout.preview import draw
        for side, n in d.nets.items():
            fig, cv = self.figs[f"{side.capitalize()} layout"]
            fig.clf()
            des, _ = M.to_design(n.parts(), n.board(side))
            lay, diags = place(des)
            if lay is not None:
                draw(fig, lay, diags)
            cv.draw_idle()

    def export(self, open_it: bool):
        d = self.design
        if d is None:
            messagebox.showinfo("Transistor matching", "Run a design first.", parent=self.top)
            return
        folder = filedialog.askdirectory(parent=self.top, initialdir=self.start_dir, title="Folder for the schematics")
        if not folder:
            return
        base = f"match_{d.spec.fc / 1e6:.0f}MHz"
        dst = {s: Path(folder) / f"{base}_{s}" for s in d.nets}
        have = [str(p) for p in dst.values() if (p / f"{p.name}.kicad_sch").exists()]
        if have and not messagebox.askyesno("Transistor matching", "Overwrite?\n" + "\n".join(have), parent=self.top):
            return
        paths = {s: n.write(dst[s], dst[s].name) for s, n in d.nets.items()}
        self.lbl.configure(text="wrote " + ", ".join(map(str, paths.values())), foreground="#106010")
        if open_it and self.on_open:
            self.on_open(paths.get("output") or next(iter(paths.values())))


def draw_match(fig, d: M.MatchDesign) -> None:
    """Smith chart (normalised to 10 ohm: power-device impedances) and the mismatch over the band."""
    from .smith import draw_grid
    ax = fig.add_subplot(121)
    draw_grid(ax)
    zn = 10.0
    g = lambda z: (z - zn) / (z + zn)                                                     # noqa: E731
    for (side, n), col in zip(d.nets.items(), ("#1f77b4", "#d62728")):
        t, z = g(n.target), g(n.z)
        ax.plot(t.real, t.imag, "o--", color=col, mfc="none", ms=6, lw=1, label=f"{side}: target")
        ax.plot(z.real, z.imag, "x-", color=col, ms=5, lw=1.4, label=f"{side}: network")
    ax.set_title("board impedance at the leads (10 Ω chart)", fontsize=9)
    ax.legend(fontsize=7, loc="lower left")
    ax2 = fig.add_subplot(222)
    p = d.performance()
    f = d.t.f / 1e6
    mk = "o-" if len(f) == 1 else "-"
    for (side, n), col in zip(d.nets.items(), ("#1f77b4", "#d62728")):
        ax2.plot(f, L.loss_db(n.gamma), mk, color=col, label=f"{side} mismatch")
        ax2.plot(f, n.loss_db, marker="s" if len(f) == 1 else None, color=col, ls=":", label=f"{side} network loss")
    ax2.set_ylabel("dB")
    ax2.legend(fontsize=7)
    ax3 = fig.add_subplot(224, sharex=ax2)
    if "p_lo" in p:
        ax3.fill_between(f, p["p_lo"], p["p_hi"], alpha=0.35, label="output power estimate [W]")
        ax3.plot(f, d.t.p_w, "k:", label="table [W]")
    if "rl_db" in p:
        ax3.plot(f, p["rl_db"], mk, label="input return loss [dB]")
    if "gain_db" in p:
        ax3.plot(f, p["gain_db"], mk, label="gain estimate [dB]")
    ax3.set_xlabel("f [MHz]")
    ax3.legend(fontsize=7)
    for a in (ax2, ax3):
        a.grid(True, alpha=0.4)
    fig.tight_layout()


def run() -> int:
    root = tk.Tk()
    root.withdraw()
    w = MatchWindow(root)
    w.top.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()
    return 0

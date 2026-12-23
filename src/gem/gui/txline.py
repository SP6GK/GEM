"""TX line calculator window (spec §17): line type and substrate on the left, width <-> impedance and
electrical <-> physical length, results and a cross-section sketch on the right. Computation runs
in a worker thread (the 2D field solver takes 0.3-3 s per cross-section, cached afterwards)."""
from __future__ import annotations

import queue
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Callable

from ..synth import txcalc as T
from ..units import Kind, UnitError, to_si

TYPES = {title: key for key, title in T.KINDS.items()}
MSUB_FIELDS = (("Er", "4.4"), ("H", "1.6mm"), ("T", "35um"), ("TanD", "0.02"))
STACK_DEFAULT = "H=0.2mm/0.5mm/0.2mm/0.5mm/0.2mm, Er=4.4, TanD=0.02, T=35um, Gnd=L2/L5"


def build_line(v: dict[str, str]) -> tuple[T.TxLine, float]:
    """Field texts -> (TxLine, f). Raises ValueError with a readable message."""
    from ..synth import report as R
    kind = TYPES[v["type"]]

    def q(key, k, what, opt=False):
        t = v.get(key, "").strip()
        if not t and opt:
            return None
        try:
            return to_si(t, k)
        except (UnitError, ValueError) as e:
            raise ValueError(f"{what}: {e}") from None
    if v["sub_kind"] == "STACKUP":
        from ..build import build_substrate
        from ..elements import REGISTRY
        from ..units import parse_value_string
        sub = build_substrate("SUB1", "STACKUP", REGISTRY["STACKUP"].resolve_params(parse_value_string(v["stackup"])), None)
        layer = sub.stackup.index(v["layer"] or "L1")
    else:
        sub = R.substrate_from_text(", ".join(f"{k}={v[k]}" for k, _ in MSUB_FIELDS), v["sub_kind"])
        layer = 1
    return T.TxLine(kind, sub, q("w", Kind.LENGTH, "W", True) or 0.0, q("s", Kind.LENGTH, "S", True),
                    q("g", Kind.LENGTH, "G", True), layer), q("f", Kind.FREQ, "f")


class TxLineWindow:
    def __init__(self, master, get_substrate: Callable | None = None):
        self.top = tk.Toplevel(master)
        self.top.title("GEM — TX line calculator")
        self.top.geometry("1150x640")
        self.get_substrate = get_substrate
        self.q: queue.Queue = queue.Queue()
        self.busy = False
        self.v = {k: tk.StringVar(value=d) for k, d in (
            ("type", T.KINDS["microstrip"]), ("sub_kind", "MSUB"), ("stackup", STACK_DEFAULT), ("layer", "L3"),
            ("w", "3mm"), ("s", "0.3mm"), ("g", ""), ("z0", "50"), ("f", "2GHz"), ("e", "90"), ("l", "25mm"),
            ("solve", "W"))}
        for k, d in MSUB_FIELDS:
            self.v[k] = tk.StringVar(value=d)
        pw = ttk.PanedWindow(self.top, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw)
        right = ttk.Frame(pw)
        pw.add(left, weight=0)
        pw.add(right, weight=1)
        self._left(left)
        self._right(right)
        self.top.after(100, self._poll)
        self.kind_changed()

    @staticmethod
    def _row(f, r, label, w, hint=""):
        ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", padx=(4, 6), pady=1)
        w.grid(row=r, column=1, sticky="we", pady=1)
        if hint:
            ttk.Label(f, text=hint, foreground="gray40").grid(row=r, column=2, sticky="w", padx=4)

    def _left(self, p):
        a = ttk.LabelFrame(p, text="Line")
        a.grid(row=0, column=0, sticky="we", padx=6, pady=4)
        cb = ttk.Combobox(a, textvariable=self.v["type"], values=list(TYPES), state="readonly", width=46)
        cb.bind("<<ComboboxSelected>>", lambda e: self.kind_changed())
        self._row(a, 0, "Type", cb)
        b = ttk.LabelFrame(p, text="Substrate")
        b.grid(row=1, column=0, sticky="we", padx=6, pady=4)
        self.cb_sub = ttk.Combobox(b, textvariable=self.v["sub_kind"], values=("MSUB", "MSUBW", "STACKUP"),
                                   state="readonly", width=10)
        self.cb_sub.bind("<<ComboboxSelected>>", lambda e: self.kind_changed())
        self._row(b, 0, "Kind", self.cb_sub)
        self.sub_entries = {}
        for r, (k, _) in enumerate(MSUB_FIELDS, 1):
            e = ttk.Entry(b, textvariable=self.v[k], width=14)
            self.sub_entries[k] = e
            self._row(b, r, k, e)
        self.e_stack = ttk.Entry(b, textvariable=self.v["stackup"], width=46)
        self._row(b, 5, "STACKUP", self.e_stack)
        self.e_layer = ttk.Entry(b, textvariable=self.v["layer"], width=8)
        self._row(b, 6, "Layer", self.e_layer, "stripline: L2.., In1.Cu..")
        bb = ttk.Frame(b)
        bb.grid(row=7, column=0, columnspan=3, sticky="w")
        if self.get_substrate:
            ttk.Button(bb, text="From GEM window", command=self.sub_from_gem).pack(side="left", padx=2, pady=2)
        ttk.Button(bb, text="From schematic…", command=self.sub_from_file).pack(side="left", padx=2, pady=2)
        c = ttk.LabelFrame(p, text="Dimensions / impedance")
        c.grid(row=2, column=0, sticky="we", padx=6, pady=4)
        self._row(c, 0, "W", ttk.Entry(c, textvariable=self.v["w"], width=12), "strip width")
        self.e_s = ttk.Entry(c, textvariable=self.v["s"], width=12)
        self._row(c, 1, "S", self.e_s, "CPWG slot")
        self.e_g = ttk.Entry(c, textvariable=self.v["g"], width=12)
        self._row(c, 2, "G", self.e_g, "CPWG side ground (blank: default)")
        self._row(c, 3, "Z0 [Ω]", ttk.Entry(c, textvariable=self.v["z0"], width=12), "target")
        self._row(c, 4, "f", ttk.Entry(c, textvariable=self.v["f"], width=12))
        self.solve_frame = ttk.Frame(c)
        self.solve_frame.grid(row=5, column=0, columnspan=3, sticky="w", padx=4)
        ttk.Label(self.solve_frame, text="CPWG: solve").pack(side="left")
        for t in ("W", "S"):
            ttk.Radiobutton(self.solve_frame, text=t, value=t, variable=self.v["solve"]).pack(side="left")
        cb2 = ttk.Frame(c)
        cb2.grid(row=6, column=0, columnspan=3, sticky="w", pady=3)
        self.b_syn = ttk.Button(cb2, text="Z0 → width", style="Accent.TButton", command=lambda: self.run("syn"))
        self.b_syn.pack(side="left", padx=2)
        self.b_ana = ttk.Button(cb2, text="Width → Z0", command=lambda: self.run("ana"))
        self.b_ana.pack(side="left", padx=2)
        d = ttk.LabelFrame(p, text="Length / phase shift (at f)")
        d.grid(row=3, column=0, sticky="we", padx=6, pady=4)
        self._row(d, 0, "θ [deg]", ttk.Entry(d, textvariable=self.v["e"], width=12), "electrical length")
        self._row(d, 1, "L", ttk.Entry(d, textvariable=self.v["l"], width=12), "physical length")
        db = ttk.Frame(d)
        db.grid(row=2, column=0, columnspan=3, sticky="w", pady=3)
        ttk.Button(db, text="θ → L", command=lambda: self.run("e2l")).pack(side="left", padx=2)
        ttk.Button(db, text="L → θ", command=lambda: self.run("l2e")).pack(side="left", padx=2)
        self.pb = ttk.Progressbar(p, mode="indeterminate")
        self.pb.grid(row=4, column=0, sticky="we", padx=6, pady=4)

    def _right(self, p):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        self.txt = tk.Text(p, height=11, font="TkFixedFont", wrap="word")
        self.txt.pack(side="top", fill="x", padx=4, pady=4)
        self.fig = Figure(figsize=(6, 3.5))
        self.canvas = FigureCanvasTkAgg(self.fig, master=p)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    def kind_changed(self):
        kind = TYPES[self.v["type"].get()]
        if kind == "stripline":
            self.v["sub_kind"].set("STACKUP")
        stack = self.v["sub_kind"].get() == "STACKUP"
        if kind == "microstrip" and stack:
            pass                                   # microstrip on L1 of a stackup is allowed
        for e in self.sub_entries.values():
            e.configure(state="disabled" if stack else "normal")
        self.e_stack.configure(state="normal" if stack else "disabled")
        self.e_layer.configure(state="normal" if stack and kind == "stripline" else "disabled")
        for w in (self.e_s, self.e_g):
            w.configure(state="normal" if kind == "cpwg" else "disabled")
        for w in self.solve_frame.winfo_children():
            if isinstance(w, ttk.Radiobutton):
                w.configure(state="normal" if kind == "cpwg" else "disabled")

    def sub_from_gem(self):
        got = self.get_substrate() if self.get_substrate else None
        if not got:
            messagebox.showinfo("TX line calculator", "No schematic loaded in the GEM window.", parent=self.top)
            return
        kind, fields = got
        if kind in ("MSUB", "MSUBW"):
            self.v["sub_kind"].set(kind)
            for k, _ in MSUB_FIELDS:
                if fields.get(k):
                    self.v[k].set(fields[k])
        self.kind_changed()

    def sub_from_file(self):
        path = filedialog.askopenfilename(parent=self.top, filetypes=[("KiCad schematic", "*.kicad_sch")])
        if not path:
            return
        from ..kicad import load_schematic
        from ..gui.model import show
        from ..elements import REGISTRY
        try:
            d, _ = load_schematic(Path(path))
            sub = next(iter(d.substrates.values()))
        except Exception as e:                  # noqa: BLE001 - shown to the user
            messagebox.showerror("TX line calculator", str(e), parent=self.top)
            return
        if sub.kind == "STACKUP":
            self.v["sub_kind"].set("STACKUP")
            self.v["stackup"].set(", ".join(f"{k}={show(v, REGISTRY['STACKUP'].param(k).kind)}"
                                            for k, v in sub.params.items() if v not in (None, "")))
        else:
            self.v["sub_kind"].set(sub.kind)
            for k, _ in MSUB_FIELDS:
                prm = REGISTRY[sub.kind].param(k)
                self.v[k].set(show(sub.params.get(k, prm.default), prm.kind))
        self.kind_changed()

    # ---- computation (worker thread)
    def run(self, what: str):
        if self.busy:
            return
        try:
            line, f = build_line({k: x.get() for k, x in self.v.items()})
            z0 = float(self.v["z0"].get()) if what == "syn" else None
            theta = float(self.v["e"].get()) if what == "e2l" else None
            length = to_si(self.v["l"].get(), Kind.LENGTH) if what == "l2e" else None
        except (ValueError, UnitError) as e:
            self.show(f"error: {e}")
            return
        solve = "s" if line.kind == "cpwg" and self.v["solve"].get() == "S" else "w"
        self.busy = True
        self.pb.start(60)

        def job():
            try:
                ln = T.synthesize(line, z0, f, solve) if z0 is not None else line
                r = T.analyse(ln, f)
                self.q.put(("ok", ln, r, theta, length))
            except (T.TxError, ValueError) as e:
                self.q.put(("err", str(e)))
        threading.Thread(target=job, daemon=True).start()

    def _poll(self):
        try:
            while True:
                m = self.q.get_nowait()
                self.busy = False
                self.pb.stop()
                if m[0] == "err":
                    self.show(f"error: {m[1]}")
                    continue
                _, ln, r, theta, length = m
                self.v["w"].set(f"{ln.w * 1e3:.4g}mm")
                if ln.kind == "cpwg" and ln.s:
                    self.v["s"].set(f"{ln.s * 1e3:.4g}mm")
                if theta is not None:
                    self.v["l"].set(f"{r.length_for(theta) * 1e3:.4g}mm")
                if length is not None:
                    self.v["e"].set(f"{r.theta_for(length):.4g}")
                self.show(T.report(ln, r, theta, length))
                self.draw(ln)
        except queue.Empty:
            pass
        except tk.TclError:
            return
        if self.top.winfo_exists():
            self.top.after(100, self._poll)

    def show(self, text: str):
        self.txt.delete("1.0", "end")
        self.txt.insert("1.0", text)

    def draw(self, ln: T.TxLine):
        """Cross-section sketch (not to scale vertically for very thin stacks)."""
        from matplotlib.patches import Rectangle
        self.fig.clf()
        ax = self.fig.add_subplot(111)
        stk = getattr(ln.sub, "stackup", None)
        if stk is None:
            from ..stackup import Stackup
            stk = Stackup([ln.sub.h], [ln.sub.er], [ln.sub.tand], t=ln.sub.t, planes=[2])
        mm = 1e3
        t = stk.t * mm
        span = max(ln.w * mm * 6, (ln.w + 2 * (ln.s or 0) + 2 * (ln.ground() if ln.kind == "cpwg" else 0)) * mm * 1.3,
                   stk.thickness * mm * 3)
        for d in range(stk.n - 1):
            z1, z0_ = stk.z(d + 1) * mm - t / 2, stk.z(d + 2) * mm + t / 2
            ax.add_patch(Rectangle((-span / 2, z0_), span, z1 - z0_, facecolor="#dfe9cf", edgecolor="#8aa070", lw=0.5))
            ax.text(span / 2, (z0_ + z1) / 2, f" Er {stk.er[d]:g}", fontsize=7, va="center")
        for k in stk.planes:
            z = stk.z(k) * mm
            ax.add_patch(Rectangle((-span / 2, z - t / 2), span, t, facecolor="#7f9fcf", edgecolor="none"))
        zc = stk.z(ln.layer) * mm
        cu = "#c8792a"
        ax.add_patch(Rectangle((-ln.w * mm / 2, zc - t / 2), ln.w * mm, t, facecolor=cu))
        if ln.kind == "cpwg":
            g, s = ln.ground() * mm, ln.s * mm
            for sg in (-1, 1):
                x0 = sg * (ln.w * mm / 2 + s) if sg > 0 else -(ln.w * mm / 2 + s + g)
                ax.add_patch(Rectangle((x0, zc - t / 2), g, t, facecolor=cu))
        ax.set_xlim(-span / 2, span / 2 + span * 0.12)
        ax.set_ylim(-t, stk.z(1) * mm + max(t, stk.thickness * mm * 0.3) + t)
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("z [mm]")
        ax.set_title(ln.label(), fontsize=9)
        self.fig.tight_layout()
        self.canvas.draw_idle()


def run() -> int:
    root = tk.Tk()
    root.withdraw()
    w = TxLineWindow(root)
    w.top.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()
    return 0

"""TX line calculator window (spec §17): line type and substrate on the right, width <-> impedance and
electrical <-> physical length, results and a cross-section sketch on the left. Computation runs
in a worker thread (the 2D field solver takes 0.3-3 s per cross-section, cached afterwards)."""
from __future__ import annotations

import queue
import threading
from pathlib import Path
from typing import Callable

from PySide6 import QtCore, QtWidgets

from ..synth import txcalc as T
from ..units import Kind, UnitError, to_si
from . import qt
from .qt import Busy, Combo, Group, Plot, TextBox, Var, button, entry, radio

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


class TxLineWindow(QtWidgets.QWidget):
    TITLE = "TX line calculator"

    def __init__(self, get_substrate: Callable | None = None):
        qt.application()
        super().__init__()
        self.setWindowTitle(f"GEM — {self.TITLE}")
        self.resize(1180, 720)
        self.get_substrate = get_substrate
        self.q: queue.Queue = queue.Queue()
        self.busy = False
        self.v = {k: Var(d) for k, d in (
            ("type", T.KINDS["microstrip"]), ("sub_kind", "MSUB"), ("stackup", STACK_DEFAULT), ("layer", "L3"),
            ("w", "3mm"), ("s", "0.3mm"), ("g", ""), ("z0", "50"), ("f", "2GHz"), ("e", "90"), ("l", "25mm"),
            ("solve", "W"), *MSUB_FIELDS)}
        self.txt = TextBox(wrap=True, lines=8)
        self.txt.set("press Z0 → width, Width → Z0, θ → L or L → θ")
        self.plot = Plot(toolbar=False)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(qt.splitter(qt.splitter(self.txt, self.plot, vertical=True, sizes=(170, 510), stretch=(0, 1)),
                                  qt.scroll_panel(*self._panel(), width=430), sizes=(740, 440), stretch=(1, 0)))
        self._timer = QtCore.QTimer(self, interval=100)
        self._timer.timeout.connect(self._poll)
        self._timer.start()
        self.kind_changed()

    def _panel(self):
        v = self.v
        a = Group("Line")
        a.row("Type", Combo(v["type"], TYPES, self.kind_changed, width=30))
        b = Group("Substrate")
        self.cb_sub = b.row("Kind", Combo(v["sub_kind"], ("MSUB", "MSUBW", "STACKUP"), self.kind_changed))
        self.sub_entries = {k: b.row(k, entry(v[k])) for k, _ in MSUB_FIELDS}
        self.e_stack = b.row("STACKUP", entry(v["stackup"]))
        self.e_layer = b.row("Layer", entry(v["layer"]), "stripline: L2.., In1.Cu..")
        bt = [button("From GEM window", self.sub_from_gem)] if self.get_substrate else []
        b.wide(qt.box(*bt, button("From schematic…", self.sub_from_file)))
        c = Group("Dimensions / impedance")
        c.row("W", entry(v["w"]), "strip width")
        self.e_s = c.row("S", entry(v["s"]), "CPWG slot")
        self.e_g = c.row("G", entry(v["g"]), "CPWG side ground (blank: default)")
        c.row("Z0 [Ω]", entry(v["z0"]), "target")
        c.row("f", entry(v["f"]))
        self.solve_row = c.wide(qt.box(qt.label("CPWG: solve"), *(radio(t, t, v["solve"]) for t in ("W", "S"))))
        c.wide(qt.box(button("Z0 → width", lambda: self.run("syn"), accent=True),
                      button("Width → Z0", lambda: self.run("ana"))))
        d = Group("Length / phase shift (at f)")
        d.row("θ [deg]", entry(v["e"]), "electrical length")
        d.row("L", entry(v["l"]), "physical length")
        d.wide(qt.box(button("θ → L", lambda: self.run("e2l")), button("L → θ", lambda: self.run("l2e"))))
        self.pb = Busy()
        return [a, b, c, d, self.pb]

    def kind_changed(self):
        kind = TYPES[self.v["type"].get()]
        if kind == "stripline":
            self.v["sub_kind"].set("STACKUP")
        stack = self.v["sub_kind"].get() == "STACKUP"     # microstrip on L1 of a stackup is allowed
        for e in self.sub_entries.values():
            e.setEnabled(not stack)
        self.e_stack.setEnabled(stack)
        self.e_layer.setEnabled(stack and kind == "stripline")
        for w in (self.e_s, self.e_g, self.solve_row):
            w.setEnabled(kind == "cpwg")

    def sub_from_gem(self):
        got = self.get_substrate() if self.get_substrate else None
        if not got:
            qt.info(self, self.TITLE, "No schematic loaded in the GEM window.")
            return
        kind, fields = got
        if kind in ("MSUB", "MSUBW"):
            self.v["sub_kind"].set(kind)
            for k, _ in MSUB_FIELDS:
                if fields.get(k):
                    self.v[k].set(fields[k])
        self.kind_changed()

    def sub_from_file(self):
        path = qt.open_file(self, "Substrate from schematic", filters="KiCad schematic (*.kicad_sch)")
        if not path:
            return
        from ..kicad import load_schematic
        from .model import show
        from ..elements import REGISTRY
        try:
            d, _ = load_schematic(Path(path))
            sub = next(iter(d.substrates.values()))
        except Exception as e:                  # noqa: BLE001 - shown to the user
            qt.error(self, self.TITLE, str(e))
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
            self.show_text(f"error: {e}")
            return
        solve = "s" if line.kind == "cpwg" and self.v["solve"].get() == "S" else "w"
        self.busy = True
        self.pb.start()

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
                    self.show_text(f"error: {m[1]}")
                    continue
                _, ln, r, theta, length = m
                self.v["w"].set(f"{ln.w * 1e3:.4g}mm")
                if ln.kind == "cpwg" and ln.s:
                    self.v["s"].set(f"{ln.s * 1e3:.4g}mm")
                if theta is not None:
                    self.v["l"].set(f"{r.length_for(theta) * 1e3:.4g}mm")
                if length is not None:
                    self.v["e"].set(f"{r.theta_for(length):.4g}")
                self.show_text(T.report(ln, r, theta, length))
                self.draw(ln)
        except queue.Empty:
            pass

    def show_text(self, text: str):
        self.txt.set(text)

    def draw(self, ln: T.TxLine):
        """Cross-section sketch (not to scale vertically for very thin stacks)."""
        from matplotlib.patches import Rectangle
        self.plot.fig.clear()
        ax = self.plot.fig.add_subplot(111)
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
            ax.add_patch(Rectangle((-span / 2, z0_), span, z1 - z0_, facecolor="#3d4a3a", edgecolor="#66785f", lw=0.5))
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
        self.plot.tight()
        self.plot.canvas.draw_idle()

    def closeEvent(self, e):
        self._timer.stop()
        super().closeEvent(e)


def run() -> int:
    return qt.run_window(TxLineWindow)

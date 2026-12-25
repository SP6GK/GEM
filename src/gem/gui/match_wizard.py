"""Transistor matching window (spec §18.6): load-pull table, band, network options, source vias and substrate
on the right; Smith chart (targets vs presented), estimates over the band, design table and layout on the
left. The design runs in a worker thread (about half a minute)."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..synth import loadpull as L
from ..synth import matching as M
from ..units import Kind, UnitError, to_si
from . import qt
from .qt import Busy, Combo, Group, TextBox, Var, button, check, entry
from .toolwindow import ToolWindow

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


class MatchWindow(ToolWindow):
    TITLE, STEM = "Transistor matching", "match"
    SUB_START = SUB_START

    def __init__(self, *args, **kw):
        self.busy = False
        super().__init__(*args, **kw)

    def _var(self, value="") -> Var:              # the design starts with its button only (half a minute)
        return Var(value)

    # ---- widgets
    def build_tabs(self):
        self.plots = {"Match": self.plot_tab("Match")}
        self.txt = self.text_tab("Report")
        for name in ("Input layout", "Output layout"):
            self.plots[name] = self.plot_tab(name)

    def build_panel(self):
        self.v = v = {k: Var(d) for k, _, d, _ in FIELDS + VIAS}
        v |= {"style": Var(next(iter(STYLES))), "mix": Var("0"), "bias": Var("1"), "dc": Var("1"), "pkg": Var("0603")}
        a = Group("Load-pull table (datasheet)")
        self.txt_table = a.wide(TextBox(EXAMPLE, read_only=False, lines=13))
        a.wide(qt.box(button("Load…", self.load_table), button("Save…", self.save_table)))
        b = Group("Match")
        for k, text, _, hint in FIELDS:
            b.row(text, entry(v[k]), hint)
        b.row("Networks", Combo(v["style"], STYLES))
        b.row("Capacitors", Combo(v["pkg"], M.CAP_W))
        sl = qt.QtWidgets.QSlider(qt.Qt.Horizontal)
        sl.setRange(0, 100)
        sl.valueChanged.connect(lambda x: v["mix"].set(str(x)))
        lb = qt.label("0 %")
        v["mix"].trace(lambda: lb.setText(v["mix"].get() + " %"))
        b.row("Load goal", qt.box(qt.label("power"), sl, qt.label("efficiency"), lb, stretch=False))
        b.wide(check("quarter-wave bias feed", v["bias"], on="1", off="0"))
        b.wide(check("DC-block capacitor (100 pF)", v["dc"], on="1", off="0"))
        c = Group("Source-to-ground vias")
        for k, text, _, hint in VIAS:
            c.row(text, entry(v[k]), hint)
        d = Group("Design and export")
        self.b_run = button("Design", self.run, accent=True)
        ex = [button("Export schematics…", lambda: self.export(False))]
        if self.on_open:
            ex.append(button("Export && open output network", lambda: self.export(True)))
        d.wide(qt.box(self.b_run, *ex))
        self.pb = d.wide(Busy())
        return [a, b, c, self.substrate_group(), d]

    # ---- actions
    def load_table(self):
        p = qt.open_file(self, "Load-pull table", self.start_dir)
        if p:
            self.txt_table.set(Path(p).read_text())

    def save_table(self):
        p = qt.save_file(self, "Save load-pull table", self.start_dir, suffix=".txt")
        if p:
            Path(p).write_text(self.txt_table.get())

    def run(self):
        if self.busy:
            return
        try:
            spec = parse_spec({k: x.get() for k, x in self.v.items()}, self.txt_table.get())
            sub = self.substrate()
        except ValueError as e:
            self.show_msgs([("error", str(e))])
            return
        self.busy = True
        self.b_run.setEnabled(False)
        self.pb.start()
        self.msg.clear()
        gen = self.gen

        def job():
            try:
                self.q.put(("design", gen, M.design(spec, sub, progress=lambda m: self.q.put(("log", gen, m)))))
            except Exception as e:                       # noqa: BLE001 - shown to the user
                self.q.put(("err", gen, str(e)))
        self.thread(job)

    def _finished(self):
        self.busy = False
        self.pb.stop()
        self.b_run.setEnabled(True)

    def _on_log(self, text):
        self.add_msgs([("info", text)])

    def _on_err(self, text):
        self._finished()
        self.add_msgs([("error", text)])

    def _on_design(self, d: M.MatchDesign):
        self._finished()
        self.design = d
        self.add_msgs([("ok", "done")] + [(lv, m) for lv, m in d.notes])
        self.txt.set(M.report(d))
        p = self.plots["Match"]
        p.fig.clear()
        draw_match(p.fig, d)
        p.canvas.draw_idle()
        from ..layout.placer import place
        from ..layout.preview import draw
        for side, n in d.nets.items():
            p = self.plots[f"{side.capitalize()} layout"]
            p.fig.clear()
            des, _ = M.to_design(n.parts(), n.board(side))
            lay, diags = place(des)
            if lay is not None:
                draw(p.fig, lay, diags)
            p.canvas.draw_idle()

    def export(self, open_it: bool):
        d = self.design
        if d is None:
            qt.info(self, self.TITLE, "Run a design first.")
            return
        folder = qt.folder(self, "Folder for the schematics", self.start_dir)
        if not folder:
            return
        base = f"match_{d.spec.fc / 1e6:.0f}MHz"
        dst = {s: Path(folder) / f"{base}_{s}" for s in d.nets}
        have = [str(p) for p in dst.values() if (p / f"{p.name}.kicad_sch").exists()]
        if have and not qt.ask(self, self.TITLE, "Overwrite?\n" + "\n".join(have)):
            return
        paths = {s: n.write(dst[s], dst[s].name) for s, n in d.nets.items()}
        self.add_msgs([("ok", f"wrote {p}") for p in paths.values()])
        if open_it and self.on_open:
            self.on_open(paths.get("output") or next(iter(paths.values())))


def draw_match(fig, d: M.MatchDesign) -> None:
    """Smith chart (normalised to 10 ohm: power-device impedances) and the mismatch over the band."""
    from .smith import draw_grid
    ax = fig.add_subplot(121)
    draw_grid(ax, "#3f464c", "#7a828a")
    zn = 10.0
    g = lambda z: (z - zn) / (z + zn)                                                     # noqa: E731
    for (side, n), col in zip(d.nets.items(), ("C0", "C1")):
        t, z = g(n.target), g(n.z)
        ax.plot(t.real, t.imag, "o--", color=col, mfc="none", ms=6, lw=1, label=f"{side}: target")
        ax.plot(z.real, z.imag, "x-", color=col, ms=5, lw=1.4, label=f"{side}: network")
    ax.set_title("board impedance at the leads (10 Ω chart)", fontsize=9)
    ax.legend(fontsize=7, loc="lower left")
    ax2 = fig.add_subplot(222)
    p = d.performance()
    f = d.t.f / 1e6
    mk = "o-" if len(f) == 1 else "-"
    for (side, n), col in zip(d.nets.items(), ("C0", "C1")):
        ax2.plot(f, L.loss_db(n.gamma), mk, color=col, label=f"{side} mismatch")
        ax2.plot(f, n.loss_db, marker="s" if len(f) == 1 else None, color=col, ls=":", label=f"{side} network loss")
    ax2.set_ylabel("dB")
    ax2.legend(fontsize=7)
    ax3 = fig.add_subplot(224, sharex=ax2)
    if "p_lo" in p:
        ax3.fill_between(f, p["p_lo"], p["p_hi"], alpha=0.35, label="output power estimate [W]")
        ax3.plot(f, d.t.p_w, "--", color="0.6", label="table [W]")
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
    return qt.run_window(MatchWindow)

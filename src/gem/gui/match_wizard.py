"""Transistor matching window (spec §18.1): load-pull table (spreadsheet grid), band, network options, source vias and substrate
on the left; Smith chart (targets vs presented), estimates over the band, design table and layout on the
right. The design runs in a worker thread (about half a minute)."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..synth import loadpull as L
from ..synth import matching as M
from ..units import Kind, UnitError, parse_component_value, to_si
from . import qt
from .qt import Busy, Combo, Group, Var, button, check, entry
from .toolwindow import ToolWindow

SUB_START = {"Er": "3.66", "H": "0.508mm", "T": "35um", "TanD": "0.0037", "Fref": "1GHz"}
STYLES = {"Lines only (rectangular sections)": "lines", "Lines + shunt capacitors": "caps", "Lines + open stubs": "stubs"}
GOAL_TABS = {"power": "Max. power load", "efficiency": "Max. efficiency load (optional)"}
EXAMPLE = """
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
          ("sections", "Sections, input", "2", "1..4"), ("sections_out", "Sections, output", "1", "1..4"), ("z0", "Z0 [Ω]", "50", ""),
          ("wmin", "Min. line width", "", "blank: Z0 line width"), ("wmax", "Max. line width", "12mm", ""),
          ("lead_w", "Lead pad width", "", "blank: as section 1"), ("lead_l", "Lead pad length", "2mm", ""))
DC_MODES = {"Capacitor values": "values", "S-parameter file": "file", "None": "none"}
FEED_ENDS = {"Capacitor to a via": "cap", "Radial stub": "radial"}
FEED_SHAPES = {"Straight": 0, "Meander, 2 runs": 2, "Meander, 4 runs": 4}
VIAS = (("vias", "Number of vias", "20", "0: source ideally grounded"), ("via_d", "Diameter", "0.3mm", ""),
        ("via_pitch", "Pitch", "", "blank: 2 x diameter"), ("via_rows", "Rows gate to drain", "", "blank: square field"),
        ("ls", "or inductance", "", "known value, e.g. 5pH (overrides the vias)"))


def parse_spec(v: dict[str, str], table: L.Table) -> M.MatchSpec:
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

    def volts(text):
        try:
            return float(text.strip().rstrip("Vv").replace(",", ".")) if text.strip() else None
        except ValueError:
            raise ValueError(f"supply voltage: '{text}' is not a number") from None

    def dc_block():
        mode = DC_MODES[v["dc"]]
        if mode == "none":
            return {"dc_block": None}
        if mode == "file":
            if not v["dc_file"].strip():
                raise ValueError("DC block: choose an S-parameter file")
            return {"dc_block": None, "dc_file": v["dc_file"].strip(), "dc_pkg": v["dc_pkg"]}
        try:
            c = parse_component_value(v["dc_c"].strip(), "capacitance")
        except UnitError as e:
            raise ValueError(f"DC block: {e}") from None
        return {"dc_block": c, "dc_pkg": v["dc_pkg"], "dc_esr": q("dc_esr", Kind.RES, "DC block ESR", True) or 0.0,
                "dc_esl": q("dc_esl", Kind.IND, "DC block ESL", True) or 0.0}
    f1 = q("f1", Kind.FREQ, "band")
    return M.MatchSpec(table, f1, q("f2", Kind.FREQ, "band", True) or f1, sections=n("sections", "input sections"),
                       sections_out=n("sections_out", "output sections"), style=STYLES[v["style"]], mix=float(v["mix"]) / 100, z0=q("z0", Kind.RES, "Z0"),
                       vias=n("vias", "number of vias"), via_d=q("via_d", Kind.LENGTH, "via diameter"),
                       via_rows=n("via_rows", "via rows") if v["via_rows"].strip() else None,
                       ls=q("ls", Kind.IND, "source inductance", True), via_pitch=q("via_pitch", Kind.LENGTH, "via pitch", True),
                       lead_w=q("lead_w", Kind.LENGTH, "lead pad width", True), lead_l=q("lead_l", Kind.LENGTH, "lead pad length"),
                       bias=v["bias"] == "1",
                       bias_w=q("bias_w", Kind.LENGTH, "DC feed width", True), bias_end=FEED_ENDS[v["bias_end"]],
                       bias_runs=FEED_SHAPES[v["bias_shape"]], vdd=volts(v["vdd"]), pkg=v["pkg"], **dc_block(),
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
        v |= {"style": Var(next(iter(STYLES))), "mix": Var("0"), "bias": Var("1"), "pkg": Var("0603"),
              "dc": Var("Capacitor values"), "dc_c": Var("100p"), "dc_pkg": Var("0603"), "dc_esr": Var(f"{M.DC_ESR:g}"),
              "dc_esl": Var(""), "dc_file": Var(""),
              "bias_w": Var(""), "bias_end": Var("Capacitor to a via"), "bias_shape": Var("Straight"), "vdd": Var("28")}
        a = Group("Load-pull table (datasheet)")
        self.grids = {g: qt.Grid(L.COLUMNS, L.cell_error, L.split_cells, wide=(1, 2)) for g in L.GOALS}
        self.goal_tabs = a.wide(qt.tab_widget())
        for g, title in GOAL_TABS.items():
            self.goal_tabs.addTab(self.grids[g], title)
        self.goal_tabs.setFixedHeight(self.goal_tabs.tabBar().sizeHint().height() + self.grids["power"].height() + 2)
        self.set_table(EXAMPLE)
        a.wide(qt.label("Zs, Zl: impedance the board presents to gate / drain, e.g. 1.8 - j5.4. P, gain and efficiency are "
                        "optional. Blocks can be pasted from a spreadsheet.", muted=True, wrap=True))
        grid = lambda: self.goal_tabs.currentWidget()                                     # noqa: E731
        a.wide(qt.box(button("Add row", lambda: grid().add_row()), button("Remove row", lambda: grid().remove_rows()),
                      button("Clear", lambda: grid().set([]), tip="empty this table"), None,
                      button("Load…", self.load_table), button("Save…", self.save_table), stretch=False))
        b = Group("Match")
        for k, text, _, hint in FIELDS:
            b.row(text, entry(v[k]), hint)
        b.row("Networks", Combo(v["style"], STYLES))
        b.row("Capacitor package", Combo(v["pkg"], M.CAP_W), "shunt and DC feed")
        sl = qt.QtWidgets.QSlider(qt.Qt.Horizontal)
        sl.setRange(0, 100)
        sl.valueChanged.connect(lambda x: v["mix"].set(str(x)))
        lb = qt.label("0 %")
        v["mix"].trace(lambda: lb.setText(v["mix"].get() + " %"))
        b.row("Load goal", qt.box(qt.label("power"), sl, qt.label("efficiency"), lb, stretch=False))
        dcb = Group("DC-block capacitor (at the Z0 port)")
        dcb.row("Model", Combo(v["dc"], DC_MODES))
        path = entry(v["dc_file"])
        path.setPlaceholderText(".s2p (series or shunt) or .s1p")
        wd = {"values": [dcb.row("Capacitance", entry(v["dc_c"]))],
              "file": [dcb.row("S-parameter file", qt.box(path, button("Browse…", self.pick_dc_file), stretch=False))]}
        pkg = dcb.row("Package", Combo(v["dc_pkg"], M.CAP_W))
        wd["values"] += [dcb.row("ESR", entry(v["dc_esr"]), "Ω, from the data sheet at your frequency"),
                         dcb.row("ESL", entry(v["dc_esl"]), "blank: body on the board only")]

        def modes():
            mode = DC_MODES[v["dc"].get()]
            for m, ws in wd.items():
                for w in ws:
                    w.setEnabled(m == mode)
            pkg.setEnabled(mode != "none")
        v["dc"].trace(modes)
        modes()
        e = Group("DC feed (quarter-wave line at the lead)")
        e.wide(check("gate bias and drain supply feeds", v["bias"], on="1", off="0"))
        e.row("Line width", entry(v["bias_w"]), "blank: 80 Ω line")
        e.row("RF short at the end", Combo(v["bias_end"], FEED_ENDS))
        e.row("Shape", Combo(v["bias_shape"], FEED_SHAPES))
        e.row("Drain supply [V]", entry(v["vdd"]), "for the trace current check")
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
        return [a, b, dcb, e, c, self.substrate_group(), d]

    # ---- load-pull table
    def set_table(self, text: str):
        cells = L.split_table(text)
        for g, grid in self.grids.items():
            grid.set([c for _, c in cells.get(g, [])])

    def table(self) -> L.Table:
        return L.build_table({g: [(f"{GOAL_TABS[g].split(' (')[0]} table, row {k}", c) for k, c in enumerate(grid.get(), 1)]
                              for g, grid in self.grids.items()})

    # ---- actions
    def load_table(self):
        p = qt.open_file(self, "Load-pull table", self.start_dir)
        if p:
            try:
                self.set_table(Path(p).read_text())
            except (OSError, ValueError) as e:
                qt.error(self, self.TITLE, f"{p}: {e}")

    def pick_dc_file(self):
        p = qt.open_file(self, "S-parameters of the DC-block capacitor", self.start_dir, "Touchstone (*.s2p *.s1p *.S2P *.S1P);;All files (*)")
        if p:
            self.v["dc_file"].set(p)

    def save_table(self):
        p = qt.save_file(self, "Save load-pull table", self.start_dir, suffix=".txt")
        if p:
            Path(p).write_text(L.table_text({g: grid.get() for g, grid in self.grids.items()}))

    def run(self):
        if self.busy:
            return
        try:
            spec = parse_spec({k: x.get() for k, x in self.v.items()}, self.table())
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
                draw(p.fig, lay, diags, {1: n.lead_text()}, n.feed_marks())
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
    """Smith chart (normalised to 10 ohm: power-device impedances) and, over the band, one plot each for the losses,
    for gain with the input return loss (right axis, negative dB), and for the output power."""
    from ..trace_colors import trace_color
    from .smith import draw_grid
    p, f = d.performance(), d.t.f / 1e6
    mk = "o-" if len(f) == 1 else "-"
    kinds = ["loss"] + ["gain"] * ("gain_db" in p or "s11_db" in p) + ["power"] * ("p_lo" in p)
    gs = fig.add_gridspec(len(kinds), 2, width_ratios=(1, 1.25))
    ax = fig.add_subplot(gs[:, 0])
    draw_grid(ax, "#3f464c", "#7a828a")
    zn = 10.0
    g = lambda z: (z - zn) / (z + zn)                                                     # noqa: E731
    for (side, n), col in zip(d.nets.items(), ("C0", "C1")):
        t, z = g(n.target), g(n.z)
        ax.plot(t.real, t.imag, "o--", color=col, mfc="none", ms=6, lw=1, label=f"{side}: target")
        ax.plot(z.real, z.imag, "x-", color=col, ms=5, lw=1.4, label=f"{side}: network")
    ax.set_title("impedance at the leads (10 Ω chart)", fontsize=9)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=2, frameon=False)

    def legend(a, *more):                          # above the axes, never over a curve
        h = [x for b in (a, *more) for x in b.get_legend_handles_labels()[0]]
        a.legend(h, [x.get_label() for x in h], fontsize=7, ncol=2, loc="lower center",
                 bbox_to_anchor=(0.5, 1.0), frameon=False, columnspacing=1.2, handlelength=1.6)
    first = None
    for k, kind in enumerate(kinds):
        a = fig.add_subplot(gs[k, 1], sharex=first)
        first = first or a
        a.grid(True, alpha=0.4)
        if kind == "loss":
            for (side, n), col in zip(d.nets.items(), ("C0", "C1")):
                a.plot(f, L.loss_db(n.gamma), mk, color=col, label=f"{side} mismatch")
                a.plot(f, n.loss_db, marker="s" if len(f) == 1 else None, color=col, ls=":", label=f"{side} network loss")
            a.set_ylabel("loss [dB]")
            a.set_ylim(bottom=0)
            legend(a)
        elif kind == "gain":
            twin = []
            if "gain_db" in p:
                col = trace_color(1, 0)
                a.plot(f, p["gain_db"], mk, color=col, label="gain estimate")
                a.set_ylabel("gain [dB]", color=col)
                a.set_ylim(np.floor(p["gain_db"].min() - 1), np.ceil(p["gain_db"].max() + 1))
            else:
                a.set_yticks([])
            if "s11_db" in p:
                col, b = trace_color(0, 0), a.twinx()
                b.plot(f, p["s11_db"], mk, color=col, label="input return loss (right)")
                b.set_ylabel("return loss [dB]", color=col)
                b.set_ylim(min(-30.0, 10 * np.floor(p["s11_db"].min() / 10)), 0)
                twin = [b]
            legend(a, *twin)
        else:
            lo, hi, t = p["p_lo"], p["p_hi"], d.t.p_w
            if len(f) == 1:
                a.errorbar(f, (lo + hi) / 2, yerr=(hi - lo) / 2, fmt="o", capsize=4, color="C2", label="estimate")
            else:
                a.fill_between(f, lo, hi, color="C2", alpha=0.45, lw=1, label="estimate (range)")
            a.plot(f, t, "s" if len(f) == 1 else "--", color="0.6", label="load-pull table")
            pad = max(0.1 * float(t.max()), 1.0)
            a.set_ylim(max(min(float(lo.min()), float(t.min())) - pad, 0), max(float(hi.max()), float(t.max())) + pad)
            a.set_ylabel("output power [W]")
            legend(a)
        if k < len(kinds) - 1:
            a.tick_params(labelbottom=False)
        else:
            a.set_xlabel("f [MHz]")
    fig.tight_layout()


def run() -> int:
    return qt.run_window(MatchWindow)

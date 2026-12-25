"""Coupler / divider wizard window (spec §15.6): type, split and options, substrate on the right;
response (ideal / GEM circuit model, magnitudes and output phase differences), element table,
KiCad schematic preview and layout on the left. Export writes a GEM schematic and can open it
in the main window. Same structure as the filter wizard (no limit-mask mode)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ..synth import coupler as C
from ..units import Kind, UnitError, to_si
from . import qt
from .qt import Combo, Group, Spin, Var, check, entry
from .toolwindow import ToolWindow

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


class CouplerWizard(ToolWindow):
    TITLE, STEM = "Coupler wizard", "coupler"

    def __init__(self, *args, **kw):
        self.curves: dict = {}
        super().__init__(*args, **kw)
        self.type_changed()
        self.sub_from_gem(quiet=True)
        self.schedule()

    # ------------------------------------------------------------------ widgets
    def build_tabs(self):
        self.p_resp = self.plot_tab("Response")
        self.txt_table = self.text_tab("Elements")
        self.schematic_tab()
        self.p_lay = self.plot_tab("Layout")

    def build_panel(self):
        self.v = v = {k: self._var(x) for k, x in (
            ("type", C.KINDS["wilkinson"]), ("f0", "2GHz"), ("z0", "50"), ("n", "2"), ("coupling", "3.01"),
            ("weights", ""), ("sections", "1"), ("bw", "40"), ("style", list(STYLES)[0]), ("isolated", "Port"),
            ("pkg", "0603"), ("cpkg", "0603"), ("comp", "1"), ("rk", "1.5"), ("equalize", "1"), ("feed", "5mm"))}
        s = Group("Coupler / divider")
        s.row("Type", Combo(v["type"], TYPES, self.type_changed))
        s.row("f0", entry(v["f0"]), "centre frequency")
        s.row("Z0 [Ω]", entry(v["z0"]))
        self.sp_n = s.row("Outputs N", Spin(v["n"], 2, 32, self.type_changed), "1-to-N")
        self.e_coupling = s.row("Coupling [dB]", entry(v["coupling"]), "N=2: output 2 below input")
        self.e_weights = s.row("Weights", entry(v["weights"]), "N>2: e.g. 1,2,1 (blank = equal)")
        self.sp_sec = s.row("Sections", Spin(v["sections"], 1, 5), "Wilkinson 1-4, coupled 1/3/5")
        self.e_bw = s.row("Bandwidth [%]", entry(v["bw"]), "multi-section Wilkinson")
        self.lbl_split = s.wide(qt.label("", muted=True, wrap=True))

        o = Group("Options")
        pk = ("0402", "0603", "0805", "1206")
        self.cb_style = o.row("N-way style", Combo(v["style"], STYLES))
        self.cb_iso = o.row("Isolated port", Combo(v["isolated"], ISO), "hybrids, N=2")
        o.row("R package", Combo(v["pkg"], pk))
        self.cb_cpkg = o.row("C package", Combo(v["cpkg"], pk), "compensation")
        self.ck_comp = o.wide(check("compensation capacitors (coupled lines, 1 section)", v["comp"], on="1", off="0"))
        self.ck_eq = o.wide(check("equal output phases (trees)", v["equalize"], on="1", off="0"))
        o.row("Corner radius / W", entry(v["rk"]), "curves, 1..5")
        o.row("Feed length", entry(v["feed"]), "Z0 line at each port")

        pl = Group("Plot")
        self.v_stop = self._var("")
        pl.row("Stop frequency", entry(self.v_stop), "blank = 2 f0")
        self.show_var = {k: Var(True) for k in ("ideal", "GEM")}
        pl.wide(qt.box(check("ideal", self.show_var["ideal"], self.redraw),
                       check("GEM model", self.show_var["GEM"], self.schedule)))
        return [s, o, self.substrate_group(), pl, self.export_group(lambda: self.schedule(0))]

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
        self.sp_n.setEnabled(kind != "coupled")
        self.e_coupling.setEnabled(n == 2)
        self.e_weights.setEnabled(n > 2)
        self.sp_sec.setEnabled(kind in ("wilkinson", "coupled"))
        if kind not in ("wilkinson", "coupled"):
            self.v["sections"].set("1")
        self.e_bw.setEnabled(kind == "wilkinson")
        self.cb_style.setEnabled(kind == "wilkinson" and n > 2)
        self.cb_iso.setEnabled(kind in ("branchline", "ratrace") and n == 2)
        for w in (self.cb_cpkg, self.ck_comp):
            w.setEnabled(kind == "coupled")
        self.ck_eq.setEnabled(n > 2)
        if kind == "coupled" and abs(float(self.v["coupling"].get() or 0) - 3.01) < 0.01:
            self.v["coupling"].set("10")
        self.schedule()

    # ------------------------------------------------------------------ synthesis (worker thread)
    def read(self):
        spec = parse_spec({k: x.get() for k, x in self.v.items()})
        return spec, self.substrate(), self._freq(self.v_stop)

    def synthesize(self):
        self.gen += 1
        gen = self.gen
        try:
            spec, sub, stop = self.read()
            pw = spec.powers()
        except (ValueError, C.CouplerError) as e:
            self.show_msgs([("error", str(e))])
            return
        self.lbl_split.setText("outputs: " + ", ".join(f"{10 * math.log10(p):.2f} dB" for p in pw))
        want_gem = self.show_var["GEM"].get()
        self.show_msgs([("info", "synthesising …")])

        def work():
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
                self.previews(d, gen, sweep)
            elif gen == self.gen:
                self.q.put(("layout", gen, None, ["not planar: no layout (circuit only)"]))
                self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))
        self.thread(work)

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
            self.txt_table.set(C.table_text(d))
            msgs[1:1] = [("info", C.summary(d, c[0], c[1], k + " model")) for k, c in curves.items()]
        self.show_msgs(msgs)
        self.redraw()

    def _on_gem(self, curve):
        self.curves["GEM"] = curve
        self.add_msgs([("info", C.summary(self.design, curve[0], curve[1], "GEM model (lossy)"))])
        self.redraw()

    def redraw(self):
        d = self.design
        self.p_resp.fig.clear()
        if d is not None and d.ok:
            C.draw(self.p_resp.fig, d, {k: c for k, c in self.curves.items() if self.show_var[k].get()})
        self.p_resp.canvas.draw_idle()

    # ------------------------------------------------------------------ export
    def export(self, open_in_gem: bool):
        d = self.design
        if d is None or not d.ok:
            qt.error(self, self.TITLE, "No valid design to export (see the messages).")
            return
        target = self.export_target(C.default_name(d))
        if target is None:
            return
        try:
            path = d.write(*target, *self.sweep)
        except OSError as e:
            qt.error(self, self.TITLE, str(e))
            return
        self.exported(path, open_in_gem, [str(x) for x in d.diags if x.level == "warning"])


def run() -> int:
    """Stand-alone wizard (gem coupler --gui)."""
    return qt.run_window(CouplerWizard)

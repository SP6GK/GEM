"""Filter wizard window (spec §14.6): specification, implementation options and substrate on the
left; response (lumped / ideal / GEM circuit model), element table, KiCad schematic preview and
layout on the right. Export writes a GEM schematic and can open it in the main window.

Limit-mask mode (§14.8): the user enters limits; *Find filter* searches topology (unless one is
chosen), approximation and order; the response plot shows the mask with the chosen candidate's
lumped, ideal and GEM curves, and the candidate list lets the user switch between the ranked designs."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..units import Kind, UnitError, to_si
from ..synth import filter as F
from ..synth import mask as M
from ..synth import report as R
from . import qt
from .qt import Combo, Group, Spin, TextBox, Var, button, check, entry, radio
from .toolwindow import SUB_DEFAULT, SUB_FIELDS, ToolWindow, substrate_text      # noqa: F401 - also used from here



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


class FilterWizard(ToolWindow):
    TITLE, STEM = "Filter wizard", "filter"

    def __init__(self, *args, **kw):
        self.curves: dict = {}
        self.opt_vars: dict[str, Var] = {}
        self.mode = Var("spec")
        self.mask: M.Mask | None = None
        self.mask_result: M.Result | None = None
        self.mask_cands: list[M.Candidate] = []
        super().__init__(*args, **kw)
        self.fr_mask.setVisible(False)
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
        md = qt.box(qt.label("Mode"), radio("Specification", "spec", self.mode, self.mode_changed),
                    radio("Limit mask (automatic design)", "mask", self.mode, self.mode_changed), margins=(6, 2, 0, 0))
        s = Group("Filter")
        self.v = v = {k: self._var(x) for k, x in (
            ("type", "Lowpass"), ("impl", ""), ("approx", F.APPROXIMATIONS["chebyshev"]), ("order", "5"),
            ("ripple", "0.1"), ("fc", "1.5GHz"), ("f0", "2GHz"), ("bw", "200MHz"), ("z0", "50"), ("feed", "5mm"),
            ("wmin", "0.1mm"), ("smin", "0.1mm"))}
        self.cb_type = s.row("Type", Combo(v["type"], TYPES, self.type_changed))
        self.cb_impl = s.row("Implementation", Combo(v["impl"], (), self.impl_changed, width=26))
        self.cb_approx = s.row("Approximation", Combo(v["approx"], F.APPROXIMATIONS.values(), width=26))
        self.sp_order = s.row("Order N", Spin(v["order"], 1, 15))
        self.e_ripple = s.row("Ripple [dB]", entry(v["ripple"]), "Chebyshev")
        self.e_fc = s.row("fc", entry(v["fc"]), "passband edge")
        self.e_f0 = s.row("f0", entry(v["f0"]), "centre")
        self.e_bw = s.row("BW", entry(v["bw"]), "e.g. 200MHz or 10%")
        s.row("Z0 [Ω]", entry(v["z0"]))
        self.lbl_band = s.wide(qt.label("", muted=True, wrap=True))

        self.fr_mask = k = Group("Limit mask")
        self.txt_mask = k.wide(TextBox(MASK_EXAMPLE, read_only=False, lines=7))
        self.txt_mask.textChanged.connect(self._mask_edited)
        self.v_margin = Var(f"{M.DEFAULT_MARGIN:g}", self._mask_edited)
        k.wide(qt.box(qt.label("Margin [dB]"), entry(self.v_margin, width=5),
                      button("Find filter", self.find_filter, accent=True), button("Load…", self.load_mask),
                      button("Save…", self.save_mask)))
        k.wide(qt.label("Candidate"))
        self.v_cand = Var("")
        self.cb_cand = k.wide(Combo(self.v_cand, (), lambda: self.select_candidate(self.cb_cand.currentIndex()), width=40))
        self.lbl_mask = k.wide(qt.label("", muted=True, wrap=True))

        self.fr_opt = Group("Implementation options (blank = auto/default)")

        m = Group("Layout")
        m.row("Feed length", entry(v["feed"]), "Z0 line at each port")
        m.row("Min. width", entry(v["wmin"]), "warning below")
        m.row("Min. gap", entry(v["smin"]), "warning below")

        pl = Group("Plot")
        self.v_stop = self._var("")
        pl.row("Stop frequency", entry(self.v_stop), "blank = auto")
        self.show_var = {k: Var(True) for k in ("lumped", "ideal", "GEM", "S11")}
        self.v_delay = Var(False)
        pl.wide(qt.box(*[check("GEM model" if k == "GEM" else k, x, self.schedule if k == "GEM" else self.redraw)
                         for k, x in self.show_var.items()], check("group delay", self.v_delay, self.redraw)))
        return [md, s, self.fr_mask, self.fr_opt, self.substrate_group(), m, pl, self.export_group(self.synth_button)]

    # ------------------------------------------------------------------ field logic
    def type_changed(self):
        resp = TYPES[self.v["type"].get()]
        titles = [i.title for i in F.implementations(resp)]
        mask = self.mode.get() == "mask"
        if mask:
            titles = [AUTO_IMPL] + titles
        self.cb_impl.set_values(titles)
        if self.v["impl"].get() not in titles:
            self.v["impl"].set(titles[0])
        lp = resp in ("lowpass", "highpass")
        self.e_fc.setEnabled(lp and not mask)
        self.e_f0.setEnabled(not lp and not mask)
        self.e_bw.setEnabled(not lp and not mask)
        self.impl_changed()

    def impl(self) -> F.Implementation | None:
        """Selected implementation (None: automatic, mask mode)."""
        resp = TYPES[self.v["type"].get()]
        return next((i for i in F.implementations(resp) if i.title == self.v["impl"].get()), None)

    def impl_changed(self):
        self.fr_opt.clear()
        impl = self.impl()
        old = {k: v.get() for k, v in self.opt_vars.items()}
        self.opt_vars = {}
        self.e_ripple.setEnabled(self.mode.get() != "mask")
        if impl is None:
            self.fr_opt.wide(qt.label("Automatic topology: every implementation with its default options. "
                                      "Choose one to set its options (only the order is then searched).",
                                      muted=True, wrap=True))
            self.schedule()
            return
        from .model import show
        for o in impl.options:
            dflt = "" if o.default is None else (o.default if o.kind is Kind.STRING else show(o.default, o.kind))
            var = self._var(old.get(o.name, dflt))
            if o.choices and var.get() not in o.choices:
                var.set(o.default)
            self.fr_opt.row(o.name, Combo(var, o.choices) if o.choices else entry(var, width=12), o.doc, wrap=True)
            self.opt_vars[o.name] = var
        self.fr_opt.wide(qt.label(impl.doc, muted=True, wrap=True))
        self.schedule()

    # ------------------------------------------------------------------ limit-mask mode
    def mode_changed(self):
        mask = self.mode.get() == "mask"
        self.fr_mask.setVisible(mask)
        self.cb_approx.set_values(([AUTO_APPROX] if mask else []) + list(F.APPROXIMATIONS.values()))
        if mask:
            self.v["approx"].set(AUTO_APPROX)
            self._mask_edited()
        else:
            if self.v["approx"].get() == AUTO_APPROX:
                self.v["approx"].set(F.APPROXIMATIONS["chebyshev"])
            self.mask_result, self.mask_cands = None, []
        self.cb_type.setEnabled(not mask)
        self.sp_order.setEnabled(not mask)
        self.type_changed()

    def read_mask(self) -> M.Mask:
        try:
            margin = float(self.v_margin.get())
        except ValueError:
            raise M.MaskError(f"margin: '{self.v_margin.get()}' is not a number") from None
        return M.parse_mask(self.txt_mask.get(), margin)

    def _mask_edited(self, *_):
        if self.mode.get() != "mask":
            return
        self.mask_result, self.mask_cands = None, []
        self.cb_cand.set_values([])
        self.v_cand.set("")
        self.design = None
        try:
            self.mask = self.read_mask()
            plan = M.analyse(self.mask)
        except M.MaskError as e:
            self.mask = None
            self.lbl_mask.setText(str(e))
            qt.recolor(self.lbl_mask, "error")
            self.redraw()
            return
        self.lbl_mask.setText(plan.text() + " - press Find filter")
        qt.recolor(self.lbl_mask)
        title = next(t for t, r in TYPES.items() if r == plan.response)
        if self.v["type"].get() != title:
            self.v["type"].set(title)
            self.type_changed()
        self.redraw()

    def load_mask(self):
        path = qt.open_file(self, "Limit mask", self.start_dir, "Limit mask (*.mask *.txt);;All files (*)")
        if path:
            self.txt_mask.set(Path(path).read_text())

    def save_mask(self):
        path = qt.save_file(self, "Save limit mask", self.start_dir, "Limit mask (*.mask)", ".mask")
        if path:
            Path(path).write_text(self.txt_mask.get())

    def synth_button(self):
        if self.mode.get() == "mask":
            self.find_filter()
        else:
            self.schedule(0)

    def find_filter(self):
        """Run the mask search in the worker thread (spec §14.8)."""
        self._timer.stop()
        self.gen += 1
        gen = self.gen
        try:
            mask = self.read_mask()
            M.analyse(mask)
            sub = self.substrate()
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
            try:
                res = M.search(mask, sub, base, impl=impl.key if impl else None, approx=approx,
                               progress=progress)
            except _Cancelled:
                return
            except (ValueError, F.FilterError) as e:
                self.q.put(("err", gen, str(e)))
                return
            self.q.put(("mask", gen, res))
        self.thread(work)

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
        self.cb_cand.set_values([f"{i}. {c.label()}" for i, c in enumerate(self.mask_cands, 1)])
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
        self.v_cand.set(self.cb_cand.itemText(i))
        d = c.design
        sp = d.spec
        self.gen += 1
        gen = self.gen
        # show the chosen design in the (disabled) specification fields
        for key, val in (("order", str(sp.order)), ("ripple", f"{sp.ripple_db:.4g}"),
                         ("fc", f"{sp.fc / 1e9:.5g}GHz"), ("f0", f"{sp.f0 / 1e9:.5g}GHz"),
                         ("bw", f"{sp.bw / 1e6:.5g}MHz")):
            self.v[key].set(val)              # mask mode: edits only redraw (no synthesis)
        self.lbl_band.setText(F.band_text(sp))
        stop = max(d.plot_stop, self.mask.f_max * 1.05)
        start, stop_, step = F.sweep_for(d, None, stop, None)
        f = np.linspace(max(start, stop_ / 4000), stop_, 2001)
        curves = {"lumped": (f, *d.lumped(f)), "ideal": (f, *d.ideal_response(f))}
        if c.gem is not None:
            curves["GEM"] = c.gem
        self.design, self.curves, self.sweep = d, curves, (start, stop_, step)
        self.txt_table.set(R.table_text(d))
        self.lbl_mask.setText(c.label())
        qt.recolor(self.lbl_mask, "ok" if c.gem_ok else "warning")
        self.redraw()
        self.thread(self.previews, d, gen, (start, stop_, step))

    # ------------------------------------------------------------------ synthesis (worker thread)
    def read(self):
        spec = parse_spec({k: x.get() for k, x in self.v.items()}, {k: x.get() for k, x in self.opt_vars.items()})
        return spec, self.substrate(), self._freq(self.v_stop)

    def synthesize(self):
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
        want_gem = self.show_var["GEM"].get()
        self.lbl_band.setText(F.band_text(spec))
        self.show_msgs([("info", "synthesising …")])

        def progress(text):
            if gen != self.gen:
                raise _Cancelled
            if text:
                self.q.put(("progress", gen, text))

        def work():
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
            self.previews(d, gen, (start, stop_, step))
        self.thread(work)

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
            self.txt_table.set(R.table_text(d))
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

    def redraw(self):
        d = self.design
        fig = self.p_resp.fig
        mask = self.mask if self.mode.get() == "mask" else None
        if d is None or not d.ok:
            fig.clear()
            if mask is not None:
                R.draw(fig, None, {}, mask=mask)
        else:
            cur = {k: c for k, c in self.curves.items() if self.show_var[k].get()}
            R.draw(fig, d, cur, show_s11=self.show_var["S11"].get(), delay=self.v_delay.get(), mask=mask)
        self.p_resp.canvas.draw_idle()

    # ------------------------------------------------------------------ export
    def export(self, open_in_gem: bool):
        d = self.design
        if d is None or not d.ok:
            qt.error(self, self.TITLE, "No valid design to export (see the messages).")
            return
        sp = d.spec
        short = {"lowpass": "lpf", "highpass": "hpf", "bandpass": "bpf", "bandstop": "bsf"}[sp.response]
        target = self.export_target(f"{short}_{sp.impl}_{sp.approx}{sp.order}")
        if target is None:
            return
        note = ""
        if self.mode.get() == "mask" and self.mask is not None:
            note = f"Limit mask (margin {self.mask.margin:g} dB): " + "; ".join(x.text() for x in self.mask.limits)
        try:
            path = d.write(*target, *self.sweep, note=note)
        except OSError as e:
            qt.error(self, self.TITLE, str(e))
            return
        self.exported(path, open_in_gem, [str(x) for x in d.diags if x.level == "warning"])


def run() -> int:
    """Stand-alone wizard (gem filter --gui)."""
    return qt.run_window(FilterWizard)

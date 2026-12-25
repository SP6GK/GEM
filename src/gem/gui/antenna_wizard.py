"""Antenna wizard window (spec §16.5): type, f0, Z0, options and substrate on the left; closed-form
model response (|S11|, Zin), design table, layout, far-field pattern and schematic preview on the
right. "Tune with EM" runs the openEMS tuning loop (gem.synth.antenna.em_tune) in a worker thread;
export writes the GEM schematic and, after tuning, the last EM run as its EM result."""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from ..synth import antenna as A
from ..units import Kind, UnitError, to_si
from . import qt
from .qt import Busy, Combo, Group, Spin, Var, button, check, entry
from .toolwindow import ToolWindow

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


class AntennaWizard(ToolWindow):
    TITLE, STEM = "Antenna wizard", "antenna"
    ANY_GEN = ("log", "tuned", "tune_err")

    def __init__(self, *args, **kw):
        self.curve = None
        self.em = None                       # (f, s11) of the last EM tuning run
        self.em_dir: Path | None = None      # its output folder
        self.tuning = False
        self._stop = False
        super().__init__(*args, **kw)
        self.type_changed()
        self.sub_from_gem(quiet=True)
        self.schedule()

    # ------------------------------------------------------------------ widgets
    def build_tabs(self):
        self.p_resp = self.plot_tab("Response")
        self.txt_table = self.text_tab("Design")
        self.p_lay = self.plot_tab("Layout")
        self.p_pat = self.plot_tab("Pattern (EM)", relayout=False)
        self.p_pat.message("no far field yet - Tune with EM")
        self.schematic_tab()

    def build_panel(self):
        s = Group("Antenna")
        self.v = {"type": self._var(A.KINDS["patch"]), "f0": self._var("2.4GHz"), "z0": self._var("50")}
        for k, _ in OPT_FIELDS:
            self.v[f"opt_{k}"] = self._var("")
        s.row("Type", Combo(self.v["type"], TYPES, self.type_changed))
        s.row("f0", entry(self.v["f0"]), "design frequency")
        s.row("Port Z [Ω]", entry(self.v["z0"]))
        s.wide(qt.label("f0 is the lowest frequency of a log-periodic array", muted=True))

        o = Group("Options (blank = default)")
        self.opt_rows = {}
        for k, text in OPT_FIELDS:
            lb, e, h = qt.label(text), entry(self.v[f"opt_{k}"], width=12), qt.label("", muted=True, wrap=True)
            for c, w in enumerate((lb, e, h)):
                o.grid.addWidget(w, o.n, c)
            o.n += 1
            self.opt_rows[k] = (lb, e, h)
        o.grid.setColumnStretch(1, 0)
        o.grid.setColumnStretch(2, 1)

        t = Group("EM tuning (openEMS, minutes per run)")
        self.v_runs, self.v_fast = Var("4"), Var(False)
        t.row("Max. runs", Spin(self.v_runs, 1, 8))
        t.wide(check("coarse mesh (smoke mode, less accurate)", self.v_fast))
        self.btn_tune = button("Tune with EM", self.tune, accent=True)
        self.btn_stop = button("Stop after this run", self.stop_tuning)
        self.btn_stop.setEnabled(False)
        t.wide(qt.box(self.btn_tune, self.btn_stop))
        self.pb = t.wide(Busy())

        pl = Group("Plot")
        self.v_stop = self._var("")
        pl.row("Stop frequency", entry(self.v_stop), "blank = 1.5 f0")
        return [s, o, self.substrate_group(), t, pl, self.export_group(lambda: self.schedule(0))]

    # ------------------------------------------------------------------ field logic
    def type_changed(self):
        kind = TYPES[self.v["type"].get()]
        for k, row in self.opt_rows.items():           # only the options of this antenna type
            for w in row:
                w.setVisible(k in A.OPTIONS[kind])
            row[2].setText(A.OPTIONS[kind].get(k, ""))
        self.schedule()

    # ------------------------------------------------------------------ synthesis (worker thread)
    def schedule(self, delay: int = 500):
        if not self.tuning:
            super().schedule(delay)

    def read(self):
        spec = parse_spec({k: x.get() for k, x in self.v.items()})
        return spec, self.substrate(), self._freq(self.v_stop)

    def synthesize(self):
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
            try:
                d = A.synthesize(spec, sub)
                sweep = d.sweep(None, stop, None)
                f = np.linspace(sweep[0], sweep[1], 401)
                curve = (f, d.circuit_response(f))
            except (A.AntennaError, ValueError) as e:
                self.q.put(("err", gen, str(e)))
                return
            self.q.put(("design", gen, d, curve, sweep))
            self.previews(d, gen, sweep)
        self.thread(work)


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
        self.btn_tune.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.pb.start()
        gen = self.gen
        work = self.tmp / f"tune{gen}"
        fast = self.v_fast.get()
        sweep = self.sweep
        self.add_msgs([("info", f"EM tuning: up to {runs} openEMS run(s) in {work} …")])

        def job():
            try:
                nd, net, run_dir = A.em_tune(A.redesign(d), work, runs=runs, fast=fast,
                                             progress=lambda m: self.q.put(("log", gen, m)),
                                             stop=lambda: self._stop)
                self.q.put(("tuned", gen, nd, net, run_dir, sweep))
            except Exception as e:      # noqa: BLE001 - shown to the user
                self.q.put(("tune_err", gen, str(e)))
        self.thread(job)

    def stop_tuning(self):
        self._stop = True
        self.add_msgs([("info", "stopping after the current EM run …")])

    def _tuning_done(self):
        self.tuning = False
        self.pb.stop()
        self.btn_tune.setEnabled(True)
        self.btn_stop.setEnabled(False)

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
        self.txt_table.set(A.table_text(d) + "\n\n" + A.tuning_text(d))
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
        self.thread(self.previews, d, self.gen, sweep)

    def _pattern(self):
        from ..em import farfield as FF
        fig = self.p_pat.fig
        fig.clear()
        ffs = FF.load(self.em_dir) if self.em_dir else {}
        if ffs:
            ff = next(iter(ffs.values()))
            FF.draw_cuts(fig, ff, float(ff.pattern[0]) if len(ff.pattern) else float(ff.f[0]))
            fig.tight_layout(rect=(0, 0, 1, 0.92))
            s = ff.summary(ff.k(self.design.spec.f0))
            self.add_msgs([("info", f"far field at {s['f'] / 1e9:g} GHz: Dmax {s['dmax_dbi']:.2f} dBi, gain "
                                    f"{s['gain_dbi']:.2f} dBi, efficiency {100 * s['efficiency']:.0f} %, "
                                    f"F/B {s['front_back_db']:.1f} dB")])
        self.p_pat.canvas.draw_idle()

    def _on_err(self, text):
        self.design = None
        self.show_msgs([("error", text)])
        self.redraw()

    def _on_design(self, d, curve, sweep):
        self.design, self.curve, self.sweep = d, curve, sweep
        self.txt_table.set(A.table_text(d))
        f, s = curve
        k0, km = int(np.argmin(abs(f - d.spec.f0))), int(np.argmin(abs(s)))
        self.show_msgs([("ok", f"{d.title} — export ready"),
                        ("info", f"closed-form model: |S11| {20 * np.log10(abs(s[k0])):.1f} dB at f0, minimum "
                                 f"{20 * np.log10(abs(s[km])):.1f} dB at {f[km] / 1e9:.4f} GHz. EM (open board, far "
                                 f"field) is the reference: 'Tune with EM' or simulate the exported schematic.")])
        self.redraw()

    def redraw(self):
        fig = self.p_resp.fig
        fig.clear()
        d = self.design
        if d is not None and self.curve is not None:
            ax = fig.add_subplot(211)
            ax2 = fig.add_subplot(212, sharex=ax)
            f, s = self.curve
            z0 = d.spec.z0
            ax.plot(f / 1e9, 20 * np.log10(np.abs(s)), color="C0", label="closed-form model")
            z = z0 * (1 + s) / (1 - s)
            ax2.plot(f / 1e9, z.real, color="C0", label="R model")
            ax2.plot(f / 1e9, z.imag, color="C1", label="X model")
            if self.em is not None:
                fe, se = self.em
                ze = z0 * (1 + se) / (1 - se)
                ax.plot(fe / 1e9, 20 * np.log10(np.abs(se)), "--", color="C0", label="EM (last tuning run)")
                ax2.plot(fe / 1e9, ze.real, "--", color="C0", label="R EM")
                ax2.plot(fe / 1e9, ze.imag, "--", color="C1", label="X EM")
            for a in (ax, ax2):
                a.axvline(d.spec.f0 / 1e9, color="gray", lw=0.8, ls=":")
                a.grid(True, alpha=0.4)
                a.legend(fontsize=8)
            ax.set_ylabel(f"|S11| [dB] (Z={z0:g} Ω)")
            ax2.set_ylabel("Zin [Ω]")
            ax2.set_xlabel("f [GHz]")
            ax2.set_ylim(-3 * z0, 4 * z0)
            ax.set_title(d.title, fontsize=10)
            fig.tight_layout()
        self.p_resp.canvas.draw_idle()

    # ------------------------------------------------------------------ export
    def export(self, open_in_gem: bool):
        d = self.design
        if d is None:
            qt.error(self, self.TITLE, "No valid design to export (see the messages).")
            return
        target = self.export_target(A.default_name(d))
        if target is None:
            return
        folder, name = target
        try:
            path = d.write(folder, name, *self.sweep)
            if self.em_dir is not None and self.em is not None:      # the tuning run is this design's EM result
                import matplotlib.style
                import skrf as rf
                from ..em import farfield as FF
                from ..results import write_touchstone
                em = folder / f"{name}.gem" / "em"
                if em.exists():
                    shutil.rmtree(em)
                shutil.copytree(self.em_dir, em)
                fe, se = self.em
                write_touchstone(rf.Network(frequency=rf.Frequency.from_f(fe, unit="Hz"), s=se.reshape(-1, 1, 1),
                                            z0=d.spec.z0, name=name), em)
                with matplotlib.style.context("default"):            # files: light, as the CLI writes them
                    FF.write_pngs(em, em.parent / "antenna")
        except OSError as e:
            qt.error(self, self.TITLE, str(e))
            return
        self.exported(path, open_in_gem)

    def closeEvent(self, e):
        self._stop = True
        super().closeEvent(e)


def run() -> int:
    """Stand-alone wizard (gem antenna --gui)."""
    return qt.run_window(AntennaWizard)

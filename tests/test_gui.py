"""GUI logic (model / progress / markers) and off-screen window tests (spec §4.5, M10, D41)."""
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.gui import markers as mk
from gem.gui.model import Job, Snapshot, fields_from, find_schematic, overrides
from gem.gui.progress import Progress, diagnostics, last_energy
from gem.kicad import parse_netlist
from netlist_util import simple_line

warnings.simplefilter("ignore")
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def snap():
    d, _ = parse_netlist(simple_line(), name="t")
    return Snapshot.of(d)


def test_fields_show_schematic_values_and_no_overrides():
    s = snap()
    f = fields_from(s)
    assert (f.fstart, f.fstop, f.count, f.model) == ("10 MHz", "3000 MHz", "300", "hammerstad")
    assert f.em["MeshRes"] == "20" and f.em["Metal"] == "sheet" and f.em["Margin"] == "" and f.em["Losses"] == "1"
    assert f.subst_ref == "SUB1" and f.subst_kind == "MSUB" and f.subst["Er"] == "4.4"
    assert overrides(s, f) == []                    # unchanged fields -> nothing overridden


def test_changed_fields_become_overrides():
    s = snap()
    f = fields_from(s)
    f.fstop, f.count_mode, f.count = "6GHz", "step", "5MHz"
    f.model = "ideal"
    f.em.update(MeshRes="30", Metal="thick", Margin="5mm", Losses="0")
    f.subst_kind, f.subst["Er"], f.subst["Fref"] = "MSUBW", "4.3", "2GHz"
    f.extra = ["TL1: L=20mm", "# comment", ""]
    ov = overrides(s, f)
    assert ov[0] == "SP: Start=10 MHz, Stop=6GHz, Step=5MHz, Model=ideal"
    assert ov[1] == "EM: MeshRes=30, Margin=5mm, Metal=thick, Losses=0"
    assert ov[2] == "SUB1: Type=MSUBW, Er=4.3, Fref=2GHz"
    assert ov[3] == "TL1: L=20mm" and len(ov) == 4
    # equal values in other spellings are not changes; a cleared optional value resets to default
    f2 = fields_from(s)
    f2.fstop, f2.em["MeshRes"] = "3GHz", "20.0"
    assert overrides(s, f2) == []
    f2.em["Ftand"] = "1GHz"
    assert overrides(s, f2) == ["EM: Ftand=1GHz"]
    f2.fstart = "abc"
    with pytest.raises(ValueError, match="Start"):
        overrides(s, f2)
    # the overrides are accepted by gem.options
    from gem.options import apply_overrides
    d, _ = parse_netlist(simple_line(), name="t")
    assert not [x for x in apply_overrides(d, ov) if x.level == "error"]
    assert d.sweep.stop == 6e9 and d.em_setup.margin == 5e-3 and d.substrates["SUB1"].kind == "MSUBW"


def test_job_commands(tmp_path):
    j = Job("sim", tmp_path / "a.kicad_sch", tmp_path / "out", ["SP: Stop=6GHz"], mode="both", fast=True)
    cmd = j.command("py")
    assert cmd[:5] == ["py", "-u", "-m", "gem.cli", "sim"]
    assert ["--set", "SP: Stop=6GHz"] == cmd[6:8] and "--both" in cmd and "--yes" in cmd and "--fast" in cmd
    assert cmd[-1].endswith("a.kicad_sch") and cmd[cmd.index("--out") + 1].endswith("out")
    lay = Job("layout", tmp_path / "a.kicad_sch", tmp_path, mask="covered", port_pad="0.3mm", fp_name="blk").command("py")
    assert ["--mask", "covered"] == lay[lay.index("--mask"):lay.index("--mask") + 2]
    assert "--fp-name" in lay and "--port-pad" in lay
    assert "--no-footprint" in Job("layout", tmp_path / "a", tmp_path, footprint=False).command("py")
    assert "--yes" not in Job("sim", tmp_path / "a", tmp_path).command("py")


def test_find_schematic(tmp_path):
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "x.kicad_sch").write_text("")
    assert find_schematic(tmp_path / "x").name == "x.kicad_sch"
    (tmp_path / "x" / "y.kicad_sch").write_text("")
    assert find_schematic(tmp_path / "x").name == "x.kicad_sch"      # the one named like the folder
    (tmp_path / "z").mkdir()
    with pytest.raises(FileNotFoundError):
        find_schematic(tmp_path / "z")


def test_progress_from_output():
    p = Progress("sim", "both", -40)
    p.line("circuit (hammerstad): 2-port, 300 points, 10-3000 MHz -> x")
    assert p.frac == pytest.approx(0.05)
    p.line("EM mesh: 83 x 42 x 23 = 0.080 Mcells, edge 0.4 mm, max cell 3.2 mm, 2 port run(s)")
    p.line("EM: exciting port 1/2, 0.08 Mcells ...")
    p.energy(20.0)                                  # half way to -40 dB in run 1 of 2
    assert p.frac == pytest.approx(0.13 + 0.85 * 0.25)
    p.line("EM: exciting port 2/2, 0.08 Mcells ...")
    p.energy(40.0)
    assert p.frac == pytest.approx(0.98)
    p.done(True)
    assert p.frac == 1 and not Progress("layout").determinate
    log = "[@ 4s] Timestep: 1 || Energy: ~1.19e-13 (- 0.00dB)\n[@ 8s] Timestep: 9 || Energy: ~8.05e-16 (-24.41dB)\n"
    assert last_energy(log) == pytest.approx(24.41)
    errs, warns = diagnostics(["error   TL1: bad", "warning EM: x", "info    y", "gem: fix the errors"])
    assert errs == ["error   TL1: bad", "gem: fix the errors"] and warns == ["warning EM: x"]


def two_port():
    f = rf.Frequency(1, 3, 21, "GHz")
    s = np.zeros((21, 2, 2), complex)
    s[:, 1, 0] = s[:, 0, 1] = 10 ** (-np.abs(f.f - 2e9) / 1e9)      # |S21| peaks at 2 GHz
    s[:, 0, 0] = s[:, 1, 1] = 0.2
    return rf.Network(frequency=f, s=s, z0=50)


def test_markers_values_delta_and_search():
    net = two_port()
    assert mk.value_at(net, (1, 0), 2e9) == pytest.approx(1.0)
    assert mk.value_at(net, (1, 0), 1.95e9).real == pytest.approx((10 ** -0.1 + 1) / 2)   # linear between points
    assert mk.value_at(net, (1, 0), 5e9) is None and mk.value_at(net, (2, 0), 2e9) is None
    assert mk.extremum(net, (1, 0), "max") == pytest.approx(2e9)
    assert mk.extremum(net, (1, 0), "min", 2.2e9, 3e9) == pytest.approx(3e9)
    ms = [mk.Marker("M1", True, 2e9, (1, 0)), mk.Marker("M2", True, 2.5e9, (1, 0)), mk.Marker("M3", True, 1.5e9, (0, 0)),
          mk.Marker("M4")]
    lines = mk.readout(ms, {"circuit": net})
    assert len(lines) == 3 and "0.000 dB" in lines[0] and "Z=75.00+0.00j" in lines[2] and "VSWR=1.500" in lines[2]
    d = mk.readout(ms, {"circuit": net}, delta=True, ref="M1")
    assert d[0].endswith("(ref)") and d[1].startswith("ΔM2-M1") and "Δf=" in d[1] and "-10.000 dB" in d[1]
    assert mk.parse_trace("s32") == (2, 1)


def test_gui_smoke_window(gui, monkeypatch, tmp_path):
    """Build the real window, load V12 with its results, place markers, redraw all tabs, switch pages."""
    from gem.gui.app import App
    from gem.gui.model import overrides as ov
    monkeypatch.setattr("gem.gui.app.CONFIG", tmp_path / "gui.json")
    app = App(str(EXAMPLES / "V12_wilkinson" / "V12_wilkinson.kicad_sch"))
    app.show()
    assert gui.wait(lambda: app.snap is not None) and app.snap.ports == [1, 2, 3]
    assert app.var_fstop.get() == "3000 MHz" and app.var_count.get() == "300"
    app.results = {"circuit": two_port()}
    app._trace_boxes()
    assert set(app.trace_vars) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    drawn = lambda: {ln.get_label(): ln.get_color() for ln in app.tabs["Magnitude"].ax.lines}          # noqa: E731
    for v in app.trace_vars.values():
        v.set(True)
    app.redraw()
    every = drawn()
    assert len(every) == 4 and len(set(every.values())) == 4
    for t, v in app.trace_vars.items():             # hiding traces must not recolour the others
        v.set(t == (1, 0))
    app.redraw()
    assert drawn() == {"S21": every["S21"]}
    on, fr, tr, _ = app.mk_vars[0]
    on.set(True)
    fr.set("2GHz")
    tr.set("S21")
    app.markers_changed()
    assert "M1 S21" in app.txt_mk.get() and "0.000 dB" in app.txt_mk.get()
    app.search(0, "min")
    assert fr.get() in ("1.0000GHz", "3.0000GHz")
    app.var_count_mode.set("step")
    app._count_mode_changed()
    assert app.var_count.get() == "10MHz"
    app.var_fstop.set("2GHz")
    assert ov(app.snap, app.gui_fields())[0].startswith("SP: Start=10 MHz, Stop=2GHz, Step=10MHz")
    app.reset_fields()
    assert not ov(app.snap, app.gui_fields())             # the fields show the schematic, nothing overridden
    for i in range(app.nb.count()):
        app.nb.setCurrentIndex(i)
        gui.wait(lambda: False, 0.02)
    assert gui.shown == []
    app.close()
    assert (tmp_path / "gui.json").exists()


def test_gui_runs_a_job_in_a_child_process(gui, monkeypatch, tmp_path):
    """Check button: runs the CLI, shows its output in the log, enables the buttons again."""
    from gem.gui.app import App
    monkeypatch.setattr("gem.gui.app.CONFIG", tmp_path / "gui.json")
    app = App(str(EXAMPLES / "V12_wilkinson" / "V12_wilkinson.kicad_sch"))
    assert gui.wait(lambda: app.snap is not None)
    app.var_out.set(str(tmp_path / "out"))
    app.start_job("check")
    assert app.btn_stop.isEnabled() and not app.btns["sim"].isEnabled()
    assert gui.wait(lambda: app.btns["sim"].isEnabled())
    assert "=== check exit 0" in app.txt_log.get() and gui.shown == []
    app.close()


def test_bound_widgets_follow_their_variable(gui):
    from gem.gui import qt
    calls = []
    v = qt.Var("a", lambda: calls.append(1))
    e, c = qt.entry(v), qt.Combo(v, ("a", "b"))
    v.set("b")
    v.set("b")
    assert e.text() == "b" and c.currentText() == "b" and calls == [1]
    c.set_values(("x", "y"))
    assert v.get() == "b" and c.currentIndex() == -1      # new choices do not change the value
    e.textEdited.emit("y")
    assert v.get() == "y" and c.currentText() == "y"
    m = qt.Var("p")
    r1, r2 = qt.radio("P", "p", m), qt.radio("S", "s", m)
    r2.click()
    assert m.get() == "s" and r2.isChecked() and not r1.isChecked()
    r2.click()
    assert r2.isChecked()                                  # a second click does not clear the choice
    k = qt.Var("1")
    w = qt.check("x", k, on="1", off="0")
    w.click()
    assert k.get() == "0"


def test_fields_tab_instantaneous_view_and_play(gui, monkeypatch):
    """3D results tab on a synthetic travelling wave: peak view, instantaneous view follows the phase
    slider, Play advances the phase and Stop ends the timer."""
    from gem.em import fields as F
    from gem.gui.fields_tab import FieldsTab

    class Fake(F.FieldSet):
        def available(self, j):
            return list(F.QUANTITIES)

        def plane(self, quantity, port, f):
            x, y = np.linspace(0, 50, 60), np.linspace(-5, 5, 20)
            w = np.exp(-1j * 2 * np.pi * x / 30)[:, None] * (abs(y) < 1.5)[None, :]
            return x, y, np.stack([w, 0 * w, 100 * w])
    meta = {"f": [2e9], "ports": {"1": {"dir": "port_1", "a": [[1, 0]]}}, "copper": [], "p_avail": 1.0}
    monkeypatch.setattr(F, "load", lambda d: Fake(Path(d), meta))
    tab = FieldsTab()
    assert tab.load(Path("x")) and tab.selection() == ("Jcu", 2e9, 1)
    tab.var_view.set("Instantaneous")
    tab.var_q.set(F.QUANTITIES["Esub"])
    tab.redraw()
    im = tab.fig.axes[0].collections[0]
    a0 = np.array(im.get_array()).copy()
    tab.sc_phase.setValue(90)
    assert tab.var_phase.get() == 90 and not np.allclose(np.array(im.get_array()), a0)
    tab.toggle_play()
    assert tab.playing and tab.btn_play.text() == "Stop"
    assert gui.wait(lambda: tab.var_phase.get() != 90, 5)
    tab.toggle_play()
    assert not tab.playing and tab.btn_play.text() == "Play"


def test_fields_option_becomes_override():
    """'Save EM fields' (EMSETUP Fields): off = no override, on = 'Fields=on' or the frequencies,
    switching off a schematic value resets it."""
    from gem.gui.model import Fields, Snapshot, overrides
    snap = Snapshot("x", {"Start": 1e7, "Stop": 3e9, "Points": 300, "Model": "hammerstad"}, {}, {}, [1, 2])
    assert not [o for o in overrides(snap, Fields(em={"Fields": ""})) if "Fields" in o]
    assert any("Fields=on" in o for o in overrides(snap, Fields(em={"Fields": "on"})))
    assert any("Fields=2GHz 2.4GHz" in o for o in overrides(snap, Fields(em={"Fields": "2GHz 2.4GHz"})))
    snap.em["Fields"] = "2GHz"
    assert any("Fields=default" in o for o in overrides(snap, Fields(em={"Fields": ""})))


def test_animate_option_becomes_override_and_cli_flag():
    """'Save field animations' (EMSETUP Animate): checkbox text '1' -> override; CLI --animate the same."""
    from gem.cli import overrides_from_args
    from gem.gui.model import EM_HINTS, Fields, Snapshot, overrides
    snap = Snapshot("x", {"Start": 1e8, "Stop": 3e9, "Points": 30, "Model": "hammerstad"}, {"Animate": 0}, {}, [1])
    assert not [o for o in overrides(snap, Fields(em={"Animate": "0"})) if "Animate" in o]
    assert any("Animate=1" in o for o in overrides(snap, Fields(em={"Animate": "1"})))
    assert "MB" in EM_HINTS["Animate"]                 # the GUI warns about the file size
    import argparse
    assert overrides_from_args(argparse.Namespace(animate="1")) == ["EM: Animate=1"]


def test_antenna_em_options_become_overrides():
    """EM panel: Ground / BoardMargin / FarField / FFPoints (open-board antennas, spec §8.8)."""
    from gem.gui.model import EM_FIELDS, Fields, Snapshot, overrides
    names = [n for n, *_ in EM_FIELDS]
    assert {"Ground", "BoardMargin", "FarField", "FFPoints"} <= set(names)
    snap = Snapshot("x", {"Start": 1e9, "Stop": 3e9, "Points": 21, "Model": "hammerstad"},
                    {"Ground": "plane", "FFPoints": 11}, {}, [1])
    def em(**kw):
        return [o for o in overrides(snap, Fields(em=kw)) if o.startswith("EM:")]
    assert not em(Ground="plane", FFPoints="11")
    assert em(Ground="board", BoardMargin="30mm", FarField="2.4GHz") == ["EM: Ground=board, BoardMargin=30mm, FarField=2.4GHz"]


def _write_farfield(path: Path):
    """Analytic z-directed short dipole as a far-field file (D = 1.5)."""
    import numpy as np
    from gem.em import farfield as FF
    T, _ = np.meshgrid(np.radians(FF.THETA), np.radians(FF.PHI), indexing="ij")
    et = (10 * np.sin(T) + 0j)[None]
    prad = 8 * np.pi / 3 * 100 / (2 * FF.ETA0)
    np.savez_compressed(path, f=np.array([2e9]), theta=FF.THETA, phi=FF.PHI, r=1.0, Et=et, Ep=0 * et,
                        prad=np.array([prad]), dmax=np.array([1.5]), pinc=np.array([prad]), pacc=np.array([prad]),
                        pattern=np.array([2e9]), port=1, ref="P1")


def test_radiation_tab_views(gui, tmp_path):
    from gem.gui.radiation_tab import VIEWS, RadiationTab
    _write_farfield(tmp_path / "farfield_P1.npz")
    tab = RadiationTab()
    assert not tab.load(tmp_path / "missing")
    assert tab.load(tmp_path)
    assert "Dmax 1.76 dBi" in tab.lbl.text() and "efficiency 100.0 %" in tab.lbl.text()
    for v in VIEWS:
        tab.var_view.set(v)
        tab.redraw()
        assert tab.fig.axes


def test_antenna_wizard_smoke(gui, tmp_path):
    """The default patch synthesises, the layout preview draws, export writes a schematic with the
    open-board EMSETUP; switching to the dipole resynthesises and shows only its options."""
    from gem.gui.antenna_wizard import TYPES, AntennaWizard
    w = AntennaWizard(out_dir=str(tmp_path))
    assert gui.wait(lambda: w.design is not None and w.design.spec.kind == "patch" and w.p_lay.fig.axes)
    w.name_var.set("p")
    w.export(False)
    sch = (tmp_path / "p" / "p.kicad_sch").read_text()
    assert "Ground=board" in sch and "PATCH" in sch and gui.shown == ["info"]
    w.v["type"].set(next(t for t, k in TYPES.items() if k == "dipole"))
    w.type_changed()
    assert gui.wait(lambda: w.design is not None and w.design.spec.kind == "dipole")
    assert w.opt_rows["notch"][1].isHidden() and not w.opt_rows["gap"][1].isHidden()
    w.close()
    assert not w.tmp.exists()


def test_stackup_substrate_fields_and_overrides():
    """STACKUP substrates (M19): the substrate fields show the '/' lists; edits become overrides."""
    from gem.gui.model import Fields, Snapshot, fields_from, overrides
    p = {"H": "0.2mm/0.5mm/0.2mm", "Er": "4.4", "TanD": "0.02", "T": 35e-6, "Cond": 5.8e7, "Gnd": "L2/L4"}
    snap = Snapshot("x", {"Start": 1e8, "Stop": 6e9, "Points": 60, "Model": "hammerstad"}, {}, {"SUB1": ("STACKUP", p)}, [1, 2])
    f = fields_from(snap)
    assert f.subst_kind == "STACKUP" and f.subst["H"] == "0.2mm/0.5mm/0.2mm" and f.subst["Fref"] == ""
    assert not [o for o in overrides(snap, f) if o.startswith("SUB1")]
    f.subst["Er"] = "4.3/4.6/4.3"
    assert [o for o in overrides(snap, f) if o.startswith("SUB1")] == ["SUB1: Er=4.3/4.6/4.3"]


def test_txline_window_synthesis(gui):
    """TX line calculator window: Z0 -> W for the default microstrip, then theta -> L."""
    from gem.gui.txline import TxLineWindow
    w = TxLineWindow()
    w.run("syn")
    assert gui.wait(lambda: not w.busy)
    assert w.v["w"].get().startswith("3.01") and "Z0 50.0" in w.txt.get()
    w.run("e2l")
    assert gui.wait(lambda: not w.busy)
    assert float(w.v["l"].get().rstrip("m")) == pytest.approx(20.5, abs=0.1)
    assert w.plot.fig.axes
    w.close()


def test_frozen_child_process(monkeypatch, tmp_path):
    """Linux package (spec §19): GEM's child is the frozen program itself, other programs get the host's library path."""
    from gem import host
    monkeypatch.setattr(host, "FROZEN", True)
    monkeypatch.setattr(host.sys, "executable", "/usr/lib/gem-rf/gem-rf")
    assert Job("sim", tmp_path / "a", tmp_path).command()[:2] == ["/usr/lib/gem-rf/gem-rf", "sim"]
    monkeypatch.setenv("LD_LIBRARY_PATH", "/usr/lib/gem-rf/_internal")
    assert "LD_LIBRARY_PATH" not in host.env()
    monkeypatch.setenv("LD_LIBRARY_PATH_ORIG", "/opt/x")
    assert host.env()["LD_LIBRARY_PATH"] == "/opt/x" and "LD_LIBRARY_PATH_ORIG" not in host.env()

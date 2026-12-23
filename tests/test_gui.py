"""GUI logic (model / progress / markers) and a hidden-window smoke test (spec §4.5, M10)."""
import os
import sys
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


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_gui_smoke_hidden_window(monkeypatch):
    """Build the real window (hidden), load V12 with its results, place markers, redraw all tabs."""
    import tkinter as tk
    from tkinter import messagebox
    from gem.gui.app import App
    shown = []
    for fn in ("showerror", "showwarning", "showinfo"):
        monkeypatch.setattr(messagebox, fn, lambda *a, fn=fn: shown.append(fn))
    monkeypatch.setattr("gem.gui.app.CONFIG", Path(os.devnull + ".gem_test_cfg"))
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        app = App(root, str(EXAMPLES / "V12_wilkinson" / "V12_wilkinson.kicad_sch"))
        import time
        t0 = time.time()
        while app.snap is None and time.time() - t0 < 60:
            root.update()
            time.sleep(0.05)
        assert app.snap is not None and app.snap.ports == [1, 2, 3]
        assert app.var_fstop.get() == "3000 MHz" and app.var_count.get() == "300"
        if "circuit" in app.results:
            on, fr, tr, _ = app.mk_vars[0]
            on.set(True)
            fr.set("1GHz")
            tr.set("S21")
            app.markers_changed()
            assert "M1 S21" in app.txt_mk.get("1.0", "end")
        app.var_fstop.set("2GHz")
        from gem.gui.model import overrides as ov
        assert ov(app.snap, app.gui_fields())[0].startswith("SP: Start=10 MHz, Stop=2GHz")
        assert shown == []
    finally:
        root.destroy()


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_fields_tab_instantaneous_view_and_play(monkeypatch):
    """3D results tab on a synthetic travelling wave: peak view, instantaneous view follows the phase
    slider, Play advances the phase and Stop ends the timer."""
    import tkinter as tk
    import numpy as np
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
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        tab = FieldsTab(root)
        assert tab.load(Path("x")) and tab.selection() == ("Jcu", 2e9, 1)
        tab.var_view.set("Instantaneous")
        tab.var_q.set(F.QUANTITIES["Esub"])
        tab.redraw()
        im = tab.fig.axes[0].collections[0]
        a0 = np.array(im.get_array()).copy()
        tab.var_phase.set(90.0)
        tab._phase_moved()
        assert not np.allclose(np.array(im.get_array()), a0)
        tab.toggle_play()
        assert tab._after is not None and tab.btn_play.cget("text") == "Stop"
        ph = tab.var_phase.get()
        root.after(300, root.quit)
        root.mainloop()
        assert tab.var_phase.get() != ph
        tab.toggle_play()
        assert tab._after is None and tab.btn_play.cget("text") == "Play"
    finally:
        root.destroy()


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


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_radiation_tab_views(tmp_path):
    import tkinter as tk
    from gem.gui.radiation_tab import VIEWS, RadiationTab
    _write_farfield(tmp_path / "farfield_P1.npz")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        tab = RadiationTab(root)
        assert not tab.load(tmp_path / "missing")
        assert tab.load(tmp_path)
        assert "Dmax 1.76 dBi" in tab.lbl.cget("text") and "efficiency 100.0 %" in tab.lbl.cget("text")
        for v in VIEWS:
            tab.var_view.set(v)
            tab.redraw()
            assert tab.fig.axes
    finally:
        root.destroy()


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_antenna_wizard_smoke(tmp_path, monkeypatch):
    """Hidden wizard window: the default patch synthesises, the layout preview draws, export writes a
    schematic with the open-board EMSETUP; switching to the dipole resynthesises."""
    import time
    import tkinter as tk
    from tkinter import messagebox
    from gem.gui.antenna_wizard import AntennaWizard
    monkeypatch.setattr(messagebox, "showinfo", lambda *a, **k: None)
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        w = AntennaWizard(root, out_dir=str(tmp_path))
        w.top.withdraw()

        def wait(cond):
            t0 = time.time()
            while not cond() and time.time() - t0 < 60:
                root.update()
                time.sleep(0.05)
            return cond()
        assert wait(lambda: w.design is not None and w.design.spec.kind == "patch" and w.fig_lay.axes)
        w.name_var.set("p")
        w.export(False)
        sch = (tmp_path / "p" / "p.kicad_sch").read_text()
        assert "Ground=board" in sch and "PATCH" in sch
        w.v["type"].set(next(t for t, k in __import__("gem.gui.antenna_wizard", fromlist=["TYPES"]).TYPES.items()
                             if k == "dipole"))
        w.type_changed()
        assert wait(lambda: w.design is not None and w.design.spec.kind == "dipole")
        assert str(w.opt_entries["notch"].cget("state")) == "disabled"
        w.close()
    finally:
        root.destroy()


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


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_txline_window_synthesis():
    """TX line calculator window: Z0 -> W for the default microstrip, then theta -> L."""
    import time
    import tkinter as tk
    from gem.gui.txline import TxLineWindow
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        w = TxLineWindow(root)
        w.top.withdraw()

        def wait():
            t0 = time.time()
            while w.busy and time.time() - t0 < 60:
                root.update()
                time.sleep(0.05)
            root.update()
        w.run("syn")
        wait()
        assert w.v["w"].get().startswith("3.01") and "Z0 50.0" in w.txt.get("1.0", "end")
        w.run("e2l")
        wait()
        assert float(w.v["l"].get().rstrip("m")) == pytest.approx(20.5, abs=0.1)
        assert w.fig.axes
    finally:
        root.destroy()

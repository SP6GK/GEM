"""Measured Touchstone data next to the simulation (spec §10.1)."""
import numpy as np
import pytest
import skrf as rf

from gem import overlay as O

F = np.linspace(1e9, 3e9, 201)


def line(z0=75.0, zp=50.0, l=0.03):
    """Lossless mismatched line plus a series resistor at port 1, so that S11 != S22."""
    m = rf.media.DefinedGammaZ0(rf.Frequency.from_f(F, unit="hz"), z0=z0, gamma=1j * 2 * np.pi * F / 3e8)
    n = m.resistor(20) ** m.line(l, "m")
    n.renormalize(zp)
    return n


def write(net, tmp_path, name, form="ri"):
    net.write_touchstone(filename=name, dir=str(tmp_path), form=form)
    return tmp_path / f"{name}.s{net.nports}p"


@pytest.mark.parametrize("form", ["ri", "ma", "db"])
def test_reads_all_formats_and_swaps_ports(tmp_path, form):
    n = line()
    p = write(n, tmp_path, "board", form)
    a, b = O.load(p).network(), O.load(p, "2,1").network()
    assert np.allclose(a.s, n.s, atol=1e-6)
    assert np.allclose(b.s[:, 0, 0], n.s[:, 1, 1], atol=1e-6) and np.allclose(b.s[:, 1, 0], n.s[:, 0, 1], atol=1e-6)
    assert not np.allclose(b.s[:, 0, 0], a.s[:, 0, 0], atol=1e-2)


def test_converts_to_the_port_impedance_of_the_simulation(tmp_path):
    p = write(line(zp=50.0), tmp_path, "board")
    want = line(zp=75.0)
    assert np.allclose(O.load(p).network(np.array([75.0, 75.0])).s, want.s, atol=1e-6)


def test_port_subset_and_bad_lists(tmp_path):
    p = write(line(), tmp_path, "board")
    assert O.load(p, "2").network().nports == 1
    for bad in ("3,1", "1,1", "x", "0"):
        with pytest.raises(O.OverlayError, match="board.s2p"):
            O.load(p, bad)


def test_bad_files(tmp_path):
    with pytest.raises(O.OverlayError, match="not found"):
        O.load(tmp_path / "no.s2p")
    q = tmp_path / "bad.s2p"
    q.write_text("hello\n")
    with pytest.raises(O.OverlayError, match="bad.s2p"):
        O.load(q)


def test_difference_over_common_range(tmp_path):
    a, b = line(), line(l=0.031)
    d = O.difference(a["1-2ghz"], b)
    k = F <= 2e9
    assert d[1, 0] == pytest.approx(np.abs(a.s - b.s)[k, 1, 0].max(), rel=1e-6)
    hi = rf.Network(f=b.f + 9e9, s=b.s, z0=50, f_unit="hz")
    assert O.difference(a, hi) == {}


def test_legend_names_differ(tmp_path):
    p = write(line(), tmp_path, "board")
    q = write(line(), tmp_path, "circuit")
    assert O.load(p, taken=["board"]).name == "board (2)" and O.load(q).name == "circuit.s2p"


def test_gui_overlay(gui, monkeypatch, tmp_path):
    """Add, swap ports, hide, remove; the files come back with the schematic."""
    import shutil
    from test_gui import EXAMPLES
    from gem.gui.app import App
    monkeypatch.setattr("gem.gui.app.CONFIG", tmp_path / "gui.json")
    sch = shutil.copytree(EXAMPLES / "V1_mlin50", tmp_path / "V1", ignore=shutil.ignore_patterns("*.gem")) / "V1_mlin50.kicad_sch"
    p = write(line(), tmp_path, "board")
    app = App(str(sch))
    assert gui.wait(lambda: app.snap is not None)
    assert app.add_overlay(p) and (1, 0) in app.trace_vars                     # without any simulation result
    app.results = {"circuit": line(l=0.031)}
    app._trace_boxes()
    app.redraw()
    labels = lambda: [ln.get_label() for ln in app.tabs["Magnitude"].ax.lines]                         # noqa: E731
    assert "S21 circuit" in labels() and "S21 board" in labels() and "max |ΔS|" in app.lbl_ovl.text()
    app.markers_changed()
    app._set_marker(0, 2e9, (1, 0))
    assert app.txt_mk.get().count("M1 S21") == 2
    s11 = lambda: next(ln for ln in app.tabs["Magnitude"].ax.lines if ln.get_label() == "S11 board").get_ydata()  # noqa: E731
    before = s11()
    app.overlays[0][2].set("2,1")
    app.overlay_changed()
    assert not np.allclose(before, s11())
    app.overlays[0][2].set("7")
    app.overlay_changed()
    assert gui.shown == ["error"] and app.overlays[0][0].ports == "2,1"

    from gem.trace_colors import trace_color
    from PySide6 import QtWidgets
    from gem.gui import qt
    look = lambda: {ln.get_label(): (ln.get_color(), ln.get_linestyle()) for ln in app.tabs["Magnitude"].ax.lines}  # noqa: E731
    was = look()
    assert was["S11 board"][0] == trace_color(0, 0) and was["S21 board"][0] == trace_color(1, 0)
    assert app.add_overlay(p)                                                  # builds the rows again; the old buttons are gone
    app.remove_overlay(1)
    gui.app.sendPostedEvents(None, qt.QtCore.QEvent.DeferredDelete)            # as the event loop does
    b = app.findChildren(qt.ColorButton)[-1]
    b.choose("#ffe14a")
    now = look()
    assert now["S11 board"][0] == now["S21 board"][0] == "#ffe14a" and now["S11 board"][1] != now["S21 board"][1]
    assert now["S11 circuit"] == was["S11 circuit"] and now["S21 circuit"] == was["S21 circuit"]
    b.choose("")
    assert look() == was
    monkeypatch.setattr(QtWidgets.QColorDialog, "getColor", lambda *a: qt.QtGui.QColor("#123456"))
    b._dialog()
    assert look()["S22 board"][0] == "#123456"
    app.close()
    again = App(str(sch))
    assert gui.wait(lambda: again.snap is not None)
    assert [(o.name, o.ports, c.get()) for o, _, _, c in again.overlays] == [("board", "2,1", "#123456")]
    again.remove_overlay(0)
    assert not again.overlays and not again._load_cfg()["overlays"]
    again.close()


def test_cli_overlay(tmp_path, capsys):
    from test_gui import EXAMPLES
    from gem.cli import main
    p = write(line(), tmp_path, "board")
    sch = str(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch")
    assert main(["sim", "--no-show", "--out", str(tmp_path / "o"), "--measured", f"{p}@2,1", sch]) == 0
    assert "board vs circuit: max |dS|" in capsys.readouterr().out
    assert main(["sim", "--no-show", "--out", str(tmp_path / "o"), "--measured", str(tmp_path / "x.s2p"), sch]) == 1


def test_result_files_keep_different_port_impedances(tmp_path):
    """PORT Z 50 and 10 ohm: the .s2p must come back with them, and equal ports keep the plain format."""
    from gem.results import write_touchstone
    n = line()
    n.renormalize([50.0, 10.0])
    back = rf.Network(str(write_touchstone(n, tmp_path / "a")))
    assert np.allclose(back.z0, n.z0) and np.allclose(back.s, n.s, atol=1e-9)
    assert "P2 10 Ohm" in (tmp_path / "a.s2p").read_text()
    write_touchstone(line(), tmp_path / "b")
    assert "Impedance" not in (tmp_path / "b.s2p").read_text()

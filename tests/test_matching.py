"""Transistor matching from load-pull tables (M22, spec §18)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from gem.synth import loadpull as L
from gem.synth import matching as M
from gem.synth.report import substrate_from_text

RO = "Er=3.66, H=0.508mm, T=35um, TanD=0.0037"
TABLE = """
[power]              # typical 20 W LDMOS at 28 V
1810 ; 1.8 - j5.4 ; 3.0 - j1.2 ; 44 ; 19.1 ; 60.9
1840 ; 1.6 − j5.8 ; 3.0 − j1.2 ; 44 ; 19.6 ; 62.6
1880MHz ; 1.8-6.1j ; 2.9-1.6j ; 44 ; 19.1 ; 60.9
2170 ; 8.7 - j6.8 ; 2.6 - j2.5 ; 43 ; 18.7 ; 62.1
880 ; 0.6 - j0.7 ; 4.0 + j1.6 ; 51 ; 22.1 ; 70.9
[efficiency]
880 ; 0.6 - j0.7 ; 3.7 + j5.9 ; 26 ; 24.4 ; 85.3
1840 ; 1.6 - j5.8 ; 1.9 + j0.0 ; 31 ; 21.7 ; 69.4
2170 ; 8.7 - j6.8 ; 1.4 - j1.6 ; 29 ; 21.3 ; 69.3
"""


def test_impedance_and_table_parsing():
    for t, z in (("1.6 - j5.8", 1.6 - 5.8j), ("1.6−j5.8", 1.6 - 5.8j), ("3", 3), ("j2", 2j), ("-j1.5", -1.5j),
                 ("2-3.5j", 2 - 3.5j), ("0,6 + j0,6", 0.6 + 0.6j)):
        assert L.parse_z(t) == pytest.approx(z)
    for bad in ("", "abc", "1.6 j5.8 x", "3 5"):
        with pytest.raises(L.LoadPullError):
            L.parse_z(bad)
    t = L.parse_table(TABLE)
    assert [r.f for r in t.rows["power"]] == [880e6, 1810e6, 1840e6, 1880e6, 2170e6]
    assert t.rows["power"][2].g == 19.6 and t.goals == ["power", "efficiency"]
    with pytest.raises(L.LoadPullError, match="line 2"):
        L.parse_table("1840 ; 1-j2 ; 3\n1840 ; 1-j2 ; 3")
    with pytest.raises(L.LoadPullError, match="positive"):
        L.parse_table("1840 ; -1-j2 ; 3")


def test_interpolation_is_exact_at_rows_and_warns_in_gaps():
    t = L.parse_table(TABLE)
    q = L.targets(t, [1.84e9])
    assert q.zs[0] == pytest.approx(1.6 - 5.8j) and q.zl[0] == pytest.approx(3 - 1.2j) and not q.notes
    e = L.targets(t, [1.84e9], mix=1.0)
    assert e.zl[0] == pytest.approx(1.9) and e.gain_db[0] == pytest.approx(21.7)
    m = L.targets(t, [1.84e9], mix=0.5).zl[0]
    assert 1.9 < m.real < 3.0
    g = L.targets(t, [1.3e9])
    assert g.notes[0][0] == "warning" and "no data between 880 and 1810 MHz" in g.notes[0][1]
    with pytest.raises(L.LoadPullError, match="no extrapolation"):
        L.targets(t, [2.4e9])


def test_drain_model_recovers_a_known_load_line():
    f = np.array([0.7, 0.9, 1.8, 2.1]) * 1e9
    r, c, ln = L.fit_drain(f, L.drain_model(f, 7.4, 14.6e-12, 0.43e-9))
    assert r == pytest.approx(7.4, rel=0.01) and c == pytest.approx(14.6e-12, rel=0.01)
    assert ln == pytest.approx(0.43e-9, rel=0.02)


def test_power_drop_calibration_and_mismatch():
    lo, hi = L.drop_factor(L.parse_table(TABLE))
    assert 1.0 <= lo < hi < 4
    assert L.mismatch(3 - 1.2j, 3 - 1.2j) == 0
    assert L.mismatch(6.0, 3.0) == pytest.approx(1 / 3) and L.loss_db(1 / 3) == pytest.approx(0.512, abs=1e-3)


def test_source_vias():
    """Bounds against openEMS (tools/source_vias.py; 0.3 mm vias, 0.508 mm board, 6 mm pad)."""
    from gem.circuit.models import via_inductance
    h, d = 0.508e-3, 0.3e-3
    one = L.shared_inductance(1, d, h)
    assert one == pytest.approx(via_inductance(h, d))
    assert L.shared_inductance(4, d, h, pitch=50e-3) == pytest.approx(one / 4, rel=0.03)
    for rows, n, pitch, em in ((1, 5, 1.2e-3, 22.9), (2, 10, 1.2e-3, 8.5), (4, 20, 0.6e-3, 19.8), (4, 20, 1.0e-3, 4.7)):
        lo = L.plate_inductance(n, d, h, pitch, rows, width=6e-3)
        hi = L.shared_inductance(n, d, h, pitch, rows)
        assert lo * 1e12 < em < hi * 1e12
    # one post in a wide strip: mu0 h / 2 pi ln(W / pi d)
    assert L.plate_inductance(1, d, h, width=6e-3) == pytest.approx(2e-7 * h * math.log(6 / (math.pi * 0.3)), rel=0.06)
    nom, lo, hi = L.source_inductance(20, d, h)
    assert lo < nom < hi and nom < L.source_inductance(9, d, h)[0]
    assert L.source_inductance(0, d, h) == (0, 0, 0)
    t = L.targets(L.parse_table(TABLE), [1.84e9])
    ls = 20e-12
    zs, zl, dg = L.with_source_inductance(t, ls)
    x = 2 * math.pi * 1.84e9 * ls
    ai = math.sqrt(10 ** 1.96 * 1.6 / 3.0)
    assert zs[0] == pytest.approx(1.6 + x * ai - 1j * (5.8 + x))
    assert zl[0] == pytest.approx(3.0 + x / ai - 1j * (1.2 + x))
    assert dg[0] == pytest.approx(10 * math.log10(1.6 / (1.6 + x * ai)))


def test_source_via_correction_against_a_circuit():
    """The corrected board impedances restore the wanted device terminations in a full nodal solution of a
    FET (gm, Cgs, Ri, load) with the inductor in its source."""
    w, ls = 2 * math.pi * 1.84e9, 20e-12
    ri, cgs, gm = 1.6, 30e-12, 2.5
    zin0 = ri + 1 / (1j * w * cgs)
    zlw = 3.0 - 1.2j
    ai = gm / (1j * w * cgs)                                     # Id / Ig, phase -90 deg
    gain = abs(ai) ** 2 * zlw.real / zin0.real
    t = L.Targets(np.array([1.84e9]), np.array([np.conj(zin0)]), np.array([zlw]), np.array([10 * math.log10(gain)]),
                  None, None, (1, 1))
    zs, zl, _ = L.with_source_inductance(t, ls)
    # Ig = 1: V_s = jwLs (1 + ai); drain-source load = -(Vd - Vs) / Id with Vd = -Id Zl'
    vs = 1j * w * ls * (1 + ai)
    assert (ai * zl[0] + vs) / ai == pytest.approx(zlw)
    assert zin0 + vs == pytest.approx(np.conj(zs[0]))


@pytest.fixture(scope="module")
def designs():
    t, sub = L.parse_table(TABLE), substrate_from_text(RO)
    spec = dict(table=t, f1=1.81e9, f2=1.88e9, points=5)
    return {"caps": M.design(M.MatchSpec(**spec, sections=2, vias=20, style="caps"), sub, ("output",), starts=1),
            "lines": M.design(M.MatchSpec(**spec, sections=2, sections_out=1, vias=20), sub),
            "stubs": M.design(M.MatchSpec(**spec, sections=2, style="stubs"), sub, ("input",), starts=1)}


def test_networks_present_the_targets(designs):
    o = designs["caps"].nets["output"]
    assert o.worst < 0.05 and np.max(o.loss_db) < 0.5         # tuning converged (0.17 when stopped after 8 steps)
    assert min(o.w) >= 1.0e-3 and all(c == pytest.approx(M.e24(c)) for c in o.x)
    assert designs["caps"].ls > 0 and any("source vias" in m for _, m in designs["caps"].notes)
    i = designs["stubs"].nets["input"]
    assert i.worst < 0.2
    assert not any(p.etype == "C" and abs(p.params["C"] - 47e-12) > 1e-15 and abs(p.params["C"] - 100e-12) > 1e-15
                   for p in _walk(i.parts()))                       # only bias decoupling and the DC block
    assert "output power" in M.report(designs["caps"])


def test_line_only_networks(designs):
    """Default style (D42): rectangular sections in cascade, own section count per side, no shunt elements."""
    d = designs["lines"]
    i, o = d.nets["input"], d.nets["output"]
    assert (len(i.w), len(o.w), i.x, o.x) == (2, 1, [], [])
    assert i.worst < 0.16 and o.worst < 0.12
    assert i.w[0] > 3 * i.w[1] > 3 * M.mstrip.width(50, d.sub, 1.84e9)        # wide block, narrower one, Z0 line
    assert sum(i.l) < 30e-3                                                     # shortest of the equally good networks
    kinds = [p.etype for p in _walk(o.parts())]
    assert kinds.count("MTEE") == 1 and "MOPEN" not in kinds and kinds.count("C") == 2     # bias feed and DC block only
    assert "shunt" not in M.report(d) and np.all(d.performance()["s11_db"] < -10)
    assert o.lead_text().startswith("drain: Zl = 3") and i.lead_text().startswith("gate: Zs = 2")
    # single frequency: a line has two degrees of freedom, enough for any reachable impedance
    s = M.MatchSpec(d.spec.table, 1.84e9, 1.84e9, sections=1)
    assert M.design(s, d.sub, ("output",), starts=1).nets["output"].worst < 0.02


def _walk(parts):
    from gem.synth.chain import walk
    return list(walk(parts))


def test_layout_and_schematic_round_trip(designs, tmp_path):
    from gem.checks import check_design
    from gem.circuit.engine import simulate
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    n = designs["caps"].nets["output"]
    d, diags = load_schematic(n.write(tmp_path / "o", "o"))
    diags = diags + check_design(d)
    lay, ld = place(d)
    assert lay is not None and not [str(x) for x in diags + ld if x.level in ("warning", "error")]
    d.sweep.start, d.sweep.stop, d.sweep.points = 1.81e9, 1.88e9, 5
    net, _ = simulate(d)
    g = net.s[:, 0, 0]
    assert 50 * (1 + g) / (1 - g) == pytest.approx(n.z, rel=0.01)


def test_spec_errors():
    t, sub = L.parse_table(TABLE), substrate_from_text(RO)
    for kw, msg in (({"sections": 5}, "sections"), ({"style": "x"}, "style"), ({"f2": 1e9}, "band"),
                    ({"wmin": 20e-3}, "wmin")):
        with pytest.raises(ValueError, match=msg):
            M.design(M.MatchSpec(**{**dict(table=t, f1=1.81e9, f2=1.88e9), **kw}), sub)


def test_window_fields_and_run(gui):
    from gem.gui import match_wizard as W
    w = W.MatchWindow()
    v = {k: x.get() for k, x in w.v.items()}
    t = w.table()
    s = W.parse_spec(v, t)
    assert (s.f1, s.f2, s.vias, s.via_d, s.style) == (1.81e9, 1.88e9, 20, 0.3e-3, "lines") and s.wmin is None
    assert (s.count("input"), s.count("output")) == (2, 1)
    assert W.parse_spec({**v, "f2": ""}, t).f2 == 1.81e9
    with pytest.raises(ValueError, match="number of vias"):
        W.parse_spec({**v, "vias": "many"}, t)
    w.v["f2"].set("")                                  # single frequency, one section: quick
    w.v["sections"].set("1")
    w.v["style"].set("Lines + shunt capacitors")
    w.run()
    assert gui.wait(lambda: not w.busy, 100)
    assert w.design is not None and "output network" in w.txt.get()
    assert all(p.fig.axes for p in w.plots.values())
    w.close()


def test_match_plots_and_lead_labels(gui, designs):
    """Return loss negative on its own axis, power in a plot of its own, no 50 ohm label at the device lead."""
    from matplotlib.figure import Figure
    from gem.gui import match_wizard as W
    from gem.layout.placer import place
    from gem.layout.preview import draw
    d = designs["lines"]
    fig = Figure(figsize=(9, 6))
    W.draw_match(fig, d)
    ax = {a.get_ylabel(): a for a in fig.axes}
    assert {"loss [dB]", "gain [dB]", "return loss [dB]", "output power [W]"} <= set(ax)
    assert max(ax["return loss [dB]"].lines[0].get_ydata()) < 0 and ax["return loss [dB]"].get_ylim()[1] == 0
    n = d.nets["output"]
    fig = Figure()
    draw(fig, place(M.to_design(n.parts(), n.board("o"))[0])[0], [], {1: n.lead_text()})
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert any(t.startswith("drain") for t in texts) and not any(t.startswith("P1") for t in texts)
    assert any(t.startswith("P2\n50") for t in texts)


def test_load_pull_grid(gui, tmp_path, monkeypatch):
    """Spreadsheet entry: keyboard, rows, block paste, marked errors, file round trip."""
    from PySide6 import QtWidgets
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from gem.gui import match_wizard as W
    w = W.MatchWindow()
    g = w.grids["power"]
    assert [r.f for r in w.table().rows["power"]] == [1.81e9, 1.84e9, 1.88e9] and w.table().goals == list(L.GOALS)
    f = tmp_path / "t.txt"
    monkeypatch.setattr(W.qt, "save_file", lambda *a, **k: str(f))
    monkeypatch.setattr(W.qt, "open_file", lambda *a, **k: str(f))
    before = w.table()
    w.save_table()
    assert L.parse_table(f.read_text()) == before
    w.grids["efficiency"].set([])
    assert w.table().goals == ["power"]
    w.load_table()
    assert w.table() == before
    # rows and paste (comma decimals from a spreadsheet; text rows with semicolons)
    n = g.rowCount()
    g.setCurrentCell(0, 0)
    g.add_row()
    assert g.rowCount() == n + 1 and g.currentRow() == 1 and g.text(2, 0) == "1840"
    g.remove_rows()
    assert g.rowCount() == n and g.text(1, 0) == "1840"
    g.setCurrentCell(3, 0)
    QtWidgets.QApplication.clipboard().setText("2110\t8,2 - j7\t2.7 - j2.3\t43,5\n2170 ; 8.7 - j6.8 ; 2.6 - j2.5\n")
    g.paste()
    r = w.table().rows["power"][3:]
    assert [x.f for x in r] == [2.11e9, 2.17e9] and r[0].zs == 8.2 - 7j and r[0].p == 43.5 and r[1].p is None
    # errors: red cell with the reason, message with table and row
    g.item(1, 1).setText("1.6 j5")
    assert "cannot read impedance" in g.item(1, 1).toolTip()
    with pytest.raises(ValueError, match="Max. power load table, row 2, Zs"):
        w.table()
    w.run()
    assert not w.busy and "row 2" in w.msg.get()
    g.item(1, 1).setText("1.6 - j5.8")
    assert not g.item(1, 1).toolTip()
    # typing: Enter goes down, Tab in the last cell appends a row, Delete clears
    g.set([["1", "1", "1"]], spare=1)
    w.show()
    g.setFocus()
    g.setCurrentCell(0, 0)
    QTest.keyClicks(g, "7")
    QTest.keyClicks(g.focusWidget() or g, "00")
    ed = g.findChild(QtWidgets.QLineEdit)
    QTest.keyClick(ed, Qt.Key_Return)
    QtWidgets.QApplication.processEvents()                      # Qt commits the editor from the event loop
    assert g.text(0, 0) == "700" and g.currentRow() == 1
    g.setCurrentCell(1, 5)
    QTest.keyClick(g, Qt.Key_Tab)
    assert g.rowCount() == 3 and (g.currentRow(), g.currentColumn()) == (2, 0)
    g.setCurrentCell(0, 0)
    QTest.keyClick(g, Qt.Key_Delete)
    assert g.text(0, 0) == ""
    w.close()


@pytest.mark.parametrize("end", ["cap", "radial"])
@pytest.mark.parametrize("runs", [0, 2, 4])
def test_dc_feed_is_open_at_the_strip(end, runs, tmp_path):
    """Quarter-wave feed, straight or meandered, on a 50 ohm line between 50 ohm ports: hardly visible at the band
    centre; layout without shorts; the meander is lower; the supply point is known (spec 18.3)."""
    from gem.checks import check_design
    from gem.circuit.engine import simulate
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    from gem.synth import biasfeed as B
    from gem.synth.chain import Board, Part, schematic, to_design
    from gem.synth.filter import substrate_value
    sub, f0 = substrate_from_text(RO), 1.845e9
    w50 = round(M.mstrip.width(50, sub, f0), 6)
    fd = B.build(sub, f0, None, end, runs)
    parts = [Part("MLIN", {"W": w50, "L": 5e-3}), Part("MTEE", {"W1": w50, "W2": w50, "W3": fd.w, "Flip": 1},
                                                       hang={"3": fd.parts}), Part("MLIN", {"W": w50, "L": 20e-3})]
    board = Board("feed", "feed", sub.kind, substrate_value(sub), "Start=1.7GHz, Stop=2GHz, Step=5MHz")
    d, dg = to_design(parts, board)
    lay, ld = place(d)
    assert lay is not None and not [str(x) for x in dg + check_design(d) + ld if x.level in ("warning", "error")]
    net, _ = simulate(d, model="hammerstad")
    s11 = np.interp(f0, net.f, np.abs(net.s[:, 0, 0]))
    assert s11 < 0.06
    assert fd.supply[0].ref and (fd.runs, fd.end) == (runs, end) and not fd.notes
    straight = B.build(sub, f0, None, "cap", 0)
    assert fd.length == pytest.approx(straight.length, rel=0.05) and (runs == 0 or fd.height < 0.45 * straight.height)
    # the tee starts 5 mm from port 1, the feed was told 2 mm from the lead plane: that plane is at x = 3 mm
    stubs = [min(p.bounds[0] for p in pe.geom.polygons) for pe in lay.elements if pe.type == "MRSTUB"]
    assert len(stubs) == (end == "radial") and all(x >= 3e-3 + B.CLEAR - 2e-6 for x in stubs)
    d2, _ = load_schematic(schematic(parts, board).write(tmp_path / "s"))
    assert len(d2.elements) == len(d.elements)


def test_dc_feed_current_width_and_errors(designs):
    from gem.synth import biasfeed as B
    # IPC-2221 external: 1 oz, 100 mil, 10 K -> 4.7 A (chart value)
    assert B.temperature_rise(4.7, 2.54e-3, 34.8e-6) == pytest.approx(10, rel=0.1)
    assert B.temperature_rise(3.0, B.width_for(3.0, 35e-6), 35e-6) == pytest.approx(B.RISE_MAX)
    d = designs["lines"]
    assert any("not checked" in m for _, m in d.notes)
    assert "DC feed (drain supply)" in M.report(d)
    sub, t = d.sub, d.spec.table
    kw = dict(table=t, f1=1.81e9, f2=1.88e9, points=5, sections=1, vdd=28.0, bias_end="radial", bias_runs=2)
    thin = M.design(M.MatchSpec(**kw), sub, ("output",), starts=1)
    wide = M.design(M.MatchSpec(**kw, bias_w=1e-3), sub, ("output",), starts=1)
    assert any(lv == "warning" and "2.6 A" in m for lv, m in thin.notes)
    assert not [m for lv, m in wide.notes if lv == "warning"] and wide.nets["output"].feed.w == 1e-3
    assert wide.nets["output"].worst < 0.15
    marks = wide.nets["output"].feed_marks()
    M.to_design(wide.nets["output"].parts(), wide.nets["output"].board("o"))
    marks = wide.nets["output"].feed_marks()
    assert marks[0][2].endswith("DC feed") and marks[1][2].startswith("drain supply") and marks[1][0].startswith("OP")
    with pytest.raises(ValueError, match="DC feed"):
        M.design(M.MatchSpec(**{**kw, "bias_runs": 3}), sub)
    with pytest.raises(ValueError, match="DC feed: width"):
        M.design(M.MatchSpec(**kw, bias_w=40e-3), sub)
    # thick substrate: no room for four runs in a quarter wave -> straight, with a warning
    fr4 = substrate_from_text("Er=4.4, H=1.6mm, T=35um, TanD=0.02")
    fd = B.build(fr4, 2.4e9, None, "cap", 4)
    assert fd.runs == 0 and "too short" in fd.notes[0][1]


def test_dc_feed_fields_in_the_window(gui):
    from gem.gui import match_wizard as W
    w = W.MatchWindow()
    for k, v in (("bias_w", "0.8mm"), ("bias_end", "Radial stub"), ("bias_shape", "Meander, 2 runs"), ("vdd", "32 V")):
        w.v[k].set(v)
    v = {k: x.get() for k, x in w.v.items()}
    s = W.parse_spec(v, w.table())
    assert (s.bias, s.bias_w, s.bias_end, s.bias_runs, s.vdd) == (True, 0.8e-3, "radial", 2, 32.0)
    assert W.parse_spec({**v, "vdd": "", "bias_w": ""}, w.table()).vdd is None
    with pytest.raises(ValueError, match="supply voltage"):
        W.parse_spec({**v, "vdd": "high"}, w.table())
    w.close()

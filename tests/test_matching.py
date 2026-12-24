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
    return {"caps": M.design(M.MatchSpec(**spec, sections=2, vias=20), sub, ("output",), starts=1),
            "stubs": M.design(M.MatchSpec(**spec, sections=2, style="stubs"), sub, ("input",), starts=1)}


def test_networks_present_the_targets(designs):
    o = designs["caps"].nets["output"]
    assert o.worst < 0.1 and np.max(o.loss_db) < 0.5
    assert min(o.w) >= 1.0e-3 and all(c == pytest.approx(M.e24(c)) for c in o.x)
    assert designs["caps"].ls > 0 and any("source vias" in m for _, m in designs["caps"].notes)
    i = designs["stubs"].nets["input"]
    assert i.worst < 0.2
    assert not any(p.etype == "C" and abs(p.params["C"] - 47e-12) > 1e-15 and abs(p.params["C"] - 100e-12) > 1e-15
                   for p in _walk(i.parts()))                       # only bias decoupling and the DC block
    assert "output power" in M.report(designs["caps"])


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


def test_window_fields_and_run(monkeypatch):
    import os
    import time
    tk = pytest.importorskip("tkinter")
    from gem.gui import match_wizard as W
    if not os.environ.get("DISPLAY"):
        pytest.skip("needs a display")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        w = W.MatchWindow(root)
        w.top.withdraw()
        v = {k: x.get() for k, x in w.v.items()}
        s = W.parse_spec(v, W.EXAMPLE)
        assert (s.f1, s.f2, s.vias, s.via_d, s.style) == (1.81e9, 1.88e9, 20, 0.3e-3, "caps") and s.wmin is None
        assert W.parse_spec({**v, "f2": ""}, W.EXAMPLE).f2 == 1.81e9
        with pytest.raises(ValueError, match="number of vias"):
            W.parse_spec({**v, "vias": "many"}, W.EXAMPLE)
        w.v["f2"].set("")                                  # single frequency, one section: quick
        w.v["sections"].set("1")
        w.run()
        t0 = time.time()
        while w.busy and time.time() - t0 < 100:
            root.update()
            time.sleep(0.05)
        assert w.design is not None and "output network" in w.txt.get("1.0", "end")
        assert all(fig.axes for fig, _ in w.figs.values())
    finally:
        root.destroy()

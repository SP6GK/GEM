"""RF calculator and LC matching on the Smith chart (spec §20)."""
import math

import numpy as np
import pytest

from gem.synth import lcsmith as S
from gem.synth import rfcalc as R


def test_level_known_values_and_round_trip():
    v = R.level(0, "dBm")
    assert v["W"] == pytest.approx(1e-3) and v["Vrms"] == pytest.approx(0.2236, rel=1e-3)
    assert v["Vpp"] == pytest.approx(0.6325, rel=1e-3) and v["dBuV"] == pytest.approx(106.99, abs=0.01)
    assert R.level(30, "dBm")["W"] == pytest.approx(1)
    assert R.level(0, "dBm", 75)["dBuV"] == pytest.approx(108.75, abs=0.01)
    for u, x in R.level(13.7, "dBm", 75).items():
        assert R.level(x, u, 75)["dBm"] == pytest.approx(13.7)
    with pytest.raises(R.CalcError):
        R.level(0, "W")


def test_mismatch_known_values_and_round_trip():
    v = R.mismatch(2, "VSWR")
    assert v["RL"] == pytest.approx(9.542, abs=1e-3) and v["ML"] == pytest.approx(0.5115, abs=1e-3)
    assert v["Pr"] == pytest.approx(11.11, abs=0.01)
    assert R.mismatch(20, "RL")["VSWR"] == pytest.approx(1.2222, abs=1e-4)
    for u, x in v.items():
        assert R.mismatch(x, u)["VSWR"] == pytest.approx(2)
    assert R.mismatch(1, "VSWR")["RL"] == math.inf and R.mismatch(0, "RL")["VSWR"] == math.inf
    with pytest.raises(R.CalcError):
        R.mismatch(0.5, "VSWR")


@pytest.mark.parametrize("kind,want", [("pi", (150.5, 37.35, 150.5)), ("tee", (16.61, 66.93, 16.61))])
def test_6db_pads(kind, want):
    """Published 6 dB / 50 ohm values."""
    p = R.pad(kind, 6)
    assert list(p.r.values()) == pytest.approx(want, rel=1e-3)


@pytest.mark.parametrize("kind,z1,z2,a", [("pi", 50, 50, 10), ("tee", 50, 50, 1), ("bridged", 50, 50, 10), ("pi", 50, 75, 10),
                                          ("tee", 75, 50, 8), ("pi", 75, 50, 5.72), ("l", 75, 50, 0), ("l", 50, 75, 0)])
def test_pads_are_matched_and_conserve_power(kind, z1, z2, a):
    p = R.pad(kind, a, z1, z2)
    assert p.rl1_db > 40 and p.rl2_db > 40
    if kind != "l":
        assert p.loss_db == pytest.approx(a, abs=1e-3)
    else:
        assert p.loss_db == pytest.approx(5.719, abs=1e-3)               # 75/50 ohm minimum-loss pad
        assert sorted(p.r.values()) == pytest.approx([43.30, 86.60], abs=0.01)
    assert sum(p.power.values()) + 10 ** (-p.loss_db / 10) == pytest.approx(1, abs=1e-3)


def test_pad_agrees_with_the_ladder_formula():
    p = R.pad("pi", 7, 50, 75, "E24")
    s = R.ladder([("shunt", p.r["R1"]), ("series", p.r["R2"]), ("shunt", p.r["R3"])], 50, 75)
    assert -20 * math.log10(s["s21"]) == pytest.approx(p.loss_db) and -20 * math.log10(abs(s["s11"])) == pytest.approx(p.rl1_db)


def test_impossible_pads():
    with pytest.raises(R.CalcError, match="5.72"):
        R.pad("pi", 3, 50, 75)
    with pytest.raises(R.CalcError):
        R.pad("bridged", 3, 50, 75)


def test_splitters():
    s = R.splitter(2)
    assert s.r == pytest.approx(50 / 3) and s.loss_db == pytest.approx(6.02, abs=0.01) and s.rl_db > 100
    assert R.splitter(3).loss_db == pytest.approx(9.54, abs=0.01)
    d = R.splitter(2, kind="delta")
    assert d.r == 50 and d.loss_db == pytest.approx(6.02, abs=0.01) and d.rl_db > 100
    assert R.splitter(2).p_r_in == pytest.approx(1 / 3)


def test_preferred_values():
    assert R.nearest(37.35, "E24") == 36 and R.nearest(150.5, "E96") == 150 and R.nearest(37.35, None) == 37.35
    assert R.nearest(9.8, "E12") == 10


@pytest.mark.parametrize("zl,zin,n", [(200, 50, 2), (10, 50, 2), (30 + 40j, 50, 2), (12 - 30j, 50, 4), (50, 50, 1),
                                      (5 + 2j, 20 - 7j, 4)])
def test_l_match_reaches_the_target(zl, zin, n):
    f = 1e9
    nets = R.l_match(complex(zl), complex(zin), f)
    assert len(nets) >= min(n, 2) or n == 1
    for parts in nets:
        z = S.Ladder(complex(zl), complex(zin), f, parts=parts).nodes()[-1]
        assert z == pytest.approx(complex(zin), abs=1e-6)
        assert len(parts) <= 2 and all(p.value > 0 for p in parts)


def test_l_match_textbook():
    """200 to 50 ohm at 100 MHz: Q = sqrt(3); Xs = 86.6, Xp = 115.5 ohm."""
    lp = next(p for p in R.l_match(200 + 0j, 50 + 0j, 100e6) if p[0].kind == "C")
    assert lp[0].how == "shunt" and lp[0].value == pytest.approx(13.78e-12, rel=1e-3)
    assert lp[1].kind == "L" and lp[1].value == pytest.approx(137.8e-9, rel=1e-3)
    assert R.l_q(200, lp, 100e6) == pytest.approx(math.sqrt(3))


def test_impedance_texts():
    for t, z in (("50", 50), ("12.5-j8", 12.5 - 8j), ("12.5 - 8j", 12.5 - 8j), ("j20", 20j), ("3+j4 Ω", 3 + 4j), ("-j5", -5j)):
        assert R.parse_z(t) == z
    for t in ("", "abc", "3j4", "1+2"):
        with pytest.raises(R.CalcError):
            R.parse_z(t)
    assert R.fmt_z(12.5 - 8j) == "12.5 - j8 Ω" and R.eng(2.2e-12, "F") == "2.2 pF"


def skrf_response(ld, f):
    import skrf as rf
    m = rf.media.DefinedGammaZ0(rf.Frequency.from_f(f, unit="hz"), z0=50)
    net = m.thru()
    for p in reversed(ld.parts):
        w = 2 * np.pi * f
        z = 1j * w * p.value + w * p.value / ld.ql if p.kind == "L" else 1 / (1j * w * p.value) + 1 / (w * p.value * ld.qc)
        a = np.zeros((len(f), 2, 2), complex)
        a[:, 0, 0] = a[:, 1, 1] = 1
        a[:, 0, 1], a[:, 1, 0] = (z, 0) if p.how == "series" else (0, 1 / z)
        net = net ** rf.Network(frequency=net.frequency, a=a, z0=50)
    net.renormalize([ld.target.real, ld.start().real])
    return net


def test_response_equals_skrf():
    f = np.linspace(0.5e9, 1.5e9, 21)
    ld = S.Ladder(10, 50, 1e9, ql=40, qc=200)
    ld.parts = R.l_match(10 + 0j, 30 + 0j, 1e9)[0] + R.l_match(30 + 0j, 50 + 0j, 1e9)[1]
    s11, s21 = ld.response(f)
    n = skrf_response(ld, f)
    assert np.allclose(np.abs(s11), np.abs(n.s[:, 0, 0]), atol=1e-9) and np.allclose(np.abs(s21), np.abs(n.s[:, 1, 0]), atol=1e-9)


def test_lossless_network_conserves_power_with_complex_impedances():
    ld = S.Ladder(12 - 30j, 20 + 15j, 1e9)
    ld.parts = R.l_match(ld.z_start, ld.target, 1e9)[0]
    s11, s21 = ld.response(np.linspace(0.6e9, 1.6e9, 50))
    assert np.allclose(np.abs(s11) ** 2 + np.abs(s21) ** 2, 1) and abs(ld.mismatch(ld.nodes()[-1])) < 1e-9


@pytest.mark.parametrize("how,kind", [("series", "L"), ("series", "C"), ("shunt", "L"), ("shunt", "C")])
def test_value_from_a_chart_point(how, kind):
    """The value found for a point on the path is the value that made the point; the path ends there."""
    ld = S.Ladder(25 + 10j, 50, 2e9, parts=[R.Part("series", "L", 1e-9)])
    k = ld.add(how, kind)
    want = 3e-9 if kind == "L" else 2e-12
    ld.set_value(k, want)
    g = ld.gamma(ld.nodes()[-1])
    assert ld.path(k)[0] == pytest.approx(ld.gamma(ld.nodes()[1])) and ld.path(k)[-1] == pytest.approx(g)
    ld.set_value(k, 7 * want)
    assert ld.value_at(k, g) == pytest.approx(want, rel=2e-3)
    ld.qc = ld.ql = 30
    g = ld.gamma(ld.step(ld.nodes()[1], R.Part(how, kind, want), 2e9))
    assert ld.value_at(k, g) == pytest.approx(want, rel=2e-3)


def test_snapping_gives_an_exact_match():
    """Pointing near the right places with both parts: the snapped values reach the target."""
    ld = S.Ladder(200, 50, 1e9)
    a = R.l_match(200 + 0j, 50 + 0j, 1e9)[0]
    for p in a:
        k = ld.add(p.how, p.kind)
        true = S.Ladder(200, 50, 1e9, parts=a[:k + 1])
        g = true.gamma(true.nodes()[-1]) + 0.02 - 0.015j
        ld.set_value(k, ld.value_at(k, g, snap=0.06))
    assert abs(ld.mismatch(ld.nodes()[-1])) < 1e-6


def test_new_part_changes_almost_nothing():
    for how in ("series", "shunt"):
        for kind in "LC":
            ld = S.Ladder(20 + 5j, 50, 1e9)
            ld.add(how, kind)
            z = ld.nodes()
            assert abs(ld.gamma(z[1]) - ld.gamma(z[0])) < 5e-3


def test_bandwidth():
    f = np.linspace(0.5e9, 1.5e9, 2001)
    ld = S.Ladder(200, 50, 1e9, parts=R.l_match(200 + 0j, 50 + 0j, 1e9)[0])
    s11, _ = ld.response(f)
    lo, hi = S.bandwidth(f, s11, 1e9)
    assert lo < 1e9 < hi and np.interp(lo, f, 20 * np.log10(abs(s11))) == pytest.approx(-10, abs=0.05)
    assert S.bandwidth(f, np.ones(2001), 1e9) is None


def test_measured_start_impedance(tmp_path):
    import skrf as rf
    f = np.linspace(1e9, 3e9, 101)
    z = 20 + 1j * 2 * np.pi * f * 1e-9
    rf.Network(f=f, s=((z - 50) / (z + 50)).reshape(-1, 1, 1), z0=50, f_unit="hz").write_touchstone("ant", str(tmp_path))
    ld = S.Ladder(target=50, f0=2e9, load=S.load_file(tmp_path / "ant.s1p"))
    assert ld.start() == pytest.approx(20 + 1j * 2 * np.pi * 2, rel=1e-3) and "ant.s1p" in ld.report()


def test_export_opens_in_gem_and_gives_the_same_response(tmp_path):
    from gem.cli import main
    import skrf as rf
    ld = S.Ladder(10, 50, 1e9)
    ld.parts = R.l_match(10 + 0j, 30 + 0j, 1e9)[0] + R.l_match(30 + 0j, 50 + 0j, 1e9)[0]
    p = S.export(ld, tmp_path, "lc", 0.5e9, 1.5e9)
    assert main(["sim", "--no-show", "--out", str(tmp_path / "o"), str(p)]) == 0
    n = rf.Network(str(tmp_path / "o" / "circuit.s2p"))
    s11, s21 = ld.response(n.f)
    want = skrf_response(ld, n.f)
    want.renormalize(n.z0)
    assert np.allclose(np.abs(n.s[:, 1, 0]), np.abs(want.s[:, 1, 0]), atol=2e-4)
    with pytest.raises(R.CalcError, match="start"):
        S.export(S.Ladder(10 + 3j, 50, 1e9, parts=ld.parts), tmp_path, "x", 1e9, 2e9)


def test_cli_calc(capsys):
    from gem.cli import main
    assert main(["calc", "level", "632.4555mVpp"]) == 0 and "dBm      0.000" in capsys.readouterr().out
    assert main(["calc", "vswr", "2"]) == 0 and "9.5424" in capsys.readouterr().out
    assert main(["calc", "pad", "6", "--series", "E24"]) == 0 and "150 Ω" in capsys.readouterr().out
    assert main(["calc", "splitter", "--n", "3"]) == 0 and "9.54 dB" in capsys.readouterr().out
    assert main(["calc", "lmatch", "50", "200", "--f", "100MHz"]) == 0 and "137.8 nH" in capsys.readouterr().out
    assert main(["calc", "pad", "1", "--z2", "75"]) == 2 and main(["calc", "pad"]) == 2


def test_calculator_window(gui):
    from gem.gui.rfcalc import RfCalcWindow
    got = []
    w = RfCalcWindow(got.append)
    w.lv["W"].set("1")
    w.level_edited("W")
    assert w.lv["dBm"].get() == "30" and w.lv["Vrms"].get() == "7.071 V"
    w.lv["Vpp"].set("abc")
    w.level_edited("Vpp")
    assert "not a number" in w.lv_msg.text()
    w.ma["RL"].set("20")
    w.match_edited("RL")
    assert w.ma["VSWR"].get() == "1.2222"
    w.ma_z.set("25")
    w.match_from_z()
    assert w.ma["VSWR"].get() == "2"
    w.pad["a"].set("6")
    assert "36 Ω   exact 37.35 Ω" in w.pad_txt.get()
    for k in ("Tee", "Bridged tee", "Minimum-loss L pad", "Pi"):
        w.pad["kind"].set(k)
    w.pad["z2"].set("75")
    w.pad["a"].set("2")
    assert "at least 5.72 dB" in w.pad_txt.get()
    w.sp["n"].set("4")
    assert "12.04 dB" in w.sp_txt.get()
    w.sp["kind"].set("Delta")
    assert "6.02 dB" in w.sp_txt.get()
    w.lc["zl"].set("200")
    assert len(w.lc_nets) == 2
    w.show()
    for i in range(w.nb.count()):
        w.nb.setCurrentIndex(i)
        gui.wait(lambda: False, 0.05)
    w.lc_to_smith()
    assert got[0].z_start == 200 and len(got[0].parts) == 2
    w.close()


class _Ev:
    def __init__(self, w, g, button=None):
        self.x, self.y = w.ax.transData.transform((g.real, g.imag))
        self.button = button


def test_smith_window_builds_a_match_with_the_mouse(gui, tmp_path):
    from gem.gui.lcsmith import LcSmithWindow
    w = LcSmithWindow(S.Ladder(10, 50, 1e9))
    w.show()
    gui.wait(lambda: False, 0.1)
    g = w.ld.gamma
    w.add("series", "L")
    for z in (10 + 5j, 10 + 30j):                                       # the value follows the cursor
        w._moved(_Ev(w, g(z)))
        assert gui.wait(lambda: abs(w.ld.nodes()[-1] - z) < 0.5, 2)
    w._pressed(_Ev(w, g(10 + 20j) + 0.01, 1))                           # snaps to the 50 ohm conductance circle
    assert w.live is None and w.ld.nodes()[-1] == pytest.approx(10 + 20j, abs=1e-3)
    w.add("shunt", "C")
    w._pressed(_Ev(w, 0.02 + 0.01j, 1))
    assert abs(w.ld.mismatch(w.ld.nodes()[-1])) < 1e-4 and "parallel" in w.txt.get()
    done = list(w.ld.parts)
    w.add("series", "C")
    w._pressed(_Ev(w, 0j, 3))                                           # right click cancels
    assert w.ld.parts == done
    w.rows[1].setText("3.3p")
    w.set_text(1, w.rows[1])
    assert w.ld.parts[1].value == pytest.approx(3.3e-12)
    w.undo()
    assert w.ld.parts == done
    w._pressed(_Ev(w, g(w.ld.nodes()[1]), 1))                           # drag the first point of the path
    w._moved(_Ev(w, g(10 + 35j)))
    w._released(None)
    assert w.ld.nodes()[1] == pytest.approx(10 + 35j, abs=0.5)
    w.undo()
    out = w.export_to(tmp_path / "m.kicad_sch")
    assert out.exists() and gui.shown == ["info"]
    w.v["zs"].set("10+j7")
    assert w.ld.start() == 10 + 7j and w.export_to(tmp_path / "n.kicad_sch") is None
    w.v["zs"].set("x")
    assert "not an impedance" in w.hint.text()
    w.close()

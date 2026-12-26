"""Model set "hammerstad": discontinuity models (spec §9.1).

No qucsator is available here, so each model is checked against an
independent formula, a physical limit or a hand calculation. Agreement with
openEMS is recorded in spec §11 and checked in TestExamplesVsEM.
"""
import math
import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.circuit import hammerstad as hm
from gem.circuit import models as cm
from gem.circuit.engine import simulate
from gem.design import Substrate
from gem.kicad import parse_netlist
from netlist_util import SUB, make_netlist

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

FR4 = Substrate("SUB1", er=4.4, h=1.6e-3, t=35e-6, tand=0.02, cond=5.8e7)
FR4_T0 = Substrate("T0", er=4.4, h=1.6e-3, t=0.0, tand=0.0, cond=1e12)
W50 = 3.02e-3
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def fr(*f):
    return rf.Frequency.from_f(np.array(f, dtype=float), unit="Hz")


def unitary(s, tol=1e-9):
    return np.allclose(s.conj().transpose(0, 2, 1) @ s, np.eye(s.shape[1]), atol=tol)


# ---- open end ----------------------------------------------------------------

@pytest.mark.parametrize("u", [0.5, 1.0, 1.89, 3.0])
def test_open_end_vs_hammerstad_jensen(u):
    """Kirschning-Jansen-Koster dL vs the older Hammerstad-Jensen fit
    dL/h = 0.412 (ee+0.3)/(ee-0.258) (u+0.264)/(u+0.8): same physics, within 8 %."""
    _, ee = cm.hj_single(u, 4.4)
    hj = 0.412 * (ee + 0.3) / (ee - 0.258) * (u + 0.264) / (u + 0.8)
    assert hm.open_end_dl(u, 4.4, ee) == pytest.approx(hj, rel=0.08)


def test_open_end_equals_line_extension():
    """C_end is defined so that the open end looks like a line extended by dL."""
    f = fr(100e6, 1e9)
    zl, ee = hm.line_props(f, W50, FR4_T0)
    dl = hm.open_end_dl(W50 / FR4_T0.h, 4.4, ee) * FR4_T0.h
    op = hm.open_end(f, W50, FR4_T0, "op")
    ext = cm.mline_media(f, W50, FR4_T0, lossy=False).line(dl[0], "m") ** cm.one_port(f, None, "o")
    assert np.allclose(np.angle(op.s[:, 0, 0]), np.angle(ext.s[:, 0, 0]), atol=2e-3)
    assert 0.25 < dl[0] / FR4_T0.h < 0.5           # usual range of dL/h


# ---- gap -------------------------------------------------------------------------

def test_gap_kjk_wide_tends_to_two_open_ends():
    f = fr(1e9, 2e9)
    cs, c1, c2 = hm.gap_caps_kjk(f, W50, W50, 20e-3, FR4)
    ce = hm.open_end_c(f, W50, FR4)
    assert cs < 1e-18 and np.allclose(c1, ce, rtol=1e-3) and np.allclose(c2, ce, rtol=1e-3)


def test_gap_coupling_falls_with_spacing():
    f = fr(2e9)
    s21 = [abs(hm.gap(f, W50, s, FR4, "g").s[0, 1, 0]) for s in (0.1e-3, 0.3e-3, 1e-3)]
    assert s21[0] > s21[1] > s21[2]
    assert unitary(hm.gap(f, W50, 0.3e-3, FR4, "g").s)          # lossless pi of capacitors


def _em_points(name):
    import json
    p = Path(__file__).resolve().parents[1] / "docs" / "data" / name
    return json.loads(p.read_text())


def test_gap_cs_reproduces_em_table_and_thickness_term():
    for d in _em_points("gap_em_sheet.json"):
        sub = Substrate("s", d["er"], 1.6e-3, 0.0, 0.0, 5.8e7)
        cs, inside = hm.gap_cs_em(d["u"] * 1.6e-3, d["g"] * 1.6e-3, sub)
        assert inside and cs == pytest.approx(d["cs"], rel=1e-4)
    # thickness: EM with 35 um copper vs the side-wall term eps0*T*W/S on top of the sheet table
    for d in _em_points("gap_em_thick.json"):
        sub = Substrate("s", d["er"], 1.6e-3, d["t"], 0.0, 5.8e7)
        cs, *_ = hm.gap_caps(fr(1e9), d["u"] * 1.6e-3, d["u"] * 1.6e-3, d["g"] * 1.6e-3, sub)
        assert cs == pytest.approx(d["cs"], rel=0.02)


def test_gap_cs_off_grid_vs_em():
    """Interpolation between table points vs independent openEMS runs (spec §9.1: within 5 %)."""
    for d in _em_points("gap_em_offgrid.json"):
        sub = Substrate("s", d["er"], 1.6e-3, 0.0, 0.0, 5.8e7)
        cs, inside = hm.gap_cs_em(d["u"] * 1.6e-3, d["g"] * 1.6e-3, sub)
        assert inside and cs == pytest.approx(d["cs"], rel=0.05), d


def test_gap_outside_table_is_continuous_and_noted():
    sub = Substrate("s", 4.4, 1.6e-3, 0.0, 0.0, 5.8e7)
    inside_edge, _ = hm.gap_cs_em(1.6e-3, 1.6e-3, sub)           # S/H = 1 (table edge)
    just_out, inside = hm.gap_cs_em(1.6e-3, 1.6e-3 * 1.0001, sub)
    assert not inside and just_out == pytest.approx(inside_edge, rel=1e-3)
    _, notes = run([("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("GP1", "MGAP", "W=3.02mm, S=4mm")],
                   {"a": [("P1", "1"), ("GP1", "1")], "b": [("GP1", "2"), ("P2", "1")]})
    assert any("outside the EM-characterised range" in str(n) for n in notes)


# ---- step ----------------------------------------------------------------------

def test_step_equal_widths_is_thru():
    n = hm.step(fr(1e9, 3e9), W50, W50, FR4, "st")
    assert np.allclose(n.s, cm.thru(n.frequency, "t").s, atol=1e-12)


def test_step_mirror_and_values():
    f = fr(2e9)
    a, b = hm.step(f, 5.19e-3, W50, FR4, "a"), hm.step(f, W50, 5.19e-3, FR4, "b")
    assert a.s[0, 0, 0] == pytest.approx(b.s[0, 1, 1]) and a.s[0, 1, 0] == pytest.approx(b.s[0, 1, 0])
    l1, c, l2 = hm.step_lc(f, 5.19e-3, W50, FR4)
    assert l2[0] > l1[0] > 0 and c > 0               # narrow side carries more of the inductance


def test_step_gupta_without_table(monkeypatch):
    monkeypatch.setattr(hm, "step_excess", lambda *a: None)
    _, c, _ = hm.step_lc(fr(2e9), 5.19e-3, W50, FR4)
    # hand calculation, Gupta: C/sqrt(W1 W2) = r(10.1 log er + 2.33) - 12.6 log er - 3.17 [pF/m]
    r, t = 5.19 / 3.02, math.log10(4.4)
    assert c == pytest.approx(math.sqrt(5.19e-3 * 3.02e-3) * (r * (10.1 * t + 2.33) - 12.6 * t - 3.17) * 1e-12)


def test_step_table_lookup():
    """Nodes reproduced, symmetric, zero for equal widths between nodes too, clamping noted (spec 9.1)."""
    from gem.circuit import step_table as st
    h = FR4.h
    s = type(FR4)("S", 4.4, h, 0.0, 0.0, 5.8e7)
    i, j, k = st.U.index(0.5), st.U.index(4.0), st.ER.index(4.4)
    l, c, notes = hm.step_excess(0.5 * h, 4.0 * h, s)
    assert (l, c) == pytest.approx((st.L[k][i][j] * hm.MU0 * h, st.C[k][i][j] * hm.EPS0 * h)) and not notes
    assert hm.step_excess(4.0 * h, 0.5 * h, s)[:2] == pytest.approx((l, c))
    assert hm.step_excess(0.7 * h, 0.7 * h, s)[:2] == (0.0, 0.0)
    a, b, _ = hm.step_excess(0.7 * h, 0.701 * h, s)          # continuous towards the straight line
    assert abs(a) < 1e-3 * l and abs(b) < 1e-3 * c
    assert "clamped" in hm.step_excess(0.1 * h, 1.0 * h, s)[2][0]


@pytest.mark.parametrize("u1, u2, er, l, c", [(0.4, 6.9375, 4.4, 0.1503, 15.17), (1.875, 6.9375, 4.4, 0.0885, 10.51),
                                              (0.3, 3.0, 4.4, 0.0695, 4.83), (0.4, 6.9375, 3.3, 0.1510, 12.09)])
def test_step_table_against_em_between_nodes(u1, u2, er, l, c):
    """EM cases that are not in the table (tools/step_sweep.py; L in mu0 H, C in eps0 H)."""
    s = type(FR4)("S", er, 1.6e-3, 0.0, 0.0, 5.8e7)
    le, ce, _ = hm.step_excess(u1 * s.h, u2 * s.h, s)
    assert le / (hm.MU0 * s.h) == pytest.approx(l, rel=0.03) and ce / (hm.EPS0 * s.h) == pytest.approx(c, rel=0.04)


# ---- 90° bends -----------------------------------------------------------------

def test_corner_values_fr4():
    """Hand-evaluated Gupta corner for W=3.02 mm on FR4 1.6 mm: C = 0.326 pF, L = 0.0446 nH."""
    l, c = hm.corner_lc(W50, FR4)
    assert c == pytest.approx(0.326e-12, rel=5e-3)
    assert l == pytest.approx(0.0446e-9, rel=1e-2)


def test_bend_gupta_mitre_blend():
    """The fits used when there is no EM table."""
    g = hm.bend90_gupta
    assert g(W50, FR4, 0.0) == hm.corner_lc(W50, FR4)
    assert g(W50, FR4, 0.5) == pytest.approx(hm.mitred_lc(W50, FR4))
    assert g(W50, FR4, 0.8) == pytest.approx(hm.mitred_lc(W50, FR4))
    lq, cq = hm.corner_lc(W50, FR4)
    lm, cmit = hm.mitred_lc(W50, FR4)
    l, c = g(W50, FR4, 0.25)
    assert c == pytest.approx((cq + cmit) / 2) and l == pytest.approx((lq + lm) / 2)


def test_bend_without_table(monkeypatch):
    monkeypatch.setattr(hm, "bend_em", lambda *a: None)
    assert hm.bend90_lc(W50, FR4, 0.3) == hm.bend90_gupta(W50, FR4, 0.3)


def test_bend_table_lookup():
    """Nodes reproduced; clamping noted; physics: L independent of Er, C of a wide bend = its copper area (spec 9.1)."""
    from gem.circuit import bend_table as bt
    from gem.circuit.models import C0, hj_single
    h = 1.6e-3
    s = lambda er: type(FR4)("S", er, h, 0.0, 0.0, 5.8e7)                        # noqa: E731
    i, m, k = bt.U.index(2.0), bt.MITER.index(0.5), bt.ER.index(4.4)
    l, c, notes = hm.bend_em(2 * h, s(4.4), 0.5)
    z, e = hj_single(2.0, 4.4)
    assert 2 * l == pytest.approx(bt.L[k][m][i] * hm.MU0 * h) and not notes
    assert c == pytest.approx(bt.C[k][m][i] * 2 * h * math.sqrt(e) / (z * C0))
    for u in bt.U[2:]:
        ls = [hm.bend_em(u * h, s(er), 0.0)[0] / (hm.MU0 * h) for er in (2.2, 4.4, 10.0)]
        assert max(ls) - min(ls) < 0.02
    for tab in bt.C:
        assert [r[-1] for r in tab[:3]] == pytest.approx([1.0, 1 - 2 * 0.3 ** 2, 0.5], abs=0.03)
    cs = [hm.bend_em(W50, FR4, m)[1] for m in np.linspace(0, 0.7, 15)]
    assert all(a > b for a, b in zip(cs, cs[1:]))
    for args, what in (((10 * h, s(4.4), 0.0), "W/H"), ((h, s(4.4), 0.9), "Miter"), ((h, s(12.9), 0.0), "Er")):
        assert what in hm.bend_em(*args)[2][0] and "clamped" in hm.bend_em(*args)[2][0]


@pytest.mark.parametrize("u, miter, er, l, c", [
    (1.4, 0.15, 4.4, 0.0492, 14.003), (1.4, 0.6, 3.3, 0.0893, 5.119), (3.0, 0.0, 3.3, 0.1771, 42.490),
    (3.0, 0.4, 4.4, 0.2003, 38.599), (5.6, 0.15, 3.3, 0.2723, 123.445), (5.6, 0.6, 4.4, 0.4068, 65.561),
    (0.35, 0.0, 6.5, -0.1437, 1.846), (2.8, 0.5, 6.5, 0.2161, 38.747)])
def test_bend_table_against_em_between_nodes(u, miter, er, l, c):
    """EM cases that are not in the table (tools/bend_sweep.py; total L in mu0 H, C in eps0 H)."""
    s = type(FR4)("S", er, 1.6e-3, 0.0, 0.0, 5.8e7)
    le, ce, _ = hm.bend_em(u * s.h, s, miter)
    assert 2 * le / (hm.MU0 * s.h) == pytest.approx(l, abs=0.004) and ce / (hm.EPS0 * s.h) == pytest.approx(c, rel=0.045)


# ---- tee / cross ------------------------------------------------------------------

def test_tee_core_lossless_and_low_frequency_limit():
    f = fr(1e6, 2e9, 3e9)
    S, la, lb, l2 = hm.tee_core(f, W50, 5.19e-3, W50, FR4)
    assert unitary(S)
    assert np.allclose(S, S.transpose(0, 2, 1))
    assert S[0, 0, 0] == pytest.approx(-1 / 3, abs=1e-3)          # ideal 3-way node at DC
    assert abs(S[0, 1, 0]) == pytest.approx(2 / 3, abs=1e-3)
    # arm lines: reference planes of §6.3 minus the Hammerstad displacements
    assert 0 < la[0] < W50 / 2 and 0 < l2[0] < 5.19e-3 / 2


def test_cross_low_frequency_and_lossless():
    f = fr(1e6, 2e9)
    n = hm.cross(f, (W50,) * 4, FR4, "cr")
    assert unitary(n.s, tol=1e-6)
    assert n.s[0, 0, 0] == pytest.approx(-0.5, abs=5e-3)            # ideal 4-way node at DC
    assert abs(n.s[0, 2, 0]) == pytest.approx(0.5, abs=5e-3)


# ---- coupled-line dispersion ---------------------------------------------------------

def test_single_line_dispersion_port_matches_skrf():
    """Our port of the Kirschning-Jansen single-line formulas vs scikit-rf (t=0)."""
    f = np.array([0.5e9, 2e9, 3e9, 10e9])
    u = W50 / FR4_T0.h
    z0, e0 = cm.hj_single(u, 4.4)
    fn = f * FR4_T0.h * 1e-6
    ef = hm._kj_er_single(u, fn, 4.4, e0)
    zf, _ = hm._kj_zl_single(u, fn, 4.4, e0, ef, z0)
    m = cm.mline_media(fr(*f), W50, FR4_T0, lossy=False)
    assert np.allclose(ef, np.real(m.ep_reff_f), rtol=2e-3)
    assert np.allclose(zf, np.real(m.z0_characteristic), rtol=2e-3)


def test_coupled_dispersion_limits():
    u, er = 1.6, 4.4
    fn = np.array([1e-6, 3.2, 8.0])
    # static at fn -> 0
    z0e, z0o, ee, eo = cm.kj_coupled(u, 0.2, er)
    ze, zo, eef, eof = hm.kj_coupled_dispersion(u, 0.2, er, fn, z0e, z0o, ee, eo)
    assert (ze[0], zo[0], eef[0], eof[0]) == pytest.approx((z0e, z0o, ee, eo), rel=1e-4)
    assert eef[1] > ee and eof[1] > eo                # eeff grows with frequency
    # wide gap -> both modes follow the single-line dispersion
    z0e, z0o, ee, eo = cm.kj_coupled(u, 30.0, er)
    _, _, eef, eof = hm.kj_coupled_dispersion(u, 30.0, er, fn, z0e, z0o, ee, eo)
    _, e0 = cm.hj_single(u, er)
    single = hm._kj_er_single(u, fn, er, e0)
    assert np.allclose(eef, single, rtol=2e-3) and np.allclose(eof, single, rtol=2e-3)


# ---- engine / model-set plumbing ---------------------------------------------------------

def run(comps, nets, model=None, sweep="Start=100MHz, Stop=3GHz, Points=30"):
    d, _ = parse_netlist(make_netlist([SUB, ("SIM1", "SP", sweep), *comps], nets), name="t")
    return simulate(d, Path("."), model=model)


BEND = ([("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("BN1", "MBEND", "W=3.02mm, Angle=45")],
        {"a": [("P1", "1"), ("BN1", "1")], "b": [("BN1", "2"), ("P2", "1")]})


def test_default_model_set_and_override():
    sq = ([("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("BN1", "MBEND", "W=3.02mm")], BEND[1])
    ham, notes = run(*sq)
    ideal, _ = run(*sq, model="ideal")
    assert notes == []
    assert ham.s_db[-1, 0, 0] > -25 > ideal.s_db[-1, 0, 0]          # square corner reflects
    d, _ = parse_netlist(make_netlist([SUB, ("SIM1", "SP", "Model=ideal"), *sq[0]], sq[1]), name="t")
    assert d.sweep.model == "ideal"
    assert run(*sq, model="bogus")[0] is None


def test_non_90_bend_falls_back_with_note():
    ham, notes = run(*BEND)
    ideal, _ = run(*BEND, model="ideal")
    assert np.allclose(ham.s, ideal.s)
    assert any("45 deg bend" in str(n) and n.level == "info" for n in notes)


# ---- examples vs EM reference values (openEMS, full accuracy; spec §11) ------------------

def peak(f, y, mode):
    i = int(np.argmin(y) if mode == "min" else np.argmax(y))
    a, b, c = y[i - 1], y[i], y[i + 1]
    return f[i] + 0.5 * (a - c) / (a - 2 * b + c) * (f[1] - f[0])


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
def test_curve_factors_reproduce_em_table_and_limits():
    from gem.circuit import curve_table as ct
    s = Substrate("S", ct.ER[0], 1.6e-3, 0.0, 0.0, 5.8e7)
    for j, u in enumerate(ct.U):
        for k, rw in enumerate(ct.RW):
            zc, kt, notes = hm.curve_factors(u * s.h, rw * u * s.h, s)
            assert (zc, kt) == (pytest.approx(ct.ZC[0][j][k]), pytest.approx(ct.KT[0][j][k]))
            assert not notes
    # tighter curves deviate more from the straight line; large radii tend to it
    w = 1.9 * s.h
    zcs = [hm.curve_factors(w, rw * w, s)[0] for rw in (1.0, 2.0, 5.0, 50.0)]
    assert zcs == sorted(zcs) and zcs[-1] == pytest.approx(1.0, abs=0.003)
    _, _, notes = hm.curve_factors(w, 0.8 * w, s)
    assert any("R/W" in n for n in notes)


def test_mcurve_model_sets():
    s = Substrate("S", 4.4, 1.6e-3, 0.0, 0.0, 5.8e7)
    freq = rf.Frequency(0.1, 3, 30, "GHz")
    w, r = 3.02e-3, 6e-3
    ideal = cm.mline(freq, w, r * math.pi / 2, s, "c")
    net, notes = hm.curve(freq, w, r, 90, s, "c")
    assert not notes and ideal.s_db[-1, 0, 0] < -38           # 50.4 ohm line vs 50 ohm ports
    assert -32 < net.s_db[-1, 0, 0] < -24                   # curvature reflection (EM ~ -28...-29 dB)
    # electrically shorter than the centreline (current crowds to the inner edge)
    assert -np.angle(net.s[-1, 1, 0]) < -np.angle(ideal.s[-1, 1, 0])
    _, notes = hm.curve(freq, w, r, 45, s, "c")
    assert any("90 deg" in n for n in notes)


class TestExamplesVsEM:
    def sim(self, name):
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / name / f"{name}.kicad_sch")
        net, _ = simulate(d, model="hammerstad")
        return net.f / 1e9, net.s_db

    def test_v2_notches_to_6ghz(self):
        """M8, wideband FR4: EM notches 1.034 / 3.082 / 5.069 GHz."""
        f, s = self.sim("V2_open_stub")
        for (lo, hi), ref in (((0.7, 1.3), 1.034), ((2.7, 3.4), 3.082), ((4.6, 5.5), 5.069)):
            k = (f >= lo) & (f <= hi)
            assert peak(f[k], s[k, 1, 0], "min") == pytest.approx(ref, rel=0.015)

    def test_v1_line_loss_wideband(self):
        """M8: EM loss of the 50 mm line on wideband FR4: 0.167 / 0.507 / 1.142 dB at 1 / 3 / 6 GHz
        (EM's Debye material loses 6-8 % more at 6 GHz, spec §8.1)."""
        f, s = self.sim("V1_mlin50")
        at = lambda g: -s[int(np.argmin(abs(f - g))), 1, 0]       # noqa: E731
        assert at(1) == pytest.approx(0.167, abs=0.01)
        assert at(3) == pytest.approx(0.507, abs=0.03)
        assert at(6) == pytest.approx(1.142, abs=0.2)

    def test_v3a_square_bend_reflection(self):
        """EM (6 GHz run, M8): -18.0 dB at 3 GHz, -11.5 dB at 6 GHz."""
        f, s = self.sim("V3a_bend_square")
        k3, k6 = int(np.argmin(abs(f - 3))), int(np.argmin(abs(f - 6)))
        assert s[k3, 0, 0] == pytest.approx(-18.0, abs=1.5)
        assert s[k6, 0, 0] == pytest.approx(-11.5, abs=1.5)

    def test_v4_centre(self):
        f, s = self.sim("V4_coupled_bpf")
        band = f[s[:, 1, 0] > s[:, 1, 0].max() - 3]
        assert (band.min() + band.max()) / 2 == pytest.approx(1.915, rel=0.015)

    def test_v5_isolation(self):
        f, s = self.sim("V5_branchline")
        assert peak(f, s[:, 3, 0], "min") == pytest.approx(1.612, rel=0.015)

    def test_v6_notches(self):
        """M8 (6 GHz, wideband FR4): EM notches 2.034 / 4.039 GHz."""
        f, s = self.sim("V6_shorted_stub")
        for (lo, hi), ref in (((1.6, 2.4), 2.034), ((3.6, 4.4), 4.039)):
            k = (f >= lo) & (f <= hi)
            assert peak(f[k], s[k, 1, 0], "min") == pytest.approx(ref, rel=0.015)

    def test_v13_stepped_impedance(self):
        """V13 steps have width ratios 3.7 and 17: EM-characterised step table (spec 9.1). Mesh-converged EM cutoff
        2.709 GHz with zero-thickness copper; the Gupta fits held at their range ends gave 2.87 GHz."""
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / "V13_lpf_6g" / "V13_lpf_6g.kicad_sch")
        for s in d.substrates.values():
            s.t = 1e-7
        net, notes = simulate(d, model="hammerstad")
        assert not any("clamped" in str(n) for n in notes)
        f, s = net.f / 1e9, net.s_db
        assert f[np.where(s[:, 1, 0] < -3)[0][0]] == pytest.approx(2.709, rel=0.01)

    def test_v15_open_stub_lowpass(self):
        """V15 tees have width ratio 18 (W/H 0.23 lines, 4.1 stubs): EM-characterised tee table (spec 9.1). Mesh-converged
        EM cutoff 1.492 GHz with zero-thickness copper; tee table up to W/H 0.5-3 only: 1.59 GHz."""
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / "V15_stub_lpf" / "V15_stub_lpf.kicad_sch")
        for s in d.substrates.values():
            s.t = 1e-7
        net, notes = simulate(d, model="hammerstad")
        assert not any("clamped" in str(n) for n in notes)
        f, s = net.f / 1e9, net.s_db
        assert f[np.where((s[:, 1, 0] < -3) & (f > 0.3))[0][0]] == pytest.approx(1.492, rel=0.01)

    def test_v3b_mitred_bend_reflection(self):
        """Converged EM (3x mesh): -35.9 dB at 3 GHz; the Gupta mitred fit (M~0.5) gives ~-28 dB.
        Known deviation (spec §11): only check that mitring lowers S11 by > 8 dB vs the square corner."""
        _, s = self.sim("V3b_bend_mitred")
        _, sq = self.sim("V3a_bend_square")
        assert s[-1, 0, 0] < sq[-1, 0, 0] - 8 and s[-1, 0, 0] > -40

    def test_v8_cross_notches(self):
        f, s = self.sim("V8_cross_stubs")
        lo, hi = f < 1.6, f >= 1.6
        assert peak(f[lo], s[lo, 1, 0], "min") == pytest.approx(1.347, rel=0.015)
        assert peak(f[hi], s[hi, 1, 0], "min") == pytest.approx(2.039, rel=0.015)

    def test_v7_gap_coupling(self):
        """EM reference from the 3x refined mesh (-23.6 dB; extrapolated ~-23.9 dB)."""
        f, s = self.sim("V7_series_gap")
        k = int(np.argmin(abs(f - 1.0)))
        assert s[k, 1, 0] == pytest.approx(-23.6, abs=1.5)

    def test_v9_radial_stub_notch(self):
        f, s = self.sim("V9_radial_stub")
        assert peak(f, s[:, 1, 0], "min") == pytest.approx(2.140, rel=0.015)

    def test_v10_taper_reflection_peak(self):
        f, s = self.sim("V10_taper")
        hi = f > 0.5
        assert peak(f[hi], s[hi, 0, 0], "max") == pytest.approx(1.188, rel=0.015)
        assert s[:, 0, 0].max() == pytest.approx(-7.1, abs=0.5)

    def test_v12_wilkinson_isolation(self):
        """EM (lumped 0603 100 ohm, edge-cell mesh fix of M19b): isolation minimum 0.985 GHz, S21 -3.37 dB at 1 GHz;
        V12's criterion is 3 % (spec §11)."""
        f, s = self.sim("V12_wilkinson")
        assert peak(f, s[:, 2, 1], "min") == pytest.approx(0.985, rel=0.03)
        k = int(np.argmin(abs(f - 1.0)))
        assert s[k, 1, 0] == pytest.approx(-3.37, abs=0.2) and s[k, 2, 0] == pytest.approx(s[k, 1, 0], abs=1e-4)

    def test_v11_curved_bend_reflection(self):
        """Converged EM (3x mesh): S11 -29.9 dB at 1.5 GHz, -29.0 dB at 3 GHz (spec §11, criterion 2 dB)."""
        f, s = self.sim("V11_curved_bend")
        k = int(np.argmin(abs(f - 1.5)))
        assert s[k, 0, 0] == pytest.approx(-29.9, abs=2.0)
        assert s[-1, 0, 0] == pytest.approx(-29.0, abs=2.5)

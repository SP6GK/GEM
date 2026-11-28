"""Wideband dielectric model and MSUBW substrate (spec §5.1, §9.1, M8)."""
import json
import warnings

import numpy as np
import pytest
import skrf as rf

from gem import dielectric as dl
from gem.checks import check_design
from gem.circuit import models as cm
from gem.design import Design, Substrate
from gem.kicad import parse_netlist
from netlist_util import make_netlist

warnings.simplefilter("ignore")


def fr4(**kw):
    return dl.from_points([(1e9, 4.4, 0.02)], **kw)


def test_djordjevic_sarkar_from_one_point():
    d = fr4()
    assert float(d.er(1e9)) == pytest.approx(4.4, rel=1e-3)
    assert float(d.tand(1e9)) == pytest.approx(0.02, rel=0.01)
    # flat loss over the microstrip band, Er slope as causality demands
    f = np.logspace(7, 10, 31)
    assert np.all(np.abs(d.tand(f) / 0.02 - 1) < 0.10)
    assert d.slope(1e9) == pytest.approx(dl.causal_slope(0.02), rel=0.05)
    assert dl.causal_slope(0.02) == pytest.approx(-2.93, abs=0.01)
    assert d.err_er < 1e-3 and d.err_tand < 0.02
    # Er falls with frequency; all Debye weights >= 0 (passive, causal)
    assert np.all(np.diff(d.er(f)) < 0) and all(dk >= 0 for dk, _ in d.poles) and d.eps_inf >= 1


def test_lossless_substrate_is_constant():
    d = dl.from_points([(1e9, 2.2, 0.0)])
    assert np.allclose(d.er(np.logspace(6, 11, 11)), 2.2) and np.allclose(d.tand([1e9]), 0)


def test_consistent_slope_fits_inconsistent_slope_reports():
    ok = fr4(d_er=-2.9)
    assert ok.err_er < dl.WARN_ER and ok.err_tand < dl.WARN_TAND
    bad = fr4(d_er=-6.0)
    assert bad.err_er > dl.WARN_ER or bad.err_tand > dl.WARN_TAND
    # Er is weighted above TanD: the slope moves towards the request
    assert bad.slope(1e9) < ok.slope(1e9) - 0.3


def test_two_points_and_table():
    d = dl.from_points([(1e9, 4.4, 0.018), (10e9, 4.25, 0.021)])
    assert float(d.er(1e9)) == pytest.approx(4.4, rel=0.01) and float(d.er(10e9)) == pytest.approx(4.25, rel=0.01)
    t = dl.from_points([(1e6, 4.7, 0.015), (1e8, 4.55, 0.018), (1e9, 4.4, 0.02), (1e10, 4.25, 0.022)])
    for f, er, _ in t.points:
        assert float(t.er(f)) == pytest.approx(er, rel=0.012)


def test_read_table_units(tmp_path):
    p = tmp_path / "fr4.csv"
    p.write_text("# laminate data\nf [GHz], Er, TanD\n0.1, 4.55, 0.018\n1, 4.4, 0.02\n10, 4.25, 0.022\n")
    rows = dl.read_table(p, float)
    assert rows[1] == (1e9, 4.4, 0.02)
    p.write_text("1, 4.4, 0.02\n")
    with pytest.raises(ValueError, match="no unit"):
        dl.read_table(p, float)
    from gem.units import Kind, to_si
    p.write_text("100MHz 4.55 0.018\n1GHz 4.4 0.02\n")
    assert dl.read_table(p, lambda s: to_si(s, Kind.FREQ))[0][0] == pytest.approx(1e8)


def test_band_fit_for_em():
    d = fr4()
    b = d.for_band(0.3e9, 6e9, f_pole_max=100e9)
    f = np.linspace(0.3e9, 6e9, 50)
    assert np.max(np.abs(b.er(f) / d.er(f) - 1)) < 1e-3
    assert np.max(np.abs(b.tand(f) / d.tand(f) - 1)) < 0.03
    assert 2 <= len(b.poles) <= 6 and max(fk for _, fk in b.poles) <= 100e9


def _msubw(value, extra=()):
    comps = [("SUB1", "MSUBW", value), ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"),
             ("TL1", "MLIN", "W=3mm, L=50mm"), *extra]
    nets = {"/IN": [("P1", "1"), ("TL1", "1")], "/OUT": [("TL1", "2"), ("P2", "1")]}
    d, diags = parse_netlist(make_netlist(comps, nets), name="t")
    return d, diags + check_design(d)


def test_msubw_import_and_checks():
    d, diags = _msubw("Er=4.4, H=1.6mm, TanD=0.02, Fref=1GHz")
    s = d.substrates["SUB1"]
    assert s.dielectric is not None and s.er == 4.4
    assert not [x for x in diags if x.level != "info"]
    assert any("wideband dielectric" in str(x) for x in diags)
    _, diags = _msubw("Er=4.4, H=1.6mm, TanD=0.02, dEr=-8")
    assert any(x.level == "warning" and "causal" in str(x) and x.ref == "SUB1" for x in diags)
    for bad, word in (("Er2=4.3", "Er2 and F2"), ("dEr=-3, Er2=4.3, F2=10GHz", "only one"),
                      ("File=nope.csv", "File")):
        _, diags = _msubw(f"Er=4.4, H=1.6mm, TanD=0.02, {bad}")
        assert any(x.level == "error" and word in str(x) and x.ref == "SUB1" for x in diags), bad


def test_design_json_roundtrip_keeps_dielectric(tmp_path):
    d, _ = _msubw("Er=4.4, H=1.6mm, TanD=0.02")
    d.save_json(tmp_path / "d.json")
    d2 = Design.load_json(tmp_path / "d.json")
    m1, m2 = d.substrates["SUB1"].dielectric, d2.substrates["SUB1"].dielectric
    assert np.allclose(m1.eps([1e8, 1e9, 6e9]), m2.eps([1e8, 1e9, 6e9]))


def test_line_uses_wideband_er():
    freq = rf.Frequency(0.1, 6, 60, "GHz")
    s = Substrate("S", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7)
    w = Substrate("S", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7, dielectric=fr4())
    e_const = np.real(cm.mline_media(freq, 3e-3, s).ep_reff_f)
    e_wb = np.real(cm.mline_media(freq, 3e-3, w).ep_reff_f)
    k1 = int(np.argmin(abs(freq.f - 1e9)))
    assert e_wb[k1] == pytest.approx(e_const[k1], rel=2e-3)          # same Er at Fref
    assert e_wb[-1] < e_const[-1] * 0.985                              # Er(6 GHz) ~2.3 % lower
    assert e_wb[0] > e_const[0] * 1.02
    # coupled lines follow the same Er(f)
    c_s = cm.coupled_lines(freq, 1e-3, 0.3e-3, 20e-3, s.at(3e9), "c")
    c_w = cm.coupled_lines(freq, 1e-3, 0.3e-3, 20e-3, w.at(3e9), "c")
    ph = lambda n: np.unwrap(np.angle(n.s[:, 1, 0]))
    assert abs(ph(c_w)[-1]) < abs(ph(c_s)[-1])


def test_em_plan_uses_debye_material():
    from gem.em.openems import plan
    from gem.layout.placer import place
    d, _ = _msubw("Er=4.4, H=1.6mm, TanD=0.02")
    d.sweep.stop = 6e9
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    assert pl.debye is not None and pl.kappa == 0
    assert any("Debye" in n for n in pl.notes)
    d.em_setup.losses = False
    pl, _ = plan(d, lay, fast=True)
    assert pl.debye is None and pl.epsilon == pytest.approx(float(d.substrates["SUB1"].er_f(3.005e9)), rel=1e-3)


def test_em_smoke_debye_line_loss(tmp_path):
    """openEMS run with the Debye substrate (fast mode): line loss tracks the circuit model."""
    from gem.circuit.engine import simulate as csim
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    d, _ = _msubw("Er=4.4, H=1.6mm, TanD=0.02")
    d.sweep.start, d.sweep.stop, d.sweep.points = 0.5e9, 4e9, 36
    d.em_setup.excite = "1"
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    em, _ = simulate(d, lay, pl, tmp_path / "em", progress=lambda *a: None)
    c, _ = csim(d)
    k = (em.f > 0.8e9) & (em.f < 3e9)
    # fast mode (-20 dB end criterion) ripples by a few 0.1 dB: compare the band-averaged loss
    assert np.mean(em.s_db[k, 1, 0]) == pytest.approx(np.mean(c.s_db[k, 1, 0]), abs=0.08)

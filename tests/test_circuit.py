import math
import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

import fd_laplace as fd
from gem.checks import check_design
from gem.circuit import models as cm
from gem.circuit.engine import simulate
from gem.design import Substrate
from gem.kicad import parse_netlist
from netlist_util import SUB, make_netlist

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

FR4 = Substrate("SUB1", er=4.4, h=1.6e-3, t=35e-6, tand=0.02, cond=5.8e7)
LOSSLESS = Substrate("L", er=4.4, h=1.6e-3, t=0.0, tand=0.0, cond=1e12)
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def freq(*f):
    return rf.Frequency.from_f(np.array(f, dtype=float), unit="Hz")


# ---- closed-form models vs independent references ----

def test_hj_single_matches_skrf_static():
    m = cm.mline_media(freq(1e6), 3.02e-3, Substrate("x", 4.4, 1.6e-3, 0.0, 0.0, 1e12), lossy=False)
    z, e = cm.hj_single(3.02 / 1.6, 4.4)
    assert z == pytest.approx(float(np.real(m.z0_characteristic[0])), rel=5e-3)
    assert e == pytest.approx(float(np.real(m.ep_reff_f[0])), rel=5e-3)


def test_fd_solver_sanity():
    z, e = fd.single(3.02e-3, 1.6e-3, 4.4)
    zh, eh = cm.hj_single(3.02 / 1.6, 4.4)
    assert z == pytest.approx(zh, rel=0.025) and e == pytest.approx(eh, rel=0.01)


@pytest.mark.parametrize("w,s", [(2.6e-3, 1.0e-3), (1.6e-3, 0.4e-3)])
def test_coupled_vs_field_solver(w, s):
    """Kirschning-Jansen even/odd vs 2-D finite differences (FD reads ~1-2 % low on Z)."""
    ze, zo, ee, eo = cm.kj_coupled(w / 1.6e-3, s / 1.6e-3, 4.4)
    fze, fzo, fee, feo = fd.coupled(w, s, 1.6e-3, 4.4)
    assert ze == pytest.approx(fze, rel=0.03) and zo == pytest.approx(fzo, rel=0.04)
    assert ee == pytest.approx(fee, rel=0.015) and eo == pytest.approx(feo, rel=0.015)


def test_coupled_wide_gap_tends_to_single_line():
    ze, zo, ee, eo = cm.kj_coupled(1.625, 50.0, 4.4)
    z, e = cm.hj_single(1.625, 4.4)
    assert (ze, zo) == pytest.approx((z, z), rel=1e-3) and (ee, eo) == pytest.approx((e, e), rel=1e-3)


def test_coupled_quarter_wave_tem():
    """Er=1 makes both modes TEM: |S41| at lambda/4 from the even/odd terminations by hand."""
    air = Substrate("air", 1.0, 1e-3, 0.0, 0.0, 1e12)
    w, s = 2e-3, 0.3e-3
    ze, zo, _, _ = cm.kj_coupled(w / air.h, s / air.h, 1.0)
    length = 0.075                                   # lambda/4 at 1 GHz in air
    n = cm.coupled_lines(freq(1e9), w, s, length, air, "cl")

    def gamma_in(zm):        # lambda/4 line Zm terminated in 50 ohm, seen from 50 ohm
        zin = zm * zm / 50
        return (zin - 50) / (zin + 50)
    assert abs(n.s[0, 3, 0]) == pytest.approx(abs(gamma_in(ze) - gamma_in(zo)) / 2, rel=1e-6)
    s_ = n.s[0]
    assert np.allclose(s_.conj().T @ s_, np.eye(4), atol=1e-9)        # lossless -> unitary
    assert np.allclose(s_, s_.T)                                      # reciprocal


def test_via_inductance_goldfarb_pucel():
    assert cm.via_inductance(1.6e-3, 0.8e-3) == pytest.approx(0.2956e-9, rel=2e-3)


def test_ideal_tee_low_frequency():
    w50 = 3.06e-3          # ~50 ohm lossless, t=0
    j = cm.junction(freq(1e6), [(w50, 1e-3), (w50, 1e-3), (w50, 1e-3)], LOSSLESS, "te")
    assert j.s[0, 0, 0] == pytest.approx(-1 / 3, abs=0.01)
    assert abs(j.s[0, 1, 0]) == pytest.approx(2 / 3, abs=0.01)


# ---- engine ----

def run(comps, nets, sweep="Start=100MHz, Stop=2GHz, Points=20", model="ideal"):
    d, diags = parse_netlist(make_netlist([SUB, ("SIM1", "SP", sweep), *comps], nets), name="t")
    assert [x for x in diags + check_design(d) if x.level == "error"] == []
    net, sd = simulate(d, Path("."), model=model)
    assert sd == []
    return net


def test_engine_line_equals_mline():
    net = run([("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("TL1", "MLIN", "W=3mm, L=40mm")],
              {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("P2", "1")]})
    ref = cm.mline(net.frequency, 3e-3, 40e-3, FR4, "ref")
    assert np.allclose(net.s, ref.s, atol=1e-9)


def test_port_order_and_impedance():
    """P2 listed first in the netlist; ports must still be ordered by Num, with their own Z."""
    net = run([("P2", "PORT", "Num=2, Z=25"), ("P1", "PORT", "Num=1"), ("R1", "Device:R", "10", {"Pkg": "none"})],
              {"b": [("P2", "1"), ("R1", "2")], "a": [("P1", "1"), ("R1", "1")]})
    assert np.allclose(net.z0[0], [50, 25])
    # series 10 ohm between 50 and 25 ohm: S11 = (10+25-50)/(10+25+50)
    assert net.s[0, 0, 0] == pytest.approx((35 - 50) / 85, abs=1e-9)


def test_resistor_to_ground_one_port():
    net = run([("P1", "PORT", "Num=1"), ("R1", "Device:R", "150", {"Pkg": "none"})], {"a": [("P1", "1"), ("R1", "1")], "GND": [("R1", "2")]})
    assert net.s[0, 0, 0] == pytest.approx(0.5, abs=1e-9)      # (150-50)/(150+50)


def test_quarter_wave_transformer_tlin():
    net = run([("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2, Z=100"), ("T1", "TLIN", "Z=70.7107, E=90, F=1000")],
              {"a": [("P1", "1"), ("T1", "1")], "b": [("T1", "2"), ("P2", "1")]},
              sweep="Start=999, Stop=1001, Points=3")
    assert abs(net.s[1, 0, 0]) < 1e-5


def test_open_pin_and_open_stub():
    """Unconnected TL3 pin 2 behaves like MOPEN (ideal open)."""
    comps = [("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("TE1", "MTEE", "W1=3mm, W2=3mm, W3=3mm"),
             ("TL1", "MLIN", "W=3mm, L=20mm"), ("TL2", "MLIN", "W=3mm, L=20mm"), ("TL3", "MLIN", "W=3mm, L=40mm")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("TE1", "1")], "c": [("TE1", "2"), ("TL2", "1")],
            "d": [("TL2", "2"), ("P2", "1")], "e": [("TE1", "3"), ("TL3", "1")]}
    a = run(comps, nets)
    b = run(comps + [("OP1", "MOPEN", "W=3mm")], {**nets, "f": [("TL3", "2"), ("OP1", "1")]})
    assert np.allclose(a.s, b.s, atol=1e-12)


def test_touchstone_block(tmp_path):
    att = rf.Network(frequency=rf.Frequency(10, 3000, 30, unit="MHz"),
                     s=np.tile(np.array([[0, 0.5], [0.5, 0]]), (30, 1, 1)), z0=50)
    att.write_touchstone(filename="att", dir=str(tmp_path))
    d, diags = parse_netlist(make_netlist(
        [SUB, ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("S1", "S2P", f"File={tmp_path / 'att.s2p'}")],
        {"a": [("P1", "1"), ("S1", "1")], "b": [("S1", "2"), ("P2", "1")]}), name="t")
    net, sd = simulate(d, tmp_path)
    assert sd == [] and np.allclose(net.s[:, 1, 0], 0.5)


# ---- reference examples (circuit level) ----

@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
class TestExamples:
    def sim(self, name):        # example dimensions were designed with the "ideal" set
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / name / f"{name}.kicad_sch")
        net, sd = simulate(d, model="ideal")
        assert sd == []
        return net

    def test_v1_matched(self):
        net = self.sim("V1_mlin50")
        assert net.s_db[:, 0, 0].max() < -30

    def test_v2_notch_at_1ghz(self):
        net = self.sim("V2_open_stub")
        f0 = net.f[np.argmin(net.s_db[:, 1, 0])]
        assert f0 == pytest.approx(1e9, rel=0.01)

    def test_v5_hybrid(self):
        net = self.sim("V5_branchline")
        k = np.argmin(abs(net.f - 1.5e9))
        assert net.s_db[k, 1, 0] == pytest.approx(-3.5, abs=0.3)
        assert net.s_db[k, 2, 0] == pytest.approx(-3.5, abs=0.3)
        assert net.s_db[k, 3, 0] < -25 and net.s_db[k, 0, 0] < -25
        assert abs(np.angle(net.s[k, 1, 0] / net.s[k, 2, 0], deg=True)) == pytest.approx(90, abs=2)

    def test_v6_shorted_stub(self):
        net = self.sim("V6_shorted_stub")
        assert net.s_db[0, 1, 0] < -20                                   # shorted at DC
        assert net.f[np.argmax(net.s_db[:, 1, 0])] == pytest.approx(1e9, rel=0.1)

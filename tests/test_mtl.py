"""Multi-conductor coupled lines (spec §9.2, M12): MoM capacitances, MTL network, MCLINn element."""
import math
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.circuit import models as cm
from gem.circuit import mtl
from gem.circuit.engine import CircuitContext
from gem.circuit.hammerstad import kj_coupled_dispersion
from gem.design import Substrate
from gem.elements import REGISTRY, ParamError

warnings.simplefilter("ignore")
H, ER = 1.6e-3, 4.4
FR4 = Substrate("S", ER, H, 35e-6, 0.02, 5.8e7)
DATA = Path(__file__).resolve().parents[1] / "docs" / "data"


@pytest.mark.parametrize("u", [0.2, 0.5, 1.0, 1.9, 4.0, 8.0])
def test_mom_single_strip_matches_hammerstad_jensen(u):
    z, e = mtl.single_line(u * H, H, ER)
    zh, eh = cm.hj_single(u, ER)
    assert z == pytest.approx(zh, rel=1.5e-3)          # HJ is exact to ~0.01 % (zero thickness)
    assert e == pytest.approx(eh, rel=2e-3)


@pytest.mark.parametrize("u,g", [(1.9, 0.1), (1.9, 0.5), (1.9, 1.0), (1.9, 3.0), (0.5, 0.2), (0.5, 1.0), (4.0, 0.3)])
def test_mom_pair_matches_kirschning_jansen(u, g):
    c, c0 = mtl.capacitance((u * H, u * H), (g * H,), H, ER)
    ce, c0e = c[0, 0] + c[0, 1], c0[0, 0] + c0[0, 1]
    co, c0o = c[0, 0] - c[0, 1], c0[0, 0] - c0[0, 1]
    kze, kzo, kee, keo = cm.kj_coupled(u, g, ER)
    assert 1 / (mtl.C0 * math.sqrt(ce * c0e)) == pytest.approx(kze, rel=0.012)     # KJ: ~1 %
    assert 1 / (mtl.C0 * math.sqrt(co * c0o)) == pytest.approx(kzo, rel=0.012)
    assert ce / c0e == pytest.approx(kee, rel=0.006)
    assert co / c0o == pytest.approx(keo, rel=0.006)


def test_capacitance_matrix_properties():
    c, c0 = mtl.capacitance([3e-3, 2e-3, 3e-3, 1e-3], [1e-3, 0.5e-3, 2e-3], H, ER)
    for m in (c, c0):
        assert np.allclose(m, m.T)
        assert np.all(np.diag(m) > 0) and np.all(m[~np.eye(4, dtype=bool)] < 0)   # Maxwell matrix
        assert np.all(np.linalg.eigvalsh(m) > 0)
    with pytest.raises(ValueError):
        mtl.capacitance([1e-3, 1e-3], [], H, ER)


def test_modal_dispersion_follows_kj_coupled():
    """Each mode disperses like the single strip with its static eps_eff; for N=2 this tracks
    Kirschning-Jansen's coupled-line dispersion."""
    for u, g in ((1.9, 0.3), (1.9, 1.0), (4.0, 0.5)):
        z0e, z0o, ee, eo = cm.kj_coupled(u, g, ER)
        fn = np.array([2e9 * H * 1e-6])
        zef, zof, eef, eof = kj_coupled_dispersion(u, g, ER, fn, z0e, z0o, ee, eo)
        eps, rho = mtl._dispersion(np.array([eo, ee]), ER, fn)
        assert eps[0, 1] - ee == pytest.approx(eef[0] - ee, abs=0.015)
        assert eps[0, 0] - eo == pytest.approx(eof[0] - eo, abs=0.01)
        assert rho[0, 1] == pytest.approx(zef[0] / z0e, rel=0.004)
        assert rho[0, 0] == pytest.approx(zof[0] / z0o, rel=0.006)


def _freq():
    return rf.Frequency(0.01, 6, 600, "GHz")


def test_single_line_equals_mlin():
    s0 = Substrate("S", ER, H, 1e-9, 0.02, 5.8e7)
    a = mtl.coupled_network(_freq(), [3e-3], [], 30e-3, s0, "a")
    b = cm.mline(_freq(), 3e-3, 30e-3, s0, "b")
    assert np.max(np.abs(np.angle(a.s[:, 1, 0] / b.s[:, 1, 0], deg=True))) < 0.1
    assert np.max(np.abs(np.abs(a.s[:, 1, 0]) - np.abs(b.s[:, 1, 0]))) < 2e-3


def test_pair_tracks_mclin():
    a = mtl.coupled_network(_freq(), [3e-3, 3e-3], [0.5e-3], 20e-3, FR4, "a")
    b = cm.coupled_lines(_freq(), 3e-3, 0.5e-3, 20e-3, FR4, "b", dispersion=True)
    bs = b.s[:, [0, 1, 3, 2]][:, :, [0, 1, 3, 2]]            # MCLIN pins 1,2,4,3 = line 1 L/R, line 2 L/R
    k = np.argmin(abs(_freq().f - 2e9))
    assert abs(np.angle(a.s[k, 1, 0] / bs[k, 1, 0], deg=True)) < 0.3
    assert abs(20 * np.log10(abs(a.s[k, 2, 0]) / abs(bs[k, 2, 0]))) < 0.3          # near end
    assert abs(20 * np.log10(abs(a.s[k, 3, 0]) / abs(bs[k, 3, 0]))) < 0.8          # far end


def test_distant_lines_are_independent_and_network_is_reciprocal():
    s = Substrate("S", ER, H, 1e-9, 0.0, 1e12)
    freq = rf.Frequency(1, 3, 3, "GHz")
    a = mtl.coupled_network(freq, [3e-3] * 8, [30e-3] * 7, 18e-3, s, "a", lossy=False)
    b = cm.mline(freq, 3e-3, 18e-3, s, "b")
    assert np.max(np.abs(a.s[:, 1, 0] - b.s[:, 1, 0])) < 2e-3
    a = mtl.coupled_network(freq, [3e-3] * 8, [1.5e-3] * 7, 18e-3, s, "a", lossy=False)
    assert np.max(np.abs(np.einsum("fij,fik->fjk", a.s.conj(), a.s) - np.eye(16))) < 1e-12
    assert np.max(np.abs(a.s - np.swapaxes(a.s, 1, 2))) < 1e-12


def test_mclinn_element():
    cls = REGISTRY["MCLIN4"]
    p = cls.resolve_params({"W": "1mm", "W3": "2mm", "S": "0.5mm", "S2": "1mm", "L": "10mm"})
    assert cls.widths(p) == pytest.approx([1e-3, 1e-3, 2e-3, 1e-3])
    assert cls.gaps(p) == pytest.approx([0.5e-3, 1e-3, 0.5e-3])
    g = cls.geometry(p)
    assert g.pins["5"].y == pytest.approx(-(0.5 + 0.5 + 0.5 + 0.5 + 1.0 + 1.0) * 1e-3)   # line 3 centre
    assert g.pins["6"].x == pytest.approx(10e-3) and g.pins["6"].width == pytest.approx(2e-3)
    assert g.polygon_pins[2] == {"5", "6"}
    assert cls.geometry({**p, "Flip": 1}).pins["5"].y > 0
    assert cls.pin_width(p, "5") == pytest.approx(2e-3)
    with pytest.raises(ParamError, match="line"):
        cls.resolve_params({"W1": "1mm", "S": "1mm", "L": "1mm"})
    with pytest.raises(ParamError, match="gap"):
        cls.resolve_params({"W": "1mm", "S1": "1mm", "L": "1mm"})
    n = cls.circuit(p, FR4, _freq(), CircuitContext("x", Path(".")))
    assert n.s.shape == (600, 8, 8)
    from gem.kicad_lib import pin_offsets
    assert set(pin_offsets("MCLIN4")) == set(cls.pins)


def test_old_v14_hairpin_bandwidth_against_em():
    """The M11 hairpin (V14, commit d7ed6ef) as ONE 8-line block reproduces its EM bandwidth
    (two-line MCLIN sections gave 194 MHz vs EM 125 MHz). EM: docs/data/v14_m11_hairpin_em.s2p."""
    from gem.synth import report as R
    from gem.synth import resonator as rs
    sub = R.substrate_from_text("Er=4.4, H=1.6mm, T=35um, TanD=0.02, Fref=1GHz", "MSUBW").at(2.005e9)
    w, ga = 3.037e-3, 3.037e-3
    gaps = [ga, 1.543e-3, ga, 1.99e-3, ga, 1.543e-3, ga]
    f = np.linspace(1.7e9, 2.3e9, 241)
    c = rs.Ckt(sub, f, lossy=True)
    y = [-14.591, -12.604, -9.566, -1.518, 1.518, 3.506]           # mm, section boundaries along the arms
    arms = "abcdefgh"
    for k, lines in enumerate(("abcdefgh", "abcdefg", "abcdefgh", "bcdefgh", "abcdefgh")):
        idx = [arms.index(x) for x in lines]
        gg = [sum(gaps[i:j]) + w * (j - i - 1) for i, j in zip(idx[:-1], idx[1:])]
        c.block([w] * len(lines), gg, (y[k + 1] - y[k]) * 1e-3, [(f"{a}{k}", f"{a}{k + 1}") for a in lines])
    c.el("MTEE", ["h1", "h2", "p2"], W1=w, W2=w, W3=w)
    c.el("MTEE", ["a3", "a4", "p1"], W1=w, W2=w, W3=w)
    for a, k, extra, term in (("a", 0, 0.630, "o"), ("b", 0, 0, "o"), ("c", 0, 0, "cd"), ("d", 0, 0, "cd"),
                              ("e", 0, 0, "o"), ("f", 0, 0.036, "o"), ("g", 0, 0.036, "gh"), ("h", 0, 0.036, "gh"),
                              ("a", 5, 0.036, "ab"), ("b", 5, 0.035, "ab"), ("c", 5, 0.035, "o"), ("d", 5, 0, "o"),
                              ("e", 5, 0, "ef"), ("f", 5, 0, "ef"), ("g", 5, 0, "o"), ("h", 5, 0.630, "o")):
        node = f"{a}{k}"
        if extra:
            c.el("MLIN", [node, node + "x"], W=w, L=extra * 1e-3)
            node += "x"
        if term == "o":
            c.el("MOPEN", [node], W=w)
        else:
            c.el("MBEND", [node, f"{term}{a}"], W=w, Angle=90.0)
    for t in ("ab", "cd", "ef", "gh"):
        c.el("MLIN", [f"{t}{t[0]}", f"{t}{t[1]}"], W=w, L=ga)
    c.el("MLIN", ["p1", "P1"], W=w, L=5e-3)
    c.el("MLIN", ["p2", "P2"], W=w, L=5e-3)
    c.port("P1")
    c.port("P2")
    net = c.network()
    em = rf.Network(str(DATA / "v14_m11_hairpin_em.s2p")).interpolate(rf.Frequency.from_f(f, unit="hz"))

    def edges(s21):
        db = 20 * np.log10(np.abs(s21))
        m = db - db.max() + 3.0103
        cross = np.where(np.sign(m[:-1]) != np.sign(m[1:]))[0]
        return [f[i] - m[i] * (f[i + 1] - f[i]) / (m[i + 1] - m[i]) for i in cross]
    ea, eb = edges(net.s[:, 1, 0]), edges(em.s[:, 1, 0])
    bw_mtl, bw_em = ea[-1] - ea[0], eb[-1] - eb[0]
    assert bw_mtl == pytest.approx(bw_em, rel=0.10)                  # 132 vs 125 MHz
    assert (ea[0] + ea[-1]) / 2 == pytest.approx((eb[0] + eb[-1]) / 2, rel=0.05)   # square-bend model: +4 %

import math
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from gem.em.openems import _waves

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def test_deembedding_of_a_matched_lossy_line():
    """Pure incident wave on a lossy 60 ohm line: shifting by d multiplies a by exp(-gamma d)."""
    f = np.array([1e9, 2e9])
    gamma = 0.5 + 1j * 2 * np.pi * f / 3e8 * 1.8          # alpha + j beta
    zl = 60.0
    v = np.array([1.0 + 0.2j, 0.7 - 0.1j])
    port = SimpleNamespace(uf_tot=v, if_tot=v / zl, beta=-1j * gamma, Z_ref=zl * np.ones(2), measplane_shift=4.0)
    ext_m = 10e-3                                        # measurement plane 4 mm, reference plane 10 mm from start
    a, b = _waves(port, ext_m, zl)
    d = 6e-3
    assert np.allclose(a, v * np.exp(-gamma * d) / math.sqrt(zl))
    assert np.allclose(b, 0)


openems = pytest.importorskip("openEMS")


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
def test_v1_em_smoke(tmp_path):
    """Fast EM run of the 50 ohm line: port-line Z0/eps_eff and S21 phase vs the circuit model."""
    import warnings
    from gem.circuit.engine import simulate as circuit
    from gem.em.openems import plan, simulate
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    warnings.simplefilter("ignore")
    d, _ = load_schematic(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch")
    d.em_setup.excite = "1"
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    net, diags = simulate(d, lay, pl, tmp_path, progress=lambda m: None)
    line = [x for x in diags if x.ref == "P2" and "Z0=" in x.message][0].message
    z0 = float(line.split("Z0=")[1].split()[0])
    assert z0 == pytest.approx(50.4, rel=0.05)      # fast mode, single mid-band point (6 GHz sweep: ~52 ohm)
    cn, _ = circuit(d)
    k = np.argmin(abs(net.f - 1e9))
    assert abs(np.angle(net.s[k, 1, 0] / cn.s[k, 1, 0], deg=True)) < 3
    assert net.s_db[k, 0, 0] < -20


def test_gap_mesh_refinement():
    """GapCells uniform cells across a gap narrower than H; z graded to the finest cell at the copper."""
    import importlib.util
    pytest.importorskip("CSXCAD")
    spec = importlib.util.spec_from_file_location("gap_sweep", Path(__file__).resolve().parents[1] / "tools" / "gap_sweep.py")
    gs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gs)
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = gs.gap_design(4.4, 1.0, 0.2)               # W = H = 1.6 mm, S = 0.32 mm
    lay, _ = place(d)
    x_gap = (gs.LF * 1e3, gs.LF * 1e3 + 0.32)       # gap between the TL1 and TL2 copper (mm)
    for cells in (4, 6):
        d.em_setup.gap_cells = cells
        pl, _ = plan(d, lay)
        x = pl.lines["x"]
        inside = x[(x > x_gap[0] + 1e-6) & (x < x_gap[1] - 1e-6)]
        assert len(inside) + 1 >= cells             # at least `cells` cells across the gap
        dz = np.diff(pl.lines["z"])
        k = int(np.argmin(abs(pl.lines["z"] - 1.6)))
        assert min(dz[k - 1], dz[k]) == pytest.approx(0.32 / cells, rel=0.05)


def test_thick_metal_keeps_top_face_line():
    """Metal=thick: a z line at H+T survives merging even when T < finest cell / 4."""
    import importlib.util
    pytest.importorskip("CSXCAD")
    spec = importlib.util.spec_from_file_location("gap_sweep", Path(__file__).resolve().parents[1] / "tools" / "gap_sweep.py")
    gs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gs)
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = gs.gap_design(4.4, 1.0, 1.0, t=35e-6)      # wide gap: finest cell 0.4 mm >> 4*T
    lay, _ = place(d)
    z = plan(d, lay)[0].lines["z"]
    assert np.min(np.abs(z - 1.635)) < 1e-6 and np.min(np.abs(z - 1.6)) < 1e-6
    d.em_setup.metal_model = "sheet"
    z = plan(d, lay)[0].lines["z"]
    assert np.min(np.abs(z - 1.635)) > 1e-3


def test_em_port_reference_non_50_ohm_line(tmp_path):
    """A ~94 ohm line between 50 ohm PORTs: passive ports are matched to the *line*, so the waves
    must be line-referenced and renormalised (M7 fix). Check energy and the textbook mismatch."""
    pytest.importorskip("openEMS")
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    h = 1.6e-3
    sub = Substrate("SUB1", 4.4, h, 0.0, 0.0, 5.8e7)
    els = [Element("TL1", "MLIN", {"W": 0.8e-3, "L": 30e-3}, {"1": "a", "2": "b"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("P2", "1")])}
    d = Design("st", {"SUB1": sub}, els, nets, [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "b")],
               Sweep(300e6, 2e9, 18), EMSetup(losses=False))
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    lines = {}
    net, _ = simulate(d, lay, pl, tmp_path, progress=lambda *a: None, port_lines=lines)
    power = np.abs(net.s[:, 0, 0]) ** 2 + np.abs(net.s[:, 1, 0]) ** 2
    inband = net.f < 1.7e9                                    # fast mode truncates near f_stop
    assert np.median(abs(power - 1)) < 0.03 and np.all(abs(power[inband] - 1) < 0.06)   # was ~0.1 before
    z = float(np.median(np.real(lines[2][0])))
    assert 85 < z < 105
    gmax = (z ** 2 - 50 ** 2) / (z ** 2 + 50 ** 2)          # peak |S11| of a mismatched lossless line
    assert np.abs(net.s[:, 0, 0]).max() == pytest.approx(gmax, abs=0.05)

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
    assert z0 == pytest.approx(50.4, rel=0.03)
    cn, _ = circuit(d)
    k = np.argmin(abs(net.f - 1e9))
    assert abs(np.angle(net.s[k, 1, 0] / cn.s[k, 1, 0], deg=True)) < 3
    assert net.s_db[k, 0, 0] < -20

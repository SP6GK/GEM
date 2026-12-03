"""Via at a line end (M13): EM-characterised inductance table, circuit model, EM mesh rule, extraction."""
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.circuit import hammerstad as hm
from gem.circuit import models as cm
from gem.circuit import via_table as vt
from gem.circuit.engine import simulate
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep

warnings.simplefilter("ignore")
H = 1.6e-3
ROOT = Path(__file__).resolve().parents[1]


def test_table_nodes_and_clamping():
    for i, u in enumerate(vt.U):
        for j, dh in enumerate(vt.DH):
            k, notes = hm.via_factors(u * H, dh * H, H)
            assert k == pytest.approx(math.exp(vt.LN_K[i][j]), rel=1e-9) and not notes
    k, notes = hm.via_factors(10 * H, 0.25 * H, H)
    assert k == pytest.approx(math.exp(vt.LN_K[-1][1])) and "clamped" in notes[0]
    # wider lines crowd more current into the via: more inductance than Goldfarb-Pucel
    ks = [hm.via_factors(u * H, 0.25 * H, H)[0] for u in vt.U]
    assert ks == sorted(ks) and ks[-1] > 1.5
    assert hm.via_factors(None, 0.25 * H, H)[0] == pytest.approx(hm.via_factors(0.5 * H, 0.25 * H, H)[0])


def _via_design(model):
    w, d = 3.0e-3, 0.6e-3
    sub = Substrate("SUB1", 4.4, H, 0.0, 0.0, 1e12)
    els = [Element("TL1", "MLIN", {"W": w, "L": 10e-3}, {"1": "a", "2": "b"}, "SUB1"),
           Element("VIA1", "MVIA", {"D": d, "Pad": 2 * d}, {"1": "b"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("VIA1", "1")])}
    return Design("v", {"SUB1": sub}, els, nets, [Port(1, "P1", 50.0, "a")], Sweep(0.5e9, 2.5e9, 5, model), EMSetup())


@pytest.mark.parametrize("model", ["hammerstad", "ideal"])
def test_mvia_uses_the_attached_line_width(model):
    d = _via_design(model)
    net, notes = simulate(d)
    sub = d.substrates["SUB1"]
    lv = cm.via_inductance(H, 0.6e-3)
    if model == "hammerstad":
        lv *= hm.via_factors(3.0e-3, 0.6e-3, H)[0]
    via = cm.one_port(net.frequency, 2j * np.pi * net.f * lv, "v")
    ref = cm.mline(net.frequency, 3.0e-3, 10e-3, sub, "l") ** via
    assert np.max(np.abs(net.s[:, 0, 0] - ref.s[:, 0, 0])) < 1e-9


def test_em_via_mesh_rule():
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = _via_design("hammerstad")
    d.em_setup = EMSetup(via_cells=4)
    d.elements[1].params["Pad"] = 3.0e-3                 # pad as wide as the line
    lay, _ = place(d)
    pl, _ = plan(d, lay)
    v = lay.vias[0]
    xs = pl.lines["y"] - v.y * 1e3                       # across the line
    drill = xs[np.abs(xs) <= 0.3 + 1e-6]
    assert len(drill) == 5 and np.allclose(drill, -drill[::-1])        # 4 uniform cells, symmetric
    out = xs[(np.abs(xs) > 0.3 + 1e-6) & (np.abs(xs) < 1.5 - 1e-6)]
    assert len(out) <= 6
    assert np.min(np.abs(np.abs(xs) - 1.5)) > 1e-3       # no line on the strip edge (thirds rule)


def test_extraction_recovers_a_known_inductance():
    sys.path.insert(0, str(ROOT / "tools"))
    import via_sweep as V
    f = np.linspace(0.1e9, 3e9, 59)
    z, eeff, lv, shift = 50.3, 3.3, 480e-12, 15e-3
    beta = 2 * np.pi * f * math.sqrt(eeff) / 299_792_458.0
    zv = 2j * np.pi * f * lv
    g = (zv - z) / (zv + z) * np.exp(-2j * beta * (shift + V.LF))
    v, i = 1 + g, (1 - g) / z
    ref = (f, np.full(len(f), z, dtype=complex), 1j * beta)
    lm, slope, n = V.extract((f, v, i, shift), ref)
    assert lm == pytest.approx(lv, rel=1e-6) and abs(slope) < 1e-6 and n > 30

"""Lumped R/L/C with SMD footprints: parameters, geometry, circuit model, layout, EM (M7)."""
import math
import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.checks import check_design
from gem.circuit import lumped as lm
from gem.circuit.engine import simulate
from gem.design import Substrate
from gem.elements import REGISTRY
from gem.elements.lumped import package_from_footprint
from gem.kicad import parse_netlist
from gem.layout.placer import place
from netlist_util import SUB, make_netlist

warnings.filterwarnings("ignore")
MM = 1e-3
FR4 = Substrate("SUB1", er=4.4, h=1.6e-3, t=35e-6, tand=0.02, cond=5.8e7)
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def series(part, value, fields=None, line="W=0.95mm, L=10mm", sweep="Start=10MHz, Stop=3GHz, Points=31"):
    comps = [SUB, ("SIM1", "SP", sweep), ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"),
             ("TL1", "MLIN", line), ("X1", part, value, fields or {}), ("TL2", "MLIN", line)]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("X1", "1")],
            "c": [("X1", "2"), ("TL2", "1")], "d": [("TL2", "2"), ("P2", "1")]}
    d, diags = parse_netlist(make_netlist(comps, nets), name="t")
    return d, diags + check_design(d)


def test_package_from_kicad_footprint():
    assert package_from_footprint("Resistor_SMD:R_0603_1608Metric") == "0603"
    assert package_from_footprint("Capacitor_SMD:C_0805_2012Metric_Pad1.18x1.45mm_HandSolder") == "0805"
    assert package_from_footprint("Inductor_SMD:L_1206_3216Metric") == "1206"
    assert package_from_footprint("Connector:Foo") is None
    d, _ = series("Device:C", "1p", {"Footprint": "Capacitor_SMD:C_0805_2012Metric"})
    assert d.element("X1").params["Pkg"] == "0805" and d.element("X1").subst == "SUB1"


def test_footprint_geometry_0603_resistor():
    p = REGISTRY["R"].resolve_params({"_value": "100"})
    g = REGISTRY["R"].geometry(p)
    # KiCad R_0603_1608Metric: pads 0.8 x 0.95 mm at +-0.825 mm -> gap 0.85 mm
    assert g.polygons[0].bounds == pytest.approx((0, -0.475 * MM, 0.8 * MM, 0.475 * MM))
    assert g.polygons[1].bounds == pytest.approx((1.65 * MM, -0.475 * MM, 2.45 * MM, 0.475 * MM))
    assert (g.pins["2"].x, g.pins["2"].width) == pytest.approx((2.45 * MM, 0.95 * MM))
    (body,) = g.lumped
    assert body.box.bounds == pytest.approx((0.8 * MM, -0.4 * MM, 1.65 * MM, 0.4 * MM))   # 0603 body 0.8 mm
    assert (body.R, body.L, body.C) == (100.0, None, None)
    wide = REGISTRY["C"].resolve_params({"_value": "1p", "W": "3.02mm", "Ls": "0.4n"})
    g = REGISTRY["C"].geometry(wide)
    assert g.pins["1"].width == pytest.approx(3.02 * MM) and g.lumped[0].L == pytest.approx(0.4e-9)


def test_ideal_without_package_and_low_frequency_limit():
    d, diags = series("Device:R", "100", {"Pkg": "none"})
    assert any("circuit-only" in str(x) for x in diags)
    d.sweep.points = 3
    net, _ = simulate(d, model="hammerstad")
    d2, _ = series("Device:R", "100")                              # 0603 pads
    net2, _ = simulate(d2, model="hammerstad")
    # 10 MHz: lines and pads are electrically short -> series 100 ohm in a 50 ohm system
    assert abs(net.s[0, 1, 0]) == pytest.approx(100 / 200, abs=0.01)
    assert abs(net2.s[0, 1, 0]) == pytest.approx(100 / 200, abs=0.01)


def test_footprint_model_pads_and_gap_capacitance():
    f = rf.Frequency(1, 3, 3, unit="GHz")
    z = lm.series_impedance(f, C=0.5e-12)
    with_gap = lm.footprint(f, z, 0.95e-3, 0.9e-3, 0.65e-3, FR4, "c", gap_model=True)
    no_gap = lm.footprint(f, z, 0.95e-3, 0.9e-3, 0.65e-3, FR4, "c", gap_model=False)
    assert (abs(with_gap.s[:, 1, 0]) > abs(no_gap.s[:, 1, 0])).all()   # pad gap adds series capacitance
    assert lm.series_impedance(f, R=10, L=1e-9)[0] == pytest.approx(10 + 2j * math.pi * 1e9 * 1e-9)


def test_layout_places_pads_in_line():
    d, _ = series("Device:R", "100")
    lay, diags = place(d)
    assert lay is not None and [x for x in diags if x.level != "info"] == []
    r = next(pe for pe in lay.elements if pe.ref == "X1")
    assert (r.geom.pins["1"].x, r.geom.pins["2"].x) == pytest.approx((10 * MM, 12.45 * MM))
    assert lay.ports[1].frame.x == pytest.approx(22.45 * MM)
    assert len(lay.copper.geoms) == 2                          # the gap separates the two sides


def test_layout_errors_for_ground_pin_and_three_way_node():
    comps = [SUB, ("P1", "PORT", "Num=1"), ("TL1", "MLIN", "W=1mm, L=10mm"), ("R1", "Device:R", "50")]
    d, diags = parse_netlist(make_netlist(comps, {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("R1", "1")],
                                                  "GND": [("R1", "2")]}), name="t")
    diags += check_design(d)
    assert not [x for x in diags if x.level == "error"]          # fine for circuit simulation
    assert any("through MVIA" in str(x) and x.level == "warning" for x in diags)
    lay, ld = place(d)
    assert lay is None and any("ground" in str(x) for x in ld)
    comps = [SUB, ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("TL1", "MLIN", "W=1mm, L=10mm"),
             ("TL2", "MLIN", "W=1mm, L=10mm"), ("R1", "Device:R", "50"), ("TL3", "MLIN", "W=1mm, L=5mm")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("TL2", "1"), ("R1", "1")],
            "c": [("TL2", "2"), ("P2", "1")], "e": [("R1", "2"), ("TL3", "1")]}
    d, _ = parse_netlist(make_netlist(comps, nets), name="t")
    assert any("MTEE branch" in str(x) for x in check_design(d))
    lay, ld = place(d)
    assert lay is None and any("MTEE/MCROSS" in str(x) for x in ld)


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
def test_v12_wilkinson_layout_closes_through_resistor():
    from gem.kicad import load_schematic
    d, _ = load_schematic(EXAMPLES / "V12_wilkinson" / "V12_wilkinson.kicad_sch")
    lay, diags = place(d)
    assert lay is not None and [x for x in diags if x.level != "info"] == []
    ports = {p.number: (p.frame.x / MM, p.frame.y / MM) for p in lay.ports}
    assert ports[2][1] == pytest.approx(-ports[3][1]) and ports[2][0] == pytest.approx(ports[3][0])
    r = next(pe for pe in lay.elements if pe.ref == "R1")
    assert r.geom.pins["1"].y == pytest.approx(-r.geom.pins["2"].y)   # resistor centred on the symmetry axis
    assert abs(r.geom.lumped[0].axis[1]) == pytest.approx(1)          # current along y


def test_em_series_resistor_smoke(tmp_path):
    """openEMS lumped element between two pads (fast mode): ~ -6 dB for 100 ohm in 50 ohm."""
    pytest.importorskip("openEMS")
    from gem.em.openems import plan, simulate as em_sim
    d, _ = series("Device:R", "100", {"W": "3.02mm"}, line="W=3.02mm, L=10mm",
                  sweep="Start=100MHz, Stop=1GHz, Points=10")
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    assert pl is not None, diags
    net, _ = em_sim(d, lay, pl, tmp_path, progress=lambda *a: None)
    assert net.s_db[2, 1, 0] == pytest.approx(-6.0, abs=0.6)

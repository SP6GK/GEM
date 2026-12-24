"""Grounded CPW (M20, spec §6.8): solver vs conformal mapping, geometry and fence, placement, circuit,
EM plan, footprint, a fast EM line."""
from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from scipy.special import ellipk

from gem.circuit import cross2d as X
from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
from gem.elements import REGISTRY
from gem.elements.cpw import default_g, strips
from gem.stackup import Stackup

FR4 = Substrate("SUB1", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7)


def _conformal_cpwg(w, s, h, er):
    """Zero-thickness CPWG with wide side grounds (conformal mapping)."""
    def k_(k):
        return ellipk(k * k)
    k = w / (w + 2 * s)
    kp = math.sqrt(1 - k * k)
    k3 = math.tanh(math.pi * w / (4 * h)) / math.tanh(math.pi * (w + 2 * s) / (4 * h))
    k3p = math.sqrt(1 - k3 * k3)
    a, b = k_(kp) / k_(k), k_(k3) / k_(k3p)
    ee = (1 + er * a * b) / (1 + a * b)
    return 60 * math.pi / math.sqrt(ee) / (k_(k) / k_(kp) + b), ee


@pytest.mark.parametrize("w,s,h", [(1.5e-3, 0.3e-3, 1.6e-3), (0.5e-3, 0.15e-3, 0.5e-3)])
def test_solver_matches_conformal_cpwg(w, s, h):
    stk = Stackup([h], [4.4], [0.0], t=0.0, planes=[2])
    c, c0 = X.capacitance(stk, strips(w, s, 20 * (w + 2 * s)))
    z = 1 / (X.C0 * math.sqrt(c[0, 0].real * c0[0, 0]))
    zc, ec = _conformal_cpwg(w, s, h, 4.4)
    assert z == pytest.approx(zc, rel=4e-3) and c[0, 0].real / c0[0, 0] == pytest.approx(ec, rel=1e-3)


def test_outer_copper_sits_on_the_laminate():
    """Thick top copper is beside air, not dielectric: microstrip with T matches Hammerstad-Jensen."""
    import skrf as rf
    from gem.circuit.models import mline_media
    stk = Stackup([0.2e-3], [4.4], [0], t=35e-6, planes=[2])
    z, e, _ = X.single(stk, 1, 0.3e-3)
    m = mline_media(rf.Frequency(1e8, 1e8, 1, unit="Hz"), 0.3e-3, Substrate("s", 4.4, 0.2e-3, 35e-6, 0, 5.8e7),
                    lossy=False)
    assert z == pytest.approx(float(np.real(m.z0)[0]), rel=3e-3)
    assert e == pytest.approx(float(np.real(m.ep_reff_f)[0]), rel=3e-3)


def _design(parts, sub=FR4, stop=6e9):
    els, nets = [], {}
    for ref, t, p, pins in parts:
        cls = REGISTRY[t]
        el = Element(ref, t, cls.resolve_params(p), dict(zip(cls.pins, pins)), "SUB1")
        els.append(el)
        for pin, n in el.pins.items():
            if n:
                nets.setdefault(n, []).append((ref, pin))
    nets["a"].append(("P1", "1"))
    nets["z"].append(("P2", "1"))
    return Design("t", {"SUB1": sub}, els, {n: Net(n, v) for n, v in nets.items()},
                  [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "z")], Sweep(0.1e9, stop, 60), EMSetup(excite="1"))


def test_geometry_defaults_and_fence():
    d = _design([("CW1", "CPWLIN", {"W": "1.5mm", "S": "0.3mm", "L": "20mm"}, ("a", "z"))])
    cls = REGISTRY["CPWLIN"]
    p = cls.layout_params(d.elements[0].params, d, "SUB1")
    assert p["G"] == pytest.approx(default_g(1.5e-3, 0.3e-3, 1.6e-3))          # max(2(W+2S), 2H) = 4.2 mm
    lam = 299792458 / 6e9 / math.sqrt(2.7)
    assert p["Pitch"] == pytest.approx(min(max(lam / 20, 1e-3), 2e-3))
    g = cls.geometry(p)
    assert len(g.polygons) == 3 and g.ground_polys == [1, 2]
    assert g.pins["1"].kind == "cpw" and g.pins["1"].gap == pytest.approx(0.3e-3)
    n_row = int(math.floor(20e-3 / p["Pitch"] + 0.5))
    assert len(g.vias) == 2 * n_row and all(v.fence for v in g.vias)
    ys = sorted({round(v.y * 1e3, 6) for v in g.vias})
    assert ys == pytest.approx([-(0.75 + 0.3 + 0.5), 0.75 + 0.3 + 0.5])     # FE from the slot edge


def test_chain_with_curve_tee_open_places_cleanly():
    from gem.layout.placer import place
    q = {"W": "1.5mm", "S": "0.3mm"}
    d = _design([("CW1", "CPWLIN", {**q, "L": "10mm"}, ("a", "b")),
                 ("CW2", "CPWCURVE", {**q, "Angle": "90", "Radius": "5mm"}, ("b", "c")),
                 ("CW3", "CPWTEE", {"W1": "1.5mm", "W2": "1.5mm", "W3": "1.5mm", "S": "0.3mm"}, ("c", "z", "e")),
                 ("CW4", "CPWLIN", {**q, "L": "8mm"}, ("e", "f")),
                 ("CW5", "CPWOPEN", q, ("f",))])
    lay, diags = place(d)
    assert lay is not None and not [x for x in diags if x.level in ("warning", "error")]
    assert len(lay.vias) > 20


def test_cpwlin_circuit_is_the_solver_line(monkeypatch):
    import skrf as rf
    from pathlib import Path
    from gem.circuit.engine import CircuitContext
    from gem.elements.cpw import line_zg
    p = REGISTRY["CPWLIN"].resolve_params({"W": "1.5mm", "S": "0.3131mm", "L": "30mm"})
    f = rf.Frequency(1e9, 3e9, 3, unit="Hz")
    z0, g = line_zg(f, FR4, 1.5e-3, 0.3131e-3, default_g(1.5e-3, 0.3131e-3, 1.6e-3), lossy=False)
    assert np.real(z0[0]) == pytest.approx(50.0, rel=2e-3)
    n = REGISTRY["CPWLIN"].circuit(p, FR4, f, CircuitContext("CW1", Path("."), model="ideal"))
    assert abs(n.s[0, 0, 0]) < 0.01 and abs(n.s[0, 1, 0]) == pytest.approx(1.0, abs=1e-6)
    ctx = CircuitContext("O", Path("."))
    cls = REGISTRY["CPWOPEN"]
    q = cls.resolve_params({"W": "1.5mm", "S": "0.3mm"})
    with_table = cls.circuit(q, FR4, f, ctx)
    assert not ctx.notes                                  # inside the EM-characterised range (spec §9.5)
    monkeypatch.setattr("gem.circuit.disc.lookup", lambda *a: (None, None))
    estimate = cls.circuit(q, FR4, f, ctx)
    assert "estimate" in ctx.notes[0]
    assert abs(with_table.s - estimate.s).max() > 1e-4


def test_cpw_table_is_complete_and_smooth():
    from gem.circuit.cpw_table import TABLE
    from gem.circuit.disc import lookup
    assert set(TABLE) == {"open", "short", "gap", "step", "curve", "tee"}
    assert lookup("cpw", "open", 1.0, 0.3)[0] == pytest.approx(TABLE["open"]["data"][1][1])
    gap = np.array(TABLE["gap"]["data"])
    assert np.all(np.diff(gap[..., 1], axis=2) < 0) and np.all(np.diff(gap[..., 0], axis=2) > 0)
    assert np.all(np.diff(gap[..., 1], axis=0) > 0) and np.all(np.diff(gap[..., 1], axis=1) > 0)
    assert "outside" in lookup("cpw", "open", 5.0, 0.3)[1]


def test_em_plan_cpw_ports_thick_and_fence_lines():
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = _design([("CW1", "CPWLIN", {"W": "1.5mm", "S": "0.3mm", "L": "10mm"}, ("a", "z"))])
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    assert pl is not None and [p.kind for p in pl.ports] == ["cpw", "cpw"] and pl.thick
    assert any("thickness" in str(x) for x in diags)
    v = lay.vias[0]
    assert np.min(np.abs(pl.lines["x"] - v.x * 1e3)) < 0.15                     # a mesh line inside each post


def test_cpw_footprint(tmp_path):
    from gem.layout.kicad_fp import export_kicad
    from gem.layout.placer import place
    d = _design([("CW1", "CPWLIN", {"W": "1.5mm", "S": "0.3mm", "L": "10mm"}, ("a", "z"))])
    lay, _ = place(d)
    res = export_kicad(lay, d, tmp_path / "fp")
    nums = [p.number for p in res.pads]
    assert nums.count("GND") == len(lay.vias) and {"1", "2"} <= set(nums)
    assert ["GND"] in res.net_ties and ["1", "2"] in res.net_ties


def test_cpwg_em_fast_line(tmp_path):
    """Fast EM of a 50 ohm CPWG on FR4: passive port-line Z0 and S21 phase near the solver."""
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    d = _design([("CW1", "CPWLIN", {"W": "1.5mm", "S": "0.3131mm", "L": "20mm"}, ("a", "z"))])
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    lines: dict = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, _ = simulate(d, lay, pl, tmp_path / "em", progress=lambda m: None, port_lines=lines)
    k = int(np.argmin(np.abs(net.f - 3e9)))
    assert np.real(lines[2][0][k]) == pytest.approx(50.0, rel=0.06)
    ph = -np.unwrap(np.angle(net.s[:, 1, 0]))[k]
    assert ph == pytest.approx(2 * np.pi * 3e9 / X.C0 * math.sqrt(2.711) * 20e-3, rel=0.04)   # coarse mesh: +3.1 %; 1.9 / 1.7 / 1.2 % at refine 1 / 1.4 / 2


def _step(w1, w2, s="0.3mm", **kw):
    q = {"S": s, "L": "10mm"}
    return _design([("CW1", "CPWLIN", {**q, "W": w1}, ("a", "b")),
                    ("CW2", "CPWSTEP", {"W1": w1, "S1": s, "W2": w2, "S2": s, **kw}, ("b", "c")),
                    ("CW3", "CPWLIN", {**q, "W": w2}, ("c", "z"))])


@pytest.mark.parametrize("w1,w2", [("0.4mm", "2mm"), ("2mm", "0.4mm"), ("0.4mm", "1mm"), ("1mm", "1.2mm")])
def test_step_ground_pulled_back(w1, w2):
    """The narrow side's ground stops one slot width before the wide strip, which would otherwise run into it."""
    from gem.layout.placer import place
    d = _step(w1, w2)
    lay, diags = place(d)
    assert lay is not None and not [x for x in diags if x.level in ("warning", "error")]
    parts = list(lay.copper.geoms)
    assert len(parts) == 3                                     # strip and two side grounds
    assert min(a.distance(b) for i, a in enumerate(parts) for b in parts[i + 1:]) > 0.299e-3
    st = next(pe for pe in lay.elements if pe.ref == "CW2").geom
    assert abs(st.pins["2"].x - st.pins["1"].x) == pytest.approx(0.3e-3)


def test_step_without_width_change_has_no_length():
    cls = REGISTRY["CPWSTEP"]
    g = cls.geometry(cls.resolve_params({"W1": "1mm", "S1": "0.2mm", "W2": "1mm", "S2": "0.4mm"}))
    assert not g.polygons and g.pins["2"].x == 0


def test_step_grounds_must_meet():
    from gem.layout.placer import place
    _, diags = place(_step("0.4mm", "4mm", G="1mm"))
    assert any(x.level == "error" and x.ref == "CW2" and "G=" in x.message for x in diags)


@pytest.mark.parametrize("w2", ["2mm", "1mm"])                 # overlap, and corners 2 nm apart
def test_strip_into_ground_is_an_error(w2):
    from gem.layout.placer import place
    q = {"S": "0.3mm", "L": "10mm"}
    _, diags = place(_design([("CW1", "CPWLIN", {**q, "W": "0.4mm"}, ("a", "b")),
                              ("CW2", "CPWLIN", {**q, "W": w2}, ("b", "z"))]))
    assert any(x.level == "error" and "shorted to the ground copper" in x.message for x in diags)


def test_mesh_cell_guard():
    from gem.em.openems import check_cells
    assert not check_cells({"x": np.array([0, 0.01, 0.03])})
    assert "almost touch" in check_cells({"x": np.array([0, 1.0, 1.000002])})[0].message

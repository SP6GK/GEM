"""Stackup, 2D cross-section solver, stripline elements, layers, stackup EM (M19, spec §5.2, §6.7, §8.9, §9.3)."""
from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from gem.build import build_substrate
from gem.circuit import cross2d as X
from gem.design import Design, Element, EMSetup, Net, Port, Sweep
from gem.elements import REGISTRY
from gem.stackup import Stackup, StackupError, from_kicad_pcb

STK6 = {"H": "0.2mm/0.5mm/0.2mm/0.5mm/0.2mm", "Er": "4.4", "TanD": "0.02", "Gnd": "L2/L5"}


def sub6():
    return build_substrate("SUB1", "STACKUP", REGISTRY["STACKUP"].resolve_params(STK6), None)


# ---- stackup ------------------------------------------------------------------------------------

def test_stackup_parameters_names_and_heights():
    s = sub6()
    stk = s.stackup
    assert stk.n == 6 and stk.planes == [2, 5]
    assert stk.index("In2.Cu") == 3 and stk.index("B.Cu") == 6 and stk.index("top") == 1
    assert stk.z(6) == 0 and stk.z(5) == pytest.approx(0.2e-3 + 35e-6)       # centres H + T apart
    assert stk.kind_of(3) == "stripline" and stk.kind_of(1) == "microstrip" and stk.kind_of(6) == "microstrip"
    assert s.h == pytest.approx(0.2e-3) and s.er == pytest.approx(4.4)     # L1 as microstrip for M* elements
    with pytest.raises(Exception, match="dielectrics"):
        REGISTRY["STACKUP"].resolve_params({"H": "0.2mm/0.5mm", "Er": "4.4/4.5/4.6"})
    with pytest.raises(StackupError, match="unknown layer"):
        stk.index("L9x")


def test_stackup_from_kicad_board(tmp_path):
    pcb = tmp_path / "b.kicad_pcb"
    pcb.write_text("""(kicad_pcb (version 20240108) (setup (stackup
      (layer "F.SilkS" (type "Top Silk Screen"))
      (layer "F.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 1" (type "prepreg") (thickness 0.1) (material "FR4") (epsilon_r 4.1) (loss_tangent 0.02))
      (layer "In1.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 2" (type "core") (thickness 1.2) (material "FR4") (epsilon_r 4.5) (loss_tangent 0.02))
      (layer "In2.Cu" (type "copper") (thickness 0.035))
      (layer "dielectric 3" (type "prepreg") (thickness 0.05) (epsilon_r 4.1) (loss_tangent 0.02))
      (layer "dielectric 4" (type "prepreg") (thickness 0.05) (epsilon_r 4.3) (loss_tangent 0.03))
      (layer "B.Cu" (type "copper") (thickness 0.035)))))""")
    stk = from_kicad_pcb(pcb)
    assert stk.n == 4 and stk.h == pytest.approx([0.1e-3, 1.2e-3, 0.1e-3])
    assert stk.er == pytest.approx([4.1, 4.5, 4.2]) and stk.tand[2] == pytest.approx(0.025)
    s = build_substrate("S", "STACKUP", REGISTRY["STACKUP"].resolve_params({"File": "b.kicad_pcb", "Gnd": "L2/L3"}),
                        tmp_path)
    assert s.stackup.planes == [2, 3] and s.stackup.h[1] == pytest.approx(1.2e-3)


# ---- 2D solver ----------------------------------------------------------------------------------

@pytest.mark.parametrize("w_b", [0.1, 0.5, 3.0])
def test_solver_matches_exact_stripline(w_b):
    b = 1e-3
    stk = Stackup([b / 2, b / 2], [4.4, 4.4], [0.02, 0.02], t=0.0, planes=[1, 3])
    z, ee, td = X.single(stk, 2, w_b * b)
    assert z == pytest.approx(X.stripline_z0_exact(w_b * b, b, 4.4), rel=3e-3)
    assert ee == pytest.approx(4.4, rel=1e-9) and td == pytest.approx(0.02, rel=1e-6)


def test_solver_matches_exact_coupled_stripline():
    b, w, s = 1e-3, 0.4e-3, 0.1e-3
    stk = Stackup([b / 2, b / 2], [4.4, 4.4], [0, 0], t=0.0, planes=[1, 3])
    c, c0 = X.capacitance(stk, [X.Strip(2, -s / 2 - w, -s / 2), X.Strip(2, s / 2, s / 2 + w)])
    c = c.real
    ze = 1 / (X.C0 * math.sqrt((c[0, 0] + c[0, 1]) * (c0[0, 0] + c0[0, 1])))
    zo = 1 / (X.C0 * math.sqrt((c[0, 0] - c[0, 1]) * (c0[0, 0] - c0[0, 1])))
    exe, exo = X.coupled_stripline_exact(w, s, b, 4.4)
    assert ze == pytest.approx(exe, rel=3e-3) and zo == pytest.approx(exo, rel=3e-3)


def test_solver_microstrip_and_conductor_loss():
    from gem.circuit.models import hj_single
    stk = Stackup([1.6e-3], [4.4], [0.0], t=0.0, planes=[2])
    z, ee, _ = X.single(stk, 1, 3.02e-3)
    zh, eh = hj_single(3.02e-3 / 1.6e-3, 4.4)
    assert z == pytest.approx(zh, rel=4e-3) and ee == pytest.approx(eh, rel=1e-3)
    # stripline conductor loss vs Pozar's formula (T 35 um)
    t = 35e-6
    stk = Stackup([0.5e-3, 0.5e-3], [4.4, 4.4], [0, 0], t=t, planes=[1, 3])
    w = 0.35e-3
    z0 = X.single(stk, 2, w)[0]
    r = X.conductor_r(stk, [X.Strip(2, -w / 2, w / 2)], np.array([1e9]))[0, 0, 0]
    rs = math.sqrt(math.pi * 1e9 * X.MU0 / 5.8e7)
    bb = 1.0e-3 + t
    a = 1 + 2 * w / (bb - t) + (bb + t) / (bb - t) / math.pi * math.log((2 * bb - t) / t)
    pozar = 2.7e-3 * rs * 4.4 * z0 / (30 * math.pi * (bb - t)) * a
    assert r / (2 * z0) == pytest.approx(pozar, rel=0.06)


def test_width_synthesis():
    stk = sub6().stackup
    w = X.width_for(stk, 3, 50.0)
    assert X.single(stk, 3, w)[0] == pytest.approx(50.0, rel=1e-4)


# ---- elements, placement, circuit -----------------------------------------------------------------

def _chain_design(parts, ports=(1, 2), stop=6e9):
    """parts: [(ref, type, params, (net_in, net_out|None))]"""
    els, nets = [], {}
    for ref, t, p, pins in parts:
        cls = REGISTRY[t]
        el = Element(ref, t, cls.resolve_params(p), dict(zip(cls.pins, pins)), "SUB1")
        els.append(el)
        for pin, n in el.pins.items():
            if n:
                nets.setdefault(n, []).append((ref, pin))
    pl = []
    for k, n in zip(ports, ("a", "z")):
        nets[n].append((f"P{k}", "1"))
        pl.append(Port(k, f"P{k}", 50.0, n))
    return Design("t", {"SUB1": sub6()}, els, {n: Net(n, v) for n, v in nets.items()}, pl,
                  Sweep(0.1e9, stop, 60), EMSetup(excite="1"))


def test_layers_in_placement_and_layer_rules():
    from gem.layout.placer import place
    d = _chain_design([("TL1", "MLIN", {"W": "0.34mm", "L": "5mm"}, ("a", "b")),
                       ("V1", "SVIA", {"D": "0.3mm", "From": "L1", "To": "L3"}, ("b", "c")),
                       ("TL2", "SLIN", {"W": "0.49mm", "L": "10mm", "Layer": "In2.Cu"}, ("c", "z"))])
    lay, diags = place(d)
    assert lay is not None, diags
    assert sorted(lay.layers) == [1, 3] and lay.ports[1].frame.layer == 3
    assert len(lay.layer_vias) == 1 and (lay.layer_vias[0].a, lay.layer_vias[0].b) == (1, 3)
    d = _chain_design([("TL1", "MLIN", {"W": "0.34mm", "L": "5mm"}, ("a", "b")),
                       ("TL2", "SLIN", {"W": "0.49mm", "L": "10mm", "Layer": "L3"}, ("b", "z"))])
    lay, diags = place(d)
    assert lay is None and "different layers" in str(diags[0])
    d = _chain_design([("TL1", "SLIN", {"W": "0.4mm", "L": "5mm", "Layer": "L2"}, ("a", "z"))])
    lay, diags = place(d)
    assert lay is None and "ground plane" in str(diags[0])


def test_stripline_elements_through_the_engine():
    from gem.circuit.engine import simulate
    w = X.width_for(sub6().stackup, 3, 50.0)
    d = _chain_design([("TL1", "SLIN", {"W": f"{w * 1e3}mm", "L": "10mm", "Layer": "L3"}, ("a", "b")),
                       ("TE1", "STEE", {"W1": f"{w * 1e3}mm", "W2": f"{w * 1e3}mm", "W3": f"{w * 1e3}mm",
                                        "Layer": "L3"}, ("b", "z", "s")),
                       ("TL3", "SLIN", {"W": f"{w * 1e3}mm", "L": "11.7mm", "Layer": "L3"}, ("s", "o")),
                       ("OP1", "SOPEN", {"W": f"{w * 1e3}mm", "Layer": "L3"}, ("o",))])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, diags = simulate(d)
    assert net is not None
    k = int(np.argmin(np.abs(net.s[:, 1, 0])))
    assert net.f[k] == pytest.approx(3.0e9, rel=0.05)              # lambda/4 stub notch near 3 GHz
    assert not any("estimate" in str(x) for x in diags)           # EM-characterised (spec §9.5)


def test_discontinuities_without_table_say_estimate(monkeypatch):
    from pathlib import Path
    import skrf as rf
    from gem.circuit import disc
    from gem.circuit.engine import CircuitContext
    monkeypatch.setattr(disc, "lookup", lambda *a: (None, None))
    ctx = CircuitContext("X", Path("."), model="hammerstad")
    p = REGISTRY["STEE"].resolve_params({"W1": "0.3mm", "W2": "0.3mm", "W3": "0.3mm", "Layer": "L3"})
    REGISTRY["STEE"].circuit(p, sub6(), rf.Frequency(1e9, 2e9, 3, unit="Hz"), ctx)
    assert any("estimate" in str(x) for x in ctx.notes)


def test_junction_node():
    """Without C the node conserves current; with C and mutual inductance it stays reciprocal and lossless; the
    corner path of a cross is electrically shorter than the straight one."""
    import skrf as rf
    from gem.circuit.disc import lookup, node_y
    f = np.array([1e9, 5e9])
    assert np.abs(node_y(f, 3, 0.0, 1e-11).sum(1)).max() < 1e-6 * np.abs(node_y(f, 3, 0.0, 1e-11)).max()
    s = rf.network.y2s(node_y(f, 4, 50e-15, 30e-12), 50.0)
    assert np.allclose(s, s.transpose(0, 2, 1), atol=1e-6)
    assert np.allclose(np.einsum("fij,fik->fjk", s.conj(), s), np.eye(4), atol=1e-6)
    assert np.angle(s[1, 1, 0]) > np.angle(s[1, 2, 0])
    q, note = lookup("sl", "tee", 0.25, 0.5, 0.5)
    r, _ = lookup("sl", "tee", 0.5, 0.25, 0.5)
    assert note is None and q[:2] == pytest.approx(r[1::-1]) and q[2:] == pytest.approx(r[2:]) and q[4] >= 0
    assert lookup("sl", "tee", 0.02, 0.5, 0.5)[1]                    # clamped: says so


def test_broadside_coupling_between_layers():
    """SXCLIN between L3 and L4 (mirror-symmetric pair): a quarter-wave section couples strongly;
    power conserved without losses."""
    from gem.circuit.engine import CircuitContext
    import skrf as rf
    from pathlib import Path
    p = REGISTRY["SXCLIN"].resolve_params({"WA": "0.3mm", "WB": "0.3mm", "L": "17.9mm", "LayerA": "L3",
                                           "LayerB": "L4", "Offset": "0.4mm"})
    f = rf.Frequency(1.9e9, 2.1e9, 3, unit="Hz")
    n = REGISTRY["SXCLIN"].circuit(p, sub6(), f, CircuitContext("X", Path("."), model="ideal"))
    s = n.s[1]
    assert np.sum(np.abs(s[:, 0]) ** 2) == pytest.approx(1.0, abs=1e-6)
    assert abs(s[3, 0]) > 0.3                                       # coupled port (4) gets real power


def test_footprint_layers_and_via_pads(tmp_path):
    from gem.layout.kicad_fp import export_kicad
    from gem.layout.placer import place
    d = _chain_design([("TL1", "MLIN", {"W": "0.34mm", "L": "5mm"}, ("a", "b")),
                       ("V1", "SVIA", {"D": "0.3mm", "From": "L1", "To": "L6"}, ("b", "c")),
                       ("TL2", "SLIN", {"W": "0.34mm", "L": "10mm", "Layer": "B.Cu"}, ("c", "z"))])
    lay, _ = place(d)
    res = export_kicad(lay, d, tmp_path / "fp")
    text = res.footprint.read_text()
    assert '(layer "B.Cu")' in text and 'pad "V1" thru_hole' in text
    assert any(set(g) >= {"1", "2", "V1"} for g in res.net_ties)


# ---- EM -----------------------------------------------------------------------------------------

def test_stackup_em_plan():
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = _chain_design([("TL1", "SLIN", {"W": "0.49mm", "L": "10mm", "Layer": "L3"}, ("a", "z"))])
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    assert pl is not None and pl.stack, diags
    assert [p.kind for p in pl.ports] == ["sl", "sl"]               # planes above and below: stripline port
    zs, (h_up, h_dn), hp = pl.port_meta[1]
    assert h_up == pytest.approx(0.5175) and h_dn == pytest.approx(0.7525) and hp == pytest.approx(0.5175)
    assert pl.boundaries[4:] == ["PML_8", "PML_8"]
    z = pl.lines["z"]
    for k in (2, 3, 5):                                           # copper faces are mesh lines
        zc = sub6().stackup.z(k) * 1e3
        assert np.min(np.abs(z - (zc - 0.0175))) < 1e-6 and np.min(np.abs(z - (zc + 0.0175))) < 1e-6


def test_stackup_em_fast_line(tmp_path):
    """Fast EM of a 50 ohm SLIN on L3: port-line Z0 near the 2D solver (fast mesh 50.4 ohm) and the
    S21 phase of the TEM line (normal mesh: spec §8.9, V26)."""
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    stk = sub6().stackup
    w = X.width_for(stk, 3, 50.0)
    d = _chain_design([("TL1", "SLIN", {"W": f"{w * 1e3}mm", "L": "20mm", "Layer": "L3"}, ("a", "z"))])
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    lines: dict = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, diags = simulate(d, lay, pl, tmp_path / "em", progress=lambda m: None, port_lines=lines)
    f = net.f
    k = int(np.argmin(np.abs(f - 3e9)))
    zl, _ = lines[2]
    assert np.real(zl[k]) == pytest.approx(50.0, rel=0.03)
    # electrical length of the 20 mm line from the S21 phase (the passive port's own gamma estimate is
    # noisy on the fast mesh); TEM stripline: beta = k0 sqrt(4.4)
    ph = -np.unwrap(np.angle(net.s[:, 1, 0]))[k]
    assert ph == pytest.approx(2 * np.pi * f[k] / X.C0 * math.sqrt(4.4) * 20e-3, rel=0.02)

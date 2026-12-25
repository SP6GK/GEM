"""Antennas (M18, spec §6.6, §8.8, §16): elements, closed forms, far-field post-processing, open-board
EM planning, footprint export, wizard synthesis; one fast open-board EM run."""
from __future__ import annotations

import math
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
from gem.elements import REGISTRY
from gem.elements.antenna import dipole_z, patch_dl, patch_eeff, slot_g, strip_eeff
from gem.em import farfield as FF

C0 = 299_792_458.0
FR4 = Substrate("SUB1", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7)


def _design(els, nets, ports, em, sub=FR4, sweep=Sweep(1e9, 4e9, 31)):
    return Design("t", {"SUB1": sub}, els, nets, ports, sweep, em)


def dipole_design(em=None, sub=FR4, L=45e-3, port_net="a", extra=()):
    els = [Element("ANT1", "DIPOLE", {"L": L, "W": 2e-3, "Gap": 1e-3}, {"1": "a"}, "SUB1"), *extra]
    nodes = [("ANT1", "1"), ("P1", "1")] + [(e.ref, "1") for e in extra]
    return _design(els, {"a": Net("a", nodes)}, [Port(1, "P1", 50.0, port_net)],
                   em or EMSetup(ground="none", far_field="3GHz", ff_points=0), sub)


# ---- closed forms ---------------------------------------------------------------------

def test_patch_closed_form_matches_balanis_examples():
    """Balanis ex. 14.1 / 14.3 (er 2.2, h 1.588 mm, 10 GHz): W 1.186 cm, dL 0.081 cm, L 0.906 cm,
    G1 0.00157 S; edge resistance with mutual conductance 228 ohm. GEM uses the Hammerstad-Jensen
    eps_eff (1.984 vs the book's 1.972), so L is 0.4 % shorter."""
    sub = Substrate("s", 2.2, 1.588e-3, 0, 0, 5.8e7)
    w = C0 / (2 * 10e9) * math.sqrt(2 / 3.2)
    ee = patch_eeff(w, sub)
    dl = patch_dl(w, sub.h, ee)
    length = C0 / (2 * 10e9 * math.sqrt(ee)) - 2 * dl
    assert w == pytest.approx(1.186e-2, rel=2e-3)
    assert ee == pytest.approx(1.972, rel=0.01)
    assert dl == pytest.approx(0.081e-2, rel=0.01)
    assert length == pytest.approx(0.906e-2, rel=0.006)
    g1, g12 = slot_g(10e9, w, length)
    assert g1[0] == pytest.approx(0.00157, rel=0.01)
    assert 1 / (2 * (g1[0] + g12[0])) == pytest.approx(228, rel=0.01)


def test_dipole_induced_emf_textbook_values():
    """Half-wave thin dipole: Zin = 73 + j42.5 ohm (Balanis); resonance near 0.48 lambda."""
    lam = C0 / 1e9
    z = dipole_z(1e9, lam / 2, lam / 1000)[0]
    assert z.real == pytest.approx(73.1, abs=0.5) and z.imag == pytest.approx(42.5, abs=0.5)
    zr = dipole_z(1e9, 0.477 * lam, lam / 1000)[0]
    assert abs(zr.imag) < 5
    assert strip_eeff(2e-3, 1.6e-3, 1.0, 2.4e9)[0] == 1.0
    ee = strip_eeff(2e-3, 1.6e-3, 4.4, 2.18e9)[0]
    assert ee == pytest.approx(1.653, rel=0.02)          # openEMS: 50 mm strip on 1.6 mm FR4 (spec §16.3)


def test_patch_geometry_and_circuit():
    p = REGISTRY["PATCH"].resolve_params({"W": "38mm", "L": "29mm", "Wf": "3mm", "Inset": "8mm", "Gap": "1mm"})
    g = REGISTRY["PATCH"].geometry(p)
    pin = g.pins["1"]
    assert (pin.x, pin.y, pin.heading, pin.width) == (0, 0, math.pi, 3e-3)
    assert g.polygons[0].area == pytest.approx(38e-3 * 29e-3 - 2 * 8e-3 * 1e-3, rel=1e-9)
    with pytest.raises(Exception, match="Inset"):
        REGISTRY["PATCH"].resolve_params({"W": "38mm", "L": "29mm", "Wf": "3mm", "Inset": "15mm"})
    from gem.circuit.engine import CircuitContext
    f = rf.Frequency(2e9, 2.8e9, 81, unit="Hz")
    n = REGISTRY["PATCH"].circuit(p, FR4, f, CircuitContext("ANT1", Path(".")))
    assert n.nports == 1 and np.all(np.abs(n.s[:, 0, 0]) <= 1 + 1e-9)


def test_dipole_gap_pin_takes_a_port_only():
    from gem.layout.placer import place
    lay, diags = place(dipole_design())
    assert lay is not None and lay.ports[0].frame.kind == "gap" and lay.ports[0].frame.gap == 1e-3
    tl = Element("TL1", "MLIN", {"W": 2e-3, "L": 5e-3}, {"1": "a", "2": "b"}, "SUB1")
    lay, diags = place(dipole_design(extra=(tl,)))
    assert lay is None and "balanced gap feed" in str(diags[0])


# ---- far-field post-processing --------------------------------------------------------

def _short_dipole_ff(eff=0.8):
    """Analytic z-directed short dipole: E_theta ~ sin(theta), D = 1.5 (1.76 dBi), HPBW 90 deg."""
    th, ph = np.radians(FF.THETA), np.radians(FF.PHI)
    T, _ = np.meshgrid(th, ph, indexing="ij")
    e0 = 10.0
    et = (e0 * np.sin(T) + 0j)[None]
    prad = 8 * np.pi / 3 * e0 ** 2 / (2 * FF.ETA0)          # r = 1 m
    return FF.FarField(1, "P1", np.array([1e9]), FF.THETA, FF.PHI, 1.0, et, np.zeros_like(et),
                       np.array([prad]), np.array([prad / eff * 1.25]), np.array([prad / eff]), np.array([1e9]))


def test_far_field_summary_on_an_analytic_pattern():
    s = _short_dipole_ff().summary(0)
    assert s["dmax_dbi"] == pytest.approx(10 * math.log10(1.5), abs=0.02)
    assert s["efficiency"] == pytest.approx(0.8)
    assert s["gain_dbi"] == pytest.approx(10 * math.log10(1.2), abs=0.02)
    assert s["realized_dbi"] == pytest.approx(10 * math.log10(1.2 / 1.25), abs=0.02)
    assert s["hpbw_xz"] == pytest.approx(90, abs=0.5) and s["hpbw_yz"] == pytest.approx(90, abs=0.5)
    ang, v = FF.FarField.cut(_short_dipole_ff(), 0, "xy")
    assert np.allclose(v, 1.5, rtol=1e-6)                   # omnidirectional in the xy plane
    assert math.isnan(FF.hpbw(ang, v))


def test_efficiency_needs_accepted_power():
    ff = _short_dipole_ff()
    ff.pacc = ff.pinc * 0.05                                # deep mismatch: P_acc is not reliable
    assert math.isnan(ff.efficiency(0)) and math.isnan(ff.summary(0)["gain_dbi"])


# ---- open-board planning --------------------------------------------------------------

def test_open_board_plan_dipole_and_ground_rules():
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = dipole_design()
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    assert pl is not None and pl.open and pl.boundaries == ["PML_8"] * 6
    p = pl.ports[0]
    assert p.kind == "gap" and p.axis == "y" and p.gap == pytest.approx(1.0)
    bx0, by0, bx1, by1 = pl.board
    assert by1 - by0 == pytest.approx(45 + 2 * 3.2)          # default margin 2 H without ground
    assert pl.ff_pattern == [3e9] and pl.nf2ff is not None
    assert not pl.bottom
    # a dipole needs Ground=none; a patch needs a ground plane
    d.em_setup.ground = "board"
    pl, diags = plan(d, lay, fast=True)
    assert pl is None and "Ground=none" in str(diags[0])


def test_edge_port_needs_copper_below_and_board_edge():
    from gem.em.openems import plan
    from gem.layout.placer import place
    els = [Element("TL1", "MLIN", {"W": 3e-3, "L": 20e-3}, {"1": "a", "2": "b"}, "SUB1"),
           Element("ANT1", "PATCH", {"W": 38e-3, "L": 29e-3, "Wf": 3e-3, "Inset": 8e-3, "Gap": 1e-3}, {"1": "b"},
                   "SUB1")]
    nets = {"a": Net("a", [("TL1", "1"), ("P1", "1")]), "b": Net("b", [("TL1", "2"), ("ANT1", "1")])}
    d = _design(els, nets, [Port(1, "P1", 50.0, "a")], EMSetup(ground="board", board_margin=20e-3))
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    assert pl is not None and pl.ports[0].kind == "edge"
    assert pl.board[0] == pytest.approx(0.0)                 # board ends at the edge port
    assert pl.board[2] == pytest.approx(49 + 20)
    assert len(pl.bottom) == 1 and pl.bottom[0].bounds == pytest.approx(pl.board)
    d.em_setup.ground = "none"
    pl, diags = plan(d, lay, fast=True)
    assert pl is None and "needs a ground plane" in str(diags[0])


def test_footprint_of_open_board_antennas(tmp_path):
    from gem.layout.kicad_fp import export_kicad
    from gem.layout.placer import place
    d = dipole_design()
    lay, _ = place(d)
    res = export_kicad(lay, d, tmp_path / "dip")
    assert sorted(p.number for p in res.pads) == ["1", "1N"]
    text = res.footprint.read_text()
    assert "Dwgs.User" in text and "B.Cu" not in text
    assert '(number "1N"' in res.symbol.read_text()


# ---- wizard ---------------------------------------------------------------------------

def test_wizard_patch_centred_on_its_model_and_exports(tmp_path):
    from gem.kicad import load_schematic
    from gem.synth import antenna as A
    d = A.synthesize(A.AntennaSpec("patch", 2.4e9), FR4)
    assert d.element["Inset"] < 10e-3                       # lossy FR4: shallower than the lossless formula
    f = np.linspace(2.2e9, 2.6e9, 401)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = d.circuit_response(f)
    k = int(np.argmin(np.abs(s)))
    assert f[k] == pytest.approx(2.4e9, rel=0.003) and abs(s[k]) < 0.05
    path = d.write(tmp_path / "p", "p")
    design, diags = load_schematic(path)
    assert design.em_setup.ground == "board" and design.em_setup.board_margin == pytest.approx(C0 / 2.4e9 / 4, rel=1e-3)
    assert {e.type for e in design.elements} == {"MLIN", "PATCH"}


def test_wizard_dipole_resonates_at_f0_in_its_model():
    from gem.synth import antenna as A
    d = A.synthesize(A.AntennaSpec("dipole", 2.4e9), FR4)
    ee = strip_eeff(2e-3, FR4.h, FR4.er, 2.4e9)[0]
    z = dipole_z(2.4e9, d.element["L"], 0.5e-3, ee)[0]
    assert abs(z.imag) < 0.5
    assert A.canonical_kind("Bow-Tie") == "bowtie" and A.canonical_kind("log-periodic") == "lpda"
    with pytest.raises(A.AntennaError, match="unknown antenna"):
        A.canonical_kind("horn")


def test_em_tuning_resonance_pick():
    from gem.synth.antenna import resonance
    f = np.linspace(2e9, 3e9, 101)
    z = 70 + 1j * (f - 2.43e9) / 1e7
    s = (z - 50) / (z + 50)
    assert resonance(f, z, s, 2.4e9, "dipole") == pytest.approx(2.43e9, rel=1e-6)


# ---- M21: bow-tie, Yagi, log-periodic ---------------------------------------------------------------

def test_mutual_impedance_textbook_values():
    """Side-by-side half-wave dipoles (Balanis fig. 8.21): 0.25 / 0.5 / 1 lambda; limit d -> 0 = self."""
    from gem.circuit import wires as W
    lam = W.C0 / 3e8
    for d, z in ((0.25, 40.8 - 28.3j), (0.5, -12.5 - 29.9j), (1.0, 4.0 + 17.7j)):
        assert W.mutual([3e8], lam / 2, lam / 2, d * lam)[0] == pytest.approx(z, abs=0.1)
    assert W.mutual([3e8], lam / 2, lam / 2, 0.005 * lam, n=201)[0].real == pytest.approx(73.1, abs=0.3)


def test_array_models_directivity():
    from gem.circuit import wires as W
    e, lam = np.ones(1), W.C0 / 3e8
    d, fb = W.directivity(3e8, [1.0], [lam / 2], [0.0], 1.0)
    assert d == pytest.approx(2.15, abs=0.02) and fb == pytest.approx(0, abs=1e-6)
    ls, xs = [0.482 * lam, 0.456 * lam, 0.428 * lam], [0, 0.2 * lam, 0.4 * lam]
    _, i = W.yagi_zin([3e8], ls, xs, 1, 0.017 * lam, e)
    d, fb = W.directivity(3e8, i[0], ls, xs, 1.0)                  # 3-element Yagi (NBS TN 688: 9.2 dBi)
    assert 8 < d < 9.5 and fb > 8


def test_new_antenna_geometry_and_layers():
    from gem.layout.placer import place
    for t, v in (("BOWTIE", {"L": "40mm", "W": "20mm"}), ("YAGI", {"Ld": "44mm", "Lr": "50mm", "Lx": "40mm", "Nd": "2",
                                                                    "Sr": "22mm", "Sx": "20mm", "W": "2mm"}),
                 ("LPDA", {"L1": "70mm", "N": "8", "W": "3mm", "Wb": "1.5mm"})):
        p = REGISTRY[t].resolve_params(v)
        d = _design([Element("ANT1", t, p, {"1": "a"}, "SUB1")], {"a": Net("a", [("ANT1", "1"), ("P1", "1")])},
                    [Port(1, "P1", 50.0, "a")], EMSetup(ground="none", far_field="off"))
        lay, diags = place(d)
        assert lay is not None and not [str(x) for x in diags if x.level != "info"], t
        assert (lay.bottom is not None) == (t == "LPDA")
    # LPDA: the arms of each dipole lie on opposite layers and alternate from dipole to dipole
    from shapely.geometry import Point
    g = REGISTRY["LPDA"].geometry(p)
    ls, xs, _ = REGISTRY["LPDA"].elements(p)
    assert ls[-1] == pytest.approx(70e-3) and ls[0] == pytest.approx(70e-3 * 0.88 ** 7)
    for k, (ln, x) in enumerate(zip(ls, xs)):
        up = Point(x, 0.4 * ln)
        assert g.polygons[0].contains(up) == (k % 2 == 0) and g.bottom[0].contains(up) == (k % 2 == 1)
    with pytest.raises(Exception, match="touch"):
        REGISTRY["LPDA"].resolve_params({"L1": "70mm", "N": "8", "W": "30mm", "Wb": "1.5mm"})


@pytest.mark.parametrize("kind,opts", [("bowtie", {}), ("yagi", {"directors": 1}), ("lpda", {"f2": 3.6e9})])
def test_new_wizard_types_design_and_export(kind, opts, tmp_path):
    from gem.kicad import load_schematic
    from gem.synth import antenna as A
    d = A.synthesize(A.AntennaSpec(kind, 2.4e9 if kind != "lpda" else 1.8e9, options=opts), FR4)
    design, diags = load_schematic(d.write(tmp_path / kind, kind))
    assert not [str(x) for x in diags if x.level == "error"] and design.em_setup.ground == "none"
    assert design.elements[0].type == A.ETYPES[kind]
    if kind == "bowtie":
        assert abs(bow := d.circuit_response(np.array([2.39e9, 2.4e9, 2.41e9]))[1]) < 0.4, bow
    if kind == "yagi":
        assert d.element["Lr"] > d.element["Ld"] > d.element["Lx"]
        assert A.redesign(d, scale=1.02).element["Ld"] == pytest.approx(1.02 * d.element["Ld"], rel=1e-6)


@pytest.mark.parametrize("l,w,er,h,f_em,r_em", [
    (41.459, 9.5, 4.4, 1.6, 2.258e9, 43.6), (36.54, 18.27, 4.4, 1.6, 2.256e9, 35.1), (28.038, 30.0, 4.4, 1.6, 2.372e9, 23.0),
    (34.387, 17.193, 4.4, 1.6, 2.382e9, 34.8), (22.883, 17.0, 3.55, 0.8, 3.539e9, 34.4)])       # the last two: not fitted
def test_bowtie_model_vs_em(l, w, er, h, f_em, r_em):
    from gem.elements.antenna import bowtie_z
    f = np.linspace(0.8 * f_em, 1.2 * f_em, 401)
    z = bowtie_z(f, l * 1e-3, w * 1e-3, 2e-3, Substrate("S", er, h * 1e-3, 35e-6, 0.0, 5.8e7))
    i = np.where((z.imag[:-1] < 0) & (z.imag[1:] >= 0))[0][0]
    assert f[i] == pytest.approx(f_em, rel=0.02) and z.real[i] == pytest.approx(r_em, rel=0.2)


# ---- EM (fast) --------------------------------------------------------------------------

def test_free_space_dipole_em_fast(tmp_path):
    """Strip dipole in free space (Er = 1, PEC), gap port: resonance near 0.47 lambda, directivity
    2.15 dBi, efficiency 100 %, E-plane HPBW 78 deg (textbook half-wave dipole). Fast mesh:
    2.07 dBi, 96 %, 78.4 deg, resonance 2.990 GHz (normal mesh 2.964 GHz, refine 2 2.963 GHz)."""
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    air = Substrate("SUB1", 1.0, 0.5e-3, 0.0, 0.0, 5.8e7)
    els = [Element("ANT1", "DIPOLE", {"L": 47e-3, "W": 1e-3, "Gap": 1e-3}, {"1": "a"}, "SUB1")]
    d = _design(els, {"a": Net("a", [("ANT1", "1"), ("P1", "1")])}, [Port(1, "P1", 73.0, "a")],
                EMSetup(ground="none", far_field="3GHz", ff_points=0, losses=False), air, Sweep(1e9, 5e9, 81))
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, diags = simulate(d, lay, pl, tmp_path / "em", progress=lambda m: None)
    z = net.z[:, 0, 0]
    i = np.where((z.imag[:-1] < 0) & (z.imag[1:] >= 0))[0][0]
    f_res = net.f[i] - z.imag[i] * (net.f[i + 1] - net.f[i]) / (z.imag[i + 1] - z.imag[i])
    assert f_res == pytest.approx(2.964e9, rel=0.02)
    s = FF.load(tmp_path / "em")[1].summary(0)
    assert s["dmax_dbi"] == pytest.approx(2.15, abs=0.3)
    assert s["efficiency"] == pytest.approx(1.0, abs=0.08)
    assert s["hpbw_yz"] == pytest.approx(78, abs=4)
    assert math.isnan(s["hpbw_xz"])                          # omnidirectional plane


@pytest.mark.parametrize("f0,er,h,tand,ls,xs,f_em,r_em", [
    (2.4e9, 4.4, 1.6, 0.02, [45.171, 41.484, 39.687, 39.687], [-33.664, 0, 31.258, 62.516], 2.386e9, 27.5),
    (3.5e9, 3.55, 0.8, 0.0027, [33.901, 31.405, 29.382], [-24.214, 0, 20.217], 3.415e9, 27.3)])
def test_yagi_model_vs_em(f0, er, h, tand, ls, xs, f_em, r_em):
    """Two Yagis not used to fit the board factors of the array model (spec §16.7)."""
    from gem.circuit import wires as W
    from gem.elements.antenna import slab_loss, strip_eeff
    f = np.linspace(0.9 * f0, 1.05 * f0, 301)
    loss = slab_loss(Substrate("S", er, h * 1e-3, 35e-6, tand, 5.8e7))
    z, _ = W.yagi_zin(f, np.array(ls) * 1e-3, np.array(xs) * 1e-3, 1, 2e-3, strip_eeff(2e-3, h * 1e-3, er, f), loss)
    i = np.where((z.imag[:-1] < 0) & (z.imag[1:] >= 0))[0][0]
    assert f[i] == pytest.approx(f_em, rel=0.02) and z.real[i] == pytest.approx(r_em, rel=0.3)

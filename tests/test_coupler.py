"""Coupler / divider wizard (spec §15, M15): closed-form values, ideal models, layout closure,
GEM circuit response, N-way trees, schematic round trip, CLI and GUI."""
import math
import shutil
import warnings

import numpy as np
import pytest

from gem.synth import coupler as C
from gem.synth import report as R
from gem.synth.chain import Board, Chains, Part, Row, label, netlist, to_design

warnings.simplefilter("ignore")
FR4 = R.substrate_from_text("Er=4.4, H=1.6mm, T=35um, TanD=0.02", "MSUB")
F0 = 2e9
_D: dict = {}


def design(**kw):
    key = repr(sorted(kw.items()))
    if key not in _D:
        _D[key] = C.synthesize(C.CouplerSpec(f0=F0, **kw), FR4)
    return _D[key]


def db(x):
    return 20 * math.log10(abs(x))


# ---- closed-form values ---------------------------------------------------------------------

def test_wilkinson_values_pozar():
    (zsec,), (r,), zt = (lambda a: (a[0], a[1], a[2]))(C.wilkinson_values(50, 1.0, 1, 0.4))
    assert zsec == pytest.approx((50 * math.sqrt(2),) * 2) and r == pytest.approx(100) and zt is None
    # Pozar example 7.?: 3 dB unequal (P3 = P2 / 2): K^2 = 0.5
    z, rs, zt = C.wilkinson_values(50, 0.5, 1, 0.4)
    k = math.sqrt(0.5)
    assert z[0][1] == pytest.approx(50 * math.sqrt((1 + 0.5) / k ** 3))
    assert z[0][0] == pytest.approx(0.5 * z[0][1]) and rs[0] == pytest.approx(50 * (k + 1 / k))
    assert zt == pytest.approx((50 * math.sqrt(k), 50 / math.sqrt(k)))
    with pytest.raises(C.CouplerError, match="equal split"):
        C.wilkinson_values(50, 0.5, 2, 0.4)


def test_multisection_wilkinson_is_equiripple_and_isolated():
    zs, rs, _ = C.wilkinson_values(50, 1.0, 3, 0.8)
    z = [a for a, _ in zs]
    assert 100 > z[0] > z[1] > z[2] > 50 and rs[0] < rs[1] < rs[2]       # resistor nearest the input smallest
    sp = C.CouplerSpec(f0=F0, sections=3, bw=0.8)
    d = C.CouplerDesign(sp, FR4, None, None, {}, [], [], "")
    rows = C.wilkinson_ideal(sp, {"zsec": zs, "r": rs, "zt": None}, "")
    rows += [Row(("port", 1), [C.tlin(50, 1e-3, F0)], ("label", "IN")),
             Row(("label", "O1"), [C.tlin(50, 1e-3, F0)], ("port", 2)),
             Row(("label", "O2"), [C.tlin(50, 1e-3, F0)], ("port", 3))]
    d.ideal, d.ports = Chains(rows), {1: "in", 2: "o1", 3: "o2"}
    f = np.linspace(0.65 * F0, 1.35 * F0, 41)                 # inside the 80 % band (+- 40 %)
    s = d.ideal_response(f)
    assert np.max(np.abs(s[:, 0, 0])) < 10 ** (-19 / 20)
    assert np.max(np.abs(s[:, 2, 1])) < 10 ** (-19 / 20)


def test_hybrid_values():
    za, zb = C.branchline_values(50, 0.5)
    assert za == pytest.approx(50 / math.sqrt(2)) and zb == pytest.approx(50)
    assert C.ratrace_values(50, 1.0) == pytest.approx((50 * math.sqrt(2),) * 2)
    za, zb = C.ratrace_values(50, 0.25)                       # output 2 6 dB below output 1
    s = C.ring_s(50, za, zb)[0]
    assert abs(s[0, 0]) < 1e-6 and abs(s[2, 0]) ** 2 / abs(s[1, 0]) ** 2 == pytest.approx(0.25, rel=1e-6)
    assert abs(s[3, 0]) < 1e-6                                # Δ port isolated


def test_coupled_coefficients_pozar_example():
    """Pozar ex. 7.8: 3-section maximally flat 20 dB coupler: C1 = C3 = 0.0125, C2 = 0.125."""
    assert C.coupled_coefficients(0.1, 3) == pytest.approx([0.0125, 0.125, 0.0125], rel=1e-9)
    cs = C.coupled_coefficients(0.1, 5)
    assert cs == pytest.approx(cs[::-1]) and len(cs) == 5
    f = np.linspace(0.6, 1.4, 81) * F0
    secs = [(50 * math.sqrt((1 + c) / (1 - c)), 50 * math.sqrt((1 - c) / (1 + c))) for c in cs]
    s = C.coupled_ideal_fn(50, secs, F0)(f)
    c3 = np.abs(s[:, 2, 0])
    assert c3[40] == pytest.approx(0.1, rel=0.01) and np.ptp(20 * np.log10(c3[25:56])) < 0.3
    assert np.max(np.abs(s[:, 3, 0])) < 1e-9 and np.max(np.abs(s[:, 0, 0])) < 1e-9


def test_e24():
    assert C.e24(100) == 100 and C.e24(115.3) == 120 and C.e24(247) == 240 and C.e24(70.7) == 68


# ---- designs ----------------------------------------------------------------------------------

@pytest.mark.parametrize("kw,ports", [
    (dict(kind="wilkinson"), 3), (dict(kind="branchline"), 4), (dict(kind="ratrace"), 4),
    (dict(kind="coupled", coupling_db=10.0), 4), (dict(kind="ratrace", options={"isolated": "load"}), 3),
])
def test_two_way_designs_close_and_meet_the_split(kw, ports):
    d = design(**kw)
    assert d.ok and not [x for x in d.diags if x.level in ("error", "warning")], d.diags
    assert len(d.ports) == ports
    f = np.array([F0])
    si, sg = d.ideal_response(f)[0], d.gem_response(f)[0]
    want = 10 * math.log10(0.5) if kw["kind"] != "coupled" else -10.0
    a, b = d.outputs
    assert db(si[b - 1, 0]) == pytest.approx(want, abs=1e-3)
    assert abs(si[0, 0]) < 1e-3
    # GEM (lossy FR4, junctions, corners): matched and split within the loss of the lines
    assert db(sg[0, 0]) < -24 and db(sg[b - 1, 0]) == pytest.approx(want, abs=0.6)
    assert db(sg[a - 1, 0]) < -0.2
    if kw["kind"] in ("wilkinson", "ratrace"):
        assert abs(np.angle(sg[b - 1, 0] / sg[a - 1, 0], deg=True)) < 2
    if kw["kind"] == "branchline":
        assert np.angle(sg[b - 1, 0] / sg[a - 1, 0], deg=True) == pytest.approx(-90, abs=2)


def test_branchline_and_wilkinson_centred_in_gem():
    f = np.linspace(1.6e9, 2.4e9, 161)
    for kind, pair in (("branchline", (3, 0)), ("ratrace", (3, 0)), ("wilkinson", (0, 0))):
        s = design(kind=kind).gem_response(f)
        f_null = f[np.argmin(np.abs(s[:, pair[0], pair[1]]))]
        assert abs(f_null / F0 - 1) < 0.05, (kind, f_null)


def test_wilkinson_arms_tuned_on_the_circuit():
    """Single-section Wilkinson (2-way and tree nodes): match and isolation centred together (minimax over +-5 %),
    so the match null alone may sit up to 2.5 % off f0 in the GEM model; both < -30 dB at f0 (6 dB split: match < -25;
    the closed form alone sat 3.5 % high, §13 Q13), isolation null within 3.5 % (the
    resistor body's reactance, M22, moves the null and cannot be tuned out by the arms); multi-section stays
    closed form."""
    f = np.linspace(1.7e9, 2.3e9, 241)
    for kw in (dict(), dict(coupling_db=6.0)):
        d = design(kind="wilkinson", **kw)
        assert any("arms tuned on the GEM model" in str(x) for x in d.diags)
        s = d.gem_response(f)
        for i, j, tol in ((0, 0, 0.025), (1, 2, 0.035)):
            assert abs(f[np.argmin(np.abs(s[:, i, j]))] / F0 - 1) < tol, (kw, i, j)
        assert db(s[int(np.argmin(np.abs(f - F0))), 1, 2]) < -30
        assert db(s[int(np.argmin(np.abs(f - F0))), 0, 0]) < (-25 if kw else -30)
    d = design(kind="wilkinson", n=4)
    assert sum("arms tuned" in str(x) for x in d.diags) == 1          # identical nodes: tuned once
    s = d.gem_response(f)
    m = 20 * np.log10(np.abs(s[:, 0, 0]))                         # tree: a shallow null, 3 % low (resistor body M22, tee table M16b)
    assert abs(f[np.argmin(m)] / F0 - 1) < 0.035 and m[int(np.argmin(np.abs(f - F0)))] < -25
    assert not any("arms tuned" in str(x) for x in design(kind="wilkinson", sections=2, bw=0.6).diags)


def test_unequal_and_multisection():
    d = design(kind="wilkinson", coupling_db=6.0)
    assert d.ok and any("mitred MBEND" in str(x) for x in d.diags)
    s = d.gem_response(np.array([F0]))[0]
    assert db(s[0, 0]) < -20 and db(s[2, 0]) == pytest.approx(-6.0, abs=0.7)
    d = design(kind="wilkinson", sections=2, bw=0.6)
    assert d.ok and sum(r.ref.startswith("R") for r in d.rows) == 2
    for kw in (dict(kind="branchline", coupling_db=6.0), dict(kind="ratrace", coupling_db=6.0)):
        s = design(**kw).gem_response(np.array([F0]))[0]
        assert db(s[2, 0]) == pytest.approx(-6.0, abs=0.6) and db(s[0, 0]) < -25


def test_compensated_coupler():
    d = design(kind="coupled", coupling_db=10.0)
    d0 = design(kind="coupled", coupling_db=10.0, options={"comp": 0})
    assert any(p.etype == "C" for p in C._walk_all([q for r in d.graph.rows for q in r.parts]))
    f = np.linspace(1.6e9, 2.4e9, 81)
    s, s0 = d.gem_response(f), d0.gem_response(f)
    direc = lambda x: 20 * np.log10(np.abs(x[:, 2, 0]) / np.abs(x[:, 3, 0]))     # noqa: E731
    assert direc(s).min() > 15 and direc(s).min() > direc(s0).min() + 6
    assert db(s[40, 2, 0]) == pytest.approx(-10, abs=0.15)          # tuned at f0; port feeds add loss
    assert abs(f[np.argmax(np.abs(s[:, 2, 0]))] / F0 - 1) < 0.10               # broad peak near f0 (§13 Q14)


def test_errors():
    assert not design(kind="coupled", coupling_db=3.01).ok                    # too tight on FR4
    assert "outputs" in str(design(kind="coupled", n=3).diags[0])
    assert "single section" in str(design(kind="branchline", sections=2).diags[0])
    assert "unknown coupler" in str(design(kind="magic").diags[0])
    with pytest.raises(C.CouplerError, match="unknown option"):
        C.parse_options({"foo": "1"})


# ---- N-way ------------------------------------------------------------------------------------

def test_split_tree():
    t = C.split_tree([1, 1, 1, 1], [2, 3, 4, 5])
    assert [c.ports for c in t.children] == [[2, 3], [4, 5]]
    t = C.split_tree([1, 2, 1], [2, 3, 4])
    assert sum(len(c.weights) for c in t.children) == 3


@pytest.mark.parametrize("kw", [dict(kind="wilkinson", n=4), dict(kind="ratrace", n=4),
                                dict(kind="wilkinson", n=3, weights=[1, 2, 1])])
def test_trees(kw):
    d = design(**kw)
    assert d.ok and not [x for x in d.diags if x.level in ("error", "warning")], d.diags
    s = d.gem_response(np.array([F0]))[0]
    w = np.array(kw.get("weights") or [1] * kw["n"], float)
    p = np.abs(s[1:, 0]) ** 2
    assert p / p.sum() == pytest.approx(w / w.sum(), abs=0.02)
    ph = np.angle(s[1:, 0] / s[1, 0], deg=True)
    assert np.max(np.abs(ph)) < 2                             # phases equalised at f0
    assert db(s[0, 0]) < -18


def test_star_is_circuit_only():
    d = design(kind="wilkinson", n=4, options={"style": "star"})
    assert d.ok and not d.planar and any("not planar" in str(x) for x in d.diags)
    s = d.gem_response(np.array([F0]))[0]
    assert db(s[0, 0]) < -60 and db(s[1, 0]) == pytest.approx(-6.02, abs=0.01) and db(s[2, 1]) < -60


# ---- chains / placer support ------------------------------------------------------------------

def test_chains_ground_label_and_merge():
    rows = [Row(("port", 1), [Part("TLIN", {"Z": 50, "E": 90, "F": 1e9})], ("label", "A")),
            Row(("label", "A"), [Part("R", {"_value": "50", "Pkg": "none"}), label("GND")])]
    nl = netlist(Chains(rows), Board("t", "t", "MSUB", "Er=4.4, H=1.6mm", "Start=1GHz, Stop=1GHz, Step=1MHz",
                                     ports={1: 50.0}))
    assert 'name="GND"' in nl
    c = Chains([Row(("port", 1), [C.mlin(1e-3, 1e-3)], ("label", "X")),
                Row(("label", "X"), [C.mlin(1e-3, 2e-3)], ("port", 2))])
    C.merge_rows(c)
    assert len(c.rows) == 1 and c.rows[0].end == ("port", 2) and len(c.rows[0].parts) == 2


def test_mstep_offset_and_placer_closures():
    from gem.elements import REGISTRY
    g = REGISTRY["MSTEP"].geometry({"W1": 2e-3, "W2": 1e-3, "Offset": 0.4e-3})
    assert g.pins["2"].y == pytest.approx(0.4e-3)
    from gem.layout.placer import place
    rows = [Row(("port", 1), [C.tee(1e-3, 1e-3, 1e-3, hang={"3": [C.mlin(1e-3, 5e-3), label("L")]}),
                              C.mlin(1e-3, 5e-3)], ("label", "L"))]
    design_, _ = to_design(Chains(rows), Board("t", "t", "MSUB", "Er=4.4, H=1.6mm", "Start=1GHz, Stop=1GHz, Step=1MHz",
                                               ports={1: 50.0}))
    cl: list = []
    lay, diags = place(design_, cl)
    assert lay is not None and any(abs(c[4]) + abs(c[5]) > 1e-3 for c in cl)
    assert place(design_)[0] is None                         # strict mode: the open loop is an error


# ---- files, CLI, GUI --------------------------------------------------------------------------

@pytest.mark.skipif(not shutil.which("kicad-cli"), reason="needs kicad-cli")
def test_schematic_round_trip(tmp_path):
    from gem.checks import check_design
    from gem.circuit.engine import simulate
    from gem.kicad import load_schematic
    for kw in (dict(kind="ratrace"), dict(kind="coupled", coupling_db=10.0), dict(kind="wilkinson", n=4)):
        d = design(**kw)
        path = d.write(tmp_path / kw["kind"], "c", dated=False)
        des, diags = load_schematic(path)
        diags += check_design(des)
        assert not [x for x in diags if x.level == "error"], diags
        des.sweep.start = des.sweep.stop = F0
        des.sweep.points = 1
        net, _ = simulate(des)
        assert np.allclose(net.s[0], d.gem_response(np.array([F0]))[0], atol=2e-3)


def test_cli(tmp_path, capsys):
    from gem.cli import main
    rc = main(["coupler", "--type", "branchline", "--f0", "2GHz", "-o", str(tmp_path), "--plot"])
    out = capsys.readouterr().out
    assert rc == 0 and "Branch-line hybrid" in out and "GEM circuit" in out
    assert (tmp_path / "bline" / "bline.kicad_sch").exists() and (tmp_path / "bline" / "wizard_response.png").exists()
    assert main(["coupler", "--type", "coupled", "--coupling", "3", "--no-write"]) == 1
    assert main(["coupler", "--type", "wilkinson", "--weights", "1,2,1", "--no-write"]) == 0
    assert main(["coupler", "--list"]) == 0


def test_wizard_smoke(gui, tmp_path):
    from gem.gui.coupler_wizard import CouplerWizard
    w = CouplerWizard(None, lambda p: None)
    w.v["type"].set(C.KINDS["ratrace"])
    w.type_changed()
    assert gui.wait(lambda: w.design is not None and w.design.spec.kind == "ratrace" and "GEM" in w.curves)
    assert w.design.ok and "Δ" in w.design.ports[4]
    w.v["type"].set(C.KINDS["coupled"])
    w.type_changed()
    assert w.v["coupling"].get() == "10" and not w.sp_n.isEnabled()
    assert gui.wait(lambda: w.design is not None and w.design.spec.kind == "coupled")
    w.out_var.set(str(tmp_path))
    w.name_var.set("c")
    w.export(False)
    assert (tmp_path / "c" / "c.kicad_sch").exists()
    w.close()


def test_ports_on_the_layout_boundary():
    """EM needs each port outermost in its direction (coupled lines: line B turns down next to P1/P2)."""
    from gem.layout.placer import place
    for kw in (dict(kind="coupled", coupling_db=10.0), dict(kind="coupled", coupling_db=10.0, options={"comp": 0}),
               dict(kind="ratrace"), dict(kind="wilkinson", n=4)):
        lay, _ = place(design(**kw).gem_design()[0])
        x0, y0, x1, y1 = lay.copper.bounds
        for p in lay.ports:
            hx, hy = round(math.cos(p.frame.heading)), round(math.sin(p.frame.heading))
            edge = {(-1, 0): x0, (1, 0): x1, (0, -1): y0, (0, 1): y1}[(hx, hy)]
            assert abs((p.frame.x if hx else p.frame.y) - edge) < 1e-6, (kw, p.number)


def test_touchstone_with_unequal_reference(tmp_path):
    """Partially excited EM runs keep the measured port-line references (unequal): still writable."""
    import skrf as rf
    from gem.results import write_touchstone
    s = np.zeros((3, 2, 2), complex)
    net = rf.Network(frequency=rf.Frequency.from_f([1e9, 2e9, 3e9], unit="Hz"), s=s, z0=[[50.2, 49.9]] * 3)
    path = write_touchstone(net, tmp_path / "em")
    assert path.exists() and rf.Network(str(path)).nports == 2


def test_tee_table_lookup():
    """EM MTEE corrections: table nodes reproduced, pins 1/2 mirror, clamping noted (M16, spec 9.1)."""
    from gem.circuit import hammerstad as hm
    from gem.circuit import tee_table as tt
    h = 1.6e-3
    c, notes = hm.tee_factors(1.0 * h, 1.9 * h, 0.5 * h, h)
    i, j, k = tt.U.index(1.0), tt.U.index(1.9), tt.U.index(0.5)
    p = tt.P[i][j][k]
    assert c == pytest.approx((p[0] * h, p[1] * h, p[2] * h, p[3] * hm.MU0 * h)) and not notes
    m, _ = hm.tee_factors(1.9 * h, 1.0 * h, 0.5 * h, h)
    assert m == pytest.approx((c[1], c[0], c[2], c[3]))
    assert c[0] > 0.05 * h                                       # arm into a wider output: electrically longer
    _, notes = hm.tee_factors(0.1 * h, 1.0 * h, 9 * h, h)
    assert len(notes) == 2 and "clamped" in notes[0]


def test_tee_table_wide_main_lines():
    """Beyond the table: main lines up to W/H 24 from the tees with equal wide main lines, continuous at the edge."""
    from gem.circuit import hammerstad as hm
    from gem.circuit import tee_table as tt
    h, top = 0.508e-3, tt.U[-1]
    for i, u in enumerate(tt.UW):
        c, notes = hm.tee_factors(u * h, u * h, tt.U[2] * h, h)
        w = tt.W[i][2]
        assert c == pytest.approx((w[0] * h, w[0] * h, w[1] * h, w[2] * hm.MU0 * h), abs=2e-4 * h) and not notes
    a, b = (np.array(hm.tee_factors(u * h, 2 * h, h, h)[0]) for u in (top, top * 1.0001))
    assert np.allclose(a, b, atol=1e-4 * h)
    (p, q, *_), (r, s, *_) = hm.tee_factors(20 * h, 2 * h, h, h)[0], hm.tee_factors(2 * h, 20 * h, h, h)[0]
    assert (p, q) == pytest.approx((s, r))
    assert hm.tee_factors(30 * h, 30 * h, h, h)[1]


def test_tee_mutual_inductance_is_reciprocal_and_lossless():
    import skrf as rf
    from gem.circuit import hammerstad as hm
    from gem.design import Substrate
    s = Substrate("S", 4.4, 1.6e-3, 0.0, 0.0, 5.8e7)
    f = rf.Frequency(1, 3000, 31, "MHz")
    a, *_ = hm.tee_junction(f, 1e-3, 1e-3, 5e-3, s, (0, 0, 0, 0))
    b, *_ = hm.tee_junction(f, 1e-3, 1e-3, 5e-3, s, (0, 0, 0, 0.1 * hm.MU0 * 1.6e-3))
    assert np.allclose(b, b.transpose(0, 2, 1), atol=1e-6)
    assert np.allclose(b @ b.conj().transpose(0, 2, 1), np.eye(3), atol=1e-5)
    assert np.allclose(a[0], b[0], atol=1e-3) and abs(b[-1] - a[-1]).max() > 0.02     # nothing at DC



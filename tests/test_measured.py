"""Measured capacitors (Touchstone) and capacitor ESR: C element, matching tool (spec §6.5, §18.3)."""
from __future__ import annotations

import math

import numpy as np
import pytest
import skrf as rf

from gem.circuit import measured as ms
from gem.circuit.engine import simulate
from gem.layout.placer import place
from gem.options import apply_overrides
from gem.synth import loadpull as L
from gem.synth import matching as M
from gem.synth.report import substrate_from_text
from test_lumped import series
from test_matching import RO, TABLE

R, LS, CAP = 0.12, 0.35e-9, 100e-12


def z_part(f, r=R, l=LS, c=CAP):                                                              # noqa: E741
    w = 2 * np.pi * np.asarray(f, float)
    return r + 1j * (w * l - 1 / (w * c))


def write(path, kind="series", f1=0.05e9, f2=6e9, n=400, z=z_part, par=0.0):
    """Touchstone file of an R-L-C part; par: stray element (shunt C at both ends / series L in both arms)."""
    f = np.linspace(f1, f2, n)
    w = 2 * np.pi * f
    zz = z(f)
    if kind == "1-port":
        s = ((zz - 50) / (zz + 50))[:, None, None]
    else:
        def abcd(a, b, c, d):
            return np.moveaxis(np.array([[a + 0 * zz, b + 0 * zz], [c + 0 * zz, d + 0 * zz]]), 2, 0)
        stray = abcd(1, 0, 1j * w * par, 1) if kind == "series" else abcd(1, 1j * w * par, 0, 1)
        core = abcd(1, zz, 0, 1) if kind == "series" else abcd(1, 0, 1 / zz, 1)
        s = rf.network.a2s(stray @ core @ stray, 50)
    net = rf.Network(f=f, f_unit="Hz", s=s, z0=50)
    net.write_touchstone(str(path.with_suffix("")), form="ri")
    return path


@pytest.mark.parametrize("kind, par", [("series", 0.0), ("series", 0.05e-12), ("shunt", 0.0), ("shunt", 0.1e-9), ("1-port", 0.0)])
def test_impedance_from_all_file_types(tmp_path, kind, par):
    p = ms.load(write(tmp_path / ("a.s1p" if kind == "1-port" else "a.s2p"), kind, par=par))
    assert p.kind == kind
    f = np.array([0.1e9, 0.85e9, 1.85e9, 5e9])
    assert p.at(f) == pytest.approx(z_part(f), rel=2e-3)
    ft = p.fit(0.4e9, 4e9)
    assert (ft.r, ft.l, ft.c) == pytest.approx((R, LS, CAP), rel=0.01) and ft.err < 1e-3
    assert ft.srf == pytest.approx(1 / (2 * math.pi * math.sqrt(LS * CAP)), rel=0.01)


def test_outside_the_file_the_fit_is_used(tmp_path):
    p = ms.load(write(tmp_path / "a.s2p", f1=1e9, f2=3e9))
    z, remark = p.impedance(np.array([0.1e9, 2e9, 4e9]))
    assert z == pytest.approx(z_part([0.1e9, 2e9, 4e9]), rel=0.02) and "covers 1000-3000 MHz" in remark
    assert p.covers(1e9, 3e9) and not p.covers(0.9e9, 3e9)
    with pytest.raises(ms.MeasuredError, match="needed"):
        p.fit(4e9, 5e9)


def test_bad_files(tmp_path):
    with pytest.raises(ms.MeasuredError, match="not found"):
        ms.load(tmp_path / "none.s2p")
    (tmp_path / "bad.s2p").write_text("no data\n")
    with pytest.raises(ms.MeasuredError, match="bad.s2p"):
        ms.load(tmp_path / "bad.s2p")
    p = ms.load(write(tmp_path / "ind.s2p", z=lambda f: 0.1 + 2j * np.pi * f * 5e-9))
    with pytest.raises(ms.MeasuredError, match="not a capacitor"):
        p.fit(1e9, 3e9)


def test_capacitor_element_esr_and_file(tmp_path):
    """The element with a file equals the element with the same R-L-C, whose body strip adds its inductance."""
    f = write(tmp_path / "cap.s2p")
    d, diags = series("Device:C", "100p", {"ESR": "0.12", "Ls": "0.35n", "Pkg": "none"}, sweep="Start=100MHz, Stop=4GHz, Points=40")
    dm, _ = series("Device:C", "100p", {"File": str(f), "Pkg": "none"}, sweep="Start=100MHz, Stop=4GHz, Points=40")
    a, b = simulate(d)[0], simulate(dm)[0]
    assert not [x for x in diags if x.level == "error"]
    assert np.abs(a.s - b.s).max() < 1e-4
    lossless = simulate(series("Device:C", "100p", {"Pkg": "none", "Ls": "0.35n"}, sweep="Start=100MHz, Stop=4GHz, Points=40")[0])[0]
    assert np.abs(a.s[:, 1, 0]).max() < np.abs(lossless.s[:, 1, 0]).max()
    # EM: ESR in the lumped element; the measured part's inductance less the body's
    lay, _ = place(series("Device:C", "100p", {"ESR": "0.12"})[0])
    lp = next(e.geom.lumped[0] for e in lay.elements if e.geom.lumped)
    assert (lp.R, lp.L, lp.C) == (0.12, None, 100e-12)
    low = write(tmp_path / "low.s2p", z=lambda q: z_part(q, l=0.15e-9))     # less than the body on 1.6 mm FR4 alone
    small, _ = series("Device:C", "100p", {"File": str(low)})
    lay, notes = place(small)
    assert next(e.geom.lumped[0] for e in lay.elements if e.geom.lumped).L is None
    assert any("more than the measured part" in str(x) for x in notes)
    big = write(tmp_path / "big.s2p", z=lambda q: z_part(q, l=0.9e-9))
    dm, _ = series("Device:C", "100p", {"File": str(big)})
    lay, notes = place(dm)
    lm_ = next(e.geom.lumped[0] for e in lay.elements if e.geom.lumped)
    assert lm_.R == pytest.approx(R, rel=0.01) and lm_.C == pytest.approx(CAP, rel=0.01) and 0 < lm_.L < 0.9e-9
    assert any("fitted to big.s2p" in str(x) for x in notes)
    # both models put the same reactance between the pads
    full, _ = simulate(dm)
    dfit, _ = series("Device:C", "100p", {"ESR": f"{lm_.R}", "Ls": f"{lm_.L * 1e9:.6f}n"})
    assert np.abs(simulate(dfit)[0].s - full.s).max() < 5e-3
    # wrong value, missing file, override
    dw, _ = series("Device:C", "10p", {"File": str(f)})
    assert any("the value says 10 pF" in str(x) for x in simulate(dw)[1])
    bad, _ = series("Device:C", "100p", {"File": "missing.s2p"})
    assert "not found" in str(simulate(bad)[1][0]) and "not found" in str(place(bad)[1][0])
    assert not [x for x in apply_overrides(d, ["X1: ESR=0.3"]) if x.level == "error"]
    assert d.element("X1").params["ESR"] == 0.3 and d.element("X1").params["C"] == 100e-12


def _design(**kw):
    spec = M.MatchSpec(L.parse_table(TABLE), 1.81e9, 1.88e9, sections=1, points=3, vias=20, **kw)
    return M.design(spec, substrate_from_text(RO), ("output",), starts=1)


def test_matching_tool_dc_block(tmp_path):
    from gem.kicad import load_schematic
    f = write(tmp_path / "real cap.s2p")
    val, fil, non = _design(dc_esr=0.12, dc_pkg="0402"), _design(dc_file=str(f)), _design(dc_block=None)
    assert "ESR 0.12 ohm" in M.report(val) and "real cap.s2p" in M.report(fil) and "DC block: none" in M.report(non)
    assert any("on the Z0 port" in m for _, m in non.notes) and any("series data" in m for _, m in fil.notes)
    for d in (val, fil, non):
        assert d.nets["output"].worst < 0.15
    n = val.nets["output"]
    caps = [p for p in n.parts() if p.etype == "C"]
    assert len(caps) == 1 and caps[0].params["Pkg"] == "0402"
    assert not [p for p in non.nets["output"].parts() if p.etype == "C"]
    # ESR raises the network loss
    s0 = M.Network("output", M.MatchSpec(**{**n.spec.__dict__, "dc_esr": 0.0}), n.sub, n.w, n.l, n.x, n.ws, n.target, f=n.f).evaluate()
    assert 0.005 < float(np.mean(n.loss_db - s0.loss_db)) < 0.05
    # the exported schematic has its own copy of the file and gives the same result
    out = fil.nets["output"].write(tmp_path / "out", "out")
    assert (tmp_path / "out" / "real cap.s2p").is_file() and str(tmp_path) not in out.read_text()
    f.unlink()
    des, diags = load_schematic(out)
    assert not [x for x in diags if x.level == "error"]
    des.sweep.start, des.sweep.stop, des.sweep.points = 1.81e9, 1.88e9, 3
    g = simulate(des)[0].s[:, 0, 0]
    assert 50 * (1 + g) / (1 - g) == pytest.approx(fil.nets["output"].z, rel=2e-3)


def test_matching_tool_dc_block_errors(tmp_path):
    f = write(tmp_path / "a.s2p", f1=0.1e9, f2=1e9)
    for kw, text in (({"dc_file": str(f)}, "not the band"), ({"dc_file": "none.s2p"}, "not found"), ({"dc_esr": -1.0}, "negative"),
                     ({"dc_pkg": "1210"}, "1210")):
        with pytest.raises(M.MatchError, match=text):
            _design(**kw)
    assert "more than a tenth" in M._check_dc_block(M.MatchSpec(None, 1.8e9, 1.9e9, dc_block=5e-12))[0][1]


def test_dc_block_fields_in_the_window(gui, tmp_path, monkeypatch):
    from gem.gui import match_wizard as W
    from gem.gui import qt
    w = W.MatchWindow()
    spec = lambda: W.parse_spec({k: x.get() for k, x in w.v.items()}, w.table())             # noqa: E731
    s = spec()
    assert (s.dc_block, s.dc_pkg, s.dc_esr, s.dc_esl, s.dc_file) == (100e-12, "0603", 0.1, 0.0, None)
    for k, v in (("dc_c", "33p"), ("dc_pkg", "0402"), ("dc_esr", "0.05"), ("dc_esl", "0.1nH")):
        w.v[k].set(v)
    s = spec()
    assert (s.dc_pkg, s.dc_esr) == ("0402", 0.05)
    assert (s.dc_block, s.dc_esl) == pytest.approx((33e-12, 0.1e-9))
    w.v["dc"].set("S-parameter file")
    with pytest.raises(ValueError, match="choose an S-parameter file"):
        spec()
    monkeypatch.setattr(qt, "open_file", lambda *a, **k: str(tmp_path / "x.s2p"))
    w.pick_dc_file()
    assert spec().dc_file == str(tmp_path / "x.s2p")
    w.v["dc"].set("None")
    assert spec().dc_block is None and spec().dc_file is None
    w.v["dc"].set("Capacitor values")
    w.v["dc_c"].set("lots")
    with pytest.raises(ValueError, match="DC block"):
        spec()
    w.close()

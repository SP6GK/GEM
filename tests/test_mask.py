"""Filter wizard limit-mask mode (spec §14.8, M14): parser, analysis, prototype mapping, search, CLI, GUI."""
import math
import os
import sys
import warnings

import numpy as np
import pytest

from gem.synth import filter as F
from gem.synth import mask as M
from gem.synth import report as R
from gem.synth.prototype import g_values, ladder_response

warnings.simplefilter("ignore")
FR4 = R.substrate_from_text("Er=4.4, H=1.6mm, T=35um, TanD=0.02, Fref=1GHz", "MSUBW")
LP = "S21 >= -3 dB 0..1.5GHz; S11 <= -15dB 0..1.5GHz; S21 <= -30 dB 2.2GHz..4GHz"
BS = ("S21 >= -3 dB 0..1.5GHz; S11 <= -10 dB 0..1.5GHz; S21 <= -20 dB 1.9GHz..2.1GHz; "
      "S21 >= -3 dB 2.5GHz..3.2GHz; S11 <= -10 dB 2.5GHz..3.2GHz")


def test_parse_mask():
    m = M.parse_mask("# comment\nS21 >= -1 dB 1.9GHz..2.1GHz\nS21<=-40dB 0 to 1600; S11 <= -15 1900..2100 # rl")
    assert [(x.param, x.kind, x.level) for x in m.limits] == [("S21", "min", -1), ("S21", "max", -40),
                                                              ("S11", "max", -15)]
    assert m.limits[1].f2 == pytest.approx(1.6e9)                 # bare numbers: MHz (D11)
    assert m.limits[2].line == 3 and m.margin == M.DEFAULT_MARGIN
    assert M.parse_mask(m.text()).text() == m.text()
    for bad, what in (("S21 >= -1 dB 2GHz", "line 1"), ("S21 >= -1 dB 2GHz..1GHz", "increasing"),
                      ("S21 <= 3 dB 0..1GHz", "passive"), ("", "empty")):
        with pytest.raises(M.MaskError, match=what):
            M.parse_mask(bad)


@pytest.mark.parametrize("text,resp,edges", [
    (LP, "lowpass", (1.5e9,)),
    ("S21 <= -20 dB 0..0.7GHz; S21 >= -3 dB 1GHz..3GHz", "highpass", (1e9,)),
    ("S21 >= -3 dB 1.9GHz..2.1GHz; S21 <= -30 dB 0..1.6GHz; S21 <= -30 dB 2.5GHz..3GHz", "bandpass",
     (1.9e9, 2.1e9)),
    (BS, "bandstop", (1.5e9, 2.5e9)),
])
def test_analyse_type_and_edges(text, resp, edges):
    p = M.analyse(M.parse_mask(text))
    assert p.response == resp and p.edges == pytest.approx(edges)


def test_analyse_passband_attenuation_and_errors():
    p = M.analyse(M.parse_mask(LP, margin=1.0))
    assert p.ap == pytest.approx(-10 * math.log10(1 - 10 ** (-1.6)), rel=1e-9)   # S11 -15 dB - 1 dB margin
    with pytest.raises(M.MaskError, match="no room"):
        M.analyse(M.parse_mask("S21 >= -1 dB 0..1GHz; S21 <= -30 dB 2GHz..3GHz", margin=1.0))
    with pytest.raises(M.MaskError, match="no stopband"):
        M.analyse(M.parse_mask("S21 >= -1 dB 0..1GHz"))
    with pytest.raises(M.MaskError, match="overlap"):
        M.analyse(M.parse_mask("S21 >= -3 dB 0..1GHz; S21 <= -30 dB 0.9GHz..3GHz"))


def test_prototype_edge_mapping():
    """omega_p: Butterworth closed form; design_spec puts the attenuation ap on the mask edge."""
    ap, n = 0.5, 5
    g = g_values("butterworth", n, 0.1)
    assert M.omega_p(g, ap) == pytest.approx((10 ** (ap / 10) - 1) ** (1 / (2 * n)), rel=2e-3)
    assert M.omega_p(g_values("chebyshev", n, 0.1), ap) > 1          # ripple < ap: edge beyond Omega=1
    for text in (LP, "S21 >= -3 dB 1.9GHz..2.1GHz; S11 <= -10 dB 1.9GHz..2.1GHz; S21 <= -30 dB 0..1.6GHz; "
                     "S21 <= -30 dB 2.5GHz..3GHz", BS):
        mask = M.parse_mask(text)
        plan = M.analyse(mask)
        impl = F.implementations(plan.response)[0].key
        sp = M.design_spec(F.FilterSpec(), plan, impl, "butterworth", 0.1, n)
        g = g_values("butterworth", n, 0.1)
        for fe in plan.edges:
            il = -20 * np.log10(abs(ladder_response(g, F.omega(sp, np.array([fe])))[1][0]))
            assert il == pytest.approx(plan.ap, abs=2e-3)


def test_centring_balances_the_limits():
    mask = M.parse_mask(LP)
    plan = M.analyse(mask)
    k, w = M.centre(mask, plan, F.FilterSpec(), "stepped", "chebyshev", 0.0552, 9)
    assert k > 1.0 and w >= mask.margin                     # edge moved off the passband limit
    sp = M.design_spec(F.FilterSpec(), plan, "stepped", "chebyshev", 0.0552, 9, widen=k)
    assert 1.5e9 < sp.fc < 2.2e9


def test_check_curve_matches_check_fn():
    mask = M.parse_mask(LP)
    sp = F.FilterSpec("lowpass", "stepped", "chebyshev", 7, 0.05, fc=1.6e9)
    d = F.FilterDesign(sp, None, g_values("chebyshev", 7, 0.05), [], [], [], [], 0.0)
    f = np.linspace(1e6, 4.2e9, 20001)
    a = M.check_fn(mask, d.lumped)
    b = M.check_curve(mask, f, *d.lumped(f))
    assert a.worst == pytest.approx(b.worst, abs=0.05)
    assert M.check_curve(mask, f[f < 3e9], *d.lumped(f[f < 3e9])).worst == -99.0   # limit beyond the sweep


_RES: dict = {}


def search(text, impl=None):
    key = (text, impl)
    if key not in _RES:
        _RES[key] = M.search(M.parse_mask(text), FR4, F.FilterSpec(), impl=impl)
    return _RES[key]


def test_search_with_chosen_topology():
    """Topology given: only order (and approximation) searched; the winner meets the mask in GEM."""
    res = search(LP, "stepped")
    best = res.best
    assert best.impl == "stepped" and best.gem_ok and best.ideal_check.ok(1.0)
    assert best.order == min(c.order for c in res.tried if c.gem_ok)
    f, s11, s21 = best.gem
    assert M.check_curve(res.mask, f, s11, s21).worst == pytest.approx(best.gem_check.worst)
    assert best.loss_db is not None and best.area_mm2 > 0
    assert "Butterworth" in " ".join(res.rejected)              # Butterworth needs too many sections


def test_search_automatic_topology_bandstop():
    res = search(BS)
    assert res.plan.response == "bandstop" and res.best.gem_ok
    assert res.best.design.ok and res.best.design.spec.response == "bandstop"


def test_ranking():
    a = M.Candidate("a", "A", "chebyshev", 0.1, 5, F.FilterSpec(), M.Check(2, []), loss_db=2.0, area_mm2=100)
    b = M.Candidate("b", "B", "chebyshev", 0.1, 5, F.FilterSpec(), M.Check(2, []), loss_db=1.0, area_mm2=900)
    c = M.Candidate("c", "C", "chebyshev", 0.1, 3, F.FilterSpec(), M.Check(2, []), loss_db=5.0, area_mm2=50)
    for x in (a, b, c):
        x.gem_check = M.Check(2.0, [])
    d = M.Candidate("d", "D", "chebyshev", 0.1, 2, F.FilterSpec(), M.Check(2, []), loss_db=0.5)
    d.gem_check = M.Check(-1.0, [])                         # misses the mask in the GEM model
    assert [x.impl for x in sorted([a, b, c, d], key=M._rank)] == ["c", "b", "a", "d"]


def test_cli_mask(tmp_path, capsys):
    from gem.cli import main
    rc = main(["filter", "--mask", LP, "--impl", "stepped", "--sub", "Er=4.4, H=1.6mm, TanD=0.02",
               "-o", str(tmp_path), "--name", "lpm", "--plot"])
    out = capsys.readouterr().out
    assert rc == 0 and "chosen: Stepped impedance" in out
    sch = (tmp_path / "lpm" / "lpm.kicad_sch").read_text()
    assert "Limit mask (margin 1 dB)" in sch and (tmp_path / "lpm" / "wizard_response.png").exists()
    assert main(["filter", "--mask", "S21 >= -1 dB 0..1GHz; S21 <= -30 dB 2GHz..3GHz"]) == 2


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_wizard_mask_mode_smoke(monkeypatch, tmp_path):
    import time
    import tkinter as tk
    from tkinter import messagebox
    from gem.gui.filter_wizard import FilterWizard
    shown = []
    for fn in ("showerror", "showwarning", "showinfo"):
        monkeypatch.setattr(messagebox, fn, lambda *a, fn=fn, **k: shown.append(fn))
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no usable display")
    root.withdraw()
    try:
        w = FilterWizard(root, None, lambda p: None)
        w.top.withdraw()
        w.mode.set("mask")
        w.mode_changed()
        w.txt_mask.delete("1.0", "end")
        w.txt_mask.insert("1.0", LP.replace(";", "\n"))
        root.update()
        assert w.v["type"].get() == "Lowpass" and w.mask is not None
        w.v["impl"].set("Stepped impedance (hi-lo)")
        w.impl_changed()
        w.find_filter()
        t0 = time.time()
        while not w.mask_cands and time.time() - t0 < 120:
            root.update()
            time.sleep(0.05)
        assert w.mask_cands and w.design is w.mask_cands[0].design and "GEM" in w.curves
        assert w.cb_cand.current() == 0 and w.v["order"].get() == str(w.design.spec.order)
        w.out_var.set(str(tmp_path))
        w.name_var.set("m")
        w.export(False)
        assert "Limit mask" in (tmp_path / "m" / "m.kicad_sch").read_text()
        w.mode.set("spec")
        w.mode_changed()
        assert not w.fr_mask.winfo_ismapped()
        w.close()
    finally:
        root.destroy()

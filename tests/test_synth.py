"""Filter wizard (spec §14, M11/M12): prototypes, microstrip synthesis, implementations, export."""
import math
import os
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from gem.design import Substrate
from gem.synth import filter as F
from gem.synth import mstrip as ms
from gem.synth import prototype as P
from gem.synth import report as R

warnings.simplefilter("ignore")
FR4 = Substrate("SUB1", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7, kind="MSUB",
                params={"Er": 4.4, "H": 1.6e-3, "T": 35e-6, "TanD": 0.02, "Cond": 5.8e7})
FR4_LOSSLESS = R.lossless(FR4)


def db(x):
    return 20 * np.log10(np.abs(x) + 1e-15)


_CACHE: dict = {}


def synth(resp, impl, approx, n, ripple=0.1, sub=None, **kw):
    """F.synthesize with a cache (the resonator arrays take ~10 s each)."""
    sub = sub or FR4
    key = (resp, impl, approx, n, ripple, id(sub), repr(sorted(kw.items())))
    if key not in _CACHE:
        _CACHE[key] = F.synthesize(F.FilterSpec(resp, impl, approx, n, ripple, **kw), sub)
    return _CACHE[key]


# ---- prototypes -----------------------------------------------------------------------

def test_butterworth_chebyshev_closed_forms():
    assert P.g_values("butterworth", 3) == pytest.approx([1, 1, 2, 1, 1])
    # Pozar table 8.4, 0.5 dB / Matthaei 0.1 dB
    assert P.g_values("chebyshev", 5, 0.1)[1:4] == pytest.approx([1.1468, 1.3712, 1.9750], abs=2e-4)
    assert P.g_values("chebyshev", 3, 0.5) == pytest.approx([1, 1.5963, 1.0967, 1.5963, 1], abs=2e-4)
    assert P.g_values("chebyshev", 4, 0.5)[-1] == pytest.approx(1.9841, abs=2e-4)     # even order: load


@pytest.mark.parametrize("n", [3, 4, 5, 7, 10])
def test_darlington_ladder_reproduces_closed_forms(n):
    s = np.exp(1j * np.pi * (2 * np.arange(1, n + 1) + n - 1) / (2 * n))
    assert P.ladder(np.real(np.poly(s))) == pytest.approx(P.g_values("butterworth", n)[1:], abs=1e-6)
    if n % 2:
        eps = math.sqrt(10 ** 0.01 - 1)
        a = math.asinh(1 / eps) / n
        th = (2 * np.arange(1, n + 1) - 1) * np.pi / (2 * n)
        poles = -math.sinh(a) * np.sin(th) + 1j * math.cosh(a) * np.cos(th)
        assert P.ladder(np.real(np.poly(poles))) == pytest.approx(P.g_values("chebyshev", n, 0.1)[1:], abs=1e-4)


@pytest.mark.parametrize("approx", ["bessel", "gaussian", "linphase05", "linphase005"])
@pytest.mark.parametrize("n", [2, 3, 5, 8])
def test_allpole_prototypes_are_3db_normalised(approx, n):
    g = P.g_values(approx, n)
    s11, s21 = P.ladder_response(g, np.array([1e-6, 1.0]))
    assert abs(s21[0]) == pytest.approx(1, abs=1e-6)
    assert db(s21[1]) == pytest.approx(-3.0103, abs=0.02)
    assert g[-1] == pytest.approx(1, abs=1e-6)


def test_bessel_table_values():
    # Bessel (maximally flat delay), -3 dB at 1 rad/s, doubly terminated (Zverev / Williams)
    assert P.g_values("bessel", 3)[1:4] == pytest.approx([2.2034, 0.9705, 0.3374], abs=2e-4)
    assert P.g_values("bessel", 5)[1:6] == pytest.approx([2.2582, 1.1110, 0.8040, 0.5072, 0.1743], abs=2e-4)


def test_gaussian_magnitude():
    n = 6
    e = P.norm_3db(P.gaussian_e(n))
    g = P.ladder(e)
    w = np.linspace(0.05, 2, 40)
    _, s21 = P.ladder_response([1.0] + g, w)
    assert np.abs(s21) == pytest.approx(1 / np.abs(np.polyval(e / e[-1], 1j * w)), rel=1e-6)


@pytest.mark.parametrize("eps", [0.5, 0.05])
@pytest.mark.parametrize("n", [3, 6, 9])
def test_linear_phase_is_equiripple(eps, n):
    e = P.linphase_e(n, eps)
    w = np.linspace(1e-3, 20, 40000)
    err = np.degrees(np.unwrap(np.angle(np.polyval(e, 1j * w))) - w)
    inside = w < w[np.argmax(np.abs(err) > eps * 1.03)]
    seg = err[inside]
    assert np.max(np.abs(seg)) <= eps * 1.03
    ext = np.sum(np.diff(np.sign(np.diff(seg))) != 0)
    assert ext == n                                    # n equal-height extrema (Chebyshev alternation)
    peaks = np.abs(seg[1:-1][np.diff(np.sign(np.diff(seg))) != 0])
    assert peaks.min() > 0.95 * eps


# ---- microstrip synthesis ---------------------------------------------------------------

def test_width_and_coupled_lines_round_trip():
    w = ms.width(50, FR4, 2e9)
    assert w == pytest.approx(3.02e-3, rel=0.01)       # cf. examples (3.02 mm on 1.6 mm FR4)
    assert ms.line(w, FR4, 2e9)[0] == pytest.approx(50, abs=1e-6)
    W, S = ms.coupled_ws(70, 37, FR4, 2e9)
    ze, zo, _, _ = ms.coupled(W, S, FR4, 2e9)
    assert (ze, zo) == pytest.approx((70, 37), abs=1e-3)
    with pytest.raises(ms.SynthError, match="too tight"):
        ms.coupled_ws(120, 25, FR4, 2e9)
    s = ms.gap_for_cs(30e-15, w, FR4, 2e9)
    assert ms.gap_shunt_c(w, s, FR4, 2e9)[0] == pytest.approx(30e-15, rel=1e-6)


def test_stub_solve_with_tee_junction():
    ws = ms.width(30, FR4, 1.5e9)
    wh = ms.width(120, FR4, 1.5e9)
    y = ms.open_stub_y(ws, FR4, 1.5e9)
    L = ms.solve_stub(y, wh, wh, ws, FR4, 1.5e9, 0.02, 9e-3)
    assert ms.tee_shunt_b(wh, wh, ws, y(L), FR4, 1.5e9) == pytest.approx(0.02, abs=1e-8)


# ---- implementations ------------------------------------------------------------------

CASES = [
    ("lowpass", "stepped", dict(fc=1.5e9), 5),
    ("lowpass", "stubs", dict(fc=1.5e9), 5),
    ("lowpass", "radial", dict(fc=1.5e9), 5),
    ("highpass", "stubs", dict(fc=1e9), 5),
    ("bandpass", "coupled", dict(f0=2e9, bw=0.2e9), 4),
    ("bandpass", "hairpin", dict(f0=2e9, bw=0.2e9), 4),
    ("bandpass", "interdigital", dict(f0=2e9, bw=0.2e9), 5),
    ("bandpass", "stubs", dict(f0=2e9, bw=0.8e9, options={"h": 0.5}), 5),
    ("bandstop", "stubs", dict(f0=2e9, bw=1e9), 5),
]


@pytest.mark.parametrize("resp,impl,kw,n", CASES)
def test_gem_model_follows_the_ideal_design(resp, impl, kw, n):
    """Closed-form corrections: the generated chain on GEM's circuit models (lossless) puts the
    -3 dB edges where the ideal distributed model has them."""
    d = synth(resp, impl, "chebyshev", n, 0.1, FR4_LOSSLESS, **kw)
    assert d.ok, d.diags
    start, stop, step = F.sweep_for(d)
    f, _, s21, diags = R.gem_response(d, start, stop, step / 2)
    assert not [x for x in diags if x.level == "error"]
    ideal = F.edges_3db(f, d.ideal_response(f)[1])
    gem = F.edges_3db(f, s21)
    tol = {"hairpin": 0.01, "interdigital": 0.01, "stubs": 0.035 if resp == "bandpass" else 0.025}.get(impl, 0.025)
    k = 1 if resp in ("lowpass", "highpass") else 2        # passband edge(s), not stopband re-entries
    assert len(gem) >= k
    for a, b in zip(ideal[:k], gem[:k]):
        assert b == pytest.approx(a, rel=tol)
    if resp in ("bandpass", "bandstop"):
        assert (gem[0] + gem[1]) / 2 == pytest.approx((ideal[0] + ideal[1]) / 2, rel=0.01)


def test_ideal_models_track_the_prototype():
    for resp, impl, kw, n in CASES:
        d = synth(resp, impl, "butterworth", 3, 0.1, FR4, **kw)
        assert d.ok, (impl, d.diags)
        note = [x.message for x in d.diags if "ideal distributed model" in x.message]
        assert note, impl


@pytest.mark.parametrize("impl,n", [("hairpin", 4), ("interdigital", 5)])
def test_resonator_arrays_match_the_prototype(impl, n):
    """One coupled block over all lines, Dishal steps and the final tuning: the GEM model (lossless)
    has the prototype's band edges and return loss."""
    d = synth("bandpass", impl, "chebyshev", n, 0.1, FR4_LOSSLESS, f0=2e9, bw=0.2e9)
    assert d.ok, d.diags
    f, s11, s21, _ = R.gem_response(d, 1.7e9, 2.3e9, 1e6)
    lum = F.edges_3db(f, d.lumped(f)[1])
    gem = F.edges_3db(f, s21)
    assert gem[0] == pytest.approx(lum[0], rel=0.005) and gem[1] == pytest.approx(lum[1], rel=0.005)
    band = (f >= 1.905e9) & (f <= 2.095e9)
    assert db(s11[band]).max() < -11
    assert any("final tuning" in x.message for x in d.diags)
    from gem.synth.chain import Array, walk
    assert isinstance(d.parts, Array)
    blocks = [p for p in walk(d.parts) if p.etype.startswith("MCLIN")]
    assert max(int(p.etype[5:] or 2) for p in blocks) == (2 * n if impl == "hairpin" else n)


def test_resonator_array_zr_choice_and_cancel():
    d = synth("bandpass", "hairpin", "chebyshev", 4, 0.1, FR4, f0=2e9, bw=0.2e9)
    assert any("chosen automatically" in x.message for x in d.diags)
    d = synth("bandpass", "hairpin", "chebyshev", 4, 0.1, FR4, f0=2e9, bw=0.2e9, options={"Zr": 50.0})
    assert not d.ok and "cannot reach Qe" in d.diags[0].message

    class Stop(Exception):
        pass

    def progress(text):
        raise Stop
    with pytest.raises(Stop):
        F.synthesize(F.FilterSpec("bandpass", "interdigital", "chebyshev", 3, f0=2e9, bw=0.2e9), FR4,
                     progress=progress)


def test_spec_errors_and_rules():
    with pytest.raises(F.FilterError, match="even-order Chebyshev"):
        F.synthesize(F.FilterSpec("lowpass", "stepped", "chebyshev", 4, fc=1e9), FR4)
    d = F.synthesize(F.FilterSpec("bandpass", "coupled", "chebyshev", 4, f0=2e9, bw=0.2e9), FR4)
    assert d.ok                                         # even order fine: last inverter uses g(n+1)
    d = F.synthesize(F.FilterSpec("lowpass", "stepped", "bessel", 4, fc=1e9), FR4)
    assert d.ok                                         # g(n+1) = 1
    d = F.synthesize(F.FilterSpec("bandpass", "gap", "chebyshev", 3, f0=2e9, bw=0.1e9), FR4)
    assert not d.ok and "end coupling" in d.diags[0].message
    with pytest.raises(F.FilterError, match="unknown option"):
        F.parse_options(F.get("lowpass", "stubs"), {"Zx": "1"})
    assert F.parse_options(F.get("lowpass", "stubs"), {"zh": "100"})["Zh"] == 100
    with pytest.raises(F.FilterError, match="unknown lowpass implementation"):
        F.get("lp", "hairpin")
    d = F.synthesize(F.FilterSpec("lowpass", "stepped", "chebyshev", 5, fc=1.5e9, w_min=0.5e-3), FR4)
    assert any(x.level == "warning" and "minimum width" in x.message for x in d.diags)


def test_end_coupled_on_thin_high_er_substrate():
    sub = Substrate("SUB1", 10.2, 0.254e-3, 17e-6, 0.0, 1e12)
    d = F.synthesize(F.FilterSpec("bandpass", "gap", "chebyshev", 3, 0.1, f0=10e9, bw=0.1e9), sub)
    assert d.ok, d.diags
    f, _, s21, _ = R.gem_response(d, 9.5e9, 10.5e9, 0.5e6)
    e = F.edges_3db(f, s21)
    ideal = F.edges_3db(f, d.ideal_response(f)[1])
    assert (e[0] + e[1]) / 2 == pytest.approx((ideal[0] + ideal[1]) / 2, rel=0.005)


def test_layout_of_generated_chains_is_clean():
    from gem.layout.placer import place
    for resp, impl, kw, n in CASES:
        d = synth(resp, impl, "chebyshev", n, 0.1, FR4, **kw)
        design, diags = d.gem_design("t")
        lay, ld = place(design)
        assert lay is not None, (impl, ld)
        bad = [str(x) for x in diags + ld if x.level in ("error", "warning") and "overlap" not in x.message]
        assert not bad, (impl, bad)


@pytest.mark.skipif(not shutil.which("kicad-cli"), reason="needs kicad-cli")
def test_exported_schematic_loads_as_the_same_circuit(tmp_path):
    from gem.circuit.engine import simulate
    from gem.kicad import load_schematic
    for resp, impl, kw, n in (CASES[1], CASES[5], CASES[6]):
        d = synth(resp, impl, "chebyshev", n, 0.1, FR4, **kw)
        path = d.write(tmp_path / impl, impl)
        assert (tmp_path / impl / "sym-lib-table").exists()
        d1, g1 = load_schematic(path)
        d2, _ = d.gem_design(impl)
        assert not [x for x in g1 if x.level != "info"]
        n1, _ = simulate(d1)
        n2, _ = simulate(d2)
        assert np.max(np.abs(n1.s - n2.s)) < 1e-9


def test_cli_filter(tmp_path, capsys):
    from gem.cli import main
    assert main(["filter", "--list"]) == 0
    assert "bandpass/hairpin" in capsys.readouterr().out
    rc = main(["filter", "--type", "bp", "--impl", "coupled", "--f0", "2GHz", "--bw", "10%", "-n", "3",
               "--sub", "Er=4.4, H=1.6mm, TanD=0", "--no-write"])
    out = capsys.readouterr().out
    assert rc == 0 and "J01/Y0" in out and "GEM circuit" in out
    rc = main(["filter", "--type", "lp", "--impl", "stubs", "--fc", "1.5GHz", "--opt", "Zs=25", "-o", str(tmp_path),
               "--name", "lpf", "--plot"])
    assert rc == 0 and (tmp_path / "lpf" / "lpf.kicad_sch").exists()
    assert (tmp_path / "lpf" / "wizard_response.png").exists()
    assert main(["filter", "--type", "lp", "--impl", "stepped", "-n", "4"]) == 2      # even Chebyshev ladder


@pytest.mark.skipif(not os.environ.get("DISPLAY") or sys.platform != "linux", reason="needs a display")
def test_wizard_window_smoke(monkeypatch, tmp_path):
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
    opened = []
    try:
        w = FilterWizard(root, lambda: ("MSUB", {"Er": "3.5", "H": "0.8mm", "T": "35um", "TanD": "0.002"}),
                         opened.append)
        w.top.withdraw()
        w.v["type"].set("Bandpass")
        w.type_changed()
        w.v["impl"].set("Edge-coupled (parallel λ/2)")
        w.impl_changed()
        w.schedule(0)
        t0 = time.time()
        while (w.design is None or "GEM" not in w.curves) and time.time() - t0 < 60:
            root.update()
            time.sleep(0.05)
        assert w.design is not None and w.design.ok and w.design.sub.er == 3.5
        assert "GEM" in w.curves and "J01/Y0" in w.txt_table.get("1.0", "end")
        w.out_var.set(str(tmp_path))
        w.name_var.set("bpf")
        w.export(True)
        assert opened and opened[0].exists() and shown == []
        w.v["order"].set("x")
        w.synthesize()
        assert "order" in w.msg.get("1.0", "end")
        w.close()
    finally:
        root.destroy()

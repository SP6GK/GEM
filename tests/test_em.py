import math
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from gem.em.openems import _line_mean, _waves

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
def test_line_mean_ignores_isolated_runs():
    """A port isolated from the excited one measures noise as its line impedance (V12 at 1 GHz: 35-80 ohm)."""
    f = np.ones(3)
    excited = (False, 51.3 * f, 21j * f, 1.0 * f)
    good = (True, 50.5 * f, 20j * f, 1e-1 * f)
    isolated = (True, np.array([50.5, 80, 35]), np.array([20j, 35j, 5j]), np.array([1e-1, 1e-6, 1e-6]))
    z, gamma = _line_mean([excited, good, isolated])
    assert np.allclose(z, 50.5, rtol=1e-3) and np.allclose(gamma, 20j, rtol=1e-3)
    z, _ = _line_mean([excited])                     # only its own run: nothing else to use
    assert np.allclose(z, 51.3)
    z, _ = _line_mean([excited, (True, 50.5 * f, 20j * f, 0 * f)])     # no signal at all: finite
    assert np.all(np.isfinite(z))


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
    assert z0 == pytest.approx(50.4, rel=0.05)      # fast mode, single mid-band point (6 GHz sweep: ~52 ohm)
    cn, _ = circuit(d)
    k = np.argmin(abs(net.f - 1e9))
    assert abs(np.angle(net.s[k, 1, 0] / cn.s[k, 1, 0], deg=True)) < 3
    assert net.s_db[k, 0, 0] < -20


def test_gap_mesh_refinement():
    """GapCells uniform cells across a gap narrower than H; z graded to the finest cell at the copper."""
    import importlib.util
    pytest.importorskip("CSXCAD")
    spec = importlib.util.spec_from_file_location("gap_sweep", Path(__file__).resolve().parents[1] / "tools" / "gap_sweep.py")
    gs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gs)
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = gs.gap_design(4.4, 1.0, 0.2)               # W = H = 1.6 mm, S = 0.32 mm
    lay, _ = place(d)
    x_gap = (gs.LF * 1e3, gs.LF * 1e3 + 0.32)       # gap between the TL1 and TL2 copper (mm)
    for cells in (4, 6):
        d.em_setup.gap_cells = cells
        pl, _ = plan(d, lay)
        x = pl.lines["x"]
        inside = x[(x > x_gap[0] + 1e-6) & (x < x_gap[1] - 1e-6)]
        assert len(inside) + 1 >= cells             # at least `cells` cells across the gap
        dz = np.diff(pl.lines["z"])
        k = int(np.argmin(abs(pl.lines["z"] - 1.6)))
        assert min(dz[k - 1], dz[k]) == pytest.approx(0.32 / cells, rel=0.05)


def test_thick_metal_keeps_top_face_line():
    """Metal=thick: a z line at H+T survives merging even when T < finest cell / 4."""
    import importlib.util
    pytest.importorskip("CSXCAD")
    spec = importlib.util.spec_from_file_location("gap_sweep", Path(__file__).resolve().parents[1] / "tools" / "gap_sweep.py")
    gs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gs)
    from gem.em.openems import plan
    from gem.layout.placer import place
    d = gs.gap_design(4.4, 1.0, 1.0, t=35e-6)      # wide gap: finest cell 0.4 mm >> 4*T
    lay, _ = place(d)
    z = plan(d, lay)[0].lines["z"]
    assert np.min(np.abs(z - 1.635)) < 1e-6 and np.min(np.abs(z - 1.6)) < 1e-6
    d.em_setup.metal_model = "sheet"
    z = plan(d, lay)[0].lines["z"]
    assert np.min(np.abs(z - 1.635)) > 1e-3


def test_em_port_reference_non_50_ohm_line(tmp_path):
    """A ~94 ohm line between 50 ohm PORTs: passive ports are matched to the *line*, so the waves
    must be line-referenced and renormalised (M7 fix). Check energy and the textbook mismatch."""
    pytest.importorskip("openEMS")
    from gem.design import Design, Element, EMSetup, Net, Port, Substrate, Sweep
    from gem.em.openems import plan, simulate
    from gem.layout.placer import place
    h = 1.6e-3
    sub = Substrate("SUB1", 4.4, h, 0.0, 0.0, 5.8e7)
    els = [Element("TL1", "MLIN", {"W": 0.8e-3, "L": 30e-3}, {"1": "a", "2": "b"}, "SUB1")]
    nets = {"a": Net("a", [("P1", "1"), ("TL1", "1")]), "b": Net("b", [("TL1", "2"), ("P2", "1")])}
    d = Design("st", {"SUB1": sub}, els, nets, [Port(1, "P1", 50.0, "a"), Port(2, "P2", 50.0, "b")],
               Sweep(300e6, 2e9, 18), EMSetup(losses=False))
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    lines = {}
    net, _ = simulate(d, lay, pl, tmp_path, progress=lambda *a: None, port_lines=lines)
    power = np.abs(net.s[:, 0, 0]) ** 2 + np.abs(net.s[:, 1, 0]) ** 2
    inband = net.f < 1.7e9                                    # fast mode truncates near f_stop
    assert np.median(abs(power - 1)) < 0.03 and np.all(abs(power[inband] - 1) < 0.06)   # was ~0.1 before
    z = float(np.median(np.real(lines[2][0])))
    assert 85 < z < 105
    gmax = (z ** 2 - 50 ** 2) / (z ** 2 + 50 ** 2)          # peak |S11| of a mismatched lossless line
    assert np.abs(net.s[:, 0, 0]).max() == pytest.approx(gmax, abs=0.05)


def test_field_frequency_parsing():
    from gem.design import Sweep
    from gem.em.fields import parse_freqs
    sw = Sweep(10e6, 3e9, 300)
    assert parse_freqs(None, sw) == [] and parse_freqs("off", sw) == []
    assert parse_freqs("on", sw) == [pytest.approx(1.505e9)]
    assert parse_freqs("2.4GHz, 2GHz 2GHz", sw) == [2e9, 2.4e9]
    assert parse_freqs("900", sw) == [900e6]                 # bare number = MHz


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
def test_v1_field_dumps_current_and_e_level(tmp_path):
    """Fast EM run with field dumps (spec §8.6): on the matched 50 ohm line with 1 W available the
    current across the strip is sqrt(2 P / Z) = 0.2 A and E under the strip about V / H."""
    import warnings
    from gem.em.fields import load, write_pngs
    from gem.em.openems import plan, simulate
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    warnings.simplefilter("ignore")
    d, _ = load_schematic(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch")
    d.em_setup.excite, d.em_setup.fields, d.em_setup.animate = "1", "1GHz 2GHz", True
    lay, _ = place(d)
    pl, _ = plan(d, lay, fast=True)
    assert pl.field_f == [1e9, 2e9] and set(pl.field_z) == {"Jcu", "Esub", "Eair"} and pl.animate
    net, diags = simulate(d, lay, pl, tmp_path / "em", progress=lambda m: None)
    fs = load(tmp_path / "em")
    assert fs.ports == [1] and fs.available(1) == ["Jcu", "Esub", "Eair"]
    x, y, J = fs.plane("Jcu", 1, 1e9)
    k = np.argmin(abs(x - 25.0))
    assert abs(np.trapezoid(J[0, k, :], y * 1e-3)) == pytest.approx(0.2, rel=0.06)
    x, y, E = fs.plane("Esub", 1, 1e9)
    assert abs(E[2, np.argmin(abs(x - 25.0)), np.argmin(abs(y))]) == pytest.approx(10 / 1.6e-3, rel=0.1)
    pngs = write_pngs(tmp_path / "em", tmp_path / "fields")
    assert len(pngs) == 6 and all(p.stat().st_size > 10_000 for p in pngs)
    # instantaneous field = travelling wave: the phase of Ez along the strip (forward + backward wave
    # fit) gives the same eps_eff as the S21 phase of the same run (fast mesh: 2 GHz, 1 %)
    from scipy.optimize import minimize_scalar
    from gem.em.fields import instant, instant_source, write_animations
    x, y, ez = instant_source(fs, "Esub", 1, 2e9)
    sel = (x > 0) & (x < 50)
    xs, v = x[sel] * 1e-3, ez[sel, np.argmin(abs(y))]

    def resid(b):
        m = np.stack([np.exp(-1j * b * xs), np.exp(1j * b * xs)], 1)
        return np.linalg.norm(m @ np.linalg.lstsq(m, v, rcond=None)[0] - v)
    k0 = 2 * np.pi * 2e9 / 299792458
    beta = minimize_scalar(resid, bounds=(1.5 * k0, 2.2 * k0), method="bounded").x
    ke = np.argmin(abs(net.f - 2e9))
    ee_s21 = (-np.unwrap(np.angle(net.s[:, 1, 0]))[ke] / (k0 * 0.05)) ** 2
    assert (beta / k0) ** 2 == pytest.approx(ee_s21, rel=0.01)
    assert np.allclose(instant(ez, 0.0), ez.real) and np.allclose(instant(ez, np.pi / 2), -ez.imag)
    gifs = write_animations(tmp_path / "em", tmp_path / "fields", frames=4)
    from PIL import Image
    assert len(gifs) == 6 and all(Image.open(g).n_frames == 4 for g in gifs)


def test_animate_implies_field_dumps_at_centre():
    """EMSETUP Animate without Fields saves the fields at the sweep centre (info, no error)."""
    from gem.em.openems import plan
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    d, _ = load_schematic(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch")
    d.em_setup.animate = True
    lay, _ = place(d)
    pl, diags = plan(d, lay, fast=True)
    sw = d.sweep
    assert pl.animate and pl.field_f == [0.5 * (sw.start + sw.stop)]
    assert any("Animate needs field dumps" in str(x) for x in diags)


class _FakeFDTD:
    """openEMS object of which some engines cannot be used."""
    def __init__(self, *broken):
        self.broken, self.calls = broken, []

    def Run(self, path, engine=None, **kw):
        self.calls.append(engine)
        if engine in self.broken:
            print("GPU_Backend::New: Warning: no GPU plugin in /x\nSetupFDTD: Error: no usable device", flush=True)
            return 2


def test_engine_choice_and_fallback(tmp_path, capsys):
    from gem.em.engine import fallback_warning, run_fdtd
    f = _FakeFDTD("gpu")
    assert run_fdtd(f, tmp_path, "standard", tmp_path / "log") == "standard" and f.calls == [None]
    assert run_fdtd(f, tmp_path, "newcpu", tmp_path / "log") == "newcpu" and f.calls[-1] == "cpu"
    capsys.readouterr()
    assert run_fdtd(f, tmp_path, "gpu", tmp_path / "log") == "standard" and f.calls[-2:] == ["gpu", "fastest"]
    (tmp_path / "log").write_text(capsys.readouterr().out)
    w = fallback_warning("gpu", tmp_path / "log")
    assert "no GPU plugin in /x" in w.message and "standard engine was used" in w.message
    with pytest.raises(RuntimeError, match="could not set up"):
        run_fdtd(_FakeFDTD("gpu", "fastest"), tmp_path, "gpu", tmp_path / "log")


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
@pytest.mark.parametrize("engine", ["newcpu", "gpu"])
def test_engines_give_the_same_s_parameters(tmp_path, engine):
    """newcpu, and gpu (without a GPU: its fallback), against the standard engine."""
    from gem.em.openems import plan, simulate
    from gem.kicad import load_schematic
    from gem.layout.placer import place
    from gem.options import apply_overrides
    s = {}
    for e in ("standard", engine):
        d, _ = load_schematic(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch")
        apply_overrides(d, [f"EM: Engine={e}"])
        assert d.em_setup.engine == e
        lay, _ = place(d)
        pl, _ = plan(d, lay, fast=True)
        net, diags = simulate(d, lay, pl, tmp_path / e, progress=lambda *a: None)
        s[e] = net.s[net.f > 0.1 * net.f[-1]]
    assert abs(s[engine] - s["standard"]).max() < 1e-4

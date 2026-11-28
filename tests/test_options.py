"""Run-option overrides and CLI flags (spec §4.4, M8)."""
import pytest

from gem.cli import main
from gem.kicad import parse_netlist
from gem.options import apply_overrides, parse_override
from gem.results import PlotOptions, parse_traces
from netlist_util import simple_line


def design():
    d, _ = parse_netlist(simple_line(), name="t")
    return d


def errors(diags):
    return [str(x) for x in diags if x.level == "error"]


def test_parse_override_forms():
    assert parse_override("SP: Stop=6GHz, Points=11") == ("SP", {"Stop": "6GHz", "Points": "11"})
    assert parse_override("TL1.L=20mm") == ("TL1", {"L": "20mm"})
    with pytest.raises(ValueError):
        parse_override("Stop=6GHz")


def test_sweep_overrides_keep_step():
    d = design()
    assert not errors(apply_overrides(d, ["SP: Stop=6GHz"]))
    assert d.sweep.stop == 6e9 and d.sweep.points == 600              # 10 MHz step kept
    assert not errors(apply_overrides(d, ["SP: Points=11", "SP: Model=ideal"]))
    assert d.sweep.points == 11 and d.sweep.model == "ideal"
    assert not errors(apply_overrides(d, ["SP: Step=5MHz"]))
    assert d.sweep.points == 1199
    e = errors(apply_overrides(d, ["SP: Stop=1MHz"]))
    assert e and "SP" in e[0] and "Stop" in e[0]


def test_em_substrate_element_overrides():
    d = design()
    assert not errors(apply_overrides(d, ["EM: MeshRes=30, Metal=thick, Ftand=2GHz", "EM: Ftand=default"]))
    assert d.em_setup.mesh_res == 30 and d.em_setup.metal_model == "thick" and d.em_setup.f_tand is None
    assert not errors(apply_overrides(d, ["SUB: Er=4.3", "TL1: L=21mm"]))
    assert d.substrates["SUB1"].er == 4.3 and d.element("TL1").params["L"] == pytest.approx(0.021)
    # unknown names are reported with the target and the valid choices
    e = errors(apply_overrides(d, ["TL1: Q=1", "TL9: L=1mm", "SUB1: dEr=-3"]))
    assert "TL1" in e[0] and "valid: W, L" in e[0] and "TL9" in e[1] and "dEr" in e[2]


def test_switch_to_wideband_substrate_and_back():
    d = design()
    assert not errors(apply_overrides(d, ["SUB: Type=MSUBW, Fref=2GHz"]))
    s = d.substrates["SUB1"]
    assert s.kind == "MSUBW" and s.dielectric is not None and s.dielectric.f_ref == 2e9
    assert float(s.er_f(2e9)) == pytest.approx(4.4, rel=1e-3)
    assert not errors(apply_overrides(d, ["SUB: Type=MSUB"]))
    assert d.substrates["SUB1"].dielectric is None


def test_traces_and_plot_options():
    assert parse_traces(["S11", "s21", "S3,2"], 3) == [(0, 0), (1, 0), (2, 1)]
    assert len(parse_traces(["all"], 2)) == 4
    with pytest.raises(ValueError, match="port"):
        parse_traces(["S31"], 2)
    assert "gd" in PlotOptions.KINDS


def test_cli_flags_reach_the_simulation(tmp_path, capsys):
    import shutil
    from pathlib import Path
    src = Path(__file__).resolve().parents[1] / "examples" / "V2_open_stub" / "V2_open_stub.kicad_sch"
    if not shutil.which("kicad-cli"):
        pytest.skip("kicad-cli not available")
    out = tmp_path / "o"
    rc = main(["sim", "--no-show", "--fstop", "2GHz", "--points", "41", "--set", "SUB: Er=4.3",
               "--plots", "db,gd", "--traces", "S21", "--out", str(out), str(src)])
    assert rc == 0
    txt = (out / "circuit.s2p").read_text()
    rows = [ln for ln in txt.splitlines() if ln and ln[0].isdigit()]
    assert len(rows) == 41
    assert (out / "plots" / "s_params.png").exists() and not (out / "plots" / "smith.png").exists()
    assert main(["check", "--set", "TL9: L=1mm", "--out", str(out), str(src)]) == 1
    assert "unknown target 'TL9'" in capsys.readouterr().out

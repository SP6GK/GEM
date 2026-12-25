"""Import the generated example schematics through kicad-cli (integration)."""
import shutil
from pathlib import Path

import pytest

from gem.checks import check_design
from gem.kicad import load_schematic

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
pytestmark = pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")


def load(name):
    d, diags = load_schematic(EXAMPLES / name / f"{name}.kicad_sch")
    return d, diags + check_design(d)


ANTENNAS = ("V23_patch_2g4", "V24_dipole_2g4", "V25_dipole_air")
ANTENNAS_2 = {"V36_bowtie_2g4": (1.2e9, 3.6e9), "V37_yagi_2g4": (1.2e9, 3.6e9), "V38_lpda_1g5_3g": (0.75e9, 3.75e9)}
MATCHES = ("V34_pa_input", "V35_pa_output", "V39_pa_lines_in", "V40_pa_lines_out")


@pytest.mark.parametrize("name", ANTENNAS)
def test_antenna_example_is_clean(name):
    """Antenna-wizard examples (M18): open-board EMSETUP, sweep 0.5-1.5 f0, far field on."""
    d, diags = load(name)
    assert [str(x) for x in diags if x.level in ("error", "warning")] == []
    em = d.em_setup
    assert em.ground == ("board" if "patch" in name else "none") and em.far_field == "on"
    f0 = 3e9 if name == "V25_dipole_air" else 2.4e9
    assert d.sweep.start == pytest.approx(0.5 * f0) and d.sweep.stop == pytest.approx(1.5 * f0)
    assert (not em.losses) == (name == "V25_dipole_air")


@pytest.mark.parametrize("name", ANTENNAS_2)
def test_printed_antenna_example_is_clean(name):
    """Bow-tie, Yagi and log-periodic examples (M21): no ground plane, far field on."""
    d, diags = load(name)
    assert [str(x) for x in diags if x.level in ("error", "warning")] == []
    assert d.em_setup.ground == "none" and d.em_setup.far_field
    assert (d.sweep.start, d.sweep.stop) == pytest.approx(ANTENNAS_2[name])


@pytest.mark.parametrize("name", sorted(p.name for p in EXAMPLES.iterdir() if p.is_dir() and p.name not in (*ANTENNAS, *ANTENNAS_2, *MATCHES)))
def test_example_is_clean(name):
    d, diags = load(name)
    assert [str(x) for x in diags if x.level in ("error", "warning")] == []
    assert d.substrates["SUB1"].er == 4.4
    assert (d.sweep.stop - d.sweep.start) / (d.sweep.points - 1) == pytest.approx(10e6)   # 10 MHz step
    assert d.sweep.stop in (3e9, 4e9, 4.5e9, 6e9)


@pytest.mark.parametrize("name", MATCHES)
def test_matching_example_is_clean(name):
    """Transistor matching networks (M22): RO4350B, sweep to twice the band."""
    d, diags = load(name)
    assert [str(x) for x in diags if x.level in ("error", "warning")] == []
    assert d.substrates["SUB1"].er == 3.66 and d.sweep.stop == pytest.approx(3.76e9)
    assert sum(e.type == "C" for e in d.elements) == (1 if "lines" in name else 4) and len(d.ports) == 2


def test_v5_branchline_topology():
    d, _ = load("V5_branchline")
    assert [p.number for p in d.ports] == [1, 2, 3, 4]
    assert len([e for e in d.elements if e.type == "MTEE"]) == 4
    net = lambda ref, pin: set(d.nets[d.element(ref).pins[pin]].nodes)  # noqa: E731
    assert net("TE1", "3") == {("TE1", "3"), ("TL7", "2")}
    assert net("TE3", "1") == {("TE3", "1"), ("TL6", "2")}
    assert d.element("TE1").params["Flip"] == 1 and d.element("TE4").params["Flip"] == 0


def test_v4_coupled_chain():
    d, _ = load("V4_coupled_bpf")
    for a, b in (("CL1", "CL2"), ("CL2", "CL3"), ("CL3", "CL4")):
        assert d.element(a).pins["3"] == d.element(b).pins["1"]
    assert sum(e.type == "MOPEN" for e in d.elements) == 8

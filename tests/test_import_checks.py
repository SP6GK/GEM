import pytest

from gem.checks import check_design
from gem.design import Design
from gem.kicad import parse_netlist
from netlist_util import SUB, make_netlist, simple_line


def load(xml):
    d, diags = parse_netlist(xml, name="t")
    return d, diags + check_design(d)


def msgs(diags, level=None):
    return [str(x) for x in diags if level is None or x.level == level]


def test_simple_line_clean():
    d, diags = load(simple_line())
    assert msgs(diags) == []
    assert d.substrates["SUB1"].h == pytest.approx(1.6e-3)
    assert [p.number for p in d.ports] == [1, 2]
    tl = d.element("TL1")
    assert tl.subst == "SUB1" and tl.pins == {"1": "IN", "2": "OUT"}   # '/' prefix stripped


def test_param_error_names_ref():
    _, diags = load(simple_line(line="W=3mm"))
    assert any("TL1" in m and "missing required parameter 'L'" in m for m in msgs(diags, "error"))


def test_value_and_field_conflict():
    xml = make_netlist([SUB, ("TL1", "MLIN", "W=3mm, L=10mm", {"L": "12mm"})], {})
    _, diags = load(xml)
    assert any("given in Value" in m for m in msgs(diags, "error"))


def test_field_supplies_param():
    xml = make_netlist([SUB, ("TL1", "MLIN", "W=3mm", {"L": "12mm"})], {})
    d, _ = load(xml)
    assert d.element("TL1").params["L"] == pytest.approx(12e-3)


def test_gemtype_override_and_device_resistor():
    xml = make_netlist([SUB, ("X1", "mylib:FancyLine", "W=3mm, L=10mm", {"GemType": "MLIN"}),
                        ("R1", "Device:R", "4k7")], {})
    d, _ = load(xml)
    assert d.element("X1").type == "MLIN"
    assert d.element("R1").params == {"R": 4700.0}


def test_unsupported_symbol():
    _, diags = load(make_netlist([SUB, ("U1", "Amplifier:LM358", "LM358")], {}))
    assert any("unsupported symbol" in m for m in msgs(diags, "error"))


def test_three_microstrip_pins_on_one_net():
    xml = simple_line(extra_comps=[("TL2", "MLIN", "W=3.02mm, L=10mm"), ("TL3", "MLIN", "W=3.02mm, L=10mm")],
                      extra_nets={"/OUT": [("TL1", "2"), ("TL2", "1"), ("TL3", "1")]})
    _, diags = load(xml)
    errs = msgs(diags, "error")
    assert any("use MTEE/MCROSS" in m for m in errs)
    assert any("P2" in m and "not connected" in m for m in errs)


def test_width_mismatch_warning():
    comps = [SUB, ("P1", "PORT", "Num=1"), ("TL1", "MLIN", "W=3mm, L=20mm"), ("TL2", "MLIN", "W=1mm, L=20mm")]
    nets = {"A": [("P1", "1"), ("TL1", "1")], "B": [("TL1", "2"), ("TL2", "1")]}
    _, diags = load(make_netlist(comps, nets))
    assert any("width mismatch" in m and "MSTEP" in m for m in msgs(diags, "warning"))
    assert any("TL2" in m and "add MOPEN" in m for m in msgs(diags, "warning"))   # TL2.2 open


def test_port_rules():
    comps = [SUB, ("P1", "PORT", "Num=1"), ("P3", "PORT", "Num=3"), ("TL1", "MLIN", "W=3mm, L=20mm")]
    _, diags = load(make_netlist(comps, {"A": [("P1", "1"), ("TL1", "1")]}))
    errs = msgs(diags, "error")
    assert any("PORT numbers must be 1..2" in m for m in errs)
    assert any("P3" in m and "not connected" in m for m in errs)


def test_port_on_ground_and_duplicate_num():
    comps = [SUB, ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=1")]
    _, diags = load(make_netlist(comps, {"GND": [("P1", "1")]}))
    errs = msgs(diags, "error")
    assert any("connected to ground" in m for m in errs)
    assert any("duplicate PORT Num" in m for m in errs)


def test_microstrip_pin_on_ground_is_error():
    xml = simple_line(extra_comps=[("TL2", "MLIN", "W=3mm, L=10mm")],
                      extra_nets={"GND": [("TL2", "1")], "X": [("TL2", "2")]})
    _, diags = load(xml)
    assert any("through MVIA" in m for m in msgs(diags, "error"))


def test_em_port_line_too_short():
    _, diags = load(simple_line(line="W=3.02mm, L=10mm"))
    assert any("EM:" in m and "port minimum" in m for m in msgs(diags, "warning"))


def test_em_circuit_only_info_and_substrate_errors():
    xml = simple_line(extra_comps=[("R1", "Device:R", "50")],
                      extra_nets={"/OUT": [("TL1", "2"), ("P2", "1"), ("R1", "1")], "GND": [("R1", "2")]})
    d, diags = load(xml)
    assert any("circuit-only" in m for m in msgs(diags, "info"))
    _, diags = load(make_netlist([("TL1", "MLIN", "W=3mm, L=10mm")], {}))
    assert any("no MSUB" in m for m in msgs(diags, "error"))
    two = [SUB, ("SUB2", "MSUB", "Er=3.66, H=0.254mm"), ("TL1", "MLIN", "W=3mm, L=10mm"),
           ("TL2", "MLIN", "W=3mm, L=10mm, Subst=SUB9")]
    _, diags = load(make_netlist(two, {}))
    errs = msgs(diags, "error")
    assert any("TL1" in m and "several substrates" in m for m in errs)
    assert any("TL2" in m and "SUB9" in m for m in errs)


def test_json_roundtrip(tmp_path):
    d, _ = load(simple_line())
    p = tmp_path / "d.gem.json"
    d.save_json(p)
    d2 = Design.load_json(p)
    assert d2 == d

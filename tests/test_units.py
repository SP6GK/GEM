import pytest

from gem.units import Kind, UnitError, parse_component_value, parse_value_string, to_si


@pytest.mark.parametrize("text,kind,expected", [
    ("3.05mm", Kind.LENGTH, 3.05e-3),
    ("3.05 mm", Kind.LENGTH, 3.05e-3),
    ("3.05", Kind.LENGTH, 3.05e-3),           # bare length = mm
    ("35um", Kind.LENGTH, 35e-6),
    ("35µm", Kind.LENGTH, 35e-6),
    ("10mil", Kind.LENGTH, 254e-6),
    ("0.1in", Kind.LENGTH, 2.54e-3),
    ("1e-3m", Kind.LENGTH, 1e-3),
    ("1500", Kind.FREQ, 1.5e9),               # bare frequency = MHz (D11)
    ("1.5GHz", Kind.FREQ, 1.5e9),
    ("1.5 ghz", Kind.FREQ, 1.5e9),
    ("10MHz", Kind.FREQ, 10e6),
    ("100kHz", Kind.FREQ, 100e3),
    ("1500Hz", Kind.FREQ, 1500.0),
    ("50", Kind.RES, 50.0),
    ("50Ohm", Kind.RES, 50.0),
    ("50 Ω", Kind.RES, 50.0),
    ("1kOhm", Kind.RES, 1e3),
    ("90", Kind.ANGLE, 90.0),
    ("-90deg", Kind.ANGLE, -90.0),
    ("5.8e7", Kind.COND, 5.8e7),
    ("5.8e7S/m", Kind.COND, 5.8e7),
    ("4.4", Kind.NUMBER, 4.4),
])
def test_to_si(text, kind, expected):
    assert to_si(text, kind) == pytest.approx(expected)


def test_int_kind():
    assert to_si("3", Kind.INT) == 3
    with pytest.raises(UnitError):
        to_si("1.5", Kind.INT)


@pytest.mark.parametrize("text,kind", [
    ("3.05GHz", Kind.LENGTH), ("1mm", Kind.FREQ), ("abc", Kind.LENGTH), ("4.4mm", Kind.NUMBER),
])
def test_to_si_errors(text, kind):
    with pytest.raises(UnitError):
        to_si(text, kind)


def test_value_string_basic():
    assert parse_value_string("L= 10mm, W=1.8 mm") == {"L": "10mm", "W": "1.8 mm"}


def test_value_string_separators():
    assert parse_value_string("W=1mm;L=2mm  Subst=SUB1") == {"W": "1mm", "L": "2mm", "Subst": "SUB1"}


def test_value_string_keeps_commas_in_value():
    assert parse_value_string("Excite=1,2, MeshRes=20") == {"Excite": "1,2", "MeshRes": "20"}


def test_value_string_errors():
    with pytest.raises(UnitError):
        parse_value_string("MLIN")
    with pytest.raises(UnitError):
        parse_value_string("W=1mm, w=2mm")
    with pytest.raises(UnitError):
        parse_value_string("W=, L=2mm")
    assert parse_value_string("  ") == {}


@pytest.mark.parametrize("text,q,expected", [
    ("4k7", "resistance", 4700.0), ("47R", "resistance", 47.0), ("4R7", "resistance", 4.7),
    ("1M", "resistance", 1e6), ("1Meg", "resistance", 1e6), ("50", "resistance", 50.0),
    ("10n", "capacitance", 10e-9), ("2.2pF", "capacitance", 2.2e-12), ("1u", "capacitance", 1e-6),
    ("10nH", "inductance", 10e-9), ("3n3", "inductance", 3.3e-9),
])
def test_component_values(text, q, expected):
    assert parse_component_value(text, q) == pytest.approx(expected)


def test_component_value_errors():
    with pytest.raises(UnitError):
        parse_component_value("10nH", "capacitance")
    with pytest.raises(UnitError):
        parse_component_value("1.2k3", "resistance")

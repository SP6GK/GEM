import pytest

from gem.elements import REGISTRY, ParamError
from gem.units import parse_value_string


def resolve(etype, value):
    return REGISTRY[etype].resolve_params(parse_value_string(value))


def test_every_element_example_value_resolves():
    for name, cls in REGISTRY.items():
        if name in ("R", "L", "C"):
            continue
        cls.resolve_params(parse_value_string(cls.example_value))


def test_mlin_si_and_case_insensitive_keys():
    p = resolve("MLIN", "w=3.02mm, l=20")
    assert p["W"] == pytest.approx(3.02e-3) and p["L"] == pytest.approx(20e-3)


def test_missing_and_unknown_params():
    with pytest.raises(ParamError, match="missing required parameter 'L'"):
        resolve("MLIN", "W=3mm")
    with pytest.raises(ParamError, match="unknown parameter 'Wd'"):
        resolve("MLIN", "Wd=3mm, L=1mm")


def test_ranges():
    with pytest.raises(ParamError):
        resolve("MLIN", "W=0, L=1mm")
    with pytest.raises(ParamError):
        resolve("MBEND", "W=1mm, Angle=120")
    with pytest.raises(ParamError):
        resolve("MBEND", "W=1mm, Angle=0")
    with pytest.raises(ParamError):
        resolve("MBEND", "W=1mm, Miter=1.5")
    with pytest.raises(ParamError):
        resolve("MTEE", "W1=1mm, W2=1mm, W3=1mm, Flip=2")


def test_defaults():
    assert resolve("MBEND", "W=1mm") == {"W": 1e-3, "Angle": 90.0, "Miter": 0.0}
    assert resolve("MVIA", "D=0.8mm")["Pad"] == pytest.approx(1.6e-3)
    assert resolve("PORT", "Num=2")["Z"] == 50.0
    sub = resolve("MSUB", "Er=4.4, H=1.6mm")
    assert sub["T"] == pytest.approx(35e-6) and sub["Cond"] == 5.8e7 and sub["TanD"] == 0.0


def test_sweep_points():
    assert resolve("SP", "Start=10MHz, Stop=3GHz, Step=10MHz")["Points"] == 300
    assert resolve("SP", "Points=11")["Points"] == 11
    assert resolve("SP", "")["Stop"] == 3e9
    with pytest.raises(ParamError):
        resolve("SP", "Step=1MHz, Points=5")
    with pytest.raises(ParamError):
        resolve("SP", "Start=2GHz, Stop=1GHz")


def test_pin_widths():
    tee = resolve("MTEE", "W1=1mm, W2=2mm, W3=3mm")
    assert [REGISTRY["MTEE"].pin_width(tee, p) for p in "123"] == pytest.approx([1e-3, 2e-3, 3e-3])
    step = resolve("MSTEP", "W1=1mm, W2=2mm")
    assert REGISTRY["MSTEP"].pin_width(step, "2") == pytest.approx(2e-3)
    assert REGISTRY["MVIA"].pin_width(resolve("MVIA", "D=1mm"), "1") is None


def test_lumped():
    assert REGISTRY["R"].resolve_params({"_value": "4k7"}) == {"R": 4700.0, "Pkg": "0603", "Ls": 0.0}
    p = REGISTRY["C"].resolve_params({"_value": "0.5p", "Pkg": "0805", "Ls": "0.4n", "W": "1.2mm"})
    assert p == pytest.approx({"C": 0.5e-12, "Pkg": "0805", "Ls": 0.4e-9, "ESR": 0.0, "W": 1.2e-3})
    with pytest.raises(ParamError):
        REGISTRY["R"].resolve_params({"_value": "100", "Pkg": "0201"})
    with pytest.raises(ParamError):
        REGISTRY["C"].resolve_params({"_value": "abc"})

"""Circuit-only elements: ideal line, lumped R/L/C, Touchstone blocks."""
from __future__ import annotations

from ..units import Kind, UnitError, parse_component_value
from .base import Category, ElementType, Param, ParamError, register


@register
class TLIN(ElementType):
    name = "TLIN"
    category = Category.IDEAL
    pins = ("1", "2")
    params = (Param("Z", Kind.RES, default=50.0, min=0, exclusive_min=True),
              Param("E", Kind.ANGLE, required=True, min=0, exclusive_min=True,
                    doc="electrical length at F"),
              Param("F", Kind.FREQ, required=True, min=0, exclusive_min=True))
    ref_prefix = "TL"
    description = "Ideal transmission line (circuit only)"
    example_value = "Z=50Ohm, E=90, F=1000MHz"

    @classmethod
    def pin_width(cls, p, pin):
        return None


class _Lumped(ElementType):
    """KiCad Device:R/L/C. Value uses KiCad notation ('4k7', '10n')."""
    category = Category.LUMPED
    pins = ("1", "2")
    quantity: str = ""

    @classmethod
    def resolve_params(cls, raw: dict[str, str]) -> dict:
        # Device symbols carry a bare value, stored under the pseudo-key '_value'.
        text = raw.get("_value", "")
        try:
            value = parse_component_value(text, cls.quantity)
        except UnitError as e:
            raise ParamError(str(e)) from None
        if value <= 0:
            raise ParamError(f"{cls.name} value must be positive")
        return {cls.name: value}

    @classmethod
    def pin_width(cls, p, pin):
        return None


@register
class R(_Lumped):
    name, quantity, ref_prefix, description = "R", "resistance", "R", "Resistor"


@register
class L(_Lumped):
    name, quantity, ref_prefix, description = "L", "inductance", "L", "Inductor"


@register
class C(_Lumped):
    name, quantity, ref_prefix, description = "C", "capacitance", "C", "Capacitor"


def _make_snp(n: int) -> type[ElementType]:
    cls = type(f"S{n}P", (ElementType,), dict(
        name=f"S{n}P", category=Category.LUMPED,
        pins=tuple(str(i) for i in range(1, n + 1)),
        params=(Param("File", Kind.STRING, required=True, doc="Touchstone file, relative to schematic"),),
        ref_prefix="S", description=f"{n}-port S-parameter block (ground implicit)",
        example_value=f"File=data.s{n}p",
        pin_width=classmethod(lambda cls, p, pin: None),
    ))
    return register(cls)


for _n in (1, 2, 3, 4):
    _make_snp(_n)

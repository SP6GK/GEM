"""Circuit-only elements: ideal line, lumped R/L/C, Touchstone blocks."""
from __future__ import annotations

from pathlib import Path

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

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        from ..circuit import models as cm
        return cm.ideal_line(freq, p["Z"], p["E"], p["F"], ctx.name)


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

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        """Series element between pins 1 and 2 (either may be grounded)."""
        from ..circuit import models as cm
        m = cm.rf.media.DefinedGammaZ0(frequency=freq, z0_port=cm.Z_REF, z0=cm.Z_REF)
        net = {"R": m.resistor, "L": m.inductor, "C": m.capacitor}[cls.name](p[cls.name])
        net.name = ctx.name
        return net


@register
class R(_Lumped):
    name, quantity, ref_prefix, description = "R", "resistance", "R", "Resistor"


@register
class L(_Lumped):
    name, quantity, ref_prefix, description = "L", "inductance", "L", "Inductor"


@register
class C(_Lumped):
    name, quantity, ref_prefix, description = "C", "capacitance", "C", "Capacitor"


def _snp_circuit(cls, p, subst, freq, ctx):
    from ..circuit import models as cm
    path = Path(p["File"])
    if not path.is_absolute():
        path = ctx.base_dir / path
    if not path.exists():
        raise ParamError(f"Touchstone file not found: {path}")
    ntw = cm.rf.Network(str(path))
    if ntw.nports != len(cls.pins):
        raise ParamError(f"{path.name} has {ntw.nports} ports, symbol {cls.name} needs {len(cls.pins)}")
    f = ntw.frequency.f
    if freq.f.min() < f.min() - 1 or freq.f.max() > f.max() + 1:
        raise ParamError(f"{path.name} covers {f.min()/1e6:g}-{f.max()/1e6:g} MHz, "
                         f"sweep needs {freq.f.min()/1e6:g}-{freq.f.max()/1e6:g} MHz")
    ntw = ntw.interpolate(freq)
    ntw.renormalize(cm.Z_REF)
    ntw.name = ctx.name
    return ntw


def _make_snp(n: int) -> type[ElementType]:
    cls = type(f"S{n}P", (ElementType,), dict(
        name=f"S{n}P", category=Category.LUMPED,
        pins=tuple(str(i) for i in range(1, n + 1)),
        params=(Param("File", Kind.STRING, required=True, doc="Touchstone file, relative to schematic"),),
        ref_prefix="S", description=f"{n}-port S-parameter block (ground implicit)",
        example_value=f"File=data.s{n}p",
        pin_width=classmethod(lambda cls, p, pin: None),
        circuit=classmethod(_snp_circuit),
    ))
    return register(cls)


for _n in (1, 2, 3, 4):
    _make_snp(_n)

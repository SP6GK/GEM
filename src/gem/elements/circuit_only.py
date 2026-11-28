"""Circuit-only elements: ideal line, Touchstone blocks (R/L/C: elements.lumped)."""
from __future__ import annotations

from pathlib import Path

from ..units import Kind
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

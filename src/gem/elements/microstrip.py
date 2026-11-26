"""Physical microstrip elements (spec §6.2, §6.3).

Kept in one module while elements only carry parameters and pins; each type
moves to its own module once it gains geometry and a circuit model.
"""
from __future__ import annotations

from typing import Any

from ..units import Kind
from .base import FLIP, SUBST, W, Category, ElementType, Param, ParamError, register


class _Physical(ElementType):
    category = Category.PHYSICAL


@register
class MLIN(_Physical):
    name = "MLIN"
    pins = ("1", "2")
    params = (W(), Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True), SUBST)
    ref_prefix = "TL"
    description = "Microstrip line"
    example_value = "W=3.05mm, L=20mm"


@register
class MBEND(_Physical):
    name = "MBEND"
    pins = ("1", "2")
    params = (W(), Param("Angle", Kind.ANGLE, default=90.0, min=-90, max=90,
                         doc="signed turn, + = left"),
              Param("Miter", Kind.NUMBER, default=0.0, min=0, max=1), SUBST)
    ref_prefix = "BN"
    description = "Microstrip bend (square or mitred corner)"
    example_value = "W=3.05mm, Angle=90"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Angle"] == 0:
            raise ParamError("Angle must not be 0")


@register
class MCURVE(_Physical):
    name = "MCURVE"
    pins = ("1", "2")
    params = (W(), Param("Angle", Kind.ANGLE, required=True, min=-180, max=180),
              Param("Radius", Kind.LENGTH, required=True, min=0, exclusive_min=True,
                    doc="centreline radius"), SUBST)
    ref_prefix = "BN"
    description = "Curved microstrip line"
    example_value = "W=3.05mm, Angle=90, Radius=10mm"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Angle"] == 0:
            raise ParamError("Angle must not be 0")
        if p["Radius"] <= p["W"] / 2:
            raise ParamError("Radius must be larger than W/2")


@register
class MSTEP(_Physical):
    name = "MSTEP"
    pins = ("1", "2")
    params = (W("W1"), W("W2"), SUBST)
    ref_prefix = "ST"
    description = "Microstrip width step"
    example_value = "W1=3.05mm, W2=1mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W1"] if pin == "1" else p["W2"]


@register
class MOPEN(_Physical):
    name = "MOPEN"
    pins = ("1",)
    params = (W(), SUBST)
    ref_prefix = "OP"
    description = "Microstrip open end"
    example_value = "W=3.05mm"


@register
class MGAP(_Physical):
    name = "MGAP"
    pins = ("1", "2")
    params = (W(), Param("S", Kind.LENGTH, required=True, min=0, exclusive_min=True), SUBST)
    ref_prefix = "GP"
    description = "Microstrip series gap"
    example_value = "W=3.05mm, S=0.2mm"


@register
class MTEE(_Physical):
    name = "MTEE"
    pins = ("1", "2", "3")
    params = (W("W1"), W("W2"), W("W3", "branch width"), FLIP, SUBST)
    ref_prefix = "TE"
    description = "Microstrip T-junction (branch at pin 3, left of 1->2)"
    example_value = "W1=3.05mm, W2=3.05mm, W3=3.05mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W" + pin]


@register
class MCROSS(_Physical):
    name = "MCROSS"
    pins = ("1", "2", "3", "4")
    params = (W("W1"), W("W2"), W("W3"), W("W4"), SUBST)
    ref_prefix = "CR"
    description = "Microstrip cross-junction (pins counter-clockwise W,S,E,N)"
    example_value = "W1=3.05mm, W2=3.05mm, W3=3.05mm, W4=3.05mm"

    @classmethod
    def pin_width(cls, p, pin):
        return p["W" + pin]


@register
class MCLIN(_Physical):
    name = "MCLIN"
    pins = ("1", "2", "3", "4")
    params = (W(), Param("S", Kind.LENGTH, required=True, min=0, exclusive_min=True),
              Param("L", Kind.LENGTH, required=True, min=0, exclusive_min=True), FLIP, SUBST)
    ref_prefix = "CL"
    description = "Coupled microstrip lines (1-2 line A, 4-3 line B)"
    example_value = "W=2.8mm, S=0.5mm, L=21mm"


@register
class MVIA(_Physical):
    name = "MVIA"
    pins = ("1",)
    params = (Param("D", Kind.LENGTH, required=True, min=0, exclusive_min=True, doc="drill diameter"),
              Param("Pad", Kind.LENGTH, min=0, exclusive_min=True, doc="pad diameter, default 2*D"),
              SUBST)
    ref_prefix = "VIA"
    description = "Via hole to ground plane"
    example_value = "D=0.8mm, Pad=1.6mm"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p.get("Pad") is None:
            p["Pad"] = 2 * p["D"]
        if p["Pad"] < p["D"]:
            raise ParamError("Pad must be at least D")

    @classmethod
    def pin_width(cls, p, pin):
        return None  # a via pad accepts any incoming line width

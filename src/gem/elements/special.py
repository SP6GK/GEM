"""PORT and control symbols (MSUB, SP, EMSETUP)."""
from __future__ import annotations

from typing import Any

from ..units import Kind
from .base import Category, ElementType, Param, ParamError, register


@register
class PORT(ElementType):
    """RF port of the structure; its location is the reference plane (spec §6.4)."""
    name = "PORT"
    category = Category.PORT
    pins = ("1",)
    params = (Param("Num", Kind.INT, required=True, min=1),
              Param("Z", Kind.RES, default=50.0, min=0, exclusive_min=True))
    ref_prefix = "P"
    description = "RF port / reference plane"
    example_value = "Num=1, Z=50Ohm"

    @classmethod
    def pin_width(cls, p, pin):
        return None


@register
class MSUB(ElementType):
    name = "MSUB"
    category = Category.CONTROL
    params = (Param("Er", Kind.NUMBER, required=True, min=1),
              Param("H", Kind.LENGTH, required=True, min=0, exclusive_min=True),
              Param("T", Kind.LENGTH, default=35e-6, min=0),
              Param("TanD", Kind.NUMBER, default=0.0, min=0, max=1),
              Param("Cond", Kind.COND, default=5.8e7, min=0, exclusive_min=True))
    ref_prefix = "SUB"
    description = "Microstrip substrate"
    example_value = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Cond=5.8e7"


@register
class SP(ElementType):
    name = "SP"
    category = Category.CONTROL
    params = (Param("Start", Kind.FREQ, default=10e6, min=0),
              Param("Stop", Kind.FREQ, default=3e9, min=0, exclusive_min=True),
              Param("Step", Kind.FREQ, min=0, exclusive_min=True),
              Param("Points", Kind.INT, min=2),
              Param("Model", Kind.STRING, default="hammerstad", choices=("hammerstad", "ideal"),
                    doc="circuit model set for discontinuities"))
    ref_prefix = "SIM"
    description = "S-parameter sweep (linear)"
    example_value = "Start=10MHz, Stop=3GHz, Step=10MHz"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Stop"] <= p["Start"]:
            raise ParamError("Stop must be greater than Start")
        if p.get("Step") is not None and p.get("Points") is not None:
            raise ParamError("give either Step or Points, not both")
        if p.get("Points") is None:
            step = p.get("Step") or 10e6
            p["Points"] = int(round((p["Stop"] - p["Start"]) / step)) + 1
        p.pop("Step", None)


@register
class EMSETUP(ElementType):
    name = "EMSETUP"
    category = Category.CONTROL
    params = (Param("MeshRes", Kind.NUMBER, default=20.0, min=5),
              Param("GapCells", Kind.INT, default=4, min=1, max=20,
                    doc="cells across gaps narrower than H (local refinement)"),
              Param("Margin", Kind.LENGTH, min=0, doc="default 10*H"),
              Param("AirTop", Kind.LENGTH, min=0, doc="default 15*H"),
              Param("Boundary", Kind.STRING, default="PML8", choices=("PML8", "MUR"),
                    doc="absorbing boundaries; port faces always use PML8"),
              Param("EndCrit", Kind.NUMBER, default=-40.0, max=-10, doc="dB"),
              Param("MaxTS", Kind.NUMBER, default=1e6, min=1e3),
              Param("Metal", Kind.STRING, default="sheet", choices=("sheet", "thick")),
              Param("Losses", Kind.INT, default=1, min=0, max=1),
              Param("Excite", Kind.STRING, default="all", doc="'all' or port numbers '1,2'"),
              Param("Ftand", Kind.FREQ, min=0, exclusive_min=True, doc="default sweep centre"))
    ref_prefix = "EM"
    description = "EM (openEMS) simulation settings"
    example_value = "MeshRes=20, Boundary=PML8"

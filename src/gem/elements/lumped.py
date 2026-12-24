"""Lumped R, L, C with an SMD footprint (spec §6.2, §6.5, M7).

Value field: KiCad notation ('100', '4k7', '0.5p'). Optional fields:
  Pkg = 0402 | 0603 | 0805 | 1206 | none   (default 0603, or taken from the
        KiCad 'Footprint' field, e.g. 'Resistor_SMD:R_0603_1608Metric')
  W   = pad width (default: the package pad width), to match a line width
  Ls  = series inductance (ESL), default 0
  Subst = substrate (default: the only MSUB)

Local frame: pin 1 at the outer edge of pad 1 (origin), axis +x; pad 1
x in [0, PL], gap x in [PL, PL+G], pad 2 x in [PL+G, 2PL+G]; pin 2 at the outer
edge of pad 2. The component body (lumped element in EM) spans the gap with
the package body width (at most the pad width).

Circuit model (both sets): pad line (W, PL) - [component in a strip of the body
width across the gap || Cs of the pads' MGAP model] - pad line ("ideal" set: the
component alone between the pad lines). Without a substrate or with Pkg=none the component is ideal
(no pads) and cannot be laid out.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from ..layout.geometry import LocalGeometry, LumpedPart, PinFrame, rect
from ..units import Kind, UnitError, parse_component_value
from .base import Category, ElementType, Param, ParamError, register

PI = np.pi

# KiCad 8-10 standard SMD footprints (Resistor_SMD / Capacitor_SMD / Inductor_SMD, *Metric):
# (pad centre pitch, pad length along the axis, pad width) in mm; body width in mm.
FOOTPRINTS: dict[str, dict[str, tuple[float, float, float]]] = {
    "R": {"0402": (1.02, 0.54, 0.64), "0603": (1.65, 0.80, 0.95),
          "0805": (1.825, 1.025, 1.40), "1206": (2.925, 1.125, 1.75)},
    "C": {"0402": (0.96, 0.56, 0.62), "0603": (1.55, 0.90, 0.95),
          "0805": (1.90, 1.00, 1.45), "1206": (2.95, 1.15, 1.80)},
    "L": {"0402": (0.97, 0.59, 0.64), "0603": (1.575, 0.875, 0.95),
          "0805": (2.125, 0.875, 1.20), "1206": (3.15, 1.05, 1.90)},
}
BODY_WIDTH = {"0402": 0.5, "0603": 0.8, "0805": 1.25, "1206": 1.6}
PACKAGES = ("0402", "0603", "0805", "1206", "none")


def package_from_footprint(text: str) -> str | None:
    """'Resistor_SMD:R_0603_1608Metric' -> '0603'."""
    for pkg in PACKAGES[:-1]:
        if f"_{pkg}_" in text or text.endswith(f"_{pkg}") or f":{pkg}" in text:
            return pkg
    return None


class _Lumped(ElementType):
    category = Category.LUMPED
    pins = ("1", "2")
    quantity: str = ""
    params = (Param("Pkg", Kind.STRING, default="0603", choices=PACKAGES, doc="SMD package (footprint)"),
              Param("W", Kind.LENGTH, min=0, exclusive_min=True, doc="pad width (default: package pad)"),
              Param("Ls", Kind.IND, default=0.0, min=0, doc="series inductance (ESL)"),
              Param("Subst", Kind.STRING, doc="substrate"))

    @classmethod
    def resolve_params(cls, raw: dict[str, str]) -> dict:
        # Device-style symbols carry a bare value, stored under the pseudo-key '_value'.
        raw = dict(raw)
        text = raw.pop("_value", "")
        try:
            value = parse_component_value(text, cls.quantity)
        except UnitError as e:
            raise ParamError(str(e)) from None
        if value <= 0:
            raise ParamError(f"{cls.name} value must be positive")
        out = super().resolve_params(raw)
        out["Pkg"] = str(out["Pkg"]).lower()
        out[cls.name] = value
        return out

    # ---- footprint ----
    @classmethod
    def footprint(cls, p: dict[str, Any]) -> tuple[float, float, float, float]:
        """(pad length PL, gap G, pad width PW, body width BW) in metres."""
        pitch, pl, pw = FOOTPRINTS[cls.name][p["Pkg"]]
        pw = p["W"] * 1e3 if p.get("W") else pw
        return pl * 1e-3, (pitch - pl) * 1e-3, pw * 1e-3, min(BODY_WIDTH[p["Pkg"]], pw) * 1e-3

    @classmethod
    def has_layout(cls, p: dict[str, Any]) -> bool:
        return p.get("Pkg", "0603") != "none"

    @classmethod
    def pin_width(cls, p, pin):
        return cls.footprint(p)[2] if cls.has_layout(p) else None

    @classmethod
    def element_values(cls, p) -> dict[str, float | None]:
        """R/L/C of the body (series), including Ls."""
        v = {"R": None, "L": None, "C": None}
        v[cls.name] = p[cls.name]
        if p.get("Ls"):
            v["L"] = (v["L"] or 0.0) + p["Ls"]
        return v

    @classmethod
    def geometry(cls, p):
        if not cls.has_layout(p):
            raise ParamError("Pkg=none: no footprint, circuit-only")
        pl, g, pw, bw = cls.footprint(p)
        body = LumpedPart(rect(pl, pl + g, -bw / 2, bw / 2), (1.0, 0.0), **cls.element_values(p), series=True)
        return LocalGeometry([rect(0, pl, -pw / 2, pw / 2), rect(pl + g, 2 * pl + g, -pw / 2, pw / 2)],
                             {"1": PinFrame(0, 0, PI, pw), "2": PinFrame(2 * pl + g, 0, 0.0, pw)},
                             polygon_pins=[{"1"}, {"2"}], lumped=[body])

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        """Series element between pins 1 and 2 (either may be grounded); pads when laid out."""
        from ..circuit import lumped as lm
        z = lm.series_impedance(freq, **cls.element_values(p))
        if subst is None or not cls.has_layout(p):
            return lm.series_element(freq, z, ctx.name)
        pl, g, pw, bw = cls.footprint(p)
        return lm.footprint(freq, z, pw, pl, g, subst, ctx.name, gap_model=ctx.hammerstad, bw=bw)


@register
class R(_Lumped):
    name, quantity, ref_prefix, description = "R", "resistance", "R", "Resistor (SMD footprint)"
    example_value = "100"


@register
class L(_Lumped):
    name, quantity, ref_prefix, description = "L", "inductance", "L", "Inductor (SMD footprint)"
    example_value = "10n"


@register
class C(_Lumped):
    name, quantity, ref_prefix, description = "C", "capacitance", "C", "Capacitor (SMD footprint)"
    example_value = "1p"

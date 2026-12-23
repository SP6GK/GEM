"""Element type interface and registry (spec §6.1).

M1 defines parameters, pins and pin widths. Geometry (M2) and circuit
models (M3) are added as methods on the same classes.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any, ClassVar

from ..units import Kind, UnitError, to_si


class Category(str, Enum):
    PHYSICAL = "physical"   # has geometry, usable in circuit and EM
    IDEAL = "ideal"         # circuit-only ideal element (TLIN)
    LUMPED = "lumped"       # lumped R/L/C (layout + EM with a footprint, M7) / S-parameter block
    PORT = "port"
    CONTROL = "control"     # MSUB, SP, EMSETUP: no pins, configure the run


@dataclass(frozen=True)
class Param:
    name: str
    kind: Kind
    required: bool = False
    default: Any = None
    min: float | None = None
    max: float | None = None
    exclusive_min: bool = False
    choices: tuple[str, ...] | None = None
    doc: str = ""


class ParamError(ValueError):
    """A problem with one element's parameters. Message is user-facing."""


class ElementType:
    """Base class; subclasses are registered by name via @register."""
    name: ClassVar[str]
    category: ClassVar[Category]
    pins: ClassVar[tuple[str, ...]] = ()
    params: ClassVar[tuple[Param, ...]] = ()
    ref_prefix: ClassVar[str] = "X"
    description: ClassVar[str] = ""
    example_value: ClassVar[str] = ""
    # antennas (spec §6.6): pins that are balanced gap feeds (PinFrame kind "gap"), and what the
    # element needs below it: "required" = a ground plane (EMSETUP Ground plane|board), "none" =
    # no ground plane (Ground=none), "any"
    gap_pins: ClassVar[tuple[str, ...]] = ()
    ground: ClassVar[str] = "any"
    # EM needs the copper thickness (CPWG slots: 35 um walls change Z0 by 6 %): Metal=thick automatically
    thick_metal: ClassVar[bool] = False

    # ---- parameters ----
    @classmethod
    def param(cls, name: str) -> Param | None:
        for p in cls.params:
            if p.name.lower() == name.lower():
                return p
        return None

    @classmethod
    def convert_params(cls, raw: dict[str, str]) -> dict[str, Any]:
        """Raw text values -> SI under the canonical parameter names (no defaults, no checks).
        A value of 'none' / 'default' maps to None (= remove an override)."""
        out: dict[str, Any] = {}
        for key, text in raw.items():
            p = cls.param(key)
            if p is None:
                known = ", ".join(q.name for q in cls.params) or "none"
                raise ParamError(f"unknown parameter '{key}' (valid: {known})")
            if str(text).strip().lower() in ("default", "unset"):
                out[p.name] = None
                continue
            try:
                out[p.name] = to_si(text, p.kind)
            except UnitError as e:
                raise ParamError(f"{p.name}: {e}") from None
        return out

    @classmethod
    def merge_params(cls, current: dict[str, Any], raw: dict[str, str]) -> dict[str, Any]:
        """Apply raw text overrides to resolved (SI) parameters and re-validate."""
        upd = cls.convert_params(raw)
        out = {k: v for k, v in current.items() if k not in upd}
        out.update({k: v for k, v in upd.items() if v is not None})
        return cls._check(out)

    @classmethod
    def resolve_params(cls, raw: dict[str, str]) -> dict[str, Any]:
        """Convert raw text values to SI, apply defaults, validate ranges."""
        return cls._check(cls.convert_params(raw))

    @classmethod
    def _check(cls, out: dict[str, Any]) -> dict[str, Any]:
        out = {k: v for k, v in out.items() if v is not None}
        for p in cls.params:
            if p.name not in out:
                if p.required:
                    raise ParamError(f"missing required parameter '{p.name}'")
                if p.default is not None:
                    out[p.name] = p.default
        for p in cls.params:
            v = out.get(p.name)
            if v is None:
                continue
            if p.choices is not None and str(v).lower() not in [c.lower() for c in p.choices]:
                raise ParamError(f"{p.name}='{v}' must be one of {', '.join(p.choices)}")
            if p.min is not None and (v <= p.min if p.exclusive_min else v < p.min):
                raise ParamError(f"{p.name}={v:g} is below the minimum {p.min:g} (SI)")
            if p.max is not None and v > p.max:
                raise ParamError(f"{p.name}={v:g} is above the maximum {p.max:g} (SI)")
        cls.validate(out)
        return out

    @classmethod
    def validate(cls, params: dict[str, Any]) -> None:
        """Cross-parameter checks; override where needed."""

    # ---- layout (M2) ----
    @classmethod
    def layout_params(cls, params: dict[str, Any], design, subst: str | None = None) -> dict[str, Any]:
        """Parameters for geometry(): defaults that depend on the design (substrate, sweep) filled in.
        Identity unless an element needs it (CPWG side-ground width and fence pitch, M20)."""
        return params

    @classmethod
    def geometry(cls, params: dict[str, Any]):
        """Local-frame geometry (spec §6.1): pin 1 at origin, travel +x, +y left.

        Returns gem.layout.geometry.LocalGeometry. Only physical elements
        implement this.
        """
        raise NotImplementedError(f"{cls.name} has no layout")

    @classmethod
    def has_layout(cls, params: dict[str, Any]) -> bool:
        """True if this element (with these parameters) can be placed and simulated in EM."""
        return cls.category is Category.PHYSICAL

    # ---- circuit model (M3) ----
    @classmethod
    def circuit(cls, params: dict[str, Any], subst, freq, ctx):
        """skrf.Network with one port per pin, in pin order (spec §6.1, §9).

        subst: Substrate or None; freq: skrf.Frequency; ctx: CircuitContext.
        """
        raise NotImplementedError(f"{cls.name} has no circuit model")

    # ---- connectivity helpers ----
    @classmethod
    def pin_width(cls, params: dict[str, Any], pin: str) -> float | None:
        """Strip width at a pin, or None if any width is acceptable."""
        return params.get("W")


REGISTRY: dict[str, type[ElementType]] = {}


def register(cls: type[ElementType]) -> type[ElementType]:
    REGISTRY[cls.name] = cls
    return cls


# Shared parameter definitions
def W(name: str = "W", doc: str = "strip width") -> Param:
    return Param(name, Kind.LENGTH, required=True, min=0, exclusive_min=True, doc=doc)


SUBST = Param("Subst", Kind.STRING, doc="substrate reference (MSUB ref); default: the only MSUB")
FLIP = Param("Flip", Kind.INT, default=0, min=0, max=1, doc="mirror about local x-axis")

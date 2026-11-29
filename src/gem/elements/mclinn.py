"""Multi-conductor coupled microstrip lines MCLIN3 ... MCLIN24 (spec §6.2, §9.2; M12).

N parallel strips of common length L. Line k has pins 2k-1 (x = 0) and 2k
(x = L); line 1 lies on the local x-axis, the following lines to the right
(-y), each W_k wide with the edge-to-edge gap S_k to line k+1. W and S set all
widths / gaps; W1..WN and S1..S(N-1) override single ones. Flip=1 stacks the
lines to the left (+y).

Circuit model: gem.circuit.mtl (quasi-static method of moments + modal
multi-conductor line; Kirschning-Jansen dispersion per mode in the
"hammerstad" set, static in "ideal").
"""
from __future__ import annotations

import math
from typing import Any

from ..circuit import mtl
from ..layout.geometry import LocalGeometry, PinFrame, rect
from ..units import Kind
from .base import FLIP, SUBST, Category, ElementType, Param, ParamError, register

N_MIN, N_MAX = 3, 24
PI = math.pi


def _len(name: str, doc: str, required: bool = False) -> Param:
    return Param(name, Kind.LENGTH, required=required, min=0, exclusive_min=True, doc=doc)


class _CoupledN(ElementType):
    category = Category.PHYSICAL
    ref_prefix = "CL"
    n: int = 0

    @classmethod
    def widths(cls, p: dict[str, Any]) -> list[float]:
        return [p.get(f"W{k}", p.get("W")) for k in range(1, cls.n + 1)]

    @classmethod
    def gaps(cls, p: dict[str, Any]) -> list[float]:
        return [p.get(f"S{k}", p.get("S")) for k in range(1, cls.n)]

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        miss_w = [str(k + 1) for k, w in enumerate(cls.widths(p)) if w is None]
        if miss_w:
            raise ParamError(f"no width for line(s) {', '.join(miss_w)} (give W or W1..W{cls.n})")
        miss_s = [str(k + 1) for k, s in enumerate(cls.gaps(p)) if s is None]
        if miss_s:
            raise ParamError(f"no gap S{', S'.join(miss_s)} (give S or S1..S{cls.n - 1})")

    @classmethod
    def offsets(cls, p: dict[str, Any]) -> list[float]:
        """Centre-line offsets of the lines (local y, before Flip)."""
        w, s = cls.widths(p), cls.gaps(p)
        y = [0.0]
        for k in range(1, cls.n):
            y.append(y[-1] - (w[k - 1] / 2 + s[k - 1] + w[k] / 2))
        return y

    @classmethod
    def pin_width(cls, p, pin):
        return cls.widths(p)[(int(pin) - 1) // 2]

    @classmethod
    def geometry(cls, p):
        w, length = cls.widths(p), p["L"]
        polys, pins, groups = [], {}, []
        for k, (wk, y) in enumerate(zip(w, cls.offsets(p)), 1):
            polys.append(rect(0, length, y - wk / 2, y + wk / 2))
            pins[str(2 * k - 1)] = PinFrame(0, y, PI, wk)
            pins[str(2 * k)] = PinFrame(length, y, 0.0, wk)
            groups.append({str(2 * k - 1), str(2 * k)})
        g = LocalGeometry(polys, pins, polygon_pins=groups)
        return g.mirrored() if p.get("Flip") else g

    @classmethod
    def circuit(cls, p, subst, freq, ctx):
        # Flip is layout-only
        return mtl.coupled_network(freq, cls.widths(p), cls.gaps(p), p["L"], subst, ctx.name,
                                   dispersion=ctx.hammerstad)


def _make(n: int) -> type[_CoupledN]:
    params = ((_len("W", "width of all lines (W1..WN override)"),)
              + tuple(_len(f"W{k}", f"width of line {k}") for k in range(1, n + 1))
              + (_len("S", "edge-to-edge gap between all neighbours (S1.. override)"),)
              + tuple(_len(f"S{k}", f"gap between lines {k} and {k + 1}") for k in range(1, n))
              + (_len("L", "length", required=True), FLIP, SUBST))
    attrs = dict(name=f"MCLIN{n}", n=n, pins=tuple(str(i) for i in range(1, 2 * n + 1)), params=params,
                 description=f"{n} coupled microstrip lines (line k: pins 2k-1 at x=0, 2k at x=L)",
                 example_value="W=1mm, S=0.5mm, L=10mm")
    return register(type(f"MCLIN{n}", (_CoupledN,), attrs))


TYPES = {n: _make(n) for n in range(N_MIN, N_MAX + 1)}


def type_for(n: int) -> str:
    """Element type name for n coupled lines (2 -> MCLIN)."""
    if n == 2:
        return "MCLIN"
    if not N_MIN <= n <= N_MAX:
        raise ValueError(f"{n} coupled lines: GEM has MCLIN (2) and MCLIN{N_MIN}..MCLIN{N_MAX}")
    return f"MCLIN{n}"

"""Geometry primitives for element layouts (spec §6.1, §6.3). Units: metres."""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from shapely import affinity
from shapely.geometry import Polygon


@dataclass(frozen=True)
class PinFrame:
    """Connection point: position, outward heading (rad) and strip width.

    heading=None means any heading is accepted (via pad); width=None means
    any width.

    kind="gap" (antenna feeds, spec §6.6): a balanced feed across a gap of length `gap` centred
    on (x, y); `axis` is the direction of the port current (from the - to the + terminal),
    `width` the strip width across it. Only a PORT connects to it (EM: planar lumped port).
    """
    x: float
    y: float
    heading: float | None
    width: float | None
    kind: str = "line"
    gap: float = 0.0
    axis: float | None = None
    layer: str | int | None = None      # copper layer (stackup name / resolved number); None = top (L1)
    ground_w: float = 0.0               # kind "cpw": side-ground width at the pin (gap = slot width S)

    def transformed(self, tx: float, ty: float, phi: float) -> "PinFrame":
        c, s = math.cos(phi), math.sin(phi)
        h = None if self.heading is None else wrap(self.heading + phi)
        a = None if self.axis is None else wrap(self.axis + phi)
        return replace(self, x=tx + c * self.x - s * self.y, y=ty + s * self.x + c * self.y, heading=h, axis=a)

    def mirrored(self) -> "PinFrame":
        """Mirror about the local x-axis (Flip / right turns)."""
        h = None if self.heading is None else wrap(-self.heading)
        a = None if self.axis is None else wrap(-self.axis)
        return replace(self, y=-self.y, heading=h, axis=a)


@dataclass(frozen=True)
class Via:
    x: float
    y: float
    drill: float
    pad: float
    fence: bool = False                 # CPWG fence via: EM as a thin PEC wire, no ViaCells refinement

    def transformed(self, tx, ty, phi) -> "Via":
        c, s = math.cos(phi), math.sin(phi)
        return replace(self, x=tx + c * self.x - s * self.y, y=ty + s * self.x + c * self.y)


@dataclass(frozen=True)
class LayerVia:
    """Via in a stackup (M19): barrel of drill `drill` at (x, y) with pads on layers a and b.
    ground=False: signal via, anti-pads (clearance `antipad`) in every plane it crosses; through=True:
    the barrel runs L1..LN (stubs beyond a/b), else a..b only. ground=True: connected to every plane."""
    x: float
    y: float
    drill: float
    pad: float
    antipad: float
    a: str | int
    b: str | int
    ground: bool = False
    through: bool = True

    def transformed(self, tx, ty, phi) -> "LayerVia":
        c, s = math.cos(phi), math.sin(phi)
        return replace(self, x=tx + c * self.x - s * self.y, y=ty + s * self.x + c * self.y)


@dataclass(frozen=True)
class LumpedPart:
    """Lumped R/L/C body for EM: a planar box at the copper level between two pads.

    `box` is the footprint of the element (current flows along `axis`, a unit
    vector); R, L, C are in SI (None = absent); series=True puts them in series.
    """
    box: Polygon
    axis: tuple[float, float]
    R: float | None = None
    L: float | None = None
    C: float | None = None
    series: bool = True

    def transformed(self, tx, ty, phi) -> "LumpedPart":
        c, s = math.cos(phi), math.sin(phi)
        box = affinity.translate(affinity.rotate(self.box, phi, origin=(0, 0), use_radians=True), tx, ty)
        return replace(self, box=box, axis=(c * self.axis[0] - s * self.axis[1], s * self.axis[0] + c * self.axis[1]))

    def mirrored(self) -> "LumpedPart":
        return replace(self, box=affinity.scale(self.box, 1, -1, origin=(0, 0)), axis=(self.axis[0], -self.axis[1]))


@dataclass
class LocalGeometry:
    polygons: list[Polygon] = field(default_factory=list)   # top-metal copper
    pins: dict[str, PinFrame] = field(default_factory=dict)
    vias: list[Via] = field(default_factory=list)
    # pins electrically attached to each polygon (None: every polygon carries all pins);
    # needed for elements with separate conductors, e.g. coupled lines
    polygon_pins: list[set[str]] | None = None
    lumped: list[LumpedPart] = field(default_factory=list)  # lumped bodies (EM lumped elements)
    bottom: list[Polygon] = field(default_factory=list)     # bottom-layer copper (B.Cu, z = 0; spec §6.6)
    layers: list | None = None          # copper layer of each polygon (stackup, M19); None = all on L1
    layer_vias: list[LayerVia] = field(default_factory=list)   # stackup vias (SVIA, SVIAG)
    ground_polys: list[int] = field(default_factory=list)      # indices of polygons that are ground copper

    def pins_of(self, k: int) -> set[str]:
        return set(self.pins) if self.polygon_pins is None else self.polygon_pins[k]

    def mirrored(self) -> "LocalGeometry":
        return LocalGeometry(
            polygons=[affinity.scale(p, 1, -1, origin=(0, 0)) for p in self.polygons],
            pins={k: v.mirrored() for k, v in self.pins.items()},
            vias=[replace(v, y=-v.y) for v in self.vias], polygon_pins=self.polygon_pins,
            lumped=[lp.mirrored() for lp in self.lumped],
            bottom=[affinity.scale(p, 1, -1, origin=(0, 0)) for p in self.bottom], layers=self.layers,
            layer_vias=[replace(v, y=-v.y) for v in self.layer_vias], ground_polys=self.ground_polys)

    def transformed(self, tx: float, ty: float, phi: float) -> "LocalGeometry":
        return LocalGeometry(
            polygons=[affinity.translate(affinity.rotate(p, phi, origin=(0, 0), use_radians=True), tx, ty)
                      for p in self.polygons],
            pins={k: v.transformed(tx, ty, phi) for k, v in self.pins.items()},
            vias=[v.transformed(tx, ty, phi) for v in self.vias], polygon_pins=self.polygon_pins,
            lumped=[lp.transformed(tx, ty, phi) for lp in self.lumped],
            bottom=[affinity.translate(affinity.rotate(p, phi, origin=(0, 0), use_radians=True), tx, ty)
                    for p in self.bottom], layers=self.layers,
            layer_vias=[v.transformed(tx, ty, phi) for v in self.layer_vias], ground_polys=self.ground_polys)

    def layer_of(self, k: int):
        """Copper layer of polygon k (None = L1)."""
        return None if self.layers is None else self.layers[k]

    def on_layer(self, layer) -> "LocalGeometry":
        """Copy with every polygon and pin on `layer` (stackup elements)."""
        return replace(self, layers=[layer] * len(self.polygons),
                       pins={k: replace(v, layer=layer) for k, v in self.pins.items()})


def wrap(a: float) -> float:
    """Wrap an angle to (-pi, pi]."""
    a = math.fmod(a + math.pi, 2 * math.pi)
    if a <= 0:
        a += 2 * math.pi
    return a - math.pi


def angle_diff(a: float, b: float) -> float:
    return abs(wrap(a - b))


def rect(x0: float, x1: float, y0: float, y1: float) -> Polygon:
    return Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])


def circle(cx: float, cy: float, r: float, n: int = 48) -> Polygon:
    return Polygon([(cx + r * math.cos(2 * math.pi * i / n), cy + r * math.sin(2 * math.pi * i / n))
                    for i in range(n)])

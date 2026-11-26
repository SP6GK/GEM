"""Layout file export (spec §7 step 7). GDS needs the optional 'gdstk' package."""
from __future__ import annotations

from pathlib import Path

from .preview import _polys
from .placer import Layout

GDS_LAYERS = {"top_metal": (1, 0), "via": (2, 0)}


def write_gds(layout: Layout, path: Path) -> Path | None:
    """Write top metal (layer 1) and via drills (layer 2) in µm units. Returns None without gdstk."""
    try:
        import gdstk
    except ImportError:
        return None
    lib = gdstk.Library(unit=1e-6, precision=1e-9)
    cell = lib.new_cell(layout.name)
    um = 1e6
    for poly in _polys(layout.copper):
        shell = [(x * um, y * um) for x, y in poly.exterior.coords[:-1]]
        shape = gdstk.Polygon(shell, *GDS_LAYERS["top_metal"])
        for hole in poly.interiors:
            shape = gdstk.boolean(shape, gdstk.Polygon([(x * um, y * um) for x, y in hole.coords[:-1]]),
                                  "not", *GDS_LAYERS["top_metal"])
        cell.add(*(shape if isinstance(shape, list) else [shape]))
    for v in layout.vias:
        cell.add(gdstk.ellipse((v.x * um, v.y * um), v.drill / 2 * um, tolerance=0.1,
                               layer=GDS_LAYERS["via"][0], datatype=GDS_LAYERS["via"][1]))
    lib.write_gds(str(path))
    return path

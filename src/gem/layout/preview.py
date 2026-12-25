"""Layout preview (spec §7.1): matplotlib figure, saved as PNG/SVG, optionally shown."""
from __future__ import annotations

import math
from pathlib import Path

from shapely.geometry import MultiPolygon, Polygon

from ..diagnostics import Diagnostic
from .placer import Layout

COPPER = "#c8792a"
COPPER_EDGE = "#7a4310"
PORT_COLOR = "#1f5fbf"
DC_COLOR = "#c02020"
BOTTOM = "#7f9fcf"
LAYER_COLORS = ["#c8792a", "#2a8c5a", "#7a4fb0", "#b03a6a", "#3a7ab0", "#8c8c2a", "#2a8c8c", "#b06a3a"]
BOTTOM_EDGE = "#2f4f7f"
MM = 1e3


def _polys(geom):
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    return [g for g in getattr(geom, "geoms", []) if isinstance(g, Polygon)]


def _patch(poly: Polygon, **kw):
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path as MPath
    verts, codes = [], []
    for ring in [poly.exterior, *poly.interiors]:
        xy = [(x * MM, y * MM) for x, y in ring.coords]
        verts += xy
        codes += [MPath.MOVETO] + [MPath.LINETO] * (len(xy) - 2) + [MPath.CLOSEPOLY]
    return PathPatch(MPath(verts, codes), **kw)


def _label_pos(pe, span: float) -> tuple[float, float, str]:
    """Label position (m) and horizontal alignment for an element."""
    off = 0.025 * span
    if pe.geom.vias:
        v = pe.geom.vias[0]
        return v.x + v.pad / 2 + off / 2, v.y, "left"
    if pe.geom.polygons:
        from shapely import unary_union
        c = unary_union(pe.geom.polygons).representative_point()
        return c.x, c.y, "center"
    p1 = next(iter(pe.geom.pins.values()))      # zero-area elements: step, open end, gap
    h = p1.heading or 0.0
    if pe.type == "MOPEN":   # the pin heading points into the line; label goes beyond the open end
        return p1.x - math.cos(h) * off, p1.y - math.sin(h) * off, "center"
    w = max((p.width or 0) for p in pe.geom.pins.values())
    d = w / 2 + off / 2                         # beside the strip
    return p1.x - math.sin(h) * d, p1.y + math.cos(h) * d, "center"


def render(layout: Layout, diags: list[Diagnostic], out_dir: Path, show: bool) -> list[Path]:
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(10, 7.5))
    draw(fig, layout, diags)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / "layout.png", out_dir / "layout.svg"]
    fig.savefig(paths[0], dpi=150)
    fig.savefig(paths[1])
    if show:
        plt.show()
    plt.close(fig)
    return paths


def draw(fig, layout: Layout, diags: list[Diagnostic], port_text: dict[int, str] | None = None,
         marks: list[tuple[str, str | None, str]] = ()) -> None:
    """Layout preview on a matplotlib Figure (no pyplot: usable inside the GUI). `port_text`: port number -> label
    instead of its number and reference impedance (a device lead, for example). `marks`: (reference, pin, text) puts a
    marked connection point at a pin; pin None replaces the element's reference label by the text."""
    from matplotlib.patches import Circle

    x0, y0, x1, y1 = (v * MM for v in layout.bbox)
    span = max(x1 - x0, y1 - y0, 1.0)
    ax = fig.add_subplot(111)
    ax.set_facecolor("#eef3e8")             # substrate

    for poly in _polys(layout.bottom):      # bottom-layer copper (B.Cu), under the top copper
        ax.add_patch(_patch(poly, facecolor=BOTTOM, edgecolor=BOTTOM_EDGE, lw=0.8, alpha=0.55, hatch="\\\\",
                            zorder=1))
    stk = layout.stackup
    if stk is not None and layout.layers:          # stackup: one colour per copper layer, top drawn last
        from matplotlib.patches import Patch
        handles = []
        for k in sorted(layout.layers, reverse=True):
            col = LAYER_COLORS[(k - 1) % len(LAYER_COLORS)]
            top = k == min(layout.layers)
            for poly in _polys(layout.layers[k]):
                ax.add_patch(_patch(poly, facecolor=col, edgecolor="black", lw=0.6, alpha=0.85 if top else 0.5,
                                    zorder=2 + (stk.n - k) / stk.n))
            handles.append(Patch(facecolor=col, alpha=0.7, label=f"L{k} ({stk.kicad_name(k)})"))
        ax.legend(handles=handles[::-1], fontsize=7, loc="upper right")
    else:
        for poly in _polys(layout.copper):
            ax.add_patch(_patch(poly, facecolor=COPPER, edgecolor=COPPER_EDGE, lw=0.8, zorder=2))

    # element boundaries (reference planes) and labels
    own = {ref: text for ref, pin, text in marks if pin is None}
    for pe in layout.elements:
        for poly in pe.geom.polygons:
            ax.add_patch(_patch(poly, facecolor="none", edgecolor="#5a3a1a", lw=0.4, ls=(0, (3, 2)), zorder=3))
        for poly in pe.geom.bottom:
            ax.add_patch(_patch(poly, facecolor="none", edgecolor=BOTTOM_EDGE, lw=0.4, ls=(0, (3, 2)), zorder=3))
        for pin in pe.geom.pins.values():
            if pin.heading is None or pin.width is None:
                continue
            nx, ny = -math.sin(pin.heading), math.cos(pin.heading)
            h = pin.width / 2
            ax.plot([(pin.x - nx * h) * MM, (pin.x + nx * h) * MM], [(pin.y - ny * h) * MM, (pin.y + ny * h) * MM],
                    color="#3b2410", lw=0.9, zorder=4)
        lx, ly, ha = _label_pos(pe, span / MM)
        ax.annotate(own.get(pe.ref, pe.ref), (lx * MM, ly * MM), fontsize=7, ha=ha, va="center", zorder=6,
                    color="black", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))

    for pe in layout.elements:          # lumped component bodies across their pad gaps
        for lp in pe.geom.lumped:
            ax.add_patch(_patch(lp.box, facecolor="#2f4f6f", edgecolor="black", lw=0.6, hatch="////",
                                alpha=0.85, zorder=5))

    for v in layout.vias:
        ax.add_patch(Circle((v.x * MM, v.y * MM), v.drill / 2 * MM, facecolor="#333333",
                                edgecolor="black", lw=0.5, zorder=5))
    for v in layout.layer_vias:                     # stackup vias: drill, anti-pad (signal vias) dashed
        ax.add_patch(Circle((v.x * MM, v.y * MM), v.drill / 2 * MM, facecolor="#333333", edgecolor="black", lw=0.5,
                            zorder=5))
        if not v.ground:
            ax.add_patch(Circle((v.x * MM, v.y * MM), v.antipad / 2 * MM, facecolor="none", edgecolor="#555555",
                                lw=0.6, ls="--", zorder=5))

    # ports: reference plane + arrow pointing into the structure
    alen = 0.06 * span
    for p in layout.ports:
        f = p.frame
        if f.kind == "gap":                 # balanced gap feed: + terminal marked
            ax.plot([f.x * MM], [f.y * MM], marker="D", color=PORT_COLOR, ms=7, zorder=7)
            ax.annotate(f"P{p.number} (gap)\n{p.z0:g} Ω", (f.x * MM, f.y * MM), xytext=(10, 6),
                        textcoords="offset points", fontsize=8, color=PORT_COLOR, zorder=7)
            continue
        hx, hy = math.cos(f.heading), math.sin(f.heading)
        nx, ny = -hy, hx
        h = (f.width or 0) / 2 * MM * 1.4
        px, py = f.x * MM, f.y * MM
        ax.plot([px - nx * h, px + nx * h], [py - ny * h, py + ny * h], color=PORT_COLOR, lw=2.5, zorder=7)
        ax.annotate("", xy=(px, py), xytext=(px + hx * alen, py + hy * alen),
                    arrowprops=dict(arrowstyle="-|>", color=PORT_COLOR, lw=1.5), zorder=7)
        own = (port_text or {}).get(p.number)           # long text: along the reference plane
        ax.annotate(own or f"P{p.number}\n{p.z0:g} Ω", (px + hx * alen * 1.35, py + hy * alen * 1.35), fontsize=8,
                    color=PORT_COLOR, ha="center", va="center", rotation=90 if own and abs(hx) > 0.7 else 0, zorder=7)

    for ref, pin, text in marks:
        pe = next((e for e in layout.elements if e.ref == ref), None)
        if pin is None or pe is None:
            continue
        q = pe.geom.pins[pin]
        left = q.x * MM > (x0 + x1) / 2
        ax.plot([q.x * MM], [q.y * MM], marker="o", ms=8, mfc="none", mec=DC_COLOR, mew=2, zorder=8)
        ax.annotate(text, (q.x * MM, q.y * MM), xytext=(-26 if left else 26, 0), textcoords="offset points", fontsize=8,
                    color=DC_COLOR, ha="right" if left else "left", va="center", zorder=8,
                    arrowprops=dict(arrowstyle="-|>", color=DC_COLOR, lw=1.5))

    pad = 0.12 * span
    ax.set_xlim(x0 - pad, x1 + pad)
    ax.set_ylim(y0 - pad, y1 + pad)
    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ax.grid(True, lw=0.3, alpha=0.5)
    s = layout.substrate
    if stk is not None:
        ax.set_title(f"{layout.name}  —  {x1 - x0:.2f} × {y1 - y0:.2f} mm\n{s.name}: {stk.summary()}", fontsize=9)
        notes = [str(d) for d in diags if d.level in ("warning", "error")]
        if notes:
            fig.text(0.01, 0.01, "\n".join(notes[:8]), fontsize=7, color="#a02020", va="bottom", family="monospace")
        fig.tight_layout(rect=(0, 0.03 * min(len(notes), 8), 1, 1))
        return
    ax.set_title(f"{layout.name}  —  {x1 - x0:.2f} × {y1 - y0:.2f} mm\n"
                 f"{s.name}: Er={s.er:g}, H={s.h * MM:g} mm, T={s.t * 1e6:g} µm, TanD={s.tand:g}"
                 + (f" @ {s.dielectric.f_ref / 1e9:g} GHz, wideband" if s.dielectric is not None else ""),
                 fontsize=10)
    notes = [str(d) for d in diags if d.level in ("warning", "error")]
    if notes:
        fig.text(0.01, 0.01, "\n".join(notes[:8]), fontsize=7, color="#a02020", va="bottom", family="monospace")
    fig.tight_layout(rect=(0, 0.03 * min(len(notes), 8), 1, 1))

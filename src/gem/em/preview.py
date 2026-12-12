"""Mesh preview: layout with the generated x/y mesh lines (spec §7.1 --show-mesh)."""
from __future__ import annotations

from pathlib import Path

from ..layout.placer import Layout
from ..layout.preview import COPPER, COPPER_EDGE, _patch, _polys
from .openems import EMPlan


def _patch_mm(poly, **kw):
    """Patch of a polygon already in mm."""
    from matplotlib.patches import Polygon as MPoly
    return MPoly(list(poly.exterior.coords), closed=True, **kw)


def render_mesh(layout: Layout, pl: EMPlan, out_dir: Path, show: bool) -> Path:
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(11, 8))
    if pl.open:                            # open board: substrate outline and bottom copper (spec §8.8)
        bx0, by0, bx1, by1 = pl.board
        ax.add_patch(plt.Rectangle((bx0, by0), bx1 - bx0, by1 - by0, facecolor="#e4efd8", edgecolor="#5a7a3a",
                                   lw=1.0, zorder=0))
        for poly in pl.bottom:
            ax.add_patch(_patch_mm(poly, facecolor="#6f8fbf", edgecolor="#2f4f7f", lw=0.6, alpha=0.35, zorder=1))
    for poly in _polys(layout.copper):
        ax.add_patch(_patch(poly, facecolor=COPPER, edgecolor=COPPER_EDGE, lw=0.6, alpha=0.8, zorder=1))
    lx, ly = pl.lines["x"], pl.lines["y"]
    ax.vlines(lx, ly[0], ly[-1], color="#2050a0", lw=0.3, zorder=2)
    ax.hlines(ly, lx[0], lx[-1], color="#2050a0", lw=0.3, zorder=2)
    for p in pl.ports:                     # numerical port sections (outside the reference planes)
        if p.kind != "msl":                # lumped port: marker only
            ax.plot([p.pos[0]], [p.pos[1]], marker="o", color="#1f5fbf", ms=6, zorder=4)
            ax.annotate(f"P{p.number} ({p.kind})", (p.pos[0], p.pos[1]), color="#1f5fbf", fontsize=9, zorder=4)
            continue
        k = 0 if p.axis == "x" else 1
        a, b = sorted([p.pos[k], p.boundary])
        o = p.pos[1 - k]
        box = (a, o - p.width / 2, b - a, p.width) if k == 0 else (o - p.width / 2, a, p.width, b - a)
        ax.add_patch(plt.Rectangle(box[:2], box[2], box[3], facecolor="none", edgecolor="#1f5fbf",
                                   lw=1.2, ls="--", zorder=3))
        ax.annotate(f"P{p.number}", (p.pos[0], p.pos[1]), color="#1f5fbf", fontsize=9, zorder=4)
    ax.set_xlim(lx[0], lx[-1])
    ax.set_ylim(ly[0], ly[-1])
    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    nz = len(pl.lines["z"]) - 1
    ax.set_title(f"{layout.name} mesh: {len(lx) - 1} x {len(ly) - 1} x {nz} = {pl.cells / 1e6:.3f} Mcells, "
                 f"edge {pl.edge_res:.3g} mm, max {pl.max_res:.3g} mm\n"
                 f"boundaries {', '.join(pl.boundaries)}  "
                 + ("(green: board, blue: bottom copper, dots: lumped ports)" if pl.open
                    else "(dashed: numerical port sections, de-embedded)"),
                 fontsize=9)
    fig.tight_layout()
    out = out_dir / "mesh_xy.png"
    fig.savefig(out, dpi=150)
    if show:
        plt.show()
    plt.close(fig)
    return out

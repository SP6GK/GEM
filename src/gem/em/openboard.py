"""Open-board EM mode (EMSETUP Ground=board|none, spec §8.8): antennas.

The board is a finite dielectric slab in open space, absorbing (PML) boundaries on all six faces:

* Ground=board: a ground plane (bottom copper) covers the whole board; Ground=none: only the
  bottom copper that elements draw (two-layer antennas such as log-periodic arrays).
* Ports are lumped (openEMS lumped ports, reference impedance = PORT Z): a PORT on a line pin is a
  vertical port from the bottom copper up to the strip end ("edge" port, like an edge-launch
  connector; the board ends at that plane), a PORT on a gap pin a planar port across the feed gap.
* A near-field box inside the PML records the frequency-domain fields for the far-field
  transform (gem.em.farfield).

Drawing unit mm, as in gem.em.openems.
"""
from __future__ import annotations

import math

import numpy as np
from shapely.geometry import Polygon

from ..diagnostics import Diagnostic, error, info, warning
from .openems import (AXIS, C0, MM, PML_CELLS, EMPlan, EMPort, _axis_edges, _gaps, _lumped_axis, _merge,
                      _plan_dielectric, _plan_fields, _polys)

NF2FF_CELLS = 3             # recording box this many cells inside the PML
FD_OVERSAMPLING = 4         # frequency-domain dumps sampled at 4x the Nyquist rate (as openEMS' TD probes)


def _mm(polys) -> list[Polygon]:
    return [Polygon([(x * MM, y * MM) for x, y in p.exterior.coords],
                    [[(x * MM, y * MM) for x, y in r.coords] for r in p.interiors]) for p in polys]


def _axis_of(angle: float) -> tuple[str, int] | None:
    c, s = math.cos(angle), math.sin(angle)
    if abs(abs(c) - 1) < 1e-9:
        return "x", int(round(c))
    if abs(abs(s) - 1) < 1e-9:
        return "y", int(round(s))
    return None


def parse_ff(em, sw) -> tuple[list[float], list[float]]:
    """(pattern frequencies, all far-field frequencies) from EMSETUP FarField / FFPoints."""
    from .fields import parse_freqs
    t = (em.far_field or "").strip()
    pattern = [] if t.lower() in ("off", "none", "no", "0") else parse_freqs(t or "on", sw)
    extra = []
    if pattern and em.ff_points and em.ff_points > 1:
        extra = list(np.linspace(sw.start, sw.stop, int(em.ff_points)))
    elif pattern and em.ff_points == 1:
        extra = [0.5 * (sw.start + sw.stop)]
    allf = sorted({round(f, 3) for f in pattern + extra})
    return pattern, [float(f) for f in allf]


def board_rect(design, layout, ports: list[EMPort] | None = None):
    """Board (substrate, and with Ground=board the ground plane) extent in mm: copper extent plus
    BoardMargin (default lambda0/4 at the sweep centre with a ground plane, 2 H without); the side of
    an edge port ends at its reference plane. Returns ((x0, y0, x1, y1) | None, diagnostics)."""
    em, sw = design.em_setup, design.sweep
    h = layout.substrate.h * MM
    f_c = 0.5 * (sw.start + sw.stop)
    if ports is None:
        ports = []
        for p in layout.ports:
            f = p.frame
            ax = None if f.heading is None or f.kind == "gap" else _axis_of(f.heading)
            if ax is not None:
                ports.append(EMPort(p.number, p.ref, p.z0, ax[0], ax[1], (f.x * MM, f.y * MM), (f.width or 0) * MM,
                                    0.0, kind="edge"))
    x0, y0, x1, y1 = (v * MM for v in layout.bbox)
    for v in layout.vias:
        x0, x1 = min(x0, (v.x - v.pad / 2) * MM), max(x1, (v.x + v.pad / 2) * MM)
        y0, y1 = min(y0, (v.y - v.pad / 2) * MM), max(y1, (v.y + v.pad / 2) * MM)
    ground = (em.ground or "plane").lower()
    bm = em.board_margin * MM if em.board_margin is not None else (C0 / f_c / 4 * MM if ground == "board" else 2 * h)
    blo = {"x": x0 - bm, "y": y0 - bm}
    bhi = {"x": x1 + bm, "y": y1 + bm}
    diags = []
    for p in ports:
        if p.kind != "edge":
            continue
        k = AXIS[p.axis]
        extreme = (x1, y1)[k] if p.sign > 0 else (x0, y0)[k]
        if abs(p.pos[k] - extreme) > 1e-6:
            diags.append(error(p.ref, f"EM: P{p.number} is not on the board edge - copper extends beyond its "
                                      f"reference plane; lengthen its feed line"))
            continue
        if p.sign > 0:
            bhi[p.axis] = p.pos[k]
        else:
            blo[p.axis] = p.pos[k]
    if diags:
        return None, diags
    return (blo["x"], blo["y"], bhi["x"], bhi["y"]), diags


def plan_open(design, layout, fast: bool = False, refine: float = 1.0) -> tuple[EMPlan | None, list[Diagnostic]]:
    diags: list[Diagnostic] = []
    s, em, sw = layout.substrate, design.em_setup, design.sweep
    ground = em.ground.lower()
    h = s.h * MM
    f_max = sw.stop
    f_c = 0.5 * (sw.start + sw.stop)
    mesh_res = 10.0 if fast else em.mesh_res
    er_mesh = float(s.er_f(f_max)) if s.dielectric is not None else s.er
    max_res = C0 / (f_max * math.sqrt(er_mesh)) / mesh_res * MM / refine
    max_res_air = C0 / f_max / mesh_res * MM / refine

    top = _mm(_polys(layout.copper))
    bot = _mm(_polys(layout.bottom))
    widths = [p.width * MM for pe in layout.elements for p in pe.geom.pins.values() if p.width]
    w_min = min(widths) if widths else h
    d = (min(h / 2, w_min / 2) if fast else min(h / 4, w_min / 4)) / refine
    gap_cells = 2 if fast else em.gap_cells

    # ---- ports ----
    ports: list[EMPort] = []
    for p in layout.ports:
        f = p.frame
        if f.kind == "gap":
            ax = None if f.axis is None else _axis_of(f.axis)
            if ax is None:
                diags.append(error(p.ref, "EM: a gap feed must be oriented along x or y"))
                continue
            ports.append(EMPort(p.number, p.ref, p.z0, ax[0], ax[1], (f.x * MM, f.y * MM), f.width * MM, 0.0,
                                kind="gap", gap=f.gap * MM))
        else:
            ax = None if f.heading is None else _axis_of(f.heading)
            if ax is None:
                diags.append(error(p.ref, "EM: port must face along x or y"))
                continue
            ports.append(EMPort(p.number, p.ref, p.z0, ax[0], ax[1], (f.x * MM, f.y * MM), f.width * MM, 0.0,
                                kind="edge"))
    if diags:
        return None, diags

    board, bd = board_rect(design, layout, ports)
    if board is None:
        return None, bd
    if ground == "board":
        bot = bot + [Polygon([(board[0], board[1]), (board[2], board[1]), (board[2], board[3]), (board[0], board[3])])]
    for p in ports:                         # an edge port needs copper below its strip end
        if p.kind != "edge":
            continue
        k = AXIS[p.axis]
        q = list(p.pos)
        q[k] -= p.sign * 1e-3
        from shapely.geometry import Point
        if not any(b.buffer(1e-6).contains(Point(*q)) for b in bot):
            diags.append(error(p.ref, f"EM: P{p.number} feeds a line without copper below it: an edge port "
                                      f"needs a ground plane (EMSETUP Ground=board) or bottom copper there"))
    if diags:
        return None, diags

    # ---- copper edges, per layer; port terminals get exact lines instead of the thirds rule ----
    e_top, v_top = _axis_edges(top, d)
    e_bot, v_bot = _axis_edges(bot, d)
    exact = {"x": [], "y": []}
    tol = 1e-6

    def drop(edges, axis, c, lo, hi):
        return [e for e in edges if not (e.axis == axis and abs(e.c - c) < tol and e.hi > lo + tol and e.lo < hi - tol)]

    for p in ports:
        k = AXIS[p.axis]
        o = "y" if p.axis == "x" else "x"
        tl, th = p.pos[1 - k] - p.width / 2, p.pos[1 - k] + p.width / 2
        if p.kind == "gap":
            a, b = p.pos[k] - p.gap / 2, p.pos[k] + p.gap / 2
            e_top = drop(drop(e_top, p.axis, a, tl, th), p.axis, b, tl, th)
            n = max(2, int(round(gap_cells * refine)))
            exact[p.axis] += list(np.linspace(a, b, n + 1))
            cell = p.gap / n
            exact[p.axis] += [a - cell, b + cell]
            exact[o] += [tl, th]
        else:
            c = p.pos[k]
            e_top = drop(e_top, p.axis, c, tl, th)
            e_bot = [e for e in e_bot if not (e.axis == p.axis and abs(e.c - c) < tol)]
            exact[p.axis] += [c, c - p.sign * d, c + p.sign * d]
            exact[o] += [tl, th]
    g_top = _gaps(e_top, h, max(1, int(round(gap_cells * refine))))
    g_bot = _gaps(e_bot, h, max(1, int(round(gap_cells * refine))))
    edges = e_top + e_bot
    d_min = min([d] + [e.res for e in edges] + [g[3] for g in g_top + g_bot]
                + [p.gap / max(2, int(round(gap_cells * refine))) for p in ports if p.kind == "gap"])

    # ---- domain: air (Margin, AirTop; default lambda/4 at the sweep centre) + PML ----
    q = C0 / f_c / 4 * MM
    air = em.margin * MM if em.margin else q
    air_z = em.air_top * MM if em.air_top else q
    lo = {"x": board[0] - air - PML_CELLS * max_res_air, "y": board[1] - air - PML_CELLS * max_res_air}
    hi = {"x": board[2] + air + PML_CELLS * max_res_air, "y": board[3] + air + PML_CELLS * max_res_air}
    fixed = {"x": [lo["x"], hi["x"], board[0], board[2]], "y": [lo["y"], hi["y"], board[1], board[3]]}
    for e in edges:
        fixed[e.axis] += [e.c - e.out * e.res / 3, e.c + e.out * 2 * e.res / 3]
    for ax, a, b, cell in g_top + g_bot:
        first, last = a + 2 * cell / 3, b - 2 * cell / 3
        n = max(1, int(round((last - first) / cell)))
        fixed[ax] += list(np.linspace(first, last, n + 1))
    for a in "xy":
        fixed[a] += exact[a]
    soft = {"x": [v[0] for v in v_top + v_bot], "y": [v[1] for v in v_top + v_bot]}
    for pe in layout.elements:
        for lp in pe.geom.lumped:
            ax = _lumped_axis(lp)
            if ax is None:
                diags.append(error(pe.ref, "EM: lumped element must be oriented along x or y"))
                continue
            bx0, by0, bx1, by1 = (v * MM for v in lp.box.bounds)
            fixed["y" if ax == 0 else "x"] += [by0, by1] if ax == 0 else [bx0, bx1]
    if diags:
        return None, diags
    for v in layout.vias:
        nv = max(2, int(round(em.via_cells * refine)))
        r = v.drill / 2 * MM
        for ax, c in (("x", v.x * MM), ("y", v.y * MM)):
            fixed[ax] += list(c + np.linspace(-r, r, nv + 1))
        d_min = min(d_min, 2 * r / nv)
    merge_tol = d_min / 4
    from CSXCAD import ContinuousStructure
    grid = ContinuousStructure().GetGrid()
    grid.SetDeltaUnit(1e-3)
    lines = {}
    from CSXCAD.SmoothMeshLines import SmoothMeshLines
    bl = {"x": (board[0], board[2]), "y": (board[1], board[3])}
    for a in "xy":
        merged = _merge([v for v in fixed[a] if lo[a] - 1e-9 <= v <= hi[a] + 1e-9], merge_tol)
        for v in sorted(set(soft[a])):
            if lo[a] < v < hi[a] and np.min(np.abs(merged - v)) >= d / 2:
                merged = np.sort(np.append(merged, v))
        # substrate cells over the board, graded up to the air cell outside it
        inner = merged[(merged >= bl[a][0] - 1e-9) & (merged <= bl[a][1] + 1e-9)]
        inner = np.asarray(SmoothMeshLines(inner, max_res, 1.4))
        outer = merged[(merged < bl[a][0] - 1e-9) | (merged > bl[a][1] + 1e-9)]
        lines[a] = np.asarray(SmoothMeshLines(np.sort(np.concatenate([inner, outer])), max_res_air, 1.4))

    # z: substrate cells, graded down to the finest lateral cell at each copper plane
    nz = max(int(4 * refine), min(int(8 * refine), int(math.ceil(h / (2 * d)))))
    dz = h / nz
    offs, step, z = [], d_min, 0.0
    while d_min < dz and step < dz:
        z += step
        offs.append(z)
        step *= 1.4
    zone = offs[-1] if offs else 0.0
    z_lo = zone if bot else 0.0                 # uniform part of the substrate between the graded zones
    z_hi = h - zone
    if z_hi - z_lo < dz:                        # thin substrate: no room for grading inside
        zfix = list(np.linspace(0, h, nz + 1))
    else:
        zfix = list(np.linspace(z_lo, z_hi, max(1, int(math.ceil((z_hi - z_lo) / dz))) + 1)) + [0.0, h]
        zfix += [h - o for o in offs] + ([o for o in offs] if bot else [])
    zfix += [h + o for o in offs] + ([-o for o in offs] if bot else [])
    zlo = -air_z - PML_CELLS * max_res_air
    zhi = h + air_z + PML_CELLS * max_res_air
    zfix += [zlo, zhi]
    grid.SetLines("z", _merge(zfix, d_min / 4))
    grid.SmoothMeshLines("z", max_res_air, 1.4)
    lines["z"] = np.array(grid.GetLines("z"))

    end_db = -20.0 if fast else em.end_crit_db
    pl = EMPlan(lines=lines, boundaries=["PML_8"] * 6, ports=ports, h=h, edge_res=d_min, max_res=max_res,
                ext_cell=max_res, f=sw.freqs(), f_max=f_max, kappa=0.0, end_criteria=10 ** (end_db / 10),
                max_timesteps=int(em.max_timesteps), epsilon=s.er, open=True, ground=ground, board=board,
                bottom=bot)
    _plan_dielectric(pl, s, em, sw)
    if not _plan_fields(pl, em, sw, diags):
        return None, diags
    if bot and pl.field_f:
        pl.field_z["Jbot"] = 0.0
    try:
        pl.ff_pattern, pl.ff_f = parse_ff(em, sw)
    except Exception as e:  # noqa: BLE001 - unit errors in FarField
        return None, diags + [error(None, f"EM: FarField: {e}")]
    if pl.ff_f:
        k = PML_CELLS + NF2FF_CELLS
        lx, ly, lz = lines["x"], lines["y"], lines["z"]
        pl.nf2ff = ([float(lx[k]), float(ly[k]), float(lz[k])], [float(lx[-1 - k]), float(ly[-1 - k]), float(lz[-1 - k])])
        pl.notes.append("far field at " + ", ".join(f"{f / 1e9:g}" for f in pl.ff_pattern) + " GHz"
                        + (f" (+ {len(pl.ff_f)} frequencies for gain vs f)" if len(pl.ff_f) > len(pl.ff_pattern) else ""))
    pl.notes.append(f"open board ({'ground plane' if ground == 'board' else 'no ground plane'}): "
                    f"{board[2] - board[0]:.1f} x {board[3] - board[1]:.1f} mm, air {air:.1f} mm, "
                    + ", ".join(f"P{p.number} {p.kind} port" for p in ports))
    return pl, diags


def build_open(design, layout, pl: EMPlan, excite: int):
    """openEMS model of an open board (spec §8.8). Returns (fdtd, csx, ports, nf2ff box or None)."""
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    s, em = layout.substrate, design.em_setup
    h = pl.h
    fdtd = openEMS(NrTS=pl.max_timesteps, EndCriteria=pl.end_criteria)
    fdtd.SetGaussExcite(0.55 * pl.f_max, 0.45 * pl.f_max)
    fdtd.SetBoundaryCond(pl.boundaries)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for a in "xyz":
        grid.SetLines(a, pl.lines[a])
    lx, ly = pl.lines["x"], pl.lines["y"]
    bx0, by0, bx1, by1 = pl.board
    if pl.debye is not None:
        from CSXCAD.CSProperties import CSPropDebyeMaterial
        sub = CSPropDebyeMaterial(csx.GetParameterSet(), order=len(pl.debye.poles), epsilon=pl.debye.eps_inf)
        sub.SetName("substrate")
        for k, (d_eps, f_k) in enumerate(pl.debye.poles):
            sub.SetDispersiveMaterialProperty(k, eps_delta=d_eps, eps_relax=1 / (2 * math.pi * f_k))
        csx.AddProperty(sub)
    else:
        sub = csx.AddMaterial("substrate", epsilon=pl.epsilon or s.er, kappa=pl.kappa)
    sub.AddBox([bx0, by0, 0], [bx1, by1, h], priority=0)
    copper = csx.AddMetal("copper") if not em.losses else csx.AddConductingSheet("copper", conductivity=s.cond,
                                                                                  thickness=s.t)
    thick = em.metal_model == "thick" and s.t > 0
    if thick:
        solid = csx.AddMaterial("copper_thick", kappa=s.cond) if em.losses else csx.AddMetal("copper_thick")
    for pe in layout.elements:
        for poly in pe.geom.polygons:
            xs = [x * MM for x, _ in poly.exterior.coords[:-1]]
            ys = [y * MM for _, y in poly.exterior.coords[:-1]]
            if thick:
                solid.AddLinPoly([xs, ys], "z", h, s.t * MM, priority=10)
            else:
                copper.AddPolygon([xs, ys], "z", h, priority=10)
    for poly in pl.bottom:                   # bottom copper (and ground plane) as sheet at z = 0
        for part in ([poly] if not poly.interiors else _no_holes(poly)):
            xs = [x for x, _ in part.exterior.coords[:-1]]
            ys = [y for _, y in part.exterior.coords[:-1]]
            copper.AddPolygon([xs, ys], "z", 0.0, priority=10)
    for pe in layout.elements:
        for k, lp in enumerate(pe.geom.lumped):
            vals = {n: v for n, v in (("R", lp.R), ("L", lp.L), ("C", lp.C)) if v}
            le = csx.AddLumpedElement(f"{pe.ref}_{k}", ny=_lumped_axis(lp), caps=True,
                                      LEtype=1 if lp.series else 0, **vals)
            b0, c0, b1, c1 = (v * MM for v in lp.box.bounds)
            le.AddBox([b0, c0, h], [b1, c1, h], priority=15)
    if layout.vias:
        via = csx.AddMetal("via")
        for v in layout.vias:
            via.AddCylinder([v.x * MM, v.y * MM, 0], [v.x * MM, v.y * MM, h], v.drill / 2 * MM, priority=20)
    for name, z in pl.field_z.items():
        dump = csx.AddDump(name, dump_type=13 if name in ("Jcu", "Jbot") else 10, file_type=1,
                           frequency=list(pl.field_f), over_sampling=FD_OVERSAMPLING)
        dump.AddBox([lx[0], ly[0], z], [lx[-1], ly[-1], z])

    ports = []
    for p in pl.ports:
        k = AXIS[p.axis]
        start, stop = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        o = 1 - k
        start[o], stop[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
        if p.kind == "gap":                   # planar, across the gap; + terminal towards axis*sign
            start[k], stop[k] = p.pos[k] - p.sign * p.gap / 2, p.pos[k] + p.sign * p.gap / 2
            start[2] = stop[2] = h
            ports.append(fdtd.AddLumpedPort(p.number, p.z0, start, stop, p.axis,
                                            excite=1 if p.number == excite else 0, priority=5))
        else:                                 # vertical, ground (z = 0) -> strip end (z = H)
            start[k] = stop[k] = p.pos[k]
            stop[2] = h
            ports.append(fdtd.AddLumpedPort(p.number, p.z0, start, stop, "z",
                                            excite=1 if p.number == excite else 0, priority=5))
    nf = None
    if pl.nf2ff is not None:
        # FD dumps accumulate at the plain Nyquist rate of the excitation by default: too coarse near
        # f_max (NF2FF of a dipole off by 20 % at 0.9 f_max); oversample like the time-domain probes
        nf = fdtd.CreateNF2FFBox(start=pl.nf2ff[0], stop=pl.nf2ff[1], frequency=list(pl.ff_f),
                                 over_sampling=FD_OVERSAMPLING)
    return fdtd, csx, ports, nf


def _no_holes(poly: Polygon) -> list[Polygon]:
    """Polygon with holes -> hole-free pieces (CSXCAD polygons have no holes): split at the holes'
    centres along x."""
    from shapely.geometry import box
    xs = sorted({poly.bounds[0], poly.bounds[2]} | {h.centroid.x for h in poly.interiors})
    out = []
    for a, b in zip(xs[:-1], xs[1:]):
        piece = poly.intersection(box(a, poly.bounds[1] - 1, b, poly.bounds[3] + 1))
        for g in _polys(piece):
            out += [g] if not g.interiors else _no_holes(g)
    return out


def simulate_open(design, layout, pl: EMPlan, out_dir, progress, excite: list[int]):
    """Run each excitation; S from the lumped ports (reference = PORT Z); far field per excitation."""
    import os
    import skrf as rf
    from .openems import _convergence, _redirect_fds
    diags: list[Diagnostic] = []
    n = len(pl.ports)
    f = pl.f
    srt = sorted(pl.ports, key=lambda p: p.number)
    order = {p.number: k for k, p in enumerate(srt)}
    S = np.full((len(f), n, n), np.nan, dtype=complex)
    field_inc: dict[int, np.ndarray] = {}
    for j in excite:
        sim_dir = out_dir / f"port_{j}"
        sim_dir.mkdir(parents=True, exist_ok=True)
        progress(f"EM: exciting port {j}/{n}, {pl.cells / 1e6:.2f} Mcells (open board) ...")
        fdtd, csx, ports, nf = build_open(design, layout, pl, j)
        log = out_dir / f"port_{j}.log"
        cwd = os.getcwd()
        try:
            with _redirect_fds(log):
                fdtd.Run(str(sim_dir), cleanup=True, verbose=1)
        finally:
            os.chdir(cwd)
        conv = _convergence(log, pl)
        if conv:
            diags.append(warning(None, f"EM port {j}: {conv}"))
        inc = None
        for p, op in zip(pl.ports, ports):
            op.CalcPort(str(sim_dir), f, ref_impedance=p.z0)
            if p.number == j:
                inc = np.array(op.uf_inc)
        for p, op in zip(pl.ports, ports):
            S[:, order[p.number], order[j]] = np.array(op.uf_ref) / inc
        if pl.field_f:
            for p, op in zip(pl.ports, ports):
                if p.number == j:
                    op.CalcPort(str(sim_dir), np.array(pl.field_f), ref_impedance=p.z0)
                    field_inc[j] = np.array(op.uf_inc) / np.sqrt(p.z0)
        if nf is not None:
            from .farfield import compute
            for p, op in zip(pl.ports, ports):
                if p.number == j:
                    progress(f"EM: far field, port {j} ...")
                    path = compute(nf, sim_dir, out_dir, pl, p, op, layout)
                    diags.append(info(p.ref, f"EM far field: {path.name}"))
    if pl.field_f:
        from .fields import write_meta
        diags.append(info(None, f"EM fields: {write_meta(out_dir, pl, layout, field_inc)}"))
    for i in range(n):
        for k in range(n):
            if np.isnan(S[0, i, k]) and not np.isnan(S[0, k, i]):
                S[:, i, k] = S[:, k, i]
    if np.isnan(S).any():
        diags.append(warning(None, "EM: some S-parameters are unknown (only a subset of ports excited)"))
    net = rf.Network(frequency=rf.Frequency.from_f(f, unit="Hz"), s=S, z0=[p.z0 for p in srt], name=design.name)
    return net, diags

"""EM model of a multi-layer STACKUP design (spec §8.9, M19).

* Copper: solid, T thick, centred on the layer (gem.stackup: z = 0 at the centre of LN) - conductive
  material (Cond) with losses, PEC without. Sheets at the layer centres would put every trace H + T
  from its plane instead of H: on 0.2 mm dielectrics Z0 came out 9-17 % high (M19). Ground planes
  are slabs over the whole lateral domain with clearance holes (anti-pads) where signal vias cross.
* Dielectrics: one box per dielectric between adjacent layer centres, over the whole domain.
* z extent: an outer ground plane ends the domain (PEC boundary there); an outer signal layer gets
  air (AirTop, default 15 x the largest dielectric) and PML.
* Lateral: as microstrip (margin 10 x the stack height, PML on all sides).
* Ports: the de-embedded microstrip port (gem.em.openems) on the trace's layer, its voltage probe
  towards the nearest ground plane (above or below); a trace exactly midway between two planes uses
  openEMS' StripLinePort (symmetric probes and excitation). Port sections 12 x the plane distance.
* Vias (LayerVia): PEC barrel from a to b (blind) or through the whole stack, pads on their layers
  (element copper), anti-pads in crossed planes (signal vias), connected to every plane (SVIAG).
"""
from __future__ import annotations

import math

import numpy as np
from shapely.geometry import Point, Polygon, box

from ..diagnostics import Diagnostic, error, warning
from .openems import (AXIS, C0, MM, PML_CELLS, EMPlan, EMPort, _axis_edges, _fence_lines, _gaps, _lumped_axis,
                      _merge, _polys)


def _mm(geom) -> list[Polygon]:
    return [Polygon([(x * MM, y * MM) for x, y in p.exterior.coords],
                    [[(x * MM, y * MM) for x, y in r.coords] for r in p.interiors]) for p in _polys(geom)]


def plan_stackup(design, layout, fast: bool = False, refine: float = 1.0):
    diags: list[Diagnostic] = []
    stk = layout.stackup
    em, sw = design.em_setup, design.sweep
    n = stk.n
    zl = {k: stk.z(k) * MM for k in range(1, n + 1)}
    t = stk.t * MM
    h_min = min(stk.h) * MM
    f_max = sw.stop
    mesh_res = 10.0 if fast else em.mesh_res
    er_max = max(stk.er)
    max_res = C0 / (f_max * math.sqrt(er_max)) / mesh_res * MM / refine
    max_res_air = C0 / f_max / mesh_res * MM / refine

    layers = {k: _mm(g) for k, g in layout.layers.items()}
    widths = [p.width * MM for pe in layout.elements for p in pe.geom.pins.values() if p.width]
    w_min = min(widths) if widths else h_min
    d = (min(h_min / 2, w_min / 2) if fast else min(h_min / 4, w_min / 4)) / refine
    gap_cells = 2 if fast else em.gap_cells

    # ---- ports: line pins; probe towards the nearest plane
    ports: list[EMPort] = []
    port_meta = {}
    for p in layout.ports:
        f = p.frame
        if f.kind == "gap" or f.heading is None:
            diags.append(error(p.ref, "EM: a stackup port needs a line pin facing along x or y"))
            continue
        c, s = math.cos(f.heading), math.sin(f.heading)
        if abs(abs(c) - 1) < 1e-9:
            axis, sign = "x", int(round(c))
        elif abs(abs(s) - 1) < 1e-9:
            axis, sign = "y", int(round(s))
        else:
            diags.append(error(p.ref, f"EM: port must face along x or y (faces {math.degrees(f.heading):.1f}°)"))
            continue
        k = f.layer or 1
        above, below = stk.planes_around(k)
        if f.kind == "cpw":                     # CPWG on L1 over the plane below (M20)
            if below is None:
                diags.append(error(p.ref, "EM: CPWG needs a ground plane below its layer"))
                continue
            ep = EMPort(p.number, p.ref, p.z0, axis, sign, (f.x * MM, f.y * MM), f.width * MM, 12 * h_min,
                        kind="cpw", gap=f.gap * MM)
            ep.ground_w = f.ground_w * MM
            hp = zl[k] - zl[below] - t
            ep.ext = 12 * hp
            ports.append(ep)
            port_meta[p.number] = (zl[k] - t / 2, zl[below] + t / 2, hp)
            continue
        if above is None and below is None:
            diags.append(error(p.ref, f"EM: port on L{k} has no ground plane above or below"))
            continue
        da = zl[above] - zl[k] - t if above else math.inf      # copper surface to plane surface
        db = zl[k] - zl[below] - t if below else math.inf
        sym = above is not None and below is not None
        if sym:                     # stripline: centre sheet, weighted probes to both plane faces (ports.py)
            zs, zg, hp = zl[k], (da + t / 2, db + t / 2), min(da, db) + t / 2
        elif db <= da:                           # sheet on the strip's lower face, probe down to the plane
            zs, zg, hp = zl[k] - t / 2, zl[below] + t / 2, db
        else:
            zs, zg, hp = zl[k] + t / 2, zl[above] - t / 2, da
        ext = 12 * hp
        ep = EMPort(p.number, p.ref, p.z0, axis, sign, (f.x * MM, f.y * MM), f.width * MM, ext,
                    kind="sl" if sym else "msl")
        ports.append(ep)
        port_meta[p.number] = (zs, zg, hp)
        ep.ext = 12 * hp
    if diags:
        return None, diags

    # ---- domain (lateral as microstrip: margin + PML; ports on the boundary)
    x0, y0, x1, y1 = (v * MM for v in layout.bbox)
    for v in layout.layer_vias:
        r = max(v.pad, v.antipad) / 2 * MM
        x0, x1 = min(x0, v.x * MM - r), max(x1, v.x * MM + r)
        y0, y1 = min(y0, v.y * MM - r), max(y1, v.y * MM + r)
    stack_h = stk.thickness * MM
    margin = em.margin * MM if em.margin else max(10 * h_min, 3 * stack_h)
    lo = {"x": x0 - margin - PML_CELLS * max_res, "y": y0 - margin - PML_CELLS * max_res}
    hi = {"x": x1 + margin + PML_CELLS * max_res, "y": y1 + margin + PML_CELLS * max_res}
    port_side = set()
    for p in ports:
        k = AXIS[p.axis]
        extreme = (x1, y1)[k] if p.sign > 0 else (x0, y0)[k]
        if abs(p.pos[k] - extreme) > 1e-6:
            diags.append(error(p.ref, f"EM: P{p.number} is not on the domain boundary - copper extends beyond "
                                      f"its reference plane; lengthen its feed line"))
            continue
        port_side.add((p.axis, p.sign))
        if p.sign > 0:
            hi[p.axis] = p.boundary
        else:
            lo[p.axis] = p.boundary
    if diags:
        return None, diags

    # ---- lateral mesh: thirds rule on the edges of every layer, gaps per layer, vias, ports
    edges, verts, gaps = [], [], []
    for k, polys in layers.items():
        e, v = _axis_edges(polys, d)
        gaps += _gaps(e, h_min, max(1, int(round(gap_cells * refine))))
        edges += e
        verts += v
    d_min = min([d] + [e.res for e in edges])
    fixed = {"x": [lo["x"], hi["x"]], "y": [lo["y"], hi["y"]]}
    for e in edges:
        fixed[e.axis] += [e.c - e.out * e.res / 3, e.c + e.out * 2 * e.res / 3]
    for ax, a, b, cell in gaps:
        first, last = a + 2 * cell / 3, b - 2 * cell / 3
        m = max(1, int(round((last - first) / cell)))
        fixed[ax] += list(np.linspace(first, last, m + 1))
    soft = {"x": [v[0] for v in verts], "y": [v[1] for v in verts]}
    via_cell = math.inf
    for v in layout.layer_vias:
        nv = max(2, int(round(em.via_cells * refine)))
        r = v.drill / 2 * MM
        via_cell = min(via_cell, 2 * r / nv)
        for ax, c in (("x", v.x * MM), ("y", v.y * MM)):
            fixed[ax] += list(c + np.linspace(-r, r, nv + 1))
            if not v.ground:
                ra = v.antipad / 2 * MM
                fixed[ax] += [c - ra, c + ra]
    ext_cell = min(max_res, h_min / 2 / refine)
    for p in ports:
        a = p.axis
        fixed[a] += list(np.linspace(p.boundary, p.pos[AXIS[a]], int(math.ceil(p.ext / ext_cell)) + 1))
    merge_tol = min(d_min, via_cell) / 4
    from CSXCAD import ContinuousStructure
    grid = ContinuousStructure().GetGrid()
    grid.SetDeltaUnit(1e-3)
    lines = {}
    for a in "xy":
        merged = _merge([v for v in fixed[a] if lo[a] - 1e-9 <= v <= hi[a] + 1e-9], merge_tol)
        for v in sorted(set(soft[a])):
            if lo[a] < v < hi[a] and np.min(np.abs(merged - v)) >= d / 2:
                merged = np.sort(np.append(merged, v))
        merged = _fence_lines(merged, [(v.x if a == "x" else v.y) * MM for v in layout.vias if v.fence],
                              [v.drill / 2 * MM for v in layout.vias if v.fence])
        grid.SetLines(a, merged)
        grid.SmoothMeshLines(a, max_res, 1.4)
        lines[a] = np.array(grid.GetLines(a))

    # ---- z: copper faces (and centres), >= 4 cells per dielectric, graded to d_min at the copper
    trace_layers = sorted(k for k, g in layers.items() if g)
    used = sorted(set(trace_layers) | set(stk.planes) | {v for lv in layout.layer_vias for v in (lv.a, lv.b)})
    zfix = list(zl.values())
    for k in used:
        zfix += [zl[k] - t / 2, zl[k] + t / 2]
    for i in range(n - 1):
        lo_, hi_ = zl[i + 2] + t / 2, zl[i + 1] - t / 2
        nz = max(int(4 * refine), int(math.ceil((hi_ - lo_) / max_res)))
        zfix += list(np.linspace(lo_, hi_, nz + 1))
    for k in used:
        step, z = d_min, 0.0
        hk = min([zl[j] - zl[j + 1] - t for j in range(max(1, k - 1), min(n, k + 1)) if j + 1 <= n] or [h_min])
        while step < hk / 4:
            z += step
            zfix += [zl[k] - t / 2 - z, zl[k] + t / 2 + z]
            step *= 1.4
    air = em.air_top * MM if em.air_top else 15 * max(stk.h) * MM
    top_plane, bot_plane = stk.is_plane(1), stk.is_plane(n)
    zlo = zl[n] + t / 2 if bot_plane else zl[n] - t / 2 - air - PML_CELLS * max_res_air
    zhi = zl[1] - t / 2 if top_plane else zl[1] + t / 2 + air + PML_CELLS * max_res_air
    zfix = [z for z in zfix if zlo - 1e-9 <= z <= zhi + 1e-9] + [zlo, zhi]
    grid.SetLines("z", _merge(zfix, min(d_min, t if t > 0 else d_min) / 4))
    grid.SmoothMeshLines("z", max_res_air, 1.4)
    lines["z"] = np.array(grid.GetLines("z"))

    bnd = ["PML_8"] * 4 + ["PEC" if bot_plane else "PML_8", "PEC" if top_plane else "PML_8"]
    end_db = -20.0 if fast else em.end_crit_db
    pl = EMPlan(lines=lines, boundaries=bnd, ports=ports, h=stack_h, edge_res=d_min, max_res=max_res,
                ext_cell=ext_cell, f=sw.freqs(), f_max=f_max, kappa=0.0, end_criteria=10 ** (end_db / 10),
                max_timesteps=int(em.max_timesteps), epsilon=stk.er[0])
    pl.stack = True
    pl.zlayers = zl
    pl.port_meta = port_meta
    pl.notes.append(f"stackup: {stk.summary()}; ports " + ", ".join(
        f"P{p.number} {'stripline' if p.kind == 'sl' else 'microstrip'} on z={port_meta[p.number][0]:.3f}" for p in ports))
    if stk.tand and any(stk.tand) and em.losses:
        f_t = em.f_tand or 0.5 * (sw.start + sw.stop)
        pl.notes.append(f"dielectric loss as conductivity, exact TanD at {f_t / 1e6:g} MHz only")
    pl.ftand = em.f_tand or 0.5 * (sw.start + sw.stop)
    if (em.fields or "").strip().lower() not in ("", "off", "none", "no", "0", "default") or em.animate:
        diags.append(warning(None, "EM: field dumps (3D results) are not available for STACKUP designs yet "
                                   "(planes per layer pending); Fields / Animate ignored"))
    return pl, diags


def _plane_polys(lx, ly, holes: list[tuple[float, float, float]]):
    """Plane rectangle over the domain minus circular holes (mm) -> hole-free polygons."""
    from .openboard import _no_holes
    g = box(lx[0], ly[0], lx[-1], ly[-1])
    for x, y, r in holes:
        g = g.difference(Point(x, y).buffer(r, 32))
    out = []
    for p in _polys(g):
        out += [p] if not p.interiors else _no_holes(p)
    return out


def build_stackup(design, layout, pl: EMPlan, excite: int):
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    stk = layout.stackup
    em = design.em_setup
    zl = pl.zlayers
    n = stk.n
    fdtd = openEMS(NrTS=pl.max_timesteps, EndCriteria=pl.end_criteria)
    # DC-free pulse: the ground planes are separate floating conductors here (no PEC ground boundary),
    # and static charge left on them stalled the energy criterion at -31 dB (V27, M19)
    fdtd.SetGaussExcite(0.55 * pl.f_max, 0.45 * pl.f_max, dc_free=True)
    fdtd.SetBoundaryCond(pl.boundaries)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for a in "xyz":
        grid.SetLines(a, pl.lines[a])
    lx, ly = pl.lines["x"], pl.lines["y"]
    eps0 = 8.8541878128e-12
    for i in range(n - 1):
        kap = 2 * math.pi * pl.ftand * eps0 * stk.er[i] * stk.tand[i] if em.losses else 0.0
        m = csx.AddMaterial(f"diel{i + 1}", epsilon=stk.er[i], kappa=kap)
        ztop = zl[i + 1] - (stk.t * MM / 2 if i == 0 else 0.0)       # outer copper sits on the laminate
        zbot = zl[i + 2] + (stk.t * MM / 2 if i == n - 2 else 0.0)
        m.AddBox([lx[0], ly[0], zbot], [lx[-1], ly[-1], ztop], priority=0)
    t = stk.t * MM
    copper = (csx.AddConductingSheet("copper", conductivity=stk.cond, thickness=stk.t) if em.losses
              else csx.AddMetal("copper"))          # port line sections (sheets)
    # solid copper as PEC with lossy conducting sheets on its top and bottom faces: a conductive volume
    # with cells far larger than the skin depth showed no conductor loss at all (V26: EM loss = the
    # dielectric loss only, M19)
    solid = csx.AddMetal("copper_solid")

    def put(xs, ys, zc):
        if t > 0:
            solid.AddLinPoly([xs, ys], "z", zc - t / 2, t, priority=10)
            if em.losses:
                for zf in (zc - t / 2, zc + t / 2):
                    copper.AddPolygon([xs, ys], "z", zf, priority=11)
        else:
            copper.AddPolygon([xs, ys], "z", zc, priority=10)
    for pe in layout.elements:
        for k, poly in enumerate(pe.geom.polygons):
            lay = pe.geom.layer_of(k) or 1
            put([x * MM for x, _ in poly.exterior.coords[:-1]], [y * MM for _, y in poly.exterior.coords[:-1]], zl[lay])
    # planes with anti-pads of the signal vias that cross them
    for k in stk.planes:
        holes = []
        for v in layout.layer_vias:
            if v.ground:
                continue
            za, zb = sorted((zl[v.a], zl[v.b]))
            if v.through:
                za, zb = zl[n], zl[1]
            if za - 1e-9 <= zl[k] <= zb + 1e-9:
                holes.append((v.x * MM, v.y * MM, v.antipad / 2 * MM))
        for poly in _plane_polys(lx, ly, holes):
            put([x for x, _ in poly.exterior.coords[:-1]], [y for _, y in poly.exterior.coords[:-1]], zl[k])
    fence = [v for v in layout.vias if v.fence]
    if fence:                                     # CPWG fence vias: thin PEC wires L1 -> plane below
        _, below = stk.planes_around(1)
        fw = csx.AddMetal("fence")
        for v in fence:
            r = v.drill / 2 * MM
            fw.AddBox([v.x * MM - r, v.y * MM - r, zl[below]], [v.x * MM + r, v.y * MM + r, zl[1]], priority=20)
    if layout.layer_vias:
        via = csx.AddMetal("via")
        for v in layout.layer_vias:
            za, zb = sorted((zl[v.a], zl[v.b]))
            if v.through:
                za, zb = zl[n], zl[1]
            via.AddCylinder([v.x * MM, v.y * MM, za], [v.x * MM, v.y * MM, zb], v.drill / 2 * MM, priority=20)
    for pe in layout.elements:
        for k, lp in enumerate(pe.geom.lumped):
            vals = {nm: val for nm, val in (("R", lp.R), ("L", lp.L), ("C", lp.C)) if val}
            le = csx.AddLumpedElement(f"{pe.ref}_{k}", ny=_lumped_axis(lp), caps=True, LEtype=1 if lp.series else 0,
                                      **vals)
            b0, c0, b1, c1 = (val * MM for val in lp.box.bounds)
            le.AddBox([b0, c0, zl[1] + t / 2], [b1, c1, zl[1] + t / 2], priority=15)
    for name, z in pl.field_z.items():
        dump = csx.AddDump(name, dump_type=13 if name == "Jcu" else 10, file_type=1, frequency=list(pl.field_f),
                           over_sampling=4)
        dump.AddBox([lx[0], ly[0], z], [lx[-1], ly[-1], z])
    ports = []
    for p in pl.ports:
        zs, zg, hp = pl.port_meta[p.number]
        k = AXIS[p.axis]
        o = 1 - k
        start, stop = [0.0, 0.0, zs], [0.0, 0.0, zg]
        start[k], stop[k] = p.boundary, p.pos[k]
        start[o], stop[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
        if t > 0:                       # the port line section is solid copper too (as the traces):
            k_lay = next(kk for kk, zz in zl.items() if abs(zz - zs) <= t / 2 + 1e-9)   # its sheet lies on/in it
            xs = [start[0], stop[0], stop[0], start[0]]
            ys = [start[1], start[1], stop[1], stop[1]]
            put(xs, ys, zl[k_lay])
        kw = dict(excite=1 if p.number == excite else 0, FeedShift=(PML_CELLS + 2) * pl.ext_cell,
                  MeasPlaneShift=p.ext - 3 * hp, priority=10)
        if p.kind == "cpw":                     # CPWG port: side grounds + PEC walls along the section
            from openEMS.ports import CPWPort
            zc = zl[1]
            s0, s1 = [0.0, 0.0, zc], [0.0, 0.0, zc]
            s0[k], s1[k] = p.boundary, p.pos[k]
            s0[o], s1[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
            put([s0[0], s1[0], s1[0], s0[0]], [s0[1], s0[1], s1[1], s1[1]], zc)
            for sg in (-1, 1):
                a_ = p.pos[o] + sg * (p.width / 2 + p.gap)
                b_ = a_ + sg * p.ground_w
                g0, g1 = [0.0, 0.0], [0.0, 0.0]
                g0[k], g1[k] = p.boundary, p.pos[k]
                g0[o], g1[o] = min(a_, b_), max(a_, b_)
                put([g0[0], g1[0], g1[0], g0[0]], [g0[1], g0[1], g1[1], g1[1]], zc)
                w0, w1_ = [0.0, 0.0, zg], [0.0, 0.0, zs]
                w0[k], w1_[k] = p.boundary, p.pos[k]
                w0[o] = w1_[o] = a_ + sg * min(0.5, p.ground_w / 2)
                csx.AddMetal(f"cpw_wall_{p.number}_{sg}").AddBox(w0, w1_, priority=20)
            c0_, c1_ = [0.0, 0.0, zc], [0.0, 0.0, zc]
            c0_[k], c1_[k] = p.boundary, p.pos[k]
            c0_[o], c1_[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
            ports.append(CPWPort(csx, p.number, copper, c0_, c1_, p.axis, "xy"[o], p.gap, **kw))
            continue
        if p.kind == "sl":
            from .ports import AsymStripLinePort
            stop[2] = zs
            h_up, h_dn = zg
            ports.append(AsymStripLinePort(csx, p.number, copper, start, stop, p.axis, "z", h_up, h_dn, **kw))
        else:
            port = fdtd.AddMSLPort(p.number, copper, start, stop, p.axis, "z", **kw)
            if t > 0:                   # current loop around the whole thick strip (openEMS' MSL loop is flat
                zc = next(zz for zz in zl.values() if abs(zz - zs) <= t / 2 + 1e-9)   # at the port sheet and
                zlines = pl.lines["z"]                                                 # misses the top-face
                lo_ = float(zlines[zlines < zc - t / 2 - 1e-9].max())                 # current: Z0 read 51 %
                hi_ = float(zlines[zlines > zc + t / 2 + 1e-9].min())                 # high in M19)
                for prop in port.port_props:
                    if prop.GetName() in port.I_filenames:
                        for i in range(prop.GetQtyPrimitives()):
                            prim = prop.GetPrimitive(i)
                            a, b = list(prim.GetStart()), list(prim.GetStop())
                            a[2], b[2] = lo_, hi_
                            prim.SetStart(a)
                            prim.SetStop(b)
            ports.append(port)
    return fdtd, csx, ports

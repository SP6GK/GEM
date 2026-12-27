"""openEMS FDTD simulation of a placed layout (spec §8). Drawing unit: mm.

Ports (spec §6.4, §8.4): each PORT gets a numerical microstrip port section
*outside* its reference plane, running into a PML absorber at the domain
edge. Voltage/current probes sit in that uniform section; the measured
line impedance and complex propagation constant are used to transform the
waves exactly to the PORT location, so the drawn structure (including any
feed line the user drew) is the network that is reported.
"""
from __future__ import annotations

import math
import os
import re
import sys
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import skrf as rf
from shapely.geometry import MultiPolygon, Polygon

from ..design import Design
from ..diagnostics import Diagnostic, error, info, warning
from ..layout.placer import Layout
from .engine import fallback_warning, run_fdtd

C0 = 299_792_458.0
EPS0 = 8.8541878128e-12
MM = 1e3                    # metres -> mm
PML_CELLS = 8
CPW_PORT = "cpw"          # CPWG port type: openEMS CPWPort (across the slots); "msl" (strip -> plane) read the microstrip mode
AXIS = {"x": 0, "y": 1, "z": 2}


@dataclass
class EMPort:
    number: int
    ref: str
    z0: float
    axis: str               # 'x' or 'y'
    sign: int               # +1: port faces +axis (structure lies towards -axis)
    pos: tuple[float, float]   # reference plane centre (mm)
    width: float            # mm
    ext: float              # length of the numerical port section outside the reference plane (mm)
    kind: str = "msl"       # 'msl' (de-embedded microstrip port), 'edge' (vertical lumped port to the
                            # ground below the strip end), 'gap' (planar lumped port across a feed gap)
    gap: float = 0.0        # gap length (mm), kind 'gap'; axis/sign = direction of the port current
    ground_w: float = 0.0   # kind 'cpw': side-ground width (mm); gap = slot width

    @property
    def boundary(self) -> float:
        return self.pos[AXIS[self.axis]] + self.sign * self.ext


@dataclass
class EMPlan:
    lines: dict[str, np.ndarray]
    boundaries: list[str]
    ports: list[EMPort]
    h: float                # substrate height (mm)
    edge_res: float         # mm
    max_res: float          # mm
    ext_cell: float         # mm
    f: np.ndarray           # Hz, output frequencies
    f_max: float
    kappa: float            # substrate conductivity for tan(delta)
    end_criteria: float     # energy ratio
    max_timesteps: int
    notes: list[str] = field(default_factory=list)
    debye: object = None    # gem.dielectric.Dielectric fitted for the EM band (MSUBW), else None
    epsilon: float = 0.0    # constant substrate Er when debye is None
    field_f: list[float] = field(default_factory=list)       # field-dump frequencies (Hz), empty = none
    field_z: dict[str, float] = field(default_factory=dict)  # dump name -> plane z (mm)
    animate: bool = False                                      # GIFs over one RF cycle (EMSETUP Animate)
    # open board (EMSETUP Ground=board|none, spec §8.8)
    open: bool = False
    ground: str = "plane"
    board: tuple[float, float, float, float] | None = None    # substrate extent x0, y0, x1, y1 (mm)
    bottom: list = field(default_factory=list)                 # bottom copper polygons (mm), incl. ground plane
    ff_f: list[float] = field(default_factory=list)            # far-field frequencies (Hz)
    ff_pattern: list[float] = field(default_factory=list)      # of which: full patterns reported
    nf2ff: tuple | None = None                                 # (start, stop) of the recording box (mm)
    stack: bool = False                                        # multi-layer STACKUP model (spec §8.9)

    @property
    def cells(self) -> int:
        return int(np.prod([len(self.lines[a]) - 1 for a in "xyz"]))


# ---------------------------------------------------------------- planning

def _polys(geom):
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    return [g for g in getattr(geom, "geoms", []) if isinstance(g, Polygon)]


def _merge(lines: list[float], tol: float) -> np.ndarray:
    out: list[float] = []
    for v in sorted(lines):
        if not out or v - out[-1] > tol:
            out.append(v)
    return np.array(out)


@dataclass
class _Edge:
    axis: str               # 'x': edge of constant x (vertical), 'y': constant y
    c: float                # its coordinate (mm)
    lo: float               # extent along the edge
    hi: float
    out: int                # +1: copper lies on the -axis side (outward normal +axis)
    res: float              # edge cell size for the thirds rule (mm)


def _axis_edges(copper: list[Polygon], d: float) -> tuple[list[_Edge], list[tuple[float, float]]]:
    """Axis-aligned copper edges, and staircase points along all other edges (every ~d)."""
    edges, verts = [], []
    for poly in copper:
        body = poly.buffer(1e-9)
        for ring in [poly.exterior, *poly.interiors]:
            pts = list(ring.coords)
            for (ax, ay), (bx, by) in zip(pts[:-1], pts[1:]):
                if abs(ax - bx) < 1e-9 and abs(ay - by) > 1e-9:
                    out = -1 if body.contains(_pt(ax + 1e-6, (ay + by) / 2)) else 1
                    edges.append(_Edge("x", ax, min(ay, by), max(ay, by), out, d))
                elif abs(ay - by) < 1e-9 and abs(ax - bx) > 1e-9:
                    out = -1 if body.contains(_pt((ax + bx) / 2, ay + 1e-6)) else 1
                    edges.append(_Edge("y", ay, min(ax, bx), max(ax, bx), out, d))
                else:
                    n = max(1, int(math.ceil(max(abs(bx - ax), abs(by - ay)) / d)))
                    verts += [(ax + (bx - ax) * k / n, ay + (by - ay) * k / n) for k in range(n + 1)]
    return edges, verts


def _gaps(edges: list[_Edge], h: float, cells: int) -> list[tuple[str, float, float, float]]:
    """Facing parallel edges closer than h: refine them to gap/cells.

    Returns (axis, low edge coordinate, high edge coordinate, cell) per gap and
    lowers the edges' thirds-rule cell size accordingly.
    """
    out = []
    for i, a in enumerate(edges):
        for b in edges[i + 1:]:
            if a.axis != b.axis or a.out == b.out:
                continue
            lo, hi = (a, b) if a.c < b.c else (b, a)
            g = hi.c - lo.c
            if lo.out != 1 or not 1e-9 < g < h or min(a.hi, b.hi) - max(a.lo, b.lo) <= 1e-9:
                continue
            cell = g / cells
            a.res, b.res = min(a.res, cell), min(b.res, cell)
            out.append((a.axis, lo.c, hi.c, cell))
    return out


def plan(design: Design, layout: Layout, fast: bool = False,
         refine: float = 1.0) -> tuple[EMPlan | None, list[Diagnostic]]:
    """Mesh/port/domain plan. refine > 1 divides all cell sizes (convergence studies).

    Edges get the thirds rule with cell d = min(H/4, W_min/4); gaps narrower
    than H between facing edges get GapCells uniform cells (local refinement),
    and the z mesh is graded down to the finest lateral cell at the copper.
    """
    diags: list[Diagnostic] = []
    s, em, sw = layout.substrate, design.em_setup, design.sweep
    ground = (em.ground or "plane").lower()
    from ..elements import REGISTRY
    for e in design.elements:              # elements that need / forbid a ground plane (spec §6.6)
        need = getattr(REGISTRY[e.type], "ground", "any")
        if need == "none" and ground != "none":
            diags.append(error(e.ref, f"EM: {e.type} is an antenna without ground plane: set EMSETUP Ground=none"))
        elif need == "required" and ground == "none":
            diags.append(error(e.ref, f"EM: {e.type} needs a ground plane: set EMSETUP Ground=board or plane"))
    if diags:
        return None, diags
    if ground in ("board", "none"):
        if layout.stackup is not None:
            return None, [error(None, "EM: open boards (Ground=board/none) with a STACKUP are not supported yet")]
        from .openboard import plan_open
        return plan_open(design, layout, fast, refine)
    if layout.stackup is not None:
        from .stackup_em import plan_stackup
        return plan_stackup(design, layout, fast, refine)
    if any(p.frame.kind == "gap" for p in layout.ports):
        return None, [error(p.ref, "EM: a gap feed needs an open board (EMSETUP Ground=board or none)")
                      for p in layout.ports if p.frame.kind == "gap"]
    h = s.h * MM
    f_max = sw.stop
    mesh_res = 10.0 if fast else em.mesh_res
    er_mesh = float(s.er_f(f_max)) if s.dielectric is not None else s.er
    max_res = C0 / (f_max * math.sqrt(er_mesh)) / mesh_res * MM / refine
    max_res_air = C0 / f_max / mesh_res * MM / refine

    copper = [Polygon([(x * MM, y * MM) for x, y in p.exterior.coords],
                      [[(x * MM, y * MM) for x, y in r.coords] for r in p.interiors])
              for p in _polys(layout.copper)]
    widths = [p.width * MM for pe in layout.elements for p in pe.geom.pins.values() if p.width]
    w_min = min(widths) if widths else h
    gap_min = min((a.distance(b) for i, a in enumerate(copper) for b in copper[i + 1:]), default=math.inf)
    d = (min(h / 2, w_min / 2) if fast else min(h / 4, w_min / 4)) / refine
    gap_cells = 2 if fast else em.gap_cells
    edges, verts = _axis_edges(copper, d)
    gaps = _gaps(edges, h, max(1, int(round(gap_cells * refine))))
    if gap_min < h and gap_min < min((g[2] - g[1] for g in gaps), default=math.inf) - 1e-6:
        d = min(d, gap_min / gap_cells / refine)       # narrow gap between non-parallel edges
        for e in edges:
            e.res = min(e.res, d)
    d_min = min([d] + [e.res for e in edges])

    # ---- ports ----
    ports: list[EMPort] = []
    ext = 12 * h
    ext_cell = min(max_res, h / 2 / refine)
    for p in layout.ports:
        f = p.frame
        c, sn = math.cos(f.heading), math.sin(f.heading)
        if abs(abs(c) - 1) < 1e-9:
            axis, sign = "x", int(round(c))
        elif abs(abs(sn) - 1) < 1e-9:
            axis, sign = "y", int(round(sn))
        else:
            diags.append(error(p.ref, f"EM: port must face along x or y (faces {math.degrees(f.heading):.1f}°)"))
            continue
        ep = EMPort(p.number, p.ref, p.z0, axis, sign, (f.x * MM, f.y * MM), f.width * MM, ext)
        if f.kind == "cpw":                     # CPWG port (M20): slot width and side-ground width
            ep.kind, ep.gap, ep.ground_w = "cpw", f.gap * MM, f.ground_w * MM
        ports.append(ep)
    if diags:
        return None, diags

    # ---- domain ----
    x0, y0, x1, y1 = (v * MM for v in layout.bbox)
    for v in layout.vias:
        x0, x1 = min(x0, (v.x - v.pad / 2) * MM), max(x1, (v.x + v.pad / 2) * MM)
        y0, y1 = min(y0, (v.y - v.pad / 2) * MM), max(y1, (v.y + v.pad / 2) * MM)
    margin = (em.margin * MM) if em.margin else 10 * h
    air = (em.air_top * MM) if em.air_top else 15 * h
    lo = {"x": x0 - margin, "y": y0 - margin}
    hi = {"x": x1 + margin, "y": y1 + margin}
    pml_all = em.boundary.upper() == "PML8"
    if pml_all:   # keep the PML layers outside the margin / air gap
        lo = {a: v - PML_CELLS * max_res for a, v in lo.items()}
        hi = {a: v + PML_CELLS * max_res for a, v in hi.items()}
        air += PML_CELLS * max_res_air
    port_side = {("x", -1): False, ("x", 1): False, ("y", -1): False, ("y", 1): False}
    tol = 1e-6
    for p in ports:
        k = AXIS[p.axis]
        extreme = (x1, y1)[k] if p.sign > 0 else (x0, y0)[k]
        if abs(p.pos[k] - extreme) > tol:
            diags.append(error(p.ref, f"EM: P{p.number} is not on the domain boundary - copper extends "
                                      f"beyond its reference plane; lengthen its feed line"))
            continue
        port_side[(p.axis, p.sign)] = True
        if p.sign > 0:
            hi[p.axis] = p.boundary
        else:
            lo[p.axis] = p.boundary
    if diags:
        return None, diags

    # ---- fixed mesh lines ----
    fixed = {"x": [lo["x"], hi["x"]], "y": [lo["y"], hi["y"]]}
    soft = {"x": [v[0] for v in verts], "y": [v[1] for v in verts]}   # staircase of slanted edges
    for pe in layout.elements:           # lumped bodies: exact lines at their transverse edges
        for lp in pe.geom.lumped:
            ax = _lumped_axis(lp)
            if ax is None:
                diags.append(error(pe.ref, "EM: lumped element must be oriented along x or y"))
                continue
            bx0, by0, bx1, by1 = (v * MM for v in lp.box.bounds)
            if ax == 0:
                fixed["y"] += [by0, by1]
            else:
                fixed["x"] += [bx0, bx1]
    if diags:
        return None, diags
    via_cell = math.inf
    for v in layout.vias:
        if v.fence:                         # CPWG fence via: square PEC post, a line through it (below)
            continue
        # uniform cells across the drill (ViaCells), continued symmetrically outwards with cells of
        # twice that size over the pad, at most 3 of them: the current crowds into the via there, and
        # a pad smaller than the strip cells is otherwise unresolved (thin vias: L 35 % low). Stopping
        # short keeps the strip edges' thirds-rule lines intact.
        nv = max(2, int(round(em.via_cells * refine)))
        r, rp = v.drill / 2 * MM, v.pad / 2 * MM
        cell = 2 * r / nv
        via_cell = min(via_cell, cell)
        k_out = min(3, int(math.ceil((rp - r) / (2 * cell) - 1e-9))) if rp > r else 0
        offs = list(np.linspace(-r, r, nv + 1)) + [sg * (r + 2 * cell * k) for k in range(1, k_out + 1)
                                                    for sg in (-1, 1)]
        for ax, c in (("x", v.x * MM), ("y", v.y * MM)):
            near_edge = [e.c for e in edges if e.axis == ax]
            fixed[ax] += [c + o for o in offs                   # outward lines stay off strip edges
                          if abs(o) <= r + 1e-9 or all(abs(c + o - ec) > 0.75 * d for ec in near_edge)]
    for p in ports:
        a = p.axis
        b = p.boundary
        fixed[a] += list(np.linspace(b, p.pos[AXIS[a]], int(math.ceil(p.ext / ext_cell)) + 1))
    lines = {}
    for a in "xy":
        lines[a] = lateral_lines(a, edges, gaps, fixed[a], soft[a], d, via_cell, (lo[a], hi[a]),
                                 [v for v in layout.vias if v.fence], lambda x, c: smooth_lines(x, max_res, protect=c))
    d_min = min([d] + [e.res for e in edges])
    nz = max(int(4 * refine), min(int(8 * refine), int(math.ceil(h / (2 * d)))))
    dz = h / nz
    if d_min < dz:                       # grade z down to the finest lateral cell at the copper plane
        graded, step, z = [], d_min, 0.0
        while step < dz:
            z += step
            graded += [h - z, h + z]
            step *= 1.4
        zfix = list(np.linspace(0, h - z, max(1, int(math.ceil((h - z) / dz))) + 1)) + graded + [h, h + air]
    else:
        zfix = list(np.linspace(0, h, nz + 1)) + [h + dz, h + air]
    ztol = d_min / 4
    from ..elements import REGISTRY as _R
    thick_auto = any(getattr(_R[e.type], "thick_metal", False) for e in design.elements) and \
        em.metal_model != "sheet!"                   # 'sheet!' forces sheets (diagnostics)
    if thick_auto and em.metal_model != "thick" and s.t > 0:
        diags.append(info(None, "EM: copper modelled with its thickness (Metal=thick): CPWG slot walls change Z0 "
                                "by several %"))
    if (em.metal_model == "thick" or thick_auto) and s.t > 0:
        zfix.append(h + s.t * MM)            # top face of thick copper: keep it as its own cell
        ztol = min(ztol, s.t * MM / 2)
    lines["z"] = smooth_lines(_merge(zfix, ztol), max_res_air)
    diags += check_cells(lines)
    if any(x.level == "error" for x in diags):
        return None, diags

    def bc(axis, sign):
        return "PML_8" if (pml_all or port_side[(axis, sign)]) else "MUR"
    boundaries = [bc("x", -1), bc("x", 1), bc("y", -1), bc("y", 1), "PEC", "PML_8" if pml_all else "MUR"]

    end_db = -20.0 if fast else em.end_crit_db
    p = EMPlan(lines=lines, boundaries=boundaries, ports=ports, h=h, edge_res=d_min, max_res=max_res,
               ext_cell=ext_cell, f=sw.freqs(), f_max=f_max, kappa=0.0,
               end_criteria=10 ** (end_db / 10), max_timesteps=int(em.max_timesteps), epsilon=s.er)
    p.thick = bool((em.metal_model == "thick" or thick_auto) and s.t > 0)
    _plan_dielectric(p, s, em, sw)
    if not _plan_fields(p, em, sw, diags):
        return None, diags
    return p, diags


def _plan_fields(p: EMPlan, em, sw, diags: list[Diagnostic]) -> bool:
    """Field dumps (EMSETUP Fields, spec §8.6): frequency-domain planes - rot(H) in the copper plane
    (surface current), E at mid-substrate and on the first z line above the copper."""
    from ..units import UnitError
    from .fields import parse_freqs
    try:
        p.field_f = parse_freqs(em.fields, sw)
    except UnitError as e:
        diags.append(error(None, f"EM: Fields: {e}"))
        return False
    p.animate = bool(getattr(em, "animate", False))
    if p.animate and not p.field_f:
        p.field_f = parse_freqs("on", sw)
        diags.append(info(None, f"EM: Animate needs field dumps: saving fields at the sweep centre "
                                f"{p.field_f[0] / 1e9:g} GHz"))
    if not p.field_f:
        return True
    out = [f for f in p.field_f if not 0.1 * p.f_max * (1 - 1e-9) <= f <= p.f_max * (1 + 1e-9)]
    if out:
        diags.append(warning(None, "EM: field frequencies outside the excitation band "
                                   f"{0.1 * p.f_max / 1e9:g}-{p.f_max / 1e9:g} GHz are weakly excited: "
                                   + ", ".join(f"{f / 1e9:g} GHz" for f in out)))
    z = p.lines["z"]
    k = int(np.argmin(np.abs(z - p.h)))
    p.field_z = {"Jcu": float(z[k]), "Esub": float(z[int(np.argmin(np.abs(z - p.h / 2)))]),
                 "Eair": float(z[min(k + 1, len(z) - 1)])}
    p.notes.append("field dumps at " + ", ".join(f"{f / 1e9:g} GHz" for f in p.field_f)
                   + f": copper current, |E| at z = {p.field_z['Esub']:.3g} / {p.field_z['Eair']:.3g} mm")
    if p.animate:
        p.notes.append("field animations (GIF, one RF cycle) will be written after the run - larger files")
    return True


DEBYE_BAND_LO = 0.05        # EM Debye fit band [0.05, 1] * f_max (pulse: 0.1 ... 1 * f_max)


def _plan_dielectric(p: EMPlan, s, em, sw) -> None:
    """Substrate material: Debye poles for a wideband substrate (MSUBW), else constant Er
    with TanD as a conductivity exact at Ftand."""
    f_c = (sw.start + sw.stop) / 2
    if s.dielectric is None:
        f_tand = em.f_tand or f_c
        p.kappa = 2 * math.pi * f_tand * EPS0 * s.er * s.tand if em.losses else 0.0
        if s.tand and em.losses:
            p.notes.append(f"dielectric loss modelled as conductivity, exact TanD at {f_tand / 1e6:g} MHz only "
                           f"(use MSUBW for a wideband model)")
        return
    if not em.losses:
        p.epsilon = float(s.er_f(f_c))
        p.notes.append(f"lossless EM: wideband substrate replaced by Er={p.epsilon:.4g} (value at {f_c / 1e9:g} GHz)")
        return
    # openEMS needs tau >= 3 timesteps; dT <= smallest cell / c0 bounds the timestep from above
    d_min = min(float(np.min(np.diff(p.lines[a]))) for a in "xyz") / MM
    f_pole_max = 1 / (2 * math.pi * 3 * d_min / C0) / 2
    p.debye = s.dielectric.for_band(DEBYE_BAND_LO * p.f_max, p.f_max, f_pole_max=f_pole_max)
    f = np.linspace(DEBYE_BAND_LO * p.f_max, p.f_max, 60)
    e_er = float(np.max(np.abs(p.debye.er(f) / s.dielectric.er(f) - 1)))
    e_t = float(np.max(np.abs(p.debye.tand(f) / np.maximum(s.dielectric.tand(f), 1e-9) - 1)))
    p.notes.append(f"wideband dielectric: {len(p.debye.poles)}-pole Debye material fitted over "
                   f"{DEBYE_BAND_LO * p.f_max / 1e9:.3g}-{p.f_max / 1e9:g} GHz (Er within {e_er * 100:.2g} %, "
                   f"TanD within {e_t * 100:.2g} % of the circuit model)")


def _lumped_axis(lp) -> int | None:
    """0 / 1 if the lumped element's current flows along x / y, else None."""
    if abs(abs(lp.axis[0]) - 1) < 1e-9:
        return 0
    if abs(abs(lp.axis[1]) - 1) < 1e-9:
        return 1
    return None


def _share_res(edges: list[_Edge]) -> None:
    """Edges at one coordinate get one cell size, and the edge cells of close neighbours do not overlap."""
    for ax in "xy":
        es = sorted((e for e in edges if e.axis == ax), key=lambda e: e.c)
        for i, a in enumerate(es):
            for b in es[i + 1:]:
                dist = b.c - a.c
                if dist > a.res + b.res:
                    if dist > 2 * max(e.res for e in es):
                        break
                    continue
                if dist < 1e-5:                              # one line (10 nm): 2 nm clearances, collinear pieces
                    a.res = b.res = min(a.res, b.res)
                    continue
                need = (2 if a.out > 0 else 1) / 3 * a.res + (1 if b.out > 0 else 2) / 3 * b.res
                if need > dist > 0.2 * min(a.res, b.res):
                    a.res, b.res = a.res * dist / need, b.res * dist / need


def _leading(edges: list[_Edge], d: float) -> list[_Edge]:
    """The edges that set mesh lines: no slivers (polygon joints, shorter than d/20), and one orientation per coordinate
    (edges closer than 1/6 of their cell count as one: resolving them would need micrometre cells).
    Copper on both sides of a coordinate (mitre notch, W1/2 + S = W2/2 at a step) cannot have the thirds rule for
    both: the side facing a gap (finer cell), else the longer one, gets it, with a halved cell if the other one is a real edge too (longer than 2 d)."""
    es = sorted((e for e in edges if e.hi - e.lo > d / 20), key=lambda e: e.c)
    # a coarse edge close to a finer one uses its line (feed line 10 um beside a coupled line's edge, V4)
    es = [e for e in es if not any(q.res < 0.7 * e.res and abs(q.c - e.c) < e.res / 6 and abs(q.c - e.c) > 1e-5 for q in es)]
    out, i = [], 0
    while i < len(es):
        j = i
        while j < len(es) and es[j].c - es[i].c < max(1e-5, min(es[i].res, es[j].res) / 6):
            j += 1
        length = {s: sum(e.hi - e.lo for e in es[i:j] if e.out == s) for s in (-1, 1)}
        res = {s: min((e.res for e in es[i:j] if e.out == s), default=math.inf) for s in (-1, 1)}
        lead = max((1, -1), key=lambda s: (-round(res[s], 9), length[s]))
        group = [e for e in es[i:j] if e.out == lead]
        main = max(group, key=lambda e: e.hi - e.lo).c           # edges a few um apart: the longest one's coordinate
        if es[j - 1].c - es[i].c > 1e-5:
            group = [replace(e, c=main) for e in group]
        if length[-lead] > 2 * d:
            for e in group:
                e.res /= 2
        out += group
        i = j
    return out


def lateral_lines(axis: str, edges: list[_Edge], gaps, other, soft, d: float, via_cell: float, span, fences,
                  smooth) -> np.ndarray:
    """Mesh lines of one lateral axis: thirds rule on every copper edge (1/3 of the edge cell on the copper), gap cells
    between the edge cells, `other` exact lines, `soft` staircase lines where they fit, one line per fence post.

    No line may split an edge cell: openEMS makes a cell edge metal when its middle is, so the copper then ends at the
    wrong place for the electric field only - C came out 4 ... 14 % high at unchanged L (M19b; stripline eps_eff 4.79
    instead of 4.4). Where an edge cell is too coarse for its neighbours the edge is refined instead."""
    lo, hi = span
    es = _leading([e for e in edges if e.axis == axis], d)
    floor = {id(e): e.res / 6 for e in es}
    for _ in range(25):
        _share_res(es)
        fx = list(other)
        for e in es:
            fx += [e.c - e.out * e.res / 3, e.c + e.out * 2 * e.res / 3]
        for ax, a, b, cell in gaps:                          # uniform cells between the two edge cells
            if ax != axis:
                continue
            first, last = (c + sg * next((e.res * (2 if e.out == sg else 1) for e in es if abs(e.c - c) < max(1e-5, e.res / 6)), 2 * cell) / 3
                           for c, sg in ((a, 1), (b, -1)))      # the line the edge's own cell ends on
            if last - first > 1e-9:
                fx += list(np.linspace(first, last, max(1, int(math.ceil((last - first) / cell - 0.05))) + 1))
        tol = min([d, via_cell] + [e.res for e in es]) / 4
        merged = _merge([v for v in fx if lo - 1e-9 <= v <= hi + 1e-9], tol)
        cells = [(min(p, q), max(p, q)) for e in es
                 for p, q in [(e.c - e.out * e.res / 3, e.c + e.out * 2 * e.res / 3)]]
        for v in sorted(set(soft)):                          # only where they create no cells below d/2
            if lo < v < hi and np.min(np.abs(merged - v)) >= d / 2 and not any(p < v < q for p, q in cells):
                merged = np.sort(np.append(merged, v))
        if fences:
            merged = _fence_lines(merged, [(v.x if axis == "x" else v.y) * MM for v in fences],
                                  [v.drill / 2 * MM for v in fences])
        cs = [e.c for e in es]
        x = smooth(merged, cs)
        dx, coarse = np.diff(x), False
        for e in es:
            i = int(np.searchsorted(x, e.c)) - 1
            if not 0 <= i < len(dx):
                continue
            nb = min(dx[max(i - 1, 0)], dx[min(i + 1, len(dx) - 1)])
            if dx[i] > 2.001 * nb and e.res > 1.9 * nb:
                if e.res > floor[id(e)]:
                    e.res, coarse = max(1.9 * nb, 0.6 * e.res, floor[id(e)]), True
        if not coarse:
            break
    return x


def smooth_lines(lines, max_res: float, ratio: float = 2.0, grow: float = 1.4, protect=()) -> np.ndarray:
    """Mesh lines through all of `lines` with cells <= max_res and neighbouring cells within `ratio`;
    cells that break this are filled with cells growing by `grow` from both ends (spec §8.3). openEMS' SmoothMeshLines only subdivides cells larger than max_res and leaves e.g. a
    0.05 mm cell next to a 0.85 mm one, which put a narrow strip beside a wide one 15 % low in Z0 (M19b).
    Cells holding a coordinate of `protect` (copper edges) are not split (see lateral_lines)."""
    x = np.unique(np.asarray(lines, float))
    if len(x) < 2:
        return x
    for _ in range(2000):
        d = np.diff(x)
        left, right = np.r_[np.inf, d[:-1]], np.r_[d[1:], np.inf]
        lim = np.minimum(np.minimum(left, right) * ratio, max_res)
        over = d > lim * (1 + 1e-6)
        for c in protect:
            i = int(np.searchsorted(x, c)) - 1
            if 0 <= i < len(d) and x[i] + 1e-9 < c < x[i + 1] - 1e-9 and d[i] <= max_res * (1 + 1e-6):
                over[i] = False
        bad = np.where(over)[0]
        if not len(bad):
            return x
        i = bad[int(np.argmax(d[bad] / lim[bad]))]       # worst cell: fill it graded from both ends
        a, sl, sr = x[i], min(left[i], max_res), min(right[i], max_res)
        sl, sr = (min(sl, max_res) if np.isfinite(sl) else sr), (sr if np.isfinite(sr) else sl)
        lo, hi, cl, cr = [], [], min(sl * grow, max_res), min(sr * grow, max_res)
        while sum(lo) + sum(hi) < d[i]:
            if cl <= cr:
                lo.append(cl)
                cl = min(cl * grow, max_res)
            else:
                hi.append(cr)
                cr = min(cr * grow, max_res)
        cells = np.array(lo + hi[::-1])
        if len(cells) == 1:                                 # always make progress
            cells = np.array([1.0, 1.0])
        pts = a + np.cumsum(cells) * (d[i] / cells.sum())
        x = np.unique(np.r_[x, pts[:-1]])
    return x


MIN_CELL = 1e-4            # mm


def check_cells(lines: dict) -> list[Diagnostic]:
    """Cells below 0.1 um mean copper parts that (nearly) touch, not a feature: the run would never end (a 2 nm
    corner distance gave a timestep of 4e-19 s, M19b)."""
    out = []
    for a, v in lines.items():
        d = np.diff(v)
        if len(d) and d.min() < MIN_CELL:
            k = int(np.argmin(d))
            out.append(error(None, f"EM: mesh cell of {d[k] * 1e3:.2g} um at {a} = {v[k]:.4f} mm: copper parts almost "
                                   f"touch somewhere in the layout - check widths, slots and gaps"))
    return out


def _fence_lines(lines: np.ndarray, centres: list[float], radii: list[float]) -> np.ndarray:
    """A fence post (square PEC of the drill) needs one mesh line inside it per axis: add its centre line
    only where no line lies within its radius, so no new cell is smaller than that radius. (Face lines
    per post made micrometre cells along curves: timestep 1e-14 s, M20.)"""
    lines = np.sort(np.asarray(lines, float))
    for c, r in sorted(zip(centres, radii)):
        if lines.size == 0 or np.min(np.abs(lines - c)) >= r:
            lines = np.sort(np.append(lines, c))
    return lines


def _pt(x, y):
    from shapely.geometry import Point
    return Point(x, y)


# ---------------------------------------------------------------- building

def build(design: Design, layout: Layout, pl: EMPlan, excite: int):
    if pl.stack:
        from .stackup_em import build_stackup
        return build_stackup(design, layout, pl, excite)
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS

    s, em = layout.substrate, design.em_setup
    h = pl.h
    fdtd = openEMS(NrTS=pl.max_timesteps, EndCriteria=pl.end_criteria)
    # Pulse spectrum 0.1*f_max .. f_max (-20 dB points). Keeping the DC content low matters:
    # static charge left on the structure is not absorbed by MUR boundaries and stalls
    # the energy end criterion (seen on V5 at -37 dB).
    # Capacitors isolate conductors from ground (DC blocks, bias decoupling): low-frequency energy stays trapped
    # there and stalled the end criterion (V35 -12 dB after 28 k steps); a DC-free pulse avoids charging them.
    floating = any(lp.C for pe in layout.elements for lp in pe.geom.lumped)
    fdtd.SetGaussExcite(0.55 * pl.f_max, 0.45 * pl.f_max, dc_free=floating)
    fdtd.SetBoundaryCond(pl.boundaries)
    if any(v.fence for v in layout.vias):
        # openEMS' default (Rennings) estimate has an outlier at the fence posts: V33 got 8.6e-15 s where
        # the CFL bound (method 1) is 3.3e-14 s
        fdtd.SetTimeStepMethod(1)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for a in "xyz":
        grid.SetLines(a, pl.lines[a])

    lx, ly, lz = pl.lines["x"], pl.lines["y"], pl.lines["z"]
    if pl.debye is not None:
        from CSXCAD.CSProperties import CSPropDebyeMaterial
        sub = CSPropDebyeMaterial(csx.GetParameterSet(), order=len(pl.debye.poles), epsilon=pl.debye.eps_inf)
        sub.SetName("substrate")
        for k, (d_eps, f_k) in enumerate(pl.debye.poles):
            sub.SetDispersiveMaterialProperty(k, eps_delta=d_eps, eps_relax=1 / (2 * math.pi * f_k))
        csx.AddProperty(sub)
    else:
        sub = csx.AddMaterial("substrate", epsilon=pl.epsilon or s.er, kappa=pl.kappa)
    sub.AddBox([lx[0], ly[0], 0], [lx[-1], ly[-1], h], priority=0)

    if not em.losses:
        copper = csx.AddMetal("copper")
    else:
        copper = csx.AddConductingSheet("copper", conductivity=s.cond, thickness=s.t)
    thick = getattr(pl, "thick", em.metal_model == "thick" and s.t > 0)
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
    for pe in layout.elements:           # lumped R/L/C bodies across their pad gaps (spec §8.1)
        for k, lp in enumerate(pe.geom.lumped):
            vals = {n: v for n, v in (("R", lp.R), ("L", lp.L), ("C", lp.C)) if v}
            le = csx.AddLumpedElement(f"{pe.ref}_{k}", ny=_lumped_axis(lp), caps=True,
                                      LEtype=1 if lp.series else 0, **vals)
            bx0, by0, bx1, by1 = (v * MM for v in lp.box.bounds)
            le.AddBox([bx0, by0, h], [bx1, by1, h], priority=15)
    if layout.vias:
        via = csx.AddMetal("via")
        for v in layout.vias:
            if v.fence:                     # square post of the drill size (a zero-width wire was not connected:
                r = v.drill / 2 * MM        # the fence had no effect in EM, M20)
                via.AddBox([v.x * MM - r, v.y * MM - r, 0], [v.x * MM + r, v.y * MM + r, h], priority=20)
            else:
                via.AddCylinder([v.x * MM, v.y * MM, 0], [v.x * MM, v.y * MM, h], v.drill / 2 * MM, priority=20)

    for name, z in pl.field_z.items():           # field dumps (3D results, spec §8.6)
        dump = csx.AddDump(name, dump_type=13 if name == "Jcu" else 10, file_type=1, frequency=list(pl.field_f),
                           over_sampling=4)              # FD dumps default to the bare Nyquist rate
        dump.AddBox([lx[0], ly[0], z], [lx[-1], ly[-1], z])

    ports = []
    for p in pl.ports:
        k = AXIS[p.axis]
        start = [0.0, 0.0, h]
        stop = [0.0, 0.0, 0.0]
        start[k], stop[k] = p.boundary, p.pos[k]
        o = 1 - k
        start[o], stop[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
        if p.kind == "cpw":                 # CPWG port: side grounds along the port section, tied to the
            from openEMS.ports import CPWPort   # bottom plane by PEC walls (an ideal via fence)
            stop[2] = h
            for sg in (-1, 1):
                a_ = p.pos[o] + sg * (p.width / 2 + p.gap)
                b_ = a_ + sg * p.ground_w
                g0, g1 = [0.0, 0.0, h], [0.0, 0.0, h]
                g0[k], g1[k] = p.boundary, p.pos[k]
                g0[o], g1[o] = min(a_, b_), max(a_, b_)
                copper.AddBox(g0, g1, priority=10)
                if thick:                   # port sections thick like the structure (else the port line differs)
                    g1t = list(g1)
                    g1t[2] = h + s.t * MM
                    solid.AddBox(g0, g1t, priority=10)
                w0, w1_ = [0.0, 0.0, 0.0], [0.0, 0.0, h]
                w0[k], w1_[k] = p.boundary, p.pos[k]
                w0[o] = w1_[o] = a_ + sg * min(0.5, p.ground_w / 2)
                csx.AddMetal(f"cpw_wall_{p.number}_{sg}").AddBox(w0, w1_, priority=20)
            if CPW_PORT == "cpw":
                if thick:
                    c1 = list(stop)
                    c1[2] = h + s.t * MM
                    solid.AddBox(list(start), c1, priority=10)
                ports.append(CPWPort(csx, p.number, copper, start, stop, p.axis, "xy"[o], p.gap,
                                     excite=1 if p.number == excite else 0, FeedShift=(PML_CELLS + 2) * pl.ext_cell,
                                     MeasPlaneShift=p.ext - 3 * h, priority=10))
                continue
            stop[2] = 0.0                   # grounded CPW: line voltage strip -> plane (microstrip-type port)
        ports.append(fdtd.AddMSLPort(p.number, copper, start, stop, p.axis, "z",
                                     excite=1 if p.number == excite else 0,
                                     FeedShift=(PML_CELLS + 2) * pl.ext_cell,
                                     MeasPlaneShift=p.ext - 3 * h, priority=10))
    return fdtd, csx, ports


# ---------------------------------------------------------------- running

@contextmanager
def _redirect_fds(path: Path):
    """Send C-level stdout/stderr (openEMS engine) to a log file."""
    sys.stdout.flush()
    sys.stderr.flush()
    saved = os.dup(1), os.dup(2)
    with open(path, "w") as fh:
        os.dup2(fh.fileno(), 1)
        os.dup2(fh.fileno(), 2)
        try:
            yield
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            os.dup2(saved[0], 1)
            os.dup2(saved[1], 2)
            os.close(saved[0])
            os.close(saved[1])


def _vi_ref(port, ext_m: float, line: tuple | None = None):
    """Voltage and current (into the structure) at the PORT reference plane from the probe data. `line`:
    (Z_line, gamma) of the port section, default as measured in this run."""
    shift = ext_m - port.measplane_shift * 1e-3        # metres from measurement plane to reference plane
    zl, gamma = line if line is not None else (port.Z_ref, 1j * port.beta)      # gamma = alpha + j beta
    v, i = port.uf_tot, port.if_tot
    ch, sh = np.cosh(gamma * shift), np.sinh(gamma * shift)
    return v * ch - i * zl * sh, i * ch - v / zl * sh


def _line_mean(runs: list[tuple]) -> tuple[np.ndarray, np.ndarray]:
    """(Z_line, gamma) of a port from its runs (passive?, Z_line, gamma, power at the port). Runs where the port
    was passive are preferred (the excited port reads ~1.5 % high). They are weighted with the power that reaches
    the port: an isolated port, or a port behind a notch, measures noise (Wilkinson V12: 35-80 ohm for 50.5 ohm)."""
    pick = [r for r in runs if r[0]] or runs
    w = np.array([r[3] for r in pick]) + 1e-300
    w = w / w.sum(axis=0)
    return tuple(sum(wk * r[q] for wk, r in zip(w, pick)) for q in (1, 2))


def _waves(port, ext_m: float, z0):
    """Power waves (a, b) at the PORT reference plane for a real reference impedance z0 (scalar or per f)."""
    v2, i2 = _vi_ref(port, ext_m)
    k = 1 / (2 * np.sqrt(z0))
    return k * (v2 + z0 * i2), k * (v2 - z0 * i2)


def simulate(design: Design, layout: Layout, pl: EMPlan, out_dir: Path, progress=print,
             port_lines: dict | None = None, port_raw: dict | None = None,
             reuse: bool = False) -> tuple[rf.Network | None, list[Diagnostic]]:
    """Run openEMS once per excited port. If `port_lines` is a dict, it receives
    {port number: (Z_line, gamma)} measured on the numerical port sections; `port_raw` receives
    {excited port: (v, i, distance [m] from the measurement plane to the reference plane)}
    (characterisation tools de-embed with an independently measured line). `reuse` evaluates the probe files
    of an earlier run of the same design and plan in `out_dir` instead of simulating again."""
    diags: list[Diagnostic] = []
    n = len(pl.ports)
    excite = list(range(1, n + 1))
    if design.em_setup.excite.strip().lower() != "all":
        try:
            excite = sorted({int(x) for x in re.split(r"[,\s]+", design.em_setup.excite.strip()) if x})
        except ValueError:
            return None, [error(None, f"EM: Excite='{design.em_setup.excite}' is not 'all' or port numbers")]
    out_dir = Path(out_dir).resolve()          # openEMS Run() changes the working directory
    if pl.open:                                # antennas: lumped ports, far field (spec §8.8)
        from .openboard import simulate_open
        return simulate_open(design, layout, pl, out_dir, progress, excite)
    f = pl.f
    S = np.full((len(f), n, n), np.nan, dtype=complex)
    order = {p.number: k for k, p in enumerate(sorted(pl.ports, key=lambda p: p.number))}
    # Passive ports are terminated by their own line section (PML), i.e. matched to the *line*
    # impedance, not to the PORT Z. S is therefore computed with each port's measured line
    # impedance as reference (a = 0 at passive ports) and renormalised to the PORT Z at the end.
    vi: dict[int, dict[int, tuple]] = {}       # excitation j -> port number -> (v, i) at the reference plane
    zmeas: dict[int, list] = {p.number: [] for p in pl.ports}   # (passive?, Z_line, gamma, power) per run
    probes: dict[int, dict[int, SimpleNamespace]] = {}          # excitation j -> port number -> probe spectra
    engine = design.em_setup.engine
    field_inc: dict[int, np.ndarray] = {}      # excited port -> incident power wave at pl.field_f
    for j in excite:
        sim_dir = out_dir / f"port_{j}"
        sim_dir.mkdir(parents=True, exist_ok=True)
        progress(f"EM: exciting port {j}/{n}, {pl.cells / 1e6:.2f} Mcells ...")
        fdtd, csx, ports = build(design, layout, pl, j)
        log = out_dir / f"port_{j}.log"            # outside sim_dir: Run(cleanup=True) empties it
        cwd = os.getcwd()
        try:
            with _redirect_fds(log if not reuse else Path(os.devnull)):
                if not reuse:
                    used = run_fdtd(fdtd, sim_dir, engine, log)
        finally:
            os.chdir(cwd)
        if not reuse and used != engine:
            diags.append(fallback_warning(engine, log))
            engine = used                              # do not try again for the next port
        conv = _convergence(log, pl)
        if conv:
            diags.append(warning(None, f"EM port {j}: {conv}"))
        probes[j] = {}
        for p, op in zip(pl.ports, ports):
            op.CalcPort(str(sim_dir), f)
            probes[j][p.number] = SimpleNamespace(uf_tot=np.array(op.uf_tot), if_tot=np.array(op.if_tot),
                                                  Z_ref=np.array(op.Z_ref), beta=np.array(op.beta),
                                                  measplane_shift=op.measplane_shift)
            if port_raw is not None and p.number == j:
                port_raw[j] = (np.array(op.uf_tot), np.array(op.if_tot), p.ext * 1e-3 - op.measplane_shift * 1e-3)
            zmeas[p.number].append((p.number != j, np.array(op.Z_ref), 1j * np.array(op.beta),
                                    np.abs(op.uf_tot * op.if_tot)))
        if j == excite[0]:
            k = int(np.argmin(abs(f - (f[0] + f[-1]) / 2)))
            for p, op in zip(pl.ports, ports):
                eeff = (np.real(op.beta[k]) / (2 * np.pi * f[k] / C0)) ** 2
                diags.append(info(p.ref, f"EM port line at {f[k] / 1e6:.0f} MHz: Z0={np.real(op.Z_ref[k]):.2f} Ω, "
                                         f"eps_eff={eeff:.3f} (W={p.width:g} mm)"))
        if pl.field_f:                             # incident wave at the field frequencies (normalisation)
            for p, op in zip(pl.ports, ports):
                if p.number == j:
                    op.CalcPort(str(sim_dir), np.array(pl.field_f))
                    v, i = _vi_ref(op, p.ext * 1e-3)
                    z = np.real(np.array(op.Z_ref))
                    field_inc[j] = (v + z * i) / (2 * np.sqrt(z))
    if pl.field_f:
        from .fields import write_meta
        diags.append(info(None, f"EM fields: {write_meta(out_dir, pl, layout, field_inc)}"))
    lines_out = {num: _line_mean(runs) for num, runs in zmeas.items()}
    zline = {num: np.real(z) for num, (z, _) in lines_out.items()}
    ext = {p.number: p.ext * 1e-3 for p in pl.ports}
    # the excited port is moved with its own measured line (using the passive one makes strongly reflecting ports
    # up to 4 % active, V35); its own measurement always has signal, that of an isolated passive port has not
    for j, ops in probes.items():
        vi[j] = {num: _vi_ref(op, ext[num], None if num == j else lines_out[num]) for num, op in ops.items()}
    if port_lines is not None:
        port_lines.update(lines_out)
    for j in excite:
        k = 1 / (2 * np.sqrt(zline[j]))
        v, i = vi[j][j]
        a_j = k * (v + zline[j] * i)
        for num, (v, i) in vi[j].items():
            kk = 1 / (2 * np.sqrt(zline[num]))
            S[:, order[num], order[j]] = kk * (v - zline[num] * i) / a_j
    # fill columns of non-excited ports by reciprocity
    for i in range(n):
        for j in range(n):
            if np.isnan(S[0, i, j]) and not np.isnan(S[0, j, i]):
                S[:, i, j] = S[:, j, i]
    if np.isnan(S).any():
        diags.append(warning(None, "EM: some S-parameters are unknown (only a subset of ports excited)"))
    srt = sorted(pl.ports, key=lambda p: p.number)
    zref = np.stack([zline[p.number] for p in srt], axis=-1)                     # (F, N), real
    if np.isnan(S).any():                      # unknown entries cannot be renormalised: keep line reference
        net = rf.Network(frequency=rf.Frequency.from_f(f, unit="Hz"), s=S, z0=zref, name=design.name)
        diags.append(warning(None, "EM: S-parameters referenced to the measured port-line impedances "
                                   "(incomplete matrix, not renormalised to the PORT Z)"))
        return net, diags
    net = rf.Network(frequency=rf.Frequency.from_f(f, unit="Hz"), s=S, z0=zref, name=design.name)
    net.renormalize([p.z0 for p in srt])
    return net, diags


def _convergence(log: Path, pl: EMPlan) -> str | None:
    text = log.read_text(errors="replace")
    energies = re.findall(r"Energy: ~?\S+ \(\s*(-?[\d.]+)dB\)", text)
    steps = re.findall(r"Time for (\d+) iterations", text)
    if steps and int(steps[-1]) >= pl.max_timesteps - 1:
        last = f"{energies[-1]} dB" if energies else "unknown"
        return f"stopped at MaxTS={pl.max_timesteps} before reaching the end criterion (energy {last})"
    return None

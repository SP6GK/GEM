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
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import skrf as rf
from shapely.geometry import MultiPolygon, Polygon

from ..design import Design
from ..diagnostics import Diagnostic, error, info, warning
from ..layout.placer import Layout

C0 = 299_792_458.0
EPS0 = 8.8541878128e-12
MM = 1e3                    # metres -> mm
PML_CELLS = 8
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


def plan(design: Design, layout: Layout, fast: bool = False,
         refine: float = 1.0) -> tuple[EMPlan | None, list[Diagnostic]]:
    """Mesh/port/domain plan. refine > 1 divides all cell sizes (convergence studies)."""
    diags: list[Diagnostic] = []
    s, em, sw = layout.substrate, design.em_setup, design.sweep
    h = s.h * MM
    f_max = sw.stop
    mesh_res = 10.0 if fast else em.mesh_res
    max_res = C0 / (f_max * math.sqrt(s.er)) / mesh_res * MM / refine
    max_res_air = C0 / f_max / mesh_res * MM / refine

    copper = [Polygon([(x * MM, y * MM) for x, y in p.exterior.coords],
                      [[(x * MM, y * MM) for x, y in r.coords] for r in p.interiors])
              for p in _polys(layout.copper)]
    widths = [p.width * MM for pe in layout.elements for p in pe.geom.pins.values() if p.width]
    w_min = min(widths) if widths else h
    gap_min = min((a.distance(b) for i, a in enumerate(copper) for b in copper[i + 1:]), default=math.inf)
    if fast:
        d = min(h / 2, w_min / 2, gap_min / 1.5)
    else:
        d = min(h / 4, w_min / 4, gap_min / 2)
    d /= refine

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
        ports.append(EMPort(p.number, p.ref, p.z0, axis, sign, (f.x * MM, f.y * MM), f.width * MM, ext))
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
    for poly in copper:
        for ring in [poly.exterior, *poly.interiors]:
            pts = list(ring.coords)
            for (ax, ay), (bx, by) in zip(pts[:-1], pts[1:]):
                if abs(ax - bx) < 1e-9 and abs(ay - by) > 1e-9:          # edge of constant x
                    inside = poly.buffer(1e-9).contains(_pt(ax + d / 10, (ay + by) / 2))
                    sgn = 1 if inside else -1
                    fixed["x"] += [ax + sgn * d / 3, ax - sgn * 2 * d / 3]
                elif abs(ay - by) < 1e-9 and abs(ax - bx) > 1e-9:        # edge of constant y
                    inside = poly.buffer(1e-9).contains(_pt((ax + bx) / 2, ay + d / 10))
                    sgn = 1 if inside else -1
                    fixed["y"] += [ay + sgn * d / 3, ay - sgn * 2 * d / 3]
                else:                                                      # diagonal / curved: staircase
                    fixed["x"] += [ax, bx]
                    fixed["y"] += [ay, by]
    for v in layout.vias:
        for ax, c in (("x", v.x * MM), ("y", v.y * MM)):
            fixed[ax] += [c, c - v.drill / 2 * MM, c + v.drill / 2 * MM]
    for p in ports:
        a = p.axis
        b = p.boundary
        fixed[a] += list(np.linspace(b, p.pos[AXIS[a]], int(math.ceil(p.ext / ext_cell)) + 1))
    lines = {}
    from CSXCAD import ContinuousStructure
    grid = ContinuousStructure().GetGrid()
    grid.SetDeltaUnit(1e-3)
    for a in "xy":
        merged = _merge([v for v in fixed[a] if lo[a] - 1e-9 <= v <= hi[a] + 1e-9], d / 4)
        grid.SetLines(a, merged)
        grid.SmoothMeshLines(a, max_res, 1.4)
        lines[a] = np.array(grid.GetLines(a))
    nz = max(int(4 * refine), min(int(8 * refine), int(math.ceil(h / (2 * d)))))
    zfix = list(np.linspace(0, h, nz + 1)) + [h + h / nz, h + air]
    grid.SetLines("z", _merge(zfix, 1e-6))
    grid.SmoothMeshLines("z", max_res_air, 1.4)
    lines["z"] = np.array(grid.GetLines("z"))

    def bc(axis, sign):
        return "PML_8" if (pml_all or port_side[(axis, sign)]) else "MUR"
    boundaries = [bc("x", -1), bc("x", 1), bc("y", -1), bc("y", 1), "PEC", "PML_8" if pml_all else "MUR"]

    f_tand = em.f_tand or (sw.start + sw.stop) / 2
    kappa = 2 * math.pi * f_tand * EPS0 * s.er * s.tand if em.losses else 0.0
    end_db = -20.0 if fast else em.end_crit_db
    p = EMPlan(lines=lines, boundaries=boundaries, ports=ports, h=h, edge_res=d, max_res=max_res,
               ext_cell=ext_cell, f=sw.freqs(), f_max=f_max, kappa=kappa,
               end_criteria=10 ** (end_db / 10), max_timesteps=int(em.max_timesteps))
    if s.tand and em.losses:
        p.notes.append(f"dielectric loss modelled as conductivity, exact TanD at {f_tand / 1e6:g} MHz only")
    return p, diags


def _pt(x, y):
    from shapely.geometry import Point
    return Point(x, y)


# ---------------------------------------------------------------- building

def build(design: Design, layout: Layout, pl: EMPlan, excite: int):
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS

    s, em = layout.substrate, design.em_setup
    h = pl.h
    fdtd = openEMS(NrTS=pl.max_timesteps, EndCriteria=pl.end_criteria)
    # Pulse spectrum 0.1*f_max .. f_max (-20 dB points). Keeping the DC content low matters:
    # static charge left on the structure is not absorbed by MUR boundaries and stalls
    # the energy end criterion (seen on V5 at -37 dB).
    fdtd.SetGaussExcite(0.55 * pl.f_max, 0.45 * pl.f_max)
    fdtd.SetBoundaryCond(pl.boundaries)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for a in "xyz":
        grid.SetLines(a, pl.lines[a])

    lx, ly, lz = pl.lines["x"], pl.lines["y"], pl.lines["z"]
    sub = csx.AddMaterial("substrate", epsilon=s.er, kappa=pl.kappa)
    sub.AddBox([lx[0], ly[0], 0], [lx[-1], ly[-1], h], priority=0)

    if not em.losses:
        copper = csx.AddMetal("copper")
    else:
        copper = csx.AddConductingSheet("copper", conductivity=s.cond, thickness=s.t)
    thick = em.metal_model == "thick" and em.losses
    if thick:
        solid = csx.AddMaterial("copper_thick", kappa=s.cond)
    for pe in layout.elements:
        for poly in pe.geom.polygons:
            xs = [x * MM for x, _ in poly.exterior.coords[:-1]]
            ys = [y * MM for _, y in poly.exterior.coords[:-1]]
            if thick:
                solid.AddLinPoly([xs, ys], "z", h, s.t * MM, priority=10)
            else:
                copper.AddPolygon([xs, ys], "z", h, priority=10)
    if layout.vias:
        via = csx.AddMetal("via")
        for v in layout.vias:
            via.AddCylinder([v.x * MM, v.y * MM, 0], [v.x * MM, v.y * MM, h], v.drill / 2 * MM, priority=20)

    ports = []
    for p in pl.ports:
        k = AXIS[p.axis]
        start = [0.0, 0.0, h]
        stop = [0.0, 0.0, 0.0]
        start[k], stop[k] = p.boundary, p.pos[k]
        o = 1 - k
        start[o], stop[o] = p.pos[o] - p.width / 2, p.pos[o] + p.width / 2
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


def _waves(port, ext_m: float, z0: float):
    """Power waves (a, b) at the PORT reference plane from the measured probe data."""
    shift = ext_m - port.measplane_shift * 1e-3        # metres from measurement plane to reference plane
    gamma = 1j * port.beta                              # alpha + j beta of the port line
    zl = port.Z_ref                                     # measured line impedance
    v, i = port.uf_tot, port.if_tot
    ch, sh = np.cosh(gamma * shift), np.sinh(gamma * shift)
    v2 = v * ch - i * zl * sh
    i2 = i * ch - v / zl * sh
    k = 1 / (2 * math.sqrt(z0))
    return k * (v2 + z0 * i2), k * (v2 - z0 * i2)


def simulate(design: Design, layout: Layout, pl: EMPlan, out_dir: Path,
             progress=print) -> tuple[rf.Network | None, list[Diagnostic]]:
    diags: list[Diagnostic] = []
    n = len(pl.ports)
    excite = list(range(1, n + 1))
    if design.em_setup.excite.strip().lower() != "all":
        try:
            excite = sorted({int(x) for x in re.split(r"[,\s]+", design.em_setup.excite.strip()) if x})
        except ValueError:
            return None, [error(None, f"EM: Excite='{design.em_setup.excite}' is not 'all' or port numbers")]
    out_dir = Path(out_dir).resolve()          # openEMS Run() changes the working directory
    f = pl.f
    S = np.full((len(f), n, n), np.nan, dtype=complex)
    order = {p.number: k for k, p in enumerate(sorted(pl.ports, key=lambda p: p.number))}
    for j in excite:
        sim_dir = out_dir / f"port_{j}"
        sim_dir.mkdir(parents=True, exist_ok=True)
        progress(f"EM: exciting port {j}/{n}, {pl.cells / 1e6:.2f} Mcells ...")
        fdtd, csx, ports = build(design, layout, pl, j)
        log = out_dir / f"port_{j}.log"            # outside sim_dir: Run(cleanup=True) empties it
        cwd = os.getcwd()
        try:
            with _redirect_fds(log):
                fdtd.Run(str(sim_dir), cleanup=True, verbose=1)
        finally:
            os.chdir(cwd)
        conv = _convergence(log, pl)
        if conv:
            diags.append(warning(None, f"EM port {j}: {conv}"))
        waves = {}
        for p, op in zip(pl.ports, ports):
            op.CalcPort(str(sim_dir), f)
            waves[p.number] = _waves(op, p.ext * 1e-3, p.z0)
        if j == excite[0]:
            k = int(np.argmin(abs(f - (f[0] + f[-1]) / 2)))
            for p, op in zip(pl.ports, ports):
                eeff = (np.real(op.beta[k]) / (2 * np.pi * f[k] / C0)) ** 2
                diags.append(info(p.ref, f"EM port line at {f[k] / 1e6:.0f} MHz: Z0={np.real(op.Z_ref[k]):.2f} Ω, "
                                         f"eps_eff={eeff:.3f} (W={p.width:g} mm)"))
        a_j = waves[j][0]
        for num, (_, b) in waves.items():
            S[:, order[num], order[j]] = b / a_j
    # fill columns of non-excited ports by reciprocity
    for i in range(n):
        for j in range(n):
            if np.isnan(S[0, i, j]) and not np.isnan(S[0, j, i]):
                S[:, i, j] = S[:, j, i]
    if np.isnan(S).any():
        diags.append(warning(None, "EM: some S-parameters are unknown (only a subset of ports excited)"))
    z0 = [p.z0 for p in sorted(pl.ports, key=lambda p: p.number)]
    net = rf.Network(frequency=rf.Frequency.from_f(f, unit="Hz"), s=S, z0=z0, name=design.name)
    return net, diags


def _convergence(log: Path, pl: EMPlan) -> str | None:
    text = log.read_text(errors="replace")
    energies = re.findall(r"Energy: ~?\S+ \(\s*(-?[\d.]+)dB\)", text)
    steps = re.findall(r"Time for (\d+) iterations", text)
    if steps and int(steps[-1]) >= pl.max_timesteps - 1:
        last = f"{energies[-1]} dB" if energies else "unknown"
        return f"stopped at MaxTS={pl.max_timesteps} before reaching the end criterion (energy {last})"
    return None

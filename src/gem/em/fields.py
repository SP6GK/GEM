"""EM field results ("3D results", spec §8.6): frequency-domain field dumps of an openEMS run.

When EMSETUP Fields is set, every excitation run dumps three horizontal planes at the field
frequencies (HDF5, `<out>/em/port_<j>/`):

* ``Jcu``  - rot(H) in the copper plane z = H. Across the zero-thickness sheet rot(H) is the jump of
  the tangential H over the dual cell, so the surface current density is Js = J * dz_dual [A/m];
* ``Esub`` - E at mid-substrate (the line field between strip and ground);
* ``Eair`` - E on the first mesh line above the copper (fringing, coupling).

Fields are normalised to 1 W available at the driving port (peak phasors: P = |a|^2 / 2) with the
incident power wave measured on that port's line in the same run. `fields.json` next to the port
folders holds the frequencies, the incident waves, the planes, the domain interior (without PML) and
the copper outline, so the GUI needs no layout or design to draw the results.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..units import Kind, to_si

META = "fields.json"
QUANTITIES = {"Jcu": "Surface current |Js|", "Esub": "|E| mid-substrate", "Eair": "|E| above copper",
              "Jbot": "Surface current |Js| bottom"}
UNITS = {"Jcu": "A/m", "Esub": "V/m", "Eair": "V/m", "Jbot": "A/m"}
CURRENTS = ("Jcu", "Jbot")      # rot(H) planes in a copper plane -> surface current
P_AVAIL = 1.0               # W available at the driving port


def parse_freqs(text: str | None, sweep) -> list[float]:
    """EMSETUP Fields text -> frequencies [Hz]. ''/off -> [], on -> sweep centre, else a list
    ('2GHz 2.4GHz', '2GHz, 2.4GHz'; a bare number is MHz as everywhere in GEM)."""
    t = (text or "").strip()
    if not t or t.lower() in ("off", "none", "no", "0", "default"):
        return []
    if t.lower() in ("on", "yes", "1", "centre", "center"):
        return [0.5 * (sweep.start + sweep.stop)]
    out = []
    for part in re.split(r"[\s,;/]+", t):
        if part:
            out.append(float(to_si(part, Kind.FREQ)))
    return sorted(set(out))


def write_meta(out_dir: Path, pl, layout, inc: dict[int, np.ndarray]) -> Path:
    """fields.json for an EM run with field dumps (called by openems.simulate)."""
    z = pl.lines["z"]

    def dual(zc):
        k = int(np.argmin(np.abs(z - zc)))
        return float((z[min(k + 1, len(z) - 1)] - z[max(k - 1, 0)]) / 2)          # mm
    dz_dual = dual(pl.field_z["Jcu"])
    lx, ly = pl.lines["x"], pl.lines["y"]
    nx0 = 8 if pl.boundaries[0].startswith("PML") else 0
    nx1 = 8 if pl.boundaries[1].startswith("PML") else 0
    ny0 = 8 if pl.boundaries[2].startswith("PML") else 0
    ny1 = 8 if pl.boundaries[3].startswith("PML") else 0
    copper = []
    for pe in layout.elements:
        for poly in pe.geom.polygons:
            copper.append([[float(x) * 1e3, float(y) * 1e3] for x, y in poly.exterior.coords])     # mm
    meta = {"f": [float(f) for f in pl.field_f], "h": pl.h, "planes": pl.field_z, "dz_dual_cu": float(dz_dual),
            "interior": [float(lx[nx0]), float(lx[-1 - nx1]), float(ly[ny0]), float(ly[-1 - ny1])],
            "ports": {str(j): {"dir": f"port_{j}", "a": [[float(v.real), float(v.imag)] for v in a]}
                      for j, a in sorted(inc.items())},
            "port_refs": {str(p.number): p.ref for p in pl.ports},
            "copper": copper, "p_avail": P_AVAIL,
            "dz_dual": {q: dual(zq) for q, zq in pl.field_z.items() if q in CURRENTS},
            "copper_bottom": [[[float(x), float(y)] for x, y in poly.exterior.coords]       # mm already
                              for poly in getattr(pl, "bottom", [])]}
    path = Path(out_dir) / META
    path.write_text(json.dumps(meta))
    return path


@dataclass
class FieldSet:
    """Field results of one EM run (folder with fields.json and port_<j>/<plane>.h5)."""
    path: Path
    meta: dict

    @property
    def freqs(self) -> list[float]:
        return list(self.meta["f"])

    @property
    def ports(self) -> list[int]:
        return sorted(int(j) for j in self.meta["ports"])

    def available(self, j: int) -> list[str]:
        d = self.path / self.meta["ports"][str(j)]["dir"]
        return [q for q in QUANTITIES if (d / f"{q}.h5").exists()]

    def plane(self, quantity: str, port: int, f: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(x [mm], y [mm], field (3, Nx, Ny) complex) in the domain interior, normalised to
        P_AVAIL at `port`; Jcu is returned as the surface current density [A/m]."""
        from openEMS.utilities import HDF5Dump
        m = self.meta
        k = int(np.argmin(np.abs(np.array(m["f"]) - f)))
        a = complex(*m["ports"][str(port)]["a"][k])
        scale = np.sqrt(2 * m.get("p_avail", P_AVAIL)) / abs(a) * np.exp(-1j * np.angle(a))
        with HDF5Dump(str(self.path / m["ports"][str(port)]["dir"] / f"{quantity}.h5")) as dump:
            ff = np.asarray(dump.frequencies, float)
            fld = np.asarray(dump.GetFieldAtIndex(f_idx=int(np.argmin(np.abs(ff - m["f"][k])))))
            lines = dump.GetMesh()["lines"]                                 # SI (metres)
        x, y = np.asarray(lines[0], float) * 1e3, np.asarray(lines[1], float) * 1e3   # -> mm
        fld = fld.reshape(3, len(x), len(y), -1)[..., 0].astype(complex) * scale
        if quantity in CURRENTS:
            fld = fld * m.get("dz_dual", {}).get(quantity, m["dz_dual_cu"]) * 1e-3   # A/m^2 * m -> A/m
        x0, x1, y0, y1 = m["interior"]
        ix = (x >= x0 - 1e-9) & (x <= x1 + 1e-9)
        iy = (y >= y0 - 1e-9) & (y <= y1 + 1e-9)
        return x[ix], y[iy], fld[:, ix][:, :, iy]

    def magnitude(self, quantity: str, port: int, f: float):
        """(x, y, |field|) - tangential magnitude for the current, full |E| for the E planes."""
        x, y, fld = self.plane(quantity, port, f)
        comps = fld[:2] if quantity in CURRENTS else fld
        return x, y, np.sqrt(np.sum(np.abs(comps) ** 2, axis=0))


def load(em_dir: Path) -> FieldSet | None:
    """FieldSet of `<out>/em`, or None when that run had no field dumps."""
    p = Path(em_dir) / META
    if not p.exists():
        return None
    return FieldSet(Path(em_dir), json.loads(p.read_text()))


def _outline(ax, fs: FieldSet, quantity: str, col: str) -> None:
    """Copper outline of the plane's layer (bottom copper for Jbot, in mm)."""
    polys = fs.meta.get("copper_bottom", []) if quantity == "Jbot" else fs.meta["copper"]
    scale = 1.0 if "dz_dual" in fs.meta else 1e3       # files before M18 stored the outline in metres
    for poly in polys:
        xs, ys = zip(*poly)
        ax.plot(np.array(xs) * scale, np.array(ys) * scale, color=col, lw=0.6, alpha=0.8)


def draw(ax, fs: FieldSet, quantity: str, port: int, f: float, db: bool = True, range_db: float = 40.0,
         outline: bool = True, cbar_ax=None):
    """Colour map of one field plane over the copper outline. Returns the mappable."""
    x, y, mag = fs.magnitude(quantity, port, f)
    unit = UNITS[quantity]
    if db:
        ref = float(np.max(mag)) or 1.0
        val = 20 * np.log10(np.maximum(mag, ref * 1e-12) / ref)
        im = ax.pcolormesh(x, y, val.T, shading="nearest", cmap="inferno", vmin=-range_db, vmax=0.0,
                           rasterized=True)
        label = f"dB re max ({ref:.3g} {unit})"
    else:
        im = ax.pcolormesh(x, y, mag.T, shading="nearest", cmap="inferno", vmin=0.0, rasterized=True)
        label = unit
    if outline:
        _outline(ax, fs, quantity, "#5ad1ff")
    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ref = fs.meta.get("port_refs", {}).get(str(port), f"P{port}")
    ax.set_title(f"{QUANTITIES[quantity]} - {ref} driven, {f / 1e9:g} GHz, "
                 f"{fs.meta.get('p_avail', P_AVAIL):g} W available", fontsize=10)
    cb = ax.figure.colorbar(im, ax=ax if cbar_ax is None else None, cax=cbar_ax, fraction=0.035, pad=0.02)
    cb.set_label(label)
    return im


def write_pngs(em_dir: Path, out_dir: Path, db: bool = True) -> list[Path]:
    """One PNG per quantity, driving port and frequency (CLI, headless review)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fs = load(em_dir)
    if fs is None:
        return []
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for j in fs.ports:
        for q in fs.available(j):
            for f in fs.freqs:
                fig, ax = plt.subplots(figsize=(9, 6), dpi=110)
                draw(ax, fs, q, j, f, db=db)
                fig.tight_layout()
                p = out_dir / f"{q}_P{j}_{f / 1e6:g}MHz.png"
                fig.savefig(p)
                plt.close(fig)
                paths.append(p)
    return paths


# ---------------------------------------------------------------- instantaneous fields / animation
ANIM_FRAMES = 24            # frames per RF cycle (15 deg steps)
ANIM_FPS = 12               # -> one cycle in 2 s
ANIM_LABEL = {"Jcu": "Surface current |Js(t)|", "Esub": "Ez(t) mid-substrate", "Eair": "Ez(t) above copper",
              "Jbot": "Surface current |Js(t)| bottom"}


def instant_source(fs: FieldSet, quantity: str, port: int, f: float):
    """(x, y, phasor) for instantaneous plots: the tangential current vector (2, Nx, Ny) for Jcu,
    the vertical E component Ez (Nx, Ny) for the E planes (signed: shows polarity and wave fronts)."""
    x, y, fld = fs.plane(quantity, port, f)
    return x, y, (fld[:2] if quantity in CURRENTS else fld[2])


def instant(phasor: np.ndarray, phase: float) -> np.ndarray:
    """Instantaneous value Re{F e^(j wt)} at wt = phase [rad] (peak phasors); for a vector the magnitude
    of the instantaneous vector."""
    v = np.real(phasor * np.exp(1j * phase))
    return np.sqrt(np.sum(v ** 2, axis=0)) if v.ndim == 3 else v


def anim_scale(phasor: np.ndarray, pct: float = 99.0) -> float:
    """Colour limit for instantaneous plots: the `pct` percentile of the field peak over the cells that
    carry field (> 5 % of the maximum), so single-cell edge/corner singularities do not wash out the map
    (the colour bar is marked as clipped)."""
    pk = np.sqrt(np.sum(np.abs(phasor) ** 2, axis=0)) if phasor.ndim == 3 else np.abs(phasor)
    m = float(np.max(pk))
    if m <= 0:
        return 1.0
    return float(np.percentile(pk[pk > 0.05 * m], pct))


def draw_instant(ax, fs: FieldSet, quantity: str, port: int, f: float, phase: float = 0.0,
                 outline: bool = True, src=None):
    """Instantaneous field at wt = phase over the copper outline, colour scale fixed over the cycle
    (linear: |Js(t)| 0..limit, Ez(t) symmetric, limit from anim_scale). Returns (mappable, set_phase(phase))."""
    x, y, ph = src if src is not None else instant_source(fs, quantity, port, f)
    peak = anim_scale(ph)
    unit = UNITS[quantity]
    if ph.ndim == 3:
        im = ax.pcolormesh(x, y, instant(ph, phase).T, shading="nearest", cmap="inferno", vmin=0.0, vmax=peak,
                           rasterized=True)
    else:
        im = ax.pcolormesh(x, y, instant(ph, phase).T, shading="nearest", cmap="RdBu_r", vmin=-peak, vmax=peak,
                           rasterized=True)
    if outline:
        _outline(ax, fs, quantity, "#5ad1ff" if ph.ndim == 3 else "#404040")
    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ref = fs.meta.get("port_refs", {}).get(str(port), f"P{port}")
    head = f"{ANIM_LABEL[quantity]} - {ref} driven, {f / 1e9:g} GHz, {fs.meta.get('p_avail', P_AVAIL):g} W available"
    title = ax.set_title(f"{head}\nwt = {np.degrees(phase) % 360:.0f} deg", fontsize=10)
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.035, pad=0.02, extend="max" if ph.ndim == 3 else "both")
    cb.set_label(unit)

    def set_phase(p: float):
        im.set_array(instant(ph, p).T)
        title.set_text(f"{head}\nwt = {np.degrees(p) % 360:.0f} deg")
        return im, title
    return im, set_phase


def write_animations(em_dir: Path, out_dir: Path, frames: int = ANIM_FRAMES, fps: int = ANIM_FPS,
                     dpi: int = 90) -> list[Path]:
    """One looping GIF of one RF cycle per quantity, driving port and frequency (EMSETUP Animate)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    fs = load(em_dir)
    if fs is None:
        return []
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    phases = 2 * np.pi * np.arange(frames) / frames
    paths = []
    for j in fs.ports:
        for q in fs.available(j):
            for f in fs.freqs:
                fig, ax = plt.subplots(figsize=(8, 5.5), dpi=dpi)
                _im, set_phase = draw_instant(ax, fs, q, j, f)
                fig.tight_layout()
                anim = FuncAnimation(fig, lambda k: set_phase(phases[k]), frames=frames, blit=False)
                p = out_dir / f"{q}_P{j}_{f / 1e6:g}MHz.gif"
                anim.save(str(p), writer=PillowWriter(fps=fps))
                plt.close(fig)
                paths.append(p)
    return paths

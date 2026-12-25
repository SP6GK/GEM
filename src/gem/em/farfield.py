"""Far field of an open-board EM run (spec §8.8): directivity, gain, efficiency, patterns.

openEMS records the frequency-domain E/H fields on a closed box inside the PML; its near-to-far
field transform gives E_theta, E_phi at r = 1 m over a full (theta, phi) grid and the radiated
power Prad. With the driven port's incident and accepted power (lumped port, reference = PORT Z):

* directivity D = 4 pi U / Prad, U = r^2 |E|^2 / (2 eta0)
* gain G = D * Prad / P_acc (radiation efficiency Prad / P_acc), realized gain D * Prad / P_inc

Coordinates: board axes, theta from +z (broadside, the copper side), phi from +x.
Cuts: 'xz' (phi = 0/180 deg), 'yz' (phi = 90/270 deg), 'xy' (theta = 90 deg, board plane).
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ETA0 = 376.730313668
THETA = np.arange(0.0, 180.0 + 1e-9, 2.5)
PHI = np.arange(0.0, 360.0 - 1e-9, 5.0)
MIN_ACCEPT = 0.1             # efficiency / gain reported only with >= 10 % of P_inc accepted
CUTS = {"xz": "xz plane (phi = 0 deg)", "yz": "yz plane (phi = 90 deg)", "xy": "board plane xy (theta = 90 deg)"}


def compute(nf, sim_dir: Path, out_dir: Path, pl, port, op, layout) -> Path:
    """Run the NF2FF transform for the excited `port` and save farfield_P<n>.npz in out_dir."""
    freqs = np.array(pl.ff_f)
    bx0, by0, bx1, by1 = pl.board
    centre = [0.5 * (bx0 + bx1) * 1e-3, 0.5 * (by0 + by1) * 1e-3, 0.5 * pl.h * 1e-3]     # metres
    res = nf.CalcNF2FF(str(sim_dir), freqs, THETA, PHI, center=centre, read_cached=False)
    op.CalcPort(str(sim_dir), freqs, ref_impedance=port.z0)
    path = Path(out_dir) / f"farfield_P{port.number}.npz"
    np.savez_compressed(path, f=freqs, theta=THETA, phi=PHI, r=float(np.atleast_1d(res.r)[0]),
                        Et=np.array(res.E_theta), Ep=np.array(res.E_phi), prad=np.array(res.Prad),
                        dmax=np.array(res.Dmax), pinc=np.real(np.array(op.P_inc)),
                        pacc=np.real(np.array(op.P_acc)), pattern=np.array(pl.ff_pattern), port=port.number,
                        ref=port.ref)
    meta = {"ports": sorted({int(p.stem.split("_P")[1]) for p in Path(out_dir).glob("farfield_P*.npz")})}
    (Path(out_dir) / "farfield.json").write_text(json.dumps(meta))
    return path


@dataclass
class FarField:
    port: int
    ref: str
    f: np.ndarray            # Hz
    theta: np.ndarray        # deg
    phi: np.ndarray          # deg
    r: float
    et: np.ndarray           # (F, T, P) complex, V/m at r
    ep: np.ndarray
    prad: np.ndarray         # W
    pinc: np.ndarray
    pacc: np.ndarray
    pattern: np.ndarray      # frequencies with full patterns reported

    @classmethod
    def load(cls, path: Path) -> "FarField":
        z = np.load(path, allow_pickle=False)
        return cls(int(z["port"]), str(z["ref"]), z["f"], z["theta"], z["phi"], float(z["r"]), z["Et"], z["Ep"],
                   z["prad"], z["pinc"], z["pacc"], z["pattern"])

    def k(self, f: float) -> int:
        return int(np.argmin(np.abs(self.f - f)))

    def directivity(self, k: int, comp: str = "total") -> np.ndarray:
        """D(theta, phi) (linear); comp 'theta' / 'phi' gives the partial directivity of that component."""
        e2 = {"total": np.abs(self.et[k]) ** 2 + np.abs(self.ep[k]) ** 2, "theta": np.abs(self.et[k]) ** 2,
              "phi": np.abs(self.ep[k]) ** 2}[comp]
        u = self.r ** 2 * e2 / (2 * ETA0)
        return 4 * np.pi * u / self.prad[k]

    def efficiency(self, k: int) -> float:
        """Prad / P_acc; nan where the port accepts < MIN_ACCEPT of the incident power (P_acc is then a
        small difference of large numbers: a free-space dipole read 27 % at 0.33 f_res)."""
        if self.pacc[k] <= MIN_ACCEPT * self.pinc[k]:
            return float("nan")
        return float(self.prad[k] / self.pacc[k])

    def gain(self, k: int, comp: str = "total", realized: bool = False) -> np.ndarray:
        p = self.pinc[k] if realized else self.pacc[k]
        return self.directivity(k, comp) * self.prad[k] / p

    def summary(self, k: int) -> dict:
        if not self.prad[k] > 0:              # nothing radiated (far below the excitation band)
            nan = float("nan")
            return {"f": float(self.f[k]), "dmax_dbi": nan, "theta_max": nan, "phi_max": nan, "gain_dbi": nan,
                    "realized_dbi": nan, "efficiency": nan, "front_back_db": nan, "prad": float(self.prad[k]),
                    "pacc": float(self.pacc[k]), "pinc": float(self.pinc[k]), "hpbw_xz": nan, "hpbw_yz": nan}
        d = self.directivity(k)
        it, ip = np.unravel_index(int(np.argmax(d)), d.shape)
        th, ph = float(self.theta[it]), float(self.phi[ip])
        jt = int(np.argmin(np.abs(self.theta - (180.0 - th))))
        jp = int(np.argmin(np.abs((self.phi - (ph + 180.0)) % 360.0)))
        fb = float(d[it, ip] / max(d[jt, jp], 1e-30))
        eff = self.efficiency(k)
        out = {"f": float(self.f[k]), "dmax_dbi": 10 * np.log10(d[it, ip]), "theta_max": th, "phi_max": ph,
               "gain_dbi": 10 * np.log10(d[it, ip] * eff) if eff > 0 else float("nan"),   # nan: see efficiency
               "realized_dbi": 10 * np.log10(float(self.gain(k, realized=True)[it, ip])),
               "efficiency": eff, "front_back_db": 10 * np.log10(fb), "prad": float(self.prad[k]),
               "pacc": float(self.pacc[k]), "pinc": float(self.pinc[k])}
        for c in ("xz", "yz"):
            a, v = self.cut(k, c)
            out[f"hpbw_{c}"] = hpbw(a, v)
        return out

    def cut(self, k: int, plane: str, comp: str = "total", quantity: str = "directivity"):
        """(angle [deg], linear value) along a principal cut. xz/yz: angle = signed theta in
        -180..180 (+ towards phi = 0 / 90 deg); xy: angle = phi."""
        v = self.gain(k, comp) if quantity == "gain" else (
            self.gain(k, comp, realized=True) if quantity == "realized" else self.directivity(k, comp))
        if plane == "xy":
            it = int(np.argmin(np.abs(self.theta - 90.0)))
            return np.append(self.phi, 360.0), np.append(v[it, :], v[it, 0])
        p0 = 0.0 if plane == "xz" else 90.0
        i0 = int(np.argmin(np.abs(self.phi - p0)))
        i1 = int(np.argmin(np.abs(self.phi - (p0 + 180.0))))
        ang = np.concatenate([-self.theta[::-1], self.theta[1:]])
        val = np.concatenate([v[::-1, i1], v[1:, i0]])
        return ang, val


def hpbw(ang: np.ndarray, val: np.ndarray) -> float:
    """-3 dB beamwidth [deg] around the maximum of a closed cut (angles spanning 360 deg, the last
    sample repeating the first direction); nan if the level never drops 3 dB (omnidirectional)."""
    a, v = np.asarray(ang, float)[:-1], np.asarray(val, float)[:-1]       # drop the repeated end
    n = len(v)
    if not np.all(np.isfinite(v)) or v.max() <= 0:
        return float("nan")
    step = (a[-1] - a[0]) / (n - 1)
    i = int(np.argmax(v))
    half = v[i] / 2

    def walk(d):
        for m in range(1, n):
            j0, j1 = (i + (m - 1) * d) % n, (i + m * d) % n
            if v[j1] <= half:
                return (m - 1 + (v[j0] - half) / (v[j0] - v[j1])) * step
        return None
    lo, hi = walk(-1), walk(1)
    return float(lo + hi) if lo is not None and hi is not None else float("nan")


def load(em_dir: Path) -> dict[int, FarField]:
    """Far fields of an EM output folder by driven port ({} when none)."""
    out = {}
    for p in sorted(Path(em_dir).glob("farfield_P*.npz")):
        ff = FarField.load(p)
        out[ff.port] = ff
    return out


def summary_text(ff: FarField) -> str:
    lines = [f"far field, {ff.ref} driven (theta from +z broadside, phi from +x):",
             "   f [GHz]  Dmax [dBi]  G [dBi]  Gr [dBi]  eff [%]  theta/phi max  F/B [dB]  HPBW xz/yz [deg]"]
    for k in range(len(ff.f)):
        s = ff.summary(k)
        lines.append(f"  {s['f'] / 1e9:8.4g}  {s['dmax_dbi']:10.2f}  {s['gain_dbi']:7.2f}  {s['realized_dbi']:8.2f}"
                     f"  {100 * s['efficiency']:7.1f}  {s['theta_max']:5.1f}/{s['phi_max']:5.1f}"
                     f"  {s['front_back_db']:8.1f}  {s['hpbw_xz']:6.1f}/{s['hpbw_yz']:.1f}")
    return "\n".join(lines)


# ---------------------------------------------------------------- plots

def _db(v, floor=-40.0):
    return np.maximum(10 * np.log10(np.maximum(v, 1e-30)), floor)


def draw_cuts(fig, ff: FarField, f: float, quantity: str = "gain", floor: float = -30.0) -> None:
    """Polar plots of the three principal cuts: total, E_theta and E_phi components [dBi]."""
    from matplotlib import rcParams
    k = ff.k(f)
    s = ff.summary(k)
    top = np.ceil(s["dmax_dbi"] / 5) * 5 + 0.0
    for i, plane in enumerate(("xz", "yz", "xy")):
        ax = fig.add_subplot(1, 3, i + 1, projection="polar")
        for comp, style in (("total", dict(color=rcParams["text.color"], lw=1.6)), ("theta", dict(color="#1f77b4", lw=1, ls="--")),
                            ("phi", dict(color="#d62728", lw=1, ls=":"))):
            a, v = ff.cut(k, plane, comp, quantity)
            ax.plot(np.radians(a), _db(v, floor - 10), label={"total": "total", "theta": "E_theta",
                                                                "phi": "E_phi"}[comp], **style)
        if plane != "xy":
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
        ax.set_rlim(floor, top)
        ax.set_title(CUTS[plane], fontsize=9, pad=12)
        ax.tick_params(labelsize=7)
        if i == 0:
            fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8, frameon=False)
    label = {"gain": "gain", "realized": "realized gain", "directivity": "directivity"}[quantity]
    fig.suptitle(f"{label} [dBi] - {ff.ref} driven, {ff.f[k] / 1e9:g} GHz: Dmax {s['dmax_dbi']:.2f} dBi, "
                 f"G {s['gain_dbi']:.2f} dBi, efficiency {100 * s['efficiency']:.0f} %, F/B {s['front_back_db']:.1f} dB",
                 fontsize=10)


def draw_3d(ax, ff: FarField, f: float, floor: float = -20.0) -> None:
    """3D surface of the gain pattern (radius = dB above floor), board in the xy plane."""
    k = ff.k(f)
    g = _db(ff.gain(k), floor)
    r = g - floor
    th, ph = np.meshgrid(np.radians(ff.theta), np.radians(np.append(ff.phi, 360.0)), indexing="ij")
    r = np.concatenate([r, r[:, :1]], axis=1)
    g = np.concatenate([g, g[:, :1]], axis=1)
    x, y, z = r * np.sin(th) * np.cos(ph), r * np.sin(th) * np.sin(ph), r * np.cos(th)
    from matplotlib import cm
    from matplotlib.colors import Normalize
    norm = Normalize(floor, float(np.max(g)))
    ax.plot_surface(x, y, z, facecolors=cm.viridis(norm(g)), rstride=1, cstride=1, linewidth=0, antialiased=False,
                    shade=False)
    m = float(np.max(np.abs([x, y, z])))
    ax.set_xlim(-m, m)
    ax.set_ylim(-m, m)
    ax.set_zlim(-m, m)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    sm = cm.ScalarMappable(norm=norm, cmap="viridis")
    ax.figure.colorbar(sm, ax=ax, shrink=0.6, label="gain [dBi]")
    ax.set_title(f"gain, {ff.ref} driven, {ff.f[k] / 1e9:g} GHz", fontsize=10)


def draw_vs_f(ax, ff: FarField) -> None:
    rows = [ff.summary(k) for k in range(len(ff.f))]
    f = np.array([r["f"] for r in rows]) / 1e9
    ax.plot(f, [r["dmax_dbi"] for r in rows], "o-", label="directivity")
    ax.plot(f, [r["gain_dbi"] for r in rows], "s-", label="gain")
    ax.plot(f, [r["realized_dbi"] for r in rows], "^-", label="realized gain")
    ax.set_xlabel("f [GHz]")
    ax.set_ylabel("dBi (max direction)")
    ax.grid(True, alpha=0.4)
    ax2 = ax.twinx()
    ax2.plot(f, [100 * r["efficiency"] for r in rows], "k:", label="efficiency")
    ax2.set_ylabel("radiation efficiency [%]")
    ax2.set_ylim(0, 110)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower center")
    ax.set_title(f"{ff.ref} driven: max-direction values vs frequency", fontsize=10)


def write_pngs(em_dir: Path, out_dir: Path) -> list[Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for j, ff in load(em_dir).items():
        for f in ff.pattern:
            fig = plt.figure(figsize=(14, 5))
            draw_cuts(fig, ff, float(f))
            fig.tight_layout(rect=(0, 0.05, 1, 0.95))
            p = out_dir / f"pattern_P{j}_{f / 1e6:g}MHz.png"
            fig.savefig(p, dpi=110)
            plt.close(fig)
            paths.append(p)
            fig = plt.figure(figsize=(7, 6))
            draw_3d(fig.add_subplot(111, projection="3d"), ff, float(f))
            p = out_dir / f"pattern3d_P{j}_{f / 1e6:g}MHz.png"
            fig.savefig(p, dpi=110)
            plt.close(fig)
            paths.append(p)
        if len(ff.f) > 1:
            fig, ax = plt.subplots(figsize=(8, 5))
            draw_vs_f(ax, ff)
            fig.tight_layout()
            p = out_dir / f"gain_vs_f_P{j}.png"
            fig.savefig(p, dpi=110)
            plt.close(fig)
            paths.append(p)
    return paths

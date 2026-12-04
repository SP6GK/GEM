"""Result output: Touchstone files and S-parameter plots (spec §10)."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import skrf as rf

STYLES = ["-", "--", ":", "-."]


def write_touchstone(net: rf.Network, path_stem: Path) -> Path:
    """Write <stem>.sNp; returns the file path."""
    path_stem.parent.mkdir(parents=True, exist_ok=True)
    z0 = np.asarray(net.z0)
    if not np.allclose(z0, z0.flat[0]):
        # incomplete EM matrix (subset of ports excited): it stays referenced to the measured port-line
        # impedances (cannot be renormalised with unknown entries); Touchstone v1 takes one reference,
        # the mean is written (the per-port values differ by < 1 % for lines matched to the PORT Z)
        net = net.copy()
        net.z0 = np.full(z0.shape, float(np.mean(np.real(z0))))
    net.write_touchstone(filename=path_stem.name, dir=str(path_stem.parent), skrf_comment=False)
    return path_stem.with_suffix(f".s{net.nports}p")


@dataclass
class PlotOptions:
    """What to plot (CLI / GUI). Defaults reproduce the standard plots."""
    traces: list[str] | None = None          # e.g. ["S11", "S21", "S32"]; None = default_traces()
    kinds: tuple[str, ...] = ("db", "phase", "smith")   # also "gd" (group delay)
    f_unit: str = "auto"                     # "auto" | "MHz" | "GHz"
    fmin: float | None = None                # display range [Hz]
    fmax: float | None = None
    ymin: float = -60.0                      # dB axis bottom
    ymax: float | None = None
    unwrap: bool = False                     # unwrapped phase

    KINDS = ("db", "phase", "smith", "gd")


def traces(nports: int) -> list[tuple[int, int]]:
    """S-parameters to plot: all S_i1, plus S22 for multi-ports."""
    out = [(i, 0) for i in range(nports)]
    if nports > 1:
        out.append((1, 1))
    return out


def parse_traces(names: list[str], nports: int) -> list[tuple[int, int]]:
    """['S11', 'S21', 's3,2'] -> [(0, 0), (1, 0), (2, 1)]; 'all' = every S_ij."""
    import re
    out = []
    for n in names:
        if n.lower() == "all":
            out += [(i, j) for j in range(nports) for i in range(nports)]
            continue
        m = re.fullmatch(r"[sS](\d+)[,_]?(\d+)", n.strip()) if nports > 9 else re.fullmatch(r"[sS](\d)[,_]?(\d)", n.strip())
        if not m:
            raise ValueError(f"trace '{n}': expected S<i><j>, e.g. S21")
        i, j = int(m.group(1)), int(m.group(2))
        if not (1 <= i <= nports and 1 <= j <= nports):
            raise ValueError(f"trace '{n}': the result has {nports} port(s)")
        out.append((i - 1, j - 1))
    return list(dict.fromkeys(out))


def plot(results: dict[str, rf.Network], out_dir: Path, title: str, show: bool,
         opts: PlotOptions | None = None) -> list[Path]:
    """Magnitude (dB), phase, group delay and Smith-chart plots. Several results overlay (e.g. circuit vs EM)."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    opts = opts or PlotOptions()
    bad = [k for k in opts.kinds if k not in PlotOptions.KINDS]
    if bad:
        raise ValueError(f"plot kind(s) {', '.join(bad)}: use {', '.join(PlotOptions.KINDS)}")
    out_dir.mkdir(parents=True, exist_ok=True)
    first = next(iter(results.values()))
    tr = parse_traces(opts.traces, first.nports) if opts.traces else traces(first.nports)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    multi = len(results) > 1
    fmax_all = max(n.f[-1] for n in results.values())
    unit = opts.f_unit if opts.f_unit != "auto" else ("GHz" if fmax_all >= 2e9 else "MHz")
    scale = {"MHz": 1e6, "GHz": 1e9}[unit]
    written = []

    rows = [k for k in ("db", "phase", "gd") if k in opts.kinds]
    if rows:
        fig, axes = plt.subplots(len(rows), 1, figsize=(10, 2.6 + 2.7 * len(rows)), sharex=True, squeeze=False)
        ax = dict(zip(rows, axes[:, 0]))
        for k, (label, net) in enumerate(results.items()):
            f = net.f / scale
            for n, (i, j) in enumerate(tr):
                name = f"S{i + 1}{j + 1}" + (f" {label}" if multi else "")
                kw = dict(color=colors[n % len(colors)], ls=STYLES[k % len(STYLES)], lw=1.4)
                s = net.s[:, i, j]
                if "db" in ax:
                    ax["db"].plot(f, net.s_db[:, i, j], label=name, **kw)
                ph = np.unwrap(np.angle(s))
                if "phase" in ax:
                    ax["phase"].plot(f, np.degrees(ph if opts.unwrap else np.angle(s)), label=name, **kw)
                if "gd" in ax and len(f) > 2:
                    ax["gd"].plot(f, -np.gradient(ph, 2 * np.pi * net.f) * 1e9, label=name, **kw)
        if "db" in ax:
            ax["db"].set_ylabel("|S| [dB]")
            lo, hi = ax["db"].get_ylim()
            ax["db"].set_ylim(max(lo, opts.ymin), opts.ymax if opts.ymax is not None else hi)
        if "phase" in ax:
            ax["phase"].set_ylabel("phase [deg]" + (" (unwrapped)" if opts.unwrap else ""))
            if not opts.unwrap:
                ax["phase"].set_ylim(-180, 180)
                ax["phase"].set_yticks(range(-180, 181, 90))
        if "gd" in ax:
            ax["gd"].set_ylabel("group delay [ns]")
        last = axes[-1, 0]
        last.set_xlabel(f"frequency [{unit}]")
        if opts.fmin is not None or opts.fmax is not None:
            last.set_xlim(opts.fmin / scale if opts.fmin is not None else None,
                          opts.fmax / scale if opts.fmax is not None else None)
        for a in axes[:, 0]:
            a.grid(True, alpha=0.4)
            a.legend(fontsize=8, ncol=2)
        axes[0, 0].set_title(title)
        fig.tight_layout()
        p_sp = out_dir / "s_params.png"
        fig.savefig(p_sp, dpi=130)
        written.append(p_sp)

    if "smith" in opts.kinds:
        fig2, ax2 = plt.subplots(figsize=(7, 7))
        refl = sorted({i for i, j in tr if i == j}) or list(range(first.nports))
        for k, (label, net) in enumerate(results.items()):
            for i in refl:
                net.plot_s_smith(m=i, n=i, ax=ax2, color=colors[i % len(colors)], ls=STYLES[k % len(STYLES)],
                                 label=f"S{i + 1}{i + 1}" + (f" {label}" if multi else ""), draw_labels=True)
        ax2.set_title(f"{title} — reflection")
        fig2.tight_layout()
        p_sm = out_dir / "smith.png"
        fig2.savefig(p_sm, dpi=130)
        written.append(p_sm)
    if show:
        plt.show()
    plt.close("all")
    return written


def plot_substrates(design, out_dir: Path, show: bool = False) -> list[Path]:
    """Er(f) and TanD(f) of wideband substrates (MSUBW) over the sweep, with the given data points."""
    subs = [s for s in design.substrates.values() if s.dielectric is not None]
    if not subs:
        return []
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sw = design.sweep
    lo = max(sw.start, sw.stop / 1000)
    f = np.logspace(np.log10(lo), np.log10(sw.stop), 200)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    for s in subs:
        m = s.dielectric
        a1.semilogx(f / 1e9, m.er(f), label=f"{s.name}: {m.source}")
        a2.semilogx(f / 1e9, m.tand(f), label=s.name)
        pts = [p for p in m.points if lo <= p[0] <= sw.stop]
        if pts:
            a1.plot([p[0] / 1e9 for p in pts], [p[1] for p in pts], "ko", ms=4)
            a2.plot([p[0] / 1e9 for p in pts], [p[2] for p in pts], "ko", ms=4)
    a1.set_ylabel("Er")
    a2.set_ylabel("TanD")
    a2.set_xlabel("frequency [GHz]")
    for a in (a1, a2):
        a.grid(True, which="both", alpha=0.4)
    a1.legend(fontsize=7)
    a1.set_title(f"{design.name}: wideband substrate (circuit and EM)")
    fig.tight_layout()
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "substrate.png"
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return [path]

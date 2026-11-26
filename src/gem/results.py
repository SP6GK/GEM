"""Result output: Touchstone files and S-parameter plots (spec §10)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import skrf as rf

STYLES = ["-", "--", ":", "-."]


def write_touchstone(net: rf.Network, path_stem: Path) -> Path:
    """Write <stem>.sNp; returns the file path."""
    path_stem.parent.mkdir(parents=True, exist_ok=True)
    net.write_touchstone(filename=path_stem.name, dir=str(path_stem.parent), skrf_comment=False)
    return path_stem.with_suffix(f".s{net.nports}p")


def traces(nports: int) -> list[tuple[int, int]]:
    """S-parameters to plot: all S_i1, plus S22 for multi-ports."""
    out = [(i, 0) for i in range(nports)]
    if nports > 1:
        out.append((1, 1))
    return out


def plot(results: dict[str, rf.Network], out_dir: Path, title: str, show: bool) -> list[Path]:
    """Magnitude (dB), phase and Smith-chart plots. Several results overlay (e.g. circuit vs EM)."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir.mkdir(parents=True, exist_ok=True)
    first = next(iter(results.values()))
    tr = traces(first.nports)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    multi = len(results) > 1

    fig, (ax_db, ax_ph) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    for k, (label, net) in enumerate(results.items()):
        f = net.f / 1e6
        for n, (i, j) in enumerate(tr):
            name = f"S{i + 1}{j + 1}" + (f" {label}" if multi else "")
            kw = dict(color=colors[n % len(colors)], ls=STYLES[k % len(STYLES)], lw=1.4)
            ax_db.plot(f, net.s_db[:, i, j], label=name, **kw)
            ax_ph.plot(f, np.angle(net.s[:, i, j], deg=True), label=name, **kw)
    ax_db.set_ylabel("|S| [dB]")
    ax_db.set_ylim(bottom=max(ax_db.get_ylim()[0], -60))
    ax_ph.set_ylabel("phase [deg]")
    ax_ph.set_ylim(-180, 180)
    ax_ph.set_yticks(range(-180, 181, 90))
    ax_ph.set_xlabel("frequency [MHz]")
    for ax in (ax_db, ax_ph):
        ax.grid(True, alpha=0.4)
        ax.legend(fontsize=8, ncol=2)
    ax_db.set_title(title)
    fig.tight_layout()
    p_sp = out_dir / "s_params.png"
    fig.savefig(p_sp, dpi=130)

    fig2, ax = plt.subplots(figsize=(7, 7))
    for k, (label, net) in enumerate(results.items()):
        for i in range(net.nports):
            net.plot_s_smith(m=i, n=i, ax=ax, color=colors[i % len(colors)], ls=STYLES[k % len(STYLES)],
                             label=f"S{i + 1}{i + 1}" + (f" {label}" if multi else ""), draw_labels=True)
    ax.set_title(f"{title} — reflection")
    fig2.tight_layout()
    p_sm = out_dir / "smith.png"
    fig2.savefig(p_sm, dpi=130)
    if show:
        plt.show()
    plt.close(fig)
    plt.close(fig2)
    return [p_sp, p_sm]

"""Smith chart grid on a plain matplotlib Axes (no pyplot, safe inside Tk)."""
from __future__ import annotations

import numpy as np

R_VALUES = (0.2, 0.5, 1.0, 2.0, 5.0)
X_VALUES = (0.2, 0.5, 1.0, 2.0, 5.0)


def draw_grid(ax, color: str = "0.75") -> None:
    t = np.linspace(0, 2 * np.pi, 361)
    ax.plot(np.cos(t), np.sin(t), color="0.3", lw=1.0)
    ax.plot([-1, 1], [0, 0], color=color, lw=0.6)
    for r in R_VALUES:                       # constant resistance circles
        c, rad = r / (1 + r), 1 / (1 + r)
        ax.plot(c + rad * np.cos(t), rad * np.sin(t), color=color, lw=0.6)
        ax.annotate(f"{r:g}", (c - rad, 0), fontsize=7, color="0.45", xytext=(2, 2), textcoords="offset points")
    for x in X_VALUES:                       # constant reactance arcs, clipped to |Γ| <= 1
        for sx in (x, -x):
            c, rad = (1.0, 1 / sx), 1 / abs(sx)
            px, py = c[0] + rad * np.cos(t), c[1] + rad * np.sin(t)
            k = px ** 2 + py ** 2 <= 1.0 + 1e-9
            px, py = np.where(k, px, np.nan), np.where(k, py, np.nan)
            ax.plot(px, py, color=color, lw=0.6)
            g = (1j * sx - 1) / (1j * sx + 1)          # where the arc meets the unit circle
            ax.annotate(f"{'+' if sx > 0 else '-'}j{x:g}", (g.real, g.imag), fontsize=7, color="0.45",
                        xytext=(3 * np.sign(g.real or 1), 3 * np.sign(g.imag)), textcoords="offset points",
                        ha="left" if g.real >= 0 else "right")
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.08, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")

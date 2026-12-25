"""One fixed colour per S-parameter, the same in every plot (spec §10): S11 is blue and S21 orange, whatever else is shown.

Never colour a trace by its position in the list of visible traces: hiding one would recolour the others.
"""
from __future__ import annotations

# Index 0, 1, 2 ... = S11, S21, S31 ...; the other traces take the colours from the end (S22 = last, S12 = the one before)
LIGHT = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#17a2b8", "#8c564b", "#7f7f7f", "#8a8b1c", "#3949ab", "#e377c2",
         "#7fb3dc", "#e8b07a", "#8fcf8f", "#e79a9a", "#7fd0dc", "#c2a29b", "#5d7a3a", "#a0205c", "#b8960c", "#8e44c4")
DARK = ("#2f8df0", "#e8651f", "#00aa86", "#ff5a5a", "#35c4dc", "#c98a62", "#9aa4ad", "#9fb35a", "#7480f0", "#f28cc0",
        "#a8cdf8", "#f5b893", "#8fe0cc", "#ffb0b0", "#a5e6f0", "#e0c2ae", "#7fae4e", "#d0508a", "#e0b400", "#b07cf0")
_palette = LIGHT


def use_dark() -> None:
    """Colours for a dark background from now on (GUI process)."""
    global _palette
    _palette = DARK


def trace_index(i: int, j: int) -> int:
    """Palette index of S(i+1)(j+1); depends on the trace only, not on the number of ports or visible traces.
    All traces of a network with up to 4 ports are distinct, and so are the default traces (S_i1, S22) up to 18 ports."""
    n = len(LIGHT)
    if j == 0:
        return i % n
    if i == j == 1:
        return n - 1
    m = max(i, j)                                       # shells: S12 | S32 S23 S33 S13 | S42 ...
    rank = m * (m - 1) + (i if j == m else m + j) if m > 1 else 1
    return (n - 1 - rank) % n


def trace_color(i: int, j: int) -> str:
    """Colour of S(i+1)(j+1) (zero-based indices as in Network.s)."""
    return _palette[trace_index(i, j)]

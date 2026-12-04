"""Filter wizard helpers shared by `gem filter` and the GUI wizard: substrate input,
responses (lumped / ideal / GEM circuit model), element table, response figure."""
from __future__ import annotations

import math
import warnings
from pathlib import Path

import numpy as np

from ..build import SUBSTRATE_TYPES, build_substrate
from ..design import Substrate
from ..elements import REGISTRY, ParamError
from ..units import parse_value_string
from .filter import FilterDesign, edges_3db

DEFAULT_SUB = "Er=4.4, H=1.6mm, T=35um, TanD=0.02"


def substrate_from_text(text: str, sub_type: str = "MSUB", base_dir: Path | None = None) -> Substrate:
    """'Er=4.4, H=1.6mm, ...' -> Substrate (same parsing and checks as a schematic symbol)."""
    sub_type = sub_type.upper()
    if sub_type not in SUBSTRATE_TYPES:
        raise ValueError(f"substrate type must be one of {', '.join(SUBSTRATE_TYPES)}")
    try:
        params = REGISTRY[sub_type].resolve_params(parse_value_string(text))
    except (ParamError, ValueError) as e:
        raise ValueError(f"substrate: {e}") from None
    return build_substrate("SUB1", sub_type, params, base_dir)


def substrate_from_schematic(path: Path, ref: str | None = None) -> Substrate:
    """The (first, or named) substrate of a GEM schematic."""
    from ..kicad import load_schematic
    design, _ = load_schematic(Path(path))
    if not design.substrates:
        raise ValueError(f"{path}: no substrate symbol (MSUB/MSUBW)")
    key = ref or sorted(design.substrates)[0]
    if key not in design.substrates:
        raise ValueError(f"{path}: no substrate '{key}' (have {', '.join(design.substrates)})")
    sub = design.substrates[key]
    sub.name = "SUB1"
    return sub


class _NoLoss:
    """Wideband dielectric with its Er(f) kept and TanD(f) = 0."""

    def __init__(self, d):
        self._d = d

    def er(self, f):
        return self._d.er(f)

    def tand(self, f):
        return np.zeros(np.shape(f))

    def __getattr__(self, k):
        return getattr(self._d, k)


def lossless(sub: Substrate) -> Substrate:
    """Copy without dielectric and (practically) conductor loss, for analysis. A wideband
    substrate keeps its Er(f) (rebuilding it with TanD=0 would also remove the dispersion);
    the symbol parameters say TanD=0, Cond=1e12."""
    from dataclasses import replace
    params = dict(sub.params)
    if params:
        params.update(TanD=0.0, Cond=1e12)
        params.pop("TanD2", None)
    dielectric = _NoLoss(sub.dielectric) if sub.dielectric is not None else None
    return replace(sub, tand=0.0, cond=1e12, params=params, dielectric=dielectric)


def gem_response(d: FilterDesign, start: float, stop: float, step: float, model: str = "hammerstad"):
    """(f, S11, S21, diagnostics) of the generated chain with GEM's circuit models (with losses)."""
    from ..circuit.engine import simulate
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        design, diags = d.gem_design("filter", start, stop, step)
        if any(x.level == "error" for x in diags):
            return None, None, None, diags
        net, sd = simulate(design, model=model)
    if net is None:
        return None, None, None, diags + sd
    return net.f, net.s[:, 0, 0], net.s[:, 1, 0], diags + sd


def table_text(d: FilterDesign) -> str:
    """Element table (mm) as plain text."""
    rows = [("Ref", "Prototype / role", "Electrical", "W [mm]", "L [mm]", "S [mm]")]
    for r in d.rows:
        rows.append((r.ref, r.role, r.electrical, *("" if v is None else f"{v * 1e3:.3f}" for v in (r.w, r.l, r.s))))
    widths = [max(len(str(row[i])) for row in rows) for i in range(6)]
    lines = ["  ".join(str(c).ljust(w) for c, w in zip(row, widths)).rstrip() for row in rows]
    lines.insert(1, "  ".join("-" * w for w in widths))
    g = ", ".join(f"{v:.4f}" for v in d.g[1:])
    return f"g = {g}\n\n" + "\n".join(lines)


def summary(d: FilterDesign, f: np.ndarray, s21: np.ndarray, label: str) -> str:
    il = -20 * math.log10(max(np.max(np.abs(s21)), 1e-12))
    rel = il > 0.1                        # lossy: edges 3 dB below the peak
    e = edges_3db(f, s21, relative=rel)
    where = "-3 dB" + (" (rel. to peak)" if rel else "")
    return f"{label}: {where} at {', '.join(f'{x / 1e9:.4g}' for x in e) or '-'} GHz, min. insertion loss {il:.2f} dB"


CURVE_STYLE = {"lumped": dict(color="0.45", ls="--", lw=1.2), "ideal": dict(color="#1f77b4", lw=1.3),
               "GEM": dict(color="#d62728", lw=1.6)}


MASK_STYLE = {("S21", "max"): "#c62828", ("S21", "min"): "#2e7d32", ("S11", "max"): "#6a1b9a",
              ("S11", "min"): "#6a1b9a"}


def draw_mask(ax, mask, f_unit: float, ymin: float) -> None:
    """Limit lines of a mask, the forbidden side of |S21| limits shaded, the margin dotted (§14.8)."""
    seen = set()
    for lim in mask.limits:
        col = MASK_STYLE[(lim.param, lim.kind)]
        x = [lim.f1 / f_unit, lim.f2 / f_unit]
        key = (lim.param, lim.kind)
        ax.plot(x, [lim.level] * 2, color=col, lw=2.2, ls="-" if lim.param == "S21" else "--",
                solid_capstyle="butt",
                label=None if key in seen else f"mask {lim.param} {'≥' if lim.kind == 'min' else '≤'}")
        seen.add(key)
        if lim.param == "S21":
            far = 2.0 if lim.kind == "max" else ymin
            ax.fill_between(x, [lim.level] * 2, [far] * 2, color="#d32f2f", alpha=0.07, lw=0)
        if mask.margin > 0:
            m = lim.level + mask.margin if lim.kind == "min" else lim.level - mask.margin
            ax.plot(x, [m] * 2, color=col, lw=0.9, ls=":")


def draw(fig, d: FilterDesign | None, curves: dict[str, tuple], f_unit: float = 1e9, ymin: float = -60.0,
         show_s11: bool = True, delay: bool = False, mask=None) -> None:
    """|S21| (and |S11|) in dB of the given curves {label: (f, s11, s21)} on a matplotlib Figure;
    with `mask` (gem.synth.mask.Mask) its limit lines too. d=None: mask only."""
    fig.clear()
    ax = fig.add_subplot(111)
    if mask is not None and not delay:
        ymin = min(ymin, min(lim.level for lim in mask.limits) - 15)
    for label, (f, s11, s21) in curves.items():
        if f is None:
            continue
        st = CURVE_STYLE.get(label, {})
        x = np.asarray(f) / f_unit
        if delay:
            ph = np.unwrap(np.angle(s21))
            gd = -np.gradient(ph, 2 * np.pi * np.asarray(f)) * 1e9
            ax.plot(x, gd, label=f"{label} group delay", **st)
            continue
        ax.plot(x, 20 * np.log10(np.abs(s21) + 1e-15), label=f"{label} |S21|", **st)
        if show_s11:
            ax.plot(x, 20 * np.log10(np.abs(s11) + 1e-15), label=f"{label} |S11|", alpha=0.55,
                    **{**st, "lw": 1.0, "ls": ":"})
    if mask is not None and not delay:
        draw_mask(ax, mask, f_unit, ymin)
        ax.set_xlim(0, max([mask.f_max * 1.05] + [np.max(c[0]) for c in curves.values() if c[0] is not None])
                    / f_unit)
    if d is not None:
        sp = d.spec
        for fe in ((sp.fc,) if sp.response in ("lowpass", "highpass") else (sp.f1, sp.f2)):
            ax.axvline(fe / f_unit, color="0.6", lw=0.8, ls="-.")
        ax.set_title(d.title, fontsize=10)
    elif mask is not None:
        ax.set_title(f"Limit mask (margin {mask.margin:g} dB)", fontsize=10)
    ax.set_xlabel(f"Frequency [{ {1e9: 'GHz', 1e6: 'MHz'}.get(f_unit, 'Hz') }]")
    if delay:
        ax.set_ylabel("Group delay [ns]")
    else:
        ax.set_ylabel("dB")
        ax.set_ylim(ymin, 2)
    ax.grid(True, alpha=0.4)
    resp = d.spec.response if d is not None else "bandpass"
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=7, loc="lower left" if resp in ("lowpass", "bandstop") else "lower right")
    fig.tight_layout()

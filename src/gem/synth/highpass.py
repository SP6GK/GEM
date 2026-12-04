"""Highpass implementation: quarter-wave shorted stubs (spec §14.5)."""
from __future__ import annotations

from ..units import Kind
from .bandpass import STUB_OPTIONS, stub_filter
from .filter import Builder, Implementation, Option, register


@register
class ShortedStubs(Implementation):
    response, key = "highpass", "stubs"
    title = "λ/4 shorted stubs"
    doc = ("Wideband stub filter (Matthaei / Hong 5.2.2): shorted stubs λ/4 at F0 joined by λ/4 lines. "
           "The passband runs from fc to 2·F0 - fc (the response repeats around 2·F0, 4·F0, ...); "
           "F0 defaults to 2·fc (passband fc - 3·fc).")
    options = (Option("F0", Kind.FREQ, None, "frequency where the stubs are λ/4 (default 2·fc)"),) + STUB_OPTIONS
    min_order = 3

    def mask_options(self, pass_lo, pass_hi):
        # upper passband edge 2*F0 - fc 15 % above the mask's highest passband frequency
        return {"F0": (pass_lo + 1.15 * pass_hi) / 2}

    def plot_stop(self, spec):
        return 2.2 * (spec.options.get("F0") or 2 * spec.fc)

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0 = opt["F0"] or 2 * spec.fc
        if f0 <= spec.fc:
            from .mstrip import SynthError
            raise SynthError(f"F0={f0 / 1e9:g} GHz must be above fc")
        b.f = f0
        b.w0 = b.w0          # feed width at fc is fine (dispersion over fc..F0 is small)
        stub_filter(b, spec, g, sub, opt, f0, 2 * (1 - spec.fc / f0), "short")

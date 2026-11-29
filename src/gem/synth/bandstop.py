"""Bandstop implementation: quarter-wave open stubs (spec §14.5)."""
from __future__ import annotations

import math

from . import ideal as idl
from . import mstrip as ms
from .chain import Part
from .filter import SIDES, Builder, Implementation, deg, register

HALF_PI = math.pi / 2


@register
class OpenStubs(Implementation):
    response, key = "bandstop", "stubs"
    title = "λ/4 open stubs"
    doc = ("Shunt open stubs λ/4 at f0 joined by λ/4 lines of Z0 (inverters K = Z0): stub impedance "
           "Z = 4·Z0/(π·g·FBW) (Pozar 8.5; slope-parameter design, best for moderate bandwidths). "
           "Each stub length is solved so that the MTEE junction model + stub (open end included) give "
           "the ideal stub susceptance at the band edge f1; lines are shortened by the MTEE reference "
           "planes (Hammerstad tee model).")
    options = (SIDES,)
    ladder = True

    def synthesize(self, spec, g, sub, opt, b: Builder):
        f0, z0, n = spec.f0, spec.z0, spec.order
        zs = [4 * z0 / (math.pi * g[k] * spec.fbw) for k in range(1, n + 1)]
        ws = [ms.width(z, sub, f0) for z in zs]
        arms = [ms.tee_arms(b.w0, b.w0, w, sub, f0) for w in ws]
        b.feed()
        flip = 0
        for k in range(n):
            bst = ms.beta(ws[k], sub, f0)
            l0 = HALF_PI / bst - arms[k][2] - ms.open_end_dl(ws[k], sub, f0)
            # match the stub + MTEE susceptance at the band edge f1 (finite there; a pole at f0)
            f1 = spec.f1
            b1 = math.tan(HALF_PI * f1 / f0) / zs[k]
            length = ms.solve_stub(ms.open_stub_y(ws[k], sub, f1), b.w0, b.w0, ws[k], sub, f1, b1, l0,
                                   f"stub {k + 1}: ", 0.7 * l0, 1.3 * l0) if l0 > 0 else l0
            stub = [Part("MLIN", {"W": ws[k], "L": b.phys_length(length, f"stub {k + 1}")}),
                    Part("MOPEN", {"W": ws[k]}, pin_out=None)]
            b.parts.append(Part("MTEE", {"W1": b.w0, "W2": b.w0, "W3": ws[k], "Flip": flip}, hang={"3": stub}))
            b.ideal.append(idl.open_stub(zs[k], HALF_PI, f0))
            b.row(stub[0], f"stub {k + 1}, g={g[k + 1]:.4f}", f"Z={zs[k]:.2f} Ω, 90° open")
            if opt["Sides"] == "alternate":
                flip = 1 - flip
            if k < n - 1:
                length = HALF_PI / ms.beta(b.w0, sub, f0) - arms[k][1] - arms[k + 1][0]
                p = Part("MLIN", {"W": b.w0, "L": b.phys_length(length, f"line {k + 1}-{k + 2}")})
                b.parts.append(p)
                b.ideal.append(idl.tline(z0, HALF_PI, f0))
                b.row(p, f"line {k + 1}-{k + 2}", f"Z={z0:g} Ω, {deg(HALF_PI)}")
        b.feed()

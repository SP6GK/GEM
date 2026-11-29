"""Lowpass implementations: stepped impedance, open stubs, radial stubs (spec §14.5)."""
from __future__ import annotations

import math

import numpy as np

from ..units import Kind
from . import ideal as idl
from . import mstrip as ms
from .chain import Part
from .filter import FIRST, SIDES, Builder, Implementation, Option, deg, element_types, opt_z, register


def _series_theta(x: float, zh: float, what: str) -> float:
    """Electrical length of a high-Z line whose series reactance is x (Zh sin(theta) = x)."""
    if x >= zh:
        raise ms.SynthError(f"{what}: series reactance {x:.1f} Ω needs Zh > {x:.1f} Ω (increase Zh)")
    return math.asin(x / zh)


@register
class SteppedImpedance(Implementation):
    response, key = "lowpass", "stepped"
    title = "Stepped impedance (hi-lo)"
    doc = ("Alternating high-Z (series L) and low-Z (shunt C) sections, MSTEP at every width change. "
           "Lengths from Zh sin(bl) = wL and sin(bl)/Zl = wC including the parasitic C/L of the "
           "neighbouring sections and the MSTEP capacitance/inductance (Hong & Lancaster 5.1.2).")
    options = (opt_z("Zh", 120.0, "high impedance (series L)"), opt_z("Zl", 20.0, "low impedance (shunt C)"),
               FIRST)
    ladder = True

    def synthesize(self, spec, g, sub, opt, b: Builder):
        fc, z0, n = spec.fc, spec.z0, spec.order
        wc = 2 * math.pi * fc
        zh, zl = opt["Zh"], opt["Zl"]
        if not zl < z0 < zh:
            raise ms.SynthError(f"needs Zl < Z0 < Zh (got Zl={zl:g}, Zh={zh:g} Ω)")
        types = element_types(n, opt["First"])
        wh, wl = ms.width(zh, sub, fc), ms.width(zl, sub, fc)
        widths = [wl if t == "C" else wh for t in types]
        zs = [zl if t == "C" else zh for t in types]
        target = [g[k + 1] * z0 if t == "L" else g[k + 1] / z0 for k, t in enumerate(types)]

        def solve(steps: bool) -> list[float]:
            jw = [b.w0] + widths + [b.w0]
            st = [ms.step_lc(jw[k], jw[k + 1], sub, fc) if steps else (0.0, 0.0, 0.0) for k in range(n + 1)]
            th = [math.asin(min(0.9, t / zh if ty == "L" else t * zl)) for t, ty in zip(target, types)]
            for _ in range(60):
                new = []
                for k, ty in enumerate(types):
                    nb = [j for j in (k - 1, k + 1) if 0 <= j < n]
                    if ty == "L":
                        par = sum(zl * math.tan(th[j] / 2) for j in nb if types[j] == "C")
                        par += wc * (st[k][0] + st[k][2] + st[k + 1][0] + st[k + 1][2])
                        new.append(_series_theta(target[k] - par, zh, f"element {k + 1} (L)"))
                    else:
                        par = sum(math.tan(th[j] / 2) / zh for j in nb if types[j] == "L")
                        par += wc * (st[k][1] + st[k + 1][1])
                        x = (target[k] - par) * zl
                        if not 0 < x < 1:
                            raise ms.SynthError(f"element {k + 1} (C): susceptance not realisable with "
                                                f"Zl={zl:g} Ω (lower Zl)")
                        new.append(math.asin(x))
                if max(abs(a - c) for a, c in zip(new, th)) < 1e-10:
                    return new
                th = new
            return th

        th_ideal, th_phys = solve(False), solve(True)
        b.feed()
        b.step(b.w0, widths[0])
        for k, ty in enumerate(types):
            b.ideal.append(idl.tline(zs[k], th_ideal[k], fc))
            length = b.phys_length(th_phys[k] / ms.beta(widths[k], sub, fc), f"element {k + 1}")
            p = Part("MLIN", {"W": widths[k], "L": length})
            b.parts.append(p)
            b.row(p, f"{ty}{k + 1} = {g[k + 1]:.4f} ({'series L' if ty == 'L' else 'shunt C'})",
                  f"Z={zs[k]:g} Ω, θ={deg(th_ideal[k])} (with steps {deg(th_phys[k])})")
            if th_ideal[k] > math.pi / 4:
                b.note(f"element {k + 1}: θ={deg(th_ideal[k])} > 45°, the lumped approximation degrades "
                       f"(raise Zh / lower Zl)")
            b.step(widths[k], widths[k + 1] if k + 1 < n else b.w0)
        b.feed()


class _ShuntLowpass(Implementation):
    """Series high-Z lines (L) and shunt elements (C) on tees."""
    response = "lowpass"
    ladder = True

    def branch_width(self, spec, sub, opt) -> float:
        raise NotImplementedError

    def shunt(self, spec, sub, opt, b: Builder, bk: float, tee: tuple, flip: int, idx: int):
        """bk: susceptance needed at the junction, tee: (main width left, right, branch arm l2).
        The stub length is solved so that MTEE + stub give bk at fc (mstrip.solve_stub).
        -> (branch width, stub parts, ideal block, row text, flip)."""
        raise NotImplementedError

    def synthesize(self, spec, g, sub, opt, b: Builder):
        fc, z0, n = spec.fc, spec.z0, spec.order
        zh = opt["Zh"]
        if zh <= z0:
            raise ms.SynthError(f"needs Zh > Z0 (got {zh:g} Ω)")
        types = element_types(n, opt["First"])
        wh = ms.width(zh, sub, fc)
        th_l = {k: _series_theta(g[k + 1] * z0, zh, f"element {k + 1} (L)") for k, t in enumerate(types)
                if t == "L"}
        # shunt susceptance still needed after the series lines' own end capacitance tan(theta/2)/Zh
        b_need = {}
        for k, t in enumerate(types):
            if t == "C":
                par = sum(math.tan(th_l[j] / 2) / zh for j in (k - 1, k + 1) if j in th_l)
                b_need[k] = g[k + 1] / z0 - par
                if b_need[k] <= 0:
                    raise ms.SynthError(f"element {k + 1} (C): the neighbouring lines already exceed the "
                                        f"capacitance (raise Zh)")
        # build: tees carry the stubs. The MTEE model places its reference planes la/lb along the
        # main line and l2 into the branch; series lines and stubs are shortened by them
        b.feed()
        stubs, arms, flip = {}, {}, 0
        for k, t in enumerate(types):
            if t == "C":
                left = b.w0 if k == 0 else wh
                right = b.w0 if k == n - 1 else wh
                w3 = self.branch_width(spec, sub, opt)
                arms[k] = ms.tee_arms(left, right, w3, sub, fc)
                stubs[k] = self.shunt(spec, sub, opt, b, b_need[k], (left, right, arms[k][2]), flip, k)
                if opt["Sides"] == "alternate":
                    flip = 1 - flip
        if types[0] == "L":
            b.step(b.w0, wh)
        for k, t in enumerate(types):
            if t == "L":
                l_ = th_l[k] / ms.beta(wh, sub, fc)
                if k - 1 in arms:
                    l_ -= arms[k - 1][1]
                if k + 1 in arms:
                    l_ -= arms[k + 1][0]
                p = Part("MLIN", {"W": wh, "L": b.phys_length(l_, f"element {k + 1}")})
                b.parts.append(p)
                b.ideal.append(idl.tline(zh, th_l[k], fc))
                b.row(p, f"L{k + 1} = {g[k + 1]:.4f} (series)", f"Z={zh:g} Ω, θ={deg(th_l[k])}")
            else:
                w3, stub_parts, blk, text, fl = stubs[k]
                left = b.w0 if k == 0 else wh
                right = b.w0 if k == n - 1 else wh
                te = Part("MTEE", {"W1": left, "W2": right, "W3": w3, "Flip": fl},
                          hang={"3": stub_parts})
                b.parts.append(te)
                b.ideal.append(blk)
                b.row(stub_parts[0], f"C{k + 1} = {g[k + 1]:.4f} (shunt)", text)
        if types[-1] == "L":
            b.step(wh, b.w0)
        b.feed()


@register
class OpenStubs(_ShuntLowpass):
    key = "stubs"
    title = "Open stubs (quasi-lumped)"
    doc = ("High-Z series lines (Zh sin(bl) = wL) and shunt open stubs of impedance Zs on MTEEs "
           "(tan(bl)/Zs = wC minus the lines' end capacitance). Stub length measured from the main "
           "line centre: its length is solved so that the MTEE junction model plus the stub (with its "
           "open end) give that susceptance at fc; series lines are shortened by the MTEE reference "
           "planes (Hammerstad tee model).")
    options = (opt_z("Zh", 120.0, "series line impedance"), opt_z("Zs", 30.0, "stub impedance"), FIRST, SIDES)

    def branch_width(self, spec, sub, opt):
        return ms.width(opt["Zs"], sub, spec.fc)

    def shunt(self, spec, sub, opt, b, bk, tee, flip, idx):
        fc, zs = spec.fc, opt["Zs"]
        left, right, arm = tee
        ws = ms.width(zs, sub, fc)
        th = math.atan(bk * zs)
        l0 = th / ms.beta(ws, sub, fc) - arm - ms.open_end_dl(ws, sub, fc)
        length = ms.solve_stub(ms.open_stub_y(ws, sub, fc), left, right, ws, sub, fc, bk, max(l0, 0.2 * ws),
                               f"stub {idx + 1}: ") if l0 > 0 else l0
        p = Part("MLIN", {"W": ws, "L": b.phys_length(length, f"stub {idx + 1}")})
        if th > math.pi / 4:
            b.note(f"stub {idx + 1}: θ={deg(th)} > 45° (lower Zs for a more lumped stub)")
        return ws, [p, Part("MOPEN", {"W": ws}, pin_out=None)], idl.open_stub(zs, th, fc), \
            f"Zs={zs:g} Ω, θ={deg(th)}", flip


@register
class RadialStubs(_ShuntLowpass):
    key = "radial"
    title = "Radial stubs"
    doc = ("High-Z series lines and shunt radial stubs (MRSTUB, March model) on MTEEs. Each stub's "
           "radius is solved so that its susceptance at fc, seen through the tee branch arm, equals wC "
           "minus the lines' end capacitance. The stubs resonate above fc and add transmission zeros.")
    options = (opt_z("Zh", 120.0, "series line impedance"),
               Option("Angle", Kind.ANGLE, 60.0, "stub sector angle [deg]"),
               Option("Wi", Kind.LENGTH, None, "stub feed width (default: series line width)"), FIRST, SIDES)

    def branch_width(self, spec, sub, opt):
        return opt["Wi"] or ms.width(opt["Zh"], sub, spec.fc)

    def shunt(self, spec, sub, opt, b, bk, tee, flip, idx):
        fc = spec.fc
        left, right, arm = tee
        wi = self.branch_width(spec, sub, opt)
        angle = opt["Angle"]
        l0 = ms.radial_length(bk, wi, angle, arm, sub, fc, f"stub {idx + 1}: ")
        length = ms.solve_stub(lambda L: complex(ms.radial_y(wi, L, angle, sub, fc)[0]), left, right, wi, sub,
                               fc, bk, l0, f"stub {idx + 1}: ", 0.6 * l0, 1.4 * l0)
        zw, _ = ms.line(wi, sub, fc)
        bw = ms.beta(wi, sub, fc)

        def y(f, length=length):
            ys = ms.radial_y(wi, length, angle, sub, f)
            t = np.tan(bw * arm * np.asarray(f) / fc)
            return (ys + 1j * t / zw) / (1 + 1j * zw * ys * t)
        p = Part("MRSTUB", {"Wi": wi, "L": length, "Angle": angle}, pin_out=None)
        return wi, [p], idl.shunt(y), f"B={bk * 1e3:.2f} mS @ fc, {angle:g}°", flip

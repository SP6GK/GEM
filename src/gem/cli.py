"""Command-line interface (spec §4.4)."""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

from .checks import check_design
from .design import Design
from .diagnostics import Diagnostic, has_errors
from .elements import REGISTRY
from .host import FROZEN
from .units import Kind, fmt


def load_design(path: Path) -> tuple[Design, list[Diagnostic]]:
    if path.suffix == ".kicad_sch":
        from .kicad import load_schematic
        return load_schematic(path)
    if path.name.endswith(".gem.json") or path.suffix == ".json":
        return Design.load_json(path), []
    raise SystemExit(f"gem: unsupported input '{path}' (expected .kicad_sch or .gem.json)")


def output_dir(path: Path, design: Design, out: str | None = None) -> Path:
    d = Path(out) if out else path.parent / f"{design.name}.gem"
    d.mkdir(parents=True, exist_ok=True)
    return d


def overrides_from_args(args) -> list[str]:
    """Shortcut flags -> 'TARGET: Key=value' overrides (gem.options), then --set in order."""
    out = []
    sp = [f"{k}={v}" for k, v in (("Start", getattr(args, "fstart", None)), ("Stop", getattr(args, "fstop", None)),
                                  ("Points", getattr(args, "points", None)), ("Step", getattr(args, "step", None)),
                                  ("Model", getattr(args, "model", None))) if v is not None]
    if sp:
        out.append("SP: " + ", ".join(sp))
    em = [f"{k}={v}" for k, v in (("Metal", getattr(args, "metal", None)), ("MeshRes", getattr(args, "mesh_res", None)),
                                  ("GapCells", getattr(args, "gap_cells", None)), ("ViaCells", getattr(args, "via_cells", None)),
                                  ("Losses", getattr(args, "losses", None)),
                                  ("Excite", getattr(args, "excite", None)), ("EndCrit", getattr(args, "end_crit", None)),
                                  ("Ftand", getattr(args, "ftand", None)),
                                  ("Fields", getattr(args, "fields", None)),
                                  ("Animate", getattr(args, "animate", None)), ("Engine", getattr(args, "engine", None))) if v is not None]
    if em:
        out.append("EM: " + ", ".join(em))
    return out + list(getattr(args, "set", None) or [])


def format_report(d: Design, diags: list[Diagnostic]) -> str:
    lines = [f"GEM check: {d.source or d.name}", ""]
    lines.append("Substrates:")
    for s in d.substrates.values():
        lines.append(f"  {s.name:6s} Er={s.er:g}  H={fmt(s.h, Kind.LENGTH)}  T={fmt(s.t, Kind.LENGTH)}  "
                     f"TanD={s.tand:g}  Cond={fmt(s.cond, Kind.COND)}")
    if not d.substrates:
        lines.append("  (none)")
    sw = d.sweep
    lines.append(f"Sweep: {fmt(sw.start, Kind.FREQ)} … {fmt(sw.stop, Kind.FREQ)}, {sw.points} points, "
                 f"circuit models '{sw.model}'")
    lines.append("Ports:")
    for p in d.ports:
        net = d.nets.get(p.net) if p.net else None
        to = ", ".join(f"{r}.{n}" for r, n in net.nodes if r != p.ref) if net else "-"
        lines.append(f"  {p.ref:6s} Num={p.number}  Z={fmt(p.z0, Kind.RES)}  net {p.net or '-'} → {to}")
    lines.append(f"Elements ({len(d.elements)}):")
    for e in d.elements:
        cls = REGISTRY[e.type]
        ps = []
        for k, v in e.params.items():
            p = cls.param(k)
            ps.append(f"{k}={fmt(v, p.kind) if p else v}")
        pins = " ".join(f"{pin}:{net or '-'}" for pin, net in e.pins.items())
        sub = f" [{e.subst}]" if e.subst else ""
        lines.append(f"  {e.ref:6s} {e.type:7s} {', '.join(ps)}{sub}   pins {pins}")
    lines.append(f"Nets ({len(d.nets)}):")
    for n in d.nets.values():
        tag = " (ground)" if n.is_ground else ""
        lines.append(f"  {n.name}{tag}: " + ", ".join(f"{r}.{p}" for r, p in n.nodes))
    ne = sum(x.level == "error" for x in diags)
    nw = sum(x.level == "warning" for x in diags)
    lines += ["", f"Diagnostics: {ne} error(s), {nw} warning(s)"]
    lines += [f"  {x}" for x in diags]
    return "\n".join(lines)


def cmd_check(args) -> int:
    path = Path(args.input)
    design, diags = _load_checked(path, args)
    report = format_report(design, diags)
    print(report)
    out = output_dir(path, design, getattr(args, "out", None))
    (out / "check.txt").write_text(report + "\n")
    design.save_json(out / "design.gem.json")
    return 1 if has_errors(diags) else 0


def _load_checked(path: Path, args=None):
    from .options import apply_overrides
    design, diags = load_design(path)
    ov = overrides_from_args(args) if args is not None else []
    if ov:
        diags = diags + apply_overrides(design, ov, path.parent)
    diags = diags + check_design(design)
    return design, diags


def cmd_layout(args) -> int:
    from .layout.placer import place
    from .layout.preview import render
    path = Path(args.input)
    design, diags = _load_checked(path, args)
    errors = [d for d in diags if d.level == "error"]
    if errors:
        print("\n".join(str(d) for d in errors))
        print("gem: fix the errors above before generating a layout")
        return 1
    layout, ldiags = place(design)
    diags = [d for d in diags if d.level == "warning" and not d.message.startswith("EM:")] + ldiags
    for d in diags:
        print(d)
    if layout is None:
        return 1
    x0, y0, x1, y1 = layout.bbox
    print(f"layout {design.name}: {len(layout.elements)} elements, {len(layout.ports)} ports, "
          f"bbox {(x1 - x0) * 1e3:.3f} x {(y1 - y0) * 1e3:.3f} mm")
    for p in layout.ports:
        if p.frame.kind == "gap":
            print(f"  P{p.number}: ({p.frame.x * 1e3:.3f}, {p.frame.y * 1e3:.3f}) mm, balanced gap feed "
                  f"{p.frame.gap * 1e3:g} mm along {math.degrees(p.frame.axis):.1f} deg")
        else:
            print(f"  P{p.number}: ({p.frame.x * 1e3:.3f}, {p.frame.y * 1e3:.3f}) mm, "
                  f"facing {math.degrees(p.frame.heading):.1f} deg")
    out = output_dir(path, design, getattr(args, "out", None))
    from .layout.export import write_gds
    gds = write_gds(layout, out / "layout.gds")
    print(f"wrote {gds}" if gds else "note: install 'gdstk' for GDS export")
    if not args.no_footprint:
        from .layout.kicad_fp import FootprintOptions, export_kicad
        from .units import Kind, to_si
        fo = FootprintOptions(name=args.fp_name, lib=args.fp_lib, mask_open=args.mask == "open")
        if args.port_pad:
            fo.port_pad_length = float(to_si(args.port_pad, Kind.LENGTH))
        res = export_kicad(layout, design, out / "kicad", fo)
        ties = "; ".join("{" + ", ".join(g) + "}" for g in res.net_ties)
        print(f"wrote {res.footprint}\nwrote {res.symbol}" + (f"\nwrote {res.parts_csv}" if res.parts_csv else ""))
        print(f"  pads: {', '.join(sorted({p.number for p in res.pads}, key=lambda s: (not s.isdigit(), s.zfill(4))))}; "
              f"net-tie groups: {ties or 'none'}")
        for n in res.notes:
            print(f"  note: {n}")
    for f in render(layout, diags, out, show=not args.no_show):
        print(f"wrote {f}")
    return 0


def _run_circuit(design, path, out, model=None):
    import warnings
    from .circuit.engine import simulate
    from .results import write_touchstone
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")          # scikit-rf deprecation / validity chatter
        net, sdiags = simulate(design, path.parent, model=model)
    for d in sdiags:
        print(d)
    if net is not None:
        ts = write_touchstone(net, out / "circuit")
        print(f"circuit ({model or design.sweep.model}): {net.nports}-port, {len(net.f)} points, "
              f"{net.f[0] / 1e6:g}-{net.f[-1] / 1e6:g} MHz -> {ts}")
    return net


def _run_em(design, diags, path, out, args):
    """Layout preview -> mesh -> confirmation -> openEMS (spec §7.1, §8)."""
    from .em.openems import plan, simulate
    from .em.preview import render_mesh
    from .layout.placer import place
    from .layout.preview import render
    from .results import write_touchstone
    em_errors = [d for d in diags if d.message.startswith("EM:") and d.level != "warning"
                 and "circuit-only" in d.message]
    if em_errors:
        print(em_errors[0])
        return None
    layout, ldiags = place(design)
    for d in ldiags:
        print(d)
    if layout is None:
        return None
    pl, pdiags = plan(design, layout, fast=args.fast)
    for d in pdiags:
        print(d)
    if pl is None:
        return None
    show = not args.no_show
    lay_png = render(layout, ldiags, out, show=show)[0]
    mesh_png = render_mesh(layout, pl, out, show=show and args.show_mesh)
    print(f"layout preview: {lay_png}\nmesh preview:   {mesh_png}")
    nz = len(pl.lines["z"]) - 1
    print(f"EM mesh: {len(pl.lines['x']) - 1} x {len(pl.lines['y']) - 1} x {nz} = {pl.cells / 1e6:.3f} Mcells, "
          f"edge {pl.edge_res:.3g} mm, max cell {pl.max_res:.3g} mm, {len(pl.ports)} port run(s)"
          + (" [fast]" if args.fast else ""))
    for n in pl.notes:
        print(f"note: {n}")
    if getattr(args, "plan_only", False):
        return "planned"
    if not args.yes:
        if not sys.stdin.isatty():
            print("gem: not running EM without confirmation; pass --yes")
            return None
        if input("Run EM simulation? [Y/n] ").strip().lower() not in ("", "y", "yes"):
            return None
    net, ediags = simulate(design, layout, pl, out / "em")
    for d in ediags:
        print(d)
    if net is not None:
        ts = write_touchstone(net, out / "em")
        print(f"EM: {net.nports}-port -> {ts}")
    if pl.field_f:
        from .em.fields import write_pngs
        pngs = write_pngs(out / "em", out / "fields")
        print(f"EM fields: {len(pngs)} plot(s) in {out / 'fields'}")
    if pl.ff_f:                                   # antennas: far field (spec §8.8)
        from .em import farfield as FF
        for ff in FF.load(out / "em").values():
            print(FF.summary_text(ff))
        pngs = FF.write_pngs(out / "em", out / "antenna")
        print(f"EM far field: {len(pngs)} plot(s) in {out / 'antenna'}")
    if pl.field_f and pl.animate:
        from .em.fields import write_animations
        gifs = write_animations(out / "em", out / "fields")
        mb = sum(p.stat().st_size for p in gifs) / 1e6
        print(f"EM fields: {len(gifs)} animation(s), {mb:.1f} MB in {out / 'fields'}")
    return net


def cmd_mesh(args) -> int:
    """Layout + EM mesh previews without running openEMS (used by the GUI)."""
    path = Path(args.input)
    design, diags = _load_checked(path, args)
    errors = [d for d in diags if d.level == "error"]
    if errors:
        print("\n".join(str(d) for d in errors))
        print("gem: fix the errors above before meshing")
        return 1
    out = output_dir(path, design, getattr(args, "out", None))
    args.plan_only, args.show_mesh = True, False
    return 0 if _run_em(design, diags, path, out, args) == "planned" else 1


def cmd_sim(args) -> int:
    path = Path(args.input)
    design, diags = _load_checked(path, args)
    errors = [d for d in diags if d.level == "error"]
    if errors:
        print("\n".join(str(d) for d in errors))
        print("gem: fix the errors above before simulating")
        return 1
    for d in diags:
        if d.level == "warning" and not d.message.startswith("EM:"):
            print(d)
    out = output_dir(path, design, getattr(args, "out", None))
    results = {}
    if not args.em:
        net = _run_circuit(design, path, out)
        if net is None:
            return 1
        results["circuit"] = net
    if args.em or args.both:
        net = _run_em(design, diags, path, out, args)
        if net is None:
            return 1
        results["EM"] = net
    from .results import plot, plot_substrates
    from . import overlay as ovl
    title = f"{design.name} ({' vs '.join(results)})"
    sims, z0 = dict(results), ovl.reference(results)
    try:
        for spec in args.measured or []:
            path_, _, ports = spec.partition("@")
            o = ovl.load(path_, ports, results)
            results[o.name] = net = o.network(z0)
            for label, ref in sims.items():
                d = ovl.difference(net, ref)
                print(f"{o.name} vs {label}: " + ("max |dS| " + ", ".join(f"S{i + 1}{j + 1} {v:.3f}" for (i, j), v in d.items())
                                                  if d else "no common frequencies"))
    except ovl.OverlayError as e:
        print(f"gem: {e}")
        return 1
    try:
        popts = plot_options_from_args(args)
        files = plot(results, out / "plots", title, show=not args.no_show, opts=popts)
    except ValueError as e:
        print(f"gem: {e}")
        return 1
    files += plot_substrates(design, out / "plots")
    for f in files:
        print(f"wrote {f}")
    return 0


def plot_options_from_args(args):
    from .results import PlotOptions
    from .units import Kind, to_si
    kw = {}
    if args.traces:
        import re
        kw["traces"] = [s for s in re.split(r"[,;\s]+", args.traces.strip()) if s]
    if args.plots:
        kw["kinds"] = tuple(k.strip().lower() for k in args.plots.split(",") if k.strip())
    if args.funit:
        kw["f_unit"] = args.funit
    for name in ("fmin", "fmax"):
        v = getattr(args, f"plot_{name}")
        if v is not None:
            kw[name] = float(to_si(v, Kind.FREQ))
    if args.ymin is not None:
        kw["ymin"] = args.ymin
    if args.ymax is not None:
        kw["ymax"] = args.ymax
    kw["unwrap"] = args.unwrap
    return PlotOptions(**kw)


def cmd_gui(args) -> int:
    from .gui.app import run
    return run(args.input)


def cmd_edit(args) -> int:
    from .gui.sch_editor import run
    return run(args.input)


def cmd_list(args) -> int:
    """Element types and their parameters (for users and front ends)."""
    from .units import fmt as _fmt
    names = [n for n in sorted(REGISTRY) if not args.types or n.upper() in [x.upper() for x in args.types]]
    for n in names:
        cls = REGISTRY[n]
        pins = f" pins {','.join(cls.pins)}" if cls.pins else ""
        print(f"{n}: {cls.description} [{cls.category.value}]{pins}")
        for p in cls.params:
            req = "required" if p.required else (f"default {_fmt(p.default, p.kind)}" if p.default is not None else "optional")
            ch = f" one of {'/'.join(p.choices)}" if p.choices else ""
            doc = f" - {p.doc}" if p.doc else ""
            print(f"    {p.name:9s} {p.kind.value:11s} {req}{ch}{doc}")
        if cls.example_value:
            print(f"    e.g. {cls.example_value}")
    return 0


def _freq_arg(text: str | None, what: str) -> float | None:
    from .units import Kind, to_si
    if text is None:
        return None
    try:
        return to_si(text, Kind.FREQ)
    except ValueError as e:
        raise SystemExit(f"gem filter: --{what}: {e}") from None


def cmd_filter(args) -> int:
    """Filter wizard on the command line (spec §14)."""
    from .synth import filter as F
    from .synth import report as R
    from .units import Kind, parse_value_string, to_si
    from .units import fmt as _fmt
    if args.gui:
        from .gui.filter_wizard import run
        return run()
    if args.list:
        for resp in F.RESPONSES:
            for impl in F.implementations(resp):
                print(f"{resp}/{impl.key}: {impl.title}"
                      + (" (Chebyshev: odd orders only)" if impl.ladder else ""))
                for o in impl.options:
                    d = "auto" if o.default is None else _fmt(o.default, o.kind)
                    ch = f" one of {'/'.join(o.choices)}" if o.choices else ""
                    print(f"    {o.name:7s} {o.kind.value:10s} default {d}{ch} - {o.doc}")
        print("approximations: " + ", ".join(F.APPROXIMATIONS))
        return 0
    try:
        if args.sub_from:
            sub = R.substrate_from_schematic(Path(args.sub_from))
        else:
            sub = R.substrate_from_text(args.sub or R.DEFAULT_SUB, args.sub_type)
        opts: dict[str, str] = {}
        for o in args.opt or []:
            opts.update(parse_value_string(o))
        mask = None
        if args.mask or args.mask_file:
            from .synth import mask as M
            text = args.mask or Path(args.mask_file).read_text()
            mask = M.parse_mask(text.replace(";", "\n") if args.mask else text,
                                float(args.margin) if args.margin is not None else M.DEFAULT_MARGIN)
            plan = M.analyse(mask)
            resp = plan.response
        else:
            resp = F.canonical_response(args.type)
        impl_key = args.impl or (None if mask else F.implementations(resp)[0].key)
        impl = F.get(resp, impl_key) if impl_key else None
        bw = args.bw
        f0 = _freq_arg(args.f0, "f0")
        if bw is not None and bw.strip().endswith("%"):
            bw_v = float(bw.strip()[:-1]) / 100 * (f0 or 0)
        else:
            bw_v = _freq_arg(bw, "bw")
        spec = F.FilterSpec(response=resp, impl=impl_key or "", approx=args.approx or "chebyshev", order=args.order,
                            ripple_db=args.ripple, fc=_freq_arg(args.fc, "fc") or 1e9, f0=f0 or 2e9,
                            bw=bw_v or 0.2e9, z0=args.z0,
                            feed=to_si(args.feed, Kind.LENGTH) if args.feed else 5e-3,
                            w_min=to_si(args.wmin, Kind.LENGTH) if args.wmin else 0.1e-3,
                            s_min=to_si(args.smin, Kind.LENGTH) if args.smin else 0.1e-3,
                            options={k: v for k, v in F.parse_options(impl, opts).items() if k in opts}
                            if impl else {})
        if mask is not None:
            res = M.search(mask, sub, spec, impl=impl_key, approx=args.approx,
                           progress=lambda t: print(f"  {t}", file=sys.stderr) if t else None)
            print(M.candidate_table(res))
            usable = [c for c in res.candidates if c.design is not None and c.design.ok]
            if not usable:
                print("gem filter: no filter could be designed for the mask", file=sys.stderr)
                return 1
            k = (args.pick or 1) - 1
            if not 0 <= k < len(usable):
                print(f"gem filter: --pick must be 1..{len(usable)}", file=sys.stderr)
                return 2
            chosen = usable[k]
            print(f"\nchosen: {chosen.label()}\n")
            d = chosen.design
        else:
            d = F.synthesize(spec, sub)
    except (F.FilterError, ValueError, OSError) as e:
        print(f"gem filter: {e}", file=sys.stderr)
        return 2
    print(d.title)
    print(F.band_text(d.spec), "|", F.APPROXIMATIONS[d.spec.approx], f"N={d.spec.order}")
    for x in d.diags:
        print(x)
    if not d.ok:
        return 1
    print()
    print(R.table_text(d))
    stop = _freq_arg(args.stop, "stop")
    if mask is not None and stop is None:
        stop = max(d.plot_stop, mask.f_max * 1.05)
    start, stop, step = F.sweep_for(d, None, stop, None)
    f = np.arange(start, stop + step / 2, step)
    print()
    print(R.summary(d, f, d.lumped(f)[1], "lumped prototype"))
    print(R.summary(d, f, d.ideal_response(f)[1], "ideal TL model  "))
    gf, g11, g21, gd = R.gem_response(d, start, stop, step)
    if gf is not None:
        print(R.summary(d, gf, g21, "GEM circuit     "))
    if args.no_write:
        return 0
    short = {"lowpass": "lpf", "highpass": "hpf", "bandpass": "bpf", "bandstop": "bsf"}[resp]
    name = args.name or f"{short}_{d.spec.impl}_{d.spec.approx}{d.spec.order}"
    folder = Path(args.out or ".") / name
    note = (f"Limit mask (margin {mask.margin:g} dB): " + "; ".join(lim.text() for lim in mask.limits)) \
        if mask is not None else ""
    path = d.write(folder, name, start, stop, step, note=note)
    print(f"wrote {path}")
    if args.plot:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(9, 5.5))
        curves = {"lumped": (f, *d.lumped(f)), "ideal": (f, *d.ideal_response(f))}
        if gf is not None:
            curves["GEM"] = (gf, g11, g21)
        R.draw(fig, d, curves, mask=mask)
        fig.savefig(folder / "wizard_response.png", dpi=120)
        print(f"wrote {folder / 'wizard_response.png'}")
    return 0


def cmd_coupler(args) -> int:
    """Coupler / divider wizard on the command line (spec §15)."""
    from .synth import coupler as C
    from .synth import report as R
    from .units import Kind, parse_value_string, to_si
    if args.gui:
        from .gui.coupler_wizard import run
        return run()
    if args.list:
        for k, title in C.KINDS.items():
            print(f"{k}: {title}")
        print("options (--opt): " + "; ".join(f"{k}: {v}" for k, v in C.OPTIONS.items()))
        return 0
    try:
        if args.sub_from:
            sub = R.substrate_from_schematic(Path(args.sub_from))
        else:
            sub = R.substrate_from_text(args.sub or R.DEFAULT_SUB, args.sub_type)
        opts: dict[str, str] = {}
        for o in args.opt or []:
            opts.update(parse_value_string(o))
        weights = [float(x) for x in args.weights.replace(";", ",").split(",")] if args.weights else None
        n = args.n or (len(weights) if weights else 2)
        kind = C.canonical_kind(args.type)
        coupling = args.coupling if args.coupling is not None else (10.0 if kind == "coupled" else 10 * math.log10(2))
        spec = C.CouplerSpec(kind=kind, f0=_freq_arg(args.f0, "f0") or 2e9, z0=args.z0, n=n,
                             coupling_db=coupling, weights=weights, sections=args.sections,
                             bw=float(args.bw.strip().rstrip("%")) / 100 if args.bw else 0.4,
                             feed=to_si(args.feed, Kind.LENGTH) if args.feed else 5e-3,
                             options=C.parse_options(opts))
        d = C.synthesize(spec, sub)
    except (C.CouplerError, ValueError, OSError) as e:
        print(f"gem coupler: {e}", file=sys.stderr)
        return 2
    print(d.title)
    print(", ".join(f"P{k} {r}" for k, r in sorted(d.ports.items())))
    for x in d.diags:
        print(x)
    if not d.ok:
        return 1
    print()
    print(C.table_text(d))
    start, stop, step = d.sweep(None, _freq_arg(args.stop, "stop"), None)
    f = np.arange(start, stop + step / 2, step)
    print()
    si = d.ideal_response(f)
    print(C.summary(d, f, si, "ideal model "))
    sg = d.gem_response(f)
    print(C.summary(d, f, sg, "GEM circuit "))
    if args.no_write:
        return 0
    name = args.name or C.default_name(d)
    folder = Path(args.out or ".") / name
    path = d.write(folder, name, start, stop, step)
    print(f"wrote {path}")
    if args.plot:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(9, 6.5))
        C.draw(fig, d, {"ideal": (f, si), "GEM": (f, sg)})
        fig.savefig(folder / "wizard_response.png", dpi=120)
        print(f"wrote {folder / 'wizard_response.png'}")
    return 0


def cmd_antenna(args) -> int:
    """Antenna wizard on the command line (spec §16)."""
    import shutil
    import warnings
    from .synth import antenna as A
    from .synth import report as R
    from .units import parse_value_string
    if args.gui:
        from .gui.antenna_wizard import run
        return run()
    if args.list:
        for k, title in A.KINDS.items():
            print(f"{k}: {title}")
            for o, doc in A.OPTIONS[k].items():
                print(f"    --opt {o}=...  {doc}")
        return 0
    try:
        kind = A.canonical_kind(args.type)
        if args.sub_from:
            sub = R.substrate_from_schematic(Path(args.sub_from))
        else:
            sub = R.substrate_from_text(args.sub or R.DEFAULT_SUB, args.sub_type)
        opts: dict[str, str] = {}
        for o in args.opt or []:
            opts.update(parse_value_string(o))
        spec = A.AntennaSpec(kind, _freq_arg(args.f0, "f0") or 2.4e9, args.z0, A.parse_options(kind, opts))
        d = A.synthesize(spec, sub)
    except (A.AntennaError, ValueError, OSError) as e:
        print(f"gem antenna: {e}", file=sys.stderr)
        return 2
    print(d.title)
    print(A.table_text(d))
    start, stop, step = d.sweep(None, _freq_arg(args.stop, "stop"), None)
    f = np.arange(start, stop + step / 2, step)
    s11 = d.circuit_response(f)
    k0, km = int(np.argmin(abs(f - spec.f0))), int(np.argmin(abs(s11)))
    print(f"closed-form circuit model: |S11| {20 * np.log10(abs(s11[k0])):.1f} dB at f0, minimum "
          f"{20 * np.log10(abs(s11[km])):.1f} dB at {f[km] / 1e9:.4f} GHz")
    if args.no_write:
        return 0
    name = args.name or A.default_name(d)
    folder = Path(args.out or ".") / name
    out = folder / f"{name}.gem"
    run_dir = None
    if args.tune_em:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d, net, run_dir = A.em_tune(d, out / "tune", runs=args.runs, fast=args.fast,
                                        progress=lambda m: print(m, flush=True))
        print(A.tuning_text(d))
    path = d.write(folder, name, start, stop, step)
    print(f"wrote {path}")
    if run_dir is not None:                         # the last tuning run is the EM result of this design
        from .em import farfield as FF
        from .results import write_touchstone
        em = out / "em"
        if em.exists():
            shutil.rmtree(em)
        shutil.copytree(run_dir, em)
        print(f"EM result of the last tuning run: {write_touchstone(net, em)}")
        for ff in FF.load(em).values():
            print(FF.summary_text(ff))
        pngs = FF.write_pngs(em, out / "antenna")
        print(f"EM far field: {len(pngs)} plot(s) in {out / 'antenna'}")
    return 0


def cmd_txline(args) -> int:
    """Transmission-line calculator (spec §17)."""
    from .synth import report as R
    from .synth import txcalc as T
    from .units import Kind, to_si
    if args.gui:
        from .gui.txline import run
        return run()
    try:
        if args.sub_from:
            sub = R.substrate_from_schematic(Path(args.sub_from))
        elif args.stackup:
            from .build import build_substrate
            from .elements import REGISTRY
            from .units import parse_value_string
            sub = build_substrate("SUB1", "STACKUP", REGISTRY["STACKUP"].resolve_params(parse_value_string(args.stackup)),
                                  Path.cwd())
        else:
            sub = R.substrate_from_text(args.sub or R.DEFAULT_SUB, args.sub_type)
        f = to_si(args.f, Kind.FREQ)
        layer = sub.stackup.index(args.layer) if getattr(sub, "stackup", None) is not None and args.layer else 1
        w = to_si(args.w, Kind.LENGTH) if args.w else None
        s = to_si(args.s, Kind.LENGTH) if args.s else None
        g = to_si(args.g, Kind.LENGTH) if args.g else None
        line = T.TxLine(args.type, sub, w or 1e-3, s, g, layer)
        if args.z0 is not None:
            solve = "s" if args.type == "cpwg" and w and not s else "w"
            if args.type == "cpwg" and solve == "w" and not s:
                raise T.TxError("CPWG synthesis: give --w (solve S) or --s (solve W)")
            line = T.synthesize(line, args.z0, f, solve)
        elif w is None:
            raise T.TxError("give --z0 (synthesis) or --w (analysis)")
        r = T.analyse(line, f)
        theta = float(args.e) if args.e is not None else None
        length = to_si(args.l, Kind.LENGTH) if args.l else None
        print(T.report(line, r, theta, length))
    except (T.TxError, ValueError) as e:
        print(f"gem txline: {e}", file=sys.stderr)
        return 2
    return 0


def cmd_calc(args) -> int:
    """RF calculator (spec §20.1)."""
    import math
    from .synth import lcsmith as S
    from .synth import rfcalc as R
    from .units import Kind, UnitError, to_si
    if args.what == "gui":
        from .gui.rfcalc import run
        return run()
    if args.what == "smith":
        from .gui.lcsmith import run
        return run()
    db = lambda v: "inf" if v == math.inf else f"{v:.3f}"                                             # noqa: E731
    series = None if args.series == "exact" else args.series
    try:
        need = {"level": 1, "vswr": 1, "rl": 1, "pad": 1, "splitter": 0, "lmatch": 2}[args.what]
        if len(args.values) != need:
            raise R.CalcError(f"'{args.what}' takes {need} value(s)")
        if args.what == "level":
            text, unit = args.values[0].strip(), args.unit
            if unit is None:
                unit = next((u for u in ("dBm", "dBuV", "dBV", "Vrms", "Vpp", "Vp", "Irms", "W") if text.endswith(u)), "dBm")
                text = text.removesuffix(unit)
            for u, v in R.level(R.num(text), unit, args.z0).items():
                print(f"{R.LEVEL_UNITS[u]:8s} " + (f"{round(v, 3) + 0.0:.3f}" if u.startswith("dB") else
                                                   R.eng(v, {"W": "W", "Irms": "A"}.get(u, "V"))))
        elif args.what in ("vswr", "rl"):
            for u, v in R.mismatch(R.num(args.values[0]), "VSWR" if args.what == "vswr" else "RL").items():
                print(f"{R.MATCH_UNITS[u]:22s} {v:.5g}")
        elif args.what == "pad":
            z2 = args.z2 or args.z0
            p = R.pad(args.kind, 0.0 if args.kind == "l" else R.num(args.values[0]), args.z0, z2, series)
            print(f"{R.PAD_KINDS[args.kind]}, {args.z0:g} to {z2:g} ohm: " + ", ".join(f"{k} {R.eng(v, 'Ω')}" for k, v in p.r.items()))
            print(f"attenuation {p.loss_db:.3f} dB, return loss {db(p.rl1_db)} / {db(p.rl2_db)} dB")
        elif args.what == "splitter":
            s = R.splitter(args.n, args.z0, args.kind if args.kind == "delta" else "star", series)
            print(f"{s.count} x {R.eng(s.r, 'Ω')} ({s.kind}), {s.loss_db:.2f} dB to each of {s.n} outputs, return loss {db(s.rl_db)} dB")
        else:
            zs, zl = (R.parse_z(t) for t in args.values)
            f = to_si(args.f, Kind.FREQ)
            for parts in R.l_match(zl, zs.conjugate(), f):
                parts = [R.Part(p.how, p.kind, R.nearest(p.value, series)) for p in parts]
                ld = S.Ladder(zl, zs.conjugate(), f, parts=parts)
                print("from the source: " + (", ".join(f"{S.HOW[p.how]} {R.eng(p.value, 'H' if p.kind == 'L' else 'F')}"
                                                       for p in parts[::-1]) or "already matched")
                      + f"   (|S11| {20 * math.log10(max(abs(ld.mismatch(ld.nodes()[-1])), 1e-5)):.1f} dB, Q {R.l_q(zl, parts, f):.2f})")
    except (R.CalcError, UnitError) as e:
        print(f"gem calc: {e}", file=sys.stderr)
        return 2
    return 0


def cmd_match(args) -> int:
    """Transistor matching networks from a datasheet load-pull table (spec §18)."""
    from .synth import loadpull as L
    from .synth import matching as M
    from .synth import mstrip
    from .synth import report as R
    from .units import Kind, parse_component_value, to_si
    if args.gui:
        from .gui.match_wizard import run
        return run()
    mm = lambda t: float(to_si(t, Kind.LENGTH)) if t else None                      # noqa: E731
    try:
        if not args.table or not args.f:
            raise M.MatchError("give --table FILE and --f (a frequency or a band f1-f2)")
        sub = (R.substrate_from_schematic(Path(args.sub_from)) if args.sub_from
               else R.substrate_from_text(args.sub or R.DEFAULT_SUB, args.sub_type))
        band = [float(to_si(x.strip(), Kind.FREQ)) for x in args.f.split("-")]
        spec = M.MatchSpec(L.parse_table(Path(args.table).read_text()), band[0], band[-1], sections=args.sections,
                           sections_out=args.sections_out,
                           style=args.style, mix=args.mix, z0=args.z0, vias=args.vias, via_d=mm(args.via_d),
                           via_pitch=mm(args.via_pitch), via_rows=args.via_rows,
                           ls=float(to_si(args.ls, Kind.IND)) if args.ls else None, lead_w=mm(args.lead_w), lead_l=mm(args.lead_l),
                           bias=not args.no_bias, bias_w=mm(args.bias_w), bias_end=args.bias_end,
                           bias_runs=args.bias_runs, vdd=args.vdd, pkg=args.pkg,
                           dc_block=None if args.no_dc_block else parse_component_value(args.dc_block, "capacitance"),
                           dc_file=args.dc_file, dc_pkg=args.dc_pkg, dc_esr=args.dc_esr,
                           dc_esl=float(to_si(args.dc_esl, Kind.IND)) if args.dc_esl else 0.0,
                           wmin=mm(args.wmin), wmax=mm(args.wmax))
        sides = M.SIDES if args.side == "both" else (args.side,)
        d = M.design(spec, sub, sides, progress=lambda m: print(m, file=sys.stderr, flush=True))
        print(M.report(d))
        if not args.no_write:
            base = args.name or f"match_{spec.fc / 1e6:.0f}MHz"
            for side, net in d.nets.items():
                name = f"{base}_{side}"
                print(f"wrote {net.write(Path(args.out or '.') / name, name)}")
    except (ValueError, OSError, mstrip.SynthError) as e:
        print(f"gem match: {e}", file=sys.stderr)
        return 2
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gem-rf" if FROZEN else "gem", description="KiCad RF schematic → circuit / openEMS simulation")
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    og = common.add_argument_group("overrides (schematic values stay unchanged; spec §4.4)")
    og.add_argument("--set", action="append", metavar="'TARGET: Key=value, ...'",
                    help="override parameters; TARGET = SP, EM, SUB (only substrate), a substrate or element "
                         "reference, e.g. --set 'SP: Stop=6GHz' --set 'SUB1: Er=4.3' --set 'TL1: L=21mm'; "
                         "'SUB: Type=MSUBW' switches to the wideband dielectric. Repeatable, applied in order")
    og.add_argument("--fstart", help="sweep start (SP Start), e.g. 100MHz")
    og.add_argument("--fstop", help="sweep stop (SP Stop), e.g. 6GHz; keeps the step unless --points/--step")
    og.add_argument("--points", help="sweep points (SP Points)")
    og.add_argument("--step", help="sweep step (SP Step)")
    og.add_argument("--model", choices=("hammerstad", "ideal"), help="circuit model set (SP Model)")
    og.add_argument("--metal", choices=("sheet", "thick"), help="EM copper model (EMSETUP Metal; default sheet)")
    og.add_argument("--engine", choices=("standard", "newcpu", "gpu"),
                    help="openEMS solver engine (EMSETUP Engine): newcpu is the newer, faster CPU engine; gpu needs an "
                         "openEMS GPU plugin and falls back to standard")
    og.add_argument("--mesh-res", help="EM cells per wavelength (EMSETUP MeshRes)")
    og.add_argument("--gap-cells", help="EM cells across narrow gaps (EMSETUP GapCells)")
    og.add_argument("--via-cells", help="EM cells across a via drill (EMSETUP ViaCells)")
    og.add_argument("--losses", choices=("0", "1"), help="EM losses (EMSETUP Losses)")
    og.add_argument("--excite", help="EM excited ports, 'all' or '1,2' (EMSETUP Excite)")
    og.add_argument("--end-crit", help="EM energy end criterion in dB (EMSETUP EndCrit)")
    og.add_argument("--ftand", help="EM TanD frequency for MSUB (EMSETUP Ftand)")
    og.add_argument("--fields", help="EM field dumps for 3D results: 'on' (sweep centre), frequencies '2GHz 2.4GHz' "
                                     "or 'off' (EMSETUP Fields; extra run time and disk)")
    og.add_argument("--animate", action="store_const", const="1",
                    help="also save GIF animations of the instantaneous fields over one RF cycle (EMSETUP Animate; "
                         "larger files, ~0.5-1 MB per plane, driven port and frequency; implies --fields on)")
    og.add_argument("--out", help="output directory (default <name>.gem next to the schematic)")
    c = sub.add_parser("check", help="parse and validate a schematic", parents=[common])
    c.add_argument("input")
    c.set_defaults(func=cmd_check)
    lay = sub.add_parser("layout", help="generate and preview the layout", parents=[common])
    lay.add_argument("input")
    lay.add_argument("--no-show", action="store_true", help="do not open a window (PNG/SVG still written)")
    fg = lay.add_argument_group("KiCad footprint export (<out>/kicad/: <lib>.pretty/<name>.kicad_mod, <lib>.kicad_sym)")
    fg.add_argument("--no-footprint", action="store_true", help="do not write the KiCad footprint/symbol")
    fg.add_argument("--fp-name", help="footprint and symbol name (default: schematic name)")
    fg.add_argument("--fp-lib", help="library nickname used in the symbol's Footprint field (default: the name)")
    fg.add_argument("--port-pad", help="length of the port pads along the line (default 0.5mm, max the line width)")
    fg.add_argument("--mask", choices=("open", "covered"), default="open",
                    help="solder mask over the RF copper: open = exposed copper (default, as simulated)")
    lay.set_defaults(func=cmd_layout)
    sm = sub.add_parser("sim", help="simulate (circuit by default)", parents=[common])
    sm.add_argument("input")
    mode = sm.add_mutually_exclusive_group()
    mode.add_argument("--circuit", action="store_true", help="circuit simulation (default)")
    mode.add_argument("--em", action="store_true", help="openEMS simulation")
    mode.add_argument("--both", action="store_true", help="circuit and EM, overlaid")
    sm.add_argument("--no-show", action="store_true", help="do not open windows (PNG files still written)")
    sm.add_argument("--yes", action="store_true", help="run EM without asking for confirmation")
    sm.add_argument("--fast", action="store_true", help="EM smoke mode: coarse mesh, -20 dB end criterion (antennas -30 dB)")
    sm.add_argument("--show-mesh", action="store_true", help="also show the EM mesh preview window")
    pg = sm.add_argument_group("plots")
    pg.add_argument("--measured", action="append", metavar="FILE[@PORTS]",
                    help="overlay a Touchstone file, e.g. board.s2p or board.s2p@2,1 (port order); repeatable")
    pg.add_argument("--traces", help="S-parameters to plot, e.g. 'S11,S21,S32' or 'all' (default S_i1 and S22)")
    pg.add_argument("--plots", help="plot kinds: db,phase,smith,gd (default db,phase,smith)")
    pg.add_argument("--funit", choices=("auto", "MHz", "GHz"), help="frequency axis unit")
    pg.add_argument("--plot-fmin", help="frequency axis start, e.g. 1GHz")
    pg.add_argument("--plot-fmax", help="frequency axis end")
    pg.add_argument("--ymin", type=float, help="dB axis bottom (default -60)")
    pg.add_argument("--ymax", type=float, help="dB axis top")
    pg.add_argument("--unwrap", action="store_true", help="unwrapped phase")
    sm.set_defaults(func=cmd_sim)
    me = sub.add_parser("mesh", help="layout and EM mesh previews only (no openEMS run)", parents=[common])
    me.add_argument("input")
    me.add_argument("--no-show", action="store_true", help="do not open windows (PNG files still written)")
    me.add_argument("--fast", action="store_true", help="coarse smoke-mode mesh")
    me.set_defaults(func=cmd_mesh, yes=False)
    gu = sub.add_parser("gui", help="graphical front end (Qt)")
    gu.add_argument("input", nargs="?", help="schematic to open")
    gu.set_defaults(func=cmd_gui)
    ed = sub.add_parser("edit", help="schematic editor with live tuning (reads and writes KiCad schematics)")
    ed.add_argument("input", nargs="?", help="schematic to edit (default: a new one)")
    ed.set_defaults(func=cmd_edit)
    fl = sub.add_parser("filter", help="filter wizard: synthesise a microstrip filter into a GEM schematic")
    fl.add_argument("--list", action="store_true", help="list implementations, options and approximations")
    fl.add_argument("--gui", action="store_true", help="open the wizard window (same as Tools > Filter wizard)")
    fl.add_argument("--type", default="lowpass", help="lowpass|highpass|bandpass|bandstop (lp/hp/bp/bs)")
    fl.add_argument("--impl", help="implementation (see --list; default: the first of the type)")
    fl.add_argument("--approx", help="butterworth|chebyshev|bessel|gaussian|linphase05|linphase005 "
                                     "(default chebyshev; with --mask: Chebyshev and Butterworth are tried)")
    fl.add_argument("-n", "--order", type=int, default=5)
    fl.add_argument("--ripple", type=float, default=0.1, help="Chebyshev ripple [dB]")
    fl.add_argument("--fc", help="lowpass/highpass passband edge, e.g. 1.5GHz")
    fl.add_argument("--f0", help="bandpass/bandstop centre")
    fl.add_argument("--bw", help="bandpass/bandstop bandwidth, e.g. 200MHz or 10%%")
    fl.add_argument("--z0", type=float, default=50.0, help="port impedance [Ohm]")
    fl.add_argument("--opt", action="append", metavar="'Key=value, ...'", help="implementation options")
    fl.add_argument("--sub", help=f"substrate parameters (default '{'Er=4.4, H=1.6mm, T=35um, TanD=0.02'}')")
    fl.add_argument("--sub-type", default="MSUB", choices=("MSUB", "MSUBW"))
    fl.add_argument("--sub-from", metavar="SCH", help="take the substrate from a GEM schematic")
    fl.add_argument("--feed", help="port feed line length (default 5mm)")
    fl.add_argument("--wmin", help="minimum line width (warning), default 0.1mm")
    fl.add_argument("--smin", help="minimum gap (warning), default 0.1mm")
    fl.add_argument("--stop", help="sweep stop of the generated SP block")
    fl.add_argument("--name", help="schematic name (default from type/implementation/order)")
    fl.add_argument("-o", "--out", help="parent directory (schematic goes to <out>/<name>/)")
    fl.add_argument("--no-write", action="store_true", help="only print the design")
    fl.add_argument("--plot", action="store_true", help="also write wizard_response.png")
    mg = fl.add_argument_group("limit mask mode (spec §14.8): type, edges, ripple and order come from the mask")
    mg.add_argument("--mask", metavar="'S21>=-1dB 1.9GHz..2.1GHz; S21<=-30dB 0..1.6GHz; ...'",
                    help="limits, ';'-separated; with --impl only the order (and approximation) are searched")
    mg.add_argument("--mask-file", metavar="FILE", help="limits, one per line ('#' comments)")
    mg.add_argument("--margin", help="dB every limit must be cleared by (default 1)")
    mg.add_argument("--pick", type=int, help="use candidate K of the ranked list (default 1)")
    fl.set_defaults(func=cmd_filter)
    cp = sub.add_parser("coupler", help="coupler / divider wizard: Wilkinson, branch-line, rat-race, coupled lines")
    cp.add_argument("--list", action="store_true", help="list coupler types and options")
    cp.add_argument("--gui", action="store_true", help="open the wizard window (same as Tools > Coupler wizard)")
    cp.add_argument("--type", default="wilkinson", help="wilkinson|branchline|ratrace|coupled")
    cp.add_argument("--f0", help="centre frequency, e.g. 2GHz")
    cp.add_argument("-n", type=int, help="number of outputs (1-to-N; default 2, or the number of --weights)")
    cp.add_argument("--coupling", type=float, help="2 outputs: power at output 2 (coupled port) below the input "
                                                   "[dB]; default 3.01 (10 for coupled lines)")
    cp.add_argument("--weights", help="output power weights, e.g. '1,2,1' (N-way; overrides --coupling)")
    cp.add_argument("--sections", type=int, default=1, help="Wilkinson 1..4 (equal split), coupled lines 1/3/5")
    cp.add_argument("--bw", help="multi-section Wilkinson fractional bandwidth in %%, default 40")
    cp.add_argument("--z0", type=float, default=50.0, help="port impedance [Ohm]")
    cp.add_argument("--opt", action="append", metavar="'Key=value, ...'", help="options (see --list)")
    cp.add_argument("--sub", help="substrate parameters (default 'Er=4.4, H=1.6mm, T=35um, TanD=0.02')")
    cp.add_argument("--sub-type", default="MSUB", choices=("MSUB", "MSUBW"))
    cp.add_argument("--sub-from", metavar="SCH", help="take the substrate from a GEM schematic")
    cp.add_argument("--feed", help="port feed line length (default 5mm)")
    cp.add_argument("--stop", help="sweep stop of the generated SP block (default 2 f0)")
    cp.add_argument("--name", help="schematic name (default from type and split)")
    cp.add_argument("-o", "--out", help="parent directory (schematic goes to <out>/<name>/)")
    cp.add_argument("--no-write", action="store_true", help="only print the design")
    cp.add_argument("--plot", action="store_true", help="also write wizard_response.png")
    cp.set_defaults(func=cmd_coupler)
    an = sub.add_parser("antenna", help="antenna wizard: patch, dipole (open-board EM, far field)")
    an.add_argument("--list", action="store_true", help="list antenna types and options")
    an.add_argument("--gui", action="store_true", help="open the wizard window (same as Tools > Antenna wizard)")
    an.add_argument("--type", default="patch", help="patch|dipole|bowtie|yagi|lpda (see --list)")
    an.add_argument("--f0", help="design frequency, e.g. 2.4GHz")
    an.add_argument("--z0", type=float, default=50.0, help="port impedance [Ohm]")
    an.add_argument("--opt", action="append", metavar="'Key=value, ...'", help="options (see --list)")
    an.add_argument("--sub", help="substrate parameters (default 'Er=4.4, H=1.6mm, T=35um, TanD=0.02')")
    an.add_argument("--sub-type", default="MSUB", choices=("MSUB", "MSUBW"))
    an.add_argument("--sub-from", metavar="SCH", help="take the substrate from a GEM schematic")
    an.add_argument("--stop", help="sweep stop of the generated SP block (default 1.5 f0)")
    an.add_argument("--tune-em", action="store_true",
                    help="tune the resonant length (patch: and inset) on openEMS runs (minutes each)")
    an.add_argument("--runs", type=int, default=4, help="maximum EM tuning runs (default 4)")
    an.add_argument("--fast", action="store_true", help="tune on the coarse smoke-mode mesh (less accurate)")
    an.add_argument("--name", help="schematic name (default <type>_<f0>)")
    an.add_argument("-o", "--out", help="parent directory (schematic goes to <out>/<name>/)")
    an.add_argument("--no-write", action="store_true", help="only print the design")
    an.set_defaults(func=cmd_antenna)
    tx = sub.add_parser("txline", help="transmission-line calculator: width <-> impedance, phase <-> length")
    tx.add_argument("--gui", action="store_true", help="open the calculator window (Tools > TX line calculator)")
    tx.add_argument("--type", default="microstrip", choices=("microstrip", "stripline", "cpwg"))
    tx.add_argument("--sub", help="MSUB/MSUBW parameters (default 'Er=4.4, H=1.6mm, T=35um, TanD=0.02')")
    tx.add_argument("--sub-type", default="MSUB", choices=("MSUB", "MSUBW"))
    tx.add_argument("--stackup", help="STACKUP parameters, e.g. 'H=0.2mm/0.5mm/0.2mm, Er=4.4, Gnd=L2/L4'")
    tx.add_argument("--sub-from", metavar="SCH", help="take the substrate from a GEM schematic")
    tx.add_argument("--layer", help="stripline layer (L3, In2.Cu, ...)")
    tx.add_argument("--z0", type=float, help="target impedance [ohm]: synthesise the width (CPWG: W or S)")
    tx.add_argument("--w", help="width (analysis; CPWG with --z0: fixed W, solve S)")
    tx.add_argument("--s", help="CPWG slot width")
    tx.add_argument("--g", help="CPWG side-ground width (default max(2(W+2S), 2H))")
    tx.add_argument("--f", default="1GHz", help="frequency (default 1GHz)")
    tx.add_argument("--e", help="electrical length [deg] -> physical length")
    tx.add_argument("--l", help="physical length -> electrical length (phase shift)")
    tx.set_defaults(func=cmd_txline)
    ca = sub.add_parser("calc", help="RF calculator: dBm/W/V, VSWR/return loss, attenuators, splitters, LC match")
    ca.add_argument("what", choices=("level", "vswr", "rl", "pad", "splitter", "lmatch", "gui", "smith"),
                    help="level 10dBm | vswr 1.5 | rl 20 | pad 6 | splitter | lmatch ZS ZL | gui | smith (live Smith chart)")
    ca.add_argument("values", nargs="*", help="e.g. 10dBm, 632mVpp; impedances as 50 or 12.5-j8 (a leading minus: after --)")
    ca.add_argument("--unit", choices=("dBm", "W", "Vrms", "Vp", "Vpp", "dBV", "dBuV", "Irms"), help="unit of the level")
    ca.add_argument("--z0", type=float, default=50.0, help="impedance (pad: input)")
    ca.add_argument("--z2", type=float, help="output impedance of the pad")
    ca.add_argument("--kind", default="pi", choices=("pi", "tee", "bridged", "l", "star", "delta"), help="pad or splitter circuit")
    ca.add_argument("--n", type=int, default=2, help="outputs of the splitter")
    ca.add_argument("--series", default="exact", choices=("exact", "E12", "E24", "E96"), help="preferred values")
    ca.add_argument("--f", default="1GHz", help="frequency of the LC match")
    ca.set_defaults(func=cmd_calc)
    mt = sub.add_parser("match", help="transistor matching networks from datasheet load-pull data")
    mt.add_argument("--gui", action="store_true", help="open the tool window (Tools > Transistor matching)")
    mt.add_argument("--table", metavar="FILE", help="load-pull table: 'f ; Zs ; Zl [; P W ; G dB ; eff %%]' per line, "
                                                    "optional [power] / [efficiency] sections; f in MHz")
    mt.add_argument("--f", help="frequency or band, e.g. 1840MHz or 1805MHz-1880MHz")
    mt.add_argument("--sections", type=int, default=2, help="matching sections per side, 1..4 (default 2)")
    mt.add_argument("--sections-out", type=int, help="sections of the output network (default: as --sections)")
    mt.add_argument("--style", default="lines", choices=("lines", "caps", "stubs"),
                    help="lines only = rectangular sections in cascade (default), lines + shunt capacitors, or lines + open stubs")
    mt.add_argument("--mix", type=float, default=0.0, help="0 = maximum power load ... 1 = maximum efficiency load")
    mt.add_argument("--side", default="both", choices=("both", "input", "output"))
    mt.add_argument("--vias", type=int, default=0, help="number of source-to-ground vias (0: ideal source ground)")
    mt.add_argument("--via-d", default="0.3mm", help="source via diameter")
    mt.add_argument("--via-pitch", help="source via pitch (default 2 x diameter)")
    mt.add_argument("--via-rows", type=int, help="via rows from the gate to the drain side (default: near-square field)")
    mt.add_argument("--ls", help="known source inductance, e.g. 5pH (instead of the via estimate)")
    mt.add_argument("--lead-w", help="width of the pad under the lead (default: width of the first section)")
    mt.add_argument("--lead-l", default="2mm", help="length of the pad under the lead")
    mt.add_argument("--wmin", help="narrowest section line (default: the Z0 line width)")
    mt.add_argument("--wmax", default="12mm", help="widest section line")
    mt.add_argument("--no-bias", action="store_true", help="no quarter-wave DC feed")
    mt.add_argument("--bias-w", help="width of the DC feed line (default: 80 ohm line)")
    mt.add_argument("--bias-end", default="cap", choices=("cap", "radial"),
                    help="RF short at the end of the DC feed: capacitor to a via (default) or radial stub")
    mt.add_argument("--bias-runs", type=int, default=0, choices=(0, 2, 4), help="meander of the DC feed: number of runs (0: straight)")
    mt.add_argument("--vdd", type=float, help="drain supply voltage: checks the DC current of the drain feed")
    dc = mt.add_mutually_exclusive_group()
    dc.add_argument("--dc-block", default="100p", metavar="C", help="DC-block capacitor at the Z0 port (default 100p)")
    dc.add_argument("--dc-file", metavar="FILE", help="S-parameter file of the real DC-block capacitor (.s1p, .s2p) instead of "
                                                      "value, ESR and ESL; copied next to the schematics")
    dc.add_argument("--no-dc-block", action="store_true", help="no DC-block capacitor")
    mt.add_argument("--dc-pkg", choices=("0402", "0603", "0805"), help="its package (default: as --pkg)")
    mt.add_argument("--dc-esr", type=float, default=0.1, help="its ESR [ohm] (default 0.1)")
    mt.add_argument("--dc-esl", help="its inductance beyond that of the body on the board, e.g. 0.1nH (default 0)")
    mt.add_argument("--pkg", default="0603", choices=("0402", "0603", "0805"), help="package of the other capacitors")
    mt.add_argument("--z0", type=float, default=50.0)
    mt.add_argument("--sub", help="substrate parameters (default 'Er=4.4, H=1.6mm, T=35um, TanD=0.02')")
    mt.add_argument("--sub-type", default="MSUB", choices=("MSUB", "MSUBW"))
    mt.add_argument("--sub-from", metavar="SCH", help="take the substrate from a GEM schematic")
    mt.add_argument("--name", help="base name of the schematics (<name>_input, <name>_output)")
    mt.add_argument("-o", "--out", help="parent directory")
    mt.add_argument("--no-write", action="store_true", help="only print the design")
    mt.set_defaults(func=cmd_match)
    ls = sub.add_parser("list", help="element types and their parameters")
    ls.add_argument("types", nargs="*", help="only these types (e.g. MSUBW SP)")
    ls.set_defaults(func=cmd_list)
    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except RuntimeError as e:          # e.g. KicadError
        print(f"gem: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

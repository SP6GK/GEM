"""Command-line interface (spec §4.4)."""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from .checks import check_design
from .design import Design
from .diagnostics import Diagnostic, has_errors
from .elements import REGISTRY
from .units import Kind, fmt


def load_design(path: Path) -> tuple[Design, list[Diagnostic]]:
    if path.suffix == ".kicad_sch":
        from .kicad import load_schematic
        return load_schematic(path)
    if path.name.endswith(".gem.json") or path.suffix == ".json":
        return Design.load_json(path), []
    raise SystemExit(f"gem: unsupported input '{path}' (expected .kicad_sch or .gem.json)")


def output_dir(path: Path, design: Design) -> Path:
    d = path.parent / f"{design.name}.gem"
    d.mkdir(exist_ok=True)
    return d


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
    design, diags = _load_checked(path)
    report = format_report(design, diags)
    print(report)
    out = output_dir(path, design)
    (out / "check.txt").write_text(report + "\n")
    design.save_json(out / "design.gem.json")
    return 1 if has_errors(diags) else 0


def _load_checked(path: Path):
    design, diags = load_design(path)
    diags = diags + check_design(design)
    return design, diags


def cmd_layout(args) -> int:
    from .layout.placer import place
    from .layout.preview import render
    path = Path(args.input)
    design, diags = _load_checked(path)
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
        print(f"  P{p.number}: ({p.frame.x * 1e3:.3f}, {p.frame.y * 1e3:.3f}) mm, "
              f"facing {math.degrees(p.frame.heading):.1f} deg")
    out = output_dir(path, design)
    from .layout.export import write_gds
    gds = write_gds(layout, out / "layout.gds")
    print(f"wrote {gds}" if gds else "note: install 'gdstk' for GDS export")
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
    if getattr(args, "metal", None):
        design.em_setup.metal_model = args.metal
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
    return net


def cmd_sim(args) -> int:
    path = Path(args.input)
    design, diags = _load_checked(path)
    errors = [d for d in diags if d.level == "error"]
    if errors:
        print("\n".join(str(d) for d in errors))
        print("gem: fix the errors above before simulating")
        return 1
    for d in diags:
        if d.level == "warning" and not d.message.startswith("EM:"):
            print(d)
    out = output_dir(path, design)
    results = {}
    if not args.em:
        net = _run_circuit(design, path, out, args.model)
        if net is None:
            return 1
        results["circuit"] = net
    if args.em or args.both:
        net = _run_em(design, diags, path, out, args)
        if net is None:
            return 1
        results["EM"] = net
    from .results import plot
    title = f"{design.name} ({' vs '.join(results)})"
    for f in plot(results, out / "plots", title, show=not args.no_show):
        print(f"wrote {f}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gem", description="KiCad RF schematic → circuit / openEMS simulation")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="parse and validate a schematic")
    c.add_argument("input")
    c.set_defaults(func=cmd_check)
    lay = sub.add_parser("layout", help="generate and preview the layout")
    lay.add_argument("input")
    lay.add_argument("--no-show", action="store_true", help="do not open a window (PNG/SVG still written)")
    lay.set_defaults(func=cmd_layout)
    sm = sub.add_parser("sim", help="simulate (circuit by default)")
    sm.add_argument("input")
    mode = sm.add_mutually_exclusive_group()
    mode.add_argument("--circuit", action="store_true", help="circuit simulation (default)")
    mode.add_argument("--em", action="store_true", help="openEMS simulation")
    mode.add_argument("--both", action="store_true", help="circuit and EM, overlaid")
    sm.add_argument("--no-show", action="store_true", help="do not open windows (PNG files still written)")
    sm.add_argument("--yes", action="store_true", help="run EM without asking for confirmation")
    sm.add_argument("--fast", action="store_true", help="EM smoke mode: coarse mesh, -20 dB end criterion")
    sm.add_argument("--show-mesh", action="store_true", help="also show the EM mesh preview window")
    sm.add_argument("--metal", choices=("sheet", "thick"),
                    help="EM copper model, overrides EMSETUP Metal= (default sheet: zero thickness)")
    sm.add_argument("--model", choices=("hammerstad", "ideal"),
                    help="circuit model set, overrides SP Model= (default hammerstad)")
    sm.set_defaults(func=cmd_sim)
    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except RuntimeError as e:          # e.g. KicadError
        print(f"gem: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

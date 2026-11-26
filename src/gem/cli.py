"""Command-line interface (spec §4.4)."""
from __future__ import annotations

import argparse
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
    lines.append(f"Sweep: {fmt(sw.start, Kind.FREQ)} … {fmt(sw.stop, Kind.FREQ)}, {sw.points} points")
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
    design, diags = load_design(path)
    diags = diags + check_design(design)
    report = format_report(design, diags)
    print(report)
    out = output_dir(path, design)
    (out / "check.txt").write_text(report + "\n")
    design.save_json(out / "design.gem.json")
    return 1 if has_errors(diags) else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gem", description="KiCad RF schematic → circuit / openEMS simulation")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="parse and validate a schematic")
    c.add_argument("input")
    c.set_defaults(func=cmd_check)
    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except RuntimeError as e:          # e.g. KicadError
        print(f"gem: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

"""gem_rf KiCad symbol library: symbol graphics and pins (spec §4.1).

Symbol coordinates are KiCad library units (mm, y up). Pin numbers must match
the element pin definitions in gem.elements. `tools/kicad_symbols.py` writes
kicad/gem_rf.kicad_sym; gem.kicad_sch embeds the symbols in generated schematics.
"""
from __future__ import annotations

from pathlib import Path

from .elements import REGISTRY

LIBRARY = Path(__file__).resolve().parents[2] / "kicad" / "gem_rf.kicad_sym"
FMT_VERSION = "20231120"
F = "(effects (font (size 1.27 1.27)))"
F_HIDE = "(effects (font (size 1.27 1.27)) hide)"
STROKE = "(stroke (width 0.254) (type default))"


def q(s: str) -> str:
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


# ---- graphic primitives -------------------------------------------------
def rect(x1, y1, x2, y2, fill="background"):
    return f"(rectangle (start {x1} {y1}) (end {x2} {y2}) {STROKE} (fill (type {fill})))"


def poly(*pts, fill="none"):
    xy = " ".join(f"(xy {x} {y})" for x, y in pts)
    return f"(polyline (pts {xy}) {STROKE} (fill (type {fill})))"


def circle(cx, cy, r, fill="none"):
    return f"(circle (center {cx} {cy}) (radius {r}) {STROKE} (fill (type {fill})))"


def arc(s, m, e):
    return f"(arc (start {s[0]} {s[1]}) (mid {m[0]} {m[1]}) (end {e[0]} {e[1]}) {STROKE} (fill (type none)))"


def text(s, x, y, size=1.27):
    return f"(text {q(s)} (at {x} {y} 0) (effects (font (size {size} {size}))))"


def pin(num, x, y, angle, length=2.54):
    return (f"(pin passive line (at {x} {y} {angle}) (length {length}) "
            f"(name \"~\" {F}) (number {q(num)} {F}))")


def ground(y):
    """Three-bar ground sign with its top bar at height y."""
    return [poly((-1.27, y), (1.27, y)), poly((-0.762, y - 0.508), (0.762, y - 0.508)),
            poly((-0.254, y - 1.016), (0.254, y - 1.016))]


# ---- symbol definitions: name -> (graphics, pins, ref_pos, value_pos) ----------
def defs() -> dict[str, tuple[list[str], list[str], tuple, tuple]]:
    d = {}
    two = [pin("1", -7.62, 0, 0), pin("2", 7.62, 0, 180)]
    d["MLIN"] = ([rect(-5.08, 1.016, 5.08, -1.016)], two, (0, 2.54), (0, -2.54))
    d["TLIN"] = ([rect(-5.08, 1.524, 5.08, -1.524, "none"), poly((-5.08, 0.508), (5.08, 0.508)),
                  poly((-5.08, -0.508), (5.08, -0.508))], two, (0, 3.048), (0, -3.048))
    d["MCURVE"] = ([arc((-5.08, 0), (0, 2.54), (5.08, 0)), arc((-5.08, -1.27), (0, 1.27), (5.08, -1.27)),
                    poly((-5.08, 0), (-5.08, -1.27)), poly((5.08, 0), (5.08, -1.27))],
                   two, (0, 4.064), (0, -3.048))
    d["MBEND"] = ([poly((-5.08, 1.016), (-1.016, 1.016), (-1.016, 5.08), (1.016, 5.08), (1.016, -1.016),
                        (-5.08, -1.016), (-5.08, 1.016), fill="background")],
                  [pin("1", -7.62, 0, 0), pin("2", 0, 7.62, 270)], (3.048, 3.81), (3.048, -2.54))
    d["MSTEP"] = ([rect(-5.08, 1.524, 0, -1.524), rect(0, 0.762, 5.08, -0.762)], two, (0, 3.048), (0, -3.048))
    d["MTAPER"] = ([poly((-5.08, 1.524), (5.08, 0.635), (5.08, -0.635), (-5.08, -1.524), (-5.08, 1.524),
                         fill="background")], two, (0, 3.048), (0, -3.048))
    d["MRSTUB"] = ([poly((-5.08, 0.508), (-2.54, 0.508), (2.54, 3.81)),
                    poly((-5.08, -0.508), (-2.54, -0.508), (2.54, -3.81)),
                    arc((2.54, 3.81), (3.67, 0), (2.54, -3.81))],
                   [pin("1", -7.62, 0, 0)], (0, 5.08), (0, -5.08))
    d["MOPEN"] = ([rect(-5.08, 1.016, 0, -1.016), poly((0, 1.778), (0, -1.778))],
                  [pin("1", -7.62, 0, 0)], (-2.54, 2.54), (-2.54, -2.54))
    d["MGAP"] = ([rect(-5.08, 1.016, -0.762, -1.016), rect(0.762, 1.016, 5.08, -1.016)], two, (0, 2.54), (0, -2.54))
    d["MTEE"] = ([poly((-5.08, 1.016), (-1.016, 1.016), (-1.016, 5.08), (1.016, 5.08), (1.016, 1.016),
                       (5.08, 1.016), (5.08, -1.016), (-5.08, -1.016), (-5.08, 1.016), fill="background")],
                 [pin("1", -7.62, 0, 0), pin("2", 7.62, 0, 180), pin("3", 0, 7.62, 270)],
                 (3.048, 3.81), (0, -2.54))
    d["MCROSS"] = ([poly((-5.08, 1.016), (-1.016, 1.016), (-1.016, 5.08), (1.016, 5.08), (1.016, 1.016),
                         (5.08, 1.016), (5.08, -1.016), (1.016, -1.016), (1.016, -5.08), (-1.016, -5.08),
                         (-1.016, -1.016), (-5.08, -1.016), (-5.08, 1.016), fill="background")],
                   [pin("1", -7.62, 0, 0), pin("2", 0, -7.62, 90), pin("3", 7.62, 0, 180), pin("4", 0, 7.62, 270)],
                   (3.048, 3.81), (3.048, -3.81))
    d["MCLIN"] = ([rect(-5.08, 3.302, 5.08, 1.778), rect(-5.08, -1.778, 5.08, -3.302)],
                  [pin("1", -7.62, 2.54, 0), pin("2", 7.62, 2.54, 180),
                   pin("3", 7.62, -2.54, 180), pin("4", -7.62, -2.54, 0)], (0, 5.08), (0, -5.08))
    from .elements.mclinn import N_MAX, N_MIN
    for n in range(N_MIN, N_MAX + 1):          # MCLINn: line k at y_k, pins 2k-1 left, 2k right
        ys = [round(((n - 1) / 2 - k) * 5.08, 3) for k in range(n)]      # same pitch as MCLIN
        d[f"MCLIN{n}"] = ([rect(-5.08, y + 0.508, 5.08, y - 0.508) for y in ys],
                          [p for k, y in enumerate(ys) for p in (pin(str(2 * k + 1), -7.62, y, 0),
                                                                  pin(str(2 * k + 2), 7.62, y, 180))],
                          (0, ys[0] + 2.54), (0, ys[-1] - 2.54))
    d["MVIA"] = ([circle(0, 1.27, 1.27, "background"), circle(0, 1.27, 0.508, "none"), poly((0, 0), (0, -1.27))]
                 + ground(-1.27), [pin("1", 0, 5.08, 270)], (2.54, 2.54), (2.54, 0))
    d["R"] = ([rect(-2.54, 1.016, 2.54, -1.016, "none"), poly((-5.08, 0), (-2.54, 0)), poly((2.54, 0), (5.08, 0))],
              two, (0, 2.54), (0, -2.54))
    d["C"] = ([poly((-0.635, 1.778), (-0.635, -1.778)), poly((0.635, 1.778), (0.635, -1.778)),
               poly((-5.08, 0), (-0.635, 0)), poly((0.635, 0), (5.08, 0))], two, (0, 3.048), (0, -3.048))
    d["L"] = ([arc((-3.048, 0), (-2.286, 0.762), (-1.524, 0)), arc((-1.524, 0), (-0.762, 0.762), (0, 0)),
               arc((0, 0), (0.762, 0.762), (1.524, 0)), arc((1.524, 0), (2.286, 0.762), (3.048, 0)),
               poly((-5.08, 0), (-3.048, 0)), poly((3.048, 0), (5.08, 0))], two, (0, 2.54), (0, -2.032))
    # antennas (M18): feed pin on the left
    d["PATCH"] = ([poly((-5.08, 0), (-2.54, 0), (-2.54, 1.524)),
                   rect(-3.81, 5.08, 3.81, 1.524, "background"), poly((-5.08, -1.524), (5.08, -1.524))]
                  + ground(-1.524)[1:], [pin("1", -7.62, 0, 0)], (0, 6.35), (0, -4.318))
    d["DIPOLE"] = ([poly((-5.08, 0.508), (0, 0.508), (0, 5.08)), poly((-5.08, -0.508), (0, -0.508), (0, -5.08)),
                    poly((-5.08, 0.508), (-5.08, -0.508))],
                   [pin("1", -7.62, 0, 0)], (2.54, 3.81), (2.54, -6.35))
    # stripline / multi-layer (M19): microstrip graphics plus a second (plane) line above
    for sname, base in (("SLIN", "MLIN"), ("STAPER", "MTAPER"), ("SOPEN", "MOPEN"), ("SGAP", "MGAP"),
                        ("SSTEP", "MSTEP"), ("SBEND", "MBEND"), ("SCURVE", "MCURVE"), ("STEE", "MTEE"),
                        ("SCROSS", "MCROSS"), ("SCLIN", "MCLIN")):
        g, pn, rp, vp = d[base]
        d[sname] = (g + [text("S", -3.81, 2.54 if base not in ("MCLIN",) else 4.318, 1.016)], pn, rp, vp)
    g, pn, rp, vp = d["MCLIN"]
    d["SXCLIN"] = (g + [text("X", -3.81, 4.318, 1.016)], pn, rp, vp)
    d["SVIA"] = ([circle(0, 0, 1.27, "background"), circle(0, 0, 0.508, "none"), poly((0, 1.27), (0, 2.54)),
                  poly((0, -1.27), (0, -2.54))], [pin("1", 0, 5.08, 270), pin("2", 0, -5.08, 90)],
                 (2.54, 1.27), (2.54, -1.27))
    g, pn, rp, vp = d["MVIA"]
    d["SVIAG"] = (g, pn, rp, vp)
    # grounded CPW (M20): microstrip graphics with ground bars beside the strip and a "C"
    for cname, base in (("CPWLIN", "MLIN"), ("CPWTAPER", "MTAPER"), ("CPWCURVE", "MCURVE"), ("CPWOPEN", "MOPEN"),
                        ("CPWGAP", "MGAP"), ("CPWSTEP", "MSTEP"), ("CPWTEE", "MTEE"), ("CPWSHORT", "MOPEN")):
        g, pn, rp, vp = d[base]
        extra = [text("C", -3.81, 2.54, 1.016), poly((-5.08, -2.032), (5.08 if base != "MOPEN" else 0, -2.032))]
        if cname == "CPWSHORT":
            extra += ground(-2.54)
        d[cname] = (g + extra, pn, rp, vp)
    feed = [poly((-5.08, 0.508), (0, 0.508), (0, 1.27)), poly((-5.08, -0.508), (0, -0.508), (0, -1.27)),
            poly((-5.08, 0.508), (-5.08, -0.508))]
    d["BOWTIE"] = (feed + [poly((0, 1.27), (2.54, 5.08), (-2.54, 5.08), (0, 1.27), fill="background"),
                           poly((0, -1.27), (2.54, -5.08), (-2.54, -5.08), (0, -1.27), fill="background")],
                   [pin("1", -7.62, 0, 0)], (3.81, 3.81), (3.81, -6.858))
    d["YAGI"] = (feed + [poly((0, 1.27), (0, 5.08)), poly((0, -1.27), (0, -5.08)), poly((-2.54, 5.842), (-2.54, 1.27)),
                         poly((-2.54, -5.842), (-2.54, -1.27)), poly((2.54, 4.318), (2.54, -4.318)),
                         poly((5.08, 4.318), (5.08, -4.318))],
                 [pin("1", -7.62, 0, 0)], (6.35, 3.81), (6.35, -6.858))
    d["LPDA"] = ([poly((-5.08, 0.254), (7.62, 0.254)), poly((-5.08, -0.254), (7.62, -0.254)),
                  poly((-2.54, 0.254), (-2.54, 1.778)), poly((-2.54, -0.254), (-2.54, -1.778)),
                  poly((0, 0.254), (0, 2.794)), poly((0, -0.254), (0, -2.794)), poly((3.302, 0.254), (3.302, 4.064)),
                  poly((3.302, -0.254), (3.302, -4.064)), poly((7.62, 0.254), (7.62, 5.588)),
                  poly((7.62, -0.254), (7.62, -5.588))],
                 [pin("1", -7.62, 0, 0)], (-2.54, 4.572), (1.27, -7.112))
    d["PORT"] = ([circle(0, 0, 2.54), text("P", 0, 0, 1.524), poly((0, -2.54), (0, -3.81))] + ground(-3.81),
                 [pin("1", 5.08, 0, 180)], (0, 3.81), (0, -6.35))

    def box(label, w=10.16, h=5.08):
        return [rect(-w, h / 2, w, -h / 2, "background"), text(label, 0, 0, 1.524)]
    d["MSUB"] = (box("MSUB") + [poly((-8.89, -1.524), (8.89, -1.524))], [], (0, 3.81), (0, -3.81))
    wave = [arc((-8.89 + 2.54 * k, -1.524), (-7.62 + 2.54 * k, -1.524 + (0.508 if k % 2 == 0 else -0.508)),
                (-6.35 + 2.54 * k, -1.524)) for k in range(7)]
    d["MSUBW"] = (box("MSUBW") + wave, [], (0, 3.81), (0, -3.81))
    d["STACKUP"] = (box("STACKUP") + [poly((-8.89, -1.016), (8.89, -1.016)), poly((-8.89, -1.778), (8.89, -1.778))],
                    [], (0, 3.81), (0, -3.81))
    d["SP"] = (box("S-PARAMETERS"), [], (0, 3.81), (0, -3.81))
    d["EMSETUP"] = (box("EM SETUP"), [], (0, 3.81), (0, -3.81))
    for n in (1, 2, 3, 4):
        if n == 1:
            ps = [pin("1", -7.62, 0, 0)]
        elif n == 2:
            ps = [pin("1", -7.62, 0, 0), pin("2", 7.62, 0, 180)]
        elif n == 3:
            ps = [pin("1", -7.62, 0, 0), pin("2", 7.62, 0, 180), pin("3", 0, -7.62, 90)]
        else:
            ps = [pin("1", -7.62, 2.54, 0), pin("2", -7.62, -2.54, 0),
                  pin("3", 7.62, -2.54, 180), pin("4", 7.62, 2.54, 180)]
        d[f"S{n}P"] = ([rect(-5.08, 5.08, 5.08, -5.08), text(f"S{n}P", 0, 0, 1.524)], ps, (0, 6.35), (0, -6.35))
    return d


# Real parts (BOM, board) and their default footprints (KiCad standard library, 0603 = Pkg default)
FOOTPRINT_DEFAULT = {"R": "Resistor_SMD:R_0603_1608Metric", "C": "Capacitor_SMD:C_0603_1608Metric",
                     "L": "Inductor_SMD:L_0603_1608Metric"}


def symbol_sexpr(name: str, lib_prefix: str = "") -> str:
    graphics, pins, ref_pos, val_pos = defs()[name]
    cls = REGISTRY[name]
    full = f"{lib_prefix}{name}"
    props = [
        f"(property \"Reference\" {q(cls.ref_prefix)} (at {ref_pos[0]} {ref_pos[1]} 0) {F})",
        f"(property \"Value\" {q(cls.example_value)} (at {val_pos[0]} {val_pos[1]} 0) {F})",
        f"(property \"Footprint\" {q(FOOTPRINT_DEFAULT.get(name, ''))} (at 0 0 0) {F_HIDE})",
        f"(property \"Datasheet\" \"\" (at 0 0 0) {F_HIDE})",
        f"(property \"Description\" {q(cls.description)} (at 0 0 0) {F_HIDE})",
    ]
    body = "\n      ".join(graphics)
    pin_block = "\n      ".join(pins)
    units = f"    (symbol {q(name + '_0_1')}\n      {body}\n    )\n"
    if pins:
        units += f"    (symbol {q(name + '_1_1')}\n      {pin_block}\n    )\n"
    pin_numbers = " (pin_numbers hide)" if len(pins) <= 1 else ""
    part = "yes" if name in FOOTPRINT_DEFAULT else "no"
    return (f"  (symbol {q(full)}{pin_numbers} (pin_names hide) (exclude_from_sim yes) (in_bom {part}) "
            f"(on_board {part})\n    "
            + "\n    ".join(props) + "\n" + units + "  )\n")


def pin_offsets(name: str) -> dict[str, tuple[float, float]]:
    """Pin connection points in library coordinates (y up)."""
    out = {}
    for p in defs()[name][1]:
        at = p.split("(at ")[1].split(")")[0].split()
        num = p.split("(number \"")[1].split("\"")[0]
        out[num] = (float(at[0]), float(at[1]))
    return out


def write_library(path: Path) -> None:
    syms = "".join(symbol_sexpr(n) for n in defs())
    path.write_text(f"(kicad_symbol_lib (version {FMT_VERSION}) (generator \"gem_symbols\")\n{syms})\n")


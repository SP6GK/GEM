"""Check an exported GEM footprint in KiCad (spec §7.2, M9).

Run with KiCad's Python (needs the `pcbnew` module), e.g.

    /usr/bin/python3 tools/kicad_fp_drc.py <lib.pretty> <name> [--board out.kicad_pcb]

Places the footprint on an empty board with an outline, gives every pad number
its own net (as distinct symbol pins / nets would in a real design), runs
`kicad-cli pcb drc` and prints the violation counts and the F.Cu copper area
(pads + polygons, union) in mm^2. Exit code 0 when DRC finds no violations
and no unconnected pads.
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pcbnew


def build(pretty: str, name: str, board: Path) -> float:
    b = pcbnew.BOARD()
    fp = pcbnew.FootprintLoad(pretty, name)
    if fp is None:
        raise SystemExit(f"cannot load {name} from {pretty}")
    fp.SetPosition(pcbnew.VECTOR2I(pcbnew.FromMM(100), pcbnew.FromMM(100)))
    fp.SetReference("RF1")
    b.Add(fp)
    nets = {}
    for pad in fp.Pads():
        n = pad.GetNumber()
        if n not in nets:
            nets[n] = pcbnew.NETINFO_ITEM(b, f"N_{n}")
            b.Add(nets[n])
        pad.SetNet(nets[n])
    bb = fp.GetBoundingBox(False)
    m = pcbnew.FromMM(5)
    r = pcbnew.PCB_SHAPE(b)
    r.SetShape(pcbnew.SHAPE_T_RECT)
    r.SetStart(pcbnew.VECTOR2I(bb.GetLeft() - m, bb.GetTop() - m))
    r.SetEnd(pcbnew.VECTOR2I(bb.GetRight() + m, bb.GetBottom() + m))
    r.SetLayer(pcbnew.Edge_Cuts)
    r.SetWidth(pcbnew.FromMM(0.1))
    b.Add(r)
    pcbnew.SaveBoard(str(board), b)
    # copper area on F.Cu: union of pad and polygon shapes of the footprint
    poly = pcbnew.SHAPE_POLY_SET()
    fp.TransformPadsToPolySet(poly, pcbnew.F_Cu, 0, pcbnew.FromMM(0.001), pcbnew.ERROR_INSIDE)
    for item in fp.GraphicalItems():
        if item.GetLayer() == pcbnew.F_Cu:
            item.TransformShapeToPolygon(poly, pcbnew.F_Cu, 0, pcbnew.FromMM(0.001), pcbnew.ERROR_INSIDE)
    poly.Simplify()
    return poly.Area() / 1e12          # nm^2 -> mm^2


def main(argv: list[str]) -> int:
    pretty, name = argv[0], argv[1]
    board = Path(argv[argv.index("--board") + 1]) if "--board" in argv else Path(tempfile.mkdtemp()) / "test.kicad_pcb"
    area = build(pretty, name, board)
    rpt = board.with_suffix(".rpt")
    subprocess.run(["kicad-cli", "pcb", "drc", "-o", str(rpt), str(board)], check=True, capture_output=True)
    text = rpt.read_text()
    found = {k: int(v) for v, k in re.findall(r"\*\* Found (\d+) ([A-Za-z ]+?) \*\*", text)}
    kinds = sorted(set(re.findall(r"^\[(\w+)\]", text, re.M)))
    print(f"{name}: copper {area:.4f} mm2; DRC violations {found.get('DRC violations', -1)}, "
          f"unconnected pads {found.get('unconnected pads', -1)}, footprint errors {found.get('Footprint errors', -1)}"
          + (f" ({', '.join(kinds)})" if kinds else ""))
    return 0 if found.get("DRC violations") == 0 and found.get("unconnected pads") == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

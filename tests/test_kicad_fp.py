"""KiCad footprint / symbol export of the layout (spec §7.2, M9)."""
import re
import shutil
import subprocess
import warnings
from pathlib import Path

import pytest
from shapely.geometry import Point, Polygon, box
from shapely.affinity import rotate
from shapely.ops import unary_union

from gem.kicad import load_schematic
from gem.layout.kicad_fp import FootprintOptions, export_kicad
from gem.layout.placer import place

warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
SYS_PY = "/usr/bin/python3"


def export(example, tmp_path, **kw):
    if not shutil.which("kicad-cli"):
        pytest.skip("kicad-cli not available")
    d, _ = load_schematic(EXAMPLES / example / f"{example}.kicad_sch")
    lay, _ = place(d)
    return d, lay, export_kicad(lay, d, tmp_path / example, FootprintOptions(**kw))


def parse_copper(text: str):
    """F.Cu polygons and pads of a written footprint -> shapely geometry (mm, KiCad axes)."""
    shapes = []
    for m in re.finditer(r"\(fp_poly\s+\(pts ([^\n]*)\)\s+\(stroke[^\n]*\)\s+\(fill yes\)\s+\(layer \"F\.Cu\"\)", text):
        pts = [(float(a), float(b)) for a, b in re.findall(r"\(xy (\S+) (\S+)\)", m.group(1))]
        shapes.append(Polygon(pts))
    for m in re.finditer(r"\(pad \"([^\"]+)\" (smd rect|thru_hole circle)\s+\(at (\S+) (\S+)(?: (\S+))?\)\s+"
                         r"\(size (\S+) (\S+)\)", text):
        x, y, ang, sx, sy = float(m.group(3)), float(m.group(4)), float(m.group(5) or 0), float(m.group(6)), float(m.group(7))
        if "circle" in m.group(2):
            shapes.append(Point(x, y).buffer(sx / 2, 64))
        else:   # KiCad: y down, angle counter-clockwise on screen = clockwise in these coordinates
            shapes.append(rotate(box(x - sx / 2, y - sy / 2, x + sx / 2, y + sy / 2), -ang, origin=(x, y)))
    return unary_union(shapes)


def test_footprint_content_v12(tmp_path):
    d, lay, r = export("V12_wilkinson", tmp_path)
    text = r.footprint.read_text()
    nums = sorted({p.number for p in r.pads})
    assert nums == ["1", "2", "3", "R1.1", "R1.2"]
    assert r.net_ties == [["1", "2", "3", "R1.1", "R1.2"]]
    assert '(net_tie_pad_groups "1, 2, 3, R1.1, R1.2")' in text
    # port 1 pad sits on the line end at the origin, inward (+x), full line width
    p1 = next(p for p in r.pads if p.number == "1")
    assert (p1.x, p1.y) == (pytest.approx(0.25), pytest.approx(0.0))
    assert re.search(r'\(pad "1" smd rect\s+\(at 0\.25 0 180\)\s+\(size 0\.5 3\.02\)', text)
    # the resistor's land pattern: 0603 pads, part listed for assembly and in the symbol
    assert r.parts_csv.read_text().splitlines()[1].startswith("R1,R,100Ohm,0603,")
    sym = r.symbol.read_text()
    assert '(property "Footprint" "V12_wilkinson:V12_wilkinson"' in sym and '"Parts" "R1=100Ohm 0603"' in sym
    assert sorted(re.findall(r'\(number "([^"]+)"', sym)) == ["1", "2", "3"]


@pytest.mark.parametrize("name", ["V12_wilkinson", "V6_shorted_stub", "V11_curved_bend", "V9_radial_stub"])
def test_footprint_copper_matches_layout(name, tmp_path):
    d, lay, r = export(name, tmp_path)
    cu = parse_copper(r.footprint.read_text())
    ref = unary_union([lay.copper] + [Point(v.x, v.y).buffer(v.pad / 2, 64) for v in lay.vias])
    assert cu.area == pytest.approx(ref.area * 1e6, rel=1e-4)
    # same place: mirror the layout into KiCad axes and compare
    from shapely.affinity import scale
    ref_k = scale(ref, 1e3, -1e3, origin=(0, 0))
    assert cu.symmetric_difference(ref_k).area < 1e-3 * cu.area


def test_solder_mask_open_over_copper(tmp_path):
    """Default: every F.Cu copper polygon is repeated on F.Mask (opening = exposed copper)."""
    _, _, r = export("V9_radial_stub", tmp_path)
    text = r.footprint.read_text()
    assert text.count('(layer "F.Mask")') == text.count('(layer "F.Cu")') - 1 > 0      # minus the header line
    _, _, r2 = export("V9_radial_stub", tmp_path / "c", mask_open=False)
    assert '(layer "F.Mask")' not in r2.footprint.read_text()


def test_vias_and_ground_pin(tmp_path):
    d, lay, r = export("V6_shorted_stub", tmp_path)
    text = r.footprint.read_text()
    assert re.search(r'\(pad "GND" thru_hole circle\s+\(at \S+ \S+\)\s+\(size 1\.6 1\.6\)\s+\(drill 0\.8\)', text)
    assert r.net_ties == [["1", "2", "GND"]]
    assert "(attr through_hole exclude_from_pos_files)" in text
    assert sorted(re.findall(r'\(number "([^"]+)"', r.symbol.read_text())) == ["1", "2", "GND"]


def test_several_ground_vias_form_one_tie_group(tmp_path):
    """V17 interdigital: five resonators, each its own island with a GND via; all GND pads are one
    net-tie group and the footprint declares duplicate pad numbers as jumpers (M12)."""
    d, lay, r = export("V17_interdigital_bpf", tmp_path)
    text = r.footprint.read_text()
    assert r.net_ties == [["1", "2", "GND"]]
    assert text.count('(pad "GND" thru_hole') == 5
    assert "(duplicate_pad_numbers_are_jumpers yes)" in text


def test_single_pad_islands_are_tied(tmp_path):
    """V7: each island carries one port; a one-pad net-tie group stops KiCad flagging the copper as a short."""
    d, lay, r = export("V7_series_gap", tmp_path, name="gapblock", lib="rf", port_pad_length=1e-3)
    assert r.footprint == tmp_path / "V7_series_gap" / "rf.pretty" / "gapblock.kicad_mod"
    assert r.net_ties == [["1"], ["2"]]
    assert '(size 1 3.02)' in r.footprint.read_text()
    assert '"rf:gapblock"' in r.symbol.read_text()


def test_kicad_loads_and_drc_is_clean(tmp_path):
    ok = subprocess.run([SYS_PY, "-c", "import pcbnew"], capture_output=True).returncode == 0 if Path(SYS_PY).exists() else False
    if not ok:
        pytest.skip("KiCad's pcbnew Python module not available")
    for name in ("V12_wilkinson", "V6_shorted_stub", "V7_series_gap", "V17_interdigital_bpf"):
        d, lay, r = export(name, tmp_path)
        out = subprocess.run([SYS_PY, str(ROOT / "tools" / "kicad_fp_drc.py"), str(r.footprint.parent), name,
                              "--board", str(tmp_path / f"{name}.kicad_pcb")], capture_output=True, text=True)
        assert out.returncode == 0, out.stdout + out.stderr
        assert "DRC violations 0, unconnected pads 0" in out.stdout


def test_cli_layout_writes_footprint(tmp_path, capsys):
    from gem.cli import main
    if not shutil.which("kicad-cli"):
        pytest.skip("kicad-cli not available")
    src = EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch"
    assert main(["layout", "--no-show", "--out", str(tmp_path / "o"), "--fp-name", "line50", "--port-pad", "0.3mm",
                 str(src)]) == 0
    fp = tmp_path / "o" / "kicad" / "line50.pretty" / "line50.kicad_mod"
    assert fp.exists() and "(size 0.3 3.02)" in fp.read_text()
    assert "net-tie groups: {1, 2}" in capsys.readouterr().out
    assert main(["layout", "--no-show", "--no-footprint", "--out", str(tmp_path / "p"), str(src)]) == 0
    assert not (tmp_path / "p" / "kicad").exists()

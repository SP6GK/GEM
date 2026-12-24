import math
import shutil
from pathlib import Path

import pytest
from shapely import unary_union
from shapely.geometry import LineString

from gem.checks import check_design
from gem.elements import REGISTRY, Category
from gem.kicad import parse_netlist
from gem.layout.export import write_gds
from gem.layout.placer import place
from gem.layout.preview import render
from gem.units import parse_value_string
from netlist_util import SUB, make_netlist

MM = 1e-3
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def geom(etype, value):
    cls = REGISTRY[etype]
    return cls.geometry(cls.resolve_params(parse_value_string(value)))


def pin(g, n):
    p = g.pins[n]
    return (p.x / MM, p.y / MM, None if p.heading is None else math.degrees(p.heading))


# ---- element geometry (spec §6.3) ----

def test_mlin():
    g = geom("MLIN", "W=2mm, L=10mm")
    assert pin(g, "1") == pytest.approx((0, 0, 180)) and pin(g, "2") == pytest.approx((10, 0, 0))
    assert g.polygons[0].area == pytest.approx(20 * MM * MM)


def test_square_bend_90_left_and_right():
    g = geom("MBEND", "W=2mm, Angle=90")
    assert pin(g, "2") == pytest.approx((1, 1, 90))
    assert g.polygons[0].bounds == pytest.approx((0, -MM, 2 * MM, MM))
    r = geom("MBEND", "W=2mm, Angle=-90")
    assert pin(r, "2") == pytest.approx((1, -1, -90))


def test_mitred_bend_removes_corner():
    sq = geom("MBEND", "W=2mm").polygons[0].area
    mi = geom("MBEND", "W=2mm, Miter=0.5").polygons[0]
    # removed right isosceles triangle with height h = M*d, d = W*sqrt(2): area = h^2 = 2*(M*W)^2
    assert sq - mi.area == pytest.approx(2 * (0.5 * 2 * MM) ** 2)
    assert not mi.contains(LineString([(1.95 * MM, -0.95 * MM), (1.96 * MM, -0.96 * MM)]))


def test_bend_45_pin_on_reference_plane():
    g = geom("MBEND", "W=2mm, Angle=45")
    x, y, h = pin(g, "2")
    assert h == pytest.approx(45)
    # inner corner (0, W/2) lies on pin 2's reference plane (perpendicular to heading)
    assert (0 - x) * math.cos(math.radians(45)) + (1 - y) * math.sin(math.radians(45)) == pytest.approx(0, abs=1e-9)


def test_curve():
    g = geom("MCURVE", "W=1mm, Angle=90, Radius=10mm")
    assert pin(g, "2") == pytest.approx((10, 10, 90))
    exact = math.pi / 4 * ((10.5 * MM) ** 2 - (9.5 * MM) ** 2)
    assert g.polygons[0].area == pytest.approx(exact, rel=2e-3)


def test_tee_and_flip():
    g = geom("MTEE", "W1=2mm, W2=3mm, W3=1mm")
    assert pin(g, "2") == pytest.approx((1, 0, 0)) and pin(g, "3") == pytest.approx((0.5, 1.5, 90))
    f = geom("MTEE", "W1=2mm, W2=3mm, W3=1mm, Flip=1")
    assert pin(f, "3") == pytest.approx((0.5, -1.5, -90))


def test_cross():
    g = geom("MCROSS", "W1=1mm, W2=2mm, W3=1mm, W4=3mm")
    assert pin(g, "2") == pytest.approx((1.5, -0.5, -90))
    assert pin(g, "3") == pytest.approx((3, 0, 0))
    assert pin(g, "4") == pytest.approx((1.5, 0.5, 90))


def test_coupled_lines():
    g = geom("MCLIN", "W=1mm, S=0.5mm, L=10mm")
    assert pin(g, "3") == pytest.approx((10, -1.5, 0)) and pin(g, "4") == pytest.approx((0, -1.5, 180))
    assert g.polygons[0].distance(g.polygons[1]) == pytest.approx(0.5 * MM)
    assert pin(geom("MCLIN", "W=1mm, S=0.5mm, L=10mm, Flip=1"), "4") == pytest.approx((0, 1.5, 180))


@pytest.mark.parametrize("etype", sorted(n for n, c in REGISTRY.items() if c.category is Category.PHYSICAL))
def test_pin_planes_lie_on_copper_edge(etype):
    """Every pin's reference-plane segment lies on the element's copper boundary."""
    cls = REGISTRY[etype]
    g = cls.geometry(cls.resolve_params(parse_value_string(cls.example_value)))
    if not g.polygons or etype == "MVIA":
        return
    sig = [q for k, q in enumerate(g.polygons) if k not in g.ground_polys] or g.polygons
    boundary = unary_union(sig).boundary
    for p in g.pins.values():
        if p.kind == "gap":                 # balanced gap feed: both gap ends on the copper edges
            ax, ay = math.cos(p.axis), math.sin(p.axis)
            for sg in (-1, 1):
                cx, cy = p.x + sg * ax * p.gap / 2, p.y + sg * ay * p.gap / 2
                seg = LineString([(cx - ay * p.width / 2, cy + ax * p.width / 2),
                                  (cx + ay * p.width / 2, cy - ax * p.width / 2)])
                assert boundary.buffer(1e-9).contains(seg), f"{etype} gap end not on copper edge"
            continue
        if p.heading is None:               # via pins accept any heading: no reference plane
            continue
        if p.kind == "cpw" and len(g.polygons) == len(g.ground_polys):
            continue                        # CPW open / gap / step: no centre conductor at the pin
        nx, ny = -math.sin(p.heading), math.cos(p.heading)
        seg = LineString([(p.x - nx * p.width / 2, p.y - ny * p.width / 2),
                          (p.x + nx * p.width / 2, p.y + ny * p.width / 2)])
        if etype == "CPWSTEP" and p.width == max(q.width for q in g.pins.values()):
            # the wide strip starts at this plane (neighbour): the element's narrow strip must end on it
            narrow = min(q.width for q in g.pins.values())
            assert boundary.buffer(1e-9).intersection(seg).length == pytest.approx(narrow, abs=1e-8)
            continue
        assert boundary.buffer(1e-9).contains(seg), f"{etype} pin plane not on copper edge"


# ---- placer ----

def layout_of(xml):
    d, diags = parse_netlist(xml, name="t")
    assert [x for x in diags + check_design(d) if x.level == "error"] == []
    return place(d)


def ring(arm_b_len):
    """Square loop from a tee: TA (+x), B1 left, TB (+y), B2 left, TC (-x), B3 left, TD (-y) into TE1.3."""
    comps = [SUB, ("P1", "PORT", "Num=1"), ("TL0", "MLIN", "W=1mm, L=10mm"), ("TE1", "MTEE", "W1=1mm, W2=1mm, W3=1mm"),
             ("TA", "MLIN", "W=1mm, L=20mm"), ("B1", "MBEND", "W=1mm"), ("TB", "MLIN", f"W=1mm, L={arm_b_len}mm"),
             ("B2", "MBEND", "W=1mm"), ("TC", "MLIN", "W=1mm, L=20mm"), ("B3", "MBEND", "W=1mm"),
             ("TD", "MLIN", "W=1mm, L=20mm")]
    nets = {"a": [("P1", "1"), ("TL0", "1")], "b": [("TL0", "2"), ("TE1", "1")], "c": [("TE1", "2"), ("TA", "1")],
            "d": [("TA", "2"), ("B1", "1")], "e": [("B1", "2"), ("TB", "1")], "f": [("TB", "2"), ("B2", "1")],
            "g": [("B2", "2"), ("TC", "1")], "h": [("TC", "2"), ("B3", "1")], "i": [("B3", "2"), ("TD", "1")],
            "j": [("TD", "2"), ("TE1", "3")]}
    return make_netlist(comps, nets)


def test_loop_closes():
    # vertical arms TB and TD are equal (20 mm) -> TD ends exactly on TE1 pin 3
    lay, diags = layout_of(ring(20))
    assert lay is not None and [d for d in diags if d.level == "error"] == []


def test_loop_mismatch_reported():
    lay, diags = layout_of(ring(20.5))
    errs = [str(d) for d in diags if d.level == "error"]
    assert lay is None and any("loop does not close" in m and "0.5000" in m for m in errs)


def test_overlap_warning():
    """TL1 east, turn left twice and back down across TL1 with TL4."""
    comps = [SUB, ("P1", "PORT", "Num=1"), ("TL1", "MLIN", "W=1mm, L=10mm"), ("B1", "MBEND", "W=1mm"),
             ("TL2", "MLIN", "W=1mm, L=5mm"), ("B2", "MBEND", "W=1mm"), ("TL3", "MLIN", "W=1mm, L=5mm"),
             ("B3", "MBEND", "W=1mm"), ("TL4", "MLIN", "W=1mm, L=20mm")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("B1", "1")], "c": [("B1", "2"), ("TL2", "1")],
            "d": [("TL2", "2"), ("B2", "1")], "e": [("B2", "2"), ("TL3", "1")], "f": [("TL3", "2"), ("B3", "1")],
            "g": [("B3", "2"), ("TL4", "1")]}
    lay, diags = layout_of(make_netlist(comps, nets))
    assert any("TL1" in str(d) and "TL4" in str(d) and "overlaps" in str(d) for d in diags)


@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
class TestExamples:
    def load(self, name):
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / name / f"{name}.kicad_sch")
        lay, diags = place(d)
        assert lay is not None, diags
        return lay, diags

    def ports(self, lay):
        return {p.number: (p.frame.x / MM, p.frame.y / MM, math.degrees(p.frame.heading)) for p in lay.ports}

    def test_v1(self):
        lay, _ = self.load("V1_mlin50")
        x0, y0, x1, y1 = lay.bbox
        assert (x1 - x0, y1 - y0) == pytest.approx((50 * MM, 3.02 * MM))
        assert lay.copper.area == pytest.approx(50 * 3.02 * MM * MM)

    def test_v3_bend(self):
        lay, _ = self.load("V3a_bend_square")
        assert self.ports(lay)[2] == pytest.approx((26.51, 26.51, 90))

    def test_v4_staircase(self):
        lay, _ = self.load("V4_coupled_bpf")
        assert self.ports(lay)[2] == pytest.approx((128, -(2.8 + 3.6 + 3.6 + 2.8), 0))

    def test_v5_loop(self):
        lay, diags = self.load("V5_branchline")
        assert [d for d in diags if d.level != "info"] == []
        p = self.ports(lay)
        assert p[1] == pytest.approx((0, 0, 180)) and p[2] == pytest.approx((69.74, 0, 0))
        assert p[3] == pytest.approx((69.74, -27.49, 0)) and p[4] == pytest.approx((0, -27.49, 180))
        assert len(lay.copper.interiors) == 1      # one closed ring of copper

    def test_v6_via(self, tmp_path):
        lay, _ = self.load("V6_shorted_stub")
        (v,) = lay.vias
        assert (v.x / MM, v.y / MM) == pytest.approx((31.51, 1.51 + 39.5))
        paths = render(lay, [], tmp_path, show=False)
        assert all(p.exists() and p.stat().st_size > 0 for p in paths)
        gds = write_gds(lay, tmp_path / "l.gds")
        assert gds is None or gds.stat().st_size > 0


def test_element_zoo_places_cleanly():
    """Every physical element type at non-trivial angles (45° mitred bend, 135° curve, cross, flipped tee)."""
    c = [SUB, ("P1", "PORT", "Num=1"), ("TL1", "MLIN", "W=2mm, L=15mm"), ("BN1", "MBEND", "W=2mm, Angle=45, Miter=0.5"),
         ("TL2", "MLIN", "W=2mm, L=10mm"), ("BN2", "MCURVE", "W=2mm, Angle=-135, Radius=8mm"),
         ("TL3", "MLIN", "W=2mm, L=8mm"), ("GP1", "MGAP", "W=2mm, S=0.5mm"), ("TL4", "MLIN", "W=2mm, L=6mm"),
         ("CR1", "MCROSS", "W1=2mm, W2=1mm, W3=2mm, W4=1mm"), ("TL5", "MLIN", "W=1mm, L=6mm"), ("OP1", "MOPEN", "W=1mm"),
         ("TL6", "MLIN", "W=1mm, L=4mm"), ("VIA1", "MVIA", "D=0.6mm"), ("ST1", "MSTEP", "W1=2mm, W2=1mm"),
         ("TL7", "MLIN", "W=1mm, L=6mm"), ("TE1", "MTEE", "W1=1mm, W2=1mm, W3=0.5mm, Flip=1"),
         ("TL8", "MLIN", "W=0.5mm, L=5mm"), ("OP2", "MOPEN", "W=0.5mm"), ("TL9", "MLIN", "W=1mm, L=10mm"),
         ("P2", "PORT", "Num=2")]
    n = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("BN1", "1")], "c": [("BN1", "2"), ("TL2", "1")],
         "d": [("TL2", "2"), ("BN2", "1")], "e": [("BN2", "2"), ("TL3", "1")], "f": [("TL3", "2"), ("GP1", "1")],
         "g": [("GP1", "2"), ("TL4", "1")], "h": [("TL4", "2"), ("CR1", "1")], "i": [("CR1", "4"), ("TL5", "1")],
         "j": [("TL5", "2"), ("OP1", "1")], "k": [("CR1", "2"), ("TL6", "1")], "l": [("TL6", "2"), ("VIA1", "1")],
         "m": [("CR1", "3"), ("ST1", "1")], "o": [("ST1", "2"), ("TL7", "1")], "p": [("TL7", "2"), ("TE1", "1")],
         "q": [("TE1", "3"), ("TL8", "1")], "r": [("TL8", "2"), ("OP2", "1")], "s": [("TE1", "2"), ("TL9", "1")],
         "t": [("TL9", "2"), ("P2", "1")]}
    lay, diags = layout_of(make_netlist(c, n))
    assert lay is not None and [str(d) for d in diags] == []
    p2 = lay.ports[1].frame
    assert math.degrees(p2.heading) == pytest.approx(-90)          # 45 left then 135 right -> heading down
    via = lay.vias[0]
    cross = next(pe for pe in lay.elements if pe.ref == "CR1").geom.pins["1"]
    assert via.x < cross.x and via.y < cross.y                     # pin 2 (south) is right of travel = west


def test_feed_touching_coupled_line_is_flagged():
    """Wider feed through a zero-length step reaches coupled line B across a 0.2 mm gap."""
    comps = [SUB, ("P1", "PORT", "Num=1"), ("TL1", "MLIN", "W=3.02mm, L=10mm"), ("ST1", "MSTEP", "W1=3.02mm, W2=2.6mm"),
             ("CL1", "MCLIN", "W=2.6mm, S=0.2mm, L=20mm"), ("OP1", "MOPEN", "W=2.6mm"), ("OP2", "MOPEN", "W=2.6mm"),
             ("P2", "PORT", "Num=2")]
    nets = {"a": [("P1", "1"), ("TL1", "1")], "b": [("TL1", "2"), ("ST1", "1")], "c": [("ST1", "2"), ("CL1", "1")],
            "d": [("CL1", "2"), ("OP1", "1")], "e": [("CL1", "4"), ("OP2", "1")], "f": [("CL1", "3"), ("P2", "1")]}
    _, diags = layout_of(make_netlist(comps, nets))
    assert any("TL1" in str(d) and "CL1" in str(d) and "touches" in str(d) for d in diags)
    comps[2] = ("TL1", "MLIN", "W=2.6mm, L=10mm")          # same width as the coupled line: no contact
    comps[3] = ("ST1", "MSTEP", "W1=2.6mm, W2=2.6mm")
    _, diags = layout_of(make_netlist(comps, nets))
    assert not any("touches" in str(d) for d in diags)

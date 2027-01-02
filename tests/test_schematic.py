"""Editable KiCad schematics (spec §21): lossless files, editing operations, connections against kicad-cli."""
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pytest

from gem.kicad import load_schematic
from gem.schematic import Document, EditError
from gem.schematic.document import set_token, value_tokens
from gem.schematic.netlist import design, nets
from gem.schematic.sexpr import dumps, parse

EXAMPLES = Path(__file__).parents[1] / "examples"
FILES = sorted(EXAMPLES.glob("V*/V*.kicad_sch"))
needs_kicad = pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")


def same_design(a, b):
    """Equal elements, parameters, ports, sweep and connections; net names may differ."""
    def conn(d):
        return sorted((n.is_ground, sorted(map(tuple, n.nodes))) for n in d.nets.values())
    assert conn(a) == conn(b)
    assert {e.ref: (e.type, e.params, e.subst) for e in a.elements} == {e.ref: (e.type, e.params, e.subst) for e in b.elements}
    assert [(p.number, p.ref, p.z0) for p in a.ports] == [(p.number, p.ref, p.z0) for p in b.ports]
    assert a.sweep == b.sweep and a.em_setup == b.em_setup and set(a.substrates) == set(b.substrates)


def compare_with_kicad(path):
    d, _ = design(Document.load(path))
    k, _ = load_schematic(path)
    same_design(d, k)


def test_sexpr_round_trip():
    t = '(a 1 "x \\"q\\" \\\\ \\n" (b (c 2)) (pts (xy 1 2) (xy 3 4)))'
    n = parse(t)
    assert n[2] == 'x "q" \\ \n'
    n2 = n.copy()
    for c in n2:
        if isinstance(c, list):
            c.src = None
    assert parse(dumps(n2)) == n


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_untouched_items_are_written_back_unchanged(path):
    d = Document.load(path)
    assert not d.dirty
    again = parse(d.text())
    assert again == d.root
    lines = [ln.strip() for ln in d.text().splitlines()]
    src = [ln.strip() for ln in path.read_text().splitlines()]
    assert set(src[1:]) <= set(lines) | {")"} or "".join("".join(src).split()) == "".join("".join(lines).split())


@needs_kicad
def test_connections_equal_kicad_for_all_examples():
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(compare_with_kicad, FILES))


def test_value_strings():
    t = "W=3.05mm, L = 20 mm; Subst=SUB1"
    assert [(k, v) for k, v, _ in value_tokens(t)] == [("W", "3.05mm"), ("L", "20 mm"), ("Subst", "SUB1")]
    assert set_token(t, "l", "21mm") == "W=3.05mm, L = 21mm; Subst=SUB1"
    assert set_token(t, "W", None) == "L = 20 mm; Subst=SUB1"
    assert set_token(t, "L", None) == "W=3.05mm, Subst=SUB1"
    assert set_token("W=1mm", "L", "2mm") == "W=1mm, L=2mm" and set_token("", "L", "2mm") == "L=2mm"


def simple_line(tmp_path):
    """PORT - MLIN - MTEE(- MOPEN on a stub) - MLIN - PORT, drawn with the editing operations."""
    d = Document.new("t")
    tl1 = d.add_symbol("MLIN", (76.2, 101.6), value="W=3mm, L=20mm")
    te = d.add_symbol("MTEE", (101.6, 101.6), value="W1=3mm, W2=3mm, W3=3mm")
    tl2 = d.add_symbol("MLIN", (127, 101.6), value="W=3mm, L=10mm")
    st = d.add_symbol("MLIN", (101.6, 76.2), rot=90, value="W=3mm, L=15mm")
    op = d.add_symbol("MOPEN", (101.6, 55.88), rot=90, value="W=3mm")
    p1 = d.add_symbol("PORT", (50.8, 101.6))
    p2 = d.add_symbol("PORT", (152.4, 101.6), rot=180)
    for a, i, b, j in ((p1, "1", tl1, "1"), (tl1, "2", te, "1"), (te, "2", tl2, "1"), (tl2, "2", p2, "1"), (te, "3", st, "1"),
                       (st, "2", op, "1")):
        d.connect([a.pins()[i], b.pins()[j]])
    d.save(tmp_path / "t.kicad_sch")
    return d


def test_drawn_schematic_opens_in_gem(tmp_path):
    from gem.checks import check_design
    from gem.circuit.engine import simulate
    d = simple_line(tmp_path)
    des, diags = design(d)
    assert [s.ref for s in d.symbols if s.type == "PORT"] == ["P1", "P2"] and [p.number for p in des.ports] == [1, 2]
    assert not [x for x in diags + check_design(des) if x.level != "info"]
    assert not d.open_pins() and not d.dirty
    net, _ = simulate(des)
    assert np.abs(net.s[:, 1, 0]).min() < 0.2                # the stub makes a notch


@needs_kicad
def test_drawn_and_edited_schematics_equal_kicad(tmp_path):
    """Every kind of edit, each saved and read by kicad-cli."""
    d, k = simple_line(tmp_path), [0]

    def check():
        k[0] += 1
        compare_with_kicad(d.save(tmp_path / f"e{k[0]}.kicad_sch"))
    check()
    tl2, te, st = d.symbol("TL2"), d.symbol("TE1"), d.symbol("TL3")
    d.move([tl2.uuid], (0, 12.7))
    check()
    d.rotate([d.symbol("TL3").uuid])
    check()
    d.mirror([d.symbol("TE1").uuid], "x")
    check()
    c = d.add_symbol("C", (177.8, 127), value="2.2p", rot=270, fields={"Pkg": "0402"})
    g = d.add_symbol("GND", c.pins()["2"])
    d.connect([c.pins()["1"], (c.pins()["1"][0], 101.6), d.symbol("P2").pins()["1"]])
    assert any(s.is_ground for s in design(d)[0].nets.values()) and g.ref == "#PWR01"
    check()
    d.add_label("OUT", d.symbol("P2").pins()["1"])
    d.add_symbol("R", (200.66, 60.96), value="100")
    d.add_label("OUT", d.symbol("R1").pins()["1"])
    d.add_symbol("GND", d.symbol("R1").pins()["2"], rot=0)
    check()
    d.delete([d.symbol("TL3").uuid])
    check()
    new = d.paste(d.copy_items([s.uuid for s in d.symbols if s.type in ("MLIN", "PORT")]), (12.7, 63.5))
    assert len(new) == 4 and len({s.ref for s in d.symbols}) == len(d.symbols)
    check()
    del te, st


@needs_kicad
@pytest.mark.parametrize("name", ["V12_wilkinson", "V14_hairpin_bpf", "V5_branchline", "V39_pa_lines_in"])
def test_moving_keeps_the_circuit(tmp_path, name):
    """Move, turn there and back: GEM's netlist stays the same after a move, and it equals KiCad's after every step."""
    shutil.copytree(EXAMPLES / name, tmp_path / name, ignore=shutil.ignore_patterns("*.gem"))
    d = Document.load(tmp_path / name / f"{name}.kicad_sch")
    before = design(d)[0]
    for s in [s for s in d.symbols if s.pins()][::3]:
        d.move([s.uuid], (2.54 * 37, 2.54 * 41))               # to an empty place
        same_design(design(d)[0], before)
        compare_with_kicad(d.save(tmp_path / name / "x.kicad_sch"))
        d.undo()
    same_design(design(d)[0], before)


def test_undo_redo_and_dirty(tmp_path):
    d = simple_line(tmp_path)
    t0 = d.text()
    s = d.symbol("TL1")
    d.set_param(s, "L", "25mm")
    assert d.symbol("TL1").value == "W=3mm, L=25mm" and d.dirty
    d.move([s.uuid], (0, 5.08))
    d.delete([d.symbol("TE1").uuid])
    t1 = d.text()
    assert [d.undo() for _ in range(3)] == ["delete", "move", "TL1 L"] and d.text() == t0 and not d.dirty
    for _ in range(3):
        d.redo()
    assert d.text() == t1 and not d.redo()


def test_live_edit_is_one_step(tmp_path):
    d = simple_line(tmp_path)
    t0 = d.text()
    d.begin("drag")
    for k in range(5):
        d.restart()
        d.move([d.symbol("TL1").uuid], (0, 2.54 * k))
    d.commit()
    assert d.undo() == "drag" and d.text() == t0
    d.begin("drag")
    d.move([d.symbol("TL1").uuid], (0, 2.54))
    d.rollback()
    assert d.text() == t0


def test_parameters_and_references(tmp_path):
    d = simple_line(tmp_path)
    c = d.add_symbol("C", (30.48, 152.4), value="1p")
    d.set_param(c, "_value", "2.2p")
    d.set_param(c, "ESR", "0.1")
    c = d.symbol(c.ref)
    assert c.params()["_value"] == "2.2p" and c.params()["ESR"] == "0.1" and not c.error()
    d.set_param(c, "ESR", None)
    assert "ESR" not in d.symbol(c.ref).params()
    s = d.symbol("TL1")
    d.set_param(s, "W", "-1mm")
    assert "W" in d.symbol("TL1").error()
    d.set_ref(d.symbol("TL1"), "TL9")
    assert '(reference "TL9")' in dumps(d.symbol("TL9").node).replace("\n", "")
    with pytest.raises(EditError, match="used already"):
        d.set_ref(d.symbol("TL9"), "TL2")
    with pytest.raises(EditError):
        d.set_ref(d.symbol("TL9"), "x y")
    with pytest.raises(EditError):
        d.add_label("a b", (0, 0))


def test_transform_matches_the_schematic_writer():
    """Pins of placed, turned and mirrored symbols are where the writer of the wizards puts them."""
    from gem.kicad_sch import Sch
    for rot in (0, 90, 180, 270):
        for mir in (None, "x", "y"):
            want = Sch("a", "").place("MTEE", "TE1", "W1=1mm, W2=1mm, W3=1mm", at=(50.8, 50.8), rot=rot, mirror=mir)
            d = Document.new(template=False)
            s = d.add_symbol("MTEE", (50.8, 50.8), rot=rot, mirror=mir or "")
            assert s.pins() == want
            for _ in range(4):
                d.rotate([s.uuid])
            assert d.symbol(s.uuid).pins() == want
            d.mirror([s.uuid], "x")
            d.mirror([s.uuid], "x")
            assert d.symbol(s.uuid).pins() == want


def test_refuses_what_it_cannot_edit(tmp_path):
    p = tmp_path / "h.kicad_sch"
    p.write_text('(kicad_sch (version 1) (uuid "a") (lib_symbols) (sheet (at 1 1)))')
    with pytest.raises(EditError, match="hierarchical"):
        Document.load(p)
    p.write_text("(kicad_sch (version 1)")
    with pytest.raises(EditError, match="cannot read"):
        Document.load(p)

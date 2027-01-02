"""Schematic editor window (spec §21), driven by mouse and keyboard events off-screen."""
import shutil
import time
from pathlib import Path

import numpy as np
import pytest

EXAMPLES = Path(__file__).parents[1] / "examples"


@pytest.fixture
def ed(gui):
    from gem.gui.sch_editor import SchEditor
    w = SchEditor()
    w.resize(1400, 900)
    w.show()
    w.canvas.scale = 5.0
    yield w
    w.doc.saved, w.doc.path = list(w.doc.root), w.doc.path or Path("x.kicad_sch")
    w.close()


class Hand:
    """Mouse and keys on the canvas; positions in mm on the sheet."""

    def __init__(self, c):
        from PySide6 import QtCore
        from PySide6.QtTest import QTest
        self.c, self.q, self.Qt = c, QTest, QtCore.Qt
        self.pt = lambda p: c.to_widget(p).toPoint()

    def move(self, p, buttons=None):
        from PySide6 import QtCore, QtGui
        pos = QtCore.QPointF(self.pt(p))
        e = QtGui.QMouseEvent(QtCore.QEvent.MouseMove, pos, self.c.mapToGlobal(pos), self.Qt.NoButton, buttons or self.Qt.NoButton, self.Qt.NoModifier)
        self.c.mouseMoveEvent(e)

    def click(self, p, mod=None):
        self.move(p)
        self.q.mouseClick(self.c, self.Qt.LeftButton, mod or self.Qt.NoModifier, self.pt(p))

    def drag(self, a, b):
        self.move(a)
        self.q.mousePress(self.c, self.Qt.LeftButton, self.Qt.NoModifier, self.pt(a))
        for k in range(1, 5):
            self.move((a[0] + (b[0] - a[0]) * k / 4, a[1] + (b[1] - a[1]) * k / 4), self.Qt.LeftButton)
        self.q.mouseRelease(self.c, self.Qt.LeftButton, self.Qt.NoModifier, self.pt(b))

    def key(self, k, mod=None):
        self.q.keyClick(self.c, k, mod or self.Qt.NoModifier)

    def value_at(self, ref, name):
        s = self.c.doc.symbol(ref)
        r = next(r for k, _, r in self.c.param_rects(s) if k == name)
        return r.center().x(), r.center().y()


def draw_line_with_stub(ed, h):
    """PORT - MLIN - MTEE - MLIN - PORT with an open stub, by hand."""
    ed.canvas.origin = type(ed.canvas.origin)(20, 30)
    k = h.Qt
    for kind, at, keys in (("PORT", (50.8, 101.6), ""), ("MLIN", (76.2, 101.6), ""), ("MTEE", (101.6, 101.6), ""), ("MLIN", (127, 101.6), ""),
                           ("PORT", (152.4, 101.6), "X"), ("MLIN", (101.6, 76.2), "R"), ("MOPEN", (101.6, 55.88), "R")):
        ed.parts.picked.emit(kind)
        h.move(at)
        for c in keys:
            h.key(getattr(k, f"Key_{c}"))
        h.click(at)
    d = ed.doc
    for a, i, b, j in (("P1", "1", "TL1", "1"), ("TL1", "2", "TE1", "1"), ("TE1", "2", "TL2", "1"), ("TL2", "2", "P2", "1"),
                       ("TE1", "3", "TL3", "1"), ("TL3", "2", "OP1", "1")):
        h.click(d.symbol(a).pins()[i])
        h.click(d.symbol(b).pins()[j])
    h.key(k.Key_Escape)


def same_as_kicad(path):
    from gem.kicad import load_schematic
    from gem.schematic import Document
    from gem.schematic.netlist import design
    from test_schematic import same_design
    same_design(design(Document.load(path))[0], load_schematic(path)[0])


def test_draw_edit_and_save(gui, ed, tmp_path):
    h = Hand(ed.canvas)
    draw_line_with_stub(ed, h)
    d = ed.doc
    assert not d.open_pins() and [s.value for s in d.symbols if s.type == "PORT"] == ["Num=1, Z=50Ohm", "Num=2, Z=50Ohm"]
    assert gui.wait(lambda: ed.last is not None and ed.last.net is not None and ed.last.layout is not None and not ed.last.fast)
    # a value next to the symbol: click, type, Enter; the response follows
    s0 = ed.last.net.s.copy()
    h.click(h.value_at("TL3", "L"))
    assert ed.canvas.editor is not None and ed.canvas.editor.text() == "20mm"
    h.q.keyClicks(ed.canvas.editor, "15mm")
    h.q.keyClick(ed.canvas.editor, h.Qt.Key_Return)
    assert d.symbol("TL3").value == "W=3.05mm, L=15mm" and d.symbol("TL2").value == "W=3.05mm, L=20mm"
    assert gui.wait(lambda: ed.last.net is not None and not ed.last.fast and ed.last.net.s.shape == s0.shape and not np.allclose(ed.last.net.s, s0))
    # Tab goes to the next value, arrows step
    h.click(h.value_at("TL1", "W"))
    h.q.keyClick(ed.canvas.editor, h.Qt.Key_Up)
    assert d.symbol("TL1").params()["W"] == "3.15mm"
    h.q.keyClick(ed.canvas.editor, h.Qt.Key_Down)
    h.q.keyClick(ed.canvas.editor, h.Qt.Key_Tab)
    assert ed.canvas.editor.target[1] == "L"
    h.q.keyClick(ed.canvas.editor, h.Qt.Key_Escape)
    assert ed.canvas.editor is None and d.symbol("TL1").value == "W=3.05mm, L=20mm"
    path = d.save(tmp_path / "drawn.kicad_sch")
    if shutil.which("kicad-cli"):
        same_as_kicad(path)
        # drag a part: its wires follow
        s = d.symbol("TL2")
        h.drag((s.t.x, s.t.y), (s.t.x + 10.16, s.t.y + 20.32))
        assert (d.symbol("TL2").t.x, d.symbol("TL2").t.y) == (137.16, 121.92) and not d.open_pins()
        same_as_kicad(d.save(tmp_path / "moved.kicad_sch"))
    while d.undo():
        pass
    assert [s.type for s in d.symbols] == ["MSUB", "SP"]


def test_keys_selection_and_clipboard(gui, ed):
    h = Hand(ed.canvas)
    draw_line_with_stub(ed, h)
    d, c, k = ed.doc, ed.canvas, h.Qt
    s = d.symbol("TL1")
    h.click((s.t.x, s.t.y))
    assert [x.ref for x in c.selected()] == ["TL1"]
    h.click((d.symbol("TL2").t.x, 101.6), k.ShiftModifier)
    assert {x.ref for x in c.selected()} == {"TL1", "TL2"}
    h.key(k.Key_C, k.ControlModifier)
    h.key(k.Key_V, k.ControlModifier)
    h.click((76.2, 152.4))
    assert {"TL4", "TL5"} <= {x.ref for x in d.symbols} and {x.ref for x in c.selected()} == {"TL4", "TL5"}
    n = len(d.symbols)
    h.key(k.Key_Delete)
    assert len(d.symbols) == n - 2
    h.key(k.Key_Z, k.ControlModifier)
    assert len(d.symbols) == n
    h.key(k.Key_Y, k.ControlModifier)
    assert len(d.symbols) == n - 2
    h.key(k.Key_P)                                            # place mode, then cancel: nothing stays
    h.move((60, 140))
    h.key(k.Key_Escape)
    assert len(d.symbols) == n - 2 and c.mode == "select" and "power:GND" not in d.lib
    h.drag((40, 45), (170, 115))                              # box
    assert {"TL1", "TE1", "OP1", "P2"} <= {x.ref for x in c.selected()} and "SUB1" not in {x.ref for x in c.selected()}
    before = d.symbol("TE1").pins()
    for _ in range(4):
        h.key(k.Key_R)
    after = d.symbol("TE1").pins()
    assert {p: (after[p][0] - before[p][0], after[p][1] - before[p][1]) for p in before} == {p: (0, 0) for p in before} and not d.open_pins()


def test_properties_panel(gui, ed):
    h = Hand(ed.canvas)
    draw_line_with_stub(ed, h)
    d, c, p = ed.doc, ed.canvas, ed.props
    c.select({d.symbol(r).uuid for r in ("TL1", "TL2")})
    assert p.title() == "2 x MLIN" and p.fields["W"][0].text() == "3.05mm"

    def put(name, text):
        w = p.fields[name][0]
        w.setFocus()
        w.clear()
        h.q.keyClicks(w, text)
        h.q.keyClick(w, h.Qt.Key_Return)
    put("W", "2mm")
    assert d.symbol("TL1").value == d.symbol("TL2").value == "W=2mm, L=20mm" and d._undo[-1][0] == "W of 2 parts"
    c.select({d.symbol("TL1").uuid})
    put("L", "-3mm")
    assert "L" in p.bad.text() and p.bad.isVisible() and d.symbol("TL1").uuid in c.errors
    put("L", "12mm")
    assert not p.bad.isVisible()
    put("Reference", "TL2")
    assert "used already" in ed.status.text() and d.symbol("TL1") is not None
    put("Reference", "TL9")
    assert d.symbol("TL9") is not None and d.symbol("TL1") is None
    c.select({d.symbol("P1").uuid})
    put("Z", "")
    assert d.symbol("P1").value == "Num=1" and "50" in p.fields["Z"][0].placeholderText()


def test_tuning_is_live_and_one_undo_step(gui, ed):
    draw_line_with_stub(ed, Hand(ed.canvas))
    d, t = ed.doc, ed.tuning
    assert gui.wait(lambda: ed.last is not None and ed.last.net is not None)
    ed.response.keep()
    ed.canvas.select({d.symbol(r).uuid for r in ("TL1", "TL2")})
    t.add("L")
    t.add("L")
    assert len(t.rows) == 1
    steps, sl = len(d._undo), t.rows[0]["slider"]
    sl.setSliderDown(True)
    for v in (250, 300, 350, 400):
        sl.setValue(v)
        gui.app.processEvents()
    sl.setSliderDown(False)
    assert d.symbol("TL1").params()["L"] == d.symbol("TL2").params()["L"] == "24.00mm" and len(d._undo) == steps + 1
    assert gui.wait(lambda: not ed.last.fast and next(e for e in ed.last.design.elements if e.ref == "TL1").params["L"] == pytest.approx(0.024))
    assert ed.response.ref is not None and len(ed.response.ax.lines) == 2 * len(ed.response.lines)
    t.reset()
    assert d.symbol("TL1").params()["L"] == "20mm"
    ed.canvas.command("undo")
    assert d.symbol("TL1").params()["L"] == "24.00mm" and t.rows[0]["label"].text() == "24.00mm"
    d.delete([d.symbol(r).uuid for r in ("TL1", "TL2")])
    ed.canvas._done()
    assert not t.rows


def test_layout_click_selects_the_part(gui, ed):
    draw_line_with_stub(ed, Hand(ed.canvas))
    lv = ed.layout_view
    assert gui.wait(lambda: lv.now is not None and len(lv.now.elements) == 5 and lv.stale is None)
    pe = next(e for e in lv.now.elements if e.ref == "TL3")
    c = pe.geom.polygons[0].centroid
    lv._click(type("E", (), {"xdata": c.x * 1e3, "ydata": c.y * 1e3}))
    assert [s.ref for s in ed.canvas.selected()] == ["TL3"] and lv.marks


def test_part_list_search(gui, ed):
    ed.parts.find.setText("broadside")
    shown = [it.data(0, 256) for it in ed.parts._items() if it.data(0, 256) and not it.isHidden()]
    assert shown == ["SXCLIN"]
    ed.parts._first()
    assert ed.canvas.mode == "place" and ed.doc.symbols[-1].type == "SXCLIN"
    ed.canvas.command("esc")
    assert all(s.type != "SXCLIN" for s in ed.doc.symbols)


def test_all_parts_can_be_placed(gui, ed):
    """Every entry of the list gives a valid symbol with a picture."""
    from gem.schematic import palette
    for _, kinds in palette.categories():
        for k in kinds:
            s = ed.doc.add_symbol(k, (100, 100), value=palette.start_value(ed.doc, k))
            assert not s.error(), (k, s.error())
            assert k == "GND" or s.type == k
    ed.canvas.refresh()
    ed.canvas.grab()


def test_file_handling(gui, ed, tmp_path, monkeypatch):
    from PySide6 import QtWidgets
    from gem.gui import qt
    src = EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch"
    p = Path(shutil.copy(src, tmp_path))
    assert ed.load(p) and not ed.doc.dirty and "*" not in ed.windowTitle()
    ed.doc.set_param(next(s for s in ed.doc.symbols if s.type == "MLIN"), "L", "12mm")
    ed.canvas._done()
    assert "*" in ed.windowTitle()
    saved = []
    ed.on_saved = saved.append
    assert ed.save() and saved == [p] and "L=12mm" in p.read_text() and not ed.doc.dirty
    # changed by another program: reload when nothing is lost, else ask
    time.sleep(0.01)
    p.write_text(src.read_text())
    ed.check_disk()
    assert ed.doc.symbols and "L=12mm" not in ed.doc.text()
    ed.doc.set_param(next(s for s in ed.doc.symbols if s.type == "MLIN"), "L", "13mm")
    time.sleep(0.01)
    p.write_text(src.read_text())
    monkeypatch.setattr(qt, "ask", lambda *a: False)
    assert not ed.save() and p.read_text() == src.read_text()
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *a: QtWidgets.QMessageBox.Cancel)
    assert not ed.may_drop() and ed.doc.dirty
    bad = tmp_path / "bad.kicad_sch"
    bad.write_text("(x")
    assert not ed.load(bad) and "error" in gui.shown and ed.doc.path == p


def test_main_window_follows_the_editor(gui, tmp_path, monkeypatch):
    from gem.gui import app
    monkeypatch.setattr(app, "CONFIG", tmp_path / "gui.json")
    if shutil.which("kicad-cli") is None:
        pytest.skip("kicad-cli not installed")
    p = Path(shutil.copy(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch", tmp_path))
    a = app.App(str(p))
    a.show()
    assert gui.wait(lambda: a.snap is not None)
    a.open_editor()
    e = a.tools["editor"]
    assert e.doc.path == p.resolve()
    s = next(s for s in e.doc.symbols if s.type == "MLIN")
    e.doc.set_param(s, "L", "12.5mm")
    e.canvas._done()
    assert a._unsaved_edits() is e
    a.snap = None
    assert e.save() and gui.wait(lambda: a.snap is not None) and a._unsaved_edits() is None
    assert "12.5mm" in p.read_text()
    a.close()
    assert not e.isVisible()


def test_use_in_gem_checks_and_makes_the_layout(gui, tmp_path, monkeypatch):
    """Use in GEM: check, then layout; again without a change; stops at errors; not lost while a job runs."""
    from gem.gui import app
    monkeypatch.setattr(app, "CONFIG", tmp_path / "gui.json")
    if shutil.which("kicad-cli") is None:
        pytest.skip("kicad-cli not installed")
    p = Path(shutil.copy(EXAMPLES / "V1_mlin50" / "V1_mlin50.kicad_sch", tmp_path))
    a = app.App()
    a.show()
    gui.wait(lambda: not a.loading)
    a.new_schematic()
    e = a.tools["editor"]
    assert e.load(p)
    done = []
    real = a._done
    monkeypatch.setattr(a, "_done", lambda rc: (done.append((a.job.action, rc)), real(rc)))
    idle = lambda n: lambda: len(done) >= n and not a.runner.busy and not a.loading                  # noqa: E731
    out = tmp_path / "V1_mlin50.gem"

    e.simulate()                                                # a schematic that the main window did not know
    assert gui.wait(idle(2)) and done == [("check", 0), ("layout", 0)]
    assert a.sch == p.resolve() and (out / "check.txt").is_file() and (out / "layout.png").is_file()
    assert a.nb.currentWidget() is a.img_layout

    line = lambda: next(s for s in e.doc.symbols if s.type == "MLIN")                                # noqa: E731
    e.doc.set_param(line(), "L", "12.5mm")                      # a change: saved, loaded once, both jobs with the new value
    e.canvas._done()
    n = a.load_id
    e.simulate()
    assert gui.wait(idle(4)) and done[2:] == [("check", 0), ("layout", 0)] and a.load_id == n + 1
    assert "L=12.5 mm" in (out / "check.txt").read_text()

    e.simulate()                                                # no change: not loaded again
    assert a.load_id == n + 1 and a.runner.busy
    gui.shown.clear()
    e.doc.set_param(line(), "L", "13mm")                        # while the job runs: told, and used the next time
    e.canvas._done()
    e.simulate()
    assert gui.shown == ["info"]
    assert gui.wait(idle(6)) and len(done) == 6
    e.simulate()
    assert gui.wait(idle(8)) and "L=13 mm" in (out / "check.txt").read_text()

    gui.shown.clear()
    e.doc.set_param(line(), "W", "0mm")                         # an error: reported, no layout
    e.canvas._done()
    e.simulate()
    assert gui.wait(lambda: bool(gui.shown)) and gui.wait(lambda: not a.loading and not a.runner.busy)
    assert gui.shown == ["error"] and a.nb.currentWidget() is a.txt_log and ("layout", 1) not in done
    a.close()

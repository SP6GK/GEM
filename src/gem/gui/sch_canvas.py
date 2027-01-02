"""Drawing surface of the schematic editor (spec §21.3): shows a gem.schematic.Document like KiCad does and edits it with the
mouse and KiCad's keys. Every change goes through the document, also while dragging, so what is seen is what is saved."""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import QPointF, QRectF, Qt

from ..schematic.document import GND, LABELS, Document, EditError, Node, Symbol, Transform, elbow, item_points, snap, value_tokens
from ..schematic.palette import start_value, step_value
from ..units import Kind
from .qt import ACCENT

BACK, GRID_DOT = QtGui.QColor("#14181b"), QtGui.QColor("#30373d")
WIRE, BODY, FILL, PIN = QtGui.QColor("#4fcf8f"), QtGui.QColor("#d9a066"), QtGui.QColor("#23292e"), QtGui.QColor("#d9a066")
TEXT, REF, LABEL, NOTE = QtGui.QColor("#dfe3e6"), QtGui.QColor("#6dc6ff"), QtGui.QColor("#f2d06b"), QtGui.QColor("#8d979f")
SEL, BAD = QtGui.QColor(ACCENT), QtGui.QColor("#ff6f61")
EM = 1.38                       # height of the Qt font for KiCad text of size 1
REF_PX = 100.0


def _font() -> QtGui.QFont:
    f = QtGui.QFont("DejaVu Sans")
    f.setPixelSize(int(REF_PX))
    return f


def text_width(text: str, size: float) -> float:
    return QtGui.QFontMetricsF(_font()).horizontalAdvance(text) * size * EM / REF_PX


@dataclass
class TextBox:
    """One line of text on the sheet: centre, size along / across the text, vertical (reads upwards)."""
    text: str
    x: float
    y: float
    w: float
    h: float
    vertical: bool
    size: float

    def rect(self, a: float = 0.0, b: float | None = None) -> QRectF:
        """Sheet rectangle of the part a..b (mm along the text)."""
        b = self.w if b is None else b
        if self.vertical:
            return QRectF(self.x - self.h / 2, self.y + self.w / 2 - b, self.h, b - a)
        return QRectF(self.x - self.w / 2 + a, self.y - self.h / 2, b - a, self.h)

    def part(self, i: int, j: int) -> QRectF:
        return self.rect(text_width(self.text[:i], self.size), text_width(self.text[:j], self.size))


def _effects(n: Node) -> tuple[float, str, str, bool]:
    """(size, horizontal, vertical justification, hidden)"""
    e = n.find("effects") or Node()
    font = e.find("font")
    size = font.find("size") if font is not None else None
    just = [str(a) for a in (e.find("justify") or Node())[1:]]
    hidden = "hide" in e or e.value("hide") == "yes" or n.value("hide") == "yes" or "hide" in n
    return (float(size[1]) if size is not None else 1.27, next((j for j in just if j in ("left", "right")), "center"),
            next((j for j in just if j in ("top", "bottom")), "center"), hidden)


def text_box(text: str, n: Node, t: Transform | None = None) -> TextBox:
    """Where KiCad draws the text of `n`. For a field of a symbol (t) the box is built in the frame of the symbol and then
    turned and mirrored with it; the text itself stays readable."""
    size, jh, jv, _ = _effects(n)
    at = n.find("at")
    angle = float(at[3]) if len(at) > 3 else 0.0
    w, h = text_width(text, size), size * 1.5
    x0 = {"left": 0.0, "center": -w / 2, "right": -w}[jh]
    y0 = {"top": 0.0, "center": -h / 2, "bottom": -h}[jv]
    corners = [(x0, y0), (x0 + w, y0 + h)]
    up = angle % 180 == 90
    if up:
        corners = [(y, -x) for x, y in corners]
    px, py = float(at[1]), float(at[2])
    if t is not None:                                       # local frame: y down, library: y up
        corners = [t.vec((x, -y)) for x, y in corners]
        up ^= t.swaps
    cx, cy = sum(c[0] for c in corners) / 2, sum(c[1] for c in corners) / 2
    return TextBox(text, px + cx, py + cy, w, h, up, size)


@dataclass
class Shape:
    """Graphics of a library symbol in its own frame (x right, y up)."""
    lines: QtGui.QPainterPath = field(default_factory=QtGui.QPainterPath)
    filled: QtGui.QPainterPath = field(default_factory=QtGui.QPainterPath)
    texts: list = field(default_factory=list)               # (text, x, y, size)
    pins: list = field(default_factory=list)                # (number, x, y, x of the inner end, y, show number)
    box: QRectF = field(default_factory=QRectF)


def _arc(a, m, b) -> list[tuple[float, float]]:
    """Points on the arc a-m-b."""
    (ax, ay), (bx, by), (cx, cy) = a, m, b
    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(d) < 1e-9:
        return [a, m, b]
    ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d
    uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d
    r, t0 = math.hypot(ax - ux, ay - uy), math.atan2(ay - uy, ax - ux)
    tm, t1 = (math.atan2(p[1] - uy, p[0] - ux) for p in (m, b))
    span = (t1 - t0) % (2 * math.pi)
    if (tm - t0) % (2 * math.pi) > span:
        span -= 2 * math.pi
    return [(ux + r * math.cos(t0 + span * k / 12), uy + r * math.sin(t0 + span * k / 12)) for k in range(13)]


def shape_of(s: Symbol, cache: dict) -> Shape:
    d = s.definition
    key = id(d)
    if key in cache:
        return cache[key][1]
    out = Shape()
    xy = lambda n: (float(n[1]), float(n[2]))                                                        # noqa: E731
    show = d is not None and not ("hide" in (d.find("pin_numbers") or ()) or (d.find("pin_numbers") or Node()).value("hide") == "yes")
    for u in s.units():
        for g in u:
            if not isinstance(g, Node):
                continue
            path, closed = QtGui.QPainterPath(), False
            if g.name == "rectangle":
                a, b = xy(g.find("start")), xy(g.find("end"))
                path.addRect(QRectF(QPointF(*a), QPointF(*b)).normalized())
            elif g.name == "circle":
                r = float(g.value("radius"))
                path.addEllipse(QPointF(*xy(g.find("center"))), r, r)
            elif g.name in ("polyline", "arc", "bezier"):
                pts = _arc(*(xy(g.find(k)) for k in ("start", "mid", "end"))) if g.name == "arc" else [xy(p) for p in g.find("pts").nodes("xy")]
                path.addPolygon(QtGui.QPolygonF([QPointF(*p) for p in pts]))
                closed = pts[0] == pts[-1]
            elif g.name == "text":
                out.texts.append((g[1], *xy(g.find("at")), _effects(g)[0]))
                continue
            elif g.name == "pin":
                x, y = xy(g.find("at"))
                a, ln = math.radians(float(g.find("at")[3])), float(g.value("length", 2.54))
                out.pins.append((g.value("number", ""), x, y, x + ln * math.cos(a), y + ln * math.sin(a), show))
                continue
            else:
                continue
            fill = str((g.find("fill") or Node()).value("type", "none"))
            if fill != "none" and (g.name in ("rectangle", "circle") or closed):
                out.filled.addPath(path)
            out.lines.addPath(path)
    out.box = out.lines.boundingRect()
    for _, x, y, x2, y2, _ in out.pins:
        out.box = out.box.united(QRectF(QPointF(x, y), QPointF(x2, y2)).normalized())
    cache[key] = (d, out)                                   # the definition is kept alive: its id stays unique
    return out


def qtransform(t: Transform) -> QtGui.QTransform:
    (a, b), (c, d) = t.vec((1, 0)), t.vec((0, 1))
    return QtGui.QTransform(a, b, c, d, t.x, t.y)


def draw_text(p: QtGui.QPainter, b: TextBox, color: QtGui.QColor) -> None:
    p.save()
    p.translate(b.x, b.y)
    if b.vertical:
        p.rotate(-90)
    k = b.size * EM / REF_PX
    p.scale(k, k)
    p.setFont(_font())
    p.setPen(color)
    w = b.w / k + 20
    p.drawText(QRectF(-w / 2, -REF_PX, w, 2 * REF_PX), Qt.AlignCenter, b.text)
    p.restore()


def draw_symbol(p: QtGui.QPainter, s: Symbol, cache: dict, pen: QtGui.QColor = BODY, width: float = 0.2, numbers: bool = True) -> None:
    sh, t = shape_of(s, cache), s.t
    m = qtransform(t)
    p.setPen(QtGui.QPen(pen, width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
    if not sh.filled.isEmpty():
        p.fillPath(m.map(sh.filled), FILL)
    p.setBrush(Qt.NoBrush)
    p.drawPath(m.map(sh.lines))
    for num, x, y, x2, y2, show in sh.pins:
        a, b = m.map(QPointF(x, y)), m.map(QPointF(x2, y2))
        p.drawLine(a, b)
        if numbers and show and a != b:
            c = (a + b) / 2
            vert = abs(a.x() - b.x()) < abs(a.y() - b.y())
            c += QPointF(-0.65, 0) if vert else QPointF(0, -0.65)
            draw_text(p, TextBox(num, c.x(), c.y(), text_width(num, 0.8), 1.0, vert, 0.8), NOTE)
    for text, x, y, size in sh.texts:
        c = m.map(QPointF(x, y))
        draw_text(p, TextBox(text, c.x(), c.y(), text_width(text, size), size, t.swaps, size), pen)


def thumbnail(kind: str, cache: dict, width: int = 54, height: int = 26, ratio: float = 1.0) -> QtGui.QPixmap:
    """Picture of a part for the list of parts."""
    d = Document.new(template=False)
    s = d.add_symbol(kind, (0, 0))
    m = qtransform(s.t).mapRect(shape_of(s, cache).box).adjusted(-0.4, -0.4, 0.4, 0.4)
    pm = QtGui.QPixmap(round(width * ratio), round(height * ratio))
    pm.setDevicePixelRatio(ratio)
    pm.fill(Qt.transparent)
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    k = min(width / max(m.width(), 6), height / max(m.height(), 4))
    p.translate(width / 2, height / 2)
    p.scale(k, k)
    p.translate(-m.center())
    draw_symbol(p, s, cache, width=1.2 / k, numbers=False)
    p.end()
    return pm


@dataclass
class Hit:
    kind: str                                               # "param", "ref", "field", "symbol", "pin", "wire", "label", "text"
    uid: str = ""
    name: str = ""                                          # parameter or field
    rect: QRectF | None = None
    at: tuple[float, float] | None = None                   # of a pin


class SchCanvas(QtWidgets.QWidget):
    selection = QtCore.Signal()                             # the selection changed
    changed = QtCore.Signal()                               # the document changed
    hint = QtCore.Signal(str)                               # text for the status line
    properties = QtCore.Signal()                            # the user wants the properties

    def __init__(self, doc: Document):
        super().__init__()
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMouseTracking(True)
        self.setMinimumSize(320, 240)
        self.cache: dict = {}
        self.scale, self.origin = 5.0, QPointF(0, 0)         # px per mm, sheet point at the top left corner
        self.sel: set[str] = set()
        self.mode = "select"                                # select, wire, place, label, text
        self.hover: Hit | None = None
        self.clip: tuple[list, dict, tuple[float, float]] | None = None
        self.editor: QtWidgets.QLineEdit | None = None
        self._fitted = False
        self._reset()
        self.set_document(doc)

    def _reset(self):
        self.press: QPointF | None = None                    # position of the button press on the widget
        self.press_hit: Hit | None = None
        self.drag = ""                                       # what the pressed mouse does: move, field, box, pan
        self.points: list[tuple[float, float]] = []          # corners of the wire being drawn
        self.flip = False                                    # other direction of its elbow
        self.cursor: tuple[float, float] = (0.0, 0.0)        # snapped cursor
        self.make = None                                     # place mode: function(at) that adds the new items
        self.turns: list[str] = []

    def set_document(self, doc: Document):
        self.cancel()
        self.doc, self.sel = doc, set()
        self.errors: dict[str, str] = {}
        self._fitted = False
        self.refresh()
        self.selection.emit()

    def refresh(self):
        """After every change of the document."""
        self.errors = {s.uuid: e for s in self.doc.symbols if (e := s.error())}
        self.update()

    def _done(self):
        alive = {n.value("uuid") for n in self.doc.root if isinstance(n, Node)}
        if not self.sel <= alive:
            self.sel &= alive
            self.selection.emit()
        self.refresh()
        self.changed.emit()

    # ---- view
    def to_sheet(self, p) -> tuple[float, float]:
        return p.x() / self.scale + self.origin.x(), p.y() / self.scale + self.origin.y()

    def to_widget(self, p) -> QPointF:
        return QPointF((p[0] - self.origin.x()) * self.scale, (p[1] - self.origin.y()) * self.scale)

    def _rect_to_widget(self, r: QRectF) -> QRectF:
        return QRectF(self.to_widget((r.left(), r.top())), self.to_widget((r.right(), r.bottom())))

    def extent(self) -> QRectF:
        r = QRectF()
        for s in self.doc.symbols:
            r = r.united(self.body(s))
            for _, b in self.fields(s):
                r = r.united(b.rect())
        for n in self.doc.root:
            if isinstance(n, Node) and n.name in ("wire", *LABELS):
                for p in item_points(n):
                    r = r.united(QRectF(p[0] - 1, p[1] - 1, 2, 2))
            elif isinstance(n, Node) and n.name == "text":
                for b in self.text_lines(n):
                    r = r.united(b.rect())
        return r if not r.isEmpty() else QRectF(0, 0, 150, 100)

    def fit(self):
        r = self.extent().adjusted(-4, -4, 4, 4)
        r = r.united(QRectF(r.left(), r.top(), 190, 105))    # room to draw on a new sheet
        self.scale = min(max(min(self.width() / r.width(), self.height() / r.height()), 0.5), 12.0)
        c = r.center()
        self.origin = QPointF(c.x() - self.width() / 2 / self.scale, c.y() - self.height() / 2 / self.scale)
        self._fitted = True
        self.update()

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if not self._fitted or e.oldSize().isEmpty():
            self.fit()

    def show_symbol(self, uid: str):
        """Select a part and bring it into view."""
        s = self.doc.symbol(uid)
        if s is None:
            return
        self.select({s.uuid})
        p = self.to_widget((s.t.x, s.t.y))
        if not QRectF(self.rect()).adjusted(40, 40, -40, -40).contains(p):
            self.origin = QPointF(s.t.x - self.width() / 2 / self.scale, s.t.y - self.height() / 2 / self.scale)
            self.update()

    def select(self, uids: set[str]):
        if uids != self.sel:
            self.sel = set(uids)
            self.selection.emit()
        self.update()

    def selected(self) -> list[Symbol]:
        return [s for s in self.doc.symbols if s.uuid in self.sel]

    # ---- geometry of the items
    def body(self, s: Symbol) -> QRectF:
        return self.doc.memo("body", s.node, lambda: self._body(s))

    def _body(self, s: Symbol) -> QRectF:
        return qtransform(s.t).mapRect(shape_of(s, self.cache).box)

    def fields(self, s: Symbol) -> list[tuple[str, TextBox]]:
        return self.doc.memo("fields", s.node, lambda: self._field_boxes(s))

    def _field_boxes(self, s: Symbol) -> list[tuple[str, TextBox]]:
        out = []
        for p in s.node.nodes("property"):
            if len(p) > 2 and p[2] and not _effects(p)[3] and not (p[1] == "Reference" and s.ref.startswith("#")):
                out.append((p[1], text_box(p[2], p, s.t)))
        return out

    @staticmethod
    def text_lines(n: Node) -> list[TextBox]:
        lines = n[1].split("\n")
        out = []
        for k, ln in enumerate(lines):
            b = text_box(ln, n)
            b.y += (k - (len(lines) - 1) / 2) * b.size * 1.62
            out.append(b)
        return out

    @staticmethod
    def label_box(n: Node) -> TextBox:
        b = text_box(n[1], n)
        if b.vertical:
            b.x -= 0.3
        else:
            b.y -= 0.3
        return b

    def param_rects(self, s: Symbol) -> list[tuple[str, str, QRectF]]:
        """[(parameter, its text, rectangle)] of the values that can be clicked."""
        return self.doc.memo("params", s.node, lambda: self._param_rects(s))

    def _param_rects(self, s: Symbol) -> list[tuple[str, str, QRectF]]:
        if s.cls is None:
            return []
        for name, b in self.fields(s):
            if name == "Value":
                if s.cls.name in ("R", "L", "C"):
                    return [("_value", b.text, b.rect())]
                return [(k, v, b.part(i, max(j, i + 1))) for k, v, (i, j) in value_tokens(b.text)]
        return []

    def hit(self, p: tuple[float, float]) -> Hit | None:
        q, tol = QPointF(*p), 6 / self.scale
        for s in reversed(self.doc.symbols):
            for name, v, r in self.param_rects(s):
                if r.contains(q):
                    return Hit("param", s.uuid, name, r)
            for name, b in self.fields(s):
                if b.rect().contains(q):
                    return Hit("ref" if name == "Reference" else "field", s.uuid, name, b.rect())
        for s in self.doc.symbols:
            for k, at in s.pins().items():
                if math.dist(at, p) <= tol and not s.is_power:
                    return Hit("pin", s.uuid, k, at=at)
        for n, _ in self.doc.labels():
            b = self.label_box(n)
            if b.rect().adjusted(-0.2, -0.2, 0.2, 0.4).contains(q):
                return Hit("label", n.value("uuid"), rect=b.rect())
        best = [(r.width() * r.height(), s.uuid) for s in self.doc.symbols if (r := self.body(s).adjusted(-0.5, -0.5, 0.5, 0.5)).contains(q)]
        if best:
            return Hit("symbol", min(best)[1])
        for n, a, b in self.doc.wires():
            length = math.dist(a, b) or 1.0
            u = min(1.0, max(0.0, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / length ** 2))
            if math.dist(p, (a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1]))) <= tol:
                return Hit("wire", n.value("uuid"))
        for n in self.doc.root.nodes("text"):
            if any(b.rect().contains(q) for b in self.text_lines(n)):
                return Hit("text", n.value("uuid"))
        return None

    def snapped(self, p: tuple[float, float]) -> tuple[float, float]:
        """Nearest pin or wire end close to the cursor, else the grid."""
        pts = [q for s in self.doc.symbols for q in s.pins().values()] + [q for _, a, b in self.doc.wires() for q in (a, b)]
        near = min(((math.dist(p, q), q) for q in pts), default=(math.inf, None))
        return near[1] if near[0] <= max(8 / self.scale, 0.7) else snap(p)

    # ---- painting
    def paintEvent(self, _e):
        p = QtGui.QPainter(self)
        p.fillRect(self.rect(), BACK)
        self._grid(p)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.scale(self.scale, self.scale)
        p.translate(-self.origin)
        for n in self.doc.root.nodes("text"):
            for b in self.text_lines(n):
                draw_text(p, b, SEL if n.value("uuid") in self.sel else NOTE)
        for n, a, b in self.doc.wires():
            p.setPen(QtGui.QPen(SEL if n.value("uuid") in self.sel else WIRE, 0.2, Qt.SolidLine, Qt.RoundCap))
            p.drawLine(QPointF(*a), QPointF(*b))
        p.setPen(Qt.NoPen)
        p.setBrush(WIRE)
        for _, a in self.doc.junctions():
            p.drawEllipse(QPointF(*a), 0.45, 0.45)
        for s in self.doc.symbols:
            on = s.uuid in self.sel
            draw_symbol(p, s, self.cache, SEL if on else BAD if s.uuid in self.errors else BODY, 0.32 if on else 0.2)
            self._fields(p, s, on)
        for n, _ in self.doc.labels():
            draw_text(p, self.label_box(n), SEL if n.value("uuid") in self.sel else LABEL)
        p.setBrush(Qt.NoBrush)
        p.setPen(QtGui.QPen(BAD, 0.15))
        for _, _, a in self.doc.open_pins():
            p.drawRect(QRectF(a[0] - 0.45, a[1] - 0.45, 0.9, 0.9))
        for _, a in self.doc.no_connects():
            p.drawLine(QPointF(a[0] - 0.6, a[1] - 0.6), QPointF(a[0] + 0.6, a[1] + 0.6))
            p.drawLine(QPointF(a[0] - 0.6, a[1] + 0.6), QPointF(a[0] + 0.6, a[1] - 0.6))
        if self.mode == "wire":
            p.setPen(QtGui.QPen(SEL, 0.25, Qt.SolidLine, Qt.RoundCap))
            for a, b in self._wire_path():
                p.drawLine(QPointF(*a), QPointF(*b))
            p.setBrush(SEL)
            p.drawEllipse(QPointF(*self.cursor), 0.4, 0.4)
        if self.drag == "box":
            a, b = self.to_sheet(self.press), self.to_sheet(self.mouse)
            p.setPen(QtGui.QPen(SEL, 0))
            p.setBrush(QtGui.QColor(232, 101, 31, 30))
            p.drawRect(QRectF(QPointF(*a), QPointF(*b)).normalized())
        p.end()

    def _grid(self, p):
        step = 2.54
        while step * self.scale < 9:
            step *= 2
        p.setPen(QtGui.QPen(GRID_DOT, 1.6))
        x0, y0 = self.to_sheet(QPointF(0, 0))
        x1, y1 = self.to_sheet(QPointF(self.width(), self.height()))
        pts = [self.to_widget((i * step, j * step)) for i in range(math.ceil(x0 / step), math.floor(x1 / step) + 1)
               for j in range(math.ceil(y0 / step), math.floor(y1 / step) + 1)]
        p.drawPoints(pts)

    def _fields(self, p, s: Symbol, on: bool):
        h = self.hover if self.hover and self.hover.uid == s.uuid else None
        if h and h.kind in ("param", "ref") and h.rect is not None and self.mode == "select" and not self.drag:
            p.fillRect(h.rect, QtGui.QColor(232, 101, 31, 90))
        values = self.param_rects(s)
        for name, b in self.fields(s):
            draw_text(p, b, SEL if on else REF if name == "Reference" else TEXT)
        p.setPen(QtGui.QPen(QtGui.QColor(232, 101, 31, 130), 0.1))      # a line under every value that can be edited
        for _, _, r in values:
            if any(b.vertical for n, b in self.fields(s) if n == "Value"):
                p.drawLine(r.topRight(), r.bottomRight())
            else:
                p.drawLine(r.bottomLeft(), r.bottomRight())

    # ---- modes
    def cancel(self):
        """Escape: leave the mode, drop what is not finished."""
        if self.editor is not None:
            self._close_editor()
        if hasattr(self, "doc") and (self.make or self.drag in ("move", "field")):
            self.doc.rollback()
            self.refresh()
            self.changed.emit()
        self._reset()
        self._set_mode("select")

    def _set_mode(self, mode: str):
        self.mode = mode
        self.setCursor(Qt.ArrowCursor if mode == "select" else Qt.CrossCursor)
        self.hint.emit({"wire": "Wire: click the corners; a click on a pin or wire, a double click or Enter ends it; / changes the "
                                "bend; Esc cancels", "place": "Click to place; R turns, X / Y mirrors, Esc cancels"}.get(mode, ""))
        self.update()

    def start_place(self, kind: str):
        """The new part follows the cursor until a click."""
        self.cancel()
        value = start_value(self.doc, kind)
        self._follow(lambda at: [self.doc.add_symbol(kind, at, value=value).uuid], f"add {kind}")

    def start_paste(self):
        if self.clip:
            self.cancel()
            items, lib, ref = self.clip
            self._follow(lambda at: self.doc.paste(items, (at[0] - ref[0], at[1] - ref[1]), lib), "paste")

    def start_move(self):
        """Key M: the selection follows the cursor until a click."""
        uids = set(self.sel)
        if uids:
            p0 = snap(self.to_sheet(self.mapFromGlobal(QtGui.QCursor.pos())))
            self.cancel()
            self.sel = uids

            def move(at):
                self.doc.move(uids, (at[0] - p0[0], at[1] - p0[1]))
                return list(uids)
            self._follow(move, "move")

    def start_label(self, name: str):
        self.cancel()

        def add(at):
            pins = [(s, k) for s in self.doc.symbols for k, q in s.pins().items() if q == at]
            left = bool(pins) and at[0] < pins[0][0].t.x
            return [self.doc.add_label(name, at, 180 if left else 0).value("uuid")]
        self._follow(add, "add label")

    def start_text(self, text: str):
        self.cancel()
        self._follow(lambda at: [self.doc.add_text(text, at).value("uuid")], "add text")

    def _follow(self, make, what: str):
        self.make, self.turns = make, []
        self.doc.begin(what)
        self._set_mode("place")
        p = self.mapFromGlobal(QtGui.QCursor.pos())
        self._place_at(snap(self.to_sheet(p if self.rect().contains(p) else self.rect().center())))
        self.setFocus()

    def _place_at(self, at):
        self.cursor = at
        self.doc.restart()
        try:
            uids = self.make(at)
        except EditError as e:
            self.cancel()
            self.hint.emit(str(e))
            return
        centre = at if len(uids) > 1 else None
        for t in self.turns:
            if t in ("ccw", "cw"):
                self.doc.rotate(uids, centre, t == "cw")
            else:
                self.doc.mirror(uids, t, centre)
        self.sel = set(uids)
        self.refresh()
        self.changed.emit()

    def _place_done(self):
        self.make = None
        self.doc.commit()
        sel = self.sel
        self._reset()
        self._set_mode("select")
        self.sel = set()
        self.select(sel)
        self._done()

    def start_wire(self, at: tuple[float, float] | None = None):
        self.cancel()
        self._set_mode("wire")
        self.points = [at] if at else []
        self.setFocus()

    def _wire_path(self) -> list:
        pts = self.points
        out = [s for a, b in zip(pts, pts[1:]) for s in [(a, b)]]
        return out + (elbow(pts[-1], self.cursor, not self._vertical_first()) if pts else [])

    def _vertical_first(self) -> bool:
        """The wire leaves a pin in the direction of the pin; later corners alternate."""
        a, up = self.points[-1], False
        if len(self.points) > 1:
            b = self.points[-2]
            up = a[1] == b[1] and a[0] != b[0]
        else:
            for s in self.doc.symbols:
                sh = shape_of(s, self.cache)
                for (_, x, y, x2, y2, _), q in zip(sh.pins, s.pins().values()):
                    if q == a:
                        d = s.t.vec((x2 - x, y2 - y))
                        up = abs(d[1]) > abs(d[0])
        return up != self.flip

    def _wire_click(self, end: bool = False):
        c = self.cursor
        if not self.points:
            self.points = [c]
        elif c != self.points[-1]:
            self.points += [b for _, b in elbow(self.points[-1], c, not self._vertical_first())]
            self.flip = False
            end = end or self.doc.attached(c)
        else:
            end = True
        if end:
            pts = self.points
            self._reset()
            if len(pts) > 1:
                self.doc.connect(pts)
                self._set_mode("wire")                       # ready for the next wire
                self._done()
            else:
                self._set_mode("select")
        self.update()

    # ---- mouse
    def mousePressEvent(self, e):
        self.setFocus()
        self._close_editor(commit=True)
        self.mouse = e.position()
        p = self.to_sheet(e.position())
        if e.button() == Qt.MiddleButton:
            self.press, self.drag, self.pan0 = e.position(), "pan", QPointF(self.origin)
            return
        if e.button() == Qt.RightButton:
            if self.mode != "select":
                self._wire_click(end=True) if self.mode == "wire" and self.points else self.cancel()
            else:
                h = self.hit(p)
                if h and h.uid not in self.sel:
                    self.select({h.uid})
                self._menu(e.globalPosition().toPoint(), h)
            return
        if e.button() != Qt.LeftButton:
            return
        if self.mode == "wire":
            self.cursor = self.snapped(p)
            self._wire_click()
        elif self.mode == "place":
            self._place_at(snap(p))
            if self.make:
                self._place_done()
        else:
            self.press, self.press_hit = e.position(), self.hit(p)

    def mouseMoveEvent(self, e):
        self.mouse = e.position()
        p = self.to_sheet(e.position())
        if self.drag == "pan":
            d = (e.position() - self.press) / self.scale
            self.origin = self.pan0 - d
            self.update()
        elif self.mode == "wire":
            self.cursor = self.snapped(p)
            self.update()
        elif self.mode == "place":
            if snap(p) != self.cursor:
                self._place_at(snap(p))
        elif self.press is not None:
            self._drag_to(p, e.modifiers())
        else:
            h = self.hit(p)
            if h != self.hover:
                self.hover = h
                self.setCursor(Qt.IBeamCursor if h and h.kind in ("param", "ref") else Qt.CrossCursor if h and h.kind == "pin" else Qt.ArrowCursor)
                self._explain(h)
                self.update()

    def _explain(self, h: Hit | None):
        s = self.doc.symbol(h.uid) if h else None
        if s is None:
            self.hint.emit("")
        elif h.kind == "param":
            pr = s.cls.param(h.name)
            doc = f" ({pr.doc})" if pr and pr.doc else ""
            self.hint.emit(f"{s.ref} {'value' if h.name == '_value' else h.name}{doc}: click to edit, Ctrl + wheel to tune")
        elif h.kind == "pin":
            self.hint.emit(f"{s.ref} pin {h.name}: click to start a wire")
        else:
            self.hint.emit(f"{s.ref}: {self.errors.get(s.uuid) or (s.cls.description if s.cls else s.value)}")

    def _drag_to(self, p, mods):
        if not self.drag:
            if (self.mouse - self.press).manhattanLength() < 5:
                return
            h = self.press_hit
            if h is None or h.kind == "pin" and h.uid not in self.sel:
                self.drag = "box" if h is None else ""
                if h is not None:                            # a wire pulled out of a pin
                    self.press = None
                    self.start_wire(h.at)
                    return
            else:
                self.drag = "field" if h.kind in ("param", "ref", "field") else "move"
                if self.drag == "move" and h.uid not in self.sel:
                    self.select({h.uid})
                self.doc.begin("move")
                self.last = None
        if self.drag == "box":
            self.update()
            return
        a, g = self.to_sheet(self.press), 1.27 if self.drag == "move" else 0.635
        d = snap((p[0] - a[0], p[1] - a[1]), g)
        if d == self.last:
            return
        self.last = d
        self.doc.restart()
        if self.drag == "move":
            self.doc.move(self.sel, d)
        else:
            s = self.doc.symbol(self.press_hit.uid)
            self.doc.move_field(s, "Value" if self.press_hit.kind == "param" else self.press_hit.name, d)
        self.refresh()
        self.changed.emit()

    def mouseReleaseEvent(self, e):
        if self.drag == "pan":
            self.drag, self.press = "", None
            return
        if e.button() != Qt.LeftButton or self.press is None:
            return
        drag, h, mods = self.drag, self.press_hit, e.modifiers()
        a, b = self.to_sheet(self.press), self.to_sheet(e.position())
        self.press, self.drag, self.press_hit, self.hover = None, "", None, None
        add = bool(mods & (Qt.ShiftModifier | Qt.ControlModifier))
        if drag in ("move", "field"):
            self.doc.commit()
            self._done()
        elif drag == "box":
            r = QRectF(QPointF(*a), QPointF(*b)).normalized()
            inside = {s.uuid for s in self.doc.symbols if (r.contains(self.body(s)) if b[0] >= a[0] else r.intersects(self.body(s)))}
            inside |= {n.value("uuid") for n in self.doc.root if isinstance(n, Node) and n.name in ("wire", "text", *LABELS)
                       and all(r.contains(QPointF(*q)) for q in item_points(n))}
            self.select(self.sel | inside if add else inside)
        elif h is None:
            self.select(self.sel if add else set())
        elif h.kind == "pin" and not add:
            self.start_wire(h.at)
        else:
            self.select(self.sel ^ {h.uid} if add else {h.uid})
            if h.kind in ("param", "ref") and not add:
                self.edit_value(h.uid, h.name if h.kind == "param" else "Reference")

    def mouseDoubleClickEvent(self, e):
        if self.mode == "wire":
            self._wire_click(end=True)
            return
        h = self.hit(self.to_sheet(e.position()))
        if h and h.kind in ("label", "text"):
            self.edit_text(h.uid)
        elif h and h.kind in ("symbol", "field"):
            self.properties.emit()

    def wheelEvent(self, e):
        n = e.angleDelta().y() / 120
        h = self.hit(self.to_sheet(e.position())) if e.modifiers() & Qt.ControlModifier else None
        if h and h.kind == "param" and self.mode == "select" and n:
            self.step_param(h.uid, h.name, 1 if n > 0 else -1, bool(e.modifiers() & Qt.ShiftModifier))
            return
        self._close_editor(commit=True)
        at = self.to_sheet(e.position())
        self.scale = min(max(self.scale * 1.2 ** n, 0.5), 60.0)
        self.origin = QPointF(at[0] - e.position().x() / self.scale, at[1] - e.position().y() / self.scale)
        self.update()

    def _menu(self, at: QtCore.QPoint, h: Hit | None):
        m = QtWidgets.QMenu(self)
        if self.sel:
            for text, key in (("Rotate\tR", "r"), ("Mirror left-right\tX", "x"), ("Mirror top-bottom\tY", "y"), ("Move\tM", "m"),
                              ("Duplicate\tCtrl+D", "dup"), ("Delete\tDel", "del")):
                m.addAction(text, lambda key=key: self.command(key))
            if h and h.kind in ("label", "text"):
                m.addAction("Edit text…", lambda: self.edit_text(h.uid))
            if self.selected():
                m.addAction("Properties\tE", self.properties.emit)
            m.addSeparator()
        m.addAction("Wire\tW", self.start_wire)
        m.addAction("Ground\tP", lambda: self.start_place(GND))
        m.addAction("Fit view\tHome", self.fit)
        m.exec(at)

    # ---- keys
    def keyPressEvent(self, e):
        k, ctrl = e.key(), bool(e.modifiers() & Qt.ControlModifier)
        shift = bool(e.modifiers() & Qt.ShiftModifier)
        if ctrl:
            name = {Qt.Key_Z: "redo" if shift else "undo", Qt.Key_Y: "redo", Qt.Key_C: "copy", Qt.Key_X: "cut", Qt.Key_V: "paste",
                    Qt.Key_D: "dup", Qt.Key_A: "all"}.get(k)
        else:
            name = {Qt.Key_R: "r_cw" if shift else "r", Qt.Key_X: "x", Qt.Key_Y: "y", Qt.Key_M: "m", Qt.Key_G: "m", Qt.Key_W: "w", Qt.Key_L: "l",
                    Qt.Key_P: "gnd", Qt.Key_T: "t", Qt.Key_Delete: "del", Qt.Key_Backspace: "del", Qt.Key_Escape: "esc", Qt.Key_Home: "fit", Qt.Key_F: "fit",
                    Qt.Key_Slash: "flip", Qt.Key_Return: "enter", Qt.Key_Enter: "enter", Qt.Key_E: "props"}.get(k)
        if name is None:
            super().keyPressEvent(e)
            return
        self.command(name)

    def command(self, name: str):
        d = self.doc
        turn = {"r": "ccw", "r_cw": "cw", "x": "y", "y": "x"}.get(name)          # KiCad: X flips left-right
        if name == "esc":
            if self.mode == "wire" and self.points:
                self.points = []
                self.update()
            elif self.mode != "select" or self.drag:
                self.cancel()
            else:
                self.select(set())
        elif turn and self.mode == "place":
            self.turns.append(turn)
            self._place_at(self.cursor)
        elif turn and self.sel and not self.drag:
            d.rotate(self.sel, clockwise=turn == "cw") if turn in ("cw", "ccw") else d.mirror(self.sel, turn)
            self._done()
        elif name == "flip" and self.mode == "wire":
            self.flip = not self.flip
            self.update()
        elif name == "enter":
            if self.mode == "wire" and self.points:
                self._wire_click(end=True)
            elif self.mode == "place":
                self._place_done()
            elif self.selected():
                self.properties.emit()
        elif name == "fit":
            self.fit()
        elif self.drag or turn or name == "flip":
            return
        elif name in ("undo", "redo"):
            self.cancel()
            what = d.undo() if name == "undo" else d.redo()
            self._done()
            self.hint.emit(f"{name}: {what}" if what else f"nothing to {name}")
        elif name == "w":
            p = self.mapFromGlobal(QtGui.QCursor.pos())
            h = self.hit(self.to_sheet(p)) if self.rect().contains(p) else None
            self.start_wire(h.at if h and h.kind == "pin" else None)
        elif name in ("l", "t"):
            self.ask_text(name == "l")
        elif name == "gnd":
            self.start_place(GND)
        elif name == "m":
            self.start_move()
        elif name == "all":
            self.cancel()
            self.select({n.value("uuid") for n in d.root if isinstance(n, Node) and n.name in ("symbol", "wire", "text", *LABELS)})
        elif name in ("copy", "cut", "dup") and self.sel:
            pts = [q for n in d.root if isinstance(n, Node) and n.value("uuid") in self.sel for q in item_points(n)]
            items = d.copy_items(self.sel)
            if items:
                self.clip = (items, dict(d.lib), snap((min(q[0] for q in pts), min(q[1] for q in pts))))
            if name == "cut":
                d.delete(self.sel)
                self._done()
            elif name == "dup":
                self.start_paste()
        elif name == "paste":
            self.start_paste()
        elif name == "del" and self.sel:
            self.cancel()
            d.delete(self.sel)
            self._done()
        elif name == "props" and self.selected():
            self.properties.emit()

    # ---- texts
    def ask_text(self, label: bool, text: str = "") -> None:
        t, ok = QtWidgets.QInputDialog.getText(self, "GEM", "Net name (GND = ground)" if label else "Text", text=text)
        if ok and t.strip():
            self.start_label(t.strip()) if label else self.start_text(t)

    def edit_text(self, uid: str):
        n = self.doc.by_uuid(uid)
        t, ok = QtWidgets.QInputDialog.getMultiLineText(self, "GEM", "Text", n[1]) if n.name == "text" else \
            QtWidgets.QInputDialog.getText(self, "GEM", "Net name", text=n[1])
        if ok and t.strip():
            try:
                self.doc.set_text(uid, t)
            except EditError as e:
                self.hint.emit(str(e))
            self._done()

    # ---- editing a value in place
    def edit_value(self, uid: str, name: str):
        """Input field over one value (parameter name, '_value' or 'Reference')."""
        self._close_editor()
        s = self.doc.symbol(uid)
        if name == "Reference":
            text, rect = s.ref, next(b.rect() for n, b in self.fields(s) if n == "Reference")
        else:
            text, rect = next(((v, r) for k, v, r in self.param_rects(s) if k == name), (None, None))
            if rect is None:
                return
        r = self._rect_to_widget(rect)
        ed = self.editor = QtWidgets.QLineEdit(text, self)
        ed.target = (uid, name)
        w = max(80, int(r.width()) + 30)
        x = min(max(0, int(r.center().x() - w / 2 if r.height() > r.width() else r.left() - 6)), max(0, self.width() - w))
        ed.setGeometry(x, int(r.center().y()) - 13, w, 26)
        ed.setStyleSheet(f"border: 1px solid {ACCENT};")
        ed.installEventFilter(self)
        ed.selectAll()
        ed.show()
        ed.setFocus()

    def eventFilter(self, obj, e):
        if obj is self.editor and e.type() == QtCore.QEvent.KeyPress:
            k = e.key()
            if k == Qt.Key_Escape:
                self._close_editor()
            elif k in (Qt.Key_Return, Qt.Key_Enter):
                self._close_editor(commit=True)
            elif k in (Qt.Key_Tab, Qt.Key_Backtab):
                self._next_value(-1 if k == Qt.Key_Backtab else 1)
            elif k in (Qt.Key_Up, Qt.Key_Down):
                uid, name = obj.target
                self._apply(uid, name, obj.text())
                self.step_param(uid, name, 1 if k == Qt.Key_Up else -1, bool(e.modifiers() & Qt.ShiftModifier))
                s = self.doc.symbol(uid)
                obj.setText(s.ref if name == "Reference" else s.params().get(name, obj.text()))
            else:
                return False
            return True
        if obj is self.editor and e.type() == QtCore.QEvent.FocusOut:
            QtCore.QTimer.singleShot(0, lambda: self.editor is obj and self._close_editor(commit=True))
        return super().eventFilter(obj, e)

    def _next_value(self, step: int):
        uid, name = self.editor.target
        self._close_editor(commit=True)
        names = ["Reference", *(k for k, *_ in self.param_rects(self.doc.symbol(uid)))]
        if name in names:
            self.edit_value(uid, names[(names.index(name) + step) % len(names)])

    def _close_editor(self, commit: bool = False):
        ed, self.editor = self.editor, None
        if ed is None:
            return
        uid, name = ed.target
        text = ed.text()
        ed.hide()
        ed.deleteLater()
        self.setFocus()
        if commit:
            self._apply(uid, name, text)

    def _apply(self, uid: str, name: str, text: str):
        s = self.doc.symbol(uid)
        if s is None or not text.strip():
            return
        try:
            if name == "Reference":
                if text.strip() != s.ref:
                    self.doc.set_ref(s, text)
                    self._done()
            elif text.strip() != s.params().get(name):
                self.doc.set_param(s, name, text)
                self._done()
                err = self.errors.get(uid)
                if err:
                    self.hint.emit(f"{s.ref}: {err}")
        except EditError as e:
            self.hint.emit(str(e))

    def step_param(self, uid: str, name: str, n: int, fine: bool = False):
        s = self.doc.symbol(uid)
        text = s.params().get(name)
        if text is None:
            return
        pr = s.cls.param(name)
        new = step_value(text, n, pr.kind if pr else Kind.NUMBER, fine)
        if new != text:
            self.doc.set_param(s, name, new)
            self._done()
            self.hint.emit(f"{s.ref} {'' if name == '_value' else name + '='}{new}")

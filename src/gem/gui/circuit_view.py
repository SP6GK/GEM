"""Small circuit drawings for the calculators (QPainter): ladders of series / shunt parts, bridged tee, resistive splitters.
A part can be clicked (signal `picked` with its index); the active one is drawn in the accent colour."""
from __future__ import annotations

from dataclasses import dataclass

from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import QPointF, QRectF, Qt

from . import qt


@dataclass
class Item:
    """One part: how 'series' | 'shunt' | 'bridge' (over the two parts beside it), kind R L C."""
    how: str
    kind: str
    name: str
    text: str


def draw_part(p: QtGui.QPainter, kind: str, a: QPointF, b: QPointF) -> None:
    """R, L or C between two points (horizontal or vertical), body centred."""
    v = b - a
    n = (v.x() ** 2 + v.y() ** 2) ** 0.5
    p.save()
    p.translate(a)
    p.rotate(QtCore.QLineF(a, b).angle() * -1)
    h = {"R": 17, "L": 20, "C": 4}[kind]
    m = n / 2
    p.drawLine(QPointF(0, 0), QPointF(m - h, 0))
    p.drawLine(QPointF(m + h, 0), QPointF(n, 0))
    if kind == "R":
        p.drawRect(QRectF(m - h, -6, 2 * h, 12))
    elif kind == "C":
        for x in (-h, h):
            p.drawLine(QPointF(m + x, -12), QPointF(m + x, 12))
    else:
        path = QtGui.QPainterPath(QPointF(m - h, 0))
        for k in range(4):
            path.arcTo(QRectF(m - h + k * h / 2, -h / 4, h / 2, h / 2), 180, -180)
        p.drawPath(path)
    p.restore()


def ground(p: QtGui.QPainter, at: QPointF) -> None:
    for k, w in enumerate((10, 6, 2)):
        p.drawLine(at + QPointF(-w, 4 * k), at + QPointF(w, 4 * k))


class CircuitView(QtWidgets.QWidget):
    picked = QtCore.Signal(int)

    def __init__(self, height: int = 190):
        super().__init__()
        self.setMinimumHeight(height)
        self.setMouseTracking(True)
        self.left, self.right, self.items, self.active, self.mode = "", "", [], None, "ladder"
        self.areas: list[tuple[QRectF, int]] = []
        self.empty, self.clickable = "", False

    def show_ladder(self, left: str, right: str, items: list[Item], active: int | None = None) -> None:
        """Parts from the left port to the right port; a 'bridge' item spans the series parts before and after it."""
        self.mode, self.left, self.right, self.items, self.active = "ladder", left, right, items, active
        self.update()

    def show_splitter(self, kind: str, n: int, z: str, r: str) -> None:
        self.mode, self.left, self.right, self.items, self.active = kind, z, str(n), [Item("series", "R", "R", r)], None
        self.update()

    def clear(self, text: str = "") -> None:
        self.mode, self.items, self.empty = "empty", [], text
        self.update()

    # ---- drawing
    def paintEvent(self, _e):
        p = QtGui.QPainter(self)
        p.fillRect(self.rect(), QtGui.QColor(qt.PLOT))
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        self.areas = []
        if self.mode == "empty":
            p.setPen(QtGui.QColor(qt.MUTED))
            p.drawText(self.rect(), Qt.AlignCenter | Qt.TextWordWrap, self.empty)
        elif self.mode == "ladder":
            self._ladder(p)
        else:
            self._splitter(p)

    def _pen(self, p, on: bool = False):
        p.setPen(QtGui.QPen(QtGui.QColor(qt.ACCENT if on else qt.TEXT), 2.2 if on else 1.6))

    def _text(self, p, x, y, name, text, align=Qt.AlignHCenter, on=False):
        """Name and value in two lines; (x, y) is the top centre (or left end) of the pair."""
        fm, w = p.fontMetrics(), 110
        x0 = x - w / 2 if align == Qt.AlignHCenter else x
        p.setPen(QtGui.QColor(qt.MUTED))
        p.drawText(QRectF(x0, y, w, fm.height()), align, name)
        p.setPen(QtGui.QColor(qt.ACCENT if on else qt.TEXT))
        p.drawText(QRectF(x0, y + fm.height(), w, fm.height()), align, text)

    def _port(self, p, x, y, text):
        self._pen(p)
        p.setBrush(QtGui.QColor(qt.PLOT))
        p.drawEllipse(QPointF(x, y), 4.5, 4.5)
        p.setBrush(Qt.NoBrush)
        w = 130
        p.drawText(QRectF(x - w / 2, y + 10, w, 50), Qt.AlignHCenter | Qt.TextWordWrap, text)

    def _ladder(self, p):
        n = len([i for i in self.items if i.how != "bridge"])
        edge, wid = 75, self.width()
        want = {"series": 110, "shunt": 110}
        total = sum(want[i.how] for i in self.items if i.how != "bridge") or 110
        k = min(1.0, max(wid - 2 * edge, 60) / total)
        x = x0 = (wid - total * k) / 2
        y = self.height() * 0.56 if any(i.how == "bridge" for i in self.items) else 62
        bottom = y + 66
        self._pen(p)
        p.drawLine(QPointF(x0 - 30, y), QPointF(x0, y))
        bridge = None
        for idx, it in enumerate(self.items):
            if it.how == "bridge":
                bridge = idx
                continue
            w, on = want[it.how] * k, idx == self.active
            if it.how == "series":
                self._pen(p, on)
                draw_part(p, it.kind, QPointF(x, y), QPointF(x + w, y))
                self._text(p, x + w / 2, y - 16 - 2 * p.fontMetrics().height(), it.name, it.text, on=on)
                self.areas.append((QRectF(x + 2, y - 50, w - 4, 66), idx))
            else:
                self._pen(p)
                p.drawLine(QPointF(x, y), QPointF(x + w, y))
                c = x + w * 0.35
                p.setBrush(QtGui.QColor(qt.TEXT))
                p.drawEllipse(QPointF(c, y), 2.5, 2.5)
                p.setBrush(Qt.NoBrush)
                self._pen(p, on)
                draw_part(p, it.kind, QPointF(c, y), QPointF(c, bottom))
                ground(p, QPointF(c, bottom))
                self._text(p, c + 17, (y + bottom) / 2 - p.fontMetrics().height(), it.name, it.text, Qt.AlignLeft, on)
                self.areas.append((QRectF(c - 16, y + 6, w * 0.65 + 14, bottom - y), idx))
            x += w
        self._pen(p)
        p.drawLine(QPointF(x, y), QPointF(x + 30, y))
        if bridge is not None and n:
            it, yb = self.items[bridge], y - 62
            a, b = x0 - 12, x + 12
            p.drawLine(QPointF(a, y), QPointF(a, yb))
            p.drawLine(QPointF(b, y), QPointF(b, yb))
            draw_part(p, it.kind, QPointF(a, yb), QPointF(b, yb))
            self._text(p, (a + b) / 2, yb - 12 - 2 * p.fontMetrics().height(), it.name, it.text)
        self._port(p, x0 - 34.5, y, self.left)
        self._port(p, x + 34.5, y, self.right)

    def _splitter(self, p):
        r, n, cx, cy = self.items[0].text, int(self.right), self.width() / 2, self.height() / 2
        self._pen(p)
        if self.mode == "delta":
            a, b, c = QPointF(cx - 90, cy), QPointF(cx + 60, cy - 62), QPointF(cx + 60, cy + 62)
            for u, v in ((a, b), (a, c), (b, c)):
                self._pen(p)
                draw_part(p, "R", u, v)
            for q, d, t in ((a, -40, "in"), (b, 40, "out 1"), (c, 40, "out 2")):
                self._pen(p)
                p.drawLine(q, q + QPointF(d, 0))
                p.drawEllipse(q + QPointF(d * 1.1, 0), 4.5, 4.5)
                p.drawText(QRectF(q.x() + d * 1.1 + (8 if d > 0 else -128), q.y() - 9, 120, 18),
                           (Qt.AlignLeft if d > 0 else Qt.AlignRight) | Qt.AlignVCenter, f"{t}, {self.left}")
            self._text(p, cx - 60, cy - 62, "3 × R", r)
            return
        m = min(n, 5)
        ys = [cy + (k - (m - 1) / 2) * min(44, (self.height() - 30) / m) for k in range(m)]
        draw_part(p, "R", QPointF(cx - 140, cy), QPointF(cx - 30, cy))
        p.drawEllipse(QPointF(cx - 144.5, cy), 4.5, 4.5)
        p.drawText(QRectF(cx - 294, cy - 9, 136, 18), Qt.AlignRight | Qt.AlignVCenter, f"in, {self.left}")
        p.drawLine(QPointF(cx - 30, ys[0]), QPointF(cx - 30, ys[-1]))
        for k, y in enumerate(ys):
            if n > m and k == m - 2:
                p.drawText(QRectF(cx - 10, y - 9, 80, 18), Qt.AlignCenter, "⋮")
                continue
            draw_part(p, "R", QPointF(cx - 30, y), QPointF(cx + 80, y))
            p.drawEllipse(QPointF(cx + 84.5, y), 4.5, 4.5)
            p.drawText(QRectF(cx + 96, y - 9, 140, 18), Qt.AlignLeft | Qt.AlignVCenter,
                       f"out {n if k == m - 1 else k + 1}, {self.left}")
        self._text(p, cx - 85, cy - 18 - 2 * p.fontMetrics().height(), f"{n + 1} × R", r)

    # ---- mouse
    def _hit(self, pos) -> int | None:
        return next((i for r, i in self.areas if r.contains(QPointF(pos))), None)

    def mouseMoveEvent(self, e):
        self.setCursor(Qt.PointingHandCursor if self.clickable and self._hit(e.position()) is not None else Qt.ArrowCursor)

    def mousePressEvent(self, e):
        i = self._hit(e.position())
        if i is not None and e.button() == Qt.LeftButton:
            self.picked.emit(i)

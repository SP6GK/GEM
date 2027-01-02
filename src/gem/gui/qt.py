"""Qt layer of the GUI (spec §4.5, D41): dark theme with an orange accent, observable variables bound to
widgets, plot / image / text widgets, dialogs. The windows (app, wizards) use only this module and PySide6.

A `Var` holds the value of a field; widgets made by `entry`, `combo`, `check`, `radio` and `spin` show it and
write it back, so window code reads and sets `var.get()` / `var.set()` and never asks a widget for its value.
"""
from __future__ import annotations

import html
import sys
import time
import warnings
from pathlib import Path
from typing import Any, Callable

from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from .. import trace_colors

ASSETS = Path(__file__).with_name("assets")
ACCENT = "#e8651f"
BG, PANEL, FIELD, PLOT = "#1c2024", "#1c2024", "#14171a", "#101214"
BUTTON, BORDER, TEXT, MUTED = "#373c41", "#3b4147", "#dfe3e6", "#8f979e"
TRACES = trace_colors.DARK[:10]        # colour cycle of the other plots; S-parameters: trace_colors.trace_color
LEVELS = {"error": "#ff6f61", "warning": "#f0a640", "ok": "#4fcf8f", "info": "#aab2b9", "cmd": "#6db3ff"}

STYLE = f"""
QWidget {{ background: {BG}; color: {TEXT}; }}
QToolTip {{ background: {FIELD}; color: {TEXT}; border: 1px solid {BORDER}; }}
QGroupBox {{ border: 1px solid {BORDER}; border-radius: 4px; margin-top: 9px; padding-top: 7px; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 8px; padding: 0 3px; color: {MUTED}; }}
QLineEdit, QPlainTextEdit, QSpinBox, QComboBox[editable="true"] {{ background: {FIELD}; border: 1px solid {FIELD};
    border-radius: 3px; padding: 2px 5px; selection-background-color: {ACCENT}; selection-color: white; }}
QLineEdit:focus, QPlainTextEdit:focus, QSpinBox:focus {{ border: 1px solid {ACCENT}; }}
QLineEdit:disabled, QSpinBox:disabled {{ background: {BG}; color: #5d656c; border: 1px solid #2b3035; }}
QPushButton, QComboBox {{ background: {BUTTON}; border: 1px solid #454b51; border-radius: 3px; padding: 3px 10px; }}
QComboBox {{ padding: 2px 6px; }}
QPushButton:hover, QComboBox:hover {{ background: #444a50; border-color: #5a6168; }}
QPushButton:pressed {{ background: #2b3034; }}
QPushButton:disabled, QComboBox:disabled {{ background: #24292d; color: #5d656c; border-color: #2e3338; }}
QPushButton[accent="true"] {{ background: #c4571f; border-color: {ACCENT}; color: white; font-weight: 600; }}
QPushButton[accent="true"]:hover {{ background: {ACCENT}; }}
QPushButton[accent="true"]:disabled {{ background: #4a3427; border-color: #5a3d2c; color: #94847a; }}
QPushButton:focus {{ border-color: {ACCENT}; }}
QComboBox::drop-down {{ border: none; width: 18px; }}
QComboBox::down-arrow {{ image: url({(ASSETS / 'down.svg').as_posix()}); }}
QComboBox QAbstractItemView {{ background: {FIELD}; border: 1px solid {BORDER}; selection-background-color: {ACCENT};
    selection-color: white; outline: 0; }}
QSpinBox::up-button, QSpinBox::down-button {{ background: {BUTTON}; border: none; width: 16px; }}
QSpinBox::up-arrow {{ image: url({(ASSETS / 'up.svg').as_posix()}); }}
QSpinBox::down-arrow {{ image: url({(ASSETS / 'down.svg').as_posix()}); }}
QCheckBox, QRadioButton {{ spacing: 6px; }}
QCheckBox::indicator, QRadioButton::indicator {{ width: 12px; height: 12px; border: 1px solid #6a7178;
    background: {FIELD}; }}
QCheckBox::indicator {{ border-radius: 2px; }}
QRadioButton::indicator {{ border-radius: 7px; }}
QCheckBox::indicator:checked, QRadioButton::indicator:checked {{ background: {ACCENT}; border-color: {ACCENT}; }}
QCheckBox::indicator:disabled, QRadioButton::indicator:disabled {{ border-color: #3a4046; background: {BG}; }}
QCheckBox:disabled, QRadioButton:disabled {{ color: #5d656c; }}
QTabWidget::pane {{ border: 1px solid {BORDER}; top: -1px; }}
QTabBar::tab {{ background: {BG}; color: {MUTED}; padding: 5px 12px; border: none; border-bottom: 2px solid transparent; }}
QTabBar::tab:selected {{ color: {TEXT}; border-bottom: 2px solid {ACCENT}; }}
QTabBar::tab:hover {{ color: {TEXT}; }}
QTableWidget {{ background: {FIELD}; border: 1px solid {BORDER}; gridline-color: {BORDER};
    selection-background-color: #6b3a1e; selection-color: white; }}
QTableWidget:focus {{ border: 1px solid {ACCENT}; }}
QTableWidget QLineEdit {{ border: 1px solid {ACCENT}; border-radius: 0; padding: 0 2px; }}
QHeaderView, QTableCornerButton::section {{ background: {PANEL}; border: none; }}
QHeaderView::section {{ background: {BUTTON}; color: {TEXT}; border: none; border-right: 1px solid {BORDER};
    border-bottom: 1px solid {BORDER}; padding: 3px 5px; }}
QProgressBar {{ background: {FIELD}; border: 1px solid {BORDER}; border-radius: 3px; max-height: 9px; }}
QProgressBar::chunk {{ background: {ACCENT}; border-radius: 2px; }}
QScrollArea {{ border: none; }}
QScrollBar:vertical {{ background: {BG}; width: 10px; }}
QScrollBar:horizontal {{ background: {BG}; height: 10px; }}
QScrollBar::handle {{ background: #444a50; border-radius: 4px; min-height: 24px; min-width: 24px; }}
QScrollBar::handle:hover {{ background: #5a6168; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: none; }}
QSplitter::handle {{ background: {BG}; }}
QSplitter::handle:hover {{ background: {ACCENT}; }}
QSlider::groove:horizontal {{ background: {FIELD}; height: 4px; border-radius: 2px; }}
QSlider::sub-page:horizontal {{ background: {ACCENT}; border-radius: 2px; }}
QSlider::handle:horizontal {{ background: {TEXT}; width: 12px; margin: -5px 0; border-radius: 6px; }}
QMenu {{ background: {FIELD}; border: 1px solid {BORDER}; }}
QMenu::item:selected {{ background: {ACCENT}; color: white; }}
QToolBar {{ border: none; spacing: 2px; }}
QToolButton {{ background: transparent; border: 1px solid transparent; border-radius: 3px; padding: 2px; }}
QToolButton:hover {{ background: #444a50; }}
QToolButton:checked {{ background: #5a3a26; border-color: {ACCENT}; }}
QLabel[muted="true"] {{ color: {MUTED}; }}
"""


def mpl_theme() -> None:
    """Dark matplotlib defaults for the figures of the GUI process (files written by the CLI keep theirs)."""
    import matplotlib
    from cycler import cycler
    from ..synth import report as R
    trace_colors.use_dark()
    matplotlib.rcParams.update({
        "figure.facecolor": PLOT, "axes.facecolor": PLOT, "savefig.facecolor": PLOT, "axes.edgecolor": "#8a9299",
        "axes.labelcolor": TEXT, "axes.titlecolor": TEXT, "text.color": TEXT, "xtick.color": TEXT, "ytick.color": TEXT,
        "grid.color": "#4a5056", "grid.linewidth": 0.6, "legend.facecolor": "#1a1d20", "legend.edgecolor": BORDER,
        "legend.framealpha": 0.85, "axes.prop_cycle": cycler(color=TRACES), "font.size": 9})
    R.CURVE_STYLE["GEM"]["color"], R.CURVE_STYLE["ideal"]["color"] = ACCENT, TRACES[0]
    R.CURVE_STYLE["lumped"]["color"] = "#9aa4ad"


def application() -> QtWidgets.QApplication:
    """The themed QApplication (created once)."""
    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv[:1])
    if not app.property("gem_theme"):
        app.setProperty("gem_theme", True)
        app.setApplicationName("GEM")
        app.setDesktopFileName("gem-rf")
        app.setStyle("Fusion")
        p, c = QtGui.QPalette(), QtGui.QColor
        r = QtGui.QPalette
        for role, col in ((r.Window, BG), (r.WindowText, TEXT), (r.Base, FIELD), (r.AlternateBase, BG), (r.Text, TEXT),
                          (r.Button, BUTTON), (r.ButtonText, TEXT), (r.Highlight, ACCENT), (r.HighlightedText, "#ffffff"),
                          (r.ToolTipBase, FIELD), (r.ToolTipText, TEXT), (r.PlaceholderText, MUTED), (r.Link, ACCENT)):
            p.setColor(role, c(col))
        app.setPalette(p)
        app.setStyleSheet(STYLE)
        app.setWindowIcon(QtGui.QIcon(str(ASSETS / "icon.png")))
        mpl_theme()
    return app


# ---- variables and bound widgets -----------------------------------------------------------------------

class Var:
    """Observable value: callbacks run when it changes."""

    def __init__(self, value: Any = "", on_change: Callable[[], None] | None = None):
        self._v, self._cbs = value, []
        if on_change:
            self.trace(on_change)

    def get(self):
        return self._v

    def set(self, v) -> None:
        if v != self._v:
            self._v = v
            for cb in list(self._cbs):
                try:
                    cb()
                except RuntimeError as e:
                    if "already deleted" not in str(e):
                        raise
                    self._cbs.remove(cb)            # its widget is gone (rows that were built again)

    def trace(self, cb: Callable[[], None]) -> None:
        self._cbs.append(cb)


class Combo(QtWidgets.QComboBox):
    """Drop-down bound to a Var; `on_select` runs on a choice by the user only."""

    def __init__(self, var: Var, values=(), on_select=None, editable: bool = False, width: int = 0):
        super().__init__()
        self.var = var
        self.setEditable(editable)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.setMinimumContentsLength(width or min(max([len(str(v)) for v in values] or [6]), 26))
        self.set_values(values)
        var.trace(self._show)
        if editable:
            self.editTextChanged.connect(var.set)
        self.activated.connect(lambda i: (var.set(self.itemText(i)), on_select and on_select()))

    def set_values(self, values) -> None:
        b = self.blockSignals(True)
        self.clear()
        self.addItems([str(v) for v in values])
        self._show()
        self.blockSignals(b)

    def values(self) -> list[str]:
        return [self.itemText(i) for i in range(self.count())]

    def _show(self) -> None:
        b = self.blockSignals(True)
        t = str(self.var.get())
        self.setCurrentIndex(self.findText(t))
        if self.isEditable():
            self.setEditText(t)
        self.blockSignals(b)

    def wheelEvent(self, e):                # scrolling the panel must not change values
        e.ignore()


class Spin(QtWidgets.QSpinBox):
    def __init__(self, var: Var, lo: int, hi: int, on_change=None):
        super().__init__()
        self.var = var
        self.setRange(lo, hi)
        self.setFocusPolicy(Qt.StrongFocus)
        self._show()
        var.trace(self._show)
        self.valueChanged.connect(lambda v: (var.set(str(v)), on_change and on_change()))

    def _show(self):
        try:
            v = int(self.var.get())
        except ValueError:
            return
        if v != self.value():
            self.setValue(v)

    def wheelEvent(self, e):
        e.ignore()


def entry(var: Var, on_commit=None, width: int = 0) -> QtWidgets.QLineEdit:
    w = QtWidgets.QLineEdit(str(var.get()))
    w.textEdited.connect(var.set)
    w.setMinimumWidth(84)
    w.setCursorPosition(0)

    def show():
        if w.text() != str(var.get()):
            w.setText(str(var.get()))
            w.setCursorPosition(0)                 # long paths: show the start
    var.trace(show)
    if on_commit:
        w.editingFinished.connect(on_commit)
    if width:
        w.setFixedWidth(w.fontMetrics().horizontalAdvance("0") * width + 16)
    return w


def check(text: str, var: Var, on_click=None, on=True, off=False) -> QtWidgets.QCheckBox:
    w = QtWidgets.QCheckBox(text)
    w.setChecked(var.get() == on)
    var.trace(lambda: w.setChecked(var.get() == on))
    w.toggled.connect(lambda c: var.set(on if c else off))
    if on_click:
        w.clicked.connect(lambda *_: on_click())
    return w


def radio(text: str, value, var: Var, on_click=None) -> QtWidgets.QRadioButton:
    w = QtWidgets.QRadioButton(text)
    w.setAutoExclusive(False)                      # the Var makes the choice exclusive
    show = lambda: w.setChecked(var.get() == value)                                       # noqa: E731
    show()
    var.trace(show)
    w.clicked.connect(lambda *_: (var.set(value), show(), on_click and on_click()))
    return w


def button(text: str, command, accent: bool = False, tip: str = "", width: int = 0) -> QtWidgets.QPushButton:
    w = QtWidgets.QPushButton(text)
    w.clicked.connect(lambda *_: command())
    if accent:
        w.setProperty("accent", True)
    if tip:
        w.setToolTip(tip)
    if width:
        w.setFixedWidth(width)
        w.setStyleSheet("padding: 3px 2px;")
    return w


class ColorButton(QtWidgets.QPushButton):
    """Color choice for a Var: "" = automatic, else "#rrggbb". A menu offers usual colors and the color dialog."""
    COLORS = (("white", "#f2f4f5"), ("yellow", "#ffe14a"), ("lime", "#8cff5a"), ("cyan", "#5ff2ff"), ("magenta", "#ff4fd8"), ("red", "#ff3b30"))

    def __init__(self, var: Var, on_change=None, auto: str = "automatic", auto_colors=(MUTED,)):
        super().__init__()
        self.var, self.on_change, self.auto_colors = var, on_change, auto_colors
        self.setToolTip("trace color")
        m = QtWidgets.QMenu(self)
        m.addAction(self._icon(*auto_colors), auto, lambda: self.choose(""))
        for name, c in self.COLORS:
            m.addAction(self._icon(c), name, lambda c=c: self.choose(c))
        m.addSeparator()
        m.addAction("Other…", self._dialog)
        self.setMenu(m)
        self._show()
        var.trace(self._show)

    @staticmethod
    def _icon(*colors) -> QtGui.QIcon:
        pm = QtGui.QPixmap(28, 14)
        p = QtGui.QPainter(pm)
        for k, c in enumerate(colors):
            p.fillRect(QtCore.QRectF(k * 28 / len(colors), 0, 28 / len(colors), 14), QtGui.QColor(c))
        p.end()
        return QtGui.QIcon(pm)

    def _show(self):
        self.setIconSize(QtCore.QSize(28, 14))
        self.setIcon(self._icon(*([self.var.get()] if self.var.get() else self.auto_colors)))

    def choose(self, color: str) -> None:
        if color != self.var.get():
            self.var.set(color)
            if self.on_change:
                self.on_change()

    def _dialog(self):
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.var.get() or self.COLORS[0][1]), self, "Trace color")
        if c.isValid():
            self.choose(c.name())


def label(text: str = "", muted: bool = False, wrap: bool = False) -> QtWidgets.QLabel:
    w = QtWidgets.QLabel(text)
    w.setTextFormat(Qt.PlainText)
    w.setWordWrap(wrap)
    if muted:
        w.setProperty("muted", True)
    return w


class StatusLabel(QtWidgets.QLabel):
    """One line that takes the free width; a text too long for it ends in an ellipsis (whole text in the tooltip)."""

    def __init__(self, text: str = ""):
        super().__init__(text)
        self.setTextFormat(Qt.PlainText)
        self.setProperty("muted", True)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)

    def paintEvent(self, event):
        r = self.contentsRect()
        painter = QtGui.QPainter(self)
        painter.setPen(self.palette().color(self.foregroundRole()))
        painter.drawText(r, Qt.AlignLeft | Qt.AlignVCenter,
                         self.fontMetrics().elidedText(self.text(), Qt.ElideRight, r.width()))


def recolor(w: QtWidgets.QLabel, level: str | None = None) -> None:
    w.setStyleSheet(f"color: {LEVELS[level]};" if level else "")


def box(*widgets, vertical: bool = False, stretch: bool = True, margins=(0, 0, 0, 0)) -> QtWidgets.QWidget:
    """Widgets in a row (or column); `stretch` keeps them left / top. None = stretch at that place."""
    w = QtWidgets.QWidget()
    lay = (QtWidgets.QVBoxLayout if vertical else QtWidgets.QHBoxLayout)(w)
    lay.setContentsMargins(*margins)
    lay.setSpacing(5)
    for x in widgets:
        lay.addStretch(1) if x is None else lay.addWidget(x)
    if stretch:
        lay.addStretch(1)
    return w


class Group(QtWidgets.QGroupBox):
    """Titled frame of label / widget / hint rows."""

    def __init__(self, title: str):
        super().__init__(title)
        self.grid = QtWidgets.QGridLayout(self)
        self.grid.setContentsMargins(8, 4, 8, 6)
        self.grid.setHorizontalSpacing(7)
        self.grid.setVerticalSpacing(4)
        self.grid.setColumnStretch(1, 1)
        self.n = 0

    def row(self, text: str, widget: QtWidgets.QWidget, hint: str = "", wrap: bool = False) -> QtWidgets.QWidget:
        self.grid.addWidget(label(text), self.n, 0)
        if hint:
            self.grid.addWidget(widget, self.n, 1)
            self.grid.addWidget(label(hint, muted=True, wrap=wrap), self.n, 2)
            if wrap:
                self.grid.setColumnStretch(2, 2)
        else:
            self.grid.addWidget(widget, self.n, 1, 1, 2)
        self.n += 1
        return widget

    def wide(self, widget: QtWidgets.QWidget) -> QtWidgets.QWidget:
        self.grid.addWidget(widget, self.n, 0, 1, 3)
        self.n += 1
        return widget

    def clear(self) -> None:
        while self.grid.count():
            w = self.grid.takeAt(0).widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()
        self.n = 0


class ScrollPanel(QtWidgets.QScrollArea):
    """Vertically scrolling column of groups, never narrower than its content (which may change)."""
    MAX = 640

    def __init__(self, *widgets, width: int = 430):
        super().__init__()
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.lowest = width
        self.inner = box(*widgets, vertical=True, margins=(4, 2, 6, 4))
        self.setWidget(self.inner)
        self.inner.installEventFilter(self)
        self._fit()

    def _fit(self):
        self.setMinimumWidth(min(max(self.lowest, self.inner.minimumSizeHint().width() + 14), self.MAX))

    def eventFilter(self, obj, e):
        if obj is self.inner and e.type() == QtCore.QEvent.LayoutRequest:
            self._fit()
        return super().eventFilter(obj, e)


def scroll_panel(*widgets, width: int = 430) -> ScrollPanel:
    return ScrollPanel(*widgets, width=width)


def tab_widget() -> QtWidgets.QTabWidget:
    t = QtWidgets.QTabWidget()
    t.setDocumentMode(True)
    t.tabBar().setDrawBase(False)
    return t


def splitter(*widgets, vertical: bool = False, sizes=None, stretch=None) -> QtWidgets.QSplitter:
    s = QtWidgets.QSplitter(Qt.Vertical if vertical else Qt.Horizontal)
    s.setChildrenCollapsible(False)
    for k, w in enumerate(widgets):
        s.addWidget(w)
        s.setStretchFactor(k, stretch[k] if stretch else 1)
    if sizes:
        s.setSizes(list(sizes))
    return s


# ---- content widgets -----------------------------------------------------------------------------------

class TextBox(QtWidgets.QPlainTextEdit):
    """Text with optional colour per line (LEVELS)."""

    def __init__(self, text: str = "", mono: bool = True, wrap: bool = False, read_only: bool = True, lines: int = 0):
        super().__init__()
        self.setReadOnly(read_only)
        self.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth if wrap else QtWidgets.QPlainTextEdit.NoWrap)
        if mono:
            f = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont)
            f.setPointSizeF(max(self.font().pointSizeF() - 0.5, 8))
            self.setFont(f)
        if lines:
            h = self.fontMetrics().lineSpacing() * lines + 14
            self.setFixedHeight(h) if not read_only else self.setMinimumHeight(h)
        self.set(text)

    def get(self) -> str:
        return self.toPlainText()

    def set(self, text: str) -> None:
        self.setPlainText(text)

    def add(self, text: str, level: str | None = None) -> None:
        col = LEVELS.get(level or "", TEXT)
        for ln in text.split("\n"):
            self.appendHtml(f'<span style="color:{col}; white-space:pre-wrap">{html.escape(ln) or "&nbsp;"}</span>')
        sb = self.verticalScrollBar()
        sb.setValue(sb.maximum())


class Grid(QtWidgets.QTableWidget):
    """Spreadsheet of text cells: type, Tab / Enter to move (a new row after the last one), Delete, copy and paste of
    blocks (Excel, LibreOffice, text with ';'). `check(column, text)` returns why a cell is wrong; it turns red."""

    def __init__(self, columns, check=None, split=None, rows: int = 4, visible: int = 6, wide=()):
        super().__init__(rows, len(columns))
        self._check, self._split = check, split or (lambda ln: ln.split("\t"))
        self.setHorizontalHeaderLabels(list(columns))
        h = self.horizontalHeader()
        h.setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        h.setHighlightSections(False)
        fm = self.fontMetrics()
        for c, text in enumerate(columns):
            if c not in wide:                                # short numbers: as wide as the heading
                h.setSectionResizeMode(c, QtWidgets.QHeaderView.Fixed)
                self.setColumnWidth(c, fm.horizontalAdvance(text) + 16)
        v = self.verticalHeader()
        v.setDefaultSectionSize(fm.height() + 8)
        v.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        self.setFixedHeight(h.sizeHint().height() + visible * v.defaultSectionSize() + 6)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.itemChanged.connect(self._mark)

    # ---- content
    def get(self) -> list[list[str]]:
        """Cell texts of all rows, empty ones included."""
        return [[self.text(r, c) for c in range(self.columnCount())] for r in range(self.rowCount())]

    def text(self, r: int, c: int) -> str:
        it = self.item(r, c)
        return it.text().strip() if it else ""

    def set(self, rows: list[list[str]], spare: int = 1) -> None:
        self.clearContents()
        self.setRowCount(max(len(rows) + spare, 2))
        self.put(0, 0, rows)
        self.setCurrentCell(0, 0)

    def put(self, r0: int, c0: int, rows: list[list[str]]) -> None:
        self.setRowCount(max(self.rowCount(), r0 + len(rows)))
        for r, row in enumerate(rows, r0):
            for c, text in enumerate(row, c0):
                if c < self.columnCount():
                    self.setItem(r, c, QtWidgets.QTableWidgetItem(text.strip()))

    def _mark(self, it) -> None:
        bad = self._check(it.column(), it.text()) if self._check else ""
        b = self.blockSignals(True)
        it.setBackground(QtGui.QBrush(QtGui.QColor("#5c2323")) if bad else QtGui.QBrush())
        it.setToolTip(bad)
        self.blockSignals(b)

    # ---- rows
    def add_row(self) -> None:
        """Empty row below the current one."""
        r = self.currentRow() + 1 if self.currentRow() >= 0 else self.rowCount()
        self.insertRow(r)
        self.setCurrentCell(r, 0)
        self.setFocus()

    def remove_rows(self) -> None:
        """Remove the rows of the selection."""
        rows = sorted({i.row() for i in self.selectedIndexes()} or {self.currentRow()} - {-1}, reverse=True)
        for r in rows:
            self.removeRow(r)
        if not self.rowCount():
            self.insertRow(0)
        if rows:
            self.setCurrentCell(min(rows[-1], self.rowCount() - 1), max(self.currentColumn(), 0))

    # ---- keyboard and clipboard
    def copy(self) -> None:
        idx = self.selectedIndexes()
        if idx:
            rs, cs = sorted({i.row() for i in idx}), sorted({i.column() for i in idx})
            QtWidgets.QApplication.clipboard().setText("\n".join("\t".join(self.text(r, c) for c in cs) for r in rs))

    def paste(self) -> None:
        lines = [ln for ln in QtWidgets.QApplication.clipboard().text().splitlines() if ln.strip()]
        if lines:
            rows = [ln.split("\t") if "\t" in ln else self._split(ln) for ln in lines]
            self.put(max(self.currentRow(), 0), max(self.currentColumn(), 0), rows)

    def keyPressEvent(self, e):
        if e.matches(QtGui.QKeySequence.Copy):
            self.copy()
        elif e.matches(QtGui.QKeySequence.Paste):
            self.paste()
        elif e.key() in (Qt.Key_Delete, Qt.Key_Backspace):
            for i in self.selectedIndexes():
                self.setItem(i.row(), i.column(), None)
        elif e.key() in (Qt.Key_Return, Qt.Key_Enter):
            if self.state() != QtWidgets.QAbstractItemView.EditingState:      # else closeEditor moves on
                self._down()
        else:
            super().keyPressEvent(e)

    def _down(self) -> None:
        r, c = self.currentRow() + 1, max(self.currentColumn(), 0)
        if r >= self.rowCount():
            self.insertRow(r)
        self.setCurrentCell(r, c)

    def closeEditor(self, editor, hint):
        super().closeEditor(editor, hint)
        if hint == QtWidgets.QAbstractItemDelegate.SubmitModelCache:         # Enter: next row, as in a spreadsheet
            self._down()

    def moveCursor(self, action, modifiers):
        last = (self.rowCount() - 1, self.columnCount() - 1)
        if action == QtWidgets.QAbstractItemView.MoveNext and (self.currentRow(), self.currentColumn()) == last:
            self.insertRow(self.rowCount())                                  # Tab in the last cell: a new row
            return self.model().index(self.rowCount() - 1, 0)
        return super().moveCursor(action, modifiers)


class Plot(QtWidgets.QWidget):
    """Matplotlib figure with its navigation toolbar. `relayout`: tight layout follows the size."""

    def __init__(self, relayout: bool = True, toolbar: bool = True):
        super().__init__()
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(8, 5), dpi=100)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setMinimumSize(200, 150)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(self.canvas, 1)
        self.toolbar = None
        if toolbar:
            self.toolbar = NavigationToolbar2QT(self.canvas, self)
            self.toolbar.setIconSize(QtCore.QSize(18, 18))
            lay.addWidget(self.toolbar)
        if relayout:
            self.canvas.mpl_connect("resize_event", lambda e: self.tight())

    def tight(self) -> None:
        if self.fig.axes:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    self.fig.tight_layout()
                except ValueError:                  # window too small for the labels
                    pass

    def busy_tool(self) -> bool:
        return bool(self.toolbar and self.toolbar.mode)

    def message(self, text: str) -> None:
        self.fig.clear()
        self.fig.text(0.5, 0.5, text, ha="center", va="center", color=MUTED)
        self.canvas.draw_idle()


class Layer:
    """Curves drawn over a cached background, so that they can follow the mouse (a full redraw takes ~30 ms per figure)."""

    def __init__(self, plot: "Plot"):
        self.canvas, self.artists, self.back = plot.canvas, [], None
        self.canvas.mpl_connect("draw_event", self._drawn)

    def set(self, artists):
        for a in artists:
            a.set_animated(True)
        self.artists, self.back = list(artists), None

    def _drawn(self, _e):
        self.back = self.canvas.copy_from_bbox(self.canvas.figure.bbox)
        self._paint()

    def _paint(self):
        for a in self.artists:
            self.canvas.figure.draw_artist(a)

    def update(self):
        if self.back is None:
            self.canvas.draw_idle()
            return
        self.canvas.restore_region(self.back)
        self._paint()
        self.canvas.blit(self.canvas.figure.bbox)


class _Picture(QtWidgets.QWidget):
    def __init__(self, view):
        super().__init__()
        self.view = view

    def paintEvent(self, _e):
        v, p = self.view, QtGui.QPainter(self)
        if v.pix is None:
            p.setPen(QtGui.QColor(MUTED))
            p.drawText(self.rect(), Qt.AlignCenter | Qt.TextWordWrap, v.empty_text)
            return
        p.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)
        p.drawPixmap(self.rect(), v.scaled(self.size()))


class ImageView(QtWidgets.QWidget):
    """Image with fit / zoom (Ctrl + wheel) and scroll bars."""

    def __init__(self, empty_text: str):
        super().__init__()
        self.empty_text, self.pix, self.scale, self._cache = empty_text, None, None, None      # scale None: fit
        self.info = label(empty_text, muted=True)
        bar = box(button("Fit", self.fit), button("−", lambda: self.zoom(0.8), width=28),
                  button("+", lambda: self.zoom(1.25), width=28), button("1:1", lambda: self.set_scale(1.0)), self.info,
                  margins=(4, 3, 4, 3))
        self.area = QtWidgets.QScrollArea()
        self.area.setAlignment(Qt.AlignCenter)
        self.area.setStyleSheet(f"background: {PLOT};")
        self.pic = _Picture(self)
        self.area.setWidget(self.pic)
        self.area.viewport().installEventFilter(self)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(bar)
        lay.addWidget(self.area, 1)

    def eventFilter(self, obj, e):
        if e.type() == QtCore.QEvent.Resize and (self.scale is None or self.pix is None):
            self._resize()
        elif e.type() == QtCore.QEvent.Wheel and e.modifiers() & Qt.ControlModifier:
            self.zoom(1.25 if e.angleDelta().y() > 0 else 0.8)
            return True
        return False

    def load(self, path) -> None:
        self.pix = self._cache = None
        if path is not None and Path(path).exists():
            pix = QtGui.QPixmap(str(path))
            self.pix = None if pix.isNull() else pix
        if self.pix is None:
            self.info.setText(self.empty_text)
        else:
            ts = time.strftime("%H:%M:%S", time.localtime(Path(path).stat().st_mtime))
            self.info.setText(f"{Path(path).name}  ({self.pix.width()}×{self.pix.height()}, {ts})")
        self._resize()

    def scaled(self, size) -> QtGui.QPixmap:
        if self._cache is None or self._cache.size() != size:
            self._cache = self.pix.scaled(size, Qt.IgnoreAspectRatio, Qt.SmoothTransformation)
        return self._cache

    def _fit_scale(self) -> float:
        v = self.area.viewport().size()
        return min(v.width() / self.pix.width(), v.height() / self.pix.height())

    def _resize(self) -> None:
        if self.pix is None:
            self.pic.resize(self.area.viewport().size())
        else:
            s = self.scale or self._fit_scale()
            self.pic.resize(max(1, int(self.pix.width() * s)), max(1, int(self.pix.height() * s)))
        self.pic.update()

    def fit(self):
        self.set_scale(None)

    def set_scale(self, s):
        self.scale = s
        self._resize()

    def zoom(self, k: float):
        if self.pix is not None:
            self.set_scale(max(0.05, min(8.0, (self.scale or self._fit_scale()) * k)))


class Busy(QtWidgets.QProgressBar):
    """Progress bar: `start()` = moving, `stop()`, or `set(0..1)`."""

    def __init__(self):
        super().__init__()
        self.setTextVisible(False)
        self.stop()

    def start(self):
        self.setRange(0, 0)

    def stop(self):
        self.set(0)

    def set(self, frac: float):
        self.setRange(0, 1000)
        self.setValue(int(1000 * frac))


# ---- dialogs (called through the module, so tests can replace them) ----------------------------------------

def info(parent, title: str, text: str) -> None:
    QtWidgets.QMessageBox.information(parent, title, text)


def warning(parent, title: str, text: str) -> None:
    QtWidgets.QMessageBox.warning(parent, title, text)


def error(parent, title: str, text: str) -> None:
    QtWidgets.QMessageBox.critical(parent, title, text)


def ask(parent, title: str, text: str) -> bool:
    return QtWidgets.QMessageBox.question(parent, title, text) == QtWidgets.QMessageBox.Yes


def open_file(parent, title: str, start: str = "", filters: str = "All files (*)") -> str:
    return QtWidgets.QFileDialog.getOpenFileName(parent, title, start, filters)[0]


def save_file(parent, title: str, start: str = "", filters: str = "All files (*)", suffix: str = "") -> str:
    p = QtWidgets.QFileDialog.getSaveFileName(parent, title, start, filters)[0]
    return p + suffix if p and suffix and not Path(p).suffix else p


def folder(parent, title: str, start: str = "") -> str:
    return QtWidgets.QFileDialog.getExistingDirectory(parent, title, start)


def splash_screen() -> QtWidgets.QSplashScreen:
    """The logo on a dark card, shown while the main window is built."""
    app = application()
    dpr, w, h, m = app.primaryScreen().devicePixelRatio(), 440, 340, 24
    card = QtGui.QPixmap(round(w * dpr), round(h * dpr))
    card.setDevicePixelRatio(dpr)
    card.fill(QtGui.QColor(BG))
    logo = QtGui.QPixmap(str(ASSETS / "logo.png")).scaled(round((w - 2 * m) * dpr), round((h - 2 * m - 24) * dpr),
                                                          Qt.KeepAspectRatio, Qt.SmoothTransformation)
    logo.setDevicePixelRatio(dpr)
    p = QtGui.QPainter(card)
    p.drawPixmap(round((w - logo.width() / dpr) / 2), m, logo)
    p.setPen(QtGui.QPen(QtGui.QColor(ACCENT), 2))
    p.drawRect(1, 1, w - 2, h - 2)
    p.end()
    s = QtWidgets.QSplashScreen(card)
    s.showMessage("loading …", Qt.AlignHCenter | Qt.AlignBottom, QtGui.QColor(TEXT))
    return s


def run_window(make, splash: bool = False) -> int:
    """Stand-alone window: make() returns it; runs until it is closed."""
    app = application()
    s = splash_screen() if splash else None
    if s:
        s.show()
        app.processEvents()
    w = make()
    w.show()
    if s:
        s.finish(w)
    return app.exec()

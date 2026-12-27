"""Common base of the tool windows (filter, coupler, antenna wizard; spec §4.5): a scrolling column of
settings on the left, result tabs and messages on the right; delayed synthesis in a worker thread, substrate fields,
layout and schematic previews, export folder. A window implements `synthesize` and the `_on_<message>` handlers.
"""
from __future__ import annotations

import queue
import shutil
import subprocess
import tempfile
import threading
import warnings
from pathlib import Path
from typing import Callable

from PySide6 import QtCore, QtWidgets

from .. import host
from ..synth import report as R
from ..units import Kind, to_si
from . import qt
from .qt import Combo, Group, ImageView, Plot, TextBox, Var, button, entry

SUB_FIELDS = ("Er", "H", "T", "TanD", "Fref")
SUB_DEFAULT = {"Er": "4.4", "H": "1.6mm", "T": "35um", "TanD": "0.02", "Fref": "1GHz"}
SCH_FILTER = "KiCad schematic (*.kicad_sch)"


def substrate_text(kind: str, fields: dict[str, str]) -> str:
    keys = SUB_FIELDS if kind == "MSUBW" else SUB_FIELDS[:-1]
    return ", ".join(f"{k}={fields[k].strip()}" for k in keys if fields.get(k, "").strip())


class ToolWindow(QtWidgets.QWidget):
    TITLE = "Tool"
    STEM = "tool"                              # file name of the preview schematic
    ANY_GEN = ()                               # messages handled whatever their generation
    SUB_START = SUB_DEFAULT

    def __init__(self, get_substrate: Callable[[], tuple[str, dict[str, str]] | None] | None = None,
                 on_open: Callable[[Path], None] | None = None, out_dir: str = "", start_dir: str = ""):
        qt.application()
        super().__init__()
        self.setWindowTitle(f"GEM — {self.TITLE}")
        self.resize(1400, 900)
        self.get_substrate, self.on_open = get_substrate, on_open
        self.start_dir = start_dir or str(Path.cwd())
        self.q: queue.Queue = queue.Queue()
        self.gen = 0
        self.design = None
        self.sweep = None
        self.tmp = Path(tempfile.mkdtemp(prefix=f"gem_{self.STEM}_"))
        self._timer = QtCore.QTimer(self, singleShot=True)
        self._timer.timeout.connect(self.synthesize)
        self.out_var, self.name_var = Var(out_dir), Var("")
        self.nb = qt.tab_widget()
        self.msg = TextBox(mono=False, wrap=True)
        mg = Group("Messages")
        mg.wide(self.msg)
        results = qt.splitter(self.nb, mg, vertical=True, sizes=(720, 170), stretch=(5, 1))
        self.build_tabs()
        panel = qt.scroll_panel(*self.build_panel(), width=440)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(qt.splitter(panel, results, sizes=(460, 930), stretch=(0, 1)))
        self._poll_timer = QtCore.QTimer(self, interval=120)
        self._poll_timer.timeout.connect(self._poll)
        self._poll_timer.start()

    # ---- to implement
    def build_tabs(self) -> None:
        raise NotImplementedError

    def build_panel(self) -> list[QtWidgets.QWidget]:
        raise NotImplementedError

    def synthesize(self) -> None:
        raise NotImplementedError

    # ---- widgets
    def _var(self, value="") -> Var:
        """Variable whose changes trigger a new synthesis."""
        return Var(value, self.schedule)

    def plot_tab(self, title: str, relayout: bool = True) -> Plot:
        p = Plot(relayout)
        self.nb.addTab(p, title)
        return p

    def text_tab(self, title: str) -> TextBox:
        t = TextBox()
        self.nb.addTab(t, title)
        return t

    def schematic_tab(self) -> None:
        self.img_sch = ImageView("schematic preview (needs kicad-cli and pdftoppm)")
        self.nb.addTab(self.img_sch, "Schematic")

    def substrate_group(self) -> Group:
        g = Group("Substrate")
        self.sub_kind = self._var("MSUB")
        g.row("Type", Combo(self.sub_kind, ("MSUB", "MSUBW")), "MSUBW = wideband")
        self.sub_vars = {k: self._var(self.SUB_START[k]) for k in SUB_FIELDS}
        for k in SUB_FIELDS:
            g.row(k, entry(self.sub_vars[k]), "MSUBW only" if k == "Fref" else "")
        b = [button("From GEM window", self.sub_from_gem)] if self.get_substrate else []
        g.wide(qt.box(*b, button("From schematic…", self.sub_from_file)))
        return g

    def export_group(self, synth) -> Group:
        g = Group("Export")
        fr = qt.box(entry(self.out_var), button("Browse…", self.browse), stretch=False)
        g.row("Folder", fr)
        g.row("Name", entry(self.name_var), "blank = auto")
        b = [button("Synthesize", synth), button("Export schematic", lambda: self.export(False))]
        if self.on_open:
            b.append(button("Export && open in GEM", lambda: self.export(True), accent=True))
        g.wide(qt.box(*b))
        return g

    # ---- substrate
    def substrate(self):
        return R.substrate_from_text(substrate_text(self.sub_kind.get(), {k: x.get() for k, x in self.sub_vars.items()}),
                                     self.sub_kind.get())

    def sub_from_gem(self, quiet: bool = False):
        got = self.get_substrate() if self.get_substrate else None
        if not got or got[0] not in ("MSUB", "MSUBW"):
            if not quiet:
                qt.info(self, self.TITLE, "No MSUB / MSUBW substrate in the GEM window.")
            return
        self.sub_kind.set(got[0])
        for k in SUB_FIELDS:
            if got[1].get(k):
                self.sub_vars[k].set(got[1][k])

    def sub_from_file(self):
        path = qt.open_file(self, "Substrate from schematic", self.start_dir, SCH_FILTER)
        if not path:
            return
        from ..elements import REGISTRY
        from .model import show
        try:
            sub = R.substrate_from_schematic(Path(path))
        except Exception as e:                 # noqa: BLE001 - shown to the user
            qt.error(self, self.TITLE, str(e))
            return
        if sub.kind not in ("MSUB", "MSUBW"):
            qt.error(self, self.TITLE, f"{sub.kind}: this tool needs an MSUB / MSUBW substrate")
            return
        self.sub_kind.set(sub.kind)
        for k in SUB_FIELDS:
            prm = REGISTRY[sub.kind].param(k)
            if prm is not None:
                self.sub_vars[k].set(show(sub.params.get(k, prm.default), prm.kind))

    @staticmethod
    def _freq(var: Var) -> float | None:
        return to_si(var.get(), Kind.FREQ) if var.get().strip() else None

    # ---- worker thread and its messages
    def schedule(self, delay: int = 500):
        self._timer.start(delay)

    @staticmethod
    def thread(fn, *args) -> None:
        def work():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fn(*args)
        threading.Thread(target=work, daemon=True).start()

    def _poll(self):
        while True:
            try:
                m = self.q.get_nowait()
            except queue.Empty:
                return
            if m[1] == self.gen or m[0] in self.ANY_GEN:
                getattr(self, "_on_" + m[0])(*m[2:])

    def show_msgs(self, msgs):
        self.msg.clear()
        self.add_msgs(msgs)

    def add_msgs(self, msgs):
        for lv, text in msgs:
            self.msg.add(text, lv)

    # ---- previews (worker thread, then handlers)
    def previews(self, d, gen, sweep):
        try:
            from ..layout.placer import place
            design, _ = d.gem_design(self.STEM, *sweep)
            lay, ld = place(design)
            self.q.put(("layout", gen, lay, ld))
        except Exception as e:     # noqa: BLE001 - preview only
            self.q.put(("layout", gen, None, [str(e)]))
        self.q.put(("sch", gen, self.render_schematic(d, gen, sweep)))

    def render_schematic(self, d, gen: int, sweep) -> Path | None:
        if not shutil.which("kicad-cli") or not shutil.which("pdftoppm"):
            return None
        try:
            folder = self.tmp / f"g{gen}"
            path = d.write(folder, self.STEM, *sweep)
            pdf = folder / "sch.pdf"
            subprocess.run(["kicad-cli", "sch", "export", "pdf", "-o", str(pdf), str(path)],
                           check=True, capture_output=True, timeout=60, env=host.env())
            subprocess.run(["pdftoppm", "-png", "-r", "110", "-singlefile", str(pdf), str(folder / "sch")],
                           check=True, capture_output=True, timeout=60, env=host.env())
            return folder / "sch.png"
        except (subprocess.SubprocessError, OSError):
            return None

    def _on_layout(self, lay, diags):
        from ..layout.preview import draw
        fig = self.p_lay.fig
        fig.clear()
        if lay is not None:
            bad = [x for x in diags if getattr(x, "level", "") in ("warning", "error")]
            draw(fig, lay, bad)
            self.add_msgs([("warning", f"layout: {w}") for w in bad[:5]])
        else:
            fig.text(0.05, 0.5, "\n".join(map(str, diags))[:400], fontsize=9)
        self.p_lay.canvas.draw_idle()

    def _on_sch(self, png):
        self.img_sch.load(png)

    # ---- export
    def browse(self):
        d = qt.folder(self, "Folder for the new schematic", self.out_var.get() or self.start_dir)
        if d:
            self.out_var.set(d)

    def export_target(self, name: str) -> tuple[Path, str] | None:
        """(folder of the new schematic, name), asking for the folder / before overwriting; None = cancelled."""
        if not self.out_var.get().strip():
            self.browse()
            if not self.out_var.get().strip():
                return None
        name = self.name_var.get().strip() or name
        d = Path(self.out_var.get().strip()) / name
        f = d / f"{name}.kicad_sch"
        if f.exists() and not qt.ask(self, self.TITLE, f"{f} exists. Overwrite?"):
            return None
        return d, name

    def exported(self, path: Path, open_in_gem: bool, warns: list[str] = ()):
        self.add_msgs([("ok", f"wrote {path}")])
        if warns:
            qt.warning(self, self.TITLE, f"Wrote {path}\n\nWarnings:\n" + "\n".join(warns[:10]))
        if open_in_gem and self.on_open:
            self.on_open(path)
        elif not warns:
            qt.info(self, self.TITLE, f"Wrote {path}")

    def closeEvent(self, e):
        self.gen += 1                         # running workers are superseded
        self._timer.stop()
        self._poll_timer.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)
        super().closeEvent(e)

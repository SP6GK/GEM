"""Simulation and layout of a schematic while it is being edited (spec §21.4): one worker thread, always the latest state."""
from __future__ import annotations

import threading
import time
import warnings
from dataclasses import dataclass, replace
from pathlib import Path

from PySide6 import QtCore

from ..diagnostics import Diagnostic, error, has_errors

FAST_POINTS = 101


@dataclass
class LiveResult:
    design: object
    diags: list[Diagnostic]
    net: object = None                                       # skrf.Network, None after errors
    layout: object = None
    fast: bool = False
    seconds: float = 0.0
    seq: int = 0


def evaluate(design, diags, base_dir: Path | None, fast: bool, simulate: bool = True, layout: bool = True) -> LiveResult:
    """Checks, layout and circuit simulation of a design; errors of any step become diagnostics."""
    from ..checks import check_design
    from ..circuit.engine import simulate as run
    from ..layout.placer import place
    t0, ready = time.perf_counter(), False
    r = LiveResult(design, list(diags), fast=fast)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            r.diags += check_design(design)
            ready = not has_errors(r.diags)                  # a layout that does not close is no obstacle for the circuit
            if layout:
                r.layout, more = place(design)
                r.diags += more
        except Exception as e:                               # noqa: BLE001 - half-drawn schematics must not stop the editor
            r.diags.append(error(None, f"layout: {type(e).__name__}: {e}"))
        if simulate and design.ports and ready:
            try:
                if fast and design.sweep.points > FAST_POINTS:
                    design = replace(design, sweep=replace(design.sweep, points=FAST_POINTS))
                r.net, more = run(design, base_dir)
                r.diags += more
            except Exception as e:                           # noqa: BLE001
                r.diags.append(error(None, f"simulation: {type(e).__name__}: {e}"))
    r.diags = list(dict.fromkeys(r.diags))
    r.seconds = time.perf_counter() - t0
    return r


class LiveSim(QtCore.QObject):
    """Runs the last request; requests that arrive while one runs replace each other."""
    done = QtCore.Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._cond, self._next, self._end, self.seq, self.busy = threading.Condition(), None, False, 0, False
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()

    def request(self, design, diags, base_dir, fast: bool, simulate: bool = True, layout: bool = True):
        with self._cond:
            self.seq += 1
            self.busy = True
            self._next = (self.seq, (design, diags, base_dir, fast, simulate, layout))
            self._cond.notify()

    def stop(self):
        with self._cond:
            self._end = True
            self._cond.notify()
        self._thread.join(5)

    def _run(self):
        while True:
            with self._cond:
                while self._next is None and not self._end:
                    self.busy = False
                    self._cond.wait()
                if self._end:
                    return
                (seq, args), self._next = self._next, None
            r = evaluate(*args)
            r.seq = seq
            if not self._end:
                try:
                    self.done.emit(r)
                except RuntimeError:                         # the window is gone
                    return

import os
import pathlib
import sys
import time

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parent))


class Gui:
    """Off-screen Qt: `wait(cond)` runs the event loop, `shown` lists the message boxes that would open."""

    def __init__(self, app):
        self.app, self.shown = app, []

    def wait(self, cond, timeout: float = 60.0) -> bool:
        t0 = time.time()
        while not cond():
            if time.time() - t0 > timeout:
                return False
            self.app.processEvents()
            time.sleep(0.01)
        return True


@pytest.fixture
def gui(monkeypatch):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from gem.gui import qt
    g = Gui(qt.application())
    for fn in ("info", "warning", "error"):
        monkeypatch.setattr(qt, fn, lambda parent, title, text, fn=fn: g.shown.append(fn))
    monkeypatch.setattr(qt, "ask", lambda *a: True)
    return g

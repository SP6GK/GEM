"""Programs outside GEM (kicad-cli, pdftoppm) and GEM's own child processes, from source or from the frozen package (spec §19)."""
from __future__ import annotations

import os
import sys

FROZEN = bool(getattr(sys, "frozen", False))


def env() -> dict[str, str]:
    """Environment for programs of the host system. The frozen GEM runs with LD_LIBRARY_PATH set to its own libraries, which
    must not reach other programs; PyInstaller keeps the user's value in LD_LIBRARY_PATH_ORIG."""
    e = dict(os.environ)
    if FROZEN:
        orig = e.pop("LD_LIBRARY_PATH_ORIG", None)
        e.pop("LD_LIBRARY_PATH", None)
        if orig:
            e["LD_LIBRARY_PATH"] = orig
    return e


def gem_command(python: str | None = None) -> list[str]:
    """Command that runs the GEM CLI in a child process."""
    if FROZEN and python is None:
        return [sys.executable]
    return [python or sys.executable, "-u", "-m", "gem.cli"]

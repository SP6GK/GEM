"""Generate the gem_rf KiCad symbol library (kicad/gem_rf.kicad_sym).

Run:  .venv/bin/python tools/kicad_symbols.py
The symbol definitions live in gem.kicad_lib.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gem.kicad_lib import (FMT_VERSION, FOOTPRINT_DEFAULT, LIBRARY, defs, pin_offsets, q,  # noqa: E402,F401
                           symbol_sexpr, write_library)

if __name__ == "__main__":
    write_library(LIBRARY)
    print(f"wrote {LIBRARY} ({len(defs())} symbols)")

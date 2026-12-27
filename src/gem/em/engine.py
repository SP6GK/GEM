"""Choice of the openEMS solver engine (EMSETUP Engine, spec §8.5) and the call of the solver.

All engines compute the same equations; they differ in speed and hardware. `gpu` needs an openEMS GPU plugin and a
usable device; without them the run falls back to the standard engine and says so.
"""
from __future__ import annotations

import os
from pathlib import Path

from ..diagnostics import Diagnostic, warning

#: EMSETUP Engine -> openEMS engine name; None = openEMS' own choice (the multithreaded SSE engine)
ENGINES: dict[str, str | None] = {"standard": None, "newcpu": "cpu", "gpu": "gpu"}


def run_fdtd(fdtd, sim_dir: Path, engine: str, log: Path) -> str:
    """Run a set-up openEMS model with its output going to `log`; returns the engine used ('standard' after a fallback).

    The caller redirects the output. Raises RuntimeError if openEMS cannot set the model up."""
    kw = dict(cleanup=True, verbose=1, numThreads=int(os.environ.get("GEM_EM_THREADS", 0)))
    name = ENGINES[engine]
    if name:
        if not fdtd.Run(str(sim_dir), engine=name, **kw):
            return engine
        print(f"GEM: engine '{engine}' not usable, continuing with the standard engine", flush=True)
        kw["engine"] = "fastest"
    if ec := fdtd.Run(str(sim_dir), **kw):
        raise RuntimeError(f"openEMS could not set up the model (error {ec}), see {log}")
    return "standard"


def fallback_warning(wanted: str, log: Path) -> Diagnostic:
    """Why the wanted engine was not used, from the openEMS log."""
    reason = ""
    for line in log.read_text(errors="replace").splitlines():
        if line.startswith("GEM: engine"):
            break
        if "Warning:" in line or "Error:" in line:
            reason = line.split("Warning:")[-1].split("Error:")[-1].strip() if "Warning:" in line or not reason else reason
    return warning(None, f"EM: Engine={wanted} not usable ({reason or 'see ' + str(log)}); the standard engine was used, "
                         "the results are the same, only slower")

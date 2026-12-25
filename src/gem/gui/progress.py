"""Progress of a gem child process from its output and the openEMS logs (no Qt)."""
from __future__ import annotations

import re
from pathlib import Path

ENERGY_RE = re.compile(r"Energy: ~?\s*\S+\s*\(\s*-\s*([\d.]+)\s*dB\)")
PORT_RE = re.compile(r"EM: exciting port (\d+)/(\d+)")
RUNS_RE = re.compile(r"(\d+) port run\(s\)")


class Progress:
    """Fraction 0..1 and a status text for one action.

    sim: circuit (if any) ~5 %, layout/mesh ~5 %, the EM port runs share 85 %
    (inside a run: openEMS energy decay towards the end criterion), plots the rest.
    check / layout / mesh have no measurable steps: `determinate` is False.
    """

    def __init__(self, action: str, mode: str = "circuit", end_crit_db: float = -40.0):
        self.action, self.mode = action, mode
        self.end = abs(end_crit_db) or 40.0
        self.frac = 0.0
        self.status = {"check": "checking schematic", "layout": "generating layout",
                       "mesh": "meshing", "sim": "simulating"}.get(action, action)
        self.runs, self.port = 1, 0
        self.em0 = 0.08 if mode == "em" else 0.13
        self.determinate = action == "sim"

    def _set(self, v: float) -> None:
        self.frac = max(self.frac, min(v, 1.0))

    def line(self, text: str) -> None:
        t = text.strip()
        if t.startswith("circuit ("):
            self.status = "circuit done"
            self._set(0.9 if self.mode == "circuit" else 0.05)
        elif t.startswith("layout preview:"):
            self.status = "layout and mesh preview"
            self._set(self.em0 - 0.03)
        elif t.startswith("EM mesh:"):
            m = RUNS_RE.search(t)
            self.runs = int(m.group(1)) if m else 1
            self.status = t
            self._set(self.em0)
        elif m := PORT_RE.search(t):
            self.port, self.runs = int(m.group(1)), int(m.group(2))
            self.status = f"openEMS: port {self.port}/{self.runs}"
            self._set(self.em0 + 0.85 * (self.port - 1) / self.runs)
        elif t.startswith("EM:") and "-port" in t:
            self.status = "EM done"
            self._set(0.95)
        elif t.startswith("wrote") and "s_params" in t:
            self.status = "plotting"
            self._set(0.97)

    def energy(self, db: float) -> None:
        """openEMS energy (dB below its maximum) during the current port run."""
        if self.port:
            f = min(db / self.end, 1.0)
            self._set(self.em0 + 0.85 * (self.port - 1 + f) / self.runs)
            self.status = f"openEMS: port {self.port}/{self.runs}, energy -{db:.1f} dB of -{self.end:g} dB"

    def done(self, ok: bool) -> None:
        self.frac = 1.0 if ok else self.frac
        self.status = "finished" if ok else "failed"


def last_energy(text: str) -> float | None:
    m = None
    for m in ENERGY_RE.finditer(text):
        pass
    return float(m.group(1)) if m else None


def port_log(out_dir: Path, port: int) -> Path:
    return Path(out_dir) / "em" / f"port_{port}.log"


def diagnostics(lines: list[str]) -> tuple[list[str], list[str]]:
    """(errors, warnings) from gem output lines (Diagnostic format 'error   REF: msg', 'gem: ...')."""
    errs, warns = [], []
    for ln in lines:
        s = ln.strip()
        if s.startswith("error ") or s.startswith("gem:") or s.startswith("Traceback"):
            errs.append(s)
        elif s.startswith("warning "):
            warns.append(s)
    return list(dict.fromkeys(errs)), list(dict.fromkeys(warns))

"""Run one gem child process; stream its output and openEMS energy into a queue (no Tk)."""
from __future__ import annotations

import os
import queue
import subprocess
import threading
import time
from pathlib import Path

from .progress import PORT_RE, last_energy, port_log


class Runner:
    """Messages put on `q`: ("line", text), ("energy", dB), ("done", returncode)."""

    def __init__(self, q: queue.Queue):
        self.q = q
        self.proc: subprocess.Popen | None = None
        self._port = 0
        self._out: Path | None = None

    @property
    def busy(self) -> bool:
        return self.proc is not None and self.proc.poll() is None

    def start(self, cmd: list[str], out_dir: Path, cwd: Path | None = None) -> None:
        if self.busy:
            raise RuntimeError("a job is already running")
        env = dict(os.environ, PYTHONUNBUFFERED="1", MPLBACKEND="Agg")
        self._port, self._out, self._t0 = 0, Path(out_dir), time.time() - 1
        self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                     text=True, bufsize=1, cwd=cwd, env=env)
        threading.Thread(target=self._read, args=(self.proc,), daemon=True).start()
        threading.Thread(target=self._tail, args=(self.proc,), daemon=True).start()

    def _read(self, proc: subprocess.Popen) -> None:
        for line in proc.stdout:
            line = line.rstrip("\n")
            m = PORT_RE.search(line)
            if m:
                self._port = int(m.group(1))
            self.q.put(("line", line))
        self.q.put(("done", proc.wait()))

    def _tail(self, proc: subprocess.Popen) -> None:
        """Follow em/port_<n>.log of the running port for the energy decay."""
        pos: dict[int, int] = {}
        while proc.poll() is None:
            time.sleep(0.5)
            if not self._port or self._out is None:
                continue
            log = port_log(self._out, self._port)
            try:
                st = os.stat(log)
                if st.st_mtime < self._t0:             # left over from an earlier run
                    continue
                if st.st_size < pos.get(self._port, 0):
                    pos[self._port] = 0
                with open(log, "r", errors="replace") as fh:
                    fh.seek(pos.get(self._port, 0))
                    chunk = fh.read()
                    pos[self._port] = fh.tell()
            except OSError:
                continue
            db = last_energy(chunk)
            if db is not None:
                self.q.put(("energy", db))

    def stop(self) -> None:
        if self.busy:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()

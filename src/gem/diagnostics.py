"""User-facing errors/warnings collected during import and checks."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Diagnostic:
    level: str          # "error" | "warning" | "info"
    ref: str | None     # reference designator, if any
    message: str

    def __str__(self) -> str:
        where = f"{self.ref}: " if self.ref else ""
        return f"{self.level:7s} {where}{self.message}"


def error(ref, msg):
    return Diagnostic("error", ref, msg)


def warning(ref, msg):
    return Diagnostic("warning", ref, msg)


def info(ref, msg):
    return Diagnostic("info", ref, msg)


def has_errors(diags) -> bool:
    return any(d.level == "error" for d in diags)

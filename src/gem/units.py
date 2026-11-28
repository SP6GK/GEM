"""Unit handling and value-string parsing (spec §4.3).

Everything returned from this module is SI. Conversion to/from user units
happens only here and in the formatting helpers at the bottom.
"""
from __future__ import annotations

import re
from enum import Enum


class Kind(str, Enum):
    LENGTH = "length"
    FREQ = "freq"
    RES = "resistance"
    ANGLE = "angle"
    COND = "conductivity"
    NUMBER = "number"       # dimensionless float (Er, TanD, Miter)
    INT = "int"             # dimensionless integer (Num, Flip, Points)
    STRING = "string"       # identifiers / filenames (Subst, File)
    IND = "inductance"      # henry; KiCad/SPICE notation ('0.5n', '0.5nH')


class UnitError(ValueError):
    """Bad number or unit. The message is user-facing."""


# Case-insensitive full-unit tables: unit -> SI factor.
_UNITS: dict[Kind, dict[str, float]] = {
    Kind.LENGTH: {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "µm": 1e-6,
                  "nm": 1e-9, "mil": 25.4e-6, "in": 25.4e-3},
    Kind.FREQ: {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9},
    Kind.ANGLE: {"deg": 1.0, "°": 1.0},
    Kind.COND: {"s/m": 1.0},
    Kind.NUMBER: {},
    Kind.INT: {},
}
# Resistance: prefix is case-sensitive (m = milli, M = mega).
_RES_BASES = ("ohm", "ω", "r")
_SI_PREFIX = {"p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "m": 1e-3,
              "": 1.0, "k": 1e3, "K": 1e3, "M": 1e6, "G": 1e9}

# Default unit for a bare number (D11: frequency in MHz).
DEFAULT_FACTOR = {Kind.LENGTH: 1e-3, Kind.FREQ: 1e6, Kind.RES: 1.0, Kind.IND: 1.0,
                  Kind.ANGLE: 1.0, Kind.COND: 1.0, Kind.NUMBER: 1.0, Kind.INT: 1.0}

_NUM_RE = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(.*?)\s*$")


def to_si(text: str, kind: Kind) -> float | int | str:
    """Convert one quantity like '3.05 mm' or '1500' to SI for the given kind."""
    if kind is Kind.STRING:
        return text.strip()
    m = _NUM_RE.match(text)
    if not m:
        raise UnitError(f"'{text}' is not a number")
    number, unit = float(m.group(1)), m.group(2)
    if kind is Kind.IND:
        return parse_component_value(text, "inductance")
    if kind is Kind.INT:
        if unit or number != int(number):
            raise UnitError(f"'{text}' must be an integer")
        return int(number)
    if not unit:
        return number * DEFAULT_FACTOR[kind]
    if kind is Kind.RES:
        for base in _RES_BASES:
            if unit.lower().endswith(base):
                prefix = unit[: len(unit) - len(base)]
                if prefix in _SI_PREFIX:
                    return number * _SI_PREFIX[prefix]
        raise UnitError(f"'{unit}' is not a resistance unit (use Ohm, kOhm, ...)")
    factor = _UNITS[kind].get(unit.lower())
    if factor is None:
        allowed = ", ".join(_UNITS[kind]) or "none (dimensionless)"
        raise UnitError(f"'{unit}' is not a valid {kind.value} unit (allowed: {allowed})")
    return number * factor


# --- value-string grammar ------------------------------------------------

_ASSIGN_RE = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*")


def parse_value_string(text: str) -> dict[str, str]:
    """Split 'W=3.05mm, L = 20 mm; Subst=SUB1' into {'W': '3.05mm', ...}.

    Keys keep their original spelling; values are raw text (unit conversion
    happens per parameter kind). Raises UnitError on malformed input or
    duplicate keys.
    """
    text = text.strip()
    if not text:
        return {}
    matches = list(_ASSIGN_RE.finditer(text))
    if not matches or text[: matches[0].start()].strip(" ,;"):
        raise UnitError(f"expected KEY=VALUE pairs, got '{text}'")
    out: dict[str, str] = {}
    seen: set[str] = set()
    for i, m in enumerate(matches):
        end = matches[i + 1].start() if i + 1 < len(matches) else len(text)
        raw = text[m.end():end].strip().rstrip(",;").strip()
        key = m.group(1)
        if not raw:
            raise UnitError(f"parameter '{key}' has no value")
        if key.lower() in seen:
            raise UnitError(f"parameter '{key}' given twice")
        seen.add(key.lower())
        out[key] = raw
    return out


# --- KiCad component values (R/L/C) --------------------------------------

_COMP_RE = re.compile(
    r"^\s*(\d*\.?\d+)\s*(Meg|meg|[pnuµmkKMGR]?)(\d*)\s*([A-Za-zΩ]*)\s*$")
_COMP_UNITS = {"resistance": ("ohm", "ω", "r", ""), "capacitance": ("f", ""),
               "inductance": ("h", "")}


def parse_component_value(text: str, quantity: str) -> float:
    """Parse KiCad/SPICE-style values: '4k7', '10n', '2.2pF', '47R', '1M'.

    quantity: 'resistance' | 'capacitance' | 'inductance'. 'M' is mega
    (KiCad convention); use 'Meg' or 'm' explicitly where it matters.
    """
    m = _COMP_RE.match(text)
    if not m:
        raise UnitError(f"'{text}' is not a valid {quantity} value")
    mant, prefix, frac, unit = m.groups()
    if frac and "." in mant:
        raise UnitError(f"'{text}' mixes a decimal point and an infix multiplier")
    if unit.lower() not in _COMP_UNITS[quantity]:
        raise UnitError(f"'{unit}' is not a {quantity} unit")
    value = float(mant + ("." + frac if frac else ""))
    if prefix in ("Meg", "meg"):
        return value * 1e6
    if prefix == "R":
        return value
    return value * _SI_PREFIX[prefix]


# --- formatting (user-facing) ---------------------------------------------

def fmt(value: float | int | str, kind: Kind) -> str:
    if kind is Kind.LENGTH:
        return f"{value * 1e3:g} mm"
    if kind is Kind.FREQ:
        return f"{value / 1e6:g} MHz"
    if kind is Kind.RES:
        return f"{value:g} Ω"
    if kind is Kind.ANGLE:
        return f"{value:g}°"
    if kind is Kind.COND:
        return f"{value:.3g} S/m"
    if kind is Kind.IND:
        return f"{value * 1e9:g} nH"
    return str(value)

"""What the editor offers: parts by category, start values of new parts, steps and ranges of values (spec §21.3)."""
from __future__ import annotations

import math
import re

from ..elements import REGISTRY, Category
from ..units import Kind
from .document import GND, Document, set_token, value_tokens

_MODULES = (("Microstrip", "microstrip"), ("Coupled lines", "mclinn"), ("Stripline", "stripline"), ("Grounded CPW", "cpw"),
            ("Antennas", "antenna"))
_NUMBER = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)(.*)$", re.S)


def categories() -> list[tuple[str, list[str]]]:
    """[(category, element types)]; every registered element appears once, GND is the power symbol."""
    by = {}
    for name, c in REGISTRY.items():
        by.setdefault(c.__module__.rsplit(".", 1)[-1], []).append(name)
    out = []
    for title, module in _MODULES:
        names = by.pop(module, [])
        if title == "Microstrip":
            names = [n for n in names if n != "MCLIN"]
        elif title == "Coupled lines":
            names = ["MCLIN", *names, "SCLIN", "SXCLIN"]
        elif title == "Stripline":
            names = [n for n in names if n not in ("SCLIN", "SXCLIN")]
        out.append((title, names))
    out.append(("Lumped", by.pop("lumped", [])))
    out.append(("S-parameters, ideal", by.pop("circuit_only", [])))
    special = by.pop("special", [])
    out.append(("Ports and ground", [n for n in special if REGISTRY[n].category == Category.PORT] + [GND]))
    out.append(("Substrate and setup", [n for n in special if REGISTRY[n].category != Category.PORT]))
    out += [(m, names) for m, names in by.items()]
    return out


def describe(kind: str) -> str:
    return "Ground (net GND)" if kind == GND else REGISTRY[kind].description


def search(text: str) -> list[str]:
    """Element types whose name or description has every word of `text`."""
    words = text.lower().split()
    return [k for _, names in categories() for k in names if all(w in f"{k} {describe(k)}".lower() for w in words)]


def start_value(doc: Document, kind: str) -> str | None:
    """Value of a new part: that of the last part of its type, else the example value with the widths, slots and layer last
    used in this schematic. None = default of the document (ports, controls, lumped parts)."""
    cls = REGISTRY.get(kind)
    if cls is None or cls.category not in (Category.PHYSICAL, Category.IDEAL):
        return None
    last: dict[str, str] = {}
    for s in doc.symbols:
        if s.cls is None or s.cls.category != Category.PHYSICAL or s.cls.__module__ != cls.__module__:
            continue
        if s.type == kind:
            last = {"*": s.value}
        elif "*" not in last and cls.__module__.rsplit(".", 1)[-1] != "antenna":
            for k, v in s.params().items():
                if k in ("W", "S", "Layer", "Subst") or k[:1] == "W" and k[1:].isdigit():
                    last["W" if k[0] == "W" else k] = v
    if "*" in last:
        return last["*"]
    text = cls.example_value
    for k, _, _ in value_tokens(text):
        src = "W" if k[0] == "W" and (k[1:] == "" or k[1:].isdigit()) else k
        if src in last and src in ("W", "S", "Layer"):
            text = set_token(text, k, last[src])
    return f"{text}, Subst={last['Subst']}" if "Subst" in last and cls.param("Subst") else text


def _decimals(step: float) -> int:
    return max(0, -math.floor(math.log10(step) + 1e-9))


def split_value(text: str) -> tuple[float, str] | None:
    """('3.05mm') -> (3.05, 'mm'); None for texts without a number."""
    m = _NUMBER.match(text)
    return (float(m.group(1)), m.group(2)) if m else None


def step_value(text: str, n: int, kind: Kind = Kind.NUMBER, fine: bool = False) -> str:
    """Value n steps up or down, in its own unit: 1 % to 10 % per step (fine: a tenth of it); integers by 1."""
    v = split_value(text)
    if v is None or kind == Kind.STRING:
        return text
    x, unit = v
    if kind == Kind.INT:
        return f"{round(x) + n}{unit}"
    d = 10.0 ** (math.floor(math.log10(abs(x)) + 1e-9) - 1) if x else 0.1
    if fine:
        d /= 10
    y = round(x + n * d, 12)
    if x > 0 >= y:
        return text
    decimals = max(_decimals(d), len(f"{x:.9f}".rstrip("0").split(".")[1]))
    return f"{y:.{decimals}f}{unit}"


def tune_range(text: str, percent: float) -> tuple[float, float, int] | None:
    """(low, high, decimals) of a slider around a value."""
    v = split_value(text)
    if v is None:
        return None
    x = v[0]
    d = abs(x) * percent / 100 or 1.0
    return x - d, x + d, _decimals(10.0 ** math.floor(math.log10(2 * d / 400)))


def line_info(element, design) -> str:
    """Impedance and electrical length of a microstrip line at the middle of the sweep ('' for other parts)."""
    sub = design.substrates.get(element.subst) if element is not None and element.type == "MLIN" else None
    if sub is None:
        return ""
    from ..synth import mstrip
    f = (design.sweep.start + design.sweep.stop) / 2
    try:
        z, _ = mstrip.line(element.params["W"], sub, f)
        deg = math.degrees(mstrip.beta(element.params["W"], sub, f) * element.params["L"])
    except (ValueError, ArithmeticError, KeyError):
        return ""
    return f"{z:.1f} Ω, {deg:.1f}° at {f / 1e9:.4g} GHz"

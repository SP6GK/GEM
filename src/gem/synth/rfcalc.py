"""RF calculator (spec §20.1): level and voltage units, return loss / VSWR, resistive attenuators and splitters,
two-element LC matches. SI units, complex impedances at one frequency; no Qt."""
from __future__ import annotations

import math
from dataclasses import dataclass, field

DB = 20 / math.log(10)


class CalcError(ValueError):
    """Impossible input; the message is for the user."""


# ---- level ---------------------------------------------------------------------------------------------------

LEVEL_UNITS = {"dBm": "dBm", "W": "W", "Vrms": "V rms", "Vp": "V peak", "Vpp": "V pp", "dBV": "dBV", "dBuV": "dBµV",
               "Irms": "A rms"}


def level(value: float, unit: str, z0: float = 50.0) -> dict[str, float]:
    """All representations of the level of a sine wave in a real impedance z0."""
    if z0 <= 0:
        raise CalcError("Z0 must be positive")
    if unit in ("W", "Vrms", "Vp", "Vpp", "Irms") and value <= 0:
        raise CalcError(f"{LEVEL_UNITS[unit]} must be positive")
    p = {"dBm": lambda v: 1e-3 * 10 ** (v / 10), "W": lambda v: v, "Vrms": lambda v: v ** 2 / z0,
         "Vp": lambda v: v ** 2 / (2 * z0), "Vpp": lambda v: v ** 2 / (8 * z0), "Irms": lambda v: v ** 2 * z0,
         "dBV": lambda v: 10 ** (v / 10) / z0, "dBuV": lambda v: 10 ** ((v - 120) / 10) / z0}[unit](value)
    v = math.sqrt(p * z0)
    return {"dBm": 10 * math.log10(p / 1e-3), "W": p, "Vrms": v, "Vp": v * math.sqrt(2), "Vpp": v * 2 * math.sqrt(2),
            "dBV": 20 * math.log10(v), "dBuV": 20 * math.log10(v) + 120, "Irms": v / z0}


# ---- reflection ----------------------------------------------------------------------------------------------

MATCH_UNITS = {"RL": "return loss [dB]", "VSWR": "VSWR", "gamma": "|Γ|", "ML": "mismatch loss [dB]", "Pr": "reflected power [%]"}


def mismatch(value: float, unit: str) -> dict[str, float]:
    """Return loss (positive dB), VSWR, |Γ|, mismatch loss and reflected power from any one of them."""
    lo = {"RL": 0, "VSWR": 1, "gamma": 0, "ML": 0, "Pr": 0}[unit]
    hi = {"gamma": 1, "Pr": 100}.get(unit, math.inf)
    if not lo <= value <= hi:
        raise CalcError(f"{MATCH_UNITS[unit]}: must be {'at least ' + str(lo) if hi == math.inf else f'{lo} to {hi}'}")
    g = {"RL": lambda v: 10 ** (-v / 20), "VSWR": lambda v: (v - 1) / (v + 1) if v < math.inf else 1.0, "gamma": lambda v: v,
         "ML": lambda v: math.sqrt(1 - 10 ** (-v / 10)), "Pr": lambda v: math.sqrt(v / 100)}[unit](value)
    return {"RL": -DB * math.log(g) if g else math.inf, "VSWR": (1 + g) / (1 - g) if g < 1 else math.inf, "gamma": g,
            "ML": -DB / 2 * math.log(1 - g * g) if g < 1 else math.inf, "Pr": 100 * g * g}


def gamma_of(z: complex, z0: float) -> complex:
    return (z - z0) / (z + z0)


# ---- preferred values ------------------------------------------------------------------------------------------

E24 = (1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0, 3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2, 6.8, 7.5, 8.2, 9.1)
SERIES = {"E12": E24[::2], "E24": E24, "E96": tuple(round(10 ** (k / 96), 2) for k in range(96))}


def nearest(value: float, series: str | None) -> float:
    """Closest value of an E series (ratio), or the value itself for None / 'exact'."""
    if series not in SERIES or not 0 < value < math.inf:
        return value
    d = math.floor(math.log10(value))
    return min((m * 10.0 ** k for k in (d - 1, d, d + 1) for m in SERIES[series]), key=lambda v: abs(math.log(v / value)))


# ---- resistive networks ---------------------------------------------------------------------------------------

def _mul(a, b):
    return ((a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]),
            (a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]))


def ladder(parts, z1: float, z2: float) -> dict[str, float]:
    """S-parameters of a ladder of ('series' | 'shunt', Z) from port 1 to port 2, between real z1 and z2."""
    m = ((1, 0), (0, 1))
    for how, z in parts:
        if how == "series":
            m = _mul(m, ((1, z), (0, 1)))
        elif z != math.inf:
            m = _mul(m, ((1, 0), (1 / z if z else 1e12, 1)))
    (a, b), (c, d) = m
    den = a * z2 + b + c * z1 * z2 + d * z1
    return {"s21": 2 * math.sqrt(z1 * z2) / den, "s11": (a * z2 + b - c * z1 * z2 - d * z1) / den,
            "s22": (-a * z2 + b - c * z1 * z2 + d * z1) / den}


def min_loss_db(z1: float, z2: float) -> float:
    """Smallest attenuation of a resistive pad matched at both ends."""
    r = max(z1, z2) / min(z1, z2)
    return 20 * math.log10(math.sqrt(r) + math.sqrt(r - 1))


@dataclass
class Pad:
    kind: str                                 # "pi" | "tee" | "bridged" | "l"
    r: dict[str, float]                       # R1 .. R3 (R4), exact or rounded to a series
    loss_db: float
    rl1_db: float
    rl2_db: float
    power: dict[str, float] = field(default_factory=dict)      # fraction of the input power in each resistor
    notes: list[str] = field(default_factory=list)


PAD_KINDS = {"pi": "Pi", "tee": "Tee", "bridged": "Bridged tee", "l": "Minimum-loss L pad"}


def pad(kind: str, loss_db: float, z1: float = 50.0, z2: float = 50.0, series: str | None = None) -> Pad:
    """Resistive attenuator between real z1 and z2. 'l': the minimum-loss pad (loss_db is not used)."""
    if min(z1, z2) <= 0:
        raise CalcError("impedances must be positive")
    notes = []
    lmin = min_loss_db(z1, z2)
    if kind == "l":
        if math.isclose(z1, z2):
            raise CalcError("the minimum-loss pad needs two different impedances")
        hi, lo = max(z1, z2), min(z1, z2)
        rs, rp = math.sqrt(hi * (hi - lo)), lo * math.sqrt(hi / (hi - lo))
        r = {"R1": rs, "R2": rp}
    else:
        if loss_db <= 0:
            raise CalcError("attenuation must be above 0 dB")
        if loss_db < lmin - 1e-9:
            raise CalcError(f"{z1:g} Ω to {z2:g} Ω needs at least {lmin:.2f} dB")
        n = 10 ** (loss_db / 10)
        root = math.sqrt(z1 * z2 * n)
        k = (n + 1) / (n - 1)
        if kind == "tee":                                             # R1 series, R2 shunt, R3 series
            r2 = 2 * root / (n - 1)
            r = {"R1": max(z1 * k - r2, 0.0), "R2": r2, "R3": max(z2 * k - r2, 0.0)}
        elif kind == "pi":                                            # R1 shunt, R2 series, R3 shunt
            r2 = (n - 1) / 2 * math.sqrt(z1 * z2 / n)
            inv = lambda g: 1 / g if g > 1e-12 else math.inf                                          # noqa: E731
            r = {"R1": inv(k / z1 - 1 / r2), "R2": r2, "R3": inv(k / z2 - 1 / r2)}
        elif kind == "bridged":                                       # R1, R2 = Z0 (series), R3 shunt, R4 bridge
            if not math.isclose(z1, z2):
                raise CalcError("the bridged tee needs equal impedances")
            kv = 10 ** (loss_db / 20)
            r = {"R1": z1, "R2": z1, "R3": z1 / (kv - 1), "R4": z1 * (kv - 1)}
        else:
            raise CalcError(f"unknown attenuator '{kind}'")
    r = {k_: nearest(v, series) for k_, v in r.items()}
    s, p = _solve_pad(kind, r, z1, z2)
    db = lambda x: -20 * math.log10(abs(x)) if abs(x) > 1e-9 else math.inf                            # noqa: E731
    return Pad(kind, r, db(s["s21"]), db(s["s11"]), db(s["s22"]), p, notes)


def _solve_pad(kind, r, z1, z2):
    """S-parameters and the power in each resistor relative to the available input power (source at port 1)."""
    g = lambda x: 0.0 if x == math.inf else 1 / max(x, 1e-9)                                          # noqa: E731
    if kind == "pi":
        el = [("R1", 1, 0), ("R2", 1, 2), ("R3", 2, 0)]
    elif kind == "tee":
        el = [("R1", 1, 3), ("R2", 3, 0), ("R3", 3, 2)]
    elif kind == "bridged":
        el = [("R1", 1, 3), ("R2", 3, 2), ("R3", 3, 0), ("R4", 1, 2)]
    else:                                                             # shunt at the low-impedance end
        el = [("R1", 1, 2), ("R2", 1 if z1 < z2 else 2, 0)]

    def volts(src):                                                   # nodal analysis, nodes 1..3
        import numpy as np
        y, i = np.zeros((3, 3)), np.zeros(3)
        for nm, a, b in el:
            for u, v in ((a, b), (b, a)):
                if u:
                    y[u - 1, u - 1] += g(r[nm])
                    if v:
                        y[u - 1, v - 1] -= g(r[nm])
        y[0, 0] += 1 / z1
        y[1, 1] += 1 / z2
        if not y[2, 2]:
            y[2, 2] = 1.0
        i[src] = 2 / math.sqrt((z1, z2)[src])
        return [0.0, *np.linalg.solve(y, i)]
    a, b = volts(0), volts(1)
    s = {"s11": a[1] / math.sqrt(z1) - 1, "s21": a[2] / math.sqrt(z2), "s22": b[2] / math.sqrt(z2) - 1}
    return s, {nm: float((a[u] - a[v]) ** 2 * g(r[nm])) for nm, u, v in el}


@dataclass
class Splitter:
    kind: str                                 # "star" | "delta"
    n: int                                    # outputs
    r: float
    count: int                                # resistors
    loss_db: float                            # from the input to every output
    rl_db: float
    p_r_in: float = 0.0                       # power in the resistor at the input (fraction of the input power)


def splitter(n: int = 2, z0: float = 50.0, kind: str = "star", series: str | None = None) -> Splitter:
    """Resistive splitter, matched at all ports: star (one resistor per port) or delta (2 outputs only)."""
    if n < 2 or z0 <= 0:
        raise CalcError("a splitter needs at least two outputs and a positive Z0")
    import numpy as np
    if kind == "delta":
        if n != 2:
            raise CalcError("the delta splitter has two outputs; use the star for more")
        r, m = nearest(z0, series), 3
        y = np.full((3, 3), -1 / r)
        np.fill_diagonal(y, 2 / r)
    else:
        r, m = nearest(z0 * (n - 1) / (n + 1), series), n + 1
        y = (np.eye(m) - np.full((m, m), 1 / m)) / r
    s = np.linalg.solve(np.eye(m) + z0 * y, np.eye(m) - z0 * y)
    rl = -20 * math.log10(abs(s[0, 0])) if abs(s[0, 0]) > 1e-9 else math.inf
    i2 = ((1 - s[0, 0]) ** 2) / z0 if kind == "star" else (1 + s[0, 0] - s[1, 0]) ** 2 * z0 / r ** 2
    return Splitter(kind, n, r, m, -20 * math.log10(abs(s[1, 0])), rl, float(i2 * r))


# ---- LC match --------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Part:
    """One lumped part of a ladder: how 'series' | 'shunt', kind 'L' | 'C', value in H or F."""
    how: str
    kind: str
    value: float

    def x(self, f: float) -> float:
        w = 2 * math.pi * f
        return w * self.value if self.kind == "L" else -1 / (w * self.value)


def part_for(how: str, x: float, f: float) -> Part:
    """The L or C with reactance x at f."""
    w = 2 * math.pi * f
    return Part(how, "L", x / w) if x > 0 else Part(how, "C", -1 / (w * x))


def l_match(zl: complex, zin: complex, f: float) -> list[list[Part]]:
    """All two-element (or shorter) LC networks that turn the load zl into zin. Parts are listed from the load on.
    zin is the impedance seen at the input: the conjugate of the source impedance for maximum power."""
    if min(zl.real, zin.real) <= 0:
        raise CalcError("both impedances need a positive real part")
    if f <= 0:
        raise CalcError("the frequency must be positive")
    out: list[list[Part]] = []
    eps = 1e-9 * max(abs(zl), abs(zin))

    def add(*steps):
        parts = [part_for(how, x, f) for how, x in steps if x is not None]
        if not any(all(a.how == b.how and a.kind == b.kind and math.isclose(a.value, b.value, rel_tol=1e-6)
                       for a, b in zip(p, parts)) and len(p) == len(parts) for p in out):
            out.append(parts)

    def series_x(z_from, z_to):                                       # None: no part needed
        x = z_to.imag - z_from.imag
        return None if abs(x) < eps else x

    def shunt_x(z_from, z_to):
        b = (1 / z_to - 1 / z_from).imag
        return None if abs(b) < 1e-9 * abs(1 / z_to) else -1 / b
    # shunt at the load, then series: conductance of the load kept until the resistance is zin.real
    yl, yi = 1 / zl, 1 / zin
    d = yl.real / zin.real - yl.real ** 2
    if d >= -1e-12 * abs(yl) ** 2:
        for sg in (1, -1):
            z = 1 / complex(yl.real, sg * math.sqrt(max(d, 0.0)))
            add(("shunt", shunt_x(zl, z)), ("series", series_x(z, zin)))
    # series at the load, then shunt: resistance of the load kept until the conductance is that of zin
    d = zl.real / yi.real - zl.real ** 2
    if d >= -1e-12 * abs(zl) ** 2:
        for sg in (1, -1):
            z = complex(zl.real, sg * math.sqrt(max(d, 0.0)))
            add(("series", series_x(zl, z)), ("shunt", shunt_x(z, zin)))
    return out


def l_q(zl: complex, parts: list[Part], f: float) -> float:
    """Loaded node Q of the network: the largest |X|/R on the way from the load to the input."""
    z, q = zl, abs(zl.imag) / zl.real
    for p in parts:
        z = z + 1j * p.x(f) if p.how == "series" else 1 / (1 / z + 1 / (1j * p.x(f)))
        q = max(q, abs(z.imag) / z.real)
    return q


def eng(value: float, unit: str, digits: int = 4) -> str:
    """1.2e-9, 'H' -> '1.2 nH'."""
    if value == 0 or not math.isfinite(value):
        return f"{'∞' if value else '0'} {unit}"
    value = float(f"{value:.{digits}g}")                              # 999.99 µW -> 1 mW
    for f, p in ((1e9, "G"), (1e6, "M"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n"), (1e-12, "p"), (1e-15, "f")):
        if abs(value) >= f * (1 - 1e-9):
            return f"{value / f:.{digits}g} {p}{unit}"
    return f"{value:.{digits}g} {unit}"


def num(text: str) -> float:
    """'2.5m', '2.5 mW', '-3', '10 dBm' -> number in base units (prefixes p n u m k M G)."""
    import re
    m = re.fullmatch(r"([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*([a-zA-ZµμΩ%]*)", text.strip().replace(",", "."))
    if not m:
        raise CalcError(f"'{text.strip()}' is not a number")
    v, u = float(m.group(1)), m.group(2)
    scale = {"p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "μ": 1e-6, "m": 1e-3, "k": 1e3, "M": 1e6, "G": 1e9}
    return v * (scale.get(u[0], 1.0) if u else 1.0)


def parse_z(text: str) -> complex:
    """'50', '12.5-j8', '12.5 - 8j', 'j20', '3+j4 Ω' -> complex ohms."""
    import re
    t = re.sub(r"\s|ohm|Ω|Ω", "", text, flags=re.I).replace("i", "j").replace("I", "j").replace("J", "j").replace(",", ".")
    num = r"(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
    m = re.fullmatch(rf"([+-]?{num})?(?:([+-]?)(?:j({num})|({num})j|j))?", t)
    if not t or not m or (m.group(1) and "j" in t and not m.group(2)):
        raise CalcError(f"'{text}' is not an impedance (e.g. 50 or 12.5-j8)")
    x = 0.0
    if "j" in t:
        x = float(m.group(3) or m.group(4) or 1) * (-1 if m.group(2) == "-" else 1)
    return complex(float(m.group(1) or 0), x)


def fmt_z(z: complex, digits: int = 4) -> str:
    im = f"{abs(z.imag):.{digits}g}"
    return f"{z.real:.{digits}g}" + ("" if abs(z.imag) < 1e-9 * max(abs(z), 1e-12) else f" {'+' if z.imag >= 0 else '-'} j{im}") + " Ω"

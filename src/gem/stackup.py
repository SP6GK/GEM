"""Multi-layer stackup (STACKUP symbol, spec §5.2, M19).

Copper layers L1 (top) ... LN (bottom), dielectric k between Lk and Lk+1. Some copper layers are
ground planes (`Gnd`). H are dielectric thicknesses between copper surfaces (as KiCad's stackup);
copper layers are T thick, so layer centres are H + T apart. z = 0 at the centre of LN, z grows
upwards. EM draws copper as sheets at the layer centres; the circuit models use strips of
thickness T centred there.

Layer names: L1..LN, KiCad names (F.Cu, In1.Cu .. In<N-2>.Cu, B.Cu) and Top / Bottom.
STACKUP parameters (value string, '/' separates per-dielectric lists):

    H=0.2mm/1.2mm/0.2mm, Er=4.4 (or 4.3/4.5/4.3), TanD=0.02, T=35um, Gnd=L2/L4[, File=board.kicad_pcb]

With File, thicknesses / Er / TanD / T come from the KiCad board stackup; parameters typed in the
symbol override them.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path


class StackupError(ValueError):
    pass


@dataclass
class Stackup:
    h: list[float]                   # dielectric thicknesses top -> bottom (m), N-1 entries
    er: list[float]
    tand: list[float]
    t: float = 35e-6
    cond: float = 5.8e7
    planes: list[int] = field(default_factory=list)     # 1-based copper layers that are ground planes

    @property
    def n(self) -> int:
        return len(self.h) + 1

    # ---- names
    def index(self, name: str | int | None) -> int:
        """1-based layer number of a layer name (None -> 1, the top)."""
        if name is None or name == "":
            return 1
        if isinstance(name, (int, float)):
            k = int(name)
        else:
            t = str(name).strip()
            low = t.lower()
            if low in ("top", "f.cu", "l1"):
                k = 1
            elif low in ("bottom", "b.cu"):
                k = self.n
            elif m := re.fullmatch(r"l(\d+)", low):
                k = int(m.group(1))
            elif m := re.fullmatch(r"in(\d+)(\.cu)?", low):
                k = int(m.group(1)) + 1
            elif re.fullmatch(r"\d+", low):
                k = int(low)
            else:
                raise StackupError(f"unknown layer '{name}' (use L1..L{self.n}, F.Cu, In1.Cu.., B.Cu)")
        if not 1 <= k <= self.n:
            raise StackupError(f"layer {name} outside the stackup (L1..L{self.n})")
        return k

    def name(self, k: int) -> str:
        return f"L{k}"

    def kicad_name(self, k: int) -> str:
        return "F.Cu" if k == 1 else ("B.Cu" if k == self.n else f"In{k - 1}.Cu")

    # ---- geometry
    def z(self, k: int) -> float:
        """Height of copper layer k's centre (EM sheet) above the centre of LN (m): the dielectrics
        below it plus one copper thickness per copper layer crossed."""
        return float(sum(self.h[k - 1:]) + (self.n - k) * self.t)

    @property
    def thickness(self) -> float:
        """Centre of L1 to centre of LN."""
        return self.z(1)

    def is_plane(self, k: int) -> bool:
        return k in self.planes

    def planes_around(self, k: int) -> tuple[int | None, int | None]:
        """Nearest ground-plane layers above and below layer k (None: none)."""
        above = max((p for p in self.planes if p < k), default=None)
        below = min((p for p in self.planes if p > k), default=None)
        return above, below

    def dielectric_between(self, a: int, b: int) -> list[int]:
        """0-based dielectric indices between copper layers a < b."""
        return list(range(min(a, b) - 1, max(a, b) - 1))

    def kind_of(self, k: int) -> str:
        """'stripline' (planes above and below), 'microstrip' (plane on one side only, outer layer),
        'embedded' (plane on one side, dielectric on both sides) or 'none'."""
        above, below = self.planes_around(k)
        if above and below:
            return "stripline"
        if not above and not below:
            return "none"
        if (below and k == 1) or (above and k == self.n):
            return "microstrip"
        return "embedded"

    def microstrip_equivalent(self, k: int = 1):
        """(H, Er, TanD) of the microstrip formed by outer layer k and its nearest plane (thickness-weighted
        Er / TanD when several dielectrics lie between)."""
        above, below = self.planes_around(k)
        p = below if k == 1 else above
        if p is None or k not in (1, self.n):
            raise StackupError(f"L{k} is not an outer layer with a ground plane on one side (microstrip)")
        ds = self.dielectric_between(k, p)
        hh = sum(self.h[d] for d in ds)
        er = sum(self.er[d] * self.h[d] for d in ds) / hh
        tand = sum(self.tand[d] * self.er[d] * self.h[d] for d in ds) / (er * hh)
        return hh, er, tand

    def summary(self) -> str:
        parts = []
        for k in range(1, self.n + 1):
            parts.append(f"L{k}{' GND' if self.is_plane(k) else ''}")
            if k < self.n:
                d = k - 1
                parts.append(f"{self.h[d] * 1e3:g}mm Er{self.er[d]:g}")
        return " / ".join(parts)


def _list(text, n: int | None, what: str, conv) -> list:
    if text is None or str(text).strip() == "":
        return []
    vals = [conv(x) for x in re.split(r"[/;]", str(text)) if x.strip()]
    if n is not None and len(vals) == 1 and n > 1:
        vals = vals * n
    if n is not None and len(vals) != n:
        raise StackupError(f"{what}: {len(vals)} values for {n} dielectrics")
    return vals


def from_params(p: dict, base_dir: Path | None = None) -> Stackup:
    """Stackup from STACKUP symbol parameters (SI where Kind != STRING)."""
    from .units import Kind, to_si
    base = None
    if p.get("File"):
        path = Path(p["File"])
        if not path.is_absolute() and base_dir is not None:
            path = base_dir / path
        base = from_kicad_pcb(path)
    hs = _list(p.get("H"), None, "H", lambda x: float(to_si(x.strip(), Kind.LENGTH)))
    if not hs:
        if base is None:
            raise StackupError("H: dielectric thicknesses missing (e.g. H=0.2mm/1.2mm/0.2mm) or File=")
        hs = list(base.h)
    n = len(hs)
    er = _list(p.get("Er"), n, "Er", lambda x: float(x)) or (list(base.er) if base else None)
    tand = _list(p.get("TanD"), n, "TanD", lambda x: float(x)) or (list(base.tand) if base else [0.0] * n)
    if not er:
        raise StackupError("Er missing")
    if base is not None and len(base.h) != n:
        raise StackupError(f"H has {n} dielectrics, the board file {len(base.h)}")
    s = Stackup(hs, er, tand, t=p.get("T", base.t if base else 35e-6), cond=p.get("Cond", 5.8e7))
    if any(h <= 0 for h in s.h) or any(e < 1 for e in s.er) or any(not 0 <= t < 1 for t in s.tand):
        raise StackupError("H must be > 0, Er >= 1, 0 <= TanD < 1")
    if s.n < 2:
        raise StackupError("a stackup needs at least 2 copper layers")
    s.planes = sorted({s.index(x.strip()) for x in re.split(r"[/;,\s]+", str(p.get("Gnd", ""))) if x.strip()})
    return s


# ---- KiCad board stackup -------------------------------------------------------------------------

def _sexpr(text: str):
    tokens = re.findall(r'\(|\)|"(?:[^"\\]|\\.)*"|[^\s()]+', text)
    stack: list[list] = [[]]
    for t in tokens:
        if t == "(":
            stack.append([])
        elif t == ")":
            done = stack.pop()
            stack[-1].append(done)
        else:
            stack[-1].append(t[1:-1] if t.startswith('"') else t)
    return stack[0]


def _find(node, key):
    for c in node:
        if isinstance(c, list) and c and c[0] == key:
            yield c


def from_kicad_pcb(path: Path) -> Stackup:
    """Dielectric thicknesses, Er, TanD and copper thickness from the (stackup ...) of a .kicad_pcb."""
    try:
        text = Path(path).read_text()
    except OSError as e:
        raise StackupError(f"File: {e}") from None
    root = _sexpr(text)
    stk = next((s for top in root for setup in _find(top, "setup") for s in _find(setup, "stackup")), None)
    if stk is None:
        raise StackupError(f"File: {path.name} has no board stackup (Board Setup > Physical Stackup)")
    hs, ers, tds, t_cu = [], [], [], None
    pending: list[tuple[float, float, float]] = []
    copper = 0
    for lay in _find(stk, "layer"):
        props = {c[0]: c[1] for c in lay if isinstance(c, list) and len(c) > 1}
        typ = props.get("type", "")
        if typ == "copper":
            if copper and pending:           # dielectrics (core + prepregs) between two copper layers
                h = sum(p[0] for p in pending)
                hs.append(h)
                ers.append(sum(p[0] * p[1] for p in pending) / h)
                tds.append(sum(p[0] * p[2] for p in pending) / h)
            pending = []
            copper += 1
            if "thickness" in props:
                t_cu = float(props["thickness"]) * 1e-3
        elif typ in ("core", "prepreg") and copper:
            pending.append((float(props.get("thickness", 0)) * 1e-3, float(props.get("epsilon_r", 4.5)),
                            float(props.get("loss_tangent", 0.02))))
    if copper < 2:
        raise StackupError(f"File: {path.name}: stackup with fewer than 2 copper layers")
    return Stackup(hs, ers, tds, t=t_cu or 35e-6)

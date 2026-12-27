"""Front-end-independent Design model (spec §5). All values SI."""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

SCHEMA_VERSION = 1


@dataclass
class Substrate:
    """Er/TanD are the values at the reference frequency; `dielectric` (MSUBW)
    adds the wideband causal model eps(f) (gem.dielectric)."""
    name: str
    er: float
    h: float
    t: float
    tand: float
    cond: float
    dielectric: Any = None            # gem.dielectric.Dielectric | None
    kind: str = "MSUB"                # symbol type it came from (MSUB / MSUBW / STACKUP)
    params: dict[str, Any] = field(default_factory=dict)   # symbol parameters (SI), for overrides
    stackup: Any = None               # gem.stackup.Stackup (STACKUP); er/h/tand then describe L1 as microstrip

    def er_f(self, f):
        """Er over frequency (array); constant without a wideband model."""
        import numpy as np
        return self.dielectric.er(f) if self.dielectric else np.full(np.shape(f), self.er, dtype=float)

    def tand_f(self, f):
        import numpy as np
        return self.dielectric.tand(f) if self.dielectric else np.full(np.shape(f), self.tand, dtype=float)

    def at(self, f: float) -> "Substrate":
        """Copy with the scalar Er/TanD taken at f (for quasi-static formulas); keeps the wideband model."""
        if not self.dielectric:
            return self
        from dataclasses import replace
        return replace(self, er=float(self.dielectric.er(f)), tand=float(self.dielectric.tand(f)))


def _substrate_from_dict(v: dict) -> Substrate:
    v = dict(v)
    if v.get("dielectric"):
        from .dielectric import Dielectric
        dd = dict(v["dielectric"])
        dd["poles"] = [tuple(p) for p in dd["poles"]]
        dd["points"] = [tuple(p) for p in dd.get("points", [])]
        v["dielectric"] = Dielectric(**dd)
    if v.get("stackup"):
        from .stackup import Stackup
        v["stackup"] = Stackup(**v["stackup"])
    return Substrate(**v)


@dataclass
class Element:
    ref: str
    type: str
    params: dict[str, Any]
    pins: dict[str, str | None]      # pin number -> net name (None = unconnected)
    subst: str | None = None


@dataclass
class Net:
    name: str
    nodes: list[tuple[str, str]]     # (ref, pin)
    is_ground: bool = False


@dataclass
class Port:
    number: int
    ref: str
    z0: float
    net: str | None


@dataclass
class Sweep:
    start: float = 10e6
    stop: float = 3e9
    points: int = 300
    model: str = "hammerstad"        # circuit model set (spec §9.1): "hammerstad" | "ideal"

    def freqs(self):
        import numpy as np
        return np.linspace(self.start, self.stop, self.points)


@dataclass
class EMSetup:
    mesh_res: float = 20.0
    gap_cells: int = 4               # cells across gaps narrower than H (local refinement)
    via_cells: int = 4               # uniform cells across a via drill (local refinement)
    margin: float | None = None      # None -> 10*H
    air_top: float | None = None     # None -> 15*H
    boundary: str = "PML8"
    end_crit_db: float = -40.0
    max_timesteps: int = 1_000_000
    metal_model: str = "sheet"
    losses: bool = True
    excite: str = "all"
    f_tand: float | None = None      # None -> sweep centre
    fields: str | None = None        # field dumps: None/'off' none, 'on' sweep centre, or frequencies '2GHz 2.4GHz'
    animate: bool = False            # GIF of the instantaneous fields over one RF cycle (needs field dumps)
    ground: str = "plane"            # 'plane' infinite PEC ground; 'board' finite board with ground plane;
                                     # 'none' finite board, no ground plane (antennas, spec §8.8)
    board_margin: float | None = None   # board beyond the copper (open modes); None -> lambda0/4 (board), 2*H (none)
    far_field: str | None = None     # radiation patterns (open modes): None/'on' sweep centre, f list, 'off'
    ff_points: int = 11              # frequencies for gain / efficiency vs f (open modes; 0 = none)
    engine: str = "standard"         # openEMS solver engine: 'standard', 'newcpu' or 'gpu' (gem.em.engine)


@dataclass
class Design:
    name: str
    substrates: dict[str, Substrate] = field(default_factory=dict)
    elements: list[Element] = field(default_factory=list)
    nets: dict[str, Net] = field(default_factory=dict)
    ports: list[Port] = field(default_factory=list)
    sweep: Sweep = field(default_factory=Sweep)
    em_setup: EMSetup = field(default_factory=EMSetup)
    source: str = ""

    def element(self, ref: str) -> Element:
        for e in self.elements:
            if e.ref == ref:
                return e
        raise KeyError(ref)

    # ---- JSON round-trip ----
    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["schema_version"] = SCHEMA_VERSION
        return d

    def save_json(self, path: Path) -> None:
        path.write_text(json.dumps(self.to_dict(), indent=2, ensure_ascii=False))

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "Design":
        if d.get("schema_version") != SCHEMA_VERSION:
            raise ValueError(f"unsupported design schema version {d.get('schema_version')}")
        return cls(
            name=d["name"],
            substrates={k: _substrate_from_dict(v) for k, v in d["substrates"].items()},
            elements=[Element(**e) for e in d["elements"]],
            nets={k: Net(name=v["name"], nodes=[tuple(n) for n in v["nodes"]],
                         is_ground=v["is_ground"]) for k, v in d["nets"].items()},
            ports=[Port(**p) for p in d["ports"]],
            sweep=Sweep(**d["sweep"]),
            em_setup=EMSetup(**d["em_setup"]),
            source=d.get("source", ""),
        )

    @classmethod
    def load_json(cls, path: Path) -> "Design":
        return cls.from_dict(json.loads(Path(path).read_text()))

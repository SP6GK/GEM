"""GUI fields <-> schematic values <-> gem command lines (no Qt; unit-tested).

The schematic stays the source of truth: the GUI shows its values and passes
only the fields the user changed, as `--set 'TARGET: Key=value'` overrides
(gem.options), so the log shows exactly what differs from the schematic.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..build import em_setup_to_params, sweep_to_params
from ..design import Design
from ..elements import REGISTRY
from ..host import gem_command
from ..units import Kind, UnitError, fmt, to_si

# EM settings shown in the GUI: (EMSETUP parameter, label, widget, choices)
EM_FIELDS: list[tuple[str, str, str, tuple[str, ...]]] = [
    ("Engine", "Solver engine", "combo", ("standard", "newcpu", "gpu")),
    ("MeshRes", "Mesh resolution [cells/λ]", "entry", ()),
    ("GapCells", "Cells across narrow gaps", "entry", ()),
    ("ViaCells", "Cells across a via drill", "entry", ()),
    ("EndCrit", "End criterion [dB]", "entry", ()),
    ("MaxTS", "Max. timesteps", "entry", ()),
    ("Margin", "Lateral margin (blank: 10·H)", "entry", ()),
    ("AirTop", "Air above (blank: 15·H)", "entry", ()),
    ("Ftand", "TanD frequency, MSUB (blank: centre)", "entry", ()),
    ("Metal", "Metal model", "combo", ("sheet", "thick")),
    ("Boundary", "Boundary", "combo", ("PML8", "MUR")),
    ("Excite", "Excited ports", "editcombo", ("all", "1")),
    ("Losses", "Losses", "check", ()),
    ("Fields", "Save EM fields (3D results), f:", "fields", ()),
    ("Animate", "Save field animations (GIF, one RF cycle)", "check", ()),
    ("Ground", "Ground (plane: circuits; board/none: antennas)", "combo", ("plane", "board", "none")),
    ("BoardMargin", "Board beyond copper (blank: auto)", "entry", ()),
    ("FarField", "Far-field patterns at (blank: centre)", "entry", ()),
    ("FFPoints", "Gain vs f points", "entry", ()),
]
EM_HINTS = {"Animate": "larger files, ~1 MB per GIF"}       # shown next to the control (orange)
SUBST_FIELDS = ("Er", "H", "T", "TanD", "Fref")
MODES = {"Circuit": "circuit", "EM": "em", "Circuit + EM": "both"}


def show(value: Any, kind: Kind) -> str:
    """SI value -> text the parser reads back (blank for None)."""
    if value is None:
        return ""
    if kind in (Kind.STRING,):
        return str(value)
    if kind is Kind.INT:
        return str(int(value))
    if kind is Kind.NUMBER:
        return f"{value:g}"
    return fmt(value, kind)


def differs(orig: Any, text: str, kind: Kind) -> bool:
    """Has the user changed this field? Raises UnitError for unparsable text."""
    text = text.strip()
    if not text:
        return orig is not None
    if orig is None:
        return True
    if kind is Kind.STRING:
        return text.lower() != str(orig).lower()
    new = to_si(text, kind)
    o = float(orig)
    return abs(float(new) - o) > 1e-9 * max(abs(o), 1e-30)


@dataclass
class Snapshot:
    """What the schematic says (from design.gem.json)."""
    name: str
    sweep: dict[str, Any]
    em: dict[str, Any]
    substrates: dict[str, tuple[str, dict[str, Any]]]      # ref -> (kind, params SI)
    ports: list[int]

    @classmethod
    def of(cls, d: Design) -> "Snapshot":
        subs = {}
        for ref, s in d.substrates.items():
            p = dict(s.params) or {"Er": s.er, "H": s.h, "T": s.t, "TanD": s.tand, "Cond": s.cond}
            subs[ref] = (s.kind, p)
        return cls(d.name, sweep_to_params(d.sweep), em_setup_to_params(d.em_setup), subs,
                   [p.number for p in d.ports])

    def step(self) -> float:
        sw = self.sweep
        return (sw["Stop"] - sw["Start"]) / max(sw["Points"] - 1, 1)


@dataclass
class Fields:
    """Text of the GUI entry fields (what the user sees)."""
    fstart: str = ""
    fstop: str = ""
    count_mode: str = "points"          # "points" | "step"
    count: str = ""
    model: str = "hammerstad"
    em: dict[str, str] = field(default_factory=dict)        # EMSETUP param -> text ("1"/"0" for Losses)
    subst_ref: str = ""
    subst_kind: str = ""
    subst: dict[str, str] = field(default_factory=dict)     # Er/H/T/TanD/Fref -> text
    extra: list[str] = field(default_factory=list)          # free 'TARGET: Key=value' lines


def fields_from(snap: Snapshot, subst_ref: str | None = None) -> Fields:
    sw = snap.sweep
    f = Fields(fstart=show(sw["Start"], Kind.FREQ), fstop=show(sw["Stop"], Kind.FREQ), count_mode="points",
               count=str(sw["Points"]), model=sw["Model"])
    em_cls = REGISTRY["EMSETUP"]
    for name, *_ in EM_FIELDS:
        f.em[name] = show(snap.em.get(name), em_cls.param(name).kind)
    if snap.substrates:
        ref = subst_ref if subst_ref in snap.substrates else next(iter(snap.substrates))
        kind, p = snap.substrates[ref]
        f.subst_ref, f.subst_kind = ref, kind
        cls = REGISTRY["STACKUP" if kind.upper() == "STACKUP" else "MSUBW"]     # STACKUP: H/Er/TanD as lists
        for k in SUBST_FIELDS:
            prm = cls.param(k)
            f.subst[k] = show(p.get(k, prm.default), prm.kind) if prm else ""
    return f


def overrides(snap: Snapshot, f: Fields) -> list[str]:
    """Override strings for the fields that differ from the schematic. Raises UnitError (field named)."""
    out: list[str] = []

    def chk(orig, text, kind, label):
        try:
            return differs(orig, text, kind)
        except UnitError as e:
            raise UnitError(f"{label}: {e}") from None

    sw = snap.sweep
    sp = []
    count_orig = sw["Points"] if f.count_mode == "points" else snap.step()
    count_kind = Kind.INT if f.count_mode == "points" else Kind.FREQ
    if (chk(sw["Start"], f.fstart, Kind.FREQ, "Start") or chk(sw["Stop"], f.fstop, Kind.FREQ, "Stop")
            or chk(count_orig, f.count, count_kind, "Points" if f.count_mode == "points" else "Step")):
        sp = [f"Start={f.fstart.strip()}", f"Stop={f.fstop.strip()}",
              f"{'Points' if f.count_mode == 'points' else 'Step'}={f.count.strip()}"]
    if f.model and f.model.lower() != str(sw["Model"]).lower():
        sp.append(f"Model={f.model}")
    if sp:
        out.append("SP: " + ", ".join(sp))

    em_cls = REGISTRY["EMSETUP"]
    em = []
    for name, label, *_ in EM_FIELDS:
        text = f.em.get(name, "")
        if name not in f.em:
            continue
        if chk(snap.em.get(name), text, em_cls.param(name).kind, label):
            em.append(f"{name}={text.strip() or 'default'}")
    if em:
        out.append("EM: " + ", ".join(em))

    if f.subst_ref and f.subst_ref in snap.substrates:
        kind, p = snap.substrates[f.subst_ref]
        cls = REGISTRY["STACKUP" if kind.upper() == "STACKUP" else "MSUBW"]
        sub = []
        if f.subst_kind and f.subst_kind.upper() != kind.upper():
            sub.append(f"Type={f.subst_kind.upper()}")
        target_cls = REGISTRY[(f.subst_kind or kind).upper()]
        for k in SUBST_FIELDS:
            if not target_cls.param(k) or not cls.param(k) or k not in f.subst:
                continue
            if chk(p.get(k, cls.param(k).default), f.subst[k], cls.param(k).kind, f"{f.subst_ref} {k}"):
                sub.append(f"{k}={f.subst[k].strip() or 'default'}")
        if sub:
            out.append(f"{f.subst_ref}: " + ", ".join(sub))
    out += [x.strip() for x in f.extra if x.strip() and not x.strip().startswith("#")]
    return out


@dataclass
class Job:
    """One child-process action."""
    action: str                      # check | layout | mesh | sim
    schematic: Path
    out_dir: Path
    overrides: list[str] = field(default_factory=list)
    mode: str = "circuit"            # sim: circuit | em | both
    fast: bool = False
    footprint: bool = True
    fp_name: str = ""
    mask: str = "open"
    port_pad: str = ""

    def command(self, python: str | None = None) -> list[str]:
        cmd = [*gem_command(python), self.action]
        if self.action in ("layout", "mesh", "sim"):
            cmd.append("--no-show")
        for o in self.overrides:
            cmd += ["--set", o]
        cmd += ["--out", str(self.out_dir)]
        if self.action == "sim":
            cmd += {"circuit": ["--circuit"], "em": ["--em"], "both": ["--both"]}[self.mode]
            if self.mode != "circuit":
                cmd.append("--yes")
        if self.action in ("sim", "mesh") and self.fast:
            cmd.append("--fast")
        if self.action == "layout":
            if not self.footprint:
                cmd.append("--no-footprint")
            else:
                cmd += ["--mask", self.mask]
                if self.fp_name.strip():
                    cmd += ["--fp-name", self.fp_name.strip()]
                if self.port_pad.strip():
                    cmd += ["--port-pad", self.port_pad.strip()]
        cmd.append(str(self.schematic))
        return cmd


def find_schematic(path: str | Path) -> Path:
    """A .kicad_sch / .gem.json file, or a directory holding exactly one schematic (or one named like it)."""
    p = Path(path).expanduser()
    if p.is_file():
        return p
    if p.is_dir():
        cands = sorted(p.glob("*.kicad_sch"))
        if len(cands) == 1:
            return cands[0]
        named = [c for c in cands if c.stem == p.name]
        if len(named) == 1:
            return named[0]
        if not cands:
            raise FileNotFoundError(f"no .kicad_sch in {p}")
        raise FileNotFoundError(f"{len(cands)} schematics in {p}: choose one ({', '.join(c.name for c in cands)})")
    raise FileNotFoundError(f"{p} does not exist")


def default_out(sch: Path) -> Path:
    return sch.parent / f"{sch.stem.replace('.gem', '')}.gem"

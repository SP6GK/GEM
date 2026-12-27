"""PORT and control symbols (MSUB, MSUBW, SP, EMSETUP)."""
from __future__ import annotations

from typing import Any

from ..units import Kind
from .base import Category, ElementType, Param, ParamError, register


@register
class PORT(ElementType):
    """RF port of the structure; its location is the reference plane (spec §6.4)."""
    name = "PORT"
    category = Category.PORT
    pins = ("1",)
    params = (Param("Num", Kind.INT, required=True, min=1),
              Param("Z", Kind.RES, default=50.0, min=0, exclusive_min=True))
    ref_prefix = "P"
    description = "RF port / reference plane"
    example_value = "Num=1, Z=50Ohm"

    @classmethod
    def pin_width(cls, p, pin):
        return None


@register
class MSUB(ElementType):
    name = "MSUB"
    category = Category.CONTROL
    params = (Param("Er", Kind.NUMBER, required=True, min=1),
              Param("H", Kind.LENGTH, required=True, min=0, exclusive_min=True),
              Param("T", Kind.LENGTH, default=35e-6, min=0),
              Param("TanD", Kind.NUMBER, default=0.0, min=0, max=1),
              Param("Cond", Kind.COND, default=5.8e7, min=0, exclusive_min=True))
    ref_prefix = "SUB"
    description = "Microstrip substrate"
    example_value = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Cond=5.8e7"


@register
class STACKUP(ElementType):
    """Multi-layer stackup (spec §5.2, M19): copper layers L1 (top) .. LN, dielectrics between, ground
    planes. Stripline elements (S*) name their layer; microstrip elements on a stackup use L1."""
    name = "STACKUP"
    category = Category.CONTROL
    params = (Param("H", Kind.STRING, doc="dielectric thicknesses top to bottom, e.g. 0.2mm/1.2mm/0.2mm"),
              Param("Er", Kind.STRING, default="4.4", doc="one value or one per dielectric (4.3/4.5/4.3)"),
              Param("TanD", Kind.STRING, default="0", doc="one value or one per dielectric"),
              Param("T", Kind.LENGTH, default=35e-6, min=0, doc="copper thickness"),
              Param("Cond", Kind.COND, default=5.8e7, min=0, exclusive_min=True),
              Param("Gnd", Kind.STRING, default="", doc="ground-plane layers, e.g. L2/L4"),
              Param("File", Kind.STRING, doc="KiCad board (.kicad_pcb) to take the stackup from"))
    ref_prefix = "SUB"
    description = "Multi-layer stackup (stripline, layer transitions)"
    example_value = "H=0.2mm/1.2mm/0.2mm, Er=4.4, TanD=0.02, Gnd=L2/L4"

    @classmethod
    def validate(cls, p):
        from ..stackup import StackupError, from_params
        if p.get("File"):
            return                           # resolved against the schematic folder in build_substrate
        try:
            from_params(p)
        except StackupError as e:
            raise ParamError(str(e)) from None


@register
class MSUBW(ElementType):
    """Substrate with a wideband causal dielectric model (spec §5.1, M8).

    Er/TanD are given at Fref. Without further data the Er slope follows from
    TanD (Djordjevic-Sarkar); dEr (% per decade), a second point (Er2, TanD2
    at F2) or a measured table File (frequency, Er, TanD) refine it.
    """
    name = "MSUBW"
    category = Category.CONTROL
    params = MSUB.params + (
        Param("Fref", Kind.FREQ, default=1e9, min=0, exclusive_min=True, doc="frequency of Er, TanD"),
        Param("dEr", Kind.NUMBER, min=-50, max=50, doc="Er change in % per decade (default: from TanD)"),
        Param("Er2", Kind.NUMBER, min=1, doc="Er at F2"),
        Param("TanD2", Kind.NUMBER, min=0, max=1, doc="TanD at F2 (default TanD)"),
        Param("F2", Kind.FREQ, min=0, exclusive_min=True),
        Param("File", Kind.STRING, doc="table 'f [GHz], Er, TanD' (relative to the schematic)"))
    ref_prefix = "SUB"
    description = "Microstrip substrate, wideband dielectric"
    example_value = "Er=4.4, H=1.6mm, T=35um, TanD=0.02, Fref=1GHz"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        given = [k for k in ("dEr", "Er2", "File") if p.get(k) is not None]
        if len(given) > 1:
            raise ParamError(f"give only one of dEr, Er2/F2, File (got {', '.join(given)})")
        if (p.get("Er2") is None) != (p.get("F2") is None):
            raise ParamError("Er2 and F2 must be given together")
        if p.get("TanD2") is not None and p.get("Er2") is None:
            raise ParamError("TanD2 needs Er2 and F2")
        if p.get("F2") is not None and abs(p["F2"] / p["Fref"] - 1) < 0.05:
            raise ParamError("F2 must differ from Fref")


@register
class SP(ElementType):
    name = "SP"
    category = Category.CONTROL
    params = (Param("Start", Kind.FREQ, default=10e6, min=0),
              Param("Stop", Kind.FREQ, default=3e9, min=0, exclusive_min=True),
              Param("Step", Kind.FREQ, min=0, exclusive_min=True),
              Param("Points", Kind.INT, min=2),
              Param("Model", Kind.STRING, default="hammerstad", choices=("hammerstad", "ideal"),
                    doc="circuit model set for discontinuities"))
    ref_prefix = "SIM"
    description = "S-parameter sweep (linear)"
    example_value = "Start=10MHz, Stop=3GHz, Step=10MHz"

    @classmethod
    def validate(cls, p: dict[str, Any]) -> None:
        if p["Stop"] <= p["Start"]:
            raise ParamError("Stop must be greater than Start")
        if p.get("Step") is not None and p.get("Points") is not None:
            raise ParamError("give either Step or Points, not both")
        if p.get("Points") is None:
            step = p.get("Step") or 10e6
            p["Points"] = int(round((p["Stop"] - p["Start"]) / step)) + 1
        p.pop("Step", None)


@register
class EMSETUP(ElementType):
    name = "EMSETUP"
    category = Category.CONTROL
    params = (Param("MeshRes", Kind.NUMBER, default=20.0, min=5),
              Param("GapCells", Kind.INT, default=4, min=1, max=20,
                    doc="cells across gaps narrower than H (local refinement)"),
              Param("ViaCells", Kind.INT, default=4, min=2, max=16,
                    doc="uniform cells across a via drill (local refinement)"),
              Param("Margin", Kind.LENGTH, min=0, doc="default 10*H"),
              Param("AirTop", Kind.LENGTH, min=0, doc="default 15*H"),
              Param("Boundary", Kind.STRING, default="PML8", choices=("PML8", "MUR"),
                    doc="absorbing boundaries; port faces always use PML8"),
              Param("EndCrit", Kind.NUMBER, default=-40.0, max=-10, doc="dB"),
              Param("MaxTS", Kind.NUMBER, default=1e6, min=1e3),
              Param("Metal", Kind.STRING, default="sheet", choices=("sheet", "thick")),
              Param("Losses", Kind.INT, default=1, min=0, max=1),
              Param("Excite", Kind.STRING, default="all", doc="'all' or port numbers '1,2'"),
              Param("Ftand", Kind.FREQ, min=0, exclusive_min=True, doc="default sweep centre"),
              Param("Fields", Kind.STRING, doc="EM field dumps (3D results): 'on' = sweep centre or frequencies "
                                               "'2GHz 2.4GHz'; blank/off = none (extra run time and disk)"),
              Param("Animate", Kind.INT, default=0, min=0, max=1,
                    doc="1 = GIF animation of the instantaneous fields over one RF cycle per plane, driven port "
                        "and field frequency (larger files, ~0.5-1 MB each; implies Fields=on if blank)"),
              Param("Ground", Kind.STRING, default="plane", choices=("plane", "board", "none"),
                    doc="plane: infinite ground plane (microstrip circuits); board: finite board with a ground "
                        "plane; none: finite board without ground (antennas, spec §8.8)"),
              Param("BoardMargin", Kind.LENGTH, min=0,
                    doc="board beyond the copper (Ground board/none); default lambda0/4 (board), 2*H (none)"),
              Param("FarField", Kind.STRING, doc="radiation patterns (Ground board/none): blank/on = sweep centre, "
                                                 "frequencies '2.4GHz 2.5GHz', off"),
              Param("FFPoints", Kind.INT, default=11, min=0, max=201,
                    doc="frequencies for gain/efficiency vs f (Ground board/none)"),
              Param("Engine", Kind.STRING, default="standard", choices=("standard", "newcpu", "gpu"),
                    doc="openEMS solver engine, same results: standard; newcpu = newer, faster CPU engine (marked "
                        "experimental by openEMS); gpu = needs an openEMS GPU plugin, else standard is used"))
    ref_prefix = "EM"
    description = "EM (openEMS) simulation settings"
    example_value = "MeshRes=20, Boundary=PML8"

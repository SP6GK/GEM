"""KiCad schematic importer (spec §4.1, §4.2).

Runs `kicad-cli sch export netlist --format kicadxml` and converts the XML
netlist into a Design. All problems are collected as Diagnostics instead of
stopping at the first one.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from . import host
from .design import Design, EMSetup, Element, Net, Port, Substrate, Sweep
from .diagnostics import Diagnostic, error
from .elements import REGISTRY, Category, ParamError
from .units import UnitError, parse_value_string
from .build import SUBSTRATE_TYPES, build_substrate, em_setup_from_params, sweep_from_params

# KiCad Device library symbols accepted as lumped elements.
DEVICE_ALIASES = {
    "R": "R", "R_Small": "R", "R_US": "R", "R_Small_US": "R",
    "C": "C", "C_Small": "C", "C_Polarized": "C", "C_Polarized_Small": "C",
    "L": "L", "L_Small": "L",
}
GROUND_NET_NAMES = {"GND", "0"}


class KicadError(RuntimeError):
    pass


def export_netlist(sch: Path, out_xml: Path) -> None:
    exe = shutil.which("kicad-cli")
    if exe is None:
        raise KicadError("kicad-cli not found on PATH (needs KiCad 8 or newer)")
    proc = subprocess.run([exe, "sch", "export", "netlist", "--format", "kicadxml",
                           "-o", str(out_xml), str(sch)], capture_output=True, text=True, env=host.env())
    if proc.returncode != 0 or not out_xml.exists():
        raise KicadError(f"kicad-cli failed on {sch}:\n{proc.stderr or proc.stdout}")


def load_schematic(sch: Path) -> tuple[Design, list[Diagnostic]]:
    sch = Path(sch)
    with tempfile.TemporaryDirectory() as tmp:
        xml_path = Path(tmp) / "netlist.xml"
        export_netlist(sch, xml_path)
        return parse_netlist(xml_path.read_text(), name=sch.stem, source=str(sch))


def _clean_net_name(name: str) -> str:
    return name[1:] if name.startswith("/") else name


def _element_type(ref: str, lib: str, part: str, fields: dict[str, str]) -> str | None:
    if fields.get("GemType"):
        return fields["GemType"].strip()
    if part in REGISTRY:
        return part
    if lib == "Device" and part in DEVICE_ALIASES:
        return DEVICE_ALIASES[part]
    return None


def parse_netlist(xml_text: str, name: str = "design", source: str = "") -> tuple[Design, list[Diagnostic]]:
    root = ET.fromstring(xml_text)
    diags: list[Diagnostic] = []
    design = Design(name=name, source=source)

    # ---- components ----
    comps = []   # (ref, type, resolved params)
    for comp in root.iter("comp"):
        ref = comp.get("ref")
        value = (comp.findtext("value") or "").strip()
        lib_el = comp.find("libsource")
        lib, part = (lib_el.get("lib", ""), lib_el.get("part", "")) if lib_el is not None else ("", "")
        fields = {f.get("name"): (f.text or "") for f in comp.iter("field")}
        if comp.findtext("footprint") and not fields.get("Footprint"):
            fields["Footprint"] = comp.findtext("footprint")      # netlist keeps it outside <fields>

        etype = _element_type(ref, lib, part, fields)
        if etype is None:
            diags.append(error(ref, f"unsupported symbol '{lib}:{part}' (not a gem_rf or Device R/L/C symbol)"))
            continue
        cls = REGISTRY.get(etype)
        if cls is None:
            diags.append(error(ref, f"unknown GemType '{etype}'"))
            continue

        if cls.category is Category.LUMPED and etype in ("R", "L", "C"):
            raw = {"_value": value}
            # SMD package from the KiCad Footprint field unless a Pkg field is given (spec §6.5)
            if not fields.get("Pkg", "").strip() and fields.get("Footprint", "").strip():
                from .elements.lumped import package_from_footprint
                pkg = package_from_footprint(fields["Footprint"])
                if pkg:
                    raw["Pkg"] = pkg
        else:
            try:
                raw = parse_value_string(value)
            except UnitError as e:
                diags.append(error(ref, f"Value '{value}': {e}"))
                continue
        # Extra symbol fields named like a parameter (spec §4.3).
        lower_raw = {k.lower(): k for k in raw}
        for fname, ftext in fields.items():
            p = cls.param(fname)
            if p is None or not ftext.strip():
                continue
            if p.name.lower() in lower_raw:
                if raw[lower_raw[p.name.lower()]].strip() != ftext.strip():
                    diags.append(error(ref, f"{p.name} given in Value ('{raw[lower_raw[p.name.lower()]]}') "
                                            f"and in field ('{ftext}')"))
                continue
            raw[fname] = ftext
        try:
            params = cls.resolve_params(raw)
        except ParamError as e:
            diags.append(error(ref, f"{etype}: {e}"))
            continue
        comps.append((ref, etype, params))

    # ---- nets ----
    pin_net: dict[tuple[str, str], str] = {}
    for net in root.iter("net"):
        nname = _clean_net_name(net.get("name", ""))
        nodes = [(n.get("ref"), n.get("pin")) for n in net.iter("node")]
        if nname.startswith("unconnected-"):
            continue          # single floating pin: left as None
        is_gnd = nname.upper() in GROUND_NET_NAMES
        design.nets[nname] = Net(name=nname, nodes=nodes, is_ground=is_gnd)
        for node in nodes:
            pin_net[node] = nname

    # ---- distribute components into the model ----
    known_refs = {c[0] for c in comps}
    msubs, sps, ems = [], [], []
    for ref, etype, params in comps:
        cls = REGISTRY[etype]
        if etype in SUBSTRATE_TYPES:
            msubs.append(ref)
            try:
                design.substrates[ref] = build_substrate(ref, etype, params, Path(source).parent if source else None)
            except ValueError as e:
                diags.append(error(ref, str(e)))
                if etype == "STACKUP":
                    continue
                design.substrates[ref] = Substrate(ref, params["Er"], params["H"], params["T"], params["TanD"],
                                                   params["Cond"], kind=etype, params=dict(params))
        elif etype == "SP":
            sps.append(ref)
            design.sweep = sweep_from_params(params)
        elif etype == "EMSETUP":
            ems.append(ref)
            design.em_setup = em_setup_from_params(params)
        elif etype == "PORT":
            design.ports.append(Port(number=params["Num"], ref=ref, z0=params["Z"],
                                     net=pin_net.get((ref, "1"))))
        else:
            pins = {p: pin_net.get((ref, p)) for p in cls.pins}
            subst = params.pop("Subst", None)
            design.elements.append(Element(ref=ref, type=etype, params=params, pins=pins, subst=subst))

    for refs, what in ((sps, "SP"), (ems, "EMSETUP")):
        if len(refs) > 1:
            diags.append(error(None, f"more than one {what} symbol: {', '.join(refs)}"))

    # pins used in the netlist that the element type does not define
    for (ref, pin) in pin_net:
        if ref in known_refs:
            etype = next(c[1] for c in comps if c[0] == ref)
            if REGISTRY[etype].pins and pin not in REGISTRY[etype].pins:
                diags.append(error(ref, f"symbol pin '{pin}' is not a pin of {etype} "
                                        f"(expected {', '.join(REGISTRY[etype].pins)})"))

    # ---- substrate assignment ----
    for el in design.elements:
        cls = REGISTRY[el.type]
        if cls.category is not Category.PHYSICAL:
            # lumped parts with a footprint use the substrate for their pads when there is one
            if cls.has_layout(el.params) and el.subst is None and len(msubs) == 1:
                el.subst = msubs[0]
            elif cls.has_layout(el.params) and el.subst is not None and el.subst not in design.substrates:
                diags.append(error(el.ref, f"Subst='{el.subst}' does not name a substrate (MSUB/MSUBW/STACKUP)"))
            continue
        if el.subst is None:
            if len(msubs) == 1:
                el.subst = msubs[0]
            elif not msubs:
                diags.append(error(el.ref, "no substrate symbol (MSUB/MSUBW/STACKUP) on the schematic"))
            else:
                diags.append(error(el.ref, f"several substrates ({', '.join(msubs)}); set Subst="))
        elif el.subst not in design.substrates:
            diags.append(error(el.ref, f"Subst='{el.subst}' does not name a substrate (MSUB/MSUBW/STACKUP)"))

    design.ports.sort(key=lambda p: p.number)
    design.elements.sort(key=lambda e: _ref_key(e.ref))
    return design, diags


def _ref_key(ref: str):
    head = ref.rstrip("0123456789")
    tail = ref[len(head):]
    return (head, int(tail) if tail else 0)

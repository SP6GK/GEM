"""Connections of an edited schematic without kicad-cli (spec §21.2), written in the form of KiCad's XML netlist, so that the
importer (gem.kicad.parse_netlist) builds the Design the same way for both."""
from __future__ import annotations

from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

from ..design import Design
from ..diagnostics import Diagnostic
from ..kicad import parse_netlist
from .document import Document, Pt, on_segment


class Groups:
    """Connected points: union-find over pins, wire ends, dots, labels and net names."""

    def __init__(self, doc: Document):
        self.parent: dict = {}
        wires, labels = doc.wires(), doc.labels()
        for _, a, b in wires:
            self.join(a, b)
        # a dot or a label connects to a wire it lies on, a pin only to wire ends
        for p in [*(p for _, p in doc.junctions()), *(p for _, p in labels)]:
            for _, a, b in wires:
                if on_segment(p, a, b):
                    self.join(p, a)
        for n, p in labels:
            self.join(p, ("name", n[1]))
        for s in doc.symbols:
            for p in s.pins().values():
                if s.is_power:
                    self.join(p, ("name", s.value))
                else:
                    self.find(p)

    def find(self, x):
        parent = self.parent
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(self, a, b):
        self.parent[self.find(a)] = self.find(b)


def nets(doc: Document) -> list[tuple[str, list[tuple[str, str]]]]:
    """[(net name, [(reference, pin), ...])]. Names follow KiCad: power symbols and labels name a net, others get the name
    of a pin; a single open pin is 'unconnected-(...)'."""
    find = Groups(doc).find
    names: dict = {}                                         # rank, name per anchor
    pins: list[tuple[str, str, Pt]] = []
    for s in doc.symbols:
        for k, p in s.pins().items():
            if s.is_power:
                names.setdefault(("name", s.value), (0, s.value))
            else:
                pins.append((s.ref, k, p))
    for n, _ in doc.labels():
        key = ("name", n[1])
        rank = 1 if n.name == "global_label" else 2
        names[key] = min(names.get(key, (9, "")), (rank, n[1] if rank == 1 else "/" + n[1]))
    groups: dict = {}
    for ref, k, p in pins:
        groups.setdefault(find(p), []).append((ref, k))
    called: dict = {}
    for key, v in names.items():
        called.setdefault(find(key), []).append(v)
    out = []
    for g, nodes in groups.items():
        r, k = min(nodes)
        name = min(called[g])[1] if g in called else f"Net-({r}-Pad{k})" if len(nodes) > 1 else f"unconnected-({r}-Pad{k})"
        out.append((name, sorted(nodes)))
    return sorted(out)


def _comp(s) -> str:
    if s.ref.startswith("#") or s.is_power:
        return ""
    lib, _, part = s.lib_id.rpartition(":")
    f = "".join(f"<field name={quoteattr(k)}>{escape(v)}</field>" for k, v in s.fields().items() if k not in ("Reference", "Value"))
    fp = f"<footprint>{escape(s.prop('Footprint'))}</footprint>" if s.prop("Footprint") else ""
    return (f"<comp ref={quoteattr(s.ref)}><value>{escape(s.value)}</value>{fp}<fields>{f}</fields>"
            f"<libsource lib={quoteattr(lib)} part={quoteattr(part)}/></comp>")


def netlist_xml(doc: Document) -> str:
    comps = [s.doc.memo("xml", s.node, lambda s=s: _comp(s)) for s in doc.symbols]
    ns = "".join(f"<net name={quoteattr(n)}>" + "".join(f"<node ref={quoteattr(r)} pin={quoteattr(k)}/>" for r, k in nodes) + "</net>"
                 for n, nodes in nets(doc))
    return f"<export><components>{''.join(comps)}</components><nets>{ns}</nets></export>"


def design(doc: Document) -> tuple[Design, list[Diagnostic]]:
    """Design model of the document as it is now (saved or not)."""
    src = str(doc.path) if doc.path else str(Path.cwd() / "design.kicad_sch")
    return parse_netlist(netlist_xml(doc), name=doc.path.stem if doc.path else doc.project, source=src)

"""Assemble the Design into a scikit-rf Circuit and solve it (spec §9)."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import skrf as rf
from skrf.circuit import Circuit

from ..design import Design
from ..diagnostics import Diagnostic, error, info
from ..elements import REGISTRY, ParamError
from .models import Z_REF


MODEL_SETS = ("hammerstad", "ideal")


@dataclass
class CircuitContext:
    name: str                       # network name (element reference)
    base_dir: Path                  # for relative file paths (Touchstone blocks)
    model: str = "hammerstad"       # model set (spec §9.1)
    notes: list[str] = field(default_factory=list)   # model-validity remarks -> info diagnostics
    # strip width of the other elements attached at each pin (None: none or ambiguous); lets a
    # model depend on what it is connected to (e.g. a via at the end of a line) without the
    # engine knowing element types
    attached_widths: dict[str, float | None] = field(default_factory=dict)

    @property
    def hammerstad(self) -> bool:
        return self.model == "hammerstad"

    def note(self, msg: str) -> None:
        self.notes.append(msg)


def frequency(design: Design) -> rf.Frequency:
    sw = design.sweep
    return rf.Frequency(sw.start, sw.stop, sw.points, unit="Hz")


def simulate(design: Design, base_dir: Path | None = None,
             model: str | None = None) -> tuple[rf.Network | None, list[Diagnostic]]:
    """Return the N-port network (port i = PORT Num i, reference Z of that PORT).

    model overrides design.sweep.model. Model-validity remarks come back as
    info diagnostics.
    """
    base_dir = Path(base_dir or (Path(design.source).parent if design.source else "."))
    model = (model or design.sweep.model).lower()
    if model not in MODEL_SETS:
        return None, [error(None, f"unknown circuit model set '{model}' (use {' or '.join(MODEL_SETS)})")]
    freq = frequency(design)
    diags: list[Diagnostic] = []
    notes: list[Diagnostic] = []
    nets: dict[str, list[tuple[rf.Network, int]]] = {n: [] for n in design.nets}
    extra: list[list[tuple[rf.Network, int]]] = []

    # wideband substrates: quasi-static closed forms take Er/TanD at the sweep centre;
    # the line models use Er(f), TanD(f) (circuit.models.mline_media)
    f_c = (design.sweep.start + design.sweep.stop) / 2
    subs = {k: s.at(f_c) for k, s in design.substrates.items()}
    by_ref = {e.ref: e for e in design.elements}

    def attached(e, pin):
        net = e.pins.get(pin)
        if net is None or net not in design.nets:
            return None
        ws = set()
        for r, p in design.nets[net].nodes:
            if r == e.ref or r not in by_ref:
                continue
            o = by_ref[r]
            w = REGISTRY[o.type].pin_width(o.params, p)
            if w is not None:
                ws.add(round(w, 12))
        return ws.pop() if len(ws) == 1 else None

    for e in design.elements:
        cls = REGISTRY[e.type]
        subst = subs.get(e.subst) if e.subst else None
        ctx = CircuitContext(e.ref, base_dir, model,
                             attached_widths={pin: attached(e, pin) for pin in cls.pins})
        try:
            ntw = cls.circuit(e.params, subst, freq, ctx)
        except (ParamError, NotImplementedError) as ex:
            diags.append(error(e.ref, str(ex)))
            continue
        notes += [info(e.ref, n) for n in ctx.notes]
        for k, pin in enumerate(cls.pins):
            net = e.pins.get(pin)
            if net is None:
                extra.append([(ntw, k), (Circuit.Open(freq, name=f"open_{e.ref}_{pin}", z0=Z_REF), 0)])
            else:
                nets[net].append((ntw, k))
    if diags:
        return None, diags

    port_nets = []
    for p in sorted(design.ports, key=lambda p: p.number):
        port = Circuit.Port(freq, name=f"P{p.number}", z0=p.z0)
        nets[p.net].insert(0, (port, 0))
        port_nets.append(p.net)

    connections = [nets[n] for n in port_nets]
    for name, cnx in nets.items():
        if name in port_nets or not cnx:
            continue
        if design.nets[name].is_ground:
            cnx = cnx + [(Circuit.Ground(freq, name=f"gnd_{name}", z0=Z_REF), 0)]
        elif len(cnx) == 1:                         # pin on a label-only net: open
            cnx = cnx + [(Circuit.Open(freq, name=f"open_{name}", z0=Z_REF), 0)]
        connections.append(cnx)
    connections += extra

    net = Circuit(connections).network
    net.name = design.name
    return net, notes

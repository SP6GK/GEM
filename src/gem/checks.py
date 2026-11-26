"""Design validation (spec §6.4, §7 step 2). Pure functions on a Design.

Messages prefixed 'EM:' only matter for EM simulation; circuit simulation
can proceed despite them.
"""
from __future__ import annotations

from .design import Design
from .diagnostics import Diagnostic, error, info, warning
from .elements import REGISTRY, Category

WIDTH_TOL = 1e-6        # m, spec §7
PORT_MIN_LEN_H = 5.0    # L_port_min = max(5*H, 5*W), spec §6.4
PORT_MIN_LEN_W = 5.0


def check_design(d: Design) -> list[Diagnostic]:
    out: list[Diagnostic] = []
    els = {e.ref: e for e in d.elements}
    port_refs = {p.ref: p for p in d.ports}

    def is_physical(ref: str) -> bool:
        return ref in els and REGISTRY[els[ref].type].category is Category.PHYSICAL

    # ---- ports ----
    if not d.ports:
        out.append(error(None, "no PORT symbol: at least one port is required"))
    nums = [p.number for p in d.ports]
    dup = sorted({n for n in nums if nums.count(n) > 1})
    if dup:
        out.append(error(None, f"duplicate PORT Num: {dup}"))
    elif nums and sorted(nums) != list(range(1, len(nums) + 1)):
        out.append(error(None, f"PORT numbers must be 1..{len(nums)}, got {sorted(nums)}"))
    for p in d.ports:
        if p.net is None:
            out.append(error(p.ref, "port is not connected"))
            continue
        net = d.nets[p.net]
        if net.is_ground:
            out.append(error(p.ref, "port is connected to ground"))
            continue
        others = [n for n in net.nodes if n[0] != p.ref]
        if len(others) != 1:
            out.append(error(p.ref, f"port net '{p.net}' must connect to exactly one element pin, "
                                    f"found {len(others)}"))

    # ---- nets ----
    for net in d.nets.values():
        phys = [n for n in net.nodes if is_physical(n[0])]
        if net.is_ground:
            for ref, pin in phys:
                out.append(error(ref, f"pin {pin} is on ground net '{net.name}'; microstrip "
                                      f"elements reach ground through MVIA"))
            continue
        if len(phys) > 2:
            refs = ", ".join(f"{r}.{p}" for r, p in phys)
            out.append(error(None, f"net '{net.name}' joins {len(phys)} microstrip pins ({refs}); "
                                   f"use MTEE/MCROSS"))
        if len(phys) == 2:
            (r1, p1), (r2, p2) = phys
            w1 = REGISTRY[els[r1].type].pin_width(els[r1].params, p1)
            w2 = REGISTRY[els[r2].type].pin_width(els[r2].params, p2)
            if w1 is not None and w2 is not None and abs(w1 - w2) > WIDTH_TOL:
                out.append(warning(None, f"width mismatch on net '{net.name}': {r1}.{p1} W={w1*1e3:g} mm, "
                                         f"{r2}.{p2} W={w2*1e3:g} mm; insert MSTEP"))
        if len(net.nodes) == 1 and net.nodes[0][0] in els:
            ref, pin = net.nodes[0]
            out.append(_open_pin_warning(els[ref], pin))

    # ---- unconnected pins ----
    for e in d.elements:
        for pin, net in e.pins.items():
            if net is None:
                out.append(_open_pin_warning(e, pin))

    # ---- EM readiness ----
    circuit_only = [e for e in d.elements if REGISTRY[e.type].category in (Category.IDEAL, Category.LUMPED)]
    if circuit_only:
        names = ", ".join(f"{e.ref} ({e.type})" for e in circuit_only)
        out.append(info(None, f"EM: not possible in v1, circuit-only elements present: {names}"))
    for p in d.ports:
        if p.net is None or p.net not in d.nets:
            continue
        others = [n for n in d.nets[p.net].nodes if n[0] != p.ref]
        if len(others) != 1 or others[0][0] not in els:
            continue
        e = els[others[0][0]]
        if e.type != "MLIN":
            out.append(warning(p.ref, f"EM: element at the port must be an MLIN (found {e.ref} {e.type})"))
        elif e.subst in d.substrates:
            h = d.substrates[e.subst].h
            lmin = max(PORT_MIN_LEN_H * h, PORT_MIN_LEN_W * e.params["W"])
            if e.params["L"] < lmin:
                out.append(warning(p.ref, f"EM: {e.ref} L={e.params['L']*1e3:g} mm is shorter than the "
                                          f"port minimum {lmin*1e3:.3g} mm (max(5H, 5W))"))
    groups = _physical_groups(d, is_physical)
    if len(groups) > 1:
        desc = "; ".join(", ".join(sorted(g)) for g in groups)
        out.append(warning(None, f"EM: microstrip elements form {len(groups)} disconnected structures: {desc}"))
    for g in groups:
        subs = {els[r].subst for r in g}
        if len(subs) > 1:
            out.append(error(None, f"connected structure uses several substrates {sorted(subs)}"))
    return out


def _open_pin_warning(e, pin) -> Diagnostic:
    cat = REGISTRY[e.type].category
    if cat is Category.PHYSICAL and e.type not in ("MOPEN", "MVIA"):
        return warning(e.ref, f"pin {pin} is unconnected: open end without end-effect; add MOPEN")
    return warning(e.ref, f"pin {pin} is unconnected")


def _physical_groups(d: Design, is_physical) -> list[set[str]]:
    parent: dict[str, str] = {}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for e in d.elements:
        if is_physical(e.ref):
            parent[e.ref] = e.ref
    for net in d.nets.values():
        refs = [n[0] for n in net.nodes if n[0] in parent]
        for r in refs[1:]:
            parent[find(r)] = find(refs[0])
    groups: dict[str, set[str]] = {}
    for r in parent:
        groups.setdefault(find(r), set()).add(r)
    return list(groups.values())

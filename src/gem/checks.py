"""Design validation (spec §6.4, §7 step 2). Pure functions on a Design.

Messages prefixed 'EM:' only matter for EM simulation; circuit simulation
can proceed despite them.
"""
from __future__ import annotations

from .design import Design
from .diagnostics import Diagnostic, error, info, warning
from .elements import REGISTRY, Category

WIDTH_TOL = 1e-6        # m, spec §7


def check_design(d: Design) -> list[Diagnostic]:
    out: list[Diagnostic] = []
    els = {e.ref: e for e in d.elements}
    port_refs = {p.ref: p for p in d.ports}

    def is_physical(ref: str) -> bool:
        return ref in els and REGISTRY[els[ref].type].category is Category.PHYSICAL

    def is_layout(ref: str) -> bool:          # placed in the layout: microstrip or footprint part
        return ref in els and REGISTRY[els[ref].type].has_layout(els[ref].params)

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
        if len(others) > 1 and all(n[0] in els and not is_physical(n[0]) for n in others):
            # lumped / ideal parts only (e.g. an LC ladder): fine in a circuit, no reference plane in a layout
            out.append(warning(p.ref, f"EM: port net '{p.net}' joins {len(others)} parts; for a layout put a line and an MTEE "
                                      f"between them"))
        elif len(others) != 1:
            out.append(error(p.ref, f"port net '{p.net}' must connect to exactly one element pin, "
                                    f"found {len(others)}"))

    # ---- nets ----
    for net in d.nets.values():
        phys = [n for n in net.nodes if is_physical(n[0])]
        if net.is_ground:
            for ref, pin in phys:
                out.append(error(ref, f"pin {pin} is on ground net '{net.name}'; microstrip "
                                      f"elements reach ground through MVIA"))
            for ref, pin in net.nodes:
                if is_layout(ref) and not is_physical(ref):
                    out.append(warning(ref, f"EM: pin {pin} is on ground net '{net.name}'; in the layout a "
                                            f"footprint part reaches ground through MVIA"))
            continue
        if len(phys) > 2:
            refs = ", ".join(f"{r}.{p}" for r, p in phys)
            out.append(error(None, f"net '{net.name}' joins {len(phys)} microstrip pins ({refs}); "
                                   f"use MTEE/MCROSS"))
        lay = [n for n in net.nodes if is_layout(n[0])]
        if len(lay) > 2 and len(phys) <= 2:
            refs = ", ".join(f"{r}.{p}" for r, p in lay)
            out.append(warning(None, f"EM: net '{net.name}' joins {len(lay)} layout pins ({refs}); "
                                     f"a footprint part needs its own MTEE branch to be placed"))
        if len(lay) == 2:
            (r1, p1), (r2, p2) = lay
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
    circuit_only = [e for e in d.elements if not is_layout(e.ref)]
    if circuit_only:
        names = ", ".join(f"{e.ref} ({e.type})" for e in circuit_only)
        out.append(info(None, f"EM: not possible, circuit-only elements present: {names}"))
    groups = _physical_groups(d, is_layout)
    if len(groups) > 1:
        desc = "; ".join(", ".join(sorted(g)) for g in groups)
        out.append(warning(None, f"EM: microstrip elements form {len(groups)} disconnected structures: {desc}"))
    for g in groups:
        subs = {els[r].subst for r in g} - {None}
        if len(subs) > 1:
            out.append(error(None, f"connected structure uses several substrates {sorted(subs)}"))
    out += _substrate_checks(d)
    return out


def _substrate_checks(d: Design) -> list[Diagnostic]:
    """Wideband dielectric (MSUBW): conflicts with causality and the fitted values in the sweep."""
    from .dielectric import WARN_ER, WARN_TAND, causal_slope
    out = []
    sw = d.sweep
    for s in d.substrates.values():
        m = s.dielectric
        if m is None:
            continue
        fs = sorted({sw.start if sw.start > 0 else sw.stop / 100, m.f_ref, sw.stop})
        vals = ", ".join(f"{float(m.er(f)):.3f}/{float(m.tand(f)):.4f} @{f / 1e9:g} GHz" for f in fs)
        out.append(info(s.name, f"wideband dielectric: {m.source}; Er/TanD {vals}; "
                                f"slope {m.slope(m.f_ref):+.2f} %/decade at Fref"))
        if m.err_er > WARN_ER or m.err_tand > WARN_TAND:
            hint = (f" (a flat TanD={s.tand:g} implies about {causal_slope(s.tand):+.1f} %/decade)"
                    if s.tand else "")
            out.append(warning(s.name, f"dielectric data are not consistent with a causal model{hint}: "
                                       f"fit deviates up to {m.err_er * 100:.1f} % in Er and "
                                       f"{m.err_tand * 100:.0f} % in TanD over 1 MHz-100 GHz"))
        if m.eps_inf < 1:
            out.append(error(s.name, f"dielectric fit gives Er(inf) = {m.eps_inf:.2f} < 1; check Er/dEr/Er2"))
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

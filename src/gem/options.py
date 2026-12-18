"""Run options: overrides of schematic settings without editing the schematic (spec §4.4, M8).

One mechanism serves the CLI and (later) the GUI:

    apply_overrides(design, ["SP: Stop=6GHz, Points=601", "SUB1: Er=4.3", "TL1: L=21mm"])

Each override is 'TARGET: Key=value, ...' in the schematic Value syntax.
TARGET is SP (sweep), EM (EMSETUP), SUB (the only substrate), a substrate
reference, or any element reference. Values go through the same parsing and
validation as the schematic (units, ranges, cross-checks); errors name the
target and the parameter. 'Key=default' removes an optional value; for a
substrate 'Type=MSUBW' switches to the wideband dielectric model.
"""
from __future__ import annotations

from pathlib import Path

from .build import (SUBSTRATE_TYPES, build_substrate, em_setup_from_params, em_setup_to_params, sweep_from_params,
                    sweep_to_params)
from .design import Design
from .diagnostics import Diagnostic, error, info
from .elements import REGISTRY, ParamError
from .units import UnitError, parse_value_string

SWEEP_TARGETS = ("SP", "SWEEP")
EM_TARGETS = ("EM", "EMSETUP")


def parse_override(text: str) -> tuple[str, dict[str, str]]:
    """'TARGET: K=V, ...' -> (TARGET, {K: V}). Also accepts 'TARGET.K=V'."""
    text = text.strip()
    if ":" in text.split("=", 1)[0]:
        target, rest = text.split(":", 1)
    elif "." in text.split("=", 1)[0]:
        target, rest = text.split(".", 1)
    else:
        raise UnitError(f"override '{text}': expected 'TARGET: Key=value' (e.g. 'SP: Stop=6GHz')")
    return target.strip(), parse_value_string(rest)


def apply_overrides(design: Design, overrides: list[str], base_dir: Path | None = None) -> list[Diagnostic]:
    """Apply overrides in order (later ones win). Returns error/info diagnostics."""
    diags: list[Diagnostic] = []
    if base_dir is None and design.source:
        base_dir = Path(design.source).parent
    for text in overrides:
        try:
            target, raw = parse_override(text)
        except UnitError as e:
            diags.append(error(None, str(e)))
            continue
        if not raw:
            continue
        desc = ", ".join(f"{k}={v}" for k, v in raw.items())
        try:
            what = _apply(design, target, dict(raw), base_dir)
        except (ParamError, UnitError, ValueError) as e:
            diags.append(error(target, f"override: {e}"))
            continue
        diags.append(info(target, f"override {desc} ({what})"))
    return diags


def _apply(design: Design, target: str, raw: dict[str, str], base_dir) -> str:
    t = target.upper()
    if t in SWEEP_TARGETS:
        cls = REGISTRY["SP"]
        cur = sweep_to_params(design.sweep)
        keys = {k.lower() for k in raw}
        if "step" in keys:
            cur.pop("Points")
        elif "points" not in keys and keys & {"start", "stop"} and design.sweep.points > 1:
            # keep the frequency step when only the range changes
            old = design.sweep
            step = (old.stop - old.start) / (old.points - 1)
            cur.pop("Points")
            raw = {**raw, "Step": f"{step:.12g}Hz"}
        design.sweep = sweep_from_params(cls.merge_params(cur, raw))
        return "sweep"
    if t in EM_TARGETS:
        design.em_setup = em_setup_from_params(REGISTRY["EMSETUP"].merge_params(em_setup_to_params(design.em_setup), raw))
        return "EM setup"
    subs = design.substrates
    ref = target
    if t == "SUB" and target not in subs:
        if len(subs) != 1:
            raise ValueError(f"'SUB' needs exactly one substrate, the design has {len(subs)}: {', '.join(subs)}")
        ref = next(iter(subs))
    if ref in subs:
        s = subs[ref]
        kind = s.kind
        tkey = next((k for k in raw if k.lower() == "type"), None)
        if tkey:                                   # switch MSUB <-> MSUBW
            kind = raw.pop(tkey).strip().upper()
            if kind not in ("MSUB", "MSUBW") or s.kind == "STACKUP":
                raise ValueError(f"Type='{kind}': only MSUB <-> MSUBW can be switched")
        cls = REGISTRY[kind]
        cur = dict(s.params) or {"Er": s.er, "H": s.h, "T": s.t, "TanD": s.tand, "Cond": s.cond}
        cur = {k: v for k, v in cur.items() if cls.param(k)}
        subs[ref] = build_substrate(ref, kind, cls.merge_params(cur, raw), base_dir)
        return f"substrate {kind}"
    for e in design.elements:
        if e.ref == target:
            cls = REGISTRY[e.type]
            if any(k.lower() == "subst" for k in raw):
                e.subst = raw.pop(next(k for k in raw if k.lower() == "subst"))
            e.params = cls.merge_params(e.params, raw)
            return e.type
    known = ["SP", "EM"] + list(subs) + [e.ref for e in design.elements]
    raise ValueError(f"unknown target '{target}' (use one of: {', '.join(known)})")

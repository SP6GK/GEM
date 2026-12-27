"""Conversions between control-symbol parameters (SI dicts) and the Design model.

Shared by the KiCad importer and the run-option overrides (gem.options), so a
value set on the command line / GUI goes through exactly the same parsing and
validation as one typed into the schematic.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

from .design import EMSetup, Substrate, Sweep

SUBSTRATE_TYPES = ("MSUB", "MSUBW", "STACKUP")


def build_substrate(ref: str, etype: str, params: dict[str, Any], base_dir: Path | None) -> Substrate:
    """Substrate from MSUB/MSUBW/STACKUP parameters. Raises ValueError (message names the parameter)."""
    if etype == "STACKUP":
        from .stackup import from_params
        stk = from_params(params, base_dir)
        try:
            h, er, tand = stk.microstrip_equivalent(1)
        except ValueError:
            h, er, tand = stk.h[0], stk.er[0], stk.tand[0]
        return Substrate(name=ref, er=er, h=h, t=stk.t, tand=tand, cond=stk.cond, kind=etype,
                         params=dict(params), stackup=stk)
    sub = Substrate(name=ref, er=params["Er"], h=params["H"], t=params["T"], tand=params["TanD"],
                    cond=params["Cond"], kind=etype, params=dict(params))
    if etype == "MSUBW":
        from .dielectric import from_msubw
        sub.dielectric = from_msubw(params, base_dir)
    return sub


def sweep_from_params(p: dict[str, Any]) -> Sweep:
    return Sweep(start=p["Start"], stop=p["Stop"], points=p["Points"], model=p["Model"].lower())


def sweep_to_params(sw: Sweep) -> dict[str, Any]:
    return {"Start": sw.start, "Stop": sw.stop, "Points": sw.points, "Model": sw.model}


_EM_FIELDS = (("MeshRes", "mesh_res"), ("GapCells", "gap_cells"), ("ViaCells", "via_cells"), ("Margin", "margin"), ("AirTop", "air_top"),
              ("Boundary", "boundary"), ("EndCrit", "end_crit_db"), ("MaxTS", "max_timesteps"),
              ("Metal", "metal_model"), ("Losses", "losses"), ("Excite", "excite"), ("Ftand", "f_tand"),
              ("Fields", "fields"), ("Animate", "animate"), ("Ground", "ground"), ("BoardMargin", "board_margin"),
              ("FarField", "far_field"), ("FFPoints", "ff_points"), ("Engine", "engine"))


def em_setup_from_params(p: dict[str, Any]) -> EMSetup:
    return EMSetup(mesh_res=p["MeshRes"], gap_cells=p["GapCells"], via_cells=p["ViaCells"], margin=p.get("Margin"),
                   air_top=p.get("AirTop"), boundary=p["Boundary"].upper(), end_crit_db=p["EndCrit"],
                   max_timesteps=int(p["MaxTS"]), metal_model=p["Metal"].lower(), losses=bool(p["Losses"]),
                   excite=str(p["Excite"]), f_tand=p.get("Ftand"), fields=p.get("Fields"),
                   animate=bool(p.get("Animate", 0)), ground=str(p.get("Ground", "plane")).lower(),
                   board_margin=p.get("BoardMargin"), far_field=p.get("FarField"),
                   ff_points=int(p.get("FFPoints", 11)), engine=str(p.get("Engine", "standard")).lower())


def em_setup_to_params(em: EMSetup) -> dict[str, Any]:
    out = {name: getattr(em, attr) for name, attr in _EM_FIELDS}
    out["Losses"] = int(bool(out["Losses"]))
    out["Animate"] = int(bool(out["Animate"]))
    return {k: v for k, v in out.items() if v is not None}

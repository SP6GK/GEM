# GEM

<img src="src/gem/gui/assets/logo.png" alt="GEM" width="240">

Draw a microstrip circuit in KiCad, then simulate it as a circuit and with
openEMS (FDTD EM). Default band DC–3 GHz. Licence: GPLv3.

Status: **M14** — schematic import, checking, layout generation, circuit
simulation with closed-form and EM-characterised discontinuity models
("hammerstad" set incl. gaps, curves and vias, checked against openEMS),
multi-conductor coupled lines,
chip R/L/C on SMD pads, and openEMS EM simulation, wideband (causal)
FR4-type dielectric model in both, KiCad footprint export, GUI, and a filter
wizard (see `docs/design-spec.md` §12).

## Setup
1. Python ≥ 3.10, KiCad ≥ 8 (`kicad-cli` on PATH), openEMS with Python bindings.
2. `python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"`
3. In KiCad, add `kicad/gem_rf.kicad_sym` to the symbol library table as `gem_rf`
   (the example projects already reference it via a project `sym-lib-table`).

## Drawing a circuit
- Place an `MSUB` (substrate), optionally `SP` (sweep), and `PORT`s (`Num=1`, …).
  The PORT location is the reference plane.
- For wideband work use `MSUBW` instead of `MSUB`: Er and TanD are given at
  `Fref` (default 1 GHz), e.g. `Er=4.4, H=0.8mm, TanD=0.02, Fref=1GHz`. GEM
  builds a causal model (Djordjevic–Sarkar: Er falls ≈ 1.47·TanD per decade).
  Refine it with one of `dEr=-2.5` (% per decade), `Er2=4.25, F2=10GHz`
  (second datasheet point, optional `TanD2`) or `File=fr4.csv` (table
  `f [GHz], Er, TanD`). The same model is used in circuit and EM;
  `gem check` warns if the data are not consistent with causality.
- Elements take parameters in the **Value** field: `W=3.02mm, L=20mm`.
  Microstrip elements: MLIN, MBEND, MCURVE, MTAPER, MSTEP, MOPEN, MGAP, MTEE,
  MCROSS, MCLIN, MCLIN3…MCLIN24 (N coupled lines, e.g. `W=1mm, S=0.5mm, S2=1mm,
  L=10mm`; line k = pins 2k−1/2k), MRSTUB, MVIA (parameters: spec §6.2).
  Bare numbers: lengths in mm, frequencies in MHz.
- Chip R/L/C (gem_rf or KiCad `Device` symbols, value like `100`, `1p`, `10n`)
  get an SMD footprint (0603 by default, or from the KiCad Footprint field;
  fields `Pkg`, `W`, `Ls`) and are simulated in EM as lumped elements across
  their pads (spec §6.5). Connect a part to a line junction through an MTEE
  branch and to ground through an MVIA.
- Layout starts at PORT 1 heading +x; only bends and tees change direction
  (`Angle=+90` = left turn, `Flip=1` mirrors tees/coupled lines).

## Usage
```
gem check examples/V5_branchline/V5_branchline.kicad_sch
```
Writes `<name>.gem/check.txt` and `design.gem.json` next to the schematic.
```
gem layout examples/V5_branchline/V5_branchline.kicad_sch [--no-show]
```
Places the layout, opens a preview window and writes `layout.png`, `layout.svg`
and `layout.gds` (with `pip install gdstk`), plus a KiCad footprint and symbol
in `<name>.gem/kicad/`: `<name>.pretty/<name>.kicad_mod` (copper as F.Cu
polygons, ports as pads `1…N`, vias as `GND` pads, chip-part pads `R1.1…`,
net-tie groups so pcbnew DRC is clean) and `<name>.kicad_sym` (pins = ports +
GND). Add both libraries in KiCad and place the block in your board schematic.
Options: `--fp-name`, `--fp-lib`, `--port-pad 0.5mm`, `--mask open|covered` (default
open: no solder mask on the RF copper), `--no-footprint`.
Check: `/usr/bin/python3 tools/kicad_fp_drc.py <lib>.pretty <name>` (KiCad's
Python) runs pcbnew DRC on the footprint.

```
gem sim examples/V2_open_stub/V2_open_stub.kicad_sch [--no-show]
```
Circuit simulation over the `SP` sweep: writes `circuit.sNp` and
`plots/s_params.png`, `plots/smith.png`. Discontinuities (open ends, gaps,
steps, 90° bends, curved bends, tees, crosses, coupled-line dispersion) use the
"hammerstad" model set; `--model ideal` (or `SP Model=ideal`) switches to
ideal junctions for comparison.
```
gem sim --em   examples/V5_branchline/V5_branchline.kicad_sch   # EM only
gem sim --both examples/V5_branchline/V5_branchline.kicad_sch   # circuit and EM overlaid
```
EM shows the layout preview, writes `mesh_xy.png`, asks for confirmation
(`--yes` skips it), runs openEMS once per port and writes `em.sNp`.
`--fast` gives a coarse smoke run, `--show-mesh` opens the mesh view.
Optional `EMSETUP` symbol: `MeshRes`, `Margin`, `AirTop`, `Boundary`, `EndCrit`,
`MaxTS`, `Metal` (`sheet` default, `thick` = extruded copper), `Losses`,
`Excite`, `Ftand`, `GapCells` (spec §8.6).

## GUI
```
gem gui [design.kicad_sch]
```
Choose the schematic (file or folder) and the output folder, adjust the
sweep, substrate, EM and footprint settings (fields read from the schematic;
changed ones are passed as overrides) in the column on the left, then Run, Check,
Layout or Mesh in the top bar. Tabs on the right show |S| dB, phase, Smith chart, group delay, layout, mesh, the
schematic, 3D fields, radiation patterns and the log. Traces and markers M1–M4 with max/min
search and delta mode are on the *Display* page (click a plot to place the active marker).

## Filter wizard
The **Filter…** button in the top bar (or `gem filter --gui`)
designs distributed microstrip filters and writes them as a GEM schematic:
- lowpass: stepped impedance, open stubs, radial stubs
- highpass: λ/4 shorted stubs
- bandpass: edge-coupled, end-coupled gaps, λ/4 stubs, hairpin (tapped), interdigital (tapped)
- bandstop: λ/4 open stubs

Approximations: Butterworth, Chebyshev, Bessel, Gaussian, linear phase
0.5°/0.05°. The response tab overlays the lumped prototype, the ideal
transmission-line model and GEM's circuit model of the generated layout;
the other tabs show the element table, the KiCad schematic and the layout.
*Export & open in GEM* writes `<folder>/<name>/<name>.kicad_sch` and loads it.
Dimensions include closed-form corrections (open ends, tee reference planes
and junction susceptance, steps, gap capacitance, bends, vias). Hairpin and
interdigital filters are coupled-resonator arrays on one multi-conductor
block: their gaps, taps and lengths are solved on GEM's circuit model, ending
with a short tuning of the whole filter to the prototype (6–20 s); see spec §14.
**Limit-mask mode** (*Mode: Limit mask* in the wizard, or `gem filter --mask`): enter
limits such as `S21 >= -8 dB 1.9GHz..2.1GHz` / `S21 <= -30 dB 0..1.6GHz` /
`S11 <= -12 dB 1.9GHz..2.1GHz`; the wizard derives the filter type and edges, tries every
topology (or the one you pick), Chebyshev and Butterworth and the orders, and ranks the
designs that meet the mask with a 1 dB margin in GEM's lossy circuit model (fewest
resonators, then lowest loss). The plot shows the mask with the chosen design's curves;
the candidate list switches between the ranked designs (spec §14.8).

Command line:
```
gem filter --list
gem filter --mask "S21>=-3dB 0..1.5GHz; S11<=-15dB 0..1.5GHz; S21<=-30dB 2.2GHz..4GHz" -o designs --plot
gem filter --type bp --impl hairpin --f0 2GHz --bw 10% -n 4 --sub-from board.kicad_sch -o designs --plot
gem filter --type bp --impl interdigital --f0 2GHz --bw 200MHz -n 5 --opt "ViaD=0.4mm" 
gem filter --type lp --impl stubs --fc 1.5GHz -n 5 --opt "Zh=120, Zs=25" --sub "Er=3.66, H=0.508mm, TanD=0.004"
```

## Coupler wizard
The **Coupler…** button in the top bar (or `gem coupler --gui`)
designs microstrip dividers and couplers and writes them as a GEM schematic:
- Wilkinson divider: 1–4 sections (equal split, chosen bandwidth), unequal split for one
  section; chip isolation resistors (0603 default, nearest E24 value in the table)
- branch-line (90°) and rat-race (180°) hybrids, any split; isolated / Δ port as a port or
  a chip-R load
- coupled-line directional coupler: 1, 3 or 5 sections (maximally flat); one section gets
  compensation capacitors between the line ends for directivity
- 1-to-N: corporate tree of 2-way blocks (Wilkinson, branch-line, rat-race) with any power
  weights and equal output phases, or a single-stage N-way Wilkinson (star resistors,
  ideal circuit only)

The response tab shows the ideal model and GEM's circuit model of the layout (match,
outputs, isolation, output phase differences); loops in the layout (resistor, ring,
capacitors) close exactly while every arm keeps its electrical length (spec §15).
```
gem coupler --list
gem coupler --type wilkinson --f0 2GHz -o designs --plot
gem coupler --type wilkinson --f0 2GHz --sections 3 --bw 80 --opt "pkg=0402"
gem coupler --type branchline --f0 2.4GHz --coupling 6 --opt "isolated=load"
gem coupler --type ratrace --f0 2GHz -n 4
gem coupler --type wilkinson --f0 1GHz --weights 1,2,2,1
gem coupler --type coupled --f0 2GHz --coupling 15 --sub-from board.kicad_sch
```

## Overrides and plot options
Any schematic value can be changed for one run without editing the schematic:
```
gem sim --both --fstop 6GHz --set "SUB: Type=MSUBW" --set "TL3: L=38mm" design.kicad_sch
gem sim --set "SP: Start=100MHz, Stop=6GHz, Points=601" --set "EM: MeshRes=30, Metal=thick" ...
gem sim --traces S21,S11 --plots db,gd --funit GHz --plot-fmax 4GHz ...
```
`--set 'TARGET: Key=value, ...'` takes SP, EM, SUB (the only substrate), a
substrate or an element reference. Shortcuts: `--fstart --fstop --points
--step --model --metal --mesh-res --gap-cells --via-cells --losses --excite --end-crit
--ftand --out`. `gem list [TYPE]` prints every element's parameters.

## Examples
`examples/V1…V13` are the validation cases (spec §11), generated by
`tools/gen_examples.py`; V12 is a 1 GHz Wilkinson divider with a 0603
100 Ω resistor. V1, V2, V3, V6, V7 and V13 (2.5 GHz stepped-impedance
low-pass on 0.8 mm FR4) use the wideband FR4 substrate and run to 6 GHz.
V14–V17 (hairpin bandpass, open-stub lowpass, edge-coupled bandpass,
interdigital bandpass) were generated by the filter wizard; in EM the
edge-coupled filter matches the circuit model within 1 % and the open-stub
lowpass is 5.8 % low in cutoff (tee width ratio 18, spec §13 Q10). V14 was
redesigned in M12 (one coupled block, curved U-turns); the EM results of V14
and V17 are in spec §11. V18–V22 (Wilkinson, branch-line, rat-race, compensated
10 dB coupler, 1:4 Wilkinson tree at 2 GHz) were generated by the coupler wizard
(`tools/gen_examples.py --couplers`; EM results in spec §15.7).
`tools/validate_models.py` compares both model sets with the EM results.

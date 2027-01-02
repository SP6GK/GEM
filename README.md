# GEM

<img src="src/gem/gui/assets/logo.png" alt="GEM" width="240">

[<img src="docs/images/video.jpg" alt="Video: from KiCad schematic to full-wave EM with GEM" width="720">](https://youtu.be/rNuVVgVvQyQ)

▶ [Watch the demonstration on YouTube](https://youtu.be/rNuVVgVvQyQ)

Draw a planar RF circuit in KiCad or in GEM's own schematic editor ([which one?](#kicad-or-the-built-in-editor)), then simulate it as a
circuit (seconds) and with the openEMS field solver (minutes) from the same schematic. GEM generates the layout, the mesh, S-parameters and plots, and a KiCad footprint of the result.
Default band DC–3 GHz, simple cases checked to 6 GHz.

- **Lines:** microstrip, stripline and other layer stacks, grounded coplanar waveguide with via fences, coupled lines.
- **Circuit models** for bends, tees, steps, gaps, vias and stubs, many of them fitted to openEMS; wideband causal FR4 model.
- **EM simulation** with openEMS: automatic mesh and ports, current and field maps with animation, antenna patterns.
- **Design tools:** filters, dividers and couplers, antennas, transistor matching from load-pull data. Each writes a normal KiCad
  schematic.
- **[Schematic editor](#the-built-in-editor)** for KiCad files with live tuning: response and layout follow while you change a dimension.
- **Calculators:** [LC matching on a live Smith chart](#lc-matching-on-the-smith-chart), line calculator, RF calculator (levels, VSWR, attenuators, splitters).
- **Measurements:** Touchstone files of a real board in the same plots as the simulation.

Everything works from the graphical interface (`gem gui`) and from the command line. The methods, the model sources and all
comparisons between circuit and EM results are in the [design specification](docs/design-spec.md).

**State:** version 0.1.0, developed and tested on Linux. Read [Accuracy and limits](#accuracy-and-limits) before you order a board.

## Screenshots
Interdigital bandpass filter on FR4 (example V17): circuit model (solid) and openEMS (dashed) in one plot.

[![GEM main window with circuit and EM results](docs/images/gui_main.png)](docs/images/gui_main.png)

<table>
<tr>
<td width="50%" valign="top"><a href="docs/images/gui_mesh.png"><img src="docs/images/gui_mesh.png" alt="EM mesh" width="400"></a><br>EM mesh, generated from the layout</td>
<td width="50%" valign="top"><a href="docs/images/gui_fields.png"><img src="docs/images/gui_fields.png" alt="Surface current map" width="400"></a><br>Surface current in a rat-race coupler at 2 GHz (V20)</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="docs/images/gui_radiation.png"><img src="docs/images/gui_radiation.png" alt="3D gain pattern" width="400"></a><br>Radiation: gain of a 2.4 GHz Yagi antenna (V37)</td>
<td width="50%" valign="top"><a href="docs/images/gui_matching.png"><img src="docs/images/gui_matching.png" alt="Transistor matching tool" width="400"></a><br>Transistor matching from load-pull data</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="docs/images/gui_filter.png"><img src="docs/images/gui_filter.png" alt="Filter wizard, response" width="400"></a><br>Filter wizard: hairpin bandpass, ideal and with losses</td>
<td width="50%" valign="top"><a href="docs/images/gui_filter_layout.png"><img src="docs/images/gui_filter_layout.png" alt="Filter wizard, layout" width="400"></a><br>The layout of the same filter</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="docs/images/gui_editor.png"><img src="docs/images/gui_editor.png" alt="Schematic editor" width="400"></a><br><a href="#the-built-in-editor">Schematic editor</a> with live response and layout</td>
<td width="50%" valign="top"><a href="docs/images/gui_smith_done.png"><img src="docs/images/gui_smith_done.png" alt="LC matching on the Smith chart" width="400"></a><br><a href="#lc-matching-on-the-smith-chart">LC matching</a> on a live Smith chart</td>
</tr>
</table>

## Installing the Linux package
For Ubuntu 22.04, Linux Mint 21, Debian 12 and newer (amd64); tested on Ubuntu 24.04 and Mint 21. Python and openEMS are included.
KiCad ≥ 8 is needed to read schematics (`kicad-cli` on PATH; Ubuntu's own KiCad may be older, see kicad.org), poppler-utils for
schematic previews.
```
sudo apt install ./gem-rf_0.1.0_amd64.deb      # remove: sudo apt remove gem-rf
gem-rf gui
```
The program is in the application menu as GEM. The command is `gem-rf`, because `gem` belongs to RubyGems; everything else
below applies with `gem-rf` in place of `gem`. To draw in KiCad, add `/usr/share/gem-rf/kicad/gem_rf.kicad_sym` to the symbol
libraries as `gem_rf`. The examples are read-only in `/usr/share/gem-rf`; copy them together with the library:
`cp -r /usr/share/gem-rf ~/gem-rf`.

## Installing from source
1. Install KiCad ≥ 8 (`kicad-cli` on PATH) and Python ≥ 3.10.
2. In the GEM folder: `python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"`. This gives circuit simulation, layout and all
   design tools; start with `.venv/bin/gem gui`.
3. For EM simulation, build [openEMS](https://docs.openems.de) and install its Python packages `CSXCAD` and `openEMS` into the same
   `.venv`. GEM is tested with openEMS v0.37.0-87-gccb4472; the engines `newcpu` and `gpu` need such a recent version.
4. To draw in KiCad, add `kicad/gem_rf.kicad_sym` to its symbol library table as `gem_rf` (the examples already refer to it).

Tests: `.venv/bin/python -m pytest -q`. Debian package: `packaging/build_deb.sh` (→ `dist/`; needs openEMS in `.venv`, dpkg-deb, strip).

## KiCad or the built-in editor
GEM has one schematic format, the normal KiCad file (`.kicad_sch`). You can draw it in KiCad or in GEM's own editor, and change between the two
at any time. Nothing has to be converted.

<table>
<tr>
<td width="50%" valign="top"><a href="docs/images/sch_kicad.png"><img src="docs/images/sch_kicad.png" alt="Schematic drawn by KiCad" width="400"></a><br>Example V2 as KiCad draws it</td>
<td width="50%" valign="top"><a href="docs/images/sch_gem.png"><img src="docs/images/sch_gem.png" alt="The same schematic in the GEM editor" width="400"></a><br>The same file in the GEM editor</td>
</tr>
</table>

| | KiCad | Built-in editor |
|---|---|---|
| Start | open the schematic in KiCad, then load it in GEM | **Edit…** or **New…** in the top bar, or `gem edit [design.kicad_sch]` |
| Setup | add the `gem_rf` symbol library once | none; the GEM parts are in a list by category |
| Change a dimension | edit the Value text, e.g. `W=3.02mm, L=20mm` | click the single value, or use a field or a slider |
| Result while you draw | none; press Run in GEM | circuit response, layout and checks follow every change |
| Hierarchical sheets and buses | yes | no, such files are refused |
| Good for | schematics with other electronics around the RF part, habits and libraries you already have | pure RF circuits, tuning dimensions, a quick start |

Save in one program before you change the file in the other. If the file was changed by another program, GEM asks before it overwrites it.
KiCad must be installed in both cases: GEM reads the saved file with `kicad-cli` when it simulates.

### The built-in editor
[![Schematic editor with live response and layout](docs/images/gui_editor.png)](docs/images/gui_editor.png)

*Tuning an open stub: the curves and the layout follow the slider (dashed: before).*

- Pick a part from the list on the left and click in the drawing. Click a pin to start a wire. `W` wire, `P` ground, `L` net label, `R` rotate, `X` / `Y`
  mirror, `M` move, `Del` delete, `Ctrl+Z` undo.
- Click a value next to a symbol to change only that value; `Tab` goes to the next one. *Ctrl* + mouse wheel over a value tunes it. The panel on the
  right shows every parameter of the selected parts.
- **Tune** next to a parameter gives a slider. The circuit response and the layout follow while you move it; *Keep as reference* leaves the present
  curves dashed for comparison. Parts selected together (the two arms of a divider, for example) share one slider.
- A click on copper in the layout selects the part in the schematic.
- **Use in GEM** saves the file, loads it in the main window, checks it and generates the layout, which is then shown. From there, run the circuit
  or EM simulation.

[![Main window after Use in GEM: the checked schematic and its layout](docs/images/gui_layout.png)](docs/images/gui_layout.png)

*The main window after* Use in GEM *(Wilkinson divider, example V12).*

## Drawing a circuit
This applies to both editors.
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
  Bare numbers: lengths in mm, frequencies in MHz. `gem list [TYPE]` prints all elements and parameters.
- Stripline and other layers: `STACKUP` instead of `MSUB`, elements `S…` with `Layer=` (spec §5.2, §6.7). Grounded
  coplanar waveguide: elements `CPW…` with side grounds and via fence (spec §6.8). Antennas: `PATCH`, `DIPOLE`,
  `BOWTIE`, `YAGI`, `LPDA` (spec §6.6).
- Chip R/L/C (gem_rf or KiCad `Device` symbols, value like `100`, `1p`, `10n`)
  get an SMD footprint (0603 by default, or from the KiCad Footprint field;
  fields `Pkg`, `W`, `Ls`, for capacitors also `ESR`) and are simulated in EM as lumped elements across
  their pads (spec §6.5). `File=part.s2p` on a capacitor uses the manufacturer's S-parameters instead: as measured in the
  circuit simulation, as a fitted series R-L-C in EM. Connect a part to a line junction through an MTEE
  branch and to ground through an MVIA.
- Layout starts at PORT 1 heading +x; only bends and tees change direction
  (`Angle=+90` = left turn, `Flip=1` mirrors tees/coupled lines).

## Command line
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
`Excite`, `Ftand`, `GapCells`, `Engine` (spec §8.6).

## EM solver engine
| Engine | What it is |
|---|---|
| `standard` (default) | the multithreaded CPU engine of openEMS |
| `newcpu` | the newer CPU engine of openEMS: 2–7 times faster in our tests with the same results. openEMS calls it experimental |
| `gpu` | graphics card, needs a plugin (below) |

Choose it with `--engine`, in the EM settings of the GUI or with `Engine=` in `EMSETUP`. If the engine cannot run, GEM warns and uses the
standard one. On an i5-12600K a GTX 1060 was faster than `newcpu` only on small boards, but it leaves the CPU free (spec §8.5).

### Adding the GPU plugin
The plugin is not part of GEM or of its package: it contains parts of NVIDIA's CUDA runtime, whose licence does not fit openEMS' GPL
for distribution. You can build it for your own use (tested with a GTX 1060; needs an NVIDIA driver, git, CMake ≥ 3.24 and a C++ compiler).
A plugin works only with the openEMS build it was made for, so this needs GEM installed from source with an openEMS you built yourself; it
does not work with the Linux package.

1. Keep the openEMS sources from which you built the installed openEMS.
2. Build the plugin. The script downloads about 55 MB (NVIDIA CUDA 12.6 parts under NVIDIA's licence, AMD's HIP headers) into `build/gpu`,
   needs no root rights and does not change openEMS:
   ```
   OPENEMS_SRC=~/openEMS-Project OPENEMS_PREFIX=~/opt/openEMS tools/build_gpu_plugin.sh ~/openems-gpu
   ```
   `OPENEMS_SRC` is the folder with the source trees, `OPENEMS_PREFIX` the folder in which openEMS is installed.
3. Tell openEMS where it is, for example in `~/.profile`: `export OPENEMS_PLUGIN_PATH=~/openems-gpu`
4. Check: `gem sim --em --engine gpu --fast --yes examples/V1_mlin50/V1_mlin50.kicad_sch` must not print a warning that the GPU is not usable.

Build the plugin again after every openEMS update. AMD cards are supported by openEMS
through ROCm, but this is not tested with GEM.

## GUI
```
gem gui [design.kicad_sch]
```
Choose the schematic (file or folder) or draw one with **New…**, set the output folder, adjust the
sweep, substrate, EM and footprint settings (fields read from the schematic;
changed ones are passed as overrides) in the column on the left, then Run, Check,
Layout or Mesh in the top bar. Tabs on the right show |S| dB, phase, Smith chart, group delay, layout, mesh, the
schematic, 3D fields, radiation patterns and the log. Traces and markers M1–M4 with max/min
search and delta mode are on the *Display* page (click a plot to place the active marker).

**Measured data:** *Display > Measured data > Add file…* puts Touchstone files of a real board into all plots and into the marker readout,
and shows the largest difference to the simulation. *Port order* `2,1` swaps the ports of a file. *Color* gives the traces of a file one
colour of your choice, and the line style then tells S11, S21 and the others apart; without it they have the colours of the S-parameters. The data are converted to the PORT
impedances of the schematic. GEM remembers the files of each schematic. On the command line:
`gem sim --both --measured board.s2p design.kicad_sch` (with port order: `board.s2p@2,1`).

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

## Antenna wizard
**Antenna…** in the top bar, or `gem antenna --gui`: inset-fed patch, printed dipole, bow-tie, Yagi and log-periodic array. The
closed-form design can be tuned on EM runs (`--tune-em`); the *Radiation* tab shows patterns, gain and efficiency (spec §16).
```
gem antenna --list
gem antenna --type patch --f0 2.4GHz -o designs
gem sim --em designs/patch_2p4GHz/patch_2p4GHz.kicad_sch
```

## Transistor matching
**Matching…** in the top bar, or `gem match --gui`: input and output networks for a power transistor from the load-pull table of its
data sheet, over a band (spec §18).
- Networks of rectangular line sections (default), lines with shunt capacitors, or lines with open stubs; 1–4 sections per side.
- Quarter-wave DC feed with capacitor or radial stub, straight or meandered; source vias are part of the design.
- DC-block capacitor: value, package, ESR and ESL, or the manufacturer's S-parameter file (`.s2p` in series or shunt
  connection, `.s1p`), or no capacitor. An S-parameter file is copied next to the exported schematic.

Load-pull table, one line per frequency (P, gain and efficiency are optional): `1840 ; 1.6 - j5.8 ; 3.0 - j1.2 ; 44 ; 19.6 ; 62.6`
for f [MHz] ; Zs ; Zl ; P [W] ; gain [dB] ; efficiency [%]. Zs and Zl are the impedances the board presents to the transistor.
```
gem match --table loadpull.txt --f 1810MHz-1880MHz --sections 2 --sections-out 1 --vias 20 --sub "Er=3.66, H=0.508mm, TanD=0.0037" -o designs
gem match --table loadpull.txt --f 1840MHz --dc-block 33p --dc-pkg 0402 --dc-esr 0.08 --no-write
gem match --table loadpull.txt --f 1840MHz --dc-file GRM_100p.s2p -o designs
```
Power and gain are estimates from the table; GEM has no nonlinear simulation and does not check stability.

## Line calculator
**TX line…** in the top bar, or `gem txline`: width from impedance and back, length from phase, for microstrip, stripline and CPWG.
```
gem txline --type microstrip --z0 50 --f 2GHz --e 90 --sub "Er=4.4, H=1.6mm"
```

## LC matching on the Smith chart
**LC / Smith…** in the top bar, or `gem calc smith`: build a matching network part by part and see how each L or C moves the impedance.

<table>
<tr>
<td width="50%" valign="top"><a href="docs/images/gui_smith.png"><img src="docs/images/gui_smith.png" alt="Smith chart tool, value follows the cursor" width="400"></a><br>The parallel C follows the cursor</td>
<td width="50%" valign="top"><a href="docs/images/gui_smith_done.png"><img src="docs/images/gui_smith_done.png" alt="Smith chart tool, finished match" width="400"></a><br>The finished match, 10 − j20 Ω to 50 Ω at 1 GHz</td>
</tr>
</table>

1. Enter the impedance of the port, the impedance to match to and the frequency. The port impedance can also come from a measured `.s1p` file,
   e.g. of an antenna.
2. Press *Series L*, *Series C*, *Parallel L* or *Parallel C* and move the cursor over the chart. The value follows the cursor; a click keeps it.
   The circuit and S11 / S21 over frequency follow at once.
3. Add parts until the path ends at the star. The value snaps to the circles from which the next part reaches the target.

Values can be typed, moved again or taken from E12 / E24, and L and C can have a Q. The network can be exported as a KiCad schematic when both
impedances are real.

## RF calculator
**RF calc…** (or `gem calc gui`) calculates while you type:

[<img src="docs/images/gui_rfcalc.png" alt="RF calculator: attenuator with standard resistors" width="600">](docs/images/gui_rfcalc.png)

- dBm, W, V rms, V peak, V pp, dBV, dBµV and current in any Z0
- return loss, VSWR, |Γ|, mismatch loss and reflected power, also from an impedance
- Pi, tee and bridged-tee attenuators and minimum-loss pads, also between different impedances, with E12–E96 values and the power in
  each resistor
- resistive splitters (star with 2 to 16 outputs, delta)
- all two-part LC matches between two complex impedances, with their response
```
gem calc level 632mVpp          gem calc vswr 1.5          gem calc rl 20
gem calc pad 10 --series E24    gem calc splitter --n 3    gem calc lmatch 50 10-j5 --f 1GHz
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
--ftand --engine --fields --out`. `gem list [TYPE]` prints every element's parameters.

## Examples
`examples/V1…V40` are the validation cases; spec §11, §15.7, §16 and §18 compare their circuit and EM results.

| Examples | Content |
|---|---|
| V1–V13 | lines, stubs, bends, gap, couplers, via, radial stub, taper, Wilkinson divider with chip resistor, low-pass to 6 GHz |
| V14–V17 | filter wizard: hairpin, open-stub low-pass, edge-coupled, interdigital |
| V18–V22 | coupler wizard: Wilkinson, branch-line, rat-race, compensated coupler, 1:4 tree |
| V23–V25, V36–V38 | antennas: patch, dipoles, bow-tie, Yagi, log-periodic |
| V26–V33 | stripline, broadside coupler, layer transition, grounded coplanar waveguide |
| V34, V35, V39, V40 | transistor matching with capacitors and with lines only |

`tools/gen_examples.py` generates them, `tools/validate_models.py` compares the model sets with the EM results.

## Accuracy and limits
- The circuit models are compared with openEMS, not with measured boards. Resonances of the simple cases agree within about
  1–2 %. Known larger differences: the match of the Wilkinson dividers V18 and V22 is centred about 8 % lower in EM, and the coupling peak
  of the compensated coupler V21 about 28 % lower (spec §13 Q13, Q14).
- Simulate the final layout in EM. If in doubt, repeat with a finer mesh (`--mesh-res`) and with `--metal thick`.
- Microstrip copper is an infinitely thin sheet in EM by default, the ground plane is infinite except for antennas, and surface roughness is not
  modelled.
- Capacitors have no loss unless you enter an `ESR`. Large lossless capacitors can ring in EM (spec §18.3).
- Not available: nonlinear simulation, thermal simulation, components inside packages, Windows and macOS packages.

## Licence
GPL-3.0-or-later, see [LICENSE](LICENSE). openEMS (GPL), CSXCAD (LGPL), Qt / PySide6 (LGPL), scikit-rf and the other libraries keep their own
licences; the Linux package lists them in `/usr/share/doc/gem-rf`.

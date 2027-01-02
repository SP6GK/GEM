# GEM — Design Specification

Status: **version 0.1.0, release preparation** (2027-01-02; the schematic editor is part of it, user decision); implemented milestones: §12. The README is the user's introduction.
Working name **GEM** (package/CLI `gem`). Licence: **GPLv3**.

## 1. Goal

An external tool (command line and GUI) that takes a **KiCad schematic**, drawn in KiCad or in GEM's own editor (§21), of a planar RF
circuit (microstrip, stripline, grounded coplanar waveguide, printed antennas) and:

1. parses it into a front-end-independent **Design model**,
2. runs a **circuit simulation** (closed-form models, seconds),
3. generates the physical **layout** from the netlist,
4. builds a **mesh** and an **openEMS** FDTD simulation of that layout,
5. writes Touchstone results and **plots** circuit vs. EM.

Default frequency range: **DC … 3 GHz** (SP default). All defaults, tolerances and reference
cases in this document were chosen for that range; since M8 the simple
validation cases and V13 are also checked to **6 GHz** on a wideband FR4
substrate (§11).

### Non-goals (v1)
- Nonlinear / harmonic-balance simulation, active device models.
- EM–circuit co-simulation (§9). Chip R/L/C are in the EM run as lumped elements since M7 (§6.5).

Multilayer stackups, stripline and grounded CPW were non-goals at first and came with M19 and M20, an own schematic editor with M28
(user 2027-01-01). KiCad files stay the only schematic format.

## 2. Decisions taken

| # | Decision | Choice |
|---|----------|--------|
| D1 | Front end | KiCad schematic (`.kicad_sch`), tool runs externally |
| D2 | Parameter entry | Symbol **Value** field string, e.g. `W=3.05mm, L=20mm` |
| D3 | Layout direction | Explicit: start at Port 1 heading +x; only bends/tees change direction. Schematic drawing geometry is ignored |
| D4 | Naming | ADS convention: `TLIN` = ideal line (circuit only), `MLIN`/`MBEND`/… = physical microstrip |
| D5 | Substrate | `MSUB` pin-less symbol on the schematic (`MSUBW` for a wideband dielectric, D17) |
| D6 | EM default fidelity | Lossy, zero-thickness conducting sheet metal, lossy dielectric |
| D7 | Language | Python ≥ 3.10, own venv |
| D8 | Circuit engine | Native Python models on top of **scikit-rf** (no external simulator needed) |
| D9 | EM engine | **openEMS** via its Python bindings (CSXCAD + openEMS) |
| D10 | PORT | Dedicated symbol defining an RF port of the structure. Its schematic location **is the calibration / reference plane**. No automatic feed lines: the user draws the feed (e.g. an MLIN after the PORT) |
| D11 | Default frequency unit | **MHz** for bare numbers |
| D12 | Layout preview | Layout is always shown for validation before an EM run starts (§7.1) |
| D13 | Board / losses | Laterally infinite substrate and ground; no surface-roughness model (v1) |
| D14 | Sweeps | Linear only; log sweeps not planned |
| D15 | Licence | GPLv3 (compatible with openEMS) |
| D16 | Lumped R/L/C (M7) | SMD footprint presets, 0603 default (KiCad standard land patterns); model = ideal value + pads (+ optional ESL `Ls`), identical in circuit and EM (§6.5) |
| D17 | Wideband dielectric (M8) | Second substrate symbol `MSUBW`: causal multi-pole Debye model fitted to what is known (Er/TanD at Fref → Djordjevic–Sarkar; optional slope `dEr`, second point, or measured table). Same eps(f) in circuit (per-frequency Er/TanD) and EM (openEMS Debye material). Conflicting data are fitted as well as causality allows and reported (user decision 2026-11-28) |
| D19 | KiCad export (M9) | One footprint per layout: copper as F.Cu polygons, PORTs → SMD pads (number = Num), vias → `GND` TH pads, chip-part land patterns as pads `<ref>.<pin>` (no separate part footprint), one net-tie group per copper island; plus a matching symbol (user decisions 2026-11-28) |
| D20 | Filter wizard (M11) | Distributed microstrip filters only (LP/HP/BP/BS, several topologies each); prototypes Butterworth, Chebyshev, Bessel, Gaussian, linear phase 0.5°/0.05°; **closed-form corrections only** (no optimisation on the circuit model); **Chebyshev ladders odd order only** (user decisions 2026-11-28). Output = a normal GEM schematic (§14). **Amended M12 (user 2026-11-29):** the coupled-resonator arrays (hairpin, interdigital) end with a bounded tuning step on the full GEM circuit model (lengths ±4 %, gaps ±25 %, taps), because per-resonator extraction leaves 1–3 % detuning and cannot see couplings between non-adjacent resonators (§14.5) |
| D21 | Multi-conductor coupled lines (M12) | `MCLIN3` … `MCLIN24`: N parallel strips, per-line widths and gaps; quasi-static method of moments (exact image Green's function) + modal multi-conductor line solution, Kirschning–Jansen dispersion per mode (§9.2). The hairpin and interdigital filters use one such block over all lines |
| D24 | Filter wizard limit-mask mode (M14) | Optional mode: user limits on \|S21\| / \|S11\| → type, edges and ripple from the mask; search with the **ideal (lossless, distributed) model**, **verify** the shortlist with the GEM lossy circuit model; rank: meets the mask in GEM, then **fewest resonators, then lowest passband loss**, then smallest area; **margin 1 dB** default (user-settable) on every limit; approximations tried **Chebyshev + Butterworth** unless the user fixes one; topology automatic unless the user picks one (then only the order is searched) (user decisions 2026-12-03; §14.8) |
| D25 | Coupler wizard (M15) | Wilkinson (1–4 sections Cohn/Chebyshev, unequal split for one section), branch-line and rat-race (any split, single section), coupled-line coupler (1/3/5 sections, maximally flat). **1-to-N: both** a corporate tree of 2-way blocks (Wilkinson, branch-line, rat-race; weighted splits) and a single-stage N-way Wilkinson with star resistors (ideal circuit only, not planar). **Lumped compensation** capacitors at the ends of a single coupled section for directivity. **Chip resistors**, 0603 default, package selectable, nearest E24 value reported (user decisions 2026-12-04). Closed-form corrections for tees and corners; loops closed against the placer; the compensated coupler (C, odd-mode impedance) and tree output phases are set on the GEM circuit model (§15) |
| D26 | Wilkinson centring (M16) | After the closed form, the single-section Wilkinson quarter-wave phase (arms and output transformers) is scaled by one factor tuned on the GEM circuit model so input match and isolation are centred at f0 (minimax of \|S11\|²+\|S23\|² over f0 ± 5 %), as D20 does for coupled-resonator filters (user decision 2026-12-05). Multi-section Wilkinsons stay closed form (§15.4) |
| D27 | Antenna feeds (M18) | Balanced antennas (dipole, bow-tie, Yagi driver, log-periodic) are fed by an ideal **gap port** (planar lumped port across the feed gap, reference = PORT Z); printed baluns / connectors later. A microstrip feed on a finite board (patch) ends in a vertical **edge lumped port** at the board edge (edge-launch connector), not the de-embedded microstrip port (user decisions 2026-12-05; §8.8) |
| D28 | Antenna accuracy (M18) | **Closed form + optional EM tuning**: the wizard's closed forms give the start; `Tune with EM` / `--tune-em` rescales the resonant length (patch: and the inset) on openEMS runs until the resonance is within 0.5 % of f0 (user decision 2026-12-05). The patch is first centred on its own lossy transmission-line model (as D26): FR4 losses lower the edge resistance 2.7× and the lossless inset formula misses the match (−7 dB) (§16) |
| D29 | Patch ground plane (M18) | Default ground plane / board **λ0/4 beyond the patch** on every side (feed side: the feed line runs to the board edge), editable (user decision 2026-12-05) |
| D30 | Antenna scope (M18/M19) | M18: open-board infrastructure (two copper layers, finite / no ground, gap and edge ports, far field, Radiation tab, wizard) validated on an inset-fed patch and a printed dipole; M21 (renumbered, user 2026-12-12): bow-tie, Yagi, log-periodic (two-layer). Patch feeds: inset microstrip only (user decisions 2026-12-05) |
| D31 | Stripline / CPW line models (M19) | A quasi-static **2D cross-section field solver** on the actual stackup (finite differences, `gem.circuit.cross2d`) gives C, C0, conductor and dielectric loss for any strips on any layers, incl. coupling between layers; checked against exact closed forms (Cohn stripline, Cohn coupled stripline) (user decision 2026-12-12) |
| D32 | Multi-layer stackup (M19) | A **`STACKUP` symbol** (layers top to bottom: dielectric thicknesses, Er, TanD, T, ground-plane layers), optionally read from a KiCad board's stackup; elements name their copper layer (`Layer=L3`). MSUB stays for plain microstrip (user decision 2026-12-12) |
| D33 | Coplanar variants (M20) | **CPWG** (grounded CPW) with **via fences** in EM; the circuit model assumes ideally grounded, wide side grounds. No ungrounded CPW (user decision 2026-12-12) |
| D34 | Stripline discontinuities (M19) | **EM-characterised tables** (as MGAP/MTEE/MCURVE): stripline is homogeneous TEM, so tables over geometry ratios at one Er hold for all Er. Until a table exists the element uses a planar-waveguide estimate and says so. The published closed forms (Altschuler–Oliner 1960/62, Franco–Oliner) could not be obtained and are not reproduced from memory (user decision 2026-12-12) |
| D35 | Milestone order (M19–M21) | M19 stackup + stripline + coupling between layers + layer-transition vias; M20 CPWG; M21 antennas part 2 (user decision 2026-12-12) |
| D36 | CPWG via fence (M20) | Each CPWG element draws its side grounds and a fence: via D 0.3 mm, pad 0.5 mm, via centre 0.5 mm from the slot edge, pitch λg/20 at the sweep stop (εeff ≈ (εr+1)/2; at most 2 mm, at least 2 × pad), side grounds max(2(W+2S), 2H); all per element (user decision 2026-12-18) |
| D37 | CPWG discontinuities (M20) | Quasi-static estimates now (each element says so), EM-characterised CPWG tables later together with the stripline tables (M19b) (user decision 2026-12-18) |
| D38 | Transistor matching tool (M22) | From a datasheet load-pull table (f, Zs, Zl, optional P, G, efficiency) typed by the user, a substrate and a **band** (single frequency = special case): input and output networks from **microstrip lines + shunt chip capacitors** (default) or **lines and stubs only** (option), with selectable **multi-section** matching. **Source-to-ground vias** are accounted for: number and diameter are inputs, their inductance is part of the design (user decisions 2026-12-23) |
| D42 | Matching network style (M22b) | **Lines only** is the default: rectangular line sections in cascade between lead and Z0 (user 2026-12-25, the usual microwave PA practice), with a section count per side. Lines + shunt capacitors (the D38 default until then) and lines + stubs stay as options. The load-pull table is entered in a spreadsheet grid; the device port is labelled with the impedance presented to the lead, not 50 Ω; return loss is plotted negative on its own axis, power in its own plot |
| D43 | DC feed of the matching networks (M22b) | Quarter-wave line at the lead, labelled in the layout with the point where the supply connects; line width selectable (default 80 Ω); RF short by a capacitor to a via (default) or a **radial stub**; straight or **meandered** at the same electrical length; the drain feed's DC current is checked (user 2026-12-25) |
| D39 | Milestone order | M19b (EM tables, stripline and CPWG discontinuities) first, then M22 (matching tool), then M21 (antennas part 2) (user 2026-12-23) |
| D40 | CPWG step geometry (M19b) | The narrow side's side grounds are pulled back by its own slot width, so the end face of the wide strip has a slot in front of it; no taper. Butting the sections shorted the wide strip to the ground whenever W_wide/2 ≥ W_narrow/2 + S (user 2026-12-24) |
| D44 | Linux package (M23) | `.deb` for amd64 with GEM, Python and openEMS frozen by PyInstaller (user 2026-12-26: .deb or AppImage). Not an AppImage: KiCad needs the symbol library at a fixed path, and an AppImage is mounted at a changing one. Command and package name `gem-rf`, since `gem` is RubyGems |
| D45 | EM solver engine (M24) | Selectable: openEMS' standard CPU engine (default), its newer CPU engine, or a GPU (user 2026-12-26: "maybe add this as an option in the settings"). A chosen engine that cannot run falls back to the standard one with a warning, never stops the job. `standard` stays the default while openEMS calls the new engine experimental (user 2026-12-27) |
| D46 | GPU plugin (M24) | Not shipped and not installed by GEM; the README tells users how to build it. User 2026-12-27: ship only what can be published under a free licence. The compiled plugin contains NVIDIA's CUDA runtime (static); the CUDA licence (1.2, item 5) forbids use that would put it under an open-source licence, openEMS is GPL-3.0. Own reading of the licences, not legal advice. The sources and the build script can be published |
| D47 | DC block of the matching networks (M25) | Selectable: value with package, ESR and ESL; S-parameter file of the real part; or none (user 2026-12-27). ESR and file are parameters of the `C` element, so that both simulations and every schematic can use them (§6.5, §18.3) |
| D48 | LC Smith tool (M27) | Starts at the port impedance, moves to the wanted impedance (user 2027-01-01). "Wanted" is the impedance seen looking into the network; a tick box takes the conjugate for a source. S11 / S21 refer to the port impedance and the conjugate of the target (power waves), constant over frequency unless a file is given |
| D49 | Schematic editor (M28) | A graphical editor in GEM that works on the KiCad file itself (user 2027-01-01): draw in KiCad or in GEM, edit single parameters next to the symbols, tune with a live response and layout. Refused rather than damaged: schematics with hierarchical sheets or buses |
| D41 | GUI toolkit | Qt (PySide6-Essentials, LGPL) replaces tkinter: dark theme, orange accent (user 2026-12-24); settings column left, plots right in every window, logo only as icon, splash screen and in documentation (user 2026-12-25). A deliberate exception to "no heavy frameworks"; only `gem/gui/` imports it, the CLI and the engines do not |
| D23 | Via model (M13) | EM-characterised: Goldfarb–Pucel × k(W/H, D/H) of the line attached to the via, from an openEMS table (§9.1); EM mesher refines the drill and pad (ViaCells, §8.3) (user 2026-11-29) |
| D22 | Hairpin U-turns (M12) | Curved (one 180° `MCURVE`, EM-characterised) instead of two square `MBEND`s: the Gupta square-corner model has no length and decides a hairpin's centre frequency (V14 +4.1 % vs EM; centreline model −8.7 %). The EM-characterised MBEND table (user 2026-11-29; §13 Q11) exists since M16c; hairpins keep the curves |
| D18 | Run options (M8) | Any SP/EMSETUP/substrate/element parameter can be overridden without editing the schematic (`--set 'TARGET: Key=value'`, shortcut flags); same parser and validation as the schematic; the API (`gem.options`) is shared with the planned GUI |

## 3. Architecture

```
 KiCad  or  GEM schematic editor (§21; its live results skip kicad-cli)
     │
     ▼
.kicad_sch ──kicad-cli──► netlist XML ──► [import] ──► Design model (JSON-serialisable)
                                                           │
                         ┌─────────────────────────────────┼──────────────────────┐
                         ▼                                 ▼                      ▼
                  [circuit engine]                     [placer]               (future
                  skrf networks per element            Layout (polygons,       front ends:
                  → skrf.Circuit → S-matrix            pin frames)              Qucs-S, GUI)
                         │                                 │
                         │                       ┌─────────┴─────────┐
                         │                       ▼                   ▼
                         │                 [exporters]          [EM builder]
                         │                 SVG/PNG, GDS,        mesher → CSXCAD →
                         │                 KiCad footprint      openEMS run → S-matrix
                         ▼                                           ▼
                    circuit.sNp ─────────► [results / plots] ◄──── em.sNp
```

Principles:
- **Units are converted once, at import.** Everything inside the model is SI
  (m, Hz, Ω, rad internally; degrees only in user-facing text).
- **The Design model is the contract.** Importers produce it; circuit, layout
  and EM consume it. It round-trips to JSON (`design.gem.json`) so it can be
  inspected, hand-edited, and used as input without KiCad.
- **One element = one module** (§6.1) containing its parameter schema, pins,
  geometry and circuit model. Adding an element never touches the engines.

## 4. KiCad front end

### 4.1 Symbol library
Shipped as `kicad/gem_rf.kicad_sym`. The element type is the symbol name in
that library (`gem_rf:MLIN` → `MLIN`). An optional field `GemType` overrides it
(for user-copied/renamed symbols). Pin **numbers** are what matters; pin
positions on the symbol drawing are cosmetic but should mimic the layout
(e.g. MCLIN pins drawn in the same corners as §6.3).

Standard KiCad symbols also recognised: `Device:R`, `Device:L`, `Device:C`
(value in KiCad/SPICE notation, e.g. `4k7`, `10n`, `2.2p`) and `power:GND`.

### 4.2 Reading the schematic
Primary path: `kicad-cli sch export netlist --format kicadxml` (handles
hierarchy, labels, power nets). The importer reads components (ref, value,
lib/part, fields) and nets (ref + pin number per node).
Fallback: direct S-expression parse of `.kicad_sch` for anything the netlist
omits. **Verified in M0 (KiCad 10.0.8):** pin-less symbols (MSUB) appear in the
netlist with value and `libsource lib/part`. Notes for the importer: net names
carry a sheet prefix (`/IN`); unconnected pins get their own net named
`unconnected-(REF-PadN)`; reference prefixes must not start with `#` (KiCad
drops those from the netlist).

### 4.3 Value-string grammar
```
value     := assign ( sep assign )*
sep       := "," | ";" | whitespace+
assign    := KEY ws* "=" ws* ( quantity | word )
quantity  := NUMBER ws* [ UNIT ]          e.g. 3.05mm | 3.05 mm | 1e-3 | 1.5GHz | 50Ohm
word      := identifier / filename        e.g. Subst=SUB1, File=amp.s2p, Dir=L
```
- Keys are case-insensitive; canonical spellings are those in §6.
- Recognised units (case-insensitive): length `m mm um µm nm mil in`;
  frequency `Hz kHz MHz GHz`; resistance `Ohm Ω kOhm`; angle `deg`;
  conductivity `S/m`. Plain SI prefixes (`p n u m k M G`) are allowed on base
  units, case-sensitive (`M`=mega, `m`=milli).
- **A bare number takes the parameter's default unit**: lengths **mm**,
  frequency **MHz**, resistance **Ω**, angle **deg**. (So `F=1500` = 1.5 GHz;
  `F=1500Hz` must be written explicitly.)
- Unknown key, missing required key, duplicate key, or unit of the wrong kind
  → error naming the reference designator, e.g. `TL3: unknown parameter 'Wd'`.
- Separate KiCad fields with the same key as a parameter are allowed (useful for
  long values); a key defined both in Value and a field with different values
  is an error.

### 4.4 Invocation
```
gem check  design.kicad_sch          # parse + validate, print netlist summary
gem layout design.kicad_sch          # layout → preview window + SVG/PNG/GDS + KiCad footprint/symbol (§7.2)
gem sim    design.kicad_sch --circuit | --em | --both   (default --circuit)
gem mesh   design.kicad_sch          # layout + EM mesh previews only (no openEMS run)
gem gui    [design.kicad_sch]        # graphical front end (§4.5)
gem list   [TYPE ...]                # element types and their parameters
gem filter --type bp --impl hairpin --f0 2GHz --bw 10% -n 4 [--sub ...|--sub-from X.kicad_sch] [--gui]
                                     # filter wizard (§14)
```
Common flags: `--yes` (skip the EM confirmation prompt), `--no-show` (headless:
write PNGs, open no windows — used by tests and agents), `--fast` (EM smoke
mode, §8.3), `--out DIR` (output directory).
Any command also accepts a `design.gem.json`. Outputs go to
`<schematic-name>.gem/` next to the schematic (§10).

**Overrides (M8, D18).** Schematic values can be changed for a run without
editing the schematic: `--set 'TARGET: Key=value, ...'` (repeatable, applied
in order; also `TARGET.Key=value`). TARGET = `SP`, `EM` (EMSETUP), `SUB` (the
only substrate), a substrate reference or any element reference. Values use
the Value-string grammar (§4.3) and the same validation; errors name the
target and parameter. `Key=default` removes an optional value;
`SUB: Type=MSUBW` / `Type=MSUB` switches the substrate model. Changing only
Start/Stop keeps the frequency step. Shortcuts: `--fstart --fstop --points
--step --model` (SP), `--metal --mesh-res --gap-cells --losses --excite
--end-crit --ftand` (EM). Library API: `gem.options.apply_overrides(design,
[...])` (used by the GUI, M10).

**Plot options** (`gem sim`): `--traces S11,S21,S32|all`, `--plots
db,phase,smith,gd` (gd = group delay), `--funit MHz|GHz`, `--plot-fmin/--plot-fmax`,
`--ymin/--ymax` (dB axis), `--unwrap`. API: `gem.results.PlotOptions`.

### 4.5 GUI (`gem gui`, M10)
Qt window (PySide6, D41; `gem/gui/`; toolkit layer and theme `gui/qt.py`, common base of the wizard windows
`gui/toolwindow.py`, icon, splash logo `gui/assets/`). The GUI never simulates in its own process: it
runs `python -m gem.cli check|layout|mesh|sim` as a child process with
`--no-show --out <dir>` and the overrides of §4.4, shows its output in the
Log tab, and loads what it writes (`circuit.sNp`, `em.sNp`, `layout.png`,
`mesh_xy.png`). This keeps the window responsive, allows Stop (terminates
the child, openEMS included) and keeps openEMS out of the GUI
process. The schematic is loaded in-process (thread) only to read its values.

Top bar: files, simulation mode, Run / Stop / Check / Layout / Mesh, progress and status, tool windows.
Left: the settings column with two pages, "Simulation" and "Display". Right: the result tabs with the marker readout
below. The tool windows are arranged the same way. The logo is the window icon and the splash screen at start only.

Top bar and page "Simulation":
- **Files:** schematic (`File…`, or `Folder…` = folder with one schematic or
  one named like the folder), output directory (blank: `<name>.gem`).
- **Edit… / New…** (top bar): schematic editor (§21). When it saves the loaded schematic, the window loads it again. Its button *Use in GEM*
  also runs Check and then Layout here, and shows the layout; errors stop the sequence and open the log.
- **Frequency sweep:** Start/Stop and Points or Step, read from the SP
  symbol; circuit model set. Fields that differ from the schematic become
  overrides (`SP: Start=…, Stop=…, Points|Step=…`); "Reset" restores the
  schematic values.
- **Substrate:** reference, model MSUB/MSUBW (`Type=` override), Er, H, T,
  TanD, Fref (MSUBW).
- **Simulation:** Circuit / EM / Circuit + EM.
- **EM simulation:** Solver engine (§8.5), entries MeshRes, GapCells, EndCrit, MaxTS, Margin,
  AirTop, Ftand (blank = default); drop-downs Metal, Boundary, Excite
  (editable); check boxes Losses, Fast smoke mode; "Save EM fields (3D results)" check box with a
  frequency entry (blank = sweep centre) → `EM: Fields=…` (§8.7); "Save field animations (GIF, one
  RF cycle)" check box with an orange file-size warning → `EM: Animate=1` (§8.7); antennas (§8.8):
  Ground (plane / board / none), board margin, far-field pattern frequencies, gain-vs-f points.
- **Tools** (top bar): Filter (§14), Coupler (§15), Antenna (§16), Matching (§18), TX line (§9.4), LC / Smith (§20.2),
  RF calc (§20.1).
- **Layout / KiCad export:** footprint on/off, solder mask open/covered,
  port pad length, footprint name.
- **Extra overrides:** free `TARGET: Key=value` lines.
- **Run:** Check, Layout, Mesh preview, Start, Stop; progress bar and status.
  Progress (`gui/progress.py`): circuit ≈5 %, layout/mesh ≈5 %, the EM port
  runs share 85 % — inside a run the openEMS energy decay read live from
  `em/port_<n>.log` (one line every ≈4 s) relative to the end criterion.
  check / layout / mesh use an indeterminate bar.

Result tabs: Magnitude (dB), Phase (wrapped/unwrapped), Smith (own
grid; reflection traces), Group delay, Layout, Mesh, 3D results (field maps of an EM run with
field dumps: surface current |Js| (top and, with bottom copper, bottom), |E| mid-substrate / above copper; frequency, driven port,
dB re max with a range or linear A/m, V/m; copper outline; View Peak / Instantaneous with a phase
slider ωt and Play/Stop over one RF cycle, computed from the phasors; `gui/fields_tab.py`), Radiation
(far field of an open-board run, §8.8: polar cuts xz / yz / board plane with total, E_θ, E_φ; 3D gain
surface; directivity / gain / realized gain / efficiency vs f; summary line; `gui/radiation_tab.py`), Schematic
(`kicad-cli sch export pdf` → `pdftoppm`, fit/zoom/scroll), Log (colour-coded
errors/warnings, the exact command and overrides of every job). Page "Display": trace
check boxes S_ij (default S_i1 + S22; every S_ij has one fixed colour, §10), circuit/EM visibility, frequency unit,
dB axis bottom, results reload; measured Touchstone files (§10.1); markers M1–M4 (on, frequency, trace, max/min
search within the visible frequency range, click on a plot places the active
marker; on the Smith chart the nearest reflection point), **delta mode**
against a selectable reference marker (Δf, Δ dB, Δ phase). Readout per marker
and result set: dB, phase, and for reflections Z and VSWR.

Message boxes: errors (diagnostics `error …`, `gem: …`, non-zero exit) and
warnings after loading and after every job. Settings (last schematic, output
directory, mode, window geometry) in `~/.config/gem/gui.json`.

## 5. Design model

Python dataclasses (no heavy frameworks), all values SI.

```
Design
 ├─ substrates: {name: Substrate}
 ├─ elements:   [Element]
 ├─ nets:       {name: Net}
 ├─ ports:      [Port]            # sorted by number
 ├─ sweep:      Sweep             # from SP symbol
 └─ em_setup:   EMSetup           # from EMSETUP symbol (all fields have defaults)

Substrate(name, er, h, t, tand, cond, dielectric, kind, params)
    # er/tand at the reference frequency; dielectric = gem.dielectric.Dielectric
    # (MSUBW: eps(f) = eps_inf + Σ d_k / (1 + j f/f_k)), None for MSUB;
    # er_f(f) / tand_f(f) give the frequency-dependent values
Element(ref, type, params: dict[str, float|str], pins: dict[pin_no, net_name], subst: str|None)
Net(name, nodes: [(ref, pin_no)], is_ground: bool)
Port(number, z0, net)
Sweep(start, stop, points)        # linear; log later
EMSetup(mesh_res, margin, air_top, boundary, end_crit_db, max_timesteps,
        metal_model, losses, excite, feed_length, f_tand)
```

Derived:
- `Layout(placed: [PlacedElement], polygons_by_layer, vias, port_frames, bbox)`
- `PlacedElement(ref, transform(x, y, angle, mirror), polygons, pin_frames)`
- `PinFrame(position (x,y), heading_out (rad), width)`
- Results are `skrf.Network` objects, saved as Touchstone.

Ground: a net is ground if it is driven by a `power:GND` symbol or named
`GND`/`0`. In microstrip, ground = the substrate's bottom plane.

### 5.2 Multi-layer stackup (`STACKUP`, M19, D32; `gem.stackup`)
Copper layers L1 (top) … LN, dielectric k between Lk and Lk+1, some copper layers ground planes:

    STACKUP  H=0.2mm/0.5mm/0.2mm/0.5mm/0.2mm, Er=4.4 (or one per dielectric 4.3/4.5/…), TanD=0.02,
             T=35um, Cond=5.8e7, Gnd=L2/L5 [, File=board.kicad_pcb]

- H are dielectric thicknesses between copper surfaces (KiCad's convention), copper is T thick, so
  layer centres are H + T apart; z = 0 at the centre of LN. Layer names L1..LN, F.Cu / In1.Cu.. /
  B.Cu, Top / Bottom. `File` reads thicknesses, Er, TanD and T from the board's
  `(setup (stackup …))` (cores and prepregs between two copper layers are combined, thickness-
  weighted); values typed in the symbol override; `Gnd` is always given in the symbol.
- The Substrate built from it keeps the `Stackup` and, for microstrip elements (`M*`) on the
  stackup, the equivalent microstrip of L1 (nearest plane below, thickness-weighted Er/TanD): M*
  elements are allowed on L1 only. Stripline elements (S*, §6.7) take any signal layer.
- Kind of a layer: stripline (planes above and below), microstrip (outer layer, plane on one side),
  embedded (plane on one side, dielectric on both).

### 5.1 Wideband dielectric (`MSUBW`, M8)
Laminate data usually give Er and TanD at one frequency. `MSUBW` turns what is
known into a causal permittivity (`gem/dielectric.py`):

    eps(f) = eps_inf + Σ_k d_k / (1 + j f / f_k),   d_k ≥ 0,
    f_k two per decade, 100 kHz … 1 THz (15 poles)

eps_inf and d_k are fitted by non-negative least squares over 1 MHz–100 GHz
(relative Er error weighted 10× the relative TanD error; light smoothing of
neighbouring d_k) to a target built from the given data:

| Given | Target |
|---|---|
| Er, TanD at Fref | Djordjevic–Sarkar (corners 1 kHz / 1 THz): TanD nearly flat, Er slope fixed by causality ≈ −(2 ln10/π)·TanD per decade (−2.9 %/decade for TanD 0.02; typical FR4 data: 4.7 @1 MHz → 4.35 @1 GHz) |
| + `dEr` | Er(f) = Er·(1 + dEr/100·log10(f/Fref)), TanD flat |
| + `Er2` (`TanD2`) at `F2` | Er and TanD log-linear through both points (extrapolated) |
| `File` | table `frequency, Er, TanD`; frequency unit from a header (`f [GHz], Er, TanD`) or per value (`2.4GHz`); log-interpolated, held constant outside (weight 0.3) |

Fit quality: Djordjevic–Sarkar reproduced within 0.01 % (Er) / 0.1 % (TanD).
Er slope and loss are linked by Kramers–Kronig: data that violate it (e.g.
`dEr=-6` with TanD 0.02) cannot be met; the fit compromises and `gem check`
warns when the residual exceeds 0.5 % in Er or 10 % in TanD, naming the
substrate and the slope TanD implies (user decision 2026-11-28). `gem check`
also reports Er/TanD at start, Fref and stop and the slope at Fref;
`gem sim` writes `plots/substrate.png`.

Use: circuit lines get Er(f), TanD(f) per frequency (scikit-rf `MLine` with
arrays; coupled lines scale both modes' εeff by the single line's
wideband/constant ratio); quasi-static discontinuity formulas use Er, TanD at
the sweep centre. EM uses an openEMS Debye material (§8.1).

## 6. Element catalogue (v1)

### 6.1 Element module interface
Each element type is one Python module registering:
- `params`: name, kind (length/freq/…), required/default, valid range
- `pins`: pin numbers and role
- `geometry(params, subst) → (polygons, pin_frames)` in the **local frame**
- `circuit(params, subst, freqs) → skrf.Network` (N-port, port order = pin order)
- `em_supported: bool`

**Local frame:** pin 1 at origin, signal travelling **into** the element along
**+x**, +y to the **left** of travel. `Flip=1` mirrors the element about its
local x-axis (swaps left/right) — the only handedness control.

### 6.2 Table

| Type | Pins | Parameters (required **bold**, default) | Layout | Circuit model (source to be confirmed per element) |
|---|---|---|---|---|
| `MSUB` | – | **Er**, **H**, T=35um, TanD=0, Cond=5.8e7 S/m | – | – |
| `MSUBW` | – | as MSUB + Fref=1GHz (frequency of Er/TanD); optional one of: dEr (% per decade), Er2+F2 (+TanD2), File (table) | – | wideband causal dielectric (§5.1) |
| `SP` | – | Start=10MHz, Stop=3GHz, Step=10MHz *or* Points, Model=hammerstad (`hammerstad`\|`ideal`, §9.1) | – | – |
| `EMSETUP` | – | see §8.6 | – | – |
| `PORT` | 1 | **Num**, Z=50Ohm | reference plane marker (§6.4) | reference port, ground-referenced |
| `MLIN` | 1,2 | **W**, **L**, Subst | rectangle | skrf `MLine`: Hammerstad–Jensen + Kirschning–Jansen dispersion, conductor/dielectric loss |
| `MBEND` | 1,2 | **W**, Angle=90 (signed, +left, 0<\|A\|≤90), Miter=0 (0…0.95) | corner kite, optional miter | 90°: EM table over W/H, Miter and Er (L–C–L, §9.1); other angles: centreline line |
| `MCURVE` | 1,2 | **W**, **Angle**, **Radius** (centreline) | arc | EM-characterised equivalent line (hammerstad, §9.1); MLIN of length R·\|θ\| (ideal) |
| `MTAPER` | 1,2 | **W1**, **W2**, **L** | trapezoid (linear taper, centre-aligned) | cascade of ≥20 MLIN sections, each ≤ λg/50 at f_stop |
| `MRSTUB` | 1 | **Wi** (feed width), **L** (input edge → outer arc, on axis), Angle=60 (sector, 0<A<180) | sector, input = straight edge of width Wi | March radial line (Bessel J/Y) with EM-characterised fringing widths (M16d, §9.1) |
| `MSTEP` | 1,2 | **W1**, **W2**; Offset (lateral offset of line 2's centre, + = left; layout only, \|Offset\| < (W1+W2)/2) | none (lines abut; centre-aligned unless Offset) | L1–C–L2 from an EM table (§9.1; offset not modelled, info note) |
| `MOPEN` | 1 | **W** | none | Kirschning–Jansen–Koster open-end ΔL → shunt C |
| `MGAP` | 1,2 | **W**, **S** | none (pins S apart) | Kirschning–Jansen–Koster gap π-network |
| `MTEE` | 1,2,3 | **W1**, **W2**, **W3**, Flip=0 | junction rectangle | Hammerstad T-junction (transformers, shunt B, arm lines) with EM-characterised corrections (§9.1) |
| `MCROSS` | 1..4 | **W1**..**W4** | junction rectangle | Gupta/Wheeler cross, Er-corrected (qucsator) |
| `MCLIN` | 1..4 | **W**, **S**, **L**, Flip=0 | two rectangles | Kirschning–Jansen coupled microstrip (even/odd), KJ 1984 dispersion |
| `MCLIN3`…`MCLIN24` | 1..2N | W (all lines) / W1..WN, S (all gaps) / S1..S(N−1), **L**, Flip=0 | N rectangles | multi-conductor lines: MoM capacitance matrices + modal MTL, per-mode KJ dispersion (§9.2) |
| `MVIA` | 1 | **D** (drill), Pad=2·D | pad + PEC cylinder to ground | Goldfarb–Pucel L × EM factor k(W/H, D/H) of the attached line (hammerstad, M13, §9.1); Goldfarb–Pucel L (ideal) |
| `TLIN` | 1,2 | **Z**, **E** (deg), **F** | **not allowed in layout/EM** | ideal line |
| `R`/`L`/`C` | 1,2 | KiCad value; fields Pkg=0603 (0402/0603/0805/1206/none, or from the KiCad Footprint field), W (pad width), Ls (ESL), Subst; C also ESR, File | two pads + body across the gap (§6.5); Pkg=none: circuit-only | pad MLIN – [component ∥ pad-gap π] – pad MLIN; EM: openEMS lumped element (§6.5) |
| `PATCH` | 1 | **W**, **L**, **Wf**, Inset=0, Gap=Wf/2 (notch) | patch with inset notch and feed strip; pin 1 at the patch edge | transmission-line model (§6.6); needs a ground plane |
| `DIPOLE` | 1 (gap) | **L** (tip to tip), **W**, Gap=W | two strips along local y, gap port at the centre | induced EMF, printed-strip εeff (§6.6); Ground=none |
| `SNP` (S1P…S4P) | 1..N (ground implicit) | **File** | **not allowed in EM (v1)** | Touchstone, interpolated |

Model formulas follow the Qucs Technical Documentation and the cited papers;
each model module cites its source and has a unit test against published or
qucsator values.

### 6.3 Pin geometry (local frame)
- **MLIN**: pin1 (0,0) out −x; pin2 (L,0) out +x.
- **MBEND** (angle θ): reference planes are perpendicular to each arm through
  the inner corner. For θ=+90°: square x∈[0,W], y∈[−W/2,W/2]; pin2 at
  (W/2, W/2) out +y. Miter M removes the fraction M of the outer-corner→
  inner-corner diagonal, measured from the outer corner (Douville–James
  optimum ≈ 0.52+0.65·e^(−1.35·W/H)).
- **MTEE**: main line 1→2 along x, junction x∈[0,W3], y∈[−Wm/2, Wm/2] with
  Wm=max(W1,W2); pin3 at (W3/2, Wm/2) out +y (left). Flip puts it right.
- **MCROSS**: pins counter-clockwise: 1 west (0,0), 2 south, 3 east, 4 north;
  junction width max(W2,W4) along x, max(W1,W3) along y.
- **MCLINn**: line k (1..N) has pin 2k−1 at x=0 and pin 2k at x=L; line 1 on
  y=0, line k+1 at y_k − (W_k/2 + S_k + W_k+1/2) (towards −y; Flip: +y).
  Symbol: lines 5.08 mm apart (as MCLIN), odd pins left, even pins right.
- **MCLIN**: line A on y=0: pin1 (0,0), pin2 (L,0); line B on y=−(W+S):
  pin3 (L,·), pin4 (0,·). Flip puts line B on +y.
- **MVIA**: pin1 at pad centre; heading is free (accepts any incoming line).
- **MTAPER**: pin1 (0,0) out −x, width W1; pin2 (L,0) out +x, width W2;
  straight edges from (0, ±W1/2) to (L, ±W2/2).
- **MRSTUB**: pin1 (0,0) out −x, width Wi. Apex at x = −d0, d0 = Wi/2/tan(A/2);
  the sector sides pass through (0, ±Wi/2); outer arc radius r_o = d0 + L
  about the apex, so the stub reaches x = L on its axis. Inner radius
  r_i = Wi/(2·sin(A/2)).

### 6.4 PORT semantics
`PORT` is not a circuit element but the definition of an **RF port of the
structure** — the point where S-parameters are referenced (calibration /
load plane), like a port in ADS/AWR.
- One pin; its ground reference is implicit (substrate ground plane). Its net
  must contain exactly **one** other pin, belonging to a physical element
  (or any element in circuit-only mode). Exception (M27): a port net that joins lumped or ideal parts only, e.g. the input of
  an LC ladder, is accepted with an "EM:" warning.
- `Num` must be unique and contiguous 1…N; it sets the S-matrix index.
  `Z` is the reference impedance for that port.
- **The PORT location is the reference plane.** GEM never adds or de-embeds
  feed lines on its own. Whatever the user draws between the PORT and the
  structure (typically an MLIN) is part of the simulated network, in both
  circuit and EM mode — so circuit and EM results are directly comparable.
- EM: the port must face along ±x or ±y and lie on the outer edge of the
  layout in that direction. No minimum line length is required at the port:
  the uniform line section openEMS needs is added *outside* the reference
  plane and de-embedded exactly (§8.4).
- Layout direction starts from PORT 1 (§7 step 3).

### 6.5 Lumped components (footprint parts, M7)
R, L, C (gem_rf symbols or KiCad `Device:R/L/C`, value in KiCad notation)
carry an SMD footprint so they can be placed and simulated in EM (D16).
- **Package**: field `Pkg` = 0402 | 0603 | 0805 | 1206 | none. Without it,
  the package is taken from the KiCad `Footprint` field (`…_0603_1608Metric`
  → 0603), else 0603. Pad length/width and pad pitch are KiCad's standard
  `Resistor_SMD` / `Capacitor_SMD` / `Inductor_SMD` land patterns (e.g. R 0603:
  pads 0.8×0.95 mm, gap 0.85 mm); body width 0.5/0.8/1.25/1.6 mm.
  `W=` overrides the pad width (e.g. full line width). `Ls=` adds a series
  inductance (ESL), default 0. `Pkg=none`: ideal, circuit-only.
- **Loss and measured parts (C only, M25; `gem.circuit.measured`):** `ESR=` is a series resistance, default 0. `File=` names a Touchstone file
  of the real part (relative to the schematic); it replaces value, ESR and Ls.
  - Accepted: 2-port with the part in series or as shunt to ground (told apart by S11 + S21 = 1 or S21 − S11 = 1) and 1-port to ground.
    Only the impedance between the terminals is used: B or 1/C of the ABCD matrix; stray elements at the ports of the 2-port are dropped.
  - Circuit: the impedance as measured, interpolated; outside the file's range a series R-L-C fit, with a note. The file is taken to include the
    inductance of the component body, so the body strip (below) adds none; its capacitance stays.
  - EM: a series R-L-C fitted over 0.1–1 × f_stop, weighted by the effect on a 50 Ω line; a note gives the values and the largest error. The
    lumped element gets the fitted ESL less the inductance L′·gap that the body has in the EM model anyway, at least 0. On thick substrates the
    body alone can have more than a small part's ESL; the note says so.
  - Check (0603 between 8 mm 50 Ω lines, RO4350B 0.508 mm, sheet copper in both, 0.5–5 GHz, largest \|ΔS11\| circuit vs openEMS): synthetic
    file (10 pF, 0.12 Ω, 0.45 nH) 0.050; plain values 10 pF, ESR 0.5 Ω 0.066. The file reader is tested with synthetic files of all three
    kinds; the user tried a manufacturer's `.s2p` in the matching tool and it works (2026-12-27).
- **Geometry** (local frame): pin 1 at the outer edge of pad 1 (origin),
  axis +x; pad 1 x∈[0,PL], gap x∈[PL,PL+G], pad 2 x∈[PL+G,2PL+G]; pin 2 at
  x=2PL+G. Pins carry the pad width, so lines connect like to an MLIN; a
  junction of a part with lines needs an MTEE branch (a net joins at most two
  layout pins). A pin on a ground net cannot be laid out: reach ground
  through an MVIA (circuit simulation is fine either way: EM-only warning).
- **Circuit model**: pad MLIN (W, PL) – [component ∥ pad-gap π-network] – pad
  MLIN; the π-network is the MGAP model of the pads ("ideal" set: no gap
  capacitance). Without a substrate (no MSUB) or with Pkg=none: ideal series
  element. Component body capacitance is not modelled (neither in EM).
  **Body (M22):** the body is a strip of the body width across the pad gap: its line inductance
  L′·gap in series with the component, its line capacitance C′·gap instead of the pads' open-end fringe; the
  mutual Cs of the MGAP model stays ("ideal" set: none of it). `Ls` adds to it: enter only the part's own ESL.
  No fitted parameter. Largest |ΔS| against openEMS, isolated parts (0603, lossless):

  | Case | no body | L′ only | body strip |
  |---|---|---|---|
  | series 100 Ω, FR4 1.6 mm (0.8–3.5 GHz) | 0.058 | 0.042 | **0.017** |
  | series 1 Ω, FR4 1.6 mm | 0.069 | 0.039 | **0.015** |
  | series 1 Ω, RO4350B 0.508 mm | 0.084 | 0.042 | **0.031** |
  | series 5.6 pF, RO4350B 0.508 mm | 0.062 | 0.043 | **0.037** |
  | 3 pF + via on a 2.4 mm line, 0.508 mm (0.5–2.6 GHz) | 0.246 | 0.043 | **0.041** |
  | 5.6 pF + via on a 12 mm line (series resonance in band) | 0.787 | 0.578 | 0.568 |

  Wilkinsons V12 / V18 on the corrected mesh: rms |ΔS| unchanged (0.044 / 0.073); their nulls are off by the
  arm-length error (§15.7), not by the resistor.
- **EM**: openEMS lumped element (series R, L, C as given, LEtype=1, metal
  caps) on a planar box at z=H spanning the gap, width = body width (≤ pad
  width), current along the part axis (must be x or y); exact mesh lines at
  its transverse edges. Check (M7, 0603 pads widened to 3.02 mm between
  50 Ω lines): series 100 Ω / 1 pF / 5 nH, \|S21\| circuit vs EM within
  0.3 dB from 0.1 to 3 GHz.

### 6.6 Antenna elements (M18)
An antenna is one element with one feed pin, driven directly by a `PORT`; its circuit model is a
closed-form 1-port estimate, the EM run on an open board (§8.8) is the reference.
- **Feed pins.** A line pin (patch) is an ordinary microstrip pin. A **gap pin** (`gap_pins`,
  `PinFrame.kind = "gap"`, gap length `gap`, port-current direction `axis`) is a balanced feed across
  a gap: only a PORT may connect to it (placer error otherwise); EM makes it a planar lumped port.
- **Bottom copper.** `LocalGeometry.bottom` holds B.Cu polygons (z = 0); `Layout.bottom` is their
  union. Elements declare what they need below: `ground = "required"` (patch: Ground plane or board),
  `"none"` (dipole: Ground=none), `"any"`; `plan` checks it.
- **PATCH** (Balanis ch. 14): two radiating slots of conductance G1 + G12 (numerical integrals
  14-8a, 14-18a) at both ends of the lossy patch-width microstrip line, each end extended by the
  Hammerstad ΔL (14-2); feed point at the inset depth; the feed strip inside the notch in series.
  The notch itself is not modelled. Balanis ex. 14.1/14.3 (εr 2.2, h 1.588 mm, 10 GHz): W 1.186 cm,
  ΔL 0.081 cm, G1 0.00157 S, edge R 228 Ω reproduced; L 0.4 % shorter (Hammerstad–Jensen εeff).
- **DIPOLE**: induced-EMF self impedance of a thin centre-fed dipole (Balanis 8-60, 8-61), radius
  W/4, wavenumber k0·√εeff with εeff of a printed thin conductor (logarithmic filling factor
  q = ½·ln(1 + H/a) / ln(λ0/(2πa)), εeff = 1 + (εr − 1)·q, fitted to openEMS, §16.3), free-space
  wave impedance (the radiation is into air). Half-wave dipole: 73.1 + j42.5 Ω.
- KiCad symbols: PATCH (patch over ground), DIPOLE (twin feed, two arms).

**M21 (`gem.circuit.wires`): bow-tie and dipole arrays**, all `ground = "none"`.
- **BOWTIE** (L, W, We, Gap): triangular arms, gap pin. Model: DIPOLE of the mean width (W + We)/2 and
  length L + 0.5·W (current path along the slanted edge; the 0.5 is an assumption until fitted to EM).
- **YAGI** (Ld, Lr, Lx, Nd, Sr, Sx, W, Gap): reflector, gap-fed driven dipole, Nd equal directors on the top
  copper; beam towards +x. Model: induced-EMF impedance matrix of coupled thin dipoles (self impedance as
  DIPOLE, mutual impedances integrated numerically in air), passive elements shorted.
- **LPDA** (L1, Tau, Sigma, N, W, Ws, Wb, Lead, Stub): booms of width Wb on the top and bottom copper form the
  feeder; the two arms of a dipole are on different layers and swap sides from one dipole to the next (Carrel's
  crossed feeder). Pin 1 = both booms at the short end, edge port between the layers; beam towards −x (the feed).
  Model: the same impedance matrix on a crossed line; Z0 and εeff of the paired strips = 2 × microstrip on H/2.
- Checks of the model: mutual impedance of λ/2 dipoles 40.8 − j28.3 Ω at 0.25 λ and −12.5 − j29.9 Ω at 0.5 λ
  (textbook values); three-element Yagi 8.6 dBi (NBS design: 9.2 dBi).

### 6.7 Stripline / multi-layer elements (M19, D31, D34; `gem/elements/stripline.py`)
| Type | Pins | Parameters | Layout | Circuit model |
|---|---|---|---|---|
| `SLIN` | 1,2 | **W**, **L**, **Layer** | rectangle on Layer | 2D solver line (§9.3) |
| `STAPER` | 1,2 | **W1**, **W2**, **L**, **Layer** | trapezoid | 20 SLIN sections |
| `SCLIN` | 1..4 | **W**, **S**, **L**, **Layer**, Flip | as MCLIN | 2D solver, 2 strips, modal MTL |
| `SXCLIN` | 1..4 | **WA**, **WB**, **L**, **LayerA**, **LayerB**, Offset=0, Flip | line A on y=0 (LayerA), line B at y=−Offset (LayerB); pins as MCLIN | 2D solver: broadside (Offset 0) / offset coupling between layers |
| `SOPEN`, `SGAP`, `SSTEP`, `SBEND`, `SCURVE`, `STEE`, `SCROSS` | as M* | as M* + **Layer** | as M* | planar-waveguide estimates until the EM tables (D34): effective width W_e = C′/(ε0 Σ_sides 1/Σ(h/εr)) from the solver (wide symmetric strip: W_e − W = 2b·ln2/π, Altschuler–Oliner); open end = extension (W_e−W)/2; gap = two open ends + Cs = (2ε W_e/π)·ln coth(πs/2b); step = ideal; bend = centreline line W·tan(θ/2); curve = R·θ; tee / cross = centreline junctions |
| `SVIA` | 1 (From), 2 (To) | **D**, Pad=2D, Antipad=Pad+0.4 mm, **From**, **To**, Span=through\|blind | pads on From and To; anti-pads in every crossed plane | coaxial barrel (Zc = η0/(2π√εr)·ln(antipad/D)) between the layers, open coaxial stubs beyond them (through), pad capacitance to the neighbouring planes (estimate) |
| `SVIAG` | 1 | **D**, Pad=2D, **Layer** | pad; barrel connected to every plane | Goldfarb–Pucel inductance to the nearest planes above and below, in parallel (estimate) |

- Geometry = the microstrip element of the same shape on `Layer` (`LocalGeometry.layers`, pin
  `layer`); the placer resolves layer names against the STACKUP and refuses nets joining pins on
  different layers (vias change layers), traces on plane layers, inner layers without a STACKUP.
- Symbols: microstrip graphics with an "S" (SXCLIN "X"); SVIA pin 1 top, pin 2 bottom.

### 6.8 Grounded CPW elements (M20, D33, D36, D37; `gem/elements/cpw.py`)
| Type | Pins | Parameters (+ fence: G, Fence=1, FD=0.3 mm, FP=0.5 mm, FE=0.5 mm, Pitch) | Circuit model |
|---|---|---|---|
| `CPWLIN` | 1,2 | **W**, **S**, **L** | 2D solver, centre strip + grounded side grounds (drawn width) over the plane |
| `CPWTAPER` | 1,2 | **W1**, **S1**, **W2**, **S2**, **L** | 10 solver sections |
| `CPWCURVE` | 1,2 | **W**, **S**, **Angle**, **Radius** | centreline-length line (estimate) |
| `CPWOPEN` | 1 | **W**, **S**, SE=S (end slot) | line extension (W+2S)/4 (estimate) |
| `CPWSHORT` | 1 | **W**, **S** | short through an extension (W+2S)/8 (estimate) |
| `CPWGAP` | 1,2 | **W**, **S**, **Gap** | two open ends + Cs (estimate) |
| `CPWSTEP` | 1,2 | **W1**, **S1**, **W2**, **S2** | line of the narrow strip between the pulled-back grounds (estimate) |
| `CPWTEE` | 1..3 | **W1**, **W2**, **W3**, **S**, Flip | centreline junction of its arms: main 0 … 2c, c = W3/2 + S + 2 FE, branch to Wm/2 + S + G (estimate) |

- Substrate: MSUB (plane = substrate ground) or STACKUP L1 (nearest plane below).
- Geometry from centreline segments: signal = buffer W/2, slots = buffer W/2+S, outer = buffer W/2+S+G
  (flat caps), side grounds = outer − slots, clipped behind every pin's reference plane and kept 2 nm
  clear of the slots; ground polygons are listed in `LocalGeometry.ground_polys` (one ground net in the
  overlap check; CPWSHORT's wall also carries pin 1). Fence vias (`Via.fence`) sampled at the pitch
  along the slot boundary offset by FE inside the grounds. Defaults that depend on the design (G from
  H, pitch from f_stop) come from the generic `ElementType.layout_params` hook.
- `CPWSTEP` (D40): if the wide side's ground opening W_w/2 + S_w exceeds the narrow side's, the element is a piece of
  narrow strip of length S_n (the narrow side's slot) with the ground opening of the wide side; pin 2 lies at x = S_n.
  Otherwise its length is 0. G must be wide enough for the grounds of both sides to meet (error).
- A strip that touches the side ground of another element, or comes within 1 µm of it, is a layout error
  (CPWG lines of different width joined without CPWSTEP / CPWTAPER).
- Pins carry `kind="cpw"`, slot width and side-ground width (EM port).
- Solver checks: zero thickness vs the conformal-mapping CPWG formula (wide grounds): −0.21 … −0.26 % Z0,
  εeff within 0.04 %. Copper thickness matters (35 µm walls: 1.5/0.3 mm on 1.6 mm FR4 53.05 → 50.0 Ω).
  Outer copper sits on the laminate (air beside it) in the solver and the stackup EM: thick microstrip
  then matches Hammerstad–Jensen within 0.1 % (before, half the copper band was dielectric).
- EM (microstrip model and stackup): copper modelled thick automatically (`thick_metal` element flag ->
  Metal=thick, note); CPW ports = openEMS CPWPort (voltage across both slots) with thick port sections
  and side grounds tied to the plane by PEC walls along the port section; fence vias are square PEC
  posts of the drill with mesh lines on their faces only. A zero-width PEC wire was not connected —
  the fence had no effect and a thin CPWG read 55 Ω (microstrip-like) for a 50 Ω design.
- Footprint: ground copper as F.Cu polygons, fence vias as GND pads (one net-tie group); KiCad DRC 0.
- Validation (normal mesh, port 1 excited; solver = 2D solver with copper beside air on the outer layer):

| Case | Quantity | Circuit / solver | EM | Verdict |
|---|---|---|---|---|
| V31 50 Ω CPWG, FR4 1.6 mm, W 1.5 / S 0.313 mm, 30 mm | port-line Z0 / εeff; S21 phase 1 / 3 / 5 GHz | 50.0 Ω / 2.711; −59.3 / −177.9 / 63.4° | 49.05 Ω / 2.745; −60.3 / 178.2 / 56.2° | Z0 −1.9 %, εeff +1.3 %; phase grows to 7° at 5 GHz: CPWG on 1.6 mm FR4 is dispersive, the solver quasi-static |
| CPWG on 0.2 mm (MSUB, and STACKUP L1 over L2), W 0.3 / S 0.179 mm | port-line Z0 / εeff | 50.0 Ω / 2.870 | 49.84 / 2.859 (MSUB), 49.74 / 2.871 (STACKUP) | pass; with the zero-width fence wires: 55 Ω (fence ineffective) |
| V32 CPWG stub notch (tee + λ/4 at 3 GHz − branch arm − open end) | notch | 3.132 GHz (estimates: 3.000) | 3.101 GHz | circuit **+1.0 %** with the EM tables (§9.5); −3.4 % with the estimates |
| V33 CPWG with 90° curve on STACKUP L1 | port-line Z0 / εeff; S21 phase 1 / 3 / 5 GHz | 50.0 / 2.870; −39.4 / −118.2 / 162.9° | 50.42 / 2.892; −39.7 / −119.2 / 161.2° | Z0 0.8 %; phase 1.0° at 3 GHz, 1.7° at 5 GHz with the EM table (R/(W+2S) 3.04 held at 2); estimate 2.3° / 4.0° |

  V33 ran 90 min: openEMS' Rennings timestep came out 5× smaller than for V26 (8.6e-15 s) with similar
  smallest cells — not yet understood (curve staircase next to thick copper suspected).

## 7. Layout generation (placer)

1. Build the graph: elements are nodes; a net joins pins.
2. Connectivity rules for EM-physical elements:
   - A net may join **exactly two** physical pins, or one physical pin + one
     PORT. More than two → error *"use MTEE/MCROSS"*.
   - Width mismatch across a net (> 1 µm) → warning *"insert MSTEP"*; circuit
     sim proceeds.
   - An unconnected physical pin is an open end without end-effect → warning
     *"add MOPEN"*.
3. Place Port 1's element so the port pin sits at (0,0) and the element's
   pin 1 heading is +x. Breadth-first: for each placed pin, place the
   neighbouring element by the rigid transform that puts its pin at the same
   point with opposite heading.
4. **Loop closure**: reaching an already-placed element must match position
   within **1 µm** and heading within **0.01°**; otherwise error with the
   mismatch vector (typical cause: branch-line/rat-race arm lengths).
5. Disconnected physical sub-networks → error (v1).
6. Merge polygons (shapely union) per layer: `top_metal`, `via_pads`, `vias`.
7. Exports: SVG/PNG (with refdes labels and pin markers — used for visual
   review), GDS (optional `gdstk`; µm units, layer 1/0 top metal, layer 2/0
   via drills), KiCad footprint `.kicad_mod` (M6).
8. Copper of elements that are not directly connected must not overlap
   (warning with area). Copper is unioned on a 1 nm grid.

### 7.1 Layout preview (validation step)
Before any EM run, GEM shows the generated layout in a matplotlib window and
saves it as `layout.png`:
- copper polygons to scale (mm axes, equal aspect), vias, element outlines with
  reference designators;
- PORT reference planes drawn as arrows labelled `P1…PN` with Z;
- overall dimensions (bbox) and the substrate name/parameters in the title;
- warnings from the placer listed under the plot (width mismatch, open pins).

`gem sim --em` then asks `Run EM simulation? [Y/n]` (skip with `--yes`). A
second optional view (`--show-mesh`) overlays the generated mesh lines and
prints cell count / estimated run time. `gem layout` shows the same preview
without simulating. With `--no-show` nothing is displayed; the PNGs are still
written.

### 7.2 KiCad footprint and symbol export (M9)
`gem layout` writes the simulated layout as one KiCad footprint plus a matching
symbol to `<out>/kicad/` (`--no-footprint` skips it; module
`gem/layout/kicad_fp.py`, API `export_kicad(layout, design, dir, FootprintOptions)`):

```
kicad/<lib>.pretty/<name>.kicad_mod   footprint (KiCad 10 format)
kicad/<lib>.kicad_sym                 symbol, Footprint field = <lib>:<name>
kicad/<name>_parts.csv                chip parts: ref, value, package, x/y/rotation (with R/L/C only)
```
`<name>` = schematic name (`--fp-name`), `<lib>` = `<name>` (`--fp-lib`).

Footprint content (origin = PORT 1 reference plane; KiCad axes, y down):
- **Copper:** every element polygon as a filled `fp_poly` on F.Cu — exactly
  the simulated geometry (the union matches the layout copper to < 1e-4 of the
  area, all examples). **Solder mask open over the RF copper** (the same
  polygons on F.Mask; user 2026-11-28): exposed copper, as simulated (mask not
  modelled). `--mask covered` keeps the mask.
- **Ports → pads (user, 2026-11-28):** SMD rect pad per PORT, number = PORT
  `Num`, at the reference plane lying on the line end: width = line width,
  length `--port-pad` (default 0.5 mm, at most the line width), layers F.Cu +
  F.Mask.
- **Vias:** plated through-hole pads `GND` (drill D, pad Pad).
- **Chip R/L/C (user, 2026-11-28: land pattern in the RF footprint, no
  separate part footprint):** SMD pads `<ref>.<pin>` (e.g. `R1.1`) with paste,
  F.Fab outline + value; the parts are listed in the footprint description,
  the symbol's `Parts` field (symbol `in_bom yes`) and `<name>_parts.csv`.
- **Net ties:** one `net_tie_pad_groups` entry per copper island with all pads
  on it. KiCad treats footprint copper graphics touching a pad as a short
  unless the pad is in a net-tie group, and its connectivity ignores those
  graphics, so same-numbered pads on one island would show as unconnected;
  hence unique part-pad numbers and a group even for one-pad islands. Islands
  without pads (e.g. coupled resonators) are plain copper.
- F.CrtYd: copper bbox + 0.25 mm; F.Fab: bbox, port labels; attribute
  `smd` / `through_hole` (with vias) + `exclude_from_pos_files`.
- Open boards (antennas, §8.8): bottom copper and, with Ground=board, the ground plane (the EM board
  rectangle, `openboard.board_rect`) are B.Cu polygons of the footprint; the simulated board extent is
  drawn on Dwgs.User; a gap port becomes two pads `n` (+) and `nN` (−) on both sides of the gap and the
  symbol gets the pin `nN`. KiCad DRC of the patch and dipole footprints: 0 violations.
- The microstrip needs the ground plane under the whole footprint (stated in
  the description); top-layer pours must keep clearance from the RF copper.

Symbol: one passive pin per port (`P<n>`, number `n`; port 1 left, others
right) and `GND` at the bottom when there are vias; part pads have no pins.

Check (M9 exit criterion): `tools/kicad_fp_drc.py` (KiCad's Python with
`pcbnew`) loads the footprint into a board, gives each pad number its own net,
runs `kicad-cli pcb drc` and reports the F.Cu area. All 14 examples: 0 DRC
violations, 0 unconnected pads, 0 footprint errors; copper area equal to the
layout's (V6: 0.0015 mm² from the via circle's polygon).

## 8. EM simulation (openEMS)

### 8.1 Geometry
- Drawing unit **1 mm** (`CSX` unit 1e-3).
- Ground plane: PEC at z=0 covering the full simulation domain (bottom
  boundary = PEC).
- Substrate: box z∈[0,H] covering the full lateral domain (approximates a large
  board).
- Metal: `ConductingSheet` (conductivity = Cond, thickness = T) at z=H
  (D6, default: zero geometric thickness). Option **`Metal=thick`**
  (EMSETUP, or `gem sim --metal thick`): copper extruded z∈[H, H+T] —
  conductive material (Cond) when lossy, PEC when `Losses=0`; the z mesh gets
  its own line at H+T. The numerical port sections stay sheet (a thick strip
  would cut the port's current probe), so there is a small sheet→thick
  transition at each reference plane. Cost ≈1.3–1.8× run time (35 µm z cell).
  Effect (M6): V1 S21 phase at 3 GHz −332.4° sheet / −331.9° thick / −330.7°
  circuit; V7 \|S21\| at 1 GHz −23.71 / −23.51 / −23.46 dB — with thick
  metal, circuit (which always uses T) and EM agree within 0.05 dB.
- Dielectric loss, `MSUB`: `kappa = 2π·f_tand·ε0·Er·TanD` with `f_tand` = SP centre
  frequency. **Exact at that frequency only**: the conductivity gives a nearly
  frequency-independent attenuation, so EM overstates dielectric loss below
  f_tand and understates it above (V1: 0.22 dB vs 0.02 dB circuit at 100 MHz,
  0.30 vs 0.49 dB at 3 GHz; with a 6 GHz sweep 0.45 dB at 0.3 GHz vs 0.05 dB).
- Dielectric, `MSUBW` (M8): openEMS **Debye material** (`CSPropDebyeMaterial`).
  The substrate's model is refitted for the EM band [0.05·f_stop, f_stop] with
  poles log-spaced one per decade from 0.005·f_stop to min(10·f_stop, f_τ)
  (typically 3–4 poles), where f_τ keeps τ ≥ 3 timesteps (openEMS refuses
  shorter relaxation times; dT ≤ smallest cell / c0, factor 2 margin). Band
  error vs the circuit model: Er < 0.1 %, TanD < 2 % (reported as a note).
  `Losses=0`: constant Er at the sweep centre. Cost: ≈2× run time with 3 poles
  (≈3× with 8). Accuracy (M8, 50 mm 50 Ω line on 1.6 mm FR4): EM line loss
  within 0.003 dB of the circuit up to 2 GHz; above, the Debye material loses
  3 % (3 GHz) to 6–8 % (6 GHz) more than a conductivity with the same TanD at
  that frequency (slow mesh convergence of openEMS' Debye update, cf. its
  `Tests/Debye_Substrate.py`); with ≈5 % filling-factor and 0.02 dB conductor
  differences this gives EM 0.12 dB (12 %) more loss than the circuit at 6 GHz.
- Vias: PEC cylinder z∈[0,H], pad polygon on top metal.
- Lumped R/L/C: openEMS lumped element across the pad gap (§6.5).
- Rectilinear mesh ⇒ diagonal/curved edges (mitres, MCURVE) are staircased.

### 8.2 Domain & boundaries
- Lateral margin around the layout bbox: `Margin` default **10·H**.
- Air above: `AirTop` default **15·H**.
- Boundaries: bottom PEC; others **MUR** (default) or **PML_8** (option).
- Each PORT sits on the domain face its outward heading points to; no copper
  may extend beyond its reference plane in that direction, otherwise error
  *"P3 is not on the domain boundary — lengthen its feed line"*.
- **Default boundaries: PML_8 on all faces except the PEC ground** (M4
  finding: MUR boundaries let static/low-frequency energy linger and stalled
  the end criterion on V3/V5). The domain is padded outwards by 8 cells on
  every PML face so the margin and air gap stay free of absorber.
  `Boundary=MUR` keeps MUR on non-port faces (port faces are always PML).

### 8.3 Mesh (auto-mesher)
- λ_min = c / (f_stop·√Er). Max cell **λ_min / MeshRes**, MeshRes default
  **20** (FR4 at 3 GHz → ≈2.4 mm).
- Metal edges: thirds rule — lines at −⅓·d inside and +⅔·d outside the edge,
  d = min(W_min/4, H/4).
- **Gaps** (M6): facing parallel copper edges closer than H get **GapCells**
  (default 4) uniform cells across the gap, and their thirds rule uses that
  cell; the rest of the board keeps d. Narrow gaps between non-parallel edges
  fall back to a global d = gap/GapCells.
- Substrate thickness: ≥ **4** cells over H. The z mesh is **graded (×1.4)
  down to the finest lateral cell at the copper plane**, above and below it.
  Without this, the fringing field across a gap is resolved by ~H/8 cells and
  EM gap coupling is ~0.8 dB too high on FR4 (V7, M6 convergence study:
  GapCells 2/4/6/8 → |S21| −23.66/−23.71/−23.74/−23.75 dB at 1 GHz; the
  old global refinement needed 3× (15 min) to reach −23.6 dB).
- **Vias** (M13): **ViaCells** (default 4) uniform cells across the drill,
  continued symmetrically outwards with cells of twice that size over the pad
  (at most 3 per side, never within ¾·d of a strip edge). Without it a pad
  smaller than the strip cells is unresolved: a 0.2 mm via on 1.6 mm FR4 under
  a 3.2 mm line had L 35 % low; with it the refine-1 mesh is within 2 % of
  refine 2 for D/H ≥ 0.25 (D/H 0.125: −14 %; refine 2 → 3 within 1 %).
- **No line may split the cell that holds a copper edge** (`openems.lateral_lines`, shared by the three planners). openEMS makes
  a cell edge metal when its middle is; a split edge cell moved the copper edge for the electric field only: C 4–14 % high
  at unchanged L. Slot lines (cell gap/GapCells) and edge lines (cell d) did not coincide, staircase lines fell into edge
  cells, and the grading of `smooth_lines` split them. Now slot lines start at the edge cells, staircase lines stay
  out, a too coarse edge cell is refined as a whole; where copper lies on both sides of a coordinate the edge facing a
  gap (else the longer one) leads; a coarse edge within 1/6 of its cell of a finer one uses that one's line.
  Check (M19b): stripline bend with miter 0.6 εeff 4.40 (before 4.65–4.79; exact 4.4); CPWG W/H 0.4, S/H 0.6 εeff 2.82, Z0
  89.3 Ω (before 3.21, 85.0 Ω; 2D solver 2.822, 90.8 Ω). The M22 mesh (2026-12-24) had 8 % of the straight edge length
  wrong in V12, V34, V35 and 14 % in V18, none in V30: V12 (§11), V18 (§15.7), V34 and V35 (§18.5) are repeated.
  Microstrip tables on the fixed mesh (2026-12-25): sample points of the **gap** (5 of 54: ≤ 0.4 %, one −1.7 %) and
  **curve** tables (4 cases: zc, kθ ≤ 1.7 %, three of them ≤ 0.2 %) agree, both kept. **Via** and **tee** tables replaced by full new sweeps: via L up to
  +8.5 % (W/H 2, D/H 0.25: 611 → 663 pH; L now rises smoothly with W), the other points 0–6 %; tee shifts up to 0.08 H for
  W2/W1 = 6, ≤ 0.02 H at W1 = W2 except d2 of 1/1/0.5 (0.04 H), median fit error 0.029 → 0.026. Circuit vs EM (rms |ΔS|) of the examples: V17 0.099 → 0.078, V6
  0.047 → 0.044, V15 0.071 → 0.073, the others unchanged within 0.005. Result figures quoted elsewhere for these
  examples (§11, §14, §15.7) were obtained with the old tables. The example files are not re-synthesised.
- A cell below **0.1 µm** is an error (`openems.check_cells`): copper parts that almost touch; a 2 nm corner distance
  gave 26.7 Mcells and a timestep of 4e-19 s, a run that would not end.
- Neighbouring cells: ratio ≤ **2** (`openems.smooth_lines`); a cell that breaks this, or is larger than the
  maximum, is filled with cells growing by 1.4 from both ends. **Until M19b this rule was not met**: openEMS'
  `SmoothMeshLines` subdivides only cells larger than the global maximum, so layouts with narrow and wide
  lines had jumps of 6:1 (V12, V13), 13:1 (V15) or 59:1 (V33) beside strip edges. Found in the stripline
  step characterisation: a W/b = 0.1 line read 77 Ω next to a W/b = 1 line and 91 Ω alone; fixed: 91.7 Ω.
- Collect fixed lines from all polygon edges, pin planes, port planes and via
  extents, then smooth; report cell count and estimated timestep before
  running.
- A **smoke mode** (`--fast`: MeshRes=10, coarse edges, end crit −20 dB; open boards −30 dB, because the efficiency otherwise depends on the machine speed: 0.85–0.95 instead of 0.98) for
  tests and quick looks.

### 8.4 Ports
- Each PORT gets a **numerical port section outside its reference plane**: a
  uniform strip of the pin width, length 12·H, from the reference plane to the
  domain edge (`AddMSLPort` box). Its outer 8 cells lie in the PML (matched
  termination), the excitation is 10 cells in, the voltage/current probes 3·H
  before the reference plane.
- The probes give the line's impedance Z_L and complex propagation constant γ
  (exact even with standing waves). V and I are transformed with Z_L and γ
  over the remaining 3·H to the **PORT location** and split into power
  waves **referenced to each port's measured line impedance** Z_L — a passive
  port is terminated by its own line section in the PML, i.e. matched to Z_L,
  so its incident wave is zero only in that reference. The S-matrix is then
  **renormalised to the PORT `Z`**. (Fixed in M7: before, waves used the
  PORT Z directly and assumed zero incident wave at passive ports, which is
  wrong when Z_L ≠ PORT Z — a 94 Ω line between 50 Ω ports gave
  \|S11\|²+\|S21\|² = 1.1. Examples V1–V12 have ≈50 Ω port lines and were
  affected only at the 0.01 dB level; the M6 gap sweep was redone.)
  Z_L per port is taken from runs where the port is passive (the excited
  port reads ≈1.5 % high from the excitation near field), averaged with the
  power that reaches the port as weight; the same line moves V and I of the
  passive ports to the PORT location, while the excited port uses its own
  measurement. (Fixed after M22: the runs had equal weights and each run used
  its own line. A port that is isolated from the excited one measures noise:
  in V12 at 1 GHz ports 2 and 3 read 35–80 Ω instead of 50.5 Ω, which gave a
  spike of 0.29 in S. Only structures with three or more ports, several of them
  excited, are affected: V12, V18 slightly, and V5 (a spike of 0.026 in S at
  1.61 GHz, 0.001 with the weights). Moving the
  excited port with the passive line as well was tried and rejected: strongly
  reflecting networks became up to 4 % active (V35). The tee and cross tables
  were re-evaluated: plane shifts change by ≤ 0.004·H, S by ≤ 0.003, so the
  tables stay.) With `Excite` a
  subset of ports the matrix is incomplete and is returned referenced to the
  line impedances (warning). Residual \|S11\| of a straight line
  renormalised to its own Z_L: −42…−50 dB from 0.1·f_stop to 0.83·f_stop,
  −31…−36 dB at f_stop (weak pulse spectrum). Reported S-parameters are therefore referenced
  exactly where the PORT symbol is; the port section is not part of the result
  (consistent with D10: everything the user drew is simulated, nothing is
  added to the network). openEMS's own `ref_plane_shift` is not used because
  it shifts with the reference impedance and real β only.
- The port-line Z0/εeff measured at the passive ports is reported (V1 check).

### 8.5 Excitation & run
- Gaussian pulse `f0 = 0.55·f_stop`, `fc = 0.45·f_stop` (−20 dB at 0.1·f_stop
  and f_stop). Low DC content is deliberate: static charge left on the
  structure is not absorbed and stalls the energy criterion. Consequence:
  accuracy below ~0.1·f_stop is limited (FDTD is weak there anyway).
- Boards with lumped capacitors (M22) and stackup models use openEMS' DC-free pulse: capacitors
  isolate conductors, which otherwise keep low-frequency charge (V35 stayed at −12 dB after 28 k steps).
- Designs with via fences use the CFL timestep (`SetTimeStepMethod(1)`): openEMS' default estimate is 4×
  too small at the posts (V33 8.6e-15 s instead of 3.3e-14 s; V31 results equal within 4e-5).
- `GEM_EM_THREADS` limits the threads per run (default: all).
- Solver engine: see "Solver engines" below.
- End criterion −40 dB energy decay (default), max timesteps cap with a
  **non-convergence warning** in results.
- `Excite=all` (default): one run per port → full S-matrix. `Excite=1`: only
  the first column (faster for 2-ports when reciprocal/symmetric).
- Runs in `<name>.gem/em/port_<n>/`; uses all CPU cores.

**Solver engines (M24, D45; `gem.em.engine`)**, `EMSETUP Engine`, CLI `--engine`, GUI "Solver engine":
- `standard` (default): openEMS' multithreaded SSE engine. `newcpu`: openEMS' newer CPU engine (AVX2 where the processor has it,
  several timesteps per pass through the memory); openEMS calls it experimental. `gpu`: openEMS' GPU plugin.
- An engine that cannot run (no plugin, no graphics card, no such engine in an older openEMS) is replaced by `standard` for this
  and the remaining ports, with the reason as a warning. If openEMS cannot set the model up at all, the run stops with an error.
- GPU plugin: `tools/build_gpu_plugin.sh OUT_DIR` builds it for NVIDIA cards (tested: GTX 1060). openEMS looks for it in
  `OPENEMS_PLUGIN_PATH` and in `<openEMS>/lib/openEMS/plugins`, and accepts it only from the same build of openEMS.
- All engines solve the same equations. Benchmark (2026-12-27, i5-12600K, GTX 1060 6 GB, default mesh, all ports, wall time of `gem sim --em`):

| Board | standard | newcpu | gpu | max \|ΔS\| to standard above 0.1·f_stop: newcpu / gpu |
|---|---|---|---|---|
| V1 line | 18 s | 10 s | 5 s | 9e-6 / 1e-5 |
| V9 radial stub | 61 s | 16 s | 21 s | 3e-5 / 4e-5 |
| V25 dipole | 37 s | 15 s | 14 s | 4e-7 / 4e-7 |
| V31 CPWG line | 73 s | 22 s | 24 s | 2e-5 / 3e-5 |
| V12 Wilkinson | 152 s | 46 s | 55 s | 4e-5 / 3e-5 |
| V29 via transition | 1197 s | 180 s | – | 7e-4 (other number of timesteps) |
| V39, port 1, 40 000 timesteps | 674 s | 93 s | 151 s | 3e-4 / 1.5e-4 (solver time only) |

  Below 0.1·f_stop, where the pulse has little energy, the differences reach 0.015 (V31). Field maps (V1, `Fields=on`) agree within
  1.3e-6 of their maximum. The times hold for an otherwise idle computer: next to another simulation on the same CPU `newcpu` was
  slower than `standard` (V1 52 s against 38 s), the GPU was hardly affected.
- **Where a run stops depends on the speed.** openEMS checks the end criterion only every few seconds of run time, so a slowly
  ringing board stops at a different timestep on a faster engine or computer. V39 to −40 dB: 104 532 / 123 640 timesteps (standard) and
  124 483 / 150 054 (newcpu) gave |ΔS| up to 0.06 at the 3.2 GHz null and up to 0.005 in the band; with equal timesteps 3e-4.

### 8.6 EMSETUP parameters
`Engine=standard|newcpu|gpu` (§8.5), `MeshRes=20, GapCells=4, ViaCells=4, Margin=10·H, AirTop=15·H, Boundary=PML8|MUR, EndCrit=-40dB,
MaxTS=1e6, Metal=sheet|thick, Losses=1|0, Excite=all|<n,...>,
Ftand=auto` (MSUB only; MSUBW uses the Debye material, §8.1), `Fields=off|on|<f list>`, `Animate=0|1` (§8.7),
`Ground=plane|board|none`, `BoardMargin=auto`, `FarField=on|off|<f list>`, `FFPoints=11` (§8.8).
Absent symbol → all defaults. Every value can be overridden per run (§4.4; CLI `--engine`, `--fields`, `--animate`).

### 8.7 Field results ("3D results", M17)
Optional, off by default: `Fields=on` (sweep centre) or a frequency list (`2GHz 2.4GHz`) adds
frequency-domain field dumps (openEMS running DFT, HDF5) to every excitation run — three horizontal
planes over the whole domain: rot(H) in the copper plane z = H, E at mid-substrate (nearest z line
to H/2) and E on the first z line above the copper. Cost: one complex 3-vector per in-plane cell
and frequency (≈ 0.3–0.5 MB per plane and frequency for the examples), a few % run time. A
frequency outside the pulse band (0.1–1·f_stop) is weakly excited (warning).
- Surface current: across the zero-thickness sheet rot(H) is the jump of tangential H over the
  dual cell, so Js = rot(H)·Δz_dual [A/m]; the tangential magnitude is plotted.
- Normalisation: 1 W available at the driven port, peak phasors (P = |a|²/2), with the incident
  power wave measured on that port's line at the field frequencies in the same run.
- `<out>/em/fields.json` holds the frequencies, incident waves, plane heights, domain interior
  (PML cropped) and the copper outline; `gem.em.fields` reads it with openEMS' `HDF5Dump`
  (mesh in metres). The CLI writes one PNG per plane / driven port / frequency to
  `<out>/fields/`; the GUI shows them in the "3D results" tab (§4.5).
- Validation (V1, 50 Ω line, 1 W): ∫Js dy across the strip 0.200 A at 1 GHz, 0.193–0.199 A at
  2 GHz (expected √(2P/Z) = 0.2 A; the ripple is the line's small mismatch); E under the strip
  centre 6.20 / 6.35 kV/m vs V/H = 6.25 kV/m. Test `test_v1_field_dumps_current_and_e_level`
  (fast mode, 6 % / 10 %).
- Instantaneous fields (M17b): the steady state at a field frequency is exactly Re{F·e^{jωt}} of the
  saved phasors, so no time-domain dumps are needed. Plotted: |Js(t)| (magnitude of the instantaneous
  tangential vector, inferno 0…limit) and the signed vertical component Ez(t) of the E planes
  (diverging, ±limit; shows polarity and moving wave fronts). The colour limit is fixed over the cycle
  at the 99th percentile of the peak over the cells carrying field (> 5 % of max) so single-cell edge
  and corner singularities do not wash out the map; the colour bar is marked as clipped.
- `Animate=1` (GUI check box, CLI `--animate`) writes one looping GIF per plane / driven port /
  frequency to `<out>/fields/` (24 frames = 15° steps, 12 fps; ≈ 0.4–1.1 MB each for V20, ≈ 2 s
  each to write). Files scale with planes × driven ports × frequencies (V20 with all 4 ports at 2
  frequencies: 24 GIFs ≈ 17 MB), hence the GUI warning. Animate without Fields saves the fields at
  the sweep centre (info). The GUI tab plays the same animation from the phasors without the GIFs.
- Validation of the instantaneous fields (V1): a forward + backward wave fit
  A·e^{−jβx} + B·e^{jβx} to Ez along the strip gives ε_eff 3.353–3.366 at 1 GHz and 3.350–3.353 at
  2 GHz for three windows, vs 3.356 / 3.347 from the S21 phase of the same run (≤ 0.3 %);
  |B/A| = 1.2–1.7 % (the line's mismatch). The circuit model gives 3.318 (EM vs circuit ≈ 1 %, as in
  §11 V1). Test (fast mode, 2 GHz): ε_eff from the field within 1 % of the S21 value.

- Frequency-domain dumps (field planes, near-field box) are accumulated at **4× the Nyquist rate**
  (`over_sampling=4`); openEMS' default for FD dumps is the bare Nyquist rate of the excitation, which
  made the far field of a dipole 20 % wrong at 0.9·f_max (M18).

### 8.8 Open board: antennas (M18, D27–D30, `gem.em.openboard`, `gem.em.farfield`)
`Ground=board` (finite board with a ground plane) or `Ground=none` (no ground plane) switches the
EM model from the infinite-ground microstrip set-up to a board in open space:
- **Board**: copper extent (top, bottom, vias) + `BoardMargin` (default λ0/4 at the sweep centre with
  a ground plane, 2·H without); the side of an edge port ends at its reference plane. The substrate
  box covers the board only; bottom copper is a sheet at z = 0; Ground=board adds a ground plane over
  the whole board. Air `Margin` / `AirTop` default λ0/4 at the sweep centre on all sides (above and
  below), then 8 PML cells; **PML on all six faces**.
- **Ports** (lumped, openEMS `AddLumpedPort`, R = PORT Z; S from the port's incident/reflected
  voltages referenced to Z): **edge** port on a line pin — a sheet from the bottom copper (z = 0) to
  the strip end (z = H) across the strip width at the reference plane (copper below required, the
  pin must be on the copper extent); **gap** port on a gap pin — a planar sheet across the gap at
  z = H, + terminal towards the pin's axis. Mesh: exact lines at the gap ends with GapCells uniform
  cells across, at the edge-port plane and at the port's transverse edges (instead of the thirds rule).
- **Mesh**: thirds rule on the edges of both copper layers (gaps found per layer); substrate cells over
  the board, graded (×1.4) to the air cell (λ/MeshRes at f_max in air) outside it; z graded to the
  finest lateral cell on both copper planes.
- **Far field**: an NF2FF box 3 cells inside the PML records E/H at the far-field frequencies
  (`FarField`: blank/on = sweep centre, a list, or off; plus `FFPoints` frequencies across the sweep
  for gain vs f). After each excitation `gem.em.farfield.compute` runs the transform over θ 0–180°
  (2.5°) × φ 0–355° (5°) about the board centre and stores `em/farfield_P<n>.npz` (E_θ, E_φ at
  r = 1 m, P_rad, and the port's P_inc, P_acc). Derived: D = 4πU/P_rad, G = D·P_rad/P_acc,
  realized gain D·P_rad/P_inc, efficiency P_rad/P_acc — **reported only when the port accepts ≥ 10 %
  of the incident power** (otherwise P_acc is a small difference of large numbers: 27 % read for a
  lossless dipole at 0.33 f_res); principal cuts xz (φ 0/180°), yz (φ 90/270°), board plane (θ 90°);
  HPBW on the closed cut around the maximum (nan for an omnidirectional plane); F/B = D(max)/D(opposite).
  CLI: summary table, `<out>/antenna/pattern_P<n>_<f>.png` (cuts), `pattern3d_…png`, `gain_vs_f_P<n>.png`.
- **Fields** (§8.7) work on open boards too; with bottom copper a `Jbot` plane (z = 0) is added.
- **Validation (M18)**:
  - *Edge ports*, 50 Ω line 40 mm on a finite FR4 board with ground (`BoardMargin` 10 mm), two edge
    ports, normal mesh: \|S11\| −27 … −30 dB to 3 GHz (−22.5 dB at 4 GHz); S21 phase ≈ 3° per port
    beyond the circuit at 2 GHz (the vertical port's ≈ 0.2 nH over 1.6 mm, in the reference); lossless:
    \|S11\|² + \|S21\|² = 0.986–1.000 (the rest radiates from the open board). Lossy: 0.92–0.94, the MSUB
    loss conductivity being exact at the sweep centre only (§8.1).
  - *Free-space dipole* (V25: Er = 1, H = 0.5 mm, PEC, W = 1 mm, L = 47 mm, gap port, 1–5 GHz): resonance
    2.964 GHz (L = 0.465 λ), R 72.3 Ω (refine 2: 2.963 GHz, 71.8 Ω); at 3 GHz Dmax **2.14 dBi**
    (half-wave dipole 2.15), efficiency **99.9 %**, HPBW (E-plane) **78.2°** (78°); omnidirectional
    plane flat; efficiency 98–101 % from 2 to 5 GHz after the FD oversampling fix.
  - *Patch / printed dipole*: §16.6.

### 8.9 Multi-layer STACKUP (M19, `gem.em.stackup_em`)
- **Copper is solid** (T thick, centred on its layer; Cond / PEC), traces and planes alike. With
  sheets at the layer centres every trace would sit H + T from its plane: on 0.2 mm dielectrics the
  EM line Z0 came out 9–17 % above the 2D solver (L1 microstrip 58 Ω, L3 stripline 56 Ω for 50 Ω
  designs) while εeff agreed. Planes cover the lateral domain with clearance holes (anti-pads) for
  signal vias; vias are PEC barrels (blind: From..To; through: L1..LN).
- Dielectrics: one box per dielectric between adjacent layer centres (copper bands split at the
  centre, as the 2D solver); loss as conductivity exact at Ftand.
- z: an outer ground plane ends the domain (PEC boundary on its outer face), an outer signal layer
  gets air (AirTop, default 15 × the thickest dielectric) and PML. Lateral as microstrip (margin
  max(10 H_min, 3 × stack), PML). z grid: copper faces, ≥ 4 cells per dielectric, graded to the
  finest lateral cell at every used copper layer.
- Ports (de-embedded as §8.4, sections 12 × the nearest plane distance, **solid copper like the
  traces** — openEMS builds port lines as sheets, and a sheet port section measured the sheet line,
  7 % above the thick trace):
  - trace with a plane on one side: microstrip port, sheet on the copper face towards the plane,
    probe to the plane face;
  - trace between two planes: `gem.em.ports.AsymStripLinePort` (openEMS' StripLinePort generalised
    to unequal heights): probes to both plane faces weighted w_up = h_dn/H, w_dn = h_up/H, which
    cancels the parallel-plate mode of the two planes exactly; excitation E = V/h on each side. A
    one-sided (microstrip-type) port on an asymmetric stripline launched and measured that mode.
  - trace with a plane on one side: openEMS' MSL current loop is flat at the port sheet and missed the
    top-face current of the thick strip (L1 microstrip on 0.2 mm read 75–83 Ω for a 50 Ω line); the
    loop is widened to the mesh lines just outside both copper faces (fast mesh: 51.6–52.7 Ω).
  - Field dumps (§8.7) are not available for STACKUP designs yet (per-layer planes; solid copper) — warning.
- **DC-free pulse** (openEMS `dc_free`): the ground planes are separate floating conductors (no PEC
  ground boundary); static charge from the pulse's DC content stalled the energy criterion at −31 dB
  (V27, 3.7 Mcells, would have needed ≈ 11 h); with it V27 reached −40 dB in 41 min. The DC-free spectrum
  vanishes below ≈ 0.1·f_stop: stackup EM results are not valid there.
- **Conductor loss**: solid copper is PEC with lossy conducting sheets (Cond, T) on its top and bottom
  faces. A conductive volume with cells ≫ skin depth showed no conductor loss (V26: EM 0.35 dB = the
  dielectric loss alone vs 0.41 dB circuit at 3 GHz); with face sheets 0.407 vs 0.409 dB (fast mesh).
  - Result (fast mesh, 50 Ω SLIN on L3 of the 6-layer stack): port-line Z0 50.30 / 50.37 Ω and εeff
    4.400 / 4.414 vs the solver's 50.00 Ω / 4.400; S21 phase within 0.6° at 3 GHz. Before the two port
    fixes: 55.4 / 53.6 Ω.

- **Validation (M19, normal mesh, port 1 excited, 6-layer FR4 stack of §11 V26)**:

| Case | Quantity | Circuit (2D solver / estimates) | EM | Verdict |
|---|---|---|---|---|
| V26 50 Ω SLIN on L3, 30 mm | port-line Z0 / εeff; S21 phase 3 / 5 GHz; loss @3 GHz | 50.00 Ω / 4.400; 133.3° / −17.8°; 0.409 dB | 50.13–50.15 Ω / 4.406–4.408; 132.9° / −18.9°; 0.382 dB | **pass** (Z0 0.3 %, εeff 0.2 %, phase ≤ 1.1°) |
| V27 10 dB edge-coupled SCLIN | S41 / S31 / S21 @2 GHz | −10.29 / −37.5 / −0.72 dB | −10.21 / −37.9 / −0.81 dB | **pass** (coupling 0.08 dB) |
| V28 6 dB offset-broadside SXCLIN, L3 over L4 | S41 @2 GHz; coupling peak | −6.30 dB; −6.29 dB at 1.92 GHz | −6.64 dB; −6.61 dB at 1.89 GHz | **pass** (0.34 dB, −1.6 %): coupling between layers |
| V29 L1 → SVIA → L3 → SVIA → L6 | S11 1 / 3 / 5 GHz; S21 phase 3 / 5 GHz | −25.8 / −13.2 / −23.4 dB; 54.1° / −148.1° | −27.4 / −26.5 / −18.3 dB; 55.2° / −145.6° | phase ok (≤ 2.5°); match **not** predicted: via model and the L1 MLIN (Hammerstad–Jensen 53.9 Ω for the 2D-solver 50 Ω width on 0.2 mm) are estimates; EM is the reference |
| V30 STEE + SOPEN λ/4 stub, L3 | notch | 2.930 GHz | 3.040 GHz | circuit **−3.6 %**: planar-waveguide tee / open end; with the EM tables (M19b) 3.028 vs 3.038 GHz, **−0.3 %** |

  Run times (3.7 Mcells V27: 41 min; V26 3 min, V29 5 min, V30 10 min, V28 20 min) with the DC-free pulse.
  The SVIA pad capacitance first counted the plane under the pad although the anti-pad removes it
  (V29 circuit −11 dB at 3 GHz); now only planes the barrel does not cross.

## 9. Circuit simulation

- Each element returns an `skrf.Network` on the SP frequency grid; the
  netlist is assembled with `skrf.Circuit` (ground nodes → `skrf.Circuit.Ground`,
  PORTs → `skrf.Circuit.Port` with Z).
- Every element (physical and ideal) works in circuit mode.
- Internally every element network is referenced to 50 Ω; the result ports
  use each PORT's `Z`. Port order = PORT `Num`.

### 9.1 Model sets
Selected with `SP Model=hammerstad|ideal` or `gem sim --model …`; default
**hammerstad**. Lines, vias and lumped/SnP blocks are the same in both sets;
they differ only in the discontinuities. Model-validity remarks (fit range,
fallbacks) are reported as `info` diagnostics.

**"hammerstad" (default, M5)** — closed-form discontinuity models as
implemented in qucsator (Qucs technical documentation), ported in
`gem.circuit.hammerstad`. Reference planes are the §6.3 layout pins, so the
circuit and EM describe the same copper.

| Element | Model |
|---|---|
| MOPEN | Kirschning–Jansen–Koster end extension ΔL(u, εr, εeff(f)) → shunt C = ΔL·√εeff/(c0·Z0) |
| MGAP | π-network. **Series Cs from an openEMS characterisation table (M6)**: 54 cases, Er 2.2/4.4/10 × W/H 0.3/1/3 × S/H 0.05/0.1/0.2/0.4/0.7/1 (lossless, sheet metal, GapCells=4 + z grading, 10·H feeds de-embedded with the EM-measured line), interpolated as ln(Cs/(ε0·W)) — natural cubic spline in ln(S/H), quadratic in ln(W/H) and ln(Er). Plus the copper side-wall term **ε0·T·W/S** (verified with 35 µm copper in EM: within 0.3 % for S/H 0.05–1). Outside the table: EM/KJK ratio at the nearest table point applied to KJK (info note). Shunt C1/C2: Kirschning–Jansen–Koster (open-end C scaled). Data `docs/data/gap_em_*.json`, regenerate with `tools/gap_sweep.py`. |
| MSTEP | **EM-characterised (M16b):** series L and shunt C of the step beyond the ideal impedance step, L split by the per-unit-length L of the two lines; from an openEMS table (`gem.circuit.step_table`): W1/H, W2/H each 0.2/0.5/1/2/4/8/14/24 × Er 2.2/4.4/10 (108 cases; lossless, sheet metal, 10H feeds removed with the phase constant of a straight line on the same mesh; H 1.6 mm, 1 mm above W/H 8). L in μ0·H, C in ε0·H, linear in W/H and Er; equal widths give exactly zero; inputs clamped (note). Off-grid EM cases: L within 2 % mostly (≤ 7 %), C within 1–5 % for large steps, ≤ 0.2 ε0·H for small ones. Data `docs/data/step_em.json`, regenerate with `tools/step_sweep.py`. The Gupta fits (ratio terms held at 3.5 for C and 5 for L, M8) remain only as the fallback without a table. Offset is not modelled |
| MBEND 90° | **EM-characterised (M16c):** L/2 – C – L/2 between the pins, from an openEMS table (`gem.circuit.bend_table`): W/H 0.2/0.5/1/2/4/8 × Miter 0/0.3/0.5/0.7 × Er 2.2/4.4/10 (72 cases; lossless, sheet metal, H 1.6 mm, mesh 2×, 10H feeds removed with the phase constant of a straight line of the same width and mesh). Fitted from 0.5 GHz to β(W+H) = 0.5 rad (0.9–2.5 GHz): there L is independent of Er (within 0.02 μ0·H), as it must be. L in μ0·H (negative for narrow lines: the path cuts the corner), C relative to the static capacitance of a line of length W; monotone cubic in ln(W/H) and Miter, linear in ln(Er); inputs clamped (note). Wide bends: C = copper area (1.00 / 0.82 / 0.52 / 0.26 for the four mitres). Mesh 2× → 3×: L ≤ 0.004 μ0·H, C < 1 %. Eight off-grid EM cases: L within 0.003 μ0·H, C within 3.8 %, S within 0.008 (Gupta 0.008–0.033). Data `docs/data/bend_em.json`, `bend_em_thru.json`, regenerate with `tools/bend_sweep.py`. Without the table: Gupta square corner and mitred bend (Miter≈0.5), blended linearly |
| MBEND ≠90° | no model: ideal centreline line, with an info note |
| MTEE | Hammerstad: arm lines W3/2−d_a, W3/2−d_b, max(W1,W2)/2−d_2 (reference-plane displacements), turn ratios Ta², Tb², shunt susceptance Bt; **plus EM-characterised corrections (M16, extended in M16b)**: reference-plane shifts δa, δb, δ2 and a **mutual inductance M** between the branch and each main arm, from an openEMS table (`gem.circuit.tee_table`): W1/H, W2/H, W3/H each 0.2/0.5/1/1.9/3/6 (126 cases, W1 ≤ W2, mirrored for W1 > W2; Er 4.4, H 1.6 mm, lossless, sheet metal, mesh 1×), least-squares fit of the full 3-port over 0.5–2.5 GHz after de-embedding 10H feeds with the measured lines, weakly pulled to zero where the data leave a parameter open; trilinear in W/H, inputs clamped (note). **Wide main lines** (W/H up to 24, transistor matching): 12 more cases with W1 = W2 = 12H and 24H (H 0.508 mm); each arm adds the change between W/H 6 and its own width. max \|ΔS\| over all 140 stored cases, median / worst: Hammerstad alone 0.052 / 0.29, with the corrections **0.018 / 0.081** (worst: three arms of W/H 6). Shifts alone (M16) left up to 0.09 for wide branches on narrow lines; a node model with own arm inductances fitted the tees as well but made V2, V6, V17, V34 and V35 worse; a shunt C as 5th parameter gained nothing. Off-grid EM cases with the interpolated table: 0.008–0.039 (Hammerstad 0.020–0.111). **Er:** the table is for Er 4.4 and used for all; at Er 2.2 the error is 0.010–0.019, at Er 10 0.028–0.060 (Hammerstad 0.033–0.141). Data `docs/data/tee_em.json`, `tools/tee_sweep.py`. Used by synthesis too (`mstrip.tee_arms`, `tee_shunt_b`) |
| MCROSS | Gupta/Wheeler cross with qucsator's asymmetric widths and Er correction (fit for Er=9.9, scaled by Z0/√εeff ratio); fit range 0.3 ≤ W/H ≤ 3 |
| MCLIN | as "ideal" plus Kirschning–Jansen (1984) dispersion of even/odd εeff and Z0. Deviation from qucsator: P1 of the even/odd εeff dispersion uses the single-line form `0.27488 + (…)·u` (qucsator has `0.27488 · (…)·u`); with it both modes reduce to the single-line dispersion for S→∞ (tested). Impedance dispersion uses the single-line Z_L(f), εeff(f) of width W. |
| MCLINn | §9.2 with per-mode Kirschning–Jansen dispersion of εeff and Z0 |
| MVIA | **EM-characterised (M13):** L = k·L_Goldfarb–Pucel(H, D), k from an openEMS table over W/H 0.5/1/2/4 × D/H 0.125/0.25/0.5 (Pad = 2·D, Er 4.4), bilinear in ln(W/H), ln(D/H) on ln k; W = the width of the line attached to the via (engine context, no type special-casing); outside the table clamped (note). k = 1.10 … 1.95: the current crowding from the strip into the drill adds inductance, the more the wider the line. Pad = W: −3 %, Er 2.2 / 10: about +3 / −4 % (within the table's uncertainty). Data `docs/data/via_em.json`, regenerate with `tools/via_sweep.py` |
| MCURVE | **EM-characterised equivalent uniform line (M7)**: impedance zc·Z0(W), electrical length kθ·β·R·\|θ\|, losses of the straight line. zc, kθ from an openEMS table (`gem.circuit.curve_table`): W/H 0.5/1/1.9/3 × R/W 1/1.5/2/3/5 × Er 2.2/4.4/10 (120 cases × 2 meshes; the W/H 1 node added in M16: the jump between 0.5 and 1.9 was interpolated), least-squares fit of S11/S21 over 0.5–2.5 GHz, first-order Richardson extrapolation from meshes 1× and 2×. PCHIP interpolation in ln(R/W), ln(W/H), ln(Er); outside the table inputs are clamped (info note) except R/W > 5, where the deviation from 1 is scaled with W/R. Characterised for 90°; other angles get the same factors per unit length (note). Data `docs/data/curve_em_sheet.json`, regenerate with `tools/curve_sweep.py --emit`. |
| R, L, C | footprint model §6.5: pad MLIN – [component ∥ MGAP π-network of the pads] – pad MLIN |
| MTAPER | same in both sets: cascade of uniform MLIN sections |
| MRSTUB | same in both sets. **EM-characterised fringing (M16d):** March radial line (open at the rim, impedance at the feed edge) in the substrate's Er, with fringing as extra copper: a strip dw along both straight sides and dr at the rim. The width at radius r, φr + 2dw, is that of the same sector at r + 2dw/φ, so the Bessel closed form holds with all radii moved by 2dw/φ. dw (0.73–1.38 H) and dr (−0.56…+0.73 H) from an openEMS table (`gem.circuit.stub_table`): Wi/H 0.5/1.5 × L/H 3/7/16 × Angle 30/60/120° × Er 2.2/4.4/10 (54 cases; lossless, sheet metal, H 1.6 mm, mesh 2×, feed removed with a separately simulated matched line), linear in ln(Wi/H) and ln Er, monotone cubic in ln(L/H) and angle; clamped outside (note; L/H up to 24 checked). Copper thickness widens the sides as in a line; parallel-plate conductor loss + dielectric loss. Without the table: the plain March model of qucsator (fringing at the rim only). Data `docs/data/stub_em.json`, regenerate with `tools/stub_sweep.py` |

Gap model accuracy (M6, table redone in M7 after the port fix §8.4): KJK Cs
is up to 39 % *below* converged openEMS over the table (median −20 %;
closest near S/H≈0.2–0.4, worst for wide lines and for S/H→0.05 or 1). The
port fix lowered the narrow-line/low-Er entries by up to 45 % (their ≈150 Ω
feeds were mis-referenced), entries near 50 Ω moved < 2 %. The table
reproduces 10 independent off-grid EM points within −1.5…+2.9 % (rms 1.3 %);
KJK misses them by −2…−28 %. The shunt part could not be extracted better
than ±10 fF (it is a small part of S11≈−1 and follows the ripple of the
measured port-line impedance), so KJK C1/C2 are kept. After the port fix the
extraction puts it mostly 1.3–2× *above* KJK (34 vs 20 fF at the V7
geometry) but with outliers near zero; before the fix it seemed to say the
opposite — the extraction is not trustworthy either way (§13 Q4).

Curve model accuracy (M7): the curve behaves as a lower-impedance,
electrically shorter line — current crowds to the inner edge. At W/H=1.9:
zc 0.87/0.95/0.98 and kθ 0.87/0.96/0.99 for R/W 1/2/5. Very small curves
(W/H 0.5, R/W 1, i.e. R = H/2) approach a corner: zc 0.64, kθ 0.58. The
dependence on Er is weak: across 2.2–10, zc changes by ≤ 0.09 (narrow,
tight curves; typically 0.01) and kθ by ≤ 0.02. The equivalent line
reproduces the EM 2-port within −36…−51 dB vector error (about the EM floor
of a straight line, §8.4) and < 0.5° phase.
Convergence (3× mesh on three cases): the 1×/2× and 2×/3× Richardson
estimates agree within 0.5 % for W/H ≥ 1.9 (2×→3× change ≈ ⅓ of 1×→2×,
i.e. first order); for W/H 0.5, R/W 1 they differ by 4 % (kθ 0.575 vs
0.550) — that corner of the table is uncertain to about ±4 %. Data
`docs/data/curve_em_conv.json`.

Via model (M13): `tools/via_sweep.py` simulates P1 – MLIN(W, 10H) – MVIA
(lossless, sheet, ViaCells 4, mesh refine 2; H = 1.6 mm, Er 4.4) and reads
the via at the pad centre. A shorted line is a hard 1-port measurement: the
excited port sees a full standing wave, its own line measurement is biased
(β 0.3–0.4 %, which is 4–5 % in L) and fails where a voltage null reaches the
probes, and de-embedding with a constant line impedance leaves a ±10 %
ripple on high-impedance lines. The tool therefore takes the port's raw
v, i at its measurement plane, forms Γ with Z(f) and de-embeds with β(f) of a
separately simulated matched line (passive port, same mesh rules). Result:
L(f) flat within ±2 % over 0.4–2.4 GHz; refine 2 → 3 changes L by ≤ 2 %
(checked at W/H 2 / D/H 0.125 and W/H 1 / D/H 0.25). W/H 0.5 with D/H 0.5
(drill as wide as the line, pad twice as wide) cannot be extracted (the pad
swallows the reference plane); its table entry is the mean of its
neighbours. Goldfarb–Pucel is low by 10 % (narrow lines) to 95 % (W/H 4,
D/H 0.5); for a 50 Ω line on 1.6 mm FR4 with a 0.6 mm drill, 498 vs 362 pH.

Tests (no qucsator available): open-end ΔL vs the Hammerstad–Jensen ΔL fit
(within 8 %), open end ≡ line extension ΔL, gap → two open ends for large S,
step W1=W2 → thru and mirror symmetry, corner C/L hand calculation, lossless
tee/cross cores unitary and → ideal node at DC, coupled dispersion → static
at f→0 and → single line for S→∞, single-line dispersion port vs scikit-rf.
Agreement with openEMS: §11.

**"ideal" (M3)** — first step, kept for comparison and for designing
from line lengths only:

| Element | Model |
|---|---|
| MLIN, MCURVE | scikit-rf `MLine`: Hammerstad–Jensen Z0/εeff, Kirschning–Jansen dispersion, conductor + dielectric loss, frequency-invariant Er/TanD, no roughness. MCURVE = MLIN of length R·\|θ\| |
| MBEND | MLIN along the corner centreline (pin-1 plane → corner → pin-2 plane; = W for 90°); mitre ignored |
| MTEE, MCROSS | ideal node + MLIN arms from each reference plane to the junction centre (lengths from the §6.3 junction rectangle) |
| MSTEP | ideal thru (step appears through the adjacent line impedances) |
| MOPEN, MGAP | ideal open (no end-effect, no gap coupling) |
| MVIA | Goldfarb–Pucel inductance to ground (no EM factor) |
| MCLIN | Kirschning–Jansen static even/odd Z0 and εeff (Hammerstad–Jensen εeff), no dispersion; conductor loss of an isolated line of width W for both modes, dielectric loss per mode |
| MCLINn | §9.2, static (no dispersion) |
| TLIN, SnP | ideal line, interpolated Touchstone |
| R, L, C | with footprint: pad MLIN – [component ∥ ideal open gap] – pad MLIN; Pkg=none: ideal series element |

Verified by tests: Hammerstad–Jensen vs scikit-rf; Kirschning–Jansen coupled
lines vs an independent 2-D finite-difference field solver (Z within 2 %,
εeff within 1 %); exact TEM coupled-line case; port ordering/impedances.

### 9.2 Multi-conductor coupled lines (MCLINn, M12; `gem.circuit.mtl`)
- **Static:** per-unit-length capacitance matrices C (substrate) and C0
  (air) of N zero-thickness strips on a grounded slab by the method of
  moments: 24 cosine-graded pulse segments per strip, point matching, and
  the exact image series of a line charge on the air/dielectric interface,
  φ(x) = 1/(2πε0(1+εr)) Σ K^n ln((x²+(2(n+1)h)²)/(x²+(2nh)²)), K=(1−εr)/(1+εr),
  whose segment integrals are closed-form. L = μ0ε0·C0⁻¹. Cached per geometry.
- **Line:** modal solution of Z'Y' (ABCD of the N-conductor line, converted to
  S without inverting Y or Z, so lossless λ/2 sections are regular).
- **Dispersion** ("hammerstad"): mode m keeps its static voltage pattern; its
  εeff(f) and Z(f)/Z(0) follow the Kirschning–Jansen single-line laws of the
  single strip that has the mode's static εeff (an even-like mode disperses
  like a wide strip, an odd-like one like a narrow strip). MSUBW: MoM at the
  sweep-centre Er, Er(f) applied as the single line's εeff ratio.
- **Loss:** conductor R per line from an isolated line of the same width
  (proximity effect neglected); dielectric G' = ω·tanδ·εr/(εr−1)·(C − C0),
  exact for each mode's filling factor.
- **Accuracy (tests):** one strip vs Hammerstad–Jensen Z0 within 0.15 % and
  εeff within 0.2 %; a pair vs Kirschning–Jansen Z0e/Z0o within 1.2 % and
  εeff within 0.6 % (KJ's own accuracy ~1 %); N=1 vs MLIN phase < 0.1° to
  6 GHz; N=2 vs MCLIN at 2 GHz: through phase 0.2°, coupling 0.15 dB, far end
  0.6 dB; per-mode dispersion vs KJ's coupled-line laws: εeff within 0.01,
  Z0e 0.3 %, Z0o 0.5 % at 2 GHz on 1.6 mm FR4; lossless networks unitary to
  1e-12. Against EM: the M11 hairpin (V14, two-line sections: bandwidth +55 %)
  as one 8-line block gives 132 vs 125 MHz (+5.8 %); its remaining +4 %
  centre error is the square-bend model (D22).
- Run time: 8 strips ≈ 15 ms MoM; 24 strips ≈ 0.5 ms per frequency point.

- **Future EM–circuit co-simulation** (not v1): an EM run may contain
  *internal ports* at lumped-component pads; the EM result becomes an N-port
  `SNP`-like block inside the circuit, and lumped/active models attach to it.
  The Design model already allows this (an EM region = subset of elements).

### 9.3 2D cross-section solver (M19, D31; `gem.circuit.cross2d`)
Quasi-static: finite differences of ∇·(ε∇φ) = 0 on a non-uniform grid over the cross-section of N
strips in the stackup. Strips W × T centred on their layer, planes as equipotential bands; the box
ends at the ground planes enclosing all strips (no field beyond) or, where open, 25 × the structure
away; lateral 12 × the plane spacing. Cells grow linearly from d0 = (smallest feature)/320 at strip
edges and copper faces. Charges by the discrete Gauss law at the conductor nodes; C with complex
ε′(1 − j tanδ) (G = −ω Im C), C0 in air; L = μ0ε0 C0⁻¹. Conductor loss: Wheeler's incremental
inductance rule on the same solver (all conductor surfaces, strips and plane faces, receding by
δ = min(W, H, T)/40; stable within 0.3 % for δ = T/80…T/20). Lines: modal MTL (§9.2 `mtl_abcd`),
quasi-static (no dispersion: exact for TEM stripline). Results cached per geometry; 0.3–3 s each.

Checks (tests, T = 0 unless noted):
| Case | Reference | Solver |
|---|---|---|
| centred stripline W/b 0.1 / 0.3 / 0.5 / 1 / 3, Er 4.4 | Cohn exact | −0.22 / −0.23 / −0.24 / −0.18 / −0.12 % |
| edge-coupled stripline (W 0.4, S 0.1 / 0.4; W 0.2, S 1.0 mm, b 1 mm) Z0e / Z0o | Cohn exact | within 0.27 % |
| microstrip W/H 1.89 / 0.62 / 2.5 | Hammerstad–Jensen | Z0 −0.15 / −0.26 / −0.16 %, εeff within 0.06 % |
| stripline conductor loss, T 35 µm, 1 / 3 GHz | Pozar (Wheeler) | +3 % |
| microstrip conductor loss, 50 Ω on 1.6 mm, T 35 µm | skrf MLine (Hammerstad–Jensen, Ki with the dielectric Z0) | 0.287 vs 0.355 dB/m at 1 GHz (−19 %); the same formula with the air-line impedance gives 0.30. The microstrip models stay as they are; the solver is first-principles |

Width synthesis `width_for`: bracketing on a coarse grid, secant on the normal one (Z0 within 0.01 %).
With copper thickness the edge cell is min feature/80 instead of /320 (no edge singularity; within 0.11 %
of refine 2 for CPWG, stripline and microstrip with T = 35 µm; M20, 4× fewer edge refinements).

### 9.4 TX line calculator (M20b, `gem.synth.txcalc`, `gem txline`, GUI Tools > TX line calculator)
Width ↔ impedance and electrical ↔ physical length for microstrip (MSUB/MSUBW, or L1 of a STACKUP as
its microstrip equivalent: Hammerstad–Jensen + Kirschning–Jansen dispersion, as MLIN), stripline (any
signal layer of a STACKUP: 2D solver) and CPWG (2D solver with the side grounds; solve W for a given S
or S for a given W). Output: Z0 (complex, lossy), εeff, λg, β [deg/mm], delay [ps/mm], loss [dB/mm];
θ → L and L → θ (phase shift, loss) at f. Synthesis uses the lossless quasi-static Z0 (2D kinds)
or the full model (microstrip) and brentq on log W (2D kinds: bracket on a coarse grid, secant on the
normal one). The window draws the cross-section. Checks (tests): microstrip width = `mstrip.width`
(GEM's MLIN), stripline width reproduces Cohn's exact Z0 within 0.4 %, CPWG slot synthesis 50 Ω on
1.5 mm / FR4 → S 0.3136 mm (34 s with a cold solver cache, instant afterwards).

### 9.5 EM-characterised stripline and CPWG discontinuities (M19b, D34, D37; `gem.circuit.disc`)
`tools/disc_sweep.py` simulates every discontinuity between feeds of its own lines (lossless, T = 0,
Er 4.4, all ports excited), removes the feeds with the propagation constant of a straight line on the
same mesh rules, and fits a small equivalent circuit at the element's pins:

| Discontinuity | Fitted parameters |
|---|---|
| open, short | line extension d |
| gap | extension d at both sides, series Cs |
| step | reference-plane shifts d1, d2 around an ideal impedance step |
| bend | T network: series-inductance length dl, shunt-capacitance length dc |
| curve | length relative to the centreline, impedance ratio kz |
| tee, cross | arm length per pin; at the node a shunt C and a mutual inductance M ≥ 0 between adjacent arms (the current turning the corner takes a shorter path than the one going straight) |

- Lengths are normalised to the plane spacing b (stripline, b = 2 mm, fit band 2.5–8 GHz) or the substrate
  height H (CPWG, H = 1 mm, 1.5–5 GHz); Cs to ε0·εr·scale. Axes: stripline W/b 0.1–1, gap/b 0.05–0.4, miter
  0–0.6, R/W 1–3; CPWG W/H 0.4–2, S/H 0.15–0.6, gap/H 0.15–0.6, R/(W+2S) 1–2.
- Raw data `docs/data/{sl,cpw}_em.json`, tables `gem/circuit/{sl,cpw}_table.py` (`--emit`; a kind with
  missing cases is left out). `disc.lookup` interpolates multilinearly (log axes) and clamps outside the table with
  a note. Elements without a table keep the estimates of §6.7 / §6.8 and say so.
- Tee and cross with arm lengths alone left errors up to 0.14 (W/b = 1); C and M bring them to 0.05 / 0.012.
  M ≥ 0 selects one of two equivalent solutions, so that interpolation is meaningful.
- **Stripline check** (elements in full test structures, max |ΔS| up to 4 GHz with b = 2 mm, table ← estimate):

  | | cases of the table (worst) | between its points |
  |---|---|---|
  | open | 0.020 ← 0.055 | W/b 0.7: 0.012 ← 0.019 |
  | gap | 0.027 ← 0.422 | 0.35, gap 0.14: 0.019 ← 0.210 |
  | step | 0.009 ← 0.036 | 0.18/0.7: 0.013 ← 0.017 |
  | bend | 0.043 ← 0.138 | 0.7, miter 0.15: 0.014 ← 0.094 |
  | curve | 0.007 ← 0.051 | 0.35, R/W 2.2: 0.017 ← 0.017 (to 8 GHz 0.020 ← 0.055) |
  | tee | 0.015 ← 0.197 | 0.35/0.35/0.7: 0.015 ← 0.104; 0.18/0.7/0.35: 0.018 ← 0.092 |
  | cross | 0.014 ← 0.166 | 0.35/0.7: 0.006 ← 0.095 |

- **CPWG check** (same method, H = 1 mm, max |ΔS| up to 4 GHz, table ← estimate, median over the cases of the table):
  open 0.027 ← 0.028, short 0.019 ← 0.032, gap 0.012 ← 0.068, step 0.017 ← 0.055, curve 0.017 ← 0.053,
  tee 0.019 ← 0.060. For open ends the table improves on the estimate only at
  W/H / S/H = 1.0/0.6, 2.0/0.3 and 2.0/0.6; in the other six cases both are within 0.03. The worst one-ports (open 1.0/0.3 0.157, short 2.0/0.6 0.127) are not the fit but glitches
  of the excited port's own line measurement at a standing-wave null. V32 and V33: §6.8.

  Between the table points (max |ΔS| up to 4 GHz, table ← estimate; W/H, S/H): curve 0.7/0.4, R/(W+2S) 1.4 0.015 ← 0.050;
  step 0.7–1.5/0.2 0.018 ← 0.045; tee 0.7/0.4 0.024 ← 0.048; gap 0.7/0.2, gap/H 0.2 0.019 ← 0.020, the same at Er 10
  0.020 ← 0.028; short 0.7/0.4 0.016 ← 0.020; open 0.7/0.2 0.022 ← 0.019.

  **CPWG mesh check** (all cells / 1.4): open 1.0/0.6 d 0.350 → 0.344 H; step 0.4–1.0/0.6 d1 0.744 → 0.726 H, d2 −0.055 →
  −0.052 H; curve 1.0/0.6, R/(W+2S) 1: length 3.766 → 3.746 H, i.e. 9.0 → 8.4 % over the centreline (3.456 H), about 7 %
  extrapolated linearly in the cell size. The excess length of the curves is mostly not a mesh effect; the table
  values carry an uncertainty of about 2 % of the curve length from the mesh.

  V30 (asymmetric stripline, corrected mesh): notch 3.028 GHz, EM 3.038 GHz (−0.3 %; estimates 2.930 GHz, −3.6 %).
- Limits: symmetric stripline only (an asymmetric one uses its plane spacing); tables hold for Er 4.4 (CPWG gap Cs
  scaled with (εr + 1)/2); CPWTEE for equal strip widths, CPWSTEP for S1 = S2
  (its table lengths are what remains beyond the ground pull-back, D40).

## 10. Outputs

```
<name>.gem/
  design.gem.json      resolved Design model
  check.txt            netlist summary + warnings
  layout.svg / .png    preview (§7.1): refdes, pin markers, port planes
  layout.gds           (optional)
  kicad/               <lib>.pretty/<name>.kicad_mod, <lib>.kicad_sym, <name>_parts.csv (§7.2)
  mesh_xy.png          mesh overlay on layout (visual review)
  circuit.sNp
  em.sNp               + em/ run directories, em_log.txt (cells, timesteps, convergence)
  plots/  s_params.png (|S| dB + phase [+ group delay]), smith.png; circuit and EM overlaid
          when both run; substrate.png (Er(f), TanD(f) of MSUBW substrates)
```
`--out DIR` writes the same tree elsewhere.

**Trace colours** (user 2026-12-25): every S_ij has one fixed colour in all plots (GUI, PNG files, coupler
wizard), independent of which traces are shown: **S11 blue, S21 orange**, S31 green, S41 red, S22 purple, S12 gold
(`gem.trace_colors.trace_color`; same hues for the light PNG and the dark GUI background). Circuit and EM differ by
line style only; a measured file can have a colour of its own (§10.1). All traces are distinct up to 4 ports, the default traces (S_i1, S22) up to 18. The filter wizard
compares models of the same trace, so there the colour stands for the model and |S11| is dotted.

**Reference impedances in Touchstone files** (corrected with M26): the S-values refer to the PORT Z of each port. Touchstone v1 has one
reference value, so files of a design with unequal PORT Z carry the impedances of all ports as comments at every frequency (HFSS style, read
by scikit-rf) and R is that of port 1. Before, the mean of the port impedances was written without the S-values being converted to it.

### 10.1 Measured data (M26, `gem.overlay`)
Touchstone files shown with the circuit and EM curves: GUI page Display > Measured data, CLI `gem sim --measured FILE[@PORTS]`. Several files
can be loaded, each with its line style; the trace colours stay (§10) unless the user chooses a colour for the file in the GUI (user 2027-01-02):
then all its traces have that colour and the line style tells the S-parameters apart. `PORTS` / "port order" lists the ports of the file in the order of the
GEM ports (`2,1`; ports left out stay terminated with the reference of the file). The data are converted to the PORT impedances of the simulation. The file
keeps its own frequency points; plots show the simulated range. Markers read measured curves like the others. Largest |ΔS11| and |ΔS21|
to circuit and EM over the common frequencies are shown. The GUI remembers the files, port orders and colours per schematic (`gui.json`). GEM does not
de-embed: the calibration planes of the measurement must be at the PORTs, or the fixture must be drawn in the schematic.

## 11. Validation (reference cases ≤ 3 GHz; V1–V3, V6, V7, V13 to 6 GHz since M8)

Substrate for all unless noted: FR4, Er=4.4, H=1.6 mm, T=35 µm, TanD=0.02
(V1, V2, V3a/b, V6, V7: `MSUBW` with these values at 1 GHz, swept to 6 GHz; V13: `MSUBW`, H=0.8 mm).
Example KiCad projects live in `examples/`, generated by `tools/gen_examples.py`
(50 Ω: W=3.02 mm, 35.4 Ω: W=5.19 mm from Hammerstad–Jensen/Kirschning–Jansen;
V4/V5 dimensions are starting points to be tuned in M5).

| ID | Structure | Pass criterion |
|---|---|---|
| V1 | 50 Ω MLIN (W=3.02 mm, L=50 mm) | EM Z0 within 2 % of Hammerstad; εeff within 2 % |
| V2 | λ/4 open stub via MTEE, f0=1 GHz | Notch frequency circuit vs EM within 2 % |
| V3 | Square vs mitred 90° MBEND in a line | EM \|S11\| of mitred < square across band |
| V4 | 3-section MCLIN edge-coupled BPF, ~2 GHz | Centre freq within 2 %, passband \|S21\| within 0.5 dB, circuit vs EM |
| V5 | Branch-line coupler 1.5 GHz (MTEE ×4, MBEND) | Loop closes; coupling within 0.5 dB at f0 |
| V6 | MLIN shorted by MVIA (λ/4 at 1 GHz) | Resonance within 3 % circuit vs EM |
| V7 | MGAP S=0.3 mm between 50 Ω lines | \|S21\| circuit vs EM within 1 dB |
| V8 | MCROSS with open stubs 20/30 mm | Notch frequencies circuit vs EM within 2 % |
| V9 | MRSTUB on a tee | Notch frequency circuit vs EM within 2 % |
| V10 | MTAPER pair 3.02 → 1 → 3.02 mm | S11 peak frequency within 2 % |
| V11 | 90° MCURVE R/W≈2 | S11 within 2 dB of converged EM (after the M7 correction) |
| V12 | Wilkinson 1 GHz, 0603 100 Ω resistor (lumped in EM) | Isolation minimum within 3 %, \|S21\|,\|S31\| within 0.3 dB |
| V13 | Stepped-impedance LPF (Chebyshev 0.1 dB, N=5, fc 2.5 GHz), 20/100 Ω, 0.8 mm FR4 `MSUBW`, to 6 GHz | −3 dB cutoff within 2 %, stopband \|S21\| within 2 dB |
| V14 | Hairpin BPF from the filter wizard (Chebyshev 0.1 dB, N=4, 1.9–2.1 GHz, tapped, Ga=Wr), FR4 `MSUBW`, to 4 GHz. M11: two-line sections, square U-turns, Zr=50 Ω; **M12: one 8-line block, curved U-turns, Zr=55 Ω (auto)** | Passband edges (−3 dB rel. to peak) circuit vs EM within 2 % |
| V15 | Open-stub LPF from the wizard (Chebyshev 0.1 dB, N=5, fc 1.5 GHz, Zh 120 Ω, Zs 30 Ω), FR4 `MSUBW`, to 4.5 GHz | −3 dB cutoff circuit vs EM within 2 % |
| V16 | Edge-coupled BPF from the wizard (Chebyshev 0.1 dB, N=3, 1.9–2.1 GHz), FR4 `MSUBW`, to 4 GHz | Centre within 2 %, −3 dB bandwidth within 10 % |
| V17 | Interdigital BPF from the wizard (M12, redesigned M13 with the via model; Chebyshev 0.1 dB, N=5, 1.9–2.1 GHz, tapped, Zr=50 Ω, vias D=0.6 mm / pad 3.04 mm), FR4 `MSUBW`, to 4 GHz | Passband edges circuit vs EM within 2 % |
| V23 | Inset-fed patch from the antenna wizard, 2.4 GHz, FR4 `MSUB` 1.6 mm, ground λ0/4 beyond the patch, edge port (M18) | Closed form: EM resonance within 2 % of f0; after EM tuning within 0.5 % and \|S11(f0)\| < −15 dB; far field reported (§16.6) |
| V24 | Printed dipole from the antenna wizard, 2.4 GHz, FR4 `MSUB` 1.6 mm, W 2 mm, gap 1 mm, gap port (M18) | Closed form: EM resonance within 2 %; after tuning within 0.5 % |
| V26 | 50 Ω SLIN on L3 of a 6-layer FR4 stack (0.2/0.5/0.2/0.5/0.2 mm, L2 and L5 ground), 30 mm (M19) | EM port-line Z0 within 2 % and εeff within 1 % of the 2D solver; S21 phase within 2° |
| V27 | 10 dB edge-coupled stripline coupler on L3, 2 GHz (SCLIN solved with the 2D solver) | coupling and isolation circuit vs EM within 0.5 dB / 3 dB |
| V28 | 6 dB offset-broadside coupler L3 over L4 (SXCLIN, coupling between layers), 2 GHz (3 dB is not reachable at 50 Ω in this stack: fully overlapping strips give −5.6 dB) | coupling within 0.5 dB, centre within 2 % circuit vs EM |
| V29 | L1 microstrip → SVIA → L3 stripline → SVIA → L6, through vias 0.3/0.6/1.0 mm | match and via-stub behaviour circuit vs EM (via model is an estimate) |
| V30 | Stripline open-stub notch 3 GHz on L3 (STEE + SOPEN) | notch frequency circuit vs EM (planar-waveguide estimates; EM tables, D34) |
| V25 | Strip dipole in free space (Er = 1, H = 0.5 mm, PEC, W = 1 mm), 3 GHz, gap port 73 Ω (M18) | Textbook half-wave dipole: resonance 0.46–0.48 λ, Dmax 2.15 ± 0.2 dBi, HPBW 78 ± 3°, efficiency 100 ± 3 % |

Circuit models are additionally unit-tested against published values /
qucsator where available.

**Results (M5, 2026-11-27; all EM rerun 2026-11-28 after the M7 port fix)** — openEMS at default settings (PML8, MeshRes 20,
−40 dB) vs circuit, `tools/validate_models.py`. Frequencies are the |S|
extremum with parabolic refinement; 300-point sweep.

| ID | Quantity | ideal | hammerstad | EM | Verdict |
|---|---|---|---|---|---|
| V1 | Port line Z0 / εeff (EM) | — | — | 50.4 Ω / 3.36 | pass (HJ 50.4 Ω / 3.32) |
| V2 | notch | 1.003 GHz (−2.9 %) | 1.039 GHz (+0.6 %) | 1.033 GHz | pass |
| V3a | \|S11\| square @1.5 / 3 GHz | −61 / −57 dB | −23.5 / −17.9 dB | −23.8 / −17.9 dB (3× mesh; 1×: −24.1 / −17.0) | pass |
| V3b | \|S11\| mitred M=0.57 @1.5 / 3 GHz | −61 / −57 dB | −34.1 / −28.4 dB | −38.1 / −35.9 dB (M6, 3× mesh, converged) | mitred < square in EM; Gupta mitred fit (M≈0.5) reflects ~7 dB more than EM at this low level (\|Γ\| 0.038 vs 0.016) |
| V3 | S21 phase @3 GHz, square / mitred | −350.7° | −340.5° / −340.1° | −345.1° / −344.1° (3× mesh) | bend L–C–L model has no length: ~4° short at 3 GHz |
| V4 | centre / −3 dB BW / IL | 1.985 GHz (+4.7 %) / 350 MHz / 3.0 dB | 1.920 GHz (+1.3 %) / 340 MHz / 2.9 dB | 1.895 GHz / 370 MHz / 2.2 dB | centre pass; IL differs (EM dielectric loss exact at 1.5 GHz only, §13 Q3) |
| V5 | isolation minimum | 1.498 GHz (−7.1 %) | 1.629 GHz (+1.0 %) | 1.612 GHz | pass |
| V6 | passband peak / 2f0 notch | 0.938 (−5.6 %) / 1.953 GHz (−3.7 %) | 0.991 (−0.4 %) / 2.050 GHz (+1.1 %) | 0.994 / 2.028 GHz | pass |
| V7 | \|S21\| @1 / 3 GHz | open | KJK (M5): −24.8 / −15.6 dB; EM table (M6): −23.46 / −14.32 dB | M6 mesh: −23.71 / −14.59 dB (GapCells 4), −23.85 dB converged (sheet) | M5: 1.0 dB low (Cs 12 % low). M6: within 0.12 dB of converged EM + thickness term (circuit includes 35 µm copper, default EM is sheet: +0.27 dB). M7 (table redone after the port fix): −23.65 / −14.50 dB vs EM 1× −23.67 / −14.76 dB, i.e. 0.2 dB above converged sheet EM = the thickness term |
| V8 | notches | 1.303 (−3.2 %) / 1.907 GHz (−6.5 %) | 1.347 (0.0 %) / 2.030 GHz (−0.4 %) | 1.347 / 2.039 GHz | pass |
| V9 | radial-stub notch (M6) | 1.944 GHz (−9.1 %, ideal tee) | 2.131 GHz (−0.4 %) | 2.140 GHz | pass for the notch frequency (plain March model; admittance off resonance too small, M16d below); notch depth −28 vs −33.5 dB (EM dielectric loss, §13 Q3) |
| V10 | taper pair: S11 peak / max, S21 phase @3 GHz (M6) | — | 1.187 GHz / −7.0 dB / −451.6° | 1.188 GHz / −7.1 dB / −460.0° | pass on S11; phase 1.9 % short (0.5 % from sheet vs 35 µm copper, 1.4 % unexplained: narrow-line εeff or taper staircase) |
| V12 | Wilkinson (M7): isolation min / S11 @1 GHz / S21 @1 GHz | 0.952 GHz / −28.5 dB / −3.32 dB | 1.001 GHz / −22.6 dB / −3.28 dB | 0.979 GHz / −22.8 dB / −3.40 dB | pass (+2.3 %; arms are 1.57 mm lines, cf. V10 narrow-line phase bias); S21 = S31 and phase balance exact in EM (symmetric layout). S11 is flat (−21…−29 dB over 0.9–1.1 GHz, two shallow minima), so its minimum is not a stable metric; 13 min for 3 excitations, 0.39 Mcells |
| V12 (M22) | as above, corrected mesh (§8.3), chip body in the circuit model (§6.5): isolation min | — | 1.011 GHz | 0.976 GHz | **not met** (+3.6 %, criterion 3 %): the body was missing before and hid part of the arm-length error |
| V12 (M19b) | repeated on the mesh with the edge-cell fix (§8.3): isolation min; S11 / S21 @1 GHz | — | 1.011 GHz; −23.0 / −3.28 dB | 0.985 GHz; −26.2 / −3.38 dB | pass (+2.6 %, criterion 3 %); replaces the M22 row, whose mesh had wrong edge cells. S11 was first given as −18.1 dB: that was a one-point error of the port evaluation at 1 GHz (isolated port, §8.4), not of the design; corrected from the saved probe data |
| V11 | 90° MCURVE R=6 mm (R/W≈2) S11 @1.5 / 3 GHz, S21 phase | ideal: −52.7 / −46.7 dB, −393.1° | M7 curve model: −31.3 / −26.9 dB, −390.7° | −29.9 / −29.0 dB, −393.4° (3× mesh; 1×: −29.2 / −27.8 dB) | S11 within 1.4 dB at 1.5 GHz, 2.1 dB at 3 GHz (outside the 0.5–2.5 GHz fit band): pass in band. Phase: the curve itself is 4 % shorter than its centreline in EM (3× mesh: kθ 0.974, extrapolated 0.961); the straight feeds are 0.5 % longer in EM than in the circuit (V1), which leaves the curve model ≈1° from EM at 3 GHz — the ideal model's 0.3° match was two errors cancelling |

Mesh note (M6): staircased diagonal/curved edges converge slowly — at the
default mesh the mitred bend's S11 is −30.5 dB at 3 GHz vs −35.9 dB converged
(the square corner and the curve are within 1–2.5 dB). Low-level reflections
of mitred/curved geometry need a refined mesh.

Notes: the ideal set is consistently 3–7 % off wherever there are tees,
crosses or open ends; the hammerstad set brings all resonances within 1.3 %.
V5 is mesh-converged (1×/2×/4×: isolation minimum stays at 1.610 GHz). V7
shows that a 2-cell gap biases EM coupling high by ~0.8 dB at the default
mesh, so V4 (0.2 mm gaps) EM bandwidth is likely slightly wide as well. EM
|S| below ~0.3 GHz and stopband levels below ~−35 dB are numerical floors
(§8.5 pulse), not physics.

**Results M8 (2026-11-28): wideband FR4 (`MSUBW`), 10 MHz – 6 GHz.** The
tables above keep the 3 GHz numbers; the 6 GHz runs give (circuit hammerstad
vs EM, `tools/validate_models.py`):

| ID | Quantity | hammerstad | EM | Verdict |
|---|---|---|---|---|
| V1 | line loss @1 / 3 / 6 GHz | 0.167 / 0.490 / 0.987 dB | 0.167 / 0.507 / 1.142 dB | pass to 3 GHz; +0.16 dB (16 %) at 6 GHz: EM Debye material +6–8 %, filling factor ≈5 %, conductor 0.02 dB (§8.1) |
| V1 | S21 phase @3 / 6 GHz | −328.6° / −663.7° | −330.2° / −668.5° | 0.5–0.7 % (known EM line-phase bias, cf. V10) |
| V2 | notches | 1.039 / 3.101 / 5.112 GHz | 1.034 / 3.082 / 5.069 GHz | pass (+0.5 / +0.6 / +0.9 %); IL @2 / 4 GHz 0.55 / 1.10 dB vs 0.60 / 1.20 dB |
| V3a | square bend S11 @1.5 / 3 / 4.5 / 6 GHz | −23.7 / −17.8 / −14.9 / −12.0 dB | −25.7 / −18.0 / −14.8 / −11.5 dB | pass; phase @6 GHz −682.9° vs −700.3° (bend L–C–L has no length: error grows ∝ f) |
| V3b | mitred bend S11 @3 / 6 GHz | −27.9 / −20.8 dB | −36.0 / −27.4 dB | known: Gupta mitred fit too pessimistic (§11 M5/M6) |
| V6 | notches 2 / 4 GHz | 2.058 / 4.083 GHz | 2.034 / 4.039 GHz | pass (+1.2 / +1.1 %); passband \|S21\| @1 / 3 GHz −0.28 / −0.82 vs −0.31 / −0.87 dB |
| V7 | \|S21\| @1 / 3 / 6 GHz | −23.7 / −14.6 / −9.6 dB | −23.4 / −15.0 / −9.9 dB | pass (≤ 0.4 dB). Phase @1 GHz: EM −17° vs −23° — 1 GHz is near the 6 GHz pulse's lower edge and \|S21\| is −23 dB there; with a 3 GHz sweep EM gave −23.5°. Weak transmissions below ~0.2·f_stop need a sweep (pulse) that starts lower |
| V13 | −3 dB cutoff / \|S21\| @4 / 5 / 6 GHz | clamped steps: 2.87 GHz / −17.9 / −25.4 / −28.7 dB (unclamped Gupta: 2.51 GHz / −22.4 / −27.9 / −28.6 dB) | 2.77 GHz / −19.6 / −25.9 / −30.9 dB | cutoff +3.6 % (criterion 2 %: **not met**), stopband within 2.2 dB. Step width ratios 3.7 and 17 (5.55/0.32 mm) lie outside the Gupta fits (C 1.5–3.5, L ≤ 5); unclamped their L (0.50 nH per step) gave −9.4 %; Gupta C only 2.82 GHz; no step model 2.97 GHz. The clamp (user decision 2026-11-28) is interim; EM-characterised step table planned (§13 Q8). V13's lengths were tuned with the unclamped model, hence fc ≠ 2.5 GHz |

EM run times (6 GHz, default mesh, 2 excitations, 3-pole Debye): V1 21 s,
V2 87 s, V3 35 s, V6 123 s, V7 90 s, V13 15 min (0.32 mm lines on 0.8 mm).

**Results M11 (2026-11-29): filter wizard designs** (circuit hammerstad, lossy
FR4 `MSUBW`, vs EM at default settings; edges 3 dB below the peak |S21|):

| ID | Quantity | hammerstad | EM | Verdict |
|---|---|---|---|---|
| V16 | edges / centre / BW / peak \|S21\| | 1.861, 2.127 / 1.994 GHz / 265 MHz / −3.05 dB | 1.856, 2.108 / 1.982 GHz / 252 MHz / −3.26 dB | pass: edges +0.3 / +0.9 %, centre +0.6 %, BW +5 % |
| V15 | −3 dB cutoff / IL @1 GHz | 1.650 GHz / 0.36 dB | 1.560 GHz / 0.53 dB | **not met** (+5.8 %): the stub tees have width ratio W3/W1 = 6.55/0.37 mm = 18. Same filter with Zs = 50 Ω (ratio 8.3): 1.605 vs 1.595 GHz (+0.6 %, pass). The MTEE model fails at large width ratios (§13 Q10) |
| V14 | edges / centre / BW / peak \|S21\| | 1.897, 2.091 / 1.994 GHz / 194 MHz / −4.28 dB | 1.903, 2.028 / 1.966 GHz / 125 MHz / −6.82 dB | **not met**: centre +1.5 %, bandwidth 55 % wider than EM (EM = 0.64 × circuit); EM shows transmission zeros near 1.73 and 2.17 GHz that the model lacks. Ga = 6 mm (scratch run): circuit 173 MHz, EM 125 MHz (0.72 ×), centre +3.3 %. See §13 Q9 |

**Results M19b (2026-12-25): older examples repeated** on the mesh with the edge-cell fix (§8.3), with the port
evaluation of §8.4 and the present via and tee tables. These rows replace the EM figures of the same designs in the
other tables of this section (hammerstad vs EM, default mesh):

| ID | Quantity | hammerstad | EM before | EM now | Verdict |
|---|---|---|---|---|---|
| V2 | notches; IL @2 / 4 GHz | 1.041 / 3.108 / 5.123 GHz; 0.55 / 1.11 dB | 1.034 / 3.082 / 5.069 GHz; 0.60 / 1.20 dB | 1.034 / 3.082 / 5.069 GHz; 0.60 / 1.20 dB | **pass** (+0.6 / +0.8 / +1.1 %) |
| V4 | centre / −3 dB BW / IL | 1.920 GHz / 340 MHz / 2.88 dB | 1.915 GHz / 370 MHz / 2.03 dB | 1.915 GHz / 330 MHz / 2.32 dB | centre **pass** (+0.3 %); IL differs by 0.56 dB (criterion 0.5 dB, **just missed**; 0.84 dB before); rms \|ΔS\| 0.120 → 0.045 |
| V5 | isolation min / S11 min; S21 / S31 @1.5 GHz | 1.631 / 1.625 GHz; −4.13 / −3.41 dB | 1.619 / 1.611 GHz; −3.92 / −3.49 dB | 1.614 / 1.610 GHz; −3.93 / −3.48 dB | **pass** (+1.1 / +0.9 %; 0.2 dB) |
| V13 | −3 dB cutoff; \|S21\| @4 / 5 / 6 GHz | 2.87 GHz; −17.9 / −25.4 / −28.7 dB | 2.77 GHz; −19.6 / −25.9 / −30.9 dB | 2.71 GHz; −20.6 / −27.3 / −29.5 dB | **not met**: +5.9 % (+3.6 % before); stopband 2.7 dB off at 4 GHz, ≤ 1.9 dB at 5 and 6 GHz |
| V15 | −3 dB cutoff; IL @1 GHz | 1.59 GHz; 0.39 dB | 1.56 GHz; 0.53 dB | 1.50 GHz; 0.72 dB | **not met**: +6.0 % (+1.9 % before) |
| V17 | edges / centre / BW / peak \|S21\| | 1.879, 2.063 / 1.971 GHz / 184 MHz / −5.35 dB | 1.857, 2.059 / 1.958 GHz / 202 MHz / −5.68 dB | 1.863, 2.064 / 1.964 GHz / 201 MHz / −5.55 dB | **pass** (edges +0.9 / 0.0 %, centre +0.4 %); BW −8.6 % |

V21 is in §15.7. V13 and V15 are mesh-converged: refine 1 / 1.5 / 2 gives a cutoff of 2.711 / 2.709 / 2.709 GHz and
1.493 / 1.492 / 1.491 GHz (one port excited, symmetric 2-port, 50 Ω). So the old mesh was wrong for these two (narrow lines
beside wide ones, cell jumps of 6:1 and 13:1), and M16's agreement on V15 (+1.9 %) was partly two errors cancelling.
The remaining 6 % was on the circuit side: the junction models outside their range, MSTEP at width ratio 17
(§13 Q8) and MTEE at 18 (§13 Q10), confirmed and removed in M16b (below). Run times with
three runs side by side (4 threads each): V5 2.5 min, V2 5 min, V13 25 min, V21 31 min, V17 71 min, V15 73 min, V4 2 h.

**Results M16d (2026-12-26): EM-characterised radial stub** (§9.1, §13 Q15). 54 one-port cases, mesh 2×. Zero-thickness copper in
EM and circuit, S referenced to the measured port lines; "old" = plain March model without fringing.

Resonance of single stubs that are not table nodes, circuit minus EM (mesh 2×):

| Wi/H, L/H, angle, Er | table | old | remark |
|---|---|---|---|
| 0.625, 6.25, 60°, 4.4 (V9) | −0.2 % | −13.6 % | |
| 1.476, 24.24, 60°, 3.66 (V39) | −0.6 % | −10.3 % | L/H beyond the last node (16) |
| 1, 5, 45°, 3.66 | +0.7 % | −5.8 % | |
| 0.8, 10, 90°, 6.15 | +0.1 % | −12.1 % | |
| 0.3, 5, 75°, 3 | −0.3 % | −22.1 % | Wi/H clamped, note |
| 3, 8, 60°, 3.66 | +1.6 % | +0.1 % | Wi/H clamped, note; error in Γ 0.063 |

Error in Γ is at most 0.038 inside the range (old model 0.39–1.28 over all six).

Whole boards:

| Board | quantity | circuit, table | circuit, old | EM |
|---|---|---|---|---|
| V9 | notch | 2.149 GHz | 2.112 GHz | 2.137 (mesh 1×), 2.154 GHz (2×) |
| V9 | rms error of S11 / S21 vs EM 2× | 0.021 / 0.029 | 0.189 / 0.179 | |
| V39, first design (12.31 mm stub) | S21 nulls | 0.597, 3.231 GHz | 0.647, 3.110 GHz | 0.596, 3.193 GHz (1×) |
| V40, first design (12.31 mm stub) | S21 nulls | 0.600, 3.263 GHz | 0.650, 3.139 GHz | 0.598, 3.228 GHz (1×) |
| Radial-stub lowpass 1.5 GHz, N=5, sized with the table | −3 dB | 1.600 GHz | 1.509 GHz | 1.589 GHz (1×) |
| same | worst S11, 0.4–1.4 GHz | −14.3 dB | −13.2 dB | −15.0 dB |
| same | rms error of S11 / S21 | 0.055 / 0.057 | 0.878 / 0.364 | |

The lowpass was run at mesh 1× only (6.5 Mcells; 2× would need 34 Mcells). V9's old notch was right only because the stub and the tee/line errors cancelled.

**Results M16c (2026-12-26): EM-characterised bend table** (§9.1). V3a/V3b recomputed in EM on the corrected mesh (§8.3); the old
V3b reference (M8, above) was about 24° off in phase at 6 GHz and is withdrawn. Circuit phase of S21 minus EM (mesh 2×) at
3 GHz, zero-thickness copper in both: square +3.7° (Gupta) → +1.7° (table), mitred +0.2° → +1.5°; with the circuit's 35 µm
+4.8° → +2.8° and +1.2° → +2.5°. The mitred bend alone is thus further from EM than with Gupta, whose bend error cancelled part of
the line error: the table leaves the same error for both bends, about half of it the line's εeff (0.4 % low), and it grows to 7–10° at 6 GHz, beyond the
table's fit range. Complex error over 0.6–6 GHz (rms, zero thickness): V3a 0.080 → 0.056, V3b 0.030 → 0.041; V12 (to 3 GHz) 0.065 → 0.032. V14 has no MBEND.

**Results M16b (2026-12-25): EM-characterised step and extended tee tables** (§9.1). EM reruns only for V13 and V15 with
solid copper; the other EM figures are those above. −3 dB cutoff, default mesh:

| ID | copper in EM and circuit | circuit before | circuit now | EM | Verdict |
|---|---|---|---|---|---|
| V13 | 35 µm circuit, zero-thickness sheet in EM (the defaults) | 2.87 GHz (+5.9 %) | 2.770 GHz | 2.709 GHz | +2.2 %, criterion 2 % **just missed** |
| V13 | 35 µm in both (`Metal=thick`) | | 2.770 GHz | 2.765 GHz | **pass** (+0.2 %) |
| V13 | zero thickness in both | | 2.707 GHz | 2.709 GHz | **pass** (−0.1 %) |
| V15 | 35 µm circuit, sheet in EM (the defaults) | 1.59 GHz (+6.0 %) | 1.520 GHz | 1.493 GHz | **pass** (+1.8 %) |
| V15 | 35 µm in both (`Metal=thick`) | | 1.520 GHz | 1.513 GHz | **pass** (+0.5 %) |
| V15 | zero thickness in both | | 1.492 GHz | 1.493 GHz | **pass** (−0.1 %) |

So the last 2 % is the copper thickness that the default EM leaves out: narrow lines beside wide sections need `Metal=thick`
(run time about × 1.3–1.8) when 2 % matters. V13 stopband at 4 / 5 / 6 GHz with the default settings: circuit −19.3 / −26.3 / −28.9 dB, EM
−20.6 / −27.3 / −29.5 dB (≤ 1.3 dB).

rms \|ΔS\| circuit vs EM above 0.1 f_stop, circuit with zero-thickness copper as in EM, before → after both tables:

| V13 | V15 | V34 | V35 | V19 | V5 | V14 | V16 | V20 | V17 |
|---|---|---|---|---|---|---|---|---|---|
| 0.102 → 0.013 | 0.115 → 0.028 | 0.148 → 0.092 | 0.201 → 0.141 | 0.026 → 0.018 | 0.026 → 0.019 | 0.221 → 0.215 | 0.091 → 0.087 | 0.034 → 0.032 | **0.064 → 0.069** |

V2, V4, V6, V9, V12, V18, V21, V22 change by at most 0.0012. V17 got slightly worse (edges now 1.881 / 2.063 GHz, EM 1.863 / 2.064 GHz).
The examples were not synthesised again: the wizards use the new models, so a new run of `gen_examples.py` gives slightly
different dimensions than the EM-checked files.

**Results M12 (2026-11-29): coupled-resonator arrays** (same conditions):

| ID | Quantity | hammerstad | EM | Verdict |
|---|---|---|---|---|
| V14 (M12 design) | edges / centre / BW / peak \|S21\| | 1.885, 2.103 / 1.994 GHz / 217 MHz / −4.03 dB | 1.898, 2.112 / 2.005 GHz / 214 MHz / −4.36 dB | **pass**: edges −0.7 / −0.4 %, centre −0.5 %, BW +1.5 %; the transmission zero near 2.4 GHz and the spurious band at 3.3–3.8 GHz agree as well. EM passband 1.898–2.112 GHz for a 1.9–2.1 GHz design. 20 min, 2 excitations |
| V17 | edges / centre / BW / peak \|S21\| | 1.888, 2.075 / 1.982 GHz / 188 MHz / −5.36 dB | 1.832, 2.014 / 1.923 GHz / 182 MHz / −5.83 dB | **not met**: every resonator ≈ 3.1 % lower in EM (edges and BW scale together). The vias: V6 with V17's via (D 0.6, pad 3.02 mm) has its 2 GHz notch +1.2 % high in the circuit as with its own via (M8), i.e. ≈ 1.3° of extra phase at 2 GHz beyond the line bias — ≈ 2 % on a λ/4 resonator. Pads 1.2 mm: +2.7 % (pads beside the open ends: 0.4 %). See §13 Q12 |

**Results M13 (2026-11-29): EM-characterised via model** (circuit hammerstad
with the via table; EM with the via mesh rule, ViaCells 4):

| ID | Quantity | hammerstad (M12 → M13) | EM | Verdict |
|---|---|---|---|---|
| V6 | notches 2 / 4 GHz | 2.058 / 4.083 → **2.040 / 4.050 GHz** | 2.034 / 4.040 GHz | pass: +1.2 / +1.1 % → **+0.3 / +0.3 %** |
| V17 (M12 design) | centre / edges | +3.1 % → **+1.2 %** (1.946 GHz; edges +1.6 / +0.9 %) | 1.922 GHz (new mesh; old mesh 1.923) | the EM result barely moved: the error was the circuit's via |
| V17 (M13 design, regenerated) | edges / centre / BW / peak \|S21\| | 1.888, 2.076 / 1.982 GHz / 188 MHz / −5.37 dB | 1.857, 2.059 / 1.958 GHz / 202 MHz / −5.68 dB | **pass**: edges +1.7 / +0.8 %, centre +1.2 %, BW −6.9 %; EM passband 1.857–2.059 GHz for a 1.9–2.1 GHz design (lossy, −3 dB below the peak). 21 min |

The remaining +1.2 % on V17 is about the EM line-phase bias (≈0.5 %, V1/V10)
plus the via pads (V17 pads = line width, the table is for Pad = 2·D).

The M11 hairpin is kept as reference data (`docs/data/v14_m11_hairpin_em.s2p`,
schematic in commit d7ed6ef): as one 8-line block it gives 132 vs 125 MHz
(§9.2, test `test_old_v14_hairpin_bandwidth_against_em`).

EM stopband levels below about −40 dB are the end-criterion floor (−40 dB
energy): S21 ripples between −40 and −55 dB in all three runs, also near DC
for the bandpass filters. Stopband depth needs `--end-crit=-50` or lower.
EM run times (4–4.5 GHz, 2 excitations): V14 20 min (0.33 Mcells), V15 41 min
(0.57 Mcells, 0.37 mm lines), V16 33 min (0.65 Mcells).


| M | Content | Exit criterion |
|---|---|---|
| M0 | venv, openEMS build with Python bindings, verify kicad-cli netlist contents | openEMS Python MSL example runs; netlist shows MSUB/SP |
| M1 | Symbol library, value parser, netlist importer, Design model, `gem check` | `examples/V1..V6` import with correct params & nets |
| M2 | Element geometry + placer + SVG/PNG/GDS | V1–V6 layouts visually approved by the user |
| M3 | Circuit engine + element models | V1–V6 circuit S-params plotted; model unit tests pass |
| M4 | Mesher + openEMS builder + MSL ports + runner | V1 passes — **done**: port-line Z0 within 0.1 %, εeff within 1.5 % of Hammerstad–Jensen; S21 phase within 0.5 % |
| M5 | "hammerstad" discontinuity models, validation suite V1–V8, overlay plots | All pass or deviations explained — **done**: resonances within 1.3 % of EM; known deviations: gap Cs ≈ 10 % low, bend phase, EM dielectric loss |
| M6 | MTAPER, MRSTUB, 90° MCURVE example; gap-aware EM mesh; EM-fitted MGAP Cs; `Metal=thick` option | V9–V11 circuit vs EM; gap model within 0.3 dB of converged EM over the fitted range — **done**: off-grid Cs within 3.8 % (KJK −10…−41 %), V7 within 0.05 dB of thick-metal EM |
| M7 | Lumped R/L/C in layout and EM (pads + openEMS lumped element), mixed lumped/microstrip example (Wilkinson); EM port reference fix; EM-characterised MCURVE correction | Circuit vs EM for the mixed examples; MCURVE S11 within 2 dB of converged EM — **done**: V12 isolation +2.3 %, S21 within 0.12 dB; V11 S11 within 1.4 dB in the fit band (2.1 dB at 3 GHz); gap table redone after the port fix |
| M8 | Wideband dielectric (`MSUBW`, causal Debye fit, circuit + openEMS Debye material); run-option overrides and plot options (CLI + API for the GUI); simple examples and V13 to 6 GHz | Circuit vs EM to 6 GHz on wideband FR4; EM loss tracks the circuit over the band (was flat with the single-frequency conductivity) — **done** except V13: resonances/notches within 1.2 % to 6 GHz, line loss within 0.02 dB to 3 GHz (+16 % at 6 GHz, explained); V13 cutoff +3.6 % with the MSTEP fits clamped at their range ends (−9.4 % unclamped; §13 Q8) |
| M9 | KiCad footprint export of the generated layout | Generated footprint imports into pcbnew; copper matches the simulated layout — **done**: footprint + symbol + parts list; all examples load in pcbnew, 0 DRC violations with distinct nets per pad, copper area equal to the layout |
| M15 | Coupler wizard: Wilkinson (multi-section, unequal), branch-line, rat-race, coupled-line coupler (multi-section, compensation capacitors); 1-to-N trees and star; general element graphs (`Chains`) with net labels, ground and multi-port boards; loop closure against the placer; GUI window and `gem coupler` | Designs close in layout, load through kicad-cli unchanged, meet the split in the GEM model; EM reference cases V18–V22 (§15.7) — implemented; EM: branch-line, rat-race pass (≤ 2.5 %); compensated coupler directivity pass, band centre 24 % low (§13 Q14); Wilkinson 7 % low (§13 Q13) |
| M16 | EM-characterised MTEE reference-plane table; MCURVE W/H 1 node; both used by the circuit model and synthesis (§13 Q13 option a) | Component EM tests agree; V-case shifts reported — implemented: V15 +5.8 → +1.9 %, V12 +2.3 → +2.0 %, V17 +1.2 → +1.0 %, V14 −0.5 → −0.9 %, V2/V5/V6 0.1–0.3 % further; V18 circuit 2.08 → 2.03 GHz vs EM 1.88 (2×), remaining gap analysed (§15.7); wizard centring open (§13 Q13) |
| M16b | EM-characterised MSTEP table; MTEE table extended to W/H 0.2–6 (main lines to 24) with a mutual inductance; wizard limits raised (§13 Q8, Q10) | V13 and V15 cutoff within 2 % of EM — implemented: +0.2 / +0.5 % with 35 µm copper in both, +2.2 / +1.8 % against the default sheet-metal EM (§11) |
| M14 | Filter wizard limit-mask mode: mask parser (text, CLI `--mask`), type/edge analysis, design centring, ideal-model search over topology / approximation / ripple / order, GEM-model verification and ranking; mask plot with the candidate's curves; candidate list in the GUI | LP / HP / BP / BS masks give designs that meet the mask in the GEM lossy model where physically possible; reasons reported for the rest (tests, §14.8) |
| M13 | EM-characterised via model (table over W/H × D/H), via mesh refinement in EM (ViaCells + pad rule), engine passes attached line widths to element models; wizard stub/interdigital designs use the same via model | Via table converged (refine 2 → 3 ≤ 2 %); V6 notch circuit vs EM within 0.5 % (was 1.2 %); V17 interdigital within 1.5 % (was 3.1 %) |
| M12 | Multi-conductor coupled lines (MCLINn); hairpin rebuilt on one coupled block with curved U-turns; interdigital filter; coupled-resonator design (in-place extraction + final tuning, D20 amended) | MTL validated against HJ/KJ/MCLIN and the M11 hairpin's EM bandwidth; GEM model of hairpin / interdigital on the prototype (edges 0.5 %, in-band S11 < −11 dB); EM reference cases V14 (new) and V17 |
| M11 | Filter wizard: prototypes, distributed implementations with closed-form corrections, lumped / ideal / GEM-model response, schematic and layout preview, export to a GEM schematic; GUI window and `gem filter` | Generated schematics load and simulate unchanged; GEM circuit model within a few % of the ideal design; EM reference cases V14–V16 — implemented; EM: V16 pass, V15 +5.8 % (MTEE ratio 18, §13 Q10), V14 bandwidth 35 % narrow in EM (§13 Q9) |
| M10 | GUI (tkinter at first, Qt since D41): schematic path, simulation options (model set, EM settings, overrides), plotting options, run/progress, results view | All CLI functions reachable; uses `gem.options` — **first version done** (§4.5): child-process runner with log, progress and Stop; plots with 4 markers + delta; layout/mesh/schematic tabs; message boxes |
| M16c | EM-characterised MBEND table, square and mitred (§9.1, §13 Q11) | off-grid EM cases within 0.01 in S; V3a/b phase error equal for square and mitred bend |
| M16d | EM-characterised radial stub: fringing at the sides and the rim of MRSTUB from a table over Wi/H, L/H, angle, Er (§9.1, §13 Q15) | off-grid stubs and V9 within 1 % of EM in resonance — implemented: ≤ 0.7 % inside the table range, V9 −0.2 %, radial-stub lowpass cutoff +0.7 % (§11) |
| M17 | EM field results: optional field dumps (EMSETUP `Fields`, GUI check box, `--fields`), surface current and \|E\| planes normalised to 1 W available, PNGs and the GUI "3D results" tab (§8.7) | V1: current integral and E level vs the 1 W line values; examples render (V20 rat-race) — implemented: 0.2 A within 3.5 %, E within 2 % |
| M17b | Field animation: instantaneous fields Re{F·e^{jωt}} from the phasors, GUI View Instantaneous with phase slider and Play, optional GIFs (EMSETUP `Animate`, `--animate`, GUI check box with file-size warning) (§8.7) | V1: phase velocity of the field = S21 phase of the same run — implemented: ε_eff within 0.3 % (1 and 2 GHz) |
| M18 | Antennas, part 1: open-board EM (Ground board/none, bottom copper, edge and gap lumped ports, NF2FF far field with gain / efficiency / patterns, FD oversampling), `PATCH` and `DIPOLE` elements with closed-form models, Radiation tab, antenna wizard (closed form + EM tuning, GUI and `gem antenna`), B.Cu / gap pads in the footprint (§6.6, §8.8, §16) | V25 free-space dipole vs textbook; V23 patch and V24 printed dipole: closed form within 2 %, EM-tuned within 0.5 % — implemented, results §16.6 |
| M19 | Stackup and stripline: STACKUP symbol (+ KiCad board import), 2D cross-section solver, S* elements, coupling between layers (SXCLIN), layer-transition and ground vias, layer-aware placer / preview / footprint, stackup EM (solid copper, stripline ports, anti-pads), examples V26–V30 (§5.2, §6.7, §8.9, §9.3) | solver vs exact stripline; V26–V30 circuit vs EM |
| M19b | EM-characterised stripline discontinuity tables (open end, gap, step, bend, tee, cross; D34) | each table vs converged EM; V30 notch |
| M20 | Grounded CPW: CPWLIN/TAPER/CURVE/OPEN/SHORT/GAP/STEP/TEE with side grounds and via fences (D36), 2D-solver line models with grounded strips, discontinuity estimates (D37), CPW ports and fence posts in both EM models, thick copper automatically, footprint GND pads, examples V31–V33 (§6.8) | solver vs conformal mapping; V31–V33 circuit vs EM |
| M20b | TX line calculator: width ↔ Z0, θ ↔ L for microstrip, stripline, CPWG (CLI `gem txline`, GUI) (§9.4) | microstrip vs MLIN, stripline vs exact, CPWG vs solver |
| M21 | Antennas, part 2: bow-tie, Yagi (printed, gap-fed driver), log-periodic dipole array on two layers (interleaved elements top/bottom, boom feed, apex gap port between the layers) | each against a published design / EM convergence — implemented; V36–V38 and two further designs vs EM: §16.7 (resonance within 2 %), KiCad DRC of the three footprints clean; EM mesh convergence: §16.7 — **done** (V38 not refined) |
| M22 | Transistor matching tool from datasheet load-pull data (D38) | networks meet the interpolated targets over the band in the GEM model; at least one design per side checked in EM — implemented, §18: V34 EM worst \|Γ\| 0.124, V35 0.218 on the corrected mesh (limit 0.2 not met), 0.049 after EM tuning; chip-body model §6.5 |
| M22b | Matching tool: line-only networks (default) with sections per side, load-pull spreadsheet grid, lead labels, separate gain / return loss and power plots (D42); DC feed options (D43) | circuit model meets the targets of the M22 case; EM check (boards re-synthesised after M16d): V39 worst \|Γ\| 0.123, V40 0.094 (limit 0.2), §18.3 — **done** |
| M23 | Linux package `gem-rf` (.deb) with Python and openEMS (§19, D44) | installs with apt in a clean Ubuntu 24.04; circuit and EM results equal to the source version; GUI starts a run — implemented |
| M24 | Selectable EM solver engine: standard, newer CPU engine, GPU plugin (§8.5, D45) | equal S-parameters on boards of every EM type; fallback without a GPU — implemented |
| M25 | Capacitor ESR and measured capacitors (`C` File) in circuit and EM; DC-block options of the matching tool (D47) | element with a file equals the same R-L-C; circuit vs EM no worse than for plain values — implemented, §6.5 |
| M26 | Measured Touchstone data over the simulation, GUI and CLI (§10.1) | ports, impedances and formats against known networks — implemented |
| M27 | RF calculator and LC matching on a live Smith chart (§20, D48) | published values, scikit-rf and GEM's own circuit simulation — implemented |
| M28 | Schematic editor with live tuning, compatible with KiCad (§21, D49) | connections of all examples and of edited and drawn schematics equal to `kicad-cli` — implemented |
| future PA1 | Nonlinear power transistors (§12.1): own harmonic-balance engine (linear network from GEM circuit / EM Touchstone at each harmonic, Newton on the device-port harmonics), device templates per technology (LDMOS VDMOS/MET-like + Rth; GaN Angelov + Rth, optional trap term; GaAs Angelov/Curtice), power sweeps, Pout / gain / DE / PAE / harmonics / AM-PM, ideal source/load-pull per harmonic with contours | HB matches ngspice long-transient steady state for the same model (community RD16HHF1 VDMOS model) |
| future PA2 | Datasheet-calibrated models: staged fit (DC → C(V) → bias S-parameters → HB of the datasheet test fixture modelled in GEM, so its harmonic terminations are included); residuals, unconstrained parameters and prediction spread reported; synthetic-truth test (fit from a "datasheet" generated by a known model, compare load-pull away from the fitted points) | Synthetic-truth error quantified; RD16HHF1 bench amplifier (Pout, Id, η, harmonics) vs prediction |
| future PA3 | Measurement-based extraction with the user's passive load-pull (10:1 VSWR tuner, variable gate/drain supplies): import of tuner/fixture S-parameters at f0/2f0/3f0 for de-embedding, multi-bias S-parameters, low-duty DC IV, load-pull tables; pre-matching fixture design for low-voltage parts (RD16HHF1 needs ≈ 14:1); fit with measured harmonic loads | Model from load-pull data predicts a held-back supply voltage / frequency |
| later | EM–circuit co-sim with lumped parts, sweeps/optimisation | — |

M3 and M4 can run in parallel after M2.

### 12.1 Nonlinear power transistors (future, assessed 2026-12-05)
- Vendor large-signal models (NXP, Ampleon, MACOM/Wolfspeed, Qorvo/Modelithics) are encrypted
  ADS / Microwave Office libraries behind access agreements; the Ampleon ART500PE kit
  (`examples/V23_LDMOS_ADS`) is an ADS *Encoded Library* (Berkeley-DB `.library` with encrypted
  entries, compiled `.vax` Verilog-A) and can only be evaluated by Keysight's simulator. The user has
  neither ADS nor AWR, so these models are out of reach; decoding them is not an option (licence).
- Open sources: community LTspice VDMOS models (IN3OTD: Mitsubishi RD06HHF1, RD16HHF1, RD100HHF1),
  datasheet S-parameters at bias and load-pull impedances, ST AN2657 behavioural LDMOS model.
- Plan: GEM's own HB engine (PA1), datasheet-calibrated templates (PA2), measurement-based extraction
  with the user's passive load-pull (PA3). Expected datasheet-fit accuracy near the fitted conditions
  ≈ 0.5–1 dB Pout, 5–10 points efficiency (judgement, to be measured by the synthetic-truth test and
  the bench). Passive load-pull needs a VNA for tuner / fixture S-parameters (also at 2f0, 3f0), input
  coupler + power meters, spectrum analyser, stabilisation of high-gain LDMOS at low frequency.
- First device: Mitsubishi RD16HHF1 (12.5 V, HF, open model); 50 V parts (BLP15H9S10, MRF101AN) fit a
  10:1 tuner without pre-matching.

## 13. Engineering questions

Resolved (2026-11-26): no surface roughness (D13); infinite board (D13);
PORT = reference plane, user draws feed lines (D10); no log sweeps (D14);
GPLv3 (D15); pin conventions §6.3 accepted.

Open (defaults in place, revisit when relevant):
1. ~~Junction reference planes~~ — resolved in M5: EM uses the junction
   rectangle as drawn; the Hammerstad/Gupta models use the same planes and
   agree with EM within 1 % (V2, V5, V6, V8).
2. ~~`L_port_min`~~ — resolved in M4: ports use a de-embedded numerical
   section outside the reference plane; no minimum line length.
3. ~~EM dielectric loss over frequency~~ — resolved in M8 (user, 2026-11-28):
   `MSUBW` gives a causal wideband model used by circuit and EM (§5.1, §8.1);
   `MSUB` keeps the single-frequency conductivity (exact at `Ftand`).
4. ~~Gap model~~ — resolved in M6: EM-characterised Cs table + thickness
   term (user chose the EM-fitted correction). **Deferred (user,
   2026-11-27):** the shunt C1/C2 are still KJK (the S11-based EM extraction
   is too noisy to decide; after the port fix it reads mostly 1.3–2× above
   KJK, before it read below). Planned method: end-coupled
   λ/2 resonators (as Kirschning et al. measured) — resonance frequencies
   are insensitive to the de-embedding noise that defeats the S11 extraction.
5. Bends ≠ 90° and 90° bends with Miter outside 0…0.7 have no closed-form
   model yet (centreline line / extrapolation). Not needed for now (user,
   2026-11-27).
6. ~~EM metal thickness~~ — decided 2026-11-27: default stays sheet (zero
   thickness); `Metal=thick` / `--metal thick` is the precise option (§8.1).
   Default comparisons carry the sheet offset (V1 phase 0.3 %, V7 +0.27 dB);
   thick costs ≈1.3–1.8× run time (35 µm z cell).
7. ~~MCURVE curvature~~ — resolved in M7 (user decided 2026-11-27): EM-
   characterised equivalent line (§9.1). Characterised for 90° only.

8. ~~**MSTEP at large width ratios (M8)**~~ — resolved in M16b (2026-12-25): EM-characterised step table (§9.1); V13 +5.9 %
   → +2.2 % with the default settings, +0.2 % with the same copper thickness in both (§11). Before: the Gupta fits hold for
   W_wide/W_narrow 1.5–3.5 (C) and ≤ 5 (L); unclamped, V13 (ratio 17) came out 7.4 % low, held at the range ends 5.9 % high.

9. ~~**Hairpin coupling (M11)**~~ — resolved in M12: multi-conductor block
   (§9.2) over all arms; the M11 analysis below kept for reference.
   **Hairpin coupling (M11):** V14's EM passband is 0.64 × the GEM
   model's (two-line MCLIN between adjacent arms). In the fundamental mode
   the two arms of a hairpin carry opposite voltages, so the outer arms
   cancel part of the inner pair's coupling. Pairwise superposition of the
   coupled-line couplings predicts 0.78 × (Ga = Wr) and 0.86 × (Ga = 6 mm);
   EM gives 0.64 × and 0.72 × — the same trend with Ga, plus a further
   ≈0.82 × not explained (taps / Qe or non-adjacent couplings; EM also shows
   two transmission zeros). Options: a multi-conductor coupled-line element
   (also needed for interdigital / combline), an EM-characterised hairpin
   coupling table, or a closed-form superposition correction in the wizard
   (would leave the circuit model wider than the design). The wizard warns
   on every hairpin design until this is resolved.
10. ~~**MTEE at large width ratios (M11)**~~ — resolved in M16b (2026-12-25): tee table extended from W/H 0.5–3 to 0.2–6 (main
   lines to 24) and a mutual inductance added (§9.1); V15 +6.0 % → +1.8 % with the default settings, +0.5 % with the same copper
   thickness in both (§11). M16's +1.9 % was two errors cancelling. The filter wizard warns above ratio 18 now (8.5 before).
   Remaining: tees at Er 10 (up to 0.06 in S, the table is for Er 4.4).
11. ~~**MBEND square corner (M12)**~~ — resolved in M16c (2026-12-26): EM-characterised bend table (§9.1). Original analysis: the Gupta L–C–L model has no
   length; at a resonator's current maximum (hairpin U-turn) it decides the
   centre frequency (old V14: Gupta +4.1 %, centreline −8.7 %, EM about a
   third of the way from Gupta). **Decided 2026-11-29 (user):** hairpins use
   curved U-turns now (D22) and keep them; the bend table is for the other uses of MBEND.
12. ~~**Shorted ends of λ/4 resonators (M12)**~~ — resolved in M13 (user
   2026-11-29): EM-characterised via model (§9.1, D23); V6 +1.2 → +0.3 %,
   V17 +3.1 → +1.2 % (§11). Original analysis:
   **Shorted ends of λ/4 resonators (M12):** V17 (interdigital) is
   3.1 % high in the circuit model vs EM. A shorted stub with the same via
   (V6 variant) is +1.2 % at its λ/2 notch, which would give ≈ 2 % on a λ/4
   resonator (the via sits at the current maximum), plus the known EM line
   bias (≈ 0.5 %). Via pads 1.2 mm instead of 3.04 mm (EM rerun): +2.7 %
   instead of +3.1 %, so the grounded pads beside the neighbours' open ends
   are a minor part. Candidate fix: an EM-characterised via model
   (inductance vs D, pad, H, Er, mesh-converged) like the gap table — to be
   decided by the user.

13. **Wilkinson arm length in EM (M15):** the arms are 7 % long in EM (V18, V22). Options: (a)
   EM-characterise the MCURVE phase again for W/H ≈ 1 (the table interpolates
   between W/H 0.5 and 1.9; the M15 test shows half the model's shortening) and
   an MTEE junction table for a narrow line meeting a pad-width branch / a wide
   input branch; (b) lay the arms out with mitred bends and straight lines only;
   (c) accept and correct the Wilkinson arm length empirically from V18.
   **M16, option (a) done:** MCURVE W/H 1 node and the MTEE EM table (§9) are in the circuit model and
   in synthesis. V18 (M15 design) circuit 2.08 → 2.03 GHz; EM at mesh 2× 1.88 GHz (1× 1.86). Breakdown of the
   remaining gap in §15.7 (V18 M16 analysis): EM curve staircase (vanishes with mesh), EM sheet
   metal vs 35 µm copper (≈ 0.5 %), and ≈ 3° of junction error, mostly the output tee + chip-R pads
   in even mode (mesh-stable). Open: the wizard sets each arm to 90° between tee reference planes and
   ignores the tee susceptance / turn ratios and the pads' even-mode loading, so its own circuit puts
   the nulls 3.5 % above f0 (V18 re-synthesised: 2.07 GHz). **Decided (D26):** single-section arms
   are tuned on the circuit model. Regenerated V18: circuit 1.99 GHz, EM 1.83 (1×) / 1.84 GHz (2×),
   i.e. −7.5 % at 2×; V22 circuit 1.97, EM 1.81 GHz. Still open: an empirical correction (option c)
   or better junction / pad models for the ≈ 3 % that is real model error (the rest is EM staircase
   and sheet metal).

14. **Compensated coupler band centre (M15):** the compensated coupler (V21) has the right directivity and
   coupling at f0 in EM, but its coupling peak is at 1.61 GHz (circuit 2.13
   GHz): in EM the region between the capacitor tees and the section (line B's
   bend next to line A, the capacitor) couples as well, so the shortening of
   the section that centres the circuit model does not centre the EM response.
   Options: model the end region as coupled lines (MCLIN up to the capacitor
   tee), or place the capacitors on the section ends with a different layout.
15. ~~**Admittance level of the radial stub**~~ — resolved in M16d (user 2026-12-26: EM table, §9.1). V9 had validated only the notch
    frequency of `MRSTUB`. Off resonance the plain March model has 1.2–1.9 times too small an admittance, and the stub's own resonance is
    up to 22 % low; in V9 the two errors cancel at the notch. Its low-frequency capacitance was below that of the bare sector area: no
    fringing at the straight sides.
16. ~~**ESR of chip capacitors (found in M24)**~~ — resolved in M25: `C` has a parameter `ESR` (default 0) and can use measured S-parameters (§6.5);
    the matching tool sets 0.1 Ω for its DC block unless told otherwise (§18.3). Open: V34 and V35 still have a lossless 100 pF DC block, and
    the shunt and DC-feed capacitors of the matching tool have no ESR, which makes the estimated network loss of the `caps` style slightly too low.

## 14. Component wizards (M11)

### 14.1 Filter wizard: overview
`gem filter …` (CLI) and *Tools → Filter wizard…* / the **Filter wizard…**
button in `gem gui` (also `gem filter --gui`). Code: `gem.synth`
(no GUI code) and `gem.gui.filter_wizard`. The wizard turns a specification into a
**normal GEM schematic** (MSUB/MSUBW, SP block, PORTs, 50 Ω feed lines,
gem_rf elements) that `gem sim`, `gem layout`, the EM run and the footprint
export process like any hand-drawn one (D20).

Implementations: LP stepped impedance / open stubs / radial stubs; HP
shorted stubs; BP edge-coupled / end-coupled gaps / λ/4 stubs / hairpin /
interdigital (M12); BS open stubs (table §14.5).

Specification: type (lowpass, highpass, bandpass, bandstop), implementation,
approximation, order N, Chebyshev ripple, `fc` (LP/HP passband edge) or `f0`
and `BW` (BP/BS; edges f0 ∓ BW/2, `BW` also as `10%`), Z0, implementation
options, substrate (typed, or taken from the loaded schematic / any
schematic), feed length, minimum width and gap (warnings).
Band edges: Chebyshev = ripple edge, all others = −3 dB.

### 14.2 Prototypes (`gem.synth.prototype`)
g0…g(n+1), ladder starting with a shunt C. Butterworth and Chebyshev by the
closed forms. Bessel, Gaussian (|H|² = 1/Σ ω^2k/k!) and the linear-phase
approximations are all-pole functions S21 = E(0)/E(s) synthesised by
Darlington's method (F F(−s) = E E(−s) − E(0)², minimum-phase F, Cauer
continued fraction with exact degree bookkeeping), then scaled to −3 dB at
Ω = 1. N ≤ 15 (closed forms), ≤ 10 (synthesised).
**Linear phase 0.5° / 0.05°** (equiripple phase error, cf. Ulbrich & Piloty):
no table was available, so the wizard computes them: for a band [0, ω_e] the
condition |arg E(jω) − ω| ≤ ε is linear in the coefficients (E(jω) inside a
cone), feasibility is a linear program, ω_e is maximised by bisection. Tests
check n equal-height extrema of ±ε (Chebyshev alternation). The values are
computed, not copied from Zverev's tables; Bessel values match the published
tables to 4 digits.

### 14.3 Responses shown
- **lumped**: the prototype with the usual mappings (LP f/fc, HP −fc/f,
  BP/BS from the geometric centre of the requested edges, so the edges are
  exact).
- **ideal**: TEM model of the distributed design (lines, stubs, coupled
  sections, gap capacitors; lossless). The wizard reports its −3 dB edges
  against the lumped prototype.
- **GEM model**: the generated chain on GEM's circuit models (hammerstad set,
  substrate losses), i.e. what `gem sim` will give.

### 14.4 Element chains and export (`gem.synth.chain`)
A design is a chain of gem_rf parts from port 1 to port 2; parts entered and
left at any pins, side chains hang on other pins (tee stubs, coupled-line
open ends). The same chain is written as a KiCad XML netlist (parsed
in-process for the GEM-model curve, no kicad-cli) and as a KiCad schematic
(`gem.kicad_sch`, moved from the example generator): symbols are oriented
from the pin directions so turns (hairpin U-turns) are drawn as turns, and
the wizard's writer widens gaps until symbols and texts do not overlap.
Paper size grows with the drawing; values at element defaults are omitted.
Lengths are rounded to 1 µm. Tests: the exported file loads through
kicad-cli to the identical circuit (|ΔS| < 1e-9).

Parallel-line structures (M12) use an `Array` instead of a chain: sections
along the lines (a coupled block, split where a tap tee replaces an outer
line), terminations per line end (open, open-end extension, via), links
between line ends (U-turns) and feeds (tee branch → feed line → port). Its
schematic places the blocks in columns and the lines in rows (tees outside
the outer rows with feed and port); every line end gets a net label, and the
terminations and U-turns are listed below the array, starting at the same
labels. The same Array builds the small extraction circuits of §14.5.

### 14.5 Implementations and closed-form corrections
Dimensions come from the same models as the circuit simulation (Hammerstad–
Jensen / Kirschning–Jansen with dispersion at the design frequency, Er(f)
of MSUBW), so the GEM model reproduces the targets.

| Type | Implementation | Synthesis | Corrections |
|---|---|---|---|
| LP | Stepped impedance (Zh, Zl, first C/L) | Zh sin θ = ωL, sin θ/Zl = ωC | neighbouring sections' parasitic C / L (Hong 5.1.2) and the MSTEP C / L, solved iteratively; θ > 45° noted |
| LP | Open stubs, quasi-lumped (Zh, Zs) | series Zh lines; shunt open stubs tan θ/Zs = ωC − lines' end capacitance | stub length solved so that **MTEE junction model + stub (with open end)** give the needed susceptance at fc; series lines shortened by the MTEE reference planes la/lb |
| LP | Radial stubs (Zh, Angle, Wi) | as above with MRSTUB (EM-characterised, M16d) | radius solved through the MTEE model; resonances add transmission zeros |
| HP | λ/4 shorted stubs (F0, h) | Matthaei / Hong 5.2.2 stub filter with FBW = 2(1 − fc/F0); passband fc … 2F0 − fc | stub (with via inductance) solved to resonate with the MTEE junction at F0; lines − la − lb |
| BP | Edge-coupled λ/2 | J inverters (Pozar 8.8) → Z0e/Z0o → W, S (coupled-line model) | length = 90° of the mean even/odd β minus the open end; MSTEP between sections; where a wider line would reach the neighbour's open end (clearance < S/2) a spacer of length S is inserted and its phase taken out of the sections (minimum-norm) |
| BP | Hairpin, tapped (Zr auto, Ga) — M12 | coupled resonators: k = FBW/√(g_i g_i+1), Qe = g0g1/FBW; all arms in one MCLINn block; curved U-turns (MCURVE, R=(Ga+Wr)/2 ≥ Wr) | gaps, taps and lengths solved on the GEM circuit model: isolated pairs → Dishal (in place, neighbours detuned by a via on one open end) → final tuning of the whole filter to the prototype's \|S11\| (D20 amended). Zr: first of Z0, 1.1·Z0, … whose tap reaches Qe (the curved U-turn limits how close the tap gets to the voltage null) |
| BP | Interdigital, tapped (Zr auto, ViaD, ViaPad) — M12 | λ/4 resonators shorted at alternate ends (MVIA, pad = Wr), one MCLINn block, taps near the vias | as hairpin; couplings between second neighbours are ≈15 % of the main ones (1.6 mm FR4), seen only by the final tuning |
| BP | End-coupled λ/2 (gaps) | J → B = J/(1−J²) → gap S from the EM-fitted MGAP model; θ = π − ½[atan 2B + atan 2B] | gap shunt C as line length. Practical only for narrow bands (FBW ≲ 1 %) |
| BP | λ/4 shorted (or λ/2 open) stubs (h) | Matthaei / Hong 5.2.2 (wide bands) | as HP |
| BS | λ/4 open stubs | Z = 4Z0/(πg·FBW), λ/4 lines of Z0 (Pozar) | stub solved with the MTEE model at the band edge f1 (finite susceptance there); lines − la − lb |

Combline filters (lumped loading capacitors) can reuse the array machinery;
not implemented yet.

Coupled-resonator accuracy (M12, GEM model, 1.6 mm FR4, Chebyshev 0.1 dB,
2 GHz, 10 %): after the per-resonator (Dishal) steps every k and Qe is within
1.3 % of target in place, yet the passband match is poor (hairpin in-band S11
≈ −4 dB, interdigital shifted −1.8 %): neighbours detune each other
differently when resonant, and non-adjacent couplings are ignored. The final
tuning (≈10 s; lengths change ≤ 2 %, gaps ≤ 10 %) puts the −3 dB edges within
0.5 % of the prototype and in-band S11 at −15 dB (hairpin N=4) / −12 dB
(interdigital N=5, worst at the steep band edges). Synthesis takes 6–20 s
(worker thread with progress and cancel in the GUI).

Accuracy of the synthesis itself (ideal model vs lumped prototype, −3 dB):
edge-coupled, hairpin (parallel-coupled TEM equivalent) and interdigital
(inverters + shorted λ/4 stubs) ≤ 0.3 %; stub BP/HP ≤ 1.2 % (approximate at
FBW ≈ 100 %); stepped impedance +5 % at −3 dB (ripple edge +0.6 %); open-stub
LP −2 %; radial-stub LP −7 % (steeper skirt, ripple edge kept); bandstop
+8…9 % / −5 % (narrow-band formula used at FBW 50 %). GEM model vs ideal
(lossless FR4 1.6 mm, tests): within 1 % for all implementations except
stub bandpass filters with very wide stubs (≈ 3 %); hairpin and
interdigital within 0.5 % of the prototype edges (M12).

These numbers say that the GEM circuit model reproduces the design; whether
the layout does is decided in EM (§14.7).

### 14.6 Wizard window
Left: specification, implementation options (with their defaults and a
description of the method), substrate (*From GEM window* takes the main
window's substrate fields including overrides; *From schematic…*), layout
limits, plot options, export folder/name. Right: Response (lumped, ideal,
GEM model; |S21|, |S11| or group delay), Elements (g values and the element
table with electrical and physical values), Schematic (kicad-cli render of
the file that would be exported), Layout (GEM placer), and messages.
Synthesis runs in a worker thread after each edit (0.5 s debounce).
*Export & open in GEM* writes `<folder>/<name>/<name>.kicad_sch` and loads
it in the main window.

### 14.7 EM validation of wizard designs
V14–V17 (§11) are wizard outputs written unchanged by `tools/gen_examples.py`.
Edge-coupled (V16): circuit vs EM within 1 % in edges and centre — the
wizard's design holds in EM. Open-stub LPF (V15, tee width ratio 18): +1.8 % in cutoff, +0.5 % with 35 µm
copper in EM too (M16b, §11); the wizard warns for any tee with a width ratio above 18 (`TEE_RATIO_EM`). Hairpin (V14, M12
design): within 0.7 % in edges, 1.5 % in bandwidth (the M11 design with
two-line sections was 55 % wide). Interdigital (V17): 3.1 % high in the
circuit model with the Goldfarb–Pucel via (M12); with the EM-characterised
via model (M13) and the corrected mesh (M19b) +0.9 / 0.0 % in edges, EM passband 1.863–2.064 GHz. Not yet
checked in EM: stepped impedance from the wizard (V13 is a hand design; its
steps hold, §11), radial-stub LPF, stub HP/BP, bandstop and end-coupled.

### 14.8 Limit-mask mode (M14, D24)
`gem.synth.mask`; GUI: *Mode: Limit mask* in the wizard window; CLI:
`gem filter --mask "S21 >= -8 dB 1.9GHz..2.1GHz; S21 <= -30 dB 0..1.6GHz; …"`
(or `--mask-file`, one limit per line, `#` comments), `--margin`, `--impl`,
`--approx`, `--pick K`.

**Mask.** Limits `S21|S11  >=|<=  level dB  f1..f2` (bare numbers MHz, D11).
Passband limits are S21 ≥ … and S11 ≤ …, stopband limits S21 ≤ …. The type
follows from where the stopbands lie relative to the passband span (below
and above → bandpass, above → lowpass, below → highpass, between two
passbands → bandstop); the passband edges are the span's ends facing the
stopbands. Allowed passband attenuation A_p at the edges = the tightest
passband limit minus the margin (S11 ≤ L → −10·log(1 − 10^((L−m)/10))); the
largest Chebyshev ripple is A_p. A margin larger than a passband limit
leaves no room and is reported (e.g. S21 ≥ −1 dB with 1 dB).

**Design edges.** For approximation, ripple and order the prototype
frequency Ω_p where the attenuation reaches A_p is found numerically, and the
design is mapped so that Ω_p falls on the mask edge (LP/HP: fc; BP/BS:
geometric centre kept, fractional bandwidth scaled). **Centring:** the edge is
then moved outwards (factor 1…2 in Ω) to the middle of the range where the
lumped prototype's worst slack — over all limits and for frequency shifts of
0 and ±1 % — is within 0.1 dB of its best. On the edge itself a small shift
of the realisation breaks the return-loss limit; without the ±1 % shifts the
optimum is flat once the ripple binds and picked arbitrary wide bands.
**Edge correction:** the distributed (ideal) model's −3 dB edges differ from
the prototype's by a few % (§14.5); the design edges are scaled by the ratio
(two iterations). Implementations may set options from the mask
(`Implementation.mask_options`; the stub highpass puts its upper edge
2F0 − fc 15 % above the highest passband frequency).

**Search.** For each implementation (or the chosen one), approximation and
Chebyshev ripple (0.8, 0.5, 0.25, 0.1 × the largest allowed: the distributed
models' ripple is not exactly equal): the lowest order whose centred
prototype meets the mask (with margin) starts the search; orders from it − 2
to + 4 are synthesised in quick mode (electrical design only — physical stub
solves skipped, resonator arrays use their ideal model directly) and the
first whose ideal model meets every limit with the margin is taken; the
search stops when two orders bring no improvement. The design with two more
resonators is added to the pool.

**Verification and ranking.** Per implementation up to 3 pool designs (fewest
resonators first) are synthesised fully and simulated with the GEM circuit
model (lossy, sweep to 1.02 × the mask's highest frequency); the first that
meets the mask is kept. If none does and a stopband limit is missed, one more
resonator is tried. A stopband missed by more than 6 dB where the ideal
model passed is a spurious response the ideal model lacks (e.g. the hairpin's
band near 1.7·f0): that topology is not verified further. Ranking: meets the
mask in GEM → fewest resonators → lowest passband loss (worst |S21| over the
S21 ≥ limits, GEM model) → smallest board area (placer bounding box).
Every verified design and the reason each unusable combination failed are
reported.

**Results (1.6 mm FR4 `MSUBW`, tests and checks 2026-12-03).**

| Mask | Chosen | GEM vs mask | Run time |
|---|---|---|---|
| LP: S21 ≥ −3 dB, S11 ≤ −15 dB to 1.5 GHz; S21 ≤ −30 dB 2.2–4 GHz | open stubs, Chebyshev 0.028 dB, N=7 (stepped impedance N=9 second) | +1.0 dB, IL 1.0 dB | 13 s |
| BP: S21 ≥ −8 dB, S11 ≤ −12 dB 1.9–2.1 GHz; S21 ≤ −30 dB below 1.6 and 2.45–3.5 GHz | interdigital, Chebyshev 0.18 dB, N=4 (edge-coupled N=4 second; hairpin rejected: spurious band at 3.4 GHz) | +1.5 dB, IL 3.7 dB | 45 s |
| BS: pass ≤1.5 and ≥2.5 GHz (S21 ≥ −3, S11 ≤ −10 dB); S21 ≤ −20 dB 1.9–2.1 GHz | open stubs, Butterworth, N=3 | +0.8 dB | 4 s |
| HP: S21 ≤ −20 dB below 0.7 GHz; S21 ≥ −3 dB, S11 ≤ −10 dB 1–3 GHz | stub HP Chebyshev N=11 meets the stopband but misses the passband by 0.9 dB (FR4 loss 2.9 dB at 3 GHz) | −0.9 dB | 16 s |

The ideal model decides the order; the GEM model decides whether the design
is usable. Mask results are not EM-validated (the wizard's EM accuracy per
topology: §14.7).

GUI: the mask text is parsed on every edit (errors shown, type derived, plot
of the limits); *Find filter* (or *Synthesize*) runs the search in the worker
thread with progress and cancel; the candidate list switches between the
ranked designs (response, elements, schematic and layout follow); the
response plot shows the limits (forbidden side of S21 limits shaded, margin
dotted) with the lumped, ideal and GEM curves. Export writes the mask into
the schematic's header text.

## 15. Coupler wizard (M15, D25)

### 15.1 Overview
`gem.synth.coupler`; GUI *Tools > Coupler wizard* (`gem/gui/coupler_wizard.py`);
CLI `gem coupler --type wilkinson|branchline|ratrace|coupled --f0 2GHz
[--coupling dB | -n N --weights 1,2,1] [--sections k] [--opt 'Key=value'] …`.
Same window structure as the filter wizard (no limit-mask mode): type, split
and options on the left; response (ideal and GEM circuit model; magnitudes and
the output phase differences), element table, schematic and layout previews
on the right; export writes a normal GEM schematic.

Split: with 2 outputs, *coupling* is the power at output 2 (the coupled port)
below the input (default 3.01 dB; 10 dB for coupled lines); with N outputs,
power *weights* (default equal). Ports: P1 input; outputs P2…; the isolated /
Δ port of a hybrid is P4 (or a chip-R load, option `isolated=load`; always a
load inside trees). Options: `style` tree|star, `isolated` port|load, `pkg` /
`cpkg` chip package (0603 default), `comp` 1|0, `rk` corner radius / W
(default 1.5), `via_d`, `gap` (minimum output line gap, default
max(3H, 2W0)), `equalize` 1|0.

### 15.2 Types and closed-form values
- **Wilkinson**, one section: Pozar's unequal-split formulas
  (K² = P3/P2: Z03 = Z0 √((1+K²)/K³), Z02 = K² Z03, R = Z0 (K + 1/K),
  λ/4 output transformers to Z0√K and Z0/√K). 2–4 sections (equal split):
  arms of an equiripple quarter-wave transformer 2Z0 → Z0 over the band
  `bw` (binomial start, minimax by least squares), resistors by matching the
  odd mode (input junction = virtual ground) over the same band (Cohn). The
  resistor nearest the input is the smallest. Values: R exact, nearest E24
  reported.
- **Branch-line**: series arms Z0 √(1−c²), shunt arms Z0 √(1−c²)/c
  (c² = coupled power); ports through (−90°), coupled (−180°), isolated.
- **Rat-race**: ring Σ → O1 (λ/4, Za), O1 → Δ (3λ/4, Zb), Δ → O2 (λ/4, Za),
  O2 → Σ (λ/4, Zb); outputs in phase from Σ. Equal split Za = Zb = √2 Z0;
  unequal: Za, Zb solved on the ideal ring for a matched Σ and the power ratio.
- **Coupled lines** (backward coupler; P1 in, P2 through, P3 coupled next to
  the input, P4 isolated): one section Z0e/Z0o from the voltage coupling;
  3 or 5 sections maximally flat (Pozar §7.6: mid-band coupling, the even
  derivatives vanish), centred on a common gap axis and joined by `MSTEP`
  with `Offset` (lines that would not overlap are reported). W, S from the
  Kirschning–Jansen model at f0.

### 15.3 Lumped compensation (coupled lines, one section)
The odd mode is faster than the even mode in microstrip, which ruins
directivity. Capacitors C between the lines at both ends load only the odd
mode (2C to the virtual ground): shunt B = 2ωC, line (Zo, θo), shunt B is a
line with cos θeq = cos θo − B Zo sin θo, Zeq = Zo sin θo / sin θeq. Setting
θeq = θe and Zeq = Z0o gives the line's odd impedance Z0o sin θe / sin θo and
C = (cos θo − cos θe) / (2ω Zo sin θo). Layout: a tee on line A one width
plus a clearance (max(S, 0.2 mm)) before the section, line B jogs down with
square bends to a tee under it, the chip capacitor (package `cpkg`) and a
pad-width line join the tee branches. The section is shortened by the
electrical length from the capacitor tee to the section (both ends), so the
whole structure is 90° in the even mode. The tees and the jog are not at the
line ends, so C (directivity at f0) and the odd-impedance target (coupling at
f0) are then tuned on the GEM circuit model (secant on the coupling, 1-D
minimisation of |S41| per step). 1.6 mm FR4, 2 GHz: directivity at f0
21–25 dB and ≥ 18.5 dB over ±20 % for 10 / 15 / 20 dB (uncompensated 13 / 7 /
4 dB at f0); coupling peak within 2 % of f0 (10 dB: +6 %).

### 15.4 Layout construction
Blocks are `Chains` (§15.5) closed by net labels. Corrections as in the filter
wizard: tee arms from the Hammerstad MTEE reference planes, corners as
EM-characterised `MCURVE` (R = rk·W) or, where curves do not fit the arm
(wide, low-impedance arms), mitred `MBEND` (Miter 0.5) — reported as info.
Loops (Wilkinson arm pairs with the resistor, the rat-race ring, the
compensation capacitors) are closed by **solving free straight lengths
against the layout placer**: the placer reports closure offsets instead of
errors (`place(design, closures=[])`), positions are linear in straight
lengths, so Newton with a finite-difference Jacobian converges in two steps.
Each arm keeps its electrical length (a rise moves to the fall). Lengths that
close loops are written with 0.1 µm resolution (`_fine`; all others 1 µm) so
the schematic closes within the placer's 1 µm tolerance.
- Wilkinson: input tee with the main line vertical; each arm goes out from
  the axis, along +x, back and into the main line of a junction tee (travel
  +x); the tee branches face each other and carry the vertical chip resistor;
  extra unknown: the junction tees symmetric about the axis. Outputs leave on
  the main line (a wide output on the tee branch detuned the match by 8 %);
  unequal outputs' λ/4 transformers jog apart first (no coupled run). The
  two-way divider's outputs jog to a gap of `gap`.
- Wilkinson centring (M16, D26): the closed form sets each arm to 90° between
  the tee reference planes; the junction susceptances, turn ratios and the
  resistor pads' even-mode loading then put the GEM-model nulls ≈ 3.5 % above
  f0. The single-section block alone (ports on its labels) is rebuilt with
  the quarter-wave phase × kq, kq found by secant on the frequency scale that
  minimises max(\|S11\|²+\|S23\|²) over f0 ± 5 % (≈ 0.5 s; V18 kq ≈ 1.05);
  identical tree nodes reuse kq. Multi-section designs are not tuned: their
  worst in-band point is the ripple peak at f0, insensitive to kq, and the
  closed form already centres the −20 dB band within 1 %.
- Branch-line: rectangle, exact by symmetry. Rat-race: rectangle with Σ on
  the left, O1 on top, Δ and O2 on the bottom; two straights of the 3λ/4 arm
  close the ring.
- Trees: each 2-way block is placed alone to get its output positions and
  extent; children start right of the block, outputs jog apart so subtrees
  clear by `gap`; all leaves run to a common x (EM ports must be outermost).
  Output phases are equalised at f0 on the GEM model with delay bumps
  (mitred-bend U-bumps, ≤ 4 W0 high, room reserved in the tree) in the
  output lines that lead (0–360° of delay), refined twice on the GEM model;
  branch-line trees are equalised too (quadrature per stage). Port feeds
  that do not reach the layout edge are lengthened, all outputs by the same
  amount (phases kept).
- Star N-way Wilkinson: ideal TLIN arms, resistors without footprint, ideal
  90° Z0 feeds (a PORT needs a single pin): circuit only, warning.

### 15.5 Element graphs (`Chains`)
`chain.Chains` holds rows (start port or label → parts with hung branches →
end port, label or terminating part). Rows join by net labels (`label(name)`
ends a hung chain); the label `GND` makes the ground net (ideal loads).
`Board.ports` gives any number of ports with their impedances. The schematic
draws each row, measures it and redraws it lower when it reaches into the
rows above (rows that start at a tee branch run vertically). Rows joined by
a label used only twice are merged. Chip parts carry `Pkg` as a symbol field.

### 15.6 GEM-model results (1.6 mm FR4, tanδ 0.02, 2 GHz)
Ideal models meet the split exactly. GEM model at f0: Wilkinson S11 −30 dB,
isolation 29 dB, match null +4 % (resistor pads and junctions; M16 with the
tee table and arm tuning: S11 −39 dB, isolation 31 dB, match / isolation nulls
−0.5 / −1.5 %, worst S11 over ±5 % −27 dB instead of −24 dB; with the M16b tables S11 −35 dB, isolation 31 dB, nulls
−2.1 / −0.6 %: the tuning centres match and isolation together, not each null); branch-line
and rat-race centred within 1 %, S11 −28 / −30 dB, isolation 38 / 34 dB;
6 dB unequal splits within 0.4 dB of the target; Wilkinson 1:4 tree S11
−24 dB, phases equal; 10 dB compensated coupler: coupling −10.0 dB,
directivity 21 dB at f0.

### 15.7 EM validation
V18 Wilkinson, V19 branch-line, V20 rat-race, V21 compensated 10 dB coupler,
V22 Wilkinson 1:4 tree (`tools/gen_examples.py --couplers`; 1.6 mm FR4
MSUBW, 2 GHz design; EM default mesh, port 1 excited, V18 also port 2).
`tools/coupler_em_report.py [--plots]` prints the table below and writes
`<name>.gem/circuit_vs_em.png`.

| ID | Quantity | GEM circuit | EM | Verdict |
|---|---|---|---|---|
| V19 branch-line | S11 / S41 null; S21, S31 @f0; ∠S31−∠S21 | 2.02 / 2.01 GHz; −3.26, −3.57 dB; −90.0° | 1.99 / 1.99 GHz; −3.10, −3.76 dB; −90.0° | **pass** (−1.5 / −1.0 %; 0.2 dB) |
| V20 rat-race | Δ (S41) null; S21, S31 @f0; phase; S11 @f0 | 2.00 GHz; −3.34, −3.26 dB; 0.0°; −29.9 dB | 1.96 GHz; −3.33, −3.24 dB; 1.4°; −35.3 dB | **pass** (−2.0 %; 0.02 dB) |
| V18 Wilkinson | S11 / S32 null; S21, S31 @f0; S11, S32 @f0 | 1.99 / 1.97 GHz; −3.33 dB; −39.4, −30.9 dB | 1.83 / 1.87 GHz; −3.38 dB; −25.2, −28.6 dB | **fail**: nulls −8.0 / −5.1 % (mesh 1×; see the M16 analysis); split exact |
| V18 (M19b), mesh with the edge-cell fix (§8.3) | S11 / S32 null; S21, S11 @f0 | 1.99 / 2.02 GHz; −3.33, −40.1 dB | 1.83 / 1.89 GHz; −3.38, −24.7 dB | still **fail**: nulls −8.1 / −6.4 %; EM moved by ≤ 1 % against the previous mesh, so the 14 % wrong edge cells were not the cause (port evaluation as corrected in §8.4) |
| V22 Wilkinson 1:4 | S11 null; S11, S_k1 @f0; phase spread | 1.97 GHz; −27.3 dB; −6.66 dB; 0° | 1.81 GHz; −18.5 dB; −6.67…−6.92 dB; 2.0° | split / phase pass; match null −8 % (as V18) |
| V21 coupler 10 dB, C comp. | S31 @f0; S31 peak; S41 @f0; directivity @f0 / min 1.6–2.4 GHz | −10.02 dB; 2.16 GHz; −30.6 dB; 20.6 / 18.5 dB | −10.27 dB; 1.61 GHz; −30.0 dB; 19.7 / 18.8 dB | directivity **pass**; coupling at f0 0.25 dB low; coupling peak 25 % low in EM (§13 Q14) |
| V21 (M19b), corrected mesh (§8.3) | as above; S31 peak | −10.02 dB; 2.15 GHz; −30.6 dB; 20.6 / 18.5 dB | −10.35 dB; ≈1.55 GHz; −30.4 dB; 20.0 / 19.0 dB | directivity **pass**; coupling at f0 0.33 dB low; coupling peak ≈28 % low, unchanged in substance (§13 Q14) |

M16 designs (MTEE table in synthesis, D26 Wilkinson arm tuning); EM default mesh. M15 designs (closed
form, Hammerstad tees) for comparison: V18 circuit 2.08 / 2.08 GHz, EM 1.86 / 1.88 GHz; V22 circuit
2.06, EM 1.85 GHz — the closed form's own +3.5 % miss had offset part of the EM gap; centring on the
circuit model moves the EM nulls down with it. V18 at mesh 2× (5.7 Mcells, 3 h, port 1): S11 null 1.84 GHz,
S11 @f0 −25.5 dB, S21 −3.36 dB.

Run times: V19 26 s, V20 2 min, V18 18.5 min (2 excitations), V21 28 min,
V22 36 min (3.7 Mcells).

V18 analysis: the arms' physical centreline is 99.5° at 2 GHz; EM sees ≈ 97°
(the null at 1.86 GHz), the circuit model 90°. The circuit subtracts 5.3°
for the three curves and ≈ 4° for the two tee junctions (MTEE reference-plane
extents shorter than the physical half widths). A separate EM test (70 Ω,
W = 1.57 mm, four 90° curves at R = 1.5 W against a straight line of the same
centreline length) gives 0.92° shortening per curve in EM against 1.75° in
the MCURVE model, i.e. the curve correction explains ≈ 2.5° per arm; the
rest is the junctions. Branch-line (tees only, wide branches) and rat-race
(tees on the main line, 4 curves over 1.5 λ) are not sensitive to this.
See §13 Q13.

V18 M16 analysis (after the MTEE table and the MCURVE W/H 1 node). EM at mesh 2× (5.7 Mcells, 3 h):
S11 null 1.88 GHz (1×: 1.86), circuit 2.03 GHz; S21 phase at 2 GHz EM − circuit −7.1° (1×: −11.7°).
Isolated EM tests, MSUBW as V18, each at mesh 1× and 2×, compared with the circuit referenced to the
same (line) impedances:

| Test (2 GHz) | EM − circuit 1× / 2× | Attribution |
|---|---|---|
| straight 70 Ω line, 53 mm (228°) | −1.69° / −1.44° | EM sheet metal vs 35 µm copper in the circuit (≈ 0.6 %) |
| V18 arm (3 curves R = 1.5 W) between 10H feeds | −4.54° / −3.24° | line as above + curve staircase (table kθ 0.940 / 0.913 → 0.886): matches the table |
| output tees + 0603 pads, 4-port, even mode | −4.78° / −4.09° | feeds and their curves ≈ −2.2° at 2×; **≈ −1.9° at the junction / pads, mesh-stable**; magnitude and reflection agree |
| MTEE (1,1,1.9) and (1,1.9,0.5) alone (table data) | ≤ 0.2° on S21, S31 | — |

V18's −7.1° at 2×: ≈ 2.4° curve staircase in EM (converges away), ≈ 1.2° sheet vs thick copper,
≈ 3° junction error (output tee + pads ≈ 2°, input side ≈ 1°). A real board is expected ≈ 3 % below
the circuit. Note: in partially excited EM runs the S-matrix stays referenced to the measured
port-line impedances (§8); tests with 70 Ω port lines must compare against a circuit renormalised to
those impedances (a 50 Ω comparison is wrong by up to 2°).

## 16. Antenna wizard (M18, D27–D30)

### 16.1 Overview
`gem.synth.antenna` (CLI `gem antenna`, GUI `gui/antenna_wizard.py`, Tools > Antenna wizard). Types:
inset-fed rectangular patch, printed strip dipole (M18); bow-tie, Yagi, log-periodic array (M21, §16.7). A design is a GEM schematic: PORT 1 → (feed MLIN) → antenna
element, with an EMSETUP for the open board (patch `Ground=board, BoardMargin=λ0/4`; dipole
`Ground=none, BoardMargin=5mm`) and `FarField=on`; SP sweep 0.5–1.5 f0 (the EM pulse band, §8.5).

### 16.2 Patch (inset microstrip feed)
W = c/(2f0)·√(2/(εr+1)) (option `W`); εeff Hammerstad–Jensen (W/H), ΔL Hammerstad; closed-form
L = c/(2f0√εeff) − 2ΔL; edge resistance 1/(2(G1+G12)); inset y0 = L/π·acos(√(Z0/R_edge)); feed width for
Z0; notch gap Wf/3 (option `notch`); feed line = ground margin (λ0/4, option `margin`, D29), so the edge
port sits at the board edge. **Centring on the lossy TL model** (D28, as D26): fixed-point iteration on
the model's feed-point resonance (L + 2ΔL scaled with the resonance) and resistance (R ∝ cos²(πy0/L))
until the model resonates at f0 with R = Z0. FR4 2.4 GHz: lossless edge R 321 Ω, lossy model 119 Ω →
inset 7.99 mm instead of 10.9 mm (model match −7 dB → −48 dB), L 29.02 mm instead of 29.41 mm.

### 16.3 Printed dipole
Length at which the induced-EMF model (§6.6) is resonant at f0; W 2 mm, gap 1 mm (options). The printed-
strip εeff was fitted to openEMS (50 mm strips, normal mesh): implied εeff 1.653 (Er 4.4, H 1.6, W 2),
1.460 (H 0.8), 1.508 (W 4), 1.451 (Er 3.0); the logarithmic filling factor gives the resonance within
1 % (Er 3.0: 2.3 %), the coplanar-strip formula tried first was 25 % short. The radiation resistance
agrees with EM within ≈ 5 % when the wave impedance stays η0.

### 16.4 EM tuning (`em_tune`)
Each run builds the design, plans and runs openEMS (normal mesh; `--fast` / "coarse mesh" for smoke
mode) in `<out>/tune/run_k`, finds the resonance nearest f0 (dipole: Im Zin = 0 rising; patch: \|S11\|
minimum, parabolic refinement) and stops when within 0.5 % (patch also \|S11(f0)\| < −15 dB) or after
`runs` (default 4). Updates: dipole L ← L·f_res/f0; patch L + 2ΔL ← (L + 2ΔL)·f_res/f0 and the inset from
the resistance at the patch edge (port impedance moved back through the feed line's model,
R_edge = R/cos²(πy0/L)). The last run is the EM result of the written design: the CLI and the GUI
export copy it to `<name>.gem/em` (Touchstone, far field, PNGs in `<name>.gem/antenna`), so the main
window shows it at once.

### 16.5 Window
Left: type, f0, port Z, options (enabled per type, defaults as hints), substrate (from the GEM window or
a schematic), EM tuning (max runs, coarse mesh, Tune with EM / Stop after this run, progress), plot stop
frequency, export (folder, name, Export / Export & open in GEM). Right: Response (closed-form \|S11\|
and Zin; EM curves after tuning), Design (table and tuning history), Layout, Pattern (EM), Schematic.

### 16.6 Results
Normal mesh, FR4 `MSUB` (Er 4.4, H 1.6 mm, TanD 0.02, conductivity loss exact at f0), port 50 Ω:

| Case | Closed form: EM resonance | EM tuning | Far field at 2.4 GHz (tuned design) |
|---|---|---|---|
| V23 patch 2.4 GHz, inset feed, ground λ0/4 | 2.4226 GHz (**+0.94 %**), \|S11\| at the resonance −25 dB (model −48 dB), −13.8 dB at f0 | run 2: 2.3997 GHz (−0.01 %), \|S11(f0)\| −21.4 dB; L 29.018 → 29.306 mm, inset 7.985 → 7.631 mm; ≈ 6.5 min per run (0.85 Mcells, 38 k steps) | Dmax 7.14 dBi, G 2.83 dBi, realized 2.80 dBi, efficiency **37.1 %**, F/B 17.5 dB, HPBW 86.9° (E, xz) / 73.2° (H, yz) |
| V24 printed dipole 2.4 GHz, W 2 mm, gap 1 mm | 2.3879 GHz (**−0.50 %**), \|S11(f0)\| −26.9 dB | run 2: 2.3986 GHz (−0.06 %), −30.6 dB; L 45.166 → 44.938 mm; ≈ 20 s per run | Dmax 2.04 dBi, G 1.86 dBi, efficiency 96 %, HPBW 81.5° (yz, E-plane), omnidirectional in xz |

Both closed forms meet V23/V24's 2 % criterion; tuning converges in one update. The patch efficiency is
consistent with the transmission-line model: the ratio of its lossy to lossless edge resistance
(118.7 / 321.5 Ω) is 36.9 %, EM 37.1 % — FR4's dielectric loss dominates (efficiency is set at the
centre-frequency conductivity, §8.1). V25 (free-space dipole) is in §8.8.

### 16.7 Bow-tie, Yagi, log-periodic (M21)
- **Bow-tie**: end width W = L/2 unless given, feed width 2 mm; L from the model's resonance; EM tuning as the dipole.
  Model: induced-EMF dipole of the mean strip width (radius W_mean/4) with the length
  Le = L·(1 + 0.56·((W − We)/L)^0.64) and the resistance scaled by (L/Le)^1.25 (end loading). Fitted to the first three
  EM runs below; the last two were not used in the fit. For W = We it is the DIPOLE model.

  | W/L, substrate | EM resonance | model | EM R | model R |
  |---|---|---|---|---|
  | 0.23, FR4 1.6 mm (fit) | 2.258 GHz | +0.4 % | 43.6 Ω | 44.3 Ω |
  | 0.50, FR4 1.6 mm (fit) | 2.256 GHz | +0.6 % | 35.1 Ω | 34.7 Ω |
  | 1.07, FR4 1.6 mm (fit) | 2.372 GHz | 0.0 % | 23.0 Ω | 23.3 Ω |
  | 0.50, FR4 1.6 mm (V36, 2.4 GHz) | 2.382 GHz | +0.8 % | 34.8 Ω | 34.8 Ω |
  | 0.74, Er 3.55 0.8 mm (3.5 GHz) | 3.539 GHz | −1.1 % | 34.4 Ω | 28.9 Ω |

  V36 in EM: |S11| ≤ −10 dB from 2.275 to 2.70 GHz (model 2.275–2.65), Dmax 1.98 dBi, gain 1.86 dBi, efficiency 97 % at
  2.4 GHz. A wide flare lowers R: the match to 50 Ω at resonance gets worse as W/L grows.
- **Yagi** (option `directors`, 0–8): Lr, Ld, Lx, Sr, Sx maximise directivity minus mismatch loss at the port Z at
  f0 (penalty below 12 dB front-to-back); EM tuning scales all lengths and spacings by f_res/f0.
- **Log-periodic** (options `f2`, `tau`, `sigma`, `boom`): Carrel's procedure; f0 = lower band edge, f2 = upper one
  (default 2·f0); L1 = 1.04 × resonant length at f0; number of dipoles from the active-region bandwidth
  1.1 + 7.7(1 − τ)²·4σ/(1 − τ); boom width for the smallest mean reflection over the band. One EM run checks the
  band; there is no tuning loop.
- **EM mesh convergence** (all cells divided by the factor; at 2.4 GHz):

  | | resonance 1× / 1.5× / 2× | R | Dmax | front/back |
  |---|---|---|---|---|
  | V36 | 2.382 / 2.396 / 2.401 GHz | 34.8 / 35.1 / 35.2 Ω | 1.98 / 1.98 / 1.98 dBi | — |
  | V37 | 2.386 / 2.387 GHz / — | 27.5 / 27.6 Ω | 10.56 / 10.54 dBi | 19.3 / 19.8 dB |

- **Board effect in arrays** (M21): the DIPOLE model holds for one dipole on a narrow board (5 mm margin). The same
  45.2 mm dipole (2.4 GHz model, 1.6 mm FR4) resonates in EM at 2.388 / 2.318 / 2.316 GHz with 5 / 15 / 35 mm of board
  around it (−3 %, saturated at 15 mm). Array elements share one wide sheet, so the array model uses ε − 1 of
  1.387·(εeff − 1) for the element currents and 0.457·(εeff − 1) for the coupling (`wires.ARRAY_LOADING`,
  `ARRAY_COUPLING`), both fitted to one run only (first V37, designed without them: 7 % low, 4.5 dBi at 2.4 GHz).
  The self resistance is the coupling integral at one radius (physical length; before 45–50 % too high), and the
  dielectric loss of dipoles and feeder follows from TanD; neither is fitted.
- **V38 (log-periodic 1.5–3 GHz, FR4, designed before these corrections)** in EM: |S11| ≤ −15.3 dB over the band
  (5 MHz grid), Dmax 7.5–8.7 dBi, front/back 14–32 dB, gain 6.0–7.9 dBi (efficiency 70–85 %), beam towards the feed (−x).
  Model against EM in the band: rms |ΔS11| 0.14 before, 0.10 now; its worst |S11| (−9.5 dB) is pessimistic.
  The generator fixes the boom at the simulated 2.391 mm; the wizard would now choose 2.96 mm.
- **Yagis with the corrected model** (designed by the wizard, not used in the fit):

  | at f0 | V37: 4 elements, 2.4 GHz, FR4 1.6 mm: EM (model) | 3 elements, 3.5 GHz, Er 3.55 0.8 mm: EM (model) |
  |---|---|---|
  | resonance | 2.386 (2.392) GHz | 3.415 (3.481) GHz |
  | R at resonance | 27.5 (34.5) Ω | 27.3 (32.3) Ω |
  | \|S11\| | −9.9 (−13.9) dB | −10.2 (−13.4) dB |
  | Dmax, front/back | 10.6 (9.6) dBi, 19.3 (16.8) dB | 8.9 (8.4) dBi, 9.3 (10.5) dB |
  | gain, efficiency | 9.2 dBi, 73 % | 8.7 dBi, 95 % |

  Resonance within 2 %; R is still 20–25 % high, so |S11| comes out 3–4 dB worse than the model says. The Yagi search
  penalises |S11| above −15 dB; EM tuning (`--tune-em`) scales the array but does not change R.

## 18. Transistor matching tool (M22, D38)

`gem.synth.loadpull` (table, targets, source vias), `gem.synth.matching` (networks), CLI `gem match`, GUI
Tools > Transistor matching (`gui/match_wizard.py`).

### 18.1 Load-pull table and targets
GUI: a spreadsheet grid per goal (`qt.Grid`; typing, Tab / Enter, add / remove rows, copy and paste of blocks, unreadable
cells red with the reason). Files and the CLI: text rows `f ; Zs ; Zl [; P [W] ; G [dB] ; eff [%]]` (f in MHz unless a unit is given; `1.6 - j5.8` or
`1.6-5.8j`), optional sections `[power]` and `[efficiency]`. Zs and Zl are the impedances the **board
presents** to gate and drain (the LDMOS / GaN datasheet convention, "looking out" of the device).
- Interpolation: monotone cubic (PCHIP) of the real and imaginary parts, exact at the rows, **no
  extrapolation**. In gaps wider than f2/f1 = 1.25 a warning is issued and Zl uses a load-line model (R
  against Cout, minus a lead inductance, fitted to the rows) plus the interpolated residual.
- Leave-one-out test on BLP9G0722-20 Table 9: rows inside 1810–2110 MHz are predicted within 0.1 dB
  mismatch loss (Zs) and 0.02 dB (Zl); the 880 MHz row (neighbours 740 and 1810) only within 0.6–2.1 dB
  (Zs), 0.8–1.0 dB (Zl; 0.3 dB with the load-line model). The fitted 7.4 Ω agrees with 28 V / 44 W.
- Goal: 0 = maximum-power load … 1 = maximum-efficiency load (reflection coefficients blended).

### 18.2 Source vias
The load-pull data hold for a grounded source. An inductance Ls shared by the gate and drain loops gives
Zl′ = Zl − jωLs(1 + Ig/Id) and Zin′ = Zin + jωLs(1 + Id/Ig), Zs′ = conj(Zin′). |Id/Ig| = √(G·Rs/Rl) from the
power gain, phase assumed −90° (a FET well above its β cut-off): the main effect is the resistance
ωLs·|Id/Ig| added to the input, and the gain lost with it. Without gain data only the reactance is used.
- Ls of n vias (inputs: number, diameter, pitch, rows) lies between two bounds, the nominal value is their
  mean: *equal sharing* (parallel vias with mutual inductance; high) and *posts between plates* (2D sheet
  μ0h with the vias as shorts, transfer inductance gate side → drain side; low). A known value can be
  entered instead. openEMS (`tools/source_vias.py`, 0.3 mm vias, 0.508 mm board, 6 mm pad, mesh 1):

| Vias, pitch | low | openEMS | high |
|---|---|---|---|
| 1 × 5, 1.2 mm | 9.1 pH | 22.9 pH | 30 pH |
| 2 × 5, 1.2 mm | 0.6 | 8.5 | 20 |
| 4 × 5, 0.6 mm (pad half filled) | 6.4 | 19.8 | 23 |
| 4 × 5, 1.0 mm | 0.1 | 4.7 | 16 |

### 18.3 Networks
From the lead: pad line, quarter-wave DC feed (option, below), 1–4 sections (own number
for the output, `sections_out`), Z0 line with a
DC-block capacitor (below). Line widths between the Z0 width (drain current; editable) and 12 mm, width
steps kept within 5:1 where possible (lines only: 17.5; warning above 17.5, the largest ratio checked against EM). Synthesis: global random
search and least squares on a fast ABCD model, then tuning of lengths and capacitors on the GEM circuit
model, capacitors to E24, lengths and widths once more; error = worst mismatch |Γ| over the band. (M16b: the tuning runs to
convergence, up to 25 iterations with 1 % steps; it stopped after 8 before, which left 0.17 instead of 0.03 on a test case.)

**DC feed** (`gem.synth.biasfeed`, D43): a quarter-wave line (80 Ω unless a width is given) on a tee 2 mm (lead pad length) from
the lead.
- RF short at its end: 47 pF to a via, the supply connects at the capacitor's line-side pad; or a radial stub (60°,
  §9.1) whose length gives a short at the band centre behind the tee arm, in line with the feed, the supply leaving
  sideways on a 3 mm line between feed and stub. The layout marks the connection point. The stub's copper stays at least 1 mm
  on the network side of the lead plane, so that it does not run under the transistor's package: the feed is offset sideways
  for that (a jog with two curves when straight, unequal runs in a meander) at the same electrical length.
- Shape: straight, or 2 or 4 parallel runs with curved U-turns on the side away from the device. The runs have the
  quarter-wave electrical length with the curves' kθ (§9.1). Edge gap between runs and to the strip 3H (2H between runs if it
  does not fit otherwise; if that is too long as well: straight, with a warning). **Coupling between the runs is not in the
  circuit model.** The V35 board gets 16 mm high instead of 35 mm with 2 runs.
- Drain current = max(P/efficiency)/VDD of the table; heating of the trace by IPC-2221 (outer layer, an estimate); above 20 K
  a warning with the width that keeps it below. BLP9G0722: 2.6 A, about 48 K on the 0.43 mm default line, 0.73 mm for 20 K.

**DC block** (D47, M25), in series 3 mm from the Z0 port, on pads of the Z0 line's width:
- *Capacitor values* (default 100 pF, 0603): capacitance, package (own choice, apart from the shunt capacitors), ESR (default 0.1 Ω, user 2026-12-27;
  better: the data sheet's value at the design frequency) and ESL beyond that of the body (default 0).
- *S-parameter file* (§6.5): must cover the band. The schematic's value is the fitted capacitance; the export copies the file next to the
  schematic and refers to it by name. The report gives its impedance in the band.
- *None*: the Z0 line ends at the port; with a DC feed a warning says that the supply voltage is on the port.
- Search, tuning and network loss include the capacitor. A reactance above Z0/10 gives a warning.
- CLI: `--dc-block 33p --dc-pkg 0402 --dc-esr 0.08 --dc-esl 0.1nH`, `--dc-file part.s2p` or `--no-dc-block`.

Section styles (`style`, D42):
- `lines` (default): microstrip lines in cascade, rectangular blocks joined by `MSTEP`; two degrees of freedom (W, L) per
  section, L up to λ/2. Many networks of very different length match equally well, so the choice between candidates
  counts one wavelength of board as |Γ| 0.1.
- `caps`: line + shunt capacitor to a via. Shorter, and the match can be corrected on the bench by changing capacitors; but the
  capacitor's body, pads and via limit the accuracy (§18.5) and it carries the RF current.
- `stubs`: line + open stub.

Worst |Γ| in the GEM model, BLP9G0722-20, 1810–1880 MHz, 0.508 mm RO4350B, 20 vias at 1 mm pitch, lines ≤ 12 mm (comparison run
before the length preference; circuit model only, EM check of V39 and V40 below the table):

| Network | input | output |
|---|---|---|
| lines, 1 section | 0.136 (9.5 × 11.1 mm) | 0.101 (7.1 × 17.9 mm) |
| lines, 2 sections | 0.120 | 0.064 |
| lines, 3 sections | 0.125 | 0.061 |
| lines + capacitors, 2 sections | 0.133 | 0.031 |

**EM check of line-only networks (2026-12-27, boards re-synthesised with the M16d stub table; default mesh, sheet copper, no mesh convergence run):** V39 (input, 2 sections) and
V40 (output, 1 section), both with a DC feed of 2 meander runs and a radial stub.

| Example | circuit worst \|Γ\| | EM worst \|Γ\| | mismatch loss (EM) | EM vs circuit |
|---|---|---|---|---|
| V39 input | 0.124 | **0.123** (1810 MHz) | 0.07 dB | 0.011 |
| V40 output | 0.102 | **0.094** (1880 MHz) | 0.04 dB | 0.009 |
| **V39 with DC-block ESR 0.1 Ω (the example since M25)** | 0.123 | **0.122** (1810 MHz) | 0.07 dB | 0.006 |
| **V40 with DC-block ESR 0.1 Ω (the example since M25)** | 0.103 | **0.099** (1880 MHz) | 0.04 dB | 0.007 |

- The M25 rows use the same copper, only with an ESR in C1 (EM with the `newcpu` engine). The remarks below refer to the lossless runs. The wizard's
  own result with ESR in the synthesis is another, equally good V39 (sections 11.94 × 8.17 and 2.24 × 8.34 mm); not checked in EM.
- Both meet the limit of 0.2 as synthesised, without EM tuning: a line-only network has no capacitor bodies, which were the main
  error of V35.
- The match is no test of the DC feed: its high impedance lies across a lead of 2-3 Ω. The feed shows outside the band, in the
  nulls of S21: circuit 0.564 and 3.196 GHz (V39), 0.567 and 3.228 GHz (V40); EM 0.562 and 3.162 GHz, 0.565 and 3.202 GHz
  (circuit +0.4 % and +0.8 to +1.1 %).
- The first design of both boards (synthesised with the stub model before M16d) had a 12.31 mm stub, a short at about 2.01 GHz
  instead of the band centre 1.845 GHz. Now the stub is 13.22 mm, the straight feed lines changed by 0.23 mm, the matching
  sections of V39 by at most 0.01 mm. EM worst |Γ| of the first design: 0.129 / 0.095, so the match did not depend on it.
- S22 of both boards has an artefact at 1.92 GHz (|S22| up to about 0.05 low) in the run with port 2 excited; in V40 that run also
  has a ripple of |S12|²+|S22|² from 0.97 to 1.01 around it. Cause: the DC-block capacitor, see below. S11 comes from the other run and is smooth. |S12 − S21| is 0.003 in
  the band and up to 0.07 at the 3.2 GHz null. Below 0.38 GHz the EM data are invalid (outside the pulse, §8).
- **Cause of the 1.92 GHz artefact (2026-12-27):** the lumped 100 pF DC block is spread over the parallel mesh cells of its body. Edge
  and centre cells swing against each other at 1.92 and 2.71 GHz, the same on both boards; without loss resistance this ringing
  loses only about 6 % of its amplitude in 20 ns. A longer run makes it worse: to −60 dB (up to 10⁶ timesteps, end criterion
  not reached in 3 of 4 runs) the S22 error at 1.92 GHz grows to 0.13 (V39) and 0.38 (V40). With a trial ESR of 0.1 Ω it is gone, the worst-case
  match hardly changes. Reciprocity at the 3.2 GHz null does not improve; its cause is open. Since M25 `C` has an ESR (§6.5) and the examples use it.

  | EM run (newcpu except the first) | V39 worst \|Γ\| | V40 worst \|Γ\| | S22 jump at 1.92 GHz (second difference) V39 / V40 |
  |---|---|---|---|
  | as committed, −40 dB | 0.123 | 0.094 | 0.022 / 0.020 |
  | −60 dB or 10⁶ timesteps | 0.125 | 0.090 | 0.315 / 0.808 |
  | trial ESR 0.1 Ω, −40 dB | 0.122 | 0.097 | 0.004 / 0.001 |

  The trial and the final ESR runs stopped at different timesteps (§8.5); they differ by at most 0.003 in S in the band and 0.024 outside.

A line of 0.35 × the strip width separates every shunt tee from the next width step. Isolated 5.6 pF branch
on a 12 mm line (openEMS): the branch inductance missing in the circuit model without the body term is
0.27 nH without a step, 0.30 nH with the step 4 mm away, 0.47 nH with the step touching the tee.
Isolated wide tees without capacitor (W/H 4.7–23.6; Hammerstad without corrections, the M16b table covers them now) agree with the circuit model within
|ΔS| 0.03 (0.11 for a 3 mm branch on a 12 mm line).

**First V35 design (rejected by EM):** 5.6 pF on a tee touching the 12 → 2.4 mm step: circuit |Γ| 0.03, EM 0.98; the
branch resonance was at 1.85 GHz instead of 2.2 GHz. Both causes above follow from it.

### 18.4 Estimates (no nonlinear simulation)
Output power = table value − k × mismatch loss − network loss, k calibrated on the drop between the table's
power and efficiency loads (BLP9G0722: 1.3–3.2; 1–3 without that data). Input return loss (S11 at the Z0 port, negative
dB) assumes a gate impedance conj(Zs). Gain = table gain − via degeneration − losses − mismatch. Not covered: stability
(needs S-parameters), harmonic terminations, linearity.

### 18.5 EM check (V34, V35)
BLP9G0722-20 table, 1810–1880 MHz, RO4350B 0.508 mm, 2 sections, 20 source vias of 0.3 mm, normal mesh, both
ports to −40 dB. Criterion set before the runs: impedance presented to the device within |Γ| ≤ 0.2 of the target over
the band.

| Case | worst \|Γ\| circuit | worst \|Γ\| EM | mismatch loss (EM) | |
|---|---|---|---|---|
| V34 input | 0.125 | **0.124** | 0.07 dB | met; EM vs circuit 0.026 (before the mesh fix: 0.134) |
| V35 output, as synthesised (4.3 / 2.0 pF) | 0.029 | **0.218** (1880 MHz; 0.074 at 1810) | 0.21 dB | **not met** (limit 0.2); EM vs circuit 0.198 |
| V35 output, tuned on EM (3.6 / 1.6 pF; the example) | 0.081 | **0.049** (1880 MHz) | 0.01 dB | met; EM vs circuit 0.032 |

V35 was repeated on the corrected mesh (§8.3, 2026-12-24). The first run, on the mesh with 8 % wrong copper edges, gave
0.197 and was reported as met in M22; that result is withdrawn. V34 was repeated on the corrected mesh too (2026-12-25).

**With the M16b step and tee tables** (circuit recomputed, EM unchanged): V34 circuit 0.152, EM vs circuit 0.032 (0.026 before);
V35 as synthesised circuit 0.072, EM vs circuit 0.149 (0.198 before); V35 tuned circuit 0.072, EM vs circuit 0.030 (0.032).
Over the whole sweep both are clearly closer to EM (§11). The table above is the state before.

The synthesised V35 in EM is best at 1700 MHz (|Γ| 0.022 to the mid-band target), about 8 % low: the circuit model still
underestimates large shunt capacitors on a wide, low-impedance line (V34 has 1.2 and 0.2 pF, V35 4.3 and 2 pF).
Check such output networks in EM.

**EM tuning of V35 (2026-12-25, one step of space mapping):** the circuit model reproduces the EM impedance of the
synthesised design within |Γ| 0.023 (1.6–1.95 GHz) with C1 × 1.084 and 0.79 mm more length in the second line. With these
two corrections the lines and capacitors were tuned again (standard values): L1 1.895 → 2.294 mm, L2 10.878 → 10.943 mm,
C1 4.3 → 3.6 pF, C2 2.0 → 1.6 pF. Predicted 0.042–0.048, EM 0.049. The corrected circuit predicts at most 0.13 for ±5 %
on both capacitors (not checked in EM). The step was done by script; the tool has no EM tuning loop for matching
networks. `gen_examples.py --match` writes this V35; its V34 is the wizard's present result and differs slightly from
the example file, which was synthesised with the body inductance only (§6.5, "L′ only").
A run takes about 2.5–4 h (timestep 65 fs, ringing over 25 ns).

## 19. Linux package (M23, D44)
`packaging/build_deb.sh [OUT_DIR]` freezes GEM with PyInstaller (`packaging/gem-rf.spec`, entry `packaging/launcher.py`) and writes
`gem-rf_<version>_amd64.deb`:

- `/usr/lib/gem-rf` program, Python 3.10, Python packages, openEMS / CSXCAD and their libraries; `/usr/bin/gem-rf` is a link.
- `/usr/share/gem-rf/kicad` and `/examples`: symbol library and example projects in the same relative places as in the repository.
- Menu entry, icon, licences of all parts in `/usr/share/doc/gem-rf` (with the source commits of openEMS, CSXCAD and fparser).

**Libraries:** C and C++ runtime, X11 / Wayland, GLib, D-Bus and font libraries come from the host (Depends), so that they match the
host's graphics drivers. Built on Ubuntu 22.04, hence glibc ≥ 2.35. openEMS chooses its AVX2 kernels at run time.

**Differences in the frozen program** (`gem.host`): the GUI starts the program itself as child process instead of `python -m gem.cli`;
kicad-cli and pdftoppm get the user's `LD_LIBRARY_PATH`, not the package's; the launcher makes the output line-buffered (the
frozen Python ignores `PYTHONUNBUFFERED`, which the GUI's progress display needs).

**Build checks:** the script stops if a file names the build user's home folder. KiCad is only recommended, not required, because
Ubuntu's own version can be older than 8.

**Check (2026-12-26), clean Ubuntu 24.04 (fake-root sandbox, virtual screen, no KiCad):** apt installs it; V1 in EM (`--fast`) equals the
source version within 5·10⁻¹⁵ in S; far field and field plots of V25 are written; filter, coupler and line tools run; the GUI
runs a circuit simulation from its Run button. On the build machine with KiCad: V9 from the schematic, circuit result
byte-identical. Not checked: other distributions, Wayland sessions, installation with KiCad on a second machine.

**Solver engines (§8.5):** `newcpu` is part of the packaged openEMS. The GPU plugin is not included: it is compiled with NVIDIA's CUDA toolkit
and carries parts of it (D46). The id that ties
a plugin to its openEMS is made anew for every build, so users cannot build one for the package: GPU runs need a source installation
(README). Checked on the build machine, where the plugin's openEMS is the packaged one:
V1 with the frozen program on `newcpu` and on the GPU equals the source version (§8.5).

## 20. Calculators (M27, D48)
### 20.1 RF calculator (`gem.synth.rfcalc`, `gem calc`, GUI Tools > RF calc)
- **Level:** dBm, W, V rms / peak / pp, dBV, dBµV, A rms of a sine wave in a real Z0. **Reflection:** return loss, VSWR, |Γ|, mismatch loss,
  reflected power; also from Z and Z0.
- **Attenuators** between real Z1 and Z2: Pi, tee, bridged tee (Z1 = Z2), minimum-loss L pad. Attenuation and return losses are calculated from
  the resistor values shown (nodal analysis), so the effect of E12 / E24 / E96 values is visible; share of the input power in each resistor.
  The smallest attenuation between unequal impedances is 20 log(√r + √(r−1)), r = Z_high / Z_low.
- **Resistive splitters:** star of n+1 resistors Z0 (n−1)/(n+1), loss 20 log n; delta of three resistors Z0 (2 outputs).
- **LC match:** all networks of at most two L / C between complex load and source (shunt or series part at the load, both signs).

### 20.2 LC matching on the Smith chart (`gem.synth.lcsmith`, `gem calc smith`, GUI Tools > LC / Smith)
A ladder of series and shunt L, C from the port impedance (a constant or a 1-port Touchstone file) towards the target. The value of the active part is the
one whose chart point is closest to the cursor, searched on a logarithmic grid of |X| from 10⁻³ to 10³ of the impedance before the part and
refined between neighbours; this holds for lossy parts (Q of L and C, constant over frequency) too. With snapping, values within 0.045 of
the cursor point are preferred where the path crosses the constant-R or constant-G circle of the target or its reactance / susceptance:
from there one more part reaches the target. Plots: |S11| = |(Zin − Zt)/(Zin + Zt*)| and |S21|² = transducer gain between the port impedance and
Zt*. Export: KiCad schematic with ideal parts (`Pkg=none`) when both impedances are real (PORT Z is real).

Checks (tests): 0 dBm, 2:1 VSWR, 6 dB pads, 75 / 50 Ω pad (5.72 dB, 43.3 and 86.6 Ω) against published values; power balance of every pad;
L match 200 → 50 Ω at 100 MHz (137.8 nH, 13.78 pF); response of a lossy four-part ladder equal to scikit-rf (1e-9); exported schematic simulated by GEM equal
to scikit-rf (2e-4); lossless networks between complex impedances: |S11|² + |S21|² = 1.

## 21. Schematic editor (M28, D49)
`gem.schematic` (no Qt): document, connections, parts. `gem.gui.sch_canvas`, `sch_editor`, `live`: the window. Start: *Edit…* / *New…* in the main
window or `gem edit [file]`.

### 21.1 Document (`gem.schematic.document`)
- The document is the S-expression tree of the `.kicad_sch` file. Items that are not edited are written back as their original text; an edited
  item is replaced as a whole. Undo steps are lists of items.
- Parameters: a value in the Value string is replaced in place, the rest of the string keeps its spelling. A parameter with a field of its own is
  changed there. R, L, C: value in Value, other parameters as fields.
- New symbols come from the GEM library and are embedded in the file as KiCad does; ground is KiCad's `power:GND`. A new schematic also gets a
  `.kicad_pro` and a `sym-lib-table` with the GEM library if the folder has none.
- Moving, turning or mirroring keeps connections: attached wires are re-routed with right angles around pins and wires of other nets
  (elbow, else a grid search); a pin that touched another pin gets a wire. Junction dots are set where three or more ends meet.
  If no free path exists, the elbow is used and may touch another net: the checks and the live response show it.
- Not supported: hierarchical sheets and buses (the file is refused), several units per symbol when drawing.
- Saving is atomic (temporary file, rename). A file changed by another program in the meantime is not overwritten without asking; an unchanged
  document follows the file. KiCad's lock file gives a warning.

### 21.2 Connections (`gem.schematic.netlist`)
Union-find over pins, wire ends, junctions, labels and power symbols, written as KiCad netlist XML and read by the normal importer (§4.2). Wires that
cross without a dot are not connected. This serves live results only; `gem sim` and the main window still read the saved file with `kicad-cli`.

### 21.3 Window
- Parts by category with pictures and search. New parts take the widths, slots, layer and substrate used last in the schematic.
- Every value in a Value string is a field of its own: click to edit, Tab to the next, arrow keys or Ctrl + wheel to step (Shift: fine). The panel on
  the right has one field per parameter with its default; with several parts of one type selected it changes all of them.
- KiCad's keys: W, P, L, T, R, X, Y, M, Del, Ctrl+C/X/V/D/Z/Y. Texts are placed by KiCad's rules, so a drawing looks the same in both programs.

- *Use in GEM* (user 2027-01-02): saves, loads the schematic in the main window, runs `gem check` and `gem layout` as child processes and shows the
  layout. Warnings of both are shown once at the end; an error stops the sequence. An unchanged file that is already loaded is not loaded
  again, so settings changed in the main window stay. While another job runs, the button only says so.

### 21.4 Live tuning
After every change the circuit (model set of the SP symbol) and the layout are calculated in a worker thread that always takes the latest state:
at most 101 points while values change, the whole sweep 0.3 s after the last change. *Tune* gives a slider for a value (±5 to 50 %); parts selected
together share it, e.g. symmetric arms. A reference curve can be kept. A layout that does not close is reported but does not stop the circuit
simulation. EM is not live. Measured on V12, V14, V39: 4 to 15 results per second; V22 (86 symbols): about 1 per second.

Checks (tests): all examples give the same connections, elements, ports and sweep as `kicad-cli`; unedited items are unchanged; a circuit drawn
with mouse events, and move, turn, mirror, delete, copy, labels and ground on it, equal `kicad-cli` after every step; moving the parts of V5, V12,
V14 and V39 to another place keeps their connections.

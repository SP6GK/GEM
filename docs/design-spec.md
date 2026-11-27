# GEM — Design Specification

Status: **draft v0.2** (2026-11-26) — reviewed; M0 in progress.
Working name **GEM** (package/CLI `gem`). Licence: **GPLv3**.

## 1. Goal

An external command-line tool that takes a **KiCad schematic** of a planar RF
circuit (microstrip first, coplanar later) and:

1. parses it into a front-end-independent **Design model**,
2. runs a **circuit simulation** (closed-form models, seconds),
3. generates the physical **layout** from the netlist,
4. builds a **mesh** and an **openEMS** FDTD simulation of that layout,
5. writes Touchstone results and **plots** circuit vs. EM.

Default frequency range: **DC … 3 GHz**. All defaults, tolerances and reference
cases in this document are chosen for that range.

### Non-goals (v1)
- Own schematic editor (KiCad is the front end).
- Nonlinear / harmonic-balance simulation, active device models.
- Lumped components *inside* an EM run (planned: EM–circuit co-simulation, §9).
- Multilayer stackups, stripline, CPW (planned, §12).

## 2. Decisions taken

| # | Decision | Choice |
|---|----------|--------|
| D1 | Front end | KiCad schematic (`.kicad_sch`), tool runs externally |
| D2 | Parameter entry | Symbol **Value** field string, e.g. `W=3.05mm, L=20mm` |
| D3 | Layout direction | Explicit: start at Port 1 heading +x; only bends/tees change direction. Schematic drawing geometry is ignored |
| D4 | Naming | ADS convention: `TLIN` = ideal line (circuit only), `MLIN`/`MBEND`/… = physical microstrip |
| D5 | Substrate | `MSUB` pin-less symbol on the schematic |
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

## 3. Architecture

```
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
gem layout design.kicad_sch          # layout → preview window + SVG/PNG/GDS (+ KiCad footprint later)
gem sim    design.kicad_sch --circuit | --em | --both   (default --circuit)
gem plot   a.s2p [b.s2p ...]         # overlay plots
```
Common flags: `--yes` (skip the EM confirmation prompt), `--no-show` (headless:
write PNGs, open no windows — used by tests and agents), `--fast` (EM smoke
mode, §8.3).
Any command also accepts a `design.gem.json`. CLI flags override EMSETUP/SP
values. Outputs go to `<schematic-name>.gem/` next to the schematic (§10).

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

Substrate(name, er, h, t, tand, cond, rough)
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
| `SP` | – | Start=10MHz, Stop=3GHz, Step=10MHz *or* Points, Model=hammerstad (`hammerstad`\|`ideal`, §9.1) | – | – |
| `EMSETUP` | – | see §8.6 | – | – |
| `PORT` | 1 | **Num**, Z=50Ohm | reference plane marker (§6.4) | reference port, ground-referenced |
| `MLIN` | 1,2 | **W**, **L**, Subst | rectangle | skrf `MLine`: Hammerstad–Jensen + Kirschning–Jansen dispersion, conductor/dielectric loss |
| `MBEND` | 1,2 | **W**, Angle=90 (signed, +left, 0<\|A\|≤90), Miter=0 (0…0.95) | corner kite, optional miter | 90°: Gupta square corner / mitred bend (L–C–L), blended linearly in Miter 0…0.5; other angles: centreline line |
| `MCURVE` | 1,2 | **W**, **Angle**, **Radius** (centreline) | arc | MLIN of length R·\|θ\| (approximation, documented) |
| `MTAPER` | 1,2 | **W1**, **W2**, **L** | trapezoid (linear taper, centre-aligned) | cascade of ≥20 MLIN sections, each ≤ λg/50 at f_stop |
| `MRSTUB` | 1 | **Wi** (feed width), **L** (input edge → outer arc, on axis), Angle=60 (sector, 0<A<180) | sector, input = straight edge of width Wi | March radial line (Bessel J/Y) with effective radii (qucsator msrstub) |
| `MSTEP` | 1,2 | **W1**, **W2** | none (lines abut, centre-aligned) | Gupta (Gupta–Garg–Bahl) step: L1–C–L2 |
| `MOPEN` | 1 | **W** | none | Kirschning–Jansen–Koster open-end ΔL → shunt C |
| `MGAP` | 1,2 | **W**, **S** | none (pins S apart) | Kirschning–Jansen–Koster gap π-network |
| `MTEE` | 1,2,3 | **W1**, **W2**, **W3**, Flip=0 | junction rectangle | Hammerstad T-junction (transformers, shunt B, arm lines) |
| `MCROSS` | 1..4 | **W1**..**W4** | junction rectangle | Gupta/Wheeler cross, Er-corrected (qucsator) |
| `MCLIN` | 1..4 | **W**, **S**, **L**, Flip=0 | two rectangles | Kirschning–Jansen coupled microstrip (even/odd), KJ 1984 dispersion |
| `MVIA` | 1 | **D** (drill), Pad=2·D | pad + PEC cylinder to ground | Goldfarb–Pucel L + R |
| `TLIN` | 1,2 | **Z**, **E** (deg), **F** | **not allowed in layout/EM** | ideal line |
| `R`/`L`/`C` | 1,2 | KiCad value | **not allowed in EM (v1)** | ideal lumped |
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
  (or any element in circuit-only mode).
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
- Dielectric loss: `kappa = 2π·f_tand·ε0·Er·TanD` with `f_tand` = SP centre
  frequency. **Exact at that frequency only**: the conductivity gives a nearly
  frequency-independent attenuation, so EM overstates dielectric loss below
  f_tand and understates it above (V1: 0.22 dB vs 0.02 dB circuit at 100 MHz,
  0.30 vs 0.49 dB at 3 GHz). See §13 open question 3.
- Vias: PEC cylinder z∈[0,H], pad polygon on top metal.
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
- Neighbouring cells grow by ≤ **1.5×** (`SmoothMeshLines`).
- Collect fixed lines from all polygon edges, pin planes, port planes and via
  extents, then smooth; report cell count and estimated timestep before
  running.
- A **smoke mode** (`--fast`: MeshRes=10, coarse edges, end crit −20 dB) for
  tests and quick looks.

### 8.4 Ports
- Each PORT gets a **numerical port section outside its reference plane**: a
  uniform strip of the pin width, length 12·H, from the reference plane to the
  domain edge (`AddMSLPort` box). Its outer 8 cells lie in the PML (matched
  termination), the excitation is 10 cells in, the voltage/current probes 3·H
  before the reference plane.
- The probes give the line's impedance Z_L and complex propagation constant γ
  (exact even with standing waves). V and I are transformed with Z_L and γ
  over the remaining 3·H to the **PORT location**, then split into power
  waves with the PORT `Z`. Reported S-parameters are therefore referenced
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
- End criterion −40 dB energy decay (default), max timesteps cap with a
  **non-convergence warning** in results.
- `Excite=all` (default): one run per port → full S-matrix. `Excite=1`: only
  the first column (faster for 2-ports when reciprocal/symmetric).
- Runs in `<name>.gem/em/port_<n>/`; uses all CPU cores.

### 8.6 EMSETUP parameters
`MeshRes=20, GapCells=4, Margin=10·H, AirTop=15·H, Boundary=PML8|MUR, EndCrit=-40dB,
MaxTS=1e6, Metal=sheet|thick, Losses=1|0, Excite=all|<n,...>,
Ftand=auto`. Absent symbol → all defaults.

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
| MSTEP | Gupta: shunt C at the step, series L split by the per-unit-length L of the two lines; C and L clamped ≥ 0 (the fits go negative for W_wide/W_narrow ≲ 1.3, i.e. the step is negligible there) |
| MBEND 90° | Gupta square corner (Miter=0) and mitred bend (fit for Miter≈0.5): series L – shunt C – series L, no line length; for 0<M<0.5 C and L blend linearly; M>0.7 noted as extrapolation |
| MBEND ≠90° | no model: ideal centreline line, with an info note |
| MTEE | Hammerstad: arm lines W3/2−d_a, W3/2−d_b, max(W1,W2)/2−d_2 (reference-plane displacements), turn ratios Ta², Tb², shunt susceptance Bt |
| MCROSS | Gupta/Wheeler cross with qucsator's asymmetric widths and Er correction (fit for Er=9.9, scaled by Z0/√εeff ratio); fit range 0.3 ≤ W/H ≤ 3 |
| MCLIN | as "ideal" plus Kirschning–Jansen (1984) dispersion of even/odd εeff and Z0. Deviation from qucsator: P1 of the even/odd εeff dispersion uses the single-line form `0.27488 + (…)·u` (qucsator has `0.27488 · (…)·u`); with it both modes reduce to the single-line dispersion for S→∞ (tested). Impedance dispersion uses the single-line Z_L(f), εeff(f) of width W. |
| MCURVE | MLIN of length R·\|θ\| (no curvature correction) |
| MTAPER | same in both sets: cascade of uniform MLIN sections |
| MRSTUB | same in both sets: March radial line, input impedance at r_ie of a radial line open at r_oe; r_ie from the thickness-corrected feed width, r_oe with the circular-disc fringing correction √(1 + 2H/(π εr r)(ln(πr/2H) + 1.7726)) (with εr, Wheeler/Shen; qucsator's "Giannini" variant omits εr); εeff of a line as wide as the mean chord; parallel-plate conductor loss + dielectric loss |

Gap model accuracy (M6): KJK Cs is 3–65 % *below* converged openEMS over the
table (U-shaped in S/H: closest near S/H≈0.2–0.4, worst for narrow lines on
low Er and for S/H→0.05 or 1). The table reproduces 10 independent off-grid
EM points within +3.8/−1.9 % (8 of 10 within 1.3 %); KJK misses them by
−10…−41 %. The shunt part could not be extracted better than ±10 fF (it is a
small part of S11≈−1 and follows the ripple of the measured port-line
impedance), so KJK C1/C2 are kept; EM says they are too large (e.g. 7 vs
20 fF at the V7 geometry) and can go negative for S/H→0 (missing strip
capacitance between the reference planes).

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
| MVIA | Goldfarb–Pucel inductance to ground |
| MCLIN | Kirschning–Jansen static even/odd Z0 and εeff (Hammerstad–Jensen εeff), no dispersion; conductor loss of an isolated line of width W for both modes, dielectric loss per mode |
| TLIN, R, L, C, SnP | ideal line, ideal series lumped elements, interpolated Touchstone |

Verified by tests: Hammerstad–Jensen vs scikit-rf; Kirschning–Jansen coupled
lines vs an independent 2-D finite-difference field solver (Z within 2 %,
εeff within 1 %); exact TEM coupled-line case; port ordering/impedances.

- **Future EM–circuit co-simulation** (not v1): an EM run may contain
  *internal ports* at lumped-component pads; the EM result becomes an N-port
  `SNP`-like block inside the circuit, and lumped/active models attach to it.
  The Design model already allows this (an EM region = subset of elements).

## 10. Outputs

```
<name>.gem/
  design.gem.json      resolved Design model
  check.txt            netlist summary + warnings
  layout.svg / .png    preview (§7.1): refdes, pin markers, port planes
  layout.gds           (optional)
  mesh_xy.png          mesh overlay on layout (visual review)
  circuit.sNp
  em.sNp               + em/ run directories, em_log.txt (cells, timesteps, convergence)
  plots/  s_params.png (|S| dB + phase), smith.png; circuit and EM overlaid when both run
```

## 11. Validation (reference cases, all ≤ 3 GHz)

Substrate for all unless noted: FR4, Er=4.4, H=1.6 mm, T=35 µm, TanD=0.02.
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

Circuit models are additionally unit-tested against published values /
qucsator where available.

**Results (M5, 2026-11-27)** — openEMS at default settings (PML8, MeshRes 20,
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
| V7 | \|S21\| @1 / 3 GHz | open | KJK (M5): −24.8 / −15.6 dB; EM table (M6): −23.46 / −14.32 dB | M6 mesh: −23.71 / −14.59 dB (GapCells 4), −23.85 dB converged (sheet) | M5: 1.0 dB low (Cs 12 % low). M6: within 0.12 dB of converged EM + thickness term (circuit includes 35 µm copper, default EM is sheet: +0.27 dB) |
| V8 | notches | 1.303 (−3.2 %) / 1.907 GHz (−6.5 %) | 1.347 (0.0 %) / 2.030 GHz (−0.4 %) | 1.347 / 2.039 GHz | pass |
| V9 | radial-stub notch (M6) | 1.944 GHz (−9.1 %, ideal tee) | 2.131 GHz (−0.4 %) | 2.140 GHz | pass (March model); notch depth −28 vs −33.5 dB (EM dielectric loss, §13 Q3) |
| V10 | taper pair: S11 peak / max, S21 phase @3 GHz (M6) | — | 1.187 GHz / −7.0 dB / −451.6° | 1.188 GHz / −7.1 dB / −460.0° | pass on S11; phase 1.9 % short (0.5 % from sheet vs 35 µm copper, 1.4 % unexplained: narrow-line εeff or taper staircase) |
| V11 | 90° MCURVE R=6 mm (R/W≈2) S11 @1.5 / 3 GHz, S21 phase (M6) | — | −52.7 / −46.7 dB, −393.1° | −29.9 / −29.0 dB, −393.4° (3× mesh; 1×: −29.5 / −26.5 dB) | phase pass (0.3°); EM reflection ≈ −29…−30 dB is not in the MCURVE line model (curvature changes the local impedance) |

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

## 12. Roadmap

| M | Content | Exit criterion |
|---|---|---|
| M0 | venv, openEMS build with Python bindings, verify kicad-cli netlist contents | openEMS Python MSL example runs; netlist shows MSUB/SP |
| M1 | Symbol library, value parser, netlist importer, Design model, `gem check` | `examples/V1..V6` import with correct params & nets |
| M2 | Element geometry + placer + SVG/PNG/GDS | V1–V6 layouts visually approved by the user |
| M3 | Circuit engine + element models | V1–V6 circuit S-params plotted; model unit tests pass |
| M4 | Mesher + openEMS builder + MSL ports + runner | V1 passes — **done**: port-line Z0 within 0.1 %, εeff within 1.5 % of Hammerstad–Jensen; S21 phase within 0.5 % |
| M5 | "hammerstad" discontinuity models, validation suite V1–V8, overlay plots | All pass or deviations explained — **done**: resonances within 1.3 % of EM; known deviations: gap Cs ≈ 10 % low, bend phase, EM dielectric loss |
| M6 | MTAPER, MRSTUB, 90° MCURVE example; gap-aware EM mesh; EM-fitted MGAP Cs; `Metal=thick` option | V9–V11 circuit vs EM; gap model within 0.3 dB of converged EM over the fitted range — **done**: off-grid Cs within 3.8 % (KJK −10…−41 %), V7 within 0.05 dB of thick-metal EM |
| M7 | Lumped R/L/C in layout and EM (pads + openEMS lumped element), mixed lumped/microstrip examples (Wilkinson, coupled-resonator filter); EM-characterised MCURVE correction | Circuit vs EM for the mixed examples; MCURVE S11 within 2 dB of converged EM |
| M8 | KiCad footprint export | Generated footprint imports into pcbnew |
| later | CPW/CPWG (+via fence), EM–circuit co-sim with lumped parts, multilayer, sweeps/optimisation, PySide6 GUI, nonlinear (Xyce/qucsator) | — |

M3 and M4 can run in parallel after M2.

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
3. EM dielectric loss over frequency (§8.1): decided 2026-11-27 to keep the
   single-frequency conductivity for now (exact at `Ftand`); revisit when loss
   accuracy matters.
4. ~~Gap model~~ — resolved in M6: EM-characterised Cs table + thickness
   term (user chose the EM-fitted correction). **Deferred (user,
   2026-11-27):** the shunt C1/C2 are still KJK (EM indicates they are too
   large, e.g. 7 vs 20 fF at the V7 geometry). Planned method: end-coupled
   λ/2 resonators (as Kirschning et al. measured) — resonance frequencies
   are insensitive to the de-embedding noise that defeats the S11 extraction.
5. Bends ≠ 90° and 90° bends with Miter outside 0…0.7 have no closed-form
   model yet (centreline line / extrapolation). Not needed for now (user,
   2026-11-27).
6. ~~EM metal thickness~~ — decided 2026-11-27: default stays sheet (zero
   thickness); `Metal=thick` / `--metal thick` is the precise option (§8.1).
   Default comparisons carry the sheet offset (V1 phase 0.3 %, V7 +0.27 dB);
   thick costs ≈1.3–1.8× run time (35 µm z cell).
7. MCURVE has no curvature model; EM shows −26…−30 dB reflection for R/W≈2.
   User decided 2026-11-27: add an EM-characterised correction (M7).

# GEM — agent instructions

External Python tool: KiCad RF schematic → Design model → circuit sim (scikit-rf)
and layout → mesh → openEMS → Touchstone → plots.
**`docs/design-spec.md` is the source of truth.** Read the relevant section before
changing behaviour; if code must deviate, update the spec in the same change and
tell the user.

## Working mode
- The user supervises direction and owns RF/physics judgement. Ask them
  engineering questions (model choice, tolerances, conventions); decide software
  structure yourself.
- Work milestone by milestone (spec §12). Finish a milestone's exit criterion
  before starting the next; report results with evidence (test output, plots).
- Never claim EM or model accuracy without a comparison against a reference
  case (spec §11). Report deviations honestly.

## Conventions
- Python ≥ 3.10, project venv at `.venv/`. Never use system site-packages.
- Units: SI everywhere inside the code. Conversion only in the value parser /
  importer and in user-facing output (mm, GHz, dB, degrees).
- One element type = one module in `src/gem/elements/` implementing the
  interface in spec §6.1. Engines must not special-case element types.
- Local element frame: pin 1 at origin, travel +x, +y = left (spec §6.1).
- Errors name the reference designator and the offending parameter.
- Dataclasses, type hints, no heavy frameworks.

## Environment (set up in M0, 2026-11-26)
- KiCad 10.0.8, `kicad-cli` on PATH.
- openEMS built from source: source `~/opt/src/openEMS-Project`, install
  `~/opt/openEMS` (binaries + AppCSXCAD). Python bindings `CSXCAD`/`openEMS`
  are installed **in `.venv`** — always run with `.venv/bin/python`.
- Reference for MSL ports: `~/opt/src/openEMS-Project/openEMS/python/Tutorials/MSL_NotchFilter.py`
  (port box spans the feed line, `MeasPlaneShift`, `FeedShift`).
- Headless runs: `MPLBACKEND=Agg`, never launch AppCSXCAD.

## Commands
- Tests: `.venv/bin/python -m pytest -q`
- Check a schematic: `.venv/bin/gem check <file.kicad_sch>`
- Layout (headless): `.venv/bin/gem layout --no-show <file.kicad_sch>` → `<name>.gem/layout.png` and KiCad footprint/symbol in `<name>.gem/kicad/`
- GUI: `.venv/bin/gem gui [file.kicad_sch]` (runs `python -m gem.cli …` as a child process; logic in
  `gem/gui/model.py|progress.py|markers.py`, tested without Qt). Qt (PySide6, D41): theme, `Var`
  bindings and widget helpers in `gem/gui/qt.py`, wizard base `gem/gui/toolwindow.py`; only `gem/gui/` may import Qt.
  Window tests run off-screen (fixture `gui` in `tests/conftest.py`).
  Screenshot for review: `QT_QPA_PLATFORM=offscreen`, then `widget.grab().save("out.png")`.
- Multi-conductor coupled lines (M12, spec §9.2): `gem.circuit.mtl` (MoM C/C0 + modal MTL, per-mode KJ
  dispersion), elements `MCLIN3..MCLIN24` in `gem/elements/mclinn.py`. Coupled-resonator filters (hairpin,
  interdigital) in `gem.synth.arrays` (Array representation in `synth/chain.py`, extraction helpers in
  `synth/resonator.py`; Dishal in-place steps + final least-squares tuning on the circuit model — user decision,
  D20 amended). Hairpin U-turns are MCURVE (square MBEND model has no length, §13 Q11).
- Filter wizard limit-mask mode (M14, spec §14.8): `gem.synth.mask` (parse_mask, analyse, centre, search,
  candidate_table); quick synthesis `F.synthesize(..., quick=True)` skips physical stub solves (Builder.solve_stub);
  resonator arrays give `ideal_only`; `Implementation.mask_options` for mask-derived options. Search uses the ideal
  model, verification the GEM lossy model (user decisions D24). A full automatic bandpass search takes ~45 s.
- S-parameter colours: always `gem.trace_colors.trace_color(i, j)` (fixed per trace, S11 blue, S21 orange; user
  decision, spec §10), never by position in the list of visible traces
  (exception: a color the user picked for a measured file, line style then per S-parameter).
- Coupler wizard (M15, spec §15): `gem.synth.coupler` (Wilkinson / branch-line / rat-race / coupled lines, trees,
  star), GUI `gem/gui/coupler_wizard.py`, CLI `.venv/bin/gem coupler --type … --f0 … [--coupling dB | -n N --weights]`.
  Designs are `chain.Chains` (rows joined by net labels, `GND` label = ground, multi-port `Board.ports`). Loops are
  closed with `Phys.solve` against `place(design, closures=[])`; loop-closing straights use `mlin(..., fine=True)`
  (0.1 um in the netlist, others 1 um) or the schematic will not close. Examples: `tools/gen_examples.py --couplers`.
- Antennas (M18, spec §6.6, §8.8, §16): EMSETUP `Ground=board|none` switches EM to an open board
  (`gem.em.openboard`: finite substrate, bottom copper z=0, PML on 6 faces, lumped ports — edge port on a
  line pin at the board edge, gap port on a gap pin; NF2FF box). Far field `gem.em.farfield`
  (`em/farfield_P<n>.npz`, PNGs in `<name>.gem/antenna/`, GUI tab "Radiation"). Elements `PATCH`, `DIPOLE`
  in `gem/elements/antenna.py` (`gap_pins`, `ground` class attributes; `LocalGeometry.bottom` = B.Cu).
  Wizard `gem.synth.antenna`, CLI `.venv/bin/gem antenna --type patch|dipole --f0 2.4GHz [--tune-em]`,
  GUI `gem/gui/antenna_wizard.py`. Examples V23–V25: `tools/gen_examples.py --antennas`.
  Patch EM run ~5 min (0.8 Mcells), dipole ~20 s. FD dumps need `over_sampling=4` (bare Nyquist is wrong near f_max).
- Antennas part 2 (M21, spec §16.7): `BOWTIE`, `YAGI`, `LPDA` in `gem/elements/antenna.py`, coupled dipoles in
  `gem.circuit.wires` (board factors `ARRAY_LOADING`/`ARRAY_COUPLING` fitted to EM, loss from TanD). A wide board lowers
  a dipole's resonance by 3 %: judge element models with the board they will sit on. Examples V36–V38; EM runs ~4 min
  (bow-tie), ~20 min (Yagi), ~1 h (log-periodic, 1.7 Mcells) with 3-4 threads on a loaded machine.
- Stripline / multi-layer (M19, spec §5.2, §6.7, §8.9, §9.3): `STACKUP` symbol -> `gem.stackup.Stackup`
  (Substrate.stackup); 2D cross-section solver `gem.circuit.cross2d` (FD Laplace; disk cache ~/.cache/gem/cross2d,
  bump SOLVER_VERSION when _solve changes); elements S* in `gem/elements/stripline.py` (geometry = M* on `Layer`;
  `LocalGeometry.layers`, `PinFrame.layer`, `LayerVia`); EM `gem.em.stackup_em` (solid copper, port sections solid,
  `gem.em.ports.AsymStripLinePort` between two planes). Examples V26-V30: `tools/gen_examples.py --striplines`
  (coupled sections solved with the 2D solver: slow the first time, cached afterwards).
- Grounded CPW (M20, spec §6.8): elements CPW* in `gem/elements/cpw.py` (geometry from centreline buffers, side
  grounds = `LocalGeometry.ground_polys`, fence vias `Via.fence`, defaults via `ElementType.layout_params`); line
  model = cross2d with grounded strips (`Strip.ground`); EM: thick copper automatic (`thick_metal`), CPW ports
  (openEMS CPWPort + port-section walls), fence posts = drill-size PEC boxes with one mesh line inside
  (`openems._fence_lines`). Examples V31-V33: `tools/gen_examples.py --cpw`.
- TX line calculator (M20b, spec §9.4): `gem.synth.txcalc`, CLI `.venv/bin/gem txline --type microstrip|stripline|cpwg
  (--z0 50 | --w 1mm) [--s] [--f 2GHz] [--e 90 | --l 10mm]`, GUI Tools > TX line calculator (`gem/gui/txline.py`).
- Transistor matching (M22, spec §18): `gem.synth.loadpull` (datasheet table, interpolation, source-via inductance bounds),
  `gem.synth.matching` (line + shunt C / line + stub networks, 1-4 sections, tuned on the GEM model); CLI
  `.venv/bin/gem match --table FILE --f 1805MHz-1880MHz [--sections N] [--style lines|caps|stubs] [--vias N --via-d D | --ls L]`,
  GUI `gem/gui/match_wizard.py` (load-pull grid `qt.Grid`). Default style `lines` = rectangular sections in cascade (D42), `caps`,
  `stubs`; `--sections-out` for the output. DC feed `gem.synth.biasfeed` (`--bias-w`, `--bias-end cap|radial`, `--bias-runs 0|2|4`, `--vdd`). V34/V35 are `caps`. Examples V34/V35: `tools/gen_examples.py --match`, lines only V39/V40: `--match-lines`. `tools/source_vias.py`: EM check of
  the via inductance. Zs/Zl are the impedances the board presents to the device.
- Stripline / CPWG discontinuity tables (M19b, spec §9.5): `tools/disc_sweep.py sl|cpw docs/data/{sl,cpw}_em.json --refine 1`
  (resumable, 4 cases at a time), `--analyse FILE`, `--emit sl FILE src/gem/circuit/sl_table.py`; lookup `gem.circuit.disc`.
  Stop a sweep by process group: killing only the parent leaves its workers running.
- EM threads per run: environment variable `GEM_EM_THREADS` (default all). On this machine (i5-12600K) openEMS is limited by cache and
  memory bandwidth, not cores: run cases one after another with 8 threads (small case 370 MC/s; 4 side by side with 3 threads 112 in
  total; a 1.6 Mcell board 100). Never SIGSTOP a run started with `&` + `wait`: the shell exits and the run is lost.
- EM solver engines (M24, spec §8.5): `gem.em.engine.run_fdtd` is the only place that calls `fdtd.Run` for a simulation; `--engine
  standard|newcpu|gpu`. GPU plugin: `tools/build_gpu_plugin.sh OUT_DIR`, then `OPENEMS_PLUGIN_PATH=OUT_DIR`. The end criterion is
  checked every few seconds of run time: compare engines or meshes at equal timesteps (`--set 'EM: MaxTS=…, EndCrit=-200'`).
- Capacitors (M25, spec §6.5, §18.3): `C` has `ESR` and `File` (Touchstone of the real part, `gem.circuit.measured`: circuit = measured
  impedance, EM = fitted series R-L-C via `layout_params`). An element's `layout_params` may return `_notes` (list of texts): the placer reports them.
  Matching tool: `--dc-block/--dc-pkg/--dc-esr/--dc-esl`, `--dc-file`, `--no-dc-block`. A lossless 100 pF chip rings inside its EM model
  (1.92 GHz in V39/V40): give large capacitors an ESR.
- Measured data (M26, spec §10.1): `gem.overlay`, CLI `--measured FILE[@PORTS]`, GUI Display > Measured data (own color per file possible). `write_touchstone` keeps unequal PORT
  impedances as comments (read by skrf): never write a mean reference again.
- Schematic editor (M28, spec §21): `gem.schematic` (`sexpr`, `document` with undo, `netlist` in-process connections, `palette`), no Qt; window
  `gem/gui/sch_editor.py`, `sch_canvas.py`, `live.py` (CLI `gem edit`). Items are never changed in place: `Document._edit(node)` first, `memo` caches by
  item. After any change to editing or connections run `tests/test_schematic.py` (compares with kicad-cli) and `tests/test_sch_editor.py`.
- Calculators (M27, spec §20): `gem.synth.rfcalc` + `gem/gui/rfcalc.py` (CLI `gem calc`), LC matching on a live Smith chart `gem.synth.lcsmith` +
  `gem/gui/lcsmith.py` (`Layer` = curves over a cached background; a full redraw is too slow for the mouse), drawings `gem/gui/circuit_view.py`.
- The GPU plugin must not be committed, packaged or published (CUDA runtime inside, D46); `build/` is ignored by git.
- `report.lossless()` keeps Er(f) of an MSUBW only for direct circuit calls; through a netlist the
  MSUBW is rebuilt from its text (TanD=0 -> no dispersion). Check wizard designs on an MSUB with Er(f0).
- Filter wizard (M11, spec §14): `gem.synth` (prototype, mstrip, chain, filter, lowpass/highpass/bandpass/bandstop,
  report), GUI `gem/gui/filter_wizard.py`; CLI `.venv/bin/gem filter --list | --type bp --impl hairpin --f0 2GHz --bw 10% …`.
  Closed-form corrections only (user decision); stubs on tees are solved against the MTEE model (`mstrip.solve_stub`).
  Schematic writer `gem/kicad_sch.py` (moved from tools; `avoid=True` for wizards keeps texts apart).
- Footprint check in KiCad: `/usr/bin/python3 tools/kicad_fp_drc.py <lib>.pretty <name>` (system python has `pcbnew`;
  pads must be in net-tie groups or footprint copper graphics count as shorts).
- Circuit sim (headless): `.venv/bin/gem sim --no-show <file.kicad_sch>` → `circuit.sNp`, `plots/`
- Overrides without editing a schematic: `--set 'SP: Stop=6GHz' --set 'SUB: Type=MSUBW' --set 'TL1: L=20mm'`
  (API `gem.options.apply_overrides`, shared with the GUI); `gem list [TYPE]` shows parameters.
- EM (headless): `.venv/bin/gem sim --em --yes --no-show [--fast] <file>`; openEMS logs in `<name>.gem/em/port_N.log`.
- EM fields (3D results, M17): add `--fields on|"2GHz 2.4GHz"` (EMSETUP Fields) → `<name>.gem/em/fields.json` +
  `port_N/{Jcu,Esub,Eair}.h5`, PNGs in `<name>.gem/fields/`; read with `gem.em.fields.load`; GUI tab "3D results".
  `--animate` (EMSETUP Animate=1) adds GIFs over one RF cycle (`fields.write_animations`, ~1 MB each), computed
  from the phasors (Re{F e^jwt}); the GUI tab plays the same without GIFs. View GIF frames with `convert -coalesce`.
- Never stash or overwrite the user's edits in `examples/`; read committed versions with `git show HEAD:<path>`.
- Circuit model sets vs EM (needs `em.sNp` from `gem sim --em` in each example):
  `.venv/bin/python tools/validate_models.py [--plots]` → table + `<name>.gem/models/`.
- Gap EM characterisation (~30 min): `.venv/bin/python tools/gap_sweep.py docs/data/gap_em_sheet.json`,
  then `tools/gap_sweep.py --emit docs/data/gap_em_sheet.json src/gem/circuit/gap_table.py`.
  Shunt C of a gap cannot be extracted reliably by de-embedding (S11≈−1); Cs (from Y21) can.

## openEMS pitfalls (learned in M4)
- `FDTD.Run()` chdirs into the sim dir and `cleanup=True` empties it: use absolute paths, keep logs outside.
- MUR boundaries and DC content in the pulse stall the energy end criterion: default PML everywhere, pulse 0.1-1 f_max.
- `SmoothMeshLines` does not limit the ratio of neighbouring cells below its max. cell: use `openems.smooth_lines`
  (M19b; before, narrow strips next to wide ones were up to 15 % off in Z0).
- Never let a mesh line split the cell that holds a copper edge (C 4-14 % high, M19b): add lateral lines only through
  `openems.lateral_lines`; `tests/test_mesh.py`. Quick check of any mesh change: stripline eps_eff must equal Er.
- Characterisation sweeps: check placement diagnostics (shorts!) and use each case's own port-line beta
  (`disc_sweep.py --reextract` evaluates saved probe files again in seconds).
- Via fences make openEMS' default timestep 4x too small: designs with fence vias use `SetTimeStepMethod(1)` (CFL).
- Tight gaps set the smallest cell and therefore the timestep: they dominate run time.
- A passive MSL port is matched to its *line* impedance (PML), not to the PORT Z: build S
  with line-referenced waves and renormalise (fixed in M7). Validate any port change on a
  non-50 Ω line between 50 Ω ports: |S11|²+|S21|² must be 1.
- Port line data (Z, gamma) of a port isolated from the excited one is noise: average runs power-weighted
  (`openems._line_mean`, spec §8.4), keep the excited port's own line for its own plane shift. One-point spikes in S
  of a multi-port are the symptom. `simulate(..., reuse=True)` re-evaluates saved probe files in seconds, but only if
  they were made with the present mesh: `docs/data/tee_em_runs` is still the M16 mesh, older than `tee_em.json`.
- Via EM characterisation (M13, ~25 min at refine 2): `.venv/bin/python tools/via_sweep.py docs/data/via_em.json
  --via-cells 4 --refine 2`, then `--emit docs/data/via_em.json src/gem/circuit/via_table.py`. A via ending a
  line is a 1-port with |S11|~1: never de-embed with the excited port's own line measurement (biased, glitches
  at standing-wave nulls) - the tool uses raw v/i + a separately simulated matched line (`--reextract`
  recomputes from saved raw data). EM vias need the pad rule (`ViaCells`, spec §8.3): thin vias were 35 % low.
- MVIA's circuit model needs the attached line width: `CircuitContext.attached_widths` (engine, generic);
  wizard extraction circuits pass it in `arrays.to_ckt`; synthesis uses `mstrip.via_inductance(sub, d, w)`.
- Regenerate symbol library: `.venv/bin/python tools/kicad_symbols.py`
- Regenerate examples: `.venv/bin/python tools/gen_examples.py` (overwrites in place)
- KiCad symbol placement: rotation is applied first, then mirror (sheet axes);
  `tools/gen_examples.py` `Sch._xform` follows that (fixed in M7).
- MTEE EM characterisation (M16, M16b; 126 + 12 cases, ~5 h): `.venv/bin/python tools/tee_sweep.py docs/data/tee_em.json`, the same
  with `--wide` (main lines W/H 12, 24), then `--emit docs/data/tee_em.json src/gem/circuit/tee_table.py`. Fits reference-plane shifts
  and a mutual inductance branch - main arms. Judge EM vs circuit for curved layouts at mesh refine 2: refine 1 makes curves ~3 % long.
- MSTEP EM characterisation (M16b, 108 cases): `tools/step_sweep.py docs/data/step_em.json`, then
  `--emit docs/data/step_em.json src/gem/circuit/step_table.py`.
- Judge a junction model with the same copper in EM and circuit: default EM copper is a sheet, the circuit has T. That alone is 2 % in
  the cutoff of V13/V15. Set `Substrate.t = 1e-7` in the circuit or `Metal=thick` in EM. A better fit of isolated junctions is no
  proof: check all V cases (a node tee model fitted better and made five of them worse). Clamped table ends can be worse than no table.
- Partial EM excitation (`excite` not all ports) leaves S referenced to the measured port-line impedances
  (`net.z0`): with non-50 Ω port lines compare against the circuit renormalised to `net.z0`, not 50 Ω.
- MBEND EM characterisation (M16c, 72 cases, ~1.8 h): straight lines first, `tools/step_sweep.py docs/data/bend_em_thru.json --refine 2 --jobs 1
  --threads 8 --points "u,u,er;..."`, then `tools/bend_sweep.py docs/data/bend_em.json --refine 2 --jobs 1 --threads 8`, then `--emit
  docs/data/bend_em.json src/gem/circuit/bend_table.py`. The calibration lines must have the same mesh refinement as the bends.
- MRSTUB EM characterisation (M16d, 54 cases, ~14 h): `tools/stub_sweep.py docs/data/stub_em.json --refine 2 --jobs 1 --threads 8`, `--analyse`,
  then `--emit docs/data/stub_em.json src/gem/circuit/stub_table.py`. 1-port: raw v/i + separately simulated matched line. Judge a stub by
  its admittance over frequency, not by a board's notch: stub and tee errors can cancel (V9 did).
- MCURVE EM characterisation (~5.5 h): `.venv/bin/python tools/curve_sweep.py docs/data/curve_em_sheet.json`,
  then `tools/curve_sweep.py --emit docs/data/curve_em_sheet.json src/gem/circuit/curve_table.py`.
- Linux package (M23, spec §19): `packaging/build_deb.sh [OUT_DIR]` → `dist/gem-rf_<version>_amd64.deb` (~3 min; tests:
  `SKIP_FREEZE=1 DEB_COMPRESS="-Zgzip -z1"`, ~15 s). Child processes and host programs go through `gem.host` (`gem_command()`,
  `env()`); a new external program must use `host.env()`. New data files or dynamic imports: add them to `packaging/gem-rf.spec`.
- Render a schematic for visual review: `kicad-cli sch export pdf` then
  `pdftoppm -png` (SVG→PNG via ImageMagick garbles KiCad text).

## Testing
- `pytest`. Every element: parameter parsing, geometry pins, circuit model vs a
  published/qucsator value.
- EM tests use smoke mode (`--fast`) so they finish in seconds; full-accuracy
  runs are for validation (V1–V6), not CI.
- For geometry or mesh changes, render the PNG and look at it before
  reporting done.

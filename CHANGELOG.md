# Changelog

## Unreleased
- Schematic editor for KiCad files: parts by category, wiring, one field per parameter, undo; tuning sliders with live response and layout;
  "Use in GEM" checks the schematic and generates the layout in the main window
- Measured data: a colour of your choice for the traces of a file

## 0.1.0
First public release.

- KiCad symbol library and schematic import, automatic layout, KiCad footprint and symbol of the result
- Circuit simulation: microstrip, stripline and other layer stacks, grounded coplanar waveguide, coupled lines, lumped parts (also from
  S-parameter files), wideband causal FR4 model; models of bends, tees, steps, gaps, vias and radial stubs fitted to openEMS
- EM simulation with openEMS: automatic mesh and ports, current and field maps with animation, antenna patterns, three solver engines
- Design tools: filters (also from a limit mask), couplers and dividers, antennas, transistor matching from load-pull data
- Calculators: LC matching on a live Smith chart, transmission lines, RF calculator
- Measured Touchstone files in the plots, next to circuit and EM results
- Graphical interface and command line, Linux package (.deb) with Python and openEMS
- 40 example projects with circuit and EM comparisons

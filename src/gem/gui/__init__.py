"""tkinter front end (spec §4.5, M10).

The GUI runs the `gem` CLI in a child process (check / layout / mesh / sim) with
overrides built from its fields (gem.options syntax), follows its output for
the log and the progress bar, and shows the results it writes (Touchstone,
layout/mesh/schematic images). Pure logic lives in model.py, progress.py and
markers.py (no Tk), the widgets in app.py.
"""

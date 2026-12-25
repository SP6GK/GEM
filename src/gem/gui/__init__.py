"""Qt (PySide6) front end (spec §4.5, M10, D41).

The GUI runs the `gem` CLI in a child process (check / layout / mesh / sim) with
overrides built from its fields (gem.options syntax), follows its output for
the log and the progress bar, and shows the results it writes (Touchstone,
layout/mesh/schematic images). Pure logic lives in model.py, progress.py and
markers.py (no Qt); qt.py holds the theme and the bound widgets, app.py the main window,
toolwindow.py the base of the wizard windows.
"""

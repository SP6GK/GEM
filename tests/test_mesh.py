"""Lateral EM mesh: copper edges must sit one third into their own cell (spec §8.3)."""
import sys
from pathlib import Path

import numpy as np
import pytest

from gem.em.openems import _Edge, _gaps, lateral_lines, plan, smooth_lines
from gem.layout.placer import place

sys.path.insert(0, str(Path(__file__).parents[1] / "tools"))
import disc_sweep                                                   # noqa: E402


def lines_of(edges, soft=(), h=1.0, d=0.1, span=(-5.0, 5.0)):
    gaps = _gaps(edges, h, 4)
    return lateral_lines("y", edges, gaps, list(span), list(soft), d, np.inf, span, [],
                         lambda x, c: smooth_lines(x, 0.8, protect=c))


def place_in_cell(x, c, out):
    """Share of the cell holding the edge that lies on the copper."""
    i = int(np.searchsorted(x, c))
    return ((c - x[i - 1]) if out > 0 else (x[i] - c)) / (x[i] - x[i - 1])


def strip(lo, hi, res=0.1, x=(0.0, 10.0)):
    return [_Edge("y", lo, *x, -1, res), _Edge("y", hi, *x, 1, res)]


def test_slot_lines_do_not_split_the_edge_cells():
    # CPWG W 0.4 / S 0.6 on H = 1 (slot cells 0.15, edge cells 0.1): eps_eff was 3.2 instead of 2.82
    es = strip(-0.2, 0.2) + strip(-4.0, -0.8) + strip(0.8, 4.0)
    x = lines_of(es)
    assert all(place_in_cell(x, e.c, e.out) == pytest.approx(1 / 3, abs=0.02) for e in es)
    r = np.diff(x)[1:] / np.diff(x)[:-1]
    assert max(r.max(), 1 / r.min()) < 2.01


def test_staircase_lines_stay_out_of_edge_cells():
    es = strip(-0.5, 0.5)
    x = lines_of(es, soft=np.arange(-0.6, 0.6, 0.0503))
    assert all(place_in_cell(x, e.c, e.out) == pytest.approx(1 / 3, abs=0.02) for e in es)


def test_opposed_edges_follow_the_longer_one():
    es = strip(-0.5, 0.5) + [_Edge("y", 0.5, 10.0, 10.1, -1, 0.1)]      # mitre notch on the strip's edge line
    x = lines_of(es)
    assert place_in_cell(x, 0.5, 1) == pytest.approx(1 / 3, abs=0.02)


def test_nearly_aligned_edges_make_no_micrometre_cells():
    es = strip(-0.5, 0.5, 0.05) + strip(-0.51, 0.51, 0.4, (10.0, 20.0))   # feed 10 um wider than the coupled line
    assert np.diff(lines_of(es)).min() > 0.015


@pytest.mark.parametrize("fam,case", [("sl", ("bend", 0.5, 0.6)), ("cpw", ("gap", 1.0, 0.3, 0.15)),
                                      ("cpw", ("step", 0.4, 2.0, 0.3)), ("cpw", ("thru", 0.4, 0.6))])
def test_line_edges_in_planned_layouts(fam, case):
    d, _ = disc_sweep.design(fam, case, 4.4)
    lay, _ = place(d)
    pl, _ = plan(d, lay)
    w = case[1] * disc_sweep.SCALE[fam] * 1e3                            # strip of the feed on port 1 (mm)
    y = np.asarray(pl.lines["y"])
    assert place_in_cell(y, w / 2, 1) == pytest.approx(1 / 3, abs=0.03)
    assert place_in_cell(y, -w / 2, -1) == pytest.approx(1 / 3, abs=0.03)
    assert min(np.diff(pl.lines[a]).min() for a in "xy") > 5e-3


def test_stripline_eps_is_that_of_the_dielectric(tmp_path):
    """TEM line: eps_eff = Er whatever else is in the layout (4.79 with split edge cells)."""
    _, rec, err = disc_sweep.run_case(("sl", ("bend", 0.5, 0.6), 4.4, 1.0, str(tmp_path), 2))
    assert err is None
    for a, b in rec["beta"]:
        assert ((a * 5e9 + b) * 299792458 / (2 * np.pi)) ** 2 == pytest.approx(4.4, rel=0.005)

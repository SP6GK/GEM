"""Fixed colours of the S-parameter traces (spec §10)."""
from gem import trace_colors as tc


def test_s11_is_blue_and_s21_orange():
    for pal in (tc.LIGHT, tc.DARK):
        rgb = [[int(pal[tc.trace_index(i, 0)][k:k + 2], 16) for k in (1, 3, 5)] for i in (0, 1)]
        assert rgb[0][2] == max(rgb[0]) and rgb[1][0] > rgb[1][1] > rgb[1][2]
        assert len(set(pal)) == len(pal) == len(tc.LIGHT)


def test_traces_are_distinct():
    for n in (2, 3, 4):
        assert len({tc.trace_index(i, j) for i in range(n) for j in range(n)}) == n * n
    for n in range(2, 19):                          # default traces: S_i1 and S22
        assert len({tc.trace_index(i, 0) for i in range(n)} | {tc.trace_index(1, 1)}) == n + 1


def test_saved_plot_keeps_colours(tmp_path, monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import skrf as rf

    from gem.results import PlotOptions, plot
    f = np.linspace(1e9, 2e9, 11)
    net = rf.Network(f=f, f_unit="Hz", s=np.full((11, 2, 2), 0.5 + 0j), z0=50)
    seen = []
    monkeypatch.setattr(plt, "close", lambda *a: seen.append(
        {ln.get_label(): ln.get_color() for ln in plt.gcf().axes[0].lines}))
    for tr in (["S11", "S21"], ["S21"]):
        plot({"circuit": net}, tmp_path, "t", False, PlotOptions(traces=tr, kinds=("db",)))
    assert seen[0]["S21"] == seen[1]["S21"] == tc.trace_color(1, 0) and seen[0]["S11"] == tc.trace_color(0, 0)

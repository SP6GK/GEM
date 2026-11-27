"""MTAPER, MRSTUB and MCURVE (90° curved bend): parameters, geometry, circuit models."""
import math
import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest
import skrf as rf
from scipy.integrate import solve_ivp

from gem.circuit import models as cm
from gem.circuit import radial
from gem.design import Substrate
from gem.elements import REGISTRY, ParamError
from gem.layout.placer import place
from gem.units import parse_value_string

warnings.filterwarnings("ignore")

MM = 1e-3
FR4 = Substrate("SUB1", er=4.4, h=1.6e-3, t=35e-6, tand=0.02, cond=5.8e7)
FR4_T0 = Substrate("T0", er=4.4, h=1.6e-3, t=0.0, tand=0.0, cond=5.8e7)
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def resolve(etype, value):
    return REGISTRY[etype].resolve_params(parse_value_string(value))


def geom(etype, value):
    return REGISTRY[etype].geometry(resolve(etype, value))


def fr(*f):
    return rf.Frequency.from_f(np.array(f, dtype=float), unit="Hz")


# ---- MTAPER -----------------------------------------------------------------------

def test_taper_geometry_and_widths():
    g = geom("MTAPER", "W1=3mm, W2=1mm, L=20mm")
    p1, p2 = g.pins["1"], g.pins["2"]
    assert (p1.x, p1.y, p1.width) == pytest.approx((0, 0, 3 * MM))
    assert (p2.x, p2.y, p2.width, p2.heading) == pytest.approx((20 * MM, 0, 1 * MM, 0))
    assert g.polygons[0].area == pytest.approx((3 + 1) / 2 * 20 * MM * MM)
    p = resolve("MTAPER", "W1=3mm, W2=1mm, L=20mm")
    assert [REGISTRY["MTAPER"].pin_width(p, k) for k in "12"] == pytest.approx([3 * MM, 1 * MM])


def test_taper_equal_widths_is_a_line():
    f = fr(0.5e9, 2e9, 3e9)
    t = cm.taper(f, 2e-3, 2e-3, 30e-3, FR4, "t")
    assert np.allclose(t.s, cm.mline(f, 2e-3, 30e-3, FR4, "l").s, atol=1e-9)


def test_taper_long_is_matched_short_is_step():
    """A taper many wavelengths long transforms impedance smoothly; a very short one acts like a step."""
    f = fr(3e9)
    z1 = np.real(cm.mline_media(f, 3.02e-3, FR4_T0, lossy=False).z0_characteristic)[0]
    z2 = np.real(cm.mline_media(f, 1e-3, FR4_T0, lossy=False).z0_characteristic)[0]
    step = abs((z2 - z1) / (z2 + z1))
    # renormalise so that port 1 sees Z1 and port 2 sees Z2
    long = cm.taper(f, 3.02e-3, 1e-3, 300e-3, FR4_T0, "t")
    long.renormalize([z1, z2])
    short = cm.taper(f, 3.02e-3, 1e-3, 0.05e-3, FR4_T0, "t")
    short.renormalize([z1, z2])
    assert abs(long.s[0, 0, 0]) < 0.02
    assert abs(short.s[0, 0, 0]) == pytest.approx(step, rel=0.02)


# ---- MRSTUB ------------------------------------------------------------------------

def test_radial_stub_geometry():
    g = geom("MRSTUB", "Wi=1mm, L=10mm, Angle=60")
    p = g.pins["1"]
    assert (p.x, p.y, math.degrees(p.heading), p.width) == pytest.approx((0, 0, 180, 1 * MM))
    th = math.radians(60)
    d0 = 0.5 * MM / math.tan(th / 2)
    ro = d0 + 10 * MM
    exact = th / 2 * ro ** 2 - 0.5 * (1 * MM) * d0          # sector minus the apex triangle
    assert g.polygons[0].area == pytest.approx(exact, rel=2e-3)
    x0, y0, x1, y1 = g.polygons[0].bounds
    assert (x0, x1) == pytest.approx((0, 10 * MM)) and y1 == pytest.approx(ro * math.sin(th / 2))


def test_radial_stub_param_ranges():
    with pytest.raises(ParamError):
        resolve("MRSTUB", "Wi=1mm, L=10mm, Angle=180")
    assert resolve("MRSTUB", "Wi=1mm, L=10mm")["Angle"] == pytest.approx(60)


def _radial_ode_zin(f, r_in, r_out, angle, eeff, h):
    """Independent check: integrate the radial-line telegrapher equations from the open rim inwards."""
    from gem.circuit.models import C0, MU0
    w = 2 * math.pi * f
    eps = 1 / (MU0 * C0 ** 2) * eeff

    def rhs(r, y):
        v, i = y[0] + 1j * y[1], y[2] + 1j * y[3]
        dv = -1j * w * MU0 * h / (angle * r) * i
        di = -1j * w * eps * angle * r / h * v
        return [dv.real, dv.imag, di.real, di.imag]
    sol = solve_ivp(rhs, (r_out, r_in), [1, 0, 0, 0], rtol=1e-10, atol=1e-12)
    v, i = sol.y[0, -1] + 1j * sol.y[1, -1], sol.y[2, -1] + 1j * sol.y[3, -1]
    return v / i


def test_radial_stub_bessel_vs_ode():
    """March Bessel form (lossless, no fringing) == numerical radial line."""
    f = np.array([0.7e9, 1.9e9, 2.8e9])
    wi, l, ang = 1e-3, 10e-3, math.radians(60)
    r_i, r_o = radial.radii(wi, l, ang)
    sub = Substrate("s", 4.4, 1.6e-3, 0.0, 0.0, 5.8e7)
    from gem.circuit.models import C0, hj_single
    _, ee = hj_single((r_o + r_i) * math.sin(ang / 2) / sub.h, sub.er)
    zb = radial.march_zin(2 * np.pi * f * math.sqrt(ee) / C0, r_i, r_o, ang, ee, sub.h)
    zo = np.array([_radial_ode_zin(fi, r_i, r_o, ang, ee, sub.h) for fi in f])
    assert np.allclose(zb, zo, rtol=1e-6)


def test_radial_stub_passive_and_resonance_trends():
    f = rf.Frequency(100, 6000, 1000, unit="MHz")
    z = radial.radial_stub_zin(f, 1e-3, 10e-3, math.radians(60), FR4)
    assert (z.real > 0).all()
    def f_res(l, a):
        zz = radial.radial_stub_zin(f, 1e-3, l, math.radians(a), FR4)
        return f.f[np.argmin(abs(zz))]
    assert f_res(12e-3, 60) < f_res(10e-3, 60)          # longer -> lower
    assert f_res(10e-3, 90) < f_res(10e-3, 45)          # wider sector -> lower
    assert f_res(10e-3, 60) < 0.7 * 4.3e9               # well below the straight lambda/4 (4.3 GHz)


# ---- examples: layout -----------------------------------------------------------------

@pytest.mark.skipif(shutil.which("kicad-cli") is None, reason="kicad-cli not installed")
class TestExampleLayouts:
    def load(self, name):
        from gem.kicad import load_schematic
        d, _ = load_schematic(EXAMPLES / name / f"{name}.kicad_sch")
        lay, diags = place(d)
        assert lay is not None and [x for x in diags if x.level != "info"] == []
        return lay

    def ports(self, lay):
        return {p.number: (p.frame.x / MM, p.frame.y / MM, math.degrees(p.frame.heading)) for p in lay.ports}

    def test_v9_radial_stub(self):
        lay = self.load("V9_radial_stub")
        assert self.ports(lay)[2] == pytest.approx((51, 0, 0))
        x0, y0, x1, y1 = lay.bbox
        assert (y0 / MM, y1 / MM) == pytest.approx((-1.51, 1.51 + 2 + 10))
        assert len(lay.copper.geoms if hasattr(lay.copper, "geoms") else [lay.copper]) == 1

    def test_v10_taper(self):
        lay = self.load("V10_taper")
        assert self.ports(lay)[2] == pytest.approx((70, 0, 0))
        area = (2 * 10 * 3.02 + 2 * 15 * (3.02 + 1) / 2 + 20 * 1) * MM * MM
        assert lay.copper.area == pytest.approx(area, rel=1e-6)

    def test_v11_curved_bend(self):
        lay = self.load("V11_curved_bend")
        assert self.ports(lay)[2] == pytest.approx((31, 31, 90))

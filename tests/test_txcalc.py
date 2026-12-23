"""TX line calculator (M20b, spec §9.4)."""
from __future__ import annotations

import math

import pytest

from gem.build import build_substrate
from gem.design import Substrate
from gem.elements import REGISTRY
from gem.synth import txcalc as T

FR4 = Substrate("SUB1", 4.4, 1.6e-3, 35e-6, 0.02, 5.8e7)


def test_microstrip_both_ways_and_lengths():
    from gem.synth import mstrip
    ln = T.synthesize(T.TxLine("microstrip", FR4, 1e-3), 50.0, 2e9)
    assert ln.w == pytest.approx(mstrip.width(50.0, FR4, 2e9), rel=2e-3)
    r = T.analyse(ln, 2e9)
    assert r.z0.real == pytest.approx(50.0, rel=1e-3)
    assert r.length_for(90) == pytest.approx(r.lambda_g / 4, rel=1e-9)
    assert r.theta_for(r.length_for(37.5)) == pytest.approx(37.5)
    assert r.delay_ps_mm == pytest.approx(math.sqrt(r.eps_eff) / 299792458 * 1e9)
    assert 0 < r.alpha_db_m < 20


def test_stripline_synthesis_matches_exact():
    from gem.circuit.cross2d import stripline_z0_exact
    p = REGISTRY["STACKUP"].resolve_params({"H": "0.5mm/0.5mm", "Er": "4.4", "TanD": "0", "T": "0um", "Gnd": "L1/L3"})
    sub = build_substrate("S", "STACKUP", p, None)
    ln = T.synthesize(T.TxLine("stripline", sub, 0.3e-3, layer=2), 50.0, 1e9)
    assert stripline_z0_exact(ln.w, 1e-3, 4.4) == pytest.approx(50.0, rel=4e-3)
    with pytest.raises(T.TxError, match="STACKUP"):
        T.analyse(T.TxLine("stripline", FR4, 1e-3), 1e9)


def test_cpwg_solves_the_slot():
    ln = T.synthesize(T.TxLine("cpwg", FR4, 1.5e-3, s=0.3e-3), 50.0, 2e9, solve="s")
    assert ln.w == pytest.approx(1.5e-3) and ln.s == pytest.approx(0.3131e-3, rel=0.01)
    assert T.analyse(ln, 2e9).z0.real == pytest.approx(50.0, rel=0.01)


def test_cli_txline(capsys):
    from gem.cli import main
    assert main(["txline", "--z0", "50", "--f", "2GHz", "--e", "90"]) == 0
    out = capsys.readouterr().out
    assert "W=3.01" in out and "90 deg -> L = 20.4" in out
    assert main(["txline", "--type", "cpwg", "--z0", "50"]) == 2          # CPWG needs W or S

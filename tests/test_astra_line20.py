"""R570-R572 (notes/astra-line20.md): charge audit and FI test of the k_Y = 2 (R474) and 7/3 (R471)
hypercharges. One R474 pair is recomputed (~2-4 min); the rest is in tests/data/astra_line20.json.
Author: opus-5.5-high (2026-12-16)."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "src"), str(ROOT / "tests")]

DATA = json.loads((ROOT / "tests" / "data" / "astra_line20.json").read_text())


@pytest.fixture(autouse=True)
def _fine_scale():
    """Hold three_family_point.SCALE at the fine scale during each test (as test_astra_line18)."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    yield
    tfp.SCALE = 6


def test_k_y_two_has_free_half_charges():
    """R570: at a k_Y = 2 pair, 43 left-handed weights are colour singlets with trivial phase
    under every centre element of the unbroken hidden group and Q_em = +-1/2 (39 of them chiral
    under SU(3) x SU(2) x U(1)_Y x hidden); no centre element of colour x hidden reproduces
    Q_em mod 1; there is no anomalous U(1) (no FI term)."""
    import astra_line20_audit as AU
    r = AU.audit(AU.cases()[0])
    assert r["ky"] == "2"
    assert r["free_fractional_weights"] == 43 and r["chiral_free_fractional"] == 39
    assert r["free_fractional_charges"] == ["-1/2", "1/2"]
    assert r["quantisation_violations_min"] > 0
    assert r["fi"] == {"anomalous": False}


def test_audit_data():
    """R570-R572 (data): the eight k_Y = 2 pairs give the same audit; the 7/3 pair has no free
    fractional weight but still violates charge quantisation (confined composites with
    fractional charge), and its net-chiral FI LP is infeasible (not a proof)."""
    cases = DATA["cases"]
    two = [r for r in cases if r["ky"] == "2"]
    assert len(two) == 8
    assert all(r["free_fractional_weights"] == 43 and r["quantisation_violations_min"] == 160
               for r in two)
    seven = [r for r in cases if r["ky"] == "7/3"][0]
    assert seven["free_fractional_weights"] == 0 and seven["quantisation_violations_min"] > 0
    assert seven["fi"]["anomalous"] and not seven["fi"]["feasible"]

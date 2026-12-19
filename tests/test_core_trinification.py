"""Tests for core_trinification (notes/core-trinification.md, R560-R563). The fast tests use the
stored chi-free spectrum tests/data/core_trinification.json; the slow one recomputes it
(STRINGS4D_SLOW=1, about 5 min)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from strings4d import core_trinification as t

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data" / "core_trinification.json"
A, AB, Z = (1, 0), (0, 1), (0, 0)


@pytest.fixture(scope="module")
def res():
    return t.analyse(json.loads(DATA.read_text()))


def test_r560_point_levels():
    """B3 = A2(-2) atom and B2 = A1(-1)^2 together: Gamma_L = D4 + E7 + E8 (det 144) and
    g0 = su(2)_1 + su(2)_3 + su(3)_1^3 + su(6)_1."""
    name, det, fac = t.levels()
    assert (name, det) == ("D4 + E7 + E8", 144)
    assert fac == [("su(2)", 1.0), ("su(2)", 3.0)] + [("su(3)", 1.0)] * 3 + [("su(6)", 1.0)]


def test_r561_net_index_not_trinification(res):
    """Net su(3)^3 content (3,3b,1) + (3b,1,3b) + (1,3b,3) + 6 (1,3,1): anomaly free, but the
    second su(3) enters both bifundamentals as 3b, so no relabelling gives a trinification
    family (3,3b,1) + (1,3,3b) + (3b,1,3): n = 0."""
    d = json.loads(DATA.read_text())
    assert sum(1 for _ in d["labels"]) == 403
    assert res["net"] == {(A, AB, Z): 1, (AB, Z, AB): 1, (Z, AB, A): 1, (Z, A, Z): 6}
    assert res["trinification"] == 0
    # su(3) anomaly of every factor vanishes
    for f in range(3):
        anom = sum(m * (1 if hw[f] == A else -1 if hw[f] == AB else 0)
                   * (3 if hw[(f + 1) % 3] != Z else 1) * (3 if hw[(f + 2) % 3] != Z else 1)
                   for hw, m in res["net"].items())
        assert anom == 0


def test_r562_su3cubed_fi_vacuum(res):
    """No FI vacuum from g0 singlets (4 of them); an FI vacuum that keeps all of su(3)^3 exists:
    one component in each of three su(2)_1 doublets (one untwisted, two theta^3), weights
    24, 12, 12; no psi*phi^n (n >= 2) and no phi^n is gauge invariant (F-flat to all orders
    by the gauge rule)."""
    assert not res["fi_g0"]["feasible"] and res["fi_g0"]["n_allowed"] == 4
    fi = res["fi_su3cubed"]
    assert fi["feasible"] and fi["n_allowed"] == 118
    assert sorted(round(w, 6) for w in fi["weights"]) == [12, 12, 24]
    d = json.loads(DATA.read_text())
    assert sorted(d["sectors"][i] for i in fi["support"]) == ["theta3", "theta3", "untwisted"]
    assert all(d["labels"][i][1:4] == [[0, 0]] * 3 for i in fi["support"])
    assert all(abs(d["labels"][i][4][0]) == 1 for i in fi["support"])
    assert res["f_flat"]["flat_all_orders"]


def test_r563_quark_doublet_bounds(res):
    """Upper bound on |n_Q| for any hypercharge: 3 only with colour and SU(2)_L in the first and
    third su(3) (the untwisted bifundamentals), 1 otherwise."""
    assert res["nQ_bound"] == {(0, 1): 1, (0, 2): 3, (1, 0): 1, (1, 2): 1, (2, 0): 3, (2, 1): 1}


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r561_spectrum_recomputed():
    d = t.to_data(t.spectrum())
    stored = json.loads(DATA.read_text())
    assert d["q12"] == stored["q12"]
    assert [[list(x) for x in lb] for lb in d["labels"]] == stored["labels"]

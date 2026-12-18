"""astra-line22 (R680-R684): Astra's two tests at the su(6)_1 point, k_Y = 5/3. Fast (~10 s).

Author: opus-5.5-high (2026-12-17). Script: scripts/astra_line22.py; note: notes/astra-line22.md.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import astra_line22 as m  # noqa: E402

DATA = ROOT / "tests" / "data" / "astra_line22.json"


@pytest.fixture(scope="module")
def pa():
    p = m.Point()
    return p, m.audit(p)


def test_r680_point_and_conventions(pa):
    p, a = pa
    assert p.ky == F(5, 3)
    assert len(p.q) == 403
    assert m.labels_ok(p) == 0                      # (a, b) = 2 a K^-1 b, label = 2(q,r)/(r,r)
    from strings4d import core_thirtytwo as c32
    assert c32.balanced_anomalies(p.raw)[:4] == [0.0, 0.0, 0.0, 0.0]     # su(6), su(3)^3
    names = [(c["name"], c["role"]) for c in a["components"]]
    assert names == [("su(3)", "colour"), ("su(2)", "su(2)_L"), ("su(3)", "confining"),
                     ("su(3)", "confining"), ("su(3)", "confining"), ("su(2)", "confining"),
                     ("su(2)", "confining")]


def test_r681_centralizer_audit_passes(pa):
    p, a = pa
    assert sum(a["frac"]) == 114
    assert {q % 1 for q, f in zip(a["Q"], a["frac"], strict=True) if f} == {F(1, 3), F(2, 3)}
    ev = m.evaluate(p, a, a["units"])
    assert sum(ev["free"]) == 0 and ev["bad"] == []
    # every breaking pattern keeps it: here the two extremes
    ev0 = m.evaluate(p, a, [])
    assert sum(ev0["free"]) == 0 and ev0["bad"] == []
    q = m.quant_crosscheck(p)
    assert q["allowed_at_minimiser"]


def test_r682_family_su3_and_light_content(pa):
    p, a = pa
    fam = [u for u in a["units"] if a["comps"][u]["factor"] == 1]
    assert fam == [2]
    lc = m.light_content(p, a, a["units"])
    q_like = {k: n for k, n in lc.items() if k[:3] == (F(1, 6), 3, 2)}
    assert q_like == {(F(1, 6), 3, 2, (2,)): 18}    # the three Q are a family-su(3) triplet
    lc_fam = m.light_content(p, a, [3, 4, 5, 6])
    assert sorted(m.sm_extras(lc_fam)) == sorted([(1, 2, F(-1, 2), 4), (3, 1, F(-1, 3), 4),
                                                  (3, 1, F(1, 3), 4), (1, 2, F(1, 2), 4)])
    assert m.sm_extras(m.light_content(p, a, [])) == []
    assert sum(m.light_content(p, a, []).values()) == 45


def test_r683_family_breaking_dflat(pa):
    p, a = pa
    d = m.family_dflat(p, a)
    assert d["flat"] and d["root_clashes"] == 0 and d["family_roots_unbroken"] == 0
    assert d["fi_coefficient"] >= 1.0 and not d["t_A_zero"]
    for i in d["support"]:
        w = p.q[i]
        assert p.Y(w) == 0 and p.T3(w) == 0


def test_r684_couplings():
    mssm = m.susy_prediction([], 1e3, 1e3)
    assert abs(mssm["sin2"] - 0.2155) < 2e-3 and abs(mssm["alpha_s"] - 0.210) < 5e-3
    ns = m.nonsusy_prediction([], 1e30)
    assert ns["sin2"] < 0.18 and ns["alpha_s"] > 1.0
    extras = [(1, 2, F(-1, 2), 4), (3, 1, F(-1, 3), 4), (3, 1, F(1, 3), 4), (1, 2, F(1, 2), 4)]
    mid = m.susy_prediction(extras, 1e10, 1e3)
    assert mid["alpha_s"] > mssm["alpha_s"]


def test_frozen_json():
    d = json.loads(DATA.read_text())
    assert d["k_Y"] == "5/3" and d["free"] == 0 and d["violations"] == 0
    assert all(r["free_light"] == 0 and r["viol_light"] == 0 for r in d["patterns"])
    assert len(d["patterns"]) == 32

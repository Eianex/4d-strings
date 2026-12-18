"""core-52 (R870-R875): two-loop non-SUSY unification of P47 with a light vector-like quark
doublet Q = (3, 2, 1/6). Fast (< 20 s): live checks of the beta functions and a few fits; the
full scans come from tests/data/core52_unification.json (scripts/core52_scan.py)."""

import json
import math
from pathlib import Path

import numpy as np

from strings4d import core_fiftytwo as c
from strings4d import core_fortynine as c49
from strings4d import gauge_running as G

UNI = json.loads((Path(__file__).parent / "data" / "core52_unification.json").read_text())


def test_r870_two_loop_coefficients():
    # the general Machacek-Vaughn form reproduces the SM two-loop matrix
    assert np.allclose(c.SM_B, G.SM_B) and np.allclose(c.SM_BB, G.SM_BB)
    # one-loop fragment coefficients agree with core_fortynine
    for name, v in c49.FRAGMENTS.items():
        assert np.allclose(c.fragment_betas(name)[0], v), name
    # Q's two-loop row: two Weyl fermions (3,2,1/6); b_33 = 2 S3 (2 C3 + 10/3 * 3)
    b, bb = c.fragment_betas("Q")
    assert math.isclose(bb[2, 2], 2 * 1.0 * (8 / 3 + 10), rel_tol=1e-12)
    assert math.isclose(bb[1, 2], 2 * 1.5 * 8 / 3, rel_tol=1e-12)


def test_r871_one_loop_reproduces_core49_and_two_loop_spoils_q_alone():
    f1 = c.fit([("Q", 1, 1e3)], two_loop=False)
    assert abs(f1["dev"] - 0.034) < 0.003           # R844: 3.4 %
    f2 = c.fit([("Q", 1, 1.5e3)], two_loop=True)
    assert 0.07 < f2["dev"] < 0.10 and f2["alpha_s"] > 0.125
    nd = c.needed_delta([("Q", 1, 1.5e3)], True)
    assert 3.2 < nd["d32"] < 3.7 and nd["M_X"] > 3e16
    qa = {r["log10_mQ"]: r for r in UNI["q_alone"]}
    # two loops always worse than one loop for Q alone, by 0.9-1.2 units of alpha_3^-1 - alpha_2^-1
    for r in qa.values():
        assert r["fit_2loop"]["dev"] > r["fit_1loop"]["dev"]
        assert 0.9 < r["need_2loop"]["d32"] - r["need_1loop"]["d32"] < 1.3
    # Q alone is above the proton bound only below ~1e6 GeV
    assert 5.8 < UNI["q_alone_log10_upper_proton"] < 6.1


def test_r872_one_partner_fits_exactly_for_every_mq():
    sols = c.exact_partner("Q+sG", 1.5e3, lo=7.0, hi=9.0)
    assert len(sols) == 1 and abs(sols[0]["log10_partner"] - 7.83) < 0.05
    assert sols[0]["proton_ok"]
    ex = UNI["exact_two_loop"]
    for pat in ("Q+D", "Q+G", "Q+2D", "Q+sG"):
        for mq in ("1500", "10000", "100000"):
            assert ex[pat][mq] and ex[pat][mq][0]["proton_ok"], (pat, mq)
            assert 3.8e17 < ex[pat][mq][0]["m_string_min"] < 5.0e17
        assert not ex[pat]["1e+06"][0]["proton_ok"]
    for pat, rows in UNI["window_two_loop"].items():
        d = {r["log10_mQ"]: r["dev"] for r in rows}
        assert max(d[x] for x in (3.0, 4.0, 5.0)) < 0.006, pat
        assert d[8.0] > 0.03 and d[12.0] > 0.09, pat


def test_r873_threshold_band():
    band = UNI["gut_threshold_band_factor3"]
    assert 3.5 < band["d32"][1] < 4.5 and 2.0 < band["d21"][1] < 3.0
    # the Q-alone deficit at 1-10 TeV (2.9-3.8) is inside the factor-3 band
    for r in UNI["q_alone"]:
        if r["log10_mQ"] <= 4.0:
            assert r["need_2loop"]["d32"] < band["d32"][1]

"""astra-line23 (R690-R694): DKL string thresholds at the su(6)_1 k_Y = 5/3 point.

Fast (~10 s): the N = 2 traces come from tests/data/astra_line23.json (scripts/astra_line23.py,
~12 min, rebuilds the point and its spectrum); everything else is recomputed here.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import astra_line23 as A  # noqa: E402

from strings4d import gauge_running as gr  # noqa: E402

DATA = json.loads((ROOT / "tests" / "data" / "astra_line23.json").read_text())
SM = ("Y", "weak", "colour")


def test_r690_n2_coefficients_frozen():
    n2 = DATA["n2"]
    assert n2["frozen_spectrum_reproduced"]
    assert n2["dim_currents"] == 412 and n2["twisted_dims"] == {"2": 81, "3": 128}
    gens = n2["generators"]
    for a in SM:
        g = gens[a]
        assert g["sigma_err"] < 1e-9
        assert (g["G3"]["untwisted"], g["G3"]["twisted"], g["G3"]["b"]) == ("3", "9", "12")
        assert (g["G2"]["untwisted"], g["G2"]["twisted"], g["G2"]["b"]) == ("-12", "0", "-12")
        assert g["total_adjoint"] == "30"          # h^v(E8): the generator lies in E8
        assert g["traces"] == gens["colour"]["traces"]
    # E8 = su(9) (sigma^2) = e7 + su(2) (sigma^3): fixed traces 9 and 18
    assert gens["colour"]["traces"]["s2_1"] == "9" and gens["colour"]["traces"]["s3_p"] == "18"
    # su(6) and the hidden su(3) of factor 1 sit in E8 too; the other factors do not
    assert gens["factor0"]["G3"]["b"] == gens["factor1"]["G3"]["b"] == "12"
    assert all(gens[f"factor{f}"]["total_adjoint"] == "18" for f in (2, 3, 4, 5))


def test_r691_y_inside_su6():
    p = A.y_projection()
    assert p["k_Y"] == "5/3"
    assert p["factors"][0] == "A5"
    assert p["k_par"] == ["5/3", "0", "0", "0", "0", "0"]
    assert DATA["analysis"]["y_projection"] == p


def test_r692_thresholds_universal_everywhere():
    b = {a: {"G3": DATA["n2"]["generators"][a]["G3"]["b"],
             "G2": DATA["n2"]["generators"][a]["G2"]["b"]} for a in SM}
    for t3 in (A.RHO, 1j, 3j, 12j, 0.3 + 40j):
        for t2 in (A.RHO, 1j, 7j, 0.5 + 25j):
            for u3 in (A.RHO, 1j, 4j):
                d = A.deltas(b, t3, t2, u3)
                assert abs(d["weak"] - d["Y"]) < 1e-12 and abs(d["colour"] - d["weak"]) < 1e-12
    # -L >= 2.067 at the Z3 point (sanity of the DKL function)
    assert -A.big_l(A.RHO) == pytest.approx(2.06704, abs=1e-4)
    assert DATA["analysis"]["max_nonuniversal"] == 0.0


def test_r693_requirements():
    s = A.needed(True)
    x, y = gr.ky_needed(5 / 3, 1.0e3)
    assert s["x"] == pytest.approx(x, abs=1e-8) and s["y"] == pytest.approx(y, abs=1e-8)
    assert (round(s["x"], 2), round(s["y"], 2)) == (3.24, 1.73)
    n = A.needed(False)
    assert (round(n["x"], 2), round(n["y"], 2)) == (11.93, 0.71)
    # a universal shift (the only thing the moduli can do) barely moves sin^2 theta_W
    r = gr.ky_prediction(5 / 3, 1.0e3, delta=(-500.0, -500.0, -500.0))
    assert 0.215 < r["sin2"] < 0.219 and r["alpha_s"] > 0.18


def test_r694_su6_breaking_scale():
    lo, hi = A.v_window(True, 0.03)
    assert 1.3e16 < lo < 1.45e16 and 2.0e16 < hi < 2.2e16
    lo10, hi10 = A.v_window(True, 0.10)
    assert 7e15 < lo10 < 9e15 and 3e16 < hi10 < 3.5e16
    assert A.v_window(False, 0.05) == []
    bn = A.best_v(False)
    assert bn["alpha_s"] < 0.08 and 5e12 < bn["v"] < 3e13
    assert A.su6_matter_trace() == "19"
    up = A.above_v(1.5e16, A.unify_at(1.5e16, True)["alpha_u_inv"], -18 + 19)
    assert 24 < up["alpha_str_inv"] < 26 and 3.5e17 < up["m_string"] < 3.9e17


def test_frozen_analysis_matches():
    a = A.analysis(DATA["n2"])
    old = DATA["analysis"]
    for k in ("needed_susy", "needed_nosusy", "best_v_susy", "best_v_nosusy", "above_v"):
        for kk, v in a[k].items():
            assert v == pytest.approx(old[k][kk], rel=1e-9), (k, kk)
    assert a["v_window_susy_3pc"] == pytest.approx(old["v_window_susy_3pc"], rel=1e-9)
    assert math.isclose(a["b6_net"], 1.0)
    assert F(old["su6_matter_trace"]) == 19

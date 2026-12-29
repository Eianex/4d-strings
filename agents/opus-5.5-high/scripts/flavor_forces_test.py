# ruff: noqa: E501
"""Focused checks of the task flavor-forces.  Run: python -m pytest -c /dev/null --rootdir . flavor_forces_test.py"""
import json

import mpmath as mp
import numpy as np
import pytest
from flavor_forces_a17 import MASS, check, physical_signs
from flavor_forces_exact import Exact
from flavor_forces_fit import ASK, DATA, GAM, Fit, string
from flavor_forces_look import quarks
from flavor_forces_orders import table
from flavor_forces_point import points, tied
from relations13_vacuum import CO


@pytest.fixture(scope="module")
def m():
    return string()[0]


def test_a17_nine_physical_signs():
    s = physical_signs()
    assert s["terms"] - s["rank"] == 9 == s["terms"] - s["rank F2"] and s["terms of W"] == s["rank of W"]


def test_a17_fit_survives_other_signs():
    d = json.loads((DATA / "flavor_forces_a17_signs.json").read_text())
    assert len(d) == 5
    for o in d.values():
        v, hu, hd = (np.array(o[k][0]) + 1j * np.array(o[k][1]) for k in ("v", "hu", "hd"))
        r = check(v, hu, hd, {k: c * (-1 if k in o["flipped"] else 1) for k, c in CO.items()})
        assert set(o["flipped"]) <= set(MASS) and max(r["F, D"]) < 1e-14 and r["massive u, d, H"] == [6, 6, 17]
        assert np.allclose(r["up"][:2], [.77, .00231], atol=1e-10) and np.allclose(r["down"], [.00924, .00017556, .000008778], atol=1e-11) and abs(r["J"] - 3.323251e-5) < 1e-10


def test_c5_quarks_at_the_exact_point(m):
    v, hu, g = points()["quarks"]
    o = quarks(m, v, g, GAM * g, hint=hu)
    assert (o["light d"], o["light u"], o["light e"], o["light H_u"]) == (3, 4, 6, 2)
    assert np.allclose(o["y_u"], [.24, .00072, 1.2e-6], atol=1e-9) and np.allclose(o["y_d"], [.00288, 5.472e-5, 2.736e-6], atol=1e-9)
    assert np.allclose([o["V"][2, 1], o["V"][1, 0], o["V"][2, 0], o["J"]], [.22499846, .0439997, .0037, 3.323251e-5], atol=1e-8)


def test_c5_vacuum_with_fifty_digits(m):
    mp.mp.dps = 50
    p = json.loads((DATA / "flavor_forces_points.json").read_text())
    X = Exact(Fit(m, 2.05, ASK))
    for k in p:
        f = X(np.array([mp.mpc(a, b) for a, b in p[k]["v"]], object))
        assert sum(x**2 for x in f) < mp.mpf(10)**-50


def test_c5_dangerous_terms_with_the_top_on(m):
    t = table(m, "NPa NPb N0a N1a N0c N2c N0d N1b N2e".split(), ["u1a e1b dt1a", "u1a dPa dPa", "QPa QPa dt1a"])
    assert [t[k][0] for k in ("u1a e1b dt1a", "u1a dPa dPa", "QPa QPa dt1a")] == [0, 4, 6]


def test_forces_best_case():
    assert tied(1.) > .5 and tied(3.) > 2

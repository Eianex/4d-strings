# ruff: noqa: E501
"""Directed test of origin-10.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -o addopts= FILE"""
from fractions import Fraction as Fr

import numpy as np
import origin10_anyleft as al
import origin10_quarter as qt
import origin10_roads as rd


def test_four_cycles():
    for name, n, pairs in (("D4_closed_a", 14, 1), ("D4_nosusy_closed", 2, 0), ("D4_closed_quarks", 14, 0)):
        P, R, cs = rd.four_cycles(name)
        assert len(cs) == 2 * n and all(rd.frame(P[list(c)]) for c in cs)
        assert len(rd.commuting(P, R, cs)) == 4 * pairs


def test_limit_numbers():
    t = rd.tube()
    assert t["chat of the model"] == Fr(4, 3) and t["slope^2 needed"] == 0 and t["c_left"] == t["c_right"] == 4
    assert t["axial anomaly model, tube"] == (-4, -4) and t["weights of x in the tube"] == (Fr(1, 6), Fr(1, 6)) and t["wall weights (left, right)"] == (1, Fr(1, 2))
    tri, cyc = rd.flavour_form([[0, 1, 1], [1, 0, 1], [1, 1, 0]]), rd.flavour_form([[0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1], [1, 1, 0, 0]])
    assert np.allclose(np.linalg.eigvalsh(tri), [0, 0, 3]) and np.allclose(np.linalg.eigvalsh(cyc), [-1, 1, 1, 3])


def test_fi_with_a_cycle():
    assert rd.fi_sets()[0, 2, 3, 5, 6, 8] == (True, 1)


def test_quarter_turn():
    assert {p for p in qt.massless_twists()} == {Fr(1, n) for n in range(3, 30, 2)}
    rng = np.random.default_rng(3)
    for name in ("E8E8D2", "D16D2", "E8D10", "D18"):
        par = qt.Parent(name)
        for _ in range(3):
            d = qt.study(par, *par.draw(rng))
            assert d["law"] < 1e-10 and d["tach"] and any(d["open"])


def test_any_left_side():
    assert al.rest(9, 160) == [["A8,1", "A8,1"]]
    s = al.rest(3, 72)
    assert len(s) == 5 and all(al.central(["A2,1"] * 3 + x) == 24 for x in s)

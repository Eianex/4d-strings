# ruff: noqa: E501, E741
"""Targeted test of task t3-gh1: pytest -o addopts="" agents/opus-5.5-high/scripts/t3_gh1_test.py (about two minutes)."""

import json

import k_masses as km
import numpy as np
import pytest
from t3_gh1_rules import Charges, Group
from t3_gh1_two import closed, flat, without_mass
from t3_proton_cubic import Cubic
from t3_proton_rules import OPS, families, number
from t3_screen_point import Point, colour_signs


@pytest.fixture(scope="module")
def ch():
    return Charges()


def read(name):
    return json.loads((km.DATA / f"t3_gh1_{name}.json").read_text())


def test_gh1_sets_keep_only_an_r_symmetry_that_allows_udd(ch):
    sets = [r["S"] for r in read("rules")["sets"]]
    assert len(sets) == 14
    for S in (sets[0], sets[-1]):
        assert len(ch.characters(2, S)) == 1  # only the trivial one
        x = [v for v in ch.characters(3, S) if v[-1] == 1]
        assert len(x) == 1
        r = Group(ch, [(3, x[0])]).report()
        assert r["extra"][:3] == [0, 0, 0] and r["udd"] > 0 and min(h["QdL"] for h in r["higgs"]) > 0
        assert ch.index(S)[1] == 18 and {ch.index([i for i in S if i != j])[1] for j in S[::10]} == {18}


def test_no_order_two_r_symmetry(ch):
    assert not ch.characters(2)[:, -1].any()


@pytest.mark.parametrize("name, k", [("GU1", 0), ("GW1", 2)])
def test_points(ch, name, k):
    p, m = read("points")[name], ch.m
    z = np.array([complex(*x) for x in p["points"][0]["z"]])
    assert ch.index(p["S"])[1] == 36 and len(m.generates_w(p["S"])[1]) >= p["need"]
    d = sum(abs(a) ** 2 * np.array(m.q[i], float) for a, i in zip(z, p["S"], strict=True))
    assert np.abs(d).max() < 1e-9  # Cartan part of D
    v = km.table_model(m, p["S"])
    f = families(v)
    assert not any(v.light[x] for x in ("ub", "eb") if x in v.light)
    n = number(v, f, OPS["udd"], None, next(iter(v.light["H"])))
    assert tuple(n.values()) == (0, k)  # allowed in (W, K)


def test_udd_grows_with_the_k_mass(ch):
    p, m = read("points")["GW1"], ch.m
    c = Cubic(m)
    sign = c.signs()
    z = {i: complex(*x) for i, x in zip(p["S"], p["points"][0]["z"], strict=True)}
    q = Point(m, c, sign, colour_signs(c, sign), sorted(z), z, p["points"][0]["median vev"])
    a, b = q.draw(1e9, 0)["udd"], q.draw(1e11, 0)["udd"]
    assert abs(b / a / 100 - 1) < 0.02


def test_two_symmetries_of_order_three_are_closed(ch):
    r = read("two")
    assert r["patterns"] == 592 and r["control"]["and with D = 0"] > 0 and r["control"]["contain a GH1 set"] > 0
    p = r["patterns with a lift that joins f, t, D"]
    good = [S for x in p for S in x["and with D = 0"]]
    assert len(p) == 12 and len(good) == 16 and all(None not in x["closed by F"] for x in p)
    S, m = good[0], ch.m
    assert not without_mass(m, S) and len(flat(m, S)) == len(S)
    _, u = closed(m, S)
    assert all(without_mass(m, flat(m, [i for i in S if i != j])) for j in u)

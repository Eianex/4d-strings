# ruff: noqa: E501, E741
"""Targeted test of task t3-screen: pytest -o addopts="" agents/opus-5.5-high/scripts/t3_screen_test.py (half a minute)."""

import json

import k_masses as km
import numpy as np
import pytest
from t2_vacuum import Model
from t3_proton_cubic import Cubic
from t3_proton_light import D3
from t3_proton_rules import OPS, families, number
from t3_screen import depth, reason
from t3_screen_point import colour_signs, isospin_signs
from t3_screen_rule import coupling, light_table, multiplets, neutrino_ranks


@pytest.fixture(scope="module")
def cubic():
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    return m, c, c.signs()


def test_rule(cubic):
    _, c, sign = cubic
    assert all(multiplets(c).values())
    rng = np.random.default_rng(1)
    d = [c.head[i] for i in c.states(D3)]
    for _ in range(5):
        x = dict(zip(d, rng.normal(size=12) + 1j * rng.normal(size=12), strict=True))
        r = (abs(x[226]) ** 2 + abs(x[267]) ** 2) ** 0.5
        assert np.allclose(coupling(c, sign, x), sorted([r, r, abs(x[379])], reverse=True))
    assert np.allclose(coupling(c, sign, {379: 1}), [1, 0, 0])
    r = neutrino_ranks(c, sign)
    assert min(a for a, _ in list(r.values())[:5]) == 2 and max(b for _, b in r.values()) == 1


def test_signs(cubic):
    _, c, sign = cubic
    assert colour_signs(c, sign).any() and isospin_signs(c, sign).any()  # both check the antisymmetry inside


def test_left(cubic):
    m, c, sign = cubic
    p = json.loads((km.DATA / "t3_screen_points.json").read_text())["GB1"]
    v = km.table_model(m, p["S"])
    f = families(v)
    hu = next(iter(v.light["H"]))
    ops = {o: tuple(number(v, f, k, None, hu).values()) for o, k in OPS.items()}
    assert [ops[o][0] for o in ("udd", "QdL", "LLe")] == [0, 0, 0] and ops["uude"][0] == 15
    z = {i: complex(*x) for i, x in zip(p["S"], p["points"][0]["z"], strict=True)}
    t = light_table(c, sign, z)
    assert t["doublets coupled"] == 1 and abs(t["size"] - 1) < 1e-9
    assert p["rank"] < p["conditions"]  # not a certified vacuum


def test_table():
    d = json.loads((km.DATA / "t3_screen_table.json").read_text())
    n = list(d["sets left after each demand"].values())
    assert n[0] == 16605 and n == sorted(n, reverse=True) and sum(d["exact reason of failure of the last ones"].values()) == n[-1]
    assert not any("whole third family" in k for k in d["exact reason of failure of the last ones"])
    assert d["named"]["vacuum S1"]["bottom"] and not d["named"]["vacuum S1"]["free of QdL"]
    x = {"heavy": True, "choices": [{"top": [1], "bottom": [1], "QdL": [1], "udd": []}]}
    assert depth(x) == 5
    assert reason([279, 129], {"bottom": [[65, 267, 419]], "top": []}) == "F = 0 removes the neutrino vev"

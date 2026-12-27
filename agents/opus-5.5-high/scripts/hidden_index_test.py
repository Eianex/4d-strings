# ruff: noqa: E501
"""Targeted test of hidden-index with files of the repository only.
Run (from agents/opus-5.5-high/scripts): python hidden_index_test.py
"""

import json
import tempfile
from math import log10
from pathlib import Path

import numpy as np
from generic_count_lib import Model, hnf, inside
from generic_count_sets import Count
from hidden_condense_min import single
from hidden_index_count import factors
from hidden_index_rule import anomalies, table, universal
from hidden_index_scale import big_scale, scale
from hidden_su3_count import ident, light
from hidden_su3_test import model
from relations3_hidden import dterms

DATA = Path(__file__).resolve().parents[1] / "data"
read = lambda n: json.loads((DATA / f"hidden_index_{n}.json").read_text())  # noqa: E731


def test_rule():
    """Table, and the axion on the full label group of three contents; control: without the gauginos it fails."""
    t = table()
    assert t["Q"][3]["C_eff mod the order, by level"] == {1: [2], 2: [1], 3: [0], 4: [2]} and t["L e"][3]["C_eff mod the order, by level"][1] == [0]
    assert all(not t[p][n]["C_eff mod the order, by level"][k] for p in ("none", "Q", "L e", "W W", "u d") for n in (2, 4, 6) for k in (1, 3))
    with tempfile.TemporaryDirectory() as tmp:
        for f in ("relations3_def_3d9b.json", "hidden_su3_def_1ac4.json", "hidden_su3_def_d539.json"):
            p = model(f, tmp)
            r = universal(p)
            assert not r["not universal"] and r["colour is twice a level-one factor"]
            m = Model(p)
            b, a = hnf(m.mods), {n: v for n, (_, _, v) in anomalies(m).items()}
            one = next(v for n, v in a.items() if n.endswith("_1"))
            assert not inside(b, a["weak"] - 2 * m.t - 2 * one)       # 3 t = 0, so colour alone would not see it
    s = read("rule")["universality on the full label group"]
    assert len(s) == 52 and not any(r["not universal"] for r in s)
    e = [r for r, clean, _ in read("even") if not clean]
    assert sum(n for _, clean, n in read("even") if not clean) == 152 and all(r["colour"] == r["weak"] == r["SU(2) level 2"] == "2" and r["SU(2) level 1"] in "13" for r in e)


def test_scale():
    """The closed form solves the gap equation, and its slope is 2 pi / r."""
    for k, c, n, j, q in ((1, 3, 1, 1, 0.3), (1, 4, 1, 2, 2.0), (2, 4, 0, 1, 1.0)):
        x = 8.0
        m, M = scale(x, k, c, n, q, j), big_scale(x)
        assert abs(m / (single(x, k, c)[1] / (4 * np.pi * k * x / c) * (q * (m / M) ** j) ** (n / c)) - 1) < 1e-9
    assert abs(log10(scale(8, 1, 2) / scale(9, 1, 2)) - 1.36) < 0.05


def test_count():
    """D5399B351EE1 with its second hidden factor SU(2): singlets of class 0, D = 0, margin 4, every hidden doublet and extra pair with a mass term, one light Q pair."""
    r = next(z for z in read("count")["sets with C_eff = 2"] if z["key"] == "D5399B351EE1" and z["margin"] == 4)
    with tempfile.TemporaryDirectory() as tmp:
        ct = Count(Model(model("hidden_su3_def_d539.json", tmp)))
    m = ct.m
    lab = next(z for z in factors(m.c) if z[0] == 1)[2]
    on = [m.c.name.index(a) for a in r["on"]]
    neu = [int(j) for j in ct.neu]
    assert not lab[on].any() and dterms(ct, [neu.index(j) for j in on])[0] < 1e-20
    free, cl = light(ct, on, lab)
    assert {k: v for k, v in free.items() if v and k != "1"} == {"Q": 4, "Qb": 1, "u": 3, "d": 3, "L": 4, "H": 1, "e": 3}
    assert not any(k[1] == "1" for k in cl) and ident(ct, on, [])["unknowns"] == 27


if __name__ == "__main__":
    for t in (test_rule, test_scale, test_count):
        t()
        print(t.__name__, "ok", flush=True)

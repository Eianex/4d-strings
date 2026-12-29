# ruff: noqa: E501
"""Directed tests of relations-16 (no search)."""
import json
import pathlib

import numpy as np
import pytest
from relations16_forced import Case, cubic, higgs, sm_trace
from relations16_left import left, numbers
from relations16_window import best, pairs

DATA = json.loads((pathlib.Path(__file__).parents[1] / "data" / "relations16.json").read_text())
STR = {(s["case"], s["kind"]): s for s in DATA["strings for the tests"]}


def case(name, kind, all_on=True):
    s = STR[name, kind]
    return Case(name, s["x"], s["w"], all_on), s


@pytest.mark.parametrize("k", STR, ids=str)
def test_colour_and_weak_sums_are_one_twelfth(k):
    c, _ = case(*k)
    for t in sm_trace(c.s):
        assert np.abs(t - c.A / 12).max() < 1e-7


def test_forced_triplets():
    for k, X in ((("A5^4D4 c", 28), 3), (("A5^4D4 b", 17), 6)):
        c, _ = case(*k)
        S = sorted(cubic(c.s.st["d"], c.s.st["~d"], c.S, False))
        assert abs(c.forced(S)[1] - X) < 1e-6
        # second method: a charge y with p.y <= 0 for all other fields proves the bound
        off = [i for i in range(len(c.p)) if i not in S]
        T = type(c.t)(c.p[off], c.A)
        assert T.least(np.zeros(len(off)), c.b) is None


def test_no_vacuum_then_colour_stays_massless():
    c, _ = case("A5^4D4 c", 39)
    assert not c.solvable()
    assert higgs(c)["all masses"] == 0


def test_forces():
    for k, ok in ((("A5^4D4 b", 17), False), (("A5^4D4 b", 14), True)):
        c, s = case(*k)
        P = pairs(c)
        heavy = {"d": (2, 6.)} if not ok else {}
        assert best(s["kY"], P, {})["least error"] < .3                # both can meet with free masses, only near 1/alpha = 8.5
        assert (best(s["kY"], P, heavy)["least error"] < .3) == ok


def test_baryon_and_lepton_number():
    c, s = case("A7^2D5^2 c", 5)
    on, Z = left(c, s["case"], s["x"])
    assert np.abs(c.p[on] @ Z.T).max() < 1e-7 and np.abs(Z @ c.A).max() < 1e-6 and len(Z) == 3
    n = numbers(c, on, Z)
    assert max(n["errors"]) < 1e-9
    cone = c.cone(on)
    assert not any(c.allowed(o, cone) for o in ("u d d", "Q Q Q L", "Q Q ~d")) and c.allowed("Q u H_u", cone) and c.allowed("Q d H_d", cone)
    # u u d e needs the u kind with a mirror mass, never two or three light ones
    lu = n["u kinds with the up coupling"]
    st = c.s.st
    assert all(cone(st["u"][i][1] + st["u"][j][1] + d[1] + e[1]) is None for i in lu for j in lu for d in st["d"] for e in st["e"])

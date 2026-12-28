# ruff: noqa: E501
"""Targeted test of the task orders-2532: `python orders_2532_test.py` (or pytest on this file); about a minute, repository files only (plane point)."""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e6_fi_2532 as fi  # noqa: E402
import no_partners as npa  # noqa: E402
import orders_2532 as o  # noqa: E402

M = fi.model()
D = json.loads(o.DATA.read_text())


def test_rule_against_the_old_one():
    """With one and two scalars the rule is that of e6_region_masses (independent code)."""
    r, w, neu = o.Rule(M), o.matter(M), sorted(M.neutral)
    r.use(neu)
    for k in ("Q", "u", "d", "L", "e", "O", "T"):
        a, b = w[k], w[k + "b"]
        one, two = set(M.cubic(a, b, M.neutral)), set(M.quartic(a, b, neu, neu))
        for i in a:
            for j in b:
                fs = [M.F[i], M.F[j]]
                assert ((i, j) in one) == (r.solution(fs, 1) is not None), (k, i, j)
                assert ((i, j) in two) == (r.solution(fs, 2) is not None), (k, i, j)


def test_stored_orders():
    """Some stored orders, computed again; no entry has a lower order than the group of the rules allows."""
    r, w = o.Rule(M), o.matter(M)
    r.use(o.vev_sets(M)["D-flat"])
    t = D["plane"]["D-flat"]["masses"]
    for k in ("Q", "O", "T", "S'", "E"):
        assert [[r.order([M.F[i], M.F[j]], 4)[0] for j in w[k + "b"]] for i in w[k]] == [[min(z[0], o.NO) if z[0] <= 4 else o.NO for z in v] for v in t[k]["orders"]]
    for sets in D.values():
        for s in sets.values():
            for v in s["masses"].values():
                assert all(min(z) == o.NO for x, y in zip(v["orders"], v["never"], strict=True) for z, n in zip(x, y, strict=True) if n)


def test_discrete_charge():
    """The seven neutral pairs outside the untwisted Q, d and L carry the same Z3; the untwisted Q pair does not."""
    c = o.classes(M)
    assert {k: {z[2] for z in c[k]} for k in ("O", "S'", "E", "T", "u")} == {"O": {2}, "S'": {1}, "E": {1}, "T": {2}, "u": {2}}
    assert c["Q"] == {((3, 1), (3, 1), 1), ((0, 0), (0, 0), 0)}


def test_integers_and_forces():
    """(K, Lam) of the orders at the generic point against the direction the forces ask for, and the least misses."""
    goal = [npa.target(o.tr.string_mass(x), 2) for x in (4, 16, 24)]
    assert all(-0.16 < z[1] / z[0] < -0.13 for z in goal)
    want = {"all neutral": (21, -21, 7.9), "D-flat": (17, -24, 8.4), "all but W6": (21, -11, 5.8)}
    for name, (k, lam, low) in want.items():
        t = D["generic"][name]
        c = [(o.ONE.get(a, a), z) for a, v in t["masses"].items() for z in o.least(v["orders"])[0]]
        assert tuple(sum(z * npa.KL[a][i] for a, z in c) for i in (0, 1)) == (Fr(k), Fr(lam)), name
        assert low < min(z[1] for z in o.scan(t, (1,), np.exp(np.arange(-7, 0, 0.5)))[1]) < 9.5, name


def test_couplings():
    """With the nu vevs one up coupling needs no vev; the second family is not later than the third in down."""
    t = D["generic"]["all neutral"]
    assert o.exponents(t, {0: 0})["up"] == [0, 3, 3]
    e = o.exponents(t, dict.fromkeys(range(11), 0))
    assert e["up"] == [0, 1, 1] and e["down"] == [1, 1, 1] and e["lepton"][:2] == [1, 1]


def test_triplet_mass_and_proton():
    """Counterexample to 'a mass of the charged-under-W triplet opens a decay contact': the field with W = 6 alone gives the first and none of the second; with the fifteen fields A it opens QQu*e*."""
    f, w = fi.fields(M), o.matter(M)
    r = o.Rule(M)
    r.use(fi.closed(M, f["odd"]))
    assert min(r.order([M.F[i], M.F[j]], 2)[0] for i in w["T"] for j in w["Tb"]) == 1
    assert not any(fi.proton(M, f["odd"]).values())
    assert [k for k, v in fi.proton(M, sorted(f["odd"] + f["A"])).items() if v] == ["QQu*e*"]


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("passed", name, flush=True)

# ruff: noqa: E501, E741
"""Checks of nosusy-confine.   Run: python -m pytest -o addopts= -q nosusy_confine_test.py"""
import itertools
from fractions import Fraction as F

import numpy as np
from nosusy_confine_filter import bound, forces
from nosusy_confine_scan import study
from nosusy_e6_engine import Left, states
from nosusy_e6_good import gap
from nosusy_e6_integer import study as old
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra

L6 = Left("E6E6E6A2A2")
V = (0, 17, 47, 9, 20)


def test_no_hidden_charge_gives_the_old_search():
    a = {(r["c"], r["w"], e["kY"], tuple(np.round(e["Y"], 3))) for r in study(L6, V, 17 / 3)["sm"] for e in r["sol"] if not e["H"]}
    b = {(r["c"], r["w"], e["kY"], tuple(np.round(e["Y"], 3))) for r in old(L6, V, 17 / 3)["sm"] if r["nQ"] == 3 for e in r["sol"] if e["miss"] == 0}
    assert a == b and a


def test_neutral_composites_have_integer_charge():
    """Independent of w': sums of two or three massless states whose H weight lies in the root lattice of H have an electric charge that fits their colour; some single states do not."""
    W = (3, 38, 135, 10, 9)
    s = states(L6, W)
    al, p = algebra(s["gauge"]), np.vstack([s["fermion"][1], s["scalar"][1]])
    n = 0
    for r in study(L6, W, 17 / 3)["sm"]:
        for e in r["sol"]:
            if not e["fractional"]:
                continue
            c, a = al[r["c"]][1], al[r["w"]][1]
            c, _ = orient(s["fermion"][1], c, a)
            q = p @ ((c[0] + 2 * c[1]) / 3 + a[0] / 2 + np.array(e["Y"]))
            cow = np.vstack([np.linalg.pinv(al[f][1]).T for f in e["H"]])   # weight in the root lattice of H: integer products with the coweights
            x = np.unique(np.round(np.c_[q, p @ cow.T] % 1, 4) % 1, axis=0)
            for k in (1, 2, 3):
                for t in itertools.combinations_with_replacement(range(len(x)), k):
                    y = x[list(t)].sum(0)
                    if np.abs(y[1:] - np.round(y[1:])).max() < 1e-2:
                        assert abs(y[0] - round(y[0])) < 1e-2
            n += 1
    assert n


def test_single_groups_for_five_thirds():
    """k_Y = 5/3 from the rung 17/3 needs a minuscule class of norm 2: SU(8), SU(9), SO(16) up to rank 18."""
    out = [f"SU({n})" for n in range(2, 20) for k in range(1, n // 2 + 1) if F(k * (n - k), n) == 2] + [f"SO({2 * n})" for n in range(4, 19) for v in (F(1), F(n, 4)) if v == 2]
    assert out == ["SU(8)", "SU(9)", "SO(16)"]


def test_forces_without_hidden_group():
    pr = {(3, 2, .1667): 3, (3, 1, -.3333): 6, (1, 2, .5): 9, (1, 1, 1.): 3}
    xs = np.arange(2., 25, 1.)
    assert abs(forces(pr, {}, [], 3., xs)[0] - gap(pr, 3.)[0]) < .02


def test_hidden_index():
    """The 27 of E6 as weights: index 3."""
    from nosusy_e6_engine import comp, lattice
    s = comp("E6")[1]
    x = lattice("E6", 1)
    p = x[np.abs((x * x).sum(1) - 4 / 3) < 1e-6]
    z = np.zeros((2, 9))
    r = bound(p, z, z[:1], np.zeros(9), [s])
    assert len(p) == 27 and [v[1].tolist() for v in r.values()] == [[3.]]

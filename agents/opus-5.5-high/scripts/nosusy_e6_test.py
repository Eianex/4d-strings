# ruff: noqa: E501, E741
"""Checks of nosusy-e6.   Run: python -m pytest -o addopts= -q nosusy_e6_test.py"""
import itertools
from collections import Counter

import numpy as np
import pytest
from nosusy_e6_engine import Left, comp, states, vec
from nosusy_e6_integer import study
from nosusy_e6_parity import FAM, light, nets
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra

L6 = Left("E6E6E6A2A2")


def test_engine_reproduces_the_e8_e8_e6_list():
    """Same (algebra, tachyons, scalars, fermions) as the independent class of nosusy_z3_model for the first strings of its list."""
    from nosusy_z3_class import shift, triples
    from nosusy_z3_model import Model
    L = Left("E8E8E6")
    l8, l6 = comp("E8")[4], comp("E6")[4]
    mine = Counter()
    for i, j in itertools.combinations_with_replacement(range(27), 2):
        for k in range(139):
            x = 3 * sum(y[1] @ y[1] for y in (l8[i], l8[j], l6[k]))
            if l6[k][2] == 0 and abs(x - round(x)) < 1e-6 and i < 3:
                s = states(L, (i, j, k))
                mine[tuple(n for n, _ in algebra(s["gauge"])), s["tachyon"], len(s["scalar"][1]), len(s["fermion"][1])] += 1
    for _, V in triples()[0][5:200:40]:
        m = Model("E", *shift(V)).massless()
        assert mine[tuple(n for n, _ in algebra(m["roots"])), m["tachyons"], len(m["sc"][0]), int((m["fe"][2][:, 0] > 0).sum())]


@pytest.mark.parametrize("V", [(0, 17, 47, 9, 20), (0, 8, 22, 2, 16), (22, 38, 92, 9, 20)])
def test_green_schwarz(V):
    p = states(L6, V)["fermion"][1]
    z = np.random.default_rng(1).normal(size=33)
    z -= np.repeat(z.reshape(11, 3).mean(1), 3)
    assert abs(((p @ z)**3).sum() - (p @ z).sum() * (z @ z) / 4) < 1e-6


def test_exact_families_and_halves():
    V = (0, 17, 47, 9, 20)
    s = states(L6, V)
    al, p, h = algebra(s["gauge"]), s["fermion"][1], s["fermion"][0][:, 1]
    r = [(x, y) for x in study(L6, V, 17 / 3)["sm"] for y in x["sol"] if y["miss"] == 0 and y["kY"] == 3]
    assert r and s["tachyon"] == 0
    x, y = r[0]
    c, a = al[x["c"]][1], al[x["w"]][1]
    c, _ = orient(p, c, a)
    n = [nets(p[h == k], c, a, np.array(y["Y"])) for k in (0, 1)]
    assert n == [FAM, {}] and light(*n) == 0


def test_partition_function_is_invariant():
    from nosusy_e6_masses import M6, lam, nm
    M, t = M6(L6, (0, 17, 47, 9, 20)), .13 + 1.07j
    o, w = np.zeros((1, 33)), np.zeros((1, 1, 13))
    z = [(lam(M, o, w, x) * nm.etas(x)).ravel()[0] for x in (t, t + 1, -1 / t)]
    assert max(abs(z[1] / z[0] - 1), abs(z[2] / z[0] - 1)) < 1e-8
    assert abs(3 * vec(L6, M.label) @ vec(L6, M.label) - round(3 * vec(L6, M.label) @ vec(L6, M.label))) < 1e-9


def test_only_standard_species_means_whole_families():
    """Net numbers of the five species of the Standard Model with the Green-Schwarz relation sum (p.z)^3 = 3 z^2 (t.z), sum p.z = 12 t.z: one solution, whole families, for any k_Y except 17/3."""
    import sympy as sp
    a, d, u, v, e, T, k = sp.symbols("a d u v e T k")
    r = sp.Rational
    eq = [2 * a - d - u, a / 3 + d / 3 - 2 * u / 3 - T, a / 2 - v / 2 - T, a + d - 2 * u - v + e - 12 * T, a / 36 + d / 9 - r(8, 9) * u - v / 4 + e - r(3, 2) * k * T]
    s = sp.solve(eq, [d, u, v, e, T], dict=True)[0]
    assert s == {d: a, u: a, v: a, e: a, T: 0}
    m = sp.Matrix([[sp.diff(x, y) for y in (d, u, v, e, T)] for x in eq])
    assert sp.solve(m.det(), k) == [r(17, 3)]

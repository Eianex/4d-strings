# ruff: noqa: E501, E741
"""Focused checks of the task origin-18.   Run: python -m pytest -o addopts= -q FILE   (under a minute)"""
import numpy as np
import origin18_lemma as le
from nosusy_z3_class import kac
from nosusy_z3_model import E8
from origin18_masses import A8, Golay, func, vacuum
from origin18_nine import R8, coset, modes, right


def test_counts_and_modular_covariance():
    for S, n in ((Golay(), 324), (A8(), 414)):
        assert sum(x[3] for x in S.scalars) == n
        assert abs(np.mean([vacuum(S, x / 16 + 2.5j) for x in range(16)]) + 1476) < .1
        z, t = np.array([.21 + .17j]), .13 + 1.07j
        a = func(S, S.scalars, z, t)
        for b in (func(S, S.scalars, z + 1, t), func(S, S.scalars, z + t, t), func(S, S.scalars, z, t + 1), func(S, S.scalars, -z / t, -1 / t) / abs(t)**4):
            assert np.abs(b / a - 1).max() < 1e-6


def test_lemma_point_by_point():
    for (_, name, _), (fit, bare, pred, cur) in le.universal().items():
        assert fit < 1e-12
        if name == "(9,9)":
            assert bare > 1e-3 and abs(pred / cur - 1) < 1e-4
        else:
            assert bare < 1e-12 and abs(pred) < 1e-6


def test_total_derivative():
    for u in le.US:
        a, b = (le.quadrature(.13 + 1.07j, *u, n) for n in (80, 160))
        assert abs(b + (b - a) / 3) < 1e-4                                  # midpoint rule, error h^2


def test_order_three_with_the_engine_of_order_nine():
    """Turn 1/3 on E8 x E8: the five level-matched pairs of shifts with 90, 54, 18, 18 and 0 tachyons of origin-11 (6 states for each pair of levels here)."""
    k8 = [V for V, _ in kac(R8, 3)]
    c = [coset(E8, V, 3.) for V in k8]
    w, R, out = modes([1 / 3], 1.2), right(4 / 3 - 2), []
    for i in range(len(c)):
        for j in range(i, len(c)):
            L = {}
            for x, m in c[i].items():
                for y, n in c[j].items():
                    for e, f in w.items():
                        k = round(162 * (1 / 9 - 1)) + (x + y) / 2 + e
                        L[k] = L.get(k, 0) + m * n * f
            if all(abs(((a - next(iter(R))) / 54) % 1 * (1 - ((a - next(iter(R))) / 54) % 1)) < 1e-9 for a in list(L)[:3]):
                out.append(6 * sum(R[e] * L.get(e, 0) for e in R if e < 0))
    assert sorted(out) == [0, 18, 18, 54, 90]

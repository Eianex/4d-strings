# ruff: noqa: E501
"""Tests of the task nosusy-class.  Run: python -m pytest -o addopts= -q nosusy_class_test.py"""
from fractions import Fraction as Fr

import numpy as np
import pytest
from higgs_zero_list import COEF
from nosusy_class_count import index
from nosusy_class_group import content, raising, recipe_signs, rep
from nosusy_class_right import canon, energies, group, half_turn_in_e6, study, susy
from nosusy_class_slopes import study as slopes
from nosusy_e6_engine import Left, comp, states, vec
from nosusy_htypes_flat import Mass
from nosusy_nine_matter import fermion_matrix, vectors
from nosusy_nine_model import String

C = (9, 13, 105, 1, 22)
TH = (Fr(4, 3), Fr(1, 3), Fr(1, 3))


@pytest.fixture(scope="module")
def left():
    return Left("E6E6E6A2A2")


def test_right_side():
    """(-1)^F gives no massless odd scalar; the only other extension of order 2 is a half turn of two planes, with one supersymmetric odd sector and lowest energy -1/6."""
    z = (Fr(1), Fr(0), Fr(0))
    assert susy([TH]) and not susy([TH, z])
    odd = [g for g in group([TH, z]) if g not in group([TH])]
    assert len(odd) == 3 and all(0 not in energies(g) for g in odd)
    assert sorted(min(energies(g, Fr(1))) for g in odd) == [Fr(-1, 2), Fr(1, 6), Fr(1, 6)]
    two = {}
    for (_, zero), v in study(TH, 6).items():
        for m, h, low, s, n in v:
            if m == 2:
                two.setdefault((zero, low, n, s), set()).add(frozenset(group([TH, h])))
    assert {k: len(v) for k, v in two.items()} == {(False, Fr(-1, 2), 0, 0): 1, (True, Fr(-1, 6), 3, 1): 3}
    assert canon((Fr(1), Fr(1), Fr(0))) == (0, 0, 0)


def test_half_turn_exists():
    h = half_turn_in_e6()
    assert h["commute"] and h["h^2 = 1"] and h["trace h"] == -2 and h["det(1 - h theta)"] == 3 and h["det(1 - theta)"] == 27 and h["h = -1 on the quotient"]


@pytest.mark.parametrize("V", [C, (3, 23, 23, 3, 3), (13, 24, 137, 0, 23)])
def test_parity_is_gauge(left, V):
    s, d = states(left, V, ("fermion", "scalar")), 3 * vec(left, V)
    r = np.vstack([np.pad(comp(t)[0], ((0, 0), (left.off[c], left.off[-1] - left.off[c + 1]))) for c, t in enumerate(left.types)])
    xi = r[np.abs(r @ d % 1 - .5) < 1e-5][0]
    for k, want in (("fermion", 2), ("scalar", 1)):
        a = s[k][0][:, 1]
        x = 3 * s[k][1] @ xi - a / 2
        assert np.abs(x - np.round(x)).max() < 1e-5 and len(set(a.tolist())) == want


def test_nets_are_multiples_of_three(left):
    s = states(left, C, ("fermion",))["fermion"]
    q = np.random.default_rng(0).normal(size=s[1].shape[1])              # generic charge: tells every weight from its opposite
    for a in (0, 1):
        x = np.round(s[1][s[0][:, 1] == a] @ q, 5)
        assert all((np.sum(x == v) - np.sum(x == -v)) % 3 == 0 for v in set(x.tolist()))


def test_slopes(left):
    m = Mass(COEF)
    assert slopes(left, C, m)["slopes"] == pytest.approx([10.2064] * 4, abs=1e-3)
    assert slopes(left, (13, 24, 137, 0, 23), m)["slopes"][2:] == pytest.approx([2.184, -.2444], abs=1e-3)


def test_yukawas_are_gauge_covariant(left):
    """X^T M(f) + M(f) X + M(X f) = 0 for random f: the sign that nosusy-nine missed."""
    s = String(left, C, Mass(COEF))
    g = np.random.default_rng(1)
    f = g.normal(size=(len(s.W), 3)) + 1j * g.normal(size=(len(s.W), 3))
    names = vectors(s, f)[2]
    E = raising(s, s.W, s.C, 0)
    T, sig = rep(s.W, names, E), recipe_signs(s, E)
    P, cl, M = fermion_matrix(s, f, 0)
    e = raising(s, P, cl, 0)
    R = rep(P, names, e)
    assert all(v * sig[k] >= 0 for k, v in recipe_signs(s, e).items())
    c = g.normal(size=len(names))
    X, Y = np.einsum("g,gij", c, R), np.einsum("g,gij", c, T)
    assert np.abs(X.T @ M + M @ X + fermion_matrix(s, Y @ f, 0)[2]).max() < 1e-8


def test_index_and_content():
    p = np.array([[1., -1, 0, 0], [0, 0, 0, 1]])
    c, a = np.array([[1., -1, 0, 0], [0, 1, -1, 0]]), np.zeros((1, 4))
    assert index(p[1:], c, a, np.array([0, 0, 0, 1.])) == {"1,1.000": 1} and callable(content)

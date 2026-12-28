# ruff: noqa: E501
"""Focused tests of nosusy-fall.  Run: python -m pytest -o addopts= -q FILE"""
import itertools

import nosusy_e6_masses as em
import nosusy_fall_lattice as nf
import nosusy_fall_strings as fs
import nosusy_z3_masses as nm
import numpy as np
import pytest

V = (15, 120, 126, 5, 16)


@pytest.fixture(scope="module")
def fall():
    s = fs.setup(V, fs.seven()[V])
    t = fs.triples(s)[0, 4, 5]
    assert t[1]
    return nf.Fall(V, t[0])


def test_parent_equals_the_old_partition_function(fall):
    M = em.M6(nf.L6, V)
    M.sec = [(0, 0), (0, 1)]
    t = .13 + 1.07j
    old = (em.lam(M, np.zeros((1, 33)), np.zeros((1, 1, 13)), t) * nm.etas(t))[0] * t.imag
    assert abs(old - fall.value(nf.eight(12.), np.zeros(3), t)) < 1e-6 * abs(old)


def test_boosted_sum_is_modular_and_matches_the_states(fall):
    E, w, t = nf.eight(12.), np.array([.2, .1j, .05]), .13 + 1.07j
    a = fall.value(E, w, t)
    assert abs(a - fall.value(E, w, t + 1)) < 1e-6 * abs(a)
    assert abs(a / abs(t)**2 - fall.value(E, w, -1 / t)) < 1e-5 * abs(a)
    m, d, _ = fall.states(E, w)
    v = np.mean([fall.value(E, w, complex(k / 32, 1.5)) for k in range(32)])
    assert abs(v - d @ np.exp(-3 * np.pi * m)) < 1e-4


def test_gradient_second_derivative_and_stored_masses(fall):
    X = nf.Eight().at(np.array([.2, .1j, .05]))
    P, g = fall.slope(X.vectors(9.))
    assert abs((fall.slope(X.at(np.array([1e-4, 0, 0])).vectors(9.))[0] - P) / 1e-4 - g[0].real) < .5
    v = fs.exact(fall)
    assert abs(v + 11.3) < .3
    m, e = fs.masses(V, 23)
    assert abs(m[[0, 4, 5]].mean() - v) < 1.5 * e[[0, 4, 5]].mean()


def test_lines_and_the_rule_for_w():
    ln = [x for x, _ in fs.lines().values()]
    assert len(set(ln)) == 12 and all(len(x) == 3 for x in ln)
    # two lines of different classes share one letter, two of the same class none; one more line never covers the nine letters unless the three are parallel
    c = dict(fs.lines().values())
    for a, b in itertools.combinations(ln, 2):
        assert len(a & b) == (c[a] != c[b])
        full = [x for x in ln if len(a | b | x) == 9]
        assert (c[a] == c[b]) == bool(full)
    # any choice of one line in each class has three lines through one letter: a quartic term is always allowed for some copy
    k = [[x for x in ln if c[x] == i] for i in range(4)]
    assert all(any(len(x & y & z) for x, y, z in itertools.combinations(q, 3)) for q in itertools.product(*k))


def test_the_end_is_a_wall(fall):
    z = np.zeros(3)
    P0 = fall.slope(nf.eight(9.))[0]
    P, g = fall.slope(nf.eight(9., .6585, 1j))
    assert 240 < P - P0 < 252 and np.linalg.norm(g) < 2
    assert abs(fall.lowest(nf.eight(9., .6585, 1j), z)) < 1e-4 and fall.lowest(nf.eight(9., .4, 1.), z) < -.02

# ruff: noqa: E501
"""Targeted test of core_family.py (exact fractions, under a second): PYTHONPATH=src:agents/opus-5.5-high/scripts pytest agents/opus-5.5-high/scripts/test_core_family.py"""
from fractions import Fraction as Q

import core_family as F


def test_family_is_the_only_handed_set():
    assert len(F.kinds()) == 7
    assert F.is_family(*F.solve(F.kinds()))
    for k in (Q(1), Q(5, 4), Q(3, 2), Q(5, 3), Q(7, 3), Q(8, 3) - Q(1, 10**9)):
        assert F.is_family(*F.solve(F.kinds(k)))
    assert not F.solve(F.kinds(Q(1) - Q(1, 10**9)))[1]
    assert len(F.solve(F.kinds(Q(8, 3)))[1]) == 2


def test_each_hypothesis_counts():
    for f in (F.steps, F.drop, F.kY, F.fractions, F.level2):  # their asserts hold the counterexamples
        f()


def test_halves_with_equal_quark_and_lepton_families():
    M = F.kinds(Q(5, 3), 2)
    L, B = F.solve(M, range(5), F.photon(M).values())
    q, n, z = (L.index(x) for x in ((3, 2, Q(1, 6)), (1, 2, Q(1, 2)), (3, 2, Q(-1, 3))))
    assert len(B) == 2 and all(-v[n] == v[q] - 2 * v[z] for v in B)  # n_L = n_Q - 2 z

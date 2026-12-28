# ruff: noqa: E501
"""Focused checks of review_astra_gap, review_astra_forms and review_astra_tail (about one minute).
Run: PYTHONPATH=agents/opus-5.5-high/scripts python -m pytest -q -o addopts= agents/opus-5.5-high/scripts/review_astra_test.py"""
import numpy as np
from review_astra_forms import Theory, complete, whole
from review_astra_gap import divisor, equations, flow, minimum, reduce, reps


def test_claims():
    rr = reps(1)
    assert len(equations(1, rr)) == len(rr) == 6
    rr = reps(2)
    e = equations(2, rr)
    assert (len(rr), len(e), divisor(e, rr)) == (17, 13, 139)
    e = reduce([r for _, r in e] + flow(2, rr))
    assert len(e) == 14 and minimum(e, rr)[:2] == ("optimal", 178)
    rr = reps(3)
    assert minimum(equations(3, rr), rr, equal=3)[:2] == ("optimal", 165)


def test_hidden_group_breaks_139():
    rr = reps(2, 2, "bound")
    assert minimum(equations(2, rr, hidden=2, points=150), rr, equal=1)[1] == 175
    rr = reps(1, 3, "bound")
    assert len(equations(1, rr, hidden=3, points=150)) == len(rr)


def test_complete():
    assert complete(2, 8) == (5, 5, 5) and round(Theory(2).dim(5), 6) == 5
    rr = reps(2)
    x = minimum(reduce([r for _, r in equations(2, rr)] + flow(2, rr)), rr)[2]
    assert whole(2, 8, rr, x)[0] < 1e-2


def test_first_cylinder():
    from review_astra_tail import PI, C, Lattice, R, kernel
    if np.finfo(np.longdouble).eps > 1e-30:
        return
    z = (np.arange(48) + R(1) / 2) / 16 + 6j
    g = kernel(z, C(12j) + R(1) / 7, Lattice(6)).real.mean() * -3 / (4 * PI**4)
    assert abs(2 * g + R(320) / 3) < 1e-4

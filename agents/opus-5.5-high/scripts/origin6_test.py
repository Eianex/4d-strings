# ruff: noqa: E501
"""Targeted test of origin-6: pytest -o addopts= FILE (PYTHONPATH as in the scripts)."""

from collections import Counter

import numpy as np
import origin6_other_models as o
import origin6_reading as r
import pytest
from origin6_lattice import SIG
from origin6_limit import scan, t3


@pytest.fixture(scope="module")
def m():
    return t3()


def test_t3_and_the_flat_direction(m):
    assert (len(m.fields), len(m.roots), len(m.P)) == (932, 60, 6)
    orthogonal, bad, left, neutral = r.flat(m)
    assert orthogonal and neutral and not bad and left == "A4 A2 A2 A1"  # D = 0 for every generator, SM untouched
    z = m.null_planes(1, 0)[0] @ m.I
    assert np.abs((z * SIG) @ z.T).max() < 1e-9 and np.abs(z[:, :22] @ m.sm.T).max() < 1e-7  # tower: p_L^2 = p_R^2, neutral (stored charges carry 6e-9 of rounding)


def test_limits_reproduce_t3(m):
    seen = scan(m, 6)
    assert len(seen) >= 7
    twisted = m.count([v for v in m.local if v @ m.J > 0])
    for (_, n_v, n_h, tachyons, fermions), z in seen.items():
        assert n_h - n_v == 244 and tachyons == fermions == 0
        d = m.limit(z)
        assert r.six_law(m, d, np.random.default_rng(1)) < 1e-8
        pts = m.points(d)
        assert sum((m.count(p["loc"]) for p in pts), Counter()) == twisted
        assert max(r.point_law(m, p)[0] for p in pts) < 1e-9
        assert np.allclose(sum(np.array(n) for n in r.read(m, d)["N_f (Q, u, d, l, e)"]), 3)


def test_three_is_not_forced():
    a, b = (1.25,) * 5, (0.25,) * 5
    assert r.options([a, b, a, b]) == [1, 3, 5]
    assert r.options([(1.5,) * 5, (0,) * 5] * 2) == [0, 3, 6]


def test_two_planes_and_yukawas(m):
    e = r.eight(m)
    assert (e["rank"], e["right"], abs(e["det"]), e["group"], e["SM neutral"]) == (18, 3, 1, "D10 E7", True)
    assert r.yukawas(m) == {"up": {"III": 1, "FIF": 4}, "down": {"III": 1, "FIF": 4}}


@pytest.mark.parametrize("i, c, fixed", [(1, 5, (1, 1, 1, 5, 5)), (2, 4, (2, 0, -4, 2, 4))])
def test_t1_t2(i, c, fixed):
    x = o.t_model(i)
    assert max(t[3] for t in o.table(x)) == c
    whole, points, seen = o.study(x, 1)
    assert whole == (3,) * 5 and points == fixed and all(v[0] and v[1] == 0 for v in seen.values()) and seen


def test_m1_and_su3_seven():
    rows = o.m1()
    assert sum(x[6] for x in rows) == 131  # neutral fields; it was 43 while the Gram matrix was missing in the hypercharge (R12484)
    assert sorted((x[0], *x[4:]) for x in rows if x[7]) == [((0, 1), 9, 2, 3, 2), ((0, 1), 11, 5, 5, 3), ((2, 1), 6, 1, 6, 1), ((3, 0), 2, 1, 2, 1), ((4, 0), 6, 1, 6, 1)]
    ok, gap = o.su3_seven()
    assert ok and gap[1] == 0 and gap[2] > 0

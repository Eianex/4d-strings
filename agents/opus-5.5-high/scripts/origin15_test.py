# ruff: noqa: E501
"""Directed test of origin-15 (seconds).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -o addopts= FILE"""
import numpy as np
import origin15_counts as oc
import origin15_mass as om


def test_bound():
    assert [oc.exponents(d)["N max"] for d in (10, 8, 6, 4)] == [1, 1, 2, 4]
    assert [oc.exponents(d)["second copy fits"] for d in (10, 8, 6, 4)] == [False, False, True, True]


def test_eight():
    r = oc.eight()
    assert r["shortest 9 (P+v)^2 in one E8"] == 8 and r["(9,9) states per point"] == 81 and r["84 per E8"] == 84
    assert sorted(r["copies allowed by the anomaly"].values()) == [[], [3]]
    assert r["lowest left level of the twisted sector"] == 0


def test_six_and_four():
    a, b, c = oc.six(np.zeros(16)), oc.six(np.r_[[0, 0], np.ones(6), np.zeros(8)] / 3), oc.u16()
    assert [x["n_H - n_V"] for x in (a, b, c)] == [244] * 3
    assert a["copies of one charge, p^2/2 = 7/9"] == [9] and b["copies of one charge, p^2/2 = 7/9"] == [3]
    assert oc.ring() == 491 and oc.ring((1,) * 5, 5) == 101 and oc.heisenberg()["commutant"] == 1


def test_right_side():
    assert len(om.right_charges()) == 4
    P, T = "plane", "point"
    first = lambda f: min(len(f) + k for k in range(6) if om.couplings(f, k))  # noqa: E731
    assert om.couplings([P] * 3, 0) and [k for k in range(1, 5) if om.couplings([P] * 3, k)][0] == 3
    assert [first(f) for f in ([P, T, T], [P, T, P], [P] * 4, [P] * 3 + [T], [T] * 4)] == [4, 5, 7, 6, 6]


def test_masses():
    e = np.eye(3)
    d, low = om.distance(np.outer(e[0], e[1]))
    assert abs(d - 0.5) < 1e-6 and low == 0.5
    assert om.overlap(n=200) >= 1 - 1e-9
    x, y = om.one_family(np.array([1.0, 0.3, -0.2]), np.array([0.2, 0.9, 0.4]))
    assert abs(x - y) < 1e-12
    assert [k for k, v in om.standard_products().items() if (3 * v).denominator == 1] == ["nu"]

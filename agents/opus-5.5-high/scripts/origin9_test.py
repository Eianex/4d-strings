# ruff: noqa: E501
"""Directed test of origin-9 (about one minute).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -o addopts= FILE"""
import numpy as np
import origin9_eight as e8
import origin9_mixed as mx
import origin9_relation as rel
import sympy as sp
from origin9_frozen import G_E6, G_E8, cls_of, shifts
from origin9_gamma import basis, classes, neighbour, pairs_triangles, spectrum, yukawa


def test_relation():
    r, (N, k3, L, mu, t) = rel.relation()
    assert sp.expand(r.subs(N, 3) / -3 - ((3 * L - 5 * k3) * mu - (3 * L - 2 * k3) * t)) == 0
    assert rel.allowed(1, 1, 4) == [0] and rel.allowed(2, 2, 4) == [0, 2]


def orders(order):
    """A few D = 8 models: starting shifts and neighbours."""
    rng = np.random.default_rng(1)
    out = []
    while len(out) < 12:
        if order == 3:
            v = [x for x in shifts("E6", 3) if cls_of("E6", 3 * x) == 0]
            a = (["E6"] * 3, 1, G_E6, [([v[rng.integers(len(v))] for _ in range(3)], (4 / 3,), 3)])
        else:
            v, w = shifts("E8", 6), [x for x in shifts("A2", 6) if cls_of("A2", 6 * x) == 0]
            a = (["E8", "E8", "A2"], 1, G_E8, [([v[rng.integers(len(v))], v[rng.integers(len(v))], w[rng.integers(len(w))]], (1 / 3,), 6)])
        try:
            b, sig, nl = basis(*a)
        except ValueError:
            continue
        for _ in range(3):
            b = neighbour(b, sig, nl, rng)
            out.append((b, sig, nl))
    return out


def test_even():
    for b, sig, nl in orders(3):
        _, r, t0, t1, t2, u, v, f0, s, _ = e8.counts(b, nl)
        assert t0 == t2 == v == 0 and r == 54 + t1 + 15 * u + 81 * f0
        sp_ = spectrum(b, sig, nl)
        c = classes(sp_["sc"], nl)
        if f0 == 0:  # same charges for fermions and scalars, and couplings = triangles of one class
            assert len(sp_["fe"]) == s and sum(yukawa(sp_["sc"], sp_["fe"], nl).values()) == 12 * sum(pairs_triangles(p)[1] for p in c.values())
            assert s == 648 - 4 * t1 + 30 * u


def test_odd():
    for b, _, nl in orders(6):
        x = np.array(e8.counts(b, nl))
        assert e8.I1 @ x == 0 and e8.I2 @ x == 0


def test_no_weight_one():
    good = {k for k, ts in e8.components(["A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "D4", "D5", "D6", "D9", "E6", "E7", "E8"], 30).items() for t in ts if all(z[0] != 1 for z, _ in t)}
    assert good == {("A2", 1), ("A5", 2), ("A8", 3), ("E6", 2), ("E6", 3), ("E7", 3), ("E8", 3)}
    assert all(most is None or most < least for _, _, most, least in e8.odd_bound())


def test_four():
    d = mx.study(*mx.load("D4_closed_a"))
    assert d["closed"] and d["graded"] and d["tachyons"] == 0 and d["net complex"] == 312 and d["t3 / (t1 z^2)"] == 0.25
    assert d["sets of five letters"]["exact flat direction"] == 89


def test_four_without_supersymmetry():
    b, sig, nl = mx.load("D4_nosusy_closed")
    s = spectrum(b, sig, nl)
    assert not len(s["tach"]) and not len(s["ino"]) and len(s["fe"]) == 704
    c = classes(s["sc"], nl)
    assert all(pairs_triangles(p) == (0, 0) for p in c.values())
    assert all(np.abs(p @ np.linalg.lstsq(p, np.ones(len(p)), rcond=None)[0] - 1).max() < 1e-6 for p in c.values())
    d = np.round(((s["fe"] - s["fe"][0]) ** 2) @ sig).astype(int) % 2
    left = s["fe"][d == 0][:, :nl]
    have = {tuple(np.round(x, 4) + 0.0) for x in left}
    assert not any(tuple(np.round(-x, 4) + 0.0) in have for x in left)
    z = np.random.default_rng(0).normal(size=nl)
    assert abs(((left @ z) ** 3).sum() / ((left.sum(0) @ z) * (z @ z)) - 0.25) < 1e-6


def test_half_turn():
    import origin9_half as h

    assert all(h.right_parts().values()) and len(h.right_parts()) == 6

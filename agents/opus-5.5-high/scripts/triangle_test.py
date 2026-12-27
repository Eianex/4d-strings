# ruff: noqa: E501, E741
"""Targeted test of the task triangle: run `python triangle_test.py` (or pytest on this file); about ten seconds, repository files only."""

import json
import sys
from fractions import Fraction as Fr
from math import exp, log, pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import triangle as tr  # noqa: E402
from relations3_forces import K1, L1, slope  # noqa: E402
from scipy.optimize import linprog  # noqa: E402


def test_integers():
    """k, l agree with R8446; the six normals are all the edges; the Q pair drops out of the first; sfermions drop out too."""
    for p in K1:
        assert tr.KL[p] == (K1[p], L1[p]) and tuple(Fr(z) for z in tr.B[p]) == slope(p)
    assert {tuple(map(int, v)) for v in tr.normals()} == {v if v > (0, 0) else (-v[0], -v[1]) for v in tr.FACETS.values()}
    assert [tr.dot(tr.FACETS["k-l"], p) for p in tr.STANDARD] == [0, 1, 2, -2, -1, 7, -3]
    assert abs(float(tr.weight((1, -1))) - 26 / 3 * pi) < 1e-12
    b = tr.string_mass(8)
    a, c = tr.target(b, 3e3), tr.target(b, 3e3, partners={"sfermions": 1e10})
    assert abs(np.dot((1, -1), a - c)) < 1e-9 and np.dot((1, -1), a) > 48


def test_polygon():
    """The polygon condition is the same as solving the two equations (linear programme, random caps): necessary and sufficient."""
    rng, seen = np.random.default_rng(3), set()
    g = np.array([[float(z) for z in tr.KL[p]] for p in tr.STANDARD]).T
    for _ in range(300):
        T, cap = tr.target(tr.string_mass(rng.uniform(1, 12)), 10 ** rng.uniform(3, 11)), rng.uniform(0, 40, 7) * (rng.random(7) < 0.5)
        lp = linprog(np.zeros(7), A_eq=g, b_eq=T, bounds=[(0, c) for c in cap], method="highs").status == 0
        poly = all(np.dot(v, T) <= sum(max(0, float(tr.dot(v, p))) * c for p, c in zip(tr.STANDARD, cap, strict=True)) + 1e-9 for v in tr.FACETS.values())
        assert lp == poly
        seen.add(lp)
    assert seen == {True, False}


def test_carriers():
    """Of the seven kinds only the d pair gives, by one exchange, a four-fermion operator with |dB| = |dL| = 1 (cubic couplings)."""
    key = "exchange with dB != 0 (where, vertex, vertex, |dB|, |dL|, four matter fields)"
    ops = {p: [o for o in tr.numbers([p])[key] if o[-1]] for p in tr.HEAVY}
    assert {p for p, o in ops.items() if o} == {"d"} and len(ops["d"]) == 4
    assert not any(tr.numbers([p])[key] for p in "QLe8W")
    assert tr.numbers(["u"])["symmetries kept"]["L, all terms"]


def test_means():
    """Equal couplings: c (M M^+)^-1 c^+ is at least |c|^2 exp(-2 sum w ln m); with couplings spread evenly, |c|^2 / |det M|^(2/n).  Different couplings: it can vanish."""
    rng = np.random.default_rng(5)
    for n in range(1, 7):
        for _ in range(50):
            m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            c = rng.normal(size=n) + 1j * rng.normal(size=n)
            u, s, _ = np.linalg.svd(m)
            w = abs(c.conj() @ u) ** 2
            a = (c.conj() @ np.linalg.inv(m @ m.conj().T) @ c).real
            assert a >= w.sum() * exp(-2 * (w / w.sum()) @ np.log(s)) * (1 - 1e-9)
            e = u @ np.exp(2j * pi * rng.random(n))
            assert (e.conj() @ np.linalg.inv(m @ m.conj().T) @ e).real >= n * abs(np.linalg.det(m)) ** (-2 / n) * (1 - 1e-9)
    m = np.diag([1.0, 2.0])
    assert abs(np.array([1, 0]) @ np.linalg.inv(m @ m.T) @ np.array([0, 1])) == 0


def test_stored():
    """Data: no stored point is below its bound, and M15 is reproduced."""
    d = json.load(open(Path(__file__).resolve().parents[1] / "data" / "triangle.json"))
    assert all(r["holds"] for r in d["M15"]["forces"]) and d["M3"]["violations"] == 0 and d["T3"]["excess"] <= 0.05
    assert abs(d["M15"]["forces"][1]["from the inequalities with the same masses"] - 4.69) < 0.05
    assert d["contents"]["polygon minus linear programme (3 TeV, masses above 0.01): largest, least"][0] <= 0.02
    big = tr.string_mass(8)                                                    # five dangerous d of M15 at the string scale, the sixth at 1e-4, light Q: recorded miss 2.97
    bound = (tr.need(big, 3e3, {}, "-l") + log(big / 3e3) - log(1e4)) / float(tr.weight((0, -1)))
    assert 2.7 < bound < 2.98


if __name__ == "__main__":
    for f in (test_integers, test_polygon, test_carriers, test_means, test_stored):
        f()
        print(f.__name__, "passed")

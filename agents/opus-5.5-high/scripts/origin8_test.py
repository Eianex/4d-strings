# ruff: noqa: E501
"""Targeted test of the task origin-8.  Run: pytest -o addopts= FILE  (under a minute)."""

import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import origin8_joint as jo
import origin8_room as room
import origin8_twist as tw

DATA = Path(__file__).parent.parent / "data" / "origin8_models.json"


def test_room():
    lo, two, hi = room.forces()
    assert (lo, two, hi) == (4, F(57, 10), 12) and hi < 26 - 10
    assert all(room.forces()[0] <= room.c("A", 2, a) + room.c("A", 1, b) + 1 < hi for a in range(1, 40) for b in range(1, 40))
    w = room.witness()
    assert w["Q u Hu"] and w["Q d Hd"] and w["L e Hd"] and w["room used by E8"] == 8 and min(w["copies of each field"].values()) >= 3
    assert all(h <= 1 for lev in ((1, 1, F(5, 3)), (2, 2, F(10, 3))) for h in room.matter(*lev).values()) and room.least_ky() == 1
    assert all(a <= b for a, b in room.controls().values())


def test_cyclic_twists():
    """Number of shifts, charge-sum law without any fitted sign, and which numbers of quark doublets appear."""
    want = {"D=4 order 3": (5, {0, 18, 36, 54}), "D=8 order 3, no SUSY": (5, None), "D=4 order 4": (12, {0, 8, 16}), "D=4 order 2 on the planes, no SUSY": (14, {0, 16, 32}), "D=8 order 2 on the plane, no SUSY": (14, None)}
    for name, (models, q) in want.items():
        r = tw.scan(name)
        assert r["models"] == models and r["law"] < 1e-12
        assert q is None or set(r["net quark doublets"]) == q
        single = set(r["net number of one weight in one sector"])
        assert single == {"D=4 order 3": {3, 27}, "D=8 order 3, no SUSY": {1, 3}}.get(name, single)


def test_order_six_breaks_the_rule():
    """Z6-II without lines: 2 and 4 families of quark doublets, and the remainder mod 3 comes only from the sectors that leave the order 3 plane quiet (asserted inside)."""
    r = tw.scan("D=4 Z6-II")
    assert r["models"] == 61 and r["law"] < 1e-12 and {2, 4, 8} <= set(r["net quark doublets"]) and 3 not in r["net quark doublets"]


def test_eight_dimensions_counterexample():
    """D = 8, order 3, no line, SO(14) x U(1) x E8: 1 + 3 = 4 net spinors."""
    p = next(x for x in tw.kac(3) if round(x @ x) == 4)
    P = np.r_[p, np.zeros(8)]
    w, m, s = tw.net((2 / 3,), 3, P)
    r, _ = tw.frames(P, 3)
    r = r[(np.rint(r @ P).astype(int) == 0) & (np.abs(r[:, :8]).sum(1) > 0)]
    assert len(r) == 84
    f = np.random.default_rng(0).normal(size=16)
    pos = r[r @ f > 0]
    simple = np.array([a for a in pos if not any(np.abs(a - b - c).max() < 1e-9 for b in pos for c in pos)])
    d = np.rint(w @ simple.T).astype(int)
    top = (d >= 0).all(1) & (d.sum(1) == 1)
    deg = (simple @ simple.T < -0.5).sum(1)
    ends = np.flatnonzero(deg == 1)
    fork = int(np.flatnonzero(deg == 3)[0])
    spin = [e for e in ends if simple[e] @ simple[fork] < -0.5]
    n = [int(m[top & (d[:, e] == 1)].sum()) for e in spin]
    assert sorted(n) == [-4, 4]                                              # the two spinors are conjugate: one net number, 4


def test_reflection_models():
    """Stored order 3 models: exactly N families, two lines at most, and the symmetry with W -> -W."""
    for e in json.load(DATA.open()):
        w, flips, fr, y = np.array(e["w"]), np.array(e["flips"]), [np.array(x) for x in e["colour, weak"]], np.array(e["Y"])
        assert np.all(np.rint(w @ w.T) % 3 == 0) and np.all(np.rint(np.diag(w @ w.T)) % 6 == 0) and not w[3].any()
        _, p, m, err = qk.states(w)
        n, kinds = jo.nets(p, m, fr, y)
        assert err < 1e-9 and kinds == 5 and {abs(x) for x in n.values()} == {e["N, untwisted, reflections"][0]}
        assert jo.is_symmetry(w, flips) and np.abs(flips @ np.array([*fr, y]).T).max() < 1e-9 and abs(2 * y @ y - 5 / 3) < 1e-9


def test_arithmetic():
    r = jo.residues(24)
    assert [n for n in r if r[n]["safe for 2^a 3^b"]] == [n for n in r if n % 6 in (3, 5)]
    assert all(not r[n]["t of order 3^b"] for n in r if n % 3 == 0)              # every multiple of 3
    assert [n for n in r if n % 3 == 0 and not r[n]["t of order 2^a"]] == [3, 9, 15, 21]
    assert jo.poles(3)[0] is None and jo.poles(6)[0] < 1e15 and jo.poles(9)[0] < 1e8
    assert jo.poles(6, False)[0] is None and jo.poles(9, False)[0] < 5e17

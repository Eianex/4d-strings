# ruff: noqa: E501
"""Targeted test of task m1-exact (kept here, not in tests/, by the rules of the delegated work); stored numbers only, no label files.  Run: python FILE   (some seconds)."""

import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import mpmath as mp

DATA = Path(__file__).resolve().parents[1] / "data"
VAC, TAB = (json.loads((DATA / f"m1_exact_{n}.json").read_text()) for n in ("vacuum", "tables"))
SET = "3:35:[2, 2, 1]:u2.0:l6"


def test_vacuum():
    """F of 19 equations and D of the 22 charges and of the hidden roots at the stored vevs, from the exported terms: V < 1e-50; the terms of degree 5 and more are a tenth of the exact ones."""
    mp.mp.dps = 70
    c = VAC["check"]
    v = [mp.exp(mp.mpc(*z)) for z in c["log vevs (then log of the unknowns of the null vector)"]]
    u, f, low, high = c["charges (rows) times"], defaultdict(mp.mpc), mp.mpf(0), mp.mpf(0)
    for r, e, a, known in c["terms of F (equation, exponents, coefficient)"]:
        z = mp.mpc(*a) * mp.fprod(v[i] ** k for i, k in e)
        f[r] += z
        if sum(k for _, k in e) < 4:
            assert known
            low += abs(z)
        else:
            high += abs(z)
    d = []
    for q, t in zip(c["charges"], c["D: sum |v|^2 charge = -trace / (48 pi^2 times)"], strict=True):
        t = Fraction(t)
        d.append(mp.fsum(k * abs(x) ** 2 for k, x in zip(q, v, strict=True)) / u + mp.mpf(t.numerator) / t.denominator / (48 * mp.pi**2) / u)
    o = [mp.fsum(k * mp.conj(v[i]) * v[j] for i, j, k in g) for g in c["raising operators on the vevs"]]
    assert len(f) == 19 and len(v) == 35 and max(abs(x) for x in v) < 0.6
    assert mp.fsum(abs(x) ** 2 for x in [*f.values(), *d, *o]) < mp.mpf(10) ** -50
    assert 0.09 < high / low < 0.11


def test_parts():
    """No part of the scan has three massive families in W; no cubic top with every mass at nine vevs or before and two unknowns to spare."""
    rows = TAB["parts"]["rows"]
    assert len(rows) == 80 and max(sum(z["ranks by classes"]) for z in rows) == 7
    assert all("uude" in z["allowed by classes"] for z in rows)
    assert not [z for z in rows if z["least vevs of the first Yukawa"]["up"] == 0 and max(z["least vevs of the last mass"].values()) <= 9 and z["excess to every degree"] >= 2]
    assert TAB["cubic top"]["asked"] == TAB["cubic top"]["done"] == 22 and TAB["cubic top"]["parts"] == 0


def test_independence():
    """The 35-vev set has zeros for every draw, with the drawn numbers times 0.1 to 10, and to degree 10."""
    z = TAB["independence"]
    assert z["key"] == SET and z["names"] == VAC["names"]
    for r in [*z["draws"], *z["drawn numbers times"]]:
        assert r["zeros"] >= 9 and float(r["V"]) < 1e-50
    ten = TAB["zeros of the 35-vev set to degree 10"]
    assert {r["draw"] for r in ten} == {1, 2, 3, 4} and all(r["followed"] == min(10, r["zeros"]) and float(r["V"]) < 1e-50 for r in ten)


def test_physics():
    """At the stored point: three light families, every extra pair above 1e14 GeV, no dimension 4 term; forces missed by 3 to 4 in 1/alpha.  The 37-vev set of m4-exact keeps a d pair under 10 GeV."""
    for o in TAB["physics"]["pten"]["draws"]:
        assert o["light"] == {"Q": 3, "Qb": 0, "d": 3, "db": 0, "e": 3, "eb": 0, "L": 4, "H": 1, "u": 3}
        assert min(min(v) for v in o["masses, GeV"].values()) > 1e14 and o["up"][0] > 0.4 and 3 < o["forces"]["miss of 1/alpha"] < 4
        assert o["proton"]["dimension 4: u d d, Q L d, L L e"] == [0.0, 0.0, 0.0] and o["proton"]["least m_S of the bound, GeV"] > 1e11
    for o in TAB["physics"]["p37"]["draws"]:
        assert min(o["masses, GeV"]["d"]) < 10


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)

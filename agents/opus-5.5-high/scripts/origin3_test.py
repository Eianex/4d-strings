# ruff: noqa: E501
"""Targeted test of the task origin-3.  Run: pytest -o addopts= FILE  (about a minute)."""

import numpy as np
import origin2_weights as ow
import origin3_families as fam
import origin3_law as law
import origin3_quarks as qk
import sympy as sp


def test_family_sums():
    f = law.family()
    a, b, w, y = sp.symbols("a b w y")
    assert f[1] == f[3] == 0 and f[5] != 0
    assert sp.expand(f[5] - sp.Rational(5, 9) * (y - 3 * a) * (y - 3 * b) * (y + 3 * a + 3 * b) * (y - 2 * w) * (y + 2 * w)) == 0
    z2 = 2 * (a**2 + a * b + b**2) + 2 * w**2 + sp.Rational(5, 6) * y**2        # levels 1, 1, 5/3
    assert sp.expand(f[7] - sp.Rational(7, 4) * z2 * f[5]) == 0
    assert f[5].subs({a: 0, b: 0, w: 0}) != 0                                    # hypercharge alone is enough
    assert sp.expand(f[5].subs(w, y / 2)) == 0                                   # colour and electric charge are not
    assert [D for D in law.dims_with(5) if D <= 10] == [4]


def test_outside_spectra():
    r = law.external()
    for name, k in (("D=4 SU(3)^7", "M3"), ("D=4 T3", "M3 (= t3)"), ("D=4 M1", "M3"), ("D=8 SU(9)^2 with (9,9)", "M5")):
        assert r[name][k] < 1e-10
    assert r["D=4 M1"]["t3"] > 1 and r["D=8 SU(9)^2 with (9,9bar)"]["M5"] > 0.1       # controls
    k = law.k3()
    assert k["M4"] < 1e-9 < k["t4"]


def test_same_form_in_ten_dimensions():
    """E8 x E8 in D = 10, spinor of SO(16): sum of p1...p8 over E8 is Delta/2, so the form is again E4 Delta with N = 1."""
    p = ow.e8_vectors(6) / 2
    n = np.rint((p**2).sum(1)).astype(int) // 2
    s = [round(2 * float(p[n == k].prod(1).sum())) for k in range(4)]
    assert s == [0, 1, -24, 252]


def test_z3_families():
    assert fam.z3_bound()["gcd"] == 1
    found = fam.z3_e8()[0]
    assert set(found) == {0, 1, 3, 4, 6, 9, 10, 12, 18, 36}
    for n in (1, 4):
        c = fam.check(n)
        assert c["residual"] < 1e-11 and abs(abs(c["N"][1]) - n) < 1e-7


def test_quarks():
    for lines in (0, 1, 2):
        o, _, worst, trip = qk.scan(40, lines, 5)
        assert worst < 1e-10 and trip == 0 and all(k % 3 == 0 for k in o)

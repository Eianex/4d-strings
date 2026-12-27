# ruff: noqa: E501
"""Targeted test of m4-exact, from the stored numbers only.
1. The stored zeros of M4 (32, 25 and 35 vevs) and M1 (32 and 37) are zeros of F and D in 80 digits; at the 35-vev one the calculated cubic and quartic terms carry the equations.
2. 32 vevs: two gauge charges show that 58.2 and 82.0 divide every term of F(91.1) at any degree, and 58.2 82.0 is one of its terms: F = X0 (1 + J).
3. The closed coefficients of degree 5 are the same number in the two equations 53.0 and 53.1 of one hidden doublet, up to sign.
Run: python FILE
"""

import json

import mpmath as mp
import numpy as np
from m1_m4_test import DATA, potential


def load(n):
    return json.loads((DATA / n).read_text())


def test_zeros():
    for n, big in (("m4_exact_zero_M4_32.json", 0.58), ("m4_exact_controlled_M4_25.json", 0.42), ("m4_exact_controlled_M4_35.json", 0.25), ("m4_exact_controlled_M1_32.json", 0.25), ("m4_exact_controlled_M1_37.json", 0.26)):
        v, top = potential(load(n)["check"])
        print(n, "V", mp.nstr(v, 3), "largest vev", mp.nstr(top, 3))
        assert v < mp.mpf("1e-50")
        assert top < big
    d = load("m4_exact_controlled_M4_35.json")
    assert all(r["zeros"] == r["of"] and r["degree 5 and more over degree 3 and 4"] < 0.03 for r in d["draws"])


def test_bracket():
    d = load("m4_exact_zero_M4_32.json")
    c, names = d["check"], d["names"]
    q = np.array(c["charges"], float)
    row = c["fields of the equations"].index("91.1")
    terms = [e for r, e, _, _ in c["terms of F (equation, exponents, coefficient)"] if r == row]
    assert [[names.index(x), 1] for x in ("58.2", "82.0")] in terms
    for plus, minus in (("58.2", ("41.1", "41.2", "81.1")), ("82.0", ("42.1", "81.1"))):
        w = np.array([1.0 if n == plus else -1.0 if n in minus else 0.0 for n in names])
        y, *_ = np.linalg.lstsq(q.T, w, rcond=None)
        assert np.abs(q.T @ y - w).max() < 1e-9, "not a combination of the gauge charges"
        assert all(sum(w[i] * k for i, k in e) == 1 for e in terms)   # every term has charge +1, and only this field carries a positive one
    print("bracket: certificate holds on", len(terms), "terms")


def test_doublet():
    r = {(x["F of"], *sorted(x["vevs"])): x["r"] for x in load("m4_exact_coefficients.json")["rows"]}
    a, b = r["53.0", "56.0", "69.0", "83.1", "91.3"], r["53.1", "56.0", "69.0", "83.1", "91.2"]
    assert abs(a + b) < 1e-12
    assert abs(a - 0.4820191071) < 1e-9


if __name__ == "__main__":
    test_zeros()
    test_bracket()
    test_doublet()
    print("pass")

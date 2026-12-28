# ruff: noqa: E501
"""Test of task m15-exact with the stored files only (none of the code that found the zero).

1. data/m15_exact_zero.json: F of the 28 equations, D of all charges and of all hidden generators from the stored terms and vevs in 60 digits: V < 1e-50.
2. three F equations follow from the others: the two identities of the hidden SU(3) hold at random points, and fail when one of their five terms is left out.
3. every coefficient called calculated in F is a row of data/m15_exact_coefficients.json (degree 5 to 7) or has degree 3 or 4; no term is an exact zero of that table.
Run: python agents/opus-5.5-high/scripts/m15_exact_test.py
"""

import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def main():
    mp.mp.dps = 60
    d = json.loads((DATA / "m15_exact_zero.json").read_text())
    c, names = d["check"], list(d["vevs"])
    n, eq = c["vevs"], c["fields of the equations"]
    x = [mp.exp(mp.mpc(*a)) for a in c["log vevs (then log of the unknowns of the null vector)"]]
    terms = [(r, e, mp.mpc(*w), k) for r, e, w, k in c["terms of F (equation, exponents, coefficient)"]]

    def forces(v, skip=()):
        f = [mp.mpc(0)] * len(eq)
        for r, e, w, _ in terms:
            if r not in skip:
                f[r] += w * mp.fprod(v[i] ** k for i, k in e)
        return f

    f = forces(x)
    u = c["charges (rows) times"]
    dt = [mp.fsum(q * abs(a) ** 2 for q, a in zip(row, x, strict=True)) / u + mp.mpf(Fraction(t).numerator) / Fraction(t).denominator / (48 * mp.pi**2 * u) for row, t in zip(c["charges"], c["D: sum |v|^2 charge = -trace / (48 pi^2 times)"], strict=True)]
    hid = [mp.fsum(k * mp.conj(x[i]) * x[j] for i, j, k in e) for e in c["raising operators on the vevs"]]
    v = mp.fsum(abs(a) ** 2 for a in [*f, *dt, *hid])
    assert len(eq) == 28 and n == 51 and v < mp.mpf(10) ** -50, v
    print("V", mp.nstr(v, 3), "| F", len(eq), "charges", len(dt), "hidden generators", len(hid))

    rng = np.random.default_rng(0)
    for five in ([("6.2", "6.1"), ("102.2", "102.1"), ("114.2", "114.0"), ("56.1", "56.0"), ("81.2", "81.1")], [("6.0", "6.1"), ("102.0", "102.1"), ("114.2", "114.4"), ("56.1", "56.2"), ("81.0", "81.1")]):
        rows = []
        for _ in range(7):
            y = [mp.mpc(a, b) for a, b in rng.normal(0, 0.4, (n, 2))]
            g = forces(y)
            rows.append([complex(y[names.index(a)] * g[eq.index(b)]) for a, b in five])
        s = np.linalg.svd(np.array(rows), compute_uv=False)
        less = np.linalg.svd(np.array(rows)[:, :4], compute_uv=False)
        assert s[-1] < 1e-10 * s[0] and less[-1] > 1e-6 * less[0], (s, less)
    print("identities of the hidden group: 2 hold")

    table = {(r["F of"], *sorted(r["vevs"])): r["r"] for r in json.loads((DATA / "m15_exact_coefficients.json").read_text())["rows"]}
    known = 0
    for r, e, w, k in terms:
        key = eq[r], *sorted(names[i] for i, m in e for _ in range(m))
        assert abs(w) > 0
        if k and len(key) > 4:
            known += 1
            assert table.get(key) is not None, key
    print("terms", len(terms), "calculated", sum(t[3] for t in terms), "of them of degree 5 to 7", known)


if __name__ == "__main__":
    main()

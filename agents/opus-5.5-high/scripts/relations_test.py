# ruff: noqa: E501
r"""Targeted test of reports/relations.md; needs only files of the repository, a few seconds.

1  for random charges (no anomaly condition put in) the combinations of anomalies are EXACTLY the left minus the right side of E1 and E2: the paper proof, with indices computed from the representations
2  the three products QQQL, uude, udd follow from E1 and E2 for random charges
3  the Z4^R of the Standard Model with two Higgs doublets (matter 1, Higgs 0, W 2) obeys both with mu, all masses and no extra pair: the exception 4 t = 0; with t of order 3 there is none (all choices of classes)
4  R1 and R2 run alike on both sides; the class of every one-loop spectrum in data/z3xz6_sib_fields.json is proportional
Run: python relations_test.py
"""

from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
from random import Random

import numpy as np
import relations_rg as rg
import relations_structures as st

# (colour dimension, colour index, weak dimension, weak index, Y); every index normalised to 1/2 for the fundamental
SM = {"Q": (3, Fr(1, 2), 2, Fr(1, 2), Fr(1, 6)), "u": (3, Fr(1, 2), 1, 0, Fr(-2, 3)), "d": (3, Fr(1, 2), 1, 0, Fr(1, 3)), "L": (1, 0, 2, Fr(1, 2), Fr(-1, 2)), "e": (1, 0, 1, 0, Fr(1)), "8": (8, 3, 1, 0, Fr(0)), "W": (1, 0, 3, 2, Fr(0))}


def anomalies(fields, t):
    """A3, A2, A_Y with the fermion charge x - t/2 and gauginos t/2."""
    a = [3 * t / 2, 2 * t / 2, Fr(0)]
    for k, x in fields:
        n3, i3, n2, i2, y = SM[k]
        f = x - t / 2
        a[0] += i3 * n2 * f
        a[1] += i2 * n3 * f
        a[2] += n3 * n2 * y * y * f
    return a


def draw(rnd):
    r = lambda: Fr(rnd.randint(-40, 40), 6)  # noqa: E731
    t = r()
    s = {k: [r() for _ in range(3)] for k in "QudLe"}
    hu, hd = r(), r()
    f = [(k, x) for k, v in s.items() for x in v] + [("L", hu), ("L", hd)]
    ep = {}
    for k in "QudLe":
        ep[k] = Fr(0)
        for _ in range(rnd.randint(0, 2)):
            a, b = r(), r()
            f += [(k, a), (k, b)]
            ep[k] += a + b - t
    for k in "8W":
        a = r()
        f.append((k, a))
        ep[k] = 2 * a - t
    q, u, d, el, e = (sum(s[k]) for k in "QudLe")
    v = {"t": t, "mu": hu + hd, "dU": q + u + 3 * hu - 3 * t, "dD": q + d + 3 * hd - 3 * t, "dE": el + e + 3 * hd - 3 * t, "l": el - 3 * hd}
    return f, v, ep, {"QQQL": 3 * q + el, "uude": 2 * u + d + e, "udd": u + 2 * d}


def main():
    rnd = Random(1)
    for _ in range(200):
        f, v, p, op = draw(rnd)
        a3, a2, ay = anomalies(f, v["t"])
        t, mu = v["t"], v["mu"]
        e1 = mu - (4 * t + v["dD"] - v["dE"] + p["Q"] + p["d"] + 4 * p["8"] - p["L"] - p["e"] - p["W"])
        big = p["Q"] - p["u"] - p["d"] + p["L"] - 3 * p["8"] + 2 * p["W"]
        e2 = op["QQQL"] - (8 * t - 4 * mu + v["dU"] + v["dD"] - big)
        assert a2 + ay - Fr(8, 3) * a3 == e1
        assert 2 * (a2 - a3) == e2
        assert op["uude"] - (4 * t - 2 * mu + v["dU"] + v["dE"] + big) == -e2
        assert op["udd"] - (t + mu + v["dD"] + big + v["l"]) == -e2
    print("1, 2: anomalies = identities for 200 random draws, exact")

    def classes(n, t):
        """(mu, QQQL) allowed by both identities in Z_n with every delta and epsilon zero, all charges of the families free."""
        return {(m, (8 * t - 4 * m) % n) for m in range(n) if (m - 4 * t) % n == 0}
    assert classes(4, 2) == {(0, 0)}
    for t in (1, 2):
        assert all(m == t for m, _ in classes(3, t))
    hit = {n for n, t in product(range(1, 13), range(12)) if t < n and np.gcd(t, n) == 1 and any(m == 0 for m, _ in classes(n, t))}
    assert hit == {1, 2, 4}
    print("3: mu neutral with all masses only for t of order", sorted(hit))
    r = rg.running(np.random.default_rng(3))
    assert max(r["one loop in the logarithms"]) < 1e-13 and min(r["size of one side"]) > 1
    n = 0
    for name, w, q in st.read("z3", Path(__file__).parents[1] / "data" / "z3xz6_sib_fields.json"):
        _, k, far = st.sums(w, q)
        assert far < 1e-12 and np.allclose(k, [1, 1, 5 / 3, 12]), name
        n += 1
    print("4: running", r["one loop in the logarithms"], "| Z3 x Z6 spectra", n)


if __name__ == "__main__":
    main()

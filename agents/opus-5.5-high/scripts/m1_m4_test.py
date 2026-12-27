# ruff: noqa: E501
"""Targeted test of m1-m4-lists: the stored zeros are zeros of F and of every D, computed again in 80 digits from the stored numbers only; the exact cubic terms have the stored moduli.
Run: python FILE [data/m1_m4_vacuum_*.json ...]
"""

import json
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

DATA = Path(__file__).resolve().parents[1] / "data"


def potential(c):
    """(V, largest vev) from the block "check" of a stored zero."""
    mp.mp.dps = 80
    z = [mp.mpc(a, b) for a, b in c["log vevs (then log of the unknowns of the null vector)"]]
    n, u = c["vevs"], c["charges (rows) times"]
    x = [mp.exp(a) for a in z[:n]]
    f = {}
    for r, e, (a, b), _ in c["terms of F (equation, exponents, coefficient)"]:
        f[r] = f.get(r, 0) + mp.mpc(a, b) * mp.exp(sum(k * z[i] for i, k in e))
    d = []
    for row, t in zip(c["charges"], c["D: sum |v|^2 charge = -trace / (48 pi^2 times)"], strict=True):
        t = Fraction(t)
        d.append((sum(q * abs(a) ** 2 for q, a in zip(row, x, strict=True)) + mp.mpf(t.numerator) / t.denominator / (48 * mp.pi**2)) / u)
    d += [sum(w * mp.conj(x[i]) * x[j] for i, j, w in e) for e in c["raising operators on the vevs"]]
    return mp.fsum(abs(a) ** 2 for a in [*f.values(), *d]), max(map(abs, x))


def test_stored_zeros(files=None):
    files = files or sorted(DATA.glob("m1_m4_vacuum_*.json"))
    assert files
    for p in files:
        r = json.loads(Path(p).read_text())
        v, big = potential(r["check"])
        assert v < mp.mpf("1e-50"), (p, v)
        c3 = {round(abs(mp.mpc(*c)), 5) for _, e, c, known in r["check"]["terms of F (equation, exponents, coefficient)"] if known and sum(k for _, k in e) == 2}
        assert all(any(abs(z * f - m) < 2e-5 for m in (1, 0.445449, 0.793701, 0.707107, 0.890899) for f in (1, 2)) for z in c3), c3
        print(Path(p).name, "V", mp.nstr(v, 3), "largest vev", mp.nstr(big, 3))


if __name__ == "__main__":
    test_stored_zeros(sys.argv[1:] or None)

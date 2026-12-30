"""Checks for reports/core-joints2.md (about one second).

1. Room: the four-point function of N carriers of weights (0, 1/2) bounds N by 2 c.
2. Astra's control SU(2)_10, j = 2: one-valued functions exist only if j = 3 is added.
3. Algebra lemma: abelian even part gives su(2)s and a centre; su(3) breaks a named step.
4. Energy of a string of spin 1/2 on a side of content 12 with N carriers there.
"""

from fractions import Fraction as F
from itertools import product
from math import pi, sin, sqrt


def room():
    """Sum over a, b of <a a b b> z12 z34 = N^2 + N (x/(1-x) - x), x the cross ratio."""
    for n in range(1, 9):
        series = [F(n * n), F(0)] + [F(n)] * 4  # coefficients of x^0 .. x^5
        # compare with the function itself at a rational point, up to the tail
        x = F(1, 1000)
        exact = n * n + n * (x / (1 - x) - x)
        assert abs(exact - sum(a * x**i for i, a in enumerate(series))) < F(2 * n, 10**18)
        for c in (F(3), F(5, 2), F(1, 2)):
            energy = 2 * F(1, 2) ** 2 / c * n * n  # exchange of the energy field, weight 2
            assert (energy <= series[2]) == (F(n, 2) <= c)
    print("weight two channel: N^2/(2c) <= N, so N <= 2c; for c = 3, N <= 6")


K = 10


def q(n):
    return sin(n * pi / (K + 2)) / sin(pi / (K + 2))


def qf(n):
    r = 1.0
    for i in range(2, n + 1):
        r *= q(i)
    return r


def six_j(j, e, f):
    """Quantum Racah coefficient {j j e; j j f} for integer spins."""

    def tri(a, b, c):
        return sqrt(qf(a + b - c) * qf(a - b + c) * qf(b + c - a) / qf(a + b + c + 1))

    lo = max(2 * j + e, 2 * j + f)
    hi = min(4 * j, 2 * j + e + f)
    s = 0.0
    for t in range(lo, hi + 1):
        if t + 1 > K + 1:  # [t+1]! vanishes
            continue
        den = qf(t - 2 * j - e) ** 2 * qf(t - 2 * j - f) ** 2
        den *= qf(4 * j - t) * qf(2 * j + e + f - t) ** 2
        s += (-1) ** t * qf(t + 1) / den
    return s * tri(j, j, e) ** 2 * tri(j, j, f) ** 2


def control():
    j, ch = 2, range(5)
    m = [[sqrt(q(2 * e + 1) * q(2 * f + 1)) * six_j(j, e, f) for f in ch] for e in ch]
    for a, b in product(ch, ch):  # the crossing matrix squares to one
        assert abs(sum(m[a][c] * m[c][b] for c in ch) - (a == b)) < 1e-9
    h = [F(a * (a + 1), K + 2) for a in ch]
    whole = [a for a in ch if h[a].denominator == 1]
    assert whole == [0, 3]
    bad = [a for a in ch if a not in whole]
    alone = [round(m[a][0], 4) for a in bad]
    assert all(abs(v) > 0.4 for v in alone)
    x = -m[1][0] / m[1][3]
    left = [m[a][0] + x * m[a][3] for a in bad]
    assert max(map(abs, left)) < 1e-9
    print("j = 2: vacuum alone crosses into weights", [str(h[a]) for a in bad], alone)
    print(f"       vacuum + {x:.4f} (j = 3) crosses into weights 0 and 1 only")


def mm(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def br(a, b):
    x, y = mm(a, b), mm(b, a)
    return [[u - v for u, v in zip(r, s, strict=True)] for r, s in zip(x, y, strict=True)]


def unit(n, i, j):
    return [[int((a, b) == (i, j)) for b in range(n)] for a in range(n)]


def zero(a):
    return not any(any(r) for r in a)


def algebra():
    # su(2)^r in blocks of two: even part = diagonal, odd part = E12, E21 of each block
    r = 3
    n = 2 * r
    odd = [(2 * b + s, 2 * b + 1 - s) for b in range(r) for s in (0, 1)]
    for (i, j), (k, m) in product(odd, odd):
        c = br(unit(n, i, j), unit(n, k, m))
        opposite = (i, j) == (m, k)
        assert zero(c) != opposite  # non-zero only for a + b = 0
        assert all(c[u][v] == 0 for u in range(n) for v in range(n) if u != v)

    def dot(a, b):  # roots e_i - e_j
        return (a[0] == b[0]) + (a[1] == b[1]) - (a[0] == b[1]) - (a[1] == b[0])

    for a, b in product(odd, odd):
        assert b in (a, a[::-1]) or dot(a, b) == 0
    # su(3) with its diagonal as even part
    roots = [(i, j) for i in range(3) for j in range(3) if i != j]
    broken = [
        (a, b)
        for a, b in product(roots, roots)
        if b != a[::-1] and not zero(br(unit(3, *a), unit(3, *b)))
    ]
    angle = [(a, b) for a, b in product(roots, roots) if b not in (a, a[::-1]) and dot(a, b)]
    assert len(broken) == 12 and len(angle) == 24
    # Jacobi itself: [[X, Xbar], Y] = (a.b) Y
    for a, b in product(roots, roots):
        lhs = br(br(unit(3, *a), unit(3, *a[::-1])), unit(3, *b))
        assert lhs == [[dot(a, b) * v for v in row] for row in unit(3, *b)]
    print("su(2)^3: all steps hold. su(3) with diagonal even part:", len(broken), "ordered pairs")
    print("       of odd elements have an ODD bracket, so that split is not a parity")


def spin():
    for d in range(4, 11):
        n = d - 2
        most = max(k for k in range(0, 20) if F(n + k, 16) <= F(1, 2))
        assert most == 10 - d
    print("spin 1/2 on a side of 12: (D - 2 + N)/16 <= 1/2, N <= 10 - D; in D = 8, N <= 2")


if __name__ == "__main__":
    room()
    control()
    algebra()
    spin()

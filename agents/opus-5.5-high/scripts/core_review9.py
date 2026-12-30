"""Exact check for core-review9: is the number of ground states of the class of g whole?

Left trace at equality: an eta quotient F with one pole.  By S its first
coefficient is prod d^(-r_d / 2).  Each right plane turned by a/N gives
2 sin(pi a/N).  Squares are computed in Z[x]/Phi_N, so nothing is rounded.
Last part: direct count of the stored order-eight string (R11327).
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import gcd, isqrt

QUOT = {6: {2: 2, 3: 3, 1: -1, 6: -6}, 8: {4: 2, 8: -4}, 9: {3: 1, 9: -3}}
PHI = {6: [1, -1, 1], 8: [1, 0, 0, 0, 1], 9: [1, 0, 0, 1, 0, 0, 1]}


def cusps(n, r):
    """order of the quotient at the cusps 1/c of Gamma0(n), in units of the local parameter"""
    return {
        c: sum(F(gcd(c, d) ** 2 * x, d) for d, x in r.items()) * n / (24 * gcd(c, n // c) * c)
        for c in range(1, n + 1)
        if n % c == 0
    }


def rational(poly, n):
    """value of a polynomial in exp(2 pi i / n) if it is rational, else None"""
    p, phi = list(poly), PHI[n]
    k = len(phi) - 1
    while len(p) > k:
        x = p.pop()
        for i in range(k):
            p[len(p) - k + i] -= x * phi[i]
    return p[0] if not any(p[1:]) else None


def square(turn, n):
    """prod (2 sin(pi a/n))^2 = prod (2 - x^a - x^-a)"""
    p = [1] + [0] * (n - 1)
    for a in turn:
        p = [2 * p[i] - p[(i - a) % n] - p[(i + a) % n] for i in range(n)]
    return rational(p, n)


def whole(turn, n):
    c2 = F(1)
    for d, x in QUOT[n].items():
        c2 *= F(d) ** (-x)
    s = square(turn, n)
    if s is None:
        return None, False
    m2 = c2 * s
    return m2, m2.denominator == 1 and isqrt(int(m2)) ** 2 == m2


def acts(turn, n):
    """can a lift of the turn a/n act on vectors and spinors together with order exactly n?"""
    for lift in (0, n):
        t = (turn[0] + lift, *turn[1:])
        sp = [
            sum(e * a for e, a in zip(s, t, strict=True)) for s in product((1, -1), repeat=3)
        ]
        good = [
            k
            for k in range(1, 4 * n)
            if all(k * a % n == 0 for a in t) and all(k * x % (2 * n) == 0 for x in sp)
        ]
        if good[0] == n:
            return True
    return False


def e8(top):
    """vectors of E8 of norm <= top, in halves"""
    out = []
    for par in (0, 1):
        rng = [x for x in range(-4, 5) if x % 2 == par and x * x <= 4 * top]

        def rec(v, left, rng=rng):
            if len(v) == 8:
                if sum(v) % 4 == 0:
                    out.append(tuple(v))
                return
            for x in rng:
                if x * x <= left:
                    rec([*v, x], left - x * x)

        rec([], 4 * top)
    return out


def shifted(lab, n, vecs, top):
    """number of vectors of V + E8 by half norm; V from the Kac labels (Bourbaki), up to 'top'"""
    simple = [[F(1, 2)] + [F(-1, 2)] * 6 + [F(1, 2)], [F(1), F(1)] + [F(0)] * 6]
    simple += [
        [F(-1) if j == i else F(1) if j == i + 1 else F(0) for j in range(8)] for i in range(6)
    ]
    # solve simple . V = lab / n by elimination
    m = [r + [F(x, n)] for r, x in zip(simple, lab[1:], strict=True)]
    for c in range(8):
        p = next(r for r in range(c, 8) if m[r][c])
        m[c], m[p] = m[p], m[c]
        m[c] = [x / m[c][c] for x in m[c]]
        for r in range(8):
            if r != c and m[r][c]:
                m[r] = [x - m[r][c] * y for x, y in zip(m[r], m[c], strict=True)]
    den = 2 * n
    v = [int(m[i][8] * den) for i in range(8)]
    assert all(F(x, den) == m[i][8] for i, x in enumerate(v))
    out = {}
    for w in vecs:
        q = sum((a + n * b) ** 2 for a, b in zip(v, w, strict=True))
        e = F(q, 2 * den * den)
        if e <= top:
            out[e] = out.get(e, 0) + 1
    return out


def stored():
    n, turn = 8, (1, 3, 2)
    labs = [(0, 0, 0, 0, 1, 0, 0, 0, 1), (0, 0, 0, 1, 0, 0, 1, 0, 0)]
    start = -1 + sum(F(a, n) * (1 - F(a, n)) / 2 for a in turn)
    vecs = e8(6)
    print("E8 vectors of norm 0..6:", len(vecs))
    a, b = (shifted(x, n, vecs, -start + F(1, 4)) for x in labs)
    osc = {F(0): 1}
    for w in sorted([F(x, n) for x in turn] + [1 - F(x, n) for x in turn]):
        new = {}
        for e, c in osc.items():
            for k in range(20):
                if e + k * w <= -start + F(1, 4):
                    new[e + k * w] = new.get(e + k * w, 0) + c
        osc = new
    tot = {}
    for (x, i), (y, j), (z, k) in product(a.items(), b.items(), osc.items()):
        e = start + x + y + z
        if e <= F(1, 8):
            tot[e] = tot.get(e, 0) + i * j * k
    print(
        "stored order 8: left levels of the class of g:",
        {str(e): c for e, c in sorted(tot.items())},
        "| times 2 of the left torus:",
        {str(e): 2 * c for e, c in sorted(tot.items())},
        "| F by S: 16 (1 + 4 q^(1/8) + ...)",
    )


def main():
    for n, r in QUOT.items():
        print(
            f"order {n}: weight {F(sum(r.values()), 2)}, orders at the cusps 1/c:",
            {c: str(x) for c, x in cusps(n, r).items()},
        )
        faithful = [t for t in combinations_with_replacement(range(1, n // 2 + 1), 3) if acts(t, n)]
        ok = [(t, isqrt(int(whole(t, n)[0]))) for t in faithful if whole(t, n)[1]]
        print("   faithful turns:", len(faithful), " whole number of ground states:", ok)
        if n == 8:
            for t in ((2, 2, 2), (2, 4, 4), (1, 3, 4)):
                print("   ", t, "multiplicity squared:", whole(t, n)[0])
    print(
        "order 11: exponents", str(F(1, 5)), str(F(-11, 5)), " trace on weight one", str(-F(1, 5))
    )
    stored()


if __name__ == "__main__":
    main()

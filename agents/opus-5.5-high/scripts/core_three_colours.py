# ruff: noqa: E501
"""core-three-colours: what changes in step three when the quark has N colours. Exact, a few seconds.

Every sum runs over fields of ONE hand; right-handed quarks enter as left-handed antiquarks.
c_i = colour charges with sum zero, w = weak charge (+-), y = hypercharge.
Sums of a string with one two-form (R8340): D = 4 asks S_3 = S_1 = 0 for a massless photon,
D = 8 asks S_5 = K S_3 / 24 with K = k3 tr c^2 + k2 tr w^2 + ..., S_n = (sum of charge^n) / n!.
"""

from collections import Counter
from fractions import Fraction as F
from math import factorial

import sympy as sp

t, w, y, k3, k2, A = sp.symbols("t w y k3 k2 A")
out = []


def say(*a):
    out.append(" ".join(str(x) for x in a))


def colour(n):
    c = list(sp.symbols(f"c1:{n}"))
    return [*c, -sum(c)]


def S(fields, n):
    """fields: [(multiplicity, charge polynomial)]"""
    return sp.expand(sum(m * q**n for m, q in fields) / factorial(n))


def family(n):
    """One family as (net number, colour rep, weak, hypercharge)."""
    a = F(1, 2 * n)
    return [(1, "N", 2, a), (1, "Nb", 1, -a - F(1, 2)), (1, "Nb", 1, F(1, 2) - a),
            (1, "1", 2, F(-1, 2)), (1, "1", 1, F(1)), (1, "1", 1, F(0))]  # fmt: skip


# 1. Colour against anticolour, and quark against antiquark
say("1. N | tr c^3 | charges of a family = their opposites? (with Y)")
for n in range(1, 7):
    c = colour(n)
    p3 = sp.factor(sum(x**3 for x in c))
    # weights as exact numbers at a generic point
    pt = [F(7**i, 1) for i in range(n - 1)]
    pt.append(-sum(pt, F(0)))
    col = {"N": pt, "Nb": [-x for x in pt], "1": [F(0)]}
    wt = Counter((a, s, q) for m, r, d, q in family(n) for a in col[r] for s in ((1, -1) if d == 2 else (0,)))
    mirror = wt == Counter((-a, -s, -q) for (a, s, q), m in wt.items() for _ in range(m))
    say(f"   {n} | {'zero' if p3 == 0 else 'not zero'} | {'yes: no hand' if mirror else 'no: it has a hand'}")

# 2. D = 8 with one quark doublet as the only datum
say("2. D = 8. One net quark doublet, A extra net N-plets without weak force; colour and weak only")
for n in range(2, 7):
    c = colour(n)
    f = [(1, x + s * w) for x in c for s in (1, -1)] + [(A, x) for x in c]
    d = sp.expand(S(f, 5) - (k3 * sum(x**2 for x in c) + 2 * k2 * w**2) * S(f, 3) / 24)
    eq = sp.Poly(d, w, *c[:-1]).coeffs() if d != 0 else []
    sol = sp.solve(eq, [A, k3], dict=True) if eq else "every sum is identically zero: nothing forbids it, no hand either"
    say(f"   N = {n}: {sol}")
say("   with A = -2 (colour without net hand):")
for n in range(3, 7):
    c = colour(n)
    f = [(1, x + s * w) for x in c for s in (1, -1)] + [(-2, x) for x in c]
    d = sp.expand(S(f, 5) - (k3 * sum(x**2 for x in c) + 2 * k2 * w**2) * S(f, 3) / 24)
    p3 = sum(x**3 for x in c)
    assert S(f, 3) == 0 and sp.expand(d - 2 * w**2 * p3 / 12) == 0
    say(f"   N = {n}: S_3 = 0 and S_5 = tr c^3 tr w^2 / 12: excluded at every level")

say("   the sum colour^2 weak^2 Y, for every N: coefficient in S_5 of one doublet of hypercharge y")
Yw, Yc = sp.symbols("Yw Yc")  # sums of Y over all handed doublets and over all handed N-plets
for n in range(2, 7):
    c = colour(n)
    p2 = sum(x**2 for x in c)
    s5 = S([(1, t * (x + s * w) + y) for x in c for s in (1, -1)], 5)
    s5 = sp.expand(s5).coeff(t, 4).coeff(w, 2)
    assert sp.expand(s5 - 2 * p2 * y / 4) == 0  # tr w^2 = 2 w^2
# S_3 of any other handed fields: N-plets of charges sum Yc and doublets of charges sum Yw
for n in range(2, 5):
    c = colour(n)
    p2 = sum(x**2 for x in c)
    q1, q2, q3 = sp.symbols("q1 q2 q3")
    f = [(1, t * (x + s * w) + y) for x in c for s in (1, -1)]
    f += [(1, -t * x + q1) for x in c] + [(1, -t * x + q2) for x in c] + [(1, t * s * w + q3) for s in (1, -1)]
    s3 = S(f, 3).coeff(t, 2)
    assert sp.expand(s3 - (p2 * (2 * y + q1 + q2) + 2 * w**2 * (n * y + q3)) / 2) == 0
say("   = y tr c^2 tr w^2 / 4, so 12 y = k3 Yw + k2 Yc; a whole family has Yw = Yc = 0 and is excluded")

say("   quarks alone, no leptons: levels that D = 8 asks for (Y of the quark = y / 2N)")
kY = sp.symbols("kY")
for n in range(2, 6):
    c = colour(n)
    a = sp.Rational(1, 2 * n)
    # y is a free scale for the hypercharge
    f = [(1, x + s * w + a * y) for x in c for s in (1, -1)]
    f += [(1, -x - (a + e * sp.Rational(1, 2)) * y) for x in c for e in (1, -1)]
    d = sp.expand(S(f, 5) - (k3 * sum(x**2 for x in c) + 2 * k2 * w**2 + kY * y**2 / 2) * S(f, 3) / 24)
    say(f"   N = {n}: {sp.solve(sp.Poly(d, w, y, *c[:-1]).coeffs(), [k3, k2, kY], dict=True) or 'no solution'}")
    # hypercharge that does not tell u from d (baryon number)
    f = [(1, x + s * w + y) for x in c for s in (1, -1)] + [(2, -x - y) for x in c]
    d = sp.expand(S(f, 5) - (k3 * sum(x**2 for x in c) + 2 * k2 * w**2 + kY * y**2 / 2) * S(f, 3) / 24)
    say(f"          with baryon number: {sp.solve(sp.Poly(d, w, y, *c[:-1]).coeffs(), [k3, k2, kY], dict=True) or 'no solution'}")

# 3. Charges
say("3. N | Y of the doublet | u, d | baryon charges | fermion? | doublets per family | R for u, d, s")
for n in range(1, 8):
    a = F(1, 2 * n)
    u, d = a + F(1, 2), a - F(1, 2)
    f = family(n)
    dim = {"N": n, "Nb": n, "1": 1}
    an = {"N": 1, "Nb": -1, "1": 0}
    five = [
        sum(m * an[r] * s for m, r, s, q in f),
        sum(m * abs(an[r]) * s * q for m, r, s, q in f),
        sum(m * dim[r] * q for m, r, s, q in f if s == 2),
        sum(m * dim[r] * s * q for m, r, s, q in f),
        sum(m * dim[r] * s * q**3 for m, r, s, q in f),
    ]
    assert five[1:] == [0] * 4 and (five[0] == 0 or n == 1)
    assert n * u * u - n * d * d == 1  # neutral pion to two photons does not see N
    b = [r * u + (n - r) * d for r in range(n + 1)]
    whole = all(x.denominator == 1 for x in b)
    assert whole == (n % 2 == 1) == ((n + 1) % 2 == 0)
    R = n * (u * u + 2 * d * d)
    assert R == F(3, 4) * (n + F(1, n) - F(2, 3))
    say(f"   {n} | {a} | {u}, {d} | {b[0]} .. {b[-1]} | {'yes' if n % 2 else 'no'} | {n + 1} | {R}")

# 4. Cost on the side of the charges, all levels one
say("4. N | cost of Q, u, d with k_Y = 5/3 | least k_Y that lets every member in")
for n in (1, 2, 3, 4, 5, 7, 9, 21):
    a, col = F(1, 2 * n), F(n - 1, 2 * n)
    k = F(5, 3)
    q = [col + F(1, 4) + a * a / k, col + (a + F(1, 2)) ** 2 / k, col + (a - F(1, 2)) ** 2 / k]
    least = max(a * a / (F(3, 4) - col), (a + F(1, 2)) ** 2 / (1 - col), F(1, 3), F(1))
    assert all(x <= 1 for x in q) and least == 1
    say(f"   {n} | {q[0]}, {q[1]}, {q[2]} | {least} (the electron)")
say("   room of 22: k (N^2 - 1)/(k + N) + 3k/(k + 2) + 1 <= 22, equal levels k; largest N:")
for k in (1, 2, 3, 4, 6, 10, 100):
    top = max(n for n in range(2, 40) if F(k * (n * n - 1), k + n) + F(3 * k, k + 2) + 1 <= 22)
    say(f"   k = {k}: {top}")

# 5. The condition that picks exactly three (Shrock, hep-ph/9512430, eq. 2^(N+1) = 4 (N+1))
say("5. whole family in one spinor of SO(2N + 4):", [n for n in range(1, 60) if 2 ** (n + 1) == 4 * (n + 1)])
say("   two colours antisymmetrised = one anticolour:", [n for n in range(2, 60) if n * (n - 1) // 2 == n])

if __name__ == "__main__":
    print("\n".join(out))

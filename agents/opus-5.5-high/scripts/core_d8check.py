"""Independent check of the exclusion of D = 8 (core-d8check, R12780-R12799).

STATUS: symbolic. Written before reading R8300, R8340 and R12522.
Everything is done on explicit weights, with exact fractions.

Conventions: x = iF/2pi; trC^n, trW^n are traces in the triplet and the doublet;
p1 = sum of the squares of the curvature eigenvalues (trR^2 = 2 p1).
One left-handed fermion gives [A-roof ch]_10 = trF^5/120 - p1 trF^3/144 + trF (7 p1^2 - 4 p2)/5760.
"""

from fractions import Fraction as Fr
from itertools import combinations
from random import Random

import sympy as sp

a, b, w, y, p1, p2 = sp.symbols("a b w y p1 p2")
C3 = (a, b, -a - b)
REP3 = {
    "1": [0],
    "3": list(C3),
    "3b": [-c for c in C3],
    "6": [C3[i] + C3[j] for i in range(3) for j in range(i, 3)],
}
REP2 = {1: [0], 2: [w, -w], 3: [2 * w, 0, -2 * w]}
c2, c3 = sum(c**2 for c in C3), sum(c**3 for c in C3)
w2 = 2 * w**2


def ten_form(fields):
    """fields: (net number, colour, weak dimension, hypercharge)."""
    tot = 0
    for n, r3, r2, q in fields:
        for u in REP3[r3]:
            for v in REP2[r2]:
                f = u + v + sp.sympify(q) * y
                tot += n * (f**5 / 120 - p1 * f**3 / 144 + f * (7 * p1**2 - 4 * p2) / 5760)
    return sp.expand(tot)


def colour_cubed(poly):
    """The part proportional to trC^3, as {partner: coefficient}, by exact division.

    It is the part odd under C -> -C: trC^3 is odd and trC^2 is even."""
    odd = sp.expand((poly - poly.subs({a: -a, b: -b}, simultaneous=True)) / 2)
    q, r = sp.div(sp.Poly(odd, a, b, w, y, p1, p2), sp.Poly(c3, a, b, w, y, p1, p2))
    assert r.is_zero
    q = q.as_expr()
    out = {}
    q0 = sp.expand(q.subs({w: 0, y: 0, p1: 0}))
    out["trC^2"] = sp.simplify(q0 / c2)
    out["trW^2"] = sp.expand(q).coeff(w, 2) / 2
    out["Y^2"] = sp.expand(q).coeff(y, 2)
    out["trR^2"] = sp.expand(q).coeff(p1, 1) / 2
    assert sp.expand(q - out["trC^2"] * c2 - out["trW^2"] * w2 - out["Y^2"] * y**2
                     - out["trR^2"] * 2 * p1) == 0
    return out


def so32_flux(seed=1):
    """SO(32) on a two-torus with fluxes q_i: a D = 8 string background with handed matter.

    Returns n_Q, N_3 and the ten-form at random exact points with q.F = 0 and p1 = sum F^2,
    where the four-form of the only two-form vanishes. It must be zero."""
    rng = Random(seed)
    q = [1] * 3 + [0] * 2 + [2, -1, 3, 0, 0, 1, 1, -2, 0, 1, 1]
    roots = []
    for i, j in combinations(range(16), 2):
        for s in (1, -1):
            for t in (1, -1):
                r = [0] * 16
                r[i], r[j] = s, t
                roots.append(r)

    def dot(u, v):
        return sum(x * z for x, z in zip(u, v, strict=True))

    # half of the roots: root and minus root are particle and antiparticle
    pos = [r for r in roots if next(x for x in r if x) > 0]
    n_q = sum(dot(q, r) for r in pos if r[0] == 1 and r[3] and not any(r[5:]))
    n_3 = sum(dot(q, r) for r in pos if r[0] == 1 and not (r[1] or r[2]))
    n_3 -= sum(dot(q, r) for r in pos if r[1] == 1 and r[2] == 1)  # 3 x 3 antisymmetric = 3b
    vals = []
    for _ in range(4):
        f = [Fr(rng.randint(-9, 9)) for _ in range(16)]
        f[15] = -sum(q[i] * f[i] for i in range(15)) / Fr(q[15])
        for pp1 in (sum(x * x for x in f), Fr(3)):
            vals.append(sum(dot(q, r) * (dot(r, f)**5 / 120 - pp1 * dot(r, f)**3 / 144
                            + dot(r, f) * (7 * pp1**2 - 4 * Fr(11)) / 5760) for r in pos))
    return n_q, n_3, vals


def branes():
    """Open strings: stacks (N, n, m) on a two-torus, I_ab = n_a m_b - m_a n_b (two two-forms)."""
    st = [(3, 1, 0), (2, 0, 1)] + [(1, -1, 0)] * 3 + [(1, 0, -1)] * 2
    assert sum(s[0] * s[1] for s in st) == sum(s[0] * s[2] for s in st) == 0
    inter = [[s[1] * t[2] - s[2] * t[1] for t in st] for s in st]
    return inter[0][1], sum(inter[0][j] * st[j][0] for j in range(len(st)))


def su9_squared():
    """Content 84 + 84' + 3 (9,9) of the tachyon-free D = 8 string of R8224, broken as in origin-2.

    Colour: SU(3) of the first SU(9) with the conjugate one of the second (level 2).
    Weak force: two SU(2) of the first SU(9) (level 2)."""
    n1 = [*C3, w, -w, w, -w, 0, 0]
    n2 = [-c for c in C3] + [0] * 6
    ws = [sum(t) for n in (n1, n2) for t in combinations(n, 3)]
    ws += 3 * [u + v for u in n1 for v in n2]
    ten = sum(f**5 / 120 - p1 * f**3 / 144 + f * (7 * p1**2 - 4 * p2) / 5760 for f in ws)
    # colour and weak force of level 1 inside the first SU(9) alone: 3 (9,9) are 27 nonets
    one = [*C3, w, -w, 0, 0, 0, 0]
    ws1 = [sum(t) for t in combinations(one, 3)] + 27 * one
    ten1 = sum(f**5 / 120 - p1 * f**3 / 144 for f in ws1)
    return sp.expand(ten), colour_cubed(sp.expand(ten1))


def hands():
    """Complex conjugation keeps the boost weight and flips the other D/2 - 1 weights."""
    return {d: "flips" if (d // 2 - 1) % 2 else "kept" for d in (4, 6, 8, 10)}


def main():
    # 1. traces on weights
    print("trC^5 = 5/6 trC^2 trC^3:", sp.expand(sum(c**5 for c in C3) - Fr(5, 6) * c2 * c3) == 0)
    print("sextet: trC^3 =", sp.simplify(sum(c**3 for c in REP3["6"]) / c3), "x triplet; trC^5 =",
          sp.simplify(sum(c**5 for c in REP3["6"]) / (c2 * c3)), "trC^2 trC^3")
    n, m = sp.symbols("n_Q n_3")
    q8 = colour_cubed(ten_form([(n, "3", 2, 0), (m, "3", 1, 0)]))
    print("n_Q (3,2) + n_3 (3,1):", {k: sp.factor(v) for k, v in q8.items()})
    # 2. families
    t = sp.Rational
    fam = [(1, "3", 2, t(1, 6)), (1, "3b", 1, t(-2, 3)), (1, "3b", 1, t(1, 3)),
           (1, "1", 2, t(-1, 2)), (1, "1", 1, 1)]
    print("one observed family, factor of trC^3:", colour_cubed(ten_form(fam)))
    d4 = sum(k * (u + v + q * y)**3 / 6 - p1 * k * (u + v + q * y) / 24
             for k, r3, r2, q in fam for u in REP3[r3] for v in REP2[r2])
    print("the same family in D = 4, whole six-form:", sp.expand(d4))
    # 3. exits
    ex = [(4, "3", 2, 0), (1, "3b", 3, 0), (5, "3b", 1, 0)]
    print("4 (3,2) + (3b,3) + 5 (3b,1), whole ten-form:", ten_form(ex))
    n6 = sp.symbols("n_6")
    lev = colour_cubed(ten_form([(n, "3", 2, 0), (m, "3", 1, 0), (n6, "6", 1, 0)]))
    # X4 = 2 k3 trC^2 + 2 k2 trW^2 - trR^2
    print("k3 read from the sums:", sp.factor(-lev["trC^2"] / lev["trR^2"] / 2),
          "; k2:", sp.factor(-lev["trW^2"] / lev["trR^2"] / 2))
    whole, one = su9_squared()
    print("SU(9)^2, colour level 2: whole ten-form", whole, "; one SU(9), level 1:", one)
    print("hand of the antiparticle:", hands())
    print("spin side in D = 8: c =", 15 - 12, ", allowed R energy", Fr(3, 24),
          ", three weak partners cost", Fr(3, 16), ", eight coloured ones", Fr(8, 16))
    nq, n3, v = so32_flux()
    print(f"SO(32) with flux: n_Q = {nq}, N_3 = {n3}, N_3/n_Q = {Fr(n3, nq)}")
    print("  ten-form where the four-form vanishes:", [str(x) for x in v[::2]],
          "; elsewhere nonzero:", all(v[1::2]))
    print("branes at one angle: n_Q, N_3 =", branes())


if __name__ == "__main__":
    main()

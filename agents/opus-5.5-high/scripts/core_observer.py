"""What relativity of the spectrum and of the collisions fixes on one side of a closed string.

One side in light-cone form: content c, cost a, own helicity on top of the D - 2 positions.
Part 1: spectrum only, first three massive levels, exact helicity counts.
Part 2: three-string joinings, exact powers of the three lengths (b1 = x, b2 = 1 - x, b3 = -1).
No string is scanned; the examples are named one by one.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import sympy as sp


def times(p, q, top):
    out = Counter()
    for (n, s), a in p.items():
        for (m, t), b in q.items():
            if n + m <= top:
                out[n + m, s + t] += a * b
    return out


def bosons(helicities, top):
    """Free bosons, one per listed helicity, integer modes."""
    out = Counter({(F(0), 0): 1})
    for s in helicities:
        for n in range(1, int(top) + 1):
            out = times(out, Counter({(F(n * j), s * j): 1 for j in range(int(top) // n + 1)}), top)
    return out


def a2(top):
    """The two bosons on the weight lattice of SU(3): helicity n1 - n3, so 3 -> spin 1."""
    out = Counter()
    for t in (0, 1, 2):
        for n1, n3 in product(range(-6, 8), repeat=2):
            v = [F(n1), F(t - n1 - n3), F(n3)]
            w = sum((u - F(t, 3)) ** 2 for u in v) / 2
            if w <= top:
                out[w, n1 - n3] += 1
    return times(out, bosons([0, 0], top), top)


def spins(p, w):
    """Multiplicity of each spin at weight w; a negative entry means the level is not filled."""
    h = {s: n for (v, s), n in p.items() if v == w}
    big = max(h)
    return {
        j: h.get(j, 0) - h.get(j + 1, 0) for j in range(big + 1) if h.get(j, 0) != h.get(j + 1, 0)
    }


def spectrum():
    print("1a. Two positions alone, cost 1 (content of the inner part free):")
    two = bosons([1, -1], 4)
    for n in (2, 3, 4):
        print(f"   weight {n}: spins {spins(two, F(n))}")
    d = sp.symbols("d")
    t2 = d + d * (d + 1) / 2
    t3 = d + d**2 + d * (d + 1) * (d + 2) / 6
    e = d + 1
    s2 = e * (e + 1) / 2 - 1
    s3 = e * (e + 1) * (e + 2) / 6 - e + e * (e - 1) / 2
    print(
        "   any D: weight 2 = traceless symmetric:",
        sp.simplify(t2 - s2) == 0,
        "; weight 3 = traceless cubic + antisymmetric:",
        sp.simplify(t3 - s3) == 0,
    )
    print("1b. Content 8, cost 1/3: X1 X2 Y + SU(3) lattice + 3 neutral bosons:")
    side = times(bosons([1, -1, 0, 0, 0, 0], F(4)), a2(F(4)), F(4))
    print(
        "   massless, weight 1/3: helicities", {s: n for (w, s), n in side.items() if w == F(1, 3)}
    )
    for w in (F(1), F(4, 3), F(2)):
        print(f"   weight {w}, mass^2 {w - F(1, 3)}: spins {spins(side, w)}")
    bad = times(bosons([1, -1], F(4)), a2(F(4)), F(4))
    print("   control without neutral bosons, weight 1:", spins(bad, F(1)))
    print("1c. Same with SU(2)_K: cost 2/(K+2), content 48/(K+2), left for the rest after X1 X2 Y:")
    for k in range(2, 9):
        c = F(48, k + 2)
        rest = c - 3 - F(3 * k, k + 2)
        print(f"   K={k}: cost {F(2, k + 2)}, content {c}, rest {rest}, fits {rest >= 0}")


def joinings():
    x, a, h = sp.symbols("x a h", positive=True)
    z = sp.symbols("z")
    r1 = x / z + (1 - x) / (z - 1)
    z0 = x
    assert sp.simplify(r1.subs(z, z0)) == 0
    r2 = sp.simplify(sp.diff(r1, z).subs(z, z0))
    r3 = sp.simplify(sp.diff(r1, z, 2).subs(z, z0))
    print("2a. Joining point: rho'' =", sp.factor(r2), "; rho''' =", sp.factor(r3))
    # chiral half of exp(-c/24 Gamma), eqs. C.22-C.23 of arXiv:0909.4675, b3 = -1, Z3 at infinity
    y = x * (1 - x)
    curv = 1 / y
    assert sp.simplify(r2 + curv) == 0
    gamma_half = (y**-2 * curv**-1) ** sp.Rational(1, 2)
    vac = y ** sp.Rational(1, 2) * gamma_half**a
    print(
        "    vacuum factor, c = 24 a: exponent of b1 b2 =",
        sp.simplify(sp.expand_log(sp.log(vac), force=True) / sp.expand_log(sp.log(y), force=True)),
    )
    scale = sp.Rational(3, 2) - (sp.Rational(3, 2) * a + h / 2)
    print("2b. Same result at any speed: 3a/2 + h/2 = 3/2, so h =", sp.solve(scale, h)[0])
    mom = 1 / (z0 * (1 - z0))
    for m in (0, 1):
        cost = sp.solve(scale.subs(h, 1 + a + m), a)[0]
        amp = vac * curv ** (-(1 + a) / 2) * mom
        if m:
            amp *= (r3 / r2) * curv ** sp.Rational(-1, 2)
        v = [
            sp.N(amp.subs({a: cost, x: q}))
            for q in (sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 5))
        ]
        print(
            f"    momentum x own field, {m} extra derivatives: cost {cost}, pull at x=1/2,1/3,1/5:",
            [round(float(t), 6) for t in v],
        )
    print(
        "2c. Content 8, cost 1/3 needs h =",
        3 - 3 * F(1, 3),
        "but has",
        1 + F(1, 3),
        "or",
        2 + F(1, 3),
    )
    for k in (2, 3, 4, 6):
        c = F(2, k + 2)
        print(f"    K={k}: needed {3 - 3 * c}, available {1 + c}, equal {3 - 3 * c == 1 + c}")
    print(
        "2d. Three gravitons, cost 1/2: own fields give 1/(b1 b2) ->",
        sp.simplify(1 / (z0 * (1 - z0)) * y) == 1,
    )


if __name__ == "__main__":
    spectrum()
    joinings()

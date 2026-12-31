"""core-review17: exact numbers behind the hostile reading of core-d8join (D = 8).

It checks numbers, not the lemmas. h = dual Coxeter number, k = level (any real k > 0).
"""

from fractions import Fraction as F
from itertools import product

ALGEBRAS = [(f"A{n}", n * (n + 2), n + 1) for n in range(1, 9)]
ALGEBRAS += [(f"B{n}", n * (2 * n + 1), 2 * n - 1) for n in range(3, 9)]
ALGEBRAS += [(f"C{n}", n * (2 * n + 1), n + 1) for n in range(2, 9)]
ALGEBRAS += [(f"D{n}", n * (2 * n - 1), 2 * n - 2) for n in range(4, 9)]
ALGEBRAS += [("G2", 14, 4), ("F4", 52, 9), ("E6", 78, 12), ("E7", 133, 18), ("E8", 248, 30)]


def short_route():
    print("1. Adjoint of weight h/(k+h) <= 1/2 asks k >= h, content k dim/(k+h) >= dim/2")
    for name, dim, h in ALGEBRAS:
        ks = [F(j, 4) for j in range(1, 8 * h + 1)]
        good = [k for k in ks if F(h) / (k + h) <= F(1, 2)]
        assert min(good) == h
        assert min(k * dim / (k + h) for k in good) == F(dim, 2)
        if dim <= 14:
            print(f"   {name}: dim {dim}, least content {F(dim, 2)}")
    for d in (8, 6, 4):
        room = 12 - F(3, 2) * (d - 2)
        fits = [name for name, dim, _ in ALGEBRAS if F(dim, 2) <= room]
        print(f"   D = {d}: room {room}, carriers at most {2 * room}, simple forces {fits}")
    print("   sums over several forces add up, so the same bound holds for products")


def eps(i, j, k):
    return F((i - j) * (j - k) * (k - i), 2)


def su3_f():
    """structure constants of su(3), usual basis"""
    base = {(1, 2, 3): 1.0, (4, 5, 8): 3**0.5 / 2, (6, 7, 8): 3**0.5 / 2}
    for t, s in (((1, 4, 7), 1), ((1, 5, 6), -1), ((2, 4, 6), 1), ((2, 5, 7), 1)):
        base[t] = s / 2
    base[(3, 4, 5)] = 0.5
    base[(3, 6, 7)] = -0.5
    f = {}
    for (a, b, c), v in base.items():
        for s in ((a, b, c), (b, c, a), (c, a, b)):
            f[s] = v
            f[(s[1], s[0], s[2])] = -v
    return f


def control():
    print("2. Control: carriers that ARE free fermions, current J = f chi chi / 2")
    k2 = sum(eps(0, c, d) ** 2 for c, d in product(range(3), repeat=2))
    content, weight = k2 * 3 / (k2 + 2), F(2) / (k2 + 2)
    print(f"   SU(2), 3 fermions: level {k2}, content {content}, weight {weight}")
    assert k2 == 2
    print("   SU(2) x SU(2) in D = 8: content 3/2 + 3/2 = 3, it fills the room: allowed")
    f = su3_f()
    ms = [sum(f.get((a, c, d), 0) * f.get((b, c, d), 0) for c, d in product(range(1, 9), repeat=2))
          for a, b in product(range(1, 9), repeat=2)]
    err = max(abs(v - (3 if i % 9 == 0 else 0)) for i, v in enumerate(ms))
    print(f"   SU(3), 8 fermions: level 3 (error {err:.0e}), content {F(24, 6)}, weight {F(3, 6)}")
    assert err < 1e-12


def any_place():
    print("3. Colour as currents on a side of content 3: 8k/(k+3) <= 3 gives k <= 9/5")
    k = F(9, 5)
    assert 8 * k / (k + 3) == 3
    print(f"   lightest coloured {F(4, 3) / (k + 3)} > 1/8; octet {F(3) / (k + 3)} > 1/2")
    assert F(4, 3) / (k + 3) > F(1, 8) and F(3) / (k + 3) > F(1, 2)


def corner():
    print("4. Corner of 12 + 12: SU(2) carriers on one side, current of level >= 4 on the other")
    print(f"   doublet at level 4 weighs {F(3, 4) / 6}: fits in 1/8 on the other side")
    print(f"   three whole-moded carriers on their own side: {F(3, 16)} > {F(1, 8)}: out")
    print("   if their sign were opposite to psi: energy 0, it stays (needs the sign)")


def old_exclusion():
    print("5. R11000 in D = 8, 12 + 12: quark = (inner 1/2 on NS side) x (inner 1/8 on R side)")
    found = []
    levels = range(0, 60)
    for c1, w1, c2, w2 in product((0, 1), levels, (0, 1), levels):
        if (c1 + c2 == 0) or (w1 + w2 == 0):
            continue
        content = [2 * c + F(3 * w, w + 2) for c, w in ((c1, w1), (c2, w2))]
        if max(content) > 3:
            continue
        # colour felt on side sc, weak force on side sw
        for sc, sw in product((0, 1), repeat=2):
            c, w = (c1, c2)[sc], (w1, w2)[sw]
            if not c or not w:
                continue
            weight = [F(0), F(0)]
            weight[sc] += F(1, 3)
            weight[sw] += F(3, 4) / (w + 2)
            if weight[0] <= F(1, 2) and weight[1] <= F(1, 8):
                found.append((sc, sw, w))
    kinds = sorted({(sc, sw) for sc, sw, _ in found})
    print(f"   sides (colour, weak) that pass, 0 = NS side, 1 = R side: {kinds}")
    print(f"   least weak level there: {min(w for *_, w in found)}; both on one side: 7/12, out")
    assert kinds == [(0, 1)] and min(w for *_, w in found) == 4


if __name__ == "__main__":
    short_route()
    control()
    any_place()
    corner()
    old_exclusion()

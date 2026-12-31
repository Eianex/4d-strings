"""D = 8 without premise 3: the counts used by reports/core-d8join.md (exact fractions).

It checks numbers, not the lemmas. Light cone, six transverse directions, sides of 24
(cost 1) or 12 (cost 1/2).
"""

from fractions import Fraction as F
from itertools import product

import sympy as sp

N_T = 6  # transverse directions in D = 8
INNER = F(12) - F(3, 2) * N_T  # room left on a side of 12
SPINOR = F(N_T, 16)  # weight of the own spin 1/2 field
LEFTOVER = F(1, 2) - SPINOR  # inner weight of a massless spin 1/2 half


def su2(k):
    """content, weight of the doublet and of the triplet at level k"""
    return F(3 * k, k + 2), F(3, 4) / (k + 2), F(2) / (k + 2)


def su3(k):
    """content, weight of the triplet and of the octet at level k"""
    return F(8 * k, k + 3), F(4, 3) / (k + 3), F(3) / (k + 3)


def room():
    print("1. Room on a side of 12 in D = 8")
    print(f"   12 - 6 x 3/2 = {INNER}; spin 1/2 costs {SPINOR}; inner weight left {LEFTOVER}")
    print(f"   free fermions of content 1/2 that fit: {INNER / F(1, 2)}")
    assert INNER == 3 and LEFTOVER == F(1, 8)


def colour():
    print("2. Colour on that side: octet of weight at most 1/2 AND content at most 3")
    fits = [k for k in range(1, 400) if su3(k)[2] <= F(1, 2) and su3(k)[0] <= INNER]
    first = next(k for k in range(1, 400) if su3(k)[2] <= F(1, 2))
    print(f"   first level with octet weight <= 1/2: {first}, content {su3(first)[0]}")
    print(f"   levels that fit: {fits}")
    assert not fits


def weak():
    print("3. An SU(2) whose three carriers are free fermions (level 2) plus a rest of level r")
    rest = [r for r in range(1, 400) if su2(r)[0] <= INNER - F(3, 2)]
    print(f"   levels of the rest that fit in 3 - 3/2: {rest}")
    lightest = [su2(2)[1], su2(2)[2]]
    lightest += [w for r in rest for w in ([su2(r)[1]] + ([su2(r)[2]] if r > 1 else []))]
    print(f"   lightest state that feels it: {min(lightest)}; room for it: {LEFTOVER}")
    assert min(lightest) > LEFTOVER
    free = [k for k in range(1, 9) if su2(k)[1] <= LEFTOVER and su2(k)[0] <= INNER]
    print(f"   WITHOUT its carriers on that side the doublet fits at levels {free}...")
    print("   that is the corner of 12 + 12")
    assert free[0] == 4


def odd_part():
    print("4. Bracket alone does not forbid colour with odd carriers: su(3) = even + odd")
    for name, even, spins in (("SO(3) + 5", 3, [2]), ("SU(2) x U(1) + 4", 4, [F(1, 2)] * 2)):
        assert even + sum(2 * s + 1 for s in spins) == 8
        print(f"   {name}: even part {even} <= 6 carriers, passes the count")
        print("      its odd part feels an SU(2): excluded by 3")


def own_spin():
    print("5. A second own spin SO(6) inside the content 3")
    fits = [k for k in range(1, 50) if F(15 * k, k + 4) <= INNER]
    print(f"   levels that fit: {fits}, content {F(15, 5)}: it fills the inside")
    weights = {"nothing": F(0), "spinor": F(15, 8) / 5, "vector": F(5, 2) / 5}
    print("   inner weights, plus whole numbers:", {k: str(v) for k, v in weights.items()})
    ok = [k for k, v in weights.items() if (LEFTOVER - v).denominator == 1]
    print(f"   massless quark with own spin of psi needs {LEFTOVER}: {ok or 'none'}")
    half = [k for k, v in weights.items() if k == "spinor" and (F(1, 2) - v).denominator == 1]
    print(f"   massless quark with the spinor inside needs 1/2: {half or 'none'}")
    assert fits == [1] and not ok and not half


def signs():
    print("6. Signs around a joining: psi changes by e1 e2 e3 = 1 around three strings")
    allowed = [s for s in product((1, -1), repeat=3) if s[0] * s[1] * s[2] == 1]
    print("   strings with half own spin, if allowed:", sorted(s.count(-1) for s in allowed))
    assert all(s.count(-1) % 2 == 0 for s in allowed)
    b1, b2, z = sp.symbols("b1 b2 z", positive=True)
    z0 = sp.solve(sp.diff(b1 * sp.log(z - 1) + b2 * sp.log(z), z), z)[0]
    print(f"   joining point: z0 = {sp.factor(z0)}; z0 - 1 = {sp.factor(z0 - 1)}")
    assert sp.limit(z0, b1, 0) == 1


def short_string():
    print("7. A short carrier leaves an operator of weights (1, 1) on a side of 12")
    joining, carrier = F(3, 2), F(1, 2)
    cases = (("momentum psi chi", F(1)), ("charge J = G' on chi", F(1)), ("the vacuum", F(0)))
    for name, weight in cases:
        print(f"   {name}: weight {weight}, distance to the power {weight - joining - carrier}")
    print("   the vacuum needs G' and chi of equal weight, 3/2 against 1/2: absent")


def charges():
    print("8. The sum in D = 8 (five forces), one left quark doublet, b = triplets - antitriplets")
    x, y, w, t = sp.symbols("x y w t")
    c = (x, y, -x - y)
    tr = lambda n: sum(sp.expand(v**n) for v in c)  # noqa: E731
    doublet = sum((v + s * w) ** 5 for v in c for s in (1, -1)) / 120
    anti = 2 * sum((-v) ** 5 for v in c) / 120
    total = sp.expand(doublet + anti)
    weak2 = 2 * w**2
    same = sp.expand(total - tr(3) * weak2 / 12) == 0
    print("   quark + two antiquarks = tr C^3 tr W^2 / 12:", same)
    assert same
    assert sp.expand(tr(5) - sp.Rational(5, 6) * tr(2) * tr(3)) == 0
    k3, k2, alpha = sp.symbols("k3 k2 alpha", positive=True)
    paid = sp.expand((k3 * t + k2 * w) * alpha)
    print(f"   one two-index field pays tr C^3 x ({paid}), t = tr C^2, w = tr W^2")
    print("   b = 0 asks for no t term: alpha = 0, and 1/12 stays unpaid")


if __name__ == "__main__":
    room()
    colour()
    weak()
    odd_part()
    own_spin()
    signs()
    short_string()
    charges()

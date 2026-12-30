# ruff: noqa: E501
"""core-weak: does a handed quark ask for a weak force?  Exact fractions, no strings built.

Fields are left-handed: (colour, charges, copies), colour in {3, -3, 1}.
Charges are forms in (Q, X): Q the photon, X a second charge broken by one field phi of charge (0, 1).
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from math import isqrt

import sympy as sp

Q, X, t, p1 = sp.symbols("Q X t p1")  # t = tr C^2 in the triplet, p1 = curvature
SEEN = []


def check(text, ok):
    SEEN.append(bool(ok))
    print(("ok   " if ok else "FAIL ") + text)
    assert ok, text


def dim(c):
    return 3 if abs(c) == 3 else 1


def size(world):
    return sum(dim(c) * n for c, _, n in world)


def sums4(world):
    """The four sums of D = 4 as polynomials in the charges (all mixed sums included)."""
    return [
        sum(n * sp.sign(c) for c, _, n in world if abs(c) == 3),
        sp.expand(sum(n * f for c, f, n in world if abs(c) == 3)),
        sp.expand(sum(n * dim(c) * f for c, f, n in world)),
        sp.expand(sum(n * dim(c) * f**3 for c, f, n in world)),
    ]


def ten_form(world):
    """Degree 5 form of D = 8 and the colour^3 terms.  tr C^4 = t^2/2, tr C^5 = 5/6 t tr C^3."""
    even, cubic, p2 = 0, 0, 0
    for c, f, n in world:
        d = dim(c)
        ch5 = sp.Rational(d, 120) * f**5
        ch3 = sp.Rational(d, 6) * f**3
        if d == 3:
            ch5 += t * f**3 / 12 + t**2 / 2 * f / 24
            ch3 += t * f / 2
            cubic += n * sp.sign(c) * (f**2 / 12 + sp.Rational(5, 6) * t / 120 - p1 / 24 / 6)
        even += n * (ch5 - p1 / 24 * ch3 + sp.Rational(7, 5760) * p1**2 * d * f)
        p2 += n * d * f
    return sp.expand(even), sp.expand(cubic), sp.expand(p2)


def handed(world):
    """Quark multiset is not its own mirror."""
    three = sorted((str(sp.expand(f)) for c, f, n in world if c == 3 for _ in range(n)))
    bar = sorted((str(sp.expand(-f)) for c, f, n in world if c == -3 for _ in range(n)))
    return three != bar


def all_heavy(world):
    """Every piece with colour or photon charge pairs with another one through phi (+-X)."""
    left = [[c, sp.expand(f)] for c, f, n in world for _ in range(n)]

    def go(rest):
        if not rest:
            return True
        c, f = rest[0]
        if c == 1 and f.coeff(Q) == 0 and go(rest[1:]):
            return True
        for i in range(1, len(rest)):
            cc, g = rest[i]
            if (c == 1 and cc == 1 or c == -cc and c != 1) and sp.expand(f + g) in (X, -X):
                if go(rest[1:i] + rest[i + 1:]):
                    return True
        return False

    return go(left)


print("== 1. colour and charges only, D = 4")
a1, a2, b1 = sp.symbols("a1 a2 b1")
b2 = -a1 - a2 - b1
check("four numbers with sum zero: sum of cubes = -3 (a1+a2)(a1+b1)(a2+b1)",
      sp.expand(a1**3 + a2**3 + b1**3 + b2**3 + 3 * (a1 + a2) * (a1 + b1) * (a2 + b1)) == 0)
found = 0
for a in cwr(range(-12, 13), 2):
    for b in cwr(range(-12, 13), 2):
        if sum(a) + sum(b) == 0 and sum(x**3 for x in a + b) == 0:
            mirror = sorted(a) == sorted(-x for x in b)
            check_ok = mirror or (sum(a) == 0 and sum(b) == 0)
            found += not mirror
            assert check_ok
print(f"     scan |charge| <= 12: {found} handed sets, all of the form (a,-a; b,-b)")

x = sp.Rational(1, 2)
quarks = [(3, Q + x * X, 1), (3, -Q - x * X, 1), (-3, -Q + (1 - x) * X, 1), (-3, Q - (1 - x) * X, 1)]
check("12 pieces: all sums zero, handed, every piece heavy with one phi",
      not any(sums4(quarks)) and size(quarks) == 12 and handed(quarks) and all_heavy(quarks))
for shift in range(-3, 4):
    w = [(c, sp.expand(f.subs(X, X) + 0), n) for c, f, n in quarks]
    w = [(c, sp.expand(sp.sympify(f).subs(Q, Q + shift * X)), n) for c, f, n in w]
    assert not any(sums4(w)) and handed(w) and all_heavy(w)
print("     same after mixing X with the photon (7 values)")

print("== 2. add an electron that also needs phi")
T = sp.Rational(1, 2)
skeleton = [  # (T3, Y) of one family written as Q and X = 2 T3; phi = neutral Higgs, X = +-1
    (3, 2 * Q / 3 + X, 1), (3, -Q / 3 - X, 1), (-3, -2 * Q / 3, 1), (-3, Q / 3, 1),
    (1, X, 1), (1, -Q - X, 1), (1, Q, 1)]
check("15 pieces, no weak force: all sums zero, handed, every charged piece heavy with one phi",
      not any(sums4(skeleton)) and size(skeleton) == 15 and handed(skeleton) and all_heavy(skeleton))
qu, qd, xu, xd, l1, l2, l3 = sp.symbols("qu qd xu xd l1 l2 l3")
L1, L2, L3 = (qu + qd) * Q + (xu + xd) * X, X, (qd - qu) * Q + (xd + 1 - xu) * X
cub = 3 * ((qu * Q + xu * X) ** 3 + (qd * Q + xd * X) ** 3 + (-qu * Q + (1 - xu) * X) ** 3
           + (-qd * Q + (-1 - xd) * X) ** 3)
check("quark cubic = -9 L1 L2 L3, so three singlets are multiples of L1, L2, L3 with product 9 L1 L2 L3",
      sp.expand(cub + 9 * L1 * L2 * L3) == 0)
sols = []
for a in range(-60, 61):
    for b in range(-60, 61):
        if (a - b) % 3 or a * a <= b * b:
            continue
        ll = (a * a - b * b) // 3
        lep = isqrt(ll)
        if lep * lep != ll or a <= 0:
            continue
        uud, udd, ud = F(2 * a + b, 3), F(a + 2 * b, 3), F(a - b, 3)
        if all((q / lep).denominator == 1 for q in (uud, udd, ud, F(a))):
            sols.append((F(a, 3 * lep), F(b, 3 * lep)))
print("     charges in units of the electron with whole baryons and mesons:", sorted({tuple(map(str, s)) for s in sols}))
check("only u = 2/3, d = -1/3 (or the same with electron and positron exchanged)",
      {tuple(sorted(map(abs, s))) for s in sols} == {(F(1, 3), F(2, 3))})

print("== 3. with a weak force, at most 15 pieces: (3,2)_y + 2 (3bar,1) + doublet + singlet")
y, z = sp.symbols("y z")
u, d, yl, e = -y + z, -y - z, -3 * y, 6 * y
check("linear sums solved", sp.expand(2 * y + u + d) == 0 and sp.expand(3 * y + yl) == 0
      and sp.expand(6 * y + 3 * u + 3 * d + 2 * yl + e) == 0)
cube = sp.factor(6 * y**3 + 3 * u**3 + 3 * d**3 + 2 * yl**3 + e**3)
print("     Y^3 =", cube)
check("two solutions: y = 0 (no singlet needed: 14 pieces) or z = +-3y (our family: 15)",
      sp.expand(cube - 18 * y * (9 * y**2 - z**2)) == 0)
half = [(3, F(1, 2)), (3, F(-1, 2)), (-3, F(-1, 2)), (-3, F(1, 2)), (1, F(1, 2)), (1, F(-1, 2))]
print("     y = 0: photon charges", [str(q) for _, q in half], "in units of the W; uud = 1/2 = lepton")
check("the 12 pieces of part 1 are the quarks of the 14 seen without the weak force",
      sorted(2 * q for c, q in half if c == 3) == [-1, 1])
for faces in range(2, 6):
    n = 3 * faces + 3 * faces + (2 if faces == 2 else 3 * faces)
    print(f"     second force with {faces} faces: least {n} pieces" + ("" if faces == 2 else " (needs 3 anti-multiplets)"))

print("== 4. with the one two-form of the string paying in D = 4")
eps = F(1)
nine = 9 * eps
kx = F(2, 3) * (6 * F(1, 8) + nine**3)
print(f"     one quark (6 pieces) + one neutral singlet of X = 9: k_X = {kx}, k_Q = 6 q^2")
check("quark cost 1/3 + 1/6 + x^2/k_X and singlet cost below 1",
      F(1, 3) + F(1, 6) + F(1, 4) / kx < 1 and nine**2 / kx < 1)
check("ratios: colour^2 X = tr X / 24 = X^3 / (3 k_X) = Q^2 X / k_Q, and Q X^2 = 0",
      F(1, 2) == (3 + nine) / 24 == (6 * F(1, 8) + nine**3) / (3 * kx) == F(3, 6))

print("== 5. D = 8: colour and charges only, one two-form")
A, B = Q + X / 2, -Q + X / 2
world8 = [(3, A, 1), (3, B, 1), (-3, A, 1), (-3, B, 1), (1, -A, 6), (1, -B, 6)]
even, cubic, p2 = ten_form(world8)
X4 = t + X**2 + 12 * Q**2 - p1
check("24 pieces: colour^3 terms zero, p2 term zero, rest = X4 x (t X / 24), X4 = t + X^2 + 12 Q^2 - p1",
      cubic == 0 and p2 == 0 and sp.expand(even - X4 * t * X / 24) == 0)
check("handed, photon unpaid (factor X only), every piece heavy with one phi", handed(world8) and all_heavy(world8))
cost = F(1, 4) / 2 + F(1) / 24
print(f"     cost of a charge: {cost}; quark {F(1, 3) + cost}, lepton {cost}")
one = [(3, X, 1), (-3, X, 1), (1, -X, 6)]
even, cubic, p2 = ten_form(one)
check("smaller, one charge, 12 pieces, no photon: = (t + 4 X^2 - p1) t X / 24",
      cubic == 0 and p2 == 0 and sp.expand(even - (t + 4 * X**2 - p1) * t * X / 24) == 0)
check("neither set works in D = 4, payer or not: colour^2 X is not zero and tr X is",
      all(s[1] != 0 and s[2] == 0 for s in (sums4(world8), sums4(one))))
al, be, ga, de = sp.symbols("al be ga de")
gen = [(3, al, 1), (3, be, 1), (-3, 0 * ga, 1), (-3, 0 * de, 1)]
gen = [(c, sp.sympify(f), n) for c, f, n in gen]
left = ten_form(gen)[1]
check("a force that no left antiquark feels leaves colour^3 x (a^2 + b^2)/12: never zero, never paid",
      sp.expand(left - (al**2 + be**2) / 12) == 0)
c4 = ten_form(skeleton)[1]
print("     our 15 without weak force in D = 8 leaves unpaid colour^3 x", sp.factor(c4))
check("that is not zero", c4 != 0)
c4 = ten_form(quarks)[1]
check("the 12 of part 1 in D = 8 also leave an unpaid colour^3 term", c4 != 0)
W = sp.symbols("W")
mirror_weak = 0
for sign in (1, -1):
    for s in (1, -1):
        mirror_weak += sign * (sign * s * W / 2) ** 2
check("a mirror pair (3,2) + (3bar,2) adds nothing: a weak force may exist and not be the one that tells", mirror_weak == 0)

print("== 6. costs of the 15 pieces with T3 at level 1 and k_Y = 5/3")
for name, c, t3, yy in (("Q", F(1, 3), F(1, 2), F(1, 6)), ("u", F(1, 3), F(0), F(2, 3)), ("d", F(1, 3), F(0), F(1, 3)),
                        ("L", F(0), F(1, 2), F(1, 2)), ("e", F(0), F(0), F(1))):
    print(f"     {name}: {c + t3**2 + yy**2 * F(3, 5)}")
print(f"{sum(SEEN)} checks passed")

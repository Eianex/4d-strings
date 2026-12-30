# ruff: noqa: E501
"""core-sentence: attack on 'a quark feels a force that no antiquark of the same hand feels, so D = 4'.

Exact sums, no strings built.  A world is a list of (weights, copies) of left-handed fields; a weight is a
linear form in the Cartan field strengths.  I_{D+2} is the usual index density.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations

import sympy as sp

c1, c2, w, x, y, z, p1, p2 = sp.symbols("c1 c2 w x y z p1 p2")
C = [c1, c2, -c1 - c2]
t2, t3 = (sp.expand(sum(c**n for c in C)) for n in (2, 3))
REP = {
    "3": C, "6": [C[i] + C[j] for i in range(3) for j in range(i, 3)],
    "8": [a - b for a in C for b in C if a != b] + [0, 0], "1": [0],
    "10": [C[i] + C[j] + C[k] for i in range(3) for j in range(i, 3) for k in range(j, 3)],
}
REP |= {"3b": [-c for c in C], "6b": [-c for c in REP["6"]], "10b": [-c for c in REP["10"]]}
WEAK = {1: [0], 2: [w, -w], 3: [2 * w, 0, -2 * w]}  # T3 = 1/2 for w
N = 0


def check(text, ok):
    global N
    N += 1
    print(("ok   " if ok else "FAIL ") + text)
    assert ok, text


def field(colour, weak=1, charge=0, copies=1):
    return [a + b + charge for a in REP[colour] for b in WEAK[weak]], copies


def form(world, dim):
    """Sum over left-handed fields of [A-roof(R) ch(F)] in degree dim/2 + 1 of the field strengths."""
    s = [sum(n * sum(sp.sympify(v) ** k for v in ws) for ws, n in world) for k in range(6)]
    if dim == 4:
        return sp.expand(s[3] / 6 - p1 * s[1] / 24)
    if dim == 8:
        return sp.expand(s[5] / 120 - p1 * s[3] / 144 + (7 * p1**2 - 4 * p2) * s[1] / 5760)
    raise ValueError(dim)


print("== 1. does the antiparticle keep the hand?  hand = parity of the number of minus signs of the spin")
for dim in range(2, 13, 2):
    n = dim // 2 - 1
    print(f"     D = {dim:2}: {n} planes across, antiparticle flips {n} signs, hand {'changes' if n % 2 else 'is kept'}")
check("kept in D = 2, 6, 10 and changed in D = 4, 8", [(d // 2 - 1) % 2 for d in (2, 4, 6, 8, 10)] == [0, 1, 0, 1, 0])
print("     kept => each left quark (3, R) comes with a left (3bar, Rbar); Rbar is trivial only if R is")

print("== 2. D = 8, triplets only")
ch = sp.symbols("q1:5")
gen = [field("3", 1, q * x) for q in ch] + [field("3b", 1, 0, 4)]
got = sp.expand(form(gen, 8))
t = sp.symbols("t")
# take the part of colour degree 3 and force degree 2
part = sp.Poly(got, x).coeff_monomial(x**2)
check("colour^3 x force^2 = (q1^2 + q2^2 + q3^2 + q4^2) tr C^3 / 12: a sum of squares",
      sp.expand(part - sum(q**2 for q in ch) * t3 / 12) == 0)
check("tr C^5 = 5/6 tr C^2 tr C^3", sp.expand(sum(c**5 for c in C) - sp.Rational(5, 6) * t2 * t3) == 0)
net = form([field("3")], 8)
check("one unbalanced triplet gives t3 (t2 - p1) / 144: gravity and colour ask for the same payment",
      sp.expand(net - t3 * (t2 - p1) / 144) == 0)

print("== 3. indices: cubic (counts), quintic, for the colour multiplets")
for name in ("3", "6", "8", "10"):
    s3 = sp.cancel(sum(sp.sympify(v) ** 3 for v in REP[name]) / t3)
    s5 = sp.cancel(sum(sp.sympify(v) ** 5 for v in REP[name]) / (sp.Rational(5, 6) * t2 * t3))
    print(f"     {name:>2}: cubic {s3}, quintic {s5}")
check("an octet never enters colour^3 x force^2", sp.expand(sum(sp.sympify(v) ** 3 for v in REP["8"])) == 0)

print("== 4. HOLE A: sextets")
six = [field("3", 2, 0, 7), field("3b", 1, 0, 14), field("6b", 2), field("6", 1, 0, 2)]
check("7 (3,2) + 14 (3bar,1) + (6bar,2) + 2 (6,1): the whole D = 8 form is zero, no payer", form(six, 8) == 0)
check("the same set also passes D = 4", form(six, 4) == 0)
for k3, k2 in ((1, 1), (2, 1), (3, 1)):
    h6 = F(10, 3) / (k3 + 3) + F(3, 4) / (k2 + 2)
    print(f"     colour level {k3}: the sextet {'is not allowed' if k3 < 2 else f'doublet costs {h6} (limit 1)'}")

print("== 5. HOLE B: the force is only a charge and a scalar pays")
two = [field("3", 1, x), field("3b")]
f = form(two, 8)
check("one triplet of charge 1 and one neutral antitriplet: the D = 8 form is not zero but is a multiple of x",
      f != 0 and sp.expand(f.subs(x, 0)) == 0)
print("     D = 8 form / x =", sp.factor(sp.cancel(f / x)))
print("     SO(32) on a two-torus, one unit of flux along the fourth of 16 axes:")
axes = C + [0] * 13
axes = [a + y for a in C] + [z] + [0] * 12  # y = phase of the three colour axes, z = the flux axis
flux = [0, 0, 0, 1] + [0] * 12


def torus(axis, fl):
    """Left-handed massless fermions: roots with positive flux, that many times."""
    out = []
    for i, j in combinations(range(16), 2):
        for s in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            m = s[0] * fl[i] + s[1] * fl[j]
            if m > 0:
                out.append(([s[0] * axis[i] + s[1] * axis[j]], m))
    return out


w32 = torus(axes, flux)
check("30 left pieces: triplet of phase z + y, antitriplet of phase z - y, 24 singlets of phase z",
      sum(n for _, n in w32) == 30
      and sorted(map(str, (sp.expand(a[0]) for a, _ in w32))) == sorted(map(str, (sp.expand(v) for v in [q + y + z for q in C] + [-q - y + z for q in C] + [z] * 24))))
full = form(w32, 8)
check("form is a multiple of z, the massive charge: the scalar pays, the two-form is not enough",
      sp.expand(full.subs(z, 0)) == 0 and full != 0)
cz = full.subs({y: x / 2, z: x / 2})
part = sp.Poly(sp.expand(cz), x).coeff_monomial(x**2)
check("the charge Z = y + z (phases x/2, x/2): quark 1, antiquark 0; colour^3 Z^2 = tr C^3 / 12, unpaid by the two-form",
      sp.expand(part - t3 / 12) == 0)
print("     with a massless force the flux sum over charges is zero; here it is", sum(a * b for a, b in zip(flux, [F(1, 2)] * 4 + [0] * 12, strict=True)))

print("== 6. HOLE C: colour not balanced")
axes = C + [w, -w] + [0] * 11
flux = [1, 1, 1] + [0] * 13
w32 = torus(axes, flux)
check("81 left pieces = 26 triplets (2 weak doublets) + 1 antitriplet twice, none of the antitriplets weak",
      sum(n for _, n in w32) == 26 * 3 + 2 * 3)
want = [field("3", 2, 0, 2), field("3", 1, 0, 22), field("3b", 1, 0, 2)]
check("same form as 2 (3,2) + 22 (3,1) + 2 (3bar,1)", sp.expand(form(w32, 8) - form(want, 8)) == 0)
check("form = t3 (t2 + tr W^2 - p1) / 6: one two-form pays with positive levels 1 and 1; 24 net triplets, 2 doublets",
      sp.expand(form(want, 8) - t3 * (t2 + 2 * w**2 - p1) / 6) == 0)

print("== 7. the weaker words, tested again")
old = [field("3", 2, 0, 4), field("3b", 3), field("3b", 1, 0, 5)]
check("4 (3,2) + (3bar,3) + 5 (3bar,1) is zero in D = 8: here an antiquark feels the force", form(old, 8) == 0)
A, B = x + y / 2, -x + y / 2
weakw = [field("3", 1, A), field("3", 1, B), field("3b", 1, A), field("3b", 1, B), field("1", 1, -A, 6), field("1", 1, -B, 6)]
check("the 24 pieces of core-weak: t2 (t2 + y^2 + 12 x^2 - p1) y / 24; quark and antiquark both feel it",
      sp.expand(form(weakw, 8) - (t2 + y**2 + 12 * x**2 - p1) * t2 * y / 24) == 0)

print("== 8. D = 4: possible")
fam = [field("3", 2, y / 6), field("3b", 1, -2 * y / 3), field("3b", 1, y / 3), field("1", 2, -y / 2), field("1", 1, y)]
check("one family: every D = 4 sum is zero", form(fam, 4) == 0)
check("without electron and neutrino it is not", form(fam[:3], 4) != 0)
part = sp.Poly(form(fam, 8), w).coeff_monomial(w**2).subs(y, 0)
check("the same family in D = 8 leaves colour^3 x weak^2 = tr C^3 w^2 / 6 = tr C^3 tr W^2 / 12", sp.expand(part - t3 / 6) == 0)
quarks12 = [field("3", 1, x + y / 2), field("3", 1, -x - y / 2), field("3b", 1, -x + y / 2), field("3b", 1, x - y / 2)]
check("the 12 pieces of core-weak pass D = 4", form(quarks12, 4) == 0)
sub = {x: y / 2}
print("     with the charge x + (y/2) -> the 12 pieces have quarks", [str(sp.expand(q.subs(sub))) for q in (x + y / 2, -x - y / 2)],
      "and antiquarks", [str(sp.expand(q.subs(sub))) for q in (-x + y / 2, x - y / 2)])

print("== 9. other numbers of colours")
for nc in range(3, 8):
    cs = list(sp.symbols(f"d1:{nc}"))
    cs.append(-sum(cs))
    p = [sum(c**k for c in cs) for k in range(6)]
    pt = dict(zip(cs[:-1], (1, 2, 4, 8, 16, 32), strict=False))
    vals = [sp.sympify(q).subs(pt) for q in p]
    print(f"     {nc} colours: tr C^5 = 5/6 tr C^2 tr C^3 at a test point? {vals[5] == sp.Rational(5, 6) * vals[2] * vals[3]}")
print("     from 5 colours on, tr C^5 is a sum of its own: with N-plets only, balance is then forced, not observed")
print(f"{N} checks passed")

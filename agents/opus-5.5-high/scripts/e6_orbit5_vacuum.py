"""A D-flat direction of orbit 5 whose chiral spectrum is three 27 of E6 (R6025).

Reading: colour C, weak B, Y = T8_B/6 - 4a/3 - 2b/3 (e6_orbit5_hypercharge.py). Fields on:
X = the copy k of (3_A, 3_D), theta^1, with <X> = v times the unit matrix; S = the theta^3 singlet
with charge (-1/2, 1); U = the theta^0 singlet with charge -3 w_k. With |S|^2 = |U|^2 = v^2 every
D-term vanishes, also the nonabelian ones, because <X> is a multiple of a unitary matrix.
The unbroken abelian group and the class of every massless state follow from exact linear algebra
on the rank-14 charges. The charges chi and psi are the two U(1) of E6 / SU(5).
`exclusion` then turns on any other SM-neutral fields: for every set of (chi, psi) charges that can
cancel in the D-terms it asks whether 5bar_h 5 becomes neutral (extra triplets can get a mass) while
10 5bar_m 5bar_m does not. Symmetries that tell the three families apart are not covered.
Everything uses gauge charges only: H-momentum and right momentum are not included.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_vacuum.py
"""

import itertools
import math
from collections import Counter
from fractions import Fraction as Fr

import e6_orbit5_hypercharge as hy
import numpy as np
import sympy as sp
from scipy.optimize import linprog

THIRD, HALF, SIXTH = Fr(1, 3), Fr(1, 2), Fr(1, 6)
Y = tuple(map(Fr, "0 0 1/6 0 0 0 0 -4/3 -2/3 0 0".split()))
W3 = [(1, 0), (-1, 1), (0, -1)]                       # weights of the 3 (Dynkin labels)
COPY = [(-THIRD, Fr(0)), (Fr(0), -THIRD), (THIRD, THIRD)]


def weight(a=(0, 0), t8=0, d=(0, 0), ab=(0, 0), w=(0, 0)):
    """Vector in the basis of `content`: A labels, T8 of B, D labels, E labels, four u(1)."""
    return tuple(map(Fr, (*a, t8, *d, 0, 0, *ab, *w)))


def neg(v):
    return tuple(-x for x in v)


def vacuum(k=0):
    """{name: (charge, |vev|^2)}."""
    out = {f"X{i}": (weight(W3[i], 0, W3[i], (SIXTH, -THIRD), COPY[k]), 1) for i in range(3)}
    # <X> = v 1 pairs weight i of A with weight i of D; the D-terms add up to zero over i
    out["S"] = weight(ab=(-HALF, 1)), 1
    out["U"] = weight(w=tuple(-3 * x for x in COPY[k])), 1
    return out


def d_terms(vac):
    return [sum(n * v[i] for v, n in vac.values()) for i in range(11)]


FAMILY = {                                            # SU(5) piece: (sample weights, chi, psi)
    "10": ([neg(weight(W3[i], ab=(-HALF, 0))) for i in range(3)], 1, 1),
    "5bar_m": ([weight(d=d, ab=(-THIRD, SIXTH), w=COPY[2]) for d in W3], -3, 1),
    "5bar_h": ([weight(d=d, ab=(-THIRD, SIXTH), w=COPY[1]) for d in W3], 2, -2),
    "5": ([neg(weight(W3[i], 1, ab=(HALF, 0))) for i in range(3)], -2, -2),
    "nu": ([weight(t8=2, d=d, ab=(SIXTH, SIXTH), w=COPY[1]) for d in W3], 5, 1),
    "s": ([weight(t8=2, d=d, ab=(SIXTH, SIXTH), w=COPY[2]) for d in W3], 0, 4)}


def generator(column):
    """The functional on charges that vanishes on X, S, U and has the values of FAMILY;
    it is unique once it is neutral under the unbroken family su(3) and under E."""
    rows, rhs = [], []
    for i in range(3):                                # every entry of X: neutral under A and D
        for j in range(3):
            rows.append(weight(W3[i], 0, W3[j], (SIXTH, -THIRD), COPY[0]))
            rhs.append(0)
    for v in (vacuum()["S"][0], vacuum()["U"][0]):
        rows.append(v)
        rhs.append(0)
    for ws, *q in FAMILY.values():
        for v in ws:
            rows.append(v)
            rhs.append(q[column])
    rows += [tuple(Fr(int(i == j)) for i in range(11)) for j in (5, 6)]     # neutral under E
    rhs += [0, 0]
    r = [sp.Rational(x.numerator, x.denominator) for v in rows for x in v]
    a, b = sp.Matrix(len(rows), 11, r), sp.Matrix(rhs)
    assert a.rank() == a.row_join(b).rank() == 11     # consistent and unique
    sol = (a.T * a).inv() * a.T * b
    return tuple(Fr(int(x.p), int(x.q)) for x in sol)


NAMES = {(1, 0, 1): "(3,2)", (0, 1, 0): "(3bar,1)", (0, 0, 1): "(1,2)", (0, 0, 0): "(1,1)",
         (1, 1, 0): "(8,1)", (0, 0, 2): "(1,3)", (0, 1, 1): "(3bar,2)", (1, 0, 0): "(3,1)"}


def table():
    """{(representation, Y, chi, psi): (number, number of conjugates)}, one entry per pair."""
    cont, flip = hy.reading(*hy.READINGS[0])
    assert not flip
    chi, psi = generator(0), generator(1)
    tot = Counter()
    for (p, q, s), c in cont.items():
        for v, n in c.items():
            tot[(p, q, s), *(hy.charge(v, g) for g in (Y, chi, psi))] += n
    out = {}
    for (r, *x), n in tot.items():
        bar = ((r[1], r[0], r[2]), *(-y for y in x))
        if bar not in out:
            out[r, *x] = n, tot[bar]
    return out


def chiral():
    """{(representation, Y, chi, psi): net number}, oriented so that the number is positive."""
    out = {}
    for (r, *x), (n, k) in table().items():
        if n > k and (r, *x) != ((r[1], r[0], r[2]), *(-y for y in x)):
            out[r, *x] = n - k
        elif k > n:
            out[(r[1], r[0], r[2]), *(-y for y in x)] = k - n
    return out


def three_27():
    """The same dictionary for three 27 = 10 + 5bar + 5bar + 5 + 1 + 1."""
    q, u, d, ell, e = ((1, 0, 1), SIXTH), ((0, 1, 0), -2 * THIRD), ((0, 1, 0), THIRD), (
        (0, 0, 1), -HALF), ((0, 0, 0), Fr(1))
    parts = {"10": [q, u, e], "5bar_m": [d, ell], "5bar_h": [d, ell],
             "5": [((1, 0, 0), -THIRD), ((0, 0, 1), HALF)], "nu": [((0, 0, 0), Fr(0))],
             "s": [((0, 0, 0), Fr(0))]}
    return {(r, y, Fr(FAMILY[n][1]), Fr(FAMILY[n][2])): 3 for n, p in parts.items() for r, y in p}


def neutral_charges():
    """The nonzero (chi, psi) of the SM-neutral massless fields."""
    cont, _ = hy.reading(*hy.READINGS[0])
    chi, psi = generator(0), generator(1)
    return sorted({(hy.charge(v, chi), hy.charge(v, psi)) for v in cont[0, 0, 0]
                   if hy.charge(v, Y) == 0} - {(0, 0)})


def balanced(qs):
    """Is there a combination of all of ``qs`` with positive coefficients equal to zero?"""
    if not qs:
        return True
    a = np.array(qs, float).T
    return linprog(np.zeros(len(qs)), A_eq=a, b_eq=[0, 0], bounds=[(1, None)] * len(qs)).status == 0


def lattice(qs):
    """(a, b, d): the lattice spanned by ``qs`` has the basis (a, b), (0, d), in units 1/2."""
    a = b = d = 0
    for x, y in qs:
        x, y = int(2 * x), int(2 * y)
        while x:
            k = a // x
            a, b, x, y = x, y, a - k * x, b - k * y
        d = math.gcd(d, y)
    return a, b, d


def inside(q, basis):
    x, y = int(2 * q[0]), int(2 * q[1])
    a, b, d = basis
    if x and (not a or x % a):
        return False
    y -= x // a * b if a else 0
    return y == 0 or (d != 0 and y % d == 0)


def exclusion():
    """(D-flat sets of charges, those that allow 5bar_h 5, those that also forbid 10 m m)."""
    qs, count = neutral_charges(), [0, 0, 0]
    mass, decay = (Fr(0), Fr(-4)), (Fr(-5), Fr(3))
    for n in range(len(qs) + 1):
        for on in itertools.combinations(qs, n):
            if balanced(on):
                basis = lattice(on)
                count[0] += 1
                if inside(mass, basis):
                    count[1] += 1
                    count[2] += not inside(decay, basis)
    return tuple(count)


def main():
    vac = vacuum()
    print("fields on:", {n: [str(x) for x in v] for n, (v, _) in vac.items()})
    print("D-terms:", [str(x) for x in d_terms(vac)])
    for n, g in (("chi", generator(0)), ("psi", generator(1))):
        print(n, [str(x) for x in g])
    net = chiral()
    for (r, y, c, p), n in sorted(net.items(), key=str):
        print(f"   {n} x {NAMES[r]} Y {y} chi {c} psi {p}")
    print("chiral spectrum equal to three 27 of E6:", net == three_27())
    print("cubic SU(5) terms allowed by chi and psi:")
    size = {"10": 2, "5": 1, "5bar_m": -1, "5bar_h": -1, "nu": 0, "s": 0}
    for t in itertools.combinations_with_replacement(FAMILY, 3):
        if sum(size[n] for n in t) % 5 == 0:
            ok = all(sum(FAMILY[n][i] for n in t) == 0 for i in (1, 2))
            print("   ", " ".join(t), "yes" if ok else "no")
    print("(chi, psi) of neutral fields:", [f"({c}, {p})" for c, p in neutral_charges()])
    print("D-flat charge sets, with mass for 5bar_h 5, and also without 10 m m:", exclusion())


if __name__ == "__main__":
    main()

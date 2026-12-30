#!/usr/bin/env python3
# ruff: noqa: E501
"""core-review6 (R14040-R14059): three central results of the law, derived again from zero.

  hand      the anomaly sums of quarks with a hand in every even D from 2 to 10
  threes    the translations of the right lattice E6 that commute with the scalar third
  spinors   the unturned class
  plane     one plane of A2 + A2 + A2 turned alone, and what a right shift does to it
  weights   the same sums of `hand` from the string: modular weight 14
  count     M1: every phase that respects the 959 non-zero coefficients, modulo the gauge ones
Everything is exact (integers and fractions). hand, threes, spinors and plane were written before reading
core-sentence, core-copies3 and core-rules23; sextet, weights and count after.
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line)


# --- 1. the hand sentence ---------------------------------------------------------------


def hand():
    """Left-handed (3, R) x a_R and (3bar, 1) x b: the colour-odd part of the anomaly in D = 8.

    SU(3) with eigenvalues x, y, -x-y; SU(2) with eigenvalues z, -z (doublets) or 2z, 0, -2z; R through p1.
    """
    x, y, z, p, t, a, a3, b = sp.symbols("x y z p t a a3 b")
    three = [x, y, -x - y]
    say("CPT: a left Weyl fermion in R has its antiparticle")
    for d in (2, 4, 6, 8, 10):
        # In D = 2n the conjugate of a Weyl spinor of SO(D - 2) = SO(2n - 2) has the same hand when n - 1 is even.
        # The hand of a weight is the product of its n - 1 signs; the conjugate weight changes all of them.
        same = (d // 2 - 1) % 2 == 0
        say(f"  D = {d}: {'left, in R-bar: a left antiquark feels the weak force' if same else 'right, in R-bar'}")
    for d in (3, 5, 7, 9):
        say(f"  D = {d}: SO({d - 2}) has one spinor only: every state of R has one of R-bar with the same spin")

    def ch(eig, sign=1):
        return sum(sp.exp(sign * t * e) for e in eig)

    roof = 1 - p * t**2 / 24  # A-roof up to the order needed next to three colour factors
    doublet, triplet = [z, -z], [2 * z, 0, -2 * z]
    total = roof * (a * ch(three) * ch(doublet) + a3 * ch(three) * ch(triplet) + b * ch(three, -1))
    for order, d in ((3, 4), (5, 8)):
        term = sp.series(total, t, 0, order + 1).removeO().coeff(t, order)
        cubic = sum(e**3 for e in three)
        ratio = sp.cancel(sp.together(sp.expand(term) / sp.expand(cubic)))
        two = sum(e**2 for e in three)
        say(f"D = {d}: sum = tr F3^3 x [{sp.factor(ratio) if d == 4 else 'three terms'}]")
        if d == 8:
            say("   coefficient of p1        ", sp.factor(sp.expand(ratio).coeff(p, 1)))
            pure = sp.expand(ratio).coeff(p, 0).coeff(z, 0)
            say("   coefficient of tr F3^2   ", sp.factor(sp.cancel(pure / sp.expand(two))))
            say("   coefficient of z^2 = trF2^2/2", sp.factor(sp.expand(ratio).coeff(z, 2)))
    say("D = 8, one two-form B: the bracket must be c (p1 - k3 tr F3^2 - k2 tr F2^2) =>")
    say("   k3 = 1 and k2 = 12 (a + 4 a3) / (2 a + 3 a3 - b); balanced colour (2a + 3a3 = b) => a + 4 a3 = 0 => a = a3 = 0")
    say("   without balance the sums allow, with doublets only and k2 a whole number up to 40:")
    rows = []
    for aa in range(1, 5):
        for bb in range(0, 2 * aa):
            k2 = Fr(12 * aa, 2 * aa - bb)
            if k2.denominator == 1 and k2 <= 40:
                rows.append((aa, bb, int(k2), str(Fr(3 * int(k2), int(k2) + 2) + 2)))
    say("   (quarks, antiquarks, k2, left central charge used by colour + weak, at most 18):", rows)


# --- 2. families by threes ---------------------------------------------------------------


def cartan_e6():
    m = sp.eye(6) * 2
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        m[i, j] = m[j, i] = -1
    return m


def reflect(gram, r):
    """Matrix (acting on column coordinates) of the reflection in the root r."""
    r = sp.Matrix(r)
    return sp.eye(gram.shape[0]) - r * (gram * r).T


def third(gram):
    """A turn of order three without fixed vectors made of three orthogonal A2 pairs."""
    n = gram.shape[0]
    roots = []
    for c in itertools.product(range(-3, 4), repeat=n):
        if any(c) and sum(c[i] * gram[i, j] * c[j] for i in range(n) for j in range(n)) == 2:
            roots.append(c)
    g = [[int(gram[i, j]) for j in range(n)] for i in range(n)]

    def dot(u, v):
        return sum(u[i] * g[i][j] * v[j] for i in range(n) for j in range(n) if g[i][j])

    pairs, pool = [], roots
    while pool:
        u = pool[0]
        v = next(w for w in pool if dot(u, w) == -1)
        pairs.append((u, v))
        pool = [w for w in pool if dot(u, w) == 0 and dot(v, w) == 0]
    planes = [reflect(gram, u) * reflect(gram, v) for u, v in pairs]
    w = sp.eye(n)
    for q in planes:
        w = w * q
    assert w**3 == sp.eye(n) and (sp.eye(n) + w + w * w) == sp.zeros(n, n)
    return w, planes, len(roots)


def a2cubed():
    return sp.diag(*[sp.Matrix([[2, -1], [-1, 2]])] * 3)


def order_mod(m):
    from sympy.matrices.normalforms import smith_normal_form
    s = smith_normal_form(m, domain=sp.ZZ)
    return [abs(int(s[i, i])) for i in range(s.shape[0])]


def threes():
    for name, gram in (("E6", cartan_e6()), ("A2 + A2 + A2", a2cubed())):
        n = 6
        w, _, count = third(gram)
        one = sp.eye(n)
        delta = one - w
        dual = gram.inv()  # columns: basis of the dual lattice in lattice coordinates
        inside = all(q.is_integer for q in delta * dual)
        det = abs(int(gram.det()))
        say(f"{name}: {count} roots, det {det}, det(1 - w) = {delta.det()}, (1 - w) N* inside N: {inside}")
        # Translations u with (1 - w) u in N, modulo N*, the ones that only read the class of the gauge charge.
        divisors = order_mod(delta * dual)
        say("   translations that commute with the third, modulo the ones a gauge phase copies:", divisors)
        # In the class of w the commutator of the zero modes of e_l, e_m is w-phase s(l, m) = l.w m - l.w^2 m mod 3.
        s = (gram * w - gram * w * w).applyfunc(lambda q: int(q) % 3)
        rank = rank3(s)
        say(f"   commutator form on N modulo 3 has rank {rank}: every state of a turned class comes {3 ** (rank // 2)} times")
        # Effect of T_u on e_l is the phase u.l, so T_u is a zero mode; two of them commute up to a cube root of one.
        # A further operation that carries a right shift v, with v.N not whole, acts on the triple as T_v itself.
        if rank:
            say("   a further operation with a right shift v of that group and no turn acts on the triple with phases 1, w, w^2:"
                " it keeps one copy, or three with different left states")


def rank3(m):
    a = [[int(q) % 3 for q in m.row(i)] for i in range(m.shape[0])]
    r = 0
    for c in range(len(a[0])):
        piv = next((i for i in range(r, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        f = pow(a[r][c], -1, 3)
        a[r] = [q * f % 3 for q in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                k = a[i][c]
                a[i] = [(q - k * h) % 3 for q, h in zip(a[i], a[r], strict=True)]
        r += 1
    return r


def spinors():
    """Unturned class: phases of the four left and four right spinors under the scalar third (1, 1, -2)/3."""
    tally = {}
    for s in itertools.product((1, -1), repeat=3):
        phase = Fr(s[0] + s[1] - 2 * s[2], 6) % 1
        tally.setdefault((phase, "same" if s[0] * s[1] * s[2] > 0 else "other"), []).append(s)
    for k, v in sorted(tally.items()):
        say(f"   phase {k[0]}, hand {k[1]}: {len(v)}")
    say("   the lone one has the same phase (0) on both hands: it adds zero; the others are three")


# --- 3. one plane -------------------------------------------------------------------------


def plane():
    for name, gram in (("A2 + A2 + A2", a2cubed()), ("E6", cartan_e6())):
        w, planes, _ = third(gram)
        dual = gram.inv()
        for i, q in enumerate(planes):
            keeps = all(e.is_integer for e in q) and q.T * gram * q == gram
            still = all(e.is_integer for e in (sp.eye(6) - q) * dual)
            say(f"{name}, plane {i + 1} alone by a third: symmetry of the lattice {keeps}, leaves every class of N*/N as it is {still}")
    say("The two supercharges of D = 4 have phase +-1/6 under a third of a turn of one plane, so W, two of them, turns by 1/3.")
    say("Right shift v in that plane inside an operation h: (1 - w) v must lie in N, or h changes by a translation.")
    g = sp.Matrix([[2, -1], [-1, 2]])
    w = reflect(g, (1, 0)) * reflect(g, (0, 1))
    for order in (2, 3):
        good = [c for c in itertools.product(range(order), repeat=2)
                if all(e.is_integer for e in (sp.eye(2) - w) * sp.Matrix([Fr(k, order) for k in c]))]
        say(f"   shifts of order {order} in A2 / {order}: {len(good)} of {order**2} are allowed (0 included)")


def sextet():
    """The content 7 (3,2) + 14 (3bar,1) + (6bar,2) + 2 (6,1) of core-sentence, with my own sum."""
    x, y, z, p, t = sp.symbols("x y z p t")
    three = [x, y, -x - y]
    six = [three[i] + three[j] for i in range(3) for j in range(i, 3)]
    roof = 1 - p * t**2 / 24

    def ch(eig):
        return sum(sp.exp(t * e) for e in eig)

    two = ch([z, -z])
    total = roof * (7 * ch(three) * two + 14 * ch([-e for e in three]) + ch([-e for e in six]) * two + 2 * ch(six))
    say("sextets in D = 8: the whole colour-odd ten-form is", sp.expand(sp.series(total, t, 0, 6).removeO().coeff(t, 5)))


def weights():
    """Net numbers of massless fermions times eta^(26 - D) are modular forms of weight (26 - D)/2 + number of forces."""
    cusp = {12: 1, 16: 1, 18: 1, 20: 1, 22: 1, 24: 2}
    for d in (2, 4, 6, 8, 10):
        for forces, name in ((3, "colour^3"), (5, "colour^3 weak^2")):
            w = Fr(26 - d, 2) + forces
            if d in (4, 8) and w <= 14:
                say(f"D = {d}, {name}: weight {w}; forms without the vacuum pole: {cusp.get(int(w), 0)} =>", "free (one payer)" if cusp.get(int(w), 0) else "the sum is zero")
    say("With D/2 + 1 forces the weight is (26 - D)/2 + D/2 + 1 = 14 in every D, and 14 has no such form")


def count():
    """M1 from its table of coefficients alone: phases of the 272 states that turn every product alike, modulo gauge."""
    import cypari2

    pari = cypari2.Pari()
    pari.allocatemem(10**9)
    data = Path(__file__).resolve().parents[1] / "data"
    q = json.loads((data / "chosen_551d_quartic.json").read_text())
    f = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    mon = [t for k in ("C3", "lambda") for t, x in q[k] if abs(x) > 1e-6]
    use = sorted({i for t in mon for i in t})
    n = len(f[0]["charge"])
    assert not any(sum(f[i]["charge"][k] for i in t) for t in mon for k in range(n))
    gauge = pari.matkerint(pari.matrix(n, len(use), [f[i]["charge"][k] for k in range(n) for i in use]))
    r = int(pari.matsize(gauge)[1])
    all_ = pari.matrix(len(use), len(mon), [t.count(i) for i in use for t in mon])
    c = pari.matinverseimage(gauge, all_)
    diff = pari.matrix(r, len(mon) - 1, [c[i, j + 1] - c[i, 0] for i in range(r) for j in range(len(mon) - 1)])
    say(f"M1: {len(use)} states, {len(mon)} non-zero products of three and four fields, neutral lattice of rank {r}")
    for name, m in (("leave W as it is", c), ("turn W as a whole", diff)):
        inv = [abs(int(e)) for e in pari.matsnf(m)]
        say(f"   phases that {name}, modulo gauge: group", dict(Counter(e for e in inv if e != 1)) or "trivial")


def copies():
    """What one plane turned alone does to the 3 x 3 translations of E6."""
    gram = cartan_e6()
    w, planes, _ = third(gram)
    s = (gram * w - gram * w * w).applyfunc(lambda q: int(q) % 3)
    # N / (radical of s) is the 3 x 3 group; q acts as the identity when (q - 1) N lies in the radical.
    for i, q in enumerate(planes):
        moved = (s * (q - sp.eye(6))).applyfunc(lambda e: int(e) % 3)
        say(f"E6, plane {i + 1} alone: rank of (turn - 1) on the 3 x 3 group = {rank3(moved)}",
            "(it leaves the family operations alone)" if rank3(moved) == 0 else "(it mixes the family operations)")
    half = (s * (-2 * sp.eye(6))).applyfunc(lambda e: int(e) % 3)
    say("a turn by -1 on the group: rank of (turn - 1) =", rank3(half), "=> only the identity stays")


if __name__ == "__main__":
    todo = sys.argv[1:] or ["hand", "sextet", "weights", "threes", "spinors", "copies", "plane", "count"]
    for key in todo:
        say(f"== {key}")
        globals()[key]()

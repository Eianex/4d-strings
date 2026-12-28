# ruff: noqa: E501, E741
r"""Which right turns of three planes could fix everything, by exclusion and not by lists of strings  (task origin-22).

Turn = angles (f1, f2, f3) in units of a whole turn, orders made of 2 and 3.   S = f1 + f2 + f3 with every angle folded to [0, 1/2].
  * a sector with turn f and the "wrong" fermion parity starts at right energy -(1 - S)/2:  S < 1 allows a tachyon, S = 1 a massless scalar, S > 1 none, whatever the left side does;
  * the wrong parity exists for every power as soon as (-1)^F e(shift) is in the group (without supersymmetry it is, or the turn itself breaks it);
  * a power with a plane at rest gives sectors where that plane has momenta;
  * copies: the untwisted fermions of left phase x come m(x) times left-handed and m(1/x) right-handed, m = multiplicity among the four phases (+-f1 +-f2 +-f3)/2, even number of minus signs.
Run: python FILE
"""
import itertools
from collections import Counter
from fractions import Fraction as Fr

HALF = Fr(1, 2)


def fold(x):
    x = x % 1
    return min(x, 1 - x)


def order(f):
    n = 1
    while any((n * x) % 1 for x in f):
        n += 1
    return n


def crystal(f):
    """Is there a lattice of rank 6 with this turn (integer characteristic polynomial)?"""
    ev = Counter()
    for x in f:
        ev[x % 1] += 1
        ev[-x % 1] += 1
    for d in {x.denominator for x in ev}:
        if len({ev[Fr(k, d)] for k in range(d) if Fr(k, d).denominator == d}) > 1:
            return False
    return True


def copies(f):
    """Net number of equal copies of the untwisted chiral matter, one number per left phase; both signs of the lift."""
    p = [(a * f[0] + b * f[1] + a * b * f[2]) / 2 % 1 for a, b in itertools.product((1, -1), repeat=2)]
    c = Counter(p)
    return sorted((abs(c[x] - c.get(-x % 1, 0)) for x in c if c[x] > c.get(-x % 1, 0)), reverse=True)


def table(dens=(1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24)):
    ang = sorted({Fr(k, d) for d in dens for k in range(d // 2 + 1)})
    ang = [x for x in ang if x]
    rows = []
    for f in itertools.combinations_with_replacement(ang, 3):
        n = order(f)
        s = [sum(fold(k * x) for x in f) for k in range(1, n)]
        rest = [k for k in range(1, n) if any((k * x) % 1 == 0 for x in f)]
        # the turn and its mirror (f3 -> -f3) have the same S; the copies differ by the lift
        rows.append((f, n, min(s), rest, crystal(f), copies(f), copies((f[0], f[1], -f[2])), copies((f[0], f[1], f[2] + 1))))
    return rows


if __name__ == "__main__":
    T = table()
    print("turns with the three planes turned:", len(T), "| crystallographic:", sum(r[4] for r in T))
    print("S >= 1 in every power:")
    for f, n, s, rest, c, *k in T:
        if s >= 1:
            print("  ", [str(x) for x in f], "order", n, "least S", s, "powers with a plane at rest", rest, "crystal", c, "copies by lift", k)
    print("best copies among all the turns:", Counter(max(max(x, default=0) for x in r[5:]) for r in T))
    print("turns with 3 or more equal copies:")
    for f, n, s, rest, c, *k in T:
        if max(max(x, default=0) for x in k) >= 3:
            print("  ", [str(x) for x in f], "least S", s, "crystal", c, k)

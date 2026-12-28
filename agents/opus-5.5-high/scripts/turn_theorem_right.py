# ruff: noqa: E501, E741
r"""Which right turns of three planes leave no tachyon in any turned sector WHATEVER the left side does (task turn-theorem, step 1).

Element = (angles f; lift).  s = (e; f1, f2, f3), e = 0 or 1, is its shift on the bosonised right fermions; physical classes are V + S of SO(8).   A boson of the sector of the k-th power has r in V + k s, and
    E_R = sum f(1 - f)/2 + r^2/2 - 1/2      (f folded to [0, 1/2]).
With folded angles a <= b <= c the lowest value is
    -(1 - a - b - c)/2   for the lift with the "wrong" parity,        (a + b - c)/2   for the other one,
so an element is safe when a + b + c >= 1 (wrong) or c <= a + b (right).   If (-1)^F e(shift) is in the group every element comes with both lifts, and the old condition S >= 1 for every power is recovered;  if it is not, S >= 1 is asked only from the wrong ones.
A turn without left turn needs an even lattice of rank 6 with trivial action on (dual / lattice):  (1 - g) dual is inside the lattice, so det(lattice) divides det(1 - g).
Run: python FILE
"""
import itertools
from fractions import Fraction as Fr

from origin22_turns import crystal, fold, order

HALF = Fr(1, 2)
DENS = (2, 3, 4, 6, 8, 9, 12, 18, 24)

# elliptic Weyl elements of the root lattices of rank 6 with orders made of 2 and 3 (folded angles of the three planes): lattice
WEYL = {
    ("1/2", "1/2", "1/2"): "A1^6, D4 A1^2, D6", ("1/3", "1/3", "1/3"): "A2^3, E6", ("1/3", "1/2", "1/2"): "A2 A1^4, A2 D4", ("1/3", "1/3", "1/2"): "A2^2 A1^2",
    ("1/4", "1/4", "1/2"): "A3^2, D4 A1^2, D6", ("1/4", "1/2", "1/2"): "A3 A1^3", ("1/4", "1/3", "1/2"): "A3 A2 A1", ("1/6", "1/3", "1/2"): "A5 A1, D4 A2",
    ("1/4", "1/4", "1/3"): "D4 A2", ("1/6", "1/2", "1/2"): "D4 A1^2, D6", ("1/6", "1/4", "1/2"): "D5 A1", ("1/8", "3/8", "1/2"): "D5 A1, D6", ("1/6", "1/6", "1/2"): "D6",
    ("1/8", "1/4", "3/8"): "D6", ("1/12", "1/3", "5/12"): "E6", ("1/6", "1/6", "1/3"): "E6", ("1/9", "2/9", "4/9"): "E6"}


def lowest(s):
    """Lowest E_R of a boson in the sector with shift s = (e; f), by minimising over r in V + s."""
    f = [fold(x) for x in s[1:]]
    zero = sum(x * (1 - x) for x in f) / 2 - HALF
    best = None
    for r in itertools.product(*[[x % 1 + n for n in (-2, -1, 0, 1)] for x in s]):
        n = sum(a - b for a, b in zip(r, s, strict=True))
        if n.denominator == 1 and n % 2 == 1:
            e = zero + sum(x * x for x in r) / 2
            best = e if best is None else min(best, e)
    return best


def lift_order(s):
    """Order on vectors and spinors together."""
    n = 1
    while True:
        p = [n * x for x in s]
        if all(x.denominator == 1 for x in p) and sum(p) % 2 == 0:
            return n
        n += 1


def susy(s):
    """Is a gravitino left (a spinor weight of S with phase 0)?"""
    return any(((s[0] + a * s[1] + b * s[2] + a * b * s[3]) / 2) % 1 == 0 for a, b in itertools.product((1, -1), repeat=2))


def det(f):
    """det(1 - g) on the six right directions."""
    import math
    return round(math.prod(4 * math.sin(math.pi * float(x))**2 for x in f))


def turns():
    ang = sorted({Fr(k, d) for d in DENS for k in range(1, d // 2 + 1)})
    return [f for f in itertools.combinations_with_replacement(ang, 3) if crystal(f)]


def cases(f):
    """The different generators over the turn f: lift e = 0, 1, and h = (-1)^F e(shift) added or not."""
    for e, sg in itertools.product((0, 1), (1, -1)):
        s = (Fr(e), f[0], f[1], sg * f[2])
        n = lift_order(s)
        for h in (False, True):
            if susy(s) and not h:
                continue
            el = [tuple(k * x for x in s) for k in range(1, n)]
            el = [x for x in el if any(y.denominator > 1 for y in x)]
            fer = any(all(x.denominator == 1 for x in (k * y for y in s)) for k in range(1, n))     # a power is (-1)^F
            if h:
                el += [(x[0] + 1, *x[1:]) for x in el]
            yield {"e": e, "sign": sg, "order": n, "h": h or fer, "separate": h, "low": min(lowest(x) for x in el), "bad": sorted({(tuple(sorted(str(fold(y)) for y in x[1:])), str(lowest(x))) for x in el if lowest(x) < 0})}


if __name__ == "__main__":
    T = turns()
    print("turns of the three planes with a lattice:", len(T))
    for f in T:
        k = tuple(str(x) for x in f)
        c = list(cases(f))
        ok = [x for x in c if x["low"] >= 0]
        print(k, "S", sum(f), "det", det(f), "| no left turn:", WEYL.get(k, "-"), "| safe:", sorted({("with (-1)^F" if x["h"] else "without (-1)^F", x["order"]) for x in ok}) or "no", "" if ok else "| least bad list " + str(min((x["bad"] for x in c), key=len)))

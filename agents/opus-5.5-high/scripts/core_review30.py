"""core-review30: exact checks behind 'no 8' (integers and fractions only).

A. Which split 'new rule x field equation' can hold eight units and one eight-index symbol.
B. Whitehead: shifts of SU(2) and SU(3) fields that are not a change of origin; U(1) control.
C. Contacts and the two-index field: can they pay N tr C^3 tr W^2 / 12 with b = 0?
D. Which colour states fit on a side of 12 in D = 8 (room 3).
"""

from fractions import Fraction as Fr
from itertools import product

import sympy as sp


# A ------------------------------------------------------------------------------------------
def splits(rank):
    """Side P holds the symbol, side Q does not. x free indices of P sit on the symbol; the
    others sit on fields/derivatives or on a metric. Return (x, metrics P, metrics Q,
    dot products, units P, units Q) for every way that uses exactly 8 units."""
    out = []
    for x in range(rank + 1):
        for mp, mq in product(range((rank - x) // 2 + 1), range(rank // 2 + 1)):
            for p, q in product(range(5), repeat=2):
                up = (8 - x) + (rank - x - 2 * mp) + 2 * p
                uq = rank - 2 * mq + 2 * q
                if up + uq == 8:
                    out.append((x, mp, mq, p + q, up, uq))
    return sorted(set(out))


# B ------------------------------------------------------------------------------------------
def su2(two_j):
    """Rational spin-j matrices of sl2 (h, e, f)."""
    n = two_j + 1
    h = sp.diag(*[two_j - 2 * i for i in range(n)])
    e, f = sp.zeros(n), sp.zeros(n)
    for i in range(1, n):
        e[i - 1, i] = i * (two_j - i + 1)
        f[i, i - 1] = 1
    return [h, e, f]


def sl3():
    def unit(i, j):
        m = sp.zeros(3)
        m[i, j] = 1
        return m

    off = [unit(i, j) for i in range(3) for j in range(3) if i != j]
    return [*off, unit(0, 0) - unit(1, 1), unit(1, 1) - unit(2, 2)]


def coords(basis, m):
    a = sp.Matrix([list(b) for b in basis]).T
    return (a.T * a).inv() * a.T * sp.Matrix(list(m))


def adjoint(basis):
    return [sp.Matrix.hstack(*[coords(basis, x * y - y * x) for y in basis]) for x in basis]


def shifts(basis, rep):
    """dim{s : s([x,y]) = T(x)s(y) - T(y)s(x)} and dim{T(x)v}."""
    g, n = len(basis), rep[0].rows
    rows = []
    for i in range(g):
        for j in range(i):
            c = coords(basis, basis[i] * basis[j] - basis[j] * basis[i])
            block = [sp.eye(n) * c[k] for k in range(g)]
            block[j] -= rep[i]
            block[i] += rep[j]
            rows.append(sp.Matrix.hstack(*block))
    total = g * n - sp.Matrix.vstack(*rows).rank()
    return total, sp.Matrix.vstack(*rep).rank()


# C ------------------------------------------------------------------------------------------
def sums():
    """One neutral direction of each force: c and w. Failure = l_c X + l_w Y with
    X, Y the coefficients of dc^2 dw^2 and dc^3 dw. The contact c^w^dc^2^dw moves X, Y by
    +t, -t (d of a parameter integrated by parts). X + Y cannot move."""
    n, t, k3, k2, al = sp.symbols("N t k3 k2 alpha")
    x, y = 3 * n + t, 2 * n - t  # symmetric split of c^3 w^2
    free = sp.expand(x + y).coeff(t)
    # two-index field: (k3 c^2 + k2 w^2) alpha c^3 against N c^3 w^2 (total) and 0 c^5
    sol = sp.solve([k3 * al, k2 * al + n], [al, n], dict=True)
    return free, sol


# D ------------------------------------------------------------------------------------------
def colour_room(room=3):
    out = []
    for k in range(1, 20):
        if Fr(8 * k, k + 3) <= room:
            # octet as a lowest state only for k >= 2; at k = 1 it first appears at weight 1
            octet = Fr(3, k + 3) if k > 1 else Fr(1)
            out.append((k, Fr(8 * k, k + 3), Fr(4, 3) / (k + 3), octet))
    return out


if __name__ == "__main__":
    print("A. rank: (indices on symbol, metrics P, metrics Q, dots, units P, units Q)")
    for r in (0, 1, 2):
        print("  ", r, splits(r))
    print("B. (closing shifts, changes of origin)")
    b2 = su2(1)
    for tj in range(7):
        s = shifts(b2, su2(tj))
        print(f"   SU(2) spin {tj}/2:", s)
        assert s[0] == s[1]
    b3 = sl3()
    ad = adjoint(b3)
    for name, rep in (
        ("1", [sp.zeros(1)] * 8),
        ("3", b3),
        ("3bar", [-m.T for m in b3]),
        ("8", ad),
    ):
        s = shifts(b3, rep)
        print("   SU(3)", name, s)
        assert s[0] == s[1]
    print("   U(1) neutral: (1, 0), no commutator to close")
    print("C. contact in the total, solutions with b = 0:", sums())
    print("D. SU(3) in room 3: (level, content, weight of 3, first weight of 8):", colour_room())

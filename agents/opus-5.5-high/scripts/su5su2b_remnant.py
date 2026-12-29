"""What one set of vevs leaves: the discrete symmetry, its charges on the light fields, and the
smallest number of vevs in every mass, Yukawa and dangerous operator (exact rule, any order).

Run: python su5su2b_remnant.py SHIFT T1,T2 "N1 N2 ..."
"""

import itertools
import sys
from math import gcd

import numpy as np
import su5su2b_classes as cl
from scipy.optimize import Bounds, LinearConstraint, milp


def smith(m):
    """(diagonal, U) with U m V diagonal; m integer."""
    a = [list(map(int, r)) for r in m]
    n, k = len(a), len(a[0])
    u = [[int(i == j) for j in range(n)] for i in range(n)]
    d = []
    for t in range(min(n, k)):
        while True:
            piv = [(abs(a[i][j]), i, j) for i in range(t, n) for j in range(t, k) if a[i][j]]
            if not piv:
                return d, u
            _, i, j = min(piv)
            a[t], a[i], u[t], u[i] = a[i], a[t], u[i], u[t]
            for r in a:
                r[t], r[j] = r[j], r[t]
            clean = True
            for i in range(t + 1, n):
                q = a[i][t] // a[t][t]
                a[i] = [x - q * y for x, y in zip(a[i], a[t], strict=True)]
                u[i] = [x - q * y for x, y in zip(u[i], u[t], strict=True)]
                clean &= not a[i][t]
            for j in range(t + 1, k):
                q = a[t][j] // a[t][t]
                for r in a:
                    r[j] -= q * r[t]
                clean &= not a[t][j]
            if clean:
                d.append(abs(a[t][t]))
                break
    return d, u


class Point:
    def __init__(self, shift, torsion, on):
        self.s = s = cl.String(shift, torsion)
        self.on = on
        v = np.array([s.row[x] for x in on] + [3 * (np.arange(15) == i) for i in range(11)])
        d, u = smith(v.T)  # columns generate the subgroup
        d += [0] * (15 - len(d))
        self.keep = [(d[i], np.array(u[i])) for i in range(15) if d[i] != 1]
        self.basis = cl.START
        for x in on:
            self.basis = cl.insert(self.basis, s.row[x])

    def charge(self, v):
        """Charges under the remnant: one number modulo each order (0: a continuous U(1))."""
        return tuple(int(u @ v) % d if d else int(u @ v) for d, u in self.keep)

    def least(self, *outer, on=None):
        """Smallest number of vevs that completes the operator, with one example."""
        on = on or self.on
        base = sum((self.s.row[x] for x in outer), np.zeros(15, int))
        a = np.array([self.s.row[x] for x in on]).T
        n = len(on)
        three = np.zeros((15, 11))
        three[:11, :11] = -3 * np.eye(11)
        rhs = np.r_[np.ones(9), np.zeros(6)] - base
        r = milp(
            np.r_[np.ones(n), np.zeros(11)],
            constraints=LinearConstraint(np.c_[a, three], rhs, rhs),
            integrality=np.ones(n + 11),
            bounds=Bounds(np.r_[np.zeros(n + 9), -np.inf, -np.inf], np.full(n + 11, np.inf)),
        )
        if r.status == 2:
            return None
        k = np.round(r.x[:n]).astype(int)
        return int(k.sum()), "*".join(
            f"{x}^{i}" if i > 1 else x for x, i in zip(on, k, strict=True) if i
        )


def order(q, mods):
    n = 1
    for x, d in zip(q, mods, strict=True):
        if d:
            m = d // gcd(d, x) if x else 1
            n = n * m // gcd(n, m)
        elif x:
            return 0
    return n


def main(shift, torsion, on):
    p = Point(shift, torsion, on)
    s, r = p.s, p.s.look(p.basis)
    mods = [d for d, _ in p.keep]
    print("remnant (0 = continuous):", mods, "| W has charge", p.charge(cl.W))
    q = {x: p.charge(v) for x, v in s.row.items()}
    for kinds in ("TQ", "tq", "pd", "PD", "A", "NEW", "Z"):
        out = {}
        for x, k in s.kind.items():
            if k in kinds:
                out.setdefault(q[x], []).append(x)
        for c, xs in out.items():
            print("  ", c, " ".join(xs))
    print({k: v for k, v in r.items() if k not in ("w", "ten", "five", "higgs")})
    return p


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), tuple(map(int, a[2].split(","))), a[3].split())

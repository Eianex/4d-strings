"""The superpotential of the fields that are on: every allowed monomial up to a given order.

Rule: su5su2_allorders.py (each right count at least 1 and 1 modulo 3, sectors, charges), and one
SU(2) x SU(5) invariant with the monomial inside.  Spinor indices: u and d must pair between
different factors; a doublet is not paired with itself.  Run: python su5su2b_potential.py SHIFT T1,T2 "N1 ..." ORDER
"""

import itertools
import sys

import numpy as np
import su5su2b_classes as cl
from scipy.optimize import linear_sum_assignment


def spins(x):
    """Spinor indices of a component: E1u -> u, W1uu -> uu, W1 -> ud."""
    if x[0] == "E":
        return x[-1]
    if x[0] == "W":
        return {"uu": "uu", "dd": "dd"}.get(x[-2:], "ud")
    return ""


def invariant(mono):
    """Is there an SU(2) invariant with this monomial?  Pair every u with a d elsewhere."""
    u, d = [], []
    for i, x in enumerate(mono):
        who = x[:-1] if x[0] == "E" else i  # two copies of one doublet do not pair
        for s in spins(x):
            (u if s == "u" else d).append(who)
    if len(u) != len(d):
        return False
    if u:
        cost = np.array([[a == b for b in d] for a in u], int)
        r, c = linear_sum_assignment(cost)
        if cost[r, c].sum():
            return False
    a = [x for x in mono if x[0] == "A"]
    return len(a) != 1


def monomials(s, on, order, outer=()):
    """Exponent vectors (tuples of names) of the allowed terms with `outer` and up to `order` vevs."""
    base = sum((s.row[x] for x in outer), np.zeros(15, int))
    v = np.array([s.row[x] for x in on])
    out = []
    for n in range(0 if outer else 1, order + 1):
        for start in _chunks(itertools.combinations_with_replacement(range(len(on)), n), 200000):
            c = np.array(start, int).reshape(len(start), n)
            w = base + (v[c].sum(1) if n else np.zeros((1, 15), int))
            ok = (w[:, :9] >= 1).all(1) & (w[:, :9] % 3 == 1).all(1)
            ok &= (w[:, 9:11] % 3 == 0).all(1) & (w[:, 11:] == 0).all(1)
            out += [tuple(on[j] for j in c[i]) for i in np.nonzero(ok)[0]]
    return out


def _chunks(it, n):
    while part := list(itertools.islice(it, n)):
        yield part


def main(shift, torsion, on, order):
    s = cl.String(shift, torsion)
    m = monomials(s, on, order)
    good = [x for x in m if invariant(x)]
    print(len(m), "by charges,", len(good), "with an invariant")
    for x in good[:80]:
        print(len(x), "*".join(x))
    return s, good


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), tuple(map(int, a[2].split(","))), a[3].split(), int(a[4]))

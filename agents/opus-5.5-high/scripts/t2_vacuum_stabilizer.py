# ruff: noqa: E501, E741, E731, UP031, B007
"""Which gauge symmetry can the neutral fields never break?  Generic stabiliser of the hidden group (task t2-vacuum).

The hidden group acts linearly on the space V of the neutral fields.  The dimension of the subgroup left unbroken can only go up at special points, so its
value at a generic point is a lower bound for every vacuum.
 1. rank modulo a prime of the map generator -> generator applied to phi, at one integer point: number of broken generators (exact lower bound).
 2. if something is always left: the weights of each hidden simple factor on V and on the matter, which give the reason and who feels the force.
T2: the SU(4) = SO(6) sees the neutral fields only as four vectors 6; four vectors leave SO(2) unbroken.  Only the half-charged doublets, (2_w, 4) and
(2_w, 4bar), carry its charge (+-1/2 of the vector unit).
Run: python FILE TABLE.json
"""

import sys
from collections import Counter

import numpy as np
from t2_vacuum import Model
from t2_vacuum_point import algebra

P = 2_147_483_629


def rank_mod(a, p=P):
    a = [[int(x) % p for x in r] for r in a]
    r, n = 0, len(a[0]) if a else 0
    for c in range(n):
        k = next((i for i in range(r, len(a)) if a[i][c]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        iv = pow(a[r][c], -1, p)
        a[r] = [x * iv % p for x in a[r]]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r], strict=True)]
        r += 1
    return r


def gens(m):
    """Integer matrices on the neutral fields: 22 charges (times 6) and the hidden root vectors with their root index."""
    idx = list(m.ne)
    _, mat, neg = algebra(m, idx)
    c = [(None, np.diag([m.v[i][k] for i in idx])) for k in range(22)]
    return c + [(i, e.astype(int)) for i, e in [*mat.items(), *neg.items()] if e.any()]


def broken(g, phi):
    return rank_mod([[int(x) for x in (e @ phi)] for _, e in g])


if __name__ == "__main__":
    m = Model(sys.argv[1])
    g = gens(m)
    n = len(m.ne)
    phi = np.array([(k * k * 7919 + 104729 * k + 17) % 9973 + 1 for k in range(n)], dtype=object)
    rk = int(np.linalg.matrix_rank(m.q[m.ne], tol=1e-7))
    nr = sum(1 for r, _ in g if r is not None)
    b = broken(g, phi)
    print("k_Y", m.name, "| neutral fields", n, "| gauge generators that act on them", rk, "+", nr, "=", rk + nr, "| broken at a generic point", b, "| always unbroken", rk + nr - b)
    if rk + nr == b:
        print("   the neutral fields can break everything: exactly the Standard Model (times factors no neutral field feels) is possible")
        sys.exit()
    simple, _, _ = algebra(m, list(m.ne))
    r = {i: np.array(m.gauge[i][:22], float) / 6 for i in simple}
    left = list(simple)
    while left:
        comp, st = [left[0]], [left[0]]
        while st:
            x = st.pop()
            for y in left:
                if y not in comp and abs(r[x] @ m.gi @ r[y]) > 1e-6:
                    comp.append(y)
                    st.append(y)
        left = [x for x in left if x not in comp]
        b_ = np.array([m.gi @ r[i] for i in comp]).T
        print("   hidden factor of rank", len(comp), "Cartan matrix", np.round([[r[i] @ m.gi @ r[j] for j in comp] for i in comp]).astype(int).tolist())
        for lab, ii in sorted(m.by.items()):
            if lab[0] >= 0 and lab[1] >= 0 and lab[2] >= 0:
                w = Counter(tuple(int(t) for t in np.round(m.q[i] @ b_)) for i in ii)
                w = {k: v for k, v in w.items() if any(k)}
                if w:
                    print("       ", " ".join(map(str, lab)), "charged fields", sum(w.values()), "highest weights", {k: v for k, v in w.items() if min(k) >= 0})

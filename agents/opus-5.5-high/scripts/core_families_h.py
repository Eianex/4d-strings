# ruff: noqa: E501, E741
r"""CORE-7, second part: Y + Y with ONE more element h of order 3 that keeps the SU(3) x SU(2) of both blocks and acts differently on them  (R10820-R10839).

Up to the Weyl group and the lattice, h in one block is diag(w^m1, ..., w^m6) of SU(6), w = exp(2 pi i / 3), sum m = 0 mod 3: ten classes.  In the third block, every element of E6 with third power one.
Three relative phases t between g and h (discrete torsion): V -> V + q with q in L, q.U = t/3.     python core_families_h.py [OUT.json]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from core_families import (
    E8,
    N8,
    ROOT6,
    ROOT8,
    TOL,
    YY,
    ZERO,
    Net,
    comps,
    families,
    group,
    readings,
    right,
    whole,
)

R0 = ROOT8[whole(ROOT8 @ YY)]
SU6 = comps(R0)[0]


def common():
    """The reading of core-bridge: colour and weak force = the SU(3) and SU(2) that g leaves in BOTH blocks, two relative orientations of colour."""
    a, w = (comps(R0)[i] for i in (1, 2))
    a = np.array([a[0], next(r for r in a if abs(r @ a[0] + 1) < TOL)])
    one, two = (lambda x: np.r_[x, ZERO, ZERO]), (lambda x: np.r_[ZERO, x, ZERO])
    A = np.array([one(y) for y in a])
    B = np.array([two(y) for y in a])
    return [((A, B[::s]), (one(w[0]), two(w[0]))) for s in (1, -1)]


def frame():
    """Six vectors e_i with e_i - e_j the roots of the SU(6) that commutes with g."""
    r = SU6[0]
    ch = [r]
    while len(ch) < 5:
        ch.append(next(x for x in SU6 if abs(x @ ch[-1] + 1) < TOL and all(abs(x @ y) < TOL for y in ch[:-1])))
    ch = np.array(ch)
    w1 = np.linalg.solve(ch @ ch.T, ch)[0]
    return np.array([w1 - ch[:i].sum(0) for i in range(6)])


F = frame()
KINDS = [(6, 0, 0), (0, 6, 0), (0, 0, 6), (4, 1, 1), (1, 4, 1), (1, 1, 4), (3, 3, 0), (0, 3, 3), (3, 0, 3), (2, 2, 2)]


def element(k):
    m = np.repeat([0, 1, 2], k)
    m[-1] -= m.sum()
    assert m[-1] % 3 == (np.repeat([0, 1, 2], k)[-1]) % 3
    return m @ F / 3


def e6_elements():
    """Every element y with 3 y in E6, up to the Weyl group and E6, by Kac labels: {labels: y}."""
    f = ROOT6 @ np.random.default_rng(3).normal(size=8)
    P = ROOT6[f > 0]
    S = np.array([y for y in P if not any(np.abs(P - (y - z)).sum(1).min() < TOL for z in P)])
    A = S @ S.T
    W = np.linalg.solve(A, S)
    co = np.round(P @ W.T).astype(int)
    mk = co[co.sum(1).argmax()]
    out = {}
    for m in itertools.product(*[range(3 // k + 1) for k in mk]):
        if m @ mk <= 3 and whole(m @ np.linalg.inv(A)).all():
            y = m @ W / 3
            out[round(float(y @ y), 3), group(ROOT6[whole(ROOT6 @ y)]).split(" x U(1)")[0], "".join(map(str, m))] = y
    return out


def even(U):
    """U + q with even norm."""
    small = [np.zeros(8), *E8[N8 < 4.1]]
    for i, _j in ((0, 1), (1, 0)):
        for q in small:
            W = U.copy()
            W[i] = W[i] + q
            n = (W * W).sum() / 2
            if abs(n - round(n)) < TOL:
                return W
    return None


def torsion(V, U, t):
    if not t:
        return V
    for i in range(3):
        for q in (ROOT8 if i < 2 else ROOT6):
            if whole(q @ U[i] - t / 3):
                W = V.copy()
                W[i] = W[i] + q
                return W


if __name__ == "__main__":
    quick = "quick" in sys.argv
    X = e6_elements()
    print("elements of E6:", list(X))
    E = {k: element(k) for k in KINDS}
    R = right()[0]
    V = np.array([YY, YY, ZERO])
    out, c = [], Counter()
    for (k1, k2), (xn, x) in itertools.product(itertools.combinations_with_replacement(KINDS, 2), X.items()):
        U = np.array([E[k1], E[k2], x])
        z = 3 * (U * U).sum() / 2
        c["all"] += 1
        if k1 == k2 == (6, 0, 0) and not x.any() or abs(z - round(z)) > TOL:
            continue
        U = even(U)
        if U is None:
            c["no even lift"] += 1
            continue
        for t in range(3):
            c["strings"] += 1
            V1 = torsion(V, U, t)
            S = Net(V1, U).net(R)
            rg = S.roots()
            r0 = {x: n for d in readings(S, choices=common()).values() for x, n in d.items()}
            r = {} if quick else readings(S, levels=[(1, 1), (2, 2)])
            f = {str(l): {n: bool(b) for n, b in d.items()} for l, d in families(S, r).items() if d}
            q = {str(l): sorted({int(y[0]) for y in d}) for l, d in r.items()}
            left = {a: round(min([float((p * p).sum(1).min()) for cc in range(3) if len(p := S.points(a, cc, 2, exact=False))], default=9) / 2 - 1, 4) for a in (1, 2, 3)}
            out.append({"h": [k1, k2, xn], "t": t, "group": group(rg), "net": int(np.abs(S.n).sum() / 2), "left vacuum": left, "common reading": sorted(r0), "families": f, "Q": q})
            print(k1, k2, xn, t, "|", group(rg), "| vac", list(left.values()), "| net", out[-1]["net"], "| common", sorted(r0), "|", f, flush=True)
    print(dict(c), "strings with three complete families in the common reading:", sum((3, 3, 3, 3, 3, 0) in o["common reading"] for o in out))
    if sys.argv[-1].endswith('json'):
        json.dump(out, open(sys.argv[-1], "w"), default=str)

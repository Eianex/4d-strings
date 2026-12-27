# ruff: noqa: E501, E741
"""Point A of T3 beyond degree twelve, and which hidden group its fractional charges feel (task t3-point-a).

degrees   first term of every F on the 36 fields of A that are needed (exact integer program over all degrees).
moduli    how many of those conditions a small shift of the other fields of the closure can cancel: matching between sources and fields y with a term x y (fields of A) of lower degree.
hidden    representations of every kind under SU(5) x SU(4) x SU(3) x SU(2)^3, and the search for a diagonal SU(2) of the hidden group that is odd exactly on fractional charge.
Run: python FILE TABLE SETS.json degrees|moduli|hidden
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from t2_vacuum import Model, hnf, member


def degrees(m, A, say=True):
    out = {}
    for x in m.generates_w(A)[1]:
        r = m.first(A, x, cap=40, limit=60)
        out[x] = r
        if say:
            print("source", x, "degree", r[0], "proved lowest" if r[2] else "upper bound", "fields", r[1], flush=True)
    print("first degree: number of sources", sorted(Counter(r[0] for r in out.values()).items()))
    return out


def moduli(m, A):
    h = hnf([m.v[i] for i in A] + m.R)
    C = [i for i in m.ne if member(h, m.v[i])]
    p, Y = degrees(m, A, False), [i for i in C if i not in set(A)]
    ok = np.zeros((len(p), len(Y)), int)
    for a, x in enumerate(p):
        for b, y in enumerate(Y):
            r = m.first(A, (x, y), cap=40, limit=20)
            ok[a, b] = bool(r and len(r) == 3 and r[0] <= p[x][0])
    r, c = linear_sum_assignment(-ok)
    print("closure", len(C), "sources", len(p), "| a small shift of another field can cancel at most", ok[r, c].sum())


def hidden(m):
    rt = [np.array(r[:22]) / 6 for r, l in zip(m.gauge, m.glab, strict=True) if not any(l)]
    R = np.array(rt)
    G = np.round(R @ m.gi @ R.T).astype(int)
    f = np.array([1 / (k + 1.37) ** 1.5 for k in range(22)])
    pos = [i for i in range(len(R)) if R[i] @ f > 0]
    key = {tuple(np.round(R[i] * 6).astype(int)) for i in pos}
    left = {i for i in pos if not any(tuple(np.round((R[i] - R[j]) * 6).astype(int)) in key for j in pos)}
    comp = []
    while left:
        c = [left.pop()]
        for a in c:
            for b in [b for b in left if G[a, b]]:
                left.remove(b)
                c.append(b)
        e = [i for i in c if sum(G[i, j] != 0 for j in c) <= 2]
        o = [e[0]]
        while len(o) < len(c):
            o.append(next(j for j in c if G[o[-1], j] == -1 and j not in o))
        comp.append(o)
    comp.sort(key=len, reverse=True)
    print("hidden factors SU(n):", [len(c) + 1 for c in comp])
    d = np.round(m.q @ m.gi @ R.T).astype(int)
    kinds, eps = defaultdict(Counter), []
    for i, l in enumerate(m.lab):
        w = [tuple(d[i, c]) for c in comp]
        if min(l[:3]) >= 0 and all(min(x) >= 0 for x in w):
            kinds[l][" ".join("".join(map(str, x)) for x in w)] += 1
        q = l[3] + Fr(int(l[2]), 2) + Fr(int((l[0] - l[1]) % 3), 3)
        eps.append(int(2 * q) % 2)
    for l, c in kinds.items():
        print(" ".join(map(str, l)), dict(c))
    eps, found = np.array(eps), []

    def rec(s, k0, v):
        if s and not ((v - eps) % 2).any():
            found.append(list(s))
        for a in range(k0, len(pos)) if len(s) < 9 else ():
            if all(G[pos[a], pos[b]] == 0 for b in s):
                rec([*s, a], a + 1, v + d[:, pos[a]])

    rec([], 0, np.zeros(len(eps), int))
    print("fields with fractional charge", eps.sum(), "of", len(eps), "| sets of orthogonal hidden roots whose diagonal SU(2) is odd exactly on them:", len(found))
    return len(found)


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    A0 = json.loads(Path(sys.argv[2]).read_text())["A torus"]
    {"degrees": lambda: degrees(mo, A0), "moduli": lambda: moduli(mo, A0), "hidden": lambda: hidden(mo)}[sys.argv[3]]()

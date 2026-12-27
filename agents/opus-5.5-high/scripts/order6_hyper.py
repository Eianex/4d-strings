# ruff: noqa: B007, E501, E731, E741
r"""General hypercharge for the T1 models (task order6): Y is an unknown vector orthogonal to colour and weak SU(2).

tops(): choices of u in T1 with Q u Hu allowed at degree 3, that is Hu = -(Q + u) in T4 with theta phase + in the G2 plane (R1, R2, R3 and the space group then hold; T1 T1 T4 is the only cubic for a Q and a u in T1).
Search: backtracking of wminus_hyper with multiplicities (three copies count 3), started from Y(Q) = 1/6, Y(u) = -2/3 and the anomaly equation  Y . (sum of all charges) = 0.
"""

import sys
from collections import Counter

import numpy as np
import order6_full as f
import wminus_hyper as Hy
import wminus_hyper_all as HA

sys.setrecursionlimit(10000)
for _k in Hy.WANT:
    for _v in Hy.WANT[_k]:
        Hy.WANT[_k][_v] = 3
a1, a2, b, _ = f.embed()
T = np.array([np.r_[v, np.zeros(8)] for v in (a1, a2, b)])
BASIS = Hy.null_int(T)
KIND = {(1, 0, 1): ("32", 1), (0, 1, 1): ("32", -1), (0, 1, 0): ("3b", 1), (1, 0, 0): ("3b", -1), (0, 0, 1): ("2", 1), (0, 0, 0): ("1", 1)}


def forms(w, info):
    """(Counter {(kind, coefficients of 6 Y): net number}, sign of the family side)."""
    q, x = np.rint(w @ T.T / 6).astype(int), np.rint(w @ BASIS.T).astype(int)
    F = Counter()
    for a, v, k in zip(map(tuple, q.tolist()), x.tolist(), (info[:, 2] * info[:, 6]).tolist(), strict=True):
        if a in KIND:
            kd, s = KIND[a]
            F[kd, tuple(s * y for y in v)] += s * k
        elif min(a) >= 0:
            F["odd", a] += k
    odd = {k: v for k, v in F.items() if k[0] == "odd" and v != F.get(("odd", (k[1][1], k[1][0], k[1][2])), 0)}
    assert not odd, odd
    F = {k: v for k, v in F.items() if v and k[0] != "odd"}
    sg = 1 if sum(v for (k, _), v in F.items() if k == "32") > 0 else -1
    return Counter({k: sg * v for k, v in F.items()}), sg


def tops(w, info, sg):
    """[(p_Q, p_u)] as highest-weight-stripped forms of 6 Y: distinct choices with a T4 partner."""
    q = np.rint(w @ T.T / 6).astype(int)
    k = info[:, 0]
    # any weight of the multiplets: use Q weights (colour a, weak up), u weights, and Hu = -(Q + u) as a set
    t4 = {tuple(np.rint(2 * p).astype(int).tolist()) for p, i in zip(w, info, strict=True) if i[0] == 4 and i[2] == 2 and i[4] == 4 and i[3] == 2 or i[0] == 4 and i[2] == 2 and tuple(i[3:6]) == (4, 2, 0)}
    c3 = lambda a: (a[0] - a[1]) % 3
    Q = [p for p, a, i in zip(w, q.tolist(), k, strict=True) if i == 1 and abs(a[2]) == 1 and c3(a) == (1 if sg > 0 else 2)]
    U = [p for p, a, i in zip(w, q.tolist(), k, strict=True) if i == 1 and a[2] == 0 and c3(a) == (2 if sg > 0 else 1)]
    out = set()
    for p in Q:
        for u in U:
            if tuple(np.rint(-2 * (p + u)).astype(int).tolist()) in t4:
                out.add((tuple((sg * np.rint(BASIS @ p)).astype(int).tolist()), tuple((sg * np.rint(BASIS @ u)).astype(int).tolist())))
    return sorted(out)


def search(F, eqs, stop):
    """All hypercharges with the given starting equations (vector, constant): list of reduced equation systems, complete or not."""
    s = HA.All(F, len(BASIS), stop=stop)
    tot = s.reduce(s.start)
    done = []
    for e in eqs:
        e = tuple(x % Hy.PR for x in e)
        # reduce the equation by the earlier ones
        for d in done:
            j = next(i for i in range(len(BASIS)) if d[i])
            if e[j]:
                e = tuple((x - e[j] * y) % Hy.PR for x, y in zip(e, d, strict=True))
        if not any(e[:-1]):
            if e[-1]:
                return [], True, 0
            continue
        j = next(i for i in range(len(BASIS)) if e[i])
        iv = Hy.inv(e[j])
        e = tuple(x * iv % Hy.PR for x in e)
        done.append(e)
        tot = s.sub(tot, e)
    cap = s.run(tot, tuple(done)) == "cap"
    return s.found, not cap, s.nodes

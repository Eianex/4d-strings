# ruff: noqa: E501, E741
r"""Sets with one, two or three free scales: faces of the D = 0 polytope of few_values.py, and F = 0 term by term  (task m42-few-values, step 1)

free scales of a set = values - rank of their charges = dimension of the smallest face of {X >= 0, sum X p = - A / 12} that contains it.  Faces of dimension k + 1 are unions of a face of dimension k and an edge.
Every field counts by itself (copies with the same charge too).  Hidden SU(4) whole unless N4 = 1, 2 (few_values.candidates).
Non-abelian D: no two components of a doublet or quartet on together, unless at least two multiplets do it (then they can cancel: one free scale less, 'clash').
F: every even neutral field, on or off, must have no term or at least two up to degree DEG; 'equations' = fields with terms.
U(1) left: at most LEFT.
Run: python few_values_faces.py M42|M41 N4 DEG LARGEST_DIMENSION LEFT OUT.pkl
"""
import pickle
import sys
from collections import Counter

import few_values as V
import numpy as np
from low_ky_orders import Light
from m33_orders import Terms


def lonely(T, N, top):
    """({field: number of terms} of F, [fields with one term])."""
    n = {k: sum(map(len, T.coupled((k,), top=top).values())) for k in N}
    n = {k: v for k, v in n.items() if v}
    return n, [k for k, v in n.items() if v == 1]


def faces(M, odd, n4, most, left=1):
    """{dimension: sets of fields with at most `left` U(1)s left}, corners as {support: X}."""
    N, C = V.candidates(M, odd, n4)
    P, A = M.P[C], -M.P.sum(0) / 12
    s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    q, b = P @ B.T, B @ A
    co, ba = V.corners(q, b)
    E = V.edges(q, ba, b)
    rk = lambda S: int(np.linalg.matrix_rank(q[sorted(S)], tol=1e-6))   # noqa: E731
    F = {1: {S for S in E if len(S) - rk(S) == 1}}
    for d in range(2, most + 1):
        new, seen = set(), set()
        for S in F[d - 1]:
            for e in E:
                U = S | e
                if U in seen or U == S:
                    continue
                seen.add(U)
                if len(U) - rk(U) == d:
                    new.add(U)
        F[d] = new
    full, out = {}, {}
    for d, l in F.items():
        out[d] = []
        for S in l:
            on = sorted(C[i] for i in S)
            k = tuple(np.unique(np.round(M.P[on], 4), axis=0).ravel().tolist())
            if k not in full:
                full[k] = V.unbroken(M, on)[0]
            if full[k] <= left:
                out[d].append(on)
    return N, C, out, {tuple(sorted(C[i] for i in S)): {C[i]: x for i, x in X.items()} for S, X in co.items()}, {d: len(l) for d, l in F.items()}


if __name__ == "__main__":
    name, n4, deg, most, left = sys.argv[1], *map(int, sys.argv[2:6])
    M, D, Z = V.string(name)
    E, res = Light(M), []
    for iz, odd in enumerate(Z):
        N, C, F, co, n = faces(M, odd, n4, most, left)
        mul = V.multiplets(M, C)
        T = Terms(E, C, deg)
        W = {k: [m for ms in T.coupled((k,)).values() for m in ms] for k in N}   # every F term with fields of C
        print(name, "parity", iz, "candidates", len(C), "corners", len(co), "faces by dimension", n, "with few U(1)s", {d: len(l) for d, l in F.items()}, flush=True)
        for d, l in F.items():
            c = Counter()
            for on in l:
                s = set(on)
                cl = sum(any(V.roots_between(M, a, b) for a in s & set(m) for b in s & set(m) if a < b) for m in mul)
                if cl == 1:
                    c["non-abelian D not zero"] += 1
                    continue
                t = {k: sum(set(m) <= s for m in ms) for k, ms in W.items()}
                eq = [k for k, v in t.items() if v]
                one = [k for k in eq if t[k] == 1]
                free = d - (cl > 0)
                c[f"free {free}: " + ("F can vanish" if not one else "lonely F term")] += 1
                res.append({"parity": iz, "on": on, "free": free, "clash": cl, "equations": eq, "terms": {k: t[k] for k in eq}, "lonely": one})
            print("   dimension", d, dict(c), flush=True)
    pickle.dump(res, open(sys.argv[6], "wb"))
    good = [r for r in res if not r["lonely"]]
    for r in sorted(good, key=lambda r: (r["free"], len(r["equations"])))[:20]:
        print(r)

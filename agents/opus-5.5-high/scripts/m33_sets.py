# ruff: noqa: E501, E741
"""Sets of values of M33 for the parities that keep the top: D = 0, no lonely cubic F term, top doublets without a two-value mass and NO extra U(1); least number of coloured pairs heavy, and the proton coupling  (task m33-base)

No extra U(1) is imposed step by step: when a U(1) is left, one of the fields that feel it must be on (as many as U(1)s are left; a hidden factor that becomes whole later could need fewer, so the number is the least FOUND).
Run: python m33_sets.py CLASSES.json OUT.json [INDEX ...]
"""
import itertools
import json
import sys

import numpy as np
from m33_colour import Prog, coloured
from m33_orders import Setting, Terms
from m33_parities import TOP

G = (4 * np.pi / 24)**.5


def left(S, on):
    """Basis of the U(1)s that no field that is on feels (Y, colour, weak and whole hidden factors taken out)."""
    s = S.s
    H = [x for x in S.hid.values() if np.abs(s.P[on] @ x.T).max() < 1e-6]
    full = np.linalg.svd(np.vstack([s.P, s.gauge]), full_matrices=False)
    B = full[2][full[1] > 1e-6]
    M = np.vstack([s.P[on], s.colour, s.weak, s.Y[None], *H]) @ B.T
    _, w, v = np.linalg.svd(M)
    return v[int((w > 1e-6).sum()):] @ B


def cover(S, C, X):
    """Largest matching = least cover of the coloured mass terms whose values are all on."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    A, B = sorted({a for a, _ in C}), sorted({b for _, b in C})
    M = np.array([[any(set(m) <= set(X) for m in C.get((a, b), [])) for b in B] for a in A])
    return match(csr_matrix(M)) >= 0


def search(S, E, W3, T, x=True, steps=60, limit=40, seed=None, dense=False, exotic=False):
    p = Prog(S, E, W3)
    for j, m in TOP:
        if not S.odd[j] and set(m) <= set(E):
            p.never(m)
    v = {}
    for (a, b), ms in coloured(S, T, 2, x).items():
        r, c = v.setdefault(("r", a), p.new()), v.setdefault(("c", b), p.new())
        for m in ms:
            p.add({p.mono(m): -1, r: 1, c: 1}, 0, np.inf)
    cost = dict.fromkeys(v.values(), 1.) | {i: 1e-3 for i in range(p.n)}
    if seed is not None:                                               # different sets with the same first aim
        cost |= {i: .03 * float(c) for i, c in enumerate(np.random.default_rng(seed).normal(size=p.n))}
    if dense:                                                          # as many values on as possible
        cost |= {p.at[f]: -.05 for f in E}
    if exotic:                                                         # as many pairs of charge 1/2 as possible with a mass of at most two values (matching)
        A, B, r, c = S.s.comp(("1", 1, 3), (0, 0), 0), S.s.comp(("1", 1, -3), (0, 0), 0), {}, {}
        for a, b in itertools.product(A, B):
            ms = [m for x in T.coupled((a, b), 0, False, 2).values() for m in x] if S.odd[a] == S.odd[b] else []
            if ms:
                m = p.new()
                p.add({**{p.mono(k): 1 for k in ms}, m: -1}, 0, np.inf)
                r.setdefault(a, []).append(m)
                c.setdefault(b, []).append(m)
                cost[m] = -1.
        for l in [*r.values(), *c.values()]:
            p.add(dict.fromkeys(l, 1), 0, 1)
    for _ in range(steps):
        st, val, bound, X = p.solve(cost, limit)
        if X is None:
            return {"status": st}
        U = left(S, sorted(X))
        if not len(U):
            return {"status": st, "least number heavy": round(sum(cover(S, coloured(S, T, 2, x), X))), "bound": bound, "X": X}
        r = np.random.default_rng(0).normal(size=len(U)) @ U
        p.add({p.at[f]: 1 for f in E if abs(S.s.P[f] @ r) > 1e-6}, len(U), np.inf)
    return {"status": "U(1) left", "number": len(U), "X": X}


def table(S, X, top=6):
    T = Terms(S, sorted(X), top)
    size = {f: .317 * G * X[f]**.5 for f in X}

    def big(F, singlet=False):
        return max((float(np.prod([size[f] for f in m])) for ms in T.coupled(F, 0, singlet).values() for m in ms), default=0.)
    out = {}
    q = lambda k, o: S.fields(k, o)                                    # noqa: E731
    for nm, A, B in (("mu", q("Hu", 0), q("Hd", 0)), ("odd doublets", q("Hu", 1), q("Hd", 1)), ("d", q("d", 0), q("~d", 0)), ("1/6", S.s.comp(("3", 1, 1), (1, 0), 0), S.s.comp(("3b", 1, -1), (-1, 0), 0))):
        out[nm] = {"rows": A, "columns": B, "least order": [[T.least((a, b)) for b in B] for a in A], "size": [[float(f"{big((a, b)):.1g}") for b in B] for a in A]}
    for nm, A, B, H in (("up", "Q", "u", "Hu"), ("down", "Qd", "d", "Hd"), ("lepton", "L", "e", "Hd")):
        out[nm] = {str(h): [[T.least((a, b, h)) for b in q(B, 1)] for a in q(A, 1)] for h in q(H, 0)}
    out["Q L d"] = {str(f): float(f"{big(f, True):.2g}") for f in itertools.product(q("Q", 1), q("L", 1), q("d", 0)) if T.least(f, True)}
    out["Q Q ~d"] = {str(f): T.least(f, True) for f in itertools.product(q("Q", 1), q("Q", 1), q("~d", 0)) if f[0] <= f[1] and T.least(f, True) is not None}
    s = S.s
    for nm, a, b in (("(1,2)_0", ("1", 2, 0), ("1", 2, 0)), ("charge 1/2", ("1", 1, 3), ("1", 1, -3))):
        A, B = s.comp(a, (0, 0), 1 if a[1] == 2 else 0), s.comp(b, (0, 0), -1 if a[1] == 2 else 0)
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import maximum_bipartite_matching as match
        L = np.array([[(T.least((x, y)) or 99) if S.odd[x] == S.odd[y] else 99 for y in B] for x in A])
        out[nm] = {n: int((match(csr_matrix(L <= n)) >= 0).sum()) for n in range(1, top + 1)} | {"of": len(A)}
    return out


if __name__ == "__main__":
    C, res = json.load(open(sys.argv[1])), {}
    for i in [int(x) for x in sys.argv[3:]] or range(len(C)):
        S = Setting("M33", C[i][0])
        E = S.neutral(keep={"none": np.zeros((1, S.w))})
        T0 = Terms(S, S.fields("N"), 3)
        W3 = [m for m in T0.coupled((), lo=3)[3] if not any(S.odd[f] for f in m)]
        r = search(S, E, W3, Terms(S, E, 3))
        print("class", i, "Hd", S.fields("Hd", 0), r, flush=True)
        if "least number heavy" in r:
            r["table"] = table(S, r["X"])
            for k, v in r["table"].items():
                print("   ", k, v, flush=True)
        res[i] = r
        json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))

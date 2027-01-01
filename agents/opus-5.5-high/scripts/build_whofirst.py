# ruff: noqa: E501, E731, E741, N803, N806
"""build-whofirst: which fields a string without superpartners turns on first, all fields included (report build-whofirst.md)

table K:NUM ...  : steepest group of ordinary fields with total charge zero, D = F = 0, that gives at least one fifth to each kind of field; division scalars apart
"""
import collections
import pickle
import sys

import numpy as np
from build_eleven import anyfull, labels, moved
from scipy.optimize import linprog

C = collections.Counter
U = 1 / (48 * np.pi**2)


def kinds(V, Q):
    """kind of every ordinary field by its whole multiplet, and mask of the components without our charges"""
    from scipy.sparse.csgraph import connected_components
    _, comp = connected_components(Q.root)
    c = comp[Q.conj[V.F]]
    from build_choose import strong
    st = strong(V.s)
    out = {}
    for k in set(c):
        v = np.flatnonzero(c == k)
        out[k] = kind(V.S[v], V.hid[v].any())
    del st
    return np.array([out[k] for k in c]), c


def kind(S, hid):
    col, weak, right = S[:, :2].any(), S[:, 3].any(), S[:, 2].any()
    six = col and not (S == 0).all(1).any()
    if hid:
        return "hidden eight, weak" if weak else "hidden eight, charged" if right else "hidden"
    if col:
        return "(4,2,1)" if weak else "sextet" if six and len({tuple(x) for x in S[:, :2].tolist()}) == 6 else "(4,1,2)"
    return "Higgs" if weak else "electric" if right else "neutral"


def steepest(V, bad, mu, allow, need=None, share=.2, most=300):
    """least mean mass^2 with charges zero, no two fields of bad together, at least SHARE in NEED"""
    best, todo, seen = None, [np.flatnonzero(allow)], 0
    while todo and seen < most:
        a = todo.pop()
        seen += 1
        kw = {}
        if need is not None:
            kw = dict(A_ub=-need[a][None].astype(float), b_ub=[-share])
        if not len(a):
            continue
        r = linprog(mu[a], A_eq=np.vstack([V.P[a].T, np.ones(len(a))]), b_eq=np.r_[np.zeros(33), 1], method="highs", **kw)
        if r.x is None or (best is not None and r.fun >= best[0] - 1e-7):
            continue
        on = a[r.x > 1e-9]
        b = np.argwhere(bad[np.ix_(on, on)])
        if not len(b):
            best = r.fun, on, r.x[r.x > 1e-9]
            continue
        i, j = on[b[0]]
        todo += [a[a != j], a[a != i]]
    return best, bool(todo)


def left(V, lab, on, u):
    f = np.zeros(len(V.F), complex)
    f[on] = np.sqrt(u)
    out = {}
    for nm, (y, x) in lab.items():
        if nm.startswith("A7"):
            continue
        T = moved(V, f, y, np.linalg.qr(x.T)[0].T)
        out[nm] = len(T) - int((np.linalg.svd(T, compute_uv=False) > 1e-4).sum()), 2 * len(y) + len(x)
    return out


def table(*names):
    for name in names:
        V, Q, m, exact = anyfull(*name.split(":"))
        k, _ = kinds(V, Q)
        lab, n = labels(V), len(V.F)
        g = Q.conj[V.F]
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        print("STRING", name, "masses", "exact" if exact else "by the rule", "| ordinary", n, dict(C(k.tolist())))
        ok = np.ones(n, bool)
        zero = V.neutral & (k == "(4,1,2)")
        rows = [("neutral only", k == "neutral", None), ("breaker (neutral part) with neutral", (k == "neutral") | zero, zero), ("(4,1,2), any part", ok, k == "(4,1,2)"), ("sextet", ok, k == "sextet"), ("(4,2,1)", ok, k == "(4,2,1)"), ("Higgs", ok, k == "Higgs"), ("electric", ok, k == "electric"), ("half charge", ok, np.char.startswith(k.astype(str), "hidden eight")), ("hidden", ok, k == "hidden"), ("ANYTHING", ok, None)]
        for nm, al, need in rows:
            if need is not None and not need.any():
                continue
            b, cut = steepest(V, bad, V.mu, al, need)
            if b is None:
                print(f"   {nm:36s} none", "(search cut)" if cut else "")
                continue
            lf = left(V, lab, b[1], b[2])
            print(f"   {nm:36s} {b[0]:+.4f}", "(search cut)" if cut else "", "| fields", len(b[1]), dict(C(k[b[1]].tolist())), "| sum of masses^2", round(float(V.mu[b[1]].sum()), 3), "| forces broken", {a: f"{x}/{y}" for a, (x, y) in lf.items() if x < y})
        z = np.flatnonzero(Q.hand == 0)
        from scipy.sparse.csgraph import connected_components
        _, comp = connected_components(Q.root)
        from build_choose import strong
        st, seen = strong(V.s), C()
        for c in {comp[i] for i in z}:
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            S = np.round(2 * Q.p[v] @ np.array(V.p.S).T).astype(int)
            seen[kind(S, np.abs(Q.p[v] @ st.T).max() > 1e-6), round(float(m[v[0]]), 4)] += 1
        print("   DIVISION multiplets:", sorted(seen.items(), key=lambda x: x[0][1]), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

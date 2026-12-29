# ruff: noqa: E501, E741
r"""Clean vacua: F = 0 term by term and D = 0, chosen to give mass to as many extra pairs as possible with exact three-field couplings  (task sixth-susy, step 3)

Unknowns: which component fields (p, k, h) of the even neutral fields are on (s_i), their sizes X_i > 0, and a matching m_xy of extra charged fields through couplings x y s_i.
Conditions: every three-field term of neutral fields has at least two fields off (then every F_i vanishes at this order without any cancellation);  sum X_i p_i = 0 or along - A;  no two fields on that differ by a root with the same right side (all hidden D terms vanish).
Higher orders are looked at afterwards with the exact right-moving rule (sixth_susy_orders.py).   Mixed-integer programme, no draws.
"""
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix
from sixth_susy_orders import REACH, ints
from sixth_susy_parity import species


def mirrors(M):
    """[(name, 6Y, fields, mirror fields)] with components chosen so that a mass is x + y = neutral."""
    P = M.P
    y6, a, b = np.round(6 * P @ M.Y, 2) + 0., np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    out = []
    for nm, y, I, _ in species(M):
        x = (-1, 0) if nm in ("(3,2)", "(3,1)") else (0, 0)
        z = -1 if nm in ("(3,2)", "(1,2)") else 0
        out.append((nm, y, I, np.flatnonzero((np.abs(y6 + y) < .02) & (a == x).all(1) & (b == z))))
    z0 = np.flatnonzero((a == 0).all(1) & (b == 1) & (np.abs(y6) < .02))
    if len(z0):
        out.append(("(1,2)", 0., z0, np.flatnonzero((a == 0).all(1) & (b == -1) & (np.abs(y6) < .02))))
    return out


def neutral(M, odd, confined=()):
    N = M.at["N"][~odd[M.at["N"]]]
    for z in confined:
        s = M.al[int(z.split(":")[1])][1]
        N = N[np.abs(M.P[N] @ s.T).max(1, initial=0) < 1e-6]
    return N


def pairs_of(M, odd, I, J, N):
    """{(x, y): [(a, b)]}: allowed masses x y a b with two neutral values."""
    w = M.P.shape[1]
    X = ints(M.X)
    at = {}
    for i in range(len(N)):
        for j in range(i, len(N)):
            v = X[N[i]] + X[N[j]]
            at.setdefault(tuple(v[:w].tolist()), []).append((i, j, v))
    out = {}
    for x in I:
        for y in J:
            if odd[x] != odd[y]:
                continue
            u = X[x] + X[y]
            for i, j, v in at.get(tuple((-u[:w]).tolist()), []):
                if REACH.ok((u + v)[w:w + 8], (u + v)[w + 8:]):
                    out.setdefault((int(x), int(y)), []).append((i, j))
    return out


def problem(M, odd, confined=(), want=None, spare=1, time=60., weight=None, force=(), off=(), least=1e-3, cuts=(), terms=(), deep=False, zero=(), scale=1e-2):
    """Best clean vacuum.  cuts: sets of fields that must not all be on (terms of higher order found before);  terms: allowed products of neutral fields (sixth_susy_orders.terms);  deep: masses with two neutral values count too;  zero: charged fields that must keep no mass term at all at these orders;  want: {(name, 6Y): required number of massive pairs}; spare: Higgs pairs left out of the count;  scale = 1: with an anomalous U(1), sizes X <= 1 in true units (4 pi^2 alpha' |v|^2);  weight: {(name, 6Y) or (name, 6Y, odd): value of one massive pair}.  Returns dict or None."""
    N = neutral(M, odd, confined)
    n = len(N)
    pos = {int(f): i for i, f in enumerate(N)}
    cub = M.cubic(N, N, N)
    trip = sorted({tuple(sorted(t)) for t in cub})
    rows, lo, hi = [], [], []

    def add(d, a, b):
        rows.append(d)
        lo.append(a)
        hi.append(b)
    aux = {}
    m = []                                                              # (species, x, y, [neutral positions])
    S = []
    for q, (nm, y, I, J) in enumerate(mirrors(M)):
        T = {}
        for i, j, l in M.cubic(I, J, N):
            if odd[I[i]] == odd[J[j]]:
                T.setdefault((int(I[i]), int(J[j])), []).append(l)
        k = sum(min((odd[I] == o).sum(), (odd[J] == o).sum()) for o in (True, False))
        S.append((nm, y, int(k)))
        for (x, z), t in pairs_of(M, odd, I, J, N).items() if deep else ():
            for a, b in t:
                aux.setdefault((min(a, b), max(a, b)), len(aux))
                T.setdefault((x, z), []).append((min(a, b), max(a, b)))
        for (x, z), ls in T.items():
            if x in zero or z in zero:
                for l in ls:
                    t = set(l) if isinstance(l, tuple) else {l}
                    add({i: 1 for i in t}, 0, len(t) - 1)
            else:
                m.append((q, x, z, ls))
    na = 2 * n + len(m)
    nv = na + len(aux) + 1                                            # s, X, m, lambda
    for t in trip:
        add({i: 1 for i in t}, 0, 1)
    for t in terms:                                                    # products of more fields, positions in N: every F vanishes term by term
        d = {}
        for i in t:
            d[i] = d.get(i, 0) + 1
        add(d, 0, len(t) - 2)
    for t in cuts:
        add({pos[int(i)]: 1 for i in set(t)}, 0, len(set(t)) - 1)
    keyr = {}
    for i, f in enumerate(N):
        keyr.setdefault(tuple(np.round(72 * np.r_[M.k[f], M.h[f]]).astype(int).tolist()), []).append(i)
    R = {tuple(np.round(72 * g).astype(int).tolist()) for g in M.g}
    for v in keyr.values():
        for a in range(len(v)):
            for b in range(a):
                if tuple(np.round(72 * (M.P[N[v[a]]] - M.P[N[v[b]]])).astype(int).tolist()) in R:
                    add({v[a]: 1, v[b]: 1}, 0, 1)
    for i in range(n):
        add({n + i: 1, i: -1}, -np.inf, 0)
        add({n + i: 1, i: -least}, 0, np.inf)
    A = M.P.sum(0)
    free = np.abs(A).max() < 1e-6
    B = M.P[N]
    u, sv, vt = np.linalg.svd(np.vstack([B, A]), full_matrices=False)
    from relations16_forced import Torus
    T = Torus(B, A)
    q, b = T.q, T.side(-A / 12)
    for c in range(q.shape[1]):
        add({**{n + i: q[i, c] for i in range(n) if abs(q[i, c]) > 1e-9}, nv - 1: -b[c]}, 0, 0)
    for (a, b), e in aux.items():
        add({na + e: 1, a: -1}, -np.inf, 0)
        add({na + e: 1, b: -1}, -np.inf, 0)
    use = {}
    for e, (sp, x, y, ls) in enumerate(m):
        add({2 * n + e: 1, **{(na + aux[l] if isinstance(l, tuple) else l): -1 for l in ls}}, -np.inf, 0)
        use.setdefault((sp, 0, x), []).append(e)
        use.setdefault((sp, 1, y), []).append(e)
    for v in use.values():
        add({2 * n + e: 1 for e in v}, 0, 1)
    for s, (nm, y, k) in enumerate(S):
        cap = k - spare if (nm, y) == ("(1,2)", 3.) else k
        d = {2 * n + e: 1 for e, z in enumerate(m) if z[0] == s}
        need = (want or {}).get((nm, y), 0)
        if d:
            add(d, min(need, cap), cap)
        elif need:
            return None
    M_ = lil_matrix((len(rows), nv))
    for r, d in enumerate(rows):
        for c, z in d.items():
            M_[r, c] = z
    lb, ub = np.zeros(nv), np.ones(nv)
    lb[-1], ub[-1] = (0, 0) if free else (scale, 1)
    for f in force:
        lb[pos[int(f)]] = 1
    for f in off:
        ub[pos[int(f)]] = 0
    c = np.zeros(nv)
    for e, z in enumerate(m):
        w = weight or {}
        c[2 * n + e] = -w.get((S[z[0]][0], S[z[0]][1], bool(odd[z[1]])), w.get((S[z[0]][0], S[z[0]][1]), 1.))
    c[:n] = 1e-3
    integ = np.r_[np.ones(n), np.zeros(n + len(m) + len(aux) + 1)]
    r = milp(c, constraints=LinearConstraint(M_.tocsr(), lo, hi), integrality=integ, bounds=Bounds(lb, ub), options={"time_limit": time, "mip_rel_gap": 1e-3})
    if r.x is None:
        return None
    on = [int(N[i]) for i in range(n) if r.x[i] > .5]
    got = [(z, r.x[2 * n + e]) for e, z in enumerate(m)]
    out = {"even": {f"{S[q][0]} {S[q][1]:g}": round(sum(float(v) for z, v in got if z[0] == q and not odd[z[1]]), 1) for q in range(len(S))}, "on": on, "X": [float(r.x[n + i]) for i in range(n) if r.x[i] > .5], "status": int(r.status), "neutral": n, "terms": len(trip), "pairs": {}}
    s = set(on)
    for q, (nm, y, k) in enumerate(S):
        got = sum(r.x[2 * n + e] for e, z in enumerate(m) if z[0] == q)
        out["pairs"][f"{nm} {y:g}"] = (k, round(float(got), 2))
    assert all(sum(int(N[i]) in s for i in t) <= 1 for t in trip)
    return out

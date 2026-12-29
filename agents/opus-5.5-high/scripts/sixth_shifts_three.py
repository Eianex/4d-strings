# ruff: noqa: E501, E741
r"""Order 3: M30 or M31 divided by one shift of order 3 that keeps their colour and weak group  (task sixth-shifts, step 1 and 2)

list    all classes of (delta, torsion k) up to the reflections that fix V, the nine glue translations and (delta, k) -> (-delta, -k)
filter  net number of (3, 2) by itself (fast: colour and weak weights are fixed in their components), then the full study of sixth_shifts_scan.py
Run: python FILE S1_OR_S3 OUT.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import comp, lattice
from sixth_shifts_engine import RIGHT, TOL, Shifted, near, orbits, stabiliser
from sixth_shifts_scan import BASE, L, SModel, study


def table(t, i, keep):
    """Representatives of all orbits (classes 0, 1, 2 together) and the maps orbit -> orbit for x -> x + 3 w_g and x -> -x."""
    import itertools

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from sixth_shifts_engine import code
    s = comp(t)[1]
    W = [np.zeros(s.shape[1])] + [(lambda y: y[(y * y).sum(1).argmin()])(lattice(t, g)) for g in (1, 2)]
    base = np.array(list(itertools.product(range(3), repeat=len(s)))) @ s
    X, G = np.vstack([base + w for w in W]), np.repeat([0, 1, 2], len(base))
    ok = np.ones(len(X), bool)
    for r in keep:
        q = X @ np.array(r) / 3
        ok &= np.abs(q - np.round(q)) < 1e-6
    X, G = X[ok], G[ok]
    B = 9 ** np.arange(len(s))
    key = code(t, X, 3) @ B
    o = np.argsort(key)

    def find(Y):
        k = code(t, Y, 3) @ B
        j = o[np.minimum(np.searchsorted(key[o], k), len(o) - 1)]
        return np.where(key[j] == k, j, -1)
    I, J = [np.arange(len(X))], [np.arange(len(X))]
    for a in stabiliser(t, i):
        m = find(X - np.outer(X @ a, a))
        I.append(np.flatnonzero(m >= 0))
        J.append(m[m >= 0])
    I, J = np.concatenate(I), np.concatenate(J)
    n, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(X), len(X))), directed=False)
    first = np.array([np.flatnonzero(lab == l)[0] for l in range(n)])
    R = X[first]
    mp = np.array([[lab[find(e * R + 3 * w)] for w in W] for e in (1, -1)])          # sign, class of the translation, orbit
    return R, G[first], np.bincount(lab), mp


def classes(V, keep):
    """[l], [size]: one representative of every class of order 3 shifts."""
    T = []
    for c, (t, i) in enumerate(zip(L.types, V, strict=True)):
        a, b = L.off[c], L.off[c + 1]
        T.append((*table(t, i, [r[a:b] for r in keep if np.abs(r[a:b]).max() > 1e-6]), comp(t)[4][i][1]))
    out, size = [], []
    n = [len(t[0]) for t in T]
    B = np.cumprod([1, *n[:-1]]).astype(np.int64)
    for w in sorted(L.words):
        Z = [np.flatnonzero(t[1] == g) for t, g in zip(T, w, strict=True)]
        a = np.stack(np.meshgrid(*Z, indexing="ij"), -1).reshape(-1, 5)
        nn = sum((T[c][0][a[:, c]]**2).sum(1) for c in range(5)) / 3
        s = sum(T[c][0][a[:, c]] @ T[c][4] for c in range(5)) * 2
        a = a[(np.abs(nn / 2 - np.round(nn / 2)) < 1e-5) & (np.abs(s - np.round(s)) < 1e-5)]
        key = a @ B
        best = key.copy()
        for e in range(2):
            for g in sorted(L.words):
                k = sum(T[c][3][e][g[c]][a[:, c]] * B[c] for c in range(5))
                best = np.minimum(best, k)
        a = a[best == key]
        out.append(np.hstack([T[c][0][a[:, c]] for c in range(5)]))
        size.append(np.prod([T[c][2][a[:, c]] for c in range(5)], axis=0))
    return np.vstack(out), np.concatenate(size)


def quarks(S, c, w):
    """[(a, 1 or -1, p)] of all (3, 2) and mirrors: highest weights (1, 0; 1) and (0, 1; 1).  The colour and weak roots each live in one component."""
    out, n = [], 0
    comp_c = [i for i in range(5) if np.abs(c[:, L.off[i]:L.off[i + 1]]).max() > 1e-6]
    comp_w = [i for i in range(5) if np.abs(w[:, L.off[i]:L.off[i + 1]]).max() > 1e-6]
    assert len(comp_c) == len(comp_w) == 1
    first = [*dict.fromkeys(comp_c + comp_w)]
    order = first + [i for i in range(5) if i not in first]
    for a in range(6):
        rows = {}
        for j, _k, r, b, e, ph in RIGHT[a]:
            if abs(e) < TOL and not b and r[0] > 0:
                if a == 0 and (r[1:] + .5).sum() > 2.9:
                    continue
                rows.setdefault(j, Counter())[round(36 * ph) % 36 / 36] += 1
        for x, sg in (((1, 0), 1), ((0, 1), -1)):
            for wd, j in L.star:
                for b in range(S.n) if j in rows else ():
                    s = a * S.v + b * S.d
                    P, N = np.zeros((1, 0)), np.zeros(1)
                    for i in order:
                        y, q = near(L.types[i], wd[i], tuple(np.round(216 * s[L.off[i]:L.off[i + 1]]).astype(int).tolist()))
                        ok = np.ones(len(y), bool)
                        if i in comp_c:
                            ok &= (np.round(y @ c[:, L.off[i]:L.off[i + 1]].T) == x).all(1)
                        if i in comp_w:
                            ok &= np.round(y @ w[0, L.off[i]:L.off[i + 1]]) == 1
                        y, q = y[ok], q[ok]
                        u, v = np.nonzero(N[:, None] + q[None] < 2 + 1e-6)
                        P, N = np.hstack([P[u], y[v]]), N[u] + q[v]
                        if not len(P):
                            break
                    P = P[np.abs(N - 2) < 1e-6]
                    if not len(P):
                        continue
                    f = [np.empty(0)] * 5
                    at = np.cumsum([0, *[L.off[i + 1] - L.off[i] for i in order]])
                    for m, i in enumerate(order):
                        f[i] = P[:, at[m]:at[m + 1]]
                    P = np.hstack(f)
                    q = P @ S.d - a * (S.v @ S.d)
                    P = P[np.abs(q - np.round(q)) < 1e-5]
                    pv = P @ S.v
                    for ph, m in rows[j].items():
                        t = pv + ph - a * S.V2 / 2
                        z = int((np.abs(t - np.round(t)) < 1e-5).sum()) * m
                        n += sg * z
                        if z:
                            out.append((a, b, sg, z))
    return n, out


def heavy(M, sign=None):
    """Exact three-field couplings of the string itself: [(Q, u, H)], [(Q, d, L)], [(e, L, L')] as chirals."""
    a = M.at
    out = {}
    for n, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("e", "L-", "L+")}.items():
        out[n] = [(int(a[A][i]), int(a[B][j]), int(a[H][l])) for i, j, l in M.cubic(a[A], a[B], a[H])]
    return out


if __name__ == "__main__":
    lab, path = sys.argv[1:3]
    d, t0, c, rows = BASE[lab], time.time(), Counter(), []
    M = SModel(Shifted(L, d["V"]), d["c"], d["w"], d["Y"])
    K = np.vstack([M.c, M.w])
    X, size = classes(d["V"], K)
    print("classes", len(X), "elements", int(size.sum()), round(time.time() - t0), "s", flush=True)
    for m, l in enumerate(X):
        if m % 1000 == 0:
            print(m, len(X), dict(c), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(path, "w"))
        q = l / 3
        if not np.abs(q).max() > 1e-6:
            continue
        for k in range(3):
            try:
                S = Shifted(L, d["V"], q, 3, k)
            except ValueError:                                         # delta in L
                break
            c["strings"] += 1
            n, _ = quarks(S, M.c, M.w)
            if abs(n) != 3:
                continue
            c["net three Q"] += 1
            rows.append({"l": np.round(l, 6).tolist(), "n": 3, "k": k})
    json.dump({"count": dict(c), "rows": rows}, open(path, "w"))
    print("end", dict(c), round(time.time() - t0), "s", orbits.__name__, study.__name__)

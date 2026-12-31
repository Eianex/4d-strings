# ruff: noqa: E501, E741
"""build-onlyus, second method: the equations D = 0 and F = 0 choose the values, cancellations included  (report build-onlyus.md)

check LIST N...  : gauge invariance of the couplings of three and six fields, and what one string holds
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_light.py <command>
"""

import collections
import hashlib
import itertools
import os
import sys
import time

import numpy as np
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here
from build_onlyus import LAM, Str


class Group:
    """every root of the string on the exact states: E_r with the signs of the lattice, and couplings of any number of fields that respect all of them"""

    def __init__(g, S):
        r, g.S, m = S.s.s.roots, S, S.m
        g.roots = r
        h = r @ np.random.default_rng(4).normal(size=22)
        pos = r[h > 0]
        key = {tuple(np.round(x, 3) + 0.) for x in pos}
        g.simple = np.array([x for x in pos if not any(tuple(np.round(x - y, 3) + 0.) in key for y in pos)])
        A = np.round(g.simple @ g.simple.T).astype(int)
        g.eps = np.triu(A, 1) + np.eye(len(A), dtype=int)
        g.dual = np.linalg.solve(g.simple @ g.simple.T, g.simple)                 # coordinates in the simple roots
        g.P = S.X @ np.linalg.pinv(g.simple) @ g.simple
        rest = np.round(S.X - g.P, 3) + 0.
        g.of, base, g.ix = np.zeros(len(S.X), int), {}, {}
        for a in range(len(S.X)):
            k = m.D[a].tobytes(), m.N[a].tobytes(), rest[a].tobytes()
            for b in base.setdefault(k, []):                                      # the same multiplet: the difference is a sum of roots
                z = g.dual @ (g.P[a] - g.P[b])
                if abs(z - np.round(z)).max() < 1e-4:
                    g.of[a] = b
                    break
            else:
                base[k].append(a)
                g.of[a] = a
            g.ix[g.of[a], tuple(np.round(g.P[a], 3) + 0.)] = a
        g.w0 = g.P[g.of]
        g.y = np.round((g.P - g.w0) @ g.dual.T).astype(int)
        g.name = [hashlib.sha1(repr((m.D[b].tolist(), m.N[b].tolist(), rest[b].tolist())).encode()).digest() for b in range(len(S.X))]
        g.R = [g.act(x) for x in r]

    def act(g, r):
        """E_r: [(state, new state, sign)]"""
        x, out = np.round(g.dual @ r).astype(int), []
        for a in range(len(g.of)):
            b = g.ix.get((g.of[a], tuple(np.round(g.P[a] + r, 3) + 0.)))
            if b is not None:
                out.append((a, b, 1 - 2 * (int(x @ g.eps @ g.y[a]) % 2)))
        return out

    def strength(g, M, seed=0):
        """couplings of the products M (rows of states with total charge zero): the product of vertex operators of the lattice at points of the sphere fixed by the multiplets, symmetrised.  It respects every root"""
        M = np.asarray(M)
        o = np.argsort(g.of[M] * 10000 + M, 1, kind="stable")
        M = np.take_along_axis(M, o, 1)
        F, n = g.of[M], M.shape[1]
        out = np.zeros(len(M), complex)
        U, inv = np.unique(F, axis=0, return_inverse=True)
        inv = inv.ravel()
        order = np.argsort(inv, kind="stable")
        cut = np.searchsorted(inv[order], np.arange(len(U) + 1))
        for u, f in enumerate(U):
            rows = order[cut[u]:cut[u + 1]]
            h = np.random.default_rng([seed, *hashlib.sha1(b"".join(sorted(g.name[b] for b in f))).digest()[:8]])
            z = np.arange(n) * 1. if n == 3 else np.exp(2j * np.pi * (h.permutation(n) + h.uniform(-.2, .2, n)) / n) * (1 if n > 4 else .7)
            blocks = [list(v) for _, v in itertools.groupby(range(n), key=lambda i, f=f: f[i])]
            perms = [sum(p, ()) for p in itertools.product(*(itertools.permutations(b) for b in blocks))]
            t = np.zeros(len(rows), complex)
            for p in perms:
                Q = M[rows][:, list(p)]
                a = np.ones(len(rows), complex)
                for i, j in itertools.combinations(range(n), 2):
                    x, y = Q[:, i], Q[:, j]
                    e = np.round((g.P[x] * g.P[y]).sum(1) - g.w0[f[i]] @ g.w0[f[j]]).astype(int)
                    s = ((g.y[x] @ g.eps) * g.y[y]).sum(1) + np.round((g.P[y] - g.w0[f[j]]) @ g.w0[f[i]]).astype(int)
                    a *= (z[i] - z[j]) ** e.astype(float) * (1 - 2 * (s % 2))
                t += a
            t /= len(perms)
            t[abs(t) < 1e-9] = 0
            if n == 3:
                t[t != 0] /= abs(t[t != 0])
            out[rows] = t * (1 if n == 3 else 2**.5 * LAM ** (n - 3)) * h.choice([-1, 1]) * (1 if n == 3 else 1.4 ** h.uniform(-1, 1))
        return out


KEEP = {}


def products(S, pool, n, fixed=()):
    """all products of n states of the pool (repetition allowed) that close an exact term together with the states `fixed`"""
    pool, f = np.asarray(pool), list(fixed)
    D, N, h = S.m.D.reshape(len(S.fa), 9), np.repeat(S.m.N, 3, 1), S.h
    k = n // 2
    key = pool.tobytes(), n
    if key not in KEEP:
        L, R = (np.array(list(itertools.combinations_with_replacement(range(len(pool)), q)), np.int32) if q else np.zeros((1, 0), np.int32) for q in (k, n - k))
        HR = h[pool[R]].sum(1)
        o = np.argsort(HR, kind="stable")
        KEEP[key] = L, R[o], h[pool[L]].sum(1), HR[o]
    L, R, w, HR = KEEP[key]
    w = -h[f].sum() - w
    lo, hi = np.searchsorted(HR, w, "left"), np.searchsorted(HR, w, "right")
    q = np.nonzero(hi > lo)[0]
    out = []
    for part in np.array_split(q, max(1, int((hi - lo)[q].sum() // 3_000_000) + 1)):
        cnt = (hi - lo)[part]
        if not len(part):
            continue
        x, y = L[np.repeat(part, cnt)], R[np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo[part], cnt)]
        if k:
            z = x[:, -1] <= y[:, 0]
            x, y = x[z], y[z]
        c = pool[np.c_[x, y]] if k else pool[y]
        v = D[f].sum(0) + D[c].sum(1) - 1 + N[f].sum(0) + N[c].sum(1)
        out.append(c[((v % 3 == 0) & (v >= 0)).all(1)])
    return np.concatenate(out) if out else np.zeros((0, n), int)


def ward(g, M, seed=0, tries=40):
    """largest failure of sum over fields of E_r on the couplings M -> strength, over random targets"""
    rng, bad, seen = np.random.default_rng(1), 0., 0
    for _ in range(tries):
        x = M[rng.integers(len(M))]
        q = rng.integers(len(g.roots))
        r = [t for t in g.R[q] if t[1] in x]                                      # E_r a = x_i: the product with a in place of x_i has charge -r
        if not r:
            continue
        a, b, _ = r[rng.integers(len(r))]
        base = list(x)
        base[base.index(b)] = a
        up = {t[0]: (t[1], t[2]) for t in g.R[q]}
        rows, sg = [], []
        for i in range(len(base)):
            if base[i] in up:
                rows.append([*base[:i], up[base[i]][0], *base[i + 1:]])
                sg.append(up[base[i]][1])
        c = g.strength(np.array(rows), seed)
        bad, seen = max(bad, abs((np.array(sg) * c).sum()) / max(abs(c).max(), 1e-9)), seen + 1
    return bad, seen



def even(S):
    """proton parity asked with PAR=number: 1 for the odd fields; without PAR none"""
    h = os.environ.get("PAR")
    return next(p for q, p in S.good() if q == int(h)) if h else None


UNIT = 2 * 4 * np.pi / 25 / (192 * np.pi**2)                                      # |S|^2 in M_P^2 per unit of x (x.P = - trace), 1/alpha = 25


class Sys:
    """D = 0 in all directions and F = 0 with three, four and (on request) six fields, for every allowed neutral state at once; colour and weak force whole by construction"""

    def __init__(s, S, g, par=None, seed=0):
        s.S, s.g, s.seed = S, g, seed
        E = S.neu if par is None else S.neu[par[S.fa[S.neu]] == 0]
        s.E, k = E, len(E)
        pos = {int(a): i for i, a in enumerate(E)}
        rw = np.round(g.roots @ S.s.D.T).astype(int)
        A = [np.zeros((1, k))]
        for w in ((0, 0, 2, 0), (2, -1, 0, 0), (-1, 2, 0, 0)):                    # our simple roots are the sums over the copies of the string; the rest follow from them
            for sg in (1,):
                q = np.nonzero((rw == sg * np.array(w)).all(1))[0]
                m = np.zeros((len(g.of), k))
                for r in q:
                    for a, b, e in g.R[r]:
                        if a in pos:
                            m[b, pos[a]] += e
                A.append(m[np.any(m != 0, 1)])
        s.ours = [int((rw == np.array(w)).all(1).sum()) for w in ((2, -1, 0, 0), (1, 1, 0, 0), (0, 0, 2, 0))]
        A = np.vstack(A)
        w, V = np.linalg.svd(A)[1:]
        N = V[int((w > 1e-9).sum()):]                                             # states that our forces do not see
        s.B, _ = np.linalg.qr(N.T)
        # a sparse basis: rows of the projector
        from scipy.linalg import qr
        _, _, p = qr(s.B @ s.B.T, pivoting=True)
        s.B = np.linalg.qr((s.B @ s.B.T)[:, np.sort(p[:N.shape[0]])])[0]
        s.B0, s.n = s.B, s.B.shape[1]
        s.pos = pos
        s.H = np.round(rw @ np.eye(4), 0)
        s.P, s.d = S.X[E], S.s.s.m @ S.s.s.X
        s.T = [np.array([[*r] for r in g.R[q] if False]) for q in ()]
        R = []
        for q in range(len(g.roots)):
            if not rw[q].any() and g.roots[q] @ np.random.default_rng(4).normal(size=22) > 0:
                L = [(pos[a], pos[b], e) for a, b, e in g.R[q] if a in pos and b in pos]
                if L:
                    R += [(len(set(x[0] for x in R)), *z) for z in L]
        # broken generators with our charges have no term: the values are neutral
        s.R = np.array(R)
        s.join, s.ask = {}, []                                                    # states that fuse the two colours, the two weak forces, by multiplet
        for k, w in WT.items():
            J = collections.defaultdict(set)
            for q in np.nonzero((rw == np.array(w)).all(1))[0]:
                for a, _, _ in g.R[q]:
                    if a in pos:
                        J[int(g.of[a])] |= {pos[int(x)] for x in E[g.of[E] == g.of[a]]}
            s.join[k] = [np.array(sorted(x)) for x in J.values()]
        s.terms = {}
        for n in (3, 4, 6):
            s.add(products(S, E, n))

    def add(s, M):
        """put the products M in W"""
        if not len(M):
            return
        n = M.shape[1]
        c = s.g.strength(M, s.seed)
        M = np.sort(np.searchsorted(s.E, M), 1)
        f = np.ones(len(M))                                                       # repeated states
        for i in range(1, n):
            f *= np.array([(r[:i] == r[i]).sum() + 1 for r in M]) if n > 3 or (M[:, i] == M[:, i - 1]).any() else 1
        s.terms[n] = M, c / f

    def W(s, p, jac=True):
        """F of each state and its derivatives"""
        k = len(s.E)
        F, J = np.zeros(k, complex), np.zeros(k * k, complex)

        def put(at, x, n):
            return np.bincount(at, x.real, n) + 1j * np.bincount(at, x.imag, n)
        for n, (M, c) in s.terms.items():
            if n > s.most:
                continue
            q = (abs(p) > 1e-9)[M].sum(1) >= n - 2                                # the others are zero with both derivatives
            M, c = M[q], c[q]
            V = p[M]
            for i in range(n):
                F += put(M[:, i], c * np.delete(V, i, 1).prod(1), k)
                for j in range(i) if jac else ():
                    x = c * np.delete(V, (i, j), 1).prod(1)
                    J += put(M[:, i] * k + M[:, j], x, k * k) + put(M[:, j] * k + M[:, i], x, k * k)
        return F, J.reshape(k, k)

    def f(s, y, jac=True):
        """equations and derivatives for the real unknowns y = (Re, Im) of the states that our forces do not see"""
        n, B = s.n, s.B
        p = B @ (y[:n] + 1j * y[n:])
        F, J = s.W(p, jac)
        a = abs(p) ** 2 @ s.P / UNIT + s.d
        z = np.zeros(int(s.R[:, 0].max()) + 1 if len(s.R) else 0, complex)
        if len(s.R):
            r, i, j, e = s.R.T
            np.add.at(z, r, e * p[j].conj() * p[i] / UNIT)
        F1 = s.B0.T @ F
        o = np.r_[a * UNIT * 3, F1.real * s.wf, F1.imag * s.wf, z.real * UNIT * 3, z.imag * UNIT * 3]
        if not jac:
            return o, None
        J = s.B0.T @ J @ B * s.wf
        Ja = 6 * s.P.T @ np.hstack([p.real[:, None] * B, p.imag[:, None] * B])
        G = np.zeros((len(z), 2 * n), complex)
        if len(z):
            u, v = (e * p[j].conj())[:, None], (e * p[i])[:, None]
            np.add.at(G, r, np.hstack([u * B[i] + v * B[j], 1j * u * B[i] - 1j * v * B[j]]) * 3)
        return o, np.vstack([Ja, np.hstack([J.real, -J.imag]), np.hstack([J.imag, J.real]), G.real, G.imag])

    wf, most, mu = 1., 6, None


def newton(s, y, cap=.2, steps=120, tol=1e-12):
    """damped steps of least length with a soft wall at |value| = cap (M_P)"""
    n, mu = s.n, 1e-3

    def full(y, jac=True):
        o, J = s.f(y, jac)
        q = np.hypot(y[:n], y[n:])
        w = np.maximum(0, q - cap)
        if jac:
            J = np.vstack([J, np.hstack([np.diag(y[:n] / np.maximum(q, 1e-30) * (w > 0)), np.diag(y[n:] / np.maximum(q, 1e-30) * (w > 0))])])
        for q, v in s.ask:                                                        # a multiplet that must be on: length at least v
            z = s.B[q] @ (y[:n] + 1j * y[n:])
            t = np.sqrt((abs(z) ** 2).sum())
            o = np.r_[o, min(0, t - v)]
            if jac:
                d = z.conj() @ s.B[q] / max(t, 1e-9) * (t < v)
                J = np.insert(J, len(o) - 1, np.r_[d.real, -d.imag], 0)
        if s.mu:                                                                  # one Higgs pair without mass: the least singular value and its slope
            c, K = s.mu.rows(y, jac)
            if jac:
                J = np.vstack([J[:len(o)], K, J[len(o):]])
            o = np.r_[o, c]
        return np.r_[o, w], J
    r, J = full(y)
    for _ in range(steps):
        H, b = J.T @ J, J.T @ r
        while mu < 1e8:
            z = y - np.linalg.solve(H + (mu * abs(r).max() + 1e-14) * np.eye(2 * n), b)
            r2, _ = full(z, False)
            if r2 @ r2 < r @ r:
                break
            mu *= 6
        else:
            break
        done = r2 @ r2 > .9999 * (r @ r) and mu > 1
        y, mu = z, max(mu / 6, 1e-9)
        r, J = full(y)
        if abs(r).max() < tol or done:
            break
    return y, float(abs(r).max())


def first(path, i, secs=30, seed=0, cap=.2, start=.08):
    """how the solver behaves on one string: three and four fields"""
    t0 = time.time()
    S = Str(path, int(i))
    g = Group(S)
    s = Sys(S, g, None, int(seed))
    print("string", i, "states", len(s.E), "unseen by our forces", s.n, "copies of colour, weak roots", s.ours, "terms", {n: len(x[0]) for n, x in s.terms.items()}, "D off the diagonal", len(set(s.R[:, 0])), "; seconds", round(time.time() - t0, 1), flush=True)
    rng, t0, k = np.random.default_rng(int(seed)), time.time(), 0
    while time.time() - t0 < float(secs):
        k += 1
        y, e = newton(s, rng.normal(size=2 * s.n) * float(start), float(cap))
        p = s.B @ (y[:s.n] + 1j * y[s.n:])
        on = abs(p) > 1e-5
        print("   start", k, "miss", f"{e:.0e}", "states on", int(on.sum()), "largest", abs(p).max().round(3), "rank", np.linalg.matrix_rank(s.P[on], tol=1e-7), "; seconds", round(time.time() - t0, 1), flush=True)


WT = {"octet": (1, 1, 0, 0), "triplet": (0, 0, 2, 0)}
KINDS = ("Q", "u", "d", "L", "e", "octet", "triplet")


class Masses:
    """all the masses of the particles with our charges, chiral fields and gauge bosons in one matrix"""

    def __init__(m, s, longest=4):
        S, g = s.S, s.g
        m.s, m.b = s, {}
        rw = np.round(g.roots @ S.s.D.T).astype(int)
        for k in KINDS:
            w = np.array(S.K.get(k) or WT[k])
            A, B = (np.nonzero((S.w == x * w).all(1))[0] for x in (1, -1))
            U, D = (np.nonzero((rw == x * w).all(1))[0] for x in (1, -1))
            ia, ib = {int(a): i for i, a in enumerate(A)}, {int(b): i for i, b in enumerate(B)}
            T, G = {}, []
            for n in (1, 2, 4)[:2 if longest < 4 else 3]:
                rows, at = [], []
                for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
                    M = products(S, s.E, n, (a, b))
                    if len(M):
                        rows.append(np.c_[M, np.full(len(M), a), np.full(len(M), b)])
                        at += [(i, j)] * len(M)
                if rows:
                    R = np.concatenate(rows)
                    c = g.strength(R, s.seed)
                    N = np.sort(np.searchsorted(s.E, R[:, :n]), 1)
                    for q in range(1, n):
                        c = c / np.array([(r[:q] == r[q]).sum() + 1 for r in N])
                    T[n] = np.array(at), N, c
            for q, r in enumerate(U):                                             # the gaugino of the root r marries the field that the boson eats
                G += [(ia[b], len(B) + q, s.pos[a], e) for a, b, e in g.R[r] if a in s.pos and b in ia]
            for q, r in enumerate(D):
                G += [(len(A) + q, ib[b], s.pos[a], e) for a, b, e in g.R[r] if a in s.pos and b in ib]
            m.b[k] = A, B, len(U), T, G
        m.net = {k: len(m.b[k][0]) - len(m.b[k][1]) for k in KINDS}

    def matrix(m, k, p):
        A, B, n, T, G = m.b[k]
        M = np.zeros((len(A) + n, len(B) + n), complex)
        for at, N, c in T.values():
            np.add.at(M, (at[:, 0], at[:, 1]), c * p[N].prod(1))
        for i, j, a, e in G:
            M[i, j] += e * p[a].conj()
        return M

    def least(m, p, k, jac=True):
        """M v for the column direction v of least mass, seen from the rows without a partner (one more than the net number of families): values and derivatives in p and in p conjugate"""
        A, B, n, T, G = m.b[k]
        U, e, V = np.linalg.svd(m.matrix(k, p))
        u, v = U[:, len(e) - 1:].conj(), V[-1].conj()
        r, c0 = u.shape[1], np.zeros(u.shape[1])
        c0[0] = e[-1]
        d, f = np.zeros((r, len(p)), complex), np.zeros((r, len(p)), complex)
        for at, N, c in T.values() if jac else ():
            for i in range(N.shape[1]):
                x = c * v[at[:, 1]] * np.delete(p[N], i, 1).prod(1)
                for q in range(r):
                    y = x * u[at[:, 0], q]
                    d[q] += np.bincount(N[:, i], y.real, len(p)) + 1j * np.bincount(N[:, i], y.imag, len(p))
        for i, j, a, s in G if jac else ():
            f[:, a] += s * u[i] * v[j]
        return c0, d, f

    def rows(m, y, jac=True):
        """the equations `one Higgs pair without mass` for the real unknowns"""
        s, n = m.s, m.s.n
        c, d, f = m.least(s.B @ (y[:n] + 1j * y[n:]), "L", jac)
        a, b = d @ s.B, f @ s.B.conj()
        J = np.hstack([a + b, 1j * a - 1j * b])
        return np.r_[c, 0 * c], np.vstack([J.real, J.imag])

    def light(m, p, small=1e-9):
        """{kind: (number of extra pairs without mass, masses in g_st M_P, failure of the invariance)}"""
        out = {}
        for k in KINDS:
            A, B, n, _, _ = m.b[k]
            M = m.matrix(k, p)
            v = np.linalg.svd(M, compute_uv=False)
            X, u, w = M[:len(A), :len(B)], M[:len(A), len(B):], M[len(A):, :len(B)]
            bad = max(abs(X @ w.conj().T).max(), abs(u.conj().T @ X).max()) if n and X.size else 0
            zero = int((v < small).sum()) - (1 if k in WT else 0)                 # one octet and one triplet of gluinos and winos are ours
            out[k] = zero, v[v >= small][::-1], bad
        return out


FIVE = {"Q": 3, "u": 1, "d": 1, "L": 1, "e": 2}


class Vacuum:
    """what is left at one exact point: heavy pairs and bosons, pairs without mass, the top"""

    def __init__(v, m, p, higgs=False):
        v.m, v.p, v.items, v.zero, v.null = m, p, [], {}, {}
        for k in KINDS:
            A, B, n, _, _ = m.b[k]
            M = m.matrix(k, p)
            X, u, w = M[:len(A), :len(B)], M[:len(A), len(B):], M[len(A):, :len(B)]
            if n and X.size:                                                      # without the fields that the bosons eat
                X = X - u @ np.linalg.pinv(u, rcond=1e-7) @ X
                X = X - X @ np.linalg.pinv(w, rcond=1e-7) @ w
            f = np.linalg.svd(X, compute_uv=False) if X.size else np.zeros(0)
            b = np.linalg.svd(u, compute_uv=False) if n and len(A) else np.zeros(0)
            v.items += [(float(x), k) for x in f if x > 1e-8]
            v.items += [(float(x), k if k in WT else "V" + k) for x in b if x > 1e-8]
            if k in WT:                                                           # one heavy copy of our own bosons, the chiral ones apart
                v.items = [(x, {"octet": "octet matter", "triplet": "triplet matter"}[q] if q == k and any(x == float(y) for y in f) else q) for x, q in v.items]
            U, e, V = np.linalg.svd(M)
            r = int((e > 1e-8).sum())
            if higgs and k == "L" and r == len(e):                                # near the point: the least one is the Higgs pair
                r -= 1
                v.items.remove(min(x for x in v.items if x[1] == "L"))
            v.null[k] = U[:len(A), r:].conj(), V[r:, :len(B)].conj().T            # a M = 0, M b = 0
            v.zero[k] = len(B) + n - r - (1 if k in WT else 0)
        v.extra = 18 - int(np.linalg.matrix_rank(m.s.P[abs(p) > 1e-6], tol=1e-7))

    def yukawa(v):
        """largest coupling Q u Hu among the fields without mass, and the best Hu"""
        m, s = v.m, v.m.s
        if not hasattr(m, "up"):
            Q, u, H = m.b["Q"][0], m.b["u"][0], m.b["L"][1]
            m.up = []
            for n in (0, 1, 2, 3):
                R, at = [], []
                for (i, a), (j, b), (k, c) in itertools.product(enumerate(Q), enumerate(u), enumerate(H)):
                    M = products(s.S, s.E, n, (a, b, c)) if n else np.zeros((int(not s.S.m.raw[[a, b, c]].sum(0).any() and s.S.m.right([a, b, c])), 0), int)
                    R += [[*x, a, b, c] for x in M]
                    at += [(i, j, k)] * len(M)
                if R:
                    N = np.sort(np.searchsorted(s.E, np.array(R)[:, :n]), 1) if n else np.zeros((len(R), 0), int)
                    f = np.array([np.prod([(x[:q] == x[q]).sum() + 1 for q in range(1, n)]) for x in N])
                    m.up.append((np.array(at), N, s.g.strength(np.array(R), s.seed) / f))
            m.shape = len(Q), len(u), len(H)
        T = np.zeros(m.shape, complex)
        for at, N, c in m.up:
            np.add.at(T, tuple(at.T), c * v.p[N].prod(1))
        Y = np.einsum("abc,ai,bj,ck->ijk", T, v.null["Q"][0], v.null["u"][0], v.null["L"][1])
        if not Y.shape[2]:
            return 0., np.zeros(3), np.zeros(0)
        if Y.shape[2] == 1:
            e = np.linalg.svd(Y[:, :, 0], compute_uv=False)
            return float(e[0]), e[:4], np.ones(1)
        best, rng = (0., None), np.random.default_rng(0)
        for _ in range(12):                                                       # best direction of Hu
            h = rng.normal(size=(2, Y.shape[2])) @ np.eye(Y.shape[2])
            h = (h[0] + 1j * h[1]) / np.linalg.norm(h)
            for _ in range(60):
                U, e, V = np.linalg.svd(Y @ h)
                g = np.einsum("ijk,i,j->k", Y, U[:, 0].conj(), V[0].conj())
                h = g.conj() / max(np.linalg.norm(g), 1e-30)
            e = np.linalg.svd(Y @ h, compute_uv=False)
            if e[0] > best[0]:
                best = float(e[0]), e[:4], h
        return best if best[0] else (0., np.zeros(3), np.zeros(0))

    def forces(v, ms=1e8, late=None):
        """the three couplings at the string; the pairs without mass (one Higgs pair apart) stay at the superpartners, or at `late` GeV"""
        import build_btau_mix as bm
        import build_onlyus as O
        bm.SU |= {"octet matter": (0, 0, 3), "triplet matter": (0, 2, 0)}
        bm.CAS |= {"octet matter": (0, 0, 0), "triplet matter": (0, 0, 0)}
        it = list(v.items)
        for k, z in v.zero.items():
            it += [((late or {}).get(k, ms) / 2.435e18, k + " matter" * (k in WT))] * max(0, z - (k == "L"))
        return O.meet(it, ms)

    def cost(v):
        """complete families (5 + 5bar; a Q counts three) times factors of ten between the mass and the string; without mass: down to 1e8 GeV"""
        c = [FIVE.get(k, 0) / 2 * max(0, -np.log10(x * 2.435e18 / 5e17)) for x, k in v.items]
        return float(sum(c)), 9.7 / 2 * sum(FIVE.get(k, 0) * max(0, z - (k == "L")) for k, z in v.zero.items())


def survey(path, i, secs=40, seed=0, out=None, cap=.2, start=.08, least=.05):
    """exact points of one string and what stays without mass in each"""
    t0 = time.time()
    S = Str(path, int(i))
    s = Sys(S, Group(S), even(S), int(seed))
    m = Masses(s)
    print("string", i, "states", len(s.E), "terms", {n: len(x[0]) for n, x in s.terms.items()}, "net", m.net, "joins", {q: [S.s.tag(S.fa[s.E[x[0]]]) for x in v] for q, v in s.join.items()}, "; seconds", round(time.time() - t0, 1), flush=True)
    rng, t0, k, L = np.random.default_rng(int(seed)), time.time(), 0, []
    s.mu = m if "HIGGS" in os.environ else None
    while time.time() - t0 < float(secs):
        k += 1
        n = int(rng.integers(100))
        s.ask = [(x[n // 7 ** q % len(x)], float(least)) for q, x in enumerate(s.join.values())]
        y = rng.normal(size=2 * s.n) * float(start)
        if len(s.terms[6][0]) > 5000:                                             # many long terms: first the short ones alone
            s.most = 4
            y, e = newton(s, y, float(cap))
            s.most = int(os.environ.get("MOST", 6))
            if e > 1e-10:
                continue
        if s.most == 6:
            y, e = newton(s, y, float(cap))
        if e < 1e-10:
            v = Vacuum(m, s.B @ (y[:s.n] + 1j * y[s.n:]))
            v.top = v.yukawa()
            L.append(v)
    print("   starts", k, "exact points", len(L), "; extra U(1)s", dict(sorted(collections.Counter(v.extra for v in L).items())))
    for q in KINDS:
        print("     ", q, "without mass: number of points", dict(sorted(collections.Counter(v.zero[q] for v in L).items())))
    print("      top above 0.3", sum(v.top[0] > .3 for v in L), "; with zero.L >= 1", sum(v.zero["L"] > 0 for v in L))
    L.sort(key=lambda v: sum(v.cost()) + 50 * (v.top[0] < .3) + 5 * v.extra)
    for v in L[:6]:
        a, M, _, _ = v.forces()
        print("   cost", np.round(v.cost(), 1), "without mass", {q: z for q, z in v.zero.items() if z}, "extra U(1)s", v.extra, "largest", abs(v.p).max().round(3), "top", v.top[1].round(2), "| 1/alpha", None if a is None else np.round(a, 1), f"{M:.1e}", "| lightest", " ".join(f"{k} {x:.0e}" for x, k in sorted(v.items)[:7]), flush=True)
    if out:
        np.save(out, np.array([v.p for v in L]))
    return L


def shifts(v, ms=1e8):
    """1/alpha of the three forces at the string, one loop for the extras: ours alone minus what each extra takes"""
    import build_btau_mix as bm
    import build_onlyus as O
    if ms not in ALONE:
        ALONE[ms] = O.meet([], ms)[0]
    d = np.array(ALONE[ms])
    for x, k in v.items:
        b = {"octet": (0, 0, -6), "triplet": (0, -4, 0), "octet matter": (0, 0, 3), "triplet matter": (0, 2, 0)}.get(k) or np.array(bm.SU[k[-1]]) * (-2 if k[0] == "V" else 1)
        d = d - np.array(b) * max(0, -np.log(x * 2.435e18 / 5e17)) / 2 / np.pi
    return d


ALONE = {}


def score(v, want=.5, one=0.):
    """what the climb raises: light extras cost, a small top costs, a second up quark as heavy as the top costs `one`, and so do forces that do not meet"""
    c, z = v.cost()
    a, t = shifts(v), v.yukawa()
    r = -c - z + 25 * min(0, np.log10(max(t[0], 1e-6) / want)) - 1.5 * (a.max() - a.min()) - one * max(0, t[1][1] / max(t[0], 1e-9) - .05)
    return r, t, a


def climb(path, i, points, which=0, secs=45, seed=0, most=4, out=None, want=.5, one=0., cap=.2, least=.05):
    """from one exact point along the directions that D = 0, F = 0 and the massless Higgs leave free, towards a lower cost and a larger top"""
    S = Str(path, int(i))
    s = Sys(S, Group(S), even(S), int(seed))
    m = Masses(s)
    s.most, s.mu, want, one = int(most), m, float(want), float(one)
    p = np.load(points)[int(which)]
    s.ask = [(max(x, key=lambda q: abs(p[q]).max()), float(least)) for x in s.join.values()]
    s.B0, off = s.B, abs(p) < 1e-6                                                # the states that are zero stay zero; their F is still asked
    w, V = np.linalg.svd(s.B[off])[1:] if off.any() else (np.zeros(0), np.eye(s.n))
    s.B = s.B @ V[int((w > 1e-9).sum()):].T
    s.B[off] = 0
    s.n = s.B.shape[1]
    y = np.r_[(s.B.T @ p).real, (s.B.T @ p).imag]

    def at(y):
        return Vacuum(m, s.B @ (y[:s.n] + 1j * y[s.n:]), True)

    y, e = newton(s, y, float(cap))
    v = at(y)
    f, t, a = score(v, want, one)
    print("start: miss", f"{e:.0e}", "score", round(f, 1), "cost", np.round(v.cost(), 1), "top", " ".join(f"{x:.0e}" for x in t[1]), "1/alpha", a.round(1), flush=True)
    t0, h, k, why = time.time(), .02, 0, ""
    while time.time() - t0 < float(secs) and h > 1e-5:
        _, J = s.f(y)
        J = np.vstack([J, m.rows(y)[1]])
        q = np.hypot(y[:s.n], y[s.n:])                                            # the values at the wall may not grow
        for i in np.nonzero(q > .999 * float(cap))[0]:
            J = np.vstack([J, np.zeros(2 * s.n)])
            J[-1, i], J[-1, i + s.n] = y[i], y[i + s.n]
        w, V = np.linalg.svd(J)[1:]
        N = V[int((w > 1e-7 * w[0]).sum()):]
        G = np.array([(score(at(y + 1e-5 * x), want, one)[0] - f) / 1e-5 for x in N])
        G = np.clip(G, -3 * np.median(abs(G)) - 1e-9, 3 * np.median(abs(G)) + 1e-9)
        u = G @ N / np.linalg.norm(G)
        k += 1
        while h > 1e-5:
            y2, e = newton(s, y + h * u, float(cap), 12, 1e-10)
            if e < 1e-9:
                v2 = at(y2)
                r = score(v2, want, one)
                if r[0] > f + 1e-3:
                    y, v, (f, t, a) = y2, v2, r
                    h *= 2.5
                    break
            why = f"{e:.0e} {r[0] - f:.2f}" if e < 1e-9 else f"{e:.0e}"
            h /= 3
        if k % 5 == 1:
            print("  step", k, "free directions", len(N), "score", round(f, 1), "cost", np.round(v.cost(), 1), "top", " ".join(f"{x:.0e}" for x in t[1]), "1/alpha", a.round(1), "; step", f"{h:.0e}", why, "; seconds", round(time.time() - t0), flush=True)
    y, e = newton(s, y, float(cap), 200)
    v = at(y)
    f, t, a = score(v, want, one)
    a2, M, _, yt = v.forces()
    print("polished: miss", f"{e:.0e}")
    print("end: score", round(f, 1), "without mass", {q: z for q, z in v.zero.items() if z}, "extra U(1)s", v.extra, "cost", np.round(v.cost(), 1), "top", t[1].round(3), "| 1/alpha two loops", None if a2 is None else a2.round(1), f"{M:.1e}", "asked top", yt, "| largest", abs(v.p).max().round(2), "| lightest", " ".join(f"{k} {x:.0e}" for x, k in sorted(v.items)[:9]))
    if out:
        np.save(out, np.array([v.p]))
    return v


def exact(path, i, point, which=0, seed=0, cap=.3, out=None, secs=100, higgs=1, par=None, least=.05):
    """the six-field terms switched on little by little from a point that is exact without them"""
    t0 = time.time()
    S = Str(path, int(i))
    s = Sys(S, Group(S), even(S), int(seed))
    m = Masses(s)
    p = np.load(point)[int(which)]
    M, c = s.terms[6]
    s.mu = m if int(higgs) else None
    s.ask = [(max(x, key=lambda q: abs(p[q]).max()), float(least)) for x in s.join.values()]
    y = np.r_[(s.B.T @ p).real, (s.B.T @ p).imag]
    s.terms[6] = M, c
    F, _ = s.W(p, False)
    print("string", i, "six-field push on the point: largest", f"{abs(F).max():.1e}", "; the short terms one by one are of size", f"{np.median(abs(np.concatenate([(c3 * p[M3].prod(1)) / np.maximum(abs(p[M3[:, 0]]), 1e-9) for n, (M3, c3) in s.terms.items() if n < 6]))):.1e}", "; seconds", round(time.time() - t0), flush=True)
    lam, step = 0., .1
    while lam < 1 and time.time() - t0 < float(secs):
        new = min(1., lam + step)
        s.terms[6] = M, c * new
        z, e = newton(s, y, float(cap), 15, 1e-11)
        ok = e < 1e-9
        print("   part of the six-field terms", round(new, 4), "miss", f"{e:.0e}", "moved", f"{np.linalg.norm(z - y):.1e}", "; seconds", round(time.time() - t0), flush=True)
        if ok:
            y, lam, step = z, new, step * 2
        else:
            step /= 4
            if step < 1e-3:
                break
    p = s.B @ (y[:s.n] + 1j * y[s.n:])
    if out:
        np.save(out, np.array([p]))
    v = Vacuum(m, p, bool(int(higgs)))
    f, t, a = score(v)
    print("   reached", lam, "without mass", {q: z for q, z in v.zero.items() if z}, "extra U(1)s", v.extra, "cost", np.round(v.cost(), 1), "top", t[1].round(3), "1/alpha", a.round(1), "lightest", " ".join(f"{k} {x:.0e}" for x, k in sorted(v.items)[:8]))


OPS = {"Q u Hu": (("Q", 1, (0, 0, 0, 0)), ("u", 1, (0, 0, 0, 0)), ("L", -1, (0, 0, 0, 0))), "Q d L": (("Q", 1, (0, 0, 0, 0)), ("d", 1, None), ("L", 1, None)), "L L e": (("L", 1, (0, 0, 0, 0)), ("L", 1, None), ("e", 1, None)), "u d d": (("u", 1, (0, 0, 0, 0)), ("d", 1, None), ("d", 1, None))}


def rotate(s, k, sg, w):
    """the states of kind k (sg = -1: its mirrors) and, for each, the combination with weights w that our raising and lowering generators make of it: matrix (states of weight w) x (states of the standard weight)"""
    S, g = s.S, s.g
    w0 = sg * np.array(S.K[k])
    A = np.nonzero((S.w == w0).all(1))[0]
    if (w0 == np.array(w)).all():
        return A, A, np.eye(len(A))
    rw = np.round(g.roots @ S.s.D.T).astype(int)
    simple = [np.array(x) * z for x in ((0, 0, 2, 0), (2, -1, 0, 0), (-1, 2, 0, 0)) for z in (1, -1)]
    front = {tuple(w0): (A, np.eye(len(A)))}
    while tuple(w) not in front:
        new = {}
        for x, (C, M) in front.items():
            for r in simple:
                y = tuple(np.array(x) + r)
                D = np.nonzero((S.w == np.array(y)).all(1))[0]
                if y in front or y in new or not len(D) or sum(abs(np.array(y)[:2])) > 2 or abs(y[2]) > 1:
                    continue
                ic, idd = {int(a): i for i, a in enumerate(C)}, {int(a): i for i, a in enumerate(D)}
                E = np.zeros((len(D), len(C)))
                for q in np.nonzero((rw == r).all(1))[0]:
                    for a, b, e in g.R[q]:
                        if a in ic and b in idd:
                            E[idd[b], ic[a]] += e
                new[y] = D, E @ M
        front |= new
    return A, front[tuple(w)][0], front[tuple(w)][1]


def threes(path, i, point, seed=0, kmax=3, which=0):
    """the couplings of three light fields at the point: up, Q d L (bottom, or lepton number), L L e (tau, or lepton number), u d d (baryon number), with 0 to kmax values"""
    S = Str(path, int(i))
    s = Sys(S, Group(S), even(S), int(seed))
    m = Masses(s)
    p = np.load(point)[int(which)]
    v = Vacuum(m, p, True)
    print("without mass", {q: z for q, z in v.zero.items() if z}, "extra U(1)s", v.extra)
    W = {"Q u Hu": ((1, 0, -1, 1), (-1, 0, 0, -4), (0, 0, 1, 3)), "Q d L": ((1, 0, -1, 1), (-1, 0, 0, 2), (0, 0, 1, -3)), "L L e": ((0, 0, -1, -3), (0, 0, 1, -3), (0, 0, 0, 6)), "u d d": ((-1, 0, 0, -4), (1, -1, 0, 2), (0, 1, 0, 2))}
    out = {}
    for name, ws in W.items():
        f, tot = [], 0
        for (k, sg, _), w in zip(OPS[name], ws, strict=True):
            A, B, R = rotate(s, k, sg, w)
            N = v.null[k][0 if sg > 0 else 1]
            f.append((B, R @ N))
        for n in range(int(kmax) + 1):
            R, at = [], []
            for x in itertools.product(*(range(len(B)) for B, _ in f)):
                a = [int(B[i]) for (B, _), i in zip(f, x, strict=True)]
                if S.m.raw[a].sum(0).any() and not n:
                    continue
                M = products(S, s.E, n, a) if n else np.zeros((int(S.m.right(a)), 0), int)
                R += [[*q, *a] for q in M]
                at += [x] * len(M)
            if not R:
                continue
            N = np.sort(np.searchsorted(s.E, np.array(R)[:, :n]), 1) if n else np.zeros((len(R), 0), int)
            c = s.g.strength(np.array(R), s.seed) / np.array([np.prod([(x[:q] == x[q]).sum() + 1 for q in range(1, n)]) for x in N])
            T = np.zeros([len(B) for B, _ in f], complex)
            np.add.at(T, tuple(np.array(at).T), c * p[N].prod(1))
            T = np.einsum("abc,ai,bj,ck->ijk", T, *(x for _, x in f))
            tot = tot + T
            print("  ", name, "with", n, "values: terms", len(R), "largest among light fields", f"{abs(T).max():.1e}", flush=True)
        out[name] = tot
    print("   up masses", np.linalg.svd(out["Q u Hu"][:, :, 0], compute_uv=False).round(5))
    H = out["Q d L"]                                                              # which light doublet of the four is Hd is free: the one that couples most
    U, e, V = np.linalg.svd(H.reshape(-1, H.shape[2]), full_matrices=False)
    print("   Q d L as a map from the four light doublets: strengths", e.round(4), "; L L e", np.linalg.svd(np.moveaxis(out["L L e"], 1, 2).reshape(-1, H.shape[2]), compute_uv=False).round(4))
    for h in range(min(2, len(V))):
        x = V[h].conj()
        print("   if Hd is the doublet number", h + 1, ": down masses", np.linalg.svd(H @ x, compute_uv=False).round(4), "lepton masses", np.linalg.svd(np.einsum("ijk,j->ik", out["L L e"], x), compute_uv=False).round(4))
    print("   u d d: largest", f"{abs(out['u d d']).max():.1e}")
    return out


def parities(path, i, secs=5, seed=0, total=100, cap=.3, start=.1, least=.05, first_=0):
    """each proton parity that D = 0 allows: a few exact points, one Higgs pair asked without mass"""
    S, t0 = Str(path, int(i)), time.time()
    g = Group(S)
    for n, (h, par) in enumerate(S.good()):
        on = S.neu[par[S.fa[S.neu]] == 0]
        sup = S.support(on)
        if n < int(first_) or sup is None or np.linalg.matrix_rank(S.X[on][sup], tol=1e-7) < 18:
            continue
        if time.time() - t0 > float(total):
            print("to be continued at", n)
            break
        s = Sys(S, g, par, int(seed))
        if not all(s.join.values()):
            continue
        m = Masses(s)
        s.mu, s.most, rng, t1, L, k = m, int(os.environ.get("MOST", 6)), np.random.default_rng(int(seed)), time.time(), [], 0
        while time.time() - t1 < float(secs):
            k += 1
            s.ask = [(x[int(rng.integers(len(x)))], float(least)) for x in s.join.values()]
            y, e = newton(s, rng.normal(size=2 * s.n) * float(start), float(cap))
            if e < 1e-10:
                v = Vacuum(m, s.B @ (y[:s.n] + 1j * y[s.n:]))
                L.append((sum(v.cost()) + 5 * v.extra, v, v.yukawa()))
        L.sort(key=lambda x: x[0])
        print("parity", n, h, "states", len(s.E), "terms", {q: len(x[0]) for q, x in s.terms.items()}, "starts", k, "points", len(L), *([f"| best cost {np.round(L[0][1].cost(), 1)} extra U(1)s {L[0][1].extra} without mass { {q: z for q, z in L[0][1].zero.items() if z} } top {L[0][2][0]:.0e}; largest top {max(x[2][0] for x in L):.0e}"] if L else []), flush=True)


def check(path, *ns):
    for i in map(int, ns):
        S = Str(path, i)
        g = Group(S)
        for n in (3, 4, 6):
            M = products(S, S.neu, n) if n < 5 else products(S, S.neu[::3], n)
            if len(M):
                c = g.strength(M[:20000])
                print("   products of", n, len(M), "with coupling zero", int((c == 0).sum()), "size", np.percentile(abs(c[c != 0]), [5, 50, 95]).round(2), "; failure of the invariance, trials", ward(g, M))
        print("string", i, "states", len(S.X), "multiplets", len(set(g.of)), "roots", len(g.roots), {n: len(products(S, S.neu, n)) for n in (3, 4, 5)})


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    dict(check=check, first=first, survey=survey, climb=climb, exact=exact, threes=threes, parities=parities)[sys.argv[1]](*sys.argv[2:])

# ruff: noqa: E501, E741
"""build-onlyus: which one-top strings can make every extra visible pair heavy with short products  (report build-onlyus.md)

each LIST N PARITY  : the rule by itself: how many pairs of each kind one single value marries at first order, by class of the value
read LIST POINT.json [FLOORS] : masses of all pairs and bosons in one matrix, and what stays light
couple LIST POINT.json [FLOOR [KMAX]] : up masses, Q d L, L L e and u d d among the light fields
forces LIST POINT.json [FLOORS] : measured couplings taken up to the string with those masses
gate LIST N...      : for every useful proton parity, or none: greatest number of pairs of each kind that get mass with 1, 2, 3, 4 values (all allowed neutral fields on, no F asked: an upper bound), against the number that must
clash LIST N PARITY TOP SECONDS : which masses cannot live with D = 0 and F = 0 at three fields
build LIST N OUT.json SECONDS [PARITY] : string N, one parity: D = 0, only our forces, top at first order, a matching that makes every extra pair heavy with at most four values, F = 0 up to six fields by cuts
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_onlyus.py <command>
"""

import collections
import itertools
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from build_btau import Local
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here

C = collections.Counter
KMAX = int(os.environ.get("KMAX", 4))                        # longest product allowed for a mass
WHOLE = bool(os.environ.get("WHOLE"))                                   # the top and its Higgs without any mixture
KINDS = ("Q", "u", "d", "L", "e")


class Str:
    """a string of the list with exact right states, copies one by one, and its parities"""

    def __init__(self, path, i):
        import build_17 as B
        import build_tau as T
        self.i, self.s = i, T.load(path, "two")[i]
        s, m = self.s, Local(self.s)
        self.m, self.fa = m, m.fa
        self.w = s.w[m.fa]
        self.K = {"Q": T.DN[0], "u": T.UP[1], "d": T.DN[1], "L": T.LE[0], "e": T.LE[1]}
        self.k = np.random.default_rng(1).integers(-(2**40), 2**40, 22)
        self.h = m.raw.astype(np.int64) @ self.k
        self.neu = np.nonzero((self.w == 0).all(1))[0]
        self.X = s.s.X[m.fa]
        rw = np.round(s.s.roots @ s.D.T).astype(int)
        self.eaten = {k: int((rw == np.array(z)).all(1).sum()) for k, z in self.K.items()}   # broken generators with the charges of k: each eats one pair
        self.ns = B.parities(s)

    def side(self, k, sg=1):
        return np.nonzero((self.w == sg * np.array(self.K[k])).all(1))[0]

    def good(self):
        """order-two symmetries of the left charges: joins even, three net odd copies of each kind, no net even one"""
        from build_17 import par
        _, ns, bits = self.ns
        H = np.array([0], dtype=np.int64)
        for q in ns:
            H = np.concatenate([H, H ^ q])
        w, m = self.s.w, self.s.s.m
        sg = {k: m * ((w == np.array(z)).all(1).astype(int) - (w == -np.array(z)).all(1)) for k, z in self.K.items()}
        out = {}
        for h in H:
            p = par(bits & h)
            if not p[self.s.links].any() and all((v * p).sum() == 3 and (v * (1 - p)).sum() == 0 for v in sg.values()):
                out.setdefault(p.tobytes(), (int(h), p))
        return list(out.values())

    def closes(self, on, kmax=4):
        """function (a, b) -> least number of values (1 to kmax) from the copies `on` with an exact term, or 99"""
        on, D, N, h = np.asarray(on), self.m.D.reshape(len(self.fa), 9), np.repeat(self.m.N, 3, 1), self.h
        i, j = np.triu_indices(len(on))
        sets = {1: on[:, None], 2: np.c_[on[i], on[j]]}
        tab = {}
        for n, A in sets.items():
            H = h[A].sum(1)
            o = np.argsort(H, kind="stable")
            tab[n] = H[o], A[o], D[A].sum(1)[o], N[A].sum(1)[o]

        def ok(d, n):
            r = d - 1 + n
            return ((r % 3 == 0) & (r >= 0)).all(-1)

        def f(a, b):
            t, d0, n0 = -h[a] - h[b], D[a] + D[b], N[a] + N[b]
            for k in range(1, kmax + 1):
                if k <= 2:
                    H, _, d, n = tab[k]
                    c = slice(np.searchsorted(H, t, "left"), np.searchsorted(H, t, "right"))
                    if ok(d0 + d[c], n0 + n[c]).any():
                        return k
                    continue
                H1, _, d1, n1 = tab[k - 2]
                H2, _, d2, n2 = tab[2]
                lo, hi = np.searchsorted(H2, t - H1, "left"), np.searchsorted(H2, t - H1, "right")
                r = np.nonzero(hi > lo)[0]
                if not len(r):
                    continue
                cnt = (hi - lo)[r]
                x = np.repeat(r, cnt)
                y = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo[r], cnt)
                if ok(d0 + d1[x] + d2[y], n0 + n1[x] + n2[y]).any():
                    return k
            return 99
        return f

    def support(self, on):
        """copies that some solution of D = 0 (22 commuting charges) can have on, joins whole; and rank of the charges left free"""
        from scipy.optimize import linprog
        P, tr = self.X[on], self.s.s.m @ self.s.s.X
        left, sup = np.ones(len(on), bool), np.zeros(len(on), bool)
        while left.any():
            # maximise the number of fields that are on: each x_i >= y_i, 0 <= y_i <= 1, with the size of the trace free
            n = len(on)
            r = linprog(np.r_[np.zeros(n), -left.astype(float), 0], A_eq=np.c_[P.T, np.zeros((22, n)), tr], b_eq=np.zeros(22), A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)], b_ub=np.zeros(n),
                        bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)])
            if r.status:
                return None
            new = r.x[n:2 * n] > 1e-6
            if not (new & left).any():
                break
            sup |= new
            left &= ~new
        return sup

    def orders(self, on, par=None, kmax=4):
        """{(kind, parity): (matrix of least orders, fields, mirrors)}"""
        f, out = self.closes(on, kmax), {}
        for k in KINDS:
            for p in (None,) if par is None else (1, 0):
                A, B = self.side(k), self.side(k, -1)
                if p is not None:
                    A, B = A[par[self.fa[A]] == p], B[par[self.fa[B]] == p]
                V = self.bos[k][p or 0]
                M = np.full((len(A) + len(V), len(B) + len(V)), 99)
                M[:len(A), :len(B)] = np.array([[f(a, b) for b in B] for a in A], int).reshape(len(A), len(B))
                for i, j, _ in mixing(self, on, A, B, V):
                    M[i, j] = 1
                out[k, p] = M, A, B
        return out


def rank_by(M, kmax=4):
    W = np.random.default_rng(0).uniform(.5, 1.5, M.shape)
    return [int(np.linalg.matrix_rank(np.where(M <= k, W, 0))) if M.size else 0 for k in range(1, kmax + 1)]


def mass_terms(S, on, a, b, kmax=4):
    """sets of FIELDS (from the copies `on`) that give a mass to the copies a, b, minimal ones, at most kmax values"""
    f, h, out = S.fa, S.h, set()
    D, N = S.m.D.reshape(len(f), 9), np.repeat(S.m.N, 3, 1)
    for k in range(1, kmax + 1):
        if k not in S.sets:
            A = np.array(list(itertools.combinations_with_replacement(on, k)), np.int32) if k < 4 else None
            if k == 4:
                i, j = np.triu_indices(len(on))
                A = np.c_[on[i], on[j]].astype(np.int32)
            H = h[A].sum(1)
            o = np.argsort(H, kind="stable")
            S.sets[k] = H[o], A[o]
        t = -h[a] - h[b]
        H, A = S.sets[k]
        if k < 4:
            c = A[np.searchsorted(H, t, "left"):np.searchsorted(H, t, "right")]
        else:
            lo, hi = np.searchsorted(H, t - H, "left"), np.searchsorted(H, t - H, "right")
            r = np.nonzero(hi > lo)[0]
            cnt = (hi - lo)[r]
            if not len(r):
                continue
            c = np.c_[A[np.repeat(r, cnt)], A[np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo[r], cnt)]]
        if len(c):
            v = D[a] + D[b] + D[c].sum(1) - 1 + N[a] + N[b] + N[c].sum(1)
            out |= {tuple(sorted(set(f[x].tolist()))) for x in c[((v % 3 == 0) & (v >= 0)).all(1)]}
    return {x for x in out if not any(set(y) < set(x) for y in out if len(y) < len(x))}


def f_terms(S, on, targets, orders=(2, 5)):
    """products of n values that push a neutral copy (on or off): sets of fields"""
    out = set()
    on = np.asarray(on)
    D, N, h, f = S.m.D.reshape(len(S.fa), 9), np.repeat(S.m.N, 3, 1), S.h, S.fa
    for n in orders:
        A = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)), np.int32)
        A = on[A]
        H = h[A].sum(1)
        o = np.argsort(H, kind="stable")
        H, A = H[o], A[o]
        for t in targets:
            c = A[np.searchsorted(H, -h[t], "left"):np.searchsorted(H, -h[t], "right")]
            if len(c):
                v = D[t] + D[c].sum(1) - 1 + N[t] + N[c].sum(1)
                out |= {(int(f[t]), tuple(sorted(set(f[x].tolist())))) for x in c[((v % 3 == 0) & (v >= 0)).all(1)]}
    return out


def six_terms(S, copies, pairs):
    """every product of five values that pushes some sixth neutral copy, as sets of fields; pairs: two fields that already cannot be on together"""
    on, f = np.asarray(copies), S.fa
    D, N, h = S.m.D.reshape(len(f), 9), np.repeat(S.m.N, 3, 1), S.h
    n = len(f)
    bad = np.zeros((n, n), bool)
    for a, b in pairs:
        for x in np.nonzero(f == a)[0]:
            for y in np.nonzero(f == b)[0]:
                bad[x, y] = bad[y, x] = True
    T3 = np.array(list(itertools.combinations_with_replacement(on, 3)), np.int32)
    T3 = T3[~(bad[T3[:, 0], T3[:, 1]] | bad[T3[:, 0], T3[:, 2]] | bad[T3[:, 1], T3[:, 2]])]
    i, j = np.triu_indices(len(on))
    T2 = np.c_[on[i], on[j]].astype(np.int32)
    T2 = T2[~bad[T2[:, 0], T2[:, 1]]]
    H = h[T3].sum(1)
    o = np.argsort(H)
    H, T3 = H[o], T3[o]
    out = set()
    for t in on:                                                         # the field that is pushed
        w = -h[t] - h[T2].sum(1)
        lo, hi = np.searchsorted(H, w, "left"), np.searchsorted(H, w, "right")
        q = np.nonzero(hi > lo)[0]
        cnt = (hi - lo)[q]
        if not len(q):
            continue
        x, y = T2[np.repeat(q, cnt)], T3[np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(lo[q], cnt)]
        ok = (x[:, 1] <= y[:, 0]) & ~bad[x[:, :, None], y[:, None, :]].any((1, 2))
        c = np.c_[x, y][ok]
        v = D[t] + D[c].sum(1) - 1 + N[t] + N[c].sum(1)
        c = c[((v % 3 == 0) & (v >= 0)).all(1)]
        out |= {tuple(sorted(set(z))) for z in f[c].tolist()}
    small = sorted(out, key=len)
    keep = set()
    for c in small:                                                      # only the minimal ones
        if not any(q in keep for k in range(1, len(c)) for q in itertools.combinations(c, k)):
            keep.add(c)
    return keep


def mixing(S, on, A, B, V):
    """entries (row, column, field) of the heavy bosons V in the mass matrix of A against B: the value `field` joins the boson to a field of A (its column) or to a mirror of B (its row)"""
    st, m = S.s.s, S.m
    if not hasattr(S, "right"):
        S.raw = np.round(st.roots @ np.linalg.lstsq(st.X, st.raw.astype(float), rcond=None)[0]).astype(int)
        S.right = {(m.raw[x].tobytes(), m.D[x].tobytes(), m.N[x].tobytes()): x for x in range(len(S.fa))}
    ia, ib, G = {int(a): i for i, a in enumerate(A)}, {int(b): j for j, b in enumerate(B)}, []
    for q, v in enumerate(V):
        for o in on:
            a, b = (S.right.get(((m.raw[o] + sg * S.raw[v]).tobytes(), m.D[o].tobytes(), m.N[o].tobytes())) for sg in (1, -1))
            if a in ia:
                G.append((ia[a], len(B) + q, int(S.fa[o])))
            if b in ib:
                G.append((len(A) + q, ib[b], int(S.fa[o])))
    return G


def partner(S, f):
    """the same doublet field in the weak component that L-type mass terms use"""
    mixing(S, [], [], [], [])
    m, d = S.m, -np.array(S.K["L"]) - S.s.w[f]
    x = np.nonzero(S.fa == f)[0][0]
    if not d.any():
        return f
    c = {S.right.get(((m.raw[x] + S.raw[q]).tobytes(), m.D[x].tobytes(), m.N[x].tobytes())) for q in np.nonzero((np.round(S.s.s.roots @ S.s.D.T).astype(int) == d).all(1))[0]} - {None}
    assert len(c) == 1
    return int(S.fa[c.pop()])


class Builder:
    def __init__(self, S, p, top, kmax=4):
        """p: parity of every field; top = (Hu, Q, u) fields"""
        self.S, self.p, self.top = S, p, top
        s, fa = S.s, S.fa
        self.E = S.neu[p[fa[S.neu]] == 0]                                # even neutral copies
        self.fld = sorted(set(fa[self.E].tolist()))
        S.sets = {}
        t0 = time.time()
        self.cub = f_terms(S, self.E, self.E, (2,))
        self.self3 = {c[0] for t, c in self.cub if len(c) == 1}
        # masses: {(kind, parity): (fields, mirrors, need, {(i, j): sets})}
        hu, q, u = partner(S, top[0]), top[1], top[2]
        self.higgs = {}
        self.light = set()                                               # sets of values that would marry the Higgs of the top
        import build_tau as T
        low = {q, T.lower(s, q)}
        self.mass, ban = {}, set()
        for k in KINDS:
            for z in (1, 0):
                A, B = S.side(k), S.side(k, -1)
                A, B = A[p[fa[A]] == z], B[p[fa[B]] == z]
                if not len(B):
                    continue
                M = {}
                for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
                    w = mass_terms(S, self.E, a, b, kmax)
                    if fa[b] == hu or fa[a] in low or (k == "u" and fa[a] == u):
                        if not WHOLE:                                    # a mixture is allowed: the row or column is just not used to marry the others
                            if fa[b] == hu:
                                self.higgs[i, j] = w
                            continue
                        ban |= {x[0] for x in w if len(x) == 1}          # the top and its Higgs stay whole at first order
                        if fa[b] == hu:                                  # and the Higgs light with up to kmax values
                            self.light |= {x for x in w if len(x) > 1}
                        continue
                    if w:
                        M[i, j] = w
                e = S.eaten_by[k][z]
                for i, j, a in mixing(S, self.E, A, B, S.bos[k][z]):
                    if i < len(A) and (fa[A[i]] in low or k == "u" and fa[A[i]] == u) or j < len(B) and fa[B[j]] == hu:
                        if WHOLE:
                            ban.add(a)
                        elif j < len(B) and fa[B[j]] == hu:
                            self.higgs.setdefault((i, j), set()).add((a,))
                    else:
                        M.setdefault((i, j), set()).add((a,))
                net = len(A) - len(B)
                need = len(B) + e - int(k == "L" and z == p[hu])         # bosons and matter in one matrix
                self.mass[k, z] = A, B, need, M
                print("  ", k, "odd" if z else "even", "fields", len(A), "mirrors", len(B), "net", net, "need", need, "; entries", len(M), "; terms", sum(map(len, M.values())), flush=True)
        self.ban = ban
        print("   fields", len(self.fld), "banned", len(ban), "; sets that would marry the Higgs of the top", len(self.light), "; in a cube", len(self.self3), "; F terms of three fields", len(self.cub), "; seconds", round(time.time() - t0), flush=True)

    def solve(self, cuts, tl, floor=.01, goal=None, slack=0):
        from build_onetop import GEN1
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import csr_matrix
        s = self.S.s
        N = [a for a in self.fld if a not in self.ban and a not in self.self3]
        pos, k = {a: i for i, a in enumerate(N)}, len(N)
        P, tr = s.s.X[N], s.s.m @ s.s.X
        n = 2 * k + 1                                                    # sizes, on, trace
        R, lo, hi = [], [], []

        def add(r, a, b):
            R.append(r)
            lo.append(a)
            hi.append(b)
        for i in range(k):
            add({i: 1, k + i: -1}, -np.inf, 0)
            add({i: 1, k + i: -floor}, 0, np.inf)
        for c in cuts:
            if all(a in pos for a in c):
                add({k + pos[a]: 1 for a in c}, -np.inf, len(c) - 1)
        rk = {tuple(r) for r in np.round(s.s.roots, 4).tolist()}
        for x, y in itertools.combinations(range(k), 2):                 # two fields joined by a root: no off-diagonal D
            if s.s.nm[N[x]] == s.s.nm[N[y]] and tuple((np.round(P[x] - P[y], 4) + 0.).tolist()) in rk:
                add({k + x: 1, k + y: 1}, -np.inf, 1)
        for a, b in ((0, 2), (2, 3)):
            g = collections.defaultdict(list)
            for x, f in enumerate(N):
                if s.w1[f, a:b].any():
                    q = np.linalg.qr(np.vstack([GEN1[a:b], s.G2[a:b]]).T)[0]
                    g[s.s.nm[f], tuple((np.round(P[x] - P[x] @ q @ q.T, 3) + 0.).tolist())].append(x)
            for v in g.values():
                if len(v) == (2, 3)[a == 0]:
                    for y in v[1:]:
                        add({v[0]: 1, y: -1}, 0, 0)
                        add({k + v[0]: 1, k + y: -1}, 0, 0)
                else:
                    for y in v:
                        add({k + y: 1}, 0, 0)
        for i in range(22):
            add({**{x: P[x, i] for x in range(k) if abs(P[x, i]) > 1e-9}, 2 * k: tr[i]}, 0, 0)
        ours = np.linalg.qr(s.D.T)[0]
        for r in s.s.roots:
            add({k + x: 1 for x in range(k) if abs(P[x] @ r) > 1e-7}, 1, np.inf)
        mono = {}
        miss = []
        for _z, (_A, _B, need, M) in self.mass.items():
            rows, cols, tot = collections.defaultdict(dict), collections.defaultdict(dict), {}
            for (i, j), w in M.items():
                w = [c for c in w if all(a in pos for a in c)]
                if not w:
                    continue
                v = n
                n += 1
                rows[i][v] = cols[j][v] = tot[v] = 1
                r = {v: 1}
                for c in w:
                    if len(c) == 1:
                        r[k + pos[c[0]]] = -1
                        continue
                    if c not in mono:
                        mono[c] = n
                        n += 1
                        for a in c:
                            add({mono[c]: 1, k + pos[a]: -1}, -np.inf, 0)
                    r[mono[c]] = -1
                add(r, -np.inf, 0)
            for r in (*rows.values(), *cols.values()):
                add(r, -np.inf, 1)
            if need > 0:
                if slack:
                    miss.append(n)
                    tot[n] = 1
                    n += 1
                if not tot:
                    return None, f"no term for {_z}"
                add(tot, need, np.inf)
        if slack:
            add({m: 1 for m in miss}, -np.inf, slack)
        for c in self.light:
            if all(a in pos for a in c):
                add({k + pos[a]: 1 for a in c}, -np.inf, len(c) - 1)
        if self.higgs and "L" in {z[0] for z in self.mass}:              # one combination with the Higgs of the top stays light: rows and columns that cover every term, one fewer than the columns
            (_, _, need, M), jh = self.mass["L", int(self.p[self.top[0]])], next(iter(self.higgs))[1]
            row, col = {}, {}
            for (i, j), w in {**M, **self.higgs}.items():
                for q, d in ((i, row), (j, col)):
                    if q not in d and not (d is col and q == jh):
                        d[q] = n
                        n += 1
                for c in w:
                    if all(a in pos for a in c):
                        q = {k + pos[a]: -1 for a in c} | {row[i]: 1}
                        if j != jh:
                            q[col[j]] = 1
                        add(q, 1 - len(c), np.inf)
            add({v: 1 for v in (*row.values(), *col.values())}, -np.inf, need)
        t0, rng = time.time(), np.random.default_rng(3)
        free = 0
        while time.time() - t0 < tl:
            A = csr_matrix((np.concatenate([list(r.values()) for r in R]).astype(float), (np.repeat(np.arange(len(R)), [len(r) for r in R]), np.concatenate([list(r) for r in R]).astype(int))), (len(R), n))
            c = np.zeros(n)
            c[k:2 * k] = 1 + .2 * rng.random(k)
            if goal:
                c[k:2 * k] -= [2. * (a in goal) for a in N]
            c[miss] = 100
            ub, integ = np.ones(n), np.zeros(n)
            integ[k:2 * k] = 1
            integ[2 * k + 1:] = 1
            for m in miss:
                ub[m] = slack
            lb = np.zeros(n)
            lb[2 * k] = 1e-3
            r = milp(c, integrality=integ, bounds=Bounds(lb, ub), constraints=LinearConstraint(A, lo, hi), options={"time_limit": max(1, tl - time.time() + t0), "mip_rel_gap": 1e6 if "FIRST" in os.environ or not miss else .1})
            if r.x is None:
                return None, "impossible" if r.status == 2 else "time"
            on = np.nonzero(r.x[k:2 * k] > .5)[0]
            null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7):]
            if len(null) == 4:
                return {"on": [N[x] for x in on], "size": r.x[on].tolist(), "xi": float(r.x[2 * k]), "D": float(abs(r.x[on] @ P[on] + r.x[2 * k] * tr).max()), "miss": float(r.x[miss].sum()) if miss else 0, "left": {str(z): int(round(r.x[v])) for z, v in zip((z for z in self.mass if self.mass[z][2] > 0), miss, strict=False) if r.x[v] > .5}}, "found"
            extra = np.linalg.svd(null - null @ ours @ ours.T)[2][0]
            add({k + x: 1 for x in range(k) if abs(P[x] @ extra) > 1e-7}, 1, np.inf)
            free += 1
        return None, "time"


def pick(S, parity):
    """(h, parity of every field); 'none' = no parity asked"""
    if parity == "none":
        return 0, np.zeros(len(S.s.w), int)
    return next((h, p) for h, p in S.good() if parity == str(h))


def parity_of_bosons(S, h):
    """broken generators with the charges of each kind, by parity"""
    from build_17 import coords, lattice_basis, par
    R = coords(lattice_basis(S.s.s.raw), np.round(S.s.s.roots @ np.linalg.lstsq(S.s.s.X, S.s.s.raw.astype(float), rcond=None)[0]).astype(int)) % 2
    pr = par(np.array([int("".join(map(str, r)), 2) for r in R.tolist()], np.int64) & h)
    rw = np.round(S.s.s.roots @ S.s.D.T).astype(int)
    S.bos = {k: {z: np.nonzero((rw == np.array(v)).all(1) & (pr == z))[0] for z in (0, 1)} for k, v in S.K.items()}
    S.eaten_by = {k: {z: len(x) for z, x in v.items()} for k, v in S.bos.items()}


def build(path, i, out, seconds, parity=None, slack=0, turn=None):
    import build_btau as bb
    import build_tau as T
    t0 = time.time()
    S = Str(path, int(i))
    cp = collections.defaultdict(list)
    for x, a in enumerate(S.fa.tolist()):
        cp[a].append(x)
    bb.exact(S.s, S.m, cp)
    G = S.good()
    if parity is None:                                                   # those that pass the gate with D = 0
        for h, p in G:
            on = S.neu[p[S.fa[S.neu]] == 0]
            sup = S.support(on)
            if sup is None or np.linalg.matrix_rank(S.X[on][sup], tol=1e-7) < 18:
                continue
            parity_of_bosons(S, h)
            T4 = S.orders(on[sup], p)
            if all(sum(rank_by(T4[z][0])[3] for z in T4 if z[0] == k) >= len(S.side(k, -1)) + S.eaten[k] - (k == "L") for k in KINDS):
                print("== parity", h, flush=True)
                build(path, i, out, seconds, str(h), slack, turn)
        return
    h, p = pick(S, parity)
    parity_of_bosons(S, h)
    print("string", i, "parity", h, "; broken generators by kind, {parity: number}", S.eaten_by, flush=True)
    for n, top in enumerate(bb.tops(S.s, T)):
        if turn is not None and n != int(turn):
            continue
        if h and (p[top[0]] or not (p[top[1]] and p[top[2]])):
            print("   top", [S.s.tag(x) for x in top], "has the wrong parity")
            continue
        print("   top (Hu, Q, u)", [(x, S.s.tag(x)) for x in top], flush=True)
        B = Builder(S, p, top, KMAX)
        cuts, keep = {c for _, c in B.cub}, Path(f"{out}.cuts{n}")            # terms already found are kept between runs
        if keep.exists():
            cuts |= set(map(tuple, json.loads(keep.read_text())))
        if os.environ.get("ALL"):
            cuts = {c for _, c in B.cub}
            six = six_terms(S, [x for x in B.E if S.fa[x] not in B.ban], [c for c in cuts if len(c) == 2])
            print("   minimal sets of values that break F = 0 with six fields", len(six), C(map(len, six)), "; seconds", round(time.time() - t0), flush=True)
            cuts |= six
            if os.environ["ALL"] == "count":
                continue
        seen = set()
        for step in range(300):
            left = float(seconds) - (time.time() - t0)
            r, msg = B.solve(cuts, left, slack=int(slack)) if left > 1 else (None, "out of time")
            if r is None:
                print("  ", msg, "after", step, "rounds,", len(cuts), "cuts; seconds", round(time.time() - t0), flush=True)
                break
            on = [x for a in r["on"] for x in cp[a]]
            V = f_terms(S, on, B.E)
            if step % 1 == 0 or not V:
                print("   round", step, "fields on", len(r["on"]), "terms that break F = 0", len(V), "pairs left", r["miss"], "; seconds", round(time.time() - t0), flush=True)
            if not V:
                r |= {"string": int(i), "parity": h, "top": list(map(int, top)), "tags": [S.s.tag(a) for a in r["on"]]}
                json.dump(r, open(out, "w"))
                print("   FOUND", {k: v for k, v in r.items() if k != "size"})
                return
            cuts |= {c for _, c in V}
            seen |= set(r["on"])
            if len(seen) <= 62:                                          # all the terms among every field used so far, at once
                cuts |= {c for _, c in f_terms(S, [x for a in seen for x in cp[a]], B.E, (5,))}
            cuts = {c for c in cuts if len(c) == 2 or not any(q in cuts for q in itertools.combinations(c, 2))}
            keep.write_text(json.dumps(sorted(cuts)))


def clash(path, i, parity, turn, seconds=40, part="all"):
    """which demand cannot live with D = F = 0 (three fields): the masses of each kind asked alone, and each kind left out; then the most pairs that can be heavy"""
    import build_btau as bb
    import build_tau as T
    S = Str(path, int(i))
    cp = collections.defaultdict(list)
    for x, a in enumerate(S.fa.tolist()):
        cp[a].append(x)
    bb.exact(S.s, S.m, cp)
    h, p = pick(S, parity)
    parity_of_bosons(S, h)
    top = bb.tops(S.s, T)[int(turn)]
    print("string", i, "parity", h, "top", [S.s.tag(x) for x in top])
    B = Builder(S, p, top, KMAX)
    cuts, full = {c for _, c in B.cub}, B.mass
    N = [a for a in B.fld if a not in B.ban and a not in B.self3]

    def ask(name, mass, **k):
        B.mass = mass
        t = time.time()
        r, msg = B.solve(cuts, float(seconds), **k)
        print("  ", name, ":", msg, "" if r is None else f"fields on {len(r['on'])}, pairs left {r['miss']}", "; seconds", round(time.time() - t), flush=True)
        return r
    print("   fields to use", len(N))
    ask("no mass asked", {})
    for z in full if part == "all" else ():
        if full[z][2] > 0:
            ask(f"only {z}", {z: full[z]})
    for z in full if part == "all" else ():
        if full[z][2] > 0:
            ask(f"all but {z}", {k: v for k, v in full.items() if k != z})
    for z in full if part[:2] == "('" else ():                           # one kind with every other one
        if z != eval(part) and full[z][2] > 0:
            ask(f"{part} with {z}", {k: v for k, v in full.items() if k in (z, eval(part))})
    r = ask("most pairs", full, slack=20)
    print("   by kind, pairs left:", r and r["left"])


UNIT, LAM = 2 * 4 * np.pi / 25 / (192 * np.pi**2), 3.16113576             # |S|^2 in M_P^2 per unit of x (x.P = - trace), 1/alpha = 25; growth of the coefficient per extra value


def resize(S, on, floor, extra=None):
    """sizes with D = 0 on the fields `on`: least sum of |S|^2 with every value above floor (in M_P); extra: a direction to push instead"""
    from scipy.optimize import linprog
    P, tr = S.s.s.X[on], S.s.s.m @ S.s.s.X
    from build_onetop import GEN1
    E = []                                                               # the parts of one join are equal
    for a, b in ((0, 2), (2, 3)):
        g = collections.defaultdict(list)
        for x, f in enumerate(on):
            if S.s.w1[f, a:b].any():
                q = np.linalg.qr(np.vstack([GEN1[a:b], S.s.G2[a:b]]).T)[0]
                g[S.s.s.nm[f], tuple((np.round(P[x] - P[x] @ q @ q.T, 3) + 0.).tolist())].append(x)
        for v in g.values():
            E += [np.eye(len(on))[v[0]] - np.eye(len(on))[y] for y in v[1:]]
    A, b = np.vstack([P.T, *E]), np.r_[-tr, np.zeros(len(E))]
    r = linprog(np.ones(len(on)), A_eq=A, b_eq=b, bounds=[(floor**2 / UNIT, None)] * len(on))
    if r.status:
        return None
    if extra is not None:
        r = linprog(extra, A_eq=A, b_eq=b, A_ub=np.ones((1, len(on))), b_ub=[1.5 * r.fun], bounds=[(floor**2 / UNIT, None)] * len(on))
    return np.sqrt(np.maximum(r.x, 0) * UNIT)


class Read:
    """masses, light fields and heavy bosons at a point"""

    def __init__(self, path, js):
        import build_btau as bb
        self.r = r = json.load(open(js))
        S = self.S = Str(path, r["string"])
        self.cp = collections.defaultdict(list)
        for x, a in enumerate(S.fa.tolist()):
            self.cp[a].append(x)
        bb.exact(S.s, S.m, self.cp)
        self.on, S.sets = r["on"], {}
        self.O = np.array([x for a in self.on for x in self.cp[a]])
        st = S.s.s
        self.rw = np.round(st.roots @ S.s.D.T).astype(int)
        self.block = {}
        for k in KINDS:
            A, B = S.side(k), S.side(k, -1)
            V = np.nonzero((self.rw == np.array(S.K[k])).all(1))[0]
            W = {(i, j): sorted(mass_terms(S, self.O, a, b, 4), key=len) for i, a in enumerate(A) for j, b in enumerate(B)}
            G = mixing(S, self.O, A, B, V)
            self.block[k] = A, B, len(V), {z: w for z, w in W.items() if w}, G

    def matrix(self, k, val, rng):
        A, B, n, W, G = self.block[k]
        M = np.zeros((len(A) + n, len(B) + n), complex)
        for (i, j), w in W.items():
            M[i, j] = sum((1 if len(c) == 1 else 2**.5 * LAM ** (len(c) - 1)) * np.prod([val[a] for a in c]) * np.exp(2j * np.pi * rng.random()) for c in w)
        for i, j, a in G:
            M[i, j] += val[a]
        return M

    def masses(self, val, seeds=25):
        """{kind: singular values in g_st M_P, middle of the random phases}"""
        rng, out = np.random.default_rng(1), {}
        for k in KINDS:
            out[k] = np.median([np.linalg.svd(self.matrix(k, val, rng), compute_uv=False) for _ in range(seeds)], 0)
        return out

    def bosons(self, val):
        """masses of the broken generators in g_st M_P: colour and weak ones of the join, and the rest by kind"""
        P = self.S.s.s.X[self.on]
        s2 = np.array([val[a] for a in self.on]) ** 2
        return [(tuple(w), float(np.sqrt(((P @ r) ** 2 @ s2) / 2))) for w, r in zip(self.rw.tolist(), self.S.s.s.roots, strict=True)]


def read(path, js, floors="0.01,0.02,0.03"):
    R = Read(path, js)
    S, s = R.S, R.S.s
    top = R.r["top"]
    print("string", R.r["string"], "fields on", len(R.on), [(a, s.tag(a)) for a in R.on])
    print("rank of the charges", np.linalg.matrix_rank(s.s.X[R.on]), "; terms that break F = 0 up to six fields", len(f_terms(S, R.O, S.neu)))
    for fl in map(float, floors.split(",")):
        v = resize(S, R.on, fl)
        if v is None:
            print("   values above", fl, ": no D = 0")
            continue
        val = dict(zip(R.on, v.tolist(), strict=True))
        m = R.masses(val)
        print("   values above", fl, "M_P: from", v.min().round(3), "to", v.max().round(3))
        for k, x in m.items():
            A, B, n, _, _ = R.block[k]
            print("     ", k, "fields", len(A), "mirrors", len(B), "bosons", n, "; masses / g_st M_P", " ".join(f"{y:.1e}" for y in x))
        b = R.bosons(val)
        inv = {tuple(z): k for k, z in S.K.items()}
        print("      heavy bosons / g_st M_P by kind", {n: [round(x, 3) for w, x in b if inv.get(w, "colour" if any(w[:2]) and not w[2] and not w[3] else "weak" if abs(w[2]) == 2 else "neutral" if not any(w) else "") == n][:8] for n in ("Q", "u", "d", "L", "e", "colour", "weak", "neutral")})
    light = {}
    rng = np.random.default_rng(5)
    for k in KINDS:                                                      # what stays light
        A, B, n, _, _ = R.block[k]
        u, q, _ = np.linalg.svd(R.matrix(k, val, rng))
        N = u[:, int((q > 1e-9 * q[0]).sum()):]
        light[k] = A, N[:len(A)]
        w = (abs(N[:len(A)]) ** 2).sum(1)
        print("   light", k, N.shape[1], ":", {int(S.fa[a]): round(float(x), 2) for a, x in zip(A, w, strict=True) if x > .02})
    print("   the top: Q", top[1], "u", top[2], "Higgs", top[0], "; mirror row of the Higgs has a mass term:", any(S.fa[R.block["L"][1][j]] == partner(S, top[0]) for _, j in R.block["L"][3]))


def close(S, on, fixed, kmax):
    """{number of values: sets (with repetition) of the copies `on`} that close an exact term with the copies `fixed`"""
    D, N, h, f = S.m.D.reshape(len(S.fa), 9), np.repeat(S.m.N, 3, 1), S.h, list(fixed)
    out = {0: [()] if (S.m.raw[f].sum(0) == 0).all() and S.m.right(f) else []}
    for k in range(1, kmax + 1):
        if ("c", k) not in S.sets:
            A = np.array(list(itertools.combinations_with_replacement(on, k)), np.int32)
            H = h[A].sum(1)
            o = np.argsort(H, kind="stable")
            S.sets["c", k] = H[o], A[o]
        H, A = S.sets["c", k]
        t = -h[f].sum()
        c = A[np.searchsorted(H, t, "left"):np.searchsorted(H, t, "right")]
        v = D[f].sum(0) + D[c].sum(1) - 1 + N[f].sum(0) + N[c].sum(1)
        out[k] = [tuple(S.fa[x].tolist()) for x in c[((v % 3 == 0) & (v >= 0)).all(1)]]
    return out


def couple(path, js, floor="0.05", kmax=3):
    """three-field couplings among the light fields with 0 to kmax values: up masses, Q d L and L L e (bottom, tau and lepton breaking, not told apart here), u d d"""
    R = Read(path, js)
    S = R.S
    m, rng = S.m, np.random.default_rng(5)
    v = resize(S, R.on, float(floor))
    val = dict(zip(R.on, v.tolist(), strict=True))
    mixing(S, [], [], [], [])
    light = {}
    for k in KINDS:
        A, B, n, _, _ = R.block[k]
        u, q, _ = np.linalg.svd(R.matrix(k, val, rng))
        light[k] = A, u[:, int((q > 1e-9 * q[0]).sum()):][:len(A)]
    light["Hu"] = np.nonzero(S.fa == R.r["top"][0])[0], np.ones((1, 1))

    def turn(k, w):
        """the same light fields in another colour or weak component"""
        A, N = light[k]
        w, B = np.array(w), []
        for a in A:
            d = w - S.w[a]
            c = {int(a)} if not d.any() else {S.right.get(((m.raw[a] + S.raw[q]).tobytes(), m.D[a].tobytes(), m.N[a].tobytes())) for q in np.nonzero((R.rw == d).all(1))[0]} - {None}
            assert len(c) == 1, (k, w, a, c)
            B.append(c.pop())
        return B, N
    ops = {"up masses Q u Hu": (("Q", (1, 0, 1, 1)), ("u", (-1, 0, 0, -4)), ("Hu", (0, 0, -1, 3))), "Q d L": (("Q", (1, 0, -1, 1)), ("d", (-1, 0, 0, 2)), ("L", (0, 0, 1, -3))),
           "L L e": (("L", (0, 0, 1, -3)), ("L", (0, 0, -1, -3)), ("e", (0, 0, 0, 6))), "u d d": (("u", (-1, 0, 0, -4)), ("d", (1, -1, 0, 2)), ("d", (0, 1, 0, 2)))}
    print("values above", floor, "; light fields", {k: x[1].shape[1] for k, x in light.items()})
    for nm, op in ops.items():
        f = [turn(k, w) for k, w in op]
        for k in range(int(kmax) + 1):
            T, n = np.zeros([len(x[0]) for x in f], complex), 0
            for ijk in itertools.product(*(range(len(x[0])) for x in f)):
                if all((abs(x[1][i]) > 1e-6).any() for x, i in zip(f, ijk, strict=True)):
                    w = close(S, R.O, [x[0][i] for x, i in zip(f, ijk, strict=True)], int(kmax))[k]
                    n += len(w)
                    T[ijk] = sum((2**.5 * LAM ** k if k else 1) * np.prod([val[a] for a in c]) * np.exp(2j * np.pi * rng.random()) for c in w)
            T = np.einsum("abc,ai,bj,ck->ijk", T, *(x[1].conj() for x in f))
            sv = [np.linalg.svd(T[:, :, z], compute_uv=False).round(5).tolist() for z in range(T.shape[2])] if nm != "u d d" else ""
            print("  ", nm, "; values", k, "; terms", n, "; largest coupling / g_st", f"{abs(T).max():.1e}", "; masses for each light third field" if sv else "", sv, flush=True)


def content(R, val):
    """[(mass in M_P without g_st, name)] of the extra pairs and of the heavy bosons (V + kind, octet, triplet)"""
    m, bos, S = R.masses(val), R.bosons(val), R.S
    out = []
    for k in KINDS:
        x = [float(y) for y in m[k] if y > 1e-13]
        for w, mv in bos:
            if w == tuple(S.K[k]):
                for _ in (0, 1):                                         # two of the masses of the matrix are those of the gaugino of this boson
                    x.pop(int(np.argmin(abs(np.log(np.array(x) / mv)))))
                out.append((mv, "V" + k))
        out += [(y, k) for y in x]
    out.append((float(np.exp(np.mean([np.log(y) for w, y in bos if any(w[:2]) and not w[2] and not w[3]]))), "octet"))
    out.append((float(np.exp(np.mean([np.log(y) for w, y in bos if w in ((0, 0, 2, 0), (0, 0, -2, 0))]))), "triplet"))
    return out


def meet(items, ms):
    """measured couplings taken up with these particles: (1/alpha_1, 2, 3 at the string scale, string scale, needed y_b/y_tau, y_t/(sqrt2 g))"""
    import build_btau_mix as bm
    import build_topbottom as tb
    for k, z in list(bm.SU.items()):
        if len(k) == 1:
            bm.SU["V" + k], bm.CAS["V" + k] = tuple(-2 * x for x in z), (0, 0, 0)
    bm.SU |= {"octet": (0, 0, -6), "triplet": (0, -4, 0)}
    bm.CAS |= {"octet": (0, 0, 0), "triplet": (0, 0, 0)}
    if ms not in meet.start:
        tb.LAST.clear()
        tan, _ = tb.share_from_higgs(2**.5, ms)
        be, z = np.arctan(tan), tb.match(tb.MT, ms, tb.A3, tb.MB)
        meet.start[ms] = np.r_[z[:3], z[3] / np.sin(be), z[4:6] / np.cos(be)]
    g, MP = .7, 2.435e18
    for _ in range(12):
        gs, z, t, on = 2**.5 * g, meet.start[ms], np.log(ms), C()
        MS = 5.27e17 * gs
        for m, k in [*sorted((max(x * gs * MP, ms), k) for x, k in items if x * gs * MP < MS), (MS, None)]:
            if np.log(m) > t + 1e-9:
                z, t2 = bm.climb(z, t, np.log(m), on)
                if t2 < np.log(m) - 1e-6:
                    return None, float(np.exp(t2)), None, None
                t = np.log(m)
            on[k] += 1
        new = float(np.mean(z[1:3]))
        if abs(new - g) < 1e-5:
            break
        g = new
    return 4 * np.pi / z[:3] ** 2, MS, z[4] / z[5], z[3] / (2**.5 * g)


meet.start = {}


def forces(path, js, floors="0.02,0.03,0.05"):
    R = Read(path, js)
    for fl in map(float, floors.split(",")):
        v = resize(R.S, R.on, fl)
        if v is None:
            continue
        it = content(R, dict(zip(R.on, v.tolist(), strict=True)))
        gm = 2.435e18
        print("values above", fl, "; lightest pairs in GeV:", [(k, f"{m * gm:.0e}") for m, k in sorted(it)[:6]])
        for ms in (1e6, 1e7, 1e8):
            a, M, r, y = meet(it, ms)
            print(f"   superpartners {ms:.0e}:", f"blows up at {M:.1e}" if a is None else f"string {M:.2e} GeV, 1/alpha 1, 2, 3 there {np.round(a, 2)}, spread {max(a) - min(a):.1f}; needed bottom/tau {r:.3f}; y_t / (sqrt2 g) {y:.2f}", flush=True)
    for ms in (1e6, 1e8):
        a, M, _, _ = meet([], ms)
        print(f"   only our particles, superpartners {ms:.0e}: 1/alpha {np.round(a, 2)} at {M:.2e}")


def each(path, i, parity="none"):
    S = Str(path, int(i))
    h, p = pick(S, parity)
    parity_of_bosons(S, h)
    s, E, tot, first = S.s, S.neu[p[S.fa[S.neu]] == 0], collections.defaultdict(C), C()
    f1 = {}
    for k in KINDS:
        A, B = S.side(k), S.side(k, -1)
        S.sets = {}
        for (x, a), (y, b) in itertools.product(enumerate(A), enumerate(B)):
            for c in mass_terms(S, E, a, b, 1):
                f1.setdefault((c[0], k), np.zeros((len(A), len(B))))[x, y] = np.random.default_rng([x, y]).uniform(.5, 1.5)
    for f in sorted(set(S.fa[E].tolist())):
        r = {k: int(np.linalg.matrix_rank(f1[f, k])) for k in KINDS if (f, k) in f1}
        colour = r.get("Q", 0) + r.get("u", 0) + r.get("d", 0)
        cl = "plane" if s.U[f] else s.s.nm[f]
        tot[cl]["coloured pairs", colour] += 1
        tot[cl]["all pairs", sum(r.values())] += 1
        first["values"] += 1
        for k, n in r.items():
            first[k] = max(first[k], n)
    print("string", i, "parity", parity, "; values", first.pop("values"), "; most pairs of one kind that one value marries", dict(first))
    for cl, c in tot.items():
        print("   ", cl, ": coloured pairs per value {pairs: values}", {n: v for (w, n), v in sorted(c.items()) if w == "coloured pairs"}, "; all pairs", {n: v for (w, n), v in sorted(c.items()) if w == "all pairs"})


def gate(path, *which):
    for i in map(int, which):
        t0 = time.time()
        S = Str(path, i)
        G = S.good()
        need = {k: len(S.side(k, -1)) + S.eaten[k] - (k == "L") for k in KINDS}
        print("string", i, "; neutral copies", len(S.neu), "; mirrors", {k: len(S.side(k, -1)) for k in KINDS}, "; heavy bosons with the charges of a pair", S.eaten, "; rows to marry (mirrors and bosons, one Higgs left out)", need, "; parities with three odd families", len(G), "; seconds", round(time.time() - t0), flush=True)
        seen = C()
        for h, p in [(None, None), *G]:
            on = S.neu if p is None else S.neu[p[S.fa[S.neu]] == 0]
            sup = S.support(on)
            if sup is None or np.linalg.matrix_rank(S.X[on][sup], tol=1e-7) < 18:
                seen["no D = 0 with only our forces"] += 1
                continue
            parity_of_bosons(S, h or 0)
            T = S.orders(on[sup], p)
            r = {k: np.sum([rank_by(T[z][0]) for z in T if z[0] == k], 0) for k in KINDS}
            miss = {k: [int(max(0, need[k] - x)) for x in r[k]] for k in KINDS}
            key = (len(on), int(sup.sum()), str({k: v for k, v in miss.items()}))
            seen[key] += 1
            if seen[key] == 1:
                print("  ", "no parity" if p is None else f"parity {h}", "; fields that can be on", len(on), "of which D = 0 allows", int(sup.sum()), "; pairs still light with up to 1, 2, 3, 4 values", {k: v for k, v in miss.items() if v[0]} or "none", "PASSES" if not any(v[3] for v in miss.values()) else "", "; seconds", round(time.time() - t0), flush=True)
        print("   how many parities of each kind:", [(k if isinstance(k, str) else k[:2], n) for k, n in seen.items()], flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

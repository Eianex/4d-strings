# ruff: noqa: E501, E741
r"""CORE-77: does M60 = N(A7^2 D5^2) [8,6,9,24] (order-3 turn alone) replace M56?  (report core-charm60.md, R12260 to R12279)

First: python core_third.py build (CORE_TMP = scratch folder), which writes strings.pkl.  Then, in this order:
  vacuum      the four-field coefficients of W (exponents, exact value 2.23526) and the stored points A = flatq_6, B = flatp_0 of core_third.json solved again with them, D = F = 0 refined in 70 digits
  charm       the terms of the second up quark: exact zeros (relabelling of the points; F = 0) and the 8-field coefficient of the Higgs mass term that gives the charm; Monte Carlo
  mix         charm / top through that term at A and at points with the same D = F = 0 where charm / top is chosen
  matter      every term up to 8 values of up, down, lepton and H_u L couplings at A and B: those whose hidden invariants vanish in the vacuum are removed; sizes
  halves      the particles of charge +-1/2, baryon number, their bindings
Engine: free-field vertices of the order-3 turn on E6 = SU(3)^3; dZ_i = 3^(-1/2) sum_a exp(-i (w_a, w_(a+i), w_(a+2i)) X), unit norm.
Sizes: a term with n fields weighs mu_n eta^(n-3) x (values), eta = g / 2 pi.
"""
import collections
import itertools
import json
import pickle
import sys
from pathlib import Path

import core_third as T
import higher_couplings_mc as mc
import mpmath as mp
import numpy as np
import scipy.optimize as so
from asym_planes2_tensors import EPS, C
from core_ratio56 import A0, Tree
from m30_values import integer_basis

W3 = np.array([[2**-.5, 6**-.5], [-2**-.5, 6**-.5], [0, -2 * 6**-.5]])      # weights of the 3 of SU(3)
MU4 = A0 / 2 / np.pi / 3**.5                                             # four fields: 2.23526
MU8 = (A0 / 2 / np.pi)**5 / 3**3.5                                       # eight fields: 18.60, closed form read from the number
ETA = lambda x: (4 * np.pi / x)**.5 / 2 / np.pi                          # noqa: E731
POINTS = {"A": "flatq_6", "B": "flatp_0"}
DATA = Path(__file__).resolve().parent.parent / "data"


class Third:
    """all fields (component, copy) of a string with the order-3 turn, as exponentials; interface of the engine of core_ratio56.Tree"""

    def __init__(self, P, cl, gauge):
        self.np = NP = P.shape[1]
        w = np.zeros((3, 3, 6))
        for g, a in itertools.product(range(3), repeat=2):
            w[g, a, 2 * g:2 * g + 2] = W3[a]

        def row(P=None, r=np.zeros(6), sp=(0, 0), h=(0, 0, 0), g=0.):
            return np.r_[np.zeros(NP) if P is None else P, r, sp, h, g]
        f = [(P[i], np.zeros(6) if cl[i] < 0 else w[cl[i], c], np.eye(3)[c] if cl[i] < 0 else np.full(3, 1 / 3)) for i in range(len(P)) for c in range(3)]
        self.fp = np.array([row(p, r, (.5, .5), h - .5, -.5) for p, r, h in f])
        self.fm = np.array([row(p, r, (-.5, -.5), h - .5, -.5) for p, r, h in f])
        self.b1 = np.array([row(p, r, h=h, g=-1) for p, r, h in f])
        self.d = np.r_[np.ones(NP), -np.ones(11), 1.]
        self.pc = [(i, a, row(r=-(w[0, a] + w[1, (a + i) % 3] + w[2, (a + 2 * i) % 3]), h=-np.eye(3)[i], g=1)) for i in range(3) for a in range(3)]
        self.C = {(i, a): 3**-.5 for i, a, _ in self.pc}
        self.gauge = np.array([row(x) for x in gauge])
        b = integer_basis(np.vstack([self.fp, self.fm, self.b1, np.array([x[2] for x in self.pc]), self.gauge]))[1]
        G = (b * self.d) @ b.T
        assert np.abs(G - G.round()).max() < 1e-5, "vertices not mutually local"
        G = G.round().astype(np.int64)
        o = np.diag(G)
        self.B = np.tril(G + np.outer(o, o), -1) % 2 + np.diag((o * (o + 1) // 2) % 2)
        self.pinv = np.linalg.pinv(b)

    def co(self, x):
        y = np.atleast_2d(x) @ self.pinv
        assert np.abs(y - y.round()).max() < 1e-4
        return y.round().astype(np.int64)

    def eps(self, a, b):
        return 1 - 2 * int(a @ self.B @ b % 2)


class Case:
    """M60: fields, engine and points"""

    def __init__(self):
        self.N = N = T.Neutral()
        T.tensors(N)
        self.base, self.P, self.cl = N.val, N.s["P"], N.s["cl"]
        self.q = Third(self.P, self.cl, N.s["roots"])
        self.t, self.a = Tree(self.q), T.at(N.s, N.r)
        self.own = {i: m["mem"] for m in N.ms for i in m["mem"]}
        self.mult = {i: k for k, m in enumerate(N.ms) for i in m["mem"]}
        self.sm = np.vstack([N.r["c"], N.r["w"]])
        self.pr = np.eye(self.P.shape[1]) - np.linalg.pinv(self.sm) @ self.sm
        self.name = {v: k for k, v in T.NAMES.items()}

    def f(self, s, c, k):
        """field (number, copy) of component c of a neutral multiplet"""
        return self.N.w[self.N.find(self.name[s], c)][1], k

    def close(self, f, nm=3):
        """matter components chosen so that all left charges add to zero"""
        op = [[j for j in self.own[i] if np.abs((self.P[j] - self.P[i]) @ self.pr).max() < 1e-6] for i, _ in f[:nm]]
        for z in itertools.product(*op):
            g = [(j, c) for j, (_, c) in zip(z, f, strict=False)] + list(f[nm:])
            if np.abs(sum(self.P[i] for i, _ in g)).max() < 1e-6:
                return g
        return None

    def stored(self, n):
        d = json.loads((DATA / "core_third.json").read_text())[POINTS[n]]
        return {(self.N.find(self.name[a], c), k): v for a, c, k, v in d["values [multiplet, component, copy, value]"]}

    def point(self, n, x=12):
        return pickle.load(open(T.TMP / f"charm60_{n}_{x}.pkl", "rb"))

    # vacuum equations ------------------------------------------------------------------------------------------------
    def equations(self, var):
        """F: [[(sign, four fields?, indices)]] for every neutral field, on or off; D of the hidden roots: [[(sign, i, j)]]"""
        N, ix, e = self.N, {f: i for i, f in enumerate(var)}, collections.defaultdict(list)
        for t, c in self.base:
            for z in range(len(t)):
                r = t[:z] + t[z + 1:]
                if all(f in ix for f in r):
                    e[t[z]].append((round(c), len(t) == 4, [ix[f] for f in r]))
        rt = [[(round(T.element(N, b, i, j)), ix[i, q], ix[j, q]) for i, j in l for q in range(3) if (i, q) in ix and (j, q) in ix] for b, l in T.lines(N)]
        return list(e.values()), [r for r in rt if r]

    def solve(self, X, k, extra=None):
        """nearest point with D = 0 (all hidden generators) and F = 0 up to four fields; extra: function {field: value} -> list that must vanish"""
        N, var = self.N, list(X)
        eq, rt = self.equations(var)
        V, D0 = np.array([N.P[i] for i, _ in var]), N.anom / 12

        n, R, c, J = len(var), [], [], []
        for a, l in enumerate(eq):
            for s, q, z in l:
                R.append(a)
                c.append(s * (k if q else 1))
                J.append(z + [n] * (3 - len(z)))
        R, c, J = np.array(R), np.array(c, float), np.array(J)
        r2 = np.array([(a, s, i, j) for a, l in enumerate(rt) for s, i, j in l]).reshape(-1, 4)

        def res(y):
            w = np.r_[y, 1.]
            o = np.r_[np.bincount(R, c * w[J].prod(1), minlength=len(eq)), V.T @ y**2 + D0, np.bincount(r2[:, 0], r2[:, 1] * y[r2[:, 2]] * y[r2[:, 3]], minlength=len(rt))]
            return np.r_[o, extra(dict(zip(var, y, strict=True)))] if extra else o

        def jac(y):
            w, A, K = np.r_[y, 1.], np.zeros((len(eq), n + 1)), np.zeros((len(rt), n))
            for b in range(3):
                np.add.at(A, (R, J[:, b]), c * w[J[:, [z for z in range(3) if z != b]]].prod(1))
            np.add.at(K, (r2[:, 0], r2[:, 2]), r2[:, 1] * y[r2[:, 3]])
            np.add.at(K, (r2[:, 0], r2[:, 3]), r2[:, 1] * y[r2[:, 2]])
            o = np.vstack([A[:, :n], 2 * V.T * y, K])
            if extra:
                f0, h = np.array(extra(dict(zip(var, y, strict=True)))), 1e-7
                o = np.vstack([o, np.array([(np.array(extra(dict(zip(var, y + h * np.eye(n)[b], strict=True)))) - f0) / h for b in range(n)]).T])
            return o
        x0 = np.array([X[f] for f in var])
        q = so.least_squares(res, x0, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
        return {f: float(z) for f, z in zip(var, q.x, strict=True)}, np.abs(res(x0)).max(), np.abs(res(q.x)).max(), float(np.linalg.norm(q.x - x0))

    def refine(self, X, x=12, steps=5):
        """sum of the squares of all D and F after each Newton step, 70 digits"""
        mp.mp.dps = 70
        N, var = self.N, list(X)
        k = (mp.gamma(mp.mpf(1) / 3) / mp.gamma(mp.mpf(2) / 3))**3 / 2 / mp.sqrt(3) * mp.sqrt(4 * mp.pi / x) / 2 / mp.pi
        eq, rt = self.equations(var)
        c = integer_basis(np.vstack([[N.P[i] for i, _ in var], N.anom]))[0]
        y, n, out = [mp.mpf(X[f]) for f in var], len(var), []
        for _ in range(steps):
            r = [mp.fsum(s * (k if q else 1) * mp.fprod(y[i] for i in z) for s, q, z in l) for l in eq]
            r += [mp.fsum(int(c[i, j]) * y[i]**2 for i in range(n)) + mp.mpf(int(c[n, j])) / 12 for j in range(c.shape[1])]
            r += [mp.fsum(s * y[i] * y[j] for s, i, j in l) for l in rt]
            out.append(mp.nstr(mp.fsum(z * z for z in r), 2))
            v, J = np.array([float(z) for z in y]), np.zeros((len(r), n))
            for a, l in enumerate(eq):
                for s, q, z in l:
                    for b in range(len(z)):
                        J[a, z[b]] += s * (float(k) if q else 1) * np.prod(v[[i for m, i in enumerate(z) if m != b]])
            for j in range(c.shape[1]):
                J[len(eq) + j] = 2 * c[:n, j] * v
            for a, l in enumerate(rt, len(eq) + c.shape[1]):
                for s, i, j in l:
                    J[a, i] += s * v[j]
                    J[a, j] += s * v[i]
            m = max(abs(z) for z in r)
            d = np.linalg.pinv(J, rcond=1e-9) @ np.array([float(z / m) for z in r])
            y = [p - m * mp.mpf(float(b)) for p, b in zip(y, d, strict=True)]
        return out, np.linalg.matrix_rank(J, tol=1e-7), n

    # masses with two values ----------------------------------------------------------------------------------------------
    def quad(self, X, rows, cols):
        P, cl, N, M = self.P, self.cl, self.N, np.zeros((3 * len(rows), 3 * len(cols)))
        A = [(f, v) for f, v in X.items() if abs(v) > 1e-6]
        for (u, i), (w, j) in itertools.product(enumerate(rows), enumerate(cols)):
            q = (P[i] + P[j]) @ self.pr
            for (f, x), (h, y) in itertools.combinations(A, 2):
                if np.abs(q + N.P[f[0]] + N.P[h[0]]).max() > 1e-3:
                    continue
                for ci, cj in itertools.product(range(3), repeat=2):
                    e = sorted([(int(cl[i]), ci), (int(cl[j]), cj), (int(N.cl[f[0]]), f[1]), (int(N.cl[h[0]]), h[1])])
                    if [z for z, _ in e] == [-1, 0, 1, 2]:
                        M[3 * u + ci, 3 * w + cj] += x * y * C[tuple(z for _, z in e)]
        return M

    def monomials(self, X, ext, deg, cut=.02):
        """all products of `deg` values allowed by the charges and by the exact right-moving rule in front of ext: [(value, fields)]"""
        from asym_planes2_orders import Orders
        N, on = self.N, [f for f, v in sorted(X.items()) if abs(v) > cut]
        if getattr(self, "on", None) != on:
            self.on, self.half, self.right = on, {}, {}
            self.o = Orders([(N.P[i], int(N.cl[i]), c) for i, c in on], 9)
            self.key = np.random.default_rng(0).normal(size=self.P.shape[1])
        o, n = self.o, len(on)
        p = sum(self.P[i] for i, _ in ext) @ self.pr
        if np.abs(p - (p @ o.B.T) @ o.B).max() > 1e-6:
            return []
        for h in (deg // 2, deg - deg // 2):
            if h not in self.half:
                t = list(itertools.combinations_with_replacement(range(n), h))
                t = np.array(t, dtype=np.int16).reshape(len(t), h)
                v = (np.array([N.P[i] for i, _ in on]) @ self.key)[t].sum(1)
                k = np.argsort(v)
                self.half[h] = t[k], v[k]
        (a, x), (b, y) = self.half[deg // 2], self.half[deg - deg // 2]
        lo, hi = np.searchsorted(x, -p @ self.key - y - 1e-7), np.searchsorted(x, -p @ self.key - y + 1e-7)
        seen = {tuple(sorted((*a[k].tolist(), *b[m].tolist()))) for m in np.flatnonzero(hi > lo) for k in range(lo[m], hi[m])}
        z0 = np.zeros(12)
        for i, c in ext:
            k = int(self.cl[i])
            if k < 0:
                z0[9 + c] += 1
            else:
                z0[3 * k + c] += 1
                z0[9:] += 1 / 3
        z0[9:] -= 1
        out = []
        for t in sorted(seen):
            z = -z0 - o.A[o.o:, :n] @ np.bincount(t, minlength=n)
            k = tuple(np.round(3 * z).astype(int).tolist())
            if k not in self.right:
                self.right[k] = so.milp(np.zeros(12), constraints=[so.LinearConstraint(o.A[o.o:, n:], z - 1e-6, z + 1e-6)], integrality=np.ones(12), bounds=so.Bounds(np.r_[np.zeros(9), np.full(3, -40)], np.r_[np.full(9, 20), np.full(3, 40)])).x is not None
            if self.right[k]:
                assert np.abs(p + sum(N.P[on[i][0]] for i in t)).max() < 1e-4
                out.append((float(np.prod([X[on[i]] for i in t])), tuple(on[i] for i in t)))
        return out

    def invariants(self, X, ext, mono, vector=False):
        """largest value in the vacuum of the hidden-group invariants of ext x (monomials), one entry per content (multiplet, copy); an invariant is normalised by its largest coefficient"""
        N, P, q = self.N, self.P, self.q
        if not hasattr(self, "rt"):
            our = np.vstack([self.sm, N.r["Y"]])
            hid = [i for i, (n_, s) in enumerate(N.s["al"]) if np.abs(np.asarray(s) @ our.T).max() < 1e-6]
            self.rt = [s * r for i in hid for r in np.asarray(N.s["al"][i][1]) for s in (1, -1)]
            self.look = {}
            for m in N.ms:
                for i in m["mem"]:
                    self.look[self.mult[i], tuple(np.round(P[i], 3) + 0.)] = i
            self.cof = q.co(q.b1)
            z = np.zeros(q.b1.shape[1] - q.np)
            self.act = []
            for r in self.rt:
                cr, d = q.co(np.r_[r, z])[0], {}
                for i in range(len(P)):
                    j = self.look.get((self.mult[i], tuple(np.round(P[i] - r, 3) + 0.)))     # delta x_i = eps x_j, weight i = weight j + root
                    if j is not None:
                        d[i] = j, q.eps(cr, self.cof[3 * j])
                self.act.append(d)
            # signs that take the basis of core_third (T.element, in which the values are written) to the basis of the cocycle
            pos, self.sg = {f: k for k, (_, f) in enumerate(N.w)}, {}
            for m in {m for m, _ in N.w}:
                todo = [N.ms[m]["mem"][0]]
                self.sg[todo[0]] = 1
                while todo:
                    j = todo.pop()
                    for r, d in zip(self.rt[::2], self.act[::2], strict=True):
                        for i, (h, e) in d.items():
                            if j in (i, h) and i in pos and self.mult[i] == m:
                                o, x = h if j == i else i, self.sg[j] * e * round(T.element(N, r, pos[h], pos[i]))
                                assert self.sg.get(o, x) == x, "signs"
                                if o not in self.sg:
                                    self.sg[o] = x
                                    todo.append(o)
        cont = collections.defaultdict(list)
        for v, m in mono:
            cont[tuple(sorted((N.w[i][0], c) for i, c in m))].append((v, m))
        out = {}
        for k, l in cont.items():
            start = tuple(sorted(((N.w[i][1], c) for i, c in l[0][1]), key=lambda z: (self.mult[z[0]], z[1], z[0])))
            e0 = tuple(self.close(list(ext) + list(start), len(ext))[:len(ext)])
            legs = [self.own[i] for i, _ in e0] + [self.own[i] for i, _ in start]
            cp = [c for _, c in e0] + [c for _, c in start]
            n0, tot = len(ext), []

            def rec(s, p, legs=legs, tot=tot, cp=cp, n0=n0):
                if len(s) == len(legs):
                    if np.abs(p).max() < 1e-6:
                        tot.append((tuple(zip(s[:n0], cp[:n0], strict=True)), tuple(sorted(zip(s[n0:], cp[n0:], strict=True)))))
                    return
                for i in legs[len(s)]:
                    if len(s) > n0 and i < s[-1] and same[len(s)]:       # equal fields commute
                        continue
                    if len(s) < n0 and np.abs((P[i] - P[legs_e[len(s)]]) @ self.sm.T).max() > 1e-6:
                        continue                                         # colour and weak components of the matter fields stay fixed
                    rec([*s, i], p + P[i])
            legs_e = [i for i, _ in e0]
            same = [z > n0 and legs[z] is legs[z - 1] and cp[z] == cp[z - 1] for z in range(len(legs))]
            size = np.prod([float(len(x)) for x in legs[n0:]])
            if size > 1e6:
                out[k] = None if vector else float("nan"), len(l)
                continue
            rec([], np.zeros(P.shape[1]))
            ix = {m: i for i, m in enumerate(dict.fromkeys(tot))}
            rows = []
            for d in self.act:
                R = collections.defaultdict(lambda: collections.defaultdict(float))
                for (e, m), i in ix.items():
                    al = list(e) + list(m)
                    for z, (f, c) in enumerate(al):
                        if f in d:
                            j, s = d[f]
                            y = al[:z] + [(j, c)] + al[z + 1:]
                            R[tuple(y[:n0]), tuple(sorted(y[n0:]))][i] += s
                rows += [dict(v) for v in R.values()]
            M = np.zeros((len(rows), len(ix)))
            for a, r in enumerate(rows):
                for i, v in r.items():
                    M[a, i] = v
            w, vh = np.linalg.eigh(M.T @ M)
            K = vh[:, w < 1e-8].T
            val = np.zeros(len(ix))
            for v, m in l:
                j = ix.get((e0, tuple(sorted((N.w[i][1], c) for i, c in m))))
                if j is not None:
                    val[j] = v * np.prod([self.sg[N.w[i][1]] for i, _ in m])
            r = K @ val / max(np.abs(K).max(), 1e-9) if len(K) else np.zeros(0)
            out[k] = (r.tolist() if vector else float(np.linalg.norm(r))), len(l)
        return out


def vacuum():
    S = Case()
    N = S.N
    e = collections.Counter()
    for t, _ in S.base:
        if len(t) == 4:
            e[tuple(sorted(round(float(N.P[t[0][0]] @ N.P[t[b][0]]), 3) for b in (1, 2, 3)))] += 1
    print("terms of four fields, products of the left charges of the plane field with the others:", dict(e))
    w = collections.Counter()
    for t, _ in S.base:
        if len(t) == 4:
            p = S.t.pieces([3 * N.w[i][1] + c for i, c in t])
            w[len(p), tuple(round(float(abs(x)), 5) for x in p.values())] += 1
    print("pieces and weights of their integrals (one piece, 3^(-1/2)):", dict(w))
    t = next(t for t, _ in S.base if len(t) == 4)
    print("one of them by Monte Carlo: %.4f +- %.4f" % S.t.mu([3 * N.w[i][1] + c for i, c in t]), "; closed form A0 / (2 pi sqrt 3) =", round(MU4, 5), "; core-third used", round(A0 / 2 / np.pi / 6**.5, 5), "for the top and 1 for the vacuum")
    for n in POINTS:
        X = S.stored(n)
        for x in (8, 12, 16):
            Y, a, b, m = S.solve(X, MU4 * ETA(x))
            pickle.dump(Y, open(T.TMP / f"charm60_{n}_{x}.pkl", "wb"))
            phi = Y[N.find(28, 0), 0]
            print(f"point {n}, 1/alpha {x}: ratio of four to three fields {MU4 * ETA(x):.4f}; error of the stored values {a:.1e}, after solving {b:.0e}, moved {m:.2f}; free hidden generators {T.unbroken(N, Y)[0]}; H_u L {np.linalg.svd(S.quad(Y, S.a['Hu'], S.a['L']))[1].round(3)}; ~d d {np.linalg.svd(S.quad(Y, S.a['~d'], S.a['d']))[1].round(2)}; top {MU4 * ETA(x) * 2 * np.pi * ETA(x) * abs(phi):.2f}", flush=True)
            if x == 12:
                o, r, nv = S.refine(Y)
                print("   70 digits: sum of squares", o, "; rank", r, "of", nv, "values", flush=True)


def orbit(p, n):
    """weights of the pieces added over the relabellings of the points that keep the left exponents: {} = the coefficient is zero by symmetry"""
    PP, out = list(itertools.combinations(range(n), 2)), {}
    for (L, R), w in p.items():
        l, r, perms = np.zeros((n, n), int), np.zeros((n, n), int), []
        for (i, j), x, y in zip(PP, L, R, strict=True):
            l[i, j] = l[j, i] = x
            r[i, j] = r[j, i] = y

        def rec(s, l=l, perms=perms):
            if len(s) == n:
                perms.append(tuple(s))
                return
            for c in range(n):
                if c not in s and all(l[c, s[i]] == l[len(s), i] for i in range(len(s))):
                    rec([*s, c])
        rec([])
        im = collections.defaultdict(set)
        for s in perms:
            sg = 1
            for i, j in PP:
                if s[i] > s[j]:
                    sg *= (-1)**round((l[i, j] - r[s[i], s[j]]) / 12)
            im[tuple(r[s[i], s[j]] for i, j in PP)].add(sg)
        k = min(im)
        if len(im[k]) == 1:
            out[k] = out.get(k, 0) + w * next(iter(im[k]))
    return {k: v for k, v in out.items() if abs(v) > 1e-9}


def family(S):
    a, H, ph = S.a, S.a["Hu"], S.f("phi", 0, 0)
    Q, u = a["Q"][0], a["u"][0]
    return {"Q@0 u@1 H1@1 phi phi B@1 X@1 G''@0": S.close([(Q, 0), (u, 1), (H[1], 1), ph, ph, S.f("B", 1, 1), S.f("X", 1, 1), S.f("G''", 2, 0)]),
            "Q@0 u@1 H1@1 phi phi B@2 X@0 G''@1": S.close([(Q, 0), (u, 1), (H[1], 1), ph, ph, S.f("B", 3, 2), S.f("X", 0, 0), S.f("G''", 2, 1)]),
            "Q@1 u@2 H1@1 phi phi B@1 X@0 G''@0": S.close([(Q, 1), (u, 2), (H[1], 1), ph, ph, S.f("B", 3, 1), S.f("X", 0, 0), S.f("G''", 2, 0)]),
            "H1@1 L@1 B@1 X@0 Psi@0 G''@0 phi T@2": S.close([(H[1], 1), (a["L"][0], 1), S.f("B", 6, 1), S.f("X", 0, 0), S.f("Psi", 3, 0), S.f("G''", 1, 0), ph, S.f("T", 2, 2)], 2)}


def integral(S, f, g, samples, seed, block=100000):
    """Monte Carlo of an n-field coefficient in the choice of pictures g (fermion, fermion, boson -1, the others 0)"""
    n = len(f)
    P2, s, out = list(itertools.combinations(range(n), 2)), mc.Sampler(n - 3, (0, 1), False, np.random.default_rng(seed)), []
    p = S.t.pieces([f[z] for z in g])
    for _ in range(samples // block):
        z, d = s.draw(block)
        x, tot = [None, np.ones(block, complex), *z, np.zeros(block, complex)], np.zeros(block, complex)
        la = {(i, j): (np.log(np.abs(x[i] - x[j])), np.angle(x[i] - x[j])) for i, j in P2 if i}
        for (L, R), w in p.items():
            m = sum(la[k][0] * (a + b) / 12 + 1j * la[k][1] * (a - b) / 12 for k, a, b in zip(P2, L, R, strict=True) if k[0] and (a or b))
            tot += w * np.exp(m - np.log(d))
        out.append(np.where(np.isfinite(tot), tot, 0).real.mean())
    v = np.array(out) / (2 * np.pi)**(n - 3)
    return v.mean(), v.std() / max(len(v) - 1, 1)**.5


def value(S, f, samples, tries=3, name=""):
    """|coefficient| by Monte Carlo in the best choices of pictures (largest margin, fewest pieces)"""
    n, z = len(f), []
    for i, j in itertools.combinations(range(n), 2):
        for k in set(range(n)) - {i, j}:
            g = [i, j, k, *[x for x in range(n) if x not in (i, j, k)]]
            p = S.t.pieces([f[x] for x in g])
            z.append((-round(min((Tree.margin(*q, n) for q in p), default=9), 3), len(p), g))
    r = [integral(S, f, g, samples, s) for s, (_, _, g) in enumerate(sorted(z)[:tries], 1)]
    r = [(abs(v), e) for v, e in r]
    w = np.array([1 / e**2 for _, e in r])
    m = float(w @ [v for v, _ in r] / w.sum())
    unit = (A0 / 2 / np.pi / 3**.5)**(n - 3)
    print(name, "| margin", -sorted(z)[0][0], "pieces", sorted(z)[0][1], "|", [f"{v:.2f} +- {e:.2f}" for v, e in r], f"mean {m:.2f} +- {w.sum()**-.5:.2f} = {m / unit:.4f} x (A0 / (2 pi sqrt 3))^{n - 3}", flush=True)
    return m


def charm(samples=1000000):
    S = Case()
    H, Q, u = S.a["Hu"], S.a["Q"][0], S.a["u"][0]
    for n, ext in (("A", ((Q, 0), (u, 0), (H[1], 1))), ("B", ((Q, 2), (u, 2), (H[1], 0)))):
        Y = S.point(n)
        m = S.monomials(Y, ext, 5)
        print(f"point {n}: direct term of the second up quark, five values: sum of the products {sum(abs(v) for v, _ in m):.1f}, largest invariant", {str(k): f"{v[0]:.0e}" for k, v in S.invariants(Y, ext, m).items()})
    for n, f in family(S).items():
        f, z = [3 * i + c for i, c in f], collections.Counter()
        for i, j in itertools.combinations(range(8), 2):
            for k in set(range(8)) - {i, j}:
                z["zero" if not orbit(S.t.pieces([f[x] for x in (i, j, k, *[x for x in range(8) if x not in (i, j, k)])]), 8) else "not decided"] += 1
        print(n, "| zero by relabelling in how many of the 168 choices of pictures:", dict(z), flush=True)
    N, L, s = S.N, S.a["L"], int(float(samples))
    cA = value(S, f, s, name="a8: H1@1 L@1 B@1 X@0 Psi@0 G''@0 phi T@2")
    f = [3 * i + c for i, c in S.close([(H[1], 0), (L[0], 2), S.f("B", 6, 1), S.f("X", 0, 0), S.f("Psi", 3, 0), S.f("G''", 1, 1), S.f("phi", 0, 0), S.f("T", 2, 2)], 2)]
    cB = value(S, f, s, name="b8: H1@0 L@2 B@1 X@0 Psi@0 G''@1 phi T@2")
    f = [3 * i + c for i, c in S.close([(Q, 2), (u, 2), (H[0], 1), S.f("A", 2, 1), S.f("B", 3, 1), S.f("B", 5, 1), S.f("phi", 0, 0)])]
    c7 = value(S, f, s, name="b7: Q@2 u@2 H0@1 A@1 B@1 B@1 phi")
    print("closed forms: 1 / 3 of the unit in the three; used below. Sizes", cA, cB, c7)
    for n, x in itertools.product("AB", (8, 12, 16)):
        print(f"point {n}, 1/alpha {x}: charm / top = {abs(ratio(S, n, x)(S.point(n, x))):.1e}   (observed 2.8e-3 to 3.3e-3)", flush=True)


def signed(S, X, ext, deg, key):
    """[(sign, fields)]: the products of values on at X with this content; equal modulus by the hidden groups (checked), so that the sum is the coefficient of one of them times the sum of signs x products"""
    N, out = S.N, []
    one = {f: 1. for f, v in X.items() if abs(v) > 1e-6 and (N.w[f[0]][0], f[1]) in key}
    for _, m in S.monomials(one, ext, deg):
        r = S.invariants(one, ext, [(1., m)], True).get(key)
        if r and np.linalg.norm(r[0]) > 1e-9:
            out.append((np.array(r[0]), m))
    u = out[0][0] / np.linalg.norm(out[0][0])**2
    assert all(abs(abs(c @ u) - 1) < 1e-6 and np.linalg.norm(c - (c @ u) * out[0][0]) < 1e-6 for c, _ in out)
    return [(round(float(c @ u)), m) for c, m in out]


def ratio(S, n, x=12):
    """function of the values: charm / top at the point type A or B with the computed coefficients"""
    N, H, L, Q, u, e = S.N, S.a["Hu"], S.a["L"], S.a["Q"][0], S.a["u"][0], ETA(x)
    j = lambda a, c, k: (N.find(S.name[a], c), k)                        # noqa: E731
    val = lambda X, l: sum(c * np.prod([X.get(f, 0.) for f in m]) for c, m in l)       # noqa: E731
    U, Z = MU4, S.point(n, x)
    if n == "A":
        l = signed(S, Z, ((H[1], 1), (L[0], 1)), 6, ((4, 1), (13, 0), (23, 0), (27, 0), (28, 0), (33, 2)))
        return lambda X: U**5 / 3 * e**5 * val(X, l) / (U * e * X[j("Psi", 2, 1)] * X[j("T", 2, 2)])
    l = signed(S, Z, ((H[1], 0), (L[0], 2)), 6, ((4, 1), (13, 0), (23, 0), (27, 1), (28, 0), (33, 2)))
    q = signed(S, Z, ((Q, 2), (u, 2), (H[0], 1)), 4, ((3, 1), (4, 1), (4, 1), (28, 0)))
    return lambda X: U**5 / 3 * e**5 * val(X, l) / (U * e * X[j("Psi", 3, 0)] * X[j("T", 2, 2)]) * U**4 / 3 * e**4 * val(X, q) / (U * e * X[j("phi", 0, 0)])


def mix(n, x=12):
    """points with D = F = 0 to four fields where charm / top is 3.0e-3 and the top coupling 0.5 (chosen), from the stored one in small steps"""
    S, x = Case(), int(x)
    X, r, phi, k = S.point(n, x), ratio(S, n, x), (S.N.find(28, 0), 0), MU4 * ETA(x)
    y0, r0, top = abs(X[phi]), abs(r(X)), lambda X: k * 2 * np.pi * ETA(x) * abs(X[phi])
    print(f"point {n}, 1/alpha {x}: charm / top {r0:.2e}, top {top(X):.2f}")
    X0 = dict(X)
    for goal in ((3e-3, None), (3e-3, .5)):
        X, ok = dict(X0), True
        for t in np.linspace(.1, 1, 10):
            g, sg = r0 * (goal[0] / r0)**t, np.sign(r(X0))
            y = y0 if goal[1] is None else y0 * (goal[1] / top(X0))**t
            ex = (lambda Y, g=g, sg=sg: [1e2 * (r(Y) - sg * g)]) if goal[1] is None else (lambda Y, g=g, y=y, sg=sg: [1e2 * (r(Y) - sg * g), abs(Y[phi]) - y])
            Y, _, err, _ = S.solve(X, k, ex)
            if err > 1e-9:
                ok = False
                break
            X = Y
        h = np.linalg.svd(S.quad(X, S.a["Hu"], S.a["L"]))[1]
        print("  goal", goal, "reached" if ok else f"stops at step {t:.1f}, error {err:.0e}", f"charm / top {r(X):.2e} top {top(X):.2f} largest size X {max(v * v for v in X.values()):.1f}, moved {np.sqrt(sum((X[f] - X0[f])**2 for f in X)):.2f}, H_u L {h.round(3)}, ~d d least {np.linalg.svd(S.quad(X, S.a['~d'], S.a['d']))[1][-1]:.2f}, free hidden generators {T.unbroken(S.N, X)[0]}", flush=True)
        pickle.dump(X, open(T.TMP / f"charm60_{n}{'c' if goal[1] is None else 't'}_{x}.pkl", "wb"))


def entries(S):
    a, c3 = S.a, range(3)
    return {"up": [((a["Q"][0], i), (a["u"][0], j), (h, c)) for i in c3 for j in c3 for h in a["Hu"] for c in c3],
            "down": [((a["Q"][0], i), (d, j), (h, c)) for i in c3 for d in a["d"] for j in c3 for h in a["L"] for c in c3],
            "lepton": [(x, y, (a["e"][0], c)) for x, y in itertools.combinations([(h, c) for h in a["L"] for c in c3], 2) for c in c3],
            "H_u L": [((h, i), (x, j)) for h in a["Hu"] for i in c3 for x in a["L"] for j in c3],
            "~d d": [((h, i), (x, j)) for h in a["~d"] for i in c3 for x in a["d"] for j in c3]}


def matter(n, low=1, top=6, cut=.007):
    """every coupling of matter with `low` to `top` values, by invariants of the hidden groups in the vacuum: charm60_matter_n_low.json"""
    import time
    S, t0, out = Case(), time.time(), []
    X = S.point(n)
    for deg in range(int(low), int(top) + 1):
        for nm, l in entries(S).items():
            for e in l:
                m = S.monomials(X, e, deg, float(cut))
                for c, (r, _) in (S.invariants(X, e, m, True) if m else {}).items():
                    out.append((nm, deg, [[int(i), int(q)] for i, q in e], str(c), r, sum(abs(z) for z, _ in m)))
        print(n, "degree", deg, "entries", len(out), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(out, open(T.TMP / f"charm60_matter_{n}_{low}.json", "w"))



def yukawas(S, n, seed, top=6, x=12):
    """light fields and their couplings with computed three- and four-field coefficients, one order-one random number per longer invariant: (up 3 x 3, down 3 x 3 x light L, lepton light L x light L x 3, light L)"""
    a, k, rng, c3 = S.a, MU4 * ETA(x), np.random.default_rng(seed), range(3)
    X, no = S.point(n, x), {}
    row = lambda nm, i, c: 3 * list(a[nm]).index(i) + c                  # noqa: E731
    M = {"H_u L": S.quad(X, a["Hu"], a["L"]).astype(complex) * k**2, "~d d": S.quad(X, a["~d"], a["d"]).astype(complex) * k**2}
    U, D, E = np.zeros((3, 3, 6), complex), np.zeros((3, 9, 9), complex), np.zeros((9, 9, 3), complex)
    for i, c in itertools.product(a["d"], a["L"]):
        if np.abs((S.P[a["Q"][0]] + S.P[i] + S.P[c]) @ S.pr).max() < 1e-3:
            for q in itertools.permutations(c3):
                D[q[0], row("d", i, q[1]), row("L", c, q[2])] += EPS[q]
    for nm, deg, e, cont, r, _ in json.load(open(T.TMP / f"charm60_matter_{n}_1.json")):
        if deg > top or deg == 2 and nm in M or nm == "down" and deg in (3, 6) or r is None:       # down with 3, 6: the first term times neutral invariants, same shape
            continue
        copies = tuple(c for _, c in e)
        v = 0
        for z, y in enumerate(r):
            key = nm, deg, cont, copies, z
            if key not in no:
                no[key] = 1. if deg == 1 else np.exp(rng.normal() * .7) * np.exp(2j * np.pi * rng.random())
            v += no[key] * y * k**deg
        if nm == "up":
            U[copies[0], copies[1], row("Hu", *e[2])] += v
        elif nm == "down":
            D[copies[0], row("d", *e[1]), row("L", *e[2])] += v
        elif nm == "lepton":
            i, j = row("L", *e[0]), row("L", *e[1])
            E[i, j, copies[2]] += v
            E[j, i, copies[2]] -= v
        else:
            M[nm][row("Hu" if nm == "H_u L" else "~d", *e[0]), row("L" if nm == "H_u L" else "d", *e[1])] += v
    u, s, vh = np.linalg.svd(M["H_u L"])
    h, L = u[:, 5].conj(), vh[5:].conj()                                 # the lightest pair is the Higgs pair, set massless by hand
    d = np.linalg.svd(M["~d d"])[2][6:].conj()
    return U @ h, np.einsum("ijk,aj,bk->iab", D, d, L), np.einsum("ijk,ai,bj->abk", E, L, L), L, s


WANT = np.array([.606e-2, 1.29e-4, .9639e-2, 5.6745e-4]) * 2**.5              # bottom, strange, tau, muon couplings at 1e16 GeV, Standard Model alone (arXiv:2510.01312, table 1, through core_ratio56), divided by cos beta with tan beta = 1


def masses(n, draws=6, top=6, x=12):
    """what the terms up to `top` values allow for H_d among the four light doublets: largest second masses, and the best common fit of bottom, strange, tau, muon"""
    S = Case()
    print(n, "terms up to", top, "values, 1/alpha", x)
    for seed in range(int(draws)):
        U, D, E, _, _ = yukawas(S, n, seed, int(top), int(x))
        up = np.linalg.svd(U)[1]

        def low(v, D=D, E=E):
            v = (v[:4] + 1j * v[4:]) / np.linalg.norm(v)
            keep = np.linalg.svd(v.conj()[None])[2][1:]                  # the three leptons: orthogonal to H_d
            return np.r_[np.linalg.svd(D @ v)[1], np.linalg.svd(np.einsum("abk,b,ca->ck", E, v, keep.conj()))[1]]
        miss = lambda v, low=low: np.log(np.maximum(low(v)[[0, 1, 3, 4]], 1e-9) / WANT)     # noqa: E731
        rng, best, big = np.random.default_rng(100 + seed), None, np.zeros(6)
        for t in range(40):
            z0 = rng.normal(size=8) * np.exp(rng.normal(size=4) * 3)[[0, 1, 2, 3, 0, 1, 2, 3]] if t > 3 else np.eye(8)[t] + 1e-3 * rng.normal(size=8)
            z = so.least_squares(miss, z0 / np.linalg.norm(z0), max_nfev=60, x_scale="jac")
            big = np.maximum(big, low(z0))
            if best is None or z.cost < best.cost:
                best = z
        v, f = best.x / np.linalg.norm(best.x), np.exp(miss(best.x))
        print(f"  draw {seed}: up/top {up[2] / up[0]:.0e}, charm/top {up[1] / up[0]:.1e}, top {up[0]:.2f} | largest muon {big[4]:.0e}, tau {big[3]:.0e} | best fit: bottom, strange, tau, muon over the observed", f.round(2), "| down, electron", f"{low(best.x)[2]:.0e} {low(best.x)[5]:.0e}", "| share of H_d in the light doublets", np.abs(v[:4] + 1j * v[4:]).round(4), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

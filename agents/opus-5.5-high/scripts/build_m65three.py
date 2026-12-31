# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-m65three: M65 with its hidden SU(6) broken to SU(3), the whole superpotential to nine fields (report build-m65three.md)

charges, orders, vac : sets of fields; the whole superpotential with DRAWN six- and nine-field strengths and its vacua (first round, kept)
rules, solve, tally, need, apart, why : the three- and six-field strengths given by the string (build-sixcoef), nothing drawn in D = 0 and F = 0; su3 = hidden SU(3), su2 = hidden SU(2)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m65three.py <command>
"""
import collections
import functools
import itertools
import json
import os
import pickle
import sys
import time
from pathlib import Path

import build_m65two as K
import numpy as np
from scipy.sparse import csr_matrix

M, R, Z, G, Q, B, C = K.M, K.R, K.Z, K.G, K.Q, K.B, collections.Counter
_m65 = K.m65; K.m65 = lambda n=3: _m65(n); K.SETS = B.HERE / "build_m65three_sets.json"; STORE = B.HERE / "build_m65three_points.json"
MAX = 1.4


def put_(i, w, n):
    """sum of the weights that fall on each index"""
    return np.bincount(i, w.real, n) + 1j * np.bincount(i, w.imag, n) if np.iscomplexobj(w) else np.bincount(i, w, n)


def joined(Y, k):
    """products of k of the rows whose charges add to zero"""
    h = np.round(Y * 12).astype(np.int64) @ np.random.default_rng(5).integers(-(2**40), 2**40, Y.shape[1]); assert abs(Y * 12 - np.round(Y * 12)).max() < 1e-3; n = len(Y); a = np.array(list(itertools.combinations_with_replacement(range(n), k // 2)), int).reshape(-1 if k > 1 else 1, k // 2); b = np.array(list(itertools.combinations_with_replacement(range(n), k - k // 2)), int); ha, hb = h[a].sum(1), h[b].sum(1); o = np.argsort(hb); lo, hi = np.searchsorted(hb[o], -ha, "left"), np.searchsorted(hb[o], -ha, "right"); m = hi - lo; r = np.repeat(np.arange(len(a)), m); q = np.arange(m.sum()) - np.repeat(np.cumsum(m) - m, m) + np.repeat(lo, m); return np.unique(np.sort(np.c_[a[r], b[o[q]]], 1), axis=0)


def known(s, I, name):
    """the three-field strengths of build-m65coef: g times a sign, in units of g"""
    L = json.loads((B.HERE / name).read_text()); d = {tuple(sorted(map(int, x[:3]))): float(x[3]) for x in L["terms" if "terms" in L else "three"]}; out = []
    for i in I: r = [d[m] / c for m, c in s.T[i][1].items() if len(set(m)) == 3 and m in d]; assert r and np.ptp(r) < 1e-6 and abs(abs(r[0]) - 1) < 1e-6 and len(r) == len(s.T[i][1]), (s.T[i], r); out.append(r[0])
    return np.array(out)


class Full:
    """W = sum of the products of one, two, three (four) cubic invariants T of the whole forces of the string (ours too; each may carry U(1) charge, the product may not) that the planes allow, and of the six-field ones with one current exchanged between the two factors: J_a = T with one leg turned by the generator a of one simple force, sum over a.  The exchange gives the invariants that are not products (the single trace of six fields).  Kept: what matters when only the fields `on` have a value (two others at most).  One strength each (1/1.4 to 1.4, either sign).  Everything follows from W: F, the hidden masses and ours"""

    def __init__(s, v, on, seed=0, top=9, exchange=(2,), most=2, cubic="build_m65coef.json"):
        g = s.g = Z.Group(v, v.f.roots); s.v = v; m = v.m; rep = {k: min(q.values()) for k, q in g.mem.items()}; ks = sorted(rep); s.T = []; s.up_ = {}; bare = {k for k, q in g.mem.items() if not set(q.values()) & set(on)}
        for ms in itertools.combinations_with_replacement(ks, 3):
            if sum(k in bare for k in ms) <= most and abs(g.dual @ sum(g.P[rep[k]] for k in ms) % 1 - .5).min() > .4999:
                for x in g.tensors(ms): s.T.append((ms, x))
        s.n0 = n0 = len(s.T); L = [(i, *a, c) for i, (_, x) in enumerate(s.T) for a, c in x.items()]; r = g.roots; left = set(range(len(r))); s.F = []
        while left:
            c, st = set(), [min(left)]
            while st:
                a = st.pop()
                if a not in c: c.add(a); st += np.nonzero(abs(r[a] @ r.T) > 1e-6)[0].tolist()
            left -= c; s.F.append(r[sorted(c)])
        off = np.array([sum(k in bare for k in ms) for ms, _ in s.T]); Yu = np.array([sum(v.X[rep[k]] - g.P[rep[k]] for k in ms) for ms, _ in s.T]); s.cur = {}; n = n0                                                             # (force, invariant) -> list of (cubic of a, cubic of the opposite a, weight)
        s.basis = []
        for F in s.F:
            H = np.linalg.svd(F)[2][: np.linalg.matrix_rank(F, tol=1e-7)]; pos = [x for x in F if x @ np.arange(1, 23) ** 1.37 > 0]; sg = []
            for x in pos: a, b_, e = next(iter(s.eat(x))); sg.append(e * next(z[2] for z in s.eat(-x) if z[0] == b_ and z[1] == a))                          # E_-x E_x on a lowest state
            s.basis.append((H, pos, sg, F, {(sign, j): {b: (a, e) for a, b, e in s.eat(sign * x)} for j, x in enumerate(pos) for sign in (1, -1)}))
        legs_ = {}
        def legs(q, i):
            """all the legs of the invariant i under the force q but one (their sum is zero)"""
            if (q, i) not in legs_: F = s.F[q]; legs_[q, i] = [k for k in dict.fromkeys(s.T[i][0]) if abs(np.array([g.P[a] for a in g.mem[k].values()]) @ F.T).max() > 1e-6][:-1]
            return legs_[q, i]
        def current(q, i, k):
            nonlocal n
            if (q, i, k) in s.cur: return s.cur[q, i, k]
            H, pos, sg, _, up = s.basis[q]; T = s.T[i][1]; inm = set(g.mem[k].values()); out = []
            for j, e in enumerate(sg):
                ij = []
                for sign in (1, -1):
                    d = collections.defaultdict(float); back = up[sign, j]
                    for mon, c in T.items():
                        for m_, z in enumerate(mon):
                            if z in inm and z in back: d[tuple(sorted((*mon[:m_], back[z][0], *mon[m_ + 1 :])))] += c * back[z][1]
                    L.extend((n, *a, c) for a, c in d.items() if abs(c) > 1e-12); ij.append(n); n += 1
                out.append((*ij, e))
            for h in H:
                for mon, c in T.items():
                    w = c * sum(float(v.X[z] @ h) for z in mon if z in inm)
                    if abs(w) > 1e-12: L.append((n, *mon, w))
                out.append((n, n, 0)); n += 1
            s.cur[q, i, k] = out; return out
        s.d = np.array([sum(m.D[rep[k]] for k in ms) for ms, _ in s.T]); s.m = np.array([sum(m.N[rep[k]] for k in ms) for ms, _ in s.T]); h = np.random.default_rng([seed, 65]); s.W = {}; s.count = {}; s.owner = {}
        for k in range(1, top // 3 + 1):
            I = joined(Yu, k); I = I[off[I].sum(1) <= most]; o = s.d[I].sum(1) - (1 - s.m[I].sum(1))[:, :, None]; I = I[((o % 3 == 0) & (o >= 0)).all((1, 2))]; c = MAX ** h.uniform(-1, 1, len(I)) * h.choice([-1, 1], len(I)); c = known(s, I[:, 0], cubic) if k == 1 else c; s.count[k] = [len(I), 0]
            if k in exchange:
                A, w, gi = [], [], []
                for x in I.tolist():
                    for i, j in {(x[a], x[b]) for a in range(k) for b in range(a + 1, k)}:
                        rest = list(x); rest.remove(i); rest.remove(j)
                        for q in range(len(s.F)):
                            for l1 in legs(q, i):
                                for l2 in legs(q, j):
                                    if i == j and l2 < l1: continue
                                    e = MAX ** h.uniform(-1, 1) * h.choice([-1, 1]); s.count[k][1] += 1; s.owner[sum(s.count[k]) - 1] = tuple(sorted(s.T[i][0] + s.T[j][0]))
                                    for (a1, b1, g1), (a2, b2, _g) in zip(current(q, i, l1), current(q, j, l2), strict=True):
                                        n_ = len(A)
                                        if g1: A += [(a1, b2, *rest), (b1, a2, *rest)]; w += [e * g1, e * g1]
                                        else: A.append((a1, a2, *rest)); w.append(e)
                                        gi += [sum(s.count[k]) - 1] * (len(A) - n_)
                if A: I = np.vstack([I, np.array(A)]); c = np.r_[c, w]; s.own = np.r_[np.arange(s.count[k][0]), gi]
            s.W[k] = (I, c)
        s.n = n; s.ti, s.ta, s.tb, s.tc = (np.array([z[j] for z in L]) for j in range(4)); s.te = np.array([z[4] for z in L]); s.top = top // 3

    def slim(s, on, near):
        """keep what can matter when only the fields `on` have a value and at most two of a product lie in `near`"""
        q = object.__new__(Full); q.__dict__.update(s.__dict__); O, N_ = (np.zeros(s.v.n, bool) for _ in range(2)); O[on] = 1; N_[on] = 1; N_[near] = 1; off = (~O[np.c_[s.ta, s.tb, s.tc]]).sum(1); k = N_[np.c_[s.ta, s.tb, s.tc]].all(1) & (off <= 2); least = np.full(s.n, 9); np.minimum.at(least, s.ti[k], off[k]); q.ti, q.ta, q.tb, q.tc, q.te = (x[k] for x in (s.ti, s.ta, s.tb, s.tc, s.te)); q.W = {j: (I[z], c[z]) for j, (I, c) in s.W.items() for z in [least[I].sum(1) <= 2]}; use = np.zeros(s.n, bool); use[np.unique(np.concatenate([I.ravel() for I, _ in q.W.values()]))] = 1; ix = np.cumsum(use) - 1; q.n = int(use.sum()); k = use[q.ti]; q.ti, q.ta, q.tb, q.tc, q.te = ix[q.ti[k]], q.ta[k], q.tb[k], q.tc[k], q.te[k]; q.W = {j: (ix[I], c) for j, (I, c) in q.W.items()}; return q

    def eat(s, r):
        """pairs (from, to, sign) of one broken generator"""
        k = tuple(np.round(r, 3).tolist())
        if k not in s.up_: s.up_[k] = [(o, u[0], u[1]) for o in range(s.v.n) if (u := s.g.up(o, r))]
        return s.up_[k]

    def sizes(s):
        """the same with every coefficient positive: the largest that sums without cancellation can be"""
        q = object.__new__(Full); q.__dict__.update(s.__dict__); q.te = abs(s.te); q.W = {k: (I, abs(c)) for k, (I, c) in s.W.items()}; return q

    def outer(s, t, second=False):
        """W by T: first and second derivatives"""
        n = s.n; a = np.zeros(n, t.dtype); H = []
        for k, (I, c) in s.W.items():
            if k > s.top: continue
            for i in range(k):
                o = np.delete(I, i, 1); a += put_(I[:, i], c * t[o].prod(1), n)
                if second:
                    for j in range(k - 1): w = c * t[np.delete(o, j, 1)].prod(1); u = w != 0; H.append((I[u, i], o[u, j], w[u]))
        if second: x, y, w = (np.concatenate([z[j] for z in H]) if H else np.zeros(0, int) for j in range(3)); H = csr_matrix((w, (x, y)), (n, n))
        return a, H

    def inner(s, p):
        """T and its first derivatives by the fields"""
        t = put_(s.ti, s.te * p[s.ta] * p[s.tb] * p[s.tc], s.n); L = [(x, s.te * p[y] * p[z]) for x, y, z in ((s.ta, s.tb, s.tc), (s.tb, s.ta, s.tc), (s.tc, s.ta, s.tb))]; x, w = np.concatenate([z[0] for z in L]), np.concatenate([z[1] for z in L]); i = np.tile(s.ti, 3); u = w != 0; return t, csr_matrix((w[u], (i[u], x[u])), (s.n, s.v.n))

    def hess(s, p, J=None, a=None, H=None):
        """second derivatives of W by all the fields = the mass matrix"""
        if J is None: t, J = s.inner(p); a, H = s.outer(t, True)
        N = s.v.n; A = np.asarray((J.T @ (H @ J)).todense()); w = s.te * a[s.ti]
        for x, y, z in itertools.permutations((s.ta, s.tb, s.tc)): A = A + put_(x * N + y, w * p[z], N * N).reshape(N, N)
        return A


class Vac(Z.Sys):
    """D = 0 in every direction, F = 0 from the whole W for every even neutral field, our colour and weak force whole"""

    def __init__(s, v, E, n, seed=0):
        b = Q.binomials; Q.binomials = lambda *a: {}
        try: super().__init__(v, E, MAX, seed)
        finally: Q.binomials = b
        s.zero = None; s.n_ = n; s.w = full(n, seed, 1); s.ev = np.array(v.even); s.E_ = np.array(E); s.nF = len(s.ev)

    def p(s, z): p = np.zeros(s.v.n, complex); p[s.E_] = z[: s.k] + 1j * z[s.k :]; return p

    def f(s, z):
        t, J = s.w.inner(s.p(z)); F = (s.w.outer(t)[0] @ J)[s.ev]; x = np.r_[z[: s.k] + 1j * z[s.k :], 1]; R = np.zeros(max(1, len(s.R)), complex); np.add.at(R, s.Rn, s.Re * x[s.Rx].conj() * x[s.Ry]); return np.r_[s.J @ abs(x[:-1]) ** 2 - s.d, F.real, F.imag, R.real, R.imag, s.tj @ z, [max(0.0, b - abs(x[i]) ** 2) for i, b in s.low]]

    def jac(s, z):
        F = s.w.hess(s.p(z))[np.ix_(s.ev, s.E_)]; n = s.nF; s.nF, a = 0, (s.Ti, s.Tc, s.Ty); s.Ti, s.Tc, s.Ty = np.zeros(0, int), np.zeros(0), np.zeros((0, 4), int)
        try: J = super().jac(z)
        finally: s.nF = n; s.Ti, s.Tc, s.Ty = a
        q = len(s.J); J = np.vstack([J[:q], np.c_[F.real, -F.imag], np.c_[F.imag, F.real], J[q:]])
        if s.zero is not None: J[:, np.r_[s.zero, s.zero]] = 0
        return J

    def solve(s, z, cap):
        """Newton from z, only the two joins held on; the values that F and D send to zero (slowly: a double root) are put to zero one group at a time and kept there"""
        s.zero = None; z, e = Z.newton(s, z, cap, 50); held = [i for i, _ in s.low]; s.zero = np.zeros(s.k, bool)
        for _ in range(12):
            if e < 1e-11 or e > 3e-2: break
            m = abs(z[: s.k] + 1j * z[s.k :]); m[held] = 9; m[s.zero] = 9; cut = max(m.min() * 3, 2e-3)
            if m.min() > .06: break
            s.zero |= m < cut; z = z.copy(); z[np.r_[s.zero, s.zero]] = 0; z, e = Z.newton(s, z, cap, 25)
        s.zero = None; return z, e


@functools.cache
def table(): L = json.loads((B.HERE / "build_sixcoef.json").read_text()); return {tuple(sorted(x[:3])): float(x[3]) for x in L["three"]}, {tuple(sorted(x[:6])): float(x[6]) for x in L["six"]}


class Str:
    """W for the even neutral fields as the string gives it (build-sixcoef): products of three and six, nothing drawn, the six ones in units of k6.  The true values are these times k6^(-1/3)"""

    def __init__(s, n, on, near):
        s.n, O, N = n, set(on), set(near) | set(on); s.L = []
        for k, d in zip((3, 6), table(), strict=True):
            m = [(x, c) for x, c in d.items() if set(x) <= N and sum(a not in O for a in x) <= 2]; I, c = np.array([x for x, _ in m], int).reshape(-1, k), np.array([c for _, c in m]); s.L.append((I, c))

    def grad(s, p):
        F = np.zeros(s.n, complex)
        for I, c in s.L:
            for i in range(I.shape[1]): F += put_(I[:, i], c * p[np.delete(I, i, 1)].prod(1), s.n)
        return F

    def hess(s, p):
        A = np.zeros(s.n * s.n, complex)
        for I, c in s.L:
            for i, j in itertools.permutations(range(I.shape[1]), 2): w = c * p[np.delete(I, (i, j), 1)].prod(1); np.add.at(A, I[:, i] * s.n + I[:, j], w)
        return A.reshape(s.n, s.n)


@functools.cache
def ready_(name):
    """the two choices: "su3" = set 9 here (50 fields), "su2" = set 18 of build-m65two (70); same top, both joins"""
    if name == "su3": return ready("9")
    v = _m65(2); E, h, t = json.loads((B.HERE / "build_m65two_sets.json").read_text())[18]; B.setp(v, h); v.t = tuple(t); v.g = _g(); v.h_ = v.g; return v, list(E)


class Sol(Vac):
    """D = 0 and F = 0 with the table"""

    def __init__(s, name):
        v, E = ready_(name); b = Q.binomials; Q.binomials = lambda *a: {}
        try: Z.Sys.__init__(s, v, E, MAX, 0)
        finally: Q.binomials = b
        s.zero = None; s.ev = np.array(v.even); s.E_ = np.array(E); s.nF = len(s.ev); s.w = Str(v.n, E, v.even)

    def f(s, z):
        F = s.w.grad(s.p(z))[s.ev]; x = np.r_[z[: s.k] + 1j * z[s.k :], 1]; R = np.zeros(max(1, len(s.R)), complex); np.add.at(R, s.Rn, s.Re * x[s.Rx].conj() * x[s.Ry]); return np.r_[s.J @ abs(x[:-1]) ** 2 - s.d, F.real, F.imag, R.real, R.imag, s.tj @ z, [max(0.0, b - abs(x[i]) ** 2) for i, b in s.low]]


class Seen(Z.Vis):
    """our extra pairs from the same W, with what the heavy bosons eat taken out exactly (string units; times the coupling at the end)"""

    def __init__(s, v, w, p):
        s.v, s.hu = v, v.t[2]; A = w.hess(p); s.big = w.sizes().hess(abs(p)); s.A = A; s.null = 0.0; s.out, s.least, s.odd = {}, [], set(); Vv = G.vectors(v)
        for k, z in B.ALL.items():
            for q in (1, 0):
                a, b = G.sel(v, z, q), G.sel(v, B.neg(z), q)
                if b: s.out[k, q] = s.sector((k, q), a, b, [r[0] for r in Vv if tuple(r[2]) == z and r[3] == q], w, p)
        a, b = max(B.hsect(v).values(), key=lambda z: len(z[0])); t = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; h = v.f.roots[(abs(v.f.roots @ t - v.X[a[0]] @ t) < 2e-3).all(1)]; s.hid = s.sector("hidden", a, b, h, w, p)

    def sector(s, key, a, b, roots, w, p):
        M = s.A[np.ix_(a, b)].copy(); U, V = np.zeros((len(roots), len(a)), complex), np.zeros((len(roots), len(b)), complex); ia, ib = {x: i for i, x in enumerate(a)}, {x: i for i, x in enumerate(b)}
        for n, r in enumerate(roots):
            for W, ix, e in ((U, ia, 1), (V, ib, -1)):
                for o, x, g in w.eat(e * r):
                    if x in ix and p[o]: W[n, ix[x]] += p[o] * g
        if len(roots): s.null = max(s.null, float(abs(U @ M).max()), float(abs(M @ V.T).max()))
        hu = s.hu in ib
        if hu: M[:, ib[s.hu]] = 0
        rk = [int(np.linalg.matrix_rank(x, tol=1e-6)) if len(roots) else 0 for x in (U, V)]; n = max(rk)
        if rk[0] != rk[1]: s.odd.add(key)
        mv = np.sqrt(np.maximum(np.linalg.eigvalsh(U @ U.conj().T / 2 + (V @ V.conj().T).conj() / 2)[::-1][:n], 0)).tolist() if n else []; P, Q_ = (np.linalg.svd(x)[2][k:].conj() if len(roots) else np.eye(x.shape[1]) for x, k in zip((U, V), rk, strict=True)); P, Q_ = P.conj(), Q_.conj()
        u, m, x = np.linalg.svd(P.conj() @ M @ Q_.conj().T); m = m[: max(0, len(b) - n - hu)]; Bg = s.big[np.ix_(a, b)]
        for i, y in enumerate(m):
            if y > 1e-10: s.least.append((float(y / (abs(u[:, i].conj() @ P.conj()) @ Bg @ abs(Q_.conj().T @ x[i].conj()))), float(y), key))
        return m, mv

    def spec(s, S, x, c=0):
        g, Ms = G.scale(x); return {k: (g * Ms * np.maximum(m, 1e-30), (g * Ms * np.array(b)).tolist()) for k, (m, b) in s.out.items()}


@functools.cache
def full(n, seed=0, near=0):
    """W to nine fields for the fields of the set n; near = 1: only what F needs.  CACHE = a folder for the finished objects (they take 20 s)"""
    v, E = ready(n); f = os.environ.get("CACHE"); f = f and Path(f) / f"m65three_exact3_{n}_{seed}.pickle"
    if near: return full(n, seed).slim(E, v.even)
    if f and f.exists(): s = object.__new__(Full); s.__dict__.update(pickle.loads(f.read_bytes())); s.v, s.g = v, v.g; return s  # noqa: S301
    s = Full(v, E, seed)
    if f: f.write_bytes(pickle.dumps({k: x for k, x in s.__dict__.items() if k not in ("v", "g", "cur", "basis")}))
    return s


@functools.cache
def _g(): v = _m65(3); return Z.Group(v, v.f.roots)


@functools.cache
def ready(n): v = K.m65(); E, h, t = K.sets()[int(n)]; B.setp(v, h); v.t = t; v.g = _g(); v.h_ = v.g; return v, list(E)


def rules(name="su3"):
    """the equations F = 0 of the table: for each field, its products and the fields that all of them share"""
    s = Sol(name); v = s.v; on = set(s.E); print(name, "fields", s.k, "products of the fields on: of three", sum(set(x) <= on for x in s.w.L[0][0].tolist()), "of six", sum(set(x) <= on for x in s.w.L[1][0].tolist())); lab = lambda a: f"{v.lab(a)}[{int(v.g.of[a])}]"
    for a in v.even:
        r = []
        for I, _ in s.w.L: L = [set(x) - {a} for x in I.tolist() if a in x and set(x) - {a} <= on]; r.append((len(L), [lab(b) for b in sorted(set.intersection(*L))] if L else []))
        print("  ", lab(a), "" if a in on else "OFF", "three", *r[0], "| six", *r[1])


def scale_(x): g = np.sqrt(8 * np.pi / x); return g, .0811 * g**3 * 1.8614


@functools.cache
def real(name, seed=0):
    """W of three and six fields for the masses: every invariant fixed by the table where the table reaches (units of k6), the rest drawn (1/1.4 to 1.4), none with six untwisted or six t fields; prints how many"""
    v, E = ready_(name); f = os.environ.get("CACHE"); f = f and Path(f) / f"m65three_real_{name}_{seed}.pickle"
    if f and f.exists(): s = object.__new__(Full); s.__dict__.update(pickle.loads(f.read_bytes())); s.v, s.g = v, v.g; print("   strengths of six fields", s.note); return s  # noqa: S301
    s = Full(v, E, seed, 6, cubic="build_sixcoef.json"); six = table()[1]; ev = set(json.loads((B.HERE / "build_m65three_even.json").read_text())); I, c = s.W[2]; own = s.own; e = np.zeros(own.max() + 1); poly = collections.defaultdict(list)
    for i, a, b_, c_, w in zip(s.ti.tolist(), s.ta.tolist(), s.tb.tolist(), s.tc.tolist(), s.te.tolist(), strict=True):
        if a in ev and b_ in ev and c_ in ev: poly[i].append(((a, b_, c_), w))
    P = [collections.defaultdict(float) for _ in e]; e[own] = np.abs(c); ms_ = [None] * len(e); base = {}
    for r, ((i, j), w, o) in enumerate(zip(I.tolist(), c.tolist(), own.tolist(), strict=True)):
        if r < s.count[2][0]: base[o] = tuple(sorted(s.T[i][0] + s.T[j][0]))
        for x, a in poly.get(i, []):
            for y, b_ in poly.get(j, []): P[o][tuple(sorted(x + y))] += a * b_ * w / e[o]
    ms_ = [base.get(o, s.owner[o] if o in s.owner else None) for o in range(len(e))]; by = collections.defaultdict(list)
    for o, m in enumerate(ms_): by[m].append(o)
    want = collections.defaultdict(dict)
    for m, x in six.items(): want[tuple(sorted(int(v.g.of[a]) for a in m))][m] = x
    kind = lambda k: "U" if len(v.g.name[k][0]) == 1 else "t" if v.g.name[k][0][1] != "'" else "w"; h = np.random.default_rng([seed, 66]); new = np.zeros(len(e)); worst = 0.0; note = C(); lost = set(want) - set(by)
    for m, L in by.items():
        d = MAX ** h.uniform(-1, 1, len(L)) * h.choice([-1, 1], len(L)); mon = sorted({x for o in L for x, y in P[o].items() if abs(y) > 1e-9} | set(want.get(m, {}))); k = "".join(sorted(kind(z) for z in m))
        if k in ("UUUUUU", "tttttt"): d[:] = 0
        if mon: A = np.array([[P[o].get(x, 0.0) for o in L] for x in mon]); y = np.array([want.get(m, {}).get(x, 0.0) for x in mon]); q = np.linalg.pinv(A, rcond=1e-9); d = q @ y + d - q @ (A @ d); worst = max(worst, float(abs(A @ d - y).max())); rk = int(np.linalg.matrix_rank(A, tol=1e-8)); note["fixed"] += rk; note["free in sets partly fixed"] += len(L) - rk
        else: note["zero by class" if k in ("UUUUUU", "tttttt") else "drawn"] += len(L)
        new[L] = d
    s.W[2] = (I, c / e[own] * new[own]); s.note = f"{dict(note)}; worst miss of the table {worst:.0e}; sets of the table without invariant {len(lost)}"; print("   strengths of six fields", s.note)
    if f: f.write_bytes(pickle.dumps({k: x for k, x in s.__dict__.items() if k not in ("v", "g", "cur", "basis")}))
    return s


class Real(Seen):
    """masses with the true size: the solution in units of k6 = 1 times k6^(-1/3) at the 1/alpha of the forces"""

    def spec(s, S, x, c=0):
        g, k = scale_(x); u = g * k ** (-1 / 3) * G.scale(x)[1]; return {q: (u * np.maximum(m, 1e-30), (u * np.array(b)).tolist()) for q, (m, b) in s.out.items()}


def own(v, q, P, N, mf):
    """gravitino = superpartners, with the rebate P / k6 that goes with 1/alpha: (mass, 1/alpha, missing in each force, rebate)"""
    def f(l): x = R.meeting(v, np.exp(l), 4, mf(np.exp(l)), q)[0]; return np.log(M.grav(x, N, P / scale_(x)[1])[0]) - l
    a, b = np.log(1e2), np.log(1e14)
    while b - a > .02: c = (a + b) / 2; a, b = (c, b) if f(c) > 0 else (a, c)
    x, y, _ = R.meeting(v, np.exp(a), 4, mf(np.exp(a)), q); return float(np.exp(a)), x, y, P / scale_(x)[1]


def nine(v, s, name, p):
    """F from all the products of nine fields with strength k6^2 each and random sign, over the largest single force of six fields: 1 = as large"""
    w = _nine(name); a, H = w.outer(w.inner(p)[0]); F9 = abs((a @ w.inner(p)[1])[s.E_]).max(); b = np.zeros(v.n); I, c = s.w.L[1]; [np.maximum.at(b, I[:, i], abs(c * p[np.delete(I, i, 1)].prod(1))) for i in range(6)]; return float(F9), float(b[s.E_].max())


@functools.cache
def _nine(name): v, E = ready_(name); w = Full(v, E, 0, 9, (), 1, "build_sixcoef.json"); w.W = {3: w.W[3]}; return w


def norm(v, p): n = [v.g.name[int(k)][0] for k in v.g.of]; return [round(float(np.linalg.norm([p[a] for a in np.nonzero(p)[0] if n[a] == str(i)])), 3) for i in range(3)]


def report(name, s, z, draws=(0,)):
    v = s.v; N = 3 if name == "su3" else 2; p = s.p(z); a = np.nonzero(abs(p) > 1e-5)[0].tolist(); top = float(abs(p).max()); v.on, v.val, v.S = a, p[a], abs(p[a]); r = dict(on=len(a), hat=round(top, 3), extra=K.extra(v, a), whole=str(K.whole(v, a)), joins=K.Counter_(v, a), smallest=float(f"{abs(p[a]).min():.0e}"), three=float(f"{abs(sum(put_(I[:, i], c * p[np.delete(I, i, 1)].prod(1), v.n) for I, c in s.w.L[:1] for i in range(3))[s.ev]).max():.0e}"), free=2 * s.k - int((np.linalg.svd(s.jac(z))[1] > 1e-7).sum())); r["nine"] = nine(v, s, name, p); r["norm"] = norm(v, p); r["draws"] = []
    for d in draws:
        q = Real(v, real(name, d), p); m, mv = q.hid
        if N == 2: m, mv = m[::2], mv[::2]
        P = float(np.exp((np.log(np.maximum(m, 1e-30)).sum() - 2 * np.log(mv).sum()) / N)) if len(mv) == (3 if N == 3 else 4) else 0.0; o = dict(P=P, hidden=[float(f"{x:.0e}") for x in m], bosons=[round(x, 2) for x in mv], null=float(f"{q.null:.0e}"), late=[k[0] + "-" * k[1] for k, (u, _) in q.out.items() for x in u if x < 1e-10], pairs={k[0] + "-" * k[1]: [float(f"{x:.0e}") for x in u] for k, (u, _) in q.out.items()}, clean=min(q.least)[0] if q.least else 1.0, worst=[f"{x[0]:.0e} {x[1]:.0e} {x[2]}" for x in sorted(q.least)[:2]])
        if P > 1e-20: x = own(v, q, P, N, M.GAU["gauginos 1/20"]); g, k = scale_(x[1]); o |= dict(m=x[0], x=x[1], missing=x[2], spread=round(max(x[2]) - min(x[2]), 2), rebate=x[3], true=round(top * k ** (-1 / 3), 2), floor=float(m.min() * k ** (-1 / 3) * g * G.scale(x[1])[1] / M.grav(x[1], N, x[3])[1]))
        r["draws"].append(o)
    return r


def solve(name="su3", seed="0", secs="50", cap="0.84", draws="0", first="0", least="0.05", show="0", half="0.5", hold="", weak="2,2"):
    """vacua of the table from random starts, stored with all they leave"""
    s = Sol(name); v, E = s.v, s.E; J = [j for j in v.joins if set(j) <= set(E)]; L = [next(j for j in J if bool(v.w1[j[0], :2].any()) == z and (z or weak in v.lab(j[0]))) for z in (False, True)]; real(name, 0); _nine(name); D = json.loads(STORE.read_text()) if STORE.exists() else {}; t0, i, k = time.time(), int(first), 0; s.low = [(E.index(j[0]), (float(least) / 1.427) ** 2) for j in L]; s.low += [(i, .04) for i, a in enumerate(E) if hold and str(int(v.g.of[a])) in hold.split(",")]; tag = f"{name} {seed} {cap}" + (f" {half}" if half != "0.5" else "") + (f" held {hold}" if hold else "") + (" other join" if weak != "2,2" else "")
    while time.time() - t0 < float(secs):
        i += 1; z, e = s.solve(np.random.default_rng([int(seed), i]).uniform(-float(half), float(half), 2 * s.k), float(cap))
        if e > 1e-11: continue
        k += 1; r = report(name, s, z, tuple(map(int, draws.split(",")))); D[f"{tag} {i}"] = dict(re=z[: s.k].tolist(), im=z[s.k :].tolist(), look=r); o = r["draws"][0]
        if int(show): print("  ", i, "on", r["on"], "hat", r["hat"], "U(1)", r["extra"], r["whole"], "three alone", r["three"], "nine/six", f"{r['nine'][0] / max(r['nine'][1], 1e-30):.1g}", "P", f"{o['P']:.0e}", "light", sum(x < 1e-9 for x in o["hidden"]), "late", len(o["late"]), *([f"m {o['m']:.0e} 1/a {o['x']} true max {o['true']} spread {o['spread']} {o['missing']} clean {o['clean']:.0e}"] if "m" in o else []), flush=True)
    STORE.write_text(json.dumps(D)); print("   starts", i - int(first), "vacua", k)


def tally(name="su3", seed="", best="6", x0="14.5", edge="1.96"):
    """what fraction of the stored vacua of the table passes each condition of the margin, and the distributions"""
    D = json.loads(STORE.read_text()); L = {k: z["look"] for k, z in D.items() if k.startswith(f"{name} {seed}".rstrip())}; n = len(L); up = scale_(float(x0))[1] ** (-1 / 3); quant = lambda a: [f"{x:.2g}" for x in np.quantile(a, [0, .1, .25, .5, .75, .9, 1])] if len(a) else []
    print(name, "vacua", n, "; values at 1/alpha", x0, "= stored times", round(up, 3), "; largest value (0, 10, 25, 50, 75, 90, 100 %)", quant([z["hat"] * up for z in L.values()]), "; largest norm of a plane", quant([max(z["norm"]) * up for z in L.values()]), "inside the trusted", sum(max(z["norm"]) * up < float(edge) for z in L.values()), "; fields on", quant([z["on"] for z in L.values()])); ok = {k: z for k, z in L.items() if z["whole"] == "{}" and z["extra"] == 0 and max(z["norm"]) * up < float(edge) and len(z["joins"]) == 2}
    print("   no force left over and both joins", len(ok), "; real free directions, turns included", quant([z["free"] for z in ok.values()]))
    for d in range(max(len(z["draws"]) for z in L.values())):
        R_ = {k: z["draws"][d] for k, z in ok.items() if len(z["draws"]) > d}; print("   draw", d, "of the masses not in the table: of", len(R_), "; hidden pairs under 1e-9:", dict(sorted(C(sum(x < 1e-9 for x in o["hidden"]) for o in R_.values()).items())), "; log10 of P", quant([np.log10(max(o["P"], 1e-99)) for o in R_.values()]), "; ours without mass", quant([len(o["late"]) for o in R_.values()])); m = {k: o for k, o in R_.items() if "m" in o and o["floor"] > 1}; a = {k for k, o in m.items() if o["spread"] <= 1}; b = {k for k, o in m.items() if 4e7 <= o["m"] <= 1e9}; c = {k for k, o in m.items() if o["clean"] > .01}
        print("     all hidden matter above its scale", len(m), "| forces within 1", len(a), "| superpartners 4e7 to 1e9", len(b), "| no cancellation", len(c), "| forces and superpartners", len(a & b), "| all", len(a & b & c), "| separation", quant([o["spread"] for o in m.values()]), "| gravitino", quant([o["m"] for o in m.values()]), "| 1/alpha", quant([o["x"] for o in m.values()]), "| rebate", quant([o["rebate"] for o in m.values()]), "| largest true value", quant([o["true"] for o in m.values()]))
        for k in sorted(m, key=lambda k: abs(np.log10(m[k]["m"] / 2e8)) + m[k]["spread"])[: int(best)]: o = m[k]; print("      ", k, "on", ok[k]["on"], f"m {o['m']:.1e} 1/a {o['x']} rebate {o['rebate']:.0e} spread {o['spread']} {o['missing']} true max {o['true']} floor {o['floor']:.0f} clean {o['clean']:.0e} nine/six {ok[k]['nine'][0] / max(ok[k]['nine'][1], 1e-30):.1g} late", o["late"], "hidden", o["hidden"][-4:])


def need(name="su3", edge="1.96"):
    """trusted vacua: the mass (true, in units of the string scale) that the hidden pairs without mass would need from products of nine or more fields for a rebate of 1e-3 and 1e-4, and the largest product of seven values times k6^2"""
    N = 3 if name == "su3" else 2; g, k = scale_(14.5); up = k ** (-1 / 3); D = {q: z["look"] for q, z in json.loads(STORE.read_text()).items() if q.startswith(name)}; out = collections.defaultdict(list)
    for z in D.values():
        o = z["draws"][0]
        if z["whole"] != "{}" or z["extra"] or max(z["norm"]) * up >= float(edge) or len(o["bosons"]) != (3 if N == 3 else 4): continue
        m = np.array(o["hidden"]); l = m < 1e-9; n = int(l.sum())
        if n and l.sum() < len(l) and m[~l].min() > 0: rest = np.log(m[~l] * up).sum() - 2 * np.log(np.array(o["bosons"]) * up).sum(); out[n].append([*(float(np.exp((N * np.log(P) - rest) / n)) for P in (1e-3, 1e-4)), (z["hat"] * up) ** 7 * k**2])
    for n, r in sorted(out.items()): r = np.array(r); print(name, "pairs without mass", n, "vacua", len(r), "; mass needed for 1e-3 and 1e-4 (least, median)", [[f"{x:.1g}" for x in (r[:, i].min(), np.median(r[:, i]))] for i in (0, 1)], "; seven values of the largest field, strength k6^2 (median, most)", f"{np.median(r[:, 2]):.1g} {r[:, 2].max():.1g}", "; vacua where that is enough for 1e-4", int((r[:, 2] > r[:, 1]).sum()))


def apart(name="su3", seed="0", ms="1e8", secs="45"):
    """the three forces with the superpartners at a fixed mass, whatever the brake says: separation and 1/alpha, trusted vacua and the ones up to the edge"""
    v, E = ready_(name); w = real(name, int(seed)); up = scale_(14.5)[1] ** (-1 / 3); r = collections.defaultdict(list); t0 = time.time()
    for k, z in json.loads(STORE.read_text()).items():
        o = z["look"]
        if not k.startswith(name) or o["whole"] != "{}" or o["extra"] or time.time() - t0 > float(secs): continue
        p = np.zeros(v.n, complex); p[E] = np.array(z["re"]) + 1j * np.array(z["im"]); a = np.nonzero(abs(p) > 1e-5)[0].tolist(); v.on, v.val, v.S = a, p[a], abs(p[a]); q = Real(v, w, p); x, y, _ = R.meeting(v, float(ms), 4, M.GAU["gauginos 1/20"](float(ms)), q); m = q.hid[0]; r["trusted" if max(o["norm"]) * up < 1.96 else "to the edge"].append((max(y) - min(y), x, y[1] - y[2], y[0] - (y[1] + y[2]) / 2, bool((m > 1e-3).all())))
    for k, u in r.items(): u = np.array(u); f = lambda i, u=u: [f"{a:.3g}" for a in np.quantile(u[:, i], [0, .1, .5, .9, 1])]; print(name, k, "draw", seed, "superpartners", ms, "vacua", len(u), "; separation", f(0), "within 1:", int((u[:, 0] <= 1).sum()), "within 2:", int((u[:, 0] <= 2).sum()), "; 1/alpha", f(1), "; weak less colour", f(2), "; hypercharge less both", f(3), "; within 1 and hidden heavy", int(((u[:, 0] <= 1) & (u[:, 4] > 0)).sum()), flush=True)


def join(name="su3", secs="12"):
    """how often each weak join, held on, ends in a vacuum with no force and no U(1) left over; and the fields that are off in every wide one"""
    s = Sol(name); v, E = s.v, s.E
    for lab in ("2,2", "1,0"):
        J = [j for j in v.joins if set(j) <= set(E)]; L = [next(j for j in J if bool(v.w1[j[0], :2].any()) == z and (z or lab in v.lab(j[0]))) for z in (False, True)]; s.low = [(E.index(j[0]), .00123) for j in L]; rng = np.random.default_rng(3); t0 = time.time(); n = c = w = 0
        while time.time() - t0 < float(secs):
            n += 1; z, e = s.solve(rng.uniform(-.5, .5, 2 * s.k), .84); a = np.nonzero(abs(s.p(z)) > 1e-5)[0].tolist(); c += e < 1e-11; w += e < 1e-11 and K.whole(v, a) == {} and K.extra(v, a) == 0
        print(name, "weak join", [v.lab(x) for x in L[0]], "starts", n, "vacua", c, "clean", w)
    up = scale_(14.5)[1] ** (-1 / 3); D = [z for k, z in json.loads(STORE.read_text()).items() if k.startswith(name) and z["look"]["whole"] == "{}" and z["look"]["extra"] == 0 and max(z["look"]["norm"]) * up < 1.96]; off = [{E[i] for i in range(len(E)) if abs(complex(z["re"][i], z["im"][i])) < 1e-5} for z in D]; print("trusted", len(D), "off in all", [v.lab(a) + f" {a}" for a in sorted(set.intersection(*off))], "; field 335 on in", sum(335 not in o for o in off), "; lightest hidden where none is under 1e-9", [min(z["look"]["draws"][0]["hidden"]) for z in D if min(z["look"]["draws"][0]["hidden"]) >= 1e-9])


def why(name="su3", secs="15"):
    """hidden pairs without mass when only the products of three fields are asked to give F = 0, against any values with the same fields on"""
    s = Sol(name); v, E = s.v, s.E; w = real(name, 0); I, c = s.w.L[1]; s.w.L[1] = (I, 0 * c); rng = np.random.default_rng(0); a, b_ = C(), C(); s.low = [(E.index(x), .00123) for x in (416, 340)]; t0 = time.time()
    while time.time() - t0 < float(secs):
        z, e = s.solve(rng.uniform(-.5, .5, 2 * s.k), .84)
        if e > 1e-11: continue
        p = s.p(z); on = np.nonzero(abs(p) > 1e-5)[0]
        if len(on) < (36 if name == "su3" else 50): continue
        a[int((Seen(v, w, p).hid[0] < 1e-9).sum()) // (1 if name == "su3" else 2)] += 1; q = np.zeros_like(p); q[on] = rng.uniform(.2, .5, len(on)) * np.exp(2j * np.pi * rng.uniform(size=len(on))); b_[int((Seen(v, w, q).hid[0] < 1e-9).sum()) // (1 if name == "su3" else 2)] += 1
    print(name, "hidden pairs without mass: number of vacua; F = 0 of three fields only", dict(sorted(a.items())), "; same fields on, any values", dict(sorted(b_.items())))


def test(n="9", seed="0"):
    """derivatives against differences, gauge invariance, and the time of one solution"""
    v, E = ready(n); s = Vac(v, E, n, int(seed)); rng = np.random.default_rng(1); z = rng.uniform(-.3, .3, 2 * s.k); d = rng.normal(size=2 * s.k); h = 1e-5; t0 = time.time(); s.f(z); t1 = time.time(); s.jac(z); print("seconds of F, of its derivative", round(t1 - t0, 3), round(time.time() - t1, 3)); print("derivative against differences", f"{abs((s.f(z + h * d) - s.f(z - h * d)) / 2 / h - s.jac(z) @ d).max():.0e}")
    for _ in range(4): t0 = time.time(); z, e = Z.newton(s, rng.uniform(-.3, .3, 2 * s.k), .5, 100); print("   miss", f"{e:.0e}", "largest", round(float(abs(s.p(z)).max()), 2), "seconds", round(time.time() - t0, 1), flush=True)
    q = Seen(v, full(n, int(seed)), s.p(z)); print("eaten directions in the mass matrices", f"{q.null:.0e}", {k: (np.round(np.log10(np.maximum(m, 1e-30)), 1).tolist(), len(b)) for k, (m, b) in {**q.out, "hidden": q.hid}.items()})


def selfsame(v, q, P, gau, N=3):
    """the mass at which gravitino and superpartners agree: (m, 1/alpha, what is missing in each force)"""
    f = lambda l: np.log(M.grav(R.meeting(v, np.exp(l), 4, gau(np.exp(l)), q)[0], N, P)[0]) - l; a, b = np.log(1e3), np.log(1e14)
    while b - a > .02: c = (a + b) / 2; a, b = (c, b) if f(c) > 0 else (a, c)
    return float(np.exp(a)), *R.meeting(v, np.exp(a), 4, gau(np.exp(a)), q)[:2]


def push(v, s, p):
    """largest F of a field that is on from the products of three, six, nine and twelve fields apart (products of cubics only): the last one is what is left out"""
    w = full(s.n_, s.seed); n = w.n0; k = w.ti < n; t = put_(w.ti[k], w.te[k] * p[w.ta[k]] * p[w.tb[k]] * p[w.tc[k]], n); J = np.zeros((n, v.n), complex); [np.add.at(J, (w.ti[k], x), w.te[k] * p[y] * p[z]) for x, y, z in ((w.ta[k], w.tb[k], w.tc[k]), (w.tb[k], w.ta[k], w.tc[k]), (w.tc[k], w.ta[k], w.tb[k]))]; J = J[:, s.E_]; al = np.nonzero(abs(J).max(1) > 1e-6)[0]; nz = np.nonzero(abs(t) > 1e-6)[0]; Y = np.round(np.array([sum(v.X[min(v.g.mem[m].values())] - v.g.P[min(v.g.mem[m].values())] for m in ms) for ms, _ in w.T]) * 12).astype(np.int64) @ np.random.default_rng(5).integers(-(2**40), 2**40, 22); o = al[np.argsort(Y[al])]; h = np.random.default_rng([s.seed, 12]); out = []
    for m in range(1, 5):
        a = np.array(list(itertools.combinations_with_replacement(nz, m - 1)), int).reshape(-1 if m > 1 else 1, m - 1); y = Y[a].sum(1); lo, hi = np.searchsorted(Y[o], -y, "left"), np.searchsorted(Y[o], -y, "right"); q = hi - lo; r = np.repeat(np.arange(len(a)), q); I = np.unique(np.sort(np.c_[a[r], o[np.arange(q.sum()) - np.repeat(np.cumsum(q) - q, q) + np.repeat(lo, q)]], 1), axis=0); e = w.d[I].sum(1) - (1 - w.m[I].sum(1))[:, :, None]; I = I[((e % 3 == 0) & (e >= 0)).all((1, 2))]; c = MAX ** h.uniform(-1, 1, len(I)) * h.choice([-1, 1], len(I)); g = np.zeros(n, complex); [np.add.at(g, I[:, i], c * t[np.delete(I, i, 1)].prod(1)) for i in range(m)]; out.append(float(f"{abs(g @ J).max():.0e}"))
    return out, len(nz)


def measure(v, s, z):
    """everything a vacuum leaves, nothing moved"""
    p = s.p(z); a = np.nonzero(abs(p) > 1e-4)[0].tolist(); by, nz = push(v, s, p); q = Seen(v, full(s.n_, s.seed), p); m, mv = q.hid; P = float(np.exp((np.log(np.maximum(m, 1e-30)).sum() - 2 * np.log(mv).sum()) / 3)) if len(mv) == 3 else 0.0; v.on, v.val, v.S = a, p[a], abs(p[a]); r = dict(on=len(a), largest=round(float(abs(p).max()), 2), joins=K.Counter_(v, a), extra=K.extra(v, a), whole=str(K.whole(v, a)), P=float(f"{P:.1e}"), hidden=[float(f"{x:.0e}") for x in m], bosons=[round(x, 2) for x in mv], push=by, invariants=nz, null=float(f"{q.null:.0e}"), odd=str(q.odd or ""), least=min(q.least)[:1][0] if q.least else 0, worst=[f"{x[0]:.0e} {x[1]:.0e} {x[2]}" for x in sorted(q.least)[:3]], late=[f"{k[0]}{'-' if k[1] else ''}" for k, (u, _) in q.out.items() for x in u if x < 1e-10], pairs={k[0] + ("-" if k[1] else ""): [float(f"{x:.0e}") for x in u] for k, (u, _) in q.out.items()})
    if P > 1e-12: x = selfsame(v, q, P, M.GAU["gauginos 1/20"]); r |= dict(m=x[0], x=x[1], missing=x[2], spread=round(max(x[2]) - min(x[2]), 2), floor=float(M.grav(x[1], 3, P)[1] / G.scale(x[1])[1] / G.scale(x[1])[0]))
    return r


def vac(n="9", seed="0", secs="50", cap="0.5", least="0.05", half="0.5", first="0"):
    """vacua from random starts, F = 0 with the products of three, six and nine fields; one weak and one colour join held on at least"""
    v, E = ready(n); s = Vac(v, E, n, int(seed)); full(n, int(seed)); J = [j for j in v.joins if set(j) <= set(E)]; W, L = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); D = json.loads(STORE.read_text()) if STORE.exists() else {}; t0, i, hist = time.time(), int(first), []
    while time.time() - t0 < float(secs):
        on = W[i % len(W)], L[(i // len(W)) % len(L)]; s.low = [(E.index(j[0]), float(least) ** 2) for j in on]; i += 1; z, e = s.solve(np.random.default_rng([int(seed), i]).uniform(-float(half), float(half), 2 * s.k), float(cap)); hist.append(float(f"{e:.0e}"))
        if e > 1e-11: continue
        q = measure(v, s, z); q["free"] = 2 * s.k - int((np.linalg.svd(s.jac(z))[1] > 1e-7).sum()); D[f"{n} {seed} {cap} {i}"] = dict(re=z[: s.k].tolist(), im=z[s.k :].tolist(), look=q)
        print("  ", i, "on", q["on"], "largest", q["largest"], "U(1)", q["extra"], q["whole"], "hidden light", sum(x < 1e-9 for x in q["hidden"]), "P", q["P"], "late", len(q["late"]), "sizes 3 6 9 12", q["push"], *([f"m {q['m']:.0e} 1/alpha {q['x']} missing {q['missing']} least {q['least']:.0e}"] if "m" in q else []), flush=True)
    STORE.write_text(json.dumps(D)); print("   equations", s.nF, "joins allowed weak", len(W), "colour", len(L), "starts", len(hist), "to number", i, "vacua", sum(x < 1e-11 for x in hist), "misses", sorted(hist)[:4], sorted(hist)[-2:])


def charges():
    v = _m65(3); N = np.nonzero(v.neu & ~v.ch)[0].tolist(); F = Q.flat(v, N); print("M65, hidden SU(3) kept: neutral fields", len(N), "on", len(F), "whole forces left", K.whole(v, F), "extra U(1)s", K.extra(v, F)); L = K.sets(); d = collections.defaultdict(list)
    for n, (E, _, t) in enumerate(L): d[len(E), K.extra(v, E), str(K.whole(v, E)), v.lab(t[0]).split(":")[1][0]].append(n)
    print("sets", len(L), "kinds (fields, extra U(1)s, whole forces left, class of the Q of the top): number, first")
    for k, z in sorted(d.items(), reverse=True): print("  ", k, len(z), z[0])


def orders(n="9"):
    """the size of W, its invariance, what stays without mass for any values, and whether every product that the charges allow is there"""
    t0 = time.time(); v, E = ready(n); s = full(n); print("set", n, "cubic invariants (each may carry U(1) charge)", s.n0, "with their currents", s.n, "; allowed by the planes, by number of fields: [products, with one exchange]", {3 * k: c for k, c in s.count.items()}, "seconds", round(time.time() - t0), flush=True)
    t0 = time.time(); q = s.slim(E, v.even); print("   for F: cubics", q.n, "terms", {3 * k: len(I) for k, (I, _) in q.W.items()}, "seconds", round(time.time() - t0)); p = np.zeros(v.n, complex); rng = np.random.default_rng(0); p[E] = rng.uniform(.2, .5, len(E)) * np.exp(2j * np.pi * rng.uniform(size=len(E))); t, J = s.inner(p); F = s.outer(t)[0] @ J; j = q.inner(p); print("   gauge change of W, largest over the roots", f"{max(abs(sum(F[b] * p[o] * e for o, b, e in s.eat(r))) for r in v.f.roots):.0e}", "typical F", f"{abs(F).max():.0e}", "short against whole", f"{abs((F - q.outer(j[0])[0] @ j[1])[v.even]).max():.0e}")
    t0 = time.time(); a = Seen(v, s, p); print("   any values: hidden pairs without mass", int((a.hid[0] < 1e-10).sum()), "of", len(a.hid[0]), "; ours", [k[0] + "-" * k[1] for k, (u, _) in a.out.items() for x in u if x < 1e-10], "seconds", round(time.time() - t0, 1), flush=True); have = {tuple(sorted(sum((list(s.T[i][0]) for i in x), []))) for x in s.W[2][0].tolist() if max(x) < s.n0}; lost, tot = C(), C()
    for (k, z), pr in itertools.product(B.ALL.items(), (1, 0)):
        L = [(x, y) for x in G.sel(v, z, pr) for y in G.sel(v, B.neg(z), pr) if y != v.t[2]]; keep = []
        if not L: continue
        G.terms(v, E, L, 4, keep)
        for ms in {tuple(sorted(int(v.g.of[x]) for x in (*L[j], *mon))) for j, m, mon in keep if m == 4}: tot[k] += 1; lost[k] += ms not in have
    print("   sets of six multiplets that the charges allow for a mass of ours, and how many are not there", dict(tot), dict(lost), "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); globals()[sys.argv[1]](*sys.argv[2:])

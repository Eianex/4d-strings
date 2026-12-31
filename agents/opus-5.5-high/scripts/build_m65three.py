# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-m65three: M65 with its hidden SU(6) broken to SU(3), the whole superpotential to nine fields (report build-m65three.md)

charges : parities and tops, fields on with D = 0, whole forces and U(1)s left
orders  : cubic invariants of the whole group and the products of three, six and nine fields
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


def known(s, I):
    """the three-field strengths of build-m65coef: g times a sign, in units of g"""
    L = json.loads((B.HERE / "build_m65coef.json").read_text()); d = {tuple(sorted(map(int, x[:3]))): float(x[3]) for x in L["terms"]}; out = []
    for i in I: r = [d[m] / c for m, c in s.T[i][1].items() if len(set(m)) == 3 and m in d]; assert r and np.ptp(r) < 1e-6 and abs(abs(r[0]) - 1) < 1e-6 and len(r) == len(s.T[i][1]), (s.T[i], r); out.append(r[0])
    return np.array(out)


class Full:
    """W = sum of the products of one, two, three (four) cubic invariants T of the whole forces of the string (ours too; each may carry U(1) charge, the product may not) that the planes allow, and of the six-field ones with one current exchanged between the two factors: J_a = T with one leg turned by the generator a of one simple force, sum over a.  The exchange gives the invariants that are not products (the single trace of six fields).  Kept: what matters when only the fields `on` have a value (two others at most).  One strength each (1/1.4 to 1.4, either sign).  Everything follows from W: F, the hidden masses and ours"""

    def __init__(s, v, on, seed=0, top=9, exchange=(2,), most=2):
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
        s.d = np.array([sum(m.D[rep[k]] for k in ms) for ms, _ in s.T]); s.m = np.array([sum(m.N[rep[k]] for k in ms) for ms, _ in s.T]); h = np.random.default_rng([seed, 65]); s.W = {}; s.count = {};
        for k in range(1, top // 3 + 1):
            I = joined(Yu, k); I = I[off[I].sum(1) <= most]; o = s.d[I].sum(1) - (1 - s.m[I].sum(1))[:, :, None]; I = I[((o % 3 == 0) & (o >= 0)).all((1, 2))]; c = MAX ** h.uniform(-1, 1, len(I)) * h.choice([-1, 1], len(I)); c = known(s, I[:, 0]) if k == 1 else c; s.count[k] = [len(I), 0]
            if k in exchange:
                A, w = [], []
                for x in I.tolist():
                    for i, j in {(x[a], x[b]) for a in range(k) for b in range(a + 1, k)}:
                        rest = list(x); rest.remove(i); rest.remove(j)
                        for q in range(len(s.F)):
                            for l1 in legs(q, i):
                                for l2 in legs(q, j):
                                    if i == j and l2 < l1: continue
                                    e = MAX ** h.uniform(-1, 1) * h.choice([-1, 1]); s.count[k][1] += 1
                                    for (a1, b1, g1), (a2, b2, _g) in zip(current(q, i, l1), current(q, j, l2), strict=True):
                                        if g1: A += [(a1, b2, *rest), (b1, a2, *rest)]; w += [e * g1, e * g1]
                                        else: A.append((a1, a2, *rest)); w.append(e)
                if A: I = np.vstack([I, np.array(A)]); c = np.r_[c, w]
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

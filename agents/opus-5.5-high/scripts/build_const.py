# ruff: noqa: B023, E501, E701, E702, E731, E741
r"""build-const: which string has a constant once F = 0 is solved?  (report build-const.md)

The constant is counted in invariants of the whole hidden group with a value different from zero at the exact point, not in components.
points NAME : exact D = F = 0 points of a class with the solver of build_sixthree, stored
whole KEY   : vacua of a type (KEY = class/type) with every allowed product up to `top` fields, random strengths, solved from random starts: does a constant stay?
twins       : the 69 strings: same counts inside each class?
m69 TOP SECS FIRST STEP FAR : the stored points of M69 with every product up to TOP fields; FAR=1 also moves the vacuum along its free directions
m67, exact, reach, phases : M67; is the zero exact?; a stored vacuum moved until its breaking product has the size asked; phases of the three order-three symmetries
last TOP HALF LEAST ROUNDS BASE KEY I : a stored vacuum with the products of BASE + 1 to TOP fields added and solved again; without KEY, the last point of `reach`
gate NAME   : at those points: order where the common weight breaks, its size, massless directions, gauge check
Run: LIFT=<folder with build_quiet.py, build_sixthree.py and data> PYTHONPATH=src:agents/opus-5.5-high/scripts python build_const.py <command>...
"""
import collections
import functools
import itertools
import json
import os
import sys
import time

import build_lift as L  # noqa: F401  (sets the paths of build_quiet and its data)
import build_quiet as Q
import build_sisters as B
import build_sixthree as X
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

EPS = 1e-7
STRICT = os.environ.get("STRICT", "0") == "1"                     # 1: also ask that the right momentum of every plane adds up to one modulo three, whatever the classes (R symmetry with the same phase for the three classes)
_mono = Q.U.monomials


def spin(m, x):
    """right-moving momentum of the states x in the three planes, in thirds: 1 or 2 in a turned plane, 0 in one that does not turn, 3 in the plane of an untwisted field"""
    d = m.D[x].sum(-1); return np.where(d == 1, 1, np.where(d == -1, 2, 3 * m.N[x]))


def monomials(v, E, kmax, cap=3e7):
    """terms by the rule of the string (momentum and classes, plane by plane)"""
    W = _mono(v, E, kmax, cap); return {k: M[((spin(v.m, M).sum(1) - 3) % 9 == 0).all(1)] if len(M) else M for k, M in W.items()} if STRICT else W


Q.U.monomials = monomials


def tensors(g, ms):
    """Group.tensors, remembered"""
    if not hasattr(g, "memo"): g.memo = {}
    if ms not in g.memo: g.memo[ms] = g.tensors(ms)
    return g.memo[ms]


def letters(v, on, val):
    """the letters W is made of at a point: neutral singlets, and the invariants of two, three and four charged multiplets that are not zero there: [(fields of one monomial, value)]"""
    g = getattr(v, "h_", v.g); pos = {a: z for a, z in zip(on, val, strict=True) if abs(z) > 1e-4}; ch = [a for a in pos if g.name[int(g.of[a])][2] > 0]; out = [((a,), z) for a, z in pos.items() if a not in ch]; zero = []
    if not ch: return out, zero
    P = g.P[ch]; seen = set(); quad = collections.defaultdict(bool)
    for k in (2, 3, 4):
        I = np.array(list(itertools.combinations_with_replacement(range(len(ch)), k))); I = I[abs(P[I].sum(1)).max(1) < 1e-4]
        for ms in {tuple(sorted(int(g.of[ch[i]]) for i in x)) for x in I.tolist()}:
            if ms in seen: continue
            seen.add(ms)
            if k == 4 and any(quad[tuple(sorted((ms[0], ms[j])))] and quad[tuple(sorted(ms[i] for i in range(1, 4) if i != j))] for j in (1, 2, 3)): continue      # product of two letters already there
            T = tensors(g, ms); q = [sum(c * np.prod([pos.get(a, 0) for a in x]) for x, c in t.items()) for t in T]
            if not T: continue
            b = max(q, key=abs); one = tuple(next(iter(T[0])))
            if k == 2: quad[ms] = abs(b) > EPS
            (out if abs(b) > EPS else zero).append((one, b))
    return out, zero


class Words:
    """allowed products of the letters: integer programs"""

    def __init__(s, v, let):
        m = v.m; s.let = let; s.len = np.array([len(x) for x, _ in let], float); s.size = np.array([min(abs(z), 0.999) for _, z in let]); s.k = len(let); s.lib = np.array([v.lib[list(x)].sum(0) for x, _ in let]); s.R = np.array([[m.D[list(x)][:, i, f].sum() + m.N[list(x)][:, i].sum() for i in range(3) for f in range(3)] for x, _ in let])
        s.A = np.vstack([np.c_[s.lib.T, np.zeros((22, 9))], np.c_[s.R.T, -3 * np.eye(9)]]); s.b = np.r_[np.zeros(22), np.ones(9)]

        if STRICT: q = np.array([spin(m, np.array(x)).sum(0) for x, _ in let]); s.q = q; s.A = np.vstack([np.c_[s.A, np.zeros((len(s.A), 3))], np.c_[q.T, np.zeros((3, 9)), -9 * np.eye(3)]]); s.b = np.r_[s.b, [3.0] * 3]
        s.e = s.A.shape[1] - s.k

    def find(s, cost, extra=(), top=60, tl=5, low=1):
        r = milp(np.r_[cost, np.zeros(s.e)], integrality=np.ones(s.k + s.e), bounds=Bounds(0, 40), constraints=[LinearConstraint(s.A, s.b, s.b), LinearConstraint(np.r_[s.len, np.zeros(s.e)][None], low, top), *extra], options={"time_limit": tl}); return (None, r.status == 2) if r.x is None else (np.round(r.x[: s.k]), r.status == 0)

    def broken(s, top=40, tl=4):
        """shortest terms outside the span until no common weight is left: (orders, the term that breaks it, all proved, rows, a weight that the earlier terms share)"""
        rows, orders, sure, share = np.zeros((0, s.k + 1)), [], True, None; rng = np.random.default_rng(0)
        while True:
            nl = np.linalg.svd(rows, full_matrices=True)[2][np.linalg.matrix_rank(rows, tol=1e-7) :] if len(rows) else np.eye(s.k + 1)
            if abs(nl[:, -1]).max() < 1e-7: return orders, rows[-1], sure, rows, share
            u = rng.normal(size=len(nl)) @ nl; share = -u / u[-1]; best, low = None, orders[-1] if orders else 1      # a random direction sees every term outside the span
            for w in (u, -u):
                n, ok = s.find(s.len, [LinearConstraint(np.r_[w[: s.k], np.zeros(s.e)][None], 1e-3 - w[s.k], np.inf)], top if best is None else best[0], tl, low); sure &= ok
                if n is not None and (best is None or n @ s.len < best[0]): best = (int(n @ s.len), n)
                if best and best[0] == low: break                                 # orders never go down: nothing shorter is left
            if best is None: return orders, None, sure, rows, share
            rows = np.vstack([rows, np.r_[best[1], 1]]); orders.append(best[0])

    def largest(s, w, top=40, tl=4):
        """largest product whose weight is not one"""
        out = []
        for e in (1, -1):
            n, _ = s.find(-np.log(s.size), [LinearConstraint(np.r_[e * w[: s.k], np.zeros(s.e)][None], 1e-3 + e, np.inf)], top, tl)
            if n is not None: out.append((float(np.prod(s.size**n)), int(n @ s.len), n))
        return max(out, key=lambda z: z[0]) if out else None

    def second(s, w, t, top=40, tl=4):
        """shortest product whose weight is neither one nor that of the first breaking term t (t itself if its weight is zero): what holds the direction that the common weight leaves free"""
        p = float(w[: s.k] @ t[:-1])
        if abs(p) < 1e-6: return int(t[:-1] @ s.len)
        a, b = sorted((1.0, p)); out = []
        for lo, hi in ((-np.inf, a - 1e-3), (a + 1e-3, b - 1e-3), (b + 1e-3, np.inf)):
            if lo < hi: n, _ = s.find(s.len, [LinearConstraint(np.r_[w[: s.k], np.zeros(s.e)][None], lo, hi)], top, tl); out += [int(n @ s.len)] if n is not None else []
        return min(out) if out else None

    def ever(s):
        """can any product, with any powers and signs, break it?  False: an exact R symmetry of order three is left and the constant is zero for ever (Smith normal form)"""
        from sympy import ZZ, Matrix
        from sympy.matrices.normalforms import smith_normal_form as snf
        A = np.round(np.c_[s.A]).astype(int); f = lambda M: [abs(int(x)) for x in np.diag(np.array(snf(Matrix(M.tolist()), domain=ZZ)).astype(object)) if x != 0]; a, c = f(A), f(np.c_[A, np.round(s.b).astype(int)]); return len(a) == len(c) and np.prod(np.array(a, object)) == np.prod(np.array(c, object))


def flows(v, s, p):
    """F' at the point, and the complex gauge turns of the point"""
    k = s.k; q = np.r_[p, 1]; F = np.zeros((s.nF, k + 1), complex); V = q[s.Ty]; pos = {a: i for i, a in enumerate(s.E)}; T = []
    for i in range(4): np.add.at(F, (s.Ti, s.Ty[:, i]), s.Tc * np.delete(V, i, 1).prod(1))
    for r in np.vstack([v.g.pos, -v.g.pos]):
        t = np.zeros(k, complex)
        for a in s.E:
            u = v.g.up(a, r)
            if u and u[0] in pos: t[pos[u[0]]] += u[1] * p[pos[a]]
        if abs(t).max() > 1e-9: T.append(t)
    return F[:, :k], np.vstack([v.X[s.E].T * p, *T])


def one(v, s, p, top=40):
    """the gate at one exact point"""
    a = np.nonzero(abs(p) > 1e-4)[0]; on = [s.E[i] for i in a]; let, zero = letters(v, on, p[a]); w = Words(v, let); o, t, sure, rows, share = w.broken(top); F, T = flows(v, s, p); q = np.linalg.svd(F, compute_uv=False)
    r = dict(on=len(on), miss=float(f"{abs(s.f(np.r_[p.real, p.imag])).max():.0e}"), gauge=float(f"{abs(F @ T.T).max():.0e}"), letters=len(let), dead=len(zero), orders=o, breaks=None if t is None else o[-1], proved=bool(sure), massless=s.k - int((q > 1e-7).sum()) - int(np.linalg.matrix_rank(T, tol=1e-6)))
    if t is not None: r["second"] = w.second(share, t); z = w.largest(share, top); r["size"], r["order"] = (float(f"{z[0]:.1e}"), z[1]) if z else (None, None)
    return r


TAG = "_strict" if STRICT else ""
STORE = L.HERE / f"build_const_points{TAG}.json"


def points(name, budget="50", cap="0.8", per="1.0"):
    """exact points of every type of parity and top of a class (solver of build_sixthree), stored: at most three per type, different fields on, fewest light triplets first"""
    v = X.load(name); print("lattice signs that do not close", v.g.check()); S, T_ = X.types(v); R = json.loads(STORE.read_text()) if STORE.exists() else {}; t0 = time.time()
    for _k, Z in T_:
        key = f"{name} {Z[0]}"
        if key in R: continue
        if time.time() - t0 > float(budget): print("to be continued"); break
        E, (h, t) = S[Z[0]]; B.setp(v, h); v.t = t; s, out, i = X.solve(v, list(E), 0, float(per), float(cap), most=3); d = {}
        for p in out:
            q = X.look(v, s, p); u = tuple(np.nonzero(abs(p) > 1e-4)[0].tolist())
            if u not in d or q["light"] < d[u][0]["light"]: d[u] = (q, p)
        best = sorted(d.values(), key=lambda z: (z[0]["light"], z[0]["extra"], z[0]["largest"]))[:3]; R[key] = dict(sets=len(Z), starts=i, found=len(out), points=[dict(look=q, re=p.real.tolist(), im=p.imag.tolist()) for q, p in best]); STORE.write_text(json.dumps(R))
    STORE.write_text(json.dumps(R)); print(name, "types", len(T_), "done", sum(z.startswith(name + " ") for z in R), "with a point", sum(z.startswith(name + " ") and bool(R[z]["points"]) for z in R))


def gate(name, budget="50", top="40"):
    """the rule at the stored points of a class"""
    v = X.load(name); S, _ = X.types(v); R = json.loads(STORE.read_text()); t0 = time.time()
    for key, z in R.items():
        if not key.startswith(name + " "): continue
        E, (h, t) = S[int(key.split()[1])]; todo = [q for q in z["points"] if "gate" not in q]
        if not todo: continue
        if time.time() - t0 > float(budget): print("to be continued"); break
        B.setp(v, h); v.t = t; s = X.Sys(v, list(E), 1.4, 0)
        for q in todo: q["gate"] = one(v, s, np.array(q["re"]) + 1j * np.array(q["im"]), int(top)); print(key, "light", q["look"]["light"], "extra", q["look"]["extra"], q["gate"], round(time.time() - t0), flush=True); STORE.write_text(json.dumps(R))
    STORE.write_text(json.dumps(R))


class Whole(X.Sys):
    """D = 0 and F = 0 with every allowed product up to `top` fields: three to five from the tensors of build_sixthree, longer ones as products of letters (all letters of the set, each letter a function of its components), one random strength each"""

    def __init__(s, v, E, top=8, seed=0):
        super().__init__(v, E, 1.4, seed); s.top = top; g = getattr(v, "h_", v.g); s.all = [*E, *[b for b in v.even if b not in set(E)]]; s.n = len(s.all); pos = {a: i for i, a in enumerate(s.all)}; s.sel = np.array([pos[x] for x in sorted(Q.binomials(v, 5))]); s.rest = np.array([x for x in range(s.n) if x not in set(s.sel.tolist())], int)
        ch = [a for a in s.all if g.name[int(g.of[a])][2] > 0]; one_, s.L = [((a,), 0) for a in s.all if a not in set(ch)], [[([pos[a]], 1.0)] for a in s.all if a not in set(ch)]; P = g.P[ch]
        quad = {}; probe = np.random.default_rng(11).normal(size=(12, s.n)) + 1j * np.random.default_rng(12).normal(size=(12, s.n))
        for k in (2, 3, 4):
            I = np.array(list(itertools.combinations_with_replacement(range(len(ch)), k))); I = I[abs(P[I].sum(1)).max(1) < 1e-4]
            for ms in sorted({tuple(sorted(int(g.of[ch[i]]) for i in x)) for x in I.tolist()}):
                TT = [[([pos[a] for a in x], c) for x, c in T.items() if all(a in pos for a in x)] for T in tensors(g, ms)]; TT = [m for m in TT if m]
                if k == 4 and TT:                                                       # only what is not a product of two letters of two fields
                    val = lambda m: np.array([sum(c * np.prod(q[x]) for x, c in m) for q in probe]); pr = [quad[a] * quad[b] for j in (1, 2, 3) for a, b in [(tuple(sorted((ms[0], ms[j]))), tuple(sorted(ms[i] for i in range(1, 4) if i != j)))] if a in quad and b in quad]; rk = lambda V: np.linalg.matrix_rank(np.array(V), tol=1e-6) if V else 0; keep = []
                    for m in TT:
                        if rk([*pr, val(m)]) > rk(pr): keep.append(m); pr.append(val(m))
                    TT = keep
                for m in TT:
                    one_.append((tuple(s.all[x] for x in m[0][0]), 0)); s.L.append(m)
                    if k == 2: quad[ms] = np.array([sum(c * np.prod(q[x]) for x, c in m) for q in probe])
        w = Words(v, one_); n = len(one_); ln = w.len.astype(int); rng = np.random.default_rng(5); h = np.round(w.lib).astype(np.int64) @ rng.integers(-(2**40), 2**40, 22); m = (top + 1) // 2 + 1; lev = [(np.zeros((1, 0), int), np.zeros(1, np.int64), np.zeros(1, int), np.zeros(1, int))]
        while True:                                                                     # products of letters in non-decreasing order, up to half the length
            x, hh, ll, last = lev[-1]; r, j = np.nonzero((np.arange(n)[None] >= last[:, None]) & (ll[:, None] + ln[None] <= m))
            if not len(r): break
            lev.append((np.c_[x[r], j], hh[r] + h[j], ll[r] + ln[j], j))
        wd = max(z[0].shape[1] for z in lev); A = np.vstack([np.pad(z[0], ((0, 0), (0, wd - z[0].shape[1])), constant_values=n) for z in lev]); H1, L1 = np.concatenate([z[1] for z in lev]), np.concatenate([z[2] for z in lev]); o = np.argsort(H1, kind="stable"); hs = H1[o]; lo, hi = np.searchsorted(hs, -H1, "left"), np.searchsorted(hs, -H1, "right"); c = hi - lo; r = np.repeat(np.arange(len(H1)), c); q = o[np.arange(c.sum()) - np.repeat(np.cumsum(c) - c, c) + np.repeat(lo, c)]; ok = (L1[r] + L1[q] >= 6) & (L1[r] + L1[q] <= top) & (L1[r] <= L1[q]) & (L1[q] - L1[r] <= max(3, 2 * m - top)); M = np.unique(np.sort(np.c_[A[r[ok]], A[q[ok]]], 1), axis=0); R_ = np.vstack([w.R, np.zeros(9)]); z = R_[M].sum(1) - 1; M = M[((z % 3 == 0) & (z >= 0)).all(1)]; M = M[((np.vstack([w.q, np.zeros(3, int)])[M].sum(1) - 3) % 9 == 0).all(1)] if STRICT else M
        s.N = np.zeros((len(M), n + 1), int)
        for i in range(M.shape[1]): np.add.at(s.N, (np.arange(len(M)), M[:, i]), 1)
        s.N = s.N[:, :n]; s.count = dict(sorted(collections.Counter((s.N @ ln).tolist()).items())); rng = np.random.default_rng([seed, 77]); s.cc = 1.4 ** rng.uniform(-1, 1, len(M)) * rng.choice([-1, 1], len(M)); s.w, s.fullN, s.fullL = w, s.N, s.L; u = np.nonzero(s.N.any(0))[0]; s.N, s.L, s.scale = s.N[:, u], [s.L[j] for j in u], 1.0

    def longer(s, p, top=20, half=1e-6, least=1e-10, seed=0):
        """add the closed products of top + 1 to `top` fields that are not negligible at the point p: letters alive there, and at most one that is zero (what F asks)"""
        P = np.r_[p, np.zeros(s.n - s.k)]; V = np.array([abs(sum(c * np.prod(P[m]) for m, c in l)) for l in s.fullL]); al = np.nonzero(V > 1e-9)[0]; ze = np.nonzero(V <= 1e-9)[0]; w = s.w; n = len(V); ln = w.len.astype(int); rng = np.random.default_rng(5); h = np.round(w.lib).astype(np.int64) @ rng.integers(-(2**40), 2**40, 22); al = al[np.argsort(-V[al])]
        lev = [(np.zeros((1, 0), np.int16), np.zeros(1, np.int64), np.zeros(1, int), np.zeros(1), np.zeros(1, int))]; lv = np.log(V[al])
        while True:
            x, hh, ll, sz, last = lev[-1]; r, j = np.nonzero((np.arange(len(al))[None] >= last[:, None]) & (ll[:, None] + ln[al][None] <= top // 2 + 1) & (sz[:, None] + lv[None] > np.log(half)))
            if not len(r): break
            lev.append((np.c_[x[r], al[j]].astype(np.int16), hh[r] + h[al[j]], ll[r] + ln[al[j]], sz[r] + lv[j], j))
        wd = max(z[0].shape[1] for z in lev); A = np.vstack([np.pad(z[0], ((0, 0), (0, wd - z[0].shape[1])), constant_values=n) for z in lev]); H1, L1, Z1 = (np.concatenate([z[i] for z in lev]) for i in (1, 2, 3)); o = np.argsort(H1, kind="stable"); hs = H1[o]; R_ = np.vstack([w.R, np.zeros(9, int)]).astype(int); got = []
        for x0 in [None, *ze.tolist()]:
            c = -(H1 + (h[x0] if x0 is not None else 0)); l0 = ln[x0] if x0 is not None else 0; lo, hi = np.searchsorted(hs, c, "left"), np.searchsorted(hs, c, "right"); c = hi - lo; r = np.repeat(np.arange(len(H1)), c); q = o[np.arange(c.sum()) - np.repeat(np.cumsum(c) - c, c) + np.repeat(lo, c)]; T = L1[r] + L1[q] + l0; ok = (T > s.top) & (T <= top) & (Z1[r] + Z1[q] > np.log(least)) & (Z1[r] >= Z1[q]); M = np.c_[A[r[ok]], A[q[ok]], np.full(int(ok.sum()), n if x0 is None else x0)]; z = R_[M].sum(1) - 1; M = M[((z % 3 == 0) & (z >= 0)).all(1)]; got.append(np.sort(M, 1))
        M = np.unique(np.vstack(got), axis=0); N = np.zeros((len(M), n + 1), int)
        for i in range(M.shape[1]): np.add.at(N, (np.arange(len(M)), M[:, i]), 1)
        N = N[:, :n]; g = np.random.default_rng([seed, 99]); s.fullN = np.vstack([s.fullN, N]); s.cc = np.r_[s.cc, 1.4 ** g.uniform(-1, 1, len(N)) * g.choice([-1, 1], len(N))]; u = np.nonzero(s.fullN.any(0))[0]; s.N, s.L = s.fullN[:, u], [s.fullL[j] for j in u]; return len(H1), dict(sorted(collections.Counter((N @ ln).tolist()).items()))

    def ext(s, z): return np.r_[z[: s.k] + 1j * z[s.k :], np.zeros(s.n - s.k)]

    def lets(s, p):
        V, G_ = np.zeros(len(s.L), complex), np.zeros((len(s.L), s.n), complex)
        for j, L_ in enumerate(s.L):
            for m, c in L_:
                V[j] += c * np.prod(p[m])
                for i in range(len(m)): G_[j, m[i]] += c * np.prod(p[m[:i] + m[i + 1 :]])
        return V, G_

    def long(s, p, second=False):
        """value, gradient and, if asked, second derivatives of the long products"""
        V, G_ = s.lets(p); n = len(s.L); g, H = np.zeros(n, complex), np.zeros((n, n), complex)
        if not len(s.N): return 0j, np.zeros(s.n, complex), np.zeros((s.n, s.n), complex)
        pw = lambda M: np.prod(np.where(M > 0, V[None] ** M, 1), 1); c = s.cc * s.scale
        for j in range(n):
            i = np.nonzero(s.N[:, j])[0]; M = s.N[i].copy(); e = c[i] * M[:, j]; M[:, j] -= 1; g[j] = e @ pw(M)
            if second:
                for l in np.nonzero(M.any(0))[0]:
                    if l >= j: q = M[:, l] > 0; K_ = M[q].copy(); f = e[q] * K_[:, l]; K_[:, l] -= 1; H[j, l] = H[l, j] = f @ pw(K_)
        W = c @ pw(s.N); out = None
        if second:
            out = G_.T @ H @ G_
            for j, L_ in enumerate(s.L):
                for m, c_ in L_:
                    for x in range(len(m)):
                        for y in range(len(m)):
                            if x != y: out[m[x], m[y]] += g[j] * c_ * np.prod([p[m[z]] for z in range(len(m)) if z not in (x, y)])
        return W, g @ G_, out

    def f(s, z):
        r = super().f(z)
        if s.scale == 0: return np.r_[r, np.zeros(2 * len(s.rest))]
        G_ = s.long(s.ext(z))[1]; a = len(s.J); r[a : a + s.nF] += G_[s.sel].real; r[a + s.nF : a + 2 * s.nF] += G_[s.sel].imag; return np.r_[r, G_[s.rest].real, G_[s.rest].imag]

    def jac(s, z):
        J = super().jac(z)
        if s.scale == 0: return np.vstack([J, np.zeros((2 * len(s.rest), 2 * s.k))])
        D = s.long(s.ext(z), True)[2][:, : s.k]; A = lambda M: np.vstack([np.c_[M.real, -M.imag], np.c_[M.imag, M.real]]); a = len(s.J); J[a : a + 2 * s.nF] += A(D[s.sel]); return np.vstack([J, A(D[s.rest])])

    def value(s, z):
        """W at the point: short terms and long terms"""
        P = s.ext(z); y = np.r_[P[: s.k], 1]; pos = {a: i for i, a in enumerate(s.all)}; keys = np.array([pos[x] for x in sorted(Q.binomials(s.v, 5))]); return complex((s.Tc * y[s.Ty].prod(1) / ((s.Ty < s.k).sum(1) + 1) * P[keys[s.Ti]]).sum()), complex(s.long(P)[0])

    def free(s, z, cut=1e-10):
        """chiral directions left without mass, less the complex gauge turns"""
        a = len(s.J); sc = s.jac(z)[a : a + 2 * s.nF]; F = sc[: s.nF, : s.k] - 1j * sc[: s.nF, s.k :]; D = s.long(s.ext(z), True)[2][s.rest][:, : s.k]; w = np.linalg.svd(np.vstack([F, D]), compute_uv=False); T = flows(s.v, s, z[: s.k] + 1j * z[s.k :])[1]; return s.k - int((w > cut).sum()) - int(np.linalg.matrix_rank(T, tol=1e-6)), [float(f"{x:.0e}") for x in w[w > cut][-3:]]


def wholes(name, top="8", secs="15", budget="3000", seed="0"):
    """`whole` for every type of a class that has a point with short terms; summary stored"""
    f = L.HERE / f"build_const_scan{TAG}.json"; D = json.loads(f.read_text()) if f.exists() else {}; R = json.loads(STORE.read_text()); t0 = time.time()
    for key, z in R.items():
        n = f"{key} {top} {seed}"
        if not key.startswith(name + " ") or not z["points"] or n in D or time.time() - t0 > float(budget): continue
        D[n] = whole(key.replace(" ", "/"), top, secs, seed); f.write_text(json.dumps(D))


def whole(key, top="8", secs="35", seed="0", cap="0.8", first="0"):
    """vacua of one type (KEY = class/type) with every product up to `top` fields: solved from random starts; then the rule on what is left"""
    name, n = key.split("/"); v, S = sets_of(name); E, (h, t) = S[int(n)]; B.setp(v, h); v.t = t; t0 = time.time(); s = Whole(v, list(E), int(top), int(seed)); print(key, "fields", s.k, "even", s.n, "letters", len(s.L), "products by length", s.count, "seconds", round(time.time() - t0), flush=True)
    J = [j for j in v.joins if set(j) <= set(E)]; K_ = [[j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)]; rng = np.random.default_rng([int(seed), int(first)]); f = L.HERE / f"build_const_whole{TAG}.json"; D = json.loads(f.read_text()) if f.exists() else {}; t0 = time.time(); hist, why, sol = [], collections.Counter(), []
    while time.time() - t0 < float(secs):
        a, b = (x[rng.integers(len(x))] for x in K_); s.low = [(E.index(a[0]), 0.05**2), (E.index(b[0]), 0.05**2)]; s.scale = 0.0; z, e = X.newton(s, rng.uniform(-0.3, 0.3, 2 * s.k), float(cap))
        if e > 1e-9: hist.append("no short"); continue
        s.scale = 1.0; z, e = X.newton(s, z, float(cap), 100); hist.append(float(f"{e:.0e}")); r = s.f(z); m = len(s.J)
        if e > 1e-11: why["D" if abs(r[:m]).max() > 0.3 * abs(r).max() else "join" if abs(r[len(r) - 2 * len(s.rest) - 2 : len(r) - 2 * len(s.rest)]).max() > 0.3 * abs(r).max() else "F"] += 1; continue
        P = z[: s.k] + 1j * z[s.k :]; W = s.value(z); q = one(v, s, P); q.pop("orders"); q.update(W=f"{abs(sum(W)):.0e}", free=s.free(z), look=X.look(v, s, P)); print("  ", q, flush=True); sol.append(q); D.setdefault(f"{key} {top} {seed}", []).append({**q, "re": P.real.tolist(), "im": P.imag.tolist()}); f.write_text(json.dumps(D))
    r = dict(products=s.count, starts=sum(x != "no short" for x in hist), solved=len(sol), fails=dict(why), least=sorted(x for x in hist if x != "no short")[:4], points=sol); print("  ", {**r, "points": len(sol)}, flush=True); return r


@functools.cache
def sets_of(name):
    """a class and its types, loaded once"""
    v = X.load(name); Q.m68 = lambda: v; return v, Q.sets()[1]


def stored(key, i, top, seed="0"):
    """a vacuum stored by `whole`"""
    D = json.loads((L.HERE / f"build_const_whole{TAG}.json").read_text()); q = D[f"{key} {top} {seed}"][int(i)]; name, n = key.split("/"); v, S = sets_of(name); E, (h, t) = S[int(n)]; B.setp(v, h); v.t = t; return v, list(E), q, np.array(q["re"]) + 1j * np.array(q["im"])


def reach(key, i, top="10", seed="0", want="1e-12 1e-11 1e-10 1e-9 1e-8"):
    """a stored vacuum moved along its free directions, D = 0 and F = 0 kept, until the largest product that breaks the weight has the size asked; and what holds the free directions"""
    v, E, q, p = stored(key, i, top, seed); s = Whole(v, E, int(top), int(seed)); J = [j for j in v.joins if set(j) <= set(E) and all(abs(p[E.index(x)]) > 0.0499 for x in j)]; s.low = [(E.index(next(j[0] for j in J if bool(v.w1[j[0], :2].any()) == c)), 0.05**2) for c in (False, True)]
    z = np.r_[p.real, p.imag]; print("miss", f"{abs(s.f(z)).max():.0e}", "largest", round(abs(p).max(), 2)); a = np.nonzero(abs(p) > 1e-4)[0]; let, _ = letters(v, [E[j] for j in a], p[a]); w = Words(v, let); o, t, sure, rows, share = w.broken(40); print("orders", o, "proved", sure)
    more = rows; full = len(let) - int(np.linalg.matrix_rank(w.lib, tol=1e-7)); rk = int(np.linalg.matrix_rank(more[:, :-1], tol=1e-7)); print("letters", len(let), "neutral combinations", full, "fixed by the terms up to the break", rk)
    def show(n, x): return [([v.lab(b) for b in let[j][0]], int(n[j]), f"{abs(let[j][1]):.2g}") for j in np.nonzero(n)[0]]
    b = w.largest(share); print("largest that breaks:", b[1], "values, size", f"{b[0]:.1e}", show(b[2], w)); print("first that breaks:", int(t[:-1] @ w.len), f"{np.prod(w.size ** t[:-1]):.1e}", show(t[:-1], w))
    pos = {x: j for j, x in enumerate(E)}; cand = {tuple(b[2]), tuple(t[:-1])}
    poly = []                                                                       # letters of the candidate terms as functions of the fields
    for x, _ in let:
        if len(x) == 1: poly.append([([pos[x[0]]], 1.0)]); continue
        g = getattr(v, "h_", v.g); ms = tuple(sorted(int(g.of[y]) for y in x)); T = max(g.tensors(ms), key=lambda T: abs(sum(c * np.prod([p[pos[y]] if y in pos else 0 for y in m]) for m, c in T.items()))); poly.append([([pos[y] for y in m], c) for m, c in T.items() if all(y in pos for y in m)])
    f0, j0 = s.f, s.jac; out = []
    for n in cand:
        n = np.array(n); on = np.nonzero(n)[0]; zz = z
        def lg(z):
            P = z[: s.k] + 1j * z[s.k :]; val, g = 0.0, np.zeros(s.k, complex)
            for j in on:
                V = sum(c * np.prod(P[m]) for m, c in poly[j]); G_ = np.zeros(s.k, complex)
                for m, c in poly[j]:
                    for x in range(len(m)): G_[m[x]] += c * np.prod(P[m[:x] + m[x + 1 :]])
                val += n[j] * np.log(abs(V)); g += n[j] * G_ / V
            return val, np.r_[g.real, -g.imag]
        for goal in map(float, want.split()):
            c = 0.05; s.f = lambda z: np.r_[f0(z), c * max(0.0, np.log(goal) - lg(z)[0])]; s.jac = lambda z: np.vstack([j0(z), -c * lg(z)[1] * (lg(z)[0] < np.log(goal))]); z1, e = X.newton(s, zz, 0.8, 150); P = z1[: s.k] + 1j * z1[s.k :]; ok = e < 1e-10; out.append((goal, ok)); s.f, s.jac = f0, j0; r = one(v, s, P) if ok else {}; k = X.look(v, s, P) if ok else {}
            print("  term of", int(n @ w.len), "values, size asked", goal, "miss", f"{e:.0e}", "reached", f"{np.exp(lg(z1)[0]):.1e}", dict(largest=k.get("largest"), breaks=r.get("breaks"), second=r.get("second"), top_size=r.get("size"), W=f"{abs(sum(s.value(z1))):.0e}", extra=k.get("extra"), light=k.get("light"), masses=k.get("masses"), massless=s.free(z1)[0]) if ok else "", flush=True)
            if not ok: break
            zz = z1; best = P
            f = L.HERE / "build_const_best.json"; f.write_text(json.dumps(dict(key=key, top=int(top), seed=int(seed), goal=goal, fields=E, re=best.real.tolist(), im=best.imag.tolist())))


def last(top="24", half="1e-5", least="1e-10", rounds="2", base="8", key="", i="0"):
    """the best vacuum (`reach`) with the products of eleven to `top` fields that count there added: does the constant stay?  Rebuilt around the new point after each round"""
    if key: v, E, b, _ = stored(key, i, base); b = dict(b, seed=0)
    else: b = json.loads((L.HERE / "build_const_best.json").read_text()); name, n = b["key"].split("/"); v, S = sets_of(name); E, (h, t) = S[int(n)]; B.setp(v, h); v.t = t
    p = np.array(b["re"]) + 1j * np.array(b["im"]); t0 = time.time(); J = [j for j in v.joins if set(j) <= set(E) and all(abs(p[E.index(x)]) > 0.0499 for x in j)]
    for r in range(int(rounds)):
        s = Whole(v, list(E), int(base), b["seed"]); s.low = [(E.index(next(j[0] for j in J if bool(v.w1[j[0], :2].any()) == c)), 0.05**2) for c in (False, True)]; hp, cnt = s.longer(p, int(top), float(half), float(least)); z = np.r_[p.real, p.imag]; print("round", r, "half products", hp, "added", cnt, "miss before", f"{abs(s.f(z)).max():.1e}", "seconds", round(time.time() - t0), flush=True); z, e = X.newton(s, z, 0.8, 200); p = z[: s.k] + 1j * z[s.k :]; q = one(v, s, p); q.pop("orders"); k = X.look(v, s, p); print("   miss", f"{e:.0e}", "W", f"{abs(sum(s.value(z))):.1e}", q, "largest", k["largest"], "joins", k["joins"], "extra", k["extra"], "light", k["light"], "free", s.free(z), "seconds", round(time.time() - t0), flush=True)


def m69(top="8", secs="25", first="0", step="2", far="0"):
    """the two points of M69 stored by build_sixthree (terms up to five fields): the rule there, then with every product up to `top` fields, solved again from the point and from the point shaken"""
    D = json.loads((L.HERE / "build_sixthree_points.json").read_text()); v, S = sets_of("53-5"); f = L.HERE / f"build_const_whole{TAG}.json"; W = json.loads(f.read_text()) if f.exists() else {}
    for key, b in list(D.items())[int(first) :: int(step)]:
        n, seed = int(key.split()[1]), int(key.split()[2]); E, (h, t) = S[n]; B.setp(v, h); v.t = t; E = list(E); p = np.zeros(len(E), complex)
        for a, x, y in zip(b["fields"], b["re"], b["im"], strict=True): p[E.index(a)] = x + 1j * y
        s = Whole(v, E, int(top), seed); J = [j for j in v.joins if set(j) <= set(E) and all(abs(p[E.index(x)]) > 0.0499 for x in j)]; s.low = [(E.index(next(j[0] for j in J if bool(v.w1[j[0], :2].any()) == c)), 0.05**2) for c in (False, True)]; s.scale = 0.0; q = one(v, s, p); print(key, "with terms up to five fields:", q, flush=True)
        s.scale = 1.0; z0 = np.r_[p.real, p.imag]; print("   products", s.count, "miss of F with them", f"{abs(s.f(z0)).max():.0e}", flush=True); rng = np.random.default_rng(0); t0 = time.time(); hist = []
        while time.time() - t0 < float(secs) and len([x for x in hist if x < 1e-11]) < 3:
            z, e = X.newton(s, z0 + (rng.normal(size=2 * s.k) * 0.03 * len(hist)), 0.8, 150); hist.append(float(f"{e:.0e}"))
            if e < 1e-11: P = z[: s.k] + 1j * z[s.k :]; q = one(v, s, P); q.pop("orders"); k = X.look(v, s, P); print("   solved:", q, "W", f"{abs(sum(s.value(z))):.0e}", "light", k["light"], "extra", k["extra"], "largest", k["largest"], flush=True); W.setdefault(f"53-5/{n} {top} {seed}", []).append({**q, "re": P.real.tolist(), "im": P.imag.tolist()}); f.write_text(json.dumps(W))
        print("   misses", hist)
        if int(far) and W.get(f"53-5/{n} {top} {seed}"): reach(f"53-5/{n}", 0, top, seed)


def m67(secs="30", top="12"):
    """M67 (hidden SU(4) whole): parity of build-su4 with every field that D = 0 allows; first the letters all on, then vacua with every product up to `top` fields"""
    U = Q.U; v = U.make("M67"); v.t0 = float(np.linalg.norm(v.tr)); B.setp(v, 1654788); v.t = None; E = U.flat(v, v.even); v.g = X.Group(v); print("fields", len(E), "even", len(v.even), "charged under a hidden group", sum(v.g.name[int(v.g.of[a])][2] > 0 for a in E), "signs that do not close", v.g.check()); w = Words(v, [((a,), 0.37) for a in E]); o, t, sure, _, sh = w.broken(40); print("every field on: orders", o, "breaks", o[-1] if t is not None else None, "proved", sure, "second", w.second(sh, t) if t is not None else None)
    J = [j for j in v.joins if set(j) <= set(E)]; print("joins allowed", [["colour" if v.w1[j[0], :2].any() else "weak", len(j)] for j in J])
    for need in (True, False):
        s = Whole(v, E, int(top)); rng = np.random.default_rng(0); t0 = time.time(); hist, seen = [], {}; K_ = [[j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)]
        while time.time() - t0 < float(secs) / 2:
            s.low = [(E.index(x[rng.integers(len(x))][0]), 0.05**2) for x in K_] if need else []; z, e = X.newton(s, rng.uniform(-0.4, 0.4, 2 * s.k), 1.2, 150); hist.append(e)
            if e < 1e-11: P = z[: s.k] + 1j * z[s.k :]; k = tuple(np.nonzero(abs(P) > 1e-4)[0].tolist()); seen.setdefault(k, (one(v, s, P), f"{abs(sum(s.value(z))):.0e}", round(float(abs(P).max()), 2)))
        print("both joins asked" if need else "joins not asked", "products", s.count, "starts", len(hist), "solved", sum(x < 1e-11 for x in hist), "least miss", f"{min(hist):.0e}"); [print("   ", dict(on=q["on"], breaks=q["breaks"], proved=q["proved"], massless=q["massless"]), "W", W, "largest", m, "joins on", sum(set(j) <= {E[i] for i in k} for j in J)) for k, (q, W, m) in list(seen.items())[:6]]


def exact(name="53-1"):
    """at the vacua stored by `whole`: is the constant zero for ever (an exact order-three R symmetry left, combined with the charges)?"""
    D = json.loads((L.HERE / f"build_const_whole{TAG}.json").read_text()); v = X.load(name); S, _ = X.types(v); c = collections.Counter()
    for key, Z in D.items():
        if not key.startswith(name + "/"): continue
        E, (h, t) = S[int(key.split()[0].split("/")[1])]; B.setp(v, h); v.t = t
        for q in Z: p = np.array(q["re"]) + 1j * np.array(q["im"]); a = np.nonzero(abs(p) > 1e-4)[0]; w = Words(v, letters(v, [E[i] for i in a], p[a])[0]); c[key, "breaks " + str(q["breaks"]), "can break at some length" if w.ever() else "zero for ever"] += 1
    [print("  ", *k, "| vacua", n) for k, n in c.items()]


def phases():
    """the turn of one plane by a third, written as a shift: momenta of the twisted fields of the three classes, their phases, and the check that the rule of the string is that symmetry"""
    a1, a2 = np.array([2**0.5, 0]), np.array([-(0.5**0.5), 1.5**0.5]); rho = a1 + a2; c, s_ = -0.5, 0.75**0.5; R = np.array([[c, -s_], [s_, c]]); e = [np.linalg.matrix_power(R, k) @ rho / 3 for k in range(3)]; lat = np.linalg.inv(np.array([a1, a2]).T)
    print("twice the weight of the twisted fields", [round(float(x @ x), 4) for x in e], "(2/9)", "; sum of the three momenta", round(float(abs(sum(e)).max()), 12), "; difference of two, in roots", np.round(lat @ (e[1] - e[0]), 3).tolist()); ph = [float(rho @ x) / 3 for x in e]; print("phase of the turn on each class, in turns", np.round(ph, 4).tolist(), "= 2/9, -1/9, -1/9")
    bad = n = 0; eq = 0                                                             # products of twisted fields of one plane: (n of each class with turn 1/3, with turn 2/3, untwisted of the plane)
    for x in itertools.product(range(5), repeat=7):
        a, b, u = np.array(x[:3]), np.array(x[3:6]), x[6]; r = a - b - (1 - b.sum() - u)
        if sum(x) < 1 or sum(x) > 8 or (r % 3).any() or r.min() < 0: continue
        n += 1; q = (a.sum() + 2 * b.sum()) / 3 + u; t = q / 3 + sum((a - b) * np.array(ph)) - 1 / 3; bad += abs(t - round(t)) > 1e-9; w = (q - 1) / 3; eq += abs(w - round(w)) > 1e-9
    print("products of one plane allowed by the rule, up to eight fields", n, "; not invariant under the turn with those phases", bad, "; not invariant if the three phases were equal", eq)


def twins():
    """the 69 strings that pass the filters of build-quiet: do those of one class have the same hidden matter and the same number of allowed products of three to five neutral fields?"""
    import contextlib
    import io
    t0 = time.time()
    for i in (53, 70):
        for a, (_, Z) in enumerate(Q.survivors(i)):
            c = collections.Counter()
            for m in Z:
                v = Q.make(i, *m); g = X.Group(v); N = [x for x in range(v.n) if v.neu[x] and not v.ch[x]]
                with contextlib.redirect_stdout(io.StringIO()): W = Q.U.monomials(v, N, 5)
                c[len(N), tuple(sorted(collections.Counter((len(q), g.name[k][2]) for k, q in g.mem.items() if g.name[k][2] > 0).items())), tuple(len(x) for x in W.values())] += 1
            print(f"{i}-{a}", "strings", len(Z), "different signatures", len(c), [(n, k[0], k[2]) for k, n in c.items()], round(time.time() - t0), flush=True)


if __name__ == "__main__":
    c, *a = sys.argv[1:]; print("==", c, *a, flush=True); globals()[c](*a)

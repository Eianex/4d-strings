#!/usr/bin/env python3
# ruff: noqa: B023, E402, E501, E701, E702, E731, E741, N803, N806
"""build-light25: which of the extra pairs of the strings of build-six2 stay light by an exact rule, and do they join the forces? (report build-light25.md)

C74, PURE, M (environment): as in build_six2.py
rules PLACE [2]: sets of neutral values that keep an exact rule under which the superpotential itself is charged (all orders), with D = 0
seek PLACE [all] : every rule of order three of the superpotential, alone and with each parity: what it forbids to weigh, D = 0
live PLACE D,H,Q,S : the sets of values whose rule leaves D triplets, H doublets (Higgs in), Q quark doublets and S components of SO(8) matter at m: real powers, strict miss, proton, top, SU(8)
sets PLACE [X] : every set of the extra coloured and weak pairs at the scale of SU(8), at m or at sqrt(m M) that brings the miss below 0.5 and below 1
"""
import collections
import itertools
import math
import sys

import build_six2 as Z  # first: it brings the line of order two

import build_count74 as B  # isort: skip
import build_pureworld as PW
import numpy as np
from build_onesize import INV, slope

C, L = collections.Counter, Z.L
PW.SIZE_OF_FORCE[0] = 6.; W = 1 / np.array([5 / 3, 1, 1])
ODD = (("1", 3.), ("2", 0.), ("3", 1.))              # what the eights of SU(8) can carry
SCALES = ("scale of SU(8)", "m", "sqrt(m M)")


def name(k): return f"{k[0]}({k[1]:g}/6)"


def grid(e, x, b, load, ys=np.arange(9, 27, .1)):
    """(y, m, log M / m, log M / scale of SU(8)) for every 1/alpha of the string and brake 1/5, 1, 5"""
    l = -math.log(x); out = []
    for y in ys:
        for f in (.2, 1., 5.):
            m = PW.brake(y, f) * x**(e / 6)
            if m >= 1e3: T = math.log(PW.string(y) / m); out.append((y, m, T, min(T, (2 * math.pi * y + load * l) / b)))
    return np.array(out)


def misses(G, tab, odd, x):
    """V[i] = 1/alpha_i(from below) - y at every point of the grid; tab {kind: {n: pairs}} at x^n"""
    l = max(-math.log(x), 0.); y, m, T, T8 = G.T; v = np.array([INV(q) for q in m]) + np.outer(T, PW.BS) / PW.PI2
    for k, z in tab.items():
        for n, u in z.items(): v -= np.outer(np.minimum(T, n * l), slope(k)) * u / PW.PI2
    for k, u in odd.items(): v -= np.outer(T8, slope(k)) * u / PW.PI2
    return v * W - y[:, None]


def rest(tab, light):
    """the table without the light pairs, the longest waiting first"""
    t = {k: dict(v) for k, v in tab.items()}
    for k, u in light.items():
        while u > 0:
            n = max(q for q, v in t[k].items() if v > 0); d = min(u, t[k][n]); t[k][n] -= d; u -= d
    return t


def sets(place, x=None):
    s = Z.string(place); r = {e: P for e, P in Z.signs(s, Z.tops(s))[0].items() if L.flat(s.X[list(e)], s.t) is not None}; e0 = next(iter(r)); s.set(np.array(e0)); x = float(x or Z.size(s, s.N)[15])
    tab, fam = Z.content(s); e = B.content(s, 4)[2]; load = Z.cost(Z.heavy(s)); odd = {k: v for k, v in fam.items() if v}; assert all(k in ODD for k in odd), odd
    tab = rest(tab, {("2", 3.): 1}); G = grid(e, x, Z.b8(s), load); y, m, T, T8 = G.T; K = [k for k in tab if k[0] != "1" and k not in ODD]; top = [int(sum(tab[k].values())) for k in K]
    print("string", Z.M0, place, "x", x, "SO(8) exponent", e, "| pairs to choose from, the light Higgs pair out:", dict(zip(map(name, K), top, strict=True)), "| no light pair: miss", round(float(abs(misses(G, tab, odd, x)).max(1).min()), 2), "| and the rest at the string:", round(float(abs(misses(G, {k: v for k, v in tab.items() if k[0] == "1"}, odd, x)).max(1).min()), 2))
    for how in ("rest at x^n", "rest at the string"):
        for t, D in zip(SCALES, (T8, T, T / 2), strict=True):
            good, near, ways, full = [], 0, 0, 0
            for u in itertools.product(*[range(n + 1) for n in top]):
                base = rest(tab, dict(zip(K, u, strict=True))) if how == "rest at x^n" else {k: v for k, v in tab.items() if k[0] == "1"}; v = misses(G, base, odd, x) - np.outer(D, sum(slope(k) * n for k, n in zip(K, u, strict=True)) * W) / PW.PI2
                a = abs(v).max(1); i = int(a.argmin()); w = math.prod(math.comb(n, q) for n, q in zip(top, u, strict=True)); full += w; near += a[i] < 1
                if a[i] < .5: good.append((round(float(a[i]), 2), u, round(y[i], 1), f"{m[i]:.0e}", f"{PW.string(y[i]) * math.exp(-D[i]):.0e}")); ways += w
            print(how, "| light pairs at the", t, "| contents", math.prod(n + 1 for n in top), "| below 0.5:", len(good), "below 1:", near, "| choices of pairs below 0.5:", ways, "of", full, f"= {ways / full:.1e}"); print("    (miss,", [name(k) for k in K], ", 1/alpha, m, mass of the light pairs):", sorted(good, key=lambda q: sum(q[1])), flush=True)


def every(s):
    """rules of a coupling, linear in the fields: (vectors, moduli or 0, vector of the superpotential).  Charges; sector; H of each plane whole; k in the lattice D4 + A2; heights: 6 ht4(k) + H1 + 3 H3 = 24 mod 36, 6 ht2(k) + H2 = 6 mod 18 (n + 3 fields bring H_i - 1 changes of picture, each with a root of fixed height)"""
    w4, w2 = Z.TT.comp("D4")[1], Z.TT.comp("A2")[1]; K4, K2 = s.K[:, :4], s.K[:, 4:7]; J = lambda v: np.round(v).astype(int); keep = np.vstack([s.eight, s.root, ours(s)]); X = L.integers(np.vstack([s.X, keep])); n = len(s.X)
    a = J(K4 @ w4.sum(0) + s.H[:, 0] + 3 * s.H[:, 2]); c = J(K2 @ w2.sum(0) + s.H[:, 1]); assert not s.K[:, 7].any()
    V = np.c_[X[:n], s.sec, s.H, J(2 * K4 @ w4.T), J(3 * K2 @ w2.T), a, c]; mod = [0] * X.shape[1] + [6, 2, 6, 6, 6, *[12] * 4, *[18] * 2, 36, 18]; want = [0] * (len(mod) - 2) + [24, 6]
    return V, mod, np.array(want), np.c_[X[n:], np.zeros((len(keep), len(mod) - X.shape[1]), int)]


def ours(s):
    g = s.x["g"]; z = s.x["sm"][:3]; r = g[abs(g - g @ np.linalg.pinv(z) @ z).max(1) < 1e-6]; assert len(r) == 8; return r


def pari(): from cypari2 import Pari; return Pari()


def group(gens, mod, roots):
    """group generated by GENS modulo the moduli and the roots of our forces, SO(8) and SU(8): function (vectors) -> coordinates, with their orders (0 = whole numbers)"""
    P = pari(); M = lambda A: P.matrix(len(A), len(A[0]), [int(v) for r in A for v in r]); N = lambda A: np.array([[int(A[i, j]) for j in range(A.ncols())] for i in range(A.nrows())]).reshape(A.nrows(), A.ncols())
    m = np.array([[q if i == j else 0 for j in range(len(mod))] for i, q in enumerate(mod) if q]); R = np.vstack([m, roots])
    B0 = N(P.mathnf(M(np.vstack([gens, R]).T.tolist()))).astype(float); inv = np.linalg.pinv(B0); co = lambda v: np.round(np.atleast_2d(v) @ inv.T).astype(np.int64); assert abs(co(R) @ B0.T - R).max() < 1e-6 and abs(co(gens) @ B0.T - gens).max() < 1e-6
    U, _, D = P.matsnf(M(co(R).T.tolist()), 1); U = N(U); D = N(D); n = len(U); d = [0] * n
    for i in range(n): d[i] = abs(int(max(D[i], key=abs))) if D[i].any() else 0
    keep = [i for i in range(n) if d[i] != 1]; o = [d[i] for i in keep]
    def at(v): z = (co(v) @ U.T)[:, keep]; return np.stack([z[:, j] % q if q else z[:, j] for j, q in enumerate(o)], 1)
    return at, o


class Flat:
    """can the fields of a mask pay D = 0?  Each no comes with a direction y (y.X >= 0 on the fields, y.t > 0) that also rules out other masks"""
    def __init__(t, s, E):
        t.Q, _, _ = np.linalg.svd(s.X[E].T, full_matrices=False); t.X, t.t = s.X[E], -s.t / 12; t.bit = 1 << np.arange(len(E), dtype=np.int64); t.bad = []; t.no = np.int64(0)

    def __call__(t, v):
        from scipy.optimize import linprog
        A = t.X[(int(v) >> np.arange(len(t.X))) & 1 == 1]; r = linprog(-t.t, A_ub=A, b_ub=np.zeros(len(A)), bounds=[(-1, 1)] * A.shape[1], method="highs")
        if -r.fun < 1e-7: return True
        t.no = np.int64(((t.X @ r.x) > 1e-7) @ t.bit); t.bad.append(t.no); return False               # a mask must hold one of these fields

    def last(t, m): return (m & t.no) != 0

    def fast(t, m):
        t((1 << len(t.X)) - 1); return np.ones(len(m), bool)


def rules(place, depth="1"):
    s = Z.string(place); V, mod, w, roots = every(s); E = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]
    # control: every coupling found field by field obeys the linear rules
    s.set(E); k = 0
    for I, J in B.kinds(s.c, s.w, s.y).values():
        for i, j in itertools.product(I, J):
            f = s.find(i, j)[1]
            if f: z = V[[i, j, *f]].sum(0) - w; k += 1; assert all(v % q == 0 if q else v == 0 for v, q in zip(z, mod, strict=True)), (i, j, f)
    pairs = [(i, j) for I, J in B.kinds(s.c, s.w, s.y).values() for i in I for j in J]; at, o = group(np.vstack([V[E], w, [V[i] + V[j] for i, j in pairs]]), mod, roots)
    e, ww = at(V[E]), at(w)[0]; print("string", Z.M0, place, "singlets", len(E), "| couplings that obey the linear rules", k, "| group of the singlets, the pairs and W: orders", o, "| W", ww.tolist(), flush=True)
    # an unbroken rule: a character that is 1 on the values and not on W.  W has finite order q in this group, so characters of order a power of q are enough; here q and q^2
    q = [d for d, v in zip(o, ww, strict=True) if v]; assert len(q) == 1 and o[:-1].count(0) + 1 == len(o) and ww[-1] and not ww[:-1].any(), (o, ww); q = q[0]; r = len(o) - 1; out = {}
    for Q in (q, q * q)[:int(depth)]:
        c0 = np.array(list(itertools.product(range(Q), repeat=r // 2))); c1 = np.array(list(itertools.product(range(Q), repeat=r - r // 2))); a, b = (c0 @ e[:, :r // 2].T + Q // q * e[:, r]) % Q, c1 @ e[:, r // 2:r].T % Q; bit = 1 << np.arange(len(E), dtype=np.int64)
        seen = np.unique(np.concatenate([np.unique(((-row % Q) == b) @ bit) for row in a])); test = Flat(s, E); best = np.zeros(0, np.int64); num = np.array([bin(v).count("1") for v in seen]); seen, num = seen[num >= 6], num[num >= 6]; seen = seen[np.argsort(-num, kind="stable")]; seen = seen[test.fast(seen)]; k = 0
        while len(seen):
            v = seen[0]; k += 1
            if test(v): best = np.r_[best, v]; seen = seen[(seen & ~v) != 0]
            else: seen = seen[1:]; seen = seen[test.last(seen)]
        for v in best: F = E[(int(v) >> np.arange(len(E))) & 1 == 1]; out[tuple(int(i) for i in F[L.flat(s.X[F], s.t)])] = None
        print("  rules of order", Q, "| largest number of values", int(num.max(initial=0)), "| programmes solved", k, "| with D = 0, largest only:", len(best), "sizes", dict(C(bin(int(v)).count("1") for v in best)), flush=True)
    for F in sorted(out, key=len, reverse=True): show(s, F, V, mod, w, roots)
    return s, V, mod, w, roots, E, at, o, e, ww


def show(s, F, V, mod, w, roots):
    """for the values F: which pairs may weigh in the superpotential to all orders, which only through the superpartners (m), which never"""
    s.set(np.array(F)); z = B.kinds(s.c, s.w, s.y); hid = [int(i) for i in np.flatnonzero((abs(s.X @ s.root.T) > 1e-6).any(1))]; P = [(int(i), int(j)) for I, J in z.values() for i in I for j in J]; opp = [(i, j) for i in hid for j in hid if i < j and abs((s.X[i] + s.X[j]) @ s.root.T).max() < 1e-6]
    pay = lambda i, j: s.paid(i, j)
    at, o = group(np.vstack([V[list(F)], w, *[V[i] + V[j] for i, j in P + opp]]), mod, np.vstack([roots, V[list(F)]])); W0 = at(w)[0]; T = {p: v for p, v in zip(P + opp, at(np.array([V[i] + V[j] for i, j in P + opp])), strict=True)}; res = {}; size = lambda M: int((Z.match(Z.csr_matrix(M), "column") >= 0).sum())
    for k, (I, J) in z.items():
        up = np.array([[(T[int(i), int(j)] == W0).all() for j in J] for i in I]); mid = np.array([[not T[int(i), int(j)].any() for j in J] for i in I]); f = .5 if k == ("2", 0.) else 1.; a, b = size(up), size(up | mid); res[name(k)] = (a * f, (b - a) * f, (min(up.shape) - b) * f)
    n = {v: k for k, v in enumerate(hid)}; H = np.zeros((len(hid),) * 2, bool); H2 = H.copy()
    for i, j in opp: H[n[i], n[j]] = H[n[j], n[i]] = (T[i, j] == W0).all(); H2[n[i], n[j]] = H2[n[j], n[i]] = not T[i, j].any()
    print("   values", len(F), "rank", len(s.B), "| least size", Z.size(s, np.array(F))[15], "| what is left", o, "W", W0.tolist(), "| (superpotential, only m, never):", res, "| SO(8) matter that weighs", size(H), "or at m", size(H | H2) - size(H), "of", len(hid), "|", F, flush=True)




def tables(s):
    """kinds of pairs with their fields; SO(8) matter; pairs of the matter of SU(8) that are not ours to count"""
    z = B.kinds(s.c, s.w, s.y); hid = [int(i) for i in np.flatnonzero((abs(s.X @ s.root.T) > 1e-6).any(1))]; opp = np.array([(i, j) for i in hid for j in hid if abs((s.X[i] + s.X[j]) @ s.root.T).max() < 1e-6]); return z, hid, opp


def seek(place, x=".37", worst="1.5"):
    s, V, mod, w, roots, E, at, o, e, ww = rules(place, "0"); assert o[-1] == 3; z, hid, opp = tables(s); r = len(o) - 1; size = lambda M: int((Z.match(Z.csr_matrix(M), "column") >= 0).sum()); test = Flat(s, E); bit = 1 << np.arange(len(E), dtype=np.int64)
    s.set(E); tab, fam = Z.content(s, 5); e8 = B.content(s, 4)[2]; load = Z.cost(Z.heavy(s)); odd = {k: v for k, v in fam.items() if v}; par = {(): None, **Z.signs(s, Z.tops(s))[0]}; found = {}; masks = {k: int(np.isin(E, k) @ bit) if k else (1 << len(E)) - 1 for k in par}; print("  parities (even fields):", [len(k) for k in par if k], "| x", x, "SO(8) exponent", e8, "load", load, "| kinds that only SU(8) can weigh", {name(k): v for k, v in odd.items()})
    T = {k: at((V[I][:, None] + V[J][None]).reshape(-1, V.shape[1])).reshape(len(I), len(J), r + 1) for k, (I, J) in z.items()}; pay = {k: np.array([[s.paid(i, j) for j in J] for i in I]) for k, (I, J) in z.items()}; To = at(V[opp[:, 0]] + V[opp[:, 1]]); n = {v: k for k, v in enumerate(hid)}; ij = np.array([(n[i], n[j]) for i, j in opp]); out = {}
    for c in itertools.product(range(3), repeat=r):
        for t in (1, 2):
            c1 = np.array([*c, t]); key = {}
            for k, M in T.items(): v = M @ c1 % 3; f = .5 if k == ("2", 0.) else 1.; a, b, full = size((v == t) & pay[k]), size(((v == t) | (v == 0)) & pay[k]), size(pay[k]); key[k] = (b - a) * f, (full - b) * f
            H = np.zeros((len(hid),) * 2, bool); H[ij[:, 0], ij[:, 1]] = To @ c1 % 3 == t; key["SO(8)"] = (len(hid) - size(H), 0); m = int((e @ c1 % 3 == 0) @ bit); out.setdefault(tuple(key.items()), []).append((m, c1.tolist()))
    print("  rules", sum(map(len, out.values())), "| different results", len(out), flush=True)
    def full(u):
        F = E[(int(u) >> np.arange(len(E))) & 1 == 1]; f = L.flat(s.X[F], s.t)
        if f is None or np.linalg.matrix_rank(s.X[F[f]], tol=1e-6) < r: return 0
        return int(np.isin(E, F[f]) @ bit)
    for key, v in out.items():
        for k, m0 in masks.items():
            y = [u for u in {m & m0 for m, _ in v} if all(u & int(b) for b in test.bad) and test(np.int64(u))]
            y = sorted({full(u) for u in y} - {0})                              # values that D = 0 can really switch on, no U(1) of the seven left
            if y: found[key, k] = y
    print("  results with D = 0 and all seven U(1) broken:", len(found), flush=True); X = float(x); lines, memo = [], {}
    if float(worst) == 0: return s, V, mod, w, roots, E, found, out, at
    for (key, k), v in found.items():
        q = dict(key); light = {a: sum(b) for a, b in q.items() if a != "SO(8)" and sum(b)}; h = ("2", 3.); own = light.get(h, 0) >= 1
        if not own: light[h] = 1                                                 # the light Higgs pair without a rule: put by hand
        u = (tuple(sorted(light.items())), q["SO(8)"][0] == 0)
        if u not in memo:
            ex = e8 if u[1] else 13.; G = grid(ex, X, Z.b8(s), load); low = dict(light); low[h] -= 1; a = abs(misses(G, rest(tab, light), odd, X) - np.outer(G[:, 2], sum((slope(b) * c for b, c in low.items()), np.zeros(3)) * W) / PW.PI2).max(1); i = int(a.argmin()); memo[u] = float(a[i]), round(float(G[i, 0]), 1), f"{G[i, 1]:.0e}"
        lines.append((*memo[u], "parity" if k else "no parity", "Higgs by the rule" if own else "Higgs by hand", "sets", len(v), {a if a == "SO(8)" else name(a): b for a, b in key if any(b)}))
    print("  (miss, 1/alpha, m), light by the rule as (at m, never); brake: SO(8) if all its matter weighs, else SU(8)")
    for v in sorted(lines, key=lambda q: q[0]):
        if v[0] < float(worst): print("   ", round(v[0], 2), *v[1:])
    y = [v for v in lines if not v[-1].get("SO(8)")]; print("  best with all SO(8) matter heavy:", *sorted(y, key=lambda q: q[0])[:4], sep="\n    "); return s, V, mod, w, roots, E, found, out, at


def live(place, want, most="2"):
    nd, nh, nq, ns = map(int, want.split(",")); s, V, mod, w, roots, E, found, out, at = seek(place, worst="0"); done = 0; vis = lambda z, a, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == a) & (abs(s.y - y) < .01))]; O = (0, 0)
    for (key, k), v in found.items():
        q = dict(key)
        if (sum(q["3", -2.]), sum(q["2", 3.]), sum(q["Q", 1.]), q["SO(8)"][0]) != (nd, nh, nq, ns) or sum(q["1", 3.]): continue
        for u in v:
            if done == int(most): return
            done += 1; F = [int(i) for i in E[(u >> np.arange(len(E))) & 1 == 1]]; c = next(np.array(c) for m, c in out[key] if m & u == u and (not k or set(F) <= set(k))); print("RULE", c.tolist(), "parity" if k else ""); show(s, tuple(F), V, mod, w, roots); X = Z.size(s, s.N)[15]
            tab, fam = Z.content(s, 6); q8 = Z.heavy(s); load = Z.cost(q8); print("   powers of the values", {name(a): b for a, b in tab.items()}, "| never", {name(a): b for a, b in fam.items() if b}, "| SU(8) pairs", q8, "load", load, "| size", X)
            odd = {("1", 3.): 16.}; low = {("3", -2.): nd, ("2", 3.): nh - 1, ("Q", 1.): nq}; hot = {a: {n: v for n, v in b.items() if n < 7} for a, b in tab.items()}
            for ex in (8, 13, 18, 27):
                G = grid(ex, X, Z.b8(s), load); a = abs(misses(G, hot, odd, X) - np.outer(G[:, 2], sum(slope(b) * n for b, n in low.items()) * W) / PW.PI2).max(1); i = int(a.argmin()); print("   brake x^(%d/6)" % ex, "miss", round(float(a[i]), 2), "1/alpha", round(float(G[i, 0]), 1), "m", f"{G[i, 1]:.1e}", "M", f"{PW.string(G[i, 0]):.1e}", "SU(8) at", f"{PW.string(G[i, 0]) * math.exp(-G[i, 3]):.0e}")
            R = lambda *f: int(at(V[list(f)].sum(0))[0] @ c % 3); t = int(c[-1]); Q1, Q2, Q3 = vis((1, 0), 1, 1), vis((-1, 1), -1, 1), vis((0, -1), 1, 1); u1, u2, d2, d3 = vis((-1, 0), 0, -4), vis((1, -1), 0, -4), vis((1, -1), 0, 2), vis((0, 1), 0, 2); Hu, Lm, ee = vis(O, -1, 3), vis(O, -1, -3), vis(O, 0, 6); Lp, D = vis(O, 1, -3), vis((0, -1), 0, -2)
            def say(what, *g):
                z = C()
                for f in itertools.product(*g): n = s.find(*f, most=3)[0]; z["found with %d" % n if n < 99 else "charges allow it" if R(*f) == t else "forbidden to all orders"] += 1
                return what, dict(z)
            print("   tops at first order", [(a, b, h, "W" if R(a, b, h) == t else "?") for a in Q1 for b in u1 for h in Hu if s.h[[a, b, h]].sum() == 0 and s.good([a, b, h])])
            for g in (("Q d Lm (Yukawa of d, or Q L d)", Q1, vis((-1, 0), 0, 2), Lm), ("u d d", u1, d2, d3), ("L L e", Lm, Lp, ee), ("Q u H", Q1, u1, Hu)): print("  ", *say(*g))


if __name__ == "__main__": {"sets": sets, "rules": rules, "seek": seek, "live": live}[sys.argv[1]](*sys.argv[2:])

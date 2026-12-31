#!/usr/bin/env python3
# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
"""build-m72vac: a vacuum of M72 (N(D4^6) - A2, V = (17,0,78,54,95,1), k_Y = 13/6, hidden SO(8) without matter) with the bottom beside the top (report build-m72vac.md)

Folder WORK (environment, default the present one): local files.  PURE (environment): folder with build_m73.py (branch build-pure) and all.txt (data/build_pure8.txt).
exact        : every product of three and four neutral fields with its exact coefficient (three: rule of three waves; four: rule of build-rule6 and Quartic.lam)
parities     : the exact matter parities of order two and what is even in each
down PARITY  : least number of values in Q d H_d and in H_u H_d with the even neutral fields
shield PARITY SECS LIGHT LOOSE HEAVY NEED_H : is there a U(1) that forbids every mass of LIGHT and allows those of HEAVY? complete search
"""
import collections
import itertools
import math
import os
import pathlib
import pickle
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
WORK, PURE = pathlib.Path(os.environ.get("WORK", ".")), os.environ.get("PURE", ".")
sys.path[:0] = [str(HERE), PURE]
C = collections.Counter
keep = lambda n, x: pickle.dump(x, open(WORK / n, "wb"))
get = lambda n: pickle.load(open(WORK / n, "rb"))


def model():
    import build_m73 as B
    return B.load(PURE + "/all.txt", B.M72)


def base():
    """everything the other orders read: whole-number charges (x 72), sectors, H momenta, lists by kind, the different parities"""
    from sixth_susy_parity import parities as PAR
    M = model()
    E, X, Z = PAR(M)
    P, a = M.P, {k: np.array(v, int) for k, v in M.at.items()}
    c, w, y = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), np.round(6 * P @ M.Y).astype(int)
    pick = lambda z, s, q: np.flatnonzero((c == z).all(1) & (w == s) & (y == q))
    a |= {"half+": pick((0, 0), 0, 3), "half-": pick((0, 0), 0, -3), "t": pick((1, 0), 0, 1), "tb": pick((-1, 0), 0, -1), "w+": pick((0, 0), 1, 0), "w-": pick((0, 0), -1, 0)}
    seen, R = {}, []
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        if tuple(odd[a["N"]].tolist()) not in seen: seen[tuple(odd[a["N"]].tolist())] = 1; R.append(odd)
    R.sort(key=lambda o: -(~o[a["N"]]).sum())
    keep("base.pkl", dict(P=P, Q=np.round(P * 72).astype(np.int32), K=M.K, h=np.round(M.h * 6).astype(int), k=M.k, at=a, odd=R, Y=M.Y, c=M.c, w=M.w, al=M.al, g=M.g))
    print({k: len(v) for k, v in a.items()}, "parities", len(R))
    for o in R: print("  even", {k: [int(i) for i in a[k] if not o[i]] for k in ("Hu-", "L+", "d", "~d", "u", "~u")}, "neutral", int((~o[a["N"]]).sum()), "half", int((~o[a["half+"]]).sum()), "t", int((~o[a["t"]]).sum()), "w", int((~o[a["w+"]]).sum()))


def exact(which="m72"):
    """W to four neutral fields, frame 0 of the copies; coefficients in units g and g^2 alpha'^(1/2), the symmetric factor 1/m! included.  which = m72, or the pickle of build_onesize.place (its sector is the turn; the line is a second number)"""
    import build_m73 as B
    from build_rule6 import rule, triangle
    if which == "m72": M, b = model(), get("base.pkl"); N = [int(i) for i in b["at"]["N"]]; line = np.zeros(len(b["K"]), int); out = "W.pkl"
    else:
        import sixth_susy_engine as SS
        b0 = get(which); N = [int(i) for i in b0["A"]]; K, line = b0["lab"][0].T
        ks = {(a, tuple(np.round(k, 4) + 0.)): k for a in range(6) for _, k, r, bo, _, _ in SS.RIGHT[a] if not bo}      # exact right momenta behind the rounded ones

        class M: pass
        M.P, M.g, M.h, M.K, M.k = b0["X"], b0["g"], b0["lab"][1] / 6, K, np.array([ks[a, tuple(np.array(q) + 0.)] for a, q in zip(K, b0["k"], strict=True)])
        b = dict(Q=np.round(M.P * 72).astype(np.int32), K=K, h=b0["lab"][1], k=M.k, g=M.g, c=b0["sm"][:2], w=b0["sm"][2:3]); out = "W27.pkl"
    t0 = time.time()
    import m30_quartic
    box = {}
    q0 = m30_quartic.Quartic.__init__

    def init(self, s, seed=0): q0(self, s, seed); box[seed] = self
    m30_quartic.Quartic.__init__ = init
    s = B.string(M, N)[0]; q = box[0]
    Q, K, h = b["Q"][N], b["K"][N], b["h"][N]
    at = collections.defaultdict(list)
    for i, v in enumerate(Q): at[v.tobytes()].append(i)
    W, how, bad = {}, C(), []
    for n in (3, 4):
        for t in itertools.combinations_with_replacement(range(len(N)), n - 1):
            for j in at.get((-Q[list(t)].sum(0)).astype(np.int32).tobytes(), ()):
                f = (*t, j); z = h[list(f)].sum(0)
                if j < t[-1] or K[list(f)].sum() % 6 or line[[N[i] for i in f]].sum() % 3 or (z % 6).any() or (z < 6).any(): continue
                m = math.prod(math.factorial(v) for v in C(f).values()); T = [i for i in f if K[i]]; U = [i for i in f if not K[i]]
                if n == 3: v = sum(s.pieces(f)[1].values()); w = "three"
                elif len(T) == 3 and triangle(s, T): v = rule(s, (*T, *U))["nu"]; w = "rule"
                elif len(T) < 3: v = 0.; w = "no form"
                else:
                    a, need = int(np.argmax(h[list(f)].sum(0))), -q.s.q[list(f)].sum(0)
                    v = 0.; w = "four turned"
                    if max([abs(c) for (x, r), c in q.C.items() if x == a and np.abs(q.R[r] - need).max() < 1e-6], default=0) > 1e-9:
                        for g in itertools.permutations(f):
                            v, p = q.lam(*g)
                            if not p and np.isfinite(v): break
                        else: bad.append(f)
                        v = complex(v) / 2 / math.pi * s.eps(s.cfp[g[0]] - s.cb[g[0]], s.cb[g[0]]) * s.eps(s.cfm[g[1]] - s.cb[g[1]], s.cb[g[1]])      # sign of the two fermion vertices: with it the number does not depend on the order
                how[w, tuple(sorted(int(x) for x in K[list(f)])), round(abs(v), 3)] += 1
                if abs(v) > 1e-8: W[tuple(sorted(f))] = v / m
    keep(out, {tuple(N[i] for i in f): v for f, v in W.items()})
    # control: the hidden rotations (roots that move one neutral field into another) leave every product sum unchanged
    worst, tested, R = 0., 0, np.round(s.d[:s.NP] * 0 + 1)                         # noqa: F841
    where = {(Q[i].tobytes(), K[i], tuple(np.round(b["k"][N[i]] * 720).astype(int)), tuple(h[i])): i for i in range(len(N))}
    roots, step = b["g"][(np.abs(b["g"] @ np.vstack([b["c"], b["w"]]).T) < 1e-6).all(1)], []
    B22 = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)[2][:22]
    for r in roots:
        cr, m = s.co(np.r_[r @ B22.T, np.zeros(s.fp.shape[1] - 22)])[0], {}
        for i in range(len(N)):
            j = where.get(((Q[i] + np.round(r * 72)).astype(np.int32).tobytes(), K[i], tuple(np.round(b["k"][N[i]] * 720).astype(int)), tuple(h[i])))
            if j is not None: m[i] = j, s.eps(cr, s.cb[i])
        if m: step.append(m)
    for m in step:
        d = collections.defaultdict(complex)
        for f, v in W.items():
            for i in f:
                if i in m:
                    g = list(f); g.remove(i); d[tuple(sorted((*g, m[i][0])))] += v * m[i][1]          # d W = sum_i phi_(i + r) dW / dphi_i
        worst, tested = max([worst, *map(abs, d.values())]), tested + len(d)
    print("hidden rotations", len(step), "products tested", tested, "largest change of W", round(worst, 9))
    print("products", len(W), "poles in every order", len(bad), round(time.time() - t0), "s")
    for k, v in sorted(how.items()): print("  ", *k, "times", v)


class Products:
    """neutral products (multisets of given fields) by charge, sector and H momentum, to MOST values"""
    def __init__(s, b, N, most=4):
        s.b, s.N, s.most, s.mods = b, np.array(N), most, b.get("mods", (6,))
        s.lab = np.c_[b["Q"], b["K"], b["h"]].astype(np.int32)               # 6 x H
        s.T = {0: {s.key(np.zeros((1, s.lab.shape[1]), np.int32))[0]: [((), np.zeros(3, int))]}}
        L, last, S, F = s.lab[s.N], np.arange(len(N)), s.lab[s.N], s.N[:, None]
        for n in range(1, min(most, 2) + 1):
            d = collections.defaultdict(list)
            for k, f, z in zip(s.key(S), F.tolist(), S[:, -3:], strict=True): d[k].append((tuple(f), z))
            s.T[n] = d
            if n == 1:
                i, j = np.nonzero(last[:, None] <= last); S, F = S[i] + L[j], np.c_[F[i], s.N[j]]
        s.S2, s.F2 = S, F
        s.memo = {}

    def key(s, S):
        S = np.asarray(S, np.int32).copy(); S[:, -3 - len(s.mods):-3] %= np.array(s.mods, np.int32)
        return [x.tobytes() for x in S[:, :-3]]

    def of(s, *f, most=None, first=False):
        """products r (sorted tuples) with f r allowed: charges zero, sectors 0 mod 6, every plane a whole number of units of H, at least one"""
        most = most or s.most
        me = s.lab[list(f)].sum(0); k0 = (me.tobytes(), most, first)
        if k0 in s.memo: return s.memo[k0]
        ok = lambda z: not (z % 6).any() and (z >= 6).all()
        out = set()
        for n in range(most + 1):
            if n <= 2: out |= {tuple(sorted(r)) for r, z in s.T[n].get(s.key(-me[None])[0], []) if ok(me[-3:] + z)}
            else:
                A, FA = (s.lab[s.N], s.N[:, None]) if n == 3 else (s.S2, s.F2)
                for i, k in enumerate(s.key(-me[None] - A)):
                    for r, z in s.T[2].get(k, []):
                        if ok(me[-3:] + A[i, -3:] + z): out.add(tuple(sorted((*FA[i].tolist(), *r))))
            if out and first: break
        s.memo[k0] = sorted(out, key=lambda r: (len(r), r)); return s.memo[k0]

    def least(s, *f):
        r = s.of(*f, first=True); return len(r[0]) if r else 9


def alive(b, N):
    """the fields of N that can be on together with D = 0"""
    from scipy.optimize import linprog
    N, n = np.array(N), len(N); q = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([b["P"][N].T, np.zeros((b["P"].shape[1], n))]), b_eq=np.zeros(b["P"].shape[1]), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
    return N[q.x[n:] > .5]


def down(par="0"):
    """PARITY = number in the order of base, or none"""
    b = get("base.pkl"); a, odd = b["at"], b["odd"][int(par)] if par != "none" else None
    N = alive(b, [i for i in a["N"] if odd is None or not odd[i]]); T = Products(b, N)
    ev = lambda k: [int(i) for i in a[k] if odd is None or not odd[i]]; od = lambda k: [int(i) for i in a[k] if odd is None or odd[i]]
    print("parity", par, "neutral on", len(N), "rank", np.linalg.matrix_rank(b["P"][N], tol=1e-6), "| H_u", ev("Hu-"), "H_d", ev("L+"))
    print("  H_u (rows) with H_d (columns):", {h: [T.least(h, g) for g in ev("L+")] for h in ev("Hu-")})
    other = {int(i): int(j) for i, j in zip(a["L+"], a["L-"], strict=True)}
    for g in ev("L+"): print("  H_d", g, "Q d H_d, columns d", od("d"), {q: [T.least(q, d, other[g]) for d in od("d")] for q in od("Q+")}, " L e H_d", {l: [T.least(l, e, other[g] if False else g) for e in od("e")] for l in [int(i) for i in a["L-"] if odd is None or odd[i]]})
    print("  Q u H_u:", {h: {q: [T.least(q, u, h) for u in od("u")] for q in od("Q+")} for h in ev("Hu-")}, "columns u", od("u"))
    for n, x, y in (("u", "u", "~u"), ("d", "d", "~d"), ("t", "t", "tb")): print("  mass of", n, {int(j): [T.least(int(i), int(j)) for i in a[x]] for j in a[y]}, "columns", a[x].tolist())
    print("  u d d:", {(u, d, e): T.least(u, d, e) for u in od("u") for d, e in itertools.combinations(od("d"), 2)} if odd is None else "forbidden")


def shield(par="none", secs="50", light="d,t", loose="0", heavy="half,u,H", need_H="6"):
    """is there a U(1), or several, that the large values leave whole, with every pair of LIGHT charged and every pair of HEAVY (but LOOSE of the pairs of charge 1/2) neutral?
    Complete search in exact arithmetic (mod a prime): V = space spanned by the charges of the heavy pairs chosen so far; a choice that puts a light pair inside V dies"""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    p, b, t0 = 2147483629, get("base.pkl"), time.time(); a, odd = b["at"], b["odd"][int(par)] if par != "none" else None
    N = alive(b, [i for i in a["N"] if odd is None or not odd[i]]); P = b["P"]; ev = lambda k: [int(i) for i in a[k] if odd is None or not odd[i]]
    # whole-number coordinates: a lattice basis is not needed, a set of independent neutral charges is (rational numbers become numbers mod p)
    S = []
    for i in N:
        if np.linalg.matrix_rank(P[[*S, i]], tol=1e-6) == len(S) + 1: S.append(i)
    A = np.linalg.pinv(P[S])
    from fractions import Fraction
    def co(q):
        x = q @ A
        if abs(x @ P[S] - q).max() > 1e-6: return None                       # a charge that no neutral field carries: this pair never weighs
        f = [Fraction(float(v)).limit_denominator(5000) for v in x]; assert max(abs(float(u) - v) for u, v in zip(f, x, strict=True)) < 1e-7
        return tuple(u.numerator * pow(u.denominator, -1, p) % p for u in f)
    pairs = dict(d=("d", "~d"), t=("t", "tb"), w=("w+", "w-"), half=("half+", "half-"), u=("u", "~u"), H=("Hu-", "L+")); tab = {}
    for k, (x, y) in pairs.items(): tab[k] = [[co(P[i] + P[j]) for j in (ev(y) if k == "H" else a[y])] for i in a[x]]
    T = {q for k in light.split(",") for r in tab[k] for q in r if q}
    H = [(k, tab[k], {"half": 43 - int(loose), "u": 1, "H": int(need_H)}[k]) for k in heavy.split(",")]
    Qs = sorted({q for _, m, _ in H for r in m for q in r if q}); at = {q: n for n, q in enumerate(Qs)}; X0 = np.array(Qs, dtype=object).reshape(len(Qs), -1); T0 = np.array(sorted(T), dtype=object).reshape(len(T), -1)
    mats = [(k, np.array([[-1 if q is None else at[q] for q in r] for r in m]), n) for k, m, n in H]; nodes, deep, clock = 0, 0, False
    print("parity", par, "| light", light, "charges", len(T), "| heavy", heavy, "loose", loose, "distinct pair charges", len(Qs), "| neutral rank", len(S), flush=True)

    def norm(X):
        """projective normal form of each row; None for zero"""
        out = []
        for r in X.tolist():
            z = next((v for v in r if v), 0); out.append(tuple(v * pow(z, -1, p) % p for v in r) if z else None)
        return out

    def add(X, q):
        """every row reduced by the vector q (already reduced by those before)"""
        c = next(n for n, v in enumerate(q) if v); w = np.array([v * pow(q[c], -1, p) % p for v in q], dtype=object); return (X - np.outer(X[:, c], w)) % p

    def go(X, F, V, depth):
        nonlocal nodes, deep, clock
        nodes += 1; deep = max(deep, depth)
        if time.time() - t0 > float(secs): clock = True; return None
        f = norm(F)
        if None in f: return None
        f = set(f); x = norm(X); good = np.array([q is None or q not in f for q in x] + [False]); zero = np.array([q is None for q in x] + [False])
        best = None
        for _, m, n in mats:
            g = good[m]
            if (maximum_bipartite_matching(csr_matrix(g), "column") >= 0).sum() < n: return None
            z = zero[m]; mz = maximum_bipartite_matching(csr_matrix(z), "column")
            if (mz >= 0).sum() >= n: continue
            for ax in (0, 1):                                                   # rows, then columns: the one with fewest choices among those not yet paired
                G = g if ax == 0 else g.T; M = m if ax == 0 else m.T; Z = z if ax == 0 else z.T; slack = G.shape[0] - n
                for i in range(G.shape[0]):
                    if Z[i].any() and slack == 0 and ax == 0: continue
                    c = {x[j]: j for j in M[i][G[i]] if x[j] is not None}
                    if slack == 0 and not Z[i].any() and (best is None or len(c) < best[0]): best = len(c), list(c.values()), True
        if best is None:
            # nothing forced: branch on any choice that is still outside V in a kind that is not finished
            un = [(k, m, n) for k, m, n in mats if (maximum_bipartite_matching(csr_matrix(zero[m]), "column") >= 0).sum() < n]
            if not un: return V
            k, m, n = min(un, key=lambda u: len({x[j] for j in np.unique(u[1]) if j >= 0 and good[j] and x[j] is not None})); c = {}
            for j in np.unique(m):
                if j >= 0 and good[j] and x[j] is not None: c.setdefault(x[j], j)
            best = len(c), list(c.values()), False
        for j in best[1]:
            q = X[j].tolist(); r = go(add(X, q), add(F, q), [*V, int(j)], depth + 1)
            if r is not None or clock: return r
            F = np.vstack([F, X[j][None]])                                    # from now on this charge stays outside V
            if not best[2]:
                f = set(norm(F)); good = np.array([u is None or u not in f for u in x] + [False])
                if any((maximum_bipartite_matching(csr_matrix(good[m]), "column") >= 0).sum() < n for _, m, n in mats): return None
        return None
    r = go(X0, T0, [], 0)
    print("   ", "clock" if clock else "no such rule" if r is None else f"rule found, {len(r)} independent charges", "| nodes", nodes, "depth", deep, round(time.time() - t0, 1), "s", flush=True)
    if r is None: return
    keep(f"shield.{par}.pkl", [Qs[j] for j in r]); W = np.array([Qs[j] for j in r], dtype=object).reshape(len(r), -1)

    def inside(q):
        Y = np.array([q], dtype=object); Z = W.copy()
        while len(Z):
            n = next((k for k in range(len(Z)) if any(Z[k])), None)
            if n is None: break
            v = Z[n].tolist(); Y, Z = add(Y, v), add(np.delete(Z, n, 0), v)
        return not any(Y[0])
    on = [int(i) for i in N if inside(co(P[i]))]; al = alive(b, on) if on else []
    print("    neutral fields the rule allows on:", len(on), "| with D = 0:", len(al), "| rank", np.linalg.matrix_rank(P[al], tol=1e-6) if len(al) else 0, "of", len(r))


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])

# ruff: noqa: E501
"""Sizes from charges alone: can one set of vevs give the Higgs mass, the forces and the fermion masses at once? (task charges-first)

Every vev has a size exp(-X(field)), X a real combination of the gauge charges, zero or more on the fields that are on.  Then every monomial of an entry has the
same size, exp(+X(entry)), whatever its degree, and everything below is linear in X.  Asked, for one symmetry class of charges_first.py:
  D = 0 with fields of size above 0.1 only; every F with not exactly one cubic product; only hypercharge left;
  a complete pairing of the extra pairs, each above LOW; mu at the superpartner scale (1 to 100 TeV, a factor 20 either way); one cubic top with light Q, u and H_u;
  determinants of the three Yukawa matrices in the windows WIN (powers of ten, wide enough for tan beta 2 to 50);
  the three forces at one loop within TOL of 1/alpha, k = (2, 2, 10/3), M_s = 5.27e17 g GeV, no thresholds.
A 'yes' is checked by charges_first.Test (every entry must exist with those vevs) and by the masses with random coefficients of order one, 40 digits.
No F = 0 beyond the cubic condition: this is a test before a vacuum, not a vacuum.
Run: python FILE OUT.json KEY,KEY,... [seconds per class] [LOW] [3 | 2 | none: symmetry imposed; for 2 and none the sizes of QQQL, uude and udd times QdL are bounded]
     [net | bt | all: only classes with no massless neutral field beyond three N; of them baryon triality; or all]
"""

import json
import sys
import time
from collections import Counter, defaultdict
from math import log, pi, sqrt
from pathlib import Path

import a2cubed_rank_tests as rt
import charges_first as cf
import mpmath as mp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

T = {v: k for k, v in rt.NAME.items()}
LN = log(10)
WIN = {"up": (5.5, 10), "down": (6, 12), "lepton": (5.5, 11)}
TOL, BIG0 = 0.5, 5.27e17 * sqrt(4 * pi / 12)
PROTON = {"QQQL": 6, "uude": 6, "udd": None, "QdL": None}               # least suppression in powers of ten; udd times QdL: 25
KIND = {"8": "octet", "W": "W3"}


class Program:
    """Linear programme with named variables."""

    def __init__(self):
        self.lb, self.ub, self.int, self.A, self.lo, self.hi, self.at = [], [], [], [], [], [], {}

    def var(self, name, lo, hi, whole=0):
        self.at[name] = len(self.lb)
        self.lb.append(lo)
        self.ub.append(hi)
        self.int.append(whole)
        return name

    def row(self, d, lo, hi):
        self.A.append({self.at[k]: v for k, v in d.items() if v})
        self.lo.append(lo)
        self.hi.append(hi)

    def solve(self, cost, limit):
        from scipy.sparse import lil_matrix
        n = len(self.lb)
        m = lil_matrix((len(self.A), n))
        for i, d in enumerate(self.A):
            for k, v in d.items():
                m[i, k] = v
        c = np.zeros(n)
        for k, v in cost.items():
            c[self.at[k]] = v
        z = milp(c, constraints=LinearConstraint(m.tocsr(), self.lo, self.hi), bounds=Bounds(self.lb, self.ub), integrality=self.int, options={"time_limit": max(limit, 1), "mip_rel_gap": 0.5})
        return z.status, None if z.x is None else {k: z.x[i] for k, i in self.at.items()}


def add(*ds):
    out = Counter()
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return dict(out)


def program(st, pool, low, forces=True, top=True, proton=False):
    c, P = st.case, Program()
    a = np.array(c.a) / np.abs(c.a).max()
    dim, B = a.shape[1], 80.0
    for k in range(dim):
        P.var(("X", k), -200, 200)
    full_x = st.x / np.abs(c.a).max()
    XN = lambda i: {("X", k): float(v) for k, v in enumerate(a[i])}  # noqa: E731
    X = lambda i, f=1.0: {("X", k): f * float(v) for k, v in enumerate(full_x[i])}  # noqa: E731
    same = lambda i, S: next(j for j in S if np.abs(st.x[i] - st.x[j]).max() < 1e-7 and st.s.c.st[i]["r"] == st.s.c.st[j]["r"])  # noqa: E731
    t = c.t / np.abs(c.a).max()
    p0 = max(np.linalg.norm(t) / np.mean(np.linalg.norm(a, axis=1) ** 2), 1e-9) if np.linalg.norm(t) > 1e-9 else 1.0
    for i in pool:
        P.var(("on", i), 0, 1, 1)
        P.var(("large", i), 0, 1, 1)
        P.var(("p", i), 0, 1000)
        j = c.neutral[i][1]
        P.row(add(XN(j), {("on", i): -B}), -B, np.inf)
        P.row(add(XN(j), {("on", i): B}), -np.inf, B + 25)
        P.row({("large", i): 1, ("on", i): -1}, -np.inf, 0)
        P.row(add(XN(j), {("large", i): B}), -np.inf, B + 2.4)
        P.row({("p", i): 1, ("large", i): -1000}, -np.inf, 0)
    for k in range(dim):
        P.row({("p", i): float(a[c.neutral[i][1], k]) for i in pool}, -t[k] / p0, -t[k] / p0)
    prod = defaultdict(set)
    for q in st.cub:
        for k in range(3):
            rest = q[:k] + q[k + 1 :]
            if all(i in pool for i in rest):
                prod[q[k]].add(tuple(sorted(rest)))
    for r in {r for v in prod.values() for r in v}:
        P.var(("y", r), 0, 1, 1)
        s = set(r)
        for i in s:
            P.row({("y", r): 1, ("on", i): -1}, -np.inf, 0)
        P.row({("y", r): 1, **{("on", i): -1 for i in s}}, 1 - len(s), np.inf)
    for v in prod.values():
        for r in v:
            P.row({("y", r): 1, **{("y", o): -1 for o in v if o != r}}, -np.inf, 0)
    # pairings
    full, tot = cf.Test(st, pool), {}
    lowest = -log(low)
    for k, (u, v) in st.kinds.items():
        F, G = st.at.get(u, []), st.at.get(v, [])
        if not F and not G:
            continue
        n = (len(F) if k in "8W" else min(len(F), len(G))) - st.eaten.get(k, 0) - (k == "L")
        ent = [(i, j) for i in F for j in G if full.can((i, j))]
        for e in ent:
            P.var(("m", k, *e), 0, 1, 1)
            P.row(add(X(e[0]), X(e[1]), {("m", k, *e): B}), -np.inf, B + 1)
            P.row(add(X(e[0]), X(e[1]), {("m", k, *e): -B}), -B - lowest, np.inf)
        rows = {("r", i): [e for e in ent if e[0] == i] for i in F} | {("c", j): [e for e in ent if e[1] == j] for j in G}
        for v_ in rows.values():
            P.row({("m", k, *e): 1 for e in v_}, 0, 1)
        P.row({("m", k, *e): 1 for e in ent}, n, n)
        # total log = - sum over matched of X
        P.var(("log", k), 0, 400)
        tot[k] = n
        parts = {}
        for side, S in ((0, F), (1, G)):
            for i in S:
                w = P.var(("w", k, side, i), -B, B)
                mine = [e for e in ent if e[side] == i]
                h = {("m", k, *e): -B for e in mine}
                P.row(add({w: 1}, h), -np.inf, 0)
                P.row(add({w: 1}, {z: -v for z, v in h.items()}), 0, np.inf)
                P.row(add({w: 1}, X(i, -1), {z: -v for z, v in h.items()}), -np.inf, B)
                P.row(add({w: 1}, X(i, -1), h), -B, np.inf)
                parts[w] = 1
        P.row({("log", k): 1, **parts}, 0, 0)
    # the Higgs pair: an unmatched L (kind L, first list) and an unmatched H
    F, G = (st.at.get(z, []) for z in st.kinds["L"])                     # first list: Y = +1/2 upper = H type; second: lower of L type
    for s, S, side in (("Hu", F, 0), ("Hd", G, 1)):
        P.var((s, "x"), -B, B)
        for i in S:
            P.var((s, i), 0, 1, 1)
            P.row(add({(s, i): 1}, {("m", "L", *e): 1 for e in full_entries(P, "L") if e[side] == i}), 0, 1)
            P.row(add({(s, "x"): 1, (s, i): B}, X(i, -1)), -np.inf, B)
            P.row(add({(s, "x"): 1, (s, i): -B}, X(i, -1)), -B, np.inf)
        P.row({(s, i): 1 for i in S}, 1, 1)
    # sums over the light states: everything minus the matched part
    light = {}
    for k, side in (("Q", 0), ("u", 0), ("d", 0), ("e", 0), ("L", 1)):
        S = st.at[st.kinds[k][side]]
        light[k] = add(*[X(i) for i in S], {("w", k, side, i): -1 for i in S}, {("Hd", "x"): -1} if k == "L" else {})
        if len(S) != tot[k] + 3 + (k == "L") + st.eaten.get(k, 0) or st.eaten.get(k, 0):
            light[k] = None                                              # an eaten state is not told from a light one: no window
    for y, a1, a2, h in (("up", "Q", "u", "Hu"), ("down", "Q", "d", "Hd"), ("lepton", "L", "e", "Hd")):
        if light[a1] and light[a2]:
            P.row(add(light[a1], light[a2], {(h, "x"): 3}), -WIN[y][1] * LN, -WIN[y][0] * LN)
    if top:
        U, HH = st.at[1, 0, 0, -4], st.at[0, 0, 1, 3]
        cand = [(q, same(u, U), same(h, HH)) for q in st.at[0, 1, 1, 1] for u in st.at[0, -1, 0, -4] for h in st.at[0, 0, -1, 3] if st.s.c.term((q, u, h))]
        for z in cand:
            P.var(("top", *z), 0, 1, 1)
            P.row({("top", *z): 1, ("Hu", z[2]): -1}, -np.inf, 0)
            for k, i in (("Q", z[0]), ("u", z[1])):
                P.row(add({("top", *z): 1}, {("m", k, *e): 1 for e in full_entries(P, k) if e[0] == i}), 0, 1)
        P.row({("top", *z): 1 for z in cand}, 1, np.inf)
    if proton:                                                          # no exact symmetry: sizes of the dangerous operators between any light states
        import itertools as it
        S = {k: st.at[st.kinds[k][side]] for k, side in (("Q", 0), ("u", 0), ("d", 0), ("e", 0), ("L", 1))}
        used = {}
        for k in S:
            for e in full_entries(P, k):
                used.setdefault((k, e[k == "L"]), []).append(("m", k, *e))
        P.var("udd", -400, 0)
        P.var("QdL", -400, 0)
        for op, cap in PROTON.items():
            lists = [S[k] for k in op]
            for ids in it.product(*lists):
                same_ = [[a_ for a_, k in zip(ids, op, strict=True) if k == q] for q in set(op)]
                if any(x_ != sorted(x_) for x_ in same_) or (op == "udd" and ids[1] == ids[2]) or (op == "uude" and ids[0] == ids[1]) or (op == "QQQL" and ids[0] == ids[2]):
                    continue
                off = Counter()
                for k, i in zip(op, ids, strict=True):
                    for m in used.get((k, i), []):
                        off[m] = -300
                    if k == "L":
                        off["Hd", i] = -300
                P.row(add(*[X(i) for i in ids], off, {op: -1} if cap is None else {}), -np.inf, 0 if cap is None else -cap * LN)
        P.row({"udd": 1, "QdL": 1}, -np.inf, -25 * LN)
    # forces; s = ln(M_s0 / m_S), x = 1/alpha of the string
    P.var("s", log(BIG0 / 1e5), log(BIG0 / 1e3))
    P.var("x", 6, 20)
    P.row({("Hu", "x"): -1, ("Hd", "x"): -1, "s": -1}, -3, 3)
    if forces:
        shift = -1 / 24                                                  # d ln M_s / d x at x = 12
        for r in range(3):
            d = {"s": rt.SUSY[r] / 2 / pi, "x": rt.K[r]}
            const = rt.INV[r] - rt.SM[r] * log(BIG0 / rt.MZ) / 2 / pi
            # 1/alpha(Z) = K x + b_SM ln(M_s/m_Z) / 2 pi + b_SUSY ln(M_s/m_S) / 2 pi + pairs; SUSY is the part above the Standard Model
            tilt = (rt.SM[r] + rt.SUSY[r]) / 2 / pi * shift
            d["x"] += tilt
            for k in tot:
                b = rt.db(T[KIND.get(k, k)] if KIND.get(k, k) in T else st.kinds[k][0])[r]
                d["log", k] = d.get(("log", k), 0) + b / 2 / pi
            P.row(d, const + 12 * tilt - TOL, const + 12 * tilt + TOL)
    return P, tot


def full_entries(P, k):
    return [z[2:] for z in P.at if isinstance(z, tuple) and z[0] == "m" and z[1] == k]


def numbers(st, on, X, seed=1):
    """Masses with random coefficients: {kind: masses / M_s}, mu, Yukawas of the light states (light Higgs from the doublet matrix)."""
    c, t, rng = st.case, cf.Test(st, on), np.random.default_rng(seed)
    ch = lambda i: float(st.x[i] @ X / np.abs(c.a).max())  # noqa: E731
    same = lambda i, S: next(j for j in S if np.abs(st.x[i] - st.x[j]).max() < 1e-7 and st.s.c.st[i]["r"] == st.s.c.st[j]["r"])  # noqa: E731
    mp.mp.dps = 40

    def mat(R, C, hs=(None,)):
        m = mp.zeros(len(R), len(C))
        for p, i in enumerate(R):
            for q, j in enumerate(C):
                for h in hs:
                    ids = (i, j) if h is None else (i, j, h[0])
                    if t.can(ids):
                        z = mp.mpf(rng.uniform(0.5, 1.5) * rng.choice((1, -1))) * mp.exp(min(0.0, sum(ch(k) for k in ids)))
                        m[p, q] += z if h is None else z * h[1]
        return m

    def svd(m):
        """Singular vectors of a rectangular matrix, null vectors included: padded with zeros to a square one (full_matrices of mpmath leaves them empty)."""
        n = max(m.rows, m.cols)
        sq = mp.zeros(n, n)
        for p in range(m.rows):
            for q in range(m.cols):
                sq[p, q] = m[p, q]
        u, s, v = mp.svd_r(sq)
        k = min(m.rows, m.cols)
        # the padded directions carry no field: they decouple only if they are null, so take the null space from the wide side alone
        return (u if m.rows == n else None), s[:k], (v if m.cols == n else None)

    res, vec = {}, {}
    for k, (u_, v_) in st.kinds.items():
        F, G = st.at.get(u_, []), st.at.get(v_, [])
        if not F or not G:
            if F or G:
                vec[k] = (F, mp.eye(len(F))) if F else None
            continue
        m = mat(F, G)
        if k in "8W":
            m = (m + m.T) / 2 if len(F) == len(G) else m
        u, s, v = svd(m)
        if k == "L":
            u, v = mp.svd_r(m, full_matrices=False)[0], v
        res[k] = sorted([float(x) for x in s], reverse=True)
        r = min(len(F), len(G)) - (k == "L")
        if k == "L":
            vec["Hu"] = u[:, r] if len(F) <= len(G) else None
            vec["L"] = (G, v[r:, :].T)
        else:
            vec[k] = (F, u[:, r:]) if u is not None else (F, mp.zeros(len(F), 1))
    for y, (ka, _, kb, _, _) in cf.YUK.items():
        if ka not in vec or kb not in vec or vec["Hu"] is None:
            continue
        # lower / upper components of the same doublets in the same order
        FQ, FB = vec[ka][0], vec[kb][0]
        rows = [same(i, st.at[0, 0, 1, -3]) for i in FQ] if ka == "L" else FQ
        cols = [same(i, st.at[{"u": (0, -1, 0, -4), "d": (0, -1, 0, 2), "e": (0, 0, 0, 6)}[kb]]) for i in FB]
        if y == "up":
            hs = [(same(i, st.at[0, 0, -1, 3]), vec["Hu"][n]) for n, i in enumerate(st.at[st.kinds["L"][0]])]
            best = [hs]
        else:                                                            # H_d: the light L that pairs with mu
            G, W = vec["L"]
            best = [[(i, W[n, 0]) for n, i in enumerate(G)]]
        m = vec[ka][1].T * mat(rows, cols, best[0]) * vec[kb][1]
        res[f"yukawa {y}"] = [float(x) for x in mp.svd_r(m, compute_uv=False)][:3]
    return res


def rank(t, R, C):
    return int(np.linalg.matrix_rank(t.matrix(R, C, np.random.default_rng(5)))) if R and C else 0


def heaviest(t, R, C, x):
    """Heavy side R of the largest minor: greedy in a transversal matroid, x the exponents."""
    got = []
    for i in sorted(R, key=lambda i: -x[i]):
        if rank(t, [*got, i], C) == len(got) + 1:
            got.append(i)
    return got


def better(st, t, z, x, tot):
    """A larger minor than the chosen one: (rows of the inequality 'chosen >= this', test that it exists), or None."""
    for k, n in tot.items():
        F, G = (st.at[q] for q in st.kinds[k])
        if (not n and k != "L") or st.eaten.get(k):                      # an eaten state is not told from a light one
            continue
        if k == "L":
            all_ = heaviest(t, G, F, x)                                  # the whole determinant: every F and the best len(F) of G
            mine = sum(z["w", k, 1, j] for j in G) + z["Hd", "x"]
            if len(all_) == len(F) and sum(x[j] for j in all_) > mine + 0.05:
                return {**{("w", k, 1, j): 1 for j in G}, ("Hd", "x"): 1}, all_, [], lambda q, F=F, b=all_: rank(q, b, F) == len(F)
            mine = sum(z["w", k, 1, j] for j in G) - z["Hu", "x"]
            for h in F:
                rest = [i for i in F if i != h]
                b = heaviest(t, G, rest, x)
                if len(b) == len(rest) and sum(x[j] for j in b) - x[h] > mine + 0.05:
                    return {**{("w", k, 1, j): 1 for j in G}, ("Hu", "x"): -1}, b, [h], lambda q, rest=rest, b=b: rank(q, b, rest) == len(rest)
            continue
        for side, (R, C) in enumerate(((F, G), (G, F))):
            if len(R) == n:
                continue
            b = heaviest(t, R, C, x)
            if len(b) == n and sum(x[i] for i in b) > sum(z["w", k, side, i] for i in R) + 0.05:
                return {("w", k, side, i): 1 for i in R}, b, [], lambda q, C=C, b=b, n=n: rank(q, b, C) == n
    return None


def first_cuts(st, pool, seconds, seed=0):
    """Sets of fields of which one must be on, from random parts of the pool enlarged as long as they fail (hypercharge only, masses)."""
    rng, t0, out = np.random.default_rng(seed), time.time(), set()
    q = st.case.a[[st.case.neutral[i][1] for i in pool]]
    for _ in range(60):                                                  # maximal parts that leave a U(1)
        on = []
        for k in rng.permutation(len(pool)):
            if np.linalg.matrix_rank(q[[*on, k]], 1e-8) < st.case.rk - 4:
                on.append(int(k))
        out.add(frozenset(set(pool) - {pool[k] for k in on}))
    while time.time() - t0 < seconds:
        on = [i for i in pool if rng.random() < rng.uniform(0.3, 0.9)]
        t = cf.Test(st, on)
        for w in [k for k in st.kinds if k in t.pairs()]:
            big = cf.grow(st, on, [int(i) for i in rng.permutation(pool)], w, False)
            out.add(frozenset(set(pool) - set(big)))
    return [c for c in out if not any(o < c for o in out)]


def attempt(st, pool, limit, low, forces=True, proton=False, cuts=()):
    t0, stat = time.time(), Counter()
    P, tot = program(st, pool, low, forces, True, proton)
    for c in cuts:
        P.row({("on", i): 1 for i in c}, 1, np.inf)
    while True:
        left = limit - (time.time() - t0)
        if left <= 1:
            return "time", dict(stat), None
        status, z = P.solve({}, left)
        if status == 2:
            return "none", dict(stat), None
        if z is None:
            return "time", dict(stat), None
        on = [i for i in pool if z["on", i] > 0.5]
        stat["sets"] += 1
        q = st.case.a[[st.case.neutral[i][1] for i in on]]
        _, sv, vh = np.linalg.svd(q)
        r = int((sv > 1e-8).sum())
        if r < st.case.rk - 4:
            full = st.case.a[[st.case.neutral[i][1] for i in pool]]
            res = np.linalg.norm(full @ vh[r:].T, axis=1)
            P.row({("on", i): 1 for k, i in enumerate(pool) if res[k] > 1e-7}, 1, np.inf)
            stat["a U(1) left"] += 1
            continue
        w = cf.Test(st, on).fails()
        if w:
            big = cf.grow(st, on, pool, w, False)
            P.row({("on", i): 1 for i in pool if i not in big}, 1, np.inf)
            stat[f"short of {w}"] += 1
            continue
        miss = [k for k, v in z.items() if isinstance(k, tuple) and k[0] == "m" and v > 0.5 and not cf.Test(st, on).can(k[2:])]
        if miss:                                                         # a chosen mass needs a field that is off
            for m in miss:
                on_big = cf.grow_entry(st, on, pool, m[2:])
                P.row({m: -1, **{("on", i): 1 for i in pool if i not in on_big}}, 0, np.inf)
            stat["a chosen mass was missing"] += 1
            continue
        X = np.array([z["X", k] for k in range(st.case.a.shape[1])])
        fx = st.x / np.abs(st.case.a).max()
        x = fx @ X
        alt = better(st, cf.Test(st, on), z, x, tot)
        if alt:
            d, plus, minus, there = alt
            less = list(on)
            for i in on:
                q = [j for j in less if j != i]
                if there(cf.Test(st, q)):
                    less = q
            v = -fx[plus].sum(0) + fx[minus].sum(0)
            P.row({**d, **{("X", k): float(v[k]) for k in range(len(v))}, **{("on", i): -400 for i in less}}, -400 * len(less), np.inf)
            stat["the chosen light states were not the light ones"] += 1
            continue
        res = [numbers(st, on, X, sd) for sd in (1, 2)]
        if any(f"yukawa {y}" not in res[0] or max(q[f"yukawa {y}"][-1] for q in res) < 1e-16 for y in cf.YUK):
            free = [k for k, v in z.items() if k[0] in ("m", "Hu", "Hd") and k[1] != "x" and v > 0.5]
            P.row({**{("on", i): 1 for i in pool if i not in on}, **{k: -1 for k in free}}, 1 - len(free), np.inf)
            stat["a light Yukawa matrix has rank below three"] += 1
            continue
        a = np.array(st.case.a) / np.abs(st.case.a).max()
        r = {"on": {st.names[i]: round(float(np.exp(-a[st.case.neutral[i][1]] @ X)), 12) for i in on}, "m_S": BIG0 * np.exp(-z["s"]), "1/alpha": z["x"],
             "logs by kind (powers of ten)": {k: round(z["log", k] / LN, 2) for k in tot}, "mu (powers of ten)": round((z["Hu", "x"] + z["Hd", "x"]) / LN, 2), "X": X.tolist(), "masses, random coefficients": res}
        return "yes", dict(stat), r


def main(out, keys, limit="300", low="1e-10", sym="3", nets="net"):
    path = Path(out)
    res = json.loads(path.read_text()) if path.exists() else {}
    for key in keys.split(","):
        if key in res:
            continue
        t0 = time.time()
        st = cf.String(key)
        if sym == "none":                                                # no symmetry imposed: every neutral field, the proton by sizes
            cl = {("no symmetry", 0, len(st.names), 0, 0): (tuple(range(len(st.names))), 1)}
        else:
            cl, _ = cf.classes(st, int(sym))
        res[key] = []
        cl = {k: v for k, v in cl.items() if nets == "all" or (nets == "bt" and k[:2] == ("baryon triality", 0)) or nets == "net" and (k[0], k[1]) in (("baryon triality", 0), ("B+L-2Y", 3), ("no symmetry", 0), ("matter parity", 0))}
        for (kind, net, size, _, _), (pool, many) in sorted(cl.items(), key=lambda z: (abs(z[0][1]), z[0][2])):
            e = {"kind": kind, "net N": net, "fields": size, "characters": many}
            cuts = first_cuts(st, list(pool), 30)
            e["cuts"] = len(cuts)
            for n, f in (("without forces", False), ("with forces", True)):
                if f and e["without forces"][0] == "none":
                    break
                v, s, r = attempt(st, list(pool), float(limit), float(low), f, sym != "3", cuts)
                e[n] = [v, s, r]
            res[key].append(e)
            print(key, kind, net, size, {n: e[n][:2] for n in ("without forces", "with forces") if n in e}, f"{time.time() - t0:.0f} s", flush=True)
            r = (e.get("with forces") or [0, 0, None])[2]
            if r:
                print("   ", json.dumps({k: v for k, v in r.items() if k not in ("X", "on")}), flush=True)
            path.write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

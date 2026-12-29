# ruff: noqa: E501, E741
r"""Do the forces of a string still meet when its extra pairs weigh what the string forces, not anything?  (task colour-24, step 1)

One integer programme for every string and stored parity of forces_filter.json, at given superpartner mass m_S and window of x = 1/alpha.  Every even neutral singlet of the confining groups is off, LARGE or SMALL:
  large  X_i = 4 pi^2 alpha' |v_i|^2 between X0 and X1, sum of X p over the large ones = - A / 12 (the anomalous U(1) included);
  small  on a flat direction of D (sum Y p = 0, the large ones may move a little), its scale is free: a pair that weighs only by small values has a free mass.
F, cubic terms: no term of dW/dk is alone.  `strict`: the partner is another cubic term with at most as many small factors.
   `weak` (necessary only): asked for terms of large values, and the partner may be any allowed term of W with up to five large values (its size is not computed).
Masses: a pair with a mass of n large values (n = 1, 2) has a load ln(M / mass) / 2 pi of at most HI n; every other mass is free between m_S and the string scale.  Number of pairs with such a mass = least cover of the table (Koenig).
   Every pair also has a least load, floor_(n): n large values of size X1 (weak) or 2 (strict); three or more values, or small ones, count as n = 3.  This is what keeps the pairs that hurt (u, e, charged singlets) heavy.
   Sizes: value |v| = 1.94e17 g sqrt(X) GeV; mass of n values = g |v_1| x product of 0.317 g sqrt(X_i) over the others (three fields: exact; four: typical exact coefficient; more: extrapolated).
Light top: some even H_u with a cubic top is missed by a largest matching of the even Higgs table (terms of one or two large values), whose rank is at most n - 1.
No extra U(1): cuts, added when the solution leaves one.
A solution is only a necessary test.  colour24_sets.py computes the masses of the sets found.
Run: python FILE OUT.json [rows, comma | all] [seconds for one programme]
"""
import itertools
import json
import sys
import time
from functools import lru_cache

import numpy as np
from forces_filter_parity import load
from forces_filter_rule import bare, index, run
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
from sixth_shifts_right import FINE
from sixth_susy_parity import Even, parities, species

X0, X1, YMAX, HI = .03, 8., 100., .5
WINDOWS = ((3., 3.), (9., 3.), (15., 3.), (21., 3.), (27., 3.))          # centre and half width in x; the logarithms are taken at the centre


def floor_(n, x, X):
    """Load of a mass of n values of size X, never below zero."""
    g = (4 * np.pi / x)**.5
    return max(0., np.log(2.717 / (g * X**.5)) / 2 / np.pi) + (n - 1) * max(0., np.log(1 / (.317 * g * X**.5)) / 2 / np.pi)


def rows():
    """The stored rows, equal strings together: [(short name, row, model)]."""
    out, seen = [], set()
    for r in json.load(open("../data/forces_filter.json"))["pass both"]:
        s = json.dumps([round(r["kY"], 3), r["extra [Q, u, d, H, e]"], r["fractional pairs"], sorted(f[0][:2] + str(f[2]) for f in r["hidden factors"]), r["list"][0]])
        if s in seen and r["list"][0] == "S":
            continue
        seen.add(s)
        out += [(r, m) for m in r["models"]]
    return out


def ints(v):
    return np.round(72 * np.asarray(v)).astype(np.int64)


class Terms:
    """Monomials of the fields `on`, by degree, that may stand in front of a product of fields (fine selection rule; for three fields it is exact)."""

    def __init__(self, M, on, top):
        self.on, self.top, self.w = np.array(on, int), top, M.P.shape[1]
        self.X = ints(np.c_[M.P, M.k, M.h])
        self.r = np.random.default_rng(0).integers(1, 2**38, size=self.w)
        X = self.X[self.on].reshape(len(on), -1)
        self.half = []
        for n in range((top + 1) // 2 + 1):
            C = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)), int).reshape(-1 if n else 1, n)
            V = X[C].sum(1) if n else np.zeros((1, X.shape[1]), np.int64)
            h = V[:, :self.w] @ self.r
            o = np.argsort(h, kind="stable")
            self.half.append((C[o], V[o], h[o]))
        self.get = lru_cache(None)(self._get)

    def __call__(self, F, lo=0, top=None, first=False):
        """{degree: [monomials]}"""
        v = self.X[list(F)].sum(0) if len(F) else np.zeros(self.X.shape[1], np.int64)
        return self.get(tuple(v.tolist()), max(lo, 3 - len(F)), top or self.top, first)

    def _get(self, v, lo, top, first):
        v, out = np.array(v), {}
        for n in range(lo, top + 1):
            (CA, VA, ha), (CB, VB, hb) = self.half[n // 2], self.half[n - n // 2]
            k = -(v[:self.w] @ self.r) - ha
            a, b = np.searchsorted(hb, k, "left"), np.searchsorted(hb, k, "right")
            t = []
            for i in np.flatnonzero(b > a):
                last = CA[i][-1] if n // 2 else -1
                for j in range(a[i], b[i]):
                    if n and last > CB[j][0]:
                        continue
                    u = v + VA[i] + VB[j]
                    if not u[:self.w].any() and FINE.ok(u[self.w:self.w + 8], u[self.w + 8:]):
                        t.append(tuple(int(self.on[x]) for x in (*CA[i], *CB[j])))
                        if first:
                            return {n: t}
            if t:
                out[n] = sorted(t)
        return out


class Case:
    """String + parity: neutral values, cubic W, tables of masses of the extra pairs."""

    def __init__(self, r, m):
        self.r, self.m, self.kY = r, m, r["kY"]
        M = self.M = load(r)
        _, X, _ = parities(M)
        self.odd = odd = (X @ np.array(m["z"]) % 2).astype(bool)
        v = self.v = Even(M, odd, r["confining"]).prepare()
        self.N = sorted(i for k in v.kinds for i in k)                   # every even neutral singlet of the confining groups
        self.cone = {i for k in v.i for i in v.kinds[k]}                  # those that D = 0 can have on
        self.N = [i for i in self.N if i in self.cone]
        self.T = Terms(M, self.N, 2)
        self.W = sorted({tuple(sorted((k, *t))) for k in self.N for t in self.T((k,)).get(2, [])})
        self.dW = {}
        for t in self.W:
            for k in set(t):
                l = list(t)
                l.remove(k)
                self.dW.setdefault(k, set()).add(tuple(l))
        T = Terms(M, self.N, 4)
        self.more = {k: [t for n in (3, 4) for t in T((k,), 3).get(n, [])] for k in self.dW}   # terms with four and five fields in dW/dk
        a, P = M.at, M.P
        self.blocks = []                                                 # (name, rows, columns, extra pairs, factor between fields and pairs)
        for nm, y, I, J in species(M):
            if nm in ("(1,2)", "(3,2)"):
                J = np.flatnonzero((np.abs(6 * P @ M.Y + y) < .02) & (np.round(P @ M.w[0]) == -1) & (np.round(P @ M.c.T) == ((-1, 0) if nm == "(3,2)" else (0, 0))).all(1))
            for q in (True, False):
                A, B = I[odd[I] == q], J[odd[J] == q]
                n = min(len(A), len(B)) - ((nm, y) == ("(1,2)", 3.) and not q)
                if n > 0:
                    self.blocks.append(((nm, float(y), bool(q)), A.tolist(), B.tolist(), n, 1.))
        I = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
        for q in (True, False):
            A, B = (I[(np.round(P[I] @ M.w[0]) == s) & (odd[I] == q)].tolist() for s in (1, -1))
            if A:
                self.blocks.append((("(1,2)", 0., q), A, B, len(A), .5))
        self.V = np.array([index(b[0][0], b[0][1]) for b in self.blocks], float)  # (y, w, c) of one pair
        self.top = sorted({int(a["Hu-"][l]) for i, j, l in M.cubic(a["Q+"], a["u"], a["Hu-"]) if odd[a["Q+"][i]] and odd[a["u"][j]] and not odd[a["Hu-"][l]]})
        self.table = [self.masses(b[1], b[2]) for b in self.blocks]
        # species() has the doublet of weak weight +1 with Y = 1/2 in the rows; top doublets are named by their weight -1 component: same place in the multiplet
        H = next(b for b in self.blocks if b[0] == ("(1,2)", 3., False)) if any(b[0] == ("(1,2)", 3., False) for b in self.blocks) else None
        self.partner = {}
        if H:
            for h in self.top:
                p = P[h] + M.w[0]
                self.partner[h] = next(i for i in H[1] if np.abs(P[i] - p).max() < 1e-6 and np.abs(M.k[i] - M.k[h]).max() < 1e-6 and np.abs(M.h[i] - M.h[h]).max() < 1e-6)

    def masses(self, A, B):
        """{(row, column): {number of values: monomials}} up to two values."""
        return {(i, j): t for i in A for j in B if (t := self.T((i, j)))}


class Programme:
    def __init__(self, C, ms, window, strict=True, orders=(1, 2), forces=True, err=.5, unit=None, all_tables=False):
        self.C, N = C, C.N
        n = self.nN = len(N)
        self.at = {f: i for i, f in enumerate(N)}
        self.rw, self.lo, self.hi, self.kind, self.lb, self.ub, self.prod = [], [], [], [], [], [], {}
        for ub, k in ((1, 1), (1, 1), (X1, 0), (YMAX, 0)):                # large, small, X, Y
            for _ in range(n):
                self.new(ub, k)
        self.dl = [self.new(YMAX, 0, -YMAX) for _ in range(n)]
        t = C.v.t
        q = np.round(C.M.P[N] @ t.B)
        b = t.side(C.v.b)
        for j in range(q.shape[1]):
            s = np.abs(q[:, j]).max() or 1
            self.add({2 * n + i: q[i, j] / s for i in range(n) if q[i, j]}, b[j] / s, b[j] / s)
            self.add({**{3 * n + i: q[i, j] / s for i in range(n) if q[i, j]}, **{self.dl[i]: q[i, j] / s for i in range(n) if q[i, j]}}, 0, 0)
        for i in range(n):
            self.add({i: 1, n + i: 1}, -np.inf, 1)
            self.add({2 * n + i: 1, i: -X1}, -np.inf, 0)
            self.add({2 * n + i: 1, i: -X0}, 0, np.inf)
            self.add({3 * n + i: 1, n + i: -YMAX}, -np.inf, 0)
            self.add({3 * n + i: 1, n + i: -1}, 0, np.inf)
            self.add({self.dl[i]: 1, i: -YMAX}, -np.inf, 0)
            self.add({self.dl[i]: 1, i: YMAX}, 0, np.inf)
        M = C.M
        for i, j in itertools.combinations(N, 2):                       # two components of one multiplet: D = 0 beyond the torus
            if np.abs(M.k[i] - M.k[j]).max() < 1e-6 and np.abs(M.h[i] - M.h[j]).max() < 1e-6 and (np.abs(M.g - (M.P[i] - M.P[j])).max(1) < 1e-6).any():
                self.add({**self.on(i), **self.on(j)}, -np.inf, 1)
        for k, F in C.dW.items():
            F, more = sorted(F), [] if strict else C.more[k]
            for t in F:
                rest = [u for u in F if u != t]
                self.alone(t, rest, "BB", more)
                if strict:
                    self.alone(t, rest, "BO")
                    self.alone(t, rest, "OO")
        self.cover, self.fits, load_ = [], [], []
        T = max(run(window[0], ms), 0) if forces else 3.
        for (key, A, B, m, f), tab in zip(C.blocks, C.table, strict=True):
            higgs = key == ("(1,2)", 3., False)
            L = None
            if key[0] != "(1,1)" or higgs or all_tables:
                L = {}
                for d in orders:
                    z = {("r", i): self.new(1, 0) for i in A} | {("c", j): self.new(1, 0) for j in B}   # bipartite: the vertices of the cover are whole
                    for (i, j), ms_ in tab.items():
                        for x in {x for e, l in ms_.items() if e <= d for x in l}:
                            self.add({**{self.at[k]: -1. for k in set(x)}, z["r", i]: 1, z["c", j]: 1}, 1 - len(set(x)), np.inf)
                    self.add({y: 1 for y in z.values()}, -np.inf, m)
                    L[d] = z
                fits = {}
            if forces or higgs or all_tables:                                         # matchings: least load of the pairs, light top
                for d in orders:
                    fits[d], r_, c_ = {}, {}, {}
                    for (i, j), ms_ in tab.items():
                        l = sorted({x for e, l in ms_.items() if e <= d for x in l})
                        if l:
                            y = fits[d][i, j] = self.new(1, 0 if d == 1 else 1)
                            self.add({**{self.product(x, "BB") if len(x) > 1 else self.at[x[0]]: 1. for x in l}, y: -1}, 0, np.inf)
                            r_.setdefault(i, []).append(y)
                            c_.setdefault(j, []).append(y)
                    for l in (*r_.values(), *c_.values()):
                        self.add(dict.fromkeys(l, 1), -np.inf, 1)
            if higgs and C.partner:
                d = max(orders)
                pick = {h: self.new(1, 1) for h in C.partner}
                self.add(dict.fromkeys(pick.values(), 1), 1, 1)
                self.add({**dict.fromkeys(fits[d].values(), 1), **dict.fromkeys(L[d].values(), -1)}, 0, np.inf)
                for h, y in pick.items():
                    self.add({y: 1, **{z: 1 for (i, _), z in fits[d].items() if i == C.partner[h]}}, -np.inf, 1)
            self.cover.append(L)
            self.fits.append(fits)
            l = self.new(m * f * T, 0)
            load_.append(l)
            if forces:                                                  # load >= m floor_3 - (floor_3 - floor_2) fits_2 - (floor_2 - floor_1) fits_1
                X = unit or (2. if strict else X1)
                fl = [f * min(floor_(k, max(window[0] - (0 if strict else window[1]), 1), X), T) for k in (1, 2, 3)]
                c = {l: 1.}
                for d in orders:
                    for y in fits[d].values():
                        c[y] = c.get(y, 0) + fl[d] - fl[d - 1]
                self.add(c, m * fl[2], np.inf)
            if L:                                                        # load <= m T - sum over orders of (cover_d - cover_(d-1)) (T - HI d)
                c, last = {l: 1.}, None
                for d in orders:
                    w = f * (max(T - HI * d, 0) - (max(T - HI * (d + 1), 0) if d < max(orders) else 0))
                    for y in L[d].values():
                        c[y] = c.get(y, 0) + w
                    last = d
                assert last
                self.add(c, -np.inf, m * f * T)
        self.load = load_
        if forces:
            x0, h = window
            self.x = self.new(x0 + h, 0, max(x0 - h, 1))
            a, k = bare(x0, ms), np.array([C.kY, 1, 1])
            self.err = self.new(40., 0) if err is None else None
            for e in range(3):
                c = {**{l: C.V[j, e] for j, l in enumerate(load_) if C.V[j, e]}, self.x: k[e]}
                if err is None:                                         # least error
                    self.add({**c, self.err: 1}, a[e], np.inf)
                    self.add({**c, self.err: -1}, -np.inf, a[e])
                else:
                    self.add(c, a[e] - err, a[e] + err)

    def on(self, f):
        return {self.at[f]: 1, self.nN + self.at[f]: 1}

    def new(self, ub, kind, lb=0.):
        self.lb.append(lb)
        self.ub.append(ub)
        self.kind.append(kind)
        return len(self.ub) - 1

    def add(self, c, lo, hi):
        self.rw.append(c)
        self.lo.append(lo)
        self.hi.append(hi)

    def alone(self, t, rest, how, more=()):
        """on(t) with at most this many small factors needs one of `rest` with at most as many."""
        z = {self.product(u, how): 1. for u in rest} | {self.product(u, how): 1. for u in more}
        i, j = t
        B, O = (lambda f: {self.at[f]: 1.}), self.on                      # noqa: E731
        for a, b in {"BB": [(B(i), B(j))], "BO": [(O(i), B(j)), (B(i), O(j))], "OO": [(O(i), O(j))]}[how]:
            c = dict(z)
            if i == j:
                a, b = (a if len(a) < len(b) else b), {}
            for d in (a, b):
                for k, v in d.items():
                    c[k] = c.get(k, 0) - v
            self.add(c, -1 if i != j else 0, np.inf)

    def product(self, u, how):
        k = (*u, how)
        if k not in self.prod:
            y = self.prod[k] = self.new(1, 1)
            for f in set(u):
                self.add({y: 1, **{a: -1 for a in ([self.at[f]] if how == "BB" else self.on(f))}}, -np.inf, 0)
            if how == "BO":
                self.add({y: 1, **{self.at[f]: -1 for f in set(u)}}, -np.inf, 0)
        return self.prod[k]

    def solve(self, limit=60, cost=None, gap=.3):
        r = [(a, b, v) for a, c in enumerate(self.rw) for b, v in c.items()]
        A = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.rw), len(self.ub))).tocsr()
        c = np.zeros(len(self.ub))
        c[:self.nN] = 1.
        c[self.nN:2 * self.nN] = .1
        for k, v in (cost or {}).items():
            c[k] = v
        if getattr(self, "err", None):
            c[self.err] = 30.
        z = milp(c, constraints=LinearConstraint(A, self.lo, self.hi), integrality=self.kind, bounds=Bounds(self.lb, self.ub), options={"time_limit": limit, "mip_rel_gap": gap})
        if z.x is None:
            return None, "none" if z.status == 2 else "time"
        n, N = self.nN, self.C.N
        big = {N[i]: float(z.x[2 * n + i]) for i in range(n) if z.x[i] > .5}
        small = [N[i] for i in range(n) if z.x[n + i] > .5]
        return {"large": big, "small": small, "loads": [round(float(z.x[l]), 2) for l in self.load], "x": round(float(z.x[self.x]), 1) if hasattr(self, "x") else None, "miss": round(float(z.x[self.err]), 2) if getattr(self, "err", None) else None}, "ok"


def unbroken(C, on):
    """Directions of the U(1)s besides Y that these fields leave whole."""
    M, p = C.M, C.M.P[on]
    whole = M.g[np.abs(M.g @ p.T).max(1) < 1e-6] if len(on) else M.g
    S = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    S = S[2][S[1] > 1e-6]
    K = np.vstack([M.Y[None], whole, p])
    u = np.linalg.svd(K @ S.T)
    k = int((u[1] > 1e-6).sum())
    return u[2][k:] @ S


def sharp(C, on, rng, tries=30, most=8):
    """Sets of fields of which one at least has to be on: the fields charged under one U(1) that `on` leaves whole, the sets as small as found."""
    M, p, best = C.M, C.M.P[C.N], set()
    U = unbroken(C, on)
    q0 = p @ U.T                                                         # charges under the U(1)s left
    for _ in range(tries):
        q = q0
        for i in rng.permutation(len(q)):
            if q.shape[1] == 1:
                break
            if np.abs(q[i]).max() > 1e-6:                                # leave out this charge: one U(1) less, the field is neutral under the rest
                v = np.linalg.svd(q[i][None])[2][1:]
                q = q @ v.T
        best.add(tuple(np.flatnonzero(np.abs(q[:, 0]) > 1e-6).tolist()))
    best = sorted(best, key=len)
    return [[C.N[i] for i in b] for b in best if not any(set(o) < set(b) for o in best)][:most], len(U), M


def solved(P, limit, cuts=60, total=240, cost=None):
    """Solve, and cut while an extra U(1) is left (P.C.cuts keeps the sets for the next programmes of this string)."""
    C, t0, rng = P.C, time.time(), np.random.default_rng(0)
    if not hasattr(C, "cuts"):
        C.cuts = []

    def cut(b):
        P.add({k: v for f in b for k, v in P.on(f).items()}, 1, np.inf)
    for b in C.cuts:
        cut(b)
    for _ in range(cuts):
        s, st = P.solve(limit, cost)
        if s is None:
            return None, st
        on = [*s["large"], *s["small"]]
        if not len(unbroken(C, on)):
            return s, "ok"
        for b in sharp(C, on, rng)[0]:
            if b not in C.cuts:
                C.cuts.append(b)
                cut(b)
        if time.time() - t0 > total:
            break
    return None, "cuts"


def largest(C, strict, limit, grid=(1e9, 1e10, 1e11, 5e11)):
    out, best = {}, None
    for ms in grid:
        st = []
        for w in WINDOWS:
            s, a = solved(Programme(C, ms, w, strict), limit)
            st.append(a)
            if s:
                best = s | {"m_S": ms}
                break
        out[f"{ms:.0e}"] = "ok" if s else "none" if set(st) <= {"none"} else "undecided"
        if not s:
            break
    return out, best


if __name__ == "__main__":
    R, t0, res = rows(), time.time(), []
    pick = range(len(R)) if len(sys.argv) < 3 or sys.argv[2] == "all" else [int(x) for x in sys.argv[2].split(",")]
    limit = float(sys.argv[3]) if len(sys.argv) > 3 else 40
    for k in pick:
        C = Case(*R[k])
        o = {"row": k, "list": C.r["list"], "V": C.r.get("V", [C.r.get("n"), C.r.get("k")]), "kY": C.kY, "extra": C.r["extra [Q, u, d, H, e]"], "fractional": C.r["fractional pairs"], "ranks": {a: b[0] for a, b in C.m["ranks"].items()}, "z": C.m["z"], "neutral": len(C.N), "cubic W": len(C.W), "U(1)s": int(len(unbroken(C, []))), "trace": bool(np.abs(C.v.b).max() > 1e-6)}
        s, st = solved(Programme(C, 1e9, WINDOWS[0], True, forces=False), limit)
        o["D, F, light top, no U(1)"] = st if s is None else [len(s["large"]), len(s["small"])]
        if s is not None or st != "none":
            for nm, strict in (("weak", False), ("strict", True)):
                if nm == "strict" and not o["weak best"]:
                    break
                o[nm], o[nm + " best"] = largest(C, strict, limit)
        res.append(o)
        print({a: b for a, b in o.items() if a not in ("z",)}, round(time.time() - t0), flush=True)
        json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))

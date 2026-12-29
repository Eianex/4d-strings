# ruff: noqa: E501, E741
r"""Do D = 0 and the cubic F terms force coloured pairs to the string scale, and do the forces still meet?  For the strings with a U(1) like B + L  (task b-plus-l, step 3)

The question of m34_colour.py, for any string of b_plus_l_search.py, with the spectrum and the cubic terms of the stored engine (sixth_susy_engine.cubics).
Fields: even neutral singlets of the confining groups that can be on.  When D = 0 holds with X exact the breaking values C are left out (they are small); otherwise they stay in (large).
Integer programme: b_i on or off, 0.0001 <= x_i <= 6 (4 pi^2 alpha' |v|^2), D = 0 on the torus, no cubic term alone in any dW/dk.
  n: least number of coloured pairs with a cubic mass (Koenig cover);   X: least size of the largest value that gives one.
Forces: one loop, no thresholds; n pairs at the mass of X (the best kind is chosen), the pairs that are chiral under X not above v, those without any mass at m_S, every other pair free.  Largest m_S with an error below 0.5.
Run: python FILE OUT.json SEARCH.json [strings: i,j,... | hits | table] [also the hits with pairs that never get a mass]      (table: every hit, exchange and masses only, no forces)
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_search import load, r3, steps
from m32_forces import bare, top
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp
from scipy.sparse import coo_matrix
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, coordinates, pairs

LO, HI = 1e-4, 6.


class Setting:
    def __init__(self, r, h):
        self.r, self.h = r, h
        M = self.M = load(r)
        _, f = coordinates(M.P, np.vstack([M.c, M.w]))
        self.odd = (f(M.P) @ np.array(h["z"]) % 2).astype(bool)
        v = self.v = Even(M, self.odd, r["confining"]).prepare()
        self.exact = h["D = 0 with X exact"]
        C = {i for k in h["fields"] for i in k} if self.exact else set()
        self.on = [i for k in v.i for i in v.kinds[k] if i not in C]
        s = set(self.on)
        T = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
        self.W = [t for t in T if all(i in s for i in t)]
        a, y6 = np.round(M.P @ M.c.T).astype(int), 6 * M.P @ M.Y
        t3 = np.round(M.P @ M.w[0]).astype(int)
        self.mass = {}
        for t in T:
            for i, j, k in itertools.permutations(t):
                if k in s and tuple(a[i]) == (1, 0) and tuple(a[j]) == (-1, 0) and t3[i] in (0, 1) and t3[j] == -t3[i] and self.odd[i] == self.odd[j]:
                    self.mass.setdefault((i, j), set()).add(k)
        self.kind = {e: ("(3,2)" if t3[e[0]] else "(3,1)", round(float(y6[e[0]]), 2)) for e in self.mass}

    def exchange(self):
        """Least power of the breaking values in Q Q Q L and u u d e made by a d pair of parity +: steps in (Q Q ~d) + (Q L d) + those of the propagator (cofactor - determinant of the mass matrix), over all odd copies and all pairs.  -1: the product is NOT protected, although X forbids the direct term.  None: no such exchange."""
        M, h = self.M, self.h
        a, X, c = M.at, M.P @ np.array(h["X"]), h["values"]
        q, u, d, l, e = (sorted(set(r3(X[a[k][self.odd[a[k]]]]).tolist())) for k in ("Q+", "u", "d", "L-", "e"))
        D, Db = (r3(X[a[k][~self.odd[a[k]]]]) for k in ("d", "~d"))
        out, big = [99, 99], 10000
        if not len(D):
            return [None, None]
        S = np.array([[steps(x + y, c) for y in Db] for x in D])
        S = np.where(S > 98, big, S)

        def best(A):
            if not len(A):
                return 0
            i, j = linear_sum_assignment(A)
            return A[i, j].sum()
        det = best(S)
        if det >= big:
            return [-99, -99]                                          # a d pair without mass
        for i, x in enumerate(D):
            for j, y in enumerate(Db):
                m = best(np.delete(np.delete(S, i, 0), j, 1))
                if m >= big:
                    continue
                for k, (A, B) in enumerate((((q, q, [y]), (q, l, [x])), ((u, e, [y]), (u, d, [x])))):
                    n = [min(steps(sum(t), c) for t in itertools.product(*w)) for w in (A, B)]
                    if max(n) < 99:
                        out[k] = min(out[k], int(sum(n) + m - det))
        return [None if n == 99 else n for n in out]

    def solve(self, cover=None, cap=None, F=True, limit=60, off=(), cost=None, need=()):
        on, at = self.on, {i: n for n, i in enumerate(self.on)}
        N = len(on)
        R, lo, hi, n = [], [], [], 2 * N

        def add(c, l, h):
            R.append(c)
            lo.append(l)
            hi.append(h)
        P, A = self.M.P[on], self.v.A
        full = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
        for b in full[2][full[1] > 1e-6]:
            c, t = P @ b, -A @ b / 12
            add({N + i: c[i] for i in range(N) if abs(c[i]) > 1e-9}, t - 1e-7, t + 1e-7)
        for i in range(N):
            add({N + i: 1, i: -HI}, -np.inf, 0)
            add({N + i: 1, i: -LO}, 0, np.inf)
        if F:
            D = {}
            for t in self.W:
                for k in set(t):
                    r = list(t)
                    r.remove(k)
                    D.setdefault(k, set()).add(tuple(r))
            y = {}
            for m in {m for l in D.values() for m in l}:
                u = sorted(set(m))
                if len(u) == 1:
                    y[m] = at[u[0]]
                    continue
                y[m], n = n, n + 1
                add({y[m]: 1, at[u[0]]: -1}, -np.inf, 0)
                add({y[m]: 1, at[u[1]]: -1}, -np.inf, 0)
                add({y[m]: -1, at[u[0]]: 1, at[u[1]]: 1}, -np.inf, 1)
            for l in D.values():
                for m in l:
                    c = {y[o]: 1 for o in l if o != m}
                    c[y[m]] = c.get(y[m], 0) - 1
                    add(c, 0, np.inf)
        if cover is not None:
            z = {}
            for i, j in self.mass:
                for a in (("r", i), ("c", j)):
                    if a not in z:
                        z[a], n = n, n + 1
            for (i, j), ks in self.mass.items():
                for k in ks:
                    add({at[k]: -1, z["r", i]: 1, z["c", j]: 1}, 0, np.inf)
            if z:
                add({v: 1 for v in z.values()}, -np.inf, cover)
        if cap is not None:
            for k in {k for ks in self.mass.values() for k in ks}:
                add({N + at[k]: 1}, 0, cap)
        for q in need:                                                   # at least one of these fields on
            add({at[i]: 1 for i in q if i in at}, 1, np.inf)
        E = [(a, b, v) for a, c in enumerate(R) for b, v in c.items()]
        G = coo_matrix(([e[2] for e in E], ([e[0] for e in E], [e[1] for e in E])), shape=(len(R), n)).tocsr()
        c = np.zeros(n)
        c[:N] = 1 if cost is None else cost
        ub, integ = np.ones(n), np.ones(n)
        ub[N:2 * N], integ[N:2 * N] = HI, 0
        ub[[at[i] for i in off if i in at]] = 0
        z = milp(c, constraints=LinearConstraint(G, lo, hi), integrality=integ, bounds=Bounds(0, ub), options={"time_limit": limit, "mip_rel_gap": .9})
        if z.x is None:
            return None, "none" if z.status == 2 else "time"
        return [i for i in on if z.x[at[i]] > .5], "ok"

    def forced(self):
        out = {"cubic terms": len(self.W), "coloured cubic masses": len(self.mass), "on": len(self.on)}
        if self.solve(F=False)[0] is None:
            return out | {"stop": "no D = 0 below the largest size"}
        s, w = self.solve()
        if s is None:
            return out | {"stop": "D = 0 always leaves a cubic F term alone" if w == "none" else "time"}
        for n in range(12):
            s, w = self.solve(cover=n)
            if s is not None or w == "time":
                break
        out["least coloured pairs with a cubic mass"] = n if s is not None else f"undecided at {n}"
        out["example"] = s
        a, b = 0., HI
        if n and s is not None:
            while b - a > .02 + .05 * b:
                t = (a + b) / 2
                a, b = (a, t) if self.solve(cap=t)[0] is not None else (t, b)
            out["least size of the largest value"] = [round(a, 3), round(b, 3)]
        return out

    def forces(self, n, X, vs=(1e10, 1e12, 1e14, 1e16)):
        v, h = self.v, self.h
        p = [(a, b, m) for a, b, m, _ in pairs(v, self.odd)]
        M, P = self.M, self.M.P
        I = (np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5)
        if I.any():
            p.append(("(1,2)", 0., I.sum() / 4))
        chi = {tuple(k.split()): m[0] for k, m in h["massless while X is exact"].items() if m[0] > 0} if self.exact else {}
        chi = {(a, float(b)): m for (a, b), m in chi.items()}
        gone = {(a, float(b)): m for a, b, m in h["never massive"]}
        S = [(a, b, float(m), np.array(shifts(f"{a} {b}")) * 2) for a, b, m in p if m > 0]
        S = [s for s in S if np.abs(s[3]).max() > 0]
        col = [(a, b) for a, b, _, u in S if u[2] > 0 and (a, b) in {k for k in self.kind.values()} | {(k[0], k[1]) for k in self.kind.values()}]

        def miss(ms, w, heavy):
            best = (9e9, 0)
            G = np.array([s[3] for s in S] * 2)
            for x in np.arange(1, 40, 1.):
                T, Tv = (np.log(top(x) / max(q, ms)) / 2 / np.pi for q in (ms, w))
                Th = max(np.log(top(x) / (1.94e17 * np.sqrt(4 * np.pi / x) * np.sqrt(max(X, 1e-6)))) / 2 / np.pi, 0)
                b1, b2 = [], []
                for a, b, m, _ in S:
                    c = min(chi.get((a, b), 0), m)
                    k = min(heavy.count((a, b)), m - c)
                    b1.append((c * Tv, c * T))
                    top2 = (m - c - k) * T + k * min(Th, T)
                    b2.append((min(max(gone.get((a, b), 0) - c, 0) * T, top2), top2))   # pairs that never get a mass stay at m_S
                    if gone.get((a, b), 0) >= c:
                        b1[-1] = (c * T, c * T)
                r = bare(x, ms) - x * np.array([self.r["kY"], 1, 1])
                z = linprog(np.r_[np.zeros(len(G)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b1, *b2, (0, None)])
                best = min(best, (float(z.fun), float(x)))
            return best
        out = {}
        for w in vs if self.exact else (1e17,):
            res = []
            for heavy in set(itertools.combinations_with_replacement(sorted(col), n)) if n else {()}:
                lo, hi = 3., 12.
                if miss(1e3, w, heavy)[0] > .5:
                    continue
                while hi - lo > .1:
                    m = (lo + hi) / 2
                    lo, hi = (m, hi) if miss(10**m, w, heavy)[0] < .5 else (lo, m)
                res.append((round(lo, 1), miss(10**lo, w, heavy)[1], [list(k) for k in heavy]))
            out[f"{w:.0e}"] = max(res, key=lambda t: t[0]) if res else None
        return out


if __name__ == "__main__":
    D, out, t0 = json.load(open(sys.argv[2]))["rows"], [], time.time()
    if sys.argv[3:] == ["table"]:
        n = Counter()
        for r in D:
            ok = Counter()
            for h in r.get("hits", []):
                e = Setting(r, h).exchange()
                t = {"free": h["D = 0 with X exact"], "massive": not h["never massive"], "exchange": all(x is None or x > 0 for x in e), "coloured": any("(3," in k and m[0] for k, m in h["massless while X is exact"].items()),
                     "exact zero": min(h["QQQL, uude over all copies"]) > 98, "copies": min(h["QQQL, uude over all copies"]) > 0}
                out.append({"list": r["list"], "V": r.get("V", r.get("l")), "k_Y": r["kY"], "extra [Q, u, d, H, e]": r.get("extra [Q, u, d, H, e]"), "largest m_S, free masses": r["forces"].get("largest m_S"), "exchange, power of v": e, **t, **{k: h[k] for k in h if k not in ("X", "kinds on", "anomaly (weak, colour, grav)", "parity is X mod 2")}})
                for k in ("free", "massive", "exchange", "coloured", "exact zero"):
                    ok[k] |= t[k]
                ok["free + exchange"] |= t["free"] and t["exchange"]
                ok["free + exchange + every copy"] |= t["free"] and t["exchange"] and t["copies"]
                ok["free + massive"] |= t["free"] and t["massive"]
                ok["free + exchange + massive"] |= t["free"] and t["exchange"] and t["massive"]
                ok["free + exchange + coloured"] |= t["free"] and t["exchange"] and t["coloured"]
                ok["exact zero, exchange too"] |= t["exact zero"] and t["exchange"]
            n["strings with a hit"] += bool(r.get("hits"))
            n.update({k: int(v) for k, v in ok.items()})
        print(dict(n))
        json.dump({"strings": len(D), "count": dict(n), "hits": out}, open(sys.argv[1], "w"), separators=(",", ":"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
        sys.exit()
    todo = [int(i) for i in sys.argv[3].split(",")] if len(sys.argv) > 3 and sys.argv[3] != "hits" else [i for i, r in enumerate(D) if r.get("hits")]
    for i in todo:
        for h in [h for h in D[i]["hits"] if len(sys.argv) > 4 or not h["never massive"]][:6]:
            s = Setting(D[i], h)
            o = {"exchange, power of v in QQQL, uude": s.exchange()} | s.forced()
            n = o.get("least coloured pairs with a cubic mass")
            if isinstance(n, int):
                o["largest log10 m_S by v"] = s.forces(n, o.get("least size of the largest value", [0])[0])
            out.append({"string": i, "V": D[i].get("V", D[i].get("l")), "kY": D[i]["kY"], "hit": h, **o})
            print(i, D[i].get("V", D[i].get("l")), round(D[i]["kY"], 3), D[i].get("extra [Q, u, d, H, e]"), h["QQQL"], h["uude"], h["QQQL, uude over all copies"], h["majorana"], h["mu"], h["values"], h["D = 0 with X exact"], h["massless while X is exact"], "|", {k: v for k, v in o.items() if k != "example"}, round(time.time() - t0), flush=True)
            json.dump(out, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
